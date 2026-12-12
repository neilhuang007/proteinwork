"""Train measured-endpoint models and score user-supplied molecules or CM alignments."""

import csv
import gzip
import hashlib
from importlib.metadata import version
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from .validation import save_json


SOURCES = {
    "cm-function": {
        "endpoint": "P1 chorismate-mutase growth complementation", "units": "logistic score (0–1)",
        "input": "aligned_sequence", "local": "data/benchmark/raw/Chorismate_Mutase.zip", "bytes": 13145579,
        "sha256": "193c7dc912b394df12f0662fc6fde70d265567e7c9265b5106c3cec3d5746329",
        "url": "https://raw.githubusercontent.com/FrancescoCalvanese/DCA_Reintegration/433fda34132986d64db564bda867abb9ec9d46f2/DATA/Chorismate_Mutase.zip",
        "credit": "Russ et al. (doi:10.1126/science.aba3304); P1 labeled designs distributed by Calvanese et al. (doi:10.1093/nar/gkaf832, doi:10.5281/zenodo.15115193).",
    },
    "ca2-pki": {
        "endpoint": "Human carbonic anhydrase II inhibition", "units": "pKi = -log10(Ki / M)",
        "input": "smiles", "local": "data/discovery/ca2_ki_chembl37.csv", "bytes": 662951,
        "sha256": "e7b889b41e681ea8c5cef8d06b5806e410bbe8aa97bba305843d039694585826",
        "credit": "EMBL-EBI ChEMBL 37, target CHEMBL205. Data and derived activity table: CC BY-SA 3.0 (https://creativecommons.org/licenses/by-sa/3.0/). Filtered measurements; original study and assay IDs retained in source table.",
        "source": "https://www.ebi.ac.uk/chembl/explore/target/CHEMBL205", "extractor": "scripts/fetch_ca2.py",
    },
    "esol": {
        "endpoint": "Small-molecule aqueous solubility", "units": "log10(mol/L)", "input": "smiles",
        "local": "data/benchmark/raw/delaney-processed.csv", "bytes": 96699,
        "sha256": "8c06a76f0c6487d29ab0f903e6a7a7139f189ab3c1178f159c8be8964602f189",
        "url": "https://raw.githubusercontent.com/deepchem/deepchem/455d07f3e17e880a4d980b5b0365e4a02b417e14/datasets/delaney-processed.csv",
        "credit": "Delaney (doi:10.1021/ci034243x), measured solubilities from the DeepChem/MoleculeNet ESOL benchmark (doi:10.1039/C7SC02664A).",
    },
}
_FORMAT = "proteinwork.discovery.v1"
_CA2_LIMIT = "Exploratory only: CA2 ranking did not transfer to the publication-disjoint subset. Molecular similarity does not establish assay transfer."


def _policy(task):
    return ({"ranking": "exploratory_opt_in", "warning": _CA2_LIMIT} if task == "ca2-pki" else
            {"ranking": "in_domain_only"})


def _deployment_policy(task):
    if task == "cm-function":
        return {"ranking": "exploratory_opt_in", "decision_study": "cm_p1_hit_budget_v1",
                "warning": "At 24 assays the CM classifier did not clear the prespecified advantage over nearest neighbors. Use cm-study plan for a comparative panel; model-only ranks are exploratory."}
    return _policy(task)


def _validated_data(task, path, fetch):
    source = SOURCES[task]
    path = Path(path or source["local"])
    missing = not path.exists()
    if not missing:
        with path.open("rb") as stream:
            data = stream.read(source["bytes"] + 1)
    elif fetch and "url" in source:
        with urlopen(source["url"], timeout=90) as response:
            data = response.read(source["bytes"] + 1)
    else:
        hint = "pass --fetch to acquire it" if "url" in source else "restore the bundled ChEMBL 37 snapshot"
        raise FileNotFoundError(f"Missing {path}; {hint}")
    if len(data) != source["bytes"] or hashlib.sha256(data).hexdigest() != source["sha256"]:
        raise ValueError(f"Dataset differs from the pinned {task} source: {path}")
    if missing:
        path.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=path.parent) as directory:
            staged = Path(directory) / "verified"
            staged.write_bytes(data)
            staged.replace(path)
    return data


def _chemistry():
    try:
        from . import compound_activity
    except ModuleNotFoundError as error:
        if error.name == "rdkit":
            raise ImportError("Compound models require RDKit; install the discovery extra or discovery environment lock") from error
        raise
    return compound_activity


def _csv_text(rows):
    stream = io.StringIO(newline="")
    fields = dict.fromkeys(key for row in rows for key in row)
    writer = csv.DictWriter(stream, fields, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: json.dumps(value, allow_nan=False) if isinstance(value, (dict, list)) else value
                         for key, value in row.items()})
    return stream.getvalue()


def train_model(task, output, *, data_path=None, fetch=False):
    """Write one versioned model, a held-out evaluation, and its complete split ledger."""
    if task not in SOURCES:
        raise ValueError("Unknown discovery task")
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"Preserving existing model directory: {output}")
    data = _validated_data(task, data_path, fetch)
    source = SOURCES[task]
    if task == "cm-function":
        from .cm_activity import fit_cm
        payload, report, records = fit_cm(data)
        primary = "auroc"
        result, baseline = report["heldout_metrics"][primary], report["train_prevalence_baseline"][primary]
        improved = result > baseline
    else:
        payload, report, records = _chemistry().fit_chem(task, data)
        primary = "rmse"
        result, baseline = report["metrics"][primary], report["train_mean_baseline"][primary]
        improved = result < baseline
    assessment = {"metric": primary, "heldout": result, "constant_baseline": baseline, "beats_constant_baseline": improved}
    packages = ("numpy", "scipy", "scikit-learn") + (() if task == "cm-function" else ("rdkit",))
    report.update(task=task, source=source, primary_comparison=assessment, screening_policy=_policy(task), packages={name: version(name) for name in packages},
                  deployment_fit="Train fold only. Published predictions and metrics use untouched groups; no all-data refit.")
    model = {"format": _FORMAT, "task": task, "source": source, "primary_comparison": assessment, "screening_policy": _policy(task), "payload": payload}
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as directory:
        staged = Path(directory) / "bundle"
        staged.mkdir()
        encoded = json.dumps(model, separators=(",", ":"), allow_nan=False).encode("utf-8")
        (staged / "model.json.gz").write_bytes(gzip.compress(encoded, mtime=0))
        (staged / "split.csv.gz").write_bytes(gzip.compress(_csv_text(records).encode("utf-8"), mtime=0))
        save_json(staged / "report.json", report)
        staged.rename(output)
    return {"task": task, "output": str(output), "endpoint": source["endpoint"], **assessment}


def _load(model_path):
    path = Path(model_path)
    if path.is_dir():
        path = path / "model.json.gz"
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        bundle = json.load(stream)
    if not isinstance(bundle, dict) or bundle.get("format") != _FORMAT or bundle.get("task") not in SOURCES:
        raise ValueError("Expected a versioned proteinwork discovery model")
    task = bundle["task"]
    if task == "cm-function":
        from .cm_activity import prepare_cm
        scorer = prepare_cm(bundle["payload"])
    else:
        scorer = _chemistry().prepare_chem(task, bundle["payload"])
    return task, scorer


def load_predictor(model_path):
    """Return a reusable offline scorer for a fitted model file or directory."""
    task, scorer = _load(model_path)
    def predict(value):
        return {"task": task, "units": SOURCES[task]["units"], **_deployment_policy(task), **scorer(value)}
    return predict


def _screen_inputs(input_path, column):
    path = Path(input_path)
    if path.suffix.lower() in {".fa", ".faa", ".fasta", ".afa"}:
        from .model import _parseFasta
        if column != "aligned_sequence":
            raise ValueError("Compound screening requires a SMILES CSV, not FASTA")
        for header, sequence in _parseFasta(path.read_bytes()).items():
            yield header.split()[0], sequence
        return
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        fields = reader.fieldnames or []
        id_columns = {"id", "candidate_id"}.intersection(fields)
        if column not in fields or len(id_columns) != 1 or len(fields) != len(set(fields)):
            raise ValueError(f"Input requires {column} and one identifier column (id or candidate_id); no duplicate headers")
        identifier = id_columns.pop()
        for item in reader:
            if None in item or None in item.values():
                raise ValueError(f"Malformed CSV record at line {reader.line_num}")
            yield item[identifier].strip(), item[column]


def predict_batch(model_path, input_path, output_path, *, exploratory_rank=False):
    """Keep input order, assigning descending ranks only to in-domain predictions."""
    output = Path(output_path)
    if output.exists():
        raise FileExistsError(f"Preserving existing predictions: {output}")
    task, score = _load(model_path)
    policy = _deployment_policy(task)
    if exploratory_rank and policy["ranking"] != "exploratory_opt_in":
        raise ValueError("--exploratory-rank applies only to CM or CA2 batch ranking")
    rows, identifiers = [], set()
    for identity, value in _screen_inputs(input_path, SOURCES[task]["input"]):
        if not identity or identity in identifiers:
            raise ValueError(f"Empty or duplicate input identifier: {identity!r}")
        identifiers.add(identity)
        rows.append({"id": identity, "input": value, "task": task, "rank": None, "ranking_policy": policy["ranking"],
                     "units": SOURCES[task]["units"], **score(value)})
    if not rows:
        raise ValueError("Input has no records")
    rankable = sorted((row for row in rows if row["domain"] == "in_domain" and row["score"] is not None),
                      key=lambda row: (-row["score"], row["id"]))
    enable_ranks = policy["ranking"] == "in_domain_only" or exploratory_rank
    if enable_ranks:
        for rank, row in enumerate(rankable, 1):
            row["rank"] = rank
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x", encoding="utf-8", newline="") as stream:
        stream.write(_csv_text(rows))
    return {"task": task, **policy, "rows": len(rows), "in_domain_inputs": len(rankable),
            "ranked_in_domain": len(rankable) if enable_ranks else 0,
            "unscored": sum(row["score"] is None for row in rows), "output": str(output)}
