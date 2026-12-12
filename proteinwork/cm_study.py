"""A fixed-budget decision study for the released CM complementation classifier."""

import csv
from dataclasses import dataclass
import gzip
from hashlib import sha256
import io
from itertools import islice
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from .cm_activity import _FASTA_MEMBER, _LABEL_MEMBER
from .cm_panel import evaluate_panel, write_panel
from .cm_selection import select_pool
from .discovery import _screen_inputs, _validated_data
from .model import _parseFasta
from .validation import object_digest, save_json


_PACKAGE = Path(__file__).resolve().parent
_PROTOCOL = _PACKAGE / "study_data" / "cm_decision_study.json"
if not _PROTOCOL.is_file():
    _PROTOCOL = _PACKAGE.parent / "configs" / "cm_decision_study.json"
_PROTOCOL_DIGEST = "13f693a9d5013263e2c36ee951ca5f466c37a2a9a6fb15280ea67d1d5f671276"
_NATURAL = "Chorismate_Mutase/Natural_CM.faa"
_UNMEASURED = "Chorismate_Mutase/CM_sequences_lambda_1.fasta"
_ASSAY = "Russ-CM-published-binary"
_POSITIVE = "Use the published complementation label (functional_true = 1, functional_false = 0); do not reinterpret the endpoint."


def _member(data, name):
    with ZipFile(io.BytesIO(data)) as archive:
        return archive.read(name)


def _inputs(data, member):
    records = [(header.split()[0], sequence) for header, sequence in _parseFasta(_member(data, member)).items()]
    if len({identity for identity, _ in records}) != len(records):
        raise ValueError(f"Duplicate specimen ID in {member}")
    return records


@dataclass
class _Context:
    protocol: dict
    protocol_bytes: bytes
    data: bytes
    payload: dict
    p1: list
    natural: list
    train: set
    training_labels: list

    def select(self, records, exclude):
        return select_pool(records, self.payload, self.training_labels, exclude, self.protocol)

    def provenance(self, cohort, records):
        return {"cohort": cohort, "protocol_sha256": _PROTOCOL_DIGEST,
                "model_sha256": self.protocol["model_sha256"], "archive_sha256": self.protocol["archive_sha256"],
                "training_sequences": len(self.train), "input_records_sha256": object_digest(sorted(records))}


def _context(model_path, archive_path):
    protocol_bytes = _PROTOCOL.read_bytes()
    if sha256(protocol_bytes).hexdigest() != _PROTOCOL_DIGEST:
        raise ValueError("The decision rules differ from the frozen cm_p1_hit_budget_v1 protocol")
    protocol = json.loads(protocol_bytes)
    path = Path(model_path)
    model_bytes = (path / "model.json.gz" if path.is_dir() else path).read_bytes()
    if sha256(model_bytes).hexdigest() != protocol["model_sha256"]:
        raise ValueError("This study requires the frozen CM classifier, not a refit or another endpoint")
    payload = json.loads(gzip.decompress(model_bytes))["payload"]
    data = _validated_data("cm-function", archive_path, False)
    if payload["provenance"]["archive_sha256"] != protocol["archive_sha256"]:
        raise ValueError("The model and study specify different source archives")
    p1 = _inputs(data, _FASTA_MEMBER)
    natural = _inputs(data, _NATURAL)
    train = set(payload["training_sequences"])
    sidecar = _member(data, _LABEL_MEMBER).decode("ascii").splitlines()
    training_labels = {}
    for index, ((identity, sequence), value) in enumerate(zip(p1, sidecar, strict=True), 1):
        if identity != f"sequence_{index}":
            raise ValueError("P1 sidecar and FASTA row order do not agree")
        if sequence in train:
            training_labels[sequence] = {"1.0": 1, "-1.0": 0}[value]
    if len(train) != 804 or training_labels.keys() != train or len(p1) - len(train) != 199:
        raise ValueError("Cannot recover the original P1 training/holdout split")
    return _Context(protocol, protocol_bytes, data, payload, p1, natural, train,
                    [training_labels[sequence] for sequence in payload["training_sequences"]])


def _outcomes(data, member):
    records = _parseFasta(_member(data, member))
    outcomes = {}
    for header in records:
        identity, status = header.split()
        if identity in outcomes or status not in {"functional_true", "functional_false"}:
            raise ValueError(f"Invalid published outcome: {header}")
        outcomes[identity] = int(status == "functional_true")
    if member == _FASTA_MEMBER:
        sidecar = _member(data, _LABEL_MEMBER).decode("ascii").splitlines()
        if ["1.0" if label else "-1.0" for label in outcomes.values()] != sidecar:
            raise ValueError("Published P1 labels disagree with the experimental sidecar")
    return outcomes


def _csv(path, fields, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _retrospective_readout(directory, selection, labels, protocol):
    from scipy.stats import hypergeom

    panel = directory / "panel"
    with (panel / "coordinator_key.csv").open(encoding="utf-8", newline="") as stream:
        returned = [{"blind_id": item["blind_id"], "assay_id": _ASSAY, "functional": labels[item["candidate_id"]]}
                    for item in csv.DictReader(stream)]
    measurements = directory / "archived_measurements.csv"
    _csv(measurements, ("blind_id", "assay_id", "functional"), returned)
    readout = evaluate_panel(panel, measurements)
    save_json(directory / "readout.json", readout)
    if readout["status"] != "complete":
        raise ValueError("Historical measurements are incomplete")
    rows = selection["rows"]
    _csv(directory / "representative_outcomes.csv", ("id", "functional"),
         ({"id": row["id"], "functional": labels[row["id"]]} for row in rows))
    size = len(rows)
    positives = sum(labels[row["id"]] for row in rows)
    budget = protocol["budget_per_policy"]
    law = hypergeom(size, positives, budget)
    quantile = int(law.ppf(protocol["random_upper_quantile"]))
    model_hits = readout["policies"]["model"]["hits"]
    neighbor_hits = readout["policies"]["nearest"]["hits"]
    return {"status": "retrospective_complete", "pool_counts": selection["counts"], "policies": readout["policies"],
            "eligible_representatives": size, "functional_representatives": positives,
            "model_minus_nearest_hits": model_hits - neighbor_hits,
            "model_nearest_overlap": len(set(selection["arms"]["model"]) & set(selection["arms"]["nearest"])),
            "unique_specimens_in_three_arms": len(returned),
            "uniform_random": {"expected_hits": float(law.mean()), "upper_95pct_hits": quantile,
                               "central_95pct_hit_range": [int(law.ppf(0.025)), int(law.ppf(0.975))],
                               "probability_at_least_model_hits": float(law.sf(model_hits - 1))},
            "meets_practical_hurdle": bool(model_hits - neighbor_hits >= protocol["min_additional_hits_vs_nearest"]
                                           and model_hits > quantile)}


def backtest(output, model_path, archive_path):
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"Preserving existing study: {output}")
    context = _context(model_path, archive_path)
    cohorts = {
        "p1_holdout": ([(identity, sequence) for identity, sequence in context.p1 if sequence not in context.train],
                       context.train, _FASTA_MEMBER),
        "natural_transfer": (context.natural, {sequence for _, sequence in context.p1}, _NATURAL),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as directory:
        staged = Path(directory) / "study"
        staged.mkdir()
        (staged / "protocol.json").write_bytes(context.protocol_bytes)
        frozen = {}
        for cohort, (records, exclude, _) in cohorts.items():
            selection = context.select(records, exclude)
            frozen[cohort] = selection
            destination = staged / cohort
            destination.mkdir()
            _csv(destination / "frozen_representatives.csv", ("id", "model_score", "nearest_score", "nearest_training_identity", "component_size"), selection["rows"])
            if selection["status"] == "selected":
                write_panel(destination / "panel", selection, context.protocol, context.provenance(cohort, records),
                            assay_id=_ASSAY, positive_rule=_POSITIVE)
        results = {}
        for cohort, (_, _, member) in cohorts.items():
            selection = frozen[cohort]
            results[cohort] = (_retrospective_readout(staged / cohort, selection, _outcomes(context.data, member), context.protocol)
                               if selection["status"] == "selected" else {"status": "insufficient_pool", "pool_counts": selection["counts"]})
        primary = results["p1_holdout"]
        summary = {"study_id": context.protocol["study_id"], "protocol_sha256": _PROTOCOL_DIGEST,
                   "budget_per_policy": context.protocol["budget_per_policy"], "cohorts": results,
                   "decision": ("advance_to_prospective_comparison" if primary.get("meets_practical_hurdle") else
                                "insufficient_primary_pool" if primary["status"] == "insufficient_pool" else "do_not_recommend_model_first"),
                   "interpretation": "The primary P1 result controls the decision. Natural homologs test transfer within the same published assay, not independent laboratory replication. Random hit ranges describe uniform selections from each finite representative pool, not uncertainty in future assays or a statistical test versus nearest neighbors.",
                   "biological_status": "Retrospective labels only; prospective measurements have not been collected."}
        save_json(staged / "summary.json", summary)
        staged.rename(output)
    return summary


def plan_panel(output, model_path, archive_path, input_path, assay_id, positive_rule):
    if Path(output).exists():
        raise FileExistsError(f"Preserving existing panel: {output}")
    context = _context(model_path, archive_path)
    if input_path is None:
        records = _inputs(context.data, _UNMEASURED)
        cohort = "published_unmeasured"
    else:
        records = list(islice(_screen_inputs(input_path, "aligned_sequence"), context.protocol["max_pool_size"] + 1))
        cohort = "user_supplied_unmeasured"
    exclude = {sequence for _, sequence in context.natural + context.p1}
    selection = context.select(records, exclude)
    if selection["status"] != "selected":
        raise ValueError(f"Cannot fill the frozen equal-budget panel: {selection['counts']}")
    return write_panel(output, selection, context.protocol, context.provenance(cohort, records),
                       assay_id=assay_id, positive_rule=positive_rule)
