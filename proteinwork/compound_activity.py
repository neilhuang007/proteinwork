"""Fixed scaffold-holdout regressions for two measured small-molecule endpoints."""

import csv
import io
import math
import random
from collections import Counter
from collections.abc import Callable
from functools import partial
from statistics import median

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold


_CA2 = "ca2-pki"
_UNITS = {_CA2: "pKi (-log10(Ki / M))", "esol": "log10(mol/L)"}
_LABELS = {_CA2: "standard_value", "esol": "measured log solubility in mols per litre"}
_ELEMENTS = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
_PARAMS = Chem.SmilesParserParams()
_PARAMS.removeHs = False
_PARAMS.parseName = False
_PARAMS.allowCXSMILES = False
_MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
_DESCRIPTORS = ("MolWt", "MolLogP", "TPSA", "HBD", "HBA", "rotatable_bonds", "aromatic_heavy_atom_fraction")
_SEED = 2718


def _structure(value):
    if not isinstance(value, str) or not (text := value.strip()):
        raise ValueError("missing_smiles")
    if not text.isascii() or not text.isprintable() or any(c.isspace() for c in text):
        raise ValueError("invalid_smiles")
    if "." in text:
        raise ValueError("dot_disconnected_notation")
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(text, _PARAMS)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("invalid_smiles")
    atoms = list(mol.GetAtoms())
    if not any(a.GetAtomicNum() == 6 for a in atoms) or any(a.GetAtomicNum() not in _ELEMENTS for a in atoms):
        raise ValueError("unsupported_element_or_no_carbon")
    if any(a.GetNumRadicalElectrons() or a.GetAtomMapNum() or a.GetIsotope() for a in atoms):
        raise ValueError("radical_mapped_or_isotopic")
    if any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE,
                                  Chem.BondType.AROMATIC) for b in mol.GetBonds()):
        raise ValueError("unsupported_bond")
    smiles = Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
    with rdBase.BlockLogs():
        canonical = Chem.MolFromSmiles(smiles, _PARAMS)
    if canonical is None:
        raise ValueError("invalid_canonical_smiles")
    return smiles, canonical


def _features(task, mol):
    if task == _CA2:
        return list(_MORGAN.GetFingerprint(mol).GetOnBits())
    features = [Descriptors.MolWt(mol), Crippen.MolLogP(mol), rdMolDescriptors.CalcTPSA(mol),
                Lipinski.NumHDonors(mol), Lipinski.NumHAcceptors(mol), Lipinski.NumRotatableBonds(mol),
                sum(a.GetIsAromatic() for a in mol.GetAtoms()) / mol.GetNumHeavyAtoms()]
    if not all(map(math.isfinite, features)):
        raise ValueError("nonfinite_descriptor")
    return features


def _bits(features):
    return sum(1 << i for i in features)


def _linked_scaffolds(groups, compounds):
    from scipy.cluster.hierarchy import DisjointSet

    components = DisjointSet(groups)
    owner = {}
    for scaffold, features, *_ in compounds.values():
        fingerprint = _bits(features)
        components.merge(scaffold, owner.setdefault(fingerprint, scaffold))
    return components.subsets()


def _metrics(y, predictions):
    from scipy.stats import spearmanr

    if not y.size:
        return dict.fromkeys(("mae", "rmse", "r2", "spearman"))
    predictions = np.asarray(predictions)
    ranked = y.max() != y.min() and predictions.max() != predictions.min()
    error = y - predictions
    mse = float(np.mean(error ** 2))
    var = float(np.mean((y - y.mean()) ** 2))
    result = {"mae": float(np.mean(np.abs(error))), "rmse": math.sqrt(mse),
              "r2": 1 - mse / var if var > 0 and y.max() != y.min() else None,
              "spearman": float(spearmanr(y, predictions).statistic) if ranked else None}
    if not all(v is None or math.isfinite(v) for v in result.values()):
        raise ValueError("Endpoint exceeds numerical range for regression metrics")
    return result


def _publication_novel(records, train_mean):
    train = [r for r in records if r["split"] == "train"]
    documents = {d for r in train for d in r["document_ids"]}
    assays = {a for r in train for a in r["assay_ids"]}
    train_complete = all(r["source_provenance_complete"] for r in train)
    overlap = {"shared_document": 0, "shared_assay": 0, "exact_train_fingerprint": 0, "any_of_three": 0}
    novel = []
    for r in records:
        if r["split"] != "test":
            continue
        shared_doc = not documents.isdisjoint(r["document_ids"])
        shared_assay = not assays.isdisjoint(r["assay_ids"])
        exact = r["nearest_train_tanimoto"] == 1.0
        shared = shared_doc or shared_assay or exact
        overlap["shared_document"] += shared_doc
        overlap["shared_assay"] += shared_assay
        overlap["exact_train_fingerprint"] += exact
        overlap["any_of_three"] += shared
        r["publication_novel"] = train_complete and r["source_provenance_complete"] and not shared
        if r["publication_novel"]:
            novel.append(r)
    y = np.array([r["value"] for r in novel])
    return {"definition": "existing test compounds with complete provenance, no training document or assay, "
                          "and nearest training Morgan Tanimoto < 1.0",
            "warning": "Narrower retrospective subgroup; not a separate prospective cohort.",
            "n_test": len(novel), "n_documents": len({d for r in novel for d in r["document_ids"]}),
            "n_scaffolds": len({r["group"] for r in novel}), "test_overlap_counts": overlap,
            "train_provenance_complete": train_complete, "metrics": _metrics(y, [r["prediction"] for r in novel]),
            "train_mean_baseline": _metrics(y, train_mean),
            "nearest_train_baseline": _metrics(y, [r["nearest_train_prediction"] for r in novel])}


def fit_chem(task: str, data: bytes) -> tuple[dict, dict, list[dict]]:
    from scipy.sparse import csr_matrix
    from sklearn.linear_model import Ridge

    if task not in _UNITS:
        raise ValueError(f"Unknown chemistry task: {task}")
    ca2 = task == _CA2
    smi_col = "canonical_smiles" if ca2 else "smiles"
    id_col = "molecule_chembl_id" if ca2 else "Compound ID"
    label = _LABELS[task]
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""), strict=True)
    columns = reader.fieldnames or []
    required = {smi_col, label} | ({id_col, "activity_id", "assay_chembl_id", "document_chembl_id"} if ca2 else set())
    if not required.issubset(columns) or len(set(columns)) != len(columns):
        raise ValueError("Unexpected or duplicate CSV columns")
    exclusions = Counter()
    compounds = {}
    n_rows = 0
    for row in reader:
        n_rows += 1
        if None in row or None in row.values():
            exclusions["malformed_row"] += 1
            continue
        try:
            number = float(row[label])
            if not math.isfinite(number) or (ca2 and number <= 0):
                raise ValueError
        except ValueError:
            exclusions["invalid_label"] += 1
            continue
        try:
            smiles, mol = _structure(row[smi_col])
            if smiles not in compounds:
                group = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or "<acyclic>"
                compounds[smiles] = (group, _features(task, mol), [], set(), set(), set())
        except ValueError as exc:
            exclusions[str(exc)] += 1
            continue
        _, _, values, ids, docs, assays = compounds[smiles]
        if ca2:
            docs.add(row["document_chembl_id"].strip())
            assays.add(row["assay_chembl_id"].strip())
        values.append(9 - math.log10(number) if ca2 else number)
        if source_id := (row.get(id_col) or "").strip():
            ids.add(source_id)

    groups = sorted({entry[0] for entry in compounds.values()})
    if len(groups) < 2:
        raise ValueError("At least two supported Murcko scaffold groups are needed for holdout")
    components = _linked_scaffolds(groups, compounds) if ca2 else [{group} for group in groups]
    nominated = set(random.Random(_SEED).sample(groups, max(1, round(0.2 * len(groups)))))
    test_groups = {group for component in components if component <= nominated for group in component}
    if not test_groups:
        raise ValueError("No disjoint held-out scaffold component remains")
    component_ids = {group: min(component) for component in components for group in component}
    records, features = [], []
    heldout_fields = ({"nearest_train_tanimoto": None, "nearest_train_prediction": None} if ca2
                      else {"outside_train_range": None})
    for smiles, (group, feature, values, ids, docs, assays) in sorted(compounds.items()):
        features.append(feature)
        records.append({"id": min(ids) if ids else smiles, "smiles": smiles, "group": group,
                        "split": "test" if group in test_groups else "train", "n_measurements": len(values),
                        "value": float(median(values)), "prediction": None, "domain": None, **heldout_fields})
        if ca2:
            records[-1].update(split_component=component_ids[group], document_ids=sorted(docs - {""}), assay_ids=sorted(assays - {""}),
                               source_provenance_complete="" not in docs and "" not in assays, publication_novel=None)
    test = np.array([r["split"] == "test" for r in records])
    y = np.array([r["value"] for r in records])
    train_mean = float(y[~test].mean())
    payload = {"task": task, "units": _UNITS[task], "rdkit_version": rdBase.rdkitVersion,
               "score_meaning": "estimated human CA2 pKi (binding inhibition constant)" if ca2 else
                                "estimated measured aqueous log solubility", "alpha": 10.0 if ca2 else 1.0}
    train_labels = {}
    if ca2:
        for f, r in zip(features, records):
            if r["split"] == "train":
                train_labels.setdefault(_bits(f), r["value"])
        indices = [i for bits in features for i in bits]
        x = csr_matrix((np.ones(len(indices)), indices, np.cumsum([0] + list(map(len, features)))),
                       shape=(len(features), 2048))
        payload.update(feature_type="Morgan binary", radius=2, fp_size=2048, include_chirality=True,
                       train_fp_hex=[format(_bits(f), "x") for f, t in zip(features, test) if not t],
                       tanimoto_threshold=0.4)
    else:
        raw = np.array(features)
        training = raw[~test]
        mean, scale = training.mean(axis=0), training.std(axis=0)
        lo, hi = training.min(axis=0), training.max(axis=0)
        scale[(scale == 0) | (lo == hi)] = 1.0
        x = (raw - mean) / scale
        payload.update(feature_type="RDKit descriptors", descriptors=list(_DESCRIPTORS), mean=mean.tolist(),
                       scale=scale.tolist(), minimum=lo.tolist(), maximum=hi.tolist())
    model = Ridge(alpha=payload["alpha"], solver="lsqr" if ca2 else "svd", tol=1e-9)
    model.fit(x[~test], y[~test])
    pred = model.predict(x[test])
    payload.update(coef=model.coef_.tolist(), intercept=float(model.intercept_))
    domain_counts = {"in_domain": 0, "out_of_domain": 0}
    nearest_predictions = []
    for idx, score in zip(np.flatnonzero(test), pred):
        details, fp = _domain(task, payload, features[idx], train_labels)
        records[idx].update(prediction=float(score), **details)
        domain_counts[details["domain"]] += 1
        if ca2:
            records[idx]["nearest_train_prediction"] = train_labels[fp]
            nearest_predictions.append(train_labels[fp])
    report = {"task": task, "units": _UNITS[task], "n_rows": n_rows, "exclusions": dict(sorted(exclusions.items())),
              "n_merged": n_rows - sum(exclusions.values()) - len(records), "n_train": int((~test).sum()),
              "n_test": int(test.sum()), "train_groups": sorted(set(groups) - test_groups),
              "test_groups": sorted(test_groups), "seed": _SEED, "test_fraction_groups": 0.2,
              "aggregation": "median endpoint per canonical isomeric SMILES, after conversion to reported units",
              "split_rule": "sample max(1, round(0.2 * n_groups)) sorted achiral Murcko groups without replacement",
              "structure_policy": "single carbon-containing structure; preserve charge and stereo; exclude dot notation, "
                                  "unsupported elements/bonds, radicals, atom maps and isotopes; no salt stripping",
              "domain_rule": "nearest training Morgan Tanimoto >= 0.4" if ca2 else "within every train descriptor range",
              "test_domain_counts": domain_counts, "train_mean": train_mean, "metrics": _metrics(y[test], pred),
              "train_mean_baseline": _metrics(y[test], train_mean)}
    if ca2:
        report["split_rule"] += "; co-group scaffolds transitively by identical model fingerprints; hold out a component only if all its scaffolds were nominated, otherwise train on the entire component"
        report["fingerprint_linkage"] = {"components": len(components), "nominated_scaffolds": len(nominated),
                                         "scaffolds_reassigned_to_train": len(nominated - test_groups)}
        report["publication_novel_subset"] = _publication_novel(records, train_mean)
        if report["publication_novel_subset"]["test_overlap_counts"]["exact_train_fingerprint"]:
            raise RuntimeError("CA2 training and held-out fingerprints overlap")
        report["nearest_train_baseline"] = _metrics(y[test], nearest_predictions)
        report["nearest_train_rule"] = "highest Morgan Tanimoto; ties use lexicographically first training canonical SMILES"
    return payload, report, records


def prepare_chem(task: str, payload: dict) -> Callable[[str], dict]:
    """Prepare once per model and reuse the returned single-SMILES scorer."""
    if task not in _UNITS or payload.get("task") != task:
        raise ValueError("Unknown task or mismatched chemistry payload")
    if payload.get("rdkit_version") != rdBase.rdkitVersion:
        raise ValueError(f"Incompatible RDKit version: model requires {payload.get('rdkit_version')!r}, "
                         f"installed {rdBase.rdkitVersion!r}")
    train_bits = dict.fromkeys(int(h, 16) for h in payload["train_fp_hex"]) if task == _CA2 else None
    return partial(_predict, task, payload, train_bits)


def predict_chem(task: str, payload: dict, value: str) -> dict:
    return prepare_chem(task, payload)(value)


def _domain(task, payload, feature, train_bits):
    match = None
    if task == _CA2:
        bits = _bits(feature)
        if bits in train_bits:
            nearest, match = 1.0, bits
        else:
            nearest = -1.0
            for fp in train_bits:
                similarity = (bits & fp).bit_count() / (bits | fp).bit_count()
                if similarity > nearest:
                    nearest, match = similarity, fp
        inside = nearest >= payload["tanimoto_threshold"]
        details = {"nearest_train_tanimoto": nearest}
    else:
        out = [name for name, x, lo, hi in zip(payload["descriptors"], feature, payload["minimum"], payload["maximum"])
               if x < lo or x > hi]
        inside = not out
        details = {"outside_train_range": out}
    return {"domain": "in_domain" if inside else "out_of_domain", **details}, match


def _predict(task, payload, train_bits, value):
    try:
        smiles, mol = _structure(value)
        feature = _features(task, mol)
    except ValueError as exc:
        return {"score": None, "domain": "unsupported", "reason": str(exc), "units": _UNITS[task]}
    details, _ = _domain(task, payload, feature, train_bits)
    if task == _CA2:
        score = payload["intercept"] + sum(payload["coef"][i] for i in feature)
    else:
        standardized = (np.array(feature) - payload["mean"]) / payload["scale"]
        score = payload["intercept"] + np.dot(standardized, payload["coef"])
    return {"smiles": smiles, "score": float(score), "units": _UNITS[task], **details}
