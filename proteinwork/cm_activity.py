"""Offline classifier for the CM P1 binary growth-complementation benchmark."""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable
from hashlib import sha256
from io import BytesIO
from math import exp, fsum
from zipfile import BadZipFile, ZipFile


_ALPHABET = "ACDEFGHIKLMNPQRSTVWY-"
_SYMBOL_INDEX = {symbol: index for index, symbol in enumerate(_ALPHABET)}
_ALIGNMENT_LENGTH = 96
_RECORD_COUNT = 1003
_FASTA_MEMBER = "Chorismate_Mutase/P1_sample_CM.faa"
_LABEL_MEMBER = "Chorismate_Mutase/P1_sample_exp.txt"
_SCHEMA = "cm_p1_activity_v1"
_SEED = 2718
_TEST_FRACTION = 0.2
_GROUP_IDENTITY = 0.8
_MIN_DOMAIN_IDENTITY = 0.4
_CLASS_THRESHOLD = 0.5
_SCORE_MEANING = (
    "Logistic model estimate of label 1 (growth complementation) in the CM P1 assay. "
    "It is not an enzyme activity measurement, externally calibrated probability, "
    "or prediction for other assays or proteins."
)
_IDENTITY_MEANING = (
    "Identical non-gap residues divided by alignment columns with at least one non-gap residue."
)
_DOMAIN_RULE = (
    "Extrapolation if nearest training identity is <0.4 or the exact 96-column gap mask "
    "does not occur in training. Extrapolative scores are unvalidated. Invalid alignments "
    "are not scored. Passing the check does not verify biological family or alignment provenance."
)


def _valid_alignment(value: str) -> bool:
    return (
        isinstance(value, str)
        and len(value) == _ALIGNMENT_LENGTH
        and set(value) <= _SYMBOL_INDEX.keys()
        and value != "-" * _ALIGNMENT_LENGTH
    )


def _read_p1(data: bytes) -> tuple[list[str], list[str], list[int], dict]:
    try:
        with ZipFile(BytesIO(data)) as archive:
            names = Counter(archive.namelist())
            if any(names[name] != 1 for name in (_FASTA_MEMBER, _LABEL_MEMBER)):
                raise ValueError("CM P1 ZIP must contain exactly one copy of each required member")
            fasta_data = archive.read(_FASTA_MEMBER)
            label_data = archive.read(_LABEL_MEMBER)
        fasta_lines = fasta_data.decode("ascii").splitlines()
        label_lines = label_data.decode("ascii").splitlines()
    except (BadZipFile, UnicodeDecodeError) as error:
        raise ValueError("CM P1 input must be a valid ZIP with ASCII FASTA and labels") from error

    entries: list[list[str]] = []
    for line in fasta_lines:
        if line.startswith(">"):
            entries.append([line[1:]])
        elif line:
            if not entries:
                raise ValueError("CM P1 FASTA has sequence data before its first header")
            entries[-1].append(line)

    if len(entries) != _RECORD_COUNT or len(label_lines) != _RECORD_COUNT:
        raise ValueError(f"CM P1 requires exactly {_RECORD_COUNT} sequences and assay labels")
    ids, sequences, labels = [], [], []
    assay_labels = {"-1.0": 0, "1.0": 1}
    header_labels = {0: "functional_false", 1: "functional_true"}
    for row, (entry, label_text) in enumerate(zip(entries, label_lines), start=1):
        row_id = f"sequence_{row}"
        if label_text not in assay_labels:
            raise ValueError(f"CM P1 assay label must be -1.0 or 1.0 at row {row}")
        label = assay_labels[label_text]
        if entry[0].split() != [row_id, header_labels[label]]:
            raise ValueError(f"CM P1 header order or binary label disagrees at row {row}")
        sequence = "".join(entry[1:])
        if not _valid_alignment(sequence):
            raise ValueError(f"Invalid CM P1 aligned amino acid sequence at row {row}")
        ids.append(row_id)
        sequences.append(sequence)
        labels.append(label)
    if len(set(sequences)) != _RECORD_COUNT:
        raise ValueError("CM P1 aligned sequences must be unique")

    provenance = {
        "assay": "CM P1 binary growth complementation",
        "archive": "Chorismate_Mutase.zip",
        "archive_sha256": sha256(data).hexdigest(),
        "members_sha256": {
            _FASTA_MEMBER: sha256(fasta_data).hexdigest(),
            _LABEL_MEMBER: sha256(label_data).hexdigest(),
        },
        "label_mapping": assay_labels,
        "label_validation": "FASTA IDs and binary header labels checked against experiment row order",
    }
    return ids, sequences, labels, provenance


def _gap_mask(sequence: str) -> tuple[int, ...]:
    return tuple(column for column, symbol in enumerate(sequence) if symbol == "-")


def _domain(nearest_identity: float, supported_gap_mask: bool) -> tuple[str, list[str]]:
    reasons = []
    if nearest_identity < _MIN_DOMAIN_IDENTITY:
        reasons.append("low_nearest_training_identity")
    if not supported_gap_mask:
        reasons.append("unseen_training_gap_pattern")
    return ("extrapolation" if reasons else "in_domain"), reasons


def _score(payload: dict, sequence: str) -> float:
    logit = payload["intercept"] + fsum(
        weights[_SYMBOL_INDEX[symbol]] for weights, symbol in zip(payload["weights"], sequence)
    )
    if logit >= 0:
        return 1.0 / (1.0 + exp(-logit))
    odds = exp(logit)
    return odds / (1.0 + odds)


def prepare_cm(payload: dict) -> Callable[[str], dict]:
    """Prepare a reusable CM P1 scorer, caching the training alignment and gap masks."""
    import numpy as np

    if payload.get("schema") != _SCHEMA:
        raise ValueError("Unsupported CM P1 model payload schema")
    training = np.frombuffer("".join(payload["training_sequences"]).encode("ascii"), dtype=np.uint8)
    training = training.reshape(-1, _ALIGNMENT_LENGTH)
    nongap = training != ord("-")
    gap_masks = {tuple(mask) for mask in payload["training_gap_masks"]}

    def score(value: str) -> dict:
        if not _valid_alignment(value):
            return {
                "score": None,
                "domain": "invalid_alignment",
                "nearest_training_identity": None,
                "domain_reasons": ["expected_96_aligned_uppercase_amino_acid_or_gap_columns"],
            }

        row = np.frombuffer(value.encode("ascii"), dtype=np.uint8)
        matches = np.count_nonzero((training == row) & nongap, axis=1)
        unions = np.count_nonzero(nongap | (row != ord("-")), axis=1)
        nearest = float((matches / unions).max())
        domain, reasons = _domain(nearest, _gap_mask(value) in gap_masks)
        return {
            "score": _score(payload, value),
            "domain": domain,
            "nearest_training_identity": nearest,
            "domain_reasons": reasons,
        }

    return score


def predict_cm(payload: dict, value: str) -> dict:
    """Score one pre-aligned CM P1 sequence from a JSON-round-tripped payload."""
    return prepare_cm(payload)(value)


def fit_cm(data: bytes) -> tuple[dict, dict, list[dict]]:
    """Fit the fixed CM P1 model and return its payload, held-out report, and split ledger."""
    import numpy as np
    import sklearn
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import (
        average_precision_score,
        balanced_accuracy_score,
        brier_score_loss,
        roc_auc_score,
    )

    ids, sequences, labels, provenance = _read_p1(data)
    n = len(sequences)
    alignment = np.frombuffer("".join(sequences).encode("ascii"), dtype=np.uint8).reshape(n, -1)
    nongap = alignment != ord("-")
    identities = np.empty((n, n), dtype=float)
    for i, row in enumerate(alignment):
        matches = np.count_nonzero((alignment[i:] == row) & nongap[i:], axis=1)
        unions = np.count_nonzero(nongap[i:] | nongap[i], axis=1)
        identities[i, i:] = identities[i:, i] = matches / unions

    group_count, groups = connected_components(csr_matrix(identities >= _GROUP_IDENTITY), directed=False)
    if group_count < 2:
        raise ValueError("CM P1 identity graph needs at least two components for a grouped split")
    group_order = np.random.default_rng(_SEED).permutation(group_count)
    prefix_sizes = np.cumsum(np.bincount(groups)[group_order])
    prefix_length = int(np.argmin(abs(prefix_sizes[:-1] - n * _TEST_FRACTION))) + 1
    test_mask = np.isin(groups, group_order[:prefix_length])
    test_rows = np.flatnonzero(test_mask)
    train_rows = np.flatnonzero(~test_mask)
    y = np.array(labels, dtype=np.int8)
    if np.unique(y[train_rows]).size != 2 or np.unique(y[test_rows]).size != 2:
        raise ValueError("Fixed CM P1 grouped split must contain both labels in both folds")
    nearest_test = identities[np.ix_(test_rows, train_rows)].max(axis=1)
    cross_fold_max_identity = float(nearest_test.max())
    if cross_fold_max_identity >= _GROUP_IDENTITY:
        raise RuntimeError("CM P1 split violates the cross-fold identity bound")

    training_sequences = [sequences[i] for i in train_rows]
    training_masks = {_gap_mask(sequence) for sequence in training_sequences}
    alphabet_size = len(_ALPHABET)
    symbol_lookup = np.zeros(256, dtype=int)
    symbol_lookup[list(_ALPHABET.encode("ascii"))] = np.arange(alphabet_size)
    one_hot_columns = symbol_lookup[alignment[train_rows]] + alphabet_size * np.arange(_ALIGNMENT_LENGTH)
    column_count = _ALIGNMENT_LENGTH * alphabet_size
    active_count = one_hot_columns.size
    features = csr_matrix(
        (np.ones(active_count), one_hot_columns.ravel(), np.arange(0, active_count + 1, _ALIGNMENT_LENGTH)),
        shape=(train_rows.size, column_count),
    )
    options = dict(C=0.1, l1_ratio=0.0, solver="lbfgs", random_state=_SEED, tol=1e-8, max_iter=1000)
    model = LogisticRegression(**options).fit(features, y[train_rows])
    model_spec = {
        "type": "logistic_regression",
        "features": "column-wise one-hot aligned residues and gaps only",
        "penalty": "l2",
        "seed": _SEED,
        **options,
        "sklearn_version": sklearn.__version__,
    }
    payload = {
        "schema": _SCHEMA,
        "model": model_spec,
        "provenance": provenance,
        "alignment_length": _ALIGNMENT_LENGTH,
        "alphabet": _ALPHABET,
        "score_meaning": _SCORE_MEANING,
        "domain_rule": _DOMAIN_RULE,
        "minimum_domain_identity": _MIN_DOMAIN_IDENTITY,
        "identity_definition": _IDENTITY_MEANING,
        "class_threshold": _CLASS_THRESHOLD,
        "intercept": float(model.intercept_[0]),
        "weights": model.coef_[0].reshape(_ALIGNMENT_LENGTH, alphabet_size).tolist(),
        "training_sequences": training_sequences,
        "training_gap_masks": [list(mask) for mask in sorted(training_masks)],
    }
    test_scores = np.array([_score(payload, sequences[i]) for i in test_rows])
    train_prevalence = float(y[train_rows].mean())
    y_test = y[test_rows]

    def metrics(scores: np.ndarray) -> dict:
        return {
            "auroc": float(roc_auc_score(y_test, scores)),
            "average_precision": float(average_precision_score(y_test, scores)),
            "brier": float(brier_score_loss(y_test, scores)),
            "balanced_accuracy": float(balanced_accuracy_score(y_test, scores >= _CLASS_THRESHOLD)),
        }

    def fold_summary(rows: np.ndarray) -> dict:
        counts = np.bincount(y[rows], minlength=2)
        return {
            "size": int(rows.size),
            "groups": int(np.unique(groups[rows]).size),
            "class_counts": {str(label): int(count) for label, count in enumerate(counts)},
        }

    test_predictions = {}
    for i, score, nearest in zip(test_rows, test_scores, nearest_test):
        nearest = float(nearest)
        domain, _ = _domain(nearest, _gap_mask(sequences[i]) in training_masks)
        test_predictions[i] = {
            "test_prediction": float(score),
            "test_domain": domain,
            "test_nearest_training_identity": nearest,
        }
    no_test_prediction = {key: None for key in next(iter(test_predictions.values()))}
    records = [
        {
            "id": row_id,
            "split": "test" if test_mask[i] else "train",
            "group": int(groups[i]),
            "label": labels[i],
            **test_predictions.get(i, no_test_prediction),
        }
        for i, row_id in enumerate(ids)
    ]
    report = {
        "schema": _SCHEMA,
        "provenance": provenance,
        "model": model_spec,
        "score_meaning": _SCORE_MEANING,
        "split": {
            "method": (
                "Connected components of the >=0.8 identity graph in FASTA row order. Permute components "
                "using NumPy default_rng(seed) and choose the non-empty test prefix closest to 20% of rows "
                "(shorter prefix on ties), leaving at least one train component. No labels used to split."
            ),
            "seed": _SEED,
            "target_test_fraction": _TEST_FRACTION,
            "group_identity_threshold": _GROUP_IDENTITY,
            "identity_definition": _IDENTITY_MEANING,
            "cross_fold_max_identity": cross_fold_max_identity,
            "total": fold_summary(np.arange(n)),
            "train": fold_summary(train_rows),
            "test": fold_summary(test_rows),
        },
        "heldout_metrics": metrics(test_scores),
        "train_prevalence_baseline": metrics(np.full(y_test.size, train_prevalence)),
        "train_prevalence": train_prevalence,
        "class_threshold": _CLASS_THRESHOLD,
        "metric_scope": "Both sets of metrics use all held-out rows, including extrapolation flags. The baseline scores every held-out row at the train positive class fraction. Balanced accuracy thresholds both at 0.5 (inclusive).",
        "domain_rule": _DOMAIN_RULE,
        "test_domain_counts": dict(Counter(row["test_domain"] for row in test_predictions.values())),
        "example_input": {"id": ids[test_rows[0]], "aligned_sequence": sequences[test_rows[0]]},
        "prediction_fields": {
            "score": _SCORE_MEANING,
            "domain": "in_domain, extrapolation, or invalid_alignment",
            "nearest_training_identity": "Maximum aligned identity to the train fold; null for invalid input",
            "domain_reasons": "Domain flag reason codes; empty if none",
        },
        "limitations": [
            "One fixed grouped holdout of the P1 sample; no external validation, calibration, or performance claim for other assays.",
            "The fixed position-wise additive model does not capture residue interactions or measure catalytic rates.",
            "Input must already be in the P1 alignment coordinate system; the model does not align or identify proteins.",
        ],
    }
    return payload, report, records
