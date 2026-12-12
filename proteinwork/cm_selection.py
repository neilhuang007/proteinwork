"""Label-blind candidate selection for the frozen CM decision study."""

from __future__ import annotations

from collections.abc import Iterable, Set
from numbers import Integral

import numpy as np

from .cm_activity import _ALIGNMENT_LENGTH, _SCHEMA, _domain, _gap_mask, _score, _valid_alignment


_GAP = ord("-")


def _alignment(sequences: Iterable[str]) -> np.ndarray:
    return np.frombuffer("".join(sequences).encode("ascii"), dtype=np.uint8).reshape(-1, _ALIGNMENT_LENGTH)


def _identities(row: np.ndarray, alignment: np.ndarray, nongap: np.ndarray) -> np.ndarray:
    matches = np.count_nonzero((alignment == row) & nongap, axis=1)
    unions = np.count_nonzero(nongap | (row != _GAP), axis=1)
    return matches / unions


def _components(alignment: np.ndarray, threshold: float) -> tuple[np.ndarray, list[int]]:
    """Traverse threshold components without building the pairwise graph."""
    nongap = alignment != _GAP
    unassigned = np.arange(len(alignment))
    components = np.empty_like(unassigned)
    sizes = []
    while unassigned.size:
        members = [int(unassigned[0])]
        unassigned = unassigned[1:]
        for member in members:
            if not unassigned.size:
                break
            neighbors = _identities(alignment[member], alignment[unassigned], nongap[unassigned]) >= threshold
            if neighbors.any():
                members.extend(unassigned[neighbors].tolist())
                unassigned = unassigned[~neighbors]
        components[members] = len(sizes)
        sizes.append(len(members))
    return components, sizes


def select_pool(
    records: Iterable[tuple[str, str]],
    payload: dict,
    training_labels: Iterable[int],
    excluded_sequences: Set[str],
    protocol: dict,
) -> dict:
    """Select frozen model, nearest-neighbor, and random arms without candidate outcomes.

    IDs are opaque; identical candidate sequences retain the lexicographically first ID.
    Returned representative rows are in lexicographic sequence order. Each rejected
    record is counted once, and all arms are empty if the pool cannot meet the budget.
    """
    if payload.get("schema") != _SCHEMA:
        raise ValueError("Unsupported CM P1 model payload schema")
    training_sequences = payload["training_sequences"]
    labels = tuple(training_labels)
    if (
        len(labels) != len(training_sequences)
        or any(isinstance(label, bool) or not isinstance(label, Integral) or label not in (0, 1) for label in labels)
        or set(labels) != {0, 1}
    ):
        raise ValueError("CM training labels must be binary integers in model training order with both classes present")

    counts = dict(
        input=0, known=0, duplicate=0, invalid=0, unsupported_domain=0, near_train=0,
        eligible=0, representatives=0,
    )
    known_training = set(training_sequences)
    seen_ids = set()
    canonical_ids = {}
    for identifier, sequence in records:
        counts["input"] += 1
        if counts["input"] > protocol["max_pool_size"]:
            raise ValueError("CM candidate pool exceeds max_pool_size")
        if not isinstance(identifier, str) or not identifier.strip():
            raise ValueError("CM candidate IDs must be nonempty strings")
        if identifier in seen_ids:
            raise ValueError(f"Duplicate CM candidate ID: {identifier!r}")
        seen_ids.add(identifier)
        if not isinstance(sequence, str):
            counts["invalid"] += 1
        elif sequence in known_training or sequence in excluded_sequences:
            counts["known"] += 1
        elif sequence in canonical_ids:
            counts["duplicate"] += 1
            canonical_ids[sequence] = min(canonical_ids[sequence], identifier)
        else:
            canonical_ids[sequence] = identifier

    threshold = protocol["identity_threshold"]
    training_alignment = _alignment(training_sequences)
    training_nongap = training_alignment != _GAP
    training_gap_masks = {tuple(mask) for mask in payload["training_gap_masks"]}
    positive = np.asarray(labels) == 1
    negative = ~positive
    eligible = []
    for sequence in sorted(canonical_ids):
        if not _valid_alignment(sequence):
            counts["invalid"] += 1
            continue
        row = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
        identities = _identities(row, training_alignment, training_nongap)
        nearest = float(identities.max())
        domain = _domain(nearest, _gap_mask(sequence) in training_gap_masks)[0]
        if domain != "in_domain":
            counts["unsupported_domain"] += 1
            continue
        if nearest >= threshold:
            counts["near_train"] += 1
            continue
        eligible.append({
            "id": canonical_ids[sequence],
            "sequence": sequence,
            "nearest_score": float(identities[positive].max() - identities[negative].max()),
            "nearest_training_identity": nearest,
        })

    counts["eligible"] = len(eligible)
    components, sizes = _components(_alignment(row["sequence"] for row in eligible), threshold)
    representative_seed, tie_seed, random_seed = np.random.SeedSequence(protocol["seed"]).spawn(3)
    chosen = {}
    for index in np.random.default_rng(representative_seed).permutation(len(eligible)).tolist():
        chosen.setdefault(int(components[index]), index)
    rows = [
        eligible[index] | {
            "model_score": _score(payload, eligible[index]["sequence"]),
            "component_size": sizes[components[index]],
        }
        for index in sorted(chosen.values())
    ]
    counts["representatives"] = len(rows)

    budget = protocol["budget_per_policy"]
    arms = {"model": [], "nearest": [], "random": []}
    if len(rows) < budget:
        return {"status": "insufficient_pool", "counts": counts, "rows": rows, "arms": arms}

    tie_order = np.random.default_rng(tie_seed).permutation(len(rows)).tolist()
    for arm, score_key in (("model", "model_score"), ("nearest", "nearest_score")):
        ordered = sorted(tie_order, key=lambda index: -rows[index][score_key])
        arms[arm] = [rows[index]["id"] for index in ordered[:budget]]
    random_order = np.random.default_rng(random_seed).permutation(len(rows)).tolist()
    arms["random"] = [rows[index]["id"] for index in random_order[:budget]]
    return {"status": "selected", "counts": counts, "rows": rows, "arms": arms}
