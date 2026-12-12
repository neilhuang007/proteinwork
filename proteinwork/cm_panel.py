"""Freeze and evaluate blinded CM growth-complementation panels."""

from __future__ import annotations

import csv
import io
import json
import math
import os
import secrets
from collections.abc import Iterable, Mapping
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from .validation import read_json


_SCHEMA = "cm_blinded_panel_v1"
_ARMS = ("model", "nearest", "random")
_KEY_FIELDS = (
    "blind_id", "candidate_id", "aligned_sequence", "model_score", "nearest_score",
    "nearest_training_identity", "component_size",
    *(field for arm in _ARMS for field in (f"in_{arm}", f"{arm}_rank")),
)
_WORKSHEET_FIELDS = ("blind_id", "assay_id", "functional")


def _required_text(value: object, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field} must be a nonempty string")
    return value


def _budget(protocol: dict) -> int:
    budget = protocol.get("budget_per_policy")
    if type(budget) is not int or budget < 1:
        raise ValueError("protocol budget_per_policy must be a positive integer")
    return budget


def _overlap(arms: dict[str, set[str]]) -> dict[str, int]:
    model, nearest, random = (arms[arm] for arm in _ARMS)
    return {
        "union": len(model | nearest | random),
        "model_nearest": len(model & nearest),
        "model_random": len(model & random),
        "nearest_random": len(nearest & random),
        "all_three": len(model & nearest & random),
    }


def _csv_bytes(fields: tuple[str, ...], rows: Iterable[dict]) -> bytes:
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def _read_rows(stream, fields: tuple[str, ...], source: str) -> Iterable[dict]:
    try:
        reader = csv.reader(stream, strict=True)
        if tuple(next(reader, ())) != fields:
            raise ValueError(f"{source} columns must be {','.join(fields)}")
        for line, row in enumerate(reader, start=2):
            if len(row) != len(fields):
                raise ValueError(f"{source} record {line} does not match its columns")
            yield dict(zip(fields, row))
    except csv.Error as error:
        raise ValueError(f"Invalid CSV in {source}: {error}") from error


def _metadata_digest(metadata: dict) -> str:
    data = json.dumps(metadata, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256(data.encode("utf-8")).hexdigest()


def _assessor_instructions(metadata):
    return {"assay_id": metadata["assay_id"], "positive_rule": metadata["positive_rule"],
            "outcomes": {"1": "Meets the frozen positive rule", "0": "Measured; does not meet the rule",
                         "blank": "Missing, uninterpretable or not measured under the agreed conditions"},
            "return": "Keep blind_id and assay_id unchanged. Supply one call per coded specimen. Do not open the coordinator key."}


def write_panel(directory, selection: dict, protocol: dict, provenance: dict, *,
                assay_id: str, positive_rule: str) -> dict:
    """Reserve a new panel directory and publish its ready manifest last.

    Share ``assessor.json`` and ``worksheet.csv`` with the outcome assessor. The coordinator key
    contains the sequence, scores and policy assignments and must be kept separate.
    Digests detect changes to the frozen files; they are not signatures against a
    party able to replace both the files and their digests.
    """
    target = Path(directory)
    if os.path.lexists(target):
        raise FileExistsError(f"Refusing to overwrite existing CM panel path: {target}")
    assay_id = _required_text(assay_id, "assay_id")
    positive_rule = _required_text(positive_rule, "positive_rule")
    if not isinstance(protocol, dict) or not isinstance(provenance, dict):
        raise ValueError("protocol and provenance must be JSON objects")
    budget = _budget(protocol)
    if selection.get("status") != "selected":
        raise ValueError("Cannot freeze a CM panel without selected policies")
    counts = selection.get("counts")
    if not isinstance(counts, dict):
        raise ValueError("selection counts must be a JSON object")
    arms = selection.get("arms")
    if not isinstance(arms, Mapping) or set(arms) != set(_ARMS):
        raise ValueError("selection must supply exactly model, nearest and random policies")

    ranks = {}
    for arm in _ARMS:
        ids = arms[arm]
        if not isinstance(ids, (list, tuple)) or len(ids) != budget:
            raise ValueError(f"{arm} policy must select exactly {budget} ordered candidate IDs")
        ranks[arm] = {_required_text(candidate, "candidate ID"): rank
                      for rank, candidate in enumerate(ids, start=1)}
        if len(ranks[arm]) != budget:
            raise ValueError(f"{arm} policy has duplicate candidate IDs")
    sets = {arm: set(ranks[arm]) for arm in _ARMS}
    union = set().union(*sets.values())

    candidates = {}
    for row in selection["rows"]:
        candidate = _required_text(row.get("id"), "candidate ID")
        if candidate not in union:
            continue
        if candidate in candidates:
            raise ValueError(f"Duplicate selected candidate ID: {candidate}")
        sequence = _required_text(row.get("sequence"), "aligned sequence")
        part = {"candidate_id": candidate, "aligned_sequence": sequence}
        for field in ("model_score", "nearest_score", "nearest_training_identity"):
            value = row.get(field)
            if type(value) not in (int, float) or not math.isfinite(value):
                raise ValueError(f"{field} must be a finite number")
            part[field] = value
        size = row.get("component_size")
        if type(size) is not int or size < 1:
            raise ValueError("component_size must be a positive integer")
        part["component_size"] = size
        candidates[candidate] = part
    if candidates.keys() != union:
        raise ValueError("Selected candidate ID missing from selection rows")
    if len({row["aligned_sequence"] for row in candidates.values()}) != len(union):
        raise ValueError("Selected candidates must have distinct aligned sequences")

    key_rows = []
    blind_ids = set()
    for candidate, part in candidates.items():
        blind_id = secrets.token_hex(16)
        while blind_id in blind_ids:
            blind_id = secrets.token_hex(16)
        blind_ids.add(blind_id)
        row = {"blind_id": blind_id, **part}
        for arm in _ARMS:
            rank = ranks[arm].get(candidate)
            row[f"in_{arm}"] = int(rank is not None)
            row[f"{arm}_rank"] = rank if rank is not None else ""
        key_rows.append(row)
    secrets.SystemRandom().shuffle(key_rows)
    key_data = _csv_bytes(_KEY_FIELDS, key_rows)
    worksheet_data = _csv_bytes(_WORKSHEET_FIELDS, (
        {"blind_id": row["blind_id"], "assay_id": assay_id, "functional": ""}
        for row in key_rows
    ))
    metadata = {
        "schema": _SCHEMA,
        "status": "pending_measurements",
        "protocol": protocol,
        "provenance": provenance,
        "assay_id": assay_id,
        "positive_rule": positive_rule,
        "counts": counts,
        "overlap": _overlap(sets),
        "coordinator_key_sha256": sha256(key_data).hexdigest(),
    }
    metadata["metadata_sha256"] = _metadata_digest(metadata)
    panel_data = json.dumps(metadata, indent=2, allow_nan=False) + "\n"
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".cm-panel-", dir=target.parent) as staging:
        staged = Path(staging)
        (staged / "panel.json").write_bytes(panel_data.encode("utf-8"))
        (staged / "coordinator_key.csv").write_bytes(key_data)
        (staged / "worksheet.csv").write_bytes(worksheet_data)
        (staged / "assessor.json").write_text(json.dumps(_assessor_instructions(metadata), indent=2) + "\n", encoding="utf-8")
        target.mkdir()
        for filename in ("coordinator_key.csv", "worksheet.csv", "assessor.json", "panel.json"):
            (staged / filename).replace(target / filename)
    return json.loads(panel_data)


def _read_panel(directory: Path) -> tuple[dict, dict[str, set[str]]]:
    metadata = read_json(directory / "panel.json")
    if not isinstance(metadata, dict) or metadata.get("schema") != _SCHEMA:
        raise ValueError("Unsupported frozen CM panel schema")
    digest = metadata.pop("metadata_sha256", None)
    if _metadata_digest(metadata) != digest:
        raise ValueError("Frozen CM panel metadata SHA-256 mismatch")
    if (metadata.get("status") != "pending_measurements"
            or not all(isinstance(metadata.get(key), dict) for key in ("protocol", "provenance", "counts"))):
        raise ValueError("Invalid frozen CM panel metadata")
    _required_text(metadata.get("assay_id"), "assay_id")
    _required_text(metadata.get("positive_rule"), "positive_rule")
    instructions = read_json(directory / "assessor.json")
    if instructions != _assessor_instructions(metadata):
        raise ValueError("Assessor instructions differ from the frozen assay or positive calling rule")
    budget = _budget(metadata["protocol"])
    key_data = (directory / "coordinator_key.csv").read_bytes()
    if sha256(key_data).hexdigest() != metadata.get("coordinator_key_sha256"):
        raise ValueError("Frozen CM panel coordinator key SHA-256 mismatch")

    arms = {arm: set() for arm in _ARMS}
    ranks = {arm: set() for arm in _ARMS}
    blind_ids, candidates, sequences = set(), set(), set()
    stream = io.StringIO(key_data.decode("utf-8"), newline="")
    for row in _read_rows(stream, _KEY_FIELDS, "coordinator key"):
        blind_id = row["blind_id"]
        if len(blind_id) != 32 or any(c not in "0123456789abcdef" for c in blind_id):
            raise ValueError("Invalid blind ID in frozen coordinator key")
        candidate = _required_text(row["candidate_id"], "candidate ID")
        sequence = _required_text(row["aligned_sequence"], "aligned sequence")
        if blind_id in blind_ids or candidate in candidates or sequence in sequences:
            raise ValueError("Duplicate specimen in frozen coordinator key")
        blind_ids.add(blind_id)
        candidates.add(candidate)
        sequences.add(sequence)
        found_membership = False
        for arm in _ARMS:
            member, rank = row[f"in_{arm}"], row[f"{arm}_rank"]
            if (member, rank) == ("0", ""):
                continue
            if (member != "1" or not rank.isascii() or not rank.isdecimal()
                    or rank.startswith("0") or not 1 <= int(rank) <= budget or rank in ranks[arm]):
                raise ValueError("Invalid or duplicate policy membership rank in frozen coordinator key")
            found_membership = True
            arms[arm].add(blind_id)
            ranks[arm].add(rank)
        if not found_membership:
            raise ValueError("Frozen coordinator key lists a specimen outside all policies")
    if any(len(ranks[arm]) != budget for arm in _ARMS):
        raise ValueError("Frozen coordinator key disagrees with the budget or policy ranks")
    if _overlap(arms) != metadata.get("overlap"):
        raise ValueError("Frozen CM panel overlap disagrees with the coordinator key")
    return metadata, arms


def _measurement_rows(measurements) -> Iterable[Mapping]:
    if isinstance(measurements, (str, os.PathLike)):
        with Path(measurements).open(encoding="utf-8-sig", newline="") as stream:
            yield from _read_rows(stream, _WORKSHEET_FIELDS, "measurements")
    else:
        yield from measurements


def evaluate_panel(directory, measurements) -> dict:
    """Read a worksheet CSV path or iterable of row mappings; never impute outcomes.

    ``functional`` accepts CSV "0"/"1" (also integer 0/1 in mappings), or a blank
    (empty string or mapping None) for pending. Comparisons are observed differences,
    not tests against the retrospective finite-pool random quantile.
    """
    metadata, arms = _read_panel(Path(directory))
    expected = set().union(*arms.values())
    assay_id = metadata["assay_id"]
    seen, outcomes = set(), {}
    for row in _measurement_rows(measurements):
        if not isinstance(row, Mapping) or set(row) != set(_WORKSHEET_FIELDS):
            raise ValueError(f"Measurement rows must have exactly {','.join(_WORKSHEET_FIELDS)}")
        blind_id = row["blind_id"]
        if not isinstance(blind_id, str) or blind_id not in expected:
            raise ValueError(f"Unknown blind ID in measurements: {blind_id!r}")
        if blind_id in seen:
            raise ValueError(f"Duplicate blind ID in measurements: {blind_id}")
        seen.add(blind_id)
        if row["assay_id"] != assay_id:
            raise ValueError(f"Incorrect assay_id for blind ID {blind_id}")
        value = row["functional"]
        if isinstance(value, str) and value in ("0", "1"):
            outcomes[blind_id] = int(value)
        elif type(value) is int and value in (0, 1):
            outcomes[blind_id] = value
        elif value is not None and not (isinstance(value, str) and value == ""):
            raise ValueError(f"functional must be binary or blank for blind ID {blind_id}")

    result = {
        "status": "pending_measurements",
        "assay_id": assay_id,
        "positive_rule": metadata["positive_rule"],
        "study_id": metadata["protocol"]["study_id"],
        "cohort": metadata["provenance"]["cohort"],
        "coordinator_key_sha256": metadata["coordinator_key_sha256"],
        "measured": len(outcomes),
        "required": len(expected),
        "missing": len(expected) - len(outcomes),
        "overlap": metadata["overlap"],
    }
    if result["missing"]:
        return result

    def hits(specimens: set[str]) -> int:
        return sum(outcomes[specimen] for specimen in specimens)

    policies = {
        arm: {"hits": hits(specimens), "selected": len(specimens)}
        for arm, specimens in arms.items()
    }
    for policy in policies.values():
        policy["hit_rate"] = policy["hits"] / policy["selected"]
    comparisons = {}
    for comparator in ("nearest", "random"):
        model, other = arms["model"], arms[comparator]
        shared, model_only, comparator_only = model & other, model - other, other - model
        difference = policies["model"]["hits"] - policies[comparator]["hits"]
        comparisons[f"model_minus_{comparator}"] = {
            "hits_difference": difference,
            "hit_rate_difference": difference / policies["model"]["selected"],
            "paired_counts": {
                "shared": {"selected": len(shared), "hits": hits(shared)},
                "model_only": {"selected": len(model_only), "hits": hits(model_only)},
                "comparator_only": {"selected": len(comparator_only), "hits": hits(comparator_only)},
            },
        }
    return {**result, "status": "complete", "policies": policies, "comparisons": comparisons}
