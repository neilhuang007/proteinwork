"""A portable definition of the studies to show together in a review."""

from dataclasses import fields
from pathlib import Path

from ..validation import integer, keys, read_json
from .study import DEFAULT_DRAWS, DEFAULT_SEED, Columns, evaluate_predictions


_REQUIRED = {"title", "table", "task"}
_ALLOWED = _REQUIRED | {"columns", "labels", "cluster_title", "cohort_title", "sha256"}


def _text(value, name):
    if not isinstance(value, str) or not value.strip() or value != value.strip():
        raise ValueError(f"{name} must be nonempty text without surrounding whitespace")
    return value


def _evaluate(entry, root, draws, seed):
    keys(entry, _ALLOWED, _REQUIRED, "study")
    mapping = entry.get("columns", {})
    keys(mapping, {field.name for field in fields(Columns)}, set(), "columns")
    columns = Columns(**{key: _text(value, key) for key, value in mapping.items()})
    if columns.cohort is None and ("labels" in entry or "cohort_title" in entry):
        raise ValueError("Display labels require a cohort column")
    result = evaluate_predictions(
        root / _text(entry["table"], "table"), title=_text(entry["title"], "title"),
        task=entry["task"], columns=columns, draws=draws, seed=seed,
    )
    if "sha256" in entry and result["file_sha256"] != entry["sha256"]:
        raise ValueError("Prediction table differs from its pinned SHA256")
    for field in ("cluster_title", "cohort_title"):
        if field in entry:
            result[field] = _text(entry[field], field)
    if "labels" in entry:
        labels = entry["labels"]
        original = {row["name"] for row in result["cohorts"]}
        keys(labels, original, original, "cohort labels")
        for row in result["cohorts"]:
            row["source_label"] = row["name"]
            row["name"] = _text(labels[row["name"]], "cohort label")
        if len({row["name"] for row in result["cohorts"]}) != len(original):
            raise ValueError("Cohort display labels must be distinct")
    return result


def evaluate_studies(path: str | Path) -> list[dict]:
    """Evaluate a study list in display order, resolving tables relative to it."""
    path = Path(path)
    config = read_json(path)
    keys(config, {"schema_version", "draws", "seed", "studies"}, {"schema_version", "studies"}, "review")
    integer(config["schema_version"], "schema_version", 1, 1)
    entries = config["studies"]
    if not isinstance(entries, list) or not entries:
        raise ValueError("A review requires at least one study")
    draws, seed = config.get("draws", DEFAULT_DRAWS), config.get("seed", DEFAULT_SEED)
    results, titles = [], set()
    for index, entry in enumerate(entries, 1):
        try:
            result = _evaluate(entry, path.parent, draws, seed)
            if result["title"] in titles:
                raise ValueError("Study titles must be unique")
            titles.add(result["title"])
            results.append(result)
        except (ValueError, OSError) as error:
            raise ValueError(f"Study {index} failed. {error}") from error
    return results
