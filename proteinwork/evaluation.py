"""Evaluate existing predictions on grouped, held out measurements."""

from __future__ import annotations

from collections import defaultdict
import csv
from dataclasses import asdict, dataclass
import gzip
import math
from pathlib import Path

import numpy as np

from . import __version__
from .validation import digest, integer


@dataclass(frozen=True)
class Columns:
    """Column mapping for an existing prediction table."""

    observed: str = "value"
    predicted: str = "prediction"
    cluster: str = "group"
    cohort: str | None = None
    identifier: str = "id"
    split: str = "split"
    baseline: str | None = None

    def check(self, headers):
        names = [self.observed, self.predicted, self.cluster, self.identifier, self.split]
        if self.baseline is not None:
            names.append(self.baseline)
        if self.cohort is not None and self.cohort != self.cluster:
            names.append(self.cohort)
        if len(names) != len(set(names)) or not all(names):
            raise ValueError("Use distinct columns for identity, partition, group, outcome and prediction")
        if not headers or len(headers) != len(set(headers)):
            raise ValueError("Expected a CSV header with unique names")
        missing = set(names) - set(headers)
        if missing:
            raise ValueError(f"Missing columns {sorted(missing)}")


def _number(text, column, line):
    try:
        value = float(text)
    except ValueError:
        raise ValueError(f"Missing or invalid {column} on line {line}") from None
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite {column} on line {line}")
    return value


def _read(path, columns, task):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    identities, partitions, training, testing = set(), {}, [], []
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, strict=True)
        columns.check(rows.fieldnames)
        for row in rows:
            line = rows.line_num
            if None in row or None in row.values():
                raise ValueError(f"Malformed CSV on line {line}")
            identity, group, split = (row[key].strip() for key in
                                      (columns.identifier, columns.cluster, columns.split))
            if not identity or identity in identities:
                raise ValueError(f"Missing or repeated record ID on line {line}")
            identities.add(identity)
            if split not in {"train", "test"}:
                raise ValueError(f"Expected train or test on line {line}")
            if not group or partitions.setdefault(group, split) != split:
                raise ValueError(f"Missing cluster or cluster shared across splits on line {line}")
            y = _number(row[columns.observed], columns.observed, line)
            if task == "binary" and y not in (0, 1):
                raise ValueError(f"Expected a binary outcome on line {line}")
            if split == "train":
                training.append(y)
                continue
            cohort = row[columns.cohort].strip() if columns.cohort else None
            if cohort == "":
                raise ValueError(f"Missing test cohort on line {line}")
            prediction = _number(row[columns.predicted], columns.predicted, line)
            if task == "binary" and not 0 <= prediction <= 1:
                raise ValueError(f"Expected a probability on line {line}")
            comparator = None
            if columns.baseline:
                comparator = _number(row[columns.baseline], columns.baseline, line)
                if task == "binary" and not 0 <= comparator <= 1:
                    raise ValueError(f"Expected a baseline probability on line {line}")
            testing.append((identity, group, cohort, y, prediction, comparator))
    if not training or not testing:
        raise ValueError("Both train and test observations are required")
    # Keep group totals and random draws invariant to CSV row order.
    testing.sort()
    return training, testing


def _bootstrap(totals, gap, draws, rng):
    """Resample complete groups. Keep both losses paired in every replicate."""
    groups = len(totals)
    if groups == 1:
        return None
    # Bound the temporary array of group indices for large collections.
    batch = max(1, min(draws, 250_000 // groups))
    sample = np.empty(draws)
    for start in range(0, draws, batch):
        count = min(batch, draws - start)
        indices = rng.integers(groups, size=(count, groups))
        sample[start:start + count] = gap(totals[indices].sum(axis=1))
    return np.quantile(sample, [0.025, 0.975]).tolist()


def _summary(rows, baseline, binary, draws, seed):
    groups = [r[1] for r in rows]
    _, index, sizes = np.unique(groups, return_inverse=True, return_counts=True)
    y, predictions = np.array([(r[3], r[4]) for r in rows]).T
    squared = (y - predictions) ** 2
    if rows[0][5] is not None:
        baseline = np.array([row[5] for row in rows])
    comparison = (y - baseline) ** 2
    totals = np.column_stack([sizes, np.bincount(index, squared), np.bincount(index, comparison)])
    if not np.isfinite(totals).all():
        raise ValueError("Outcome scale exceeds supported numerical precision")

    def loss(sums, n):
        mean = sums / n
        return mean if binary else np.sqrt(mean)

    def gap(values):
        n, model_sum, baseline_sum = values.T
        return loss(baseline_sum, n) - loss(model_sum, n)

    combined = totals.sum(axis=0)
    equal = (totals / sizes[:, None]).sum(axis=0)
    interval = _bootstrap(totals, gap, draws, np.random.default_rng(seed))
    if interval is None:
        direction = "one_cluster"
    elif interval[0] > 0:
        direction = "model"
    elif interval[1] < 0:
        direction = "baseline"
    else:
        direction = "uncertain"
    return {
        "records": len(rows), "clusters": len(sizes), "largest_cluster": int(sizes.max()),
        "model_loss": float(loss(combined[1], combined[0])),
        "baseline_loss": float(loss(combined[2], combined[0])),
        "gain": float(gap(combined)), "interval_95": interval,
        "equal_cluster_gain": float(gap(equal)), "direction": direction,
    }


def evaluate_predictions(path: str | Path, *, task: str, columns: Columns = Columns(),
                         title: str = "Prediction study", draws: int = 4000, seed: int = 42) -> dict:
    """Compare test predictions to a baseline with a paired cluster bootstrap.

    Binary predictions must be probabilities. Regression inputs share one
    outcome scale. The cohort column is optional and only used on test rows.
    """
    if task not in {"binary", "regression"}:
        raise ValueError("Task must be binary or regression")
    integer(draws, "draws", 100, 100_000)
    integer(seed, "seed")
    path = Path(path)
    before = path.stat()
    try:
        training, testing = _read(path, columns, task)
    except (csv.Error, EOFError, UnicodeError) as error:
        raise ValueError("Malformed prediction table") from error
    file_hash = digest(path)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
        raise ValueError("Input changed during evaluation")
    try:
        baseline = math.fsum(value / len(training) for value in training)
    except OverflowError as error:
        raise ValueError("Training mean exceeds supported numerical precision") from error
    cohorts = defaultdict(list)
    if columns.cohort:
        for row in testing:
            cohorts[row[2]].append(row)

    def summarize(rows):
        try:
            with np.errstate(over="raise", invalid="raise"):
                return _summary(rows, baseline, task == "binary", draws, seed)
        except FloatingPointError as error:
            raise ValueError("Values exceed supported numerical precision") from error

    return {
        "schema_version": 1, "proteinwork_version": __version__, "numpy_version": np.__version__,
        "title": title, "file_sha256": file_hash, "task": task,
        "metric": "Brier score" if task == "binary" else "RMSE",
        "columns": asdict(columns), "training_records": len(training),
        "training_mean": baseline, "bootstrap_draws": draws, "seed": seed,
        "overall": summarize(testing),
        "cohorts": [{"name": name, **summarize(rows)} for name, rows in sorted(cohorts.items())],
    }
