"""Paired cluster bootstrap and error summaries for fixed predictions."""

from typing import NamedTuple

import numpy as np


class Observation(NamedTuple):
    identifier: str
    group: str
    cohort: str | None
    observed: float
    predicted: float
    baseline: float | None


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


def summarize(rows, baseline, binary, draws, seed):
    groups = [r.group for r in rows]
    _, index, sizes = np.unique(groups, return_inverse=True, return_counts=True)
    y, predictions = np.array([(r.observed, r.predicted) for r in rows]).T
    squared = (y - predictions) ** 2
    if rows[0].baseline is not None:
        baseline = np.array([row.baseline for row in rows])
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
