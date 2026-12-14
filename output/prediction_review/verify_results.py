"""Independently check the local study portfolio against the saved observations."""

from collections import defaultdict
import csv
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import bootstrap
from sklearn.metrics import brier_score_loss, root_mean_squared_error

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from proteinwork.evaluation import Columns, evaluate_predictions


def check_publications(rows, measured, predicted, mean):
    groups = defaultdict(list)
    for index, row in enumerate(rows):
        document, = json.loads(row["document_ids"])
        groups[document].append(index)
    indices = list(groups.values())

    def gain(draw):
        sample = [i for group in draw for i in indices[group]]
        baseline = np.sqrt(np.mean((measured[sample] - mean) ** 2))
        model = np.sqrt(np.mean((measured[sample] - predicted[sample]) ** 2))
        return baseline - model

    result = bootstrap((np.arange(len(indices)),), gain, method="percentile", n_resamples=8000,
                       rng=np.random.default_rng(756), vectorized=False)
    print("Publication clusters", len(indices), result.confidence_interval)


def check_study(study, model):
    source = ROOT / "models" / model / "split.csv.gz"
    columns = Columns(**study["columns"])
    repeat = evaluate_predictions(source, task=study["task"], columns=columns, draws=8000, seed=756)
    if repeat["file_sha256"] != study["file_sha256"]:
        raise ValueError("Source bytes differ from the original report")
    with gzip.open(source, "rt", encoding="utf-8") as stream:
        table = list(csv.DictReader(stream))
    mean = np.mean([float(r[columns.observed]) for r in table if r[columns.split] == "train"])
    test = [r for r in table if r[columns.split] == "test"]
    metric = brier_score_loss if study["task"] == "binary" else root_mean_squared_error
    results = [study["overall"], *study["cohorts"]]
    for result, alt in zip(results, [repeat["overall"], *repeat["cohorts"]], strict=True):
        rows = [r for r in test if "source_label" not in result or r[columns.cohort] == result["source_label"]]
        y = np.array([float(r[columns.observed]) for r in rows])
        prediction = np.array([float(r[columns.predicted]) for r in rows])
        np.testing.assert_allclose(
            [result["model_loss"], result["baseline_loss"]],
            [metric(y, prediction), metric(y, np.full_like(y, mean))], atol=1e-12, rtol=0)
        if result["direction"] != alt["direction"]:
            raise ValueError("The second run changed the interval classification")
        print(model, result.get("name", "overall"), len(rows), alt["interval_95"])
        if model == "ca2-pki" and result.get("source_label") == "True":
            check_publications(rows, y, prediction, mean)
    return 2 * len(results)


if __name__ == "__main__":
    studies = json.loads(Path(__file__).with_name("report.json").read_bytes())["studies"]
    models = ("ca2-pki", "cm-function", "esol")
    count = sum(check_study(s, m) for s, m in zip(studies, models, strict=True))
    print("Verified metric values", count)
