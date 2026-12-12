"""Prediction comparisons operate on outcomes already collected."""

from contextlib import redirect_stderr, redirect_stdout
import gzip
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from proteinwork.__main__ import main
from proteinwork.evaluation import Columns, evaluate_predictions, evaluate_studies
from proteinwork.evaluation_report import render_report, write_report
from proteinwork.validation import digest


HEADER = "id,split,group,cohort,value,prediction,prior\n"
TRAIN = "a,train,a,,1,,\nb,train,b,,0,,\n"
TEST = "c,test,c,old,1,0.9,0.6\nd,test,c,old,0,0.1,0.2\ne,test,e,new,1,0.0,0.9\n"


class PredictionReviewTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / "scores.csv"
        self.path.write_text(HEADER + TRAIN + TEST, encoding="utf-8")

    def evaluate(self, task="binary", **kwargs):
        return evaluate_predictions(self.path, task=task, **kwargs)

    def test_training_only_baseline_and_brier_score(self):
        result = self.evaluate(columns=Columns(cohort="cohort"))
        self.assertEqual(result["training_mean"], 0.5)
        self.assertEqual(result["file_sha256"], digest(self.path))
        overall = result["overall"]
        self.assertEqual(overall["clusters"], 2)
        self.assertEqual(overall["largest_cluster"], 2)
        self.assertAlmostEqual(overall["model_loss"], 0.34)
        self.assertAlmostEqual(overall["gain"], -0.09)
        self.assertAlmostEqual(overall["equal_cluster_gain"], -0.255)
        np.testing.assert_allclose(overall["interval_95"], [-0.75, 0.24])
        self.assertEqual(overall["direction"], "uncertain")
        self.assertEqual([r["name"] for r in result["cohorts"]], ["new", "old"])
        self.assertIsNone(result["cohorts"][0]["interval_95"])

    def test_named_baseline_and_rmse(self):
        result = self.evaluate("regression", columns=Columns(baseline="prior"))
        self.assertAlmostEqual(result["overall"]["model_loss"], np.sqrt(0.34))
        self.assertAlmostEqual(result["overall"]["baseline_loss"], np.sqrt(0.07))
        self.assertEqual(result["metric"], "RMSE")

    def test_bootstrap_matches_literal_cluster_sampling(self):
        result = self.evaluate("regression", draws=251, seed=71)["overall"]
        # Each c draw contributes BOTH records. One e draw contributes one.
        indices = np.random.default_rng(71).integers(2, size=(251, 2))
        values = []
        for draw in indices:
            losses = [loss for group in draw for loss in ([0.01, 0.01] if group == 0 else [1.0])]
            values.append(0.5 - np.sqrt(np.mean(losses)))
        np.testing.assert_allclose(result["interval_95"], np.quantile(values, [0.025, 0.975]))

    def test_compression_and_reordering_leave_estimates_unchanged(self):
        expected = self.evaluate()["overall"]
        path = self.root / "scores.csv.gz"
        with gzip.open(path, "wt", encoding="utf-8-sig") as stream:
            stream.write(HEADER + "".join(reversed((TRAIN + TEST).splitlines(True))))
        self.assertEqual(evaluate_predictions(path, task="binary")["overall"], expected)

    def test_invalid_inputs_cannot_silently_improve_the_test_set(self):
        for bad in ("c,test,a,old,1,.9,.4", "a,test,c,new,1,.8,.4",
                    "c,validation,c,new,1,.5,.5", "c,test,g,,1,.1,.2",
                    "c,test,g,new,,,", "c,test,g,new,1,1.1,.2",
                    "c,test,g,new,1,.1,1e999", "c,test,g,new,0.2,.1,.2",
                    "c,test,g,new,0,nan,.2", "c,test,g,old,1,.1", ""):
            self.path.write_text(HEADER + TRAIN + bad, encoding="utf-8")
            with self.subTest(row=bad), self.assertRaises(ValueError):
                self.evaluate(columns=Columns(cohort="cohort", baseline="prior"))

    def test_no_prediction_alias_or_bad_control(self):
        for params in ({"columns": Columns(predicted="value")}, {"columns": Columns(cluster="missing")},
                       {"draws": 0}, {"seed": -1}, {"task": "auto"}):
            with self.subTest(params=params), self.assertRaises(ValueError):
                self.evaluate(**params)

    def test_html_escapes_labels_and_preserves_previous_results(self):
        result = self.evaluate(title="<b>Private</b>", columns=Columns(cohort="cohort"))
        result["cohorts"][0]["name"] = "<script>alert(1)</script>"
        html = render_report([result])
        self.assertIn("&lt;b&gt;Private&lt;/b&gt;", html)
        self.assertNotIn("<script>", html)
        self.assertNotIn(str(self.path), html)
        self.assertNotIn("http", html)
        output = self.root / "report"
        path = write_report([result], output)
        self.assertEqual(path.read_text(encoding="utf-8"), html)
        with self.assertRaises(ValueError):
            write_report([result], output)

    def test_cli_generates_both_reports(self):
        output = self.root / "review"
        command = ["proteinwork", "evaluate", str(self.path), "--task", "binary",
                   "--cohort", "cohort", "--output", str(output)]
        with patch("sys.argv", command), redirect_stdout(StringIO()), redirect_stderr(StringIO()):
            self.assertEqual(main(), 0)
            self.assertEqual(main(), 2)
        study = json.loads((output / "report.json").read_bytes())["studies"][0]
        self.assertEqual(study, self.evaluate(columns=Columns(cohort="cohort")))
        self.assertTrue((output / "report.html").is_file())

    def manifest(self, *studies, **overrides):
        path = self.root / "review.json"
        config = {"schema_version": 1, "studies": studies, **overrides}
        path.write_text(json.dumps(config), encoding="utf-8")
        return path

    def test_review_uses_relative_tables_and_preserves_each_metric(self):
        source = {"table": self.path.name, "sha256": digest(self.path)}
        config = self.manifest(
            {**source, "title": "Binary", "task": "binary", "columns": {"cohort": "cohort"},
             "cohort_title": "history", "labels": {"new": "New family", "old": "Known family"}},
            {**source, "title": "Numeric", "task": "regression", "columns": {"baseline": "prior"}},
            draws=300, seed=5,
        )
        output = self.root / "combined"
        command = ["proteinwork", "review", str(config), "--output", str(output)]
        with patch("sys.argv", command), redirect_stdout(StringIO()):
            self.assertEqual(main(), 0)
        first, second = json.loads((output / "report.json").read_bytes())["studies"]
        self.assertEqual(first["metric"], "Brier score")
        self.assertEqual(first["cohort_title"], "history")
        self.assertEqual([(r["source_label"], r["name"]) for r in first["cohorts"]],
                         [("new", "New family"), ("old", "Known family")])
        self.assertEqual(second, self.evaluate("regression", columns=Columns(baseline="prior"),
                                               title="Numeric", draws=300, seed=5))
        html = (output / "report.html").read_text(encoding="utf-8")
        self.assertIn("New family", html)
        self.assertNotIn(str(self.root), html)

    def test_review_refuses_ambiguous_or_incomplete_configuration(self):
        entry = {"table": self.path.name, "task": "binary", "title": "Trial"}
        grouped = {**entry, "columns": {"cohort": "cohort"}}
        for studies, overrides in (
            ([], {}), ([entry, entry], {}), ([entry], {"schema_version": True}),
            ([entry], {"draw": 120}), ([{**entry, "column": "value"}], {}),
            ([{**entry, "columns": {"predictions": "y"}}], {}),
            ([{**entry, "labels": {}}], {}),
            ([{**grouped, "labels": {"old": "Old"}}], {}),
            ([{**grouped, "labels": {"old": "A", "new": "A"}}], {}),
            ([{**grouped, "labels": {"old": "A", "new": "B", "other": "C"}}], {}),
        ):
            with self.subTest(studies=studies, overrides=overrides), self.assertRaises(ValueError):
                evaluate_studies(self.manifest(*studies, **overrides))

    def test_changed_second_table_leaves_no_partial_review(self):
        entry = {"table": self.path.name, "task": "binary", "title": "First"}
        config = self.manifest(entry, {**entry, "title": "Second", "sha256": "0" * 64})
        output = self.root / "incomplete"
        command = ["proteinwork", "review", str(config), "--output", str(output)]
        with patch("sys.argv", command), redirect_stderr(StringIO()) as error:
            self.assertEqual(main(), 2)
        self.assertIn("Study 2", error.getvalue())
        self.assertIn("SHA256", error.getvalue())
        self.assertFalse(output.exists())

    def test_html_preserves_labels_versions_and_original_column_names(self):
        study = self.evaluate(columns=Columns(cohort="cohort"))
        study["cohort_title"] = "Experiment"
        study["cohorts"][0]["name"] = "Group_A"
        study["cohorts"][1]["name"] = "Group A"
        html = render_report([study])
        for literal in ("Group_A", "Group A", "Proteinwork " + study["proteinwork_version"],
                        "NumPy " + study["numpy_version"], "<code>id</code>",
                        "<code>split</code>", "<code>cohort</code>"):
            self.assertIn(literal, html)
        study["cohorts"][0]["name"] = "All test records"
        self.assertIn("Cohort · All test records", render_report([study]))

    def test_corrupt_gzip_identifies_the_failing_study(self):
        path = self.root / "corrupt.csv.gz"
        path.write_bytes(gzip.compress(b"header")[:10] + b"\x07" * 12)
        config = self.manifest({"title": "Trial", "task": "binary", "table": path.name})
        with self.assertRaisesRegex(ValueError, "Study 1.*Malformed"):
            evaluate_studies(config)

    def test_default_manifest_controls_agree_with_python(self):
        config = self.manifest({"title": "Trial", "task": "binary", "table": self.path.name})
        self.assertEqual(evaluate_studies(config), [self.evaluate(title="Trial")])
