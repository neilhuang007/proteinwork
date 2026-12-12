"""Guard repeated measurements against duplicate evidence and censored times."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import shutil

from proteinwork.comparison import compare_runs
from proteinwork.validation import digest, read_json, save_json


class ComparisonTests(unittest.TestCase):
    def make_run(self, root, name, *, seconds=10, passed=True, seeds=(1, 2, 3, 4), draws=512):
        directory = root / name
        # Exercise real verification, including the hashed checkpoint history.
        archive = Path(__file__).resolve().parents[1] / "output/week07/method_repeats_verified/repeat1_direct"
        shutil.copytree(archive, directory)
        manifest = read_json(directory / "manifest.json")
        manifest.update(fixture_id=name, elapsed_seconds=seconds, seeds=list(seeds),
                        first_time_to_accuracy_established=passed, budget_exceeded=not passed)
        manifest["sampling_parameters"]["draws"] = draws
        checkpoints = read_json(directory / "checkpoints.json")
        checkpoints["records"][0]["segment_seeds"] = list(seeds)
        manifest["sampler_metadata"]["checkpoint_segments"] = checkpoints["records"]
        profile = read_json(directory / "profile.json")
        profile["elapsed_before_final_manifest_seconds"] = seconds
        diagnostics = read_json(directory / "diagnostics.json")
        diagnostics["status"] = "accuracy_passed" if passed else "accuracy_not_reached"
        if not passed:
            diagnostics["checks"]["elapsed_budget"] = False
            manifest.update(status="exploratory_library", qualified_checkpoint_elapsed_seconds=None)
        for file, data in (("profile.json", profile), ("checkpoints.json", checkpoints),
                           ("diagnostics.json", diagnostics)):
            save_json(directory / file, data)
            manifest["artifacts"][file] = digest(directory / file)
        save_json(directory / "manifest.json", manifest)
        return directory

    def test_median_excludes_censored_runs_and_retains_failure(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            runs = [self.make_run(root, "a", seconds=10),
                    self.make_run(root, "b", seconds=20, seeds=(5, 6, 7, 8)),
                    self.make_run(root, "c", seconds=900, passed=False, seeds=(9, 10, 11, 12))]
            failed = root / "failed"
            failed.mkdir()
            save_json(failed / "failure.json", {"status": "execution_failed"})
            result = compare_runs([*runs, failed], root / "comparison.json")
            summary = result["repeated_measurements"][0]
            self.assertEqual(summary["median_qualified_seconds"], 15)
            self.assertEqual(summary["unqualified_runs"], 1)
            self.assertTrue(summary["disjoint_seeds_within_method"])
            self.assertEqual(result["failed_runs"], 1)
            self.assertNotIn("observed_time_ratio_to_fastest_direct", result["runs"][2])

    def test_duplicate_evidence_rejected_and_settings_kept_separate(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = self.make_run(root, "a")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                compare_runs([first, first], root / "duplicate.json")
            second = self.make_run(root, "b", draws=1024)
            result = compare_runs([first, second], root / "comparison.json")
            self.assertEqual(len(result["repeated_measurements"]), 2)

    def test_shared_seeds_are_flagged(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            result = compare_runs([self.make_run(root, "a"), self.make_run(root, "b")], root / "comparison.json")
            self.assertFalse(result["repeated_measurements"][0]["disjoint_seeds_within_method"])


if __name__ == "__main__":
    unittest.main()
