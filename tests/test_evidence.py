"""Regression checks on a small archived run, without a model or backend."""

from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from proteinwork.comparison import compare_runs
from proteinwork.evidence import verify_run
from proteinwork.planner import freeze_plan
from proteinwork.validation import digest, read_json, save_json


ARCHIVE = Path(__file__).resolve().parents[1] / "output/week07/method_repeats_verified"


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        workspace = TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.run = self.root / "run"
        shutil.copytree(ARCHIVE / "repeat1_direct", self.run)
        self.path = self.run / "manifest.json"
        self.manifest = read_json(self.path)

    def test_archived_run_retains_all_observations(self):
        result = verify_run(self.run)
        self.assertEqual(result["manifest_sha256"], digest(self.path))
        self.assertTrue(result["eligible_for_timing_comparison"])
        self.assertFalse(result["warmup_in_trace"])
        self.assertEqual(result["raw_observations"], 2048)
        self.assertEqual(result["draws_per_chain"], 512)
        self.assertEqual(len(result["adjacent_repeats_per_chain"]), 4)
        self.assertGreater(sum(result["adjacent_repeats_per_chain"]), 0)

    def test_missing_hashes_block_downstream_consumers(self):
        for key in list(self.manifest["artifacts"]):
            manifest = read_json(self.path)
            del manifest["artifacts"][key]
            save_json(self.path, manifest)
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "hashes"):
                verify_run(self.run)
            save_json(self.path, self.manifest)
        save_json(self.path, {**self.manifest, "artifacts": {}})
        with self.assertRaisesRegex(ValueError, "hashes"):
            compare_runs([self.run, ARCHIVE / "repeat2_direct"], self.root / "compare.json")
        with self.assertRaisesRegex(ValueError, "hashes"):
            freeze_plan([self.run], self.root / "plan.json")

    def test_completion_and_failure_are_mutually_exclusive(self):
        save_json(self.run / "failure.json", {"status": "execution_failed"})
        with self.assertRaisesRegex(ValueError, "failed"):
            verify_run(self.run)
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            compare_runs([self.run, ARCHIVE / "repeat2_direct"], self.root / "compare.json")

    def test_rehashed_malformed_traces_fail(self):
        path = self.run / "trace.npz"
        with np.load(path) as arrays:
            original = dict(arrays)
        invalid = {"states": original["states"].astype(float),
                   "energies": np.full((4, 512), np.inf),
                   "full_states": original["full_states"][:, :-1],
                   "initial_states": original["initial_states"][:1],
                   "sampler_event": np.zeros((4, 512), dtype=int),
                   "warmup_states": np.zeros((4, 0, 2), dtype=int)}
        for name, value in invalid.items():
            np.savez_compressed(path, **{**original, name: value})
            self.manifest["artifacts"]["trace.npz"] = digest(path)
            save_json(self.path, self.manifest)
            with self.subTest(member=name), self.assertRaises(ValueError):
                verify_run(self.run)

    def test_passing_status_requires_successful_checks_even_after_rehashing(self):
        path = self.run / "diagnostics.json"
        diagnostics = read_json(path)
        diagnostics["checks"]["energy_diagnostics"] = False
        save_json(path, diagnostics)
        self.manifest["artifacts"]["diagnostics.json"] = digest(path)
        save_json(self.path, self.manifest)
        with self.assertRaisesRegex(ValueError, "contradictory"):
            verify_run(self.run)

    def test_metadata_must_match_hashed_evidence(self):
        for key, value in (("raw_observations", 0), ("warmup_in_trace", True),
                           ("elapsed_seconds", 1), ("seeds", [1, 2, 3, 4])):
            save_json(self.path, {**self.manifest, key: value})
            with self.subTest(key=key), self.assertRaises(ValueError):
                verify_run(self.run)

    def test_reference_and_censored_runs_are_ineligible(self):
        for key, value in (("purpose", "reference"), ("budget_exceeded", True),
                           ("predeclared_checkpoint", False), ("first_time_to_accuracy_established", False)):
            save_json(self.path, {**self.manifest, key: value})
            with self.subTest(key=key):
                self.assertFalse(verify_run(self.run)["eligible_for_timing_comparison"])
                plan = freeze_plan([self.run], self.root / f"{key}.json")
                self.assertEqual(plan["choices"], {})

    def replace_document(self, name, document):
        save_json(self.run / name, document)
        self.manifest["artifacts"][name] = digest(self.run / name)
        save_json(self.path, self.manifest)

    def test_failed_diagnostic_cannot_disagree_with_a_passing_checkpoint(self):
        diagnostic = read_json(self.run / "diagnostics.json")
        diagnostic["status"] = "accuracy_not_reached"
        diagnostic["checks"]["energy_diagnostics"] = False
        self.replace_document("diagnostics.json", diagnostic)
        with self.assertRaisesRegex(ValueError, "contradict"):
            verify_run(self.run)

    def test_rehashed_checkpoints_must_pass_and_match_the_final_checks(self):
        history = read_json(self.run / "checkpoints.json")
        checks = history["records"][-1]["checks"]
        self.manifest["sampler_metadata"]["checkpoint_segments"] = history["records"]
        for value in (False, True):
            checks["additional_check"] = value
            self.replace_document("checkpoints.json", history)
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "contradict"):
                verify_run(self.run)

    def test_late_overrun_can_only_add_a_budget_failure(self):
        self.manifest.update(budget_exceeded=True, first_time_to_accuracy_established=False,
                             qualified_checkpoint_elapsed_seconds=None, budget_seconds=1,
                             status="exploratory_library")
        diagnostic = read_json(self.run / "diagnostics.json")
        diagnostic["status"] = "accuracy_not_reached"
        diagnostic["checks"]["elapsed_budget"] = False
        self.replace_document("diagnostics.json", diagnostic)
        self.assertFalse(verify_run(self.run)["eligible_for_timing_comparison"])
        history = read_json(self.run / "checkpoints.json")
        history["records"][-1]["checks"]["elapsed_budget"] = False
        self.manifest["sampler_metadata"]["checkpoint_segments"] = history["records"]
        self.replace_document("checkpoints.json", history)
        self.assertFalse(verify_run(self.run)["eligible_for_timing_comparison"])
        diagnostic["checks"]["energy_diagnostics"] = False
        self.replace_document("diagnostics.json", diagnostic)
        with self.assertRaisesRegex(ValueError, "contradict"):
            verify_run(self.run)
