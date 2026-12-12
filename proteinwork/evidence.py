"""Read saved run evidence without importing a sampling backend."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from zipfile import BadZipFile

import numpy as np

from .validation import SourceDocument, digest, integer, positive, read_json


_REQUIRED = {
    "assay_worksheet.csv", "benchmark.json", "candidate_pool.csv", "candidates.csv",
    "candidates.fasta", "candidates_aligned.fasta", "checkpoints.json", "diagnostics.json",
    "encoding_resources.json", "evaluation.json", "position_map.csv", "profile.json",
    "report.md", "request.json", "rules.json", "selection.json", "trace.csv.gz", "trace.npz",
}


def run_seeds(manifest: dict) -> set[int]:
    """Include continuation streams, even when comparing different chain starts."""
    seeds = set(manifest["seeds"])
    for segment in manifest.get("sampler_metadata", {}).get("checkpoint_segments", []):
        seeds.update(segment["segment_seeds"])
    return seeds


@dataclass(frozen=True)
class RunEvidence:
    manifest: SourceDocument
    diagnostics: dict
    trace_summary: dict

    @property
    def timing_eligible(self) -> bool:
        m = self.manifest
        return (self.diagnostics["status"] == "accuracy_passed"
                and m.get("purpose", "candidate_library") == "candidate_library"
                and m["sampling_parameters"].get("checkpoint_policy") == "first_qualified"
                and m.get("predeclared_checkpoint") is True
                and m.get("first_time_to_accuracy_established") is True
                and m["budget_exceeded"] is False
                and m["elapsed_seconds"] <= m["budget_seconds"])


def _trace_summary(path, manifest):
    chains = len(manifest["seeds"])
    draws = integer(manifest["sampler_metadata"]["draws_per_chain"], "draws", 1)
    if chains == 0 or integer(manifest["raw_observations"], "observations", 1) != chains * draws:
        raise ValueError("Trace observation count disagrees with chains and draws")
    with np.load(path, allow_pickle=False) as trace:
        # Each NPZ lookup decompresses the member. Read each once and release
        # the reduced states before loading the larger full states.
        states = trace["states"]
        if (states.ndim != 3 or states.shape[:2] != (chains, draws)
                or states.dtype.kind not in "iu"):
            raise ValueError("Invalid trace states")
        width = states.shape[2]
        repeats = np.count_nonzero(np.all(states[:, 1:] == states[:, :-1], axis=2), axis=1)
        del states
        initial, events, energies = trace["initial_states"], trace["sampler_event"], trace["energies"]
        if initial.shape != (chains, width) or initial.dtype.kind not in "iu":
            raise ValueError("Invalid trace initial states")
        if events.shape != (chains, draws) or events.dtype.kind != "b":
            raise ValueError("Invalid trace events")
        if (energies.shape != (chains, draws) or energies.dtype.kind != "f"
                or not np.isfinite(energies).all()):
            raise ValueError("Invalid trace energies")
        full = trace["full_states"]
        if (full.ndim != 3 or full.shape[:2] != (chains, draws)
                or full.shape[2] < width or full.dtype.kind not in "iu"):
            raise ValueError("Invalid full trace states")
        del full
        warmup_saved = "warmup_states" in trace
        if manifest.get("warmup_in_trace") is True and not warmup_saved:
            raise ValueError("Missing declared warmup states")
        if warmup_saved:
            warmup = trace["warmup_states"]
            if (warmup.shape != (chains, manifest["sampling_parameters"]["warmup"], width)
                    or warmup.dtype.kind not in "iu"):
                raise ValueError("Invalid warmup states")
    return {"chains": chains, "draws_per_chain": draws,
            "adjacent_repeats_per_chain": repeats.tolist(), "warmup_in_trace": warmup_saved}


def _read_artifacts(directory, manifest):
    artifacts = manifest["artifacts"]
    if not isinstance(artifacts, dict) or not _REQUIRED.issubset(artifacts):
        raise ValueError("Missing required run artifact hashes")
    documents = {}
    for name, expected in artifacts.items():
        path = directory / name
        if not name or path.name != name or path.is_symlink() or not path.is_file():
            raise ValueError(f"Invalid or missing run artifact {name!r}")
        if name in {"checkpoints.json", "diagnostics.json", "profile.json", "evaluation.json"}:
            documents[name] = read_json(path)
            actual = documents[name].source_sha256
        else:
            actual = digest(path)
        if actual != expected:
            raise ValueError(f"Run artifact verification failed for {name}")
    return documents


def _check_metadata(manifest, documents):
    diagnostics = documents["diagnostics.json"]
    status = diagnostics["status"]
    checks = diagnostics["checks"]
    if (status not in {"accuracy_passed", "accuracy_not_reached"}
            or not isinstance(checks, dict) or any(type(value) is not bool for value in checks.values())
            or (status == "accuracy_passed" and (not checks or not all(checks.values())))):
        raise ValueError("Invalid or contradictory diagnostic results")
    if type(manifest["budget_exceeded"]) is not bool:
        raise ValueError("Expected a boolean budget flag")
    checkpoints = documents["checkpoints.json"]
    records = checkpoints["records"]
    metadata = manifest["sampler_metadata"]
    if (not records or records != metadata["checkpoint_segments"]
            or checkpoints["policy"] != manifest["sampling_parameters"].get("checkpoint_policy", "final")
            or records[0]["segment_seeds"] != manifest["seeds"]
            or records[-1]["draws_per_chain"] != metadata["draws_per_chain"]):
        raise ValueError("Checkpoint records disagree with the manifest")
    evaluation = documents["evaluation.json"]
    case = manifest["case"]
    if (case["split"] not in ("development", "evaluation")
            or case["case_id"] not in evaluation[case["split"] + "_case_ids"]):
        raise ValueError("Case split disagrees with evaluation")
    methods = {"direct": "direct_categorical_gibbs", "encoded": "corrected_encoded"}
    if methods[manifest["method"]] != metadata["method"]:
        raise ValueError("Recorded sampler and manifest method disagree")
    if len(manifest["seeds"]) != evaluation["chains_per_condition"]:
        raise ValueError("Unexpected number of chains")
    planned = evaluation["timing"]["checkpoints_post_warmup_observations_per_chain"]
    if checkpoints["policy"] not in {"first_qualified", "final"}:
        raise ValueError("Unknown checkpoint policy")
    if checkpoints["policy"] == "first_qualified":
        expected = [n for n in planned if n < metadata["draws_per_chain"]]
        if [r["draws_per_chain"] for r in records[:-1]] != expected:
            raise ValueError("Missing or unordered checkpoints")
    seen = set()
    for record in records:
        seeds = record["segment_seeds"]
        if (len(seeds) != len(manifest["seeds"]) or len(set(seeds)) != len(seeds)
                or seen.intersection(seeds) or any(type(seed) is not int for seed in seeds)):
            raise ValueError("Invalid or repeated checkpoint seeds")
        seen.update(seeds)
    elapsed = positive(manifest["elapsed_seconds"], "elapsed_seconds")
    positive(manifest["budget_seconds"], "budget_seconds")
    if elapsed != documents["profile.json"]["elapsed_before_final_manifest_seconds"]:
        raise ValueError("Manifest elapsed time disagrees with the saved profile")
    if manifest.get("first_time_to_accuracy_established") is True and (
            metadata["draws_per_chain"] not in planned
            or records[-1]["predeclared_checkpoint"] is not True
            or records[-1]["status"] != "accuracy_passed"
            or any(r["status"] == "accuracy_passed" for r in records[:-1])):
        raise ValueError("Inconsistent first qualifying checkpoint")


def load_evidence(directory: str | Path) -> RunEvidence:
    """Validate a completed run, preserving the digest of the manifest read."""
    directory = Path(directory)
    if (directory / "failure.json").exists():
        raise ValueError("A failed run cannot be verified as complete")
    manifest = read_json(directory / "manifest.json")
    try:
        if integer(manifest["schema_version"], "schema_version") != 1:
            raise ValueError("Unsupported run schema")
        documents = _read_artifacts(directory, manifest)
        _check_metadata(manifest, documents)
        summary = _trace_summary(directory / "trace.npz", manifest)
        return RunEvidence(manifest, documents["diagnostics.json"], summary)
    except (BadZipFile, KeyError, IndexError, TypeError, AttributeError, EOFError) as error:
        raise ValueError(f"Invalid run evidence in {directory}") from error


def verify_run(directory: str | Path) -> dict:
    """Summarize verified evidence. A verified run can still fail accuracy."""
    evidence = load_evidence(directory)
    manifest = evidence.manifest
    return {"status": "verified", "artifacts": len(manifest["artifacts"]),
            "manifest_sha256": manifest.source_sha256,
            "raw_observations": manifest["raw_observations"],
            "sampling_status": evidence.diagnostics["status"],
            "eligible_for_timing_comparison": evidence.timing_eligible, **evidence.trace_summary}
