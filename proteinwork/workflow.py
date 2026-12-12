"""Research input, validated computation, evidence and library handoff."""

from __future__ import annotations

import csv
from datetime import datetime, timezone
import gzip
import hashlib
import importlib.metadata
import math
import os
from pathlib import Path
import platform
import sys
import time
import uuid

import numpy as np

from .diagnostics import diagnose
from .evidence import load_evidence, run_seeds, verify_run as verify_run
from .direct import SamplingResult, sample_direct
from .model import benchmark_domains, load_benchmark, restrict_model
from .planner import choose_method
from .validation import (apply_residue_requests, digest, load_evaluation, load_request, object_digest,
                         save_json)


def implementation_fingerprint():
    root = Path(__file__).parent
    return object_digest({p.name: digest(p) for p in sorted(root.glob("*.py"))})


def _csv(path, rows, fields):
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _runtime():
    packages = {}
    for name in ("numpy", "scipy", "jax", "jaxlib", "thrml", "adabmDCA", "arviz-stats", "scikit-learn"):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = None
    processor = os.environ.get("PROCESSOR_IDENTIFIER") or platform.processor() or platform.machine()
    return {"python": sys.version, "platform": platform.platform(), "processor": processor,
            "packages": packages, "thread_settings": {k: os.environ.get(k) for k in (
                "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "XLA_FLAGS")}}


def _target_fingerprint(inputs, domains, beta):
    return object_digest({"model": inputs.config["archive"]["member_sha256"],
                          "domains": domains, "beta": beta, "precision": "float64",
                          "anchor": inputs.anchor, "coordinate_map": inputs.mapping})


def _comparison_context(request, base):
    return object_digest({"runtime": _runtime(), "selection": request["selection"],
                          "assays_sha256": digest(base / request["assays"]) if "assays" in request else None,
                          "allow_unqualified_export": request.get("allow_unqualified_export", False)})


def _reference(path, *, target_sha256, current_seeds, evaluation_sha256, code_sha256, case_id):
    directory = Path(path)
    evidence = load_evidence(directory)
    manifest = evidence.manifest
    if manifest.get("status") != "reference_qualified" or manifest.get("budget_exceeded", True):
        raise ValueError("Reference did not finish as a qualified reference within its runtime budget")
    if manifest["target_sha256"] != target_sha256 or manifest["evaluation_sha256"] != evaluation_sha256:
        raise ValueError("Reference target or evaluation rules differ from the requested experiment")
    if manifest["code_sha256"] != code_sha256:
        raise ValueError("Reference must qualify under the current implementation and diagnostics")
    if manifest.get("purpose") != "reference" or manifest["method"] != "direct" or manifest["case"]["case_id"] != case_id:
        raise ValueError("Broad references must be independent direct reference runs for the same case and observables")
    if run_seeds(manifest).intersection(current_seeds):
        raise ValueError("Reference and candidate chains require disjoint seeds")
    if evidence.diagnostics.get("reference_qualification", {}).get("qualified") is not True:
        raise ValueError("Reference diagnostics failed the independent adequacy checks")
    return evidence.diagnostics, {
        "path": str(directory.resolve()), "manifest_sha256": manifest.source_sha256}


def _encoding_estimate(reduced, penalty=2.0):
    domainSizes = [len(domain) for domain in reduced.domains]
    spinCount = sum(domainSizes)
    withinSiteEdges = sum(size * (size - 1) // 2 for size in domainSizes) if penalty else 0
    crossSiteEdges = 0
    for leftSite, leftDomain in enumerate(reduced.domains):
        for rightSite in range(leftSite + 1, reduced.n_sites):
            block = reduced.couplings[leftSite, rightSite][np.ix_(leftDomain, reduced.domains[rightSite])]
            crossSiteEdges += int(np.count_nonzero(block))
    return {"encoding": "one_hot", "mutable_sites": reduced.n_sites, "logical_spins": spinCount,
            "nonzero_cross_site_edges": crossSiteEdges, "within_site_penalty_edges": withinSiteEdges,
            "logical_edges": crossSiteEdges + withinSiteEdges, "dense_matrix_bytes_float64": spinCount * spinCount * 8,
            "physical_device_available": False, "physical_execution": False,
            "embedding_status": "Not established; a dense logical graph is not a hardware embedding"}


def _prepareTarget(request, base):
    evaluation = load_evaluation(base / request["evaluation_config"])
    inputs = load_benchmark(base / request["benchmark_config"])
    domains, applied = apply_residue_requests(inputs, benchmark_domains(inputs, request["case_id"]),
                                             request.get("restrictions", []))
    beta = request.get("beta", inputs.config["model"]["beta"])
    if (evaluation.get("precision") != "float64" or evaluation.get("chains_per_condition") != 4
            or not math.isclose(beta * evaluation["temperature"], 1.0, rel_tol=1e-12)):
        raise ValueError("Request and evaluation contract differ in precision, chains or temperature")
    case = next(case for case in inputs.cases if case["case_id"] == request["case_id"])
    split_key = {"development": "development_case_ids", "evaluation": "evaluation_case_ids"}.get(case["split"])
    if split_key is None or request["case_id"] not in evaluation[split_key]:
        raise ValueError("Case split is missing or inconsistent with the evaluation contract")
    return evaluation, inputs, domains, applied, beta, restrict_model(inputs.model, domains), case


def audit_kernel(request_path):
    """Compare a bounded, enumerated observation kernel with the full-source Boltzmann law."""
    from .direct import _probabilities, exact_direct_transition

    request, base = load_request(request_path)
    sampling = request["sampling"]
    method = sampling["method"]
    if method == "planner":
        raise ValueError("Kernel analysis requires an explicit direct or encoded method")
    evaluation, inputs, domains, _, beta, reduced, _ = _prepareTarget(request, base)
    state_count = math.prod(map(len, reduced.domains))
    if state_count > 128:
        raise ValueError(f"Kernel analysis needs {state_count} categorical states; the limit is 128")
    sweeps = sampling.get("sweeps_per_draw", 1)
    if method == "direct":
        states, sweep = exact_direct_transition(reduced, beta, max_states=128)
        transition = np.linalg.matrix_power(sweep, sweeps)
    else:
        from .encoded import exact_encoded_transition

        if sum(map(len, reduced.domains)) > 8:
            raise ValueError("Encoded kernel analysis is limited to 256 binary words (8 spins)")
        options = {key: sampling[key] for key in ("penalty", "proposal_beta", "coefficient_scale", "quantization_step") if key in sampling}
        states, transition = exact_encoded_transition(reduced, beta, max_states=128,
            max_binary_states=256, sweeps_per_draw=sweeps, **options)
    if not np.isfinite(transition).all():
        raise ValueError("Nonfinite entry in enumerated transition matrix")
    energies = inputs.model.energy(reduced.expand(states))
    target = _probabilities(-energies, beta)
    limits = evaluation["exact_kernel_checks"]
    row_error = float(np.max(np.abs(transition.sum(axis=1) - 1)))
    minimum = float(transition.min())
    stationarity_error = float(np.max(np.abs(target @ transition - target)))
    flux = target[:, None] * transition
    balance_error = float(np.max(np.abs(flux - flux.T)))
    checks = {"row_sums": row_error <= limits["maximum_row_sum_error"],
              "nonnegative_within_roundoff": minimum >= limits["minimum_transition_probability"],
              "stationarity": stationarity_error <= limits["maximum_stationarity_error"]}
    if method == "encoded":
        checks["detailed_balance"] = balance_error <= limits["maximum_stationarity_error"]
    return {"status": "kernel_checks_passed" if all(checks.values()) else "kernel_checks_failed",
            "case_id": request["case_id"], "method": method, "sweeps_per_observation": sweeps,
            "model_sha256": inputs.config["archive"]["member_sha256"],
            "target_sha256": _target_fingerprint(inputs, domains, beta),
            "request_sha256": request.source_sha256, "evaluation_sha256": evaluation.source_sha256,
            "state_count": state_count, "checks": checks, "maximum_row_sum_error": row_error,
            "minimum_transition_probability": minimum, "maximum_stationarity_error": stationarity_error,
            "maximum_detailed_balance_error": balance_error, "detailed_balance_required": method == "encoded",
            "worst_start_tv_after_one_observation": float(np.abs(transition - target).sum(axis=1).max() / 2),
            "stationary_change_probability": float(flux[~np.eye(state_count, dtype=bool)].sum()),
            "scope": "One mathematical observation kernel against full-source energies; no backend timing or protein activity measurement."}


def _prepareSelection(request, base, inputs):
    from .design import validate_design_inputs

    settings = dict(request["selection"])
    if "allowed_residues" in settings:
        raise ValueError("Selection cannot override original model support")
    settings["allowed_residues"] = ["".join(inputs.model.alphabet[token] for token in np.flatnonzero(np.isfinite(row)))
                                   for row in inputs.model.fields]
    preflight = validate_design_inputs(anchor=inputs.anchor, alphabet=inputs.model.alphabet, settings=settings,
                                       assays_path=(base / request["assays"]).resolve() if "assays" in request else None)
    return settings, preflight


def _validateTraceBudget(inputs, reduced, sampling):
    traceBytes = 4 * sampling["draws"] * (inputs.model.n_sites + reduced.n_sites + 3) * 8
    traceBytes += 4 * sampling["warmup"] * reduced.n_sites * 8
    if traceBytes > sampling.get("max_bytes", 536870912):
        raise ValueError("Requested trace exceeds its memory budget")
    return traceBytes


def _prepareSampling(request, base, evaluation, inputs, domains, reduced, beta, case):
    fingerprints = {"model_sha256": inputs.config["archive"]["member_sha256"],
                    "evaluation_sha256": evaluation.source_sha256, "code_sha256": implementation_fingerprint(),
                    "comparison_context_sha256": _comparison_context(request, base)}
    sampling = dict(request["sampling"])
    plan = None
    if sampling["method"] == "planner":
        plan = choose_method(base / request["planner"], case_kind=case["kind"], **fingerprints)
        sampling["method"] = plan["method"]
        for key in ("backend", "penalty", "proposal_beta", "coefficient_scale", "quantization_step",
                    "sweeps_per_draw", "warmup", "draws", "checkpoint_policy"):
            if key in plan["sampling_parameters"]:
                sampling[key] = plan["sampling_parameters"][key]
            elif key in ("backend", "penalty", "proposal_beta", "coefficient_scale", "quantization_step"):
                sampling.pop(key, None)
    estimate = _encoding_estimate(reduced, sampling.get("penalty", 2.0))
    trace_bytes = _validateTraceBudget(inputs, reduced, sampling)
    if sampling["method"] == "encoded":
        from .encoded import _checkBudget, _checkTraceBudget

        max_bytes = sampling.get("max_bytes", 536870912)
        graph_bytes = _checkBudget(estimate["logical_spins"], estimate["logical_edges"],
                                   sampling.get("max_spins", 2048), sampling.get("max_edges", 2000000), max_bytes)
        previous = 0
        for endpoint, seeds in _checkpoint_schedule(sampling, evaluation):
            _checkTraceBudget(graph_bytes, len(seeds), reduced.n_sites, endpoint - previous,
                              sampling["warmup"] if previous == 0 else 0, max_bytes)
            previous = endpoint
        if sampling.get("backend") == "thrml" and estimate["logical_spins"] > 64:
            raise ValueError("THRML sequence adapter supports at most 64 spins; use JAX for broad encoded sampling or THRML batch selection")
    fingerprints["target_sha256"] = _target_fingerprint(inputs, domains, beta)
    reference = reference_provenance = None
    if "reference_run" in request:
        reference, reference_provenance = _reference(base / request["reference_run"],
            target_sha256=fingerprints["target_sha256"], current_seeds={seed for _, seeds in
                _checkpoint_schedule(sampling, evaluation) for seed in seeds},
            evaluation_sha256=fingerprints["evaluation_sha256"], code_sha256=fingerprints["code_sha256"],
            case_id=case["case_id"])
    return sampling, plan, fingerprints, estimate, trace_bytes, reference, reference_provenance


def validate_request(request_path):
    request, base = load_request(request_path)
    evaluation, inputs, domains, applied, beta, reduced, case = _prepareTarget(request, base)
    sampling, _, _, estimate, trace_bytes, _, _ = _prepareSampling(request, base, evaluation, inputs, domains, reduced, beta, case)
    _, preflight = _prepareSelection(request, base, inputs)
    return {"status": "validated", "case_id": request["case_id"], "beta": beta, "resolved_method": sampling["method"],
            "mutable_sites": reduced.n_sites, "target_state_count": str(math.prod(map(len, domains))),
            "trace_memory_estimate_bytes": trace_bytes, "encoding": estimate,
            "residue_rules": applied, "selection_preflight": preflight,
            "physical_execution": False}


def _checkpoint_schedule(sampling, evaluation):
    checkpoints = [n for n in evaluation["timing"]["checkpoints_post_warmup_observations_per_chain"]
                   if n <= sampling["draws"]]
    if sampling.get("checkpoint_policy", "final") != "first_qualified":
        checkpoints = [sampling["draws"]]
    elif not checkpoints or checkpoints[-1] != sampling["draws"]:
        checkpoints.append(sampling["draws"])
    used_seeds = set()
    for segment_index, endpoint in enumerate(checkpoints):
        if segment_index == 0:
            seeds = sampling["seeds"]
        else:
            seeds = [int(np.random.SeedSequence(seed, spawn_key=(731, segment_index)).generate_state(1)[0])
                     for seed in sampling["seeds"]]
        if len(set(seeds)) != len(seeds) or used_seeds & set(seeds):
            raise ValueError("Deterministic segment seed collision")
        used_seeds.update(seeds)
        yield endpoint, seeds


def _sample_with_checkpoints(reduced, *, sampling, beta, anchor, selected_pairs, evaluation, reference, started, budget_seconds,
                             qualification_goal="sampling"):
    if qualification_goal not in ("sampling", "reference"):
        raise ValueError("Unknown checkpoint qualification goal")
    segments, records, previous, diagnosis = [], [], 0, None
    sample_seconds, diagnostic_seconds = 0.0, 0.0
    for segment_index, (endpoint, seeds) in enumerate(_checkpoint_schedule(sampling, evaluation)):
        if time.perf_counter() - started >= budget_seconds:
            if not segments:
                raise TimeoutError("Runtime budget exhausted during input preparation")
            diagnosis["status"] = "accuracy_not_reached"
            diagnosis["checks"]["elapsed_budget"] = False
            break
        controls = {"seeds": seeds, "draws": endpoint - previous,
                    "warmup": sampling["warmup"] if segment_index == 0 else 0,
                    "sweeps_per_draw": sampling.get("sweeps_per_draw", 1),
                    "initial_states": None if not segments else segments[-1].states[:, -1]}
        begin = time.perf_counter()
        if sampling["method"] == "direct":
            segment = sample_direct(reduced, beta=beta, **controls)
        else:
            from .encoded import sample_encoded
            extras = {k: sampling[k] for k in ("backend", "penalty", "proposal_beta", "coefficient_scale",
                       "quantization_step", "max_spins", "max_edges", "max_bytes") if k in sampling}
            segment = sample_encoded(reduced, beta=beta, **controls, **extras)
        sample_seconds += time.perf_counter() - begin
        segments.append(segment)
        result = SamplingResult(segment.states if len(segments) == 1 else np.concatenate([s.states for s in segments], axis=1),
            segment.energies if len(segments) == 1 else np.concatenate([s.energies for s in segments], axis=1), segments[0].initial_states,
            segment.accepted if len(segments) == 1 else np.concatenate([s.accepted for s in segments], axis=1), dict(segments[0].metadata),
            {"segments": [s.timings for s in segments]}, warmup_states=segments[0].warmup_states)
        begin = time.perf_counter()
        diagnosis = diagnose(reduced, result, beta=beta, anchor=anchor, selected_pairs=selected_pairs,
                             evaluation=evaluation, reference=reference)
        diagnostic_seconds += time.perf_counter() - begin
        is_declared = endpoint in evaluation["timing"]["checkpoints_post_warmup_observations_per_chain"]
        qualified = (diagnosis["reference_qualification"]["qualified"] if qualification_goal == "reference"
                     else diagnosis["status"] == "accuracy_passed")
        records.append({"draws_per_chain": endpoint, "segment_seeds": seeds,
                        "status": diagnosis["status"], "checks": diagnosis["checks"].copy(),
                        "qualification_goal": qualification_goal, "qualified": qualified,
                        "elapsed_through_diagnostics_seconds": time.perf_counter() - started,
                        "predeclared_checkpoint": is_declared})
        previous = endpoint
        if time.perf_counter() - started >= budget_seconds:
            diagnosis["status"] = "accuracy_not_reached"
            diagnosis["checks"]["elapsed_budget"] = False
            break
        if sampling.get("checkpoint_policy") == "first_qualified" and qualified and is_declared:
            break
    if sampling["method"] == "encoded":
        result.metadata["draws"] = result.states.shape[1]
        if len(segments) > 1:
            for key in ("invalid_endpoint_count", "mh_rejection_count"):
                result.metadata[key] = sum(segment.metadata[key] for segment in segments)
            result.metadata["invalid_endpoints"] = [
                [flag for segment in segments for flag in segment.metadata["invalid_endpoints"][chain]]
                for chain in range(result.states.shape[0])]
    result.metadata["checkpoint_segments"] = records
    result.metadata["segment_randomness"] = "Independent deterministic substreams; state continues across boundaries; only the first segment warms up"
    result.metadata["draws_per_chain"] = result.states.shape[1]
    return result, diagnosis, sample_seconds, diagnostic_seconds, records


def run_workflow(request_path, output_path):
    start = time.perf_counter()
    request_path, output = Path(request_path).resolve(), Path(output_path).resolve()
    if output.exists():
        raise ValueError("Output path already exists; use a new run directory to preserve evidence")
    request, base = load_request(request_path)
    is_reference = request.get("purpose") == "reference"
    request_hash = request.source_sha256
    resolve = lambda name: (base / request[name]).resolve()
    evaluation, inputs, domains, residue_rules, beta, reduced, case = _prepareTarget(request, base)
    sampling, plan, fingerprints, encoded_report, _, reference, reference_provenance = _prepareSampling(
        request, base, evaluation, inputs, domains, reduced, beta, case)
    selected_pairs = evaluation["selected_pair_observables"].get(case["case_id"], [])
    settings, preflight = _prepareSelection(request, base, inputs)
    prep_seconds = time.perf_counter() - start
    budget_key = "reference_seconds_per_case_max" if request.get("purpose") == "reference" else "measurement_seconds_per_condition"
    budget = evaluation["budget"][budget_key]
    result, diagnostics, sample_seconds, diagnostics_seconds, checkpoint_records = _sample_with_checkpoints(
        reduced, sampling=sampling, beta=beta, anchor=inputs.anchor, selected_pairs=selected_pairs,
        evaluation=evaluation, reference=reference, started=start, budget_seconds=budget,
        qualification_goal="reference" if is_reference else "sampling")
    candidate_start = time.perf_counter()
    full = reduced.expand(result.states)
    unique, first, inverse, counts = np.unique(full.reshape(-1, inputs.model.n_sites), axis=0,
                                             return_index=True, return_inverse=True, return_counts=True)
    original_energies = inputs.model.energy(unique)
    if not np.allclose(original_energies[inverse], result.energies.reshape(-1), rtol=1e-11, atol=1e-8):
        raise ValueError("Original model score verification failed for sampled states")
    for site, allowed in enumerate(domains):
        if not np.all(np.isin(unique[:, site], allowed)):
            raise ValueError("A sampled sequence violates an enforced residue restriction")
    pool = []
    unique_count = len(unique)
    candidate_rows = () if is_reference else zip(unique, first, counts, original_energies)
    for state, flat_index, count, energy in candidate_rows:
        aligned = inputs.model.decode(state)
        sequence_hash = hashlib.sha256(aligned.encode()).hexdigest()
        pool.append({"candidate_id": "cm_" + sequence_hash[:16], "sequence_sha256": sequence_hash,
                     "aligned_sequence": aligned, "sequence": aligned.replace("-", ""),
                     "energy": float(energy), "source_chain": int(flat_index // result.states.shape[1]),
                     "source_draw": int(flat_index % result.states.shape[1]), "occurrences": int(count),
                     "hamming_to_anchor": sum(a != b for a, b in zip(aligned, inputs.anchor))})
    if len({r["candidate_id"] for r in pool}) != len(pool):
        raise ValueError("Candidate identifier collision")
    from .design import design_library
    if is_reference:
        design = {"status": "not_applicable_reference", "selected": [], "all_candidates": [], "exclusions": [],
                  "evidence": {"reason": "Independent reference runs retain complete traces and skip candidate materialization",
                               "unique_observed_sequences": unique_count}}
    elif time.perf_counter() - start >= budget:
        design = {"status": "skipped_runtime_budget", "selected": [], "all_candidates": pool, "exclusions": [], "evidence": {}}
    else:
        design = design_library(pool, anchor=inputs.anchor, alphabet=inputs.model.alphabet, settings=settings,
                                assays_path=resolve("assays") if "assays" in request else None)
    if "assays" in request and design["status"] != "skipped_runtime_budget" and preflight["assays"]["sha256"] != design["evidence"]["assays"]["sha256"]:
        raise ValueError("Assay data changed between preflight validation and candidate selection")
    selection_seconds = time.perf_counter() - candidate_start
    allow_export = diagnostics["status"] == "accuracy_passed" or request.get("allow_unqualified_export", False)
    selected = design.get("selected", []) if allow_export else []
    output.parent.mkdir(parents=True, exist_ok=True)
    work = output.parent / ("." + output.name + ".partial." + uuid.uuid4().hex[:10])
    work.mkdir()
    export_start = time.perf_counter()
    save_json(work / "request.json", request)
    save_json(work / "evaluation.json", evaluation)
    save_json(work / "benchmark.json", inputs.config)
    save_json(work / "diagnostics.json", diagnostics)
    save_json(work / "checkpoints.json", {"policy": sampling.get("checkpoint_policy", "final"), "records": checkpoint_records})
    save_json(work / "selection.json", design)
    save_json(work / "encoding_resources.json", encoded_report)
    np.savez_compressed(work / "trace.npz", states=result.states, full_states=full, energies=result.energies,
                        initial_states=result.initial_states, sampler_event=result.accepted,
                        warmup_states=result.warmup_states)
    with gzip.open(work / "trace.csv.gz", "wt", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["chain", "draw", "aligned_sequence", "energy", "sampler_event", "state_changed_from_previous_observation"])
        for c in range(full.shape[0]):
            for d in range(full.shape[1]):
                changed = "" if d == 0 else bool(np.any(full[c, d] != full[c, d - 1]))
                writer.writerow([c, d, inputs.model.decode(full[c, d]), float(result.energies[c, d]),
                                 bool(result.accepted[c, d]), changed])
    fields = ["candidate_id", "sequence_sha256", "aligned_sequence", "sequence", "energy", "source_chain", "source_draw",
              "occurrences", "hamming_to_anchor", "utility", "predicted_mean", "predictive_std",
              "selection_rank", "selection_reason", "uncertainty_kind", "exclusion_reasons"]
    _csv(work / "candidate_pool.csv", design.get("all_candidates", pool), fields)
    _csv(work / "candidates.csv", selected, fields)
    _csv(work / "position_map.csv", inputs.mapping,
         ["model_index_0based", "alignment_column_1based", "anchor_symbol", "uniprot_position_1based"])
    for filename, field in (("candidates.fasta", "sequence"), ("candidates_aligned.fasta", "aligned_sequence")):
        with (work / filename).open("w", encoding="ascii") as stream:
            for row in selected:
                stream.write(f">{row['candidate_id']} source_chain={row['source_chain']} source_draw={row['source_draw']}\n{row[field]}\n")
    assay_fields = ["candidate_id", "aligned_sequence", "value", "split", "assay_id", "units", "context", "round"]
    _csv(work / "assay_worksheet.csv", [{"candidate_id": row["candidate_id"], "aligned_sequence": row["aligned_sequence"],
        "value": "", "split": "train", "assay_id": settings.get("assay_id", ""), "units": settings.get("units", ""),
        "context": settings.get("context", ""), "round": ""} for row in selected], assay_fields)
    rules = {"schema_version": 1, "original_parameter_hashes": "verified", "complete_parameter_coverage": "verified",
             "forbidden_original_fields": "exactly_excluded", "biological_coordinate_map": "verified",
             "base_case_constraints": "enforced", "additional_residue_rules": residue_rules,
             "allowed_symbols_by_model_index": ["".join(inputs.model.alphabet[t] for t in d) for d in domains],
             "all_sampled_original_scores": "verified", "all_sampled_residue_constraints": "verified",
             "sampling_repeats": "retained", "selection_rules": request["selection"],
             "selection_changes_sampling_distribution": not is_reference, "candidate_pool_materialized": not is_reference,
             "biological_function_verified": False,
             "independent_assay_holdout_for_potts_model": False,
             "physical_device_execution": False, "human_review_status": "Prior review records preserved; no new adviser review asserted"}
    save_json(work / "rules.json", rules)
    export_seconds = time.perf_counter() - export_start
    elapsed = time.perf_counter() - start
    budget_exceeded = elapsed > budget
    if budget_exceeded:
        diagnostics["status"] = "accuracy_not_reached"
        diagnostics["checks"]["elapsed_budget"] = False
        save_json(work / "diagnostics.json", diagnostics)
        if not request.get("allow_unqualified_export", False):
            selected = []
            _csv(work / "candidates.csv", [], fields)
            _csv(work / "assay_worksheet.csv", [], assay_fields)
            (work / "candidates.fasta").write_text("", encoding="ascii")
            (work / "candidates_aligned.fasta").write_text("", encoding="ascii")
    checkpoints = evaluation["timing"]["checkpoints_post_warmup_observations_per_chain"]
    measured_checkpoint = result.states.shape[1] in checkpoints
    eligible_time = not is_reference and diagnostics["status"] == "accuracy_passed" and measured_checkpoint and not budget_exceeded
    profile = {"load_validate_reduce_seconds": prep_seconds, "sampler_total_seconds": sample_seconds,
               "sampler_breakdown": result.timings, "diagnostics_seconds": diagnostics_seconds,
               "score_verify_select_seconds": selection_seconds, "export_seconds": export_seconds,
               "elapsed_before_final_manifest_seconds": elapsed,
               "optimizations": {"fixed_sites_removed": inputs.model.n_sites - reduced.n_sites,
                    "full_categorical_sites": inputs.model.n_sites, "mutable_categorical_sites": reduced.n_sites,
                    "full_pair_blocks": inputs.model.n_sites * (inputs.model.n_sites - 1) // 2,
                    "reduced_pair_blocks": reduced.n_sites * (reduced.n_sites - 1) // 2,
                    "original_scores_reused_for_repeats": full.shape[0] * full.shape[1] - unique_count,
                    "candidate_records_materialized": len(pool),
                    "candidate_records_avoided_for_reference": unique_count if is_reference else 0},
               "comparison_limit": "Time to accuracy is established only for first_qualified runs; neither single nor unmatched runs establish speedup."}
    save_json(work / "profile.json", profile)
    status = ("qualified_library" if diagnostics["status"] == "accuracy_passed" and selected else
              "exploratory_library" if selected else "library_not_exported")
    if request.get("purpose") == "reference":
        status = "reference_qualified" if diagnostics["reference_qualification"]["qualified"] and not budget_exceeded else "reference_inadequate"
    manifest = {"schema_version": 1, "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": status, "purpose": request.get("purpose", "candidate_library"), "case": case,
        **fingerprints, "request_sha256": request_hash,
        "source_provenance": inputs.provenance, "beta": beta, "precision": "float64",
        "method": sampling["method"], "sampling_parameters": {k: v for k, v in sampling.items() if k not in ("method", "seeds")},
        "seeds": sampling["seeds"], "sampler_metadata": result.metadata, "planner_decision": plan,
        "runtime": _runtime(), "reference": reference_provenance,
        "physical_execution": False, "elapsed_seconds": elapsed, "budget_seconds": budget,
        "budget_exceeded": budget_exceeded, "predeclared_checkpoint": measured_checkpoint,
        "qualified_checkpoint_elapsed_seconds": elapsed if eligible_time else None,
        "first_time_to_accuracy_established": eligible_time and sampling.get("checkpoint_policy") == "first_qualified",
        "warmup_in_trace": True,
        "raw_observations": int(full.shape[0] * full.shape[1]),
        "unique_candidates": unique_count, "candidate_pool_materialized": not is_reference, "exported_candidates": len(selected),
        "export_permission": "explicit_exploratory" if request.get("allow_unqualified_export", False) else "qualified_only",
        "assay_source": {"path": str(resolve("assays")), "sha256": preflight["assays"]["sha256"]} if "assays" in request else None,
        "sequence_scope": {"accession": inputs.config["coordinate_reference"]["uniprot_accession"],
                           "span": inputs.config["coordinate_reference"]["reference_span_in_full_accession"],
                           "description": "Modeled domain segment, not the full accession construct"},
        "claim_limits": {"improved_function": False, "hardware_speedup": False, "independent_potts_assay_validation": False}}
    scope = manifest["sequence_scope"]
    start_position, end_position = scope["span"]
    report = (f"# Protein candidate run\n\nStatus: {status}.\n\n"
              f"Case: `{case['case_id']}`. Method: `{sampling['method']}`. "
              f"Recorded {manifest['raw_observations']} observations in four chains and {unique_count} distinct sequences.\n\n"
              f"Sampling assessment: `{diagnostics['status']}`. Exported library: {len(selected)} candidates. "
              f"Complete measured work before the final manifest took {elapsed:.3f} seconds.\n\n"
              "Raw traces retain repeated states. Reference runs skip candidate materialization and selection. "
              "Every exported candidate is linked to its original chain and draw. "
              "The library applies separate selection rules and does not represent equilibrium frequencies.\n\n"
              f"The modeled segment corresponds to {scope['accession']} residues {start_position} through {end_position}. "
              "Its model score is not measured activity or stability. No physical Extropic device was used.\n\n"
              "Inspect `rules.json`, `diagnostics.json`, `selection.json` and `profile.json` for the applied rules, "
              "failed checks, objective and timing. Fill measured values and experimental context in "
              "`assay_worksheet.csv` before ingestion. Blank measurements are never replaced by predictions.\n")
    (work / "report.md").write_text(report, encoding="utf-8")
    manifest["artifacts"] = {p.name: digest(p) for p in sorted(work.iterdir()) if p.is_file()}
    save_json(work / "manifest.json", manifest)
    work.rename(output)
    return manifest
