"""Command line entry point for reproducible research runs."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

from .review_cli import add_review_commands
from .validation import digest, load_evaluation, load_request, save_json


def main():
    parser = argparse.ArgumentParser(description="Audit protein datasets, verify evidence and run sampling studies")
    commands = parser.add_subparsers(dest="command", required=True)
    # Only the deadline enforcing parent process needs the internal command.
    run_name = "_run" if sys.argv[1:2] == ["_run"] else "run"
    command = commands.add_parser(run_name, help="Execute a research request")
    command.add_argument("--request", type=Path, required=True)
    command.add_argument("--output", type=Path, required=True)
    validate = commands.add_parser("validate", help="Validate a complete request before sampling")
    validate.add_argument("--request", type=Path, required=True)
    kernel = commands.add_parser("kernel", help="Enumerate a small observation kernel against the original Potts target")
    kernel.add_argument("--request", type=Path, required=True)
    add_review_commands(commands)
    verify = commands.add_parser("verify", help="Verify saved evidence hashes and trace integrity")
    verify.add_argument("run", type=Path)
    plan = commands.add_parser("freeze-plan", help="Freeze a method choice from qualified development runs")
    plan.add_argument("--runs", type=Path, nargs="+", required=True)
    plan.add_argument("--output", type=Path, required=True)
    ingest = commands.add_parser("ingest", help="Join supplied assay values to exported candidate identities")
    ingest.add_argument("--run", type=Path, required=True)
    ingest.add_argument("--measurements", type=Path, required=True)
    ingest.add_argument("--output", type=Path, required=True)
    ingest.add_argument("--existing", type=Path)
    comparison = commands.add_parser("compare", help="Compare matched runs at their first qualified checkpoint")
    comparison.add_argument("--runs", type=Path, nargs="+", required=True)
    comparison.add_argument("--output", type=Path, required=True)
    training = commands.add_parser("train", help="Train and evaluate a measured-endpoint discovery model")
    training.add_argument("--task", choices=("cm-function", "ca2-pki", "esol"), required=True)
    training.add_argument("--output", type=Path, required=True)
    training.add_argument("--data", type=Path, help="Alternate path to the same pinned input bytes")
    training.add_argument("--fetch", action="store_true", help="Fetch a missing CM or ESOL source; otherwise offline")
    prediction = commands.add_parser("predict", help="Score one input or rank a batch with a trained discovery model")
    prediction.add_argument("--model", type=Path, required=True)
    inputs = prediction.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--value", help="An aligned CM sequence or a single SMILES")
    inputs.add_argument("--input", type=Path, help="CSV with id/candidate_id and aligned_sequence/smiles, or an aligned CM FASTA")
    prediction.add_argument("--output", type=Path, help="New CSV file, required for batch input only")
    prediction.add_argument("--exploratory-rank", action="store_true", help="Opt in to exploratory in-domain CM or CA2 batch ranks")
    study = commands.add_parser("cm-study", help="Compare CM screening policies at a fixed assay budget")
    actions = study.add_subparsers(dest="study_action", required=True)
    backtest = actions.add_parser("backtest", help="Measure hit yield on two published cohorts")
    panel = actions.add_parser("plan", help="Freeze a coordinator key and blinded measurement worksheet")
    for action in (backtest, panel):
        action.add_argument("--model", type=Path, default=Path("models/cm-function"))
        action.add_argument("--archive", type=Path, help="Path to the pinned CM ZIP (otherwise the normal cache)")
        action.add_argument("--output", type=Path, required=True, help="New output directory")
    pool = panel.add_mutually_exclusive_group(required=True)
    pool.add_argument("--published", action="store_true", help="Use the existing lambda-one unmeasured sequences")
    pool.add_argument("--input", type=Path, help="Your unmeasured aligned CM FASTA or CSV")
    panel.add_argument("--assay-id", required=True)
    panel.add_argument("--positive-rule", required=True, help="Binary calling rule to freeze before observing measurements")
    readout = actions.add_parser("readout", help="Join real binary measurements to frozen selections")
    readout.add_argument("--panel", type=Path, required=True)
    readout.add_argument("--measurements", type=Path, required=True)
    readout.add_argument("--output", type=Path, help="Save the readout to a new JSON file")
    args = parser.parse_args()
    try:
        if args.command == "cm-study":
            from .cm_study import backtest, evaluate_panel, plan_panel
            if args.study_action == "backtest":
                result = backtest(args.output, args.model, args.archive)
            elif args.study_action == "plan":
                result = plan_panel(args.output, args.model, args.archive, args.input, args.assay_id, args.positive_rule)
            else:
                result = evaluate_panel(args.panel, args.measurements)
                if args.output is not None:
                    args.output.parent.mkdir(parents=True, exist_ok=True)
                    with args.output.open("x", encoding="utf-8") as stream:
                        json.dump(result, stream, indent=2, allow_nan=False)
                        stream.write("\n")
            print(json.dumps(result, indent=2, allow_nan=False))
            return 0
        if args.command == "train":
            from .discovery import train_model
            result = train_model(args.task, args.output, data_path=args.data, fetch=args.fetch)
            print(json.dumps(result, indent=2, allow_nan=False))
            return 0
        if args.command == "predict":
            from .discovery import load_predictor, predict_batch
            if args.input is None and args.exploratory_rank:
                parser.error("--exploratory-rank requires a CM or CA2 batch input")
            if (args.input is None) != (args.output is None):
                parser.error("Use --input and --output together, or --value alone")
            if args.input is not None:
                result = predict_batch(args.model, args.input, args.output, exploratory_rank=args.exploratory_rank)
            else:
                result = load_predictor(args.model)(args.value)
            print(json.dumps(result, indent=2, allow_nan=False))
            return 2 if args.input is None and result["score"] is None else 0
        if hasattr(args, "review_handler"):
            return args.review_handler(args)
        if args.command == "run":
            if args.output.exists():
                raise ValueError("Output path already exists; use a new run directory")
            request, base = load_request(args.request)
            evaluation = load_evaluation(base / request["evaluation_config"])
            budget_key = "reference_seconds_per_case_max" if request.get("purpose") == "reference" else "measurement_seconds_per_condition"
            cap = float(evaluation["budget"][budget_key])
            if not 0 < cap <= 86400:
                raise ValueError("Runtime budget must be positive and at most one day")
            try:
                return subprocess.run([sys.executable, "-m", "proteinwork", "_run", "--request", str(args.request.resolve()),
                                       "--output", str(args.output.resolve())], timeout=cap, check=False).returncode
            except subprocess.TimeoutExpired:
                if args.output.exists():
                    print("Process timed out. Existing evidence was left unchanged.", file=sys.stderr)
                    return 3
                args.output.mkdir(parents=True)
                save_json(args.output / "failure.json", {"status": "accuracy_not_reached", "reason": "wall_clock_budget_exhausted",
                    "budget_seconds": cap, "request": str(args.request.resolve()), "complete_run": False})
                print("Run reached its wall clock budget; failure evidence was saved", file=sys.stderr)
                return 3
        if args.command == "_run":
            from .workflow import run_workflow
            result = run_workflow(args.request, args.output)
            print(json.dumps({k: result[k] for k in ("status", "method", "raw_observations", "unique_candidates", "exported_candidates", "elapsed_seconds")}, indent=2))
        elif args.command == "validate":
            from .workflow import validate_request
            print(json.dumps(validate_request(args.request), indent=2))
        elif args.command == "kernel":
            from .workflow import audit_kernel
            result = audit_kernel(args.request)
            print(json.dumps(result, indent=2, allow_nan=False))
            return 0 if result["status"] == "kernel_checks_passed" else 1
        elif args.command == "verify":
            from .evidence import verify_run
            print(json.dumps(verify_run(args.run), indent=2))
        elif args.command == "freeze-plan":
            from .planner import freeze_plan
            result = freeze_plan(args.runs, args.output)
            print(json.dumps({"status": "frozen", "choices": result["choices"], "plan_sha256": result["plan_sha256"]}, indent=2))
        elif args.command == "ingest":
            from .ingest import ingest_measurements
            print(json.dumps(ingest_measurements(args.run, args.measurements, args.output, args.existing), indent=2))
        elif args.command == "compare":
            from .comparison import compare_runs
            print(json.dumps(compare_runs(args.runs, args.output), indent=2))
        return 0
    except (ValueError, OSError, EOFError, csv.Error, ImportError, KeyError, FloatingPointError) as error:
        if args.command == "_run" and not args.output.exists():
            args.output.mkdir(parents=True, exist_ok=True)
            save_json(args.output / "failure.json", {"status": "execution_failed", "error_type": type(error).__name__,
                "reason": str(error), "request_sha256": digest(args.request) if args.request.is_file() else None,
                "complete_run": False})
        if isinstance(error, ModuleNotFoundError) and args.command in {"validate", "run", "_run", "kernel"}:
            print("The research commands require the proteinwork[research] extra.", file=sys.stderr)
        print(f"Input or execution error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
