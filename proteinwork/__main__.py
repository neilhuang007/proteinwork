"""Command line entry point for reproducible research runs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys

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
    evaluate = commands.add_parser("evaluate", help="Compare saved test predictions with a baseline")
    evaluate.add_argument("table", type=Path, help="CSV or CSV.gz with train and test rows")
    evaluate.add_argument("--task", required=True, choices=("binary", "regression"))
    evaluate.add_argument("--output", required=True, type=Path, help="New folder for an HTML and JSON report")
    evaluate.add_argument("--title", default="Prediction study")
    evaluate.add_argument("--observed", default="value")
    evaluate.add_argument("--predicted", default="prediction")
    evaluate.add_argument("--baseline", help="Optional comparison prediction column, default is training mean")
    evaluate.add_argument("--cluster", default="group", help="Unit to resample, disjoint across splits")
    evaluate.add_argument("--cohort", help="Optional column for reporting test subsets")
    evaluate.add_argument("--identifier", default="id")
    evaluate.add_argument("--split", default="split")
    evaluate.add_argument("--draws", type=int, default=4000)
    evaluate.add_argument("--seed", type=int, default=42)
    audit = commands.add_parser("audit", help="Check existing FASTA or CSV collections for exact overlap")
    audit.add_argument("datasets", metavar="INPUT", nargs="+", help="NAME=PATH entries or one CSV with --group-by")
    audit.add_argument("--group-by", help="Compare groups within one CSV file")
    audit.add_argument("--column", help="Sequence column in CSV files")
    audit.add_argument("--output", type=Path, help="Save JSON to a new file")
    audit.add_argument("--fail-on-overlap", action="store_true", help="Exit with code 4 on overlap")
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
    args = parser.parse_args()
    try:
        if args.command == "evaluate":
            from .evaluation import Columns, evaluate_predictions
            from .evaluation_report import write_report
            fields = Columns(observed=args.observed, predicted=args.predicted, baseline=args.baseline,
                             cluster=args.cluster, cohort=args.cohort, identifier=args.identifier, split=args.split)
            study = evaluate_predictions(args.table, columns=fields, task=args.task, title=args.title,
                                         draws=args.draws, seed=args.seed)
            page = write_report([study], args.output)
            print(json.dumps({"report": str(page), "metric": study["metric"], **study["overall"]},
                             indent=2, allow_nan=False))
            return 0
        if args.command == "audit":
            from .audit import audit_datasets, audit_splits
            if args.group_by is not None:
                if len(args.datasets) != 1:
                    raise ValueError("Grouping needs one CSV path")
                result = audit_splits(args.datasets[0], group_by=args.group_by, column=args.column)
            else:
                datasets = {}
                for item in args.datasets:
                    label, _, path = item.partition("=")
                    if not path or not label or label in datasets:
                        raise ValueError("Supply a unique NAME=PATH for each dataset")
                    datasets[label] = Path(path)
                if args.fail_on_overlap and len(datasets) < 2:
                    raise ValueError("Overlap checks need at least two datasets")
                result = audit_datasets(datasets, column=args.column)
            report = json.dumps(result, indent=2, allow_nan=False)
            if args.output is not None:
                args.output.parent.mkdir(parents=True, exist_ok=True)
                with args.output.open("x", encoding="utf-8") as stream:
                    stream.write(report + "\n")
            print(report)
            return 4 if args.fail_on_overlap and result["has_overlap"] else 0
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
    except (ValueError, OSError, ImportError, KeyError) as error:
        if args.command == "_run" and not args.output.exists():
            args.output.mkdir(parents=True, exist_ok=True)
            save_json(args.output / "failure.json", {"status": "execution_failed", "error_type": type(error).__name__,
                "reason": str(error), "request_sha256": digest(args.request) if args.request.is_file() else None,
                "complete_run": False})
        if isinstance(error, ModuleNotFoundError) and args.command in {"validate", "run", "_run"}:
            print("The research commands require the proteinwork[research] extra.", file=sys.stderr)
        print(f"Input or execution error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
