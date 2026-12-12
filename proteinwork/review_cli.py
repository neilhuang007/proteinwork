"""Command line adapters for reviewing existing datasets and predictions."""

import json
from pathlib import Path


def add_review_commands(commands):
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
    evaluate.add_argument("--draws", type=int)
    evaluate.add_argument("--seed", type=int)
    audit = commands.add_parser("audit", help="Check existing FASTA or CSV collections for exact overlap")
    audit.add_argument("datasets", metavar="INPUT", nargs="+", help="NAME=PATH entries or one CSV with --group-by")
    audit.add_argument("--group-by", help="Compare groups within one CSV file")
    audit.add_argument("--column", help="Sequence column in CSV files")
    audit.add_argument("--output", type=Path, help="Save JSON to a new file")
    audit.add_argument("--fail-on-overlap", action="store_true", help="Exit with code 4 on overlap")
    review = commands.add_parser("review", help="Evaluate studies from a JSON file in one offline report")
    review.add_argument("manifest", type=Path)
    review.add_argument("--output", type=Path, required=True, help="New folder for HTML and JSON")
    evaluate.set_defaults(review_handler=_evaluate)
    audit.set_defaults(review_handler=_audit)
    review.set_defaults(review_handler=_review)


def _review(args):
    from .evaluation import evaluate_studies, write_report

    studies = evaluate_studies(args.manifest)
    page = write_report(studies, args.output)
    print(json.dumps({"report": str(page), "studies": len(studies)}, indent=2))
    return 0


def _evaluate(args):
    from .evaluation import Columns, evaluate_predictions, write_report

    fields = Columns(observed=args.observed, predicted=args.predicted, baseline=args.baseline,
                     cluster=args.cluster, cohort=args.cohort, identifier=args.identifier, split=args.split)
    controls = {k: v for k, v in (("draws", args.draws), ("seed", args.seed)) if v is not None}
    study = evaluate_predictions(args.table, columns=fields, task=args.task, title=args.title, **controls)
    page = write_report([study], args.output)
    print(json.dumps({"report": str(page), "metric": study["metric"], **study["overall"]},
                     indent=2, allow_nan=False))
    return 0


def _audit(args):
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
