"""Reproduce the local evaluation portfolio from existing prediction tables."""

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from proteinwork.evaluation import evaluate_studies, write_report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    studies = evaluate_studies(ROOT / "configs" / "prediction_review.json")
    print(write_report(studies, args.output))


if __name__ == "__main__":
    main()
