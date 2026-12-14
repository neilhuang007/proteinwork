"""Recount the December meeting handout from the archived records only."""

import csv
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "output/cm_decision_v1"


def checked(condition, message):
    if not condition:
        raise ValueError(message)


def records(path, key):
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, strict=True):
            name = row[key]
            checked(name and name not in result, f"Missing or repeated ID in {path.name}")
            result[name] = row
    return result


def counts():
    folder = ARCHIVE / "p1_holdout"
    summary = json.loads((ARCHIVE / "summary.json").read_bytes())["cohorts"]["p1_holdout"]
    readout = json.loads((folder / "readout.json").read_bytes())
    key = folder / "panel/coordinator_key.csv"
    checked(sha256(key.read_bytes()).hexdigest() == readout["coordinator_key_sha256"], "Key changed")
    membership = records(key, "blind_id")
    calls = records(folder / "archived_measurements.csv", "blind_id")
    source = records(folder / "representative_outcomes.csv", "id")
    checked(len(source) == summary["eligible_representatives"], "Population changed")
    checked(calls.keys() == membership.keys() and len(calls) == readout["measured"]
            == summary["unique_specimens_in_three_arms"], "Measurement IDs differ")
    for name, row in calls.items():
        published = source[membership[name]["candidate_id"]]["functional"]
        checked(row["assay_id"] == readout["assay_id"] and row["functional"] in {"0", "1"}
                and row["functional"] == published, "Unexpected outcome or study")
    positive = {k for k, r in calls.items() if r["functional"] == "1"}
    groups = {}
    for method in ("model", "nearest", "random"):
        flags = {k: r["in_" + method] for k, r in membership.items()}
        checked(set(flags.values()) <= {"0", "1"}, "Unexpected group indicator")
        group = groups[method] = {k for k, flag in flags.items() if flag == "1"}
        for saved in (summary, readout):
            policy = saved["policies"][method]
            checked(len(group) == policy["selected"] and len(group & positive) == policy["hits"],
                    f"Saved counts disagree for {method}")
    checked(set.union(*groups.values()) == calls.keys(), "Unexpected measurements")
    model, similar = groups["model"], groups["nearest"]
    shared = model & similar
    triple = len(shared & groups["random"])
    checked(triple == readout["overlap"]["all_three"], "Three way overlap differs")
    checked(len(shared) == summary["model_nearest_overlap"], "Overlap differs")
    pending = json.loads((ARCHIVE / "unmeasured_panel_status.json").read_bytes())
    checked(pending["measured"] == 0 and pending["required"] == pending["missing"], "Pending results changed")
    blank = records(ROOT / "output/research/cm_library_thrml/assay_worksheet.csv", "candidate_id")
    earlier = records(ROOT / "tmp/discovery-predictions/cm-library.csv", "id")
    checked(blank.keys() == earlier.keys() and all(not r["value"] for r in blank.values()),
            "Earlier worksheet changed")
    checked(all(not r["rank"] and json.loads(r["domain_reasons"]) == ["unseen_training_gap_pattern"]
                for r in earlier.values()), "Earlier flags changed")
    rule = json.loads((ROOT / "configs/cm_decision_study.json").read_bytes())
    return {
        "population": len(source), "unique": len(calls),
        "entries": sum(map(len, groups.values())), "all_three": triple,
        "lists": {k: [len(g & positive), len(g)] for k, g in groups.items()},
        "shared": [len(shared & positive), len(shared)],
        "model_only": [len((model - similar) & positive), len(model - similar)],
        "similarity_only": [len((similar - model) & positive), len(similar - model)],
        "minimum_difference": rule["min_additional_hits_vs_nearest"],
        "pending": pending["missing"], "blank": len(blank),
    }


if __name__ == "__main__":
    print(json.dumps(counts(), indent=2))
