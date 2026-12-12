"""Rebuild the human CA2 Ki table from the ChEMBL 37 web API."""

import argparse
import csv
import io
import json
from math import isfinite
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen


API = "https://www.ebi.ac.uk/chembl/api/data/"
COLUMNS = ("activity_id", "assay_chembl_id", "document_chembl_id", "molecule_chembl_id", "canonical_smiles", "standard_value")


def read_api(resource, params):
    with urlopen(API + resource + ".json?" + urlencode(params), timeout=120) as response:
        return json.load(response)


def rows(resource, key, params):
    offset = 0
    while True:
        page = read_api(resource, {**params, "offset": offset, "limit": 1000})
        values = page[key]
        yield from values
        offset += len(values)
        if page["page_meta"]["next"] is None:
            if offset != page["page_meta"]["total_count"]:
                raise ValueError("Incomplete ChEMBL pagination")
            return
        if not values:
            raise ValueError("Empty intermediate ChEMBL page")


def extract():
    release = read_api("status", {})["chembl_db_version"]
    if release != "ChEMBL_37":
        raise ValueError(f"Live API is {release}; use the bundled ChEMBL 37 snapshot instead")
    target = {"target_chembl_id": "CHEMBL205", "assay_type": "B"}
    assays = {row["assay_chembl_id"] for row in rows("assay", "assays", {**target, "confidence_score": 9,
        "relationship_type": "D", "only": "assay_chembl_id", "order_by": "assay_chembl_id"})}
    params = {**target, "standard_type": "Ki", "standard_units": "nM", "standard_relation": "=",
        "potential_duplicate": 0, "data_validity_comment__isnull": "true", "pchembl_value__isnull": "false",
        "order_by": "activity_id", "only": ",".join((*COLUMNS, "assay_variant_mutation", "assay_variant_accession",
            "bao_format", "src_id", "standard_flag", "activity_comment"))}
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, COLUMNS, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    seen = set()
    for row in rows("activity", "activities", params):
        if (row["assay_chembl_id"] not in assays or row["assay_variant_mutation"] or row["assay_variant_accession"]
                or row["bao_format"] != "BAO_0000357" or row["src_id"] != 1 or row["standard_flag"] != 1
                or row["activity_comment"] or any(not row[key] for key in COLUMNS)):
            continue
        value = float(row["standard_value"])
        if not isfinite(value) or value <= 0:
            raise ValueError("Expected a finite, positive Ki")
        if row["activity_id"] in seen:
            raise ValueError("Duplicate ChEMBL activity identifier")
        seen.add(row["activity_id"])
        writer.writerow(row)
    if not seen:
        raise ValueError("No measurements passed the filters")
    return buffer.getvalue().encode("utf-8"), len(seen)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output path")
    data, count = extract()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("xb") as stream:
        stream.write(data)
    print(f"Saved {count} measured activities ({len(data)} bytes) from ChEMBL 37")
