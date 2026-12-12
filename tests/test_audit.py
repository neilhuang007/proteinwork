"""Dataset checks use existing observations, including repeated records."""

from contextlib import redirect_stderr, redirect_stdout
import gzip
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from proteinwork.__main__ import main
from proteinwork.audit import audit_datasets, audit_splits
from proteinwork.validation import digest


class DatasetTests(unittest.TestCase):
    def setUp(self):
        workspace = TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.fasta = self.root / "group one.faa"
        self.fasta.write_text(">a sample\nac-\nD\n>b\nA.CD\n>b\nBXZ\n", encoding="utf-8")
        self.csv = self.root / "group two.csv.gz"
        with gzip.open(self.csv, "wt", encoding="utf-8-sig", newline="") as stream:
            stream.write("id,aligned_sequence\n1,ACD\n2,ACD\n3,AXD\n4,UO\n")

    def test_cross_format_overlap_counts_distinct_sequences_and_all_rows(self):
        report = audit_datasets({"train": self.fasta, "test": self.csv})
        self.assertTrue(report["has_overlap"])
        self.assertEqual(report["overlaps"], [
            {"left": "train", "right": "test", "shared_sequences": 1,
             "left_records": 2, "right_records": 2}])
        self.assertEqual(report["datasets"]["train"], {
            "file_sha256": digest(self.fasta), "records": 3, "distinct_sequences": 2,
            "repeated_records": 1, "records_with_gaps": 2, "records_with_ambiguity": 1,
            "ungapped_length": {"min": 3, "max": 3, "mean": 3.0}})
        self.assertEqual(report["datasets"]["test"]["ungapped_length"]["mean"], 2.75)
        self.assertEqual(report["datasets"]["test"]["file_sha256"], digest(self.csv))
        self.assertNotIn("ACD", json.dumps(report))
        self.assertNotIn(str(self.root), json.dumps(report))

    def test_arbitrary_widths_custom_column_and_literal_ambiguities(self):
        path = self.root / "survey.csv"
        path.write_text("accession,peptide\np,AXD\nq,AA\n")
        report = audit_datasets({"one": self.fasta, "two": path}, column="peptide")
        self.assertFalse(report["has_overlap"])
        with self.assertRaisesRegex(ValueError, "column"):
            audit_datasets({"survey": path})

    def test_empty_and_malformed_files_are_not_silently_skipped(self):
        cases = [("fa", ""), ("fa", "bad\n>x\nA"), ("fa", ">x\n--"), ("fa", ">\nABC"),
                 ("fa", ">x\nAB7"), ("fa", ">x\n"), ("txt", "abc"),
                 ("csv", "sequence\n"), ("csv", "sequence,sequence\nA,C"),
                 ("csv", "sequence\nA,C"), ("csv", 'sequence\n"AC'),
                 ("csv", "sequence,id\nA"), ("csv", "sequence\nAßC")]
        for suffix, data in cases:
            path = self.root / f"test.{suffix}"
            path.write_text(data, encoding="utf-8")
            with self.subTest(data=data), self.assertRaisesRegex(ValueError, "survey"):
                audit_datasets({"survey": path})
        for datasets in ({}, {"": self.fasta}, {" space": self.fasta}):
            with self.assertRaises(ValueError):
                audit_datasets(datasets)

    def test_archived_raw_trace_counts_repeats_and_overlaps_its_export(self):
        run = Path(__file__).resolve().parents[1] / "output/research/cm_exact_direct_final"
        report = audit_datasets({"trace": run / "trace.csv.gz", "export": run / "candidates.fasta",
                                 "aligned": run / "candidates.csv"})
        self.assertEqual(len(report["overlaps"]), 3)
        self.assertEqual(report["datasets"]["trace"]["records"], 2048)
        self.assertEqual(report["datasets"]["trace"]["repeated_records"], 2045)
        self.assertEqual(report["overlaps"][0]["shared_sequences"], 2)
        self.assertEqual(report["overlaps"][2]["shared_sequences"], 2)

    def invoke(self, *args):
        output = StringIO()
        with patch("sys.argv", ["proteinwork", "audit", *args]), redirect_stdout(output), redirect_stderr(StringIO()):
            code = main()
        return code, output.getvalue()

    def test_invalid_compressed_stream_returns_an_input_error(self):
        self.csv.write_bytes(gzip.compress(b"header")[:10] + b"\x07" * 12)
        status, output = self.invoke(f"survey={self.csv}")
        self.assertEqual(status, 2)
        self.assertEqual(output, "")

    def test_split_table_handles_interleaved_groups_and_repeats(self):
        path = self.root / "joint.csv"
        path.write_text("split,sequence\ntrain,AC\ntest,A.C\ntrain,ac\nvalidation,AX\n")
        result = audit_splits(path)
        self.assertEqual([row["shared_sequences"] for row in result["overlaps"]], [1, 0, 0])
        self.assertEqual(result["overlaps"][0]["left_records"], 2)
        status, output = self.invoke(str(path), "--group-by", "split", "--fail-on-overlap")
        self.assertEqual(status, 4)
        self.assertEqual(json.loads(output), result)
        for rows in ("train,AC", "train,AC\n,AC", "train,AC\n train,AC"):
            path.write_text("split,sequence\n" + rows)
            with self.assertRaises(ValueError):
                audit_splits(path)
        with self.assertRaises(ValueError):
            audit_splits(self.fasta)

    def test_cli_exit_codes_and_exclusive_output(self):
        path = self.root / "result.json"
        inputs = [f"left={self.fasta}", f"right={self.csv}"]
        status, report = self.invoke(*inputs, "--fail-on-overlap", "--output", str(path))
        self.assertEqual(status, 4)
        self.assertEqual(json.loads(report), json.loads(path.read_bytes()))
        self.assertEqual(self.invoke(*inputs)[0], 0)
        self.assertEqual(self.invoke(inputs[0], "--output", str(path))[0], 2)
        self.assertEqual(json.loads(report), json.loads(path.read_bytes()))
        for bad in ([inputs[0], inputs[0]], [inputs[0], "--fail-on-overlap"], ["missing"]):
            self.assertEqual(self.invoke(*bad)[0], 2)
