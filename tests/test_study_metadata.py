"""Offline checks for the local study configuration and evidence readers."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from proteinwork.cm_panel import _read_panel
from proteinwork.cm_study import _PROTOCOL, _PROTOCOL_DIGEST
from proteinwork.validation import read_json


class StudyMetadataTests(unittest.TestCase):
    def test_protocol_is_absolute_and_matches_frozen_bytes(self):
        self.assertTrue(_PROTOCOL.is_absolute())
        self.assertEqual(sha256(_PROTOCOL.read_bytes()).hexdigest(), _PROTOCOL_DIGEST)
        self.assertEqual(read_json(_PROTOCOL)["study_id"], "cm_p1_hit_budget_v1")

    def test_invalid_metadata_fails_before_loading_other_records(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for text, message in [('{"id":1,"id":2}', "Duplicate"), ('{"value":1e999}', "Nonfinite")]:
                (folder / "panel.json").write_text(text, encoding="utf-8")
                with self.subTest(text=text), self.assertRaisesRegex(ValueError, message):
                    _read_panel(folder)
