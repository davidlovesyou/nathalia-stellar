"""Offline checks for the preprint's paired comparisons."""
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory
import unittest

HERE = Path(__file__).resolve().parents[1] / "evidence"
audit = runpy.run_path(str(HERE / "check.py"))
prepare = runpy.run_path(str(HERE / "prepare.py"))["prepare"]


class TestEvidence(unittest.TestCase):
    def test_paired_controls(self):
        report = "\n".join(audit["check"]())
        for result in ("188/216", "Criteria unmet", "0/48 vs fixed form", "15/16 fits"):
            self.assertIn(result, report)

    def test_reject_changed_score(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "record.json").write_bytes((HERE / "record.json").read_bytes())
            (path / "correction.csv").write_bytes((HERE / "correction.csv").read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "correction.csv"):
                audit["check"](path)

    def test_reject_wrong_release_before_writing(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "I").mkdir()
            (path / "I" / "SHA256SUMS").write_bytes(b"")
            with self.assertRaisesRegex(ValueError, "manifest"):
                prepare(path, path / "new")
            self.assertFalse((path / "new").exists())

    def test_ties_and_duplicates(self):
        self.assertEqual(audit["wins"]([1, 1, 2], [2, 1, 1]), 1)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            audit["index"]([{"field": "1"}, {"field": "1"}], "field")
