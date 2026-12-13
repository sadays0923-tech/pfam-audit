"""Smoke tests for pfam-audit (run with: python -m unittest discover -s tests)."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pfam_audit.cli import main
from pfam_audit.stats import bh, empirical_p, vif_from_rho

HERE = Path(__file__).resolve().parent.parent
EX = HERE / "examples"


class TestStats(unittest.TestCase):
    def test_bh_monotone(self):
        q = bh([0.01, 0.04, 0.03, 0.2])
        self.assertTrue(np.all(np.diff(np.sort(q)) >= -1e-12))

    def test_empirical_p_two_sided(self):
        null = np.zeros(1000)
        p = empirical_p(null, 1.0)
        self.assertLess(p, 0.01)

    def test_vif(self):
        self.assertEqual(vif_from_rho(0.0, 10), 1.0)
        self.assertAlmostEqual(vif_from_rho(0.1, 11), 2.0, places=6)


class TestCli(unittest.TestCase):
    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            rc = main([
                "test",
                "--counts", str(EX / "counts.csv"),
                "--de", str(EX / "de.csv"),
                "--families", str(EX / "families.csv"),
                "--out", tmp,
                "--permutations", "2000",
                "--group-a", "ctrl_1", "ctrl_2", "ctrl_3",
                "--group-b", "case_1", "case_2", "case_3",
            ])
            self.assertEqual(rc, 0)
            out = Path(tmp)
            self.assertTrue((out / "pfam_audit_cells.csv").exists())
            self.assertTrue((out / "pfam_audit_report.md").exists())
            text = (out / "pfam_audit_cells.csv").read_text(encoding="utf-8")
            self.assertIn("SAUR", text)


if __name__ == "__main__":
    unittest.main()
