"""Fast checks for the controller without R or a Seurat installation."""
import csv
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import peak


class Controller(unittest.TestCase):
    def run_grid(self, budget, *options):
        with tempfile.TemporaryDirectory() as root:
            source = Path(root) / "R" / "integration.R"
            source.parent.mkdir()
            source.touch()
            argv = ["peak.py", root, "--budget-mib", str(budget),
                    "--density", ".95", "--repeat-rate", ".75", *options]
            with patch("sys.argv", argv), patch("sys.stdout", io.StringIO()) as out:
                code = peak.main()
                return code, list(csv.DictReader(io.StringIO(out.getvalue())))

    @patch("peak.measure")
    def test_admission(self, measure):
        _, rows = self.run_grid(1)
        self.assertEqual([r["status"] for r in rows], ["skip_budget"] * 3)
        _, rows = self.run_grid(4096, "--rows", "771501", "--features", "1988")
        self.assertEqual(rows[0]["status"], "skip_index")
        self.assertEqual(rows[-1]["effective_width"], "82")
        _, rows = self.run_grid(4096, "--plan")
        self.assertEqual(rows[0]["status"], "planned")
        measure.assert_not_called()

    @patch("peak.measure")
    def test_mismatch(self, measure):
        def simulate(argv, log):
            Path(argv[-1]).write_bytes(b"abc" if argv[-3] != "100" else b"abd")
            return dict(peak_rss_bytes=123)

        measure.side_effect = simulate
        code, rows = self.run_grid(4096)
        self.assertEqual(code, 1)
        self.assertEqual([r["equality"] for r in rows], ["reference", "pass", "FAIL"])


if __name__ == "__main__":
    unittest.main()
