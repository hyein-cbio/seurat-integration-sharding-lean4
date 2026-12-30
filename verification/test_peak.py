"""Fast checks for the controller without R or a Seurat installation."""
import csv
import io
import os
from pathlib import Path
import signal
import sys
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
            log.write_text("0.1\t1\t4.5.0\t1.7-3")
            return 0, 123

        measure.side_effect = simulate
        code, rows = self.run_grid(4096)
        self.assertEqual(code, 1)
        self.assertEqual([r["equality"] for r in rows], ["reference", "pass", "FAIL"])

    def test_failed_worker_over_budget_stops_grid(self):
        rss = 4096 * peak.MIB + 1
        for status in (1 << 8, signal.SIGKILL, 0):
            with self.subTest(status=status), patch("sys.stderr", io.StringIO()):
                def simulate(argv, log):
                    log.write_text("invalid report")
                    return status, rss

                with patch("peak.measure", side_effect=simulate) as measure:
                    code, rows = self.run_grid(4096)
                measure.assert_called_once()
                self.assertEqual(code, 1)
                self.assertEqual(rows[0]["status"], "error")
                self.assertEqual(int(rows[0]["peak_rss_bytes"]), rss)

    def test_parent_only_cancellation_reaps_child(self):
        # A real worker notifies only the controller, then stays alive unless killed.
        for sig, error in ((signal.SIGINT, KeyboardInterrupt), (signal.SIGTERM, SystemExit)):
            with self.subTest(signal=sig), tempfile.TemporaryDirectory() as tmp:
                log = Path(tmp) / "pid"
                worker = ("import os, time; print(os.getpid(), flush=True); "
                          f"os.kill({os.getpid()}, {int(sig)}); time.sleep(5)")
                handler = signal.signal(signal.SIGTERM, peak.terminate)
                interrupt = signal.signal(signal.SIGINT, signal.default_int_handler)
                mask = signal.pthread_sigmask(signal.SIG_BLOCK, [])
                try:
                    with self.assertRaises(error):
                        peak.measure([sys.executable, "-c", worker], log)
                    with self.assertRaises(ChildProcessError):
                        os.waitpid(int(log.read_text()), os.WNOHANG)
                    self.assertEqual(signal.pthread_sigmask(signal.SIG_BLOCK, []), mask)
                finally:
                    signal.signal(signal.SIGINT, interrupt)
                    signal.signal(signal.SIGTERM, handler)


if __name__ == "__main__":
    unittest.main()
