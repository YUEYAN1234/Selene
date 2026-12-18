import sys
import tempfile
import unittest
from datetime import datetime
from pathlib import Path
from unittest.mock import patch

from backend import app, jobs, molecule


class TaskTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_length_bounds(self):
        upload = {"cif": "test.cif", "chains": [{"chain": "L", "resids": [1], "type": "ligand"}],
                  "atoms": [{"serial": 1, "chain": "L", "resname": "X", "resid": 1, "atom_name": "A"}]}
        for low, high in [(400, 600), (600, 600)]:
            result = molecule.build_design_spec(upload, [1], low, high, self.root / "spec.yaml")
            self.assertEqual(result["length_max"], 600)
        for low, high in [(400, 601), (399, 600), (10, 9), (9, 100)]:
            with self.assertRaises(ValueError):
                molecule.build_design_spec(upload, [1], low, high, self.root / "spec.yaml")

    def test_batch_size(self):
        ids = [str(i) for i in range(21)]
        job = {"results": [{"id": i} for i in ids]}
        with patch.object(jobs, "DATA_DIR", self.root), patch.object(jobs, "load_job", return_value=job), \
             patch.object(jobs, "parse_molecule_upload", return_value={"kind": "ligand"}), \
             patch.object(jobs.threading, "Thread") as worker:
            with self.assertRaisesRegex(ValueError, "20"):
                jobs.create_docking_job("test", ids, self.root, "test")
            worker.assert_not_called()
            task = jobs.create_docking_job("test", ids[:20], self.root, "test")
            self.assertEqual(jobs.load_docking(task["id"])["result_ids"], ids[:20])
            self.assertEqual(jobs.list_dockings("test")[0]["id"], task["id"])
            self.assertEqual(jobs.list_dockings("other"), [])
            worker.return_value.start.assert_called_once()

    def test_output_count_and_phase_eta(self):
        tick = jobs._output_progress("test", self.root, "*.out", 4, 60, 95, "test")
        with patch.object(jobs, "update_job") as update, \
             patch.object(jobs.time, "monotonic", side_effect=[100, 110, 130]):
            (self.root / "0.out").touch()
            tick()
            update.assert_not_called()
            (self.root / "0.out").write_text("ok")
            tick()
            self.assertIsNone(update.call_args.kwargs["eta_seconds"])
            tick()
            self.assertEqual(update.call_count, 1)
            (self.root / "1.out").write_text("ok")
            tick()
            self.assertEqual(update.call_args.kwargs["progress"], 77.5)
            self.assertEqual(update.call_args.kwargs["eta_seconds"], 20)
            for n in range(2, 4):
                (self.root / f"{n}.out").write_text("ok")
            tick()
            self.assertEqual(update.call_args.kwargs["progress"], 95)
            self.assertIsNone(update.call_args.kwargs["eta_seconds"])

    def test_countdown_and_duration(self):
        task = dict(status="running", started_at="2026-01-01T10:00:00",
                    updated_at="2026-01-01T10:01:00", eta_seconds=20)
        with patch.object(app, "datetime", wraps=datetime) as clock:
            clock.now.return_value = datetime(2026, 1, 1, 10, 1, 8)
            app._live_timing(task)
            self.assertEqual(task["elapsed_seconds"], 68)
            self.assertEqual(task["eta_seconds"], 12)

    def test_silent_process_still_reports_progress(self):
        ticks = []
        cmd = [sys.executable, "-c", "import time; time.sleep(2.3)"]
        code = jobs._run_logged(cmd, self.root, self.root / "test.log",
                                lambda: ticks.append(1), timeout=10, env=None)
        self.assertEqual(code, 0)
        self.assertTrue(ticks)
