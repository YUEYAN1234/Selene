import shutil
import subprocess
import unittest
from pathlib import Path


class FrontendSimulationTests(unittest.TestCase):
    def test_frontend_state_and_request_order(self):
        runtime = shutil.which("node") or shutil.which("bun")
        if not runtime:
            self.skipTest("no JavaScript runtime (node/bun) installed")
        script = Path(__file__).with_name("frontend_sim.mjs")
        proc = subprocess.run([runtime, str(script)], capture_output=True, text=True, timeout=60)
        self.assertEqual(proc.returncode, 0, proc.stdout + "\n" + proc.stderr)
        self.assertIn("frontend simulation ok", proc.stdout)
