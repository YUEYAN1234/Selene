import asyncio
import io
import json
import tempfile
import threading
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

from backend import app as appmod
from backend import jobs, molecule


class EnvCase(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.jobs_dir = self.root / "jobs"
        self.data_dir = self.root / "data"
        self.uploads_dir = self.data_dir / "uploads"
        for d in (self.jobs_dir, self.data_dir, self.uploads_dir, self.data_dir / "dockings", self.data_dir / "tmp"):
            d.mkdir(parents=True, exist_ok=True)
        self.patches = [
            patch.object(jobs, "JOBS_DIR", self.jobs_dir),
            patch.object(jobs, "DATA_DIR", self.data_dir),
            patch.object(appmod, "DATA_DIR", self.data_dir),
            patch.object(appmod, "JOBS_DIR", self.jobs_dir),
            patch.object(appmod, "TMP_DIR", self.data_dir / "tmp"),
            patch.object(molecule, "UPLOADS_DIR", self.uploads_dir),
            patch.object(molecule, "DATA_DIR", self.data_dir),
        ]
        for p in self.patches:
            p.start()
            self.addCleanup(p.stop)


class FailureStateTests(EnvCase):
    def _job(self, jid="job_test", status="running", pending=True):
        jdir = self.jobs_dir / jid
        jdir.mkdir(parents=True, exist_ok=True)
        job = {
            "id": jid, "status": status, "phase": status, "progress": 1,
            "substrate": {"chains": [{"chain": "B", "type": "protein"}]},
            "results": [{"id": "design_1", "cif": str(jdir / "x.cif"),
                         "refold_status": "pending" if pending else "done", "evaluated": False}],
        }
        (jdir / "job.json").write_text(json.dumps(job))
        return job

    def test_recover_marks_interrupted_and_clears_pending(self):
        self._job("job_running", "running", pending=True)
        self._job("job_queued", "queued", pending=True)
        self._job("job_ok", "completed", pending=False)
        dd = self.data_dir / "dockings" / "dock_1"
        dd.mkdir(parents=True)
        (dd / "docking.json").write_text(json.dumps(
            {"id": "dock_1", "status": "running", "results": []}))
        recovered = jobs.recover_interrupted_jobs()
        self.assertEqual(sorted(recovered), ["dock_1", "job_queued", "job_running"])
        for jid in ("job_running", "job_queued"):
            j = jobs.load_job(jid)
            self.assertEqual(j["status"], "interrupted")
            self.assertEqual(j["results"][0]["refold_status"], "interrupted")
        self.assertEqual(jobs.load_job("job_ok")["status"], "completed")
        self.assertEqual(jobs.load_docking("dock_1")["status"], "interrupted")

    def test_all_failed_docking_is_failed_not_completed(self):
        job = self._job("job_dock", "completed", pending=False)
        dd = self.data_dir / "dockings" / "dock_fail"
        dd.mkdir(parents=True)
        dock = {"id": "dock_fail", "job_id": "job_dock", "status": "queued",
                "ligand": {"sdf": str(self.root / "lig.sdf")}, "engine": "vina",
                "result_ids": ["design_1"], "results": []}
        (dd / "docking.json").write_text(json.dumps(dock))
        with patch.object(jobs, "run_docking", side_effect=RuntimeError("boom")):
            jobs.run_docking_job("dock_fail")
        d = jobs.load_docking("dock_fail")
        self.assertEqual(d["status"], "failed")
        self.assertEqual(d["progress"], 100)
        self.assertEqual(d["counts"], {"total": 1, "succeeded": 0, "failed": 1})
        self.assertEqual(d["results"][0]["status"], "failed")
        self.assertNotIn("pending", [r.get("status") for r in d["results"]])

    def test_partial_docking_reports_partial(self):
        jdir = self.jobs_dir / "job_dock2"
        jdir.mkdir(parents=True)
        job = {"id": "job_dock2", "status": "completed", "substrate": {"chains": []},
               "results": [{"id": "design_1", "cif": "a"}, {"id": "design_2", "cif": "b"}]}
        (jdir / "job.json").write_text(json.dumps(job))
        dd = self.data_dir / "dockings" / "dock_part"
        dd.mkdir(parents=True)
        dock = {"id": "dock_part", "job_id": "job_dock2", "status": "queued",
                "ligand": {"sdf": str(self.root / "lig.sdf")}, "engine": "vina",
                "result_ids": ["design_1", "design_2"], "results": []}
        (dd / "docking.json").write_text(json.dumps(dock))

        def fake(cif, lig, wd, chains, hotspots, exhaustiveness=8):
            if cif == "a":
                raise RuntimeError("failed")
            return {"status": "ok", "best_affinity": -5.0}

        with patch.object(jobs, "run_docking", side_effect=fake):
            jobs.run_docking_job("dock_part")
        d = jobs.load_docking("dock_part")
        self.assertEqual(d["status"], "partial")
        self.assertEqual(d["counts"], {"total": 2, "succeeded": 1, "failed": 1})


class ZipTests(EnvCase):
    def test_zip_excludes_nested_archives_and_uses_unique_snapshots(self):
        jdir = self.jobs_dir / "job_zip"
        (jdir / "structures").mkdir(parents=True)
        (jdir / "structures" / "design_1.pdb").write_text("HETATM")
        (jdir / "structures" / "old.zip").write_bytes(b"PKfake")
        (jdir / "job.json").write_text(json.dumps({"id": "job_zip", "results": []}))
        p1 = jobs.zip_job("job_zip")
        p2 = jobs.zip_job("job_zip")
        self.assertNotEqual(p1, p2)
        for p in (p1, p2):
            with zipfile.ZipFile(p) as z:
                names = z.namelist()
                self.assertIn("structures/design_1.pdb", names)
                self.assertFalse(any(n.lower().endswith(".zip") for n in names))
            p.unlink()

    def test_concurrent_builds_are_valid(self):
        jdir = self.jobs_dir / "job_conc"
        (jdir / "structures").mkdir(parents=True)
        (jdir / "structures" / "design_1.pdb").write_text("x" * 200000)
        (jdir / "job.json").write_text(json.dumps({"id": "job_conc", "results": []}))
        results, errors = [], []

        def build():
            try:
                results.append(jobs.zip_job("job_conc"))
            except Exception as e:
                errors.append(e)

        threads = [threading.Thread(target=build) for _ in range(4)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        self.assertFalse(errors)
        self.assertEqual(len({str(p) for p in results}), 4)
        for p in results:
            with zipfile.ZipFile(p) as z:
                self.assertIsNone(z.testzip())
            p.unlink()


class _Resp:
    def __init__(self, status_code, headers, content):
        self.status_code = status_code
        self.headers = headers
        self.content = content
        self.text = content.decode("utf-8", errors="replace")

    def json(self):
        return json.loads(self.text)


class _AsgiClient:
    """Minimal in-process ASGI GET client (no httpx dependency)."""
    def __init__(self, app):
        self.app = app

    def get(self, path):
        async def call():
            messages = []
            first = True

            async def receive():
                nonlocal first
                if first:
                    first = False
                    return {"type": "http.request", "body": b"", "more_body": False}
                await asyncio.Event().wait()

            async def send(message):
                messages.append(message)

            scope = {
                "type": "http", "asgi": {"version": "3.0", "spec_version": "2.3"},
                "http_version": "1.1", "method": "GET", "scheme": "http",
                "path": path, "raw_path": path.encode(), "query_string": b"",
                "headers": [], "client": ("test", 123), "server": ("test", 80),
                "root_path": "",
            }
            await self.app(scope, receive, send)

            status = next(m["status"] for m in messages if m["type"] == "http.response.start")
            headers = next(m.get("headers", []) for m in messages if m["type"] == "http.response.start")
            body = b"".join(m.get("body", b"") for m in messages if m["type"] == "http.response.body")
            return status, headers, body

        status, headers, body = asyncio.run(call())
        return _Resp(status, headers, body)


class HttpTests(EnvCase):
    def setUp(self):
        super().setUp()
        self.client = _AsgiClient(appmod.app)

    def test_missing_resources_are_404_everywhere(self):
        urls = [
            "/api/jobs/nope", "/api/jobs/nope/download",
            "/api/jobs/nope/structure/design_1/pdb",
            "/api/uploads/nope", "/api/uploads/nope/structure",
            "/api/dockings/nope", "/api/dockings/nope/download",
            "/api/dockings/nope/structure/design_1/poses",
        ]
        for url in urls:
            with self.subTest(url=url):
                r = self.client.get(url)
                self.assertEqual(r.status_code, 404)

    def test_corrupted_nan_upload_returns_422(self):
        d = self.uploads_dir / "8ce1568fd2"
        d.mkdir(parents=True)
        (d / "info.json").write_text('{"upload_id":"8ce1568fd2","atoms":[{"x":NaN}]}')
        r = self.client.get("/api/uploads/8ce1568fd2")
        self.assertEqual(r.status_code, 422)
        r2 = self.client.get("/api/uploads/8ce1568fd2/structure")
        self.assertEqual(r2.status_code, 422)

    def test_corrupted_job_returns_422(self):
        d = self.jobs_dir / "job_bad"
        d.mkdir(parents=True)
        (d / "job.json").write_text('{"id":"job_bad","value":NaN}')
        self.assertEqual(self.client.get("/api/jobs/job_bad").status_code, 422)
        self.assertEqual(self.client.get("/api/jobs/job_bad/download").status_code, 422)

    def test_health_does_not_leak_paths(self):
        r = self.client.get("/api/health")
        self.assertEqual(r.status_code, 200)
        data = r.json()
        self.assertIn("ready", data)
        self.assertNotIn("jobs_dir", data)
        self.assertNotIn(str(Path.home()), r.text)

    def test_job_detail_hides_absolute_paths(self):
        jdir = self.jobs_dir / "job_paths"
        (jdir / "structures").mkdir(parents=True)
        job = {
            "id": "job_paths", "status": "completed", "phase": "completed",
            "substrate": {"filename": "s.pdb", "workdir": str(self.root / "up"),
                          "viewer_pdb": str(self.root / "up" / "v.pdb")},
            "results": [{"id": "design_1", "cif": str(jdir / "structures" / "a.cif")}],
            "logs": {"generate": str(jdir / "log.txt")}, "error": "failed reading /home/yy/secret",
        }
        (jdir / "job.json").write_text(json.dumps(job))
        r = self.client.get("/api/jobs/job_paths")
        self.assertEqual(r.status_code, 200)
        self.assertNotIn(str(self.root), r.text)
        self.assertNotIn("/home/yy", r.text)
        self.assertIn("<path>", r.text)

    def test_download_temp_file_is_cleaned_up(self):
        jdir = self.jobs_dir / "job_dl"
        (jdir / "structures").mkdir(parents=True)
        (jdir / "structures" / "design_1.pdb").write_text("x")
        (jdir / "job.json").write_text(json.dumps({"id": "job_dl", "results": []}))
        r = self.client.get("/api/jobs/job_dl/download")
        self.assertEqual(r.status_code, 200)
        leftovers = list(jdir.glob("*.tmp"))
        self.assertEqual(leftovers, [])
        with zipfile.ZipFile(io.BytesIO(r.content)) as z:
            self.assertIsNone(z.testzip())


class UploadTransactionTests(EnvCase):
    def test_failed_upload_leaves_no_directory(self):
        bad = self.root / "bad.sdf"
        bad.write_text("not a molecule")
        with self.assertRaises(Exception):
            molecule.parse_molecule_upload(bad, "bad.sdf")
        self.assertEqual(list(self.uploads_dir.iterdir()), [])

    def test_nan_record_rejected_on_load(self):
        d = self.uploads_dir / "nanup"
        d.mkdir(parents=True)
        (d / "info.json").write_text('{"upload_id":"nanup","x":NaN}')
        with self.assertRaises(Exception) as ctx:
            molecule.load_upload("nanup")
        self.assertIn("非有限", str(ctx.exception))
