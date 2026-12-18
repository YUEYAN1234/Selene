import json, os, shutil, tempfile, uuid, zipfile
from datetime import datetime
from pathlib import Path
from typing import Optional
from fastapi import FastAPI, File, Form, UploadFile, HTTPException, Body, Query, BackgroundTasks
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from starlette.concurrency import run_in_threadpool

from .config import (FRONTEND_DIR, DATA_DIR, UPLOADS_DIR, VINA_BIN, RFD4_GENERATE, JOBS_DIR,
                     DataCorruptedError, MAX_UPLOAD_BYTES, MAX_SMILES_CHARS, RF4_ROOT)
from .molecule import parse_molecule_upload, load_upload
from .jobs import (create_design_job, load_job, list_jobs, create_docking_job,
                   load_docking, list_dockings, zip_job, update_job, save_job,
                   recover_interrupted_jobs)
from . import jobs as jobmod

app = FastAPI(title="Selene · 蛋白质设计平台")
app.mount("/static", StaticFiles(directory=str(FRONTEND_DIR)), name="static")

TMP_DIR = DATA_DIR / "tmp"
TMP_DIR.mkdir(exist_ok=True)


@app.on_event("startup")
def _startup():
    recover_interrupted_jobs()


def _safe_msg(exc):
    msg = str(exc)
    for root in (str(DATA_DIR), str(Path.home()), str(RF4_ROOT)):
        if root and root not in ("/", "."):
            msg = msg.replace(root, "<path>")
    return msg[:500]


import re as _re
_ABS_PATH_RE = _re.compile(r"/(?:home|tmp|data)/[^\s\"'\`,;:)\]]+")


def _public(obj):
    """Recursively hide absolute filesystem paths from API responses."""
    if isinstance(obj, dict):
        return {k: _public(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_public(v) for v in obj]
    if isinstance(obj, str):
        for root in (str(DATA_DIR), str(Path.home()), str(RF4_ROOT)):
            if root and root not in ("/", "."):
                obj = obj.replace(root, "<path>")
        return _ABS_PATH_RE.sub("<path>", obj)
    return obj


def _load_or_http(fn, *args):
    """Map storage failures to consistent HTTP errors without leaking paths."""
    try:
        return fn(*args)
    except FileNotFoundError:
        raise HTTPException(404, "资源不存在")
    except DataCorruptedError:
        raise HTTPException(422, "记录数据损坏，无法读取")
    except HTTPException:
        raise
    except Exception:
        raise HTTPException(500, "读取数据时发生内部错误")


def _too_large(limit=MAX_UPLOAD_BYTES):
    raise HTTPException(413, f"文件超过大小限制（{limit // (1024 * 1024)} MiB）")


@app.get("/")
def index():
    return FileResponse(str(FRONTEND_DIR / "index.html"), headers={"Cache-Control": "no-cache"})


@app.get("/api/health/live")
def health_live():
    return {"ok": True, "status": "alive"}


@app.get("/api/health")
def health():
    deps = {
        "rfd4": RFD4_GENERATE.exists(),
        "vina": VINA_BIN.exists(),
    }
    return {
        "ok": True,
        "status": "ok",
        "ready": all(deps.values()),
        "dependencies": deps,
        # Backward-compatible flat fields for clients holding older app.js.
        "rfd4": deps["rfd4"],
        "vina": deps["vina"],
    }


@app.post("/api/upload")
async def upload(file: Optional[UploadFile] = File(None), smiles: Optional[str] = Form(None)):
    if file is None and not smiles:
        raise HTTPException(400, "请上传分子文件或输入 SMILES")
    if smiles is not None and len(smiles) > MAX_SMILES_CHARS:
        raise HTTPException(413, "SMILES 文本过长")
    tmp_path = TMP_DIR / ("up_" + uuid.uuid4().hex)
    filename = "molecule.smi"
    try:
        if file is not None:
            filename = file.filename or "molecule"
            data = await file.read(MAX_UPLOAD_BYTES + 1)
            if len(data) == 0:
                raise HTTPException(400, "上传文件为空")
            if len(data) > MAX_UPLOAD_BYTES:
                _too_large()
            tmp_path.write_bytes(data)
        else:
            tmp_path.write_text(smiles or "")
        info = await run_in_threadpool(parse_molecule_upload, tmp_path, filename,
                                       smiles if not file else None)
        # Ensure the response is JSON-serialisable without NaN/Infinity.
        json.dumps(info, ensure_ascii=False, allow_nan=False)
        return _public(info)
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(400, _safe_msg(e)) from e
    finally:
        try:
            tmp_path.unlink()
        except Exception:
            pass


@app.get("/api/uploads/{upload_id}")
def get_upload(upload_id: str):
    u = _load_or_http(load_upload, upload_id)
    try:
        json.dumps(u, ensure_ascii=False, allow_nan=False)
    except (TypeError, ValueError):
        raise HTTPException(422, "上传记录包含非有限数值，无法显示，请重新上传")
    return _public(u)


@app.get("/api/uploads/{upload_id}/structure")
def upload_structure(upload_id: str, fmt: str = "pdb"):
    if fmt not in ("pdb", "sdf"):
        raise HTTPException(400, "不支持的格式")
    u = _load_or_http(load_upload, upload_id)
    p = u.get("viewer_pdb") if fmt == "pdb" else (u.get("viewer_sdf") or u.get("viewer_pdb"))
    if not p or not Path(p).exists():
        raise HTTPException(404, "结构文件不存在")
    media = "chemical/x-pdb" if fmt == "pdb" else "chemical/x-mdl-sdfile"
    return FileResponse(p, media_type=media)


@app.post("/api/design")
def design(payload: dict = Body(...)):
    try:
        upload_id = payload.get("upload_id")
        hotspots = payload.get("hotspot_ids") or payload.get("hotspot_atom_ids") or []
        if not upload_id:
            raise ValueError("缺少 upload_id")
        if not hotspots:
            raise ValueError("请选择至少一个热点原子")
        if not isinstance(hotspots, list) or len(hotspots) > 200:
            raise ValueError("热点原子数量不合理")
        length_min = int(payload.get("length_min", 60))
        length_max = int(payload.get("length_max", 100))
        num_designs = int(payload.get("num_designs", 2))
        seed = int(payload.get("seed", 42))
        if not (10 <= length_min <= 600 and 10 <= length_max <= 600):
            raise ValueError("蛋白长度需在 10-600 之间")
        if length_max < length_min:
            raise ValueError("最大长度不能小于最小长度")
        if length_max - length_min > 200:
            raise ValueError("最大与最小氨基酸数之差不能超过 200")
        if not -2**31 <= seed < 2**32:
            raise ValueError("随机种子超出范围")
        try:
            hs = [int(x) for x in hotspots]
        except (TypeError, ValueError):
            raise ValueError("热点原子编号必须为整数")
        job = create_design_job(upload_id, hs, length_min, length_max, num_designs, seed)
        return {"job_id": job["id"], "job": _public(job)}
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(400, _safe_msg(e))


@app.get("/api/jobs")
def get_jobs(limit: Optional[int] = Query(None, ge=1, le=200),
             offset: int = Query(0, ge=0)):
    all_jobs = list_jobs()
    total = len(all_jobs)
    jobs = all_jobs[offset:] if limit is None else all_jobs[offset:offset + limit]
    return {"jobs": jobs, "total": total}


def _live_timing(task):
    """Use server time for polling clients, even when their time zones differ."""
    if task.get("status") not in ("running", "queued"):
        return
    now = datetime.now()
    start = task.get("started_at") or task.get("created_at")
    if start:
        task["elapsed_seconds"] = max(0, int((now - datetime.fromisoformat(start)).total_seconds()))
    if task.get("eta_seconds") and task.get("updated_at"):
        age = int((now - datetime.fromisoformat(task["updated_at"])).total_seconds())
        remaining = task["eta_seconds"] - max(0, age)
        task["eta_seconds"] = remaining if remaining > 0 else None


@app.get("/api/jobs/{job_id}")
def get_job(job_id: str):
    j = _load_or_http(load_job, job_id)
    j = json.loads(json.dumps(j, ensure_ascii=False, allow_nan=False))
    if isinstance(j.get("substrate"), dict):
        j["substrate"].pop("atoms", None)
    _live_timing(j)
    return _public(j)


@app.get("/api/jobs/{job_id}/structure/{result_id}/{kind}")
def job_structure(job_id: str, result_id: str, kind: str):
    if kind not in ("pdb", "cif", "refold_pdb", "refold_cif"):
        raise HTTPException(400, "不支持的结构类型")
    j = _load_or_http(load_job, job_id)
    r = next((x for x in j.get("results", []) if x.get("id") == result_id), None)
    if not r:
        raise HTTPException(404, "结果不存在")
    mapping = {
        "pdb": r.get("pdb"), "cif": r.get("cif"),
        "refold_pdb": r.get("refolded_pdb"), "refold_cif": r.get("refolded_cif"),
    }
    p = mapping.get(kind)
    if not p or not Path(p).exists():
        raise HTTPException(404, "结构文件尚不存在")
    media = "chemical/x-pdb" if kind.endswith("pdb") else "chemical/x-cif"
    return FileResponse(p, media_type=media, headers={"Cache-Control": "no-store"})


def _remove_file(path: str):
    try:
        Path(path).unlink(missing_ok=True)
    except Exception:
        pass


@app.get("/api/jobs/{job_id}/download")
def job_download(job_id: str, background: BackgroundTasks):
    try:
        z = zip_job(job_id)
    except FileNotFoundError:
        raise HTTPException(404, "任务不存在")
    except DataCorruptedError:
        raise HTTPException(422, "任务记录损坏，无法打包")
    except Exception:
        raise HTTPException(500, "打包失败")
    background.add_task(_remove_file, str(z))
    return FileResponse(str(z), filename=f"{job_id}_results.zip", media_type="application/zip")


# ---- docking ----

@app.post("/api/jobs/{job_id}/dock")
async def dock(job_id: str,
               result_ids: str = Form(...),
               exhaustiveness: int = Form(8),
               file: Optional[UploadFile] = File(None),
               upload_id: Optional[str] = Form(None),
               smiles: Optional[str] = Form(None)):
    tmp_path = None
    try:
        if not (1 <= exhaustiveness <= 32):
            raise ValueError("exhaustiveness 需在 1-32 之间")
        if smiles is not None and len(smiles) > MAX_SMILES_CHARS:
            raise ValueError("SMILES 文本过长")
        ids = json.loads(result_ids) if isinstance(result_ids, str) else result_ids
        if isinstance(ids, str):
            ids = [ids]
        if not isinstance(ids, list) or not ids:
            raise ValueError("请选择至少一个候选蛋白")
        if not file and not upload_id and not smiles:
            raise ValueError("请上传用于对接的配体分子文件或 SMILES")
        if upload_id:
            u = _load_or_http(load_upload, upload_id)
            chain_types = {c.get("type") for c in u.get("chains", [])}
            if u.get("kind") == "ligand":
                lig_path = Path(u.get("sdf") or u.get("viewer_sdf") or "")
                lig_name = "ligand.sdf"
                if not lig_path.exists():
                    raise ValueError("所选配体不是小分子或缺少 SDF")
            elif u.get("kind") == "macromolecule" and (chain_types & {"dna", "rna"}):
                lig_path = Path(u.get("cif") or "")
                lig_name = "ligand.cif"
                if not lig_path.exists():
                    raise ValueError("核酸底物结构文件不存在")
            else:
                raise ValueError("对接底物需为小分子（SDF/MOL/MOL2/SMILES）或核酸大分子（DNA/RNA）；蛋白-蛋白对接暂不支持")
            smiles_text = None
        else:
            tmp_path = TMP_DIR / ("docklig_" + uuid.uuid4().hex)
            if file is not None:
                lig_name = file.filename or "ligand.sdf"
                data = await file.read(MAX_UPLOAD_BYTES + 1)
                if not data:
                    raise ValueError("上传文件为空")
                if len(data) > MAX_UPLOAD_BYTES:
                    _too_large()
                tmp_path.write_bytes(data)
            else:
                lig_name = "ligand.smi"
                tmp_path.write_text(smiles or "")
            smiles_text = smiles if not file else None
            d = await run_in_threadpool(create_docking_job, job_id, ids, tmp_path, lig_name,
                                        smiles_text=smiles_text, exhaustiveness=exhaustiveness)
            return _public(d)
        d = await run_in_threadpool(create_docking_job, job_id, ids, lig_path, lig_name,
                                    exhaustiveness=exhaustiveness)
        return _public(d)
    except HTTPException:
        raise
    except FileNotFoundError:
        raise HTTPException(404, "任务或上传不存在")
    except DataCorruptedError:
        raise HTTPException(422, "记录数据损坏，无法读取")
    except Exception as e:
        raise HTTPException(400, _safe_msg(e))
    finally:
        if tmp_path is not None:
            _remove_file(str(tmp_path))


@app.get("/api/jobs/{job_id}/dockings")
def job_dockings(job_id: str):
    _load_or_http(load_job, job_id)
    return {"dockings": list_dockings(job_id)}


@app.get("/api/dockings/{dock_id}")
def get_docking(dock_id: str):
    d = _load_or_http(load_docking, dock_id)
    if isinstance(d.get("ligand"), dict):
        d["ligand"].pop("atoms", None)
    _live_timing(d)
    return _public(d)


@app.get("/api/dockings/{dock_id}/structure/{result_id}/{kind}")
def docking_structure(dock_id: str, result_id: str, kind: str):
    if kind not in ("poses", "receptor", "log"):
        raise HTTPException(400, "不支持的文件类型")
    d = _load_or_http(load_docking, dock_id)
    r = next((x for x in d.get("results", []) if x.get("result_id") == result_id), None)
    if not r:
        raise HTTPException(404, "结果不存在")
    mapping = {"poses": r.get("poses_pdb"), "receptor": r.get("receptor_pdb"),
               "log": r.get("vina_log")}
    p = mapping.get(kind)
    if not p or not Path(p).exists():
        raise HTTPException(404, "文件不存在")
    if kind == "log":
        return FileResponse(p, media_type="text/plain")
    return FileResponse(p, media_type="chemical/x-pdb", headers={"Cache-Control": "no-store"})


@app.get("/api/dockings/{dock_id}/download")
def docking_download(dock_id: str, background: BackgroundTasks):
    _load_or_http(load_docking, dock_id)
    dd = DATA_DIR / "dockings" / dock_id
    zpath = dd / f".{dock_id}.{uuid.uuid4().hex}.zip.tmp"
    seen = set()
    try:
        with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
            for p in sorted(dd.rglob("*")):
                if not p.is_file() or p.suffix.lower() in (".zip", ".tmp"):
                    continue
                arc = str(p.relative_to(dd))
                if arc in seen:
                    continue
                seen.add(arc)
                z.write(p, arc)
    except Exception:
        _remove_file(str(zpath))
        raise HTTPException(500, "打包失败")
    background.add_task(_remove_file, str(zpath))
    return FileResponse(str(zpath), filename=f"{dock_id}.zip", media_type="application/zip")
