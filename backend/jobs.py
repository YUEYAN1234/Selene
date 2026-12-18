import json, os, re, shutil, subprocess, threading, time, traceback, zipfile, datetime, uuid
from pathlib import Path
from typing import Any
import csv

import gemmi

from .config import (JOBS_DIR, RF4_ROOT, RFD4_REPO, RFD4_GENERATE, RFD4_EVALUATE,
                     RF4_ENV, DATA_DIR, STD_AA, DataCorruptedError, MAX_QUEUE_DEPTH)
from .molecule import build_design_spec, parse_molecule_upload, _write_pdb_from_atoms, load_upload
from .metrics import (read_structure, identify_design_chain, get_substrate_chains,
                      sequence_of_chain, count_unknown_residues, ca_step_metrics,
                      compute_bsa, compute_screen_score, compute_rmsd_metrics, hotspot_contacts, parse_eval_csv)
from .docking import run_docking, run_nucleic_acid_docking

QUEUE = []
QUEUE_COND = threading.Condition()
WORKER_STARTED = False
DOCK_JOBS = {}
DOCK_SLOTS = threading.BoundedSemaphore(int(os.environ.get("SELENE_MAX_CONCURRENT_DOCK", "1")))
ACTIVE_STATUSES = ("queued", "running")


def now_iso():
    return datetime.datetime.now().isoformat(timespec="seconds")


def _loads_strict(text):
    def reject(token):
        raise DataCorruptedError(f"记录包含非有限数值: {token}")
    try:
        return json.loads(text, parse_constant=reject)
    except DataCorruptedError:
        raise
    except Exception as e:
        raise DataCorruptedError(f"记录无法解析: {e}") from e


def _dumps_strict(obj, **kw):
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, **kw)


def recover_interrupted_jobs():
    """Mark tasks left queued/running by a previous process as interrupted."""
    recovered = []
    for p in JOBS_DIR.glob("*/job.json"):
        try:
            job = _loads_strict(p.read_text())
        except DataCorruptedError:
            continue
        if job.get("status") in ACTIVE_STATUSES:
            for r in job.get("results", []):
                if r.get("refold_status") == "pending":
                    r["refold_status"] = "interrupted"
            job.update(status="interrupted", phase="interrupted",
                       message="服务重启导致任务中断，请重新提交",
                       error="服务进程重启，任务未完成", updated_at=now_iso())
            p.write_text(_dumps_strict(job, indent=2))
            recovered.append(job["id"])
    for p in (DATA_DIR / "dockings").glob("*/docking.json"):
        try:
            d = _loads_strict(p.read_text())
        except DataCorruptedError:
            continue
        if d.get("status") in ACTIVE_STATUSES:
            for r in d.get("results", []):
                if r.get("status") in ACTIVE_STATUSES or r.get("status") == "pending":
                    r["status"] = "failed"
                    r["error"] = r.get("error") or "服务重启导致任务中断"
            d.update(status="interrupted", message="服务重启导致对接中断，请重新提交",
                     error="服务进程重启，对接未完成", updated_at=now_iso())
            p.write_text(_dumps_strict(d, indent=2))
            recovered.append(d["id"])
    return recovered


def _eval_source_stem(example_id):
    """Extract source design stem from an RFD4 evaluation example id (design_1_generated_ab12cd34 -> design_1)."""
    m = re.fullmatch(r"(.+)_generated(?:_[0-9A-Fa-f]+)?", str(example_id or ""))
    return m.group(1) if m else None


def build_eval_lookup(eval_map):
    """Map results to evaluations by exact source stem; report ambiguous duplicates."""
    by_stem = {}
    conflicts = set()
    for eid, ev in eval_map.items():
        src = _eval_source_stem(eid)
        if src is None:
            continue
        if src in by_stem or src in conflicts:
            conflicts.add(src)
            by_stem.pop(src, None)
        else:
            by_stem[src] = ev
    return by_stem, conflicts


def job_path(job_id: str) -> Path:
    return JOBS_DIR / job_id / "job.json"


def load_job(job_id: str) -> dict:
    p = job_path(job_id)
    if not p.exists():
        raise FileNotFoundError("任务不存在")
    return _loads_strict(p.read_text())


def save_job(job: dict):
    p = job_path(job["id"])
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(f".{p.name}.{uuid.uuid4().hex}.tmp")
    tmp.write_text(_dumps_strict(job, indent=2))
    os.replace(tmp, p)


def update_job(job_id: str, **fields):
    job = load_job(job_id)
    job.update(fields)
    job["updated_at"] = now_iso()
    save_job(job)
    return job


def list_jobs(limit=None, offset=0):
    out = []
    paths = sorted(JOBS_DIR.glob("*/job.json"), key=lambda x: x.stat().st_mtime, reverse=True)
    if offset:
        paths = paths[offset:]
    if limit is not None:
        paths = paths[:limit]
    for p in paths:
        try:
            j = json.loads(p.read_text())
            out.append({"id": j.get("id"), "created_at": j.get("created_at"), "status": j.get("status"),
                        "phase": j.get("phase"), "progress": j.get("progress"),
                        "eta_seconds": j.get("eta_seconds"), "message": j.get("message"),
                        "substrate": {"filename": j.get("substrate", {}).get("filename"),
                                      "substrate_type": j.get("substrate", {}).get("substrate_type")},
                        "params": j.get("params"), "n_results": len(j.get("results", [])),
                        "counts": j.get("counts"),
                        "best_affinity": j.get("best_docking_affinity")})
        except Exception:
            pass
    return out


def create_design_job(upload_id: str, hotspot_ids: list[int], length_min: int, length_max: int,
                      num_designs: int, seed: int) -> dict:
    upload = load_upload(upload_id)
    if num_designs < 1 or num_designs > 50:
        raise ValueError("生成条数需在 1-50 之间")
    if len(QUEUE) >= MAX_QUEUE_DEPTH:
        raise ValueError("任务队列已满，请稍后重试")
    job_id = "job_" + datetime.datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:5]
    jdir = JOBS_DIR / job_id
    jdir.mkdir(parents=True, exist_ok=True)
    spec_meta = build_design_spec(upload, hotspot_ids, int(length_min), int(length_max), jdir / "design_spec.yaml")
    job = {
        "id": job_id, "created_at": now_iso(), "updated_at": now_iso(),
        "status": "queued", "phase": "queued", "progress": 0, "eta_seconds": None,
        "message": "任务已加入队列", "error": None,
        "substrate": upload,
        "params": {
            "hotspot_atom_ids": [int(x) for x in hotspot_ids],
            "hotspot_ids": [int(x) for x in hotspot_ids],
            "length_min": int(length_min), "length_max": int(length_max),
            "num_designs": int(num_designs), "seed": int(seed),
        },
        "spec": spec_meta,
        "design_dir": str(jdir / "design"),
        "refold_dir": str(jdir / "refold"),
        "results": [],
        "timings": {},
        "logs": {},
    }
    save_job(job)
    with QUEUE_COND:
        QUEUE.append(job_id)
        QUEUE_COND.notify()
    ensure_worker()
    return job


def ensure_worker():
    global WORKER_STARTED
    if WORKER_STARTED:
        return
    WORKER_STARTED = True
    t = threading.Thread(target=_worker_loop, daemon=True)
    t.start()


def _worker_loop():
    while True:
        with QUEUE_COND:
            while not QUEUE:
                QUEUE_COND.wait()
            job_id = QUEUE.pop(0)
        try:
            run_design_job(job_id)
        except Exception as e:
            try:
                update_job(job_id, status="failed", phase="failed", message="任务失败", error=f"{type(e).__name__}: {e}")
            except Exception:
                pass


def _env_for_rfd4():
    # capture environment produced by sourcing rfd4_env.sh
    cmd = f'source "{RF4_ENV}" && /usr/bin/env -0'
    p = subprocess.run(["bash", "-c", cmd], capture_output=True, timeout=60)
    env = {}
    for item in p.stdout.split(b"\0"):
        if b"=" in item:
            k, v = item.split(b"=", 1)
            env[k.decode(errors="ignore")] = v.decode(errors="ignore")
    # Use bwrap-based apptainer compatibility wrapper for the extracted OF3 runtime
    wrapper_dir = str(DATA_DIR.parent / "tools")
    env["PATH"] = wrapper_dir + ":" + env.get("PATH", "")
    env["HF_HUB_OFFLINE"] = "1"
    env["TRANSFORMERS_OFFLINE"] = "1"
    env["HF_HUB_ETAG_TIMEOUT"] = "5"
    return env


def _run_logged(cmd, cwd, log_path: Path, on_tick, timeout, env):
    # Output files appear while the subprocess is quiet. Poll independently of stdout.
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("wb") as lf, subprocess.Popen(
        cmd, cwd=str(cwd), stdout=lf, stderr=subprocess.STDOUT, env=env
    ) as process:
        deadline = time.monotonic() + timeout
        try:
            while True:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise TimeoutError("子进程运行超时")
                try:
                    return process.wait(timeout=min(2, remaining))
                except subprocess.TimeoutExpired:
                    on_tick()
        except BaseException:
            process.kill()
            raise


def _output_progress(job_id, directory, pattern, total, start, end, label):
    """Count written outputs. Estimate this stage only, excluding initial startup."""
    previous = 0
    first_time = first_count = None

    def tick():
        nonlocal previous, first_time, first_count
        try:
            done = min(total, sum(1 for path in directory.glob(pattern) if path.stat().st_size))
        except OSError:
            # Files may be replaced between directory enumeration and stat.
            return
        if done <= previous:
            return
        now = time.monotonic()
        eta = None
        if first_time is None:
            first_time, first_count = now, done
        elif done < total:
            eta = round((now - first_time) * (total - done) / (done - first_count))
        update_job(job_id, progress=round(start + (end - start) * done / total, 1),
                   eta_seconds=eta, message=f"{label} · 已输出 {done}/{total}")
        previous = done

    return tick


def _write_design_viewer(design_cif: Path, out_pdb: Path):
    st = read_structure(design_cif)
    st.write_pdb(str(out_pdb))
    return st


def _refold_tag(substrate: dict) -> str:
    chains = substrate.get("chains", [])
    types = {c["type"] for c in chains}
    if "dna" in types:
        return "dna_refolding"
    if "ligand" in types or "protein_ligand" in str(substrate.get("substrate_type")):
        return "sm_binder_refolding"
    if "protein" in types:
        return "ppi_refolding"
    return "unconditional_refolding"


def run_design_job(job_id: str):
    job = load_job(job_id)
    try:
        update_job(job_id, status="running", phase="generating", progress=2,
                   message="正在加载 RFD4-Proteina 并生成候选蛋白", started_at=now_iso())
        jdir = JOBS_DIR / job_id
        design_dir = Path(job["design_dir"])
        design_dir.mkdir(parents=True, exist_ok=True)
        log_path = jdir / "logs" / "rfd4_generate.log"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        job = load_job(job_id)
        job["logs"]["generate"] = str(log_path)
        save_job(job)

        env = _env_for_rfd4()
        n = job["params"]["num_designs"]
        seed = job["params"]["seed"]
        spec_path = jdir / "design_spec.yaml"
        cmd = [str(RFD4_GENERATE),
               "inference_experiment=quickstart", "inference_backend=native",
               f"inputs={spec_path}", f"out_dir={design_dir}", f"hydra.run.dir={design_dir}/hydra",
               f"seed={seed}", f"num_replicates={n}", "batch_size=1", "num_workers=0",
               "prevalidate_inputs=true", "compile_lengths=null", "recycle_strategy=medium/front_loaded",
               "generation.args.nsteps=60", "skip_existing=true"]
        t0 = time.time()
        progress = _output_progress(job_id, design_dir / "inference_samples",
                                    "*/*_generated.cif", n, 2, 58, "生成")
        rc = _run_logged(cmd, RFD4_REPO, log_path, progress, timeout=7200, env=env)
        design_seconds = time.time() - t0
        if rc != 0:
            tail = log_path.read_text(errors="ignore")[-1500:]
            raise RuntimeError(f"RFD4 生成失败 (exit {rc}): {tail}")
        gen_files = sorted((design_dir / "inference_samples").glob("*/*_generated.cif"))
        if not gen_files:
            gen_files = sorted(design_dir.glob("**/*_generated.cif"))
        if not gen_files:
            raise RuntimeError("RFD4 生成结束但未找到输出结构")
        gen_files = gen_files[:n]
        update_job(job_id, progress=58, eta_seconds=None,
                   message=f"已生成 {len(gen_files)}/{n}，正在整理结构")

        # build design result metadata
        sub_chains = job["substrate"].get("chains", [])
        sub_names = {c["chain"] for c in sub_chains}
        results = []
        out_struct_dir = jdir / "structures"
        out_struct_dir.mkdir(exist_ok=True)
        for i, gf in enumerate(gen_files):
            stem = gf.name.replace("_generated.cif", "")
            dest_cif = out_struct_dir / f"design_{i+1}_generated.cif"
            shutil.copy2(gf, dest_cif)
            dest_pdb = out_struct_dir / f"design_{i+1}.pdb"
            try:
                st = _write_design_viewer(dest_cif, dest_pdb)
                model = st[0]
                sub = [c for c in model if c.name in sub_names]
                ddes = identify_design_chain(model, sub)
                seq = sequence_of_chain(ddes) if ddes else ""
            except Exception:
                st = None; model = None; ddes = None; seq = ""
            metrics = {
                "unknown_residues": count_unknown_residues(ddes) if ddes else None,
                "length": len(seq) if seq else None,
                **(ca_step_metrics(ddes) if ddes else {}),
                "bsa": compute_bsa(dest_cif, list(sub_names)),
                **hotspot_contacts(dest_cif, job["spec"].get("hotspot_atoms", [])),
            }
            results.append({
                "id": f"design_{i+1}", "index": i + 1, "stem": stem,
                "cif": str(dest_cif), "pdb": str(dest_pdb),
                "sequence": seq, "length": len(seq) if seq else None,
                "design_chain": ddes.name if ddes else None,
                "metrics": metrics,
                "refold_status": "pending",
                "refolded_cif": None, "refolded_pdb": None,
                "evaluated": False,
            })
        job = update_job(job_id, results=results, phase="refolding", progress=60,
                         eta_seconds=None, message=f"正在准备复折叠 · 已输出 0/{len(results)}",
                         timings={**job.get("timings", {}), "design_seconds": round(design_seconds, 1)})
        job["logs"]["generate"] = str(log_path)

        # Run refolding via rfd4-evaluate
        refold_in = jdir / "refold_inputs"
        refold_in.mkdir(exist_ok=True)
        for r in results:
            # copy only generated cif with standard name
            shutil.copy2(r["cif"], refold_in / f"{r['stem']}_generated.cif")
        refold_dir = Path(job["refold_dir"])
        refold_dir.mkdir(parents=True, exist_ok=True)
        rlog = jdir / "logs" / "rfd4_refold.log"
        job["logs"]["refold"] = str(rlog)
        save_job(job)
        tag = _refold_tag(job["substrate"])
        env = _env_for_rfd4()
        rcmd = [str(RFD4_EVALUATE), f"inputs={refold_in}", f"metrics_tags=[{tag}]",
                "metrics/refolding_oracles=of3", f"out_dir={refold_dir}",
                f"hydra.run.dir={refold_dir}/hydra"]
        t1 = time.time()
        progress = _output_progress(job_id, refold_dir / "evaluation_samples",
                                    "*/*_refolded.cif", len(results), 60, 95, "复折叠")
        rc2 = _run_logged(rcmd, RFD4_REPO, rlog, progress, timeout=7200, env=env)
        refold_seconds = time.time() - t1
        if rc2 != 0:
            # mark refold failed but keep designs
            tail = rlog.read_text(errors="ignore")[-1200:]
            job = load_job(job_id)
            for r in job["results"]:
                if r.get("refold_status") == "pending":
                    r["refold_status"] = "failed"
                r["evaluated"] = False
            update_job(job_id, status="partial", phase="partial", progress=100, eta_seconds=0,
                       results=job["results"], message="蛋白生成完成，但复折叠验证失败", refold_error=tail,
                       timings={**job.get("timings", {}), "refold_seconds": round(refold_seconds, 1)})
            return

        update_job(job_id, phase="evaluating", progress=95, eta_seconds=None,
                   message="正在汇总评价指标")
        # parse refold metrics
        eval_csv = refold_dir / "evaluation_metrics" / "per_example_metrics.csv"
        eval_map = parse_eval_csv(eval_csv)
        eval_by_stem, conflicts = build_eval_lookup(eval_map)
        job = load_job(job_id)
        out_struct_dir = jdir / "structures"
        for index, r in enumerate(job["results"]):
            if index:
                update_job(job_id, progress=round(95 + 5 * index / len(results), 1),
                           message=f"已汇总 {index}/{len(results)}")
            if r["stem"] in conflicts:
                r["evaluated"] = False
                r["refold_status"] = "conflict"
                r["eval_error"] = "评价文件存在重复的源标识，无法唯一关联"
                continue
            rmed = eval_by_stem.get(r["stem"])
            r["evaluated"] = rmed is not None
            if rmed:
                r["eval_example_id"] = rmed.get("eval_example_id")
                r["eval"] = rmed
                r["metrics"]["plddt"] = rmed.get("plddt")
                r["metrics"]["ptm"] = rmed.get("ptm")
                r["metrics"]["iptm"] = rmed.get("iptm")
                r["metrics"]["min_ipae"] = rmed.get("min_ipae")
                r["metrics"]["pae"] = rmed.get("pae")
                rcid = rmed.get("refolded_cif")
                if rcid and Path(rcid).exists():
                    rcif = out_struct_dir / f"{r['id']}_refolded.cif"
                    shutil.copy2(rcid, rcif)
                    r["refolded_cif"] = str(rcif)
                    rpdb = out_struct_dir / f"{r['id']}_refolded.pdb"
                    try:
                        st = read_structure(rcif)
                        st.write_pdb(str(rpdb))
                        r["refolded_pdb"] = str(rpdb)
                    except Exception:
                        r["refolded_pdb"] = None
                    sub_names = {c["chain"] for c in job["substrate"].get("chains", [])}
                    rms = compute_rmsd_metrics(r["cif"], rcif, list(sub_names))
                    r["metrics"].update({k: v for k, v in rms.items() if v is not None})
                    if rmed.get("eval_backbone_rmsd") is not None:
                        r["metrics"]["rmsd"] = rmed["eval_backbone_rmsd"]
                    if rmed.get("eval_binder_rmsd") is not None:
                        r["metrics"]["binder_rmsd"] = rmed["eval_binder_rmsd"]
                    r["refold_status"] = "done" if r.get("refolded_pdb") else "missing_file"
                else:
                    r["refold_status"] = "missing_file"
            else:
                r["refold_status"] = "no_metrics"

        # compute composite score for sorting (lower better)
        for r in job["results"]:
            r["screen_score"] = compute_screen_score(r.get("metrics", {}))
            r["area_status"] = "verified" if r.get("metrics", {}).get("bsa") is not None else "unavailable"
        job["timings"]["refold_seconds"] = round(refold_seconds, 1)
        job["logs"]["refold"] = str(rlog)
        job["refold_tag"] = tag
        job["eval_csv"] = str(eval_csv)
        evaluated = sum(1 for r in job["results"] if r.get("evaluated"))
        total = len(job["results"])
        job["counts"] = {"total": total, "evaluated": evaluated, "failed": total - evaluated}
        if evaluated == 0:
            job.update(status="failed", phase="failed", progress=100, eta_seconds=0,
                       message="设计完成，但没有任何结果获得有效评价",
                       error="所有结果均缺少可唯一对应的评价指标")
        elif evaluated < total:
            job.update(status="partial", phase="partial", progress=100, eta_seconds=0,
                       message=f"部分完成：{evaluated}/{total} 条获得有效评价，{total - evaluated} 条未评价")
        else:
            job.update(status="completed", phase="completed", progress=100, eta_seconds=0,
                       message="设计、复折叠验证与指标评价完成")
        job["updated_at"] = now_iso()
        save_job(job)
    except Exception as e:
        try:
            job = load_job(job_id)
            for r in job.get("results", []):
                if r.get("refold_status") == "pending":
                    r["refold_status"] = "failed"
            update_job(job_id, status="failed", phase="failed", message="任务失败",
                       results=job.get("results", []),
                       error=f"{type(e).__name__}: {e}")
        except Exception:
            update_job(job_id, status="failed", phase="failed", message="任务失败",
                       error=f"{type(e).__name__}: {e}")


# ---------------- docking jobs ----------------

def dock_path(dock_id):
    return DATA_DIR / "dockings" / dock_id / "docking.json"


def create_docking_job(job_id: str, result_ids: list[str], ligand_path: Path, ligand_filename: str,
                       smiles_text: str | None = None, exhaustiveness: int = 8) -> dict:
    job = load_job(job_id)
    results = [r for r in job.get("results", []) if r["id"] in result_ids]
    if not results:
        raise ValueError("请选择至少一个候选蛋白")
    if len(results) > 20:
        raise ValueError("单次最多对接 20 个候选蛋白")
    # parse ligand
    lig_info = parse_molecule_upload(ligand_path, ligand_filename, smiles_text=smiles_text)
    if lig_info.get("kind") == "ligand":
        engine = "vina"
    elif lig_info.get("kind") == "macromolecule":
        lig_types = {c.get("type") for c in lig_info.get("chains", [])}
        if lig_types & {"dna", "rna"}:
            engine = "nucleic_acid"
        else:
            raise ValueError("大分子对接目前支持核酸（DNA/RNA）底物；蛋白-蛋白对接暂不支持")
    else:
        raise ValueError("对接配体请上传小分子（SDF/MOL/MOL2/SMILES）或核酸大分子（PDB/CIF）")
    dock_id = "dock_" + datetime.datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:4]
    ddir = DATA_DIR / "dockings" / dock_id
    ddir.mkdir(parents=True, exist_ok=True)
    dock = {
        "id": dock_id, "job_id": job_id, "created_at": now_iso(), "updated_at": now_iso(),
        "status": "queued", "progress": 0, "message": "对接任务已加入队列", "error": None,
        "ligand": lig_info, "result_ids": [r["id"] for r in results], "exhaustiveness": int(exhaustiveness),
        "engine": engine,
        "results": [], "substrate_chain_names": [c["chain"] for c in job.get("substrate", {}).get("chains", [])],
        "hotspot_atoms": job.get("spec", {}).get("hotspot_atoms", []),
    }
    active = [d for d in list_dockings() if d.get("status") in ACTIVE_STATUSES]
    if len(active) >= 4:
        raise ValueError("等待中的对接任务过多，请稍后重试")
    save_docking(dock)
    DOCK_JOBS[dock_id] = dock
    t = threading.Thread(target=run_docking_job, args=(dock_id,), daemon=True)
    t.start()
    return dock


def load_docking(dock_id):
    p = dock_path(dock_id)
    if not p.exists():
        raise FileNotFoundError("对接任务不存在")
    return _loads_strict(p.read_text())


def save_docking(dock):
    dock["updated_at"] = now_iso()
    path = dock_path(dock["id"])
    tmp = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    tmp.write_text(_dumps_strict(dock, indent=2))
    os.replace(tmp, path)


def run_docking_job(dock_id: str):
    dock = load_docking(dock_id)
    processed = set()
    slot_held = False
    results = []
    try:
        job = load_job(dock["job_id"])
        results = [r for r in job.get("results", []) if r["id"] in dock["result_ids"]]
        engine = dock.get("engine", "vina")
        if engine == "vina":
            lig_path = Path(dock["ligand"].get("sdf") or dock["ligand"].get("viewer_sdf"))
        else:
            lig_path = Path(dock["ligand"].get("cif"))
        dock["status"] = "running"
        dock["started_at"] = now_iso()
        dock["message"] = "正在准备受体与配体"
        save_docking(dock)
        dd = dock_path(dock_id).parent
        DOCK_SLOTS.acquire()
        slot_held = True
        for i, r in enumerate(results):
            dock["progress"] = round(100 * i / max(1, len(results)), 1)
            dock["message"] = (f"AutoDock Vina 对接中 ({i+1}/{len(results)})：{r['id']}" if engine == "vina"
                               else f"LightDock 核酸对接中 ({i+1}/{len(results)})：{r['id']}")
            save_docking(dock)
            wd = dd / r["id"]
            try:
                if engine == "nucleic_acid":
                    dr = run_nucleic_acid_docking(r["cif"], lig_path, wd,
                                                  dock.get("substrate_chain_names", []),
                                                  dock.get("hotspot_atoms", []),
                                                  exhaustiveness=dock.get("exhaustiveness", 8))
                else:
                    dr = run_docking(r["cif"], lig_path, wd,
                                     dock.get("substrate_chain_names", []),
                                     dock.get("hotspot_atoms", []),
                                     exhaustiveness=dock.get("exhaustiveness", 8))
                dr["result_id"] = r["id"]
                dr["sequence"] = r.get("sequence")
                dock["results"].append(dr)
                processed.add(r["id"])
            except Exception as e:
                dock["results"].append({"result_id": r["id"], "status": "failed", "error": str(e)})
                processed.add(r["id"])
        failed = sum(r.get("status") == "failed" for r in dock["results"])
        ok = len(dock["results"]) - failed
        if ok == 0:
            dock["status"] = "failed"
            dock["error"] = dock.get("error") or "所有候选蛋白对接均失败"
        elif failed > 0:
            dock["status"] = "partial"
        else:
            dock["status"] = "completed"
        dock["progress"] = 100
        dock["counts"] = {"total": len(results), "succeeded": ok, "failed": failed}
        dock["message"] = f"已处理 {len(results)}/{len(results)}，成功 {ok} 个，失败 {failed} 个"
        save_docking(dock)
    except Exception as e:
        try:
            for r in results:
                if r["id"] not in processed:
                    dock.setdefault("results", []).append(
                        {"result_id": r["id"], "status": "failed", "error": str(e)})
            dock["status"] = "failed"
            dock["progress"] = 100
            dock["error"] = f"{type(e).__name__}: {e}"
            dock["message"] = "分子对接失败"
            save_docking(dock)
        except Exception:
            pass
    finally:
        if slot_held:
            DOCK_SLOTS.release()
        DOCK_JOBS.pop(dock_id, None)


def list_dockings(job_id: str | None = None):
    out = []
    for p in sorted((DATA_DIR / "dockings").glob("*/docking.json"), key=lambda x: x.stat().st_mtime, reverse=True):
        try:
            d = json.loads(p.read_text())
            if job_id and d.get("job_id") != job_id:
                continue
            out.append({"id": d["id"], "job_id": d["job_id"], "status": d["status"], "engine": d.get("engine"),
                        "progress": d.get("progress"), "message": d.get("message"),
                        "created_at": d.get("created_at"), "ligand_filename": d.get("ligand", {}).get("filename"),
                        "n_results": len(d.get("results", [])), "counts": d.get("counts")})
        except Exception:
            pass
    return out


def zip_job(job_id: str) -> Path:
    """Build a fresh zip snapshot in a unique temp file and return its path.

    Callers own the returned file and should remove it after the response.
    Concurrent requests never share a writable archive.
    """
    job = load_job(job_id)
    jdir = JOBS_DIR / job_id
    zpath = jdir / f".{job_id}_results.{uuid.uuid4().hex}.zip.tmp"
    seen = set()
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        def add(p, arcname):
            if arcname in seen or p.suffix.lower() == ".zip":
                return
            seen.add(arcname)
            z.write(p, arcname)
        for name in ["job.json", "design_spec.yaml"]:
            p = jdir / name
            if p.exists():
                add(p, name)
        for sub in ["structures", "design", "refold/evaluation_samples", "refold/evaluation_metrics", "logs"]:
            base = jdir / sub
            if base.exists():
                for p in sorted(base.rglob("*")):
                    if p.is_file():
                        add(p, str(p.relative_to(jdir)))
        # include docking results for this job
        for d in list_dockings(job_id):
            dd = DATA_DIR / "dockings" / d["id"]
            for p in sorted(dd.rglob("*")):
                if p.is_file():
                    add(p, f"docking/{d['id']}/{p.relative_to(dd)}")
        # write summary tsv
        rows = []
        for r in job.get("results", []):
            m = r.get("metrics", {})
            rows.append({"id": r["id"], "length": r.get("length"), "sequence": r.get("sequence"),
                         "unknown_residues": m.get("unknown_residues"),
                         "ca_step_mean": m.get("ca_step_mean"),
                         "ca_step_outliers": m.get("ca_step_outliers"),
                         "bsa": m.get("bsa"),
                         "rmsd": m.get("rmsd"), "binder_rmsd": m.get("binder_rmsd"),
                         "plddt": m.get("plddt"), "iptm": m.get("iptm"),
                         "min_ipae": m.get("min_ipae"),
                         "hotspot_min_distance": m.get("hotspot_min_distance"),
                         "screen_score": r.get("screen_score"),
                         "refold_status": r.get("refold_status"),
                         "evaluated": r.get("evaluated")})
        if rows:
            import io
            buf = io.StringIO()
            w = csv.DictWriter(buf, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
            z.writestr("metrics_summary.csv", buf.getvalue())
        manifest = {
            "job_id": job_id,
            "created_at": now_iso(),
            "files": sorted(seen),
            "excluded": "nested/archive .zip files are not re-packed",
            "data_revision": job.get("data_revision"),
            "attribution_status": job.get("attribution_status"),
            "status": job.get("status"),
        }
        z.writestr("export_manifest.json", _dumps_strict(manifest, indent=2))
    return zpath
