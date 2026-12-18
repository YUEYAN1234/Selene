import json, math, subprocess, os, re
from pathlib import Path
from typing import Any
import numpy as np
import gemmi

from .config import PLATFORM_ROOT, TOOLS_DIR, VINA_BIN, STD_AA, DNA_RES, RNA_RES
from .metrics import read_structure, get_substrate_chains, identify_design_chain, _kabsch

MEEKO_LIG = PLATFORM_ROOT / ".venv" / "bin" / "mk_prepare_ligand.py"
MEEKO_REC = PLATFORM_ROOT / ".venv" / "bin" / "mk_prepare_receptor.py"
LD_VENV = PLATFORM_ROOT / ".venv-dock"
LD_SETUP = LD_VENV / "bin" / "lightdock3_setup.py"
LD_RUN = LD_VENV / "bin" / "lightdock3.py"
LD_RANK = LD_VENV / "bin" / "lgd_rank.py"
LD_TOP = LD_VENV / "bin" / "lgd_top.py"


def _write_receptor_pdb(design_cif: Path, out_pdb: Path, substrate_names: set[str]):
    st = read_structure(design_cif)
    m = st[0]
    sub = [c for c in m if c.name in substrate_names]
    ddes = identify_design_chain(m, sub)
    if ddes is None:
        raise ValueError("找不到设计的蛋白链")
    lines = []
    serial = 0
    for r in ddes:
        if r.name not in STD_AA:
            continue
        for a in r:
            if a.element.name == "H":
                continue
            serial += 1
            nm = a.name
            name_fmt = (" " + nm.ljust(3)) if len(nm) < 4 else nm[:4]
            lines.append(
                f"ATOM  {serial:5d} {name_fmt} {r.name:>3} A{int(r.seqid.num):4d}    "
                f"{a.pos.x:8.3f}{a.pos.y:8.3f}{a.pos.z:8.3f}{1.0:6.2f}{0.0:6.2f}          {a.element.name:>2}"
            )
    lines.append("END")
    out_pdb.write_text("\n".join(lines) + "\n")
    return ddes


def _prepare_ligand(sdf_path: Path, pdbqt_path: Path, workdir: Path):
    cmd = [str(MEEKO_LIG), "-i", str(sdf_path), "-o", str(pdbqt_path), "--charge_model", "gasteiger", "--bad_charge_ok"]
    p = subprocess.run(cmd, cwd=str(workdir), capture_output=True, text=True, timeout=180)
    if p.returncode != 0 or not pdbqt_path.exists() or pdbqt_path.stat().st_size == 0:
        raise RuntimeError("配体 PDBQT 准备失败: " + (p.stderr or p.stdout)[-800:])
    return pdbqt_path


def _prepare_receptor(pdb_path: Path, pdbqt_path: Path, workdir: Path):
    # Meeko's CLI writes <basename>.pdbqt when -p given basename/name
    out_base = pdbqt_path.with_suffix("")
    cmd = [str(MEEKO_REC), "--read_pdb", str(pdb_path), "-o", str(out_base), "-p", str(pdbqt_path)]
    p = subprocess.run(cmd, cwd=str(workdir), capture_output=True, text=True, timeout=300)
    if p.returncode != 0 or not pdbqt_path.exists() or pdbqt_path.stat().st_size == 0:
        # fallback: try -i
        cmd = [str(MEEKO_REC), "-i", str(pdb_path), "-o", str(out_base), "-p", str(pdbqt_path)]
        p = subprocess.run(cmd, cwd=str(workdir), capture_output=True, text=True, timeout=300)
    if p.returncode != 0 or not pdbqt_path.exists() or pdbqt_path.stat().st_size == 0:
        raise RuntimeError("受体 PDBQT 准备失败: " + (p.stderr or p.stdout)[-800:])
    return pdbqt_path


def _parse_pdbqt_models(path: Path):
    models = []
    cur = None
    with path.open() as f:
        for line in f:
            if line.startswith("MODEL"):
                cur = []
            elif line.startswith("ENDMDL"):
                if cur is not None:
                    models.append(cur)
                cur = None
            elif cur is not None and (line.startswith("ATOM") or line.startswith("HETATM")):
                try:
                    x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                    name = line[12:16].strip()
                    ad_type = line[77:79].strip() if len(line) > 77 else line[12:16].strip()[:1]
                    elem = re.sub(r"[^A-Za-z]", "", ad_type)[:2]
                    if not elem:
                        elem = re.sub(r"[^A-Za-z]", "", name)[:1] or "C"
                    cur.append({"name": name, "element": elem.upper(), "x": x, "y": y, "z": z, "ad_type": ad_type})
                except Exception:
                    pass
    if not models and cur:
        models.append(cur)
    return models


def _parse_vina_log(text: str):
    scores = []
    in_table = False
    for line in text.splitlines():
        if line.strip().startswith("mode") and "affinity" in line:
            in_table = True
            continue
        if in_table:
            if line.strip().startswith("---") or not line.strip():
                continue
            parts = line.split()
            if len(parts) >= 4 and parts[0].isdigit():
                try:
                    scores.append({"mode": int(parts[0]), "affinity": float(parts[1]),
                                   "rmsd_lb": float(parts[2]), "rmsd_ub": float(parts[3])})
                except Exception:
                    pass
            elif scores:
                in_table = False
    return scores


def _write_poses_pdb(models, out_pdb: Path):
    lines = []
    for mi, atoms in enumerate(models, 1):
        lines.append(f"MODEL     {mi:4d}")
        for i, a in enumerate(atoms, 1):
            nm = a["name"][:4]
            name_fmt = (" " + nm.ljust(3)) if len(nm) < 4 else nm[:4]
            rn = (a.get("resname") or "LIG")[:3]
            resid = int(a.get("resid", 1))
            lines.append(
                f"HETATM{i:5d} {name_fmt} {rn:>3} Z{resid:4d}    "
                f"{a['x']:8.3f}{a['y']:8.3f}{a['z']:8.3f}{1.0:6.2f}{0.0:6.2f}          {a['element'][:2]:>2}"
            )
        lines.append("ENDMDL")
    lines.append("END")
    out_pdb.write_text("\n".join(lines) + "\n")


def _analyze_pose(models, protein_chain, hotspot_coords):
    if not models:
        return {}
    coords = np.array([[a["x"], a["y"], a["z"]] for a in models[0] if a["element"].upper() != "H"], dtype=float)
    prot_atoms = []
    for r in protein_chain:
        for a in r:
            if a.element.name == "H":
                continue
            prot_atoms.append((r.seqid.num, r.name, a.element.name, a.pos.x, a.pos.y, a.pos.z))
    contacts = {}
    min_d = 1e9
    if len(coords) > 0:
        parr = np.array([[p[3], p[4], p[5]] for p in prot_atoms], dtype=float)
        # ligand atom x protein atom distances
        dmat = np.sqrt(((coords[:, None, :] - parr[None, :, :]) ** 2).sum(-1))
        for j, p in enumerate(prot_atoms):
            d = float(dmat[:, j].min())
            if d < min_d:
                min_d = d
            if d <= 4.0:
                key = f"{p[0]}:{p[1]}"
                contacts[key] = min(contacts.get(key, 99.0), d)
    contact_list = [{"resid": int(k.split(":")[0]), "resname": k.split(":")[1], "min_dist": round(v, 2)}
                    for k, v in sorted(contacts.items(), key=lambda kv: int(kv[0].split(":")[0]))]
    hit = None
    hot_min = None
    if hotspot_coords and len(coords) > 0:
        hc = np.array(hotspot_coords, dtype=float)
        dh = np.sqrt(((hc[:, None, :] - coords[None, :, :]) ** 2).sum(-1))
        per_atom_min = dh.min(1)
        hit = float(np.mean(per_atom_min <= 4.5))
        hot_min = float(per_atom_min.min())
    return {"min_protein_distance": round(min_d, 2) if min_d < 1e8 else None,
            "contacts": contact_list,
            "n_contact_residues": len(contact_list),
            "hotspot_hit_fraction": round(hit, 3) if hit is not None else None,
            "hotspot_min_distance": round(hot_min, 2) if hot_min is not None else None}


def run_docking(design_cif: Path, ligand_sdf: Path, workdir: Path,
                substrate_chain_names: list[str], hotspot_atoms: list[dict],
                exhaustiveness: int = 8, num_modes: int = 9) -> dict:
    workdir.mkdir(parents=True, exist_ok=True)
    # receptor
    rec_pdb = workdir / "receptor.pdb"
    rec_pdbqt = workdir / "receptor.pdbqt"
    ddes = _write_receptor_pdb(design_cif, rec_pdb, set(substrate_chain_names))
    _prepare_receptor(rec_pdb, rec_pdbqt, workdir)
    lig_pdbqt = workdir / "ligand.pdbqt"
    _prepare_ligand(ligand_sdf, lig_pdbqt, workdir)

    # determine box center
    st = read_structure(design_cif)[0]
    hot_coords = []
    for h in hotspot_atoms or []:
        for ch in st:
            if ch.name == h.get("chain"):
                for r in ch:
                    if int(r.seqid.num) == int(h.get("resid")) and (not h.get("resname") or r.name == h.get("resname")):
                        for a in r:
                            if a.name == h.get("atom_name"):
                                hot_coords.append([a.pos.x, a.pos.y, a.pos.z])
    if not hot_coords:
        # substrate centroid
        sub = get_substrate_chains(st)
        pts = [[a.pos.x, a.pos.y, a.pos.z] for ch in sub for r in ch for a in r if a.element.name != "H"]
        hot_coords = pts
    if not hot_coords:
        # binder centroid
        pts = [[a.pos.x, a.pos.y, a.pos.z] for r in ddes for a in r if a.element.name != "H"]
        hot_coords = pts
    arr = np.array(hot_coords, dtype=float)
    center = arr.mean(0)
    # box size based on hotspot extent and ligand size
    size = max(24.0, float(np.max(arr.max(0) - arr.min(0)) + 14.0))
    size = min(size, 40.0)
    out_pdbqt = workdir / "docked.pdbqt"
    log_path = workdir / "vina.log"
    cmd = [str(VINA_BIN), "--receptor", str(rec_pdbqt), "--ligand", str(lig_pdbqt),
           "--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}", "--center_z", f"{center[2]:.3f}",
           "--size_x", f"{size:.1f}", "--size_y", f"{size:.1f}", "--size_z", f"{size:.1f}",
           "--exhaustiveness", str(exhaustiveness), "--num_modes", str(num_modes),
           "--energy_range", "4", "--cpu", "4", "--out", str(out_pdbqt), "--seed", "42"]
    p = subprocess.run(cmd, cwd=str(workdir), capture_output=True, text=True, timeout=1800)
    log_path.write_text((p.stdout or "") + "\n" + (p.stderr or ""))
    if p.returncode != 0 or not out_pdbqt.exists():
        raise RuntimeError("AutoDock Vina 对接失败: " + (p.stderr or p.stdout)[-1200:])

    models = _parse_pdbqt_models(out_pdbqt)
    scores = _parse_vina_log(p.stdout or "")
    if not scores and models:
        # read affinity from REMARK VINA RESULT
        with out_pdbqt.open() as f:
            for line in f:
                if line.startswith("REMARK VINA RESULT"):
                    parts = line.split()
                    scores.append({"mode": len(scores) + 1, "affinity": float(parts[3]),
                                   "rmsd_lb": float(parts[4]), "rmsd_ub": float(parts[5])})
            scores.sort(key=lambda x: x["mode"])
    poses_pdb = workdir / "poses.pdb"
    _write_poses_pdb(models, poses_pdb)
    # per-mode analysis
    mode_results = []
    for i, m in enumerate(models):
        sc = scores[i] if i < len(scores) else {"mode": i + 1, "affinity": None}
        an = _analyze_pose([m], ddes, hot_coords)
        mode_results.append({
            "mode": i + 1,
            "affinity": sc.get("affinity"),
            "rmsd_lb": sc.get("rmsd_lb"),
            "rmsd_ub": sc.get("rmsd_ub"),
            **an,
        })
    if not mode_results and scores:
        mode_results = [dict(s, **{}) for s in scores]

    result = {
        "status": "done",
        "receptor_pdb": str(rec_pdb),
        "receptor_pdbqt": str(rec_pdbqt),
        "ligand_pdbqt": str(lig_pdbqt),
        "poses_pdb": str(poses_pdb),
        "vina_log": str(log_path),
        "box_center": [round(float(v), 3) for v in center],
        "box_size": [round(size, 1)] * 3,
        "best_affinity": mode_results[0]["affinity"] if mode_results else None,
        "modes": mode_results,
        "n_modes": len(mode_results),
    }
    (workdir / "docking_result.json").write_text(json.dumps(result, ensure_ascii=False, indent=2))
    return result


def _write_nucleic_ligand_pdb(cif_path: Path, out_pdb: Path):
    """Extract DNA/RNA chains from a CIF as a clean PDB for LightDock (renamed chains to avoid receptor clash)."""
    st = read_structure(cif_path)
    m = st[0]
    chains = [ch for ch in m if any(r.name in DNA_RES or r.name in RNA_RES for r in ch)]
    if not chains:
        raise ValueError("对接配体中未找到核酸链（DNA/RNA）")
    names = ["L", "M", "N", "O", "P", "Q", "R", "S", "T", "U"]
    lines = []
    serial = 0
    for ci, ch in enumerate(chains):
        cname = names[ci % len(names)]
        for r in ch:
            if r.name not in DNA_RES and r.name not in RNA_RES:
                continue
            for a in r:
                if a.element.name == "H":
                    continue
                x, y, z = a.pos.x, a.pos.y, a.pos.z
                if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                    continue
                serial += 1
                nm = a.name[:4]
                name_fmt = (" " + nm.ljust(3)) if len(nm) < 4 else nm
                lines.append(
                    f"ATOM  {serial:5d} {name_fmt} {r.name:>3} {cname}{int(r.seqid.num):4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {a.element.name[:2]:>2}"
                )
    lines.append("END")
    out_pdb.write_text("\n".join(lines) + "\n")
    return serial


def _parse_ld_ranking(path: Path):
    rows = []
    if not path.exists():
        return rows
    for line in path.read_text(errors="ignore").splitlines():
        if not line.strip() or line.lstrip().startswith("Swarm"):
            continue
        try:
            if "(" not in line or ")" not in line:
                continue
            before, after = line.split("(", 1)
            sw, glow = before.split()[:2]
            after = after.split(")", 1)[1].split()
            # after: RecID LigID Luciferin Neigh VR RMSD PDB Clashes Scoring
            pdb_name = after[-3]
            score = float(after[-1])
            clashes = int(float(after[-2]))
            rows.append({"swarm": int(sw), "glowworm": int(glow), "pdb": pdb_name,
                         "clashes": clashes, "score": score})
        except Exception:
            continue
    return rows


def _extract_ld_pose(top_pdb: Path, rec_pdb: Path):
    """Map a LightDock complex pose back to the original receptor frame and return ligand-only atoms."""
    rm = read_structure(rec_pdb)[0]
    orig_keys = []
    orig_pts = []
    for ch in rm:
        for r in ch:
            if r.name not in STD_AA:
                continue
            for a in r:
                if a.element.name == "H":
                    continue
                orig_keys.append((int(r.seqid.num), r.name, a.name))
                orig_pts.append([a.pos.x, a.pos.y, a.pos.z])
    orig_pts = np.array(orig_pts, dtype=float)
    st = read_structure(top_pdb)[0]
    prot_map = {}
    lig_atoms = []
    for ch in st:
        for r in ch:
            if r.name in STD_AA:
                for a in r:
                    if a.element.name == "H":
                        continue
                    prot_map[(int(r.seqid.num), r.name, a.name)] = [a.pos.x, a.pos.y, a.pos.z]
            elif r.name in DNA_RES or r.name in RNA_RES:
                for a in r:
                    if a.element.name == "H":
                        continue
                    lig_atoms.append({"name": a.name, "element": a.element.name,
                                      "resname": r.name, "resid": int(r.seqid.num),
                                      "x": a.pos.x, "y": a.pos.y, "z": a.pos.z})
    try:
        prot_pts = np.array([prot_map[k] for k in orig_keys], dtype=float)
    except Exception:
        prot_pts = None
    if prot_pts is not None and len(prot_pts) == len(orig_pts) and len(prot_pts) >= 3 and len(lig_atoms) > 0:
        R, t = _kabsch(prot_pts, orig_pts)
        for a in lig_atoms:
            p = R @ np.array([a["x"], a["y"], a["z"]]) + t
            a["x"], a["y"], a["z"] = float(p[0]), float(p[1]), float(p[2])
    return lig_atoms


def run_nucleic_acid_docking(design_cif: Path, ligand_cif: Path, workdir: Path,
                             substrate_chain_names: list[str], hotspot_atoms: list[dict],
                             exhaustiveness: int = 8, num_modes: int = 9) -> dict:
    """Protein-nucleic acid docking with LightDock (pyDockDNA scoring)."""
    import shutil
    workdir.mkdir(parents=True, exist_ok=True)
    rec_pdb = workdir / "receptor.pdb"
    ddes = _write_receptor_pdb(design_cif, rec_pdb, set(substrate_chain_names))
    ldw = workdir / "lightdock"
    if ldw.exists():
        shutil.rmtree(ldw)
    ldw.mkdir(parents=True)
    lig_pdb = ldw / "ligand.pdb"
    n_lig_atoms = _write_nucleic_ligand_pdb(ligand_cif, lig_pdb)
    shutil.copy2(rec_pdb, ldw / "rec.pdb")

    ex = max(1, min(32, int(exhaustiveness)))
    swarms = max(6, min(20, ex * 2))
    glowworms = 10
    steps = max(10, min(20, ex * 2))

    # 1) setup
    p1 = subprocess.run([str(LD_SETUP), "rec.pdb", "ligand.pdb", "-g", str(glowworms), "-s", str(swarms)],
                        cwd=str(ldw), capture_output=True, text=True, timeout=300)
    log_text = "=== setup ===\n" + (p1.stdout or "") + "\n" + (p1.stderr or "")
    if p1.returncode != 0 or not (ldw / "setup.json").exists():
        (workdir / "lightdock.log").write_text(log_text)
        raise RuntimeError("LightDock setup 失败: " + (p1.stderr or p1.stdout)[-1000:])

    # 2) GSO docking
    p2 = subprocess.run([str(LD_RUN), "setup.json", str(steps), "-s", "dna", "-c", "4"],
                        cwd=str(ldw), capture_output=True, text=True, timeout=900)
    log_text += "\n=== run ===\n" + (p2.stdout or "") + "\n" + (p2.stderr or "")
    if p2.returncode != 0:
        (workdir / "lightdock.log").write_text(log_text)
        raise RuntimeError("LightDock 对接失败: " + (p2.stderr or p2.stdout)[-1200:])

    # 3) rank
    p3 = subprocess.run([str(LD_RANK), str(swarms), str(steps)],
                        cwd=str(ldw), capture_output=True, text=True, timeout=300)
    log_text += "\n=== rank ===\n" + (p3.stdout or "") + "\n" + (p3.stderr or "")
    rank_file = ldw / "rank_by_scoring.list"
    rows = _parse_ld_ranking(rank_file)
    if not rows:
        (workdir / "lightdock.log").write_text(log_text)
        raise RuntimeError("LightDock 未生成有效排序结果")

    n_candidates = int(min(len(rows), max(20, min(160, swarms * glowworms))))
    # 4) generate candidate complex PDBs from LightDock ranking
    p4 = subprocess.run([str(LD_TOP), "rec.pdb", "ligand.pdb", "rank_by_scoring.list", str(n_candidates)],
                        cwd=str(ldw), capture_output=True, text=True, timeout=300)
    log_text += "\n=== top ===\n" + (p4.stdout or "") + "\n" + (p4.stderr or "")
    (workdir / "lightdock.log").write_text(log_text)

    # hotspot coordinates in design/original frame
    st = read_structure(design_cif)[0]
    hot_coords = []
    for h in hotspot_atoms or []:
        for ch in st:
            if ch.name == h.get("chain"):
                for r in ch:
                    if int(r.seqid.num) == int(h.get("resid")) and (not h.get("resname") or r.name == h.get("resname")):
                        for a in r:
                            if a.name == h.get("atom_name"):
                                hot_coords.append([a.pos.x, a.pos.y, a.pos.z])
    if not hot_coords:
        sub = get_substrate_chains(st)
        hot_coords = [[a.pos.x, a.pos.y, a.pos.z] for ch in sub for r in ch for a in r if a.element.name != "H"]

    candidates = []
    for i in range(1, n_candidates + 1):
        tf = ldw / f"top_{i}.pdb"
        if not tf.exists():
            continue
        atoms = _extract_ld_pose(tf, rec_pdb)
        if not atoms:
            continue
        row = rows[i - 1] if i - 1 < len(rows) else {}
        an = _analyze_pose([atoms], ddes, hot_coords)
        candidates.append({"atoms": atoms, "row": row, "an": an, "ligand_rank": i})
    if not candidates:
        raise RuntimeError("LightDock 未生成可解析的构象")
    # Prefer clash-free poses that contact the protein, then rank by hotspot engagement.
    clashfree = [c for c in candidates
                 if (c["an"].get("min_protein_distance") or 0) >= 1.8 and c["an"].get("n_contact_residues", 0) >= 2]
    if not clashfree:
        clashfree = [c for c in candidates if (c["an"].get("min_protein_distance") or 0) >= 1.5]
    if not clashfree:
        clashfree = candidates
    clashfree.sort(key=lambda c: (
        -(c["an"].get("hotspot_hit_fraction") or 0),
        -c["an"].get("n_contact_residues", 0),
        (c["an"].get("hotspot_min_distance") if c["an"].get("hotspot_min_distance") is not None else 999),
        c["ligand_rank"],
    ))
    selected = clashfree[:max(1, int(num_modes))]
    models = []
    mode_results = []
    for c in selected:
        row = c["row"]
        an = c["an"]
        models.append(c["atoms"])
        mode_results.append({
            "mode": len(mode_results) + 1,
            "affinity": row.get("score"),
            "rmsd_lb": None,
            "rmsd_ub": None,
            "lightdock_swarm": row.get("swarm"),
            "lightdock_glowworm": row.get("glowworm"),
            "lightdock_rank": c["ligand_rank"],
            "clashes": row.get("clashes"),
            **an,
        })
    poses_pdb = workdir / "poses.pdb"
    _write_poses_pdb(models, poses_pdb)
    center = np.mean(np.array(hot_coords, dtype=float), axis=0) if hot_coords else np.zeros(3)
    result = {
        "status": "done",
        "engine": "LightDock",
        "scoring": "pyDockDNA",
        "ligand_type": "nucleic_acid",
        "score_unit": "LightDock score",
        "receptor_pdb": str(rec_pdb),
        "ligand_pdb": str(lig_pdb),
        "poses_pdb": str(poses_pdb),
        "vina_log": str(workdir / "lightdock.log"),
        "box_center": [round(float(v), 3) for v in center],
        "box_size": None,
        "best_affinity": mode_results[0]["affinity"],
        "modes": mode_results,
        "n_modes": len(mode_results),
        "n_ligand_atoms": n_lig_atoms,
        "n_swarms": swarms,
        "n_glowworms": glowworms,
        "steps": steps,
    }
    (workdir / "docking_result.json").write_text(json.dumps(result, ensure_ascii=False, indent=2))
    return result
