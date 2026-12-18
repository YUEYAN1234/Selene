import math
from pathlib import Path
import json
import numpy as np
import gemmi

from .config import STD_AA, DNA_RES, RNA_RES, AA3TO1

VDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
       "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "FE": 1.40, "ZN": 1.39,
       "MG": 1.73, "CA": 1.97, "NA": 2.27, "K": 2.75, "SE": 1.90}


def read_structure(path):
    st = gemmi.read_structure(str(path))
    if len(st) == 0:
        raise ValueError("empty structure")
    return st


def chain_type(chain):
    names = {r.name for r in chain}
    if names & STD_AA:
        return "protein"
    if names & DNA_RES:
        return "dna"
    if names & RNA_RES:
        return "rna"
    return "ligand"


def get_protein_chains(model):
    return [c for c in model if chain_type(c) == "protein"]


def get_substrate_chains(model):
    return [c for c in model if chain_type(c) != "protein"]


def identify_design_chain(model, substrate_chains=None):
    """Find generated binder protein chain (usually chain not in substrate or marked E1)."""
    prot = get_protein_chains(model)
    if not prot:
        return None
    if substrate_chains:
        sub_names = {c.name for c in substrate_chains}
        new = [c for c in prot if c.name not in sub_names]
        if new:
            return new[0]
    # prefer chain with residue name E1 or chain A if multiple
    for c in prot:
        if any(r.name == "E1" for r in c):
            return c
    return prot[-1]


def sequence_of_chain(chain):
    return "".join(AA3TO1.get(r.name, "X") for r in chain if r.name in STD_AA)


def count_unknown_residues(chain):
    return sum(1 for r in chain if r.name not in STD_AA)


def ca_step_metrics(chain):
    cas = []
    for r in chain:
        if r.name not in STD_AA:
            continue
        for a in r:
            if a.name == "CA":
                cas.append((r.seqid.num, a.pos))
                break
    dists = []
    for i in range(len(cas) - 1):
        d = cas[i][1].dist(cas[i + 1][1])
        dists.append(d)
    if not dists:
        return {"ca_step_mean": None, "ca_step_max": None, "ca_step_outliers": 0, "ca_step_count": 0}
    arr = np.array(dists)
    outliers = int(np.sum((arr > 4.5) | (arr < 2.7)))
    return {"ca_step_mean": round(float(arr.mean()), 3),
            "ca_step_max": round(float(arr.max()), 3),
            "ca_step_outliers": outliers,
            "ca_step_count": len(dists)}


def _kabsch(P, Q):
    """Return R,t such that R@P + t ~= Q (both Nx3)."""
    cP = P.mean(0)
    cQ = Q.mean(0)
    P0 = P - cP
    Q0 = Q - cQ
    H = P0.T @ Q0
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = cQ - R @ cP
    return R, t


def kabsch_rmsd(P, Q):
    if len(P) == 0 or len(P) != len(Q):
        return None
    R, t = _kabsch(P, Q)
    P2 = (R @ P.T).T + t
    return float(np.sqrt(np.mean(np.sum((P2 - Q) ** 2, axis=1))))


def _chain_backbone_coords(chain, atom_names=("N", "CA", "C", "O")):
    pts = []
    for r in chain:
        if r.name not in STD_AA:
            continue
        amap = {a.name: a.pos for a in r}
        for an in atom_names:
            if an in amap:
                p = amap[an]
                pts.append([p.x, p.y, p.z])
    return np.array(pts, dtype=float) if pts else np.zeros((0, 3))


def _chain_ca_coords(chain):
    pts = []
    for r in chain:
        if r.name not in STD_AA:
            continue
        for a in r:
            if a.name == "CA":
                pts.append([a.pos.x, a.pos.y, a.pos.z])
                break
    return np.array(pts, dtype=float) if pts else np.zeros((0, 3))


def compute_rmsd_metrics(design_path, refold_path, substrate_chain_names=None):
    out = {"rmsd": None, "binder_rmsd": None, "normal_rmsd": None}
    try:
        ds = read_structure(design_path)[0]
        rs = read_structure(refold_path)[0]
        dsub = [c for c in ds if c.name in (substrate_chain_names or [])]
        rsub = [c for c in rs if c.name in (substrate_chain_names or [])]
        ddes = identify_design_chain(ds, dsub)
        rdes = identify_design_chain(rs, rsub)
        if ddes is None or rdes is None:
            return out
        # full backbone RMSD on binder after aligning substrate if available
        if dsub and rsub and len(dsub[0]) == len(rsub[0]):
            dsub_pts = np.vstack([_chain_backbone_coords(c) for c in dsub if len(c) > 0])
            rsub_pts = np.vstack([_chain_backbone_coords(c) for c in rsub if len(c) > 0])
            if len(dsub_pts) > 3 and len(dsub_pts) == len(rsub_pts):
                R, t = _kabsch(rsub_pts, dsub_pts)
                dca = _chain_ca_coords(ddes)
                rca = _chain_ca_coords(rdes)
                if len(dca) > 0 and len(dca) == len(rca):
                    rca2 = (R @ rca.T).T + t
                    out["binder_rmsd"] = round(float(np.sqrt(np.mean(np.sum((rca2 - dca) ** 2, axis=1)))), 3)
        dbb = _chain_backbone_coords(ddes)
        rbb = _chain_backbone_coords(rdes)
        if len(dbb) > 3 and len(dbb) == len(rbb):
            out["rmsd"] = round(kabsch_rmsd(rbb, dbb), 3)
            out["normal_rmsd"] = out["rmsd"]
        if out["binder_rmsd"] is None:
            dca = _chain_ca_coords(ddes); rca = _chain_ca_coords(rdes)
            if len(dca) > 3 and len(dca) == len(rca):
                out["binder_rmsd"] = round(kabsch_rmsd(rca, dca), 3)
        return out
    except Exception:
        return out


def _sasa(atoms, probe=1.4, n_points=200):
    """Shrake-Rupley SASA (A^2). atoms: list of (x, y, z, vdw_radius).

    Translation-invariant: test points are evaluated in each atom's local
    frame, the atom itself is explicitly excluded from occlusion, and only
    spheres whose expanded radii can overlap are checked.
    """
    if not atoms:
        return 0.0
    coords = np.asarray([[a[0], a[1], a[2]] for a in atoms], dtype=float)
    radii = np.asarray([a[3] for a in atoms], dtype=float) + float(probe)
    if np.any(~np.isfinite(coords)) or np.any(~np.isfinite(radii)):
        raise ValueError("non-finite atom coordinates or radii")
    idx = np.arange(n_points, dtype=float)
    phi = np.arccos(1.0 - 2.0 * (idx + 0.5) / n_points)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    pts = np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)
    radii2 = radii ** 2
    n = len(atoms)
    total = 0.0
    for i in range(n):
        rel = coords - coords[i]  # translation cancels in the local frame
        center_dist2 = np.einsum("ij,ij->i", rel, rel)
        overlap = center_dist2 < (radii[i] + radii) ** 2
        overlap[i] = False  # never let an atom occlude itself
        test = radii[i] * pts
        if np.any(overlap):
            other = rel[overlap]
            d2 = ((test[:, None, :] - other[None, :, :]) ** 2).sum(-1)
            occluded = np.any(d2 < radii2[overlap][None, :], axis=1)
            accessible = 1.0 - float(np.count_nonzero(occluded)) / float(n_points)
        else:
            accessible = 1.0
        total += 4.0 * math.pi * radii2[i] * accessible
    return float(total)


def _struct_atoms_for_sasa(chain_list):
    atoms = []
    for ch in chain_list:
        for res in ch:
            for at in res:
                if at.element.name == "H":
                    continue
                r = VDW.get(at.element.name.upper(), 1.7)
                atoms.append((at.pos.x, at.pos.y, at.pos.z, r))
    return atoms


def compute_bsa(design_path, substrate_chain_names):
    try:
        m = read_structure(design_path)[0]
        sub = [c for c in m if c.name in substrate_chain_names]
        ddes = identify_design_chain(m, sub)
        if ddes is None or not sub:
            return None
        binder_atoms = _struct_atoms_for_sasa([ddes])
        sub_atoms = _struct_atoms_for_sasa(sub)
        all_atoms = binder_atoms + sub_atoms
        if not binder_atoms or not sub_atoms:
            return None
        sa_b = _sasa(binder_atoms, n_points=200)
        sa_s = _sasa(sub_atoms, n_points=200)
        sa_all = _sasa(all_atoms, n_points=200)
        bsa = max(0.0, (sa_b + sa_s - sa_all) / 2.0)
        if not math.isfinite(bsa):
            return None
        return round(float(bsa), 1)
    except Exception:
        return None


def compute_screen_score(metrics):
    """Composite screening score (lower is better)."""
    if not isinstance(metrics, dict):
        return None
    score = 0.0
    used = False
    br = metrics.get("binder_rmsd")
    if br is not None:
        try:
            val = float(br)
            if math.isfinite(val):
                score += max(0.0, val); used = True
        except (TypeError, ValueError):
            pass
    plddt = metrics.get("plddt")
    if plddt is not None:
        try:
            val = float(plddt)
            if math.isfinite(val):
                score += max(0.0, 100.0 - val) * 0.1; used = True
        except (TypeError, ValueError):
            pass
    bsa = metrics.get("bsa")
    if bsa is not None:
        try:
            val = float(bsa)
            if math.isfinite(val):
                score += max(0.0, 800.0 - val) * 0.005; used = True
        except (TypeError, ValueError):
            pass
    return round(score, 3) if used else None


def hotspot_contacts(design_path, hotspot_atoms):
    """hotspot_atoms: list of dicts with chain,resname,resid,atom_name. Use design coordinates."""
    res = {"hotspot_min_distance": None, "hotspot_contact_residues": 0}
    try:
        m = read_structure(design_path)[0]
        sub = get_substrate_chains(m)
        ddes = identify_design_chain(m, sub)
        if ddes is None or not hotspot_atoms:
            return res
        hot_pts = []
        for h in hotspot_atoms:
            for ch in m:
                if ch.name == h.get("chain"):
                    for r in ch:
                        if r.seqid.num == int(h.get("resid")) and r.name == h.get("resname"):
                            for a in r:
                                if a.name == h.get("atom_name"):
                                    hot_pts.append([a.pos.x, a.pos.y, a.pos.z])
        if not hot_pts:
            # fallback match by chain/resid/atomname
            for h in hotspot_atoms:
                for ch in m:
                    if ch.name == h.get("chain"):
                        for r in ch:
                            if r.seqid.num == int(h.get("resid")):
                                for a in r:
                                    if a.name == h.get("atom_name"):
                                        hot_pts.append([a.pos.x, a.pos.y, a.pos.z])
        hot_pts = np.array(hot_pts, dtype=float)
        if len(hot_pts) == 0:
            return res
        min_d = 1e9
        contact_res = set()
        for r in ddes:
            for a in r:
                if a.element.name == "H":
                    continue
                p = np.array([a.pos.x, a.pos.y, a.pos.z])
                d = np.sqrt(((hot_pts - p) ** 2).sum(1)).min()
                if d < min_d:
                    min_d = d
                if d < 4.5:
                    contact_res.add((r.seqid.num, r.name))
        res["hotspot_min_distance"] = round(float(min_d), 2)
        res["hotspot_contact_residues"] = len(contact_res)
        # Keep the existing display annotations alongside the count for the 3D viewer.
        res["hotspot_contacts"] = [
            {"resid": number, "resname": name} for number, name in sorted(contact_res)
        ]
        return res
    except Exception:
        return res


def parse_eval_csv(csv_path: Path) -> dict:
    """Return metrics keyed by exact example id from rfd4-evaluate per_example_metrics.csv.

    Column matching uses exact suffix boundaries and deterministic priority so
    column order cannot change the selected value. Numeric zero is preserved and
    distinct from a missing value.
    """
    import csv
    if not csv_path.exists():
        return {}
    out = {}
    with csv_path.open(newline="") as f:
        reader = csv.DictReader(f)
        headers = list(reader.fieldnames or [])

        def columns_for(suffix):
            cols = [k for k in headers if k == suffix or k.endswith("." + suffix)]
            # Prefer an untagged oracle column, then tagged oracle columns, then others.
            def rank(k):
                if k == suffix:
                    return (0, len(k), k)
                if k.startswith("oracle."):
                    return (0, len(k), k)
                if k.startswith("oracle_"):
                    return (1, len(k), k)
                return (2, len(k), k)
            return sorted(set(cols), key=rank)

        def pick_float(*suffixes):
            for suffix in suffixes:
                for col in columns_for(suffix):
                    raw = row.get(col)
                    if raw is None:
                        continue
                    raw = raw.strip()
                    if raw == "":
                        continue
                    try:
                        val = float(raw)
                    except ValueError:
                        continue
                    if math.isfinite(val):
                        return val
            return None

        def pick_text(*suffixes):
            for suffix in suffixes:
                for col in columns_for(suffix):
                    raw = row.get(col)
                    if raw is not None and raw.strip() != "":
                        return raw.strip()
            return None

        for row in reader:
            eid = (row.get("example_id") or "").strip()
            if not eid:
                continue
            if eid in out:
                raise ValueError(f"重复的评价记录: {eid}")
            d = {
                "eval_example_id": eid,
                "plddt": pick_float("plddt_coi", "overall_plddt"),
                "ptm": pick_float("ptm_coi", "overall_ptm"),
                "iptm": pick_float("iptm_coi", "overall_iptm"),
                "pae": pick_float("pae_coi", "overall_pae"),
                "min_ipae": pick_float("min_ipae_coi"),
                "ipae": pick_float("ipae_coi"),
                "eval_backbone_rmsd": pick_float("refolded_backbone_rmsd.rmsd", "backbone_rmsd.rmsd"),
                "eval_binder_rmsd": pick_float("refolded_target_aligned_binder_rmsd.rmsd"),
                "unknown_residues_eval": pick_float("n_generated_unknown_residues"),
                "refolded_cif": pick_text("refolded_structure_path"),
                "confidence_json": pick_text("confidence_json_path"),
            }
            out[eid] = d
    return out
