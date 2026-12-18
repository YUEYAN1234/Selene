import json, math, os, re, shutil, uuid
from pathlib import Path
from typing import Any

import gemmi
import yaml
from rdkit import Chem
from rdkit.Chem import AllChem

from .config import (DATA_DIR, STD_AA, DNA_RES, RNA_RES, AA3TO1,
                     JOBS_DIR, UPLOADS_DIR, DataCorruptedError)


def _loads_strict(text):
    def reject(token):
        raise DataCorruptedError(f"上传记录包含非有限数值: {token}")
    try:
        return json.loads(text, parse_constant=reject)
    except DataCorruptedError:
        raise
    except Exception as e:
        raise DataCorruptedError(f"上传记录无法解析: {e}") from e


def _check_finite(value, path="data"):
    if isinstance(value, float) and not math.isfinite(value):
        raise ValueError(f"上传结构包含非有限数值（NaN/Inf）：{path}")
    if isinstance(value, dict):
        for k, v in value.items():
            _check_finite(v, f"{path}.{k}")
    elif isinstance(value, (list, tuple)):
        for i, v in enumerate(value):
            _check_finite(v, f"{path}[{i}]")


def _finalize_upload(work: Path, data: dict) -> dict:
    _check_finite(data)
    final = UPLOADS_DIR / data["upload_id"]
    work_str = str(work)
    final_str = str(final)
    for k, v in list(data.items()):
        if isinstance(v, str) and v.startswith(work_str):
            data[k] = final_str + v[len(work_str):]
    (work / "info.json").write_text(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2))
    if work != final:
        final.parent.mkdir(parents=True, exist_ok=True)
        if final.exists():
            shutil.rmtree(final, ignore_errors=True)
        os.replace(work, final)
    return data

LIG_COMP = "AAJ"
LIG_CHAIN = "L"


def _write_pdb_from_atoms(atoms: list[dict], path: Path, hetatm_all: bool = False):
    lines = []
    for a in atoms:
        rec = "HETATM" if (hetatm_all or a.get("hetatm")) else "ATOM"
        name = a["atom_name"]
        if len(name) < 4:
            name_fmt = " " + name.ljust(3)
        else:
            name_fmt = name[:4]
        resn = a["resname"][:3]
        chain = a["chain"][:1] if a["chain"] else "A"
        resid = int(a["resid"])
        x, y, z = a["x"], a["y"], a["z"]
        elem = (a.get("element") or "")[:2]
        lines.append(
            f"{rec:<6}{int(a['serial']):5d} {name_fmt} {resn:>3} {chain:1s}{resid:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {elem:>2}"
        )
    lines.append("END")
    path.write_text("\n".join(lines) + "\n")


def _cif_quote(s):
    s = str(s)
    if s == "":
        return "?"
    if re.fullmatch(r"[A-Za-z0-9_.+\-]+", s):
        return s
    if "'" in s and '"' not in s:
        return '"' + s + '"'
    if "'" not in s and '"' not in s:
        return s
    return "'" + s.replace("'", "''") + "'"


def _write_macro_cif(atoms: list[dict], chains_info: list[dict], path: Path):
    """Write a clean mmCIF with proper label_asym_id / label_seq_id for RFD4/atomworks."""
    chain_order = [c["chain"] for c in chains_info]
    chain_type = {c["chain"]: c["type"] for c in chains_info}
    chain_entity = {ch: i + 1 for i, ch in enumerate(chain_order)}
    lines = ["data_substrate", "#", "_entry.id substrate", "#", "loop_",
             "_entity.id", "_entity.type", "_entity.pdbx_description"]
    for ch in chain_order:
        et = "polymer" if chain_type.get(ch) in ("protein", "dna", "rna") else "non-polymer"
        lines.append(f"{chain_entity[ch]} {et} .")
    lines += ["#", "loop_", "_struct_asym.id", "_struct_asym.entity_id"]
    for ch in chain_order:
        lines.append(f"{_cif_quote(ch)} {chain_entity[ch]}")
    seen_res = []
    for a in atoms:
        if a["resname"] not in seen_res:
            seen_res.append(a["resname"])
    if seen_res:
        lines += ["#", "loop_", "_chem_comp.id", "_chem_comp.type", "_chem_comp.mon_nstd_flag"]
        for rn in seen_res:
            if rn in DNA_RES:
                rt = "'DNA linking'"
            elif rn in RNA_RES:
                rt = "'RNA linking'"
            elif rn in STD_AA:
                rt = "'L-PEPTIDE LINKING'"
            else:
                rt = "NON-POLYMER"
            lines.append(f"{_cif_quote(rn)} {rt} n")
    lines += ["#", "loop_",
              "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol",
              "_atom_site.label_atom_id", "_atom_site.label_alt_id", "_atom_site.label_comp_id",
              "_atom_site.label_asym_id", "_atom_site.label_entity_id", "_atom_site.label_seq_id",
              "_atom_site.pdbx_PDB_ins_code", "_atom_site.Cartn_x", "_atom_site.Cartn_y",
              "_atom_site.Cartn_z", "_atom_site.occupancy", "_atom_site.B_iso_or_equiv",
              "_atom_site.auth_seq_id", "_atom_site.auth_comp_id", "_atom_site.auth_asym_id",
              "_atom_site.auth_atom_id", "_atom_site.pdbx_PDB_model_num"]
    for a in atoms:
        grp = "HETATM" if a.get("hetatm") else "ATOM"
        ch = a["chain"]
        eid = chain_entity.get(ch, 1)
        an = _cif_quote(a["atom_name"])
        lines.append(
            f"{grp} {int(a['serial'])} {_cif_quote(a['element'])} {an} . "
            f"{_cif_quote(a['resname'])} {_cif_quote(ch)} {eid} {int(a['resid'])} ? "
            f"{a['x']:.3f} {a['y']:.3f} {a['z']:.3f} 1.00 0.00 "
            f"{int(a['resid'])} {_cif_quote(a['resname'])} {_cif_quote(ch)} {an} 1"
        )
    path.write_text("\n".join(lines) + "\n")


def _rdkit_ligand_to_cif(mol: Chem.Mol, path: Path, comp_id: str = LIG_COMP, chain: str = LIG_CHAIN, resid: int = 1):
    conf = mol.GetConformer()
    names = {}
    counts: dict[str, int] = {}
    for a in mol.GetAtoms():
        el = a.GetSymbol()
        counts[el] = counts.get(el, 0) + 1
        names[a.GetIdx()] = f"{el}{counts[el]}"
    comp = comp_id
    lines = ["data_ligand", "#", "loop_", "_chem_comp.id", "_chem_comp.type", f"{comp} NON-POLYMER", "#",
             "loop_",
             "_chem_comp_atom.comp_id", "_chem_comp_atom.atom_id", "_chem_comp_atom.type_symbol",
             "_chem_comp_atom.charge", "_chem_comp_atom.pdbx_aromatic_flag",
             "_chem_comp_atom.pdbx_leaving_atom_flag",
             "_chem_comp_atom.pdbx_model_Cartn_x_ideal",
             "_chem_comp_atom.pdbx_model_Cartn_y_ideal",
             "_chem_comp_atom.pdbx_model_Cartn_z_ideal"]
    for a in mol.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        lines.append(f"{comp} {names[a.GetIdx()]} {a.GetSymbol()} {int(a.GetFormalCharge())} "
                     f"{'Y' if a.GetIsAromatic() else 'N'} N {p.x:.3f} {p.y:.3f} {p.z:.3f}")
    lines += ["#", "loop_",
              "_chem_comp_bond.pdbx_ordinal", "_chem_comp_bond.comp_id",
              "_chem_comp_bond.atom_id_1", "_chem_comp_bond.atom_id_2",
              "_chem_comp_bond.value_order", "_chem_comp_bond.pdbx_aromatic_flag",
              "_chem_comp_bond.pdbx_stereo_config"]
    bn = {Chem.BondType.SINGLE: "SING", Chem.BondType.DOUBLE: "DOUB",
          Chem.BondType.TRIPLE: "TRIP", Chem.BondType.AROMATIC: "AROM"}
    for i, b in enumerate(mol.GetBonds(), 1):
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        lines.append(f"{i} {comp} {names[a1.GetIdx()]} {names[a2.GetIdx()]} "
                     f"{bn.get(b.GetBondType(), 'SING')} {'Y' if b.GetIsAromatic() else 'N'} ?")
    lines += ["#", "loop_",
              "_atom_site.group_PDB", "_atom_site.type_symbol", "_atom_site.label_atom_id",
              "_atom_site.label_alt_id", "_atom_site.label_comp_id", "_atom_site.label_asym_id",
              "_atom_site.label_entity_id", "_atom_site.label_seq_id", "_atom_site.pdbx_PDB_ins_code",
              "_atom_site.auth_seq_id", "_atom_site.auth_comp_id", "_atom_site.auth_asym_id",
              "_atom_site.auth_atom_id", "_atom_site.id", "_atom_site.B_iso_or_equiv",
              "_atom_site.occupancy", "_atom_site.pdbx_formal_charge",
              "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z",
              "_atom_site.pdbx_PDB_model_num"]
    atoms = []
    for i, a in enumerate(mol.GetAtoms(), 1):
        p = conf.GetAtomPosition(a.GetIdx())
        nm = names[a.GetIdx()]
        lines.append(f"HETATM {a.GetSymbol()} {nm} . {comp} {chain} 1 {resid} . {resid} {comp} {chain} {nm} "
                     f"{i} 0.0 1.0 {int(a.GetFormalCharge())} {p.x:.3f} {p.y:.3f} {p.z:.3f} 1")
        atoms.append({"serial": i, "atom_name": nm, "resname": comp, "chain": chain,
                      "resid": resid, "element": a.GetSymbol(), "x": p.x, "y": p.y, "z": p.z,
                      "hetatm": True})
    path.write_text("\n".join(lines) + "\n")
    return atoms, names


def _prepare_rdkit_mol(mol: Chem.Mol) -> Chem.Mol:
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("无法解析分子文件")
    mol = Chem.RemoveHs(mol)
    if mol.GetNumConformers() and mol.GetConformer().Is3D():
        # Keep the supplied heavy-atom coordinates when restoring hydrogens.
        return Chem.AddHs(mol, addCoords=True)

    mol = Chem.AddHs(mol)
    # Embedding can clear the 2D conformer and return -1 for flexible molecules.
    for random_coords in (False, True):
        conf_id = AllChem.EmbedMolecule(mol, randomSeed=42, useRandomCoords=random_coords)
        if conf_id >= 0 and mol.GetNumConformers() and mol.GetConformer().Is3D():
            break
    else:
        raise ValueError("无法生成三维构象，请检查分子结构或上传带三维坐标的 SDF 文件")

    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=1000)
    elif AllChem.UFFHasAllMoleculeParams(mol):
        AllChem.UFFOptimizeMolecule(mol, maxIters=1000)
    return mol


def parse_molecule_upload(path: Path, filename: str, smiles_text: str | None = None) -> dict:
    """Parse SDF/MOL/MOL2/SMILES/PDB/CIF. Returns metadata + normalized files under upload dir."""
    ext = Path(filename).suffix.lower() if filename else ""
    if path.suffix and path.suffix.lower() in (".sdf", ".mol", ".mol2", ".smi", ".smiles", ".pdb", ".ent", ".cif", ".mmcif"):
        ext = path.suffix.lower()
    uid = uuid.uuid4().hex[:10]
    work = UPLOADS_DIR / ("_staging_" + uid)
    work.mkdir(parents=True, exist_ok=True)
    try:
        return _parse_molecule_into(work, uid, path, filename, smiles_text, ext)
    except Exception:
        shutil.rmtree(work, ignore_errors=True)
        raise


def _parse_molecule_into(work: Path, uid: str, path: Path, filename: str,
                         smiles_text: str | None, ext: str) -> dict:
    (work / ("original" + (ext or ".dat"))).write_bytes(path.read_bytes())

    is_macro = ext in (".pdb", ".ent", ".cif", ".mmcif", ".pdbx")
    data: dict[str, Any] = {"upload_id": uid, "filename": filename, "workdir": str(work)}

    if ext in (".smi", ".smiles", ".txt") and smiles_text is None:
        smiles_text = path.read_text(errors="ignore").strip().splitlines()[0].strip()
    if smiles_text:
        mol = Chem.MolFromSmiles(smiles_text)
        if mol is None:
            raise ValueError("无效的 SMILES 字符串")
        mol = _prepare_rdkit_mol(mol)
        return _finish_ligand(mol, work, data, source="smiles")

    if ext in (".sdf", ".mol"):
        suppl = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
        mol = next((m for m in suppl if m is not None), None)
        if mol is None:
            mol = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=True)
        if mol is None:
            raise ValueError("无法解析 SDF/MOL 文件")
        mol = _prepare_rdkit_mol(mol)
        return _finish_ligand(mol, work, data, source=ext[1:])

    if ext == ".mol2":
        mol = Chem.MolFromMol2File(str(path), removeHs=False, sanitize=True)
        if mol is None:
            mol = Chem.MolFromMol2File(str(path), removeHs=False, sanitize=False)
        if mol is None:
            raise ValueError("无法解析 MOL2 文件")
        mol = _prepare_rdkit_mol(mol)
        return _finish_ligand(mol, work, data, source="mol2")

    if not is_macro:
        raise ValueError("不支持的文件格式，请上传 SDF / MOL / MOL2 / SMILES / PDB / CIF")

    # macromolecule via gemmi
    try:
        text = path.read_text(errors="ignore")
        if ext in (".pdb", ".ent"):
            st = gemmi.read_pdb_string(text)
        else:
            doc = gemmi.cif.read_string(text)
            st = gemmi.make_structure_from_block(doc.sole_block())
    except Exception as e:
        raise ValueError(f"无法解析结构文件: {e}")
    if len(st) == 0:
        raise ValueError("结构文件中没有模型")
    # Keep first model; drop waters
    model = st[0]
    chains_info = []
    atoms = []
    serial = 0
    has_polymer = False
    has_ligand = False
    has_protein = False
    has_dna = False
    has_rna = False
    # write cleaned structure for RFD4
    clean = gemmi.Structure()
    clean.name = "substrate"
    clean.spacegroup_hm = "P 1"
    clean.cell = gemmi.UnitCell(100, 100, 100, 90, 90, 90)
    cm = gemmi.Model("1")
    for ch in model:
        new_ch = gemmi.Chain(ch.name)
        res_list = []
        for res in sorted(ch, key=lambda r: (r.seqid.num, str(r.seqid.icode))):
            if res.name in ("HOH", "WAT", "DOD"):
                continue
            new_res = gemmi.Residue()
            new_res.name = res.name
            new_res.seqid = res.seqid
            new_res.entity_type = res.entity_type
            n_before = serial
            for at in res:
                if at.element.name == "H":
                    continue
                x, y, z = at.pos.x, at.pos.y, at.pos.z
                if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                    continue
                serial += 1
                atoms.append({"serial": serial, "atom_name": at.name, "resname": res.name,
                              "chain": ch.name, "resid": res.seqid.num, "element": at.element.name,
                              "x": x, "y": y, "z": z,
                              "hetatm": res.het_flag == "H" or res.name not in STD_AA | DNA_RES | RNA_RES})
                na = gemmi.Atom()
                na.name = at.name
                na.element = at.element
                na.pos = gemmi.Position(x, y, z)
                na.occ = 1.0
                new_res.add_atom(na)
            if serial > n_before:
                new_ch.add_residue(new_res)
                res_list.append(res)
        if len(new_ch) > 0:
            cm.add_chain(new_ch)
            names = {r.name for r in res_list}
            if names & STD_AA:
                ctype = "protein"; has_protein = True; has_polymer = True
            elif names & DNA_RES:
                ctype = "dna"; has_dna = True; has_polymer = True
            elif names & RNA_RES:
                ctype = "rna"; has_rna = True; has_polymer = True
            else:
                ctype = "ligand"; has_ligand = True
            resids = sorted({r.seqid.num for r in res_list})
            chains_info.append({"chain": ch.name, "type": ctype, "n_res": len(res_list),
                                "resids": resids, "min_resid": min(resids), "max_resid": max(resids),
                                "first_resname": res_list[0].name})
    clean.add_model(cm)
    if serial == 0:
        raise ValueError("结构文件为空")
    # Write normalized CIF for RFD4
    cif_path = work / "input.cif"
    _write_macro_cif(atoms, chains_info, cif_path)

    # Write clean PDB for viewer
    vpdb = work / "viewer.pdb"
    _write_pdb_from_atoms(atoms, vpdb, hetatm_all=False)

    sub_type = "ligand"
    if has_protein and has_ligand:
        sub_type = "protein_ligand"
    elif has_protein:
        sub_type = "protein"
    elif has_dna:
        sub_type = "dna"
    elif has_rna:
        sub_type = "rna"
    elif has_ligand:
        sub_type = "ligand"

    data.update({
        "kind": "macromolecule",
        "substrate_type": sub_type,
        "chains": chains_info,
        "atoms": [round_dict_atom(a) for a in atoms if all(math.isfinite(float(a[k])) for k in ("x", "y", "z"))],
        "n_atoms": len([a for a in atoms if all(math.isfinite(float(a[k])) for k in ("x", "y", "z"))]),
        "cif": str(cif_path),
        "viewer_pdb": str(vpdb),
        "viewer_sdf": None,
        "has_polymer": has_polymer,
    })
    data["n_atoms"] = len(data["atoms"])
    return _finalize_upload(work, data)


def round_dict_atom(a):
    return {k: (round(v, 3) if isinstance(v, float) else v) for k, v in a.items()}


def _finish_ligand(mol: Chem.Mol, work: Path, data: dict, source: str) -> dict:
    comp = LIG_COMP
    chain = LIG_CHAIN
    cif_path = work / "input.cif"
    atoms, names = _rdkit_ligand_to_cif(mol, cif_path, comp, chain, 1)
    # write SDF and PDB
    sdf_path = work / "ligand.sdf"
    w = Chem.SDWriter(str(sdf_path))
    w.write(mol)
    w.close()
    vpdb = work / "viewer.pdb"
    _write_pdb_from_atoms(atoms, vpdb, hetatm_all=True)
    data.update({
        "kind": "ligand",
        "substrate_type": "ligand",
        "chains": [{"chain": chain, "type": "ligand", "n_res": 1,
                    "resids": [1], "min_resid": 1, "max_resid": 1, "first_resname": comp}],
        "atoms": [round_dict_atom(a) for a in atoms if all(math.isfinite(float(a[k])) for k in ("x", "y", "z"))],
        "n_atoms": len([a for a in atoms if all(math.isfinite(float(a[k])) for k in ("x", "y", "z"))]),
        "cif": str(cif_path),
        "viewer_pdb": str(vpdb),
        "viewer_sdf": str(sdf_path),
        "sdf": str(sdf_path),
        "smiles": Chem.MolToSmiles(Chem.RemoveHs(mol)),
        "has_polymer": False,
        "source": source,
    })
    return _finalize_upload(work, data)


def load_upload(upload_id: str) -> dict:
    if not re.fullmatch(r"[A-Za-z0-9_-]+", str(upload_id or "")):
        raise FileNotFoundError("上传记录不存在")
    info = UPLOADS_DIR / upload_id / "info.json"
    if not info.exists():
        raise FileNotFoundError("上传记录不存在")
    data = _loads_strict(info.read_text())
    _check_finite(data)
    return data


def build_design_spec(upload: dict, hotspot_atom_ids: list[int], length_min: int, length_max: int,
                      out_path: Path) -> dict:
    """Write YAML condition spec for RFD4 and return selection metadata."""
    if length_min < 10 or length_max < length_min or length_max > 600:
        raise ValueError("蛋白长度需在 10-600 之间且最小值不大于最大值")
    if length_max - length_min > 200:
        raise ValueError("最大与最小氨基酸数之差不能超过 200")
    chains = upload.get("chains", [])
    contig_tokens = []
    for c in chains:
        ch = c["chain"]
        if c["type"] in ("ligand",):
            resids = c["resids"]
            token = f"{ch}{resids[0]}"
        else:
            token = f"{ch}{c['min_resid']}-{c['max_resid']}"
        contig_tokens.append(token)
        contig_tokens.append("/0")
    if not contig_tokens:
        raise ValueError("底物结构中没有可用链")
    design_start = length_min
    design_end = length_max
    contig_tokens.append(f"E1:{design_start}-{design_end}")
    contig = ", ".join(contig_tokens)

    atoms_by_id = {int(a["serial"]): a for a in upload["atoms"]}
    hot_atoms = []
    for aid in hotspot_atom_ids:
        a = atoms_by_id.get(int(aid))
        if a:
            hot_atoms.append(a)
    if not hot_atoms:
        raise ValueError("请至少选择一个热点原子")

    c_crd_sel = []
    c_seq_sel = []
    for c in chains:
        sel = f"sel('{c['chain']}')"
        c_crd_sel.append({"select": sel})
        if c["type"] in ("protein", "dna", "rna"):
            c_seq_sel.append({"select": sel})
    conditions: dict[str, Any] = {"C_CRD": {"true": c_crd_sel}}
    if c_seq_sel:
        conditions["C_SEQ"] = {"true": c_seq_sel}
    hot_sel = []
    seen = set()
    for a in hot_atoms:
        key = (a["chain"], a["resname"], int(a["resid"]), a["atom_name"])
        if key in seen:
            continue
        seen.add(key)
        # quote-safe selection
        ch, rn, ri, an = key
        if "'" in an or "'" in ch or "'" in rn:
            continue
        hot_sel.append({"select": f"sel('{ch}/{rn}/{ri}/{an}')"})
    if not hot_sel:
        raise ValueError("热点原子名称无法生成选择语句")
    conditions["C_HOT"] = {"true": hot_sel}
    spec = {
        "design": {
            "input": str(upload["cif"]),
            "contig": contig,
            "conditions": conditions,
        }
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(yaml.safe_dump(spec, sort_keys=False, allow_unicode=True))
    meta = {
        "spec_path": str(out_path),
        "contig": contig,
        "conditions": conditions,
        "hotspot_atoms": [{"serial": a["serial"], "chain": a["chain"], "resname": a["resname"],
                           "resid": a["resid"], "atom_name": a["atom_name"]} for a in hot_atoms],
        "design_chain": "A",
        "design_resname": "E1",
        "length_min": length_min,
        "length_max": length_max,
    }
    return meta
