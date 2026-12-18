import math
import tempfile
import unittest
from pathlib import Path

import gemmi
import numpy as np

from backend import metrics


def _sphere_points(n=2000):
    idx = np.arange(n, dtype=float)
    phi = np.arccos(1.0 - 2.0 * (idx + 0.5) / n)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)


def _reference_sasa(atoms, probe=1.4, n_points=2000):
    """Independent brute-force Shrake-Rupley for small test systems."""
    pts = _sphere_points(n_points)
    radii = np.array([a[3] for a in atoms]) + probe
    coords = np.array([[a[0], a[1], a[2]] for a in atoms], dtype=float)
    total = 0.0
    for i, (c, r) in enumerate(zip(coords, radii)):
        test = c + r * pts
        occluded = np.zeros(len(test), dtype=bool)
        for j, (c2, r2) in enumerate(zip(coords, radii)):
            if i == j:
                continue
            occluded |= ((test - c2) ** 2).sum(axis=1) < r2 * r2
        total += 4 * math.pi * r * r * (1 - occluded.mean())
    return total


def _make_chain(name, origin, resnames):
    ch = gemmi.Chain(name)
    x0, y0, z0 = origin
    offsets = [("N", -1.2, 0.0, 0.0), ("CA", 0.0, 0.0, 0.0), ("C", 1.2, 0.0, 0.0),
               ("O", 1.8, 0.8, 0.0), ("CB", 0.0, 1.4, 0.2)]
    for i, resname in enumerate(resnames, 1):
        res = gemmi.Residue()
        res.name = resname
        res.seqid = gemmi.SeqId(i, " ")
        for aname, dx, dy, dz in offsets:
            at = gemmi.Atom()
            at.name = aname
            at.element = gemmi.Element("H" if aname.startswith("H") else
                                       ("O" if aname == "O" else ("N" if aname == "N" else "C")))
            at.pos = gemmi.Position(x0 + dx + i * 3.8, y0 + dy, z0 + dz)
            res.add_atom(at)
        ch.add_residue(res)
    return ch


def _write_complex(path, shift=(0.0, 0.0, 0.0), design_offset=0.0):
    st = gemmi.Structure()
    st.spacegroup_hm = "P 1"
    st.cell = gemmi.UnitCell(200, 200, 200, 90, 90, 90)
    model = gemmi.Model("1")
    sx, sy, sz = shift
    # Design chain A near chain B (substrate) or far apart
    model.add_chain(_make_chain("A", (-6.0 + design_offset + sx, sy, sz), ["ALA", "LEU", "VAL"]))
    model.add_chain(_make_chain("B", (sx, sy, sz), ["ALA", "GLY"]))
    st.add_model(model)
    st.write_pdb(str(path))


class SasaInvariantTests(unittest.TestCase):
    def test_single_sphere_known_area_and_translation(self):
        r = 1.7
        theory = 4 * math.pi * (r + 1.4) ** 2
        areas = [metrics._sasa([(x, y, z, r)]) for x, y, z in
                 [(0, 0, 0), (100, -250, 88.5), (-1000, 2000, -3000)]]
        for area in areas:
            self.assertAlmostEqual(area, theory, places=4)
        self.assertLess(max(areas) - min(areas), 1e-9)

    def test_matches_independent_bruteforce_reference(self):
        atoms = [(0.0, 0.0, 0.0, 1.7), (2.7, 0.3, 0.0, 1.8), (1.3, 2.6, 0.4, 1.6)]
        fast = metrics._sasa(atoms, n_points=200)
        ref = _reference_sasa(atoms, n_points=2000)
        self.assertLess(abs(fast - ref) / ref, 0.01)
        shifted = [(x + 1234.5, y - 987.6, z + 55.5, r) for x, y, z, r in atoms]
        self.assertAlmostEqual(metrics._sasa(atoms, n_points=200),
                               metrics._sasa(shifted, n_points=200), places=6)

    def test_bsa_translation_invariant_and_zero_when_far(self):
        with tempfile.TemporaryDirectory() as tmp:
            p1 = Path(tmp) / "a.pdb"
            p2 = Path(tmp) / "b.pdb"
            far = Path(tmp) / "far.pdb"
            _write_complex(p1)
            _write_complex(p2, shift=(150.0, -75.0, 33.3))
            _write_complex(far, design_offset=400.0)
            b1 = metrics.compute_bsa(p1, ["B"])
            b2 = metrics.compute_bsa(p2, ["B"])
            bf = metrics.compute_bsa(far, ["B"])
        self.assertIsNotNone(b1)
        self.assertGreater(b1, 0)
        self.assertEqual(b1, b2)
        self.assertEqual(bf, 0.0)


class ScoreTests(unittest.TestCase):
    def test_screen_score_components_and_missing(self):
        self.assertIsNone(metrics.compute_screen_score({}))
        s = metrics.compute_screen_score({"binder_rmsd": 10, "plddt": 80, "bsa": 600})
        self.assertAlmostEqual(s, 10 + 2 + 1, places=3)
        s2 = metrics.compute_screen_score({"binder_rmsd": 10, "plddt": 80, "bsa": 1000})
        self.assertAlmostEqual(s2, 12, places=3)
        self.assertEqual(metrics.compute_screen_score({"binder_rmsd": 0, "plddt": 0, "bsa": 0}),
                         round(10 + 4, 3))
