import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from rdkit import Chem
from rdkit.Chem import AllChem

from backend import molecule


# PubChem CID 452110, a flexible molecule that fails default embedding with seed 42.
SMILES = "CCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCC"


class MoleculeUploadTests(unittest.TestCase):
    def test_smiles_and_2d_sdf_produce_3d_structures(self):
        mol = Chem.AddHs(Chem.MolFromSmiles(SMILES))
        AllChem.Compute2DCoords(mol)
        with tempfile.TemporaryDirectory() as tmp, patch.object(molecule, "UPLOADS_DIR", Path(tmp)):
            path = Path(tmp) / "upload"
            for filename, text in (("molecule.smi", SMILES), ("molecule.sdf", None)):
                with self.subTest(filename=filename):
                    path.write_text(text or Chem.MolToMolBlock(mol) + "$$$$\n")
                    result = molecule.parse_molecule_upload(path, filename, text)
                    self.assertEqual(result["smiles"], Chem.MolToSmiles(Chem.RemoveHs(mol)))
                    self.assertEqual(result["n_atoms"], mol.GetNumAtoms())
                    saved = next(Chem.SDMolSupplier(result["viewer_sdf"], removeHs=False))
                    conf = saved.GetConformer()
                    self.assertTrue(conf.Is3D())
                    self.assertTrue(all(math.isfinite(v) for v in conf.GetPositions().flat))
                    self.assertTrue(any(abs(z) > 0.01 for z in conf.GetPositions()[:, 2]))

    def test_failed_embedding_stops_before_optimization(self):
        with patch.object(AllChem, "EmbedMolecule", return_value=-1) as embed, \
             patch.object(AllChem, "MMFFOptimizeMolecule") as optimize:
            with self.assertRaisesRegex(ValueError, "无法生成三维构象"):
                molecule._prepare_rdkit_mol(Chem.MolFromSmiles("CCO"))
            self.assertEqual([c.kwargs["useRandomCoords"] for c in embed.call_args_list], [False, True])
            optimize.assert_not_called()

    def test_existing_3d_coordinates_are_preserved(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
        AllChem.EmbedMolecule(mol, randomSeed=7)
        mol = Chem.RemoveHs(mol)
        with patch.object(AllChem, "EmbedMolecule") as embed:
            prepared = molecule._prepare_rdkit_mol(mol)
            embed.assert_not_called()
        self.assertEqual(mol.GetConformer().GetPositions().tolist(),
                         Chem.RemoveHs(prepared).GetConformer().GetPositions().tolist())
