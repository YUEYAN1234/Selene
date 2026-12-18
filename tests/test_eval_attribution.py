import tempfile
import unittest
from pathlib import Path

from backend import jobs, metrics


class EvalCsvParsingTests(unittest.TestCase):
    def _parse(self, header, row):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        p = Path(tmp.name) / "per_example_metrics.csv"
        p.write_text(",".join(header) + "\n" + ",".join(row) + "\n")
        return metrics.parse_eval_csv(p)

    def test_exact_column_matching_ignores_order_and_similar_names(self):
        header = ["example_id", "x_plddt_coi", "overall_plddt", "oracle_dna.plddt_coi",
                  "oracle_dna.overall_plddt", "oracle_dna.iptm_coi", "oracle_dna.overall_iptm",
                  "oracle_dna.min_ipae_coi", "oracle_dna.ipae_coi"]
        row = ["design_1_generated_ab12cd34", "99", "88", "75.5", "80.0", "0.4", "0.9", "3.2", "7.7"]
        d = self._parse(header, row)["design_1_generated_ab12cd34"]
        self.assertEqual(d["plddt"], 75.5)
        self.assertEqual(d["iptm"], 0.4)
        self.assertEqual(d["min_ipae"], 3.2)
        self.assertEqual(d["ipae"], 7.7)

        shuffled = list(reversed(header))
        shuffled_row = [row[header.index(c)] for c in shuffled]
        d2 = self._parse(shuffled, shuffled_row)["design_1_generated_ab12cd34"]
        for key in ("plddt", "iptm", "min_ipae", "ipae"):
            self.assertEqual(d[key], d2[key])

    def test_zero_values_preserved_and_missing_columns_stay_none(self):
        header = ["example_id", "oracle_dna.plddt_coi", "oracle_dna.overall_ptm",
                  "refolded_backbone_rmsd.rmsd", "oracle_dna.overall_pae"]
        row = ["design_2_generated_ff", "0", "0.0", "0.000", "0"]
        d = self._parse(header, row)["design_2_generated_ff"]
        self.assertEqual(d["plddt"], 0.0)
        self.assertEqual(d["ptm"], 0.0)
        self.assertEqual(d["eval_backbone_rmsd"], 0.0)
        self.assertEqual(d["pae"], 0.0)
        self.assertIsNone(d["iptm"])
        self.assertIsNone(d["eval_binder_rmsd"])

    def test_duplicate_example_id_is_rejected(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        p = Path(tmp.name) / "m.csv"
        p.write_text("example_id,oracle_dna.plddt_coi\ndesign_1_generated_a,50\ndesign_1_generated_a,60\n")
        with self.assertRaisesRegex(ValueError, "重复"):
            metrics.parse_eval_csv(p)


class EvalAttributionTests(unittest.TestCase):
    def test_source_stem(self):
        self.assertEqual(jobs._eval_source_stem("design_1_generated_ab12cd34"), "design_1")
        self.assertEqual(jobs._eval_source_stem("design_1_generated"), "design_1")
        self.assertIsNone(jobs._eval_source_stem("unexpected"))
        self.assertIsNone(jobs._eval_source_stem(None))

    def test_prefix_similar_records_do_not_collide(self):
        eval_map = {
            "design_10_generated_08a57b43": {"eval_example_id": "design_10_generated_08a57b43", "plddt": 90},
            "design_1_generated_e8313e58": {"eval_example_id": "design_1_generated_e8313e58", "plddt": 70},
        }
        by_stem, conflicts = jobs.build_eval_lookup(eval_map)
        self.assertFalse(conflicts)
        self.assertEqual(by_stem["design_1"]["eval_example_id"], "design_1_generated_e8313e58")
        self.assertEqual(by_stem["design_10"]["eval_example_id"], "design_10_generated_08a57b43")

    def test_order_independent_and_conflicts_reported(self):
        eval_map = {
            "design_2_generated_aaaa": {"eval_example_id": "design_2_generated_aaaa", "plddt": 10},
            "design_2_generated_bbbb": {"eval_example_id": "design_2_generated_bbbb", "plddt": 20},
        }
        by_stem, conflicts = jobs.build_eval_lookup(dict(reversed(list(eval_map.items()))))
        self.assertEqual(conflicts, {"design_2"})
        self.assertNotIn("design_2", by_stem)

    def test_missing_number_is_not_linked(self):
        by_stem, conflicts = jobs.build_eval_lookup(
            {"design_3_generated_aa": {"eval_example_id": "design_3_generated_aa"}})
        self.assertNotIn("design_30", by_stem)
        self.assertNotIn("design_2", by_stem)
        self.assertIn("design_3", by_stem)
        self.assertFalse(conflicts)
