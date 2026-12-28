"""Small checks for guide direction and join cardinality."""

import importlib.util
import tempfile
import unittest
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


merge_script = load_script("07_merge_mageck_bestimate.py")
join_script = load_script("join_musa_predictions_with_screen_stats.py")


class WorkflowJoinTests(unittest.TestCase):
    def test_top_tables_keep_the_correct_lfc_direction(self):
        rows = pd.DataFrame([
            {"sgrna": "positive", "Gene": "NF1", "LFC": 2.0, "FDR": 0.01, "_merge": "both"},
            {"sgrna": "negative", "Gene": "NF1", "LFC": -2.0, "FDR": 0.001, "_merge": "both"},
        ])
        with tempfile.TemporaryDirectory() as tmp:
            paths = merge_script.write_outputs(rows, Path(tmp), "NF1", 0.05, 10)
            self.assertEqual(pd.read_csv(paths["top_enriched"]).sgrna.tolist(), ["positive"])
            self.assertEqual(pd.read_csv(paths["top_depleted"]).sgrna.tolist(), ["negative"])

    def test_duplicate_bestimate_guide_ids_are_rejected(self):
        mageck = pd.DataFrame({"sgrna": ["guide-1"]})
        bestimate = pd.DataFrame({"ID": ["guide-1", "guide-1"]})
        with self.assertRaisesRegex(ValueError, "duplicate guide IDs"):
            merge_script.merge_mageck_with_bestimate(mageck, bestimate)

    def test_clean_significant_table_is_not_limited_to_top_n(self):
        rows = pd.DataFrame([
            {"sgrna": "one", "Gene": "NF1", "LFC": 2.0, "FDR": 0.01, "_merge": "both", "clean_single_edit_cds": True, "GC_ok": True},
            {"sgrna": "two", "Gene": "NF1", "LFC": 1.0, "FDR": 0.02, "_merge": "both", "clean_single_edit_cds": True, "GC_ok": True},
        ])
        with tempfile.TemporaryDirectory() as tmp:
            paths = merge_script.write_outputs(rows, Path(tmp), "NF1", 0.05, 1)
            self.assertEqual(len(pd.read_csv(paths["clean_sig"])), 2)

    def test_musa_hgvs_join_expands_multiple_guide_matches(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            merged = folder / "merged.csv"
            musa = folder / "musa.csv"
            output = folder / "joined.csv"
            columns = ["HGVS", *join_script.REQUESTED_MERGED_COLUMNS]
            pd.DataFrame([
                {"HGVS": "variant-1", "sgrna": "guide-1"},
                {"HGVS": "variant-1", "sgrna": "guide-2"},
            ], columns=columns).to_csv(merged, index=False)
            pd.DataFrame({"vcf_id": ["variant-1"]}).to_csv(musa, index=False)
            lookup, _ = join_script.build_lookup(merged, "screen_")
            stats = join_script.join_expanded(musa, output, lookup, "screen_")
            self.assertEqual(stats["expanded_output_rows"], 2)
            self.assertEqual(pd.read_csv(output).screen_sgrna.tolist(), ["guide-1", "guide-2"])


if __name__ == "__main__":
    unittest.main()
