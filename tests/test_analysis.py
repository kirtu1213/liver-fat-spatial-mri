from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


def load_script(name: str, relative_path: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {relative_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


atlas = load_script("spatial_atlas", "analysis/01_spatial_atlas.py")
repeat_whuh = load_script("repeat_whuh", "analysis/07_repeat_and_whuh.py")


class AtlasTests(unittest.TestCase):
    def test_atlas_uses_median_and_interquartile_range(self) -> None:
        data = pd.DataFrame({
            "record_key": ["a", "b", "c"],
            "mean_ff_percent": [1.0, 1.0, 1.0],
            "segment": ["S1", "S1", "S1"],
            "segment_mean_ff_percent": [1.0, 2.0, 101.0],
        })
        result = atlas.summarize_atlas(data)
        self.assertEqual(result.loc[0, "median_segment_deviation_pp"], 1.0)
        self.assertEqual(result.loc[0, "p25_segment_deviation_pp"], 0.5)
        self.assertEqual(result.loc[0, "p75_segment_deviation_pp"], 50.5)

    def test_cross_cohort_agreement_uses_median_segment_summaries(self) -> None:
        ukb = pd.DataFrame({
            "ff_stratum": ["low", "low", "high", "high"],
            "segment": ["S1", "S2", "S1", "S2"],
            "median_segment_deviation_pp": [-1.0, 1.0, -2.0, 2.0],
        })
        whuh = ukb.copy()
        result = repeat_whuh.segment_pattern_agreement(ukb, whuh)
        self.assertEqual(result["n_stratum_segment_cells"], 4)
        self.assertAlmostEqual(result["spearman_r"], 1.0)
        self.assertAlmostEqual(result["mae_pp"], 0.0)


if __name__ == "__main__":
    unittest.main()
