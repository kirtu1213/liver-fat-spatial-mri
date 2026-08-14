from __future__ import annotations

import json
import os
import subprocess
import sys
import unittest
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from liver_fat_spatial import (  # noqa: E402
    EROSION_SETTINGS_VOXELS,
    PRIMARY_EROSION_VOXELS,
    SplineCalibration,
    classify_whole_liver_validity,
    erode_mask_voxels,
    high_ff_fraction,
    summarize_ideal_pdff,
    segment_is_valid,
    three_d_mean_ff,
)


class ErosionTests(unittest.TestCase):
    def test_two_d_erosion_settings_match_manuscript(self) -> None:
        self.assertEqual(EROSION_SETTINGS_VOXELS, (0, 1, 2))
        self.assertEqual(PRIMARY_EROSION_VOXELS, 2)

    def test_two_voxel_erosion_of_cube(self) -> None:
        mask = np.ones((5, 5, 5), dtype=bool)
        eroded = erode_mask_voxels(mask, iterations=2)
        self.assertEqual(int(eroded.sum()), 1)
        self.assertTrue(eroded[2, 2, 2])

    def test_two_voxel_erosion_of_2d_square(self) -> None:
        mask = np.ones((5, 5), dtype=bool)
        eroded = erode_mask_voxels(mask, iterations=2)
        self.assertEqual(int(eroded.sum()), 1)
        self.assertTrue(eroded[2, 2])


class SummaryTests(unittest.TestCase):
    def test_three_d_summary_is_arithmetic_mean(self) -> None:
        self.assertEqual(three_d_mean_ff([1.0, 2.0, 9.0]), 4.0)

    def test_high_ff_fraction_is_percentage(self) -> None:
        self.assertAlmostEqual(high_ff_fraction([5.0, 10.0, 20.0]), 200 / 3)

    def test_two_d_summary_is_arithmetic_mean(self) -> None:
        pdff = np.asarray([[1.0, 2.0], [10.0, 20.0]])
        r2 = np.zeros_like(pdff)
        result = summarize_ideal_pdff(
            pdff,
            r2,
            np.ones_like(pdff, dtype=bool),
            erosion_voxels=0,
        )
        self.assertEqual(result.mean_pdff, float(np.mean(pdff)))
        self.assertEqual(result.qc_label, "Pass")

    def test_three_d_validity_rules(self) -> None:
        self.assertEqual(classify_whole_liver_validity(79, 100), "Fail")
        self.assertEqual(classify_whole_liver_validity(85, 100), "Borderline")
        self.assertEqual(classify_whole_liver_validity(95, 100), "Pass")
        self.assertTrue(segment_is_valid(100, 125))
        self.assertFalse(segment_is_valid(99, 120))


class CalibrationTests(unittest.TestCase):
    def test_calibration_is_finite_and_monotonic_on_study_range(self) -> None:
        model = SplineCalibration.from_json(ROOT / "config" / "calibration_model.json")
        values = model.predict(np.asarray([2.5, 5.0, 10.0, 20.0]))
        self.assertTrue(np.all(np.isfinite(values)))
        self.assertTrue(np.all(np.diff(values) > 0))

    def test_calibration_config_matches_manuscript_definition(self) -> None:
        data = json.loads((ROOT / "config" / "calibration_model.json").read_text(encoding="utf-8"))
        self.assertIn("arithmetic mean PDFF", data["outcome_definition"])
        self.assertIn("two-voxel", data["outcome_definition"])


class IntegratedWorkflowExampleTests(unittest.TestCase):
    def test_example_reports_regional_reference_and_four_whole_liver_domains(self) -> None:
        environment = os.environ.copy()
        environment["PYTHONDONTWRITEBYTECODE"] = "1"
        completed = subprocess.run(
            [sys.executable, str(ROOT / "examples" / "run_synthetic.py")],
            cwd=ROOT,
            env=environment,
            check=True,
            capture_output=True,
            text=True,
        )
        result = json.loads(completed.stdout)

        self.assertEqual(
            set(result),
            {"regional_ideal_pdff", "whole_liver_dixon"},
        )
        self.assertEqual(
            set(result["whole_liver_dixon"]),
            {
                "fat_burden",
                "high_fat_parenchymal_extent",
                "intrahepatic_variability",
                "regional_distribution",
            },
        )
        self.assertEqual(result["regional_ideal_pdff"]["two_d_mean_pdff_percent"], 10.0)
        self.assertEqual(
            set(result["whole_liver_dixon"]["fat_burden"]),
            {"three_d_mean_ff_percent"},
        )
        self.assertEqual(
            set(result["whole_liver_dixon"]["high_fat_parenchymal_extent"]),
            {"high_ff_fraction_percent"},
        )
        self.assertEqual(
            set(result["whole_liver_dixon"]["intrahepatic_variability"]),
            {"ff_variability_pp"},
        )
        self.assertEqual(
            set(result["whole_liver_dixon"]["regional_distribution"]),
            {"segmental_gradient_pp"},
        )


if __name__ == "__main__":
    unittest.main()
