"""Run the core phenotype functions on synthetic values."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from liver_fat_spatial import SplineCalibration, derive_spatial_metrics, summarize_ideal_pdff
from liver_fat_spatial.phenotypes import load_residual_coefficients


ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    pdff = np.arange(81, dtype=float).reshape(9, 9) / 4
    ideal = summarize_ideal_pdff(
        pdff_percent=pdff,
        r2_per_second=np.full_like(pdff, 50.0),
        liver_mask=np.ones_like(pdff, dtype=bool),
        erosion_voxels=2,
    )
    calibration = SplineCalibration.from_json(ROOT / "config" / "calibration_model.json")
    raw_ff = np.linspace(2.5, 14.0, 1000)
    calibrated = calibration.predict(raw_ff)
    segment_means = {f"S{i}": float(4.0 + 0.25 * i) for i in range(1, 9)}
    segment_volumes = {f"S{i}": float(90 + 10 * i) for i in range(1, 9)}
    models = load_residual_coefficients(ROOT / "config" / "residual_coefficients.csv")
    result = derive_spatial_metrics(
        calibrated,
        segment_means,
        segment_volumes,
        whole_liver_volume_ml=sum(segment_volumes.values()),
        residual_models=models,
    )
    print(json.dumps({"two_d_mean_pdff": ideal.mean_pdff, "spatial_metrics": result},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
