"""Whole-liver and segment-resolved fat phenotype derivation."""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np


SEGMENTS = tuple(f"S{index}" for index in range(1, 9))


@dataclass(frozen=True)
class Thresholds:
    three_d_mean_ff_percent: float = 5.0
    high_ff_voxel_percent: float = 10.0
    ff_variability_p75_pp: float = 0.7075035078000633

    @classmethod
    def from_json(cls, path: str | Path) -> "Thresholds":
        values = json.loads(Path(path).read_text(encoding="utf-8"))
        return cls(**values)


def _finite_array(values: Iterable[float], name: str) -> np.ndarray:
    array = np.asarray(list(values), dtype=float)
    array = array[np.isfinite(array)]
    if array.size == 0:
        raise ValueError(f"{name} contains no finite values")
    return array


def three_d_mean_ff(valid_ff_percent: Iterable[float]) -> float:
    """Arithmetic mean of calibrated valid voxels in the eroded liver mask."""

    return float(np.mean(_finite_array(valid_ff_percent, "valid_ff_percent")))


def high_ff_fraction(valid_ff_percent: Iterable[float], threshold_percent: float = 10.0) -> float:
    """Percentage, from 0 to 100, of valid voxels at or above the FF threshold."""

    values = _finite_array(valid_ff_percent, "valid_ff_percent")
    return float(100.0 * np.mean(values >= threshold_percent))


def raw_within_liver_p90_p10_span(valid_ff_percent: Iterable[float]) -> float:
    """Whole-liver voxel-level P90-P10 span in FF percentage points."""

    values = _finite_array(valid_ff_percent, "valid_ff_percent")
    p10, p90 = np.percentile(values, [10, 90], method="linear")
    return float(p90 - p10)


def segment_deviations(
    segment_mean_ff: Mapping[str, float],
    whole_liver_mean_ff: float,
) -> dict[str, float]:
    """Segment arithmetic mean FF minus examination-level 3D mean FF."""

    missing = [segment for segment in SEGMENTS if segment not in segment_mean_ff]
    if missing:
        raise ValueError(f"Missing segment means: {', '.join(missing)}")
    return {
        segment: float(segment_mean_ff[segment]) - float(whole_liver_mean_ff)
        for segment in SEGMENTS
    }


def classify_whole_liver_validity(valid_voxels: int, total_voxels: int) -> str:
    """Classify the whole-liver valid-voxel fraction used for 3D eligibility."""

    if total_voxels <= 0 or valid_voxels < 0 or valid_voxels > total_voxels:
        raise ValueError("voxel counts must satisfy 0 <= valid_voxels <= total_voxels")
    fraction = valid_voxels / total_voxels
    if fraction < 0.80:
        return "Fail"
    if fraction < 0.90:
        return "Borderline"
    return "Pass"


def segment_is_valid(
    valid_voxels: int,
    total_voxels: int,
    minimum_valid_voxels: int = 100,
    minimum_valid_fraction: float = 0.80,
) -> bool:
    """Return the fixed segment-validity decision used for S1-S8."""

    if total_voxels <= 0 or valid_voxels < 0 or valid_voxels > total_voxels:
        return False
    return bool(
        valid_voxels >= minimum_valid_voxels
        and valid_voxels / total_voxels >= minimum_valid_fraction
    )


def _weighted_group_mean(
    segment_mean_ff: Mapping[str, float],
    segment_volume_ml: Mapping[str, float],
    segments: Sequence[str],
) -> float:
    means = np.asarray([segment_mean_ff[segment] for segment in segments], dtype=float)
    volumes = np.asarray([segment_volume_ml[segment] for segment in segments], dtype=float)
    if not np.all(np.isfinite(means)) or not np.all(np.isfinite(volumes)):
        raise ValueError("Segment means and volumes must be finite")
    if np.any(volumes <= 0) or float(np.sum(volumes)) <= 0:
        raise ValueError("Segment volumes must be positive")
    return float(np.average(means, weights=volumes))


def raw_segmental_gradient(
    segment_mean_ff: Mapping[str, float],
    segment_volume_ml: Mapping[str, float],
) -> float:
    """Volume-weighted S2-S3 mean minus volume-weighted S7-S8 mean."""

    s23 = _weighted_group_mean(segment_mean_ff, segment_volume_ml, ("S2", "S3"))
    s78 = _weighted_group_mean(segment_mean_ff, segment_volume_ml, ("S7", "S8"))
    return s23 - s78


def load_residual_coefficients(path: str | Path) -> dict[str, dict[str, float]]:
    """Load the fixed baseline residual-model coefficients from CSV."""

    models: dict[str, dict[str, float]] = {}
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            models.setdefault(row["target"], {})[row["term"]] = float(row["estimate"])
    return models


def apply_linear_residual(
    raw_value: float,
    covariates: Mapping[str, float],
    coefficients: Mapping[str, float],
) -> float:
    """Return observed minus predicted from the fixed complete-case OLS model."""

    prediction = float(coefficients.get("intercept", 0.0))
    required = [term for term in coefficients if term != "intercept"]
    missing = [term for term in required if term not in covariates]
    if missing:
        raise ValueError(f"Missing residual-model covariates: {', '.join(missing)}")
    for term in required:
        value = float(covariates[term])
        if not np.isfinite(value):
            raise ValueError(f"Covariate {term} is not finite")
        prediction += float(coefficients[term]) * value
    return float(raw_value) - prediction


def classify_three_d_het(
    mean_ff_percent: float,
    ff_variability_pp: float,
    thresholds: Thresholds | None = None,
) -> str:
    """Classify the four descriptive 3D/Het states."""

    thresholds = thresholds or Thresholds()
    three_d = "3D+" if float(mean_ff_percent) >= thresholds.three_d_mean_ff_percent else "3D-"
    het = "Het+" if float(ff_variability_pp) >= thresholds.ff_variability_p75_pp else "Het-"
    return f"{three_d}/{het}"


def derive_spatial_metrics(
    valid_ff_percent: Iterable[float],
    segment_mean_ff: Mapping[str, float],
    segment_volume_ml: Mapping[str, float],
    whole_liver_volume_ml: float,
    residual_models: Mapping[str, Mapping[str, float]],
    thresholds: Thresholds | None = None,
) -> dict[str, object]:
    """Derive core non-standardized metrics from calibrated valid FF values."""

    thresholds = thresholds or Thresholds()
    mean_ff = three_d_mean_ff(valid_ff_percent)
    high_fraction = high_ff_fraction(valid_ff_percent, thresholds.high_ff_voxel_percent)
    raw_span = raw_within_liver_p90_p10_span(valid_ff_percent)
    raw_gradient = raw_segmental_gradient(segment_mean_ff, segment_volume_ml)
    common = {
        "three_d_mean_ff": mean_ff,
        "whole_liver_volume_ml": float(whole_liver_volume_ml),
        **{
            f"{segment}_volume_ml": float(segment_volume_ml[segment])
            for segment in SEGMENTS
        },
    }
    variability = apply_linear_residual(
        raw_span,
        common,
        residual_models["ff_variability"],
    )
    gradient = apply_linear_residual(
        raw_gradient,
        common,
        residual_models["segmental_gradient"],
    )
    return {
        "three_d_mean_ff_percent": mean_ff,
        "high_ff_fraction_percent": high_fraction,
        "raw_p90_p10_span_pp": raw_span,
        "ff_variability_pp": variability,
        "raw_segmental_gradient_pp": raw_gradient,
        "segmental_gradient_pp": gradient,
        "three_d_het_subtype": classify_three_d_het(mean_ff, variability, thresholds),
        "segment_deviation_pp": segment_deviations(segment_mean_ff, mean_ff),
    }
