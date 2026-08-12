"""Core calculations for whole-liver fat spatial phenotyping."""

from .calibration import SplineCalibration
from .erosion import erode_mask_voxels
from .ideal_pdff import (
    EROSION_SETTINGS_VOXELS,
    PRIMARY_EROSION_VOXELS,
    IdealPdffSummary,
    summarize_ideal_pdff,
)
from .phenotypes import (
    SEGMENTS,
    Thresholds,
    classify_three_d_het,
    classify_whole_liver_validity,
    derive_spatial_metrics,
    high_ff_fraction,
    raw_segmental_gradient,
    raw_within_liver_p90_p10_span,
    segment_deviations,
    segment_is_valid,
    three_d_mean_ff,
)

__all__ = [
    "SEGMENTS",
    "EROSION_SETTINGS_VOXELS",
    "IdealPdffSummary",
    "PRIMARY_EROSION_VOXELS",
    "SplineCalibration",
    "Thresholds",
    "classify_three_d_het",
    "classify_whole_liver_validity",
    "derive_spatial_metrics",
    "erode_mask_voxels",
    "high_ff_fraction",
    "raw_segmental_gradient",
    "raw_within_liver_p90_p10_span",
    "segment_deviations",
    "segment_is_valid",
    "summarize_ideal_pdff",
    "three_d_mean_ff",
]
