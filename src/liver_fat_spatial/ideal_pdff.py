"""UK Biobank 2D IDEAL PDFF mask erosion, voxel QC and summary."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .erosion import erode_mask_voxels


EROSION_SETTINGS_VOXELS = (0, 1, 2)
PRIMARY_EROSION_VOXELS = 2


@dataclass(frozen=True)
class IdealPdffSummary:
    erosion_voxels: int
    initial_voxel_count: int
    nonphysical_removed_count: int
    high_r2_removed_count: int
    mad_removed_count: int
    final_voxel_count: int
    final_effective_voxel_fraction: float
    removed_voxel_fraction: float
    mad_removed_fraction: float
    robust_center_before_mad: float | None
    mean_pdff: float | None
    mad_value: float | None
    qc_label: str


def _qc_label(removed_fraction: float, mean_pdff: float | None, count: int) -> str:
    if count <= 0 or mean_pdff is None or not np.isfinite(mean_pdff):
        return "Fail"
    if mean_pdff < 0 or mean_pdff > 100:
        return "Fail"
    if removed_fraction > 0.35:
        return "Fail"
    if removed_fraction <= 0.20:
        return "Pass"
    return "Borderline"


def summarize_ideal_pdff(
    pdff_percent: np.ndarray,
    r2_per_second: np.ndarray,
    liver_mask: np.ndarray,
    erosion_voxels: int = PRIMARY_EROSION_VOXELS,
    r2_threshold_per_second: float = 300.0,
) -> IdealPdffSummary:
    """Apply 2D mask erosion and voxel QC, then return arithmetic mean PDFF.

    The mask is eroded with four-connectivity. Non-finite or nonphysical PDFF
    voxels and voxels with non-finite or high R2* are removed. A robust centre
    and median absolute deviation identify remaining voxel outliers; the final
    reported liver PDFF is the arithmetic mean of retained voxels.
    """

    pdff = np.asarray(pdff_percent, dtype=float)
    r2 = np.asarray(r2_per_second, dtype=float)
    mask = np.asarray(liver_mask, dtype=bool)
    if pdff.ndim != 2 or r2.ndim != 2 or mask.ndim != 2:
        raise ValueError("pdff_percent, r2_per_second, and liver_mask must be 2D")
    if pdff.shape != r2.shape or pdff.shape != mask.shape:
        raise ValueError("pdff_percent, r2_per_second, and liver_mask must have identical shapes")
    if isinstance(erosion_voxels, bool) or int(erosion_voxels) != erosion_voxels or erosion_voxels < 0:
        raise ValueError("erosion_voxels must be a non-negative integer")
    if not np.isfinite(r2_threshold_per_second) or r2_threshold_per_second <= 0:
        raise ValueError("r2_threshold_per_second must be positive and finite")

    erosion_voxels = int(erosion_voxels)
    eroded = erode_mask_voxels(mask, iterations=erosion_voxels)
    initial_count = int(np.count_nonzero(eroded))
    if initial_count == 0:
        return IdealPdffSummary(
            erosion_voxels, 0, 0, 0, 0, 0, 0.0, 0.0, 0.0, None, None, None, "Fail"
        )

    valid = eroded.copy()
    nonphysical = valid & (~np.isfinite(pdff) | (pdff < 0) | (pdff > 100))
    nonphysical_count = int(np.count_nonzero(nonphysical))
    valid &= ~nonphysical

    high_r2 = valid & (~np.isfinite(r2) | (r2 > float(r2_threshold_per_second)))
    high_r2_count = int(np.count_nonzero(high_r2))
    valid &= ~high_r2

    remaining = pdff[valid]
    if remaining.size == 0:
        return IdealPdffSummary(
            erosion_voxels,
            initial_count,
            nonphysical_count,
            high_r2_count,
            0,
            0,
            0.0,
            1.0,
            0.0,
            None,
            None,
            None,
            "Fail",
        )

    robust_center = float(np.median(remaining))
    mad = float(np.median(np.abs(remaining - robust_center)))
    final_valid = valid.copy()
    mad_removed_count = 0
    if np.isfinite(mad) and mad > 0:
        mad_threshold = 3.0 * 1.4826 * mad
        outlier = valid & (np.abs(pdff - robust_center) > mad_threshold)
        mad_removed_count = int(np.count_nonzero(outlier))
        final_valid &= ~outlier

    final_values = pdff[final_valid]
    final_count = int(final_values.size)
    mean_pdff = float(np.mean(final_values)) if final_count else None
    final_fraction = final_count / initial_count
    removed_fraction = 1.0 - final_fraction
    mad_fraction = mad_removed_count / initial_count
    return IdealPdffSummary(
        erosion_voxels,
        initial_count,
        nonphysical_count,
        high_r2_count,
        mad_removed_count,
        final_count,
        float(final_fraction),
        float(removed_fraction),
        float(mad_fraction),
        robust_center,
        mean_pdff,
        mad,
        _qc_label(removed_fraction, mean_pdff, final_count),
    )
