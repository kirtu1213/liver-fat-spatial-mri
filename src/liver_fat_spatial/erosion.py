"""Voxel-based mask erosion used throughout the study."""

from __future__ import annotations

import numpy as np
from scipy import ndimage


def erode_mask_voxels(mask: np.ndarray, iterations: int = 2) -> np.ndarray:
    """Erode a 2D or 3D binary mask by an integer number of voxels.

    Connectivity is one in SciPy terminology: four neighbours in 2D and six
    neighbours in 3D. The primary setting was two iterations for UK Biobank
    2D IDEAL, UK Biobank whole-body MRI and WHUH MRI masks.
    """

    array = np.asarray(mask, dtype=bool)
    if array.ndim not in (2, 3):
        raise ValueError("mask must be a 2D or 3D array")
    if isinstance(iterations, bool) or int(iterations) != iterations or iterations < 0:
        raise ValueError("iterations must be a non-negative integer")
    iterations = int(iterations)
    if iterations == 0:
        return array.copy()
    structure = ndimage.generate_binary_structure(rank=array.ndim, connectivity=1)
    return ndimage.binary_erosion(
        array,
        structure=structure,
        iterations=iterations,
        border_value=0,
    ).astype(bool, copy=False)
