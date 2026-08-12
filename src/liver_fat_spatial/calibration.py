"""Application of the frozen voxelwise cubic-spline FF calibration."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import BSpline


@dataclass(frozen=True)
class SplineCalibration:
    knots: tuple[float, ...]
    coefficients: tuple[float, ...]
    intercept: float
    degree: int = 3
    include_bias: bool = False
    grid_min: float = 0.0
    grid_max: float = 100.0
    grid_step: float = 0.001

    @classmethod
    def from_json(cls, path: str | Path) -> "SplineCalibration":
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        spline = data["spline"]
        voxel = spline["voxel_application"]
        return cls(
            knots=tuple(float(value) for value in spline["knots"]),
            coefficients=tuple(float(value) for value in spline["coef"]),
            intercept=float(spline["intercept"]),
            degree=int(spline["degree"]),
            include_bias=bool(spline["include_bias"]),
            grid_min=float(voxel["grid_min"]),
            grid_max=float(voxel["grid_max"]),
            grid_step=float(voxel["grid_step"]),
        )

    def _grid(self) -> tuple[np.ndarray, np.ndarray]:
        x = np.arange(
            self.grid_min,
            self.grid_max + self.grid_step,
            self.grid_step,
            dtype=float,
        )
        design = BSpline.design_matrix(
            x,
            np.asarray(self.knots, dtype=float),
            self.degree,
            extrapolate=True,
        ).toarray()
        if not self.include_bias and design.shape[1] > 0:
            design = design[:, :-1]
        coefficients = np.asarray(self.coefficients, dtype=float)
        if design.shape[1] != coefficients.size:
            raise ValueError("Spline basis and coefficient dimensions do not match")
        y = self.intercept + design @ coefficients
        return x, y

    def predict(self, raw_ff_percent: np.ndarray | float) -> np.ndarray | float:
        """Apply the fixed dense-grid interpolation to raw two-point Dixon FF."""

        values = np.asarray(raw_ff_percent, dtype=float)
        output = np.full(values.shape, np.nan, dtype=float)
        finite = np.isfinite(values)
        grid_x, grid_y = self._grid()
        output[finite] = np.interp(values[finite], grid_x, grid_y)
        if values.ndim == 0:
            return float(output)
        return output
