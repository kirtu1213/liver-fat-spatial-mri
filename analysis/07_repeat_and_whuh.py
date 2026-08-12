"""Repeat-MRI change models and UKB-WHUH aggregate segment agreement."""

from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr


def repeat_change_table(data: pd.DataFrame, metrics: list[str]) -> pd.DataFrame:
    required = {f"{metric}_baseline" for metric in metrics} | {
        f"{metric}_repeat" for metric in metrics
    }
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing columns: {', '.join(sorted(missing))}")
    result = data.copy()
    for metric in metrics:
        result[f"delta_{metric}"] = result[f"{metric}_repeat"] - result[f"{metric}_baseline"]
    return result


def fit_repeat_change_model(data: pd.DataFrame):
    """Fit the mutually adjusted Segmental-gradient change model with HC3 SE."""

    formula = (
        "delta_segmental_gradient ~ delta_three_d_mean_ff + delta_vat_ml + delta_sat_ml + "
        "baseline_segmental_gradient + baseline_three_d_mean_ff + baseline_vat_ml + "
        "baseline_sat_ml + scan_interval_years + age + C(sex) + bmi + C(assessment_centre)"
    )
    return smf.ols(formula, data=data).fit(cov_type="HC3")


def fit_repeat_change_spline(data: pd.DataFrame):
    """Evaluate nonlinearity in mean-FF change with a 3-d.f. natural spline."""

    formula = (
        "delta_segmental_gradient ~ cr(delta_three_d_mean_ff, df=3) + delta_vat_ml + "
        "delta_sat_ml + baseline_segmental_gradient + baseline_three_d_mean_ff + "
        "baseline_vat_ml + baseline_sat_ml + scan_interval_years + age + C(sex) + "
        "bmi + C(assessment_centre)"
    )
    return smf.ols(formula, data=data).fit(cov_type="HC3")


def fit_segment_change_mixed_model(data: pd.DataFrame):
    """Fit segment-specific change per 5-percentage-point mean-FF increase."""

    frame = data.copy()
    frame["delta_mean_ff_per_5pp"] = frame["delta_three_d_mean_ff"] / 5.0
    return smf.mixedlm(
        "delta_segment_deviation ~ delta_mean_ff_per_5pp * C(segment)",
        data=frame,
        groups=frame["record_key"],
    ).fit(reml=False)


def fit_ct1_change_model(data: pd.DataFrame, use_raw_gradient: bool = False):
    """Fit the prespecified HC3 cT1-change model."""

    exposure = "delta_raw_segmental_gradient" if use_raw_gradient else "delta_segmental_gradient"
    formula = (
        f"delta_ct1 ~ {exposure} + delta_three_d_mean_ff + baseline_ct1 + scan_interval_years"
    )
    return smf.ols(formula, data=data).fit(cov_type="HC3")


def segment_pattern_agreement(ukb: pd.DataFrame, whuh: pd.DataFrame) -> dict[str, float]:
    keys = ["ff_stratum", "segment"]
    value = "median_segment_deviation_pp"
    for frame, label in ((ukb, "UKB"), (whuh, "WHUH")):
        missing = set([*keys, value]).difference(frame.columns)
        if missing:
            raise ValueError(f"{label} table missing: {', '.join(sorted(missing))}")
    merged = ukb[keys + [value]].merge(
        whuh[keys + [value]], on=keys, suffixes=("_ukb", "_whuh"), validate="one_to_one"
    )
    r, p = spearmanr(merged[f"{value}_ukb"], merged[f"{value}_whuh"])
    difference = merged[f"{value}_whuh"] - merged[f"{value}_ukb"]
    return {
        "n_stratum_segment_cells": int(len(merged)),
        "spearman_r": float(r),
        "spearman_p": float(p),
        "mean_difference_pp": float(np.mean(difference)),
        "mae_pp": float(np.mean(np.abs(difference))),
    }
