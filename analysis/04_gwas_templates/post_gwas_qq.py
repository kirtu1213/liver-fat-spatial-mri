"""Compute QQ coordinates and genomic-control lambda from GWAS P values."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2


def qq_summary(p_values: np.ndarray) -> tuple[pd.DataFrame, float]:
    p = np.asarray(p_values, dtype=float)
    p = np.sort(p[np.isfinite(p) & (p > 0) & (p <= 1)])
    if p.size == 0:
        raise ValueError("No valid P values")
    expected = (np.arange(1, p.size + 1) - 0.5) / p.size
    observed_chi2 = chi2.isf(p, df=1)
    lambda_gc = float(np.median(observed_chi2) / chi2.ppf(0.5, df=1))
    table = pd.DataFrame({
        "expected_minus_log10_p": -np.log10(expected),
        "observed_minus_log10_p": -np.log10(p),
    })
    return table, lambda_gc


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_csv", type=Path)
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--p-column", default="P")
    args = parser.parse_args()
    data = pd.read_csv(args.input_csv)
    qq, lambda_gc = qq_summary(data[args.p_column].to_numpy())
    qq["lambda_gc"] = lambda_gc
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    qq.to_csv(args.output_csv, index=False)


if __name__ == "__main__":
    main()
