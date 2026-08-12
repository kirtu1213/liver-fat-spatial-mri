"""Summarize S1-S8 liver-fat deviations from an analysis-ready long table.

Required columns: record_key, mean_ff_percent, segment, segment_mean_ff_percent.
Optional stratification columns can be supplied on the command line.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


SEGMENTS = [f"S{i}" for i in range(1, 9)]


def summarize_atlas(data: pd.DataFrame, strata: list[str] | None = None) -> pd.DataFrame:
    required = {"record_key", "mean_ff_percent", "segment", "segment_mean_ff_percent"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing columns: {', '.join(sorted(missing))}")
    frame = data.loc[data["segment"].isin(SEGMENTS)].copy()
    frame["segment_deviation_pp"] = (
        frame["segment_mean_ff_percent"] - frame["mean_ff_percent"]
    )
    groups = [*(strata or []), "segment"]
    result = (
        frame.groupby(groups, observed=True)["segment_deviation_pp"]
        .agg(
            n="count",
            median_segment_deviation_pp="median",
            p25_segment_deviation_pp=lambda values: values.quantile(0.25),
            p75_segment_deviation_pp=lambda values: values.quantile(0.75),
        )
        .reset_index()
    )
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_csv", type=Path)
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--strata", nargs="*", default=[])
    args = parser.parse_args()
    data = pd.read_csv(args.input_csv)
    output = summarize_atlas(data, args.strata)
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(args.output_csv, index=False)


if __name__ == "__main__":
    main()
