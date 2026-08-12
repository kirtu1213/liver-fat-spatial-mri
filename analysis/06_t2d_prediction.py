"""Fivefold out-of-fold logistic prediction and paired bootstrap AUC."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler


@dataclass(frozen=True)
class OofResult:
    prediction: np.ndarray
    auc: float


def fatty_liver_index(
    bmi: np.ndarray,
    waist_cm: np.ndarray,
    triglycerides_mmol_l: np.ndarray,
    ggt_u_l: np.ndarray,
) -> np.ndarray:
    """Calculate the original Fatty Liver Index on its 0-100 scale."""

    triglycerides_mg_dl = np.asarray(triglycerides_mmol_l, dtype=float) * 88.57
    linear = (
        0.953 * np.log(triglycerides_mg_dl)
        + 0.139 * np.asarray(bmi, dtype=float)
        + 0.718 * np.log(np.asarray(ggt_u_l, dtype=float))
        + 0.053 * np.asarray(waist_cm, dtype=float)
        - 15.745
    )
    return 100.0 * np.exp(linear) / (1.0 + np.exp(linear))


def five_year_binary_outcome(
    event: np.ndarray,
    followup_years: np.ndarray,
    horizon_years: float = 5.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Return inclusion and outcome arrays for the fixed-horizon risk set."""

    event = np.asarray(event, dtype=bool)
    followup = np.asarray(followup_years, dtype=float)
    include = (event & (followup <= horizon_years)) | (~event & (followup >= horizon_years))
    outcome = event & (followup <= horizon_years)
    return include, outcome.astype(int)


def oof_logistic_auc(
    data: pd.DataFrame,
    outcome: str,
    numeric_features: list[str],
    categorical_features: list[str],
    seed: int = 20260622,
) -> OofResult:
    columns = [outcome, *numeric_features, *categorical_features]
    frame = data.loc[data[outcome].notna(), columns].copy()
    y = frame.pop(outcome).astype(int).to_numpy()
    preprocessor = ColumnTransformer([
        ("numeric", Pipeline([
            ("impute", SimpleImputer(strategy="median")),
            ("scale", StandardScaler()),
        ]), numeric_features),
        ("categorical", Pipeline([
            ("impute", SimpleImputer(strategy="constant", fill_value="Missing")),
            ("encode", OneHotEncoder(handle_unknown="ignore")),
        ]), categorical_features),
    ])
    model = Pipeline([
        ("preprocess", preprocessor),
        ("model", LogisticRegression(
            penalty="l2", C=1.0, solver="liblinear",
            max_iter=1000, random_state=seed,
        )),
    ])
    prediction = np.full(y.shape, np.nan, dtype=float)
    folds = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
    for train, test in folds.split(frame, y):
        model.fit(frame.iloc[train], y[train])
        prediction[test] = model.predict_proba(frame.iloc[test])[:, 1]
    return OofResult(prediction=prediction, auc=float(roc_auc_score(y, prediction)))


def prediction_diagnostics(outcome: np.ndarray, prediction: np.ndarray) -> dict[str, object]:
    """Return AUC, Brier score, ROC coordinates and decile calibration."""

    y = np.asarray(outcome, dtype=int)
    p = np.asarray(prediction, dtype=float)
    finite = np.isfinite(p)
    y, p = y[finite], p[finite]
    fpr, tpr, thresholds = roc_curve(y, p)
    decile = pd.qcut(p, q=10, labels=False, duplicates="drop")
    calibration = (
        pd.DataFrame({"outcome": y, "prediction": p, "decile": decile})
        .groupby("decile", observed=True)
        .agg(n=("outcome", "size"), observed_risk=("outcome", "mean"),
             predicted_risk=("prediction", "mean"))
        .reset_index()
    )
    return {
        "auc": float(roc_auc_score(y, p)),
        "brier": float(brier_score_loss(y, p)),
        "roc": pd.DataFrame({"fpr": fpr, "tpr": tpr, "threshold": thresholds}),
        "calibration": calibration,
    }


def paired_bootstrap_delta_auc(
    outcome: np.ndarray,
    comparator: np.ndarray,
    candidate: np.ndarray,
    n_bootstrap: int = 500,
    seed: int = 20260622,
) -> np.ndarray:
    y = np.asarray(outcome, dtype=int)
    rng = np.random.default_rng(seed)
    deltas = []
    for _ in range(n_bootstrap):
        index = rng.integers(0, y.size, y.size)
        if np.unique(y[index]).size < 2:
            continue
        deltas.append(
            roc_auc_score(y[index], candidate[index])
            - roc_auc_score(y[index], comparator[index])
        )
    return np.asarray(deltas, dtype=float)
