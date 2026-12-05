# SPDX-License-Identifier: GPL-3.0-only
"""Non-parametric statistics, PCA and ridge diagnostics for the descriptor set."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import bootstrap, kruskal, mannwhitneyu, pearsonr, rankdata, spearmanr
from scipy.stats import t as student_t
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error
from sklearn.model_selection import LeaveOneOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .levels import COMMON_BASIS_SET, STATIC_LEVELS

FAMILY_ORDER = ["Ar-substituted", "R-substituted", "π-bridge"]

STATIC_BETA_COLUMNS = [f"beta_static_au_{level.slug}" for level in STATIC_LEVELS]
STATIC_HRS_COLUMNS = [f"beta_HRS_au_{level.slug}" for level in STATIC_LEVELS]

# The four response measures the study compares. Each pair is (reported name, column).
RESPONSE_MEASURES: list[tuple[str, str]] = [
    ("static vector", "beta_static_au"),
    ("static HRS", "beta_HRS_au"),
    ("1064 nm vector", "beta_SHG_1064_au"),
    ("1064 nm HRS", "beta_HRS_1064_au"),
]

# The ground-state and bright-state descriptors screened against those measures.
DESCRIPTOR_PREDICTORS: list[tuple[str, str]] = [
    ("orbital gap", "Eg_eV"),
    ("permanent dipole", "mu_D"),
    ("isotropic polarizability", "alpha_iso_au"),
    ("polarizability anisotropy", "delta_alpha_au"),
    ("bright-state wavelength", "lambda_max_nm"),
    ("bright-state oscillator strength", "fmax"),
]


def spearman_matrix(df: pd.DataFrame, columns: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    rho = pd.DataFrame(index=columns, columns=columns, dtype=float)
    pval = rho.copy()
    for a in columns:
        for b in columns:
            r, p = spearmanr(df[a], df[b])
            rho.loc[a, b] = r
            pval.loc[a, b] = p
    return rho, pval


def holm_adjust(pvalues: list[float]) -> list[float]:
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    running = 0.0
    m = len(p)
    for rank, idx in enumerate(order):
        value = min(1.0, (m - rank) * p[idx])
        running = max(running, value)
        adjusted[idx] = running
    return adjusted.tolist()


def family_tests(df: pd.DataFrame, response: str = "log10_beta_static") -> tuple[dict, pd.DataFrame]:
    groups = [df.loc[df["Family"] == family, response].to_numpy() for family in FAMILY_ORDER]
    kruskal_statistic, kruskal_pvalue = kruskal(*groups)
    rows = []
    raw_pvalues = []
    for first, second in combinations(FAMILY_ORDER, 2):
        statistic, pvalue = mannwhitneyu(
            df.loc[df["Family"] == first, response],
            df.loc[df["Family"] == second, response],
            alternative="two-sided",
        )
        raw_pvalues.append(float(pvalue))
        rows.append(
            {
                "family_1": first,
                "family_2": second,
                "U": float(statistic),
                "p_raw": float(pvalue),
            }
        )
    for row, adjusted in zip(rows, holm_adjust(raw_pvalues)):
        row["p_holm"] = adjusted
    return {"H": float(kruskal_statistic), "p": float(kruskal_pvalue)}, pd.DataFrame(rows)


def partial_spearman(
    x: pd.Series,
    y: pd.Series,
    covariates: pd.DataFrame,
) -> tuple[float, float]:
    """Partial rank correlation from rank residuals, with an asymptotic p value.

    Numeric covariates are ranked; categorical ones are expanded to dummy columns.
    Tied-rank handling can move the third decimal place.
    """
    xr = rankdata(np.asarray(x, dtype=float))
    yr = rankdata(np.asarray(y, dtype=float))
    Zparts = []
    for col in covariates.columns:
        vals = covariates[col]
        if pd.api.types.is_numeric_dtype(vals):
            Zparts.append(rankdata(vals.to_numpy(dtype=float)))
        else:
            Zparts.extend(pd.get_dummies(vals, drop_first=True, dtype=float).to_numpy().T)
    Z = np.column_stack([np.ones(len(xr)), *Zparts])
    rx = xr - Z @ np.linalg.lstsq(Z, xr, rcond=None)[0]
    ry = yr - Z @ np.linalg.lstsq(Z, yr, rcond=None)[0]
    r = float(pearsonr(rx, ry).statistic)
    # Asymptotic t approximation on the residual correlation; each covariate column
    # regressed out (excluding the intercept) costs one degree of freedom.
    dof = len(xr) - 2 - (Z.shape[1] - 1)
    tval = r * np.sqrt(dof / max(1e-15, 1 - r * r))
    p = float(2 * student_t.sf(abs(tval), dof))
    return r, p


@dataclass
class PCAResult:
    scores: pd.DataFrame
    loadings: pd.DataFrame
    explained_variance_percent: list[float]


def pca_analysis(df: pd.DataFrame, columns: list[str]) -> PCAResult:
    X = StandardScaler().fit_transform(df[columns])
    model = PCA(n_components=2)
    scores = model.fit_transform(X)
    score_df = pd.DataFrame(scores, columns=["PC1", "PC2"], index=df.index)
    load_df = pd.DataFrame(model.components_.T, index=columns, columns=["PC1", "PC2"])
    return PCAResult(score_df, load_df, (100 * model.explained_variance_ratio_).tolist())


def ridge_loocv(
    df: pd.DataFrame,
    features: list[str],
    target: str = "log10_beta_static",
    alpha: float = 10.0,
) -> dict:
    """Standardized ridge regression scored by leave-one-out prediction.

    Scaling is fitted inside each fold. The penalty is recorded in the output dict.
    """
    X = df[features].to_numpy(dtype=float)
    y = df[target].to_numpy(dtype=float)
    loo = LeaveOneOut()
    pred = np.empty_like(y)
    for train, test in loo.split(X):
        model = make_pipeline(StandardScaler(), Ridge(alpha=alpha))
        model.fit(X[train], y[train])
        pred[test] = model.predict(X[test])
    mae = float(mean_absolute_error(y, pred))
    q2 = float(1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2))
    r2_pred = float(pearsonr(y, pred).statistic ** 2)
    return {"features": features, "alpha": alpha, "MAE_log10": mae, "Q2": q2, "predicted_R2": r2_pred, "predictions": pred}


def cross_method_static_beta(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Rank agreement between the archived static levels of theory.

    A functional or basis-set change shifts the absolute hyperpolarizability by
    a large factor, so the comparison that matters for a screening study is
    whether the molecules keep their order.
    """
    missing = [column for column in STATIC_BETA_COLUMNS if column not in df.columns]
    if missing:
        raise ValueError(f"The table is missing static-beta columns: {missing}")
    return spearman_matrix(df, STATIC_BETA_COLUMNS)


def _family_scopes(df: pd.DataFrame) -> list[tuple[str, pd.DataFrame]]:
    """The pooled library followed by the three families, in molecule-number order."""
    scopes = [("M1-M30", df)]
    for family in FAMILY_ORDER:
        subset = df.loc[df["Family"] == family]
        numbers = sorted(int(name[1:]) for name in subset["Molecule"])
        scopes.append((f"M{numbers[0]}-M{numbers[-1]}", subset))
    return scopes


def descriptor_response_spearman(df: pd.DataFrame) -> pd.DataFrame:
    """Rank association of every descriptor with every response, pooled and per family.

    The per-family scopes carry ten molecules each. The p values are unadjusted and
    the whole table is exploratory: it is a map of where an association might be
    worth following up, not a set of confirmatory tests. Ten points cannot separate a
    real monotone association from rank noise at any useful power, and no
    multiple-comparison correction is applied across the rows.
    """
    rows = []
    for scope, subset in _family_scopes(df):
        for predictor, predictor_column in DESCRIPTOR_PREDICTORS:
            for response, response_column in RESPONSE_MEASURES:
                result = spearmanr(subset[predictor_column], subset[response_column])
                rows.append(
                    {
                        "scope": scope,
                        "n": int(len(subset)),
                        "predictor": predictor,
                        "predictor_column": predictor_column,
                        "response": response,
                        "response_column": response_column,
                        "spearman_rho": float(result.statistic),
                        "p_unadjusted": float(result.pvalue),
                    }
                )
    return pd.DataFrame(rows)


def response_pair_spearman(df: pd.DataFrame) -> pd.DataFrame:
    """Rank agreement between the response measures and between the levels of theory.

    The first block answers whether the vector and the HRS amplitude order the library
    the same way, and whether the static order survives the change of frequency. The
    second block repeats the cross-functional comparison for both measures at the
    common 6-31G(d,p) basis, so a method-sensitivity statement made for the vector is
    not silently carried over to the HRS amplitude.
    """
    pairs = [
        ("static vector vs static HRS", "beta_static_au", "beta_HRS_au"),
        ("1064 nm vector vs 1064 nm HRS", "beta_SHG_1064_au", "beta_HRS_1064_au"),
        ("static vs 1064 nm vector", "beta_static_au", "beta_SHG_1064_au"),
        ("static vs 1064 nm HRS", "beta_HRS_au", "beta_HRS_1064_au"),
    ]
    common_basis = [level for level in STATIC_LEVELS if level.basis_set == COMMON_BASIS_SET]
    for measure, template in (("vector", "beta_static_au_{}"), ("HRS", "beta_HRS_au_{}")):
        for first, second in combinations(common_basis, 2):
            pairs.append(
                (
                    f"{first.functional} vs {second.functional}, "
                    f"{first.basis_set} static {measure}",
                    template.format(first.slug),
                    template.format(second.slug),
                )
            )
    rows = []
    for comparison, first_column, second_column in pairs:
        result = spearmanr(df[first_column], df[second_column])
        rows.append(
            {
                "comparison": comparison,
                "first_column": first_column,
                "second_column": second_column,
                "n": int(len(df)),
                "spearman_rho": float(result.statistic),
                "p_unadjusted": float(result.pvalue),
            }
        )
    return pd.DataFrame(rows)


def cross_method_static_hrs(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Rank agreement of the static HRS amplitude between the archived levels of theory."""
    missing = [column for column in STATIC_HRS_COLUMNS if column not in df.columns]
    if missing:
        raise ValueError(f"The table is missing static HRS columns: {missing}")
    return spearman_matrix(df, STATIC_HRS_COLUMNS)


def cross_method_hrs_ranks(df: pd.DataFrame) -> pd.DataFrame:
    """Descending static HRS rank of every molecule at every archived level of theory."""
    ranks = df[["Molecule", "Family"]].copy()
    for level in STATIC_LEVELS:
        ranks[f"HRS_rank_{level.slug}"] = (
            df[f"beta_HRS_au_{level.slug}"].rank(ascending=False, method="min").astype(int)
        )
    return ranks


# The one pseudo-random draw in the analysis. The seed is fixed so the intervals are
# reproduced byte for byte; it is recorded in the evidence pack and the decision log.
BOOTSTRAP_SEED = 1064
BOOTSTRAP_RESAMPLES = 10_000
BOOTSTRAP_CONFIDENCE = 0.95
BOOTSTRAP_PREDICTORS = ("orbital gap", "permanent dipole")


def _spearman_along_axis(first: np.ndarray, second: np.ndarray, axis: int = -1) -> np.ndarray:
    """Spearman's rho of paired samples along ``axis``, for vectorized resampling."""
    first_ranks = rankdata(first, axis=axis)
    second_ranks = rankdata(second, axis=axis)
    first_ranks = first_ranks - first_ranks.mean(axis=axis, keepdims=True)
    second_ranks = second_ranks - second_ranks.mean(axis=axis, keepdims=True)
    covariance = (first_ranks * second_ranks).sum(axis=axis)
    scale = np.sqrt((first_ranks**2).sum(axis=axis) * (second_ranks**2).sum(axis=axis))
    return covariance / scale


def spearman_bootstrap_intervals(
    response_pairs: pd.DataFrame, descriptor_response: pd.DataFrame, df: pd.DataFrame
) -> pd.DataFrame:
    """BCa bootstrap intervals for the response-pair and selected descriptor correlations.

    Molecules are resampled in pairs, so each resample keeps every molecule's two
    values together. All rows draw from one generator seeded with ``BOOTSTRAP_SEED``
    in table order, which makes the table reproducible. The intervals describe the
    sampling spread of rho within this library; like the p values, they are
    exploratory and are not adjusted for the number of rows.
    """
    generator = np.random.default_rng(BOOTSTRAP_SEED)
    scopes = dict(_family_scopes(df))
    requests = [
        ("M1-M30", row.comparison, row.first_column, row.second_column, row.spearman_rho)
        for row in response_pairs.itertuples()
    ]
    selected = descriptor_response.loc[descriptor_response["predictor"].isin(BOOTSTRAP_PREDICTORS)]
    missing = set(BOOTSTRAP_PREDICTORS).difference(selected["predictor"])
    if missing and not descriptor_response.empty:
        raise ValueError(f"No descriptor-response rows for the bootstrap predictors {sorted(missing)}")
    requests += [
        (
            row.scope,
            f"{row.predictor} vs {row.response}",
            row.predictor_column,
            row.response_column,
            row.spearman_rho,
        )
        for row in selected.itertuples()
    ]
    rows = []
    for scope, comparison, first_column, second_column, rho in requests:
        subset = scopes[scope]
        result = bootstrap(
            (subset[first_column].to_numpy(), subset[second_column].to_numpy()),
            _spearman_along_axis,
            paired=True,
            vectorized=True,
            n_resamples=BOOTSTRAP_RESAMPLES,
            confidence_level=BOOTSTRAP_CONFIDENCE,
            method="BCa",
            random_state=generator,
        )
        rows.append(
            {
                "scope": scope,
                "comparison": comparison,
                "first_column": first_column,
                "second_column": second_column,
                "n": int(len(subset)),
                "spearman_rho": float(rho),
                "ci_low": float(result.confidence_interval.low),
                "ci_high": float(result.confidence_interval.high),
                "confidence_level": BOOTSTRAP_CONFIDENCE,
                "method": "BCa",
                "resamples": BOOTSTRAP_RESAMPLES,
                "seed": BOOTSTRAP_SEED,
            }
        )
    return pd.DataFrame(rows)


def family_response_medians(df: pd.DataFrame) -> pd.DataFrame:
    """Median of each response measure within each structural family."""
    rows = []
    for scope, subset in _family_scopes(df)[1:]:
        row = {"scope": scope, "Family": subset["Family"].iloc[0], "n": int(len(subset))}
        for response, column in RESPONSE_MEASURES:
            row[response] = float(subset[column].median())
        rows.append(row)
    return pd.DataFrame(rows)


def complete_statistics(df: pd.DataFrame) -> dict:
    descriptors = ["Eg_eV", "mu_D", "alpha_iso_au", "delta_alpha_au", "lambda_max_nm", "fmax", "log10_beta_static"]
    rho, pvals = spearman_matrix(df, descriptors)
    cross_rho, cross_p = cross_method_static_beta(df)
    kruskal_summary, pairwise = family_tests(df)
    leaders = df.nlargest(3, "beta_static_au")["Molecule"].tolist()
    without_top = df.loc[~df["Molecule"].isin(leaders)]
    mu_all = spearmanr(df["mu_D"], df["log10_beta_static"])
    mu_trim = spearmanr(without_top["mu_D"], without_top["log10_beta_static"])
    plane = spearmanr(df["plane_RMSD_A"], df["log10_beta_static"])
    partial = partial_spearman(
        df["plane_RMSD_A"],
        df["log10_beta_static"],
        pd.DataFrame({"mu_D": df["mu_D"], "Family": df["Family"]}),
    )
    pca = pca_analysis(df, ["Eg_eV", "mu_D", "lambda_max_nm", "fmax"])
    static_dynamic = spearmanr(df["beta_static_au"], df["beta_SHG_1064_au"])
    medians = df.groupby("Family", observed=True)["beta_SHG_1064_au"].median().reindex(FAMILY_ORDER)
    ridge = ridge_loocv(df, ["Eg_eV", "mu_D", "alpha_iso_au", "lambda_max_nm", "fmax", "plane_RMSD_A"])
    hrs_rho, hrs_p = cross_method_static_hrs(df)
    vector_hrs = spearmanr(df["beta_static_au"], df["beta_HRS_au"])
    static_dynamic_hrs = spearmanr(df["beta_HRS_au"], df["beta_HRS_1064_au"])
    response_pairs = response_pair_spearman(df)
    descriptor_response = descriptor_response_spearman(df)
    return {
        "spearman_rho": rho,
        "spearman_p": pvals,
        "cross_method_rho": cross_rho,
        "cross_method_p": cross_p,
        "cross_method_hrs_rho": hrs_rho,
        "cross_method_hrs_p": hrs_p,
        "cross_method_hrs_ranks": cross_method_hrs_ranks(df),
        "descriptor_response": descriptor_response,
        "response_pairs": response_pairs,
        "bootstrap_intervals": spearman_bootstrap_intervals(response_pairs, descriptor_response, df),
        "family_response_medians": family_response_medians(df),
        "vector_hrs": {"rho": float(vector_hrs.statistic), "p": float(vector_hrs.pvalue)},
        "static_dynamic_hrs": {
            "rho": float(static_dynamic_hrs.statistic),
            "p": float(static_dynamic_hrs.pvalue),
        },
        "kruskal": kruskal_summary,
        "pairwise": pairwise,
        "mu_all": {"rho": float(mu_all.statistic), "p": float(mu_all.pvalue)},
        "mu_without_static_beta_leaders": {
            "excluded": leaders,
            "rho": float(mu_trim.statistic),
            "p": float(mu_trim.pvalue),
        },
        "plane_bivariate": {"rho": float(plane.statistic), "p": float(plane.pvalue)},
        "plane_partial": {"rho": partial[0], "p": partial[1]},
        "pca": pca,
        "static_dynamic": {"rho": float(static_dynamic.statistic), "p": float(static_dynamic.pvalue)},
        "dynamic_family_medians": medians,
        "ridge": ridge,
    }
