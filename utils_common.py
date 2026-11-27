"""Shared utilities for antigravity CARS1-AML downstream analysis.
Strictly read-only on upstream project directories; writes ONLY inside
G:/AML-CARS1/results/antigravity_analysis/.
Configured for low-footprint, polite execution alongside concurrent workloads.
"""
import os

# Enforce single-threaded BLAS/OMP before importing numpy/scipy
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_var] = "1"

import gc
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
import psutil
from scipy import stats
import statsmodels.api as sm

SEED = 20261126
ROOT = Path(r"G:\AML-CARS1")
OUT_ROOT = ROOT / "results" / "antigravity_analysis"
TABLES = OUT_ROOT / "tables"
FIGURES = OUT_ROOT / "figures"
REPORTS = OUT_ROOT / "reports"
SCRIPTS = OUT_ROOT / "scripts"

for _d in (TABLES, FIGURES, REPORTS, SCRIPTS):
    _d.mkdir(parents=True, exist_ok=True)

# Upstream read-only paths
ZEROSTART = ROOT / "CARS1_AML_ZeroStart"
MECH2026 = ROOT / "runs" / "CARS1_mechanism_20261126_v1"
INNOV2026 = ROOT / "runs" / "CARS1_innovation_20261105_v1"
ALIAS_FILE = ROOT / "runs" / "AML_project_research_review_20261109_v1" / "source_review" / "verified_patient_aliases.tsv"


def set_polite_priority():
    """Lower Windows process priority so concurrent tasks retain CPU precedence."""
    try:
        p = psutil.Process(os.getpid())
        p.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    except Exception:
        pass


def mem_mb():
    return psutil.Process(os.getpid()).memory_info().rss / (1024 ** 2)


def log_step(msg):
    vm = psutil.virtual_memory()
    print(f"[{time.strftime('%H:%M:%S')}] [RSS={mem_mb():.0f}MB | SysAvail={vm.available/1024**3:.1f}GB] {msg}", flush=True)


def zscore(s, ref=None):
    s = pd.to_numeric(s, errors="coerce")
    r = s if ref is None else pd.to_numeric(ref, errors="coerce")
    mu = r.mean()
    sd = r.std(ddof=1)
    if not np.isfinite(sd) or sd <= 1e-10:
        return pd.Series(np.nan, index=s.index)
    return (s - mu) / sd


def bh_fdr(pvals, m=None):
    """Benjamini-Hochberg FDR with optional fixed family size m."""
    p = np.asarray(pvals, dtype=float)
    q = np.full(len(p), np.nan)
    ok = np.flatnonzero(np.isfinite(p))
    if len(ok) == 0:
        return q
    denom = len(ok) if m is None else int(m)
    order = ok[np.argsort(p[ok])]
    ranked = p[order] * denom / np.arange(1, len(order) + 1)
    q[order] = np.minimum(1.0, np.minimum.accumulate(ranked[::-1])[::-1])
    return q


def load_verified_aliases():
    """Return mapping alias_id -> canonical_id for verified TARGET-20/21 aliases,
    plus set of unverified suffix-only candidates."""
    df = pd.read_csv(ALIAS_FILE, sep="\t", dtype=str)
    ver = df[df["verification_status"] == "verified"]
    unver = df[df["verification_status"] != "verified"]
    ver_map = dict(zip(ver["alias_id"], ver["canonical_id"]))
    unver_map = dict(zip(unver["alias_id"], unver["canonical_id"]))
    return ver_map, unver_map, df


def canonicalize_target_patient(series, ver_map):
    return series.astype(str).map(lambda x: ver_map.get(x, x))


def ols_hc3(y, X, target_col):
    """Fit OLS with HC3 robust SE and t-distribution CIs; enforce full rank & N >= max(30, 5*p)."""
    df_all = X.copy()
    df_all["_y_"] = pd.to_numeric(y, errors="coerce")
    df_all = df_all.replace([np.inf, -np.inf], np.nan).dropna()
    n = len(df_all)
    if target_col not in df_all.columns:
        return {"N": n, "status": "missing_target"}
    yy = df_all.pop("_y_").astype(float)
    XX = df_all.astype(float)
    # Drop constant columns except Intercept
    keep = [c for c in XX.columns if c == "Intercept" or XX[c].nunique() > 1]
    XX = XX[keep]
    p = XX.shape[1]
    if target_col not in XX.columns or n < max(30, 5 * p) or yy.std(ddof=1) < 1e-10:
        return {"N": n, "p": p, "status": "insufficient_support"}
    if np.linalg.matrix_rank(XX.values) < p:
        return {"N": n, "p": p, "status": "rank_deficient"}
    cond = float(np.linalg.cond(XX.values))
    if cond > 1e8:
        return {"N": n, "p": p, "status": "ill_conditioned", "cond": cond}
    fit = sm.OLS(yy, XX).fit(cov_type="HC3", use_t=True)
    ci = fit.conf_int().loc[target_col]
    return {
        "N": n,
        "p": p,
        "status": "completed",
        "beta": float(fit.params[target_col]),
        "se": float(fit.bse[target_col]),
        "ci_low": float(ci.iloc[0]),
        "ci_high": float(ci.iloc[1]),
        "t": float(fit.tvalues[target_col]),
        "P": float(fit.pvalues[target_col]),
        "R2": float(fit.rsquared),
        "cond": cond,
        "fit": fit,
        "index": XX.index,
    }


def partial_spearman(x, y, cov_df=None):
    """Spearman correlation between x and y, optionally after OLS residualizing
    ranks/values on numeric/dummy covariates."""
    d = pd.DataFrame({"x": pd.to_numeric(x, errors="coerce"),
                      "y": pd.to_numeric(y, errors="coerce")})
    if cov_df is not None and cov_df.shape[1] > 0:
        d = pd.concat([d, cov_df], axis=1)
    d = d.replace([np.inf, -np.inf], np.nan).dropna()
    n = len(d)
    if n < 6 or d["x"].nunique() < 3 or d["y"].nunique() < 3:
        return np.nan, np.nan, n
    if cov_df is None or cov_df.shape[1] == 0:
        r, pv = stats.spearmanr(d["x"], d["y"])
        return float(r), float(pv), n
    C = d.drop(columns=["x", "y"]).astype(float)
    keep = [c for c in C.columns if C[c].nunique() > 1]
    if not keep:
        r, pv = stats.spearmanr(d["x"], d["y"])
        return float(r), float(pv), n
    C = sm.add_constant(C[keep], has_constant="add")
    if n <= C.shape[1] + 2 or np.linalg.matrix_rank(C.values) < C.shape[1]:
        return np.nan, np.nan, n
    rx = stats.rankdata(d["x"])
    ry = stats.rankdata(d["y"])
    ex = sm.OLS(rx, C).fit().resid
    ey = sm.OLS(ry, C).fit().resid
    r, _ = stats.pearsonr(ex, ey)
    df_dof = n - C.shape[1] - 1
    if df_dof <= 0 or abs(r) >= 1.0:
        pv = 0.0 if abs(r) >= 1.0 else np.nan
    else:
        tval = r * np.sqrt(df_dof / max(1e-15, 1.0 - r * r))
        pv = float(2.0 * stats.t.sf(abs(tval), df_dof))
    return float(r), pv, n


def save_tsv(df, path):
    df.to_csv(path, sep="\t", index=False)
    return path


# Canonical biological gene panels (non-overlapping with CARS1)
CYTO_AARS_20 = [
    "AARS1", "CARS1", "DARS1", "EPRS1", "FARSA", "FARSB", "GARS1", "HARS1",
    "IARS1", "KARS1", "LARS1", "MARS1", "NARS1", "QARS1", "RARS1", "SARS1",
    "TARS1", "VARS1", "WARS1", "YARS1",
]
ALL_AARS_21 = CYTO_AARS_20 + ["CARS2"]

# Alias map for older gene symbols (e.g. BEAT/GPL570 use CARS/SARS/GARS etc.)
AARS_OLD_TO_NEW = {
    "AARS": "AARS1", "CARS": "CARS1", "DARS": "DARS1", "EPRS": "EPRS1",
    "GARS": "GARS1", "HARS": "HARS1", "IARS": "IARS1", "KARS": "KARS1",
    "LARS": "LARS1", "MARS": "MARS1", "NARS": "NARS1", "QARS": "QARS1",
    "RARS": "RARS1", "SARS": "SARS1", "TARS": "TARS1", "VARS": "VARS1",
    "WARS": "WARS1", "YARS": "YARS1",
}


def harmonize_gene_index(df):
    """Rename historical AARS/FSP1 aliases in index if canonical symbol is absent."""
    idx = list(df.index)
    idx_set = set(idx)
    extra = {"FSP1": "AIFM2", **AARS_OLD_TO_NEW}
    new_idx = [extra[g] if (g in extra and extra[g] not in idx_set) else g for g in idx]
    df = df.copy()
    df.index = new_idx
    if not df.index.is_unique:
        df = df[~df.index.duplicated(keep="first")]
    return df


# Expanded mechanistic panels for WP1 & WP2 (strictly excluding CARS1)
PANELS = {
    "POR_LIPID_PEROX": ["POR", "ACSL4", "LPCAT3"],
    "NOX2_ROS": ["CYBB", "CYBA", "NCF1", "NCF2", "NCF4"],
    "SERINE_1C_BRANCH": ["PHGDH", "PSAT1", "MTHFD2", "SHMT2"],
    "SERINE_DE_NOVO_3": ["PHGDH", "PSAT1", "PSPH"],
    "GSH_SYNTHESIS_3": ["GCLC", "GCLM", "GSS"],
    "TRANSSULFURATION": ["CBS", "CTH"],
    "PERSULFIDE_SULFUR": ["MPST", "SQOR", "ETHE1", "TST", "SUOX"],
    "SELENOPROTEIN_SYNTH": ["SEPHS2", "PSTK", "SEPSECS", "EEFSEC", "SECISBP2", "TXNRD1", "GPX4"],
    "NON_GPX4_DEFENSE": ["AIFM2", "GCH1", "QDPR"],
    "ISR_OUTPUT_5": ["DDIT3", "ASNS", "TRIB3", "PPP1R15A", "CHAC1"],
    "AMPK_AUTOPHAGY_CORE": ["CAMKK2", "PRKAA1", "PRKAG2", "ULK1", "BECN1", "ATG5", "ATG7", "MAP1LC3B", "SQSTM1"],
    "RIBOSOME_6": ["RPL7", "RPL11", "RPL13A", "RPLP0", "RPS3", "RPS6"],
    "PROLIFERATION_9": ["MKI67", "PCNA", "TOP2A", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7"],
}
