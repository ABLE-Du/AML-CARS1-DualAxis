"""WP2: Non-canonical CARS1 mechanisms (persulfide/sulfur, selenoprotein vs
non-GPX4 ferroptosis shift, PSAT1-MTHFD2-GOT1 vs PSPH bifurcation,
CaMKK2-AMPK-autophagy vs ribosome paradox), full 21-AARS lineage-adjusted
specificity benchmark, and perturbation triangulation (K562 CARS1-KD +
NOMO-1 shATF4).
"""
from utils_common import *
from wp1_intrinsic_vs_lineage import score_module, build_base_covariates

CACHE_DIR = TABLES / "cache"

NONCANONICAL_AXES = {
    "Persulfide_Sulfur": ["CARS2", "MPST", "SQOR", "ETHE1", "TST", "SUOX", "CBS", "CTH", "SLC7A11", "SLC3A2"],
    "Selenoprotein_Sec": ["SEPHS2", "PSTK", "SEPSECS", "EEFSEC", "SECISBP2", "GPX4", "GPX1", "TXNRD1", "TXNRD2", "SELENOS", "SELENOK", "SELENOT", "SELENOW"],
    "Ferroptosis_Balance": ["POR", "CYB5R1", "ACSL4", "LPCAT3", "AIFM2", "GCH1", "QDPR", "DHODH", "NFE2L2", "HMOX1", "NQO1", "SRXN1", "TFRC", "NCOA4", "FTH1", "FTL", "SLC11A2"],
    "Serine_1C_Glutamate": ["PHGDH", "PSAT1", "PSPH", "SHMT1", "SHMT2", "MTHFD1", "MTHFD2", "GOT1", "GOT2", "GLS", "GLS2", "GLUD1", "ASNS", "SLC1A5"],
    "AMPK_Autophagy_vs_Translation": ["CAMKK2", "STK11", "PRKAA1", "PRKAG2", "ULK1", "BECN1", "ATG5", "ATG7", "MAP1LC3B", "SQSTM1", "TFEB", "ATP6V1E1", "DEPTOR", "MTOR", "MYC", "RPL7", "RPS6", "RPS3", "RPLP0", "MRPL12", "MRPS12"],
    "Apoptosis_AML_Targets": ["BCL2", "MCL1", "BCL2L1", "BCL2A1", "BAX", "BAK1", "BCL2L11", "PMAIP1", "FLT3", "CSF1R", "AXL", "SYK", "MECOM", "HOXA9", "MEIS1"],
}

RATIO_CONTRASTS = [
    ("AIFM2_minus_GPX4", "AIFM2", "GPX4"),
    ("POR_minus_GPX4", "POR", "GPX4"),
    ("AIFM2_minus_DHODH", "AIFM2", "DHODH"),
    ("PSAT1_minus_PSPH", "PSAT1", "PSPH"),
    ("PSAT1_minus_PHGDH", "PSAT1", "PHGDH"),
    ("MTHFD2_minus_PSPH", "MTHFD2", "PSPH"),
    ("MCL1_minus_BCL2", "MCL1", "BCL2"),
    ("BCL2A1_minus_BCL2", "BCL2A1", "BCL2"),
]

SPEC_ENDPOINTS = ["PSAT1", "POR", "MTHFD2", "AIFM2_minus_GPX4", "RIBOSOME_6", "CAMKK2", "AMPK_AUTOPHAGY_CORE"]


def load_cohort_bundle(name):
    """Load curated expression, metadata, and 6-lineage scores for BEAT / TARGET_1116 / GSE17855."""
    lin_cols = ["HSC-like", "Progenitor-like", "GMP-like", "Promono-like", "Monocyte-like", "cDC-like"]
    if name == "BEAT":
        expr = pd.read_csv(CACHE_DIR / "BEAT_Mech2026_curated_expr.tsv.gz", sep="\t", index_col=0)
        meta = pd.read_csv(MECH2026 / "processed" / "BEAT" / "samples.tsv", sep="\t", dtype={"patient": str}).set_index("expression_column")
        expr = expr.loc[:, meta.index].astype(float)
        lin = pd.DataFrame({c: zscore(meta[c]) for c in lin_cols}, index=meta.index)
    elif name == "TARGET_1116":
        expr = pd.read_csv(CACHE_DIR / "TARGET_ZeroStart_curated_expr.tsv.gz", sep="\t", index_col=0)
        meta = pd.read_csv(ZEROSTART / "03_processed" / "TARGET" / "samples.tsv", sep="\t", dtype={"patient": str}).set_index("expression_column")
        expr = expr.loc[:, meta.index].astype(float)
        lin = pd.read_csv(CACHE_DIR / "TARGET_1116_vangalen_6lineage.tsv", sep="\t").set_index("expression_column").loc[meta.index, lin_cols]
    elif name == "GSE17855":
        expr = pd.read_csv(CACHE_DIR / "GSE17855_full_curated_expr.tsv.gz", sep="\t", index_col=0)
        # Overlay upstream exact 71-gene values (including upstream CARS1 probe aggregation) for exact consistency
        up71 = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE17855_required_gene_expression.tsv.gz",
                           sep="\t", index_col=0)
        meta = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE17855_sample_manifest.tsv", sep="\t", dtype=str)
        meta = meta[meta["association_included"] == "True"].copy()
        scol = "gsm" if "gsm" in meta.columns else "GSM"
        meta = meta.set_index(scol)
        cols = [c for c in meta.index if c in expr.columns and c in up71.columns]
        meta = meta.loc[cols]
        expr = expr.loc[:, cols].astype(float)
        for g in up71.index:
            if g in expr.index:
                expr.loc[g, cols] = up71.loc[g, cols].astype(float)
            else:
                expr.loc[g] = up71.loc[g, cols].astype(float)
        lin = pd.read_csv(CACHE_DIR / "GSE17855_vangalen_6lineage.tsv", sep="\t").set_index("index" if "index" in pd.read_csv(CACHE_DIR / "GSE17855_vangalen_6lineage.tsv", sep="\t", nrows=1).columns else pd.read_csv(CACHE_DIR / "GSE17855_vangalen_6lineage.tsv", sep="\t", nrows=1).columns[0]).loc[cols, lin_cols]
    else:
        raise ValueError(name)
    return expr, meta, lin


def analyze_cohort_wp2(cohort_name):
    log_step(f"WP2 [{cohort_name}]: Non-canonical axes + 21-AARS lineage-adjusted specificity")
    expr, meta, lin = load_cohort_bundle(cohort_name)
    X_base = build_base_covariates(meta, cohort_name)
    X_lin = pd.concat([X_base, lin], axis=1)
    prolif_s, _ = score_module(expr, PANELS["PROLIFERATION_9"])
    ribo_s, _ = score_module(expr, PANELS["RIBOSOME_6"])
    ampk_s, _ = score_module(expr, PANELS["AMPK_AUTOPHAGY_CORE"])
    persulf_s, _ = score_module(expr, PANELS["PERSULFIDE_SULFUR"])
    seleno_s, _ = score_module(expr, PANELS["SELENOPROTEIN_SYNTH"])

    X_lin_pro = X_lin.copy()
    X_lin_pro["PROLIFERATION_9"] = prolif_s
    cars_z = zscore(expr.loc["CARS1"])

    # 1. Non-canonical genes, modules & ratio contrasts (Base vs +6-Lineage)
    nc_rows = []
    seen = set()
    for axis, glist in NONCANONICAL_AXES.items():
        for g in glist:
            if g in seen or g not in expr.index:
                continue
            seen.add(g)
            y = zscore(expr.loc[g])
            for mlabel, Xb in [("base", X_base), ("plus_6lineage", X_lin), ("plus_6lin_prolif", X_lin_pro)]:
                X = Xb.copy(); X["CARS1"] = cars_z
                res = ols_hc3(y, X, "CARS1")
                nc_rows.append({
                    "cohort": cohort_name, "axis": axis, "feature": g, "feature_type": "gene",
                    "model": mlabel, "N": res.get("N", 0), "status": res["status"],
                    "beta": res.get("beta", np.nan), "ci_low": res.get("ci_low", np.nan),
                    "ci_high": res.get("ci_high", np.nan), "P": res.get("P", np.nan),
                })

    # Modules & explicit contrasts
    extra_feats = [
        ("Persulfide_Sulfur", "PERSULFIDE_SULFUR_MODULE", "module", persulf_s),
        ("Selenoprotein_Sec", "SELENOPROTEIN_SYNTH_MODULE", "module", seleno_s),
        ("AMPK_Autophagy_vs_Translation", "AMPK_AUTOPHAGY_CORE", "module", ampk_s),
        ("AMPK_Autophagy_vs_Translation", "RIBOSOME_6", "module", ribo_s),
    ]
    for rname, ga, gb in RATIO_CONTRASTS:
        if ga in expr.index and gb in expr.index:
            diff_z = zscore(zscore(expr.loc[ga]) - zscore(expr.loc[gb]))
            extra_feats.append(("Balance_Contrast", rname, "contrast", diff_z))

    for axis, fname, ftype, y in extra_feats:
        for mlabel, Xb in [("base", X_base), ("plus_6lineage", X_lin), ("plus_6lin_prolif", X_lin_pro)]:
            X = Xb.copy(); X["CARS1"] = cars_z
            res = ols_hc3(y, X, "CARS1")
            nc_rows.append({
                "cohort": cohort_name, "axis": axis, "feature": fname, "feature_type": ftype,
                "model": mlabel, "N": res.get("N", 0), "status": res["status"],
                "beta": res.get("beta", np.nan), "ci_low": res.get("ci_low", np.nan),
                "ci_high": res.get("ci_high", np.nan), "P": res.get("P", np.nan),
            })

    nc_df = pd.DataFrame(nc_rows)
    for (ft, mod), ix in nc_df.groupby(["feature_type", "model"]).groups.items():
        nc_df.loc[ix, "q"] = bh_fdr(nc_df.loc[ix, "P"])

    # 2. Full 21-AARS Specificity Benchmark (adjusted for base + 6 van Galen lineages + proliferation)
    ep_map = {
        "PSAT1": zscore(expr.loc["PSAT1"]) if "PSAT1" in expr.index else None,
        "POR": zscore(expr.loc["POR"]) if "POR" in expr.index else None,
        "MTHFD2": zscore(expr.loc["MTHFD2"]) if "MTHFD2" in expr.index else None,
        "AIFM2_minus_GPX4": zscore(zscore(expr.loc["AIFM2"]) - zscore(expr.loc["GPX4"])) if ("AIFM2" in expr.index and "GPX4" in expr.index) else None,
        "RIBOSOME_6": ribo_s,
        "CAMKK2": zscore(expr.loc["CAMKK2"]) if "CAMKK2" in expr.index else None,
        "AMPK_AUTOPHAGY_CORE": ampk_s,
    }
    avail_aars = [a for a in ALL_AARS_21 if a in expr.index]
    other_cyto = [a for a in CYTO_AARS_20 if a != "CARS1" and a in expr.index]
    other_aars_mean, _ = score_module(expr, other_cyto)

    aars_rows = []
    boot_rows = []
    rng = np.random.default_rng(SEED)

    for ep_name, y in ep_map.items():
        if y is None or y.notna().sum() < 50:
            continue
        # Test each of the 21 AARSs in X_lin_pro
        ep_betas = {}
        ep_fits = {}
        for aars in avail_aars:
            az = zscore(expr.loc[aars])
            X = X_lin_pro.copy(); X["AARS"] = az
            res = ols_hc3(y, X, "AARS")
            # Partial Spearman on same covariates (drop Intercept)
            r_p, p_p, n_p = partial_spearman(az, y, X_lin_pro.drop(columns=["Intercept"]))
            aars_rows.append({
                "cohort": cohort_name, "endpoint": ep_name, "aars": aars,
                "N": res.get("N", 0), "beta_6lin_prolif": res.get("beta", np.nan),
                "ci_low": res.get("ci_low", np.nan), "ci_high": res.get("ci_high", np.nan),
                "P": res.get("P", np.nan), "partial_rho": r_p, "partial_rho_P": p_p,
            })
            if res["status"] == "completed":
                ep_betas[aars] = res["beta"]
                ep_fits[aars] = res

        # Also test CARS1 adjusted for mean of the other 19 cytosolic AARSs!
        X_ctrl = X_lin_pro.copy()
        X_ctrl["OTHER_19_AARS_MEAN"] = other_aars_mean
        X_ctrl["CARS1"] = cars_z
        res_ctrl = ols_hc3(y, X_ctrl, "CARS1")
        aars_rows.append({
            "cohort": cohort_name, "endpoint": ep_name, "aars": "CARS1_adj_other19AARS",
            "N": res_ctrl.get("N", 0), "beta_6lin_prolif": res_ctrl.get("beta", np.nan),
            "ci_low": res_ctrl.get("ci_low", np.nan), "ci_high": res_ctrl.get("ci_high", np.nan),
            "P": res_ctrl.get("P", np.nan), "partial_rho": np.nan, "partial_rho_P": np.nan,
        })

        # Rank CARS1 (using sign-aligned direction: negative for RIBOSOME_6, positive for others)
        if "CARS1" not in ep_betas:
            continue
        direction = -1.0 if ep_name == "RIBOSOME_6" else 1.0
        ranked = sorted(ep_betas.keys(), key=lambda k: direction * ep_betas[k], reverse=True)
        cars_rank = ranked.index("CARS1") + 1
        # Bootstrap direct difference vs top 2 non-CARS1 competitors + CARS2
        competitors = [k for k in ranked if k != "CARS1"][:2]
        if "CARS2" in ep_betas and "CARS2" not in competitors:
            competitors.append("CARS2")
        for comp in competitors:
            common_ix = ep_fits["CARS1"]["index"].intersection(ep_fits[comp]["index"])
            Xc = X_lin_pro.loc[common_ix].copy(); Xc["AARS"] = cars_z.loc[common_ix]
            Xo = X_lin_pro.loc[common_ix].copy(); Xo["AARS"] = zscore(expr.loc[comp]).loc[common_ix]
            yy = y.loc[common_ix].values
            ex_c = Xc.values; ex_o = Xo.values
            ic = Xc.shape[1] - 1
            n_s = len(yy)
            obs_diff = direction * (ep_betas["CARS1"] - ep_betas[comp])
            draws = []
            for _ in range(1000):
                ix = rng.integers(0, n_s, n_s)
                try:
                    bc = np.linalg.lstsq(ex_c[ix], yy[ix], rcond=None)[0][ic]
                    bo = np.linalg.lstsq(ex_o[ix], yy[ix], rcond=None)[0][ic]
                    draws.append(direction * (bc - bo))
                except Exception:
                    pass
            arr = np.array(draws)
            lo, hi = np.quantile(arr, [0.025, 0.975])
            pv = min(1.0, 2.0 * (min(np.sum(arr <= 0), np.sum(arr >= 0)) + 1) / (len(arr) + 1))
            boot_rows.append({
                "cohort": cohort_name, "endpoint": ep_name, "CARS1_rank_of_21": cars_rank,
                "n_AARS_tested": len(ranked), "direction_aligned": "neg" if direction < 0 else "pos",
                "comparator": comp, "N": n_s,
                "CARS1_beta": ep_betas["CARS1"], "comp_beta": ep_betas[comp],
                "aligned_diff_CARS1_minus_comp": obs_diff,
                "boot_ci_low": float(lo), "boot_ci_high": float(hi), "boot_P": float(pv),
                "CARS1_adj_other19_beta": res_ctrl.get("beta", np.nan),
                "CARS1_adj_other19_P": res_ctrl.get("P", np.nan),
            })

    aars_df = pd.DataFrame(aars_rows)
    for ep, ix in aars_df.groupby("endpoint").groups.items():
        aars_df.loc[ix, "q"] = bh_fdr(aars_df.loc[ix, "P"])
    boot_df = pd.DataFrame(boot_rows)
    if len(boot_df):
        boot_df["q"] = bh_fdr(boot_df["boot_P"])
    return nc_df, aars_df, boot_df


def build_perturbation_triangulation(nc_all):
    """Triangulate patient 6-lineage-adjusted betas against K562 CARS1-KD and NOMO-1 shATF4."""
    k562 = pd.read_csv(MECH2026 / "results" / "K562" / "gene_differential_expression_limma_voom.tsv", sep="\t")
    k562 = k562.dropna(subset=["gene_symbol"]).sort_values("P.Value").drop_duplicates(subset=["gene_symbol"], keep="first")
    k562 = k562.set_index("gene_symbol")
    k562 = harmonize_gene_index(k562)

    huhn = pd.read_csv(MECH2026 / "processed" / "Huhn2026" / "reported_RNA_gene_effects.tsv", sep="\t")
    h1 = huhn[huhn["contrast"] == "shATF4-1_vs_shNT"].set_index("gene_symbol")["source_log2FoldChange"]
    h2 = huhn[huhn["contrast"] == "shATF4-2_vs_shNT"].set_index("gene_symbol")["source_log2FoldChange"]

    nc_lin = nc_all[(nc_all["model"] == "plus_6lineage") & (nc_all["feature_type"] == "gene")]
    piv_b = nc_lin.pivot(index="feature", columns="cohort", values="beta")
    piv_q = nc_lin.pivot(index="feature", columns="cohort", values="q")

    rows = []
    for g in sorted(piv_b.index):
        t_b = piv_b.loc[g, "TARGET_1116"] if "TARGET_1116" in piv_b.columns else np.nan
        b_b = piv_b.loc[g, "BEAT"] if "BEAT" in piv_b.columns else np.nan
        g_b = piv_b.loc[g, "GSE17855"] if "GSE17855" in piv_b.columns else np.nan
        k_fc = float(k562.loc[g, "logFC"]) if (g in k562.index and "logFC" in k562.columns) else np.nan
        k_q = float(k562.loc[g, "adj.P.Val"]) if (g in k562.index and "adj.P.Val" in k562.columns) else np.nan
        a1 = float(h1.loc[g]) if g in h1.index else np.nan
        a2 = float(h2.loc[g]) if g in h2.index else np.nan
        # Classify regulatory layer
        atf4_dep = np.isfinite(a1) and np.isfinite(a2) and (a1 < -0.5) and (a2 < -0.5)
        pat_pos = sum(1 for v in [t_b, b_b, g_b] if np.isfinite(v) and v > 0.10) >= 2
        pat_neg = sum(1 for v in [t_b, b_b, g_b] if np.isfinite(v) and v < -0.10) >= 2
        if pat_pos and atf4_dep:
            reg_cls = "ATF4_CO_REGULATED_PATIENT_POSITIVE"
        elif pat_pos and not atf4_dep:
            reg_cls = "ATF4_INDEPENDENT_PATIENT_POSITIVE"
        elif pat_neg:
            reg_cls = "PATIENT_NEGATIVE_PROGRAM"
        else:
            reg_cls = "WEAK_OR_DISCORDANT"
        rows.append({
            "gene": g,
            "TARGET_6lin_beta": t_b,
            "TARGET_6lin_q": piv_q.loc[g, "TARGET_1116"] if "TARGET_1116" in piv_q.columns else np.nan,
            "BEAT_6lin_beta": b_b,
            "BEAT_6lin_q": piv_q.loc[g, "BEAT"] if "BEAT" in piv_q.columns else np.nan,
            "GSE17855_6lin_beta": g_b,
            "GSE17855_6lin_q": piv_q.loc[g, "GSE17855"] if "GSE17855" in piv_q.columns else np.nan,
            "K562_CARS1KD_log2FC": k_fc,
            "K562_CARS1KD_q": k_q,
            "NOMO1_shATF4_1_log2FC": a1,
            "NOMO1_shATF4_2_log2FC": a2,
            "triangulation_class": reg_cls,
        })
    return pd.DataFrame(rows)


def main():
    set_polite_priority()
    t0 = time.time()
    log_step("WP2 starting: Non-canonical axes + 21-AARS specificity + perturbation triangulation")

    nc_list, aars_list, boot_list = [], [], []
    for cname in ("TARGET_1116", "BEAT", "GSE17855"):
        nc, aa, bt = analyze_cohort_wp2(cname)
        nc_list.append(nc); aars_list.append(aa); boot_list.append(bt)
        gc.collect()

    nc_all = pd.concat(nc_list, ignore_index=True)
    aars_all = pd.concat(aars_list, ignore_index=True)
    boot_all = pd.concat(boot_list, ignore_index=True)
    tri_df = build_perturbation_triangulation(nc_all)

    save_tsv(nc_all, TABLES / "WP2_noncanonical_axes.tsv")
    save_tsv(aars_all, TABLES / "WP2_21AARS_specificity_all.tsv")
    save_tsv(boot_all, TABLES / "WP2_21AARS_direct_bootstrap.tsv")
    save_tsv(tri_df, TABLES / "WP2_perturbation_triangulation.tsv")

    print("\n=== WP2: KEY NON-CANONICAL MODULES & CONTRASTS (6-LINEAGE ADJUSTED) ===")
    m_sub = nc_all[(nc_all["model"] == "plus_6lineage") & (nc_all["feature_type"].isin(["module", "contrast"]))]
    print(m_sub.pivot(index="feature", columns="cohort", values="beta").round(3).to_string())

    print("\n=== WP2: CARS1 RANK AMONG ALL 21 AARSs (ADJUSTED FOR 6 LINEAGES + PROLIFERATION) ===")
    rank_sum = boot_all.groupby(["cohort", "endpoint"]).first().reset_index()[
        ["cohort", "endpoint", "CARS1_rank_of_21", "n_AARS_tested", "CARS1_beta", "comparator", "comp_beta",
         "aligned_diff_CARS1_minus_comp", "boot_P", "CARS1_adj_other19_beta", "CARS1_adj_other19_P"]
    ]
    print(rank_sum.round(4).to_string(index=False))

    print("\n=== WP2: TOP TRIANGULATED GENES (ATF4-CO-REGULATED vs ATF4-INDEPENDENT) ===")
    top_tri = tri_df[tri_df["triangulation_class"].isin(["ATF4_CO_REGULATED_PATIENT_POSITIVE", "ATF4_INDEPENDENT_PATIENT_POSITIVE"])].copy()
    top_tri["mean_b"] = top_tri[["TARGET_6lin_beta", "BEAT_6lin_beta", "GSE17855_6lin_beta"]].mean(axis=1)
    print(top_tri.sort_values("mean_b", ascending=False).head(25)[
        ["gene", "TARGET_6lin_beta", "BEAT_6lin_beta", "GSE17855_6lin_beta",
         "K562_CARS1KD_log2FC", "NOMO1_shATF4_1_log2FC", "triangulation_class"]
    ].round(3).to_string(index=False))
    log_step(f"WP2 completed in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
