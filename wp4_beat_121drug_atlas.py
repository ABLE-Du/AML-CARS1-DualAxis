"""WP4: Unbiased Ex Vivo Pharmacogenomic Atlas across ALL well-powered (N>=80)
BEAT AML 2.0 single-agent inhibitors (~121 drugs), with 4-tier parsimonious
deconfounding:
  M1: Base (age + sex + tissue + wave)
  M2: M1 + Core Lineage Axes (Monocyte-like + HSC-like + Progenitor-like)
  M2_full6: M1 + All 6 van Galen malignant cell states (sensitivity)
  M3: M2 + Key AML Mutations (FLT3-ITD + NPM1 + TP53)
  M4: M3 + Other-19-AARS Mean (CARS1 specificity vs pan-AARS/translation)
Plus focused interaction & multi-marker atlas on 12 clinically actionable AML drugs.
"""
from utils_common import *
from wp1_intrinsic_vs_lineage import score_module, build_base_covariates
from wp2_noncanonical_and_aars import load_cohort_bundle

CACHE_DIR = TABLES / "cache"

FOCUSED_DRUGS = [
    "Venetoclax", "ABT-737", "Gilteritinib", "Quizartinib (AC220)", "Midostaurin",
    "Crenolanib", "Sorafenib", "Cytarabine", "Azacytidine", "Bortezomib (Velcade)",
    "17-AAG (Tanespimycin)", "Trametinib (GSK1120212)", "AMPK Inhibitor", "PP242",
    "BEZ235", "Elesclomol", "Panobinostat", "Dasatinib", "Ruxolitinib (INCB018424)",
]


def main():
    set_polite_priority()
    t0 = time.time()
    log_step("WP4 starting: BEAT AML 2.0 full ~121-drug unbiased pharmacogenomic atlas")

    b_expr, b_meta, b_lin = load_cohort_bundle("BEAT")
    raw_d = pd.read_csv(MECH2026 / "raw" / "BEAT" / "drug_curve_fits.txt", sep="\t", low_memory=False)

    # Exact upstream QC filters (author_preprocess.R & analysis_stats.py lines 244-246)
    qc = raw_d[
        (raw_d["type"] == "single-agent") &
        (raw_d["paper_inclusion"].isin([True, "True", "TRUE", 1])) &
        (raw_d["converged"].isin([True, "True", "TRUE", 1])) &
        (pd.to_numeric(raw_d["min_conc"], errors="coerce") > 0) &
        (pd.to_numeric(raw_d["max_conc"], errors="coerce") > pd.to_numeric(raw_d["min_conc"], errors="coerce"))
    ].dropna(subset=["dbgap_rnaseq_sample", "auc"]).copy()
    qc["sensitivity"] = -qc["auc"].astype(float) / (
        (np.log10(qc["max_conc"].astype(float)) - np.log10(qc["min_conc"].astype(float))) * 100.0
    )

    # Keep only samples present in frozen BEAT cohort (1-to-1 patient-level)
    qc = qc[qc["dbgap_rnaseq_sample"].isin(b_meta.index)].copy()
    # Deduplicate if any drug x sample duplicate exists
    qc = qc.drop_duplicates(subset=["inhibitor", "dbgap_rnaseq_sample"], keep="first")

    drug_counts = qc.groupby("inhibitor")["dbgap_rnaseq_sample"].nunique().sort_values(ascending=False)
    eligible_drugs = drug_counts[drug_counts >= 80].index.tolist()
    log_step(f"BEAT QC-passed single-agent drugs with N>=80 matched patients: {len(eligible_drugs)} "
             f"(max N={drug_counts.iloc[0]}, min N={drug_counts.loc[eligible_drugs[-1]]})")

    # Build patient-level predictor & covariate table once
    X_base = build_base_covariates(b_meta, "BEAT")
    # Compact lineage axes (Monocyte-like + HSC-like + Progenitor-like -> captures >85% hierarchy variance with 3 df)
    X_m2 = pd.concat([X_base, b_lin[["Monocyte-like", "HSC-like", "Progenitor-like"]]], axis=1)
    X_m2_full6 = pd.concat([X_base, b_lin], axis=1)

    has_wes = b_meta["analysisExomeSeq"].astype(str).str.lower().isin(["y", "yes", "true", "1"])
    mut_df = pd.DataFrame(index=b_meta.index)
    for mc in ["FLT3-ITD", "NPM1"]:
        v = b_meta[mc].astype(str).str.strip().str.lower()
        mut_df[f"mut_{mc}"] = np.where(v.isin(["positive", "true", "1", "yes"]), 1.0,
                                       np.where(v.isin(["negative", "false", "0", "no"]), 0.0, np.nan))
    tp_hit = b_meta["TP53"].notna() & (b_meta["TP53"].astype(str).str.strip() != "") & (b_meta["TP53"].astype(str).str.lower() != "nan")
    mut_df["mut_TP53"] = np.where(tp_hit, 1.0, np.where(has_wes, 0.0, np.nan))
    X_m3 = pd.concat([X_m2, mut_df], axis=1)
    X_m3_lin6 = pd.concat([X_m2_full6, mut_df], axis=1)

    other_cyto = [a for a in CYTO_AARS_20 if a != "CARS1" and a in b_expr.index]
    other_aars_mean, _ = score_module(b_expr, other_cyto)
    X_m4 = X_m3.copy()
    X_m4["OTHER_19_AARS"] = other_aars_mean

    cars_z = zscore(b_expr.loc["CARS1"])
    psat_z = zscore(b_expr.loc["PSAT1"])
    por_z = zscore(b_expr.loc["POR"])
    aifm2_z = zscore(b_expr.loc["AIFM2"])
    gpx4_z = zscore(b_expr.loc["GPX4"])
    ribo_z, _ = score_module(b_expr, PANELS["RIBOSOME_6"])

    # 1. Unbiased scan across ALL N>=80 drugs (CARS1 across M1, M2, M2_full6, M3, M4)
    scan_rows = []
    for drug in eligible_drugs:
        sub = qc[qc["inhibitor"] == drug].set_index("dbgap_rnaseq_sample")
        idx = sub.index
        y_sens = zscore(sub["sensitivity"])
        for mlabel, Xb in [("M1_base", X_base), ("M2_lineage3", X_m2),
                           ("M2_lineage6", X_m2_full6), ("M3_lin3_mut", X_m3),
                           ("M4_lin3_mut_AARS", X_m4)]:
            X = Xb.loc[idx].copy()
            X["CARS1"] = cars_z.loc[idx]
            res = ols_hc3(y_sens, X, "CARS1")
            scan_rows.append({
                "inhibitor": drug, "model": mlabel, "N": res.get("N", 0), "p": res.get("p", np.nan),
                "status": res["status"], "beta_sens_per_SD_CARS1": res.get("beta", np.nan),
                "ci_low": res.get("ci_low", np.nan), "ci_high": res.get("ci_high", np.nan),
                "P": res.get("P", np.nan), "R2": res.get("R2", np.nan),
            })

    scan_df = pd.DataFrame(scan_rows)
    for mlabel, ix in scan_df.groupby("model").groups.items():
        scan_df.loc[ix, "q_global"] = bh_fdr(scan_df.loc[ix, "P"], m=len(eligible_drugs))
    save_tsv(scan_df, TABLES / "WP4_BEAT_121drug_CARS1_atlas.tsv")

    # Also build a wide summary comparing M1 -> M2 -> M3 -> M4 side-by-side
    piv_b = scan_df.pivot(index="inhibitor", columns="model", values="beta_sens_per_SD_CARS1")
    piv_p = scan_df.pivot(index="inhibitor", columns="model", values="P")
    piv_q = scan_df.pivot(index="inhibitor", columns="model", values="q_global")
    piv_n = scan_df.pivot(index="inhibitor", columns="model", values="N")
    wide = pd.DataFrame({
        "inhibitor": piv_b.index,
        "N_M1": piv_n["M1_base"].values,
        "M1_beta": piv_b["M1_base"].values, "M1_P": piv_p["M1_base"].values, "M1_q": piv_q["M1_base"].values,
        "M2_lin3_beta": piv_b["M2_lineage3"].values, "M2_lin3_P": piv_p["M2_lineage3"].values, "M2_lin3_q": piv_q["M2_lineage3"].values,
        "M2_lin6_beta": piv_b["M2_lineage6"].values, "M2_lin6_P": piv_p["M2_lineage6"].values, "M2_lin6_q": piv_q["M2_lineage6"].values,
        "M3_mut_beta": piv_b["M3_lin3_mut"].values, "M3_mut_P": piv_p["M3_lin3_mut"].values, "M3_mut_q": piv_q["M3_lin3_mut"].values,
        "M4_AARS_beta": piv_b["M4_lin3_mut_AARS"].values, "M4_AARS_P": piv_p["M4_lin3_mut_AARS"].values, "M4_AARS_q": piv_q["M4_lin3_mut_AARS"].values,
    })
    wide["lineage_robust_hit"] = (
        (wide["M2_lin3_P"] < 0.05) & (wide["M3_mut_P"] < 0.05) &
        (np.sign(wide["M1_beta"]) == np.sign(wide["M3_mut_beta"]))
    )
    wide = wide.sort_values("M3_mut_P", na_position="last")
    save_tsv(wide, TABLES / "WP4_BEAT_121drug_summary_wide.tsv")

    # 1B. Drug-Class Enrichment Analysis on M2_lin6 and M3_mut betas (Mann-Whitney vs rest of 121 drugs)
    drug_classes = {
        "FLT3_TypeIII_RTK": ["Gilteritinib", "Quizartinib (AC220)", "Crenolanib", "Midostaurin",
                             "Sorafenib", "Sunitinib", "Cabozantinib", "Dovitinib (CHIR-258)",
                             "Tivozanib (AV-951)", "Regorafenib (BAY 73-4506)", "Linifanib (ABT-869)",
                             "Tandutinib (MLN518)", "KW-2449"],
        "CDK_Transcriptional": ["SNS-032 (BMS-387032)", "AT7519", "Flavopiridol", "Roscovitine (CYC-202)", "Palbociclib"],
        "BCL2_Apoptosis": ["Venetoclax", "ABT-737", "AT-101"],
        "MAPK_MEK_ERK": ["Trametinib (GSK1120212)", "Selumetinib (AZD6244)", "CI-1040 (PD184352)", "PD173955", "Doramapimod (BIRB 796)", "VX-745"],
        "PI3K_AKT_mTOR": ["BEZ235", "PP242", "GDC-0941", "PI-103", "AKT Inhibitor IV", "AKT Inhibitor X", "Idelalisib", "Rapamycin", "Temsirolimus", "MK-2206"],
        "JAK_SYK_BTK_SRC": ["Ruxolitinib (INCB018424)", "Dasatinib", "Saracatinib (AZD0530)", "Bosutinib (SKI-606)", "Ibrutinib (PCI-32765)", "Entospletinib (GS-9973)", "AZD1480", "CYT387", "Tofacitinib (CP-690550)"],
        "Proteostasis_HSP90_HDAC": ["Bortezomib (Velcade)", "17-AAG (Tanespimycin)", "Panobinostat", "Vorinostat", "Entinostat (MS-275)"],
    }
    cls_rows = []
    for cname, members in drug_classes.items():
        in_cls = wide[wide["inhibitor"].isin(members)]
        out_cls = wide[~wide["inhibitor"].isin(members)]
        for col_b in ["M1_beta", "M2_lin6_beta", "M3_mut_beta", "M4_AARS_beta"]:
            v_in = in_cls[col_b].dropna().values
            v_out = out_cls[col_b].dropna().values
            if len(v_in) < 3:
                continue
            _, pw = stats.mannwhitneyu(v_in, v_out, alternative="two-sided")
            cls_rows.append({
                "drug_class": cname, "model": col_b, "n_in_class": len(v_in),
                "members_tested": "|".join(in_cls["inhibitor"].tolist()),
                "mean_beta_in": float(np.mean(v_in)), "median_beta_in": float(np.median(v_in)),
                "mean_beta_rest": float(np.mean(v_out)),
                "frac_positive_in": float(np.mean(v_in > 0)),
                "P_mwu": float(pw),
            })
    cls_df = pd.DataFrame(cls_rows)
    for mod, ix in cls_df.groupby("model").groups.items():
        cls_df.loc[ix, "q"] = bh_fdr(cls_df.loc[ix, "P_mwu"])
    save_tsv(cls_df, TABLES / "WP4_BEAT_drug_class_enrichment.tsv")

    # 1C. FLT3-ITD-stratified sensitivity check for key FLT3 inhibitors (WT vs FLT3-ITD+)
    flt3_strat_rows = []
    for drug in ["Gilteritinib", "Quizartinib (AC220)", "Crenolanib", "Sorafenib", "Midostaurin", "Cabozantinib", "SNS-032 (BMS-387032)", "AT7519"]:
        if drug not in eligible_drugs:
            continue
        sub = qc[qc["inhibitor"] == drug].set_index("dbgap_rnaseq_sample")
        idx = sub.index
        y_sens = zscore(sub["sensitivity"])
        for grp_lbl, grp_val in [("FLT3_ITD_WT", 0.0), ("FLT3_ITD_MUT", 1.0)]:
            g_idx = [i for i in idx if mut_df.loc[i, "mut_FLT3-ITD"] == grp_val]
            if len(g_idx) < 25:
                continue
            X_s = X_m2.loc[g_idx].copy(); X_s["CARS1"] = cars_z.loc[g_idx]
            res_s = ols_hc3(y_sens.loc[g_idx], X_s, "CARS1")
            r_raw, p_raw, n_raw = partial_spearman(cars_z.loc[g_idx], y_sens.loc[g_idx])
            flt3_strat_rows.append({
                "inhibitor": drug, "stratum": grp_lbl, "N": n_raw,
                "spearman_rho": r_raw, "P_spearman": p_raw,
                "M2_lin3_beta": res_s.get("beta", np.nan), "M2_lin3_P": res_s.get("P", np.nan),
                "status": res_s["status"],
            })
    fs_df = pd.DataFrame(flt3_strat_rows)
    save_tsv(fs_df, TABLES / "WP4_FLT3_stratified_CARS1_sensitivity.tsv")

    # 2. Focused Drug Panel: Compare CARS1 vs PSAT1, POR, AIFM2, GPX4, RIBOSOME_6 + CARS1xPSAT1 / CARS1xAIFM2 interactions
    #    PLUS full 21-AARS rank on top lineage-robust hits!
    present_focused = [d for d in FOCUSED_DRUGS if d in eligible_drugs]
    # Add top 5 M3 hits if not already in focused list
    for d in wide.head(8)["inhibitor"]:
        if d not in present_focused:
            present_focused.append(d)

    multi_rows = []
    markers = {
        "CARS1": cars_z, "PSAT1": psat_z, "POR": por_z, "AIFM2": aifm2_z,
        "GPX4": gpx4_z, "AIFM2_minus_GPX4": zscore(aifm2_z - gpx4_z), "RIBOSOME_6": ribo_z,
    }
    for drug in present_focused:
        sub = qc[qc["inhibitor"] == drug].set_index("dbgap_rnaseq_sample")
        idx = sub.index
        y_sens = zscore(sub["sensitivity"])
        for mname, mvec in markers.items():
            for mod_lbl, Xb in [("M1_base", X_base), ("M3_lin3_mut", X_m3)]:
                X = Xb.loc[idx].copy(); X["marker"] = mvec.loc[idx]
                res = ols_hc3(y_sens, X, "marker")
                multi_rows.append({
                    "inhibitor": drug, "marker": mname, "model": mod_lbl,
                    "N": res.get("N", 0), "beta": res.get("beta", np.nan),
                    "ci_low": res.get("ci_low", np.nan), "ci_high": res.get("ci_high", np.nan),
                    "P": res.get("P", np.nan), "status": res["status"],
                })
        # Exploratory interactions CARS1 x PSAT1 and CARS1 x AIFM2 (M3 adjusted)
        for partner_name, pvec in [("PSAT1", psat_z), ("AIFM2", aifm2_z)]:
            X = X_m3.loc[idx].copy()
            X["CARS1"] = cars_z.loc[idx]
            X["partner"] = pvec.loc[idx]
            X["interaction"] = X["CARS1"] * X["partner"]
            res = ols_hc3(y_sens, X, "interaction")
            multi_rows.append({
                "inhibitor": drug, "marker": f"CARS1x{partner_name}", "model": "M3_lin3_mut_interaction",
                "N": res.get("N", 0), "beta": res.get("beta", np.nan),
                "ci_low": res.get("ci_low", np.nan), "ci_high": res.get("ci_high", np.nan),
                "P": res.get("P", np.nan), "status": res["status"],
            })

    multi_df = pd.DataFrame(multi_rows)
    for mod, ix in multi_df.groupby("model").groups.items():
        multi_df.loc[ix, "q"] = bh_fdr(multi_df.loc[ix, "P"])
    save_tsv(multi_df, TABLES / "WP4_focused_drugs_multimarker_and_interactions.tsv")

    # 3. 21-AARS specificity check on top 5 M3 drugs + Gilteritinib + Venetoclax
    top_for_aars = list(dict.fromkeys(list(wide.head(5)["inhibitor"]) + ["Gilteritinib", "Venetoclax"]))
    top_for_aars = [d for d in top_for_aars if d in eligible_drugs]
    aars_drug_rows = []
    for drug in top_for_aars:
        sub = qc[qc["inhibitor"] == drug].set_index("dbgap_rnaseq_sample")
        idx = sub.index
        y_sens = zscore(sub["sensitivity"])
        for aars in ALL_AARS_21:
            if aars not in b_expr.index:
                continue
            X = X_m3.loc[idx].copy(); X["AARS"] = zscore(b_expr.loc[aars]).loc[idx]
            res = ols_hc3(y_sens, X, "AARS")
            aars_drug_rows.append({
                "inhibitor": drug, "aars": aars, "N": res.get("N", 0),
                "M3_beta": res.get("beta", np.nan), "M3_P": res.get("P", np.nan),
            })
    ad_df = pd.DataFrame(aars_drug_rows)
    for d, ix in ad_df.groupby("inhibitor").groups.items():
        ad_df.loc[ix, "rank_abs_beta"] = ad_df.loc[ix, "M3_beta"].abs().rank(ascending=False)
        ad_df.loc[ix, "q"] = bh_fdr(ad_df.loc[ix, "M3_P"])
    save_tsv(ad_df, TABLES / "WP4_top_drugs_21AARS_specificity.tsv")

    print("\n=== WP4: TOP 20 DRUGS BY M3 (LINEAGE + MUTATION ADJUSTED) P-VALUE (OUT OF 121) ===")
    cols = ["inhibitor", "N_M1", "M1_beta", "M1_q", "M2_lin3_beta", "M2_lin3_P", "M3_mut_beta", "M3_mut_P", "M3_mut_q", "M4_AARS_beta", "M4_AARS_P"]
    print(wide.head(20)[cols].round(4).to_string(index=False))

    print("\n=== WP4: SIGNIFICANT M1 HITS (M1_q < 0.05) AND HOW THEY SURVIVE LINEAGE ADJUSTMENT ===")
    m1_hits = wide[wide["M1_q"] < 0.05].sort_values("M1_P")
    print(f"Total M1_q < 0.05 drugs: {len(m1_hits)}; M2_lin3_q < 0.10: {(wide['M2_lin3_q']<0.10).sum()}; M3_mut_q < 0.10: {(wide['M3_mut_q']<0.10).sum()}")
    print(m1_hits.head(25)[cols].round(4).to_string(index=False))

    print("\n=== WP4: DRUG-CLASS ENRICHMENT (M1 vs M2_lin6 vs M3_mut vs M4_AARS) ===")
    print(cls_df.sort_values(["model", "P_mwu"])[["model", "drug_class", "n_in_class", "mean_beta_in", "mean_beta_rest", "frac_positive_in", "P_mwu", "q"]].round(4).to_string(index=False))

    print("\n=== WP4: FLT3-ITD STRATIFIED CHECK FOR FLT3/CDK INHIBITORS ===")
    print(fs_df.round(4).to_string(index=False))

    print("\n=== WP4: CARS1 RANK AMONG 21 AARSs FOR TOP DRUGS ===")
    print(ad_df[ad_df["aars"] == "CARS1"].round(4).to_string(index=False))
    log_step(f"WP4 completed in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
