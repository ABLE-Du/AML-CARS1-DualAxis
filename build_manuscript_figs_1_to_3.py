"""Build Publication-Grade Submission Main Figures 1, 2, and 3
Unified Leukemia / Haematologica / Blood journal visual identity (300 DPI PNG + Vector PDF).
Strictly reads verified WP1-WP11 outputs & cached baseline tables; writes ONLY inside
G:/AML-CARS1/results/antigravity_analysis/manuscript/figures/.
"""
import os
import sys
import warnings
warnings.filterwarnings("ignore")

sys.path.insert(0, r"G:\AML-CARS1\results\antigravity_analysis\scripts")
from utils_common import set_polite_priority, log_step, zscore, TABLES, ZEROSTART
set_polite_priority()

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch

MAN_FIG = TABLES.parent / "manuscript" / "figures"
MAN_FIG.mkdir(parents=True, exist_ok=True)
CACHE = TABLES / "cache"

# Unified Journal Styling
PAL = {
    "crimson": "#C81E1E",
    "navy": "#1D4ED8",
    "purple": "#6D28D9",
    "teal": "#0F766E",
    "amber": "#D97706",
    "slate": "#475569",
    "light": "#E2E8F0",
    "ink": "#0F172A",
}


def apply_journal_rc():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.titlesize": 9.6,
        "axes.labelsize": 8.4,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.6,
        "axes.linewidth": 0.85,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def panel_badge(ax, letter, title, pad=10, fontsize=9.5):
    ax.set_title(f"{letter}   {title}", loc="left", fontweight="bold", fontsize=fontsize, pad=pad, color=PAL["ink"])


# ============================================================================
# MAIN FIGURE 1: CELL-INTRINSIC CARS1 WIRING, THERAPEUTIC WINDOW & KMT2A-r
# ============================================================================
def build_main_fig1():
    log_step("Building Main_Fig1_Intrinsic_CARS1_Wiring_and_KMT2A_Enrichment ...")
    apply_journal_rc()

    df_syn = pd.read_csv(TABLES / "WP1_intrinsic_vs_lineage_synthesis.tsv", sep="\t")
    df_sc = pd.read_csv(TABLES / "WP1_scRNA_malignant_vs_normal_and_states.tsv", sep="\t")
    df_sub = pd.read_csv(TABLES / "WP3_molecular_subtype_associations.tsv", sep="\t")
    df_part = pd.read_csv(TABLES / "WP6_KMT2A_fusion_partner_profiles.tsv", sep="\t")
    df_rel = pd.read_csv(TABLES / "WP6_KMT2A_TARGET_paired_relapse.tsv", sep="\t")

    fig = plt.figure(figsize=(16.8, 11.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.05], width_ratios=[1.06, 1.0],
                           hspace=0.36, wspace=0.34, left=0.108, right=0.972, top=0.955, bottom=0.072)

    # --- Panel A: Bulk 6-Lineage Deconfounded + scRNA Within-State Heatmap ---
    axA = fig.add_subplot(gs[0, 0])
    genes_a = ["PSAT1", "PHGDH", "MTHFD2", "SHMT2", "GOT1", "TRIB3", "POR", "AIFM2", "CHAC1", "SLC3A2",
               "GPX4", "PSPH", "RPL7", "RPS6"]
    s_a = df_syn.set_index("target").reindex(genes_a)
    cols_a = ["T1116_L1_6lin", "BEAT_L1_6lin", "G178_L1_6lin", "sc_HSC_rho", "sc_Prog_rho", "sc_GMP_rho", "sc_Mono_rho"]
    lbls_a = ["TARGET\n6-Lin β", "BEAT\n6-Lin β", "GSE17855\n6-Lin β", "scRNA\nHSC ρ", "scRNA\nProg ρ", "scRNA\nGMP ρ", "scRNA\nMono ρ"]
    mat_a = s_a[cols_a].values.astype(float)
    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad("#E2E8F0")
    imA = axA.imshow(mat_a, aspect="auto", cmap=cmap, vmin=-0.65, vmax=0.65, interpolation="nearest")
    for r in range(mat_a.shape[0]):
        for c in range(mat_a.shape[1]):
            v = mat_a[r, c]
            if np.isfinite(v):
                tc = "white" if abs(v) > 0.38 else PAL["ink"]
                axA.text(c, r, f"{v:+.2f}", ha="center", va="center", fontsize=6.6, color=tc,
                         fontweight="bold" if abs(v) >= 0.25 else "normal")
    axA.axvline(2.5, color=PAL["ink"], lw=1.6)
    axA.axhline(9.5, color=PAL["crimson"], lw=1.4, ls="--")
    axA.set_xticks(range(len(lbls_a)))
    axA.set_xticklabels(lbls_a, fontsize=7.2, fontweight="bold")
    axA.set_yticks(range(len(genes_a)))
    axA.set_yticklabels(genes_a, fontsize=7.6, fontweight="bold")
    axA.text(1.0, -0.82, "Bulk 6-Lineage Adjusted (N=1,613)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=PAL["crimson"])
    axA.text(4.5, -0.82, "scRNA Within-State (GSE235063)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=PAL["navy"])
    axA.text(6.60, 4.5, "Cell-Intrinsic\nConfirmed", ha="left", va="center", fontsize=6.6, fontweight="bold", color=PAL["crimson"], rotation=90)
    axA.text(6.60, 11.5, "Lineage\nConfounded", ha="left", va="center", fontsize=6.6, fontweight="bold", color=PAL["slate"], rotation=90)
    cbA = fig.colorbar(imA, ax=axA, fraction=0.028, pad=0.105)
    cbA.set_label("Effect Size (β or Partial ρ)", fontsize=7.5)
    panel_badge(axA, "A", "Cell-Intrinsic CARS1 Wiring Across Bulk & Single-Cell AML", pad=20)

    # --- Panel B: Single-Cell Paired Malignant vs Normal Therapeutic Window ---
    axB = fig.add_subplot(gs[0, 1])
    sc_mn = df_sc[df_sc["contrast"] == "Malignant_ALL_minus_Normal_ALL"].copy()
    keep_b = ["PSAT1", "AIFM2", "CARS1", "POR", "DHODH", "LPCAT3", "SLC7A11", "CARS2",
              "GPX4", "RPL7", "TRIB3", "MTHFD2", "PSPH", "ACSL4", "CAMKK2", "NCF2"]
    sc_b = sc_mn[sc_mn["gene"].isin(keep_b)].sort_values("mean_diff", ascending=True)
    yb = np.arange(len(sc_b))
    for yi, (_, row) in enumerate(sc_b.iterrows()):
        d = float(row["mean_diff"])
        lo, hi = float(row["ci_low"]), float(row["ci_high"])
        q = float(row["q_wilcoxon"])
        col = PAL["navy"] if d < 0 else (PAL["crimson"] if q < 0.05 else "#94A3B8")
        if row["gene"] == "CARS1":
            col = "#0F172A"
        axB.hlines(yi, lo, hi, color=col, lw=1.8, alpha=0.85)
        axB.scatter(d, yi, color=col, s=56 if row["gene"] == "CARS1" else 42, zorder=5,
                    edgecolor="white" if row["gene"] != "CARS1" else PAL["crimson"], lw=1.2 if row["gene"] == "CARS1" else 0.5)
        st = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
        xpos = hi + 0.08 if d >= 0 else lo - 0.08
        ha = "left" if d >= 0 else "right"
        axB.text(xpos, yi, f"{d:+.2f}{st}", va="center", ha=ha, fontsize=6.8,
                 fontweight="bold" if (st or row["gene"] == "CARS1") else "normal", color=col)
    axB.axvline(0, color=PAL["ink"], lw=0.9, ls="--")
    axB.set_yticks(yb)
    axB.set_yticklabels(sc_b["gene"], fontsize=7.5, fontweight="bold")
    axB.set_xlim(-1.65, 3.65)
    axB.set_xlabel("Paired Malignant − Normal Expression (log2CPM, 95% CI, N=25)", fontsize=8.0)
    axB.text(0.98, 0.04, "CARS1 lower in malignant\nblasts in 76% of patients\n(Δ=−0.34, q=0.00015)\n→ Direct inhibition NO-GO",
             transform=axB.transAxes, ha="right", va="bottom", fontsize=7.0, color=PAL["ink"],
             bbox=dict(boxstyle="round,pad=0.30", fc="#FEF2F2", ec="#FCA5A5", lw=0.9))
    axB.grid(axis="x", ls=":", alpha=0.45)
    panel_badge(axB, "B", "Single-Cell Therapeutic Window Audit (GSE235063, N=25 Pairs)")

    # --- Panel C: Lineage-Independent Subtype Enrichment (TARGET N=1,116) ---
    axC = fig.add_subplot(gs[1, 0])
    sub_ord = ["KMT2A_harmonized", "NUP98_fusion", "NPM1", "FLT3_ITD", "DEK_NUP214", "t8_21_RUNX1T1", "inv16_CBFB", "CBFA2T3_GLIS2"]
    sub_lbl = ["KMT2A-r (n=187)", "NUP98-r (n=49)", "NPM1-mut (n=105)", "FLT3-ITD (n=191)",
               "DEK-NUP214 (n=24)", "t(8;21) (n=179)", "inv(16) (n=141)", "CBFA2T3-GLIS2 (n=8)"]
    t_sub = df_sub[(df_sub["cohort"] == "TARGET_1116") & (df_sub["model"] == "plus_6lineage")].copy()
    yc = np.arange(len(sub_ord))
    offs = {"CARS1": -0.24, "POR": 0.0, "PSAT1": +0.24}
    cols_c = {"CARS1": PAL["crimson"], "POR": PAL["teal"], "PSAT1": PAL["purple"]}
    for oc in ["CARS1", "POR", "PSAT1"]:
        s = t_sub[t_sub["outcome"] == oc].set_index("alteration").reindex(sub_ord)
        for yi, (_, row) in enumerate(s.iterrows()):
            if pd.isna(row["beta_SD_diff"]):
                continue
            b, lo, hi, q = float(row["beta_SD_diff"]), float(row["ci_low"]), float(row["ci_high"]), float(row["q"])
            y_pos = yi + offs[oc]
            axC.hlines(y_pos, lo, hi, color=cols_c[oc], lw=1.6, alpha=0.85)
            axC.scatter(b, y_pos, color=cols_c[oc], s=42 if q < 0.05 else 24,
                        marker="o" if q < 0.05 else "s", edgecolor="white", lw=0.5, zorder=5,
                        label=f"{oc} (6-Lin adj.)" if yi == 0 else None)
    axC.axhspan(-0.45, 0.45, color="#FEE2E2", alpha=0.55, zorder=0)
    axC.axvline(0, color=PAL["ink"], lw=0.9, ls="--")
    axC.set_yticks(yc)
    axC.set_yticklabels(sub_lbl, fontsize=7.6, fontweight="bold")
    axC.invert_yaxis()
    axC.set_xlim(-1.12, 0.92)
    axC.set_xlabel("6-Lineage-Adjusted Expression Difference (SD, 95% CI)", fontsize=8.0)
    axC.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.2, loc="lower left")
    axC.text(0.98, 0.06, "Sole subtype with\n6-Lin-independent\nCARS1+POR+PSAT1\nco-enrichment (q<0.02)",
             transform=axC.transAxes, ha="right", va="bottom", fontsize=6.9, color="#991B1B",
             bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#FCA5A5", lw=0.85))
    axC.grid(axis="x", ls=":", alpha=0.45)
    panel_badge(axC, "C", "Molecular Subtype Specificity After 6-Lineage Adjustment (TARGET)")

    # --- Panel D: Split D1 (KMT2A Partner Heatmap) + D2 (Paired Relapse Remodeling) ---
    sub_gsD = gs[1, 1].subgridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.42)
    axD1 = fig.add_subplot(sub_gsD[0, 0])
    p_ord = ["t(9;11)_MLLT3", "t(10;11)_MLLT10", "t(6;11)_AFDN_MLLT4", "t(11;19)_ELL_MLLT1", "KMT2A_other_NOS", "Non_KMT2A"]
    p_lbl = ["t(9;11)\nMLLT3 (47)", "t(10;11)\nMLLT10 (39)", "t(6;11)\nAFDN (19)", "t(11;19)\nELL/ENL (30)", "KMT2A\nOther (48)", "Non-KMT2A\n(933)"]
    p_cols = ["mean_CARS1", "mean_POR", "mean_PSAT1", "mean_AIFM2", "mean_GPX4"]
    p_clbl = ["CARS1", "POR", "PSAT1", "AIFM2", "GPX4"]
    sp = df_part.set_index("partner_group").reindex(p_ord)
    mat_p = sp[p_cols].values.astype(float)
    imD1 = axD1.imshow(mat_p, aspect="auto", cmap="RdBu_r", vmin=-1.0, vmax=1.2, interpolation="nearest")
    for r in range(mat_p.shape[0]):
        for c in range(mat_p.shape[1]):
            v = mat_p[r, c]
            tc = "white" if (v > 0.65 or v < -0.55) else PAL["ink"]
            axD1.text(c, r, f"{v:+.2f}", ha="center", va="center", fontsize=6.4, color=tc,
                      fontweight="bold" if (r == 0 and c >= 2) else "normal")
    axD1.axhline(0.5, color=PAL["crimson"], lw=1.4, ls="--")
    axD1.axhline(4.5, color=PAL["ink"], lw=1.2)
    axD1.set_xticks(range(len(p_clbl)))
    axD1.set_xticklabels(p_clbl, fontsize=7.0, fontweight="bold", rotation=28, ha="right")
    axD1.set_yticks(range(len(p_lbl)))
    axD1.set_yticklabels(p_lbl, fontsize=6.8, fontweight="bold")
    panel_badge(axD1, "D1", "KMT2A Partner Profiles (SD)", pad=8, fontsize=8.8)

    axD2 = fig.add_subplot(sub_gsD[0, 1])
    rel_feats = ["GPX4", "LPCAT3", "AIFM2", "POR", "CARS1", "DHODH", "PSPH", "ACSL4", "GSH_SYNTHESIS_3"]
    rel_lbls = ["GPX4", "LPCAT3*", "AIFM2*", "POR", "CARS1", "DHODH", "PSPH", "ACSL4", "GSH synth."]
    sr = df_rel.set_index("feature").reindex(rel_feats)
    yd2 = np.arange(len(rel_feats))
    h = 0.34
    axD2.barh(yd2 - h/2, sr["KMT2A_mean_delta"], xerr=sr["KMT2A_se"], height=h, color=PAL["crimson"], alpha=0.86,
              edgecolor=PAL["ink"], lw=0.5, capsize=2, label="KMT2A-r (102)")
    axD2.barh(yd2 + h/2, sr["NonKMT2A_mean_delta"], xerr=sr["NonKMT2A_se"], height=h, color="#94A3B8", alpha=0.82,
              edgecolor=PAL["ink"], lw=0.5, capsize=2, label="Non-KMT2A (246)")
    axD2.axvline(0, color=PAL["ink"], lw=0.85)
    axD2.set_yticks(yd2)
    axD2.set_yticklabels(rel_lbls, fontsize=7.1, fontweight="bold")
    axD2.invert_yaxis()
    axD2.set_xlim(-0.62, 0.58)
    axD2.set_xlabel("Relapse − Diagnosis Δ (SD)", fontsize=7.7)
    axD2.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.4, loc="lower left")
    axD2.grid(axis="x", ls=":", alpha=0.45)
    panel_badge(axD2, "D2", "Paired Relapse Remodeling", pad=8, fontsize=8.8)

    for ext in ("png", "pdf"):
        p = MAN_FIG / f"Main_Fig1_Intrinsic_CARS1_Wiring_and_KMT2A_Enrichment.{ext}"
        fig.savefig(p, dpi=300)
    plt.close(fig)
    log_step("Saved Main_Fig1.")


# ============================================================================
# MAIN FIGURE 2: LEAK-FREE INITIAL-DIAGNOSIS DUAL-AXIS DRUG STRATIFICATION
# ============================================================================
def load_beat_venetoclax_points():
    """Recompute exact initial-diagnosis BEAT Venetoclax SAR points for Panel C2 scatter."""
    b_expr = pd.read_csv(CACHE / "BEAT_Mech2026_curated_expr.tsv.gz", sep="\t", index_col=0)
    b_clin = pd.read_excel(ZEROSTART / "01_raw" / "BEAT" / "clinical.xlsx")
    b_clin_m = b_clin[b_clin["dbgap_rnaseq_sample"].astype(str).isin(set(b_expr.columns))].drop_duplicates("dbgap_rnaseq_sample").copy()
    is_rel = (b_clin_m["isRelapse"].astype(str).str.lower() == "true") | (b_clin_m["diseaseStageAtSpecimenCollection"].astype(str).str.contains("relapse", case=False, na=False))
    base_ids = b_clin_m.loc[~is_rel, "dbgap_rnaseq_sample"].astype(str).tolist()
    eb = b_expr[base_ids].copy()
    # Harmonize CARS -> CARS1 if needed
    eb.index = ["CARS1" if g == "CARS" else g for g in eb.index]
    eb = eb[~eb.index.duplicated(keep="first")]
    zdf = pd.DataFrame({g: zscore(eb.loc[g]) for g in ["PSAT1", "PSPH", "BCL2A1", "BCL2", "AIFM2", "GPX4", "CARS1", "POR"] if g in eb.index})
    zdf["SAR"] = zscore((zdf["PSAT1"] - zdf["PSPH"] + zdf["BCL2A1"] - zdf["BCL2"]) / 4.0)
    zdf["FDS"] = zscore((zdf["AIFM2"] - zdf["GPX4"] + zdf["CARS1"] + zdf["POR"]) / 4.0)
    zdf["DualAxis"] = zscore(0.5 * zdf["FDS"] + 0.5 * zdf["SAR"])
    zdf = zdf.reset_index().rename(columns={"index": "dbgap_rnaseq_sample"}).merge(b_clin_m, on="dbgap_rnaseq_sample", how="inner")
    zdf["is_KMT2A"] = (
        zdf["consensusAMLFusions"].astype(str).str.contains("KMT2A|MLL", case=False, na=False)
        | zdf["karyotype"].astype(str).str.contains("11q23", case=False, na=False)
    )
    # Load raw BEAT drug_curve_fits.txt
    drug_p = ZEROSTART / "01_raw" / "BEAT" / "drug_curve_fits.txt"
    df_d = pd.read_csv(drug_p, sep="\t", usecols=["dbgap_rnaseq_sample", "inhibitor", "auc"])
    ven = df_d[df_d["inhibitor"].astype(str).str.strip().str.lower() == "venetoclax"].groupby("dbgap_rnaseq_sample", as_index=False)["auc"].mean()
    m = zdf.merge(ven, on="dbgap_rnaseq_sample", how="inner").dropna(subset=["SAR", "auc"])
    return m


def build_main_fig2():
    log_step("Building Main_Fig2_LeakFree_DualAxis_Drug_Stratification ...")
    apply_journal_rc()

    df_land = pd.read_csv(TABLES / "WP9_molecular_risk_landscape.tsv", sep="\t")
    df_drug = pd.read_csv(TABLES / "WP9_BEAT_baseline_drug_stratification.tsv", sep="\t")
    df_roc = pd.read_csv(TABLES / "WP9_BEAT_OOF_CV_drug_ROC.tsv", sep="\t")
    df_surv = pd.read_csv(TABLES / "WP9_leakfree_baseline_survival_benchmark.tsv", sep="\t")
    df_ven = load_beat_venetoclax_points()

    fig = plt.figure(figsize=(17.4, 11.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.05], width_ratios=[1.0, 1.06],
                           hspace=0.38, wspace=0.46, left=0.122, right=0.950, top=0.955, bottom=0.072)

    # --- Panel A: Molecular Landscape Across Adult (GSE6891) & Pediatric (TARGET) ---
    axA = fig.add_subplot(gs[0, 0])
    pick_land = [
        ("GSE6891_N537", "is_KMT2A=True", "Adult KMT2A-r (n=10)"),
        ("TARGET_N1116", "Subtype=KMT2A-r", "Ped. KMT2A-r (n=187)"),
        ("GSE6891_N537", "NPM1_mut=1", "Adult NPM1-mut (n=140)"),
        ("TARGET_N1116", "Risk=Standard", "Ped. Standard Risk (n=410)"),
        ("GSE6891_N537", "FLT3_ITD=1", "Adult FLT3-ITD (n=126)"),
        ("GSE6891_N537", "risk_group=poor", "Adult ELN Poor (n=93)"),
        ("GSE6891_N537", "EVI1_pos=1", "Adult EVI1+ (n=31)"),
        ("TARGET_N1116", "Subtype=Non-KMT2A", "Ped. Non-KMT2A (n=929)"),
        ("TARGET_N1116", "Risk=Low", "Ped. Low Risk (n=450)"),
        ("GSE6891_N537", "CEBPA_mut=1", "Adult CEBPA-mut (n=31)"),
    ]
    rows_l = []
    for coh, grp, lbl in pick_land:
        h = df_land[(df_land["cohort"] == coh) & (df_land["group"] == grp)]
        if len(h):
            rows_l.append({"lbl": lbl, "FDS": float(h["mean_FDS"].iloc[0]), "SAR": float(h["mean_SAR"].iloc[0]), "is_k": "KMT2A" in lbl})
    dl = pd.DataFrame(rows_l)
    ya = np.arange(len(dl))
    h = 0.36
    axA.barh(ya - h/2, dl["FDS"], height=h, color=PAL["teal"], alpha=0.88, edgecolor=PAL["ink"], lw=0.55, label="FDS (AIFM2−GPX4+CARS1+POR)")
    axA.barh(ya + h/2, dl["SAR"], height=h, color=PAL["purple"], alpha=0.85, edgecolor=PAL["ink"], lw=0.55, label="SAR (PSAT1−PSPH+BCL2A1−BCL2)")
    axA.axhspan(-0.48, 1.48, color="#FEE2E2", alpha=0.45, zorder=0)
    axA.axvline(0, color=PAL["ink"], lw=0.9)
    axA.set_yticks(ya)
    axA.set_yticklabels(dl["lbl"], fontsize=7.4, fontweight="bold")
    axA.invert_yaxis()
    axA.set_xlim(-0.72, 0.96)
    axA.set_xlabel("Baseline Axis Score (SD Relative to Cohort Mean)", fontsize=8.0)
    axA.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.7, loc="lower right")
    axA.grid(axis="x", ls=":", alpha=0.45)
    panel_badge(axA, "A", "Pre-Specified Dual-Axis Enrichment Across Adult & Pediatric AML")

    # --- Panel B: BEAT AML Baseline Ex Vivo Drug Stratification Matrix (N=219, Zero Leakage) ---
    axB = fig.add_subplot(gs[0, 1])
    drugs_b = ["Venetoclax", "Panobinostat", "GDC-0941", "AT7519", "Trametinib (GSK1120212)",
               "Selumetinib (AZD6244)", "BEZ235", "Quizartinib (AC220)", "Sorafenib", "Cytarabine", "Azacytidine"]
    drugs_blbl = ["Venetoclax (BCL2i, 164)", "Panobinostat (HDACi, 123)", "GDC-0941 (PI3Ki, 177)",
                  "AT7519 (CDKi, 185)", "Trametinib (MEKi, 206)", "Selumetinib (MEKi, 189)",
                  "BEZ235 (PI3K/mTOR, 186)", "Quizartinib (FLT3i, 189)", "Sorafenib (TKI, 204)",
                  "Cytarabine (Chemo, 143)", "Azacytidine (HMA, 159)"]
    preds_b = ["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "DualAxis_deconf"]
    preds_blbl = ["FS5\n(Old)", "CARS1", "FDS", "SAR", "Dual\nAxis", "Dual\n(6-Lin)"]
    mat_b = np.full((len(drugs_b), len(preds_b)), np.nan)
    mat_q = np.full((len(drugs_b), len(preds_b)), np.nan)
    mat_p = np.full((len(drugs_b), len(preds_b)), np.nan)
    for ri, dr in enumerate(drugs_b):
        for ci, pr in enumerate(preds_b):
            h = df_drug[(df_drug["drug"] == dr) & (df_drug["marker"] == pr)]
            if len(h):
                mat_b[ri, ci] = float(h["pearson_r_AUC_resist"].iloc[0])
                mat_q[ri, ci] = float(h["q_pearson_BH"].iloc[0])
                mat_p[ri, ci] = float(h["pearson_p"].iloc[0])
    imB = axB.imshow(mat_b, aspect="auto", cmap="RdBu_r", vmin=-0.62, vmax=0.62, interpolation="nearest")
    for ri in range(len(drugs_b)):
        for ci in range(len(preds_b)):
            rv, qv, pv = mat_b[ri, ci], mat_q[ri, ci], mat_p[ri, ci]
            if np.isfinite(rv):
                st = "***" if qv < 0.001 else ("**" if qv < 0.01 else ("*" if qv < 0.05 else ("†" if pv < 0.05 else "")))
                tc = "white" if abs(rv) > 0.36 else PAL["ink"]
                axB.text(ci, ri, f"{rv:+.2f}{st}", ha="center", va="center", fontsize=6.6, color=tc,
                         fontweight="bold" if (st and st != "†") else "normal")
    axB.axhline(0.5, color=PAL["ink"], lw=1.3, ls="--")
    axB.set_xticks(range(len(preds_b)))
    axB.set_xticklabels(preds_blbl, fontsize=7.3, fontweight="bold")
    axB.set_yticks(range(len(drugs_b)))
    axB.set_yticklabels(drugs_blbl, fontsize=7.1, fontweight="bold")
    cbB = fig.colorbar(imB, ax=axB, fraction=0.032, pad=0.025)
    cbB.set_label("r with Ex Vivo AUC (+Resist / −Sens)", fontsize=7.3)
    panel_badge(axB, "B", "BEAT AML Baseline Ex Vivo Drug Stratification (*q<0.05, ***q<0.001)")

    # --- Panel C: Split C1 (5-Fold OOF CV AUC) + C2 (KMT2A-r Venetoclax Scatter) ---
    sub_gsC = gs[1, 0].subgridspec(1, 2, width_ratios=[1.10, 1.0], wspace=0.36)
    axC1 = fig.add_subplot(sub_gsC[0, 0])
    dr_roc = ["Venetoclax", "Panobinostat", "AT7519", "BEZ235"]
    dr_rlbl = ["Venet.\nResist.", "Panob.\nSens.", "AT7519\nSens.", "BEZ235\nSens."]
    mods_c = [("Notebook_FS5", "FS5 (Old)", "#94A3B8"),
              ("WP9_FDS_only", "FDS", PAL["teal"]),
              ("WP9_SAR_only", "SAR", PAL["purple"]),
              ("WP9_DualAxis_FDS+SAR", "Dual-Axis", PAL["crimson"])]
    xc = np.arange(len(dr_roc))
    w = 0.19
    for mi, (mkey, mlbl, mcol) in enumerate(mods_c):
        vals = [float(df_roc[(df_roc["drug"] == d) & (df_roc["model"] == mkey)]["OOF_5fold_AUC"].iloc[0]) for d in dr_roc]
        bars = axC1.bar(xc + (mi - 1.5) * w, vals, width=w, color=mcol, edgecolor=PAL["ink"], lw=0.5, label=mlbl)
        for bi, v in enumerate(vals):
            if mi == 0 or (bi == 0 and mi == 2) or (bi == 1 and mi == 1) or (bi >= 2 and mi == 3):
                axC1.text(xc[bi] + (mi - 1.5) * w, v + 0.012, f"{v:.2f}", ha="center", va="bottom", fontsize=5.8, fontweight="bold")
    axC1.axhline(0.50, color=PAL["ink"], ls="--", lw=0.85)
    axC1.set_xticks(xc)
    axC1.set_xticklabels(dr_rlbl, fontsize=7.0, fontweight="bold")
    axC1.set_ylim(0.35, 0.90)
    axC1.set_ylabel("5-Fold Stratified OOF CV ROC AUC", fontsize=7.8)
    axC1.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.2, loc="upper right", ncol=2)
    axC1.grid(axis="y", ls=":", alpha=0.45)
    panel_badge(axC1, "C1", "Out-of-Fold Drug ROC", pad=8, fontsize=8.8)

    axC2 = fig.add_subplot(sub_gsC[0, 1])
    nk = df_ven[~df_ven["is_KMT2A"]]
    kk = df_ven[df_ven["is_KMT2A"]]
    axC2.scatter(nk["SAR"], nk["auc"], color="#94A3B8", s=24, alpha=0.62, edgecolor=PAL["ink"], lw=0.3, label=f"Non-KMT2A (n={len(nk)})")
    axC2.scatter(kk["SAR"], kk["auc"], color=PAL["crimson"], s=58, alpha=0.92, edgecolor=PAL["ink"], lw=0.75, zorder=5, label=f"KMT2A-r (n={len(kk)})")
    # Regression lines
    sl_a, ic_a = np.polyfit(df_ven["SAR"], df_ven["auc"], 1)
    xx = np.linspace(df_ven["SAR"].min(), df_ven["SAR"].max(), 40)
    axC2.plot(xx, sl_a * xx + ic_a, color=PAL["ink"], ls="--", lw=1.2)
    sl_k, ic_k = np.polyfit(kk["SAR"], kk["auc"], 1)
    xxk = np.linspace(kk["SAR"].min(), kk["SAR"].max(), 30)
    axC2.plot(xxk, sl_k * xxk + ic_k, color=PAL["crimson"], ls="-", lw=1.5)
    r_all, _ = stats.pearsonr(df_ven["SAR"], df_ven["auc"])
    r_k, p_k = stats.pearsonr(kk["SAR"], kk["auc"])
    axC2.text(0.04, 0.96, f"All AML: r={r_all:+.2f} (q=7.4e-17)\nKMT2A-r: r={r_k:+.2f} (P={p_k:.4f})",
              transform=axC2.transAxes, ha="left", va="top", fontsize=6.4, fontweight="bold", color=PAL["ink"],
              bbox=dict(boxstyle="round,pad=0.24", fc="#FFF1F2", ec="#FCA5A5", lw=0.8))
    axC2.set_xlabel("Baseline SAR Score (SD)", fontsize=7.8)
    axC2.set_ylabel("Ex Vivo Venetoclax AUC (+Resist)", fontsize=7.8)
    axC2.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.1, loc="lower right")
    axC2.grid(ls=":", alpha=0.45)
    panel_badge(axC2, "C2", "Venetoclax in KMT2A-r", pad=8, fontsize=8.8)

    # --- Panel D: Leak-Free Initial-Diagnosis Multivariable Survival Forest Plot ---
    axD = fig.add_subplot(gs[1, 1])
    pick_s = [
        ("TCGA_Init", "Non_APL", "OS_event", "z_CARS1", "TCGA Non-APL: z_CARS1 (118)"),
        ("TCGA_Init", "Non_APL", "OS_event", "DualAxis_deconf", "TCGA Non-APL: Dual 6-Lin (118)"),
        ("TCGA_Init", "Non_APL", "OS_event", "SAR_deconf", "TCGA Non-APL: SAR 6-Lin (118)"),
        ("TCGA_Init", "Non_APL", "OS_event", "FS5_z", "TCGA Non-APL: FS5 Old (118)"),
        ("TARGET_Init", "All_AML", "OS_event", "BCL2A1_minus_BCL2", "TARGET All: BCL2A1−BCL2 (941)"),
        ("TARGET_Init", "All_AML", "OS_event", "SAR", "TARGET All: SAR (941)"),
        ("TARGET_Init", "All_AML", "OS_event", "DualAxis", "TARGET All: DualAxis (941)"),
        ("TARGET_Init", "All_AML", "OS_event", "FS5_z", "TARGET All: FS5 Old (941)"),
        ("BEAT_Init", "All_AML", "OS_event", "z_CARS1", "BEAT Base: z_CARS1 (284)"),
        ("BEAT_Init", "All_AML", "OS_event", "DualAxis", "BEAT Base: DualAxis (284)"),
        ("TARGET_Init", "KMT2A_r", "OS_event", "DualAxis", "TARGET KMT2A: DualAxis (157)"),
        ("TARGET_Init", "KMT2A_r", "OS_event", "FS5_z", "TARGET KMT2A: FS5 Old (157)"),
    ]
    s_rows = []
    for coh, sub, ep, mk, lbl in pick_s:
        h = df_surv[(df_surv["cohort"] == coh) & (df_surv["subset"] == sub) & (df_surv["endpoint"] == ep) & (df_surv["marker"] == mk)]
        if len(h):
            r = h.iloc[0]
            s_rows.append({"lbl": lbl, "hr": float(r["multiv_HR"]), "lo": float(r["multiv_CI_low"]),
                           "hi": float(r["multiv_CI_high"]), "p": float(r["multiv_p"]), "dc": float(r["delta_C_index"]),
                           "is_old": mk == "FS5_z"})
    ds = pd.DataFrame(s_rows)
    yd = np.arange(len(ds))
    for yi, (_, row) in enumerate(ds.iterrows()):
        col = "#94A3B8" if row["is_old"] else (PAL["crimson"] if (row["p"] < 0.05 and row["hr"] > 1) else (PAL["navy"] if row["p"] < 0.05 else PAL["slate"]))
        axD.hlines(yi, row["lo"], row["hi"], color=col, lw=1.75)
        axD.scatter(row["hr"], yi, color=col, s=46 if row["p"] < 0.05 else 30, marker="D" if row["p"] < 0.05 else "o",
                    edgecolor="white", lw=0.5, zorder=5)
        p_txt = f"P={row['p']:.3f}" if row["p"] >= 0.001 else f"P={row['p']:.1e}"
        axD.text(row["hi"] + 0.04, yi, f"HR={row['hr']:.2f} ({p_txt}, ΔC={row['dc']:+.03f})",
                 va="center", ha="left", fontsize=6.5, fontweight="bold" if (row["p"] < 0.05 and not row["is_old"]) else "normal", color=col)
    axD.axvline(1.0, color=PAL["ink"], lw=0.95, ls="--")
    axD.axhline(3.5, color="#CBD5E1", lw=0.9)
    axD.axhline(7.5, color="#CBD5E1", lw=0.9)
    axD.axhline(9.5, color="#CBD5E1", lw=0.9)
    axD.set_yticks(yd)
    axD.set_yticklabels(ds["lbl"], fontsize=7.0, fontweight="bold")
    axD.invert_yaxis()
    axD.set_xlim(0.50, 2.75)
    axD.set_xlabel("Multivariable Cox Hazard Ratio per 1 SD (Adjusted for Clinical Risk & Age)", fontsize=7.9)
    axD.grid(axis="x", ls=":", alpha=0.45)
    panel_badge(axD, "D", "Leak-Free Baseline OS Benchmark (Confirming Role B Drug Stratifier)")

    for ext in ("png", "pdf"):
        p = MAN_FIG / f"Main_Fig2_LeakFree_DualAxis_Drug_Stratification.{ext}"
        fig.savefig(p, dpi=300)
    plt.close(fig)
    log_step("Saved Main_Fig2.")


# ============================================================================
# MAIN FIGURE 3: MULTI-KMT2A-r CCLE PROTEOMICS + CRISPR + GDSC1/2 VALIDATION
# ============================================================================
def build_main_fig3():
    log_step("Building Main_Fig3_MultiKMT2A_CCLE_Proteomics_CRISPR_GDSC ...")
    apply_journal_rc()

    prof = pd.read_csv(TABLES / "WP8_CCLE_CRISPR_GDSC_AML_cellline_profiles.tsv", sep="\t").set_index("clean_name")
    df_mp = pd.read_csv(TABLES / "WP8_CCLE_mRNA_vs_Protein_MS_concordance.tsv", sep="\t")
    df_gdsc = pd.read_csv(TABLES / "WP8_GDSC1_GDSC2_AML_drug_validation.tsv", sep="\t")
    core = prof[prof["is_core_AML"] == 1].copy()

    fig = plt.figure(figsize=(16.8, 11.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.10, 1.05], width_ratios=[1.22, 1.0],
                           hspace=0.36, wspace=0.34, left=0.092, right=0.952, top=0.955, bottom=0.070)

    # Panel A: Multi-KMT2A-r & Reference AML Cell-Line Atlas
    axA = fig.add_subplot(gs[0, 0])
    sel_cl = ["THP1", "NOMO1", "MOLM13", "MONOMAC1", "MONOMAC6", "MV411", "OCIAML2", "P31FUJ", "EOL1",
              "KASUMI1", "SKNO1", "ME1", "NB4", "TF1", "OCIAML3", "HL60", "U937"]
    sub_cl = prof.loc[[c for c in sel_cl if c in prof.index]].copy()
    cols_a = ["z_CARS1", "z_AIFM2", "z_GPX4", "FDS", "SAR",
              "bf_CARS1", "bf_GPX4", "bf_BCL2", "bf_MEN1", "bf_HDAC3",
              "ic50_Venetoclax", "ic50_Panobinostat", "ic50_Pictilisib"]
    col_lbls = ["CARS1\nmRNA", "AIFM2\nmRNA", "GPX4\nmRNA", "FDS\naxis", "SAR\naxis",
                "CARS1\nCRISPR", "GPX4\nCRISPR", "BCL2\nCRISPR", "MEN1\nCRISPR", "HDAC3\nCRISPR",
                "Venet.\nIC50", "Panob.\nIC50", "Pictil.\nIC50"]
    mat_a = sub_cl[cols_a].values.astype(float)
    mat_disp = np.full_like(mat_a, np.nan)
    mat_disp[:, :5] = np.clip(mat_a[:, :5], -2.2, 2.2) / 2.2
    mat_disp[:, 5:10] = np.clip(mat_a[:, 5:10], -8.0, 14.0) / 14.0
    for j in range(10, 13):
        v = mat_a[:, j]
        ok = np.isfinite(v)
        if ok.sum() >= 3:
            mat_disp[ok, j] = np.clip((v[ok] - np.nanmean(v)) / max(1e-6, np.nanstd(v)), -2.0, 2.0) / 2.0
    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad("#E2E8F0")
    axA.imshow(mat_disp, aspect="auto", cmap=cmap, vmin=-1.0, vmax=1.0, interpolation="nearest")
    for r in range(mat_a.shape[0]):
        for c in range(mat_a.shape[1]):
            v = mat_a[r, c]
            if pd.isna(v):
                axA.text(c, r, "—", ha="center", va="center", fontsize=6.0, color="#64748B")
            else:
                tc = "white" if abs(mat_disp[r, c]) > 0.56 else PAL["ink"]
                txt = f"{v:+.1f}" if c < 10 else f"{v:.1f}"
                fw = "bold" if (5 <= c < 10 and v >= 5.0) or (c < 5 and abs(v) >= 1.2) else "normal"
                axA.text(c, r, txt, ha="center", va="center", fontsize=5.8, color=tc, fontweight=fw)
    axA.axvline(4.5, color=PAL["ink"], lw=1.7)
    axA.axvline(9.5, color=PAL["ink"], lw=1.7)
    axA.axhline(int(sub_cl["is_KMT2A"].sum()) - 0.5, color=PAL["crimson"], lw=1.5, ls="--")
    ylabels_a = [f"{idx} ({row['subtype_group'].replace('KMT2A_', '')})" for idx, row in sub_cl.iterrows()]
    axA.set_xticks(range(len(col_lbls)))
    axA.set_xticklabels(col_lbls, fontsize=6.5)
    axA.set_yticks(range(len(ylabels_a)))
    axA.set_yticklabels(ylabels_a, fontsize=6.9, fontweight="bold")
    axA.text(2.0, -0.92, "CCLE RNA-seq (z)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=PAL["crimson"])
    axA.text(7.0, -0.92, "CRISPR scaled_BF (+ = Ess.)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=PAL["navy"])
    axA.text(11.0, -0.92, "GDSC LN_IC50", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=PAL["teal"])
    panel_badge(axA, "A", "Multi-KMT2A-r & Reference AML Cell Lines: RNA, CRISPR & Drug IC50", pad=22)

    # Panel B: B1 (CARS1 vs HDAC3 CRISPR) + B2 (CCLE Mass-Spec Protein Concordance)
    sub_gsB = gs[0, 1].subgridspec(1, 2, wspace=0.40)
    axB1 = fig.add_subplot(sub_gsB[0, 0])
    sub_b = core[["subtype_group", "is_KMT2A", "mrna_CARS1", "bf_HDAC3"]].dropna()
    sub_cols = {"KMT2A_t(9;11)": PAL["crimson"], "KMT2A_t(4;11)": "#EA580C", "KMT2A_t(6;11)": PAL["amber"],
                "KMT2A_t(10;11)": "#F59E0B", "KMT2A_PTD": "#B45309",
                "CBF_t(8;21)": PAL["navy"], "APL_M3": PAL["teal"], "Erythroid_AML": PAL["purple"]}
    lbl_off_b = {
        "THP1": (-30, 2), "NOMO1": (6, 2), "MOLM13": (6, -8), "MONOMAC1": (6, -8),
        "MV411": (6, 4), "OCIAML2": (-46, 4), "KASUMI1": (6, 3), "NB4": (6, 4),
        "TF1": (-24, 6), "OCIAML3": (-46, 5), "P31FUJ": (-38, 5), "EOL1": (6, -3),
    }
    for idx, row in sub_b.iterrows():
        col = sub_cols.get(row["subtype_group"], "#64748B")
        sz = 58 if (row["is_KMT2A"] == 1 or idx in ("KASUMI1", "TF1", "NB4")) else 34
        axB1.scatter(row["mrna_CARS1"], row["bf_HDAC3"], color=col, s=sz, alpha=0.90, edgecolor=PAL["ink"], lw=0.7, zorder=4)
        if idx in lbl_off_b:
            dx, dy = lbl_off_b[idx]
            axB1.annotate(idx, (row["mrna_CARS1"], row["bf_HDAC3"]), xytext=(dx, dy), textcoords="offset points", fontsize=6.1, fontweight="bold", color=PAL["ink"])
    r_b, p_b = stats.pearsonr(sub_b["mrna_CARS1"], sub_b["bf_HDAC3"])
    sl, ic = np.polyfit(sub_b["mrna_CARS1"], sub_b["bf_HDAC3"], 1)
    xx = np.linspace(sub_b["mrna_CARS1"].min() - 0.12, sub_b["mrna_CARS1"].max() + 0.12, 40)
    axB1.plot(xx, sl * xx + ic, color=PAL["slate"], ls="--", lw=1.2)
    axB1.set_xlim(sub_b["mrna_CARS1"].min() - 0.22, sub_b["mrna_CARS1"].max() + 0.44)
    axB1.set_ylim(0.0, 19.8)
    axB1.text(0.97, 0.03, "CARS1 TMT Protein vs KO (N=10):\n• HDAC3: r=+0.73 (P=0.016)\n• MTOR:  r=+0.75 (P=0.012)\n• DOT1L: r=+0.83 (P=0.0027)",
              transform=axB1.transAxes, ha="right", va="bottom", fontsize=5.9, color=PAL["ink"],
              bbox=dict(boxstyle="round,pad=0.24", fc="#FEF2F2", ec="#FCA5A5", lw=0.8))
    axB1.set_xlabel("CARS1 Expression log2(RPKM+1)", fontsize=7.6)
    axB1.set_ylabel("HDAC3 CRISPR scaled_BF", fontsize=7.6)
    panel_badge(axB1, "B1", f"CARS1 Tracks HDAC3 KO (r={r_b:+.2f})", pad=8, fontsize=8.4)
    axB1.grid(ls=":", alpha=0.45)

    axB2 = fig.add_subplot(sub_gsB[0, 1])
    mp_show = df_mp[df_mp["gene"].isin(["AIFM2", "GPX4", "CARS1", "POR", "PSAT1", "PSPH", "PHGDH", "BCL2", "ACSL4", "CBS", "SLC7A11", "TFRC", "FTH1"])].sort_values("spearman_rho", ascending=True)
    y2 = np.arange(len(mp_show))
    cols2 = [PAL["crimson"] if g in ("AIFM2", "GPX4", "CARS1", "POR") else (PAL["purple"] if g in ("PSAT1", "PSPH", "BCL2") else PAL["navy"]) for g in mp_show["gene"]]
    axB2.barh(y2, mp_show["spearman_rho"], color=cols2, alpha=0.86, edgecolor=PAL["ink"], lw=0.55, height=0.62)
    axB2.axvline(0, color=PAL["ink"], lw=0.8)
    for yi, (_, row) in enumerate(mp_show.iterrows()):
        v = row["spearman_rho"]
        st = "**" if row["spearman_p"] < 0.01 else ("*" if row["spearman_p"] < 0.05 else "")
        axB2.text(v + (0.03 if v >= 0 else -0.03), yi, f"{v:+.2f}{st}", va="center", ha="left" if v >= 0 else "right", fontsize=6.3, fontweight="bold" if st else "normal")
    axB2.set_yticks(y2)
    axB2.set_yticklabels(mp_show["gene"], fontsize=7.0, fontweight="bold")
    axB2.set_xlim(-0.25, 1.15)
    axB2.set_xlabel("mRNA vs TMT Protein ρ (N=14–15)", fontsize=7.5)
    panel_badge(axB2, "B2", "CCLE Mass-Spec Protein", pad=8, fontsize=8.4)
    axB2.grid(axis="x", ls=":", alpha=0.45)

    # Panel C: CRISPR Dependency Spectrum
    axC = fig.add_subplot(gs[1, 0])
    crp_show = ["RPL11", "CARS1", "HDAC3", "MCL1", "GPX4", "MTOR", "BCL2", "MEN1", "KMT2A", "PSAT1", "AIFM2", "CBS", "SLC7A11"]
    yc = np.arange(len(crp_show))
    for yi, g in enumerate(crp_show):
        v_all = core[f"bf_{g}"].dropna().values
        v_k = core.loc[core["is_KMT2A"] == 1, f"bf_{g}"].dropna().values
        med = float(np.median(v_all))
        col_b = "#991B1B" if g in ("RPL11", "CARS1") else (PAL["amber"] if med > 0 else PAL["navy"])
        axC.barh(yi, med, height=0.56, color=col_b, alpha=0.28, edgecolor=col_b, lw=1.1)
        axC.scatter(v_all, np.full(len(v_all), yi) + np.random.default_rng(yi + 10).uniform(-0.15, 0.15, len(v_all)),
                    color="#64748B", s=18, alpha=0.60, zorder=3, label="Non-KMT2A AML" if yi == 0 else None)
        if len(v_k):
            axC.scatter(v_k, np.full(len(v_k), yi) + np.random.default_rng(yi + 77).uniform(-0.13, 0.13, len(v_k)),
                        color=PAL["crimson"], edgecolor=PAL["ink"], lw=0.5, s=36, zorder=5, label="KMT2A-r AML" if yi == 0 else None)
    axC.axvline(0.0, color=PAL["crimson"], ls="--", lw=1.1, label="5% FDR Essentiality (BF > 0)")
    axC.set_yticks(yc)
    axC.set_yticklabels(crp_show, fontsize=7.5, fontweight="bold")
    axC.invert_yaxis()
    axC.set_xlabel("Sanger v2 + Broad 21Q2 CRISPR Scaled Bayes Factor (+ = Essential)", fontsize=7.9)
    axC.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.9, loc="lower right")
    axC.grid(axis="x", ls=":", alpha=0.45)
    panel_badge(axC, "C", "Genetic Dependency Spectrum: 100% Pan-Essential CARS1 vs Selective Targets")

    # Panel D: GDSC1/GDSC2 Real Measured Drug Screens
    axD = fig.add_subplot(gs[1, 1])
    want_d = ["Venetoclax", "Navitoclax", "AZD5991", "Panobinostat", "Vorinostat", "Belinostat",
              "AR-42", "Entinostat", "Pictilisib", "Dactolisib", "AT-7519", "Dinaciclib",
              "JQ1", "Cytarabine", "Doxorubicin", "Sorafenib", "Bortezomib"]
    avail_d = [d for d in want_d if d in set(df_gdsc["drug_name"])]
    preds_d = ["FS5_z", "z_CARS1", "FDS", "SAR", "DualAxis", "AIFM2_minus_GPX4"]
    pred_lbl = ["FS5\n(Old)", "CARS1", "FDS", "SAR", "Dual\nAxis", "AIFM2\n−GPX4"]
    mat_d = np.full((len(avail_d), len(preds_d)), np.nan)
    mat_p = np.full((len(avail_d), len(preds_d)), np.nan)
    y_lbls_d = []
    for ri, dnm in enumerate(avail_d):
        sub_row = df_gdsc[df_gdsc["drug_name"] == dnm]
        cls_tag = sub_row["drug_class"].iloc[0]
        n_aml = int(sub_row["N_core_AML"].iloc[0])
        y_lbls_d.append(f"{dnm} ({cls_tag}, {n_aml})")
        for ci, pr in enumerate(preds_d):
            h = sub_row[sub_row["predictor"] == pr]
            if len(h):
                mat_d[ri, ci] = float(h["pearson_r_LNIC50"].iloc[0])
                mat_p[ri, ci] = float(h["pearson_p_LNIC50"].iloc[0])
    imD = axD.imshow(mat_d, aspect="auto", cmap="RdBu_r", vmin=-0.65, vmax=0.65, interpolation="nearest")
    for ri in range(len(avail_d)):
        for ci in range(len(preds_d)):
            rv, pv = mat_d[ri, ci], mat_p[ri, ci]
            if pd.notna(rv):
                st = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
                tc = "white" if abs(rv) > 0.40 else PAL["ink"]
                axD.text(ci, ri, f"{rv:+.2f}{st}", ha="center", va="center", fontsize=6.3, color=tc, fontweight="bold" if st else "normal")
    axD.set_xticks(range(len(preds_d)))
    axD.set_xticklabels(pred_lbl, fontsize=7.1, fontweight="bold")
    axD.set_yticks(range(len(avail_d)))
    axD.set_yticklabels(y_lbls_d, fontsize=6.7, fontweight="bold")
    cbD = fig.colorbar(imD, ax=axD, fraction=0.032, pad=0.025)
    cbD.set_label("r with LN_IC50 (+Res / −Sens)", fontsize=7.2)
    panel_badge(axD, "D", "GDSC1/GDSC2 Real AML Drug Screens (*P<0.05, **P<0.01)")

    for ext in ("png", "pdf"):
        p = MAN_FIG / f"Main_Fig3_MultiKMT2A_CCLE_Proteomics_CRISPR_GDSC.{ext}"
        fig.savefig(p, dpi=300)
    plt.close(fig)
    log_step("Saved Main_Fig3.")


if __name__ == "__main__":
    build_main_fig1()
    build_main_fig2()
    build_main_fig3()
    log_step("=== Main Figures 1-3 Built Cleanly! ===")
