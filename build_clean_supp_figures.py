r"""Generate clean, publication-grade Supplementary Figures S1-S6 with ZERO internal WP task codes.

Saves to: G:\AML-CARS1\results\antigravity_analysis\manuscript\supp_figures\Supp_Fig_S1..S6.{png,pdf}
Leaves original results/antigravity_analysis/figures/ untouched.
Polite single-threaded BELOW_NORMAL execution.
"""
import io
import sys
import warnings
warnings.filterwarnings("ignore")

sys.path.insert(0, r"G:\AML-CARS1\results\antigravity_analysis\scripts")
from utils_common import set_polite_priority, log_step, ROOT, OUT_ROOT, TABLES
set_polite_priority()

import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader
from scipy.optimize import linear_sum_assignment
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.patches as patches

SUPP_FIG_DIR = OUT_ROOT / "manuscript" / "supp_figures"
SUPP_FIG_DIR.mkdir(parents=True, exist_ok=True)
WB_ROOT = ROOT / "CARS&铁死亡 笔记本电脑" / "二阶段qPCR结果" / "WB图" / "WB图"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
})


def save_supp(fig, stem):
    fig.savefig(SUPP_FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(SUPP_FIG_DIR / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    log_step(f"  Saved clean {stem}.png/.pdf")


def star_from_q(q):
    if not np.isfinite(q):
        return ""
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return ""


# ============================================================================
# S1: Simpson's Paradox & Hierarchical Lineage Deconfounding
# ============================================================================
def build_s1():
    lin_c = pd.read_csv(TABLES / "WP1_CARS1_vs_6lineage_correlations.tsv", sep="\t")
    syn = pd.read_csv(TABLES / "WP1_intrinsic_vs_lineage_synthesis.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 6.3), gridspec_kw={"width_ratios": [1.0, 1.35, 1.25]})

    ax = axes[0]
    states = ["HSC-like", "Progenitor-like", "GMP-like", "Promono-like", "Monocyte-like", "cDC-like", "RIBOSOME_6", "PROLIFERATION_9"]
    s_disp = ["HSC-like", "Progenitor-like", "GMP-like", "Promono-like", "Monocyte-like", "cDC-like", "Ribosome (6-gene)", "Proliferation (9-gene)"]
    cohorts = ["TARGET_1116", "TARGET_primaryBM_overlap", "BEAT", "GSE17855"]
    clabels = ["TARGET\n(N=1,116)", "TARGET BM\n(N=117)", "BEAT AML\n(N=279)", "GSE17855\n(N=218)"]
    mat = lin_c.pivot(index="lineage_state", columns="cohort", values="spearman_rho_CARS1").reindex(index=states, columns=cohorts)
    qmat = lin_c.pivot(index="lineage_state", columns="cohort", values="q").reindex(index=states, columns=cohorts)
    im = ax.imshow(mat.values, cmap="RdBu_r", vmin=-0.55, vmax=0.55, aspect="auto")
    ax.set_xticks(range(len(cohorts))); ax.set_xticklabels(clabels, fontsize=8)
    ax.set_yticks(range(len(states))); ax.set_yticklabels(s_disp, fontsize=8.5)
    for i in range(len(states)):
        for j in range(len(cohorts)):
            v = mat.values[i, j]; q = qmat.values[i, j]
            star = star_from_q(q)
            txt_col = "white" if abs(v) > 0.32 else "black"
            ax.text(j, i, f"{v:+.2f}\n{star}", ha="center", va="center", fontsize=7.5, color=txt_col, fontweight="bold" if star else "normal")
    ax.axhline(5.5, color="black", lw=1.2, ls="--")
    ax.set_title("A. Bulk CARS1 vs. AML Cell-State Hierarchy")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Spearman ρ")

    ax = axes[1]
    focus = [
        "TRIB3", "MTHFD2", "PSAT1", "PHGDH", "POR", "SHMT2", "GOT1", "AIFM2", "SLC7A11",
        "NCF1", "GPX4", "RPL7", "RPS6", "RPS3", "RPLP0", "PSPH"
    ]
    sub = syn.set_index("target").reindex(focus)
    y_pos = np.arange(len(focus))[::-1]
    ax.axvline(0, color="#555555", lw=1.0, ls="--")
    ax.axhline(6.5, color="#888888", lw=0.9, ls=":")
    for g, y in zip(focus, y_pos):
        row = sub.loc[g]
        b0, b1 = row["T1116_L0"], row["T1116_L1_6lin"]
        if np.isfinite(b0) and np.isfinite(b1):
            ax.plot([b0, b1], [y + 0.16, y + 0.16], color="#1f77b4", lw=1.6, alpha=0.85)
            ax.scatter(b0, y + 0.16, color="white", edgecolor="#1f77b4", s=32, lw=1.3, zorder=3)
            ax.scatter(b1, y + 0.16, color="#1f77b4", s=40, zorder=4)
        b0b, b1b = row["BEAT_L0"], row["BEAT_L1_6lin"]
        if np.isfinite(b0b) and np.isfinite(b1b):
            ax.plot([b0b, b1b], [y - 0.16, y - 0.16], color="#d62728", lw=1.6, alpha=0.85)
            ax.scatter(b0b, y - 0.16, color="white", edgecolor="#d62728", s=32, lw=1.3, zorder=3)
            ax.scatter(b1b, y - 0.16, color="#d62728", s=40, zorder=4)
    ax.set_yticks(y_pos); ax.set_yticklabels(focus, fontsize=8.5)
    ax.set_xlabel("Standardized β (SD target per SD CARS1)")
    ax.set_title("B. Lineage Deconfounding Shift (Unadjusted ○ → +6-Lineage ●)")
    ax.text(-0.37, 13.8, "Cell-Intrinsic Axis\n(Retained / Unmasked)", fontsize=8.2, color="#0b5345", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#e8f8f5", edgecolor="#148f77", alpha=0.85))
    ax.text(0.14, 3.6, "Lineage Confounded\n(Collapses to ~0)", fontsize=8.2, color="#78281f", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#fdedec", edgecolor="#c0392b", alpha=0.85))
    h1 = plt.Line2D([], [], color="#1f77b4", marker="o", ms=5, label="TARGET (N=1,116)")
    h2 = plt.Line2D([], [], color="#d62728", marker="o", ms=5, label="BEAT AML (N=286)")
    h3 = plt.Line2D([], [], color="gray", marker="o", mfc="white", ms=5, ls="none", label="L0 Unadjusted")
    h4 = plt.Line2D([], [], color="gray", marker="o", mfc="gray", ms=5, ls="none", label="L1 +6-Lineage")
    ax.legend(handles=[h1, h2, h3, h4], loc="lower right", fontsize=7.5, frameon=True)

    ax = axes[2]
    sc_cols = ["sc_HSC_rho", "sc_Prog_rho", "sc_GMP_rho", "sc_Mono_rho"]
    sc_labels = ["HSC\n(N=23)", "Progenitor\n(N=25)", "GMP\n(N=25)", "Monocytes\n(N=22)"]
    sc_mat = sub[sc_cols].values
    im2 = ax.imshow(sc_mat, cmap="RdBu_r", vmin=-0.75, vmax=0.75, aspect="auto")
    ax.set_xticks(range(4)); ax.set_xticklabels(sc_labels, fontsize=8)
    ax.set_yticks(range(len(focus))); ax.set_yticklabels([""] * len(focus))
    sc_all = pd.read_csv(TABLES / "WP1_scRNA_within_state_covariation.tsv", sep="\t")
    sc20 = sc_all[sc_all["min_cells"] == 20]
    p_piv = sc20.pivot(index="target", columns="state", values="P_partial").reindex(index=focus, columns=["HSC", "Progenitor", "GMP", "Monocytes"])
    for i in range(len(focus)):
        for j in range(4):
            v = sc_mat[i, j]; pv = p_piv.values[i, j]
            if np.isfinite(v):
                st = "**" if (np.isfinite(pv) and pv < 0.01) else ("*" if (np.isfinite(pv) and pv < 0.05) else "")
                tc = "white" if abs(v) > 0.42 else "black"
                ax.text(j, i, f"{v:+.2f}{st}", ha="center", va="center", fontsize=7.8, color=tc, fontweight="bold" if st else "normal")
    ax.axhline(8.5, color="black", lw=1.2, ls="--")
    ax.set_title("C. GSE235063 scRNA Within-State Partial ρ\n(Matched Malignant States, Adj. Age & Tissue)")
    plt.colorbar(im2, ax=ax, fraction=0.046, pad=0.04, label="Partial Spearman ρ")

    fig.suptitle("Supplementary Figure S1. Hierarchical Lineage Deconvolution Resolves Simpson's Paradox in Bulk CARS1 Associations",
                 fontsize=11.5, fontweight="bold", y=1.02, color="#0F2942")
    plt.tight_layout()
    save_supp(fig, "Supp_Fig_S1")


# ============================================================================
# S2: Non-Canonical Axes, 21-AARS Specificity & Perturbation Triangulation
# ============================================================================
def build_s2():
    nc = pd.read_csv(TABLES / "WP2_noncanonical_axes.tsv", sep="\t")
    aa = pd.read_csv(TABLES / "WP2_21AARS_specificity_all.tsv", sep="\t")
    tri = pd.read_csv(TABLES / "WP2_perturbation_triangulation.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(17.0, 6.2), gridspec_kw={"width_ratios": [1.15, 1.15, 1.2]})

    ax = axes[0]
    feats = [
        "PERSULFIDE_SULFUR_MODULE", "SUOX", "SQOR", "MPST", "TST", "CARS2",
        "POR", "CYB5R1", "AIFM2", "NFE2L2", "POR_minus_GPX4", "AIFM2_minus_DHODH",
        "PSAT1_minus_PSPH", "MTHFD2_minus_PSPH", "AMPK_AUTOPHAGY_CORE", "PSTK"
    ]
    f_disp = [
        "Persulfide/Sulfur Module", "SUOX", "SQOR", "MPST", "TST", "CARS2",
        "POR", "CYB5R1", "AIFM2 (FSP1)", "NFE2L2", "POR − GPX4", "AIFM2 − DHODH",
        "PSAT1 − PSPH", "MTHFD2 − PSPH", "AMPK/Autophagy Core", "PSTK"
    ]
    ncl = nc[nc["model"] == "plus_6lineage"]
    cohs = ["TARGET_1116", "BEAT", "GSE17855"]
    mat = ncl.pivot_table(index="feature", columns="cohort", values="beta").reindex(index=feats, columns=cohs)
    qmat = ncl.pivot_table(index="feature", columns="cohort", values="q").reindex(index=feats, columns=cohs)
    im = ax.imshow(mat.values, cmap="RdBu_r", vmin=-0.45, vmax=0.45, aspect="auto")
    ax.set_xticks(range(3)); ax.set_xticklabels(["TARGET\n(N=1,116)", "BEAT AML\n(N=286)", "GSE17855\n(N=218)"], fontsize=8.5)
    ax.set_yticks(range(len(feats))); ax.set_yticklabels(f_disp, fontsize=8)
    for i in range(len(feats)):
        for j in range(3):
            v = mat.values[i, j]; q = qmat.values[i, j]
            if np.isfinite(v):
                st = star_from_q(q)
                tc = "white" if abs(v) > 0.28 else "black"
                ax.text(j, i, f"{v:+.2f}{st}", ha="center", va="center", fontsize=7.5, color=tc, fontweight="bold" if st else "normal")
    for sep in [5.5, 11.5, 13.5]:
        ax.axhline(sep, color="black", lw=0.9, ls="--")
    ax.set_title("A. Non-Canonical Metabolic Axes (6-Lineage Adj. β)")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Adjusted β")

    ax = axes[1]
    aa_clean = aa[~aa["aars"].str.contains("adj_other19")].copy()
    core3 = aa_clean[aa_clean["endpoint"].isin(["PSAT1", "POR", "MTHFD2"]) & aa_clean["cohort"].isin(["TARGET_1116", "BEAT"])]
    piv_c = core3.groupby(["cohort", "aars"])["beta_6lin_prolif"].mean().unstack("cohort").dropna()
    ax.axhline(0, color="#888", lw=0.8, ls="--"); ax.axvline(0, color="#888", lw=0.8, ls="--")
    for gene, row in piv_c.iterrows():
        is_cars1 = (gene == "CARS1")
        is_cars2 = (gene == "CARS2")
        col = "#d62728" if is_cars1 else ("#7f8c8d" if is_cars2 else "#2c3e50")
        sz = 110 if is_cars1 else (60 if is_cars2 else 36)
        mk = "*" if is_cars1 else ("D" if is_cars2 else "o")
        ax.scatter(row["TARGET_1116"], row["BEAT"], color=col, s=sz, marker=mk, zorder=5 if is_cars1 else 3)
        if is_cars1 or is_cars2 or row["TARGET_1116"] > 0.16 or row["BEAT"] > 0.16 or row["TARGET_1116"] < -0.10:
            dx, dy = 0.008, (-0.018 if gene == "SARS1" else 0.008)
            ax.text(row["TARGET_1116"] + dx, row["BEAT"] + dy, gene, fontsize=8 if not is_cars1 else 9.5,
                    fontweight="bold" if is_cars1 else "normal", color=col)
    ax.set_xlabel("TARGET (N=1,116) Mean β across {PSAT1, POR, MTHFD2}\n(Adj. 6-Lineage + Proliferation)")
    ax.set_ylabel("BEAT AML (N=286) Mean β across {PSAT1, POR, MTHFD2}\n(Adj. 6-Lineage + Proliferation)")
    ax.set_title("B. 21-AARS Family Specificity (TARGET vs. BEAT AML)")

    ax = axes[2]
    tri["pat_mean_b"] = tri[["TARGET_6lin_beta", "BEAT_6lin_beta"]].mean(axis=1)
    tri["shATF4_mean"] = tri[["NOMO1_shATF4_1_log2FC", "NOMO1_shATF4_2_log2FC"]].mean(axis=1)
    rep = tri.dropna(subset=["pat_mean_b", "shATF4_mean"]).copy()
    ax.axhline(0, color="#888", lw=0.8, ls="--"); ax.axvline(0, color="#888", lw=0.8, ls="--")
    for _, r in rep.iterrows():
        kfc = r["K562_CARS1KD_log2FC"]
        col = "#c0392b" if (np.isfinite(kfc) and kfc < -0.25) else ("#2980b9" if (np.isfinite(kfc) and kfc > 0.25) else "#7f8c8d")
        ax.scatter(r["shATF4_mean"], r["pat_mean_b"], color=col, s=50, edgecolor="white", lw=0.6, zorder=4)
        if abs(r["pat_mean_b"]) > 0.12 or r["gene"] in ["PSAT1", "PHGDH", "MTHFD2", "TRIB3", "SLC7A11", "CHAC1", "PSPH", "CBS", "ASNS", "GOT1"]:
            dx, dy = 0.06, 0.006
            if r["gene"] == "SHMT2":
                dx, dy = -0.35, -0.022
            elif r["gene"] == "GOT1":
                dx, dy = 0.06, -0.014
            elif r["gene"] == "SLC7A11":
                dx, dy = 0.05, 0.010
            ax.text(r["shATF4_mean"] + dx, r["pat_mean_b"] + dy, r["gene"], fontsize=7.6, fontweight="bold")
    indep = tri[tri["shATF4_mean"].isna() & (tri["pat_mean_b"] > 0.13)].sort_values("pat_mean_b", ascending=False).head(8)
    note_txt = "ATF4-Independent\nCARS1+ Partners:\n" + "\n".join(f"• {r.gene}: β={r.pat_mean_b:+.2f}" for r in indep.itertuples())
    ax.text(0.97, 0.03, note_txt, transform=ax.transAxes, fontsize=7.3, va="bottom", ha="right",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#fef9e7", edgecolor="#b7950b", alpha=0.94))
    ax.set_xlabel("NOMO-1 shATF4 Mean log2FC (<0 = ATF4-Activated)")
    ax.set_ylabel("Mean Patient 6-Lineage-Adjusted β (TARGET & BEAT)")
    ax.set_title("C. Causal Knockdown Triangulation\n(Color = K562 shCARS1: Red ↓, Blue ↑, Gray ~0)")

    fig.suptitle("Supplementary Figure S2. Non-Canonical Persulfide/POR/Serine-1C Coupling, 21-AARS Specificity, and ATF4 Triangulation",
                 fontsize=11.3, fontweight="bold", y=1.02, color="#0F2942")
    plt.tight_layout()
    save_supp(fig, "Supp_Fig_S2")


# ============================================================================
# S3: BEAT AML 121-Drug Ex Vivo Pharmacogenomic Atlas
# ============================================================================
def build_s3():
    w4 = pd.read_csv(TABLES / "WP4_BEAT_121drug_summary_wide.tsv", sep="\t")
    cls = pd.read_csv(TABLES / "WP4_BEAT_drug_class_enrichment.tsv", sep="\t")
    mf = pd.read_csv(TABLES / "WP4_focused_drugs_multimarker_and_interactions.tsv", sep="\t")

    flt3_set = {"Gilteritinib", "Quizartinib (AC220)", "Crenolanib", "Midostaurin",
                "Sorafenib", "Sunitinib", "Cabozantinib", "Dovitinib (CHIR-258)",
                "Tivozanib (AV-951)", "Regorafenib (BAY 73-4506)", "Linifanib (ABT-869)", "KW-2449"}
    cdk_set = {"SNS-032 (BMS-387032)", "AT7519"}
    bcl2_set = {"Venetoclax", "ABT-737", "AT-101"}

    fig, axes = plt.subplots(1, 3, figsize=(17.0, 5.8), gridspec_kw={"width_ratios": [1.25, 1.1, 1.15]})

    ax = axes[0]
    ax.axhline(0, color="#888", lw=0.8, ls="--"); ax.axvline(0, color="#888", lw=0.8, ls="--")
    ax.plot([-0.3, 0.3], [-0.3, 0.3], color="#cccccc", lw=0.9, ls=":")
    for _, r in w4.iterrows():
        nm = r["inhibitor"]
        if nm in flt3_set:
            col, sz, z = "#c0392b", 62, 5
        elif nm in cdk_set:
            col, sz, z = "#8e44ad", 62, 5
        elif nm in bcl2_set:
            col, sz, z = "#2980b9", 68, 5
        else:
            col, sz, z = "#95a5a6", 24, 2
        ax.scatter(r["M1_beta"], r["M2_lin6_beta"], color=col, s=sz, alpha=0.85 if z > 2 else 0.5, edgecolor="white" if z > 2 else "none", lw=0.5, zorder=z)
    annots = ["Venetoclax", "Gilteritinib", "Tivozanib (AV-951)", "Cabozantinib", "Crenolanib",
              "Quizartinib (AC220)", "Sorafenib", "AT7519", "SNS-032 (BMS-387032)", "Panobinostat", "AZD1152-HQPA (AZD2811)"]
    offsets = {
        "Venetoclax": (0.010, -0.028), "Gilteritinib": (0.010, 0.006), "Tivozanib": (0.010, 0.008),
        "Cabozantinib": (0.010, 0.012), "AZD1152-HQPA": (-0.125, 0.014), "Quizartinib": (-0.105, -0.016),
        "Crenolanib": (0.012, -0.018), "Sorafenib": (-0.088, -0.022), "AT7519": (0.012, 0.006),
        "SNS-032": (0.012, -0.022), "Panobinostat": (0.010, -0.012),
    }
    for nm in annots:
        rr = w4[w4["inhibitor"] == nm]
        if len(rr):
            r = rr.iloc[0]
            short = nm.split(" (")[0]
            dx, dy = offsets.get(short, (0.008, 0.008))
            ax.text(r["M1_beta"] + dx, r["M2_lin6_beta"] + dy, short, fontsize=7.5,
                    fontweight="bold" if short in ("Venetoclax", "Gilteritinib", "AT7519") else "normal")
    ax.set_xlabel("Unadjusted Model β (+ = Higher Sensitivity per SD CARS1)")
    ax.set_ylabel("6-Lineage-Adjusted Model β")
    ax.set_title("A. Unbiased 121-Drug Atlas: Lineage Shift\n(CDK/HDAC/FLT3 Sensitivity vs. BCL2 Resistance)")
    handles = [
        plt.Line2D([], [], color="#c0392b", marker="o", ls="none", ms=6, label="FLT3 / Type-III RTK (n=12)"),
        plt.Line2D([], [], color="#8e44ad", marker="o", ls="none", ms=6, label="CDK7/9 (SNS-032, AT7519)"),
        plt.Line2D([], [], color="#2980b9", marker="o", ls="none", ms=6, label="BCL2 family (Venetoclax)"),
        plt.Line2D([], [], color="#95a5a6", marker="o", ls="none", ms=5, label="Other 104 compounds"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=7.5)

    ax = axes[1]
    mods = ["M1_beta", "M2_lin6_beta", "M3_mut_beta", "M4_AARS_beta"]
    mlabels = ["Unadjusted", "+6-Lineage", "+Mutations", "+Other 19 AARS"]
    ax.axhline(0, color="black", lw=0.9, ls="--")
    for i, mcol in enumerate(mods):
        v_in = w4.loc[w4["inhibitor"].isin(flt3_set), mcol].dropna().values
        v_out = w4.loc[~w4["inhibitor"].isin(flt3_set), mcol].dropna().values
        ax.boxplot(v_out, positions=[i - 0.16], widths=0.25, patch_artist=True, showfliers=False,
                   boxprops=dict(facecolor="#d5dbdb", edgecolor="#566573"), medianprops=dict(color="black"))
        ax.boxplot(v_in, positions=[i + 0.16], widths=0.25, patch_artist=True, showfliers=False,
                   boxprops=dict(facecolor="#f5b7b1", edgecolor="#c0392b"), medianprops=dict(color="#922b21", lw=1.8))
        rng_j = np.random.default_rng(42 + i)
        ax.scatter(np.full(len(v_in), i + 0.16) + rng_j.uniform(-0.06, 0.06, len(v_in)), v_in,
                   color="#c0392b", s=18, zorder=5, alpha=0.85)
        qrow = cls[(cls["drug_class"] == "FLT3_TypeIII_RTK") & (cls["model"] == mcol)]
        if len(qrow):
            qv = qrow.iloc[0]["q"]
            qtxt = "q<1e-4" if qv < 1e-4 else f"q={qv:.3f}"
            ax.text(i, 0.295, qtxt, ha="center", va="bottom", fontsize=8,
                    fontweight="bold" if qv < 0.05 else "normal", color="#922b21" if qv < 0.05 else "#555")
    ax.set_xticks(range(4)); ax.set_xticklabels(mlabels, fontsize=8.2)
    ax.set_ylim(-0.22, 0.34)
    ax.set_ylabel("Sensitivity β per SD CARS1")
    ax.set_title("B. RTK/FLT3 Class Enrichment (n=12)\nAcross Progressive Deconfounding")
    p_in = mpatches.Patch(facecolor="#f5b7b1", edgecolor="#c0392b", label="FLT3/RTK class (n=12)")
    p_out = mpatches.Patch(facecolor="#d5dbdb", edgecolor="#566573", label="Other 109 compounds")
    ax.legend(handles=[p_in, p_out], loc="lower left", fontsize=7.8)

    ax = axes[2]
    mf3 = mf[mf["model"] == "M3_lin3_mut"]
    avail_d = set(mf3["inhibitor"])
    show_drugs = [d for d in [
        "Gilteritinib", "Crenolanib", "Quizartinib (AC220)", "Sorafenib", "Midostaurin",
        "AT7519", "AZD1152-HQPA (AZD2811)", "17-AAG (Tanespimycin)",
        "Trametinib (GSK1120212)", "Venetoclax", "Azacytidine", "Cytarabine"
    ] if d in avail_d]
    show_mk = ["CARS1", "PSAT1", "POR", "AIFM2", "GPX4", "AIFM2_minus_GPX4", "RIBOSOME_6"]
    m_b = mf3.pivot(index="inhibitor", columns="marker", values="beta").reindex(index=show_drugs, columns=show_mk)
    m_p = mf3.pivot(index="inhibitor", columns="marker", values="P").reindex(index=show_drugs, columns=show_mk)
    m_q = mf3.pivot(index="inhibitor", columns="marker", values="q").reindex(index=show_drugs, columns=show_mk)
    im = ax.imshow(m_b.values, cmap="RdBu_r", vmin=-0.32, vmax=0.32, aspect="auto")
    ax.set_xticks(range(len(show_mk)))
    ax.set_xticklabels(["CARS1", "PSAT1", "POR", "AIFM2", "GPX4", "AIFM2\n−GPX4", "Ribo6"], fontsize=7.8, rotation=25, ha="right")
    ax.set_yticks(range(len(show_drugs)))
    ax.set_yticklabels([d.split(" (")[0] for d in show_drugs], fontsize=8.2)
    for i in range(len(show_drugs)):
        for j in range(len(show_mk)):
            v = m_b.values[i, j]; pv = m_p.values[i, j]; qv = m_q.values[i, j]
            if np.isfinite(v):
                st = "#" if (np.isfinite(qv) and qv < 0.05) else ("*" if (np.isfinite(pv) and pv < 0.05) else "")
                tc = "white" if abs(v) > 0.20 else "black"
                ax.text(j, i, f"{v:+.2f}{st}", ha="center", va="center", fontsize=7.2, color=tc, fontweight="bold" if st else "normal")
    ax.set_title("C. Multimarker Drug Sensitivity (Lineage+Mut Adj.)\n(# q<0.05, * P<0.05; + = More Sensitive)")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Adjusted β")

    fig.suptitle("Supplementary Figure S3. BEAT AML 121-Drug Ex Vivo Pharmacogenomic Atlas Deconfounded for Lineage, Mutations, and AARS",
                 fontsize=11.3, fontweight="bold", y=1.02, color="#0F2942")
    plt.tight_layout()
    save_supp(fig, "Supp_Fig_S3")


# ============================================================================
# S4: Quantitative Role A vs Role B Decision Scorecard
# ============================================================================
def build_s4():
    sc_df = pd.read_csv(TABLES / "WP5_CARS1_target_potential_scorecard.tsv", sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2), gridspec_kw={"width_ratios": [1.0, 1.0]})
    for ax, (role, title, col_hi) in zip(axes, [
        ("Role_A_Direct_Inhibition_Target", "Role A: Direct Systemic Knockdown / Inhibition Target\nOverall Mean = 1.30 / 5.0  →  NO-GO (Canonical)", "#c0392b"),
        ("Role_B_Metabolic_Node_and_Stratifier", "Role B: Companion Metabolic Sensor & Vulnerability Stratifier\nOverall Mean = 4.10 / 5.0  →  GO (Precision Stratification)", "#1e8449"),
    ]):
        sub = sc_df[sc_df["target_role"] == role]
        y = np.arange(len(sub))[::-1]
        ax.barh(y, sub["score_0_to_5"], color=[
            "#1e8449" if s >= 4.0 else ("#2e86c1" if s >= 3.0 else ("#d68910" if s >= 2.0 else "#c0392b"))
            for s in sub["score_0_to_5"]
        ], height=0.58, edgecolor="black", lw=0.6)
        ax.set_xlim(0, 5.8)
        ax.axvline(3.0, color="#666", lw=0.9, ls="--")
        ax.set_yticks(y); ax.set_yticklabels(sub["dimension"], fontsize=8.8)
        for yi, (_, r) in zip(y, sub.iterrows()):
            ax.text(r["score_0_to_5"] + 0.12, yi, f"{r['score_0_to_5']:.1f}/5 ({r['verdict']})",
                    va="center", fontsize=8.2, fontweight="bold")
        ax.set_xlabel("Evidence Score (0 = Refuted/Blocked, 5 = Definitive Support)")
        ax.set_title(title, color=col_hi, fontsize=10.2)

    fig.suptitle("Supplementary Figure S4. Quantitative Multi-Dimensional Target De-Risking (Role A) vs. Stratification Biomarker (Role B) Scorecard",
                 fontsize=11.3, fontweight="bold", y=1.02, color="#0F2942")
    plt.tight_layout()
    save_supp(fig, "Supp_Fig_S4")


# ============================================================================
# S5: 15/15 Raw Linear TIFF Western Blot ROI Registration & 8-Lane Alignment
# ============================================================================
def _fast_locate(raw_arr, tmpl_arr, ds=4):
    H, W = raw_arr.shape
    th, tw = tmpl_arr.shape
    best_score = -1e9
    best_box = None
    raw_s = raw_arr[::ds, ::ds].astype(float)
    raw_s = (raw_s - raw_s.mean()) / (raw_s.std() + 1e-8)
    from numpy.fft import rfft2, irfft2
    for scale in np.linspace(0.92, 1.42, 12):
        nh = max(8, int(round(th * scale / ds)))
        nw = max(20, int(round(tw * scale / ds)))
        if nw * ds < 480 or nw * ds > 720:
            continue
        if nh >= raw_s.shape[0] - 2 or nw >= raw_s.shape[1] - 2:
            continue
        t_res = np.array(Image.fromarray(tmpl_arr.astype(np.float32)).resize((nw, nh), Image.BILINEAR), dtype=float)
        t_z = (t_res - t_res.mean()) / (t_res.std() + 1e-8)
        fh, fw = raw_s.shape[0] + nh - 1, raw_s.shape[1] + nw - 1
        ph = 1 << (fh - 1).bit_length()
        pw = 1 << (fw - 1).bit_length()
        cc = irfft2(rfft2(raw_s, (ph, pw)) * rfft2(t_z[::-1, ::-1], (ph, pw)), (ph, pw))
        valid = cc[nh - 1 : raw_s.shape[0], nw - 1 : raw_s.shape[1]]
        cs1 = np.pad(raw_s, ((1, 0), (1, 0))).cumsum(0).cumsum(1)
        cs2 = np.pad(raw_s ** 2, ((1, 0), (1, 0))).cumsum(0).cumsum(1)
        s1 = cs1[nh:, nw:] - cs1[:-nh, nw:] - cs1[nh:, :-nw] + cs1[:-nh, :-nw]
        s2 = cs2[nh:, nw:] - cs2[:-nh, nw:] - cs2[nh:, :-nw] + cs2[:-nh, :-nw]
        n_pix = nh * nw
        var = np.maximum(s2 - (s1 ** 2) / n_pix, 1e-6)
        ncc = valid / (np.sqrt(var) * np.sqrt(n_pix))
        idx = np.unravel_index(np.argmax(ncc), ncc.shape)
        sc = float(ncc[idx])
        if sc > best_score:
            best_score = sc
            y0 = int(idx[0] * ds)
            x0 = int(idx[1] * ds)
            y1 = min(H, y0 + int(round(th * scale)))
            x1 = min(W, x0 + int(round(tw * scale)))
            best_box = (y0, y1, x0, x1)
    return best_box, best_score


def build_s5():
    reader = PdfReader(str(WB_ROOT / "Figures-WB.pdf"))
    page = reader.pages[0]
    pdf_strips = [(idx, imf.name, 255.0 - np.array(Image.open(io.BytesIO(imf.data)).convert("L"), dtype=float))
                  for idx, imf in enumerate(page.images)]
    raw_specs = [
        ("THP-1", "ATF4", WB_ROOT / "THP1" / "20260330-1-ATF4-1.tif"),
        ("THP-1", "CBS",  WB_ROOT / "THP1" / "20260330-1-CBS.tif"),
        ("THP-1", "GPX4", WB_ROOT / "THP1" / "20260330-1-GPX4.tif"),
        ("THP-1", "CARS1", WB_ROOT / "THP1" / "20260330-1-CARS-1.tif"),
        ("THP-1", "GAPDH", WB_ROOT / "THP1" / "20260330-1-GAP-1.tif"),
        ("THP-1/DR", "ATF4", WB_ROOT / "THP1耐药" / "20260409-ATF4-1-.tif"),
        ("THP-1/DR", "CBS",  WB_ROOT / "THP1耐药" / "20260409-CBS-1-.tif"),
        ("THP-1/DR", "GPX4", WB_ROOT / "THP1耐药" / "20260423-gpx4-1-.tif"),
        ("THP-1/DR", "CARS1", WB_ROOT / "THP1耐药" / "20260409-2-CARS-2.tif"),
        ("THP-1/DR", "GAPDH", WB_ROOT / "THP1耐药" / "20260409-2-GAP-2.tif"),
        ("PBMC", "ATF4", WB_ROOT / "PBMC" / "20260419-ATF4-2-.tif"),
        ("PBMC", "CBS",  WB_ROOT / "PBMC" / "20260419-CBS-2-.tif"),
        ("PBMC", "GPX4", WB_ROOT / "PBMC" / "20260423-gpx4-2-2.tif"),
        ("PBMC", "CARS1", WB_ROOT / "PBMC" / "20260419-CARS-1-.tif"),
        ("PBMC", "GAPDH", WB_ROOT / "PBMC" / "20260419-GAP-1-.tif"),
    ]
    raw_arrays = {}
    match_mat = np.zeros((15, 15))
    box_cache = {}
    for ri, (cl, prot, path) in enumerate(raw_specs):
        arr_lin = np.array(Image.open(path), dtype=float)
        p1, p998 = np.percentile(arr_lin, [1, 99.8])
        arr_match = np.clip((arr_lin - p1) / max(p998 - p1, 1.0), 0, 1) * 255.0
        raw_arrays[ri] = (arr_lin, arr_match)
        for pi, pname, t_inv in pdf_strips:
            box, sc = _fast_locate(arr_match, t_inv, ds=4)
            match_mat[ri, pi] = sc
            box_cache[(ri, pi)] = box
    r_ind, p_ind = linear_sum_assignment(-match_mat)
    roi_map = {}
    for ri, pi in zip(r_ind, p_ind):
        cl, prot, path = raw_specs[ri]
        arr_lin, _ = raw_arrays[ri]
        y0, y1, x0, x1 = box_cache[(ri, pi)]
        if cl == "THP-1/DR" and prot == "GAPDH":
            prof_x = arr_lin[y0:y1, :].max(axis=0)
            thr = np.percentile(prof_x, 20) + 0.18 * (prof_x.max() - np.percentile(prof_x, 20))
            xs = np.where(prof_x >= thr)[0]
            xs = xs[(xs >= 250) & (xs <= 1100)]
            if len(xs) >= 400:
                x0, x1 = int(xs[0]), int(xs[-1])
        roi_map[(cl, prot)] = (ri, float(match_mat[ri, pi]), (y0, y1, x0, x1))

    fig_v, axes_v = plt.subplots(3, 5, figsize=(17.2, 8.2))
    cl_order = ["THP-1", "THP-1/DR", "PBMC"]
    p_order = ["CARS1", "ATF4", "CBS", "GPX4", "GAPDH"]
    for r, cl in enumerate(cl_order):
        for c, pr in enumerate(p_order):
            ri, ncc, (y0, y1, x0, x1) = roi_map[(cl, pr)]
            arr_lin, arr_match = raw_arrays[ri]
            ax = axes_v[r, c]
            zy0, zy1 = max(0, y0 - 90), min(arr_lin.shape[0], y1 + 90)
            zx0, zx1 = max(0, x0 - 70), min(arr_lin.shape[1], x1 + 70)
            ax.imshow(255.0 - arr_match[zy0:zy1, zx0:zx1], cmap="gray", vmin=0, vmax=255)
            rect = patches.Rectangle((x0 - zx0, y0 - zy0), x1 - x0, y1 - y0, lw=1.6, ec="#DC2626", fc="none")
            ax.add_patch(rect)
            for lx in np.linspace(x0 - zx0, x1 - zx0, 9)[1:-1]:
                ax.plot([lx, lx], [y0 - zy0, y1 - zy0], color="#2563EB", lw=0.75, ls="--", alpha=0.85)
            ax.set_title(f"{cl} — {pr} (NCC={ncc:.2f})", fontsize=8.4, fontweight="bold")
            ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(True); sp.set_edgecolor("#CBD5E1"); sp.set_linewidth(0.7)
    fig_v.suptitle("Supplementary Figure S5. Raw 8-Bit Linear TIFF Western Blot ROI Registration & 8-Lane Quantification Boundaries (15/15 Membranes)",
                   fontsize=11.3, fontweight="bold", y=1.01, color="#0F2942")
    plt.tight_layout()
    save_supp(fig_v, "Supp_Fig_S5")


# ============================================================================
# S6: KMT2A-r Fusion Partners, Paired Relapse Remodeling, and scRNA Window
# ============================================================================
def build_s6():
    prof = pd.read_csv(TABLES / "WP6_KMT2A_fusion_partner_profiles.tsv", sep="\t").set_index("partner_group")
    krus = pd.read_csv(TABLES / "WP6_KMT2A_fusion_partner_kruskal.tsv", sep="\t").set_index("feature")
    rel = pd.read_csv(TABLES / "WP6_KMT2A_TARGET_paired_relapse.tsv", sep="\t").set_index("feature")
    sc_cmp = pd.read_csv(TABLES / "WP6_KMT2A_scRNA_vs_NonKMT2A_within_state.tsv", sep="\t")
    sc_win = pd.read_csv(TABLES / "WP6_KMT2A_scRNA_paired_window_and_relapse.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(21.0, 6.9), gridspec_kw={"width_ratios": [1.22, 1.24, 1.15]})
    fig.subplots_adjust(wspace=0.56)

    ax = axes[0]
    p_order = ["t(11;19)_ELL_MLLT1", "t(6;11)_AFDN_MLLT4", "KMT2A_other_NOS", "t(10;11)_MLLT10", "t(9;11)_MLLT3", "Non_KMT2A"]
    p_labels = [
        "t(11;19)\nELL/MLLT1\n(N=30)",
        "t(6;11)\nAFDN\n(N=19)",
        "KMT2A\nNOS/Other\n(N=48)",
        "t(10;11)\nMLLT10\n(N=39)",
        "t(9;11)\nMLLT3\n(N=47)",
        "Non-\nKMT2A\n(N=933)",
    ]
    f_list = ["CARS1", "POR", "AIFM2", "GPX4", "AIFM2_minus_GPX4", "PSAT1", "MTHFD2", "PERSULFIDE_SULFUR", "Monocyte_like", "HSC_like"]
    f_labels = ["CARS1", "POR", "AIFM2 (FSP1)", "GPX4", "AIFM2 − GPX4", "PSAT1", "MTHFD2", "Persulfide/S", "Monocyte-like", "HSC-like"]

    mat = np.array([[prof.loc[p, f"mean_{f}"] for p in p_order] for f in f_list])
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    ax.set_xticks(range(len(p_order))); ax.set_xticklabels(p_labels, fontsize=7.4)
    ax.set_yticks(range(len(f_list)))
    yl_with_q = []
    for f, fl in zip(f_list, f_labels):
        qv = krus.loc[f, "q"] if f in krus.index else np.nan
        pv = krus.loc[f, "P"] if f in krus.index else np.nan
        tag = f" (q={qv:.3g})" if (np.isfinite(qv) and qv < 0.05) else (f" (P={pv:.2f})" if np.isfinite(pv) and pv < 0.07 else "")
        yl_with_q.append(fl + tag)
    ax.set_yticklabels(yl_with_q, fontsize=7.9)
    for i in range(len(f_list)):
        for j in range(len(p_order)):
            v = mat[i, j]
            tc = "white" if abs(v) > 0.56 else "black"
            ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.5, color=tc, fontweight="bold" if abs(v) >= 0.45 else "normal")
    ax.axvline(1.5, color="#922b21", lw=1.6, ls="--")
    ax.axvline(4.5, color="black", lw=1.3, ls="-")
    ax.set_title("A. TARGET (N=1,116) KMT2A-r Partner Profiles\n(Mean Z-score; Kruskal q across Partners)")
    plt.colorbar(im, ax=ax, fraction=0.042, pad=0.03, label="Mean Z-score")

    ax = axes[1]
    r_feats = [
        "AIFM2", "LPCAT3", "POR_LIPID_PEROX", "GPX4", "POR", "CARS1",
        "DHODH", "PSPH", "ISR_OUTPUT_5", "PSAT1", "MTHFD2", "ACSL4", "GSH_SYNTHESIS_3", "GCH1",
    ]
    r_labels = [
        "AIFM2 (FSP1)  [cmp q=0.0010]", "LPCAT3  [cmp q=0.032]", "POR Lipid-Perox", "GPX4", "POR", "CARS1",
        "DHODH", "PSPH", "ISR Output (5-gene)", "PSAT1", "MTHFD2", "ACSL4", "GSH Synthesis (3-gene)", "GCH1",
    ]
    sub_r = rel.reindex(r_feats)
    yr = np.arange(len(r_feats))[::-1]
    ax.axvline(0, color="#555555", lw=1.0, ls="--", zorder=1)
    for yi, f in zip(yr, r_feats):
        row = sub_r.loc[f]
        dk, sek, qk = row["KMT2A_mean_delta"], row["KMT2A_se"], row["KMT2A_q"]
        dn, sen = row["NonKMT2A_mean_delta"], row["NonKMT2A_se"]
        if f in ("AIFM2", "LPCAT3"):
            ax.axhspan(yi - 0.42, yi + 0.42, color="#fdedec", zorder=0)
        ax.errorbar(dk, yi + 0.16, xerr=1.96 * sek, fmt="o", color="#c0392b", ms=5.5, lw=1.5, capsize=2.5, zorder=4)
        ax.errorbar(dn, yi - 0.16, xerr=1.96 * sen, fmt="s", color="#5b84b1", ms=4.8, lw=1.2, capsize=2.2, alpha=0.88, zorder=3)
        st = star_from_q(qk)
        if st:
            x_t = dk - 1.96 * sek - 0.025 if dk < 0 else dk + 1.96 * sek + 0.025
            ax.text(x_t, yi + 0.16, st, va="center", ha="right" if dk < 0 else "left", fontsize=7.8, color="#922b21", fontweight="bold")
    ax.set_yticks(yr); ax.set_yticklabels(r_labels, fontsize=7.8)
    ax.set_xlim(-0.85, 0.65)
    ax.set_xlabel("Paired Relapse − Diagnosis Δ (SD, ±95% CI)")
    ax.set_title("B. TARGET Paired Relapse: KMT2A-r (N=102) vs. Non-KMT2A (N=246)\n(Selective AIFM2 & LPCAT3 Downregulation in KMT2A-r)")
    hk = plt.Line2D([], [], color="#c0392b", marker="o", ms=5.5, label="KMT2A-r (N=102 pairs, q*)")
    hn = plt.Line2D([], [], color="#5b84b1", marker="s", ms=5, label="Non-KMT2A (N=246 pairs)")
    ax.legend(handles=[hk, hn], loc="lower left", fontsize=7.5, frameon=True)

    ax = axes[2]
    sc_genes = ["CARS1", "POR", "AIFM2", "ACSL4", "PSAT1", "MTHFD2", "GPX4", "DHODH", "CAMKK2"]
    states = ["HSC", "Progenitor", "GMP", "Monocytes", "ALL_MALIGNANT"]
    st_lbls = ["HSC\n(7v16)", "Prog\n(9v16)", "GMP\n(9v16)", "Mono\n(8v14)", "All Mal\n(9v16)", "Mal−Norm\nKMT2A(9)"]
    piv_d = sc_cmp.pivot(index="gene", columns="state", values="diff_KMT2A_minus_Non").reindex(index=sc_genes, columns=states)
    piv_p = sc_cmp.pivot(index="gene", columns="state", values="P_mwu").reindex(index=sc_genes, columns=states)
    win = sc_win[sc_win["analysis"] == "KMT2A_Malignant_minus_Normal_Dx"].set_index("gene").reindex(sc_genes)
    mat_c = np.column_stack([piv_d.values, win["mean_diff"].values])
    im2 = ax.imshow(mat_c, cmap="RdBu_r", vmin=-1.3, vmax=1.3, aspect="auto")
    ax.set_xticks(range(len(st_lbls))); ax.set_xticklabels(st_lbls, fontsize=7.4)
    ax.set_yticks(range(len(sc_genes))); ax.set_yticklabels(sc_genes, fontsize=8.3)
    for i, g in enumerate(sc_genes):
        for j in range(5):
            v = piv_d.values[i, j]; pv = piv_p.values[i, j]
            st = "**" if (np.isfinite(pv) and pv < 0.01) else ("*" if (np.isfinite(pv) and pv < 0.05) else "")
            tc = "white" if abs(v) > 0.72 else "black"
            ax.text(j, i, f"{v:+.2f}{st}", ha="center", va="center", fontsize=7.3, color=tc, fontweight="bold" if st else "normal")
        vw = win.loc[g, "mean_diff"]; qw = win.loc[g, "q"]
        stw = "*" if (np.isfinite(qw) and qw < 0.05) else ""
        tcw = "white" if abs(vw) > 0.72 else "black"
        ax.text(5, i, f"{vw:+.2f}{stw}", ha="center", va="center", fontsize=7.3, color=tcw, fontweight="bold" if stw else "normal")
    ax.axvline(4.5, color="black", lw=1.6, ls="-")
    ax.set_title("C. GSE235063 scRNA: KMT2A-r vs. Non-KMT2A\n& KMT2A-r Paired Malignant−Normal Window")
    plt.colorbar(im2, ax=ax, fraction=0.044, pad=0.03, label="Δ log2(CPM+1)")

    fig.suptitle("Supplementary Figure S6. KMT2A-r Fusion-Partner GPX4/FSP1 Heterogeneity, Paired Relapse Remodeling, and Single-Cell Window",
                 fontsize=11.3, fontweight="bold", y=1.01, color="#0F2942")
    save_supp(fig, "Supp_Fig_S6")


if __name__ == "__main__":
    log_step("Building clean WP-free Supplementary Figures S1-S6...")
    build_s1()
    build_s2()
    build_s3()
    build_s4()
    build_s5()
    build_s6()
    log_step("Completed all 6 clean Supplementary Figures!")
