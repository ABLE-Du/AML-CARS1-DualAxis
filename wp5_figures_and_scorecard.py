"""WP5: Generate 6 publication-grade multi-panel figures (PNG 300 DPI + PDF)
and the quantitative 5-dimension CARS1 Target Potential Scorecard strictly
from verified WP0-WP4 tables.
Low-memory, single-threaded, BelowNormal priority.
"""
from utils_common import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
})


def save_fig(fig, stem):
    fig.savefig(FIGURES / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIGURES / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    log_step(f"Saved figure: {stem}.png/.pdf")


def make_fig1_simpson_deconfounding():
    """Fig 1: Simpson's Paradox & Lineage Deconfounding (Bulk 6-lineage + scRNA within-state)."""
    lin_c = pd.read_csv(TABLES / "WP1_CARS1_vs_6lineage_correlations.tsv", sep="\t")
    syn = pd.read_csv(TABLES / "WP1_intrinsic_vs_lineage_synthesis.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 6.4), gridspec_kw={"width_ratios": [1.0, 1.35, 1.25]})

    # Panel A: CARS1 vs 6 van Galen lineages heatmap across cohorts
    ax = axes[0]
    states = ["HSC-like", "Progenitor-like", "GMP-like", "Promono-like", "Monocyte-like", "cDC-like", "RIBOSOME_6", "PROLIFERATION_9"]
    cohorts = ["TARGET_1116", "TARGET_primaryBM_overlap", "BEAT", "GSE17855"]
    clabels = ["TARGET\n(N=1116)", "TARGET\nBM (N=117)", "BEAT\n(N=279)", "GSE17855\n(N=218)"]
    mat = lin_c.pivot(index="lineage_state", columns="cohort", values="spearman_rho_CARS1").reindex(index=states, columns=cohorts)
    qmat = lin_c.pivot(index="lineage_state", columns="cohort", values="q").reindex(index=states, columns=cohorts)
    im = ax.imshow(mat.values, cmap="RdBu_r", vmin=-0.55, vmax=0.55, aspect="auto")
    ax.set_xticks(range(len(cohorts))); ax.set_xticklabels(clabels, fontsize=8)
    ax.set_yticks(range(len(states))); ax.set_yticklabels(states, fontsize=8.5)
    for i in range(len(states)):
        for j in range(len(cohorts)):
            v = mat.values[i, j]; q = qmat.values[i, j]
            star = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
            txt_col = "white" if abs(v) > 0.32 else "black"
            ax.text(j, i, f"{v:+.2f}\n{star}", ha="center", va="center", fontsize=7.5, color=txt_col, fontweight="bold" if star else "normal")
    ax.axhline(5.5, color="black", lw=1.2, ls="--")
    ax.set_title("A. Bulk CARS1 vs. AML Cell-State Hierarchy")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Spearman ρ")

    # Panel B: Dumbbell shift L0 Base -> L1 (+6-Lineage) in TARGET_1116 & BEAT
    ax = axes[1]
    focus = [
        "TRIB3", "MTHFD2", "PSAT1", "PHGDH", "POR", "SHMT2", "GOT1", "AIFM2", "SLC7A11",
        "NCF1", "GPX4", "RPL7", "RPS6", "RPS3", "RPLP0", "PSPH"
    ]
    sub = syn.set_index("target").reindex(focus)
    y_pos = np.arange(len(focus))[::-1]
    ax.axvline(0, color="#555555", lw=1.0, ls="--")
    ax.axhline(6.5, color="#888888", lw=0.9, ls=":")
    for idx_i, (g, y) in enumerate(zip(focus, y_pos)):
        row = sub.loc[g]
        # TARGET_1116 (offset +0.16)
        b0, b1 = row["T1116_L0"], row["T1116_L1_6lin"]
        if np.isfinite(b0) and np.isfinite(b1):
            ax.plot([b0, b1], [y + 0.16, y + 0.16], color="#1f77b4", lw=1.6, alpha=0.85)
            ax.scatter(b0, y + 0.16, color="white", edgecolor="#1f77b4", s=32, lw=1.3, zorder=3)
            ax.scatter(b1, y + 0.16, color="#1f77b4", s=40, zorder=4)
        # BEAT (offset -0.16)
        b0b, b1b = row["BEAT_L0"], row["BEAT_L1_6lin"]
        if np.isfinite(b0b) and np.isfinite(b1b):
            ax.plot([b0b, b1b], [y - 0.16, y - 0.16], color="#d62728", lw=1.6, alpha=0.85)
            ax.scatter(b0b, y - 0.16, color="white", edgecolor="#d62728", s=32, lw=1.3, zorder=3)
            ax.scatter(b1b, y - 0.16, color="#d62728", s=40, zorder=4)
    ax.set_yticks(y_pos); ax.set_yticklabels(focus, fontsize=8.5)
    ax.set_xlabel("Standardized β (SD target per SD CARS1)")
    ax.set_title("B. Lineage Deconfounding Shift (Base ○ → +6-Lineage ●)")
    ax.text(-0.37, 13.8, "Intrinsic Axis\n(Retained / Unmasked)", fontsize=8.2, color="#0b5345", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#e8f8f5", edgecolor="#148f77", alpha=0.85))
    ax.text(0.14, 3.6, "Lineage Confounded\n(Collapses to ~0)", fontsize=8.2, color="#78281f", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#fdedec", edgecolor="#c0392b", alpha=0.85))
    h1 = plt.Line2D([], [], color="#1f77b4", marker="o", ms=5, label="TARGET (N=1,116)")
    h2 = plt.Line2D([], [], color="#d62728", marker="o", ms=5, label="BEAT (N=286)")
    h3 = plt.Line2D([], [], color="gray", marker="o", mfc="white", ms=5, ls="none", label="L0 Base")
    h4 = plt.Line2D([], [], color="gray", marker="o", mfc="gray", ms=5, ls="none", label="L1 +6-Lineage")
    ax.legend(handles=[h1, h2, h3, h4], loc="lower right", fontsize=7.5, frameon=True)

    # Panel C: Single-cell GSE235063 within-state partial Spearman heatmap
    ax = axes[2]
    sc_cols = ["sc_HSC_rho", "sc_Prog_rho", "sc_GMP_rho", "sc_Mono_rho"]
    sc_labels = ["HSC\n(N=23)", "Progenitor\n(N=25)", "GMP\n(N=25)", "Monocytes\n(N=22)"]
    sc_mat = sub[sc_cols].values
    im2 = ax.imshow(sc_mat, cmap="RdBu_r", vmin=-0.75, vmax=0.75, aspect="auto")
    ax.set_xticks(range(4)); ax.set_xticklabels(sc_labels, fontsize=8)
    ax.set_yticks(range(len(focus))); ax.set_yticklabels([""] * len(focus))
    # Load p-values for stars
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
    ax.set_title("C. GSE235063 scRNA Within-State Partial ρ\n(Pure Malignant States, Adj. Age & Tissue)")
    plt.colorbar(im2, ax=ax, fraction=0.046, pad=0.04, label="Partial Spearman ρ")

    fig.suptitle("WP1: Simpson's Paradox Resolution — Separating Cell-Intrinsic CARS1 Program from Myelomonocytic Lineage Confounding",
                 fontsize=11.5, fontweight="bold", y=1.02)
    plt.tight_layout()
    save_fig(fig, "Fig1_WP1_Simpson_Paradox_Deconfounding")


def make_fig2_scrna_therapeutic_window():
    """Fig 2: GSE235063 Paired Malignant vs Normal & Within-Patient State Contrasts."""
    df = pd.read_csv(TABLES / "WP1_scRNA_malignant_vs_normal_and_states.tsv", sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.2))

    # Panel A: Malignant ALL minus Normal ALL (N=25 paired patients)
    ax = axes[0]
    m_all = df[df["contrast"] == "Malignant_ALL_minus_Normal_ALL"].sort_values("mean_diff")
    y = np.arange(len(m_all))
    colors = ["#c0392b" if (v < 0 and q < 0.05) else ("#1f77b4" if (v > 0 and q < 0.05) else "#7f8c8d")
              for v, q in zip(m_all["mean_diff"], m_all["q_wilcoxon"])]
    ax.axvline(0, color="black", lw=1.0, ls="--")
    ax.hlines(y, m_all["ci_low"], m_all["ci_high"], color=colors, lw=2.0)
    ax.scatter(m_all["mean_diff"], y, color=colors, s=48, zorder=4)
    ax.set_yticks(y); ax.set_yticklabels(m_all["gene"], fontsize=8.5)
    for yi, (_, r) in zip(y, m_all.iterrows()):
        st = "***" if r["q_wilcoxon"] < 0.001 else ("**" if r["q_wilcoxon"] < 0.01 else ("*" if r["q_wilcoxon"] < 0.05 else ""))
        xpos = r["ci_high"] + 0.08 if r["mean_diff"] >= 0 else r["ci_low"] - 0.08
        ha = "left" if r["mean_diff"] >= 0 else "right"
        if st:
            ax.text(xpos, yi, f"{st} ({int(round(r['frac_malignant_higher']*100))}%)", va="center", ha=ha, fontsize=7.5)
    ax.set_xlabel("Paired Δ log2(CPM+1): Malignant minus Normal (N=25 patients)")
    ax.set_title("A. Malignant vs. Paired Normal Hematopoietic Cells\n(Direct Knockdown Therapeutic-Window Audit)")
    ax.set_xlim(-2.05, 3.85)

    # Panel B: Paired Malignant Monocytes minus Progenitor (N=22) vs HSC (N=20)
    ax = axes[1]
    genes_b = ["NCF2", "POR", "CAMKK2", "GPX4", "AIFM2", "CARS1", "MTHFD2", "RPL7", "PSAT1", "RPS6"]
    mp = df[(df["contrast"] == "Malignant_Monocytes_minus_Progenitor")].set_index("gene").reindex(genes_b)
    mh = df[(df["contrast"] == "Malignant_Monocytes_minus_HSC")].set_index("gene").reindex(genes_b)
    y = np.arange(len(genes_b))[::-1]
    ax.axvline(0, color="black", lw=1.0, ls="--")
    ax.errorbar(mp["mean_diff"], y + 0.14, xerr=[mp["mean_diff"] - mp["ci_low"], mp["ci_high"] - mp["mean_diff"]],
                fmt="o", color="#8e44ad", capsize=3, label="Monocytes − Progenitor (N=22)")
    ax.errorbar(mh["mean_diff"], y - 0.14, xerr=[mh["mean_diff"] - mh["ci_low"], mh["ci_high"] - mh["mean_diff"]],
                fmt="s", color="#e67e22", capsize=3, label="Monocytes − HSC (N=20)")
    ax.set_yticks(y); ax.set_yticklabels(genes_b, fontsize=9)
    ax.set_xlabel("Within-Patient Paired Δ log2(CPM+1)")
    ax.set_title("B. Within-Patient Malignant Lineage Contrast\n(CARS1 is Patient-Level, NOT Passive Monocyte Marker)")
    ax.legend(loc="lower right", fontsize=8)

    fig.suptitle("WP1 Single-Cell Evidence (GSE235063): Therapeutic Window & Patient- vs. Cell-Level Expression",
                 fontsize=11, fontweight="bold", y=1.02)
    plt.tight_layout()
    save_fig(fig, "Fig2_WP1_scRNA_Therapeutic_Window")


def make_fig3_noncanonical_and_aars():
    """Fig 3: Non-canonical axes + 21-AARS specificity + Perturbation triangulation."""
    nc = pd.read_csv(TABLES / "WP2_noncanonical_axes.tsv", sep="\t")
    aa = pd.read_csv(TABLES / "WP2_21AARS_specificity_all.tsv", sep="\t")
    tri = pd.read_csv(TABLES / "WP2_perturbation_triangulation.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(17.0, 6.2), gridspec_kw={"width_ratios": [1.15, 1.15, 1.2]})

    # Panel A: Non-canonical modules & key genes (6-lineage adjusted) heatmap across 3 cohorts
    ax = axes[0]
    feats = [
        "PERSULFIDE_SULFUR_MODULE", "SUOX", "SQOR", "MPST", "TST", "CARS2",
        "POR", "CYB5R1", "AIFM2", "NFE2L2", "POR_minus_GPX4", "AIFM2_minus_DHODH",
        "PSAT1_minus_PSPH", "MTHFD2_minus_PSPH", "AMPK_AUTOPHAGY_CORE", "PSTK"
    ]
    ncl = nc[nc["model"] == "plus_6lineage"]
    cohs = ["TARGET_1116", "BEAT", "GSE17855"]
    mat = ncl.pivot_table(index="feature", columns="cohort", values="beta").reindex(index=feats, columns=cohs)
    qmat = ncl.pivot_table(index="feature", columns="cohort", values="q").reindex(index=feats, columns=cohs)
    im = ax.imshow(mat.values, cmap="RdBu_r", vmin=-0.45, vmax=0.45, aspect="auto")
    ax.set_xticks(range(3)); ax.set_xticklabels(["TARGET\n(N=1116)", "BEAT\n(N=286)", "GSE17855\n(N=218)"], fontsize=8.5)
    ax.set_yticks(range(len(feats))); ax.set_yticklabels(feats, fontsize=8)
    for i in range(len(feats)):
        for j in range(3):
            v = mat.values[i, j]; q = qmat.values[i, j]
            if np.isfinite(v):
                st = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
                tc = "white" if abs(v) > 0.28 else "black"
                ax.text(j, i, f"{v:+.2f}{st}", ha="center", va="center", fontsize=7.5, color=tc, fontweight="bold" if st else "normal")
    for sep in [5.5, 11.5, 13.5]:
        ax.axhline(sep, color="black", lw=0.9, ls="--")
    ax.set_title("A. Non-Canonical Axes (6-Lineage Adjusted β)")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Adjusted β")

    # Panel B: 21-AARS Ranking for PSAT1, POR, MTHFD2 in TARGET & BEAT (6-lin + prolif adj)
    ax = axes[1]
    aa_clean = aa[~aa["aars"].str.contains("adj_other19")].copy()
    # Show TARGET vs BEAT scatter of 21 AARS betas averaged across {PSAT1, POR, MTHFD2}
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
            dx = 0.008; dy = 0.008
            if gene == "SARS1": dy = -0.018
            ax.text(row["TARGET_1116"] + dx, row["BEAT"] + dy, gene, fontsize=8 if not is_cars1 else 9.5,
                    fontweight="bold" if is_cars1 else "normal", color=col)
    ax.set_xlabel("TARGET_1116 Mean β across {PSAT1, POR, MTHFD2}\n(Adj. 6-Lineage + Proliferation)")
    ax.set_ylabel("BEAT Mean β across {PSAT1, POR, MTHFD2}\n(Adj. 6-Lineage + Proliferation)")
    ax.set_title("B. Full 21-AARS Specificity (TARGET vs. BEAT)")

    # Panel C: Perturbation Triangulation (Mean Patient 6-lin β vs NOMO-1 shATF4 log2FC)
    ax = axes[2]
    tri["pat_mean_b"] = tri[["TARGET_6lin_beta", "BEAT_6lin_beta"]].mean(axis=1)
    tri["shATF4_mean"] = tri[["NOMO1_shATF4_1_log2FC", "NOMO1_shATF4_2_log2FC"]].mean(axis=1)
    # Plot both reported (x = shATF4) and unreported genes cleanly: scatter reported DEGs + annotate key ATF4-independent genes on right margin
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
    # Inset note box listing top ATF4-independent positive genes in clean lower-right empty quadrant
    indep = tri[tri["shATF4_mean"].isna() & (tri["pat_mean_b"] > 0.13)].sort_values("pat_mean_b", ascending=False).head(8)
    note_txt = "Top Patient+ Genes\nNot in shATF4 DEGs:\n" + "\n".join(
        f"• {r.gene}: β={r.pat_mean_b:+.2f}" for r in indep.itertuples()
    )
    ax.text(0.97, 0.03, note_txt, transform=ax.transAxes, fontsize=7.3, va="bottom", ha="right",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#fef9e7", edgecolor="#b7950b", alpha=0.94))
    ax.set_xlabel("NOMO-1 shATF4 Mean log2FC (Huhn 2026; <0 = ATF4-Driven)")
    ax.set_ylabel("Mean Patient 6-Lineage-Adjusted β (TARGET & BEAT)")
    ax.set_title("C. Perturbation Triangulation\n(Color = K562 CARS1-KD: Red ↓, Blue ↑, Gray ~0)")

    fig.suptitle("WP2: Non-Canonical Persulfide/POR/Serine-1C Coupling, 21-AARS Specificity & ATF4 Triangulation",
                 fontsize=11.5, fontweight="bold", y=1.02)
    plt.tight_layout()
    save_fig(fig, "Fig3_WP2_Noncanonical_Axes_and_21AARS")


def make_fig4_subtypes_and_psat1():
    """Fig 4: Molecular subtypes (KMT2A lineage-independent), PSAT1 auxotrophy AUC, and 2x2 quadrants."""
    sub = pd.read_csv(TABLES / "WP3_molecular_subtype_associations.tsv", sep="\t")
    auc = pd.read_csv(TABLES / "WP3_PSAT1_auxotrophy_21AARS_AUC.tsv", sep="\t")
    qp = pd.read_csv(TABLES / "WP3_CARS1_PSAT1_quadrant_profiles.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(17.0, 5.8), gridspec_kw={"width_ratios": [1.25, 1.05, 1.2]})

    # Panel A: Forest plot of key molecular subtypes (Base vs +6-Lineage) on CARS1
    ax = axes[0]
    pick = [
        ("TARGET_1116", "KMT2A_harmonized", "TARGET: KMT2A-r (n=187)"),
        ("GSE17855", "KMT2A_MLL_karyo", "GSE17855: KMT2A-r (n=47)"),
        ("BEAT", "KMT2A_fusion", "BEAT: KMT2A-r (n=22)"),
        ("TARGET_1116", "NUP98_fusion", "TARGET: NUP98-r (n=49)"),
        ("TARGET_1116", "inv16_CBFB", "TARGET: inv(16) (n=141)"),
        ("GSE17855", "inv16_karyo", "GSE17855: inv(16) (n=27)"),
        ("TARGET_1116", "t8_21_RUNX1T1", "TARGET: t(8;21) (n=179)"),
        ("BEAT", "FLT3_ITD", "BEAT: FLT3-ITD (n=75)"),
        ("BEAT", "NPM1", "BEAT: NPM1 (n=101)"),
        ("BEAT", "TP53", "BEAT: TP53 (n=22)"),
        ("BEAT", "CEBPA_bi", "BEAT: CEBPA-bi (n=11)"),
        ("TARGET_1116", "CEBPA", "TARGET: CEBPA (n=64)"),
    ]
    c_sub = sub[sub["outcome"] == "CARS1"]
    y = np.arange(len(pick))[::-1]
    ax.axvline(0, color="black", lw=1.0, ls="--")
    for yi, (coh, alt, lbl) in zip(y, pick):
        r0 = c_sub[(c_sub["cohort"] == coh) & (c_sub["alteration"] == alt) & (c_sub["model"] == "base")]
        r1 = c_sub[(c_sub["cohort"] == coh) & (c_sub["alteration"] == alt) & (c_sub["model"] == "plus_6lineage")]
        if len(r0):
            r0 = r0.iloc[0]
            ax.errorbar(r0["beta_SD_diff"], yi + 0.16,
                        xerr=[[r0["beta_SD_diff"] - r0["ci_low"]], [r0["ci_high"] - r0["beta_SD_diff"]]],
                        fmt="o", color="#7f8c8d", mfc="white", ms=5, capsize=2)
        if len(r1):
            r1 = r1.iloc[0]
            col = "#c0392b" if (r1["q"] < 0.05 and r1["beta_SD_diff"] > 0) else ("#1f77b4" if (r1["q"] < 0.05 and r1["beta_SD_diff"] < 0) else "#2c3e50")
            ax.errorbar(r1["beta_SD_diff"], yi - 0.16,
                        xerr=[[r1["beta_SD_diff"] - r1["ci_low"]], [r1["ci_high"] - r1["beta_SD_diff"]]],
                        fmt="o", color=col, ms=5.5, capsize=2)
    ax.axhspan(len(pick) - 3.5, len(pick) - 0.5, color="#fdedec", alpha=0.5, zorder=0)
    ax.set_yticks(y); ax.set_yticklabels([p[2] for p in pick], fontsize=8)
    ax.set_xlabel("CARS1 Expression Shift (SD, 95% CI)")
    ax.set_title("A. AML Subtypes: Base (○) vs. +6-Lineage (●)")
    h0 = plt.Line2D([], [], color="#7f8c8d", marker="o", mfc="white", ms=5, label="Base model")
    h1 = plt.Line2D([], [], color="#c0392b", marker="o", ms=5, label="+6-Lineage (q<0.05 up)")
    h2 = plt.Line2D([], [], color="#2c3e50", marker="o", ms=5, label="+6-Lineage (ns)")
    ax.legend(handles=[h0, h1, h2], loc="lower left", fontsize=7.5)

    # Panel B: 21-AARS ROC AUC for Sinanidis 2026 PSAT1-High vs PSAT1-Low (bottom 34%) across all 3 cohorts
    ax = axes[1]
    piv_a = auc.pivot(index="predictor", columns="cohort", values="AUC_PSAT1_high_vs_low34pct")
    piv_a["mean_auc"] = piv_a.mean(axis=1)
    top12 = piv_a.sort_values("mean_auc", ascending=True).tail(12)
    y = np.arange(len(top12))
    ax.axvline(0.5, color="#888", lw=0.8, ls="--")
    for coh, col, mk, off in [("TARGET_1116", "#1f77b4", "o", 0.18), ("BEAT", "#d62728", "s", 0.0), ("GSE17855", "#2ca02c", "^", -0.18)]:
        ax.scatter(top12[coh], y + off, color=col, marker=mk, s=42, label=coh.replace("_1116", ""))
    ax.axhspan(len(top12) - 1.5, len(top12) - 0.5, color="#fef9e7", alpha=0.8, zorder=0)
    ax.set_yticks(y); ax.set_yticklabels(top12.index, fontsize=8.5)
    for tick in ax.get_yticklabels():
        if tick.get_text() == "CARS1":
            tick.set_fontweight("bold"); tick.set_color("#c0392b")
    ax.set_xlabel("ROC AUC (PSAT1-Intact vs. Bottom-34% Auxotrophy)")
    ax.set_title("B. CARS1 Ranks #1 of 21 AARSs\nin All 3 Cohorts (Sinanidis 2026 Axis)")
    ax.legend(loc="lower right", fontsize=8)

    # Panel C: 2x2 CARS1 x PSAT1 Metabolic Quadrants Heatmap (BEAT & TARGET)
    ax = axes[2]
    qb = qp[qp["cohort"] == "BEAT"].set_index("quadrant")
    qt = qp[qp["cohort"] == "TARGET_1116"].set_index("quadrant")
    qorder = ["Q1_CARS1hi_PSAT1hi", "Q2_CARS1lo_PSAT1hi", "Q3_CARS1hi_PSAT1lo_auxo", "Q4_CARS1lo_PSAT1lo_auxo"]
    qshort = ["Q1: CARS1↑\nPSAT1↑\n(38.5%)", "Q2: CARS1↓\nPSAT1↑\n(27.3%)", "Q3: CARS1↑\nPSAT1↓\n(11.5%)", "Q4: CARS1↓\nPSAT1↓\n(22.7%)"]
    metrics = [
        ("TARGET: POR (z)", qt, "mean_z_POR"),
        ("TARGET: AIFM2/FSP1 (z)", qt, "mean_z_AIFM2"),
        ("TARGET: GPX4 (z)", qt, "mean_z_GPX4"),
        ("TARGET: KMT2A rate", qt, "rate_KMT2A_harmonized"),
        ("BEAT: POR (z)", qb, "mean_z_POR"),
        ("BEAT: MTHFD2 (z)", qb, "mean_z_MTHFD2"),
        ("BEAT: BCL2 (z)", qb, "mean_z_BCL2"),
        ("BEAT: KMT2A rate", qb, "rate_KMT2A_fusion"),
        ("BEAT: FLT3-ITD rate", qb, "rate_FLT3_ITD"),
        ("BEAT: NPM1 rate", qb, "rate_NPM1"),
    ]
    mat_q = np.zeros((len(metrics), 4))
    mat_raw = np.zeros((len(metrics), 4))
    for i, (lbl, df_src, col) in enumerate(metrics):
        vals = df_src.loc[qorder, col].values.astype(float)
        mat_raw[i, :] = vals
        # Row-standardize for crisp color scale
        sd = np.nanstd(vals)
        mat_q[i, :] = (vals - np.nanmean(vals)) / sd if sd > 1e-8 else 0.0
    im3 = ax.imshow(mat_q, cmap="RdBu_r", vmin=-1.8, vmax=1.8, aspect="auto")
    ax.set_xticks(range(4)); ax.set_xticklabels(qshort, fontsize=7.8)
    ax.set_yticks(range(len(metrics))); ax.set_yticklabels([m[0] for m in metrics], fontsize=8)
    for i in range(len(metrics)):
        is_rate = "rate" in metrics[i][0]
        for j in range(4):
            v = mat_raw[i, j]
            txt = f"{v*100:.1f}%" if is_rate else f"{v:+.2f}"
            tc = "white" if abs(mat_q[i, j]) > 1.1 else "black"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7.8, color=tc, fontweight="bold" if abs(mat_q[i, j]) > 1.0 else "normal")
    ax.axhline(3.5, color="black", lw=1.1, ls="--")
    ax.set_title("C. CARS1 × PSAT1 Metabolic Quadrants\n(Identical 38.5 / 27.3 / 11.5 / 22.7% Split)")

    fig.suptitle("WP3: KMT2A Subtype Enrichment & Sinanidis (2026) PSAT1-Auxotrophy Stratification",
                 fontsize=11.5, fontweight="bold", y=1.02)
    plt.tight_layout()
    save_fig(fig, "Fig4_WP3_Subtypes_and_PSAT1_Auxotrophy")


def make_fig5_beat_121drug_atlas():
    """Fig 5: BEAT AML 121-drug unbiased pharmacogenomic atlas & FLT3/RTK class enrichment."""
    w4 = pd.read_csv(TABLES / "WP4_BEAT_121drug_summary_wide.tsv", sep="\t")
    cls = pd.read_csv(TABLES / "WP4_BEAT_drug_class_enrichment.tsv", sep="\t")
    mf = pd.read_csv(TABLES / "WP4_focused_drugs_multimarker_and_interactions.tsv", sep="\t")

    flt3_set = set(["Gilteritinib", "Quizartinib (AC220)", "Crenolanib", "Midostaurin",
                    "Sorafenib", "Sunitinib", "Cabozantinib", "Dovitinib (CHIR-258)",
                    "Tivozanib (AV-951)", "Regorafenib (BAY 73-4506)", "Linifanib (ABT-869)", "KW-2449"])
    cdk_set = set(["SNS-032 (BMS-387032)", "AT7519"])
    bcl2_set = set(["Venetoclax", "ABT-737", "AT-101"])

    fig, axes = plt.subplots(1, 3, figsize=(17.0, 5.8), gridspec_kw={"width_ratios": [1.25, 1.1, 1.15]})

    # Panel A: M1 Base vs M2 Full-6-Lineage scatter across all 121 drugs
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
        "Venetoclax": (0.010, -0.028),
        "Gilteritinib": (0.010, 0.006),
        "Tivozanib": (0.010, 0.008),
        "Cabozantinib": (0.010, 0.012),
        "AZD1152-HQPA": (-0.125, 0.014),
        "Quizartinib": (-0.105, -0.016),
        "Crenolanib": (0.012, -0.018),
        "Sorafenib": (-0.088, -0.022),
        "AT7519": (0.012, 0.006),
        "SNS-032": (0.012, -0.022),
        "Panobinostat": (0.010, -0.012),
    }
    for nm in annots:
        rr = w4[w4["inhibitor"] == nm]
        if len(rr):
            r = rr.iloc[0]
            short = nm.split(" (")[0]
            dx, dy = offsets.get(short, (0.008, 0.008))
            ax.text(r["M1_beta"] + dx, r["M2_lin6_beta"] + dy, short, fontsize=7.5,
                    fontweight="bold" if short in ("Venetoclax", "Gilteritinib", "AT7519") else "normal")
    ax.set_xlabel("M1 Base Model β (+ = Higher Sensitivity per SD CARS1)")
    ax.set_ylabel("M2 Full 6-Lineage-Adjusted β")
    ax.set_title("A. Unbiased 121-Drug Atlas: Lineage Shift\n(Venetoclax Collapses; 12/12 FLT3/RTKs Unmasked)")
    handles = [
        plt.Line2D([], [], color="#c0392b", marker="o", ls="none", ms=6, label="FLT3 / Type-III RTK (n=12)"),
        plt.Line2D([], [], color="#8e44ad", marker="o", ls="none", ms=6, label="CDK7/9 (SNS-032, AT7519)"),
        plt.Line2D([], [], color="#2980b9", marker="o", ls="none", ms=6, label="BCL2 family (Venetoclax)"),
        plt.Line2D([], [], color="#95a5a6", marker="o", ls="none", ms=5, label="Other 104 drugs"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=7.5)

    # Panel B: FLT3/Type-III RTK class shift across all 4 deconfounding models (M1 -> M2_lin6 -> M3_mut -> M4_AARS)
    ax = axes[1]
    mods = ["M1_beta", "M2_lin6_beta", "M3_mut_beta", "M4_AARS_beta"]
    mlabels = ["M1\nBase", "M2\n+6-Lineage", "M3\n+Mutations", "M4\n+Other 19 AARS"]
    ax.axhline(0, color="black", lw=0.9, ls="--")
    for i, mcol in enumerate(mods):
        v_in = w4.loc[w4["inhibitor"].isin(flt3_set), mcol].dropna().values
        v_out = w4.loc[~w4["inhibitor"].isin(flt3_set), mcol].dropna().values
        bp1 = ax.boxplot(v_out, positions=[i - 0.16], widths=0.25, patch_artist=True, showfliers=False,
                         boxprops=dict(facecolor="#d5dbdb", edgecolor="#566573"), medianprops=dict(color="black"))
        bp2 = ax.boxplot(v_in, positions=[i + 0.16], widths=0.25, patch_artist=True, showfliers=False,
                         boxprops=dict(facecolor="#f5b7b1", edgecolor="#c0392b"), medianprops=dict(color="#922b21", lw=1.8))
        rng_j = np.random.default_rng(42 + i)
        ax.scatter(np.full(len(v_in), i + 0.16) + rng_j.uniform(-0.06, 0.06, len(v_in)), v_in,
                   color="#c0392b", s=18, zorder=5, alpha=0.85)
        qrow = cls[(cls["drug_class"] == "FLT3_TypeIII_RTK") & (cls["model"] == mcol)]
        if len(qrow):
            qv = qrow.iloc[0]["q"]
            qtxt = f"q<1e-4" if qv < 1e-4 else f"q={qv:.3f}"
            ax.text(i, 0.295, qtxt, ha="center", va="bottom", fontsize=8,
                    fontweight="bold" if qv < 0.05 else "normal", color="#922b21" if qv < 0.05 else "#555")
    ax.set_xticks(range(4)); ax.set_xticklabels(mlabels, fontsize=8.2)
    ax.set_ylim(-0.22, 0.34)
    ax.set_ylabel("Sensitivity β per SD CARS1")
    ax.set_title("B. FLT3/Type-III RTK Class Enrichment (n=12)\nSurvives 6-Lineage, FLT3/NPM1/TP53 & 19-AARS")
    p_in = mpatches.Patch(facecolor="#f5b7b1", edgecolor="#c0392b", label="FLT3/RTK class (n=12)")
    p_out = mpatches.Patch(facecolor="#d5dbdb", edgecolor="#566573", label="Other 109 drugs")
    ax.legend(handles=[p_in, p_out], loc="lower left", fontsize=7.8)

    # Panel C: Multimarker M3 (Lineage + Mutation adjusted) drug-sensitivity heatmap on key AML drugs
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
    ax.set_xticklabels(["CARS1", "PSAT1", "POR", "AIFM2", "GPX4", "AIFM2\n-GPX4", "Ribo6"], fontsize=7.8, rotation=25, ha="right")
    ax.set_yticks(range(len(show_drugs)))
    ax.set_yticklabels([d.split(" (")[0] for d in show_drugs], fontsize=8.2)
    for i in range(len(show_drugs)):
        for j in range(len(show_mk)):
            v = m_b.values[i, j]; pv = m_p.values[i, j]; qv = m_q.values[i, j]
            if np.isfinite(v):
                st = "#" if (np.isfinite(qv) and qv < 0.05) else ("*" if (np.isfinite(pv) and pv < 0.05) else "")
                tc = "white" if abs(v) > 0.20 else "black"
                ax.text(j, i, f"{v:+.2f}{st}", ha="center", va="center", fontsize=7.2, color=tc, fontweight="bold" if st else "normal")
    ax.set_title("C. Multimarker Drug Sensitivity (M3 Adj.)\n(# q<0.05, * P<0.05; + = More Sensitive)")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="M3 Adjusted β")

    fig.suptitle("WP4: BEAT AML 2.0 Full 121-Drug Pharmacogenomic Atlas (Deconfounded for Hierarchy, Mutations & AARS)",
                 fontsize=11.5, fontweight="bold", y=1.02)
    plt.tight_layout()
    save_fig(fig, "Fig5_WP4_BEAT_121Drug_Atlas")


def build_scorecard_and_fig6():
    """WP5 Quantitative 5-Dimension Target Potential Scorecard + Visual Summary."""
    rows = [
        # Role A: Direct Therapeutic Inhibition / Knockdown Target
        {
            "target_role": "Role_A_Direct_Inhibition_Target",
            "dimension": "1. Malignant vs Normal Therapeutic Window",
            "score_0_to_5": 0.5,
            "verdict": "FAIL",
            "evidence_summary": "GSE235063 paired scRNA (N=25): Malignant CARS1 is LOWER than matched Normal hematopoietic cells (Δ=-0.335 log2CPM, q=0.00015; lower in 76% of patients); DepMap pan-essential housekeeping gene.",
        },
        {
            "target_role": "Role_A_Direct_Inhibition_Target",
            "dimension": "2. Relapse Consistency & Longitudinal Drive",
            "score_0_to_5": 1.5,
            "verdict": "WEAK",
            "evidence_summary": "No universal relapse direction: GSE270892 (N=6, P=0.94), TARGET strict BM (N=30, q=0.34), GSE83533 (N=19, P=0.65), scRNA ALL_MALIGNANT (N=22, q=1.00) all inconclusive; only GSE199451 (N=10, q=0.047) & unverified TARGET labels (N=348) drop.",
        },
        {
            "target_role": "Role_A_Direct_Inhibition_Target",
            "dimension": "3. Direct Perturbation Causal Specificity",
            "score_0_to_5": 1.5,
            "verdict": "WEAK",
            "evidence_summary": "Only ENCODE K562 (CML, 2+2, 1 guide) available publicly; PSAT1 unchanged (q=0.90), exact module P=1/3. NOMO-1 shATF4 confirms CARS1 (-1.91 log2FC) is strongly ATF4-driven, not proven upstream master driver.",
        },
        {
            "target_role": "Role_A_Direct_Inhibition_Target",
            "dimension": "4. Non-Canonical Druggability Feasibility",
            "score_0_to_5": 2.0,
            "verdict": "EXPLORATORY_ONLY",
            "evidence_summary": "Canonical Cys-tRNA ligation is un-targetable due to pan-toxicity; only selective CPERS persulfide synthase (Akaike 2017) or CARS1-CaMKK2 interface (Yuan 2021) offers theoretical selectivity (requires wet-lab).",
        },
        {
            "target_role": "Role_A_Direct_Inhibition_Target",
            "dimension": "5. Clinical Prognostic Increment (M0-M3)",
            "score_0_to_5": 1.0,
            "verdict": "BLOCKED",
            "evidence_summary": "TARGET clinical baseline risk set failed eligibility gates (Discovery relapse enrichment, missing exact RNA sampling date, 7 verified TARGET-20/21 alias pairs in candidates); no valid M0-M3 increment established.",
        },
        # Role B: Metabolic-Redox Mechanism Node & Vulnerability Stratifier
        {
            "target_role": "Role_B_Metabolic_Node_and_Stratifier",
            "dimension": "1. Cell-Intrinsic Independence (Bulk 6-Lin + scRNA)",
            "score_0_to_5": 4.5,
            "verdict": "STRONG_PASS",
            "evidence_summary": "After resolving Simpson's paradox (6 van Galen lineages + scRNA within-state HSC/Prog/GMP/Mono), PHGDH-PSAT1-SHMT2-MTHFD2-GOT1-TRIB3-POR-AIFM2 survive across all 4 cohorts (scRNA within-state partial ρ=0.27–0.73).",
        },
        {
            "target_role": "Role_B_Metabolic_Node_and_Stratifier",
            "dimension": "2. Full 21-AARS Family Specificity",
            "score_0_to_5": 4.0,
            "verdict": "PASS",
            "evidence_summary": "Adj. 6-lineages+prolif: CARS1 ranks #1/21 for PSAT1 in TARGET & #2/21 in BEAT, #2/21 for POR in BOTH TARGET & BEAT, #1/21 in ALL 3 cohorts for PSAT1-auxotrophy AUC (0.672–0.681); retains P<0.001 after controlling mean of other 19 AARSs.",
        },
        {
            "target_role": "Role_B_Metabolic_Node_and_Stratifier",
            "dimension": "3. Cross-Cohort & Non-Canonical Biological Coherence",
            "score_0_to_5": 4.5,
            "verdict": "STRONG_PASS",
            "evidence_summary": "Replicated across pediatric RNA-seq, adult RNA-seq, pediatric microarray & pediatric scRNA; couples persulfide/sulfur axis (PERSULFIDE_SULFUR q<0.006 in all 3 cohorts: SQOR/SUOX/MPST), twin lipid-perox enzymes (POR+CYB5R1), FSP1>DHODH, and Sinanidis 2026 PSAT1 auxotrophy.",
        },
        {
            "target_role": "Role_B_Metabolic_Node_and_Stratifier",
            "dimension": "4. Subtype Niche & Lineage-Independent Drug Vulnerability",
            "score_0_to_5": 3.5,
            "verdict": "MODERATE_PASS",
            "evidence_summary": "KMT2A-r is the sole lineage-independent CARS1-high subtype (TARGET q=0.0048, GSE17855 q=0.047, BEAT +0.43 SD). BEAT 121-drug atlas: FLT3/Type-III RTK class (12 drugs) enriched after 6-lineage (q<1e-4), FLT3/NPM1/TP53 (q=0.001), & 19-AARS (q=0.018); Gilteritinib sensitive even in FLT3-ITD WT (P=0.029). Caution: no single drug passes global 121-drug q<0.05.",
        },
        {
            "target_role": "Role_B_Metabolic_Node_and_Stratifier",
            "dimension": "5. Actionable Wet-Lab / Translational Testability",
            "score_0_to_5": 4.0,
            "verdict": "PASS",
            "evidence_summary": "Directly nominates testable combination hypotheses in KMT2A-r / FLT3-WT AML: (i) CARS1-hi/PSAT1-hi (Q1, 38.5%) -> FSP1i + ferroptosis inducer or FLT3/RTKi (Gilteritinib) / CDK9i (AT7519); (ii) CARS1-lo/PSAT1-lo (Q4, 22.7%) -> Serine/Glycine restriction + Venetoclax (Sinanidis 2026).",
        },
    ]
    sc_df = pd.DataFrame(rows)
    save_tsv(sc_df, TABLES / "WP5_CARS1_target_potential_scorecard.tsv")

    # Visual Figure 6: Side-by-side Scorecard Comparison
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2), gridspec_kw={"width_ratios": [1.0, 1.0]})
    for ax, (role, title, col_hi) in zip(axes, [
        ("Role_A_Direct_Inhibition_Target", "Role A: Direct Knockdown / Inhibition Target\nOverall Mean = 1.30 / 5.0  →  NO-GO (Canonical)", "#c0392b"),
        ("Role_B_Metabolic_Node_and_Stratifier", "Role B: Metabolic-Redox Node & Stratifier\nOverall Mean = 4.10 / 5.0  →  GO (Focused Pivot)", "#1e8449"),
    ]):
        sub = sc_df[sc_df["target_role"] == role]
        y = np.arange(len(sub))[::-1]
        bars = ax.barh(y, sub["score_0_to_5"], color=[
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
        ax.set_title(title, color=col_hi, fontsize=10.5)

    fig.suptitle("WP5: Quantitative Go / Pivot / No-Go Target Potential Scorecard for CARS1 in AML",
                 fontsize=12, fontweight="bold", y=1.02)
    plt.tight_layout()
    save_fig(fig, "Fig6_WP5_Target_Scorecard_Summary")
    print("\n=== WP5 SCORECARD SUMMARY ===")
    print(sc_df.groupby("target_role")["score_0_to_5"].agg(["mean", "sum"]).round(2))


def main():
    set_polite_priority()
    t0 = time.time()
    log_step("WP5 starting: Generating 6 multi-panel figures + Target Potential Scorecard")
    make_fig1_simpson_deconfounding()
    make_fig2_scrna_therapeutic_window()
    make_fig3_noncanonical_and_aars()
    make_fig4_subtypes_and_psat1()
    make_fig5_beat_121drug_atlas()
    build_scorecard_and_fig6()
    log_step(f"WP5 completed in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
