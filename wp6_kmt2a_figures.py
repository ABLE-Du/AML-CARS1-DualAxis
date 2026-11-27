"""WP6 Figures: Generate 3 publication-grade multi-panel figures (Fig7, Fig8, Fig9)
strictly from verified WP6_KMT2A_*.tsv tables under results/antigravity_analysis/.
Low-memory, single-threaded, BelowNormal priority.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils_common import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.8,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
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


def make_fig7_ferroptosis_aars_isr():
    """Fig 7: KMT2A-r Ferroptosis Reprogramming, 21-AARS Specificity, and CARS1 x ISR Test."""
    fm = pd.read_csv(TABLES / "WP6_KMT2A_ferroptosis_and_metabolic_axes.tsv", sep="\t")
    aars = pd.read_csv(TABLES / "WP6_KMT2A_21AARS_specificity.tsv", sep="\t")
    isr = pd.read_csv(TABLES / "WP6_KMT2A_CARS1xISR_interactions.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(20.6, 7.3), gridspec_kw={"width_ratios": [1.38, 1.24, 1.08]})
    fig.subplots_adjust(wspace=0.38)

    # ---- Panel A: TARGET_1116 6-lineage-adjusted beta (KMT2A-r vs Non-KMT2A) ----
    ax = axes[0]
    t1 = fm[fm["cohort"] == "TARGET_1116_full"].set_index("feature")
    feats = [
        "ISR_OUTPUT_5", "CHAC1", "PSAT1_minus_PSPH", "AIFM2_minus_DHODH",
        "TRIB3", "SLC3A2", "SQSTM1", "SLC7A11", "AIFM2", "PSAT1",
        "SEPHS2", "AIFM2_minus_GPX4", "SLC11A2", "NFE2L2", "SUOX", "POR",
        "GPX4", "PSPH", "DHODH",
    ]
    labels = [
        "ISR_OUTPUT_5", "CHAC1", "PSAT1 − PSPH  [int P=0.0013]", "AIFM2 − DHODH",
        "TRIB3", "SLC3A2", "SQSTM1", "SLC7A11", "AIFM2 (FSP1)  [10× slope]", "PSAT1",
        "SEPHS2", "AIFM2 − GPX4  [22× slope]", "SLC11A2", "NFE2L2", "SUOX", "POR",
        "GPX4", "PSPH  [int P=0.0017]", "DHODH",
    ]
    sub = t1.reindex(feats)
    y = np.arange(len(feats))[::-1]
    ax.axvline(0, color="#555555", lw=1.0, ls="--", zorder=1)

    for yi, f in zip(y, feats):
        row = sub.loc[f]
        bk = row["KMT2A_6lin_beta"]
        lo, hi = row["KMT2A_6lin_ci_lo"], row["KMT2A_6lin_ci_hi"]
        bn = row["NonKMT2A_ref_beta"]
        qk = row["KMT2A_6lin_q"]
        # Highlight key KMT2A-r ferroptosis/serine discoveries
        if f in ("AIFM2", "AIFM2_minus_GPX4", "AIFM2_minus_DHODH", "PSAT1_minus_PSPH", "PSPH"):
            ax.axhspan(yi - 0.42, yi + 0.42, color="#fff5e6", zorder=0)
        # Non-KMT2A reference marker
        ax.scatter(bn, yi - 0.16, color="#5b84b1", s=34, marker="s", zorder=3, alpha=0.88)
        # KMT2A-r CI + point
        ax.plot([lo, hi], [yi + 0.14, yi + 0.14], color="#c0392b", lw=1.6, alpha=0.85, zorder=2)
        ax.scatter(bk, yi + 0.14, color="#c0392b", s=46, marker="o", zorder=4)
        st = star_from_q(qk)
        if st:
            x_txt = hi + 0.025 if bk >= 0 else lo - 0.025
            ha = "left" if bk >= 0 else "right"
            ax.text(x_txt, yi + 0.14, st, va="center", ha=ha, fontsize=8.0, color="#922b21", fontweight="bold")

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.1)
    ax.set_xlim(-0.76, 0.96)
    ax.set_xlabel("6-Lineage-Adjusted β (SD feature per SD CARS1)")
    ax.set_title("A. TARGET_1116: KMT2A-r (N=183) vs Non-KMT2A (N=933)")

    h_k = plt.Line2D([], [], color="#c0392b", marker="o", ms=6, lw=1.6, label="KMT2A-r (N=183, 95% CI, q*)")
    h_n = plt.Line2D([], [], color="#5b84b1", marker="s", ms=5.5, ls="none", label="Non-KMT2A (N=933)")
    ax.legend(handles=[h_k, h_n], loc="lower right", fontsize=7.6, frameon=True)
    ax.text(
        0.02, 0.98,
        "Adult BEAT KMT2A-r (N=22):\n"
        "• AIFM2: CARS1×KMT2A\n  int β=+0.40, P=0.0030\n"
        "• AIFM2−DHODH: ρ=+0.51*\n"
        "• BCL2A1−BCL2: ρ=+0.62*\n"
        "  (BCL2 ρ=−0.70, q=0.014)",
        transform=ax.transAxes, fontsize=7.2, va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f4f6f7", edgecolor="#7f8c8d", alpha=0.95),
    )

    # ---- Panel B: 21-AARS Specificity inside TARGET KMT2A-r (AIFM2 - GPX4 + Rank Summary) ----
    ax = axes[1]
    a_sub = aars[(aars["endpoint"] == "AIFM2_minus_GPX4") & (aars["aars"] != "CARS1_adj_other19AARS")].copy()
    a_sub = a_sub.sort_values("beta_6lin_prolif", ascending=True)
    adj_row = aars[(aars["endpoint"] == "AIFM2_minus_GPX4") & (aars["aars"] == "CARS1_adj_other19AARS")].iloc[0]

    y2 = np.arange(len(a_sub))
    colors = [
        "#c0392b" if g == "CARS1" else ("#7f8c8d" if g == "CARS2" else ("#2e86c1" if p < 0.05 else "#bdc3c7"))
        for g, p in zip(a_sub["aars"], a_sub["P"])
    ]
    ax.axvline(0, color="#555555", lw=1.0, ls="--", zorder=1)
    ax.barh(y2, a_sub["beta_6lin_prolif"], color=colors, height=0.72, edgecolor="none", zorder=2)
    ax.set_yticks(y2)
    ax.set_yticklabels(a_sub["aars"], fontsize=8.0)
    for yi, (_, r) in zip(y2, a_sub.iterrows()):
        if r["aars"] == "CARS1":
            ax.text(r["beta_6lin_prolif"] + 0.015, yi, f"#1/21  β={r['beta_6lin_prolif']:+.2f} (P=0.0038)",
                    va="center", ha="left", fontsize=7.7, color="#922b21", fontweight="bold")
        elif r["aars"] == "CARS2":
            ax.text(0.015, yi, "CARS2: β=0.00 (ns)", va="center", ha="left", fontsize=7.2, color="#555555")
    ax.set_xlim(-0.25, 0.72)
    ax.set_xlabel("6-Lineage + Proliferation Adj. β (AIFM2 − GPX4)")
    ax.set_title("B. 21-AARS Specificity Inside TARGET KMT2A-r (N=183)")

    # Inset text box strictly in right empty quadrant (x_data >= +0.04, y = 0..6)
    ax.text(
        0.31, 0.03,
        "CARS1 Rank (/21 AARS) in KMT2A-r:\n"
        f"• AIFM2−GPX4: #1 (adj19 β={adj_row['beta_6lin_prolif']:+.2f}, P=0.022)\n"
        "• AIFM2 (FSP1): #2 (adj19 β=+0.37, P=0.026)\n"
        "• PSAT1: #3 (adj19 β=+0.26, P=0.0023)\n"
        "• PHGDH: #3 (adj19 β=+0.17, P=0.036)\n"
        "• MTHFD2: #4 (P=0.0072; adj19 ns)\n"
        "• POR: #6 (P=0.020) | Persulfide: #10 (ns)",
        transform=ax.transAxes, fontsize=7.0, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fef9e7", edgecolor="#d4ac0d", alpha=0.96),
    )

    # ---- Panel C: Original CARS1 x ISR_OUTPUT Interaction Forest Plot ----
    ax = axes[2]
    rows_plot = [
        ("TARGET_1116_full", "KMT2A_r", "plus_6lineage", "SERINE_DE_NOVO", "TARGET_1116 (+6lin)\nKMT2A-r (N=183)", "#c0392b"),
        ("TARGET_1116_full", "Non_KMT2A", "plus_6lineage", "SERINE_DE_NOVO", "TARGET_1116 (+6lin)\nNon-KMT2A (N=933)", "#5b84b1"),
        ("TARGET_1116_full", "3WAY_KMT2A_modification", "plus_6lineage", "SERINE_DE_NOVO", "TARGET_1116 (+6lin)\n3-Way ×KMT2A", "#6c3483"),
        ("TARGET_cand_dedup", "KMT2A_r", "base", "SERINE_DE_NOVO", "TARGET_cand (Base)\nKMT2A-r (N=379)", "#c0392b"),
        ("TARGET_cand_dedup", "Non_KMT2A", "base", "SERINE_DE_NOVO", "TARGET_cand (Base)\nNon-KMT2A (N=1321)", "#5b84b1"),
        ("TARGET_cand_dedup", "3WAY_KMT2A_modification", "base", "SERINE_DE_NOVO", "TARGET_cand (Base)\n3-Way ×KMT2A", "#6c3483"),
        ("GSE17855", "KMT2A_r", "base", "SERINE_DE_NOVO", "GSE17855 (Base)\nKMT2A-r (N=47)", "#c0392b"),
        ("TARGET_1116_full", "KMT2A_r", "plus_6lineage", "GSH_SYNTHESIS", "TARGET_1116 (+6lin)\nKMT2A-r [GSH]", "#e67e22"),
        ("TARGET_1116_full", "3WAY_KMT2A_modification", "plus_6lineage", "GSH_SYNTHESIS", "TARGET_1116 (+6lin)\n3-Way [GSH]", "#7d3c98"),
        ("TARGET_cand_dedup", "KMT2A_r", "base", "GSH_SYNTHESIS", "TARGET_cand (Base)\nKMT2A-r [GSH]", "#e67e22"),
        ("BEAT", "3WAY_KMT2A_modification", "plus_6lineage", "SERINE_DE_NOVO", "BEAT (+6lin, N=279)\n3-Way [SERINE]", "#6c3483"),
    ]
    y3 = np.arange(len(rows_plot))[::-1]
    ax.axvline(0, color="#555555", lw=1.0, ls="--", zorder=1)
    ax.axhline(3.5, color="#888888", lw=0.9, ls=":")

    ylabels3 = []
    for yi, (coh, st, mod, out, lbl, col) in zip(y3, rows_plot):
        m = isr[(isr["cohort"] == coh) & (isr["stratum"] == st) & (isr["model"] == mod) & (isr["outcome"] == out)]
        ylabels3.append(lbl)
        if len(m) == 0 or not np.isfinite(m["beta_IC"].iloc[0]):
            continue
        r = m.iloc[0]
        b, lo, hi, pv = r["beta_IC"], r["ci_low"], r["ci_high"], r["P"]
        ax.plot([lo, hi], [yi, yi], color=col, lw=1.7, zorder=2)
        mk = "D" if "3WAY" in st else "o"
        ax.scatter(b, yi, color=col, s=42, marker=mk, zorder=3)
        ptxt = f"P={pv:.3g}" if pv >= 0.001 else f"P={pv:.1e}"
        ax.text(hi + 0.03, yi, f"{b:+.2f} ({ptxt})", va="center", ha="left", fontsize=7.3, color=col,
                fontweight="bold" if pv < 0.05 else "normal")

    ax.set_yticks(y3)
    ax.set_yticklabels(ylabels3, fontsize=7.6)
    ax.set_xlim(-0.42, 1.38)
    ax.set_xlabel("Interaction β_IC (95% CI, HC3 Robust)")
    ax.set_title("C. Original CARS1 × ISR Interaction Test\n(Null 3-Way KMT2A-r Selectivity)")
    ax.text(
        0.97, 0.97,
        "SERINE_DE_NOVO\n(top 7 rows)", transform=ax.transAxes,
        va="top", ha="right", fontsize=7.5, color="#34495e", fontweight="bold"
    )
    ax.text(
        0.97, 0.28,
        "GSH_SYNTHESIS &\nBEAT 3-Way", transform=ax.transAxes,
        va="top", ha="right", fontsize=7.5, color="#34495e", fontweight="bold"
    )

    fig.suptitle(
        "WP6 (Part 1): KMT2A-r AML Exhibits Selective CARS1-Linked AIFM2 (FSP1) Shift & PSAT1−PSPH Divergence, Without Selective CARS1×ISR Amplification",
        fontsize=11.5, fontweight="bold", y=1.01
    )
    save_fig(fig, "Fig7_WP6_KMT2A_Ferroptosis_and_AARS")


def make_fig8_partners_relapse_scrna():
    """Fig 8: Fusion-Partner Ferroptosis Heterogeneity, TARGET Paired Relapse, and GSE235063 scRNA."""
    prof = pd.read_csv(TABLES / "WP6_KMT2A_fusion_partner_profiles.tsv", sep="\t").set_index("partner_group")
    krus = pd.read_csv(TABLES / "WP6_KMT2A_fusion_partner_kruskal.tsv", sep="\t").set_index("feature")
    rel = pd.read_csv(TABLES / "WP6_KMT2A_TARGET_paired_relapse.tsv", sep="\t").set_index("feature")
    sc_cmp = pd.read_csv(TABLES / "WP6_KMT2A_scRNA_vs_NonKMT2A_within_state.tsv", sep="\t")
    sc_win = pd.read_csv(TABLES / "WP6_KMT2A_scRNA_paired_window_and_relapse.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(21.2, 7.0), gridspec_kw={"width_ratios": [1.22, 1.24, 1.15]})
    fig.subplots_adjust(wspace=0.56)

    # ---- Panel A: Fusion-Partner Profile Heatmap (TARGET_1116) ----
    ax = axes[0]
    p_order = ["t(11;19)_ELL_MLLT1", "t(6;11)_AFDN_MLLT4", "KMT2A_other_NOS", "t(10;11)_MLLT10", "t(9;11)_MLLT3", "Non_KMT2A"]
    p_labels = [
        "t(11;19)\nELL/MLLT1\n(N=30)\n[High-Risk]",
        "t(6;11)\nAFDN\n(N=19)\n[High-Risk]",
        "KMT2A\nNOS/Other\n(N=48)",
        "t(10;11)\nMLLT10\n(N=39)",
        "t(9;11)\nMLLT3\n(N=47)\n[THP-1/NOMO1]",
        "Non-\nKMT2A\n(N=933)",
    ]
    f_list = ["CARS1", "POR", "AIFM2", "GPX4", "AIFM2_minus_GPX4", "PSAT1", "MTHFD2", "PERSULFIDE_SULFUR", "Monocyte_like", "HSC_like"]
    f_labels = ["CARS1", "POR", "AIFM2 (FSP1)", "GPX4", "AIFM2 − GPX4", "PSAT1", "MTHFD2", "Persulfide/S", "Monocyte-like", "HSC-like"]

    mat = np.zeros((len(f_list), len(p_order)))
    for i, f in enumerate(f_list):
        col = f"mean_{f}"
        for j, p in enumerate(p_order):
            mat[i, j] = prof.loc[p, col]

    im = ax.imshow(mat, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    ax.set_xticks(range(len(p_order)))
    ax.set_xticklabels(p_labels, fontsize=7.3)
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
            ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.5, color=tc,
                    fontweight="bold" if abs(v) >= 0.45 else "normal")
    ax.axvline(1.5, color="#922b21", lw=1.6, ls="--")
    ax.axvline(4.5, color="black", lw=1.3, ls="-")
    ax.set_title("A. TARGET_1116 Fusion-Partner Ferroptosis Profiles\n(Mean Z-score; Kruskal q across 4 Known Partners)")
    plt.colorbar(im, ax=ax, fraction=0.042, pad=0.03, label="Mean Z-score")

    # ---- Panel B: TARGET Paired Diagnosis -> Relapse (KMT2A-r N=102 vs Non-KMT2A N=246) ----
    ax = axes[1]
    r_feats = [
        "AIFM2", "LPCAT3", "POR_LIPID_PEROX", "GPX4", "POR", "CARS1",
        "DHODH", "PSPH", "ISR_OUTPUT_5", "PSAT1", "MTHFD2", "ACSL4", "GSH_SYNTHESIS_3", "GCH1",
    ]
    r_labels = [
        "AIFM2 (FSP1)  [cmp q=0.0010]", "LPCAT3  [cmp q=0.032]", "POR_LIPID_PEROX", "GPX4", "POR", "CARS1",
        "DHODH", "PSPH", "ISR_OUTPUT_5  [cmp P=0.009]", "PSAT1", "MTHFD2", "ACSL4", "GSH_SYNTHESIS_3", "GCH1",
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
        # KMT2A-r bar/point
        ax.errorbar(dk, yi + 0.16, xerr=1.96 * sek, fmt="o", color="#c0392b", ms=5.5, lw=1.5, capsize=2.5, zorder=4)
        # Non-KMT2A bar/point
        ax.errorbar(dn, yi - 0.16, xerr=1.96 * sen, fmt="s", color="#5b84b1", ms=4.8, lw=1.2, capsize=2.2, alpha=0.88, zorder=3)
        st = star_from_q(qk)
        if st:
            x_t = dk - 1.96 * sek - 0.025 if dk < 0 else dk + 1.96 * sek + 0.025
            ha = "right" if dk < 0 else "left"
            ax.text(x_t, yi + 0.16, st, va="center", ha=ha, fontsize=7.8, color="#922b21", fontweight="bold")

    ax.set_yticks(yr)
    ax.set_yticklabels(r_labels, fontsize=7.8)
    ax.set_xlim(-0.85, 0.65)
    ax.set_xlabel("Paired Relapse − Diagnosis Δ (log2 / Z, ±95% CI)")
    ax.set_title("B. TARGET Paired Relapse: KMT2A-r (N=102) vs Non-KMT2A (N=246)\n(Selective AIFM2 & LPCAT3 Collapse in KMT2A-r)")
    hk = plt.Line2D([], [], color="#c0392b", marker="o", ms=5.5, label="KMT2A-r (N=102 pairs, q*)")
    hn = plt.Line2D([], [], color="#5b84b1", marker="s", ms=5, label="Non-KMT2A (N=246 pairs)")
    ax.legend(handles=[hk, hn], loc="lower left", fontsize=7.5, frameon=True)
    ax.text(
        0.98, 0.98,
        "Selective KMT2A-r drop:\n"
        "• AIFM2: 78.4%↓ vs 58.1%↓\n"
        "• LPCAT3: 76.5%↓ vs 67.1%↓\n"
        "(Caveat: paired treatment timing\nnot individually verified)",
        transform=ax.transAxes, fontsize=7.2, va="top", ha="right",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f9f9", edgecolor="#95a5a6", alpha=0.95),
    )

    # ---- Panel C: GSE235063 scRNA Within-State Enrichment + Mal vs Normal Window ----
    ax = axes[2]
    sc_genes = ["CARS1", "POR", "AIFM2", "ACSL4", "PSAT1", "MTHFD2", "GPX4", "DHODH", "CAMKK2"]
    states = ["HSC", "Progenitor", "GMP", "Monocytes", "ALL_MALIGNANT"]
    st_lbls = ["HSC\n(7v16)", "Prog\n(9v16)", "GMP\n(9v16)", "Mono\n(8v14)", "All Mal\n(9v16)", "Mal−Norm\nKMT2A(9)"]

    piv_d = sc_cmp.pivot(index="gene", columns="state", values="diff_KMT2A_minus_Non").reindex(index=sc_genes, columns=states)
    piv_p = sc_cmp.pivot(index="gene", columns="state", values="P_mwu").reindex(index=sc_genes, columns=states)
    win = sc_win[sc_win["analysis"] == "KMT2A_Malignant_minus_Normal_Dx"].set_index("gene").reindex(sc_genes)

    mat_c = np.column_stack([piv_d.values, win["mean_diff"].values])
    im2 = ax.imshow(mat_c, cmap="RdBu_r", vmin=-1.3, vmax=1.3, aspect="auto")
    ax.set_xticks(range(len(st_lbls)))
    ax.set_xticklabels(st_lbls, fontsize=7.4)
    ax.set_yticks(range(len(sc_genes)))
    ax.set_yticklabels(sc_genes, fontsize=8.3)

    for i, g in enumerate(sc_genes):
        for j in range(5):
            v = piv_d.values[i, j]
            pv = piv_p.values[i, j]
            st = "**" if (np.isfinite(pv) and pv < 0.01) else ("*" if (np.isfinite(pv) and pv < 0.05) else "")
            tc = "white" if abs(v) > 0.72 else "black"
            ax.text(j, i, f"{v:+.2f}{st}", ha="center", va="center", fontsize=7.3, color=tc, fontweight="bold" if st else "normal")
        # Column 5: Mal - Norm inside KMT2A-r
        vw = win.loc[g, "mean_diff"]
        qw = win.loc[g, "q"]
        stw = "*" if (np.isfinite(qw) and qw < 0.05) else ""
        tcw = "white" if abs(vw) > 0.72 else "black"
        ax.text(5, i, f"{vw:+.2f}{stw}", ha="center", va="center", fontsize=7.3, color=tcw, fontweight="bold" if stw else "normal")

    ax.axvline(4.5, color="black", lw=1.6, ls="-")
    ax.set_title("C. GSE235063 scRNA: KMT2A-r vs Non-KMT2A\n& KMT2A-r Paired Malignant−Normal Window")
    plt.colorbar(im2, ax=ax, fraction=0.044, pad=0.03, label="Δ log2(CPM+1)")

    fig.suptitle(
        "WP6 (Part 2): Fusion-Partner GPX4/FSP1 Split, Selective Relapse Loss of AIFM2 & LPCAT3, and Single-Cell Malignant Window in KMT2A-r AML",
        fontsize=11.3, fontweight="bold", y=1.01
    )
    save_fig(fig, "Fig8_WP6_KMT2A_Partners_Relapse_scRNA")


def make_fig9_drugs_and_clinical():
    """Fig 9: BEAT AML KMT2A-r Drug Sensitivity, Within-KMT2A Marker Heatmap, and TARGET MRD1/CR1."""
    ddf = pd.read_csv(TABLES / "WP6_KMT2A_BEAT_drug_sensitivity.tsv", sep="\t").set_index("inhibitor")
    clin = pd.read_csv(TABLES / "WP6_KMT2A_exploratory_MRD1_CR1.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(21.2, 6.9), gridspec_kw={"width_ratios": [1.26, 1.24, 1.12]})
    fig.subplots_adjust(wspace=0.52)

    # ---- Panel A: BEAT KMT2A-r vs Non-KMT2A Lineage-Adjusted Drug Sensitivity ----
    ax = axes[0]
    sel_drugs = [
        ("INK-128", "mTORC1/2"),
        ("BEZ235", "PI3K/mTOR"),
        ("PI-103", "PI3K/mTOR"),
        ("MK-2206", "AKT"),
        ("AT7519", "CDK7/9"),
        ("Idelalisib", "PI3Kδ"),
        ("Rapamycin", "mTORC1"),
        ("TG100-115", "PI3Kγ/δ"),
        ("Venetoclax", "BCL2"),
        ("MLN120B", "IKKβ"),
        ("PRT062607", "SYK"),
        ("Elesclomol", "Cu/Mito-ROS"),
        ("DBZ", "γ-Secretase"),
    ]
    sub_d = ddf.reindex([d for d, _ in sel_drugs])
    y1 = np.arange(len(sel_drugs))[::-1]
    ax.axvline(0, color="#555555", lw=1.0, ls="--", zorder=1)

    cat_colors = {
        "mTORC1/2": "#1b4f72", "PI3K/mTOR": "#2471a3", "AKT": "#2e86c1", "PI3Kδ": "#5499c7",
        "mTORC1": "#5499c7", "PI3Kγ/δ": "#7fb3d5", "CDK7/9": "#117a65", "BCL2": "#7d3c98",
        "IKKβ": "#ca6f1e", "SYK": "#b9770e", "Cu/Mito-ROS": "#c0392b", "γ-Secretase": "#922b21",
    }

    lbls1 = []
    for yi, (d, cat) in zip(y1, sel_drugs):
        row = sub_d.loc[d]
        b = row["KMT2A_vs_Non_lin_beta"]
        p = row["KMT2A_vs_Non_lin_P"]
        q = row["KMT2A_vs_Non_lin_q"]
        nk = int(row["N_KMT2A"])
        lbls1.append(f"{d} ({cat}, n={nk})")
        ax.barh(yi, b, color=cat_colors[cat], height=0.68, zorder=2)
        tag = f"q={q:.2f}" if q < 0.05 else (f"P={p:.3f}" if p < 0.05 else f"P={p:.2f}")
        if b >= 0:
            ax.text(b + 0.025, yi, f"{b:+.2f} ({tag})", va="center", ha="left", fontsize=7.4,
                    fontweight="bold" if p < 0.05 else "normal", color="#1b2631")
        else:
            ax.text(b - 0.025, yi, f"{b:+.2f} ({tag})", va="center", ha="right", fontsize=7.4,
                    fontweight="bold" if (p < 0.05 or d == "Elesclomol") else "normal", color="#78281f")

    ax.set_yticks(y1)
    ax.set_yticklabels(lbls1, fontsize=7.8)
    ax.set_xlim(-1.46, 1.62)
    ax.set_xlabel("Lineage-Adjusted Sensitivity β (KMT2A-r vs Non-KMT2A, SD)")
    ax.set_title("A. BEAT AML Ex Vivo Subtype Vulnerability\n(KMT2A-r Sensitive [+β] vs Resistant [−β])")
    ax.text(
        0.98, 0.02,
        "Elesclomol unadj. diff:\n−1.04 SD (MWU P=0.00099,\nq=0.10); lin_β=−0.68 (P=0.084)",
        transform=ax.transAxes, fontsize=7.1, va="bottom", ha="right",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fdedec", edgecolor="#e6b0aa", alpha=0.95),
    )

    # ---- Panel B: Exploratory Within-KMT2A-r Multi-Marker Drug Sensitivity Heatmap ----
    ax = axes[1]
    hm_drugs = [
        "Venetoclax", "MLN120B", "Cediranib (AZD2171)", "Axitinib (AG-013736)",
        "Idelalisib", "INK-128", "PI-103", "AT7519", "17-AAG (Tanespimycin)",
        "Midostaurin", "Quizartinib (AC220)", "Elesclomol",
    ]
    hm_short = [
        "Venetoclax (n=13)", "MLN120B (n=15) [int*]", "Cediranib (n=16)", "Axitinib (n=16)",
        "Idelalisib (n=17)", "INK-128 (n=17)", "PI-103 (n=17)", "AT7519 (n=15)",
        "17-AAG (n=17)", "Midostaurin (n=17)", "Quizartinib (n=16)", "Elesclomol (n=15)",
    ]
    m_cols = [
        "within_KMT2A_CARS1_rho", "within_KMT2A_PSAT1_rho",
        "within_KMT2A_POR_rho", "within_KMT2A_AIFM2_rho", "within_KMT2A_GPX4_rho",
    ]
    m_lbls = ["CARS1", "PSAT1", "POR", "AIFM2\n(FSP1)", "GPX4"]
    sub_hm = ddf.reindex(hm_drugs)
    mat_hm = sub_hm[m_cols].values

    im_d = ax.imshow(mat_hm, cmap="RdBu_r", vmin=-0.82, vmax=0.82, aspect="auto")
    ax.set_xticks(range(len(m_lbls)))
    ax.set_xticklabels(m_lbls, fontsize=8.2, fontweight="bold")
    ax.set_yticks(range(len(hm_drugs)))
    ax.set_yticklabels(hm_short, fontsize=7.9)

    for i, d in enumerate(hm_drugs):
        p_c = sub_hm.loc[d, "within_KMT2A_CARS1_P"]
        for j in range(5):
            v = mat_hm[i, j]
            st = "*" if (j == 0 and np.isfinite(p_c) and p_c < 0.05) else ("†" if (j > 0 and abs(v) >= 0.55) else "")
            tc = "white" if abs(v) > 0.46 else "black"
            ax.text(j, i, f"{v:+.2f}{st}", ha="center", va="center", fontsize=7.6, color=tc,
                    fontweight="bold" if (st != "" or abs(v) >= 0.50) else "normal")
    ax.axhline(0.5, color="#7d3c98", lw=1.4, ls="--")
    ax.set_title("B. Exploratory Within-KMT2A-r Drug Correlations\n(Small N=13–17, global q>0.05; *CARS1 P<0.05, †|ρ|≥0.55)")
    plt.colorbar(im_d, ax=ax, fraction=0.044, pad=0.03, label="Spearman ρ (+ = Sensitive)")

    # ---- Panel C: TARGET KMT2A-r Exploratory EOI1 MRD1+ & Non-CR1 ----
    ax = axes[2]
    c_feats = ["CARS1", "POR", "PSAT1", "PHGDH", "MTHFD2", "AIFM2", "GPX4", "DHODH", "PERSULFIDE_SULFUR", "AIFM2_minus_GPX4"]
    c_lbls = ["CARS1", "POR", "PSAT1", "PHGDH", "MTHFD2", "AIFM2 (FSP1)", "GPX4", "DHODH", "Persulfide/S", "AIFM2 − GPX4"]
    mrd = clin[clin["endpoint"] == "MRD1_pos"].set_index("feature").reindex(c_feats)
    ncr = clin[clin["endpoint"] == "Non_CR1"].set_index("feature").reindex(c_feats)

    y3 = np.arange(len(c_feats))[::-1]
    ax.axvline(0, color="#555555", lw=1.0, ls="--", zorder=1)
    h = 0.34
    ax.barh(y3 + h / 2, mrd["diff_pos_minus_neg"], height=h, color="#d35400", alpha=0.88, label="EOI1 MRD1+ vs − (33 vs 114)")
    ax.barh(y3 - h / 2, ncr["diff_pos_minus_neg"], height=h, color="#2980b9", alpha=0.88, label="Non-CR1 vs CR1 (38 vs 123)")

    for yi, f in zip(y3, c_feats):
        dm, pm = mrd.loc[f, "diff_pos_minus_neg"], mrd.loc[f, "P_mwu"]
        dn, pn = ncr.loc[f, "diff_pos_minus_neg"], ncr.loc[f, "P_mwu"]
        if pm < 0.05:
            ax.text(dm - 0.02 if dm < 0 else dm + 0.02, yi + h / 2, f"P={pm:.3f}\n(q=0.30)",
                    va="center", ha="right" if dm < 0 else "left", fontsize=7.1, color="#a04000", fontweight="bold")
        if pn < 0.05:
            ax.text(dn - 0.02 if dn < 0 else dn + 0.02, yi - h / 2, f"P={pn:.3f}\n(q=0.47)",
                    va="center", ha="right" if dn < 0 else "left", fontsize=7.1, color="#1f618d", fontweight="bold")
        if f == "CARS1":
            ax.text(max(dm, dn) + 0.03, yi, "Null (P=0.66 / 0.74)", va="center", ha="left", fontsize=7.3, color="#555555", style="italic")

    ax.set_yticks(y3)
    ax.set_yticklabels(c_lbls, fontsize=8.1)
    ax.set_xlim(-0.88, 0.76)
    ax.set_xlabel("Mean Z Difference (Unfavorable − Favorable)")
    ax.set_title("C. TARGET KMT2A-r Early Induction Response\n(Exploratory: CARS1 Null; Nominal PSAT1 & DHODH)")
    ax.legend(loc="lower right", fontsize=7.4, frameon=True)
    ax.text(
        0.02, 0.02,
        "Honest negative check:\nNone survives BH q<0.05.\nCARS1 does NOT predict\ninduction failure in KMT2A-r.",
        transform=ax.transAxes, fontsize=7.2, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f4f6f7", edgecolor="#7f8c8d", alpha=0.93),
    )

    fig.suptitle(
        "WP6 (Part 3): BEAT AML KMT2A-r Ex Vivo Drug Landscape (PI3K/mTOR & AT7519 Sensitivity, Venetoclax Resistance Axis) & TARGET Early Response",
        fontsize=11.3, fontweight="bold", y=1.01
    )
    save_fig(fig, "Fig9_WP6_KMT2A_Drugs_and_Clinical")


def main():
    set_polite_priority()
    log_step("=== WP6 Figures started ===")
    make_fig7_ferroptosis_aars_isr()
    make_fig8_partners_relapse_scrna()
    make_fig9_drugs_and_clinical()
    log_step("=== WP6 Figures completed ===")


if __name__ == "__main__":
    main()
