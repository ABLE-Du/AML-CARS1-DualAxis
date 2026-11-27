"""Build Publication-Grade Submission Main Figures 4, 5, and 6
Unified Leukemia / Haematologica / Blood journal visual identity (300 DPI PNG + Vector PDF).
Strictly read-only on source files; embeds genuine WB strips from Figures-WB.pdf matched to raw TIFFs.
Writes ONLY inside G:/AML-CARS1/results/antigravity_analysis/manuscript/figures/.
"""
import os
import sys
import io
import warnings
warnings.filterwarnings("ignore")

sys.path.insert(0, r"G:\AML-CARS1\results\antigravity_analysis\scripts")
from utils_common import set_polite_priority, log_step, ROOT, OUT_ROOT, TABLES
set_polite_priority()

import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch, FancyBboxPatch, FancyArrowPatch

MAN_FIG = OUT_ROOT / "manuscript" / "figures"
MAN_FIG.mkdir(parents=True, exist_ok=True)
NB_INT = OUT_ROOT / "notebook_integration"
WB_PDF = ROOT / "CARS&铁死亡 笔记本电脑" / "二阶段qPCR结果" / "WB图" / "WB图" / "Figures-WB.pdf"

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
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.2,
        "xtick.labelsize": 7.2,
        "ytick.labelsize": 7.4,
        "axes.linewidth": 0.85,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def panel_badge(ax, letter, title, pad=10, fontsize=9.4):
    ax.set_title(f"{letter}   {title}", loc="left", fontweight="bold", fontsize=fontsize, pad=pad, color=PAL["ink"])


# ============================================================================
# MAIN FIGURE 4: WET-LAB FUNCTIONAL PROOF IN THP-1 & THP-1/DR + GENUINE WB
# ============================================================================
def build_main_fig4():
    log_step("Building Main_Fig4_THP1_THP1DR_Functional_Ferroptosis_and_WB ...")
    apply_journal_rc()

    df_bio = pd.read_csv(NB_INT / "WP7_cleaned_THP1_THP1dr_biochem_Fe_MDA_ROS_viab.tsv", sep="\t")
    df_qp = pd.read_csv(NB_INT / "WP7_cleaned_THP1_THP1dr_qPCR_summary.tsv", sep="\t")
    df_wb = pd.read_csv(TABLES / "WP11_WB_densitometry_quantification.tsv", sep="\t")
    df_wc = pd.read_csv(TABLES / "WP11_WB_vs_qPCR_concordance.tsv", sep="\t")

    fig = plt.figure(figsize=(17.2, 12.0), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.08, 1.05], width_ratios=[1.12, 1.0],
                           hspace=0.36, wspace=0.30, left=0.068, right=0.968, top=0.955, bottom=0.068)

    # --- Panel A (Top-Left): A1 (IC50 gradient) + A2 (2x2 Biochem/Survival Grid) ---
    subA = gs[0, 0].subgridspec(2, 2, height_ratios=[1.0, 1.0], width_ratios=[1.0, 1.0], hspace=0.46, wspace=0.34)

    # A1: Cell Survival (%) THP-1 vs THP-1/DR across conditions (top-left of A)
    conds = ["con", "cars", "era", "era+Z", "era+4"]
    clbls = ["CON", "CARS", "Era", "E+Z", "E+4PBA"]
    metrics_a = [
        ("Cell_survival_%", "Cell Survival (%)", "A1", "Survival: 4-PBA Abolishes DR Tolerance", (0, 134)),
        ("MDA", "MDA (nmol)", "A2", "Lipid Peroxidation (MDA Surge)", (0, 15.8)),
        ("Fe2+", "Intracellular Fe²⁺ (µM)", "A3", "Labile Iron Accumulation (Fe²⁺)", (0, 2.38)),
        ("ROS", "ROS (×10³ RFU)", "A4", "ROS Load (DR High Baseline 6.3×)", (0, 27.5)),
    ]
    for idx_m, (mcol, ylab, badge, ttl, ylim) in enumerate(metrics_a):
        ax = fig.add_subplot(subA[idx_m // 2, idx_m % 2])
        s1 = df_bio[(df_bio["cell_line"] == "THP-1") & (df_bio["metric"] == mcol)].set_index("condition").reindex(conds)
        s2 = df_bio[(df_bio["cell_line"] == "THP-1/DR") & (df_bio["metric"] == mcol)].set_index("condition").reindex(conds)
        scale = 1000.0 if mcol == "ROS" else 1.0
        x = np.arange(len(conds))
        w = 0.36
        ax.bar(x - w/2, s1["mean"]/scale, yerr=s1["sd"]/scale, width=w, color=PAL["navy"], alpha=0.86,
               edgecolor=PAL["ink"], lw=0.55, capsize=2.2, label="THP-1 t(9;11)")
        ax.bar(x + w/2, s2["mean"]/scale, yerr=s2["sd"]/scale, width=w, color=PAL["crimson"], alpha=0.86,
               edgecolor=PAL["ink"], lw=0.55, capsize=2.2, label="THP-1/DR (DNR-res)")
        # Highlight key p-values cleanly
        if mcol == "Cell_survival_%":
            ax.text(2.18, 53.5, "45.8%", ha="center", va="bottom", fontsize=6.1, fontweight="bold", color=PAL["crimson"])
            ax.text(4.18, 28.0, "22.9%*", ha="center", va="bottom", fontsize=6.2, fontweight="bold", color=PAL["crimson"])
            ax.text(0.03, 0.94, "Erastin IC50: KASUMI-1 2.2–4.3 µM\nTHP-1 87.2 → CARS-OE 32.8 µM (2.7×)",
                    transform=ax.transAxes, ha="left", va="top", fontsize=5.8, color=PAL["ink"],
                    bbox=dict(boxstyle="round,pad=0.20", fc="#F8FAFC", ec="#CBD5E1", lw=0.7))
        elif mcol == "MDA":
            ax.text(4.0, 13.7, "*** vs Era", ha="center", va="bottom", fontsize=6.1, fontweight="bold", color=PAL["crimson"])
        elif mcol == "Fe2+":
            ax.text(4.0, 2.08, "*** vs Era", ha="center", va="bottom", fontsize=6.1, fontweight="bold", color=PAL["crimson"])
        elif mcol == "ROS":
            ax.text(0.20, 12.2, "6.3×**", ha="center", va="bottom", fontsize=6.1, fontweight="bold", color=PAL["crimson"])
        ax.set_xticks(x)
        ax.set_xticklabels(clbls, fontsize=6.7, fontweight="bold")
        ax.set_ylabel(ylab, fontsize=7.4)
        ax.set_ylim(*ylim)
        ax.grid(axis="y", ls=":", alpha=0.45)
        if idx_m == 1:
            ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.3, loc="upper left")
        panel_badge(ax, badge, ttl, pad=6, fontsize=8.3)

    # --- Panel B (Top-Right): Cleaned 15-Gene Mechanistic qPCR Heatmap ---
    axB = fig.add_subplot(gs[0, 1])
    genes_q = ["CARS", "ATF4", "CHAC1", "HMOX1", "TFRC", "ACSL4", "ABCB1",
               "CBS", "CTH", "MAT2A", "SLC7A11", "GCLC", "GSS", "GPX4", "FTH1"]
    q_cols = [
        ("THP-1", "CARS", "THP1\nOE"),
        ("THP-1", "12h_CARS+E", "THP1\n12h E"),
        ("THP-1", "24h_CARS+E", "THP1\n24h E"),
        ("THP-1", "24h_E+Z", "THP1\n24h Z"),
        ("THP-1", "24h_E+4PBA", "THP1\n24h 4P"),
        ("THP-1/DR", "CARS", "DR\nOE"),
        ("THP-1/DR", "12h_CARS+E", "DR\n12h E"),
        ("THP-1/DR", "24h_CARS+E", "DR\n24h E"),
        ("THP-1/DR", "24h_E+Z", "DR\n24h Z"),
        ("THP-1/DR", "24h_E+4PBA", "DR\n24h 4P"),
    ]
    mat_q = np.full((len(genes_q), len(q_cols)), np.nan)
    for ci, (cl, tc, _) in enumerate(q_cols):
        sub = df_qp[(df_qp["cell_line"] == cl) & (df_qp["time_condition"] == tc)].set_index("gene")
        for ri, g in enumerate(genes_q):
            if g in sub.index:
                val = sub.loc[g, "log2FC_vs_CON"]
                st = sub.loc[g, "data_status"]
                if st == "measured_verified" and pd.notna(val):
                    mat_q[ri, ci] = float(val)
    cmap_q = plt.cm.RdBu_r.copy()
    cmap_q.set_bad("#CBD5E1")
    imB = axB.imshow(mat_q, aspect="auto", cmap=cmap_q, vmin=-4.5, vmax=7.5, interpolation="nearest")
    for r in range(mat_q.shape[0]):
        for c in range(mat_q.shape[1]):
            v = mat_q[r, c]
            if pd.isna(v):
                axB.text(c, r, "ND", ha="center", va="center", fontsize=6.0, color="#475569", fontweight="bold")
            else:
                tc = "white" if (v > 4.2 or v < -2.3) else PAL["ink"]
                axB.text(c, r, f"{v:+.1f}", ha="center", va="center", fontsize=6.0, color=tc,
                         fontweight="bold" if abs(v) >= 2.5 else "normal")
    axB.axvline(4.5, color=PAL["ink"], lw=1.8)
    axB.axhline(6.5, color=PAL["ink"], lw=1.3, ls="--")
    axB.set_xticks(range(len(q_cols)))
    axB.set_xticklabels([x[2] for x in q_cols], fontsize=6.8, fontweight="bold")
    axB.set_yticks(range(len(genes_q)))
    axB.set_yticklabels(["CARS1" if g == "CARS" else g for g in genes_q], fontsize=7.4, fontweight="bold")
    cbB = fig.colorbar(imB, ax=axB, fraction=0.032, pad=0.025)
    cbB.set_label("qPCR log2FC vs CON (Verified)", fontsize=7.4)
    panel_badge(axB, "B", "Cleaned 15-Gene Transcriptional Remodeling (Z-VAD Null; 4-PBA Sensitizes)")

    # --- Panel C (Bottom-Left): Genuine Cropped Western Blot Montage (THP-1, THP-1/DR, PBMC) ---
    # Extract matched cropped strips directly from Figures-WB.pdf via verified WP11 mapping!
    reader = PdfReader(str(WB_PDF))
    pdf_imgs = {imf.name: Image.open(io.BytesIO(imf.data)).convert("L") for imf in reader.pages[0].images}
    wb_map = df_wb[["cell_line", "protein", "matched_pdf_img"]].drop_duplicates().set_index(["cell_line", "protein"])["matched_pdf_img"].to_dict()

    subC = gs[1, 0].subgridspec(5, 3, hspace=0.14, wspace=0.10)
    prots_c = ["CARS", "ATF4", "CBS", "GPX4", "GAPDH"]
    cells_c = ["THP-1", "THP-1/DR", "PBMC (Normal Ctrl)"]
    cell_keys = ["THP-1", "THP-1/DR", "PBMC"]
    lane_short = ["Ctrl", "OE", "24E", "24Z", "24P", "48E", "48Z", "48P"]
    for ri, pr in enumerate(prots_c):
        for ci, (ck, clbl) in enumerate(zip(cell_keys, cells_c)):
            ax_w = fig.add_subplot(subC[ri, ci])
            im_name = wb_map.get((ck, pr))
            if im_name and im_name in pdf_imgs:
                arr = np.array(pdf_imgs[im_name], dtype=float)
                ax_w.imshow(arr, cmap="gray", vmin=0, vmax=255, aspect="auto")
            for sp in ax_w.spines.values():
                sp.set_visible(True)
                sp.set_edgecolor("#64748B")
                sp.set_linewidth(0.6)
            ax_w.set_xticks([])
            ax_w.set_yticks([])
            if ri == 0:
                ax_w.set_title(clbl, fontsize=8.0, fontweight="bold", pad=4, color=PAL["crimson"] if ci == 1 else PAL["ink"])
            if ci == 0:
                ax_w.set_ylabel("CARS1" if pr == "CARS" else pr, fontsize=7.6, fontweight="bold", rotation=0, ha="right", va="center", labelpad=8)
            if ri == 4:
                # Put crisp lane numbers 1..8 under GAPDH
                sw = arr.shape[1] if (im_name and im_name in pdf_imgs) else 800
                xs = np.linspace(sw / 16.0, sw * 15.0 / 16.0, 8)
                ax_w.set_xticks(xs)
                ax_w.set_xticklabels(lane_short, fontsize=5.8, fontweight="bold", rotation=40, ha="right")
                ax_w.tick_params(axis="x", length=2, pad=1)
    # Add unified Panel C header using invisible bounding axes
    axC_hdr = fig.add_subplot(gs[1, 0], frameon=False)
    axC_hdr.set_xticks([]); axC_hdr.set_yticks([])
    panel_badge(axC_hdr, "C", "Representative Western Blots (Lanes: Ctrl, OE, 24h/48h Era ± Z-VAD / 4-PBA)", pad=22)

    # --- Panel D (Bottom-Right): D1 (Linear WB Densitometry 4-PBA Collapse) + D2 (WB vs qPCR Concordance) ---
    subD = gs[1, 1].subgridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.38)
    axD1 = fig.add_subplot(subD[0, 0])
    # Focus on THP-1 linear GAPDH-normalized fold change across key proteins at 24h & 48h
    show_conds = ["CARS", "Era24h_DMSO", "Era24h_4PBA", "Era48h_DMSO", "Era48h_4PBA"]
    show_clbl = ["OE", "24h\nEra", "24h\n4PBA", "48h\nEra", "48h\n4PBA"]
    p_list = ["CARS", "ATF4", "CBS", "GPX4"]
    p_cols = {"CARS": PAL["crimson"], "ATF4": PAL["amber"], "CBS": PAL["navy"], "GPX4": PAL["teal"]}
    x_d = np.arange(len(show_conds))
    for pr in p_list:
        sub = df_wb[(df_wb["cell_line"] == "THP-1") & (df_wb["protein"] == pr)].set_index("condition").reindex(show_conds)
        axD1.plot(x_d, sub["rel_fold_vs_Control_linear"], marker="o", lw=1.9, ms=5.5, color=p_cols[pr],
                  label="CARS1" if pr == "CARS" else pr)
    axD1.axhline(1.0, color=PAL["slate"], ls="--", lw=0.9)
    # Annotate GPX4 crash
    axD1.annotate("GPX4 0.38×", (2, 0.384), xytext=(1.35, 0.14), fontsize=6.4, fontweight="bold", color=PAL["teal"],
                  arrowprops=dict(arrowstyle="->", color=PAL["teal"], lw=0.9))
    axD1.annotate("0.24×", (4, 0.24), xytext=(3.55, 0.06), fontsize=6.4, fontweight="bold", color=PAL["teal"])
    axD1.set_xticks(x_d)
    axD1.set_xticklabels(show_clbl, fontsize=6.7, fontweight="bold")
    axD1.set_ylim(0.0, 2.75)
    axD1.set_ylabel("Linear TIF Density / GAPDH (Fold vs Ctrl)", fontsize=7.5)
    axD1.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.3, loc="upper left", ncol=2)
    axD1.grid(ls=":", alpha=0.45)
    panel_badge(axD1, "D1", "THP-1 Linear WB Densitometry", pad=8, fontsize=8.5)

    axD2 = fig.add_subplot(subD[0, 1])
    # 24h WB vs qPCR concordance (treated conditions: lane_idx in 2..5, using PDF-normalized for DR due to Lane 1 GAPDH edge tilt transparency, or exact linear as in WP11!)
    wc_t = df_wc[df_wc["lane_idx"].isin([2, 3, 4, 5])].copy()
    rho_w, p_w = stats.spearmanr(wc_t["log2FC_vs_CON"], wc_t["wb_log2FC_linear"])
    for pr in p_list:
        s = wc_t[wc_t["protein"] == pr]
        s_p = s[s["cell_line"] == "THP-1"]
        s_d = s[s["cell_line"] == "THP-1/DR"]
        axD2.scatter(s_p["log2FC_vs_CON"], s_p["wb_log2FC_linear"], color=p_cols[pr], marker="o", s=44,
                     edgecolor=PAL["ink"], lw=0.6, alpha=0.90, label=("CARS1" if pr == "CARS" else pr))
        axD2.scatter(s_d["log2FC_vs_CON"], s_d["wb_log2FC_linear"], color=p_cols[pr], marker="^", s=46,
                     edgecolor=PAL["ink"], lw=0.6, alpha=0.75)
    axD2.axhline(0, color="#94A3B8", ls=":", lw=0.9)
    axD2.axvline(0, color="#94A3B8", ls=":", lw=0.9)
    axD2.text(0.04, 0.96, f"Spearman ρ = {rho_w:+.3f}\nP = {p_w:.4f} (n={len(wc_t)})\n● THP-1   ▲ THP-1/DR",
              transform=axD2.transAxes, ha="left", va="top", fontsize=6.3, fontweight="bold", color=PAL["ink"],
              bbox=dict(boxstyle="round,pad=0.24", fc="#F8FAFC", ec="#CBD5E1", lw=0.8))
    axD2.set_xlabel("24h qPCR log2FC vs CON", fontsize=7.5)
    axD2.set_ylabel("24h Linear WB log2FC vs Ctrl", fontsize=7.5)
    axD2.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.1, loc="lower right")
    axD2.grid(ls=":", alpha=0.45)
    panel_badge(axD2, "D2", "Protein–mRNA Concordance", pad=8, fontsize=8.5)

    for ext in ("png", "pdf"):
        p = MAN_FIG / f"Main_Fig4_THP1_THP1DR_Functional_Ferroptosis_and_WB.{ext}"
        fig.savefig(p, dpi=300)
    plt.close(fig)
    log_step("Saved Main_Fig4.")


# ============================================================================
# MAIN FIGURE 5: PERTURBATION MAPPING, 4-PBA vs SAHA & MENIN-i RESISTANCE
# ============================================================================
def build_main_fig5():
    log_step("Building Main_Fig5_Perturbation_4PBA_HDACi_and_Menin_Resistance ...")
    apply_journal_rc()

    piv = pd.read_csv(TABLES / "WP10_perturbation_panel_log2FC_wide.tsv", sep="\t", index_col=0)
    df_conc = pd.read_csv(TABLES / "WP10_signature_concordance_4PBA_vs_Public.tsv", sep="\t")
    wp7_15 = ["CARS1", "ATF4", "CHAC1", "HMOX1", "TFRC", "ACSL4", "ABCB1",
              "CBS", "CTH", "MAT2A", "SLC7A11", "GCLC", "GSS", "GPX4", "FTH1"]
    panel_genes = [g for g in [
        "CARS1", "ATF4", "CHAC1", "HMOX1", "TFRC", "ACSL4", "ABCB1",
        "CBS", "CTH", "MAT2A", "SLC7A11", "GCLC", "GSS", "GPX4", "FTH1",
        "AIFM2", "POR", "PSAT1", "PHGDH", "MTHFD2", "PSPH", "DHODH", "BCL2A1", "BCL2"
    ] if g in piv.index]

    def short_lbl(c):
        m = {
            "THP1_CARS_OE_vs_CON": "THP1\nCARS-OE",
            "THP1_4PBA_delta_24h": "THP1\nΔ4-PBA",
            "THP1DR_4PBA_delta_24h": "THP1/DR\nΔ4-PBA",
            "K562_shCARS1_KD": "K562\nshCARS1",
            "NOMO1_t911_shATF4_KD": "NOMO1\nshATF4",
            "GSE305560_HL60_SAHA_PanHDACi_vs_Ctrl": "HL60\nSAHA",
            "GSE305560_U937_SAHA_PanHDACi_vs_Ctrl": "U937\nSAHA",
            "GSE305560_HL60_CAY10603_HDAC6i_vs_Ctrl": "HL60\nCAY10603",
            "GSE327625_THP1_Pristimerin_FerroSens": "THP1\nPristimerin",
            "GSE315382_AML_shGOT1_FerroSens": "AML\nshGOT1",
            "GSE216730_PDX_CBAM_Revumenib_vs_Veh": "PDX1\nRevu/Veh",
            "GSE216730_PDX_DFAM_Revumenib_vs_Veh": "PDX2\nRevu/Veh",
            "GSE196035_MV411_MEN1_M327I_MEN1-WT_1uM SNDX vs. DMSO": "MV411:WT\nRevu/DMSO",
            "GSE196035_MV411_MEN1_M327I_100nM SNDX_MEN1-M327I vs. WT": "MV411:M327I\nvs WT(100nM)",
            "GSE196035_MV411_MEN1_M327I_1uM SNDX_MEN1-M327I vs. WT": "MV411:M327I\nvs WT(1uM)",
            "GSE196035_PDX3_MLLAF10_T349M_MEN1-WT_VTP50469 vs. vehicle": "AF10:WT\nVTP/Veh",
            "GSE196035_PDX3_MLLAF10_T349M_VTP50469_MEN1-T349M vs. -WT": "AF10:T349M\nvs WT(+VTP)",
            "GSE295647_OCIAML2_resist_DMSO_vs_WT_DMSO": "OCI2:RevRes\nvs WT",
        }
        return m.get(c, c[:20])

    fig = plt.figure(figsize=(17.2, 11.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.22, 0.96], width_ratios=[1.34, 1.0],
                           hspace=0.40, wspace=0.42, left=0.056, right=0.974, top=0.955, bottom=0.082)

    # Panel A
    axA = fig.add_subplot(gs[0, 0])
    pref_cols = [
        "THP1_CARS_OE_vs_CON", "THP1_4PBA_delta_24h", "THP1DR_4PBA_delta_24h",
        "K562_shCARS1_KD", "NOMO1_t911_shATF4_KD",
        "GSE305560_HL60_SAHA_PanHDACi_vs_Ctrl", "GSE305560_U937_SAHA_PanHDACi_vs_Ctrl",
        "GSE305560_HL60_CAY10603_HDAC6i_vs_Ctrl",
        "GSE327625_THP1_Pristimerin_FerroSens", "GSE315382_AML_shGOT1_FerroSens",
        "GSE216730_PDX_CBAM_Revumenib_vs_Veh", "GSE216730_PDX_DFAM_Revumenib_vs_Veh",
        "GSE196035_MV411_MEN1_M327I_MEN1-WT_1uM SNDX vs. DMSO",
        "GSE196035_MV411_MEN1_M327I_1uM SNDX_MEN1-M327I vs. WT",
        "GSE196035_PDX3_MLLAF10_T349M_MEN1-WT_VTP50469 vs. vehicle",
        "GSE196035_PDX3_MLLAF10_T349M_VTP50469_MEN1-T349M vs. -WT",
        "GSE295647_OCIAML2_resist_DMSO_vs_WT_DMSO",
    ]
    use_cols = [c for c in pref_cols if c in piv.columns]
    sub_m = piv.loc[panel_genes, use_cols].values.astype(float)
    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad("#E2E8F0")
    imA = axA.imshow(sub_m, aspect="auto", cmap=cmap, vmin=-3.0, vmax=3.0, interpolation="nearest")
    for r in range(sub_m.shape[0]):
        for c in range(sub_m.shape[1]):
            v = sub_m[r, c]
            if pd.notna(v):
                tc = "white" if abs(v) > 1.75 else PAL["ink"]
                axA.text(c, r, f"{v:+.1f}", ha="center", va="center", fontsize=5.5, color=tc)
    axA.axhline(6.5, color=PAL["ink"], lw=1.1, ls="--")
    axA.axhline(14.5, color=PAL["ink"], lw=1.4)
    axA.set_xticks(range(len(use_cols)))
    axA.set_xticklabels([short_lbl(c) for c in use_cols], rotation=40, ha="right", fontsize=6.4, fontweight="bold")
    axA.set_yticks(range(len(panel_genes)))
    axA.set_yticklabels(panel_genes, fontsize=6.9, fontweight="bold")
    cbA = fig.colorbar(imA, ax=axA, fraction=0.025, pad=0.02)
    cbA.set_label("log2FC", fontsize=7.4)
    panel_badge(axA, "A", "Cross-Perturbation Atlas (log2FC): Wet-Lab, KD, HDACi, Ferroptosis & Menin-i")

    # Panel B
    axB = fig.add_subplot(gs[0, 1])
    curated_b = [
        "GSE196035_MV411_MEN1_M327I_100nM SNDX_MEN1-M327I vs. WT",
        "GSE295647_OCIAML2_resist_DMSO_vs_WT_DMSO",
        "GSE327625_THP1_Pristimerin_FerroSens",
        "GSE196035_MV411_MEN1_M327I_1uM SNDX_MEN1-M327I vs. WT",
        "GSE315382_AML_shGOT1_FerroSens",
        "GSE216730_PDX_DFAM_Revumenib_vs_Veh",
        "GSE305560_U937_SAHA_PanHDACi_vs_Ctrl",
        "GSE305560_HL60_CAY10603_HDAC6i_vs_Ctrl",
        "GSE196035_PDX3_MLLAF10_T349M_MEN1-WT_VTP50469 vs. vehicle",
        "GSE305560_HL60_SAHA_PanHDACi_vs_Ctrl",
        "GSE216730_PDX_CBAM_Revumenib_vs_Veh",
        "GSE196035_MV411_MEN1_M327I_MEN1-WT_1uM SNDX vs. DMSO",
    ]
    c4p = df_conc[(df_conc["WP7_signature"] == "THP1_4PBA_delta_24h") & (df_conc["public_contrast"].isin(curated_b))].sort_values("spearman_rho", ascending=True)
    yb = np.arange(len(c4p))
    def bcol(x):
        if "SAHA" in x or "CAY10603" in x: return PAL["crimson"]
        if "FerroSens" in x: return PAL["navy"]
        if "resist" in x or "M327I vs. WT" in x: return PAL["purple"]
        return PAL["teal"]
    axB.barh(yb, c4p["spearman_rho"], color=[bcol(x) for x in c4p["public_contrast"]], alpha=0.86, edgecolor=PAL["ink"], lw=0.55, height=0.62)
    axB.axvline(0, color=PAL["ink"], lw=0.9)
    for yi, (_, row) in enumerate(c4p.iterrows()):
        v = row["spearman_rho"]
        ha = "left" if v >= 0 else "right"
        off = 0.025 if v >= 0 else -0.025
        axB.text(v + off, yi, f"ρ={v:+.2f} ({row['sign_concordance_pct']:.0f}%)", va="center", ha=ha, fontsize=6.5, fontweight="bold" if abs(v) >= 0.30 else "normal")
    axB.set_yticks(yb)
    axB.set_yticklabels([short_lbl(x).replace("\n", " ") for x in c4p["public_contrast"]], fontsize=6.8, fontweight="bold")
    axB.set_xlim(-0.88, 0.88)
    axB.legend(handles=[
        Patch(fc=PAL["navy"], ec=PAL["ink"], label="Ferroptosis Sensitizer"),
        Patch(fc=PAL["crimson"], ec=PAL["ink"], label="Pan-HDACi / HDAC6i"),
        Patch(fc=PAL["purple"], ec=PAL["ink"], label="Menin-i Resistance"),
        Patch(fc=PAL["teal"], ec=PAL["ink"], label="WT Menin-i Acute"),
    ], frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.3, loc="lower right")
    axB.set_xlabel("Spearman ρ vs THP-1 Δ4-PBA 15-Gene Signature (% Sign Match)", fontsize=7.6)
    axB.grid(axis="x", ls=":", alpha=0.45)
    panel_badge(axB, "B", "4-PBA Mechanism Benchmark vs Ferroptosis, HDACi & Menin-i")

    # Panel C
    axC = fig.add_subplot(gs[1, 0])
    best_h = "GSE305560_U937_SAHA_PanHDACi_vs_Ctrl"
    sc = piv.loc[piv.index.isin(wp7_15), ["THP1_4PBA_delta_24h", best_h]].dropna()
    lbl_off = {
        "HMOX1": (6, 2), "FTH1": (6, 2), "CHAC1": (6, 2), "GPX4": (6, 3),
        "CTH": (6, 3), "GCLC": (-28, 7), "CBS": (6, -9), "CARS1": (6, -8),
        "TFRC": (6, 4), "ACSL4": (-36, -11), "ATF4": (6, 5), "ABCB1": (-38, 7),
        "GSS": (6, 3), "SLC7A11": (6, 3), "MAT2A": (6, 4),
    }
    for g, row in sc.iterrows():
        col = PAL["crimson"] if row["THP1_4PBA_delta_24h"] > 0 else PAL["navy"]
        axC.scatter(row["THP1_4PBA_delta_24h"], row[best_h], color=col, s=58, edgecolor=PAL["ink"], lw=0.7, zorder=4)
        dx, dy = lbl_off.get(g, (5, 3))
        axC.annotate(g, (row["THP1_4PBA_delta_24h"], row[best_h]), xytext=(dx, dy), textcoords="offset points", fontsize=6.8, fontweight="bold", color=PAL["ink"])
    rho_c, p_c = stats.spearmanr(sc["THP1_4PBA_delta_24h"], sc[best_h])
    axC.axhline(0, color="#94A3B8", ls=":", lw=0.9)
    axC.axvline(0, color="#94A3B8", ls=":", lw=0.9)
    axC.set_xlim(-2.95, 3.20)
    axC.set_ylim(-1.18, 2.60)
    axC.text(0.02, 0.96, "Shared repression:\nSLC7A11, GSS, MAT2A\n4-PBA unique: ↓GPX4/CBS/CTH\n& ↑ACSL4/ATF4/TFRC/ABCB1",
             transform=axC.transAxes, ha="left", va="top", fontsize=6.7, color=PAL["ink"],
             bbox=dict(boxstyle="round,pad=0.26", fc="#F8FAFC", ec="#CBD5E1", lw=0.8))
    axC.set_xlabel("THP-1 4-PBA Effect (log2FC: 24h E+4PBA − 24h CARS+E)", fontsize=7.8)
    axC.set_ylabel("Public AML U937 Pan-HDACi SAHA (log2FC)", fontsize=7.8)
    axC.grid(ls=":", alpha=0.40)
    panel_badge(axC, "C", f"Gene-by-Gene Dissection: 4-PBA vs Pan-HDACi SAHA (ρ={rho_c:+.2f}, P={p_c:.2f})")

    # Panel D
    axD = fig.add_subplot(gs[1, 1])
    men_cols = [
        "GSE216730_PDX_CBAM_Revumenib_vs_Veh", "GSE216730_PDX_DFAM_Revumenib_vs_Veh",
        "GSE196035_MV411_MEN1_M327I_MEN1-WT_1uM SNDX vs. DMSO",
        "GSE196035_MV411_MEN1_M327I_1uM SNDX_MEN1-M327I vs. WT",
        "GSE196035_PDX3_MLLAF10_T349M_MEN1-WT_VTP50469 vs. vehicle",
        "GSE196035_PDX3_MLLAF10_T349M_VTP50469_MEN1-T349M vs. -WT",
        "GSE295647_OCIAML2_resist_DMSO_vs_WT_DMSO",
    ]
    men_genes = ["MEIS1", "HOXA9", "CARS1", "AIFM2", "GPX4", "SLC7A11", "POR", "PSAT1", "PHGDH", "BCL2", "BCL2A1", "ACSL4", "TFRC", "ABCB1"]
    m_mat = piv.loc[men_genes, men_cols].values.astype(float)
    imD = axD.imshow(m_mat, aspect="auto", cmap=cmap, vmin=-2.5, vmax=2.5, interpolation="nearest")
    for r in range(m_mat.shape[0]):
        for c in range(m_mat.shape[1]):
            v = m_mat[r, c]
            if pd.notna(v):
                tc = "white" if abs(v) > 1.4 else PAL["ink"]
                axD.text(c, r, f"{v:+.2f}", ha="center", va="center", fontsize=6.3, color=tc, fontweight="bold" if abs(v) >= 0.8 else "normal")
    axD.axhline(1.5, color=PAL["ink"], lw=1.3, ls="--")
    axD.set_xticks(range(len(men_cols)))
    axD.set_xticklabels([short_lbl(c) for c in men_cols], fontsize=6.6, fontweight="bold", rotation=24, ha="right")
    axD.set_yticks(range(len(men_genes)))
    axD.set_yticklabels(men_genes, fontsize=7.3, fontweight="bold")
    cbD = fig.colorbar(imD, ax=axD, fraction=0.034, pad=0.025)
    cbD.set_label("DESeq2 log2FC", fontsize=7.3)
    panel_badge(axD, "D", "Dual-Track KMT2A-r Menin-i Resistance Remodeling (AIFM2 +9.11)")

    for ext in ("png", "pdf"):
        p = MAN_FIG / f"Main_Fig5_Perturbation_4PBA_HDACi_and_Menin_Resistance.{ext}"
        fig.savefig(p, dpi=300)
    plt.close(fig)
    log_step("Saved Main_Fig5.")


# ============================================================================
# MAIN FIGURE 6: CLINICAL N=29 VALIDATION + UNIFIED MECHANISTIC MODEL
# ============================================================================
def build_main_fig6():
    log_step("Building Main_Fig6_Clinical_N29_Validation_and_Unified_Model ...")
    apply_journal_rc()

    df_n29 = pd.read_csv(TABLES / "WP11_Clinical_N29_Molecular_Annotated_Anon.tsv", sep="\t")
    df_sens = pd.read_csv(NB_INT / "WP7_cleaned_Clinical_N29_sensitivity_and_genes.tsv", sep="\t")
    df_h125 = pd.read_csv(TABLES / "WP11_Hospital_N125_Cohort_Summary_Anon.tsv", sep="\t")

    fig = plt.figure(figsize=(17.0, 11.8), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[0.95, 1.18], width_ratios=[1.02, 1.08],
                           hspace=0.34, wspace=0.32, left=0.068, right=0.972, top=0.955, bottom=0.045)

    # --- Panel A (Top-Left): Molecular Subtypes in De-Identified Clinical N=29 ---
    axA = fig.add_subplot(gs[0, 0])
    ord_sub = ["KMT2A_r", "ASXL1_2_mut", "CEBPA_mut", "CBF_AML", "FLT3_ITD_NonAPL", "Other_NonAPL", "APL_M3"]
    lbl_sub = ["KMT2A-r\n(n=2)", "ASXL1/2\n(n=5)", "CEBPA\n(n=3)", "CBF\n(n=2)", "FLT3-ITD\n(n=3)", "Other\nNon-APL (7)", "APL / M3\n(n=7)"]
    rng = np.random.default_rng(42)
    for xi, sg in enumerate(ord_sub):
        sub = df_n29[df_n29["molecular_subgroup"] == sg]
        vals = sub["ferroptosis_score_recomputed_xls"].values
        med = float(np.median(vals))
        col_box = PAL["crimson"] if sg == "KMT2A_r" else (PAL["amber"] if sg == "ASXL1_2_mut" else (PAL["teal"] if sg == "APL_M3" else "#94A3B8"))
        axA.bar(xi, float(np.mean(vals)), width=0.52, color=col_box, alpha=0.22, edgecolor=col_box, lw=1.1, zorder=1)
        axA.hlines(med, xi - 0.24, xi + 0.24, color=PAL["ink"], lw=1.8, zorder=4)
        for _, row in sub.iterrows():
            ev = int(row["orig_binary_event"])
            jx = xi + rng.uniform(-0.14, 0.14)
            axA.scatter(jx, row["ferroptosis_score_recomputed_xls"],
                        color=PAL["crimson"] if ev == 1 else PAL["navy"],
                        marker="o" if ev == 1 else "s", s=54 if sg == "KMT2A_r" else 42,
                        edgecolor="white", lw=0.6, zorder=5)
            if sg == "KMT2A_r":
                axA.annotate(f"{row['patient_id']} ({row['KMT2A_partner']})",
                             (jx, row["ferroptosis_score_recomputed_xls"]),
                             xytext=(8, 2 if row["patient_id"] == "P20" else -8), textcoords="offset points",
                             fontsize=6.5, fontweight="bold", color=PAL["crimson"])
    axA.axhline(0, color=PAL["slate"], ls=":", lw=0.9)
    axA.axhline(-1.085, color=PAL["crimson"], ls="--", lw=0.9, alpha=0.7)
    axA.text(6.42, -1.03, "Locked cut −1.085", ha="right", va="bottom", fontsize=6.2, color=PAL["crimson"])
    axA.set_xticks(range(len(ord_sub)))
    axA.set_xticklabels(lbl_sub, fontsize=7.0, fontweight="bold")
    axA.set_ylim(-2.05, 2.75)
    axA.set_ylabel("Verified QuantStudio 5-Gene Ferroptosis Score", fontsize=7.8)
    axA.text(0.98, 0.96, "KMT2A-r vs Others: MWU P = 0.0296\nASXL1/2-mut (n=7) vs WT: P = 0.0481\nAPL/M3 vs Non-APL: P = 0.0618",
             transform=axA.transAxes, ha="right", va="top", fontsize=6.5, fontweight="bold", color=PAL["ink"],
             bbox=dict(boxstyle="round,pad=0.26", fc="#FFF1F2", ec="#FCA5A5", lw=0.8))
    axA.legend(handles=[
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=PAL["crimson"], markersize=6.5, label="Adverse Event (Death/Relapse/Abandon)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor=PAL["navy"], markersize=6.5, label="Alive in CR"),
    ], frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.4, loc="lower left")
    axA.grid(axis="y", ls=":", alpha=0.45)
    panel_badge(axA, "A", "Single-Center Pediatric AML Clinical Cohort (N=29, De-Identified)")

    # --- Panel B (Top-Right): B1 (5-Scenario Sensitivity Audit) + B2 (Hospital N=125 Representativeness) ---
    subB = gs[0, 1].subgridspec(1, 2, width_ratios=[1.05, 1.0], wspace=0.38)
    axB1 = fig.add_subplot(subB[0, 0])
    sc_df = df_sens[df_sens["feature"] == "Ferroptosis_5Gene_Score"].copy()
    sc_ord = ["A_All_N29_Original", "B_NonAPL_N22_Original", "E_Excl_0m_PureAbandon_N24", "C_Excl_PureAbandon_N21", "D_NonAPL_CleanBio_N15"]
    sc_lbl = ["All N=29\n(18 ev)", "Non-APL\nN=22 (15 ev)", "Excl 0m Ab.\nN=24 (13 ev)", "Excl All Ab.\nN=21 (10 ev)", "Clean Bio\nN=15 (8 ev)"]
    sc_df = sc_df.set_index("scenario_id").reindex(sc_ord)
    yb1 = np.arange(len(sc_ord))
    cols_b1 = [PAL["crimson"], PAL["crimson"], PAL["amber"], PAL["teal"], PAL["navy"]]
    axB1.barh(yb1, sc_df["AUC_raw_higher_is_event"], height=0.58, color=cols_b1, alpha=0.85, edgecolor=PAL["ink"], lw=0.6)
    axB1.axvline(0.50, color=PAL["ink"], ls="--", lw=0.9)
    for yi, (_, row) in enumerate(sc_df.iterrows()):
        v = float(row["AUC_raw_higher_is_event"])
        pv = float(row["MWU_p_two_sided"])
        axB1.text(v + 0.015, yi, f"{v:.3f} (P={pv:.3f})", va="center", ha="left", fontsize=6.3, fontweight="bold")
    axB1.set_yticks(yb1)
    axB1.set_yticklabels(sc_lbl, fontsize=6.7, fontweight="bold")
    axB1.invert_yaxis()
    axB1.set_xlim(0.40, 1.12)
    axB1.set_xlabel("ROC AUC (Exact Raw .xls Score)", fontsize=7.5)
    axB1.grid(axis="x", ls=":", alpha=0.45)
    panel_badge(axB1, "B1", "5-Scenario Sensitivity Audit", pad=8, fontsize=8.6)

    axB2 = fig.add_subplot(subB[0, 1])
    h_idx = df_h125.set_index("cohort")
    cats = ["pct_Alive_CR", "pct_Death", "pct_Abandon_any", "pct_M3_APL", "pct_ASXL1_2", "pct_FLT3"]
    clbls_h = ["Alive\nCR", "Death", "Abandon", "M3/\nAPL", "ASXL1/2", "FLT3"]
    xh = np.arange(len(cats))
    wh = 0.27
    axB2.bar(xh - wh, [h_idx.loc["All_Hospital_N125", c] for c in cats], width=wh, color="#94A3B8", edgecolor=PAL["ink"], lw=0.5, label="Hospital All (N=125)")
    axB2.bar(xh, [h_idx.loc["qPCR_Subset_N29", c] for c in cats], width=wh, color=PAL["crimson"], alpha=0.88, edgecolor=PAL["ink"], lw=0.5, label="qPCR Subset (N=29)")
    axB2.bar(xh + wh, [h_idx.loc["Non_qPCR_N96", c] for c in cats], width=wh, color=PAL["navy"], alpha=0.82, edgecolor=PAL["ink"], lw=0.5, label="Non-qPCR (N=96)")
    axB2.set_xticks(xh)
    axB2.set_xticklabels(clbls_h, fontsize=6.7, fontweight="bold")
    axB2.set_ylim(0, 96)
    axB2.set_ylabel("Cohort Proportion (%)", fontsize=7.5)
    axB2.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.1, loc="upper right")
    axB2.text(0.98, 0.62, "Event-enriched\nexploratory subset\n(62% vs 23% events)", transform=axB2.transAxes,
              ha="right", va="top", fontsize=6.2, fontweight="bold", color="#991B1B",
              bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec="#FCA5A5", lw=0.75))
    axB2.grid(axis="y", ls=":", alpha=0.45)
    panel_badge(axB2, "B2", "Hospital N=125 Audit", pad=8, fontsize=8.6)

    # --- Panel C (Bottom Full-Width): Unified Vector Mechanistic & Precision Stratification Schematic ---
    axC = fig.add_subplot(gs[1, :])
    axC.set_xlim(0, 100)
    axC.set_ylim(0, 44)
    axC.axis("off")
    panel_badge(axC, "C", "Unified Mechanistic Plasticity & Precision Translational Stratification Model in KMT2A-r AML", pad=6, fontsize=9.6)

    def draw_box(x, y, w, h, title, body, fc, ec, title_col=None, title_fs=8.0, body_fs=6.9):
        if title_col is None:
            title_col = ec
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.2",
                             facecolor=fc, edgecolor=ec, linewidth=1.4, zorder=2)
        axC.add_patch(box)
        axC.text(x + w/2, y + h - 1.6, title, ha="center", va="top", fontsize=title_fs, fontweight="bold", color=title_col, zorder=3)
        axC.text(x + w/2, y + h - 4.7, body, ha="center", va="top", fontsize=body_fs, color=PAL["ink"], linespacing=1.32, zorder=3)

    def draw_arrow(x0, y0, x1, y1, col="#334155", style="-|>", rad=0.0, lw=1.6, ls="-"):
        arr = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=13,
                              color=col, linewidth=lw, linestyle=ls,
                              connectionstyle=f"arc3,rad={rad}", zorder=4)
        axC.add_patch(arr)

    # Column Headers
    axC.text(17.5, 42.3, "1. BISTABLE METABOLIC PLASTICITY (KMT2A-r)", ha="center", va="center", fontsize=8.4, fontweight="bold", color="#991B1B")
    axC.text(50.0, 42.3, "2. TARGET DE-RISKING & DUAL-AXIS SENSOR", ha="center", va="center", fontsize=8.4, fontweight="bold", color="#1E3A8A")
    axC.text(83.5, 42.3, "3. PRECISION TREATMENT & COLLATERAL VULNERABILITY", ha="center", va="center", fontsize=8.4, fontweight="bold", color="#0F766E")

    # Column 1 Boxes (Left)
    draw_box(1.5, 22.8, 32.0, 17.2,
             "State 1: High-CARS1 Proliferative Compensated",
             "• Enriched in KMT2A-r t(9;11) (TARGET +0.64, Adult +0.75 SD)\n"
             "• Triple shield: AIFM2 (FSP1)↑ + PSAT1↑ + GPX4↑\n"
             "• High cysteine demand → ATF4/PSAT1/POR coupled\n"
             "• Primary Venetoclax resistance (BCL2A1↑ / BCL2↓)\n"
             "• Acute CARS1-OE crashes CBS/GPX4 (THP-1 IC50 87→33 µM)",
             fc="#FFF1F2", ec=PAL["crimson"], title_col="#991B1B")

    draw_box(1.5, 2.0, 32.0, 16.5,
             "State 2: Relapse / Chemo / Menin-i Escape",
             "• Paired Relapse (N=348): CARS1↓, POR↓, LPCAT3↓, GSH↑\n"
             "• THP-1/DR: 6.3× baseline ROS + 15× blunted ACSL4\n"
             "• Menin-i Resistance (2 tracks, GSE196035/295647):\n"
             "   Track A (MEN1-M327I/T349M): CARS1/PSAT1/BCL2 rebound\n"
             "   Track B (Non-genetic): AIFM2 (+9.11 log2FC) & BCL2A1↑",
             fc="#F5F3FF", ec=PAL["purple"], title_col="#5B21B6")

    # Bidirectional plasticity arrows between State 1 and State 2
    draw_arrow(13.5, 22.4, 13.5, 19.0, col=PAL["purple"], lw=1.6)
    draw_arrow(21.5, 19.0, 21.5, 22.4, col=PAL["crimson"], lw=1.6)
    axC.text(17.5, 20.7, "Chemo / Menin-i\nSelection", ha="center", va="center", fontsize=6.4, fontweight="bold", color=PAL["slate"])

    # Column 2 Boxes (Center)
    draw_box(37.5, 25.0, 25.0, 15.0,
             "Role A Verdict: Direct CARS1 KO = NO-GO",
             "• 100% Pan-Essential in AML CRISPR\n"
             "  (18/18 lines, median BF = +12.91)\n"
             "• Normal > Malignant in scRNA\n"
             "  (Δ = −0.34, q = 0.00015, 76% pts)\n"
             "→ Unfavorable direct systemic window",
             fc="#F8FAFC", ec="#64748B", title_col="#334155")

    draw_box(37.5, 2.0, 25.0, 18.8,
             "Role B Verdict: Zero-Fit Dual-Axis Anchor",
             "• CARS1 mRNA ↔ TMT Protein #1 (ρ=+0.75**)\n"
             "• FDS = AIFM2 − GPX4 + CARS1 + POR\n"
             "• SAR = PSAT1 − PSPH + BCL2A1 − BCL2\n"
             "• BEAT Baseline Venetoclax OOF AUC = 0.785\n"
             "  (KMT2A-r SAR r = +0.81, P = 0.00084)\n"
             "• GDSC2 Replication: Ven r=+0.55**, Nav r=+0.66**",
             fc="#EFF6FF", ec=PAL["navy"], title_col="#1E3A8A")

    draw_arrow(50.0, 24.5, 50.0, 21.3, col=PAL["navy"], lw=1.8)
    axC.text(50.6, 22.9, "Strategic Pivot", ha="left", va="center", fontsize=6.5, fontweight="bold", color=PAL["navy"])

    # Arrows from Col 1 -> Col 2
    draw_arrow(34.0, 31.0, 37.0, 31.0, col=PAL["slate"], lw=1.5)
    draw_arrow(34.0, 11.5, 37.0, 11.5, col=PAL["navy"], lw=1.7)

    # Column 3 Boxes (Right)
    draw_box(67.5, 27.2, 31.0, 12.8,
             "Low Dual-Axis (Low FDS & Low SAR)",
             "• BCL2- & MEN1-dependent (MV4-11, OCI-AML2, CBF)\n"
             "• High Venetoclax sensitivity (BEAT & GDSC2)\n"
             "• Responsive to acute Menin-i (MEIS1/CARS1/PSAT1↓)\n"
             "→ Standard Venetoclax / Menin-i Backbone",
             fc="#F0FDF4", ec="#15803D", title_col="#166534")

    draw_box(67.5, 2.0, 31.0, 22.4,
             "High Dual-Axis / Ven-Res / Menin-i-Res",
             "Collateral Sensitization Escape Channels:\n"
             "1. Pan-HDACi / HDAC3: Panobinostat BEAT AUC 0.754;\n"
             "   CARS1 protein tracks HDAC3 KO (r=+0.73, P=0.016);\n"
             "   nM potency across ALL KMT2A-r lines\n"
             "2. PI3K/mTORi: CARS1 protein tracks MTOR KO (r=+0.75);\n"
             "   GDSC2 Dactolisib (r=−0.50*) & BEAT GDC-0941 (r=−0.29***)\n"
             "3. Pan-CDKi (AT7519): 6-Lin indep. FDS β=−0.25 (P=0.006)\n"
             "4. 4-PBA/HDACi + Ferroptosis / FSP1i: 4-PBA crashes GPX4\n"
             "   (0.24–0.38×), abolishing THP-1/DR tolerance (45.8→22.9%)",
             fc="#ECFDF5", ec=PAL["teal"], title_col="#115E59", body_fs=6.6)

    # Arrows from Col 2 Dual-Axis -> Col 3 Branches
    draw_arrow(63.1, 16.5, 67.0, 32.5, col="#15803D", rad=-0.06, lw=1.6)
    draw_arrow(63.1, 11.5, 67.0, 12.5, col=PAL["teal"], rad=0.0, lw=2.0)

    for ext in ("png", "pdf"):
        p = MAN_FIG / f"Main_Fig6_Clinical_N29_Validation_and_Unified_Model.{ext}"
        fig.savefig(p, dpi=300)
    plt.close(fig)
    log_step("Saved Main_Fig6.")


if __name__ == "__main__":
    build_main_fig4()
    build_main_fig5()
    build_main_fig6()
    log_step("=== Main Figures 4-6 Built Cleanly! ===")
