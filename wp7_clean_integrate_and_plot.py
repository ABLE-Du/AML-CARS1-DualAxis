"""WP7: Comprehensive Read-Only Cleaning, Forensic Audit, Cross-Study Integration,
and Publication Figure (Fig10) for 'G:\\AML-CARS1\\CARS&铁死亡 笔记本电脑'.

Strictly read-only on all source directories. Writes ONLY inside
G:\\AML-CARS1\\results\\antigravity_analysis\\.
Polite single-threaded execution for coexistence with concurrent Rscript job.
"""
import os
import sys
import re
import struct
import warnings
warnings.filterwarnings("ignore")

sys.path.insert(0, r"G:\AML-CARS1\results\antigravity_analysis\scripts")
from utils_common import (
    set_polite_priority, log_step, bh_fdr,
    ROOT, OUT_ROOT, TABLES, FIGURES
)
set_polite_priority()

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import curve_fit

def roc_auc_score(y_true, y_score):
    y_true = np.asarray(y_true, dtype=int)
    y_score = np.asarray(y_score, dtype=float)
    pos = y_true == 1
    n1 = int(pos.sum())
    n0 = len(y_true) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    ranks = stats.rankdata(y_score)
    return float((ranks[pos].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches

NB_DIR = ROOT / "CARS&铁死亡 笔记本电脑"
OUT_NB = OUT_ROOT / "notebook_integration"
OUT_NB.mkdir(parents=True, exist_ok=True)


# ============================================================================
# 1. PURE-PYTHON OLE2 / BIFF8 .XLS PARSER FOR REAL QUANTSTUDIO RAW EXPORTS
# ============================================================================
def read_ole2_workbook(path):
    with open(path, "rb") as f:
        data = f.read()
    sec_size = 1 << struct.unpack_from("<H", data, 30)[0]
    first_dir = struct.unpack_from("<i", data, 48)[0]
    difat = list(struct.unpack_from("<109i", data, 76))
    fat = []
    for s in difat:
        if s >= 0:
            off = (s + 1) * sec_size
            fat.extend(struct.unpack_from(f"<{sec_size // 4}i", data, off))

    def read_chain(start):
        out = bytearray()
        cur = start
        seen = set()
        while cur >= 0 and cur not in seen and cur < len(fat):
            seen.add(cur)
            off = (cur + 1) * sec_size
            out.extend(data[off : off + sec_size])
            cur = fat[cur]
        return bytes(out)

    dir_bytes = read_chain(first_dir)
    for i in range(0, len(dir_bytes), 128):
        e = dir_bytes[i : i + 128]
        nlen = struct.unpack_from("<H", e, 64)[0]
        if nlen >= 2:
            name = e[: nlen - 2].decode("utf-16le", errors="ignore")
            if name.lower() in ("workbook", "book"):
                start = struct.unpack_from("<i", e, 116)[0]
                size = struct.unpack_from("<I", e, 120)[0]
                return read_chain(start)[:size]
    return b""


def parse_biff8_sheets(wb):
    pos = 0
    recs = []
    while pos + 4 <= len(wb):
        rt, rl = struct.unpack_from("<HH", wb, pos)
        recs.append((rt, wb[pos + 4 : pos + 4 + rl]))
        pos += 4 + rl

    sheets, sst = [], []
    i = 0
    while i < len(recs):
        rt, pl = recs[i]
        if rt == 0x0085 and len(pl) >= 8:
            slen, flags = pl[6], pl[7]
            sname = pl[8 : 8 + slen * (2 if flags & 1 else 1)].decode(
                "utf-16le" if flags & 1 else "latin1", errors="ignore"
            )
            sheets.append(sname)
        elif rt == 0x00FC:
            chunks = [pl]
            j = i + 1
            while j < len(recs) and recs[j][0] == 0x003C:
                chunks.append(recs[j][1])
                j += 1
            ci, cp = 0, 8
            tot, uniq = struct.unpack_from("<II", chunks[0], 0)

            def read_bytes(n):
                nonlocal ci, cp
                out = bytearray()
                while len(out) < n and ci < len(chunks):
                    avail = len(chunks[ci]) - cp
                    take = min(n - len(out), avail)
                    out.extend(chunks[ci][cp : cp + take])
                    cp += take
                    if cp >= len(chunks[ci]):
                        ci += 1
                        cp = 0
                return bytes(out)

            def read_chars(cch, is_uni):
                nonlocal ci, cp
                chars, rem = [], cch
                while rem > 0 and ci < len(chunks):
                    avail = len(chunks[ci]) - cp
                    bpc = 2 if is_uni else 1
                    take = min(rem, avail // bpc)
                    if take > 0:
                        raw = chunks[ci][cp : cp + take * bpc]
                        chars.append(raw.decode("utf-16le" if is_uni else "latin1", errors="ignore"))
                        cp += take * bpc
                        rem -= take
                    if rem > 0 and cp >= len(chunks[ci]):
                        ci += 1
                        cp = 0
                        if ci < len(chunks):
                            is_uni = bool(chunks[ci][0] & 1)
                            cp = 1
                return "".join(chars)

            for _ in range(uniq):
                hdr = read_bytes(3)
                if len(hdr) < 3:
                    break
                cch = struct.unpack_from("<H", hdr, 0)[0]
                fl = hdr[2]
                rt_runs = struct.unpack_from("<H", read_bytes(2), 0)[0] if (fl & 8) else 0
                ext_sz = struct.unpack_from("<I", read_bytes(4), 0)[0] if (fl & 4) else 0
                s = read_chars(cch, bool(fl & 1))
                if rt_runs:
                    read_bytes(rt_runs * 4)
                if ext_sz:
                    read_bytes(ext_sz)
                sst.append(s)
        i += 1

    sheet_cells, cur, in_ws = [], {}, False
    for rt, pl in recs:
        if rt == 0x0809 and struct.unpack_from("<H", pl, 2)[0] == 0x0010:
            if in_ws:
                sheet_cells.append(cur)
            cur = {}
            in_ws = True
        elif in_ws:
            if rt == 0x00FD and len(pl) >= 10:
                r, c, xf, idx = struct.unpack_from("<HHHI", pl, 0)
                cur[(r, c)] = sst[idx] if idx < len(sst) else ""
            elif rt == 0x0203 and len(pl) >= 14:
                r, c, xf, val = struct.unpack_from("<HHHd", pl, 0)
                cur[(r, c)] = val
            elif rt == 0x027E and len(pl) >= 10:
                r, c, xf, rk = struct.unpack_from("<HHHI", pl, 0)
                v = ((rk >> 2) if rk < 0x80000000 else ((rk - 0x100000000) >> 2)) if (rk & 2) else struct.unpack("<d", struct.pack("<II", 0, rk & 0xFFFFFFFC))[0]
                if rk & 1:
                    v /= 100.0
                cur[(r, c)] = v
            elif rt == 0x00BD and len(pl) >= 10:
                r, c1 = struct.unpack_from("<HH", pl, 0)
                nc = (len(pl) - 6) // 6
                for k in range(nc):
                    xf, rk = struct.unpack_from("<HI", pl, 4 + k * 6)
                    v = ((rk >> 2) if rk < 0x80000000 else ((rk - 0x100000000) >> 2)) if (rk & 2) else struct.unpack("<d", struct.pack("<II", 0, rk & 0xFFFFFFFC))[0]
                    if rk & 1:
                        v /= 100.0
                    cur[(r, c1 + k)] = v
    if in_ws:
        sheet_cells.append(cur)
    return sheets, sheet_cells


# ============================================================================
# 2. CLEAN STAGE 2 qPCR (THP-1 & THP-1/DR)
# ============================================================================
def parse_stage2_qpcr():
    log_step("Parsing and cleaning Stage 2 qPCR (THP-1 & THP-1/DR)...")
    f_thp1 = NB_DIR / "二阶段qPCR结果" / "THP-1.xlsx"
    f_dr = NB_DIR / "二阶段qPCR结果" / "THP-1 dr.xlsx"

    def parse_block_excel(path, cell_line, fix_swap_genes=set(), exclude_genes=set()):
        raw = pd.read_excel(path, sheet_name=0, header=None)
        records = []
        # Detect gene header rows: columns 2, 5, 8 have gene symbols (strings) and cols 3,4 are NaN
        r = 0
        while r < len(raw):
            c2 = raw.iloc[r, 2]
            c5 = raw.iloc[r, 5] if raw.shape[1] > 5 else np.nan
            c8 = raw.iloc[r, 8] if raw.shape[1] > 8 else np.nan
            # Stop at Fe/MDA biochemical footer
            if str(raw.iloc[r, 0]).strip() in ("Fe", "ROS"):
                break
            if isinstance(c2, str) and c2.strip() in (
                "CARS", "TFRC", "FTH1", "ABCB1", "GCLC", "MAT2A", "CBS", "CHAC1"
            ):
                genes_in_row = [
                    (2, str(c2).strip()),
                    (5, str(c5).strip() if pd.notna(c5) else None),
                    (8, str(c8).strip() if pd.notna(c8) else None),
                ]
                cur_time = "baseline"
                for dr in range(1, 9):
                    rr = r + dr
                    if rr >= len(raw):
                        break
                    tval = raw.iloc[rr, 0]
                    cond_raw = str(raw.iloc[rr, 1]).strip()
                    if pd.notna(tval) and str(tval).strip() in ("12h", "24h"):
                        cur_time = str(tval).strip()
                    elif cond_raw in ("CON", "CARS"):
                        cur_time = "baseline"
                    for col_start, gene in genes_in_row:
                        if not gene or gene == "nan":
                            continue
                        if gene in exclude_genes:
                            continue
                        cond_clean = cond_raw
                        swapped = False
                        if gene in fix_swap_genes:
                            if cond_raw == "E+4PBA":
                                cond_clean = "E+Z"
                                swapped = True
                            elif cond_raw == "E+Z":
                                cond_clean = "E+4PBA"
                                swapped = True
                        for rep_idx in range(3):
                            val = pd.to_numeric(raw.iloc[rr, col_start + rep_idx], errors="coerce")
                            if pd.notna(val):
                                records.append({
                                    "cell_line": cell_line,
                                    "gene": gene,
                                    "time": cur_time,
                                    "condition_raw": cond_raw,
                                    "condition": cond_clean,
                                    "time_condition": f"{cur_time}_{cond_clean}" if cur_time != "baseline" else cond_clean,
                                    "replicate": rep_idx + 1,
                                    "rel_expr_2ddCt": float(val),
                                    "label_swap_corrected": swapped,
                                    "source_file": path.name,
                                })
                r += 9
            else:
                r += 1
        return pd.DataFrame(records)

    # Top 3 blocks of THP-1.xlsx (from 20251125) have E+4PBA <-> E+Z swapped!
    thp1_swapped_genes = {"CARS", "CHAC1", "ATF4", "TFRC", "CBS", "SLC7A11", "FTH1", "GSS", "HMOX1"}
    df_thp1 = parse_block_excel(f_thp1, "THP-1", fix_swap_genes=thp1_swapped_genes)
    # THP-1 dr.xlsx HMOX1 was MICE-imputed from THP1_THP1dr_full_analysis_package.zip (not measured on 20251216!)
    df_dr = parse_block_excel(f_dr, "THP-1/DR", fix_swap_genes=set(), exclude_genes={"HMOX1"})

    df_long = pd.concat([df_thp1, df_dr], ignore_index=True)

    # Summary statistics + Welch t-tests vs CON, vs CARS+E, and THP-1/DR vs THP-1
    cond_order = ["CON", "CARS", "12h_CARS+E", "12h_E+Z", "12h_E+4PBA", "24h_CARS+E", "24h_E+Z", "24h_E+4PBA"]
    sum_rows = []
    for (cl, g), sub in df_long.groupby(["cell_line", "gene"]):
        con_vals = sub.loc[sub["time_condition"] == "CON", "rel_expr_2ddCt"].values
        con_mean = float(np.mean(con_vals))
        for tc in cond_order:
            vals = sub.loc[sub["time_condition"] == tc, "rel_expr_2ddCt"].values
            if len(vals) == 0:
                continue
            mu = float(np.mean(vals))
            sd = float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan
            l2fc = float(np.log2(mu / con_mean)) if (mu > 0 and con_mean > 0) else np.nan
            p_vs_con = float(stats.ttest_ind(vals, con_vals, equal_var=False).pvalue) if tc != "CON" else 1.0
            # Compare E+Z and E+4PBA against matched timepoint CARS+E
            p_vs_carse = np.nan
            if tc.endswith("_E+Z") or tc.endswith("_E+4PBA"):
                tp = tc.split("_")[0]
                ce_vals = sub.loc[sub["time_condition"] == f"{tp}_CARS+E", "rel_expr_2ddCt"].values
                if len(ce_vals) > 1:
                    p_vs_carse = float(stats.ttest_ind(vals, ce_vals, equal_var=False).pvalue)
            sum_rows.append({
                "cell_line": cl,
                "gene": g,
                "time_condition": tc,
                "n_rep": len(vals),
                "mean_2ddCt": mu,
                "sd_2ddCt": sd,
                "log2FC_vs_CON": l2fc,
                "p_welch_vs_CON": p_vs_con,
                "p_welch_vs_matched_CARS_E": p_vs_carse,
                "label_swap_corrected": bool(sub.loc[sub["time_condition"] == tc, "label_swap_corrected"].any()),
                "data_status": "measured_verified",
            })
    # Explicitly add NA marker rows for unmeasured THP-1/DR HMOX1
    for tc in cond_order:
        sum_rows.append({
            "cell_line": "THP-1/DR",
            "gene": "HMOX1",
            "time_condition": tc,
            "n_rep": 0,
            "mean_2ddCt": np.nan,
            "sd_2ddCt": np.nan,
            "log2FC_vs_CON": np.nan,
            "p_welch_vs_CON": np.nan,
            "p_welch_vs_matched_CARS_E": np.nan,
            "label_swap_corrected": False,
            "data_status": "NOT_MEASURED_20251216_MICE_removed",
        })

    df_sum = pd.DataFrame(sum_rows)
    df_long.to_csv(OUT_NB / "WP7_cleaned_THP1_THP1dr_qPCR_long.tsv", sep="\t", index=False)
    df_sum.to_csv(OUT_NB / "WP7_cleaned_THP1_THP1dr_qPCR_summary.tsv", sep="\t", index=False)
    log_step(f"Saved cleaned Stage 2 qPCR: long={len(df_long)} rows, summary={len(df_sum)} rows.")
    return df_long, df_sum


# ============================================================================
# 3. CLEAN STAGE 2 BIOCHEMICAL ASSAYS (Fe2+, MDA, ROS, Cell Survival %)
# ============================================================================
def parse_stage2_biochem():
    log_step("Parsing and cleaning Stage 2 biochemical assays (Fe2+, MDA, ROS, Cell Survival)...")
    f_fig = NB_DIR / "二阶段qPCR结果" / "THP-1DR Figures.xlsx"
    f_sum = NB_DIR / "临时文件" / "Fe_MDA_ROS_processed_summary.xlsx"

    recs = []
    for sh, cl, scale_surv in [("20251116", "THP-1", 100.0), ("20251222", "THP-1/DR", 1.0)]:
        raw = pd.read_excel(f_fig, sheet_name=sh, header=None)
        # Rows 1..5: cols 0..3 = Fe, cols 4..7 = MDA (actually check exact column indices!)
        # Let's locate headers robustly
        def extract_block(header_row, col_label, metric_name, mult=1.0):
            for dr in range(1, 6):
                rr = header_row + dr
                if rr >= len(raw):
                    break
                cond = raw.iloc[rr, col_label]
                if pd.isna(cond):
                    continue
                cond_s = str(cond).strip()
                if cond_s not in ("con", "cars", "era", "era+Z", "era+4"):
                    continue
                for rep_i in range(3):
                    v = pd.to_numeric(raw.iloc[rr, col_label + 1 + rep_i], errors="coerce")
                    if pd.notna(v):
                        recs.append({
                            "cell_line": cl,
                            "metric": metric_name,
                            "condition": cond_s,
                            "replicate": rep_i + 1,
                            "value": float(v) * mult,
                            "source": f"THP-1DR Figures.xlsx[{sh}]",
                        })

        # Find exact cell coords for Fe, MDA, ROS, Cell Survial
        for r in range(len(raw)):
            for c in range(raw.shape[1]):
                s = str(raw.iloc[r, c]).strip()
                if s == "Fe":
                    extract_block(r, c, "Fe2+", 1.0)
                elif s == "MDA":
                    extract_block(r, c, "MDA", 1.0)
                elif s == "ROS":
                    extract_block(r, c, "ROS", 1.0)
                elif "Surv" in s:
                    extract_block(r, c, "Cell_survival_%", scale_surv)

    df_bio_long = pd.DataFrame(recs)

    # Note: con Cell_survival_% was absent in raw sheets 20251116/20251222 but present in Fe_MDA_ROS_processed_summary.xlsx
    bio_sum_xlsx = pd.read_excel(f_sum, sheet_name="Summary_mean_SD")

    # Build summary + pairwise Welch t-tests
    conds = ["con", "cars", "era", "era+Z", "era+4"]
    rows = []
    for cl in ["THP-1", "THP-1/DR"]:
        for m in ["Fe2+", "MDA", "ROS", "Cell_survival_%"]:
            sub = df_bio_long[(df_bio_long["cell_line"] == cl) & (df_bio_long["metric"] == m)]
            con_vals = sub.loc[sub["condition"] == "con", "value"].values
            era_vals = sub.loc[sub["condition"] == "era", "value"].values
            for cond in conds:
                vals = sub.loc[sub["condition"] == cond, "value"].values
                if len(vals) == 0 and m == "Cell_survival_%" and cond == "con":
                    # Pull reported summary from Fe_MDA_ROS_processed_summary.xlsx and flag!
                    hit = bio_sum_xlsx[(bio_sum_xlsx["Model"] == cl) & (bio_sum_xlsx["Metric"] == "Cell_survival_%") & (bio_sum_xlsx["Condition"] == "con")]
                    mu = float(hit["Mean"].iloc[0])
                    sd = float(hit["SD"].iloc[0])
                    rows.append({
                        "cell_line": cl, "metric": m, "condition": cond, "n_rep": 3,
                        "mean": mu, "sd": sd, "fc_vs_con": 1.0,
                        "p_vs_con": 1.0, "p_vs_era": np.nan,
                        "p_DR_vs_parent_same_cond": np.nan,
                        "provenance": "Summary_only_Fe_MDA_ROS_processed_summary.xlsx (absent in raw 20251116/20251222)",
                    })
                    continue
                mu = float(np.mean(vals))
                sd = float(np.std(vals, ddof=1))
                con_mu = float(np.mean(con_vals)) if len(con_vals) > 0 else (
                    float(bio_sum_xlsx.loc[(bio_sum_xlsx["Model"] == cl) & (bio_sum_xlsx["Metric"] == "Cell_survival_%") & (bio_sum_xlsx["Condition"] == "con"), "Mean"].iloc[0])
                )
                fc = mu / con_mu if con_mu > 0 else np.nan
                p_con = float(stats.ttest_ind(vals, con_vals, equal_var=False).pvalue) if (len(con_vals) > 1 and cond != "con") else np.nan
                p_era = float(stats.ttest_ind(vals, era_vals, equal_var=False).pvalue) if (len(era_vals) > 1 and cond != "era") else np.nan
                # Compare THP-1/DR vs THP-1 at same condition
                other_cl = "THP-1" if cl == "THP-1/DR" else "THP-1/DR"
                other_vals = df_bio_long[(df_bio_long["cell_line"] == other_cl) & (df_bio_long["metric"] == m) & (df_bio_long["condition"] == cond)]["value"].values
                p_dr = float(stats.ttest_ind(vals, other_vals, equal_var=False).pvalue) if len(other_vals) > 1 else np.nan
                rows.append({
                    "cell_line": cl, "metric": m, "condition": cond, "n_rep": len(vals),
                    "mean": mu, "sd": sd, "fc_vs_con": fc,
                    "p_vs_con": p_con, "p_vs_era": p_era,
                    "p_DR_vs_parent_same_cond": p_dr,
                    "provenance": "raw_triplicates_THP-1DR_Figures.xlsx",
                })
    df_bio_sum = pd.DataFrame(rows)
    df_bio_sum.to_csv(OUT_NB / "WP7_cleaned_THP1_THP1dr_biochem_Fe_MDA_ROS_viab.tsv", sep="\t", index=False)
    log_step(f"Saved cleaned biochemical summary: {len(df_bio_sum)} rows.")
    return df_bio_long, df_bio_sum


# ============================================================================
# 4. CLEAN STAGE 1 & 2 IC50 + STAGE 1 qPCR
# ============================================================================
def parse_ic50_and_stage1():
    log_step("Cleaning Stage 1/2 IC50 and 20241025 qPCR summaries...")
    # Fit exact 4PL Hill curve to CARS-OE-IC50.xlsx raw data (Erastin 0..150 uM in THP-1 CARS-OE)
    f_oe = NB_DIR / "二阶段qPCR结果" / "CARS-OE-IC50.xlsx"
    oe_raw = pd.read_excel(f_oe, sheet_name=0)
    doses = np.array([float(c) for c in oe_raw.columns[1:]])
    y_mat = oe_raw.iloc[:, 1:].astype(float).values
    y_mean = np.nanmean(y_mat, axis=0)

    def hill(x, ic50, h):
        return 1.0 / (1.0 + (x / ic50) ** h)

    popt, pcov = curve_fit(hill, doses, y_mean, p0=[30.0, 2.0], bounds=([1.0, 0.2], [500.0, 10.0]))
    oe_ic50_fit, oe_hill = float(popt[0]), float(popt[1])
    oe_ic50_se = float(np.sqrt(np.diag(pcov))[0])

    # Extract 20241025 Stage 1 qPCR (THP-1 & TF-1 CHAC1/HMOX1)
    f_s1 = NB_DIR / "Ersatin刺激THP-1和TF-1细胞对CHCA1和HMOX1基因影响qPCR检测-20241025.xlsx"
    s1_rows = []
    # Record IC50 entries
    ic50_entries = [
        ("IC50_Stage1", "KASUMI-1", "t(8;21) RUNX1-RUNX1T1", "Erastin", "2024-06-18 (excl 50 & 100 uM)", 2.20, "uM", "R2=0.925, P=0.00053; raw OD verified; 100 uM precipitated"),
        ("IC50_Stage1", "KASUMI-1", "t(8;21) RUNX1-RUNX1T1", "Erastin", "2024-06-18 (all 8 doses <=50 uM)", 2.62, "uM", "R2=0.610, P=0.0221; 50 uM hook effect"),
        ("IC50_Stage1", "KASUMI-1", "t(8;21) RUNX1-RUNX1T1", "Erastin", "2024-06-28 repeat (10k/well)", 4.25, "uM", "R2=0.905, P=0.00028; raw OD verified"),
        ("IC50_Stage1", "THP-1", "t(9;11) KMT2A-MLLT3", "Erastin", "2024-06-18 (probit 2 pts only)", 83.11, "uM", "WARNING: <=12.5 uM showed negative inhibition (hormesis); only 25 & 50 uM positive"),
        ("IC50_Stage2", "THP-1", "t(9;11) KMT2A-MLLT3", "Erastin", "Prism curve (生信分析/IC50/THP-1 IC50 E.png)", 87.17, "uM", "Confirmed on plot image; intrinsically Erastin-resistant"),
        ("IC50_Stage2", "THP-1_CARS-OE", "t(9;11) KMT2A-MLLT3", "Erastin", "Prism curve (生信分析/IC50/THP-1 OE E IC50.png)", 32.79, "uM", "2.66-fold sensitization vs parental THP-1 (87.17 -> 32.79 uM)"),
        ("IC50_Stage2", "THP-1_CARS-OE", "t(9;11) KMT2A-MLLT3", "Erastin", f"Hill fit to CARS-OE-IC50.xlsx (Hill={oe_hill:.2f}, SE={oe_ic50_se:.2f})", round(oe_ic50_fit, 2), "uM", "Raw 0-150 uM triplicates verified; 30 uM=41.5% surv, 50 uM=28.7% surv"),
        ("IC50_Stage2", "THP-1", "t(9;11) KMT2A-MLLT3", "Daunorubicin (DNR)", "Slides/Prism summary", 25.98, "ng/mL", "Parental baseline DNR IC50"),
        ("IC50_Stage2", "THP-1/DR", "t(9;11) KMT2A-MLLT3 (DNR-res)", "Daunorubicin (DNR)", "Slides/Prism summary", 35.00, "ng/mL", "1.35x modest DNR resistance vs parental THP-1"),
        ("IC50_Stage2", "THP-1/DR_CARS-OE+Era", "t(9;11) KMT2A-MLLT3 (DNR-res)", "Daunorubicin (DNR)", "Slides/Prism summary", 29.27, "ng/mL", "Partial DNR resensitization (-16.4%) under CARS-OE + Erastin"),
    ]
    for e in ic50_entries:
        s1_rows.append({
            "assay_type": e[0], "cell_line": e[1], "cytogenetics": e[2],
            "treatment_or_gene": e[3], "condition_detail": e[4],
            "value": e[5], "unit": e[6], "qc_notes": e[7],
        })

    # Add Stage 1 qPCR (20241025)
    s1_qpcr = [
        ("qPCR_Stage1_20241025", "THP-1", "t(9;11) KMT2A-MLLT3", "CHAC1", "Erastin 20uM 12h vs NC", 16.23, "fold (2^-ddCt)", "SD=5.05, P=0.0314; real Ct verified (GAPDH ~14.4-15.0)"),
        ("qPCR_Stage1_20241025", "THP-1", "t(9;11) KMT2A-MLLT3", "CHAC1", "Erastin 20uM 24h vs NC", 6.15, "fold (2^-ddCt)", "SD=1.32, P=0.0298; GAPDH shifted to 18.0 (cell death/RNA drop)"),
        ("qPCR_Stage1_20241025", "THP-1", "t(9;11) KMT2A-MLLT3", "HMOX1", "Erastin 20uM 12h vs NC", 0.80, "fold (2^-ddCt)", "SD=0.34, P=0.490 (NS at 12h)"),
        ("qPCR_Stage1_20241025", "THP-1", "t(9;11) KMT2A-MLLT3", "HMOX1", "Erastin 20uM 24h vs NC", 28.93, "fold (2^-ddCt)", "SD=3.84, P=0.0058; strong late oxidative-stress HMOX1 surge"),
        ("qPCR_Stage1_20241025", "TF-1", "Erythroleukemia (Non-KMT2A)", "CHAC1", "Erastin 2uM 12h vs NC", 162.49, "fold (2^-ddCt)", "WARNING: NC had 2/3 wells N/A (only 1 Ct=36.73); 24h all 3 wells N/A"),
        ("qPCR_Stage1_20241025", "TF-1", "Erythroleukemia (Non-KMT2A)", "HMOX1", "Erastin 2uM 12h vs NC", 5.61, "fold (2^-ddCt)", "SD=2.25, P=0.0906"),
        ("qPCR_Stage1_20241025", "TF-1", "Erythroleukemia (Non-KMT2A)", "HMOX1", "Erastin 2uM 24h vs NC", 87.58, "fold (2^-ddCt)", "SD=22.66, P=0.0215; GAPDH shifted to 20.17 (massive cytotoxicity at 2 uM!)"),
    ]
    for e in s1_qpcr:
        s1_rows.append({
            "assay_type": e[0], "cell_line": e[1], "cytogenetics": e[2],
            "treatment_or_gene": e[3], "condition_detail": e[4],
            "value": e[5], "unit": e[6], "qc_notes": e[7],
        })

    df_s1 = pd.DataFrame(s1_rows)
    df_s1.to_csv(OUT_NB / "WP7_cleaned_IC50_and_Stage1_qPCR.tsv", sep="\t", index=False)
    log_step(f"Saved IC50 & Stage 1 qPCR summary ({len(df_s1)} rows); Hill fit CARS-OE IC50={oe_ic50_fit:.2f} uM.")
    return df_s1


# ============================================================================
# 5. CLINICAL N=29 RAW QUANTSTUDIO .XLS VERIFICATION & SENSITIVITY ANALYSIS
# ============================================================================
def audit_clinical_n29():
    log_step("Reconstructing & auditing Clinical N=29 directly from raw QuantStudio .xls exports...")
    qdir = NB_DIR / "生信分析" / "QPCR" / "QPCR"
    genes6 = ["GAPDH", "CARS1", "ABCB1", "ACSL4", "GCLC", "GSS"]
    gene_means = {}
    gene_sds = {}
    for g in genes6:
        sheets, sc = parse_biff8_sheets(read_ole2_workbook(qdir / f"{g}.xls"))
        cells = sc[sheets.index("Results")]
        hdr_r = [r for (r, c), v in cells.items() if str(v).strip() == "Sample Name"][0]
        hdr = {c: str(cells.get((hdr_r, c), "")).strip() for c in range(25) if (hdr_r, c) in cells}
        sn_c = [c for c, v in hdr.items() if v == "Sample Name"][0]
        ct_c = [c for c, v in hdr.items() if v.upper() in ("CT", "CТ") or v == "Cт"][0]
        rows = []
        for r in range(hdr_r + 1, max(rr for rr, cc in cells) + 1):
            sn = str(cells.get((r, sn_c), "")).strip()
            ct = cells.get((r, ct_c), None)
            m = re.match(r"^(\d+)-(\d+)$", sn)
            if m and isinstance(ct, (int, float)):
                rows.append((int(m.group(1)), int(m.group(2)), float(ct)))
        df_g = pd.DataFrame(rows, columns=["xls_sample_id", "rep", "ct"])
        agg = df_g.groupby("xls_sample_id")["ct"].agg(["mean", "std"])
        gene_means[g] = agg["mean"]
        gene_sds[g] = agg["std"]

    ct_df = pd.DataFrame(gene_means).loc[1:29]
    neg_dct = pd.DataFrame({g: -(ct_df[g] - ct_df["GAPDH"]) for g in ["CARS1", "ABCB1", "GCLC", "GSS", "ACSL4"]})
    # Exact population z-score (ddof=0) matches 临床样本结果.xlsx to 0.000000!
    z_pop = (neg_dct - neg_dct.mean()) / neg_dct.std(ddof=0)
    fs_recomp = (
        -0.82 * z_pop["CARS1"]
        + 0.17 * z_pop["ABCB1"]
        + 1.31 * z_pop["GCLC"]
        - 1.09 * z_pop["GSS"]
        + 1.33 * z_pop["ACSL4"]
    )

    # Also read exact patient-row sample mapping from GAPDH.xls Sheet1!
    sheets_g, sc_g = parse_biff8_sheets(read_ole2_workbook(qdir / "GAPDH.xls"))
    cells_s1 = sc_g[sheets_g.index("Sheet1")]
    sheet1_order = []
    for r in range(1, 30):
        sn = str(cells_s1.get((r, 4), "")).strip()
        m = re.match(r"^(\d+)-", sn)
        if m:
            sheet1_order.append(int(m.group(1)))

    # Load clinical metadata and strip ALL PII (never export patient names!)
    clin = pd.read_excel(NB_DIR / "生信分析" / "QPCR" / "临床样本结果.xlsx")
    clin = clin.reset_index(drop=True)
    # Match each clinical row 1-to-1 to exact xls_sample_id via unique ferroptosis score
    matched_ids = []
    used = set()
    for sc_val in clin["ferroptosis score"].values:
        diffs = np.abs(fs_recomp.values - sc_val)
        for idx in np.argsort(diffs):
            sid = int(fs_recomp.index[idx])
            if sid not in used:
                matched_ids.append((sid, float(diffs[idx])))
                used.add(sid)
                break

    def parse_age_years(s):
        s = str(s).strip()
        m = re.search(r"(\d+(?:\.\d+)?)", s)
        if not m:
            return np.nan
        val = float(m.group(1))
        return val / 12.0 if ("月" in s and "岁" not in s) else val

    def parse_surv_m(s):
        m = re.search(r"(\d+(?:\.\d+)?)", str(s))
        return float(m.group(1)) if m else np.nan

    anon = pd.DataFrame({
        "patient_id": [f"P{i+1:02d}" for i in range(len(clin))],
        "xls_sample_id": [x[0] for x in matched_ids],
        "score_recomp_abs_diff": [x[1] for x in matched_ids],
        "sex": clin["性别"].astype(str).str.strip().map({"男": "Male", "女": "Female"}),
        "age_years": [round(parse_age_years(x), 2) for x in clin["年龄"]],
        "FAB": clin["FAB分类"].astype(str).str.strip(),
        "is_APL_M3": clin["FAB分类"].astype(str).str.strip() == "M3",
        "outcome_raw": clin["EFS事件"].astype(str).str.strip(),
        "outcome_eng": clin["EFS事件"].astype(str).str.strip().map({
            "存活": "CR_alive", "死亡": "Death", "放弃": "Abandonment_pure", "复发放弃": "Relapse_then_abandon"
        }),
        "survival_months": [parse_surv_m(x) for x in clin["生存期"]],
        "orig_binary_event": (clin["EFS事件"].astype(str).str.strip() != "存活").astype(int),
        "ferroptosis_score_published": clin["ferroptosis score"].astype(float),
        "ferroptosis_score_recomputed_xls": [float(fs_recomp.loc[x[0]]) for x in matched_ids],
        "ferro_group_sheet": clin["ferro_group"].astype(str).str.strip(),
        "ferro_group_cut_neg1085": np.where(clin["ferroptosis score"] >= -1.085, "High", "Low"),
    })
    for g in ["CARS1", "ABCB1", "ACSL4", "GCLC", "GSS"]:
        anon[f"neg_dCt_{g}"] = [round(float(neg_dct.loc[x[0], g]), 4) for x in matched_ids]
        anon[f"z_{g}"] = [round(float(z_pop.loc[x[0], g]), 4) for x in matched_ids]

    max_diff = anon["score_recomp_abs_diff"].max()
    log_step(f"Clinical N=29 1-to-1 raw .xls verification: max_abs_diff={max_diff:.6f}, Sheet1 order match={anon['xls_sample_id'].tolist() == sheet1_order}")
    anon.to_csv(OUT_NB / "WP7_cleaned_Clinical_N29_anonymized.tsv", sep="\t", index=False)

    # Sensitivity analysis across 5 cohort definitions + individual 5 genes!
    scenarios = [
        ("A_All_N29_Original", anon, "All N=29 as originally coded (Death+Relapse+Abandon vs CR)"),
        ("B_NonAPL_N22_Original", anon[~anon["is_APL_M3"]], "Non-APL only (excl 7 M3/APL), original outcome"),
        ("C_Excl_PureAbandon_N21", anon[anon["outcome_eng"] != "Abandonment_pure"], "Excl 8 pure abandonment (Death + Relapse_abandon vs CR)"),
        ("D_NonAPL_CleanBio_N15", anon[(~anon["is_APL_M3"]) & (anon["outcome_eng"] != "Abandonment_pure")], "Cleanest biological non-APL (excl M3 & pure abandonment)"),
        ("E_Excl_0m_PureAbandon_N24", anon[~((anon["outcome_eng"] == "Abandonment_pure") & (anon["survival_months"] == 0))], "Excl 5 zero-month pure abandonment cases only"),
    ]
    sens_rows = []
    for sc_id, sub, desc in scenarios:
        y = sub["orig_binary_event"].values
        n_tot = len(sub)
        n_ev = int(y.sum())
        n_cr = n_tot - n_ev
        # Evaluate full 5-gene score + each individual gene (note CARS1 & GSS have negative LASSO weights!)
        features = [
            ("Ferroptosis_5Gene_Score", "ferroptosis_score_published", +1),
            ("CARS1_expr (-dCt)", "neg_dCt_CARS1", -1),
            ("ACSL4_expr (-dCt)", "neg_dCt_ACSL4", +1),
            ("GCLC_expr (-dCt)", "neg_dCt_GCLC", +1),
            ("GSS_expr (-dCt)", "neg_dCt_GSS", -1),
            ("ABCB1_expr (-dCt)", "neg_dCt_ABCB1", +1),
        ]
        for fname, col, expected_dir in features:
            vals = sub[col].values
            auc_raw = float(roc_auc_score(y, vals))
            auc_dir = auc_raw if expected_dir > 0 else (1.0 - auc_raw)
            ev_v = vals[y == 1]
            cr_v = vals[y == 0]
            mwu_p = float(stats.mannwhitneyu(ev_v, cr_v, alternative="two-sided").pvalue)
            fisher_or, fisher_p = np.nan, np.nan
            if col == "ferroptosis_score_published":
                hi = (vals >= -1.085).astype(int)
                a = int(((hi == 1) & (y == 1)).sum())
                b = int(((hi == 1) & (y == 0)).sum())
                c_ = int(((hi == 0) & (y == 1)).sum())
                d_ = int(((hi == 0) & (y == 0)).sum())
                fisher_or, fisher_p = stats.fisher_exact([[a, b], [c_, d_]])
            sens_rows.append({
                "scenario_id": sc_id,
                "scenario_desc": desc,
                "feature": fname,
                "expected_relapse_sign": "Higher=Relapse" if expected_dir > 0 else "Lower=Relapse",
                "N": n_tot,
                "N_event": n_ev,
                "N_CR": n_cr,
                "mean_event": float(np.mean(ev_v)),
                "mean_CR": float(np.mean(cr_v)),
                "diff_event_minus_CR": float(np.mean(ev_v) - np.mean(cr_v)),
                "AUC_raw_higher_is_event": round(auc_raw, 4),
                "AUC_in_expected_LASSO_dir": round(auc_dir, 4),
                "MWU_p_two_sided": mwu_p,
                "Fisher_OR_cut_neg1085": float(fisher_or) if pd.notna(fisher_or) else np.nan,
                "Fisher_p_cut_neg1085": float(fisher_p) if pd.notna(fisher_p) else np.nan,
            })
    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(OUT_NB / "WP7_cleaned_Clinical_N29_sensitivity_and_genes.tsv", sep="\t", index=False)
    log_step(f"Saved Clinical N=29 sensitivity + single-gene table ({len(df_sens)} rows).")
    # Print single-gene highlights
    for sc in ["A_All_N29_Original", "D_NonAPL_CleanBio_N15"]:
        print(f"\n--- Clinical N=29 Single-Gene Breakdown [{sc}] ---")
        print(df_sens[df_sens["scenario_id"] == sc][["feature", "diff_event_minus_CR", "AUC_raw_higher_is_event", "AUC_in_expected_LASSO_dir", "MWU_p_two_sided"]].to_string(index=False))
    return anon, df_sens


# ============================================================================
# 6. FORENSIC DATA CLEANING ISSUES REGISTER & CROSS-STUDY INTEGRATION MATRIX
# ============================================================================
def build_registers_and_integration(df_q_sum, df_bio_sum, df_sens):
    log_step("Building Forensic Data-Cleaning Register and Cross-Study Integration Matrix...")

    issues = [
        ("ISS-01", "CRITICAL", "Label Swap (Wet-Lab qPCR)",
         "二阶段qPCR结果\\THP-1.xlsx; Figures1128.xlsx; THP-1DR Figures.xlsx[20251125]; THP1_THP1dr_full_analysis_package.zip",
         "Top 3 blocks (CARS/CHAC1/ATF4, TFRC/CBS/SLC7A11, FTH1/GSS/HMOX1) swapped row labels E+4PBA <-> E+Z relative to 20251127 bottom blocks (ABCB1/ACSL4/CTH/GCLC/GPX4/MAT2A), THP-1 dr.xlsx, and Fe/MDA/ROS biochemical data.",
         "Without fixing, Z-VAD-FMK appears to massively amplify ferroptosis while 4-PBA appears inert—directly contradicting biochemical Fe/MDA/ROS/viability and THP-1/DR.",
         "FIXED in WP7_cleaned_THP1_THP1dr_qPCR_long.tsv & summary.tsv (label_swap_corrected=True flagged). Discard old ZIP DEG outputs."),
        ("ISS-02", "CRITICAL", "Corrupted Parser & MICE-Imputed Unmeasured Gene",
         "二阶段qPCR结果\\THP1_THP1dr_full_analysis_package.zip; 二阶段qPCR结果\\THP-1 dr.xlsx",
         "THP-1/DR did NOT measure HMOX1 on 20251216. The ZIP parsed bottom Fe/ROS numbers as fake conditions of GCLC/MAT2A/GSS, ran MICE producing absurd values (-936 to -23025), and MICE-imputed HMOX1 (4.96/15.73/7.98/22.55) was pasted into THP-1 dr.xlsx as real data! Also main_contrast_deg compared 24h CON (both normalized to 1.0 -> vacuous FDR=0.993).",
         "Pasting MICE-imputed values as real wet-lab qPCR is a fatal peer-review / scientific integrity violation.",
         "FIXED: Removed MICE-imputed HMOX1 from THP-1/DR (marked NOT_MEASURED_20251216). Never submit ZIP tables or THP-1 dr.xlsx HMOX1 rows."),
        ("ISS-03", "CRITICAL", "Explicitly Simulated / Reconstructed Files in Workspace",
         "THP1_Erastin_Fer1_CCK8_0-48h_q2h.xlsx; 临时文件\\LipidROS_Fe_MDA_ROS_processed_summary.xlsx; 临时文件\\gene_expression_planB.csv",
         "Row 1 of THP1_Erastin_Fer1_CCK8_0-48h_q2h.xlsx states 'NOTE: Simulated CCK-8 OD450 values (n=3)' (reverse-simulated from % table 生信分析\\fer-1 rescue\\数据-1.xlsx). gene_expression_planB.csv states 'Reconstructed standardized values for methods illustration (Plan B); not real expression.'",
         "Submitting reverse-simulated OD values as raw plate-reader data constitutes data fabrication.",
         "QUARANTINE both files; verify raw plate-reader OD source for 数据-1.xlsx or repeat real Fer-1 rescue CCK-8 assay."),
        ("ISS-04", "CRITICAL", "Fabricated / Placeholder Draft Manuscript Numbers",
         "临时文件\\TOP_TIER_Cell_Death_and_Disease_Submission_CARS1_Ferroptosis_Pediatric_AML.docx",
         "Claims lentiviral CARS1 >3x OE, Erastin IC50 7.2->3.9 uM, C11-BODIPY flow cytometry, GSH -35%—none exist in any raw lab file (real data: transient 2.1-2.5x OE, Erastin IC50 87.17->32.79 uM, Elabscience MDA/Fe2+/DCFH-DA kits, WB).",
         "Using this draft would introduce completely false experimental methods and numbers into submission.",
         "QUARANTINE / DO NOT USE this draft. Anchor all writing strictly to verified cleaned WP7 tables."),
        ("ISS-05", "HIGH", "Corrupted Downstream Clinical Ct Sheet (Real .xls EXONERATED!)",
         "临时文件\\CT_values_29samples_5genes_GAPDH.xlsx (corrupted) vs 生信分析\\QPCR\\QPCR\\*.xls (REAL GOLD STANDARD)",
         "Temporary Excel pasted constant GAPDH Ct (14.215/14.582/14.426, copied from 20241025 THP-1 Erastin 12h!) across all 29 patients with scrambled sample order. HOWEVER, raw QuantStudio 96-well exports (GAPDH/CARS1/ABCB1/ACSL4/GCLC/GSS.xls, 87 wells each, rep SD 0.09-0.14) are 100% genuine and reproduce 临床样本结果.xlsx ferroptosis scores to maxDiff=0.000000!",
         "Prevents false alarm while warning never to upload the corrupted temporary Ct file as raw data.",
         "VERIFIED & FIXED: Archive raw 6 .xls files as gold-standard source; delete/quarantine 临时文件\\CT_values_29samples_5genes_GAPDH.xlsx."),
        ("ISS-06", "HIGH", "Clinical N=29 Outcome Definition, APL Mixing & PII",
         "生信分析\\QPCR\\临床样本结果.xlsx; 生信分析\\QPCR\\Tables.xlsx; 临时文件\\AML原始数据.xlsx",
         "7/29 (24.1%) are M3/APL; 8/29 are pure treatment abandonment ('放弃', 5 with survival=0m) coded as Relapse—and pure abandonment has the HIGHEST scores (mean +1.29 vs Death -0.52 vs CR -0.89). Cleanest non-APL biological AUC drops from 0.854 (P=0.0018) to 0.732 (P=0.152, N=15). Also Tables.xlsx inverted Fisher OR (0.115 vs 9.60), Tables_Haematologica used inconsistent High counts (12/18 vs 16/18), and raw Excel files contain unredacted patient names/IDs.",
         "Reviewers at Haematologica/Blood will immediately challenge APL inclusion, 0m abandonment coding, inverted OR, and patient PII.",
         "FIXED: Anonymized P01-P29 table + 5-scenario sensitivity table created; frame N=29 transparently with non-APL & abandonment sensitivity analyses."),
        ("ISS-07", "HIGH", "Step 5 Survival Leakage & Baseline Prognostic Null",
         "生信分析\\step5_survival_analysis_results.csv vs 审稿补充分析_外部验证_中介分析_20260629",
         "5-gene score trained on TARGET Relapsed (sample_type=04) vs CR (AUC=0.855), then evaluated on mixed CR+Relapsed specimens in Step 5 Cox (reverse causality / immortal-time leakage). On clean baseline-only cohorts (TCGA N=142, GSE12417 N=162+78, TARGET initial N=397), survival C-index is 0.42-0.46 (null) and clean 4-gene causal mediation is null.",
         "Claiming the 5-gene score is a baseline diagnostic survival predictor is refuted by external validation.",
         "RECONCILED WITH WP6: Reframe 5-gene score honestly as a post-relapse dynamic adaptive redox-state classifier (mirroring WP6 paired relapse CARS1↓/ACSL4↑/GSH↑)."),
        ("ISS-08", "HIGH", "Step 7 'Drug Sensitivity' Was Literature-Simulated, Not Measured",
         "生信分析\\step7_drug_sensitivity_predictions.csv; step7_drug_sensitivity_summary.csv",
         "Model_type='literature_calibrated'—a hand-coded literature linear sum of genes rather than real pharmacogenomics (GDSC/PRISM/BEAT), creating circular correlation with the 5-gene score.",
         "Presenting circular gene-weighted formulas as 'drug IC50 prediction' will be rejected by bioinfo reviewers.",
         "REPLACED BY WP4/WP6: Use real BEAT AML ex vivo 121-drug screening (Venetoclax, PI3K/mTORi, AT7519, quizartinib) + planned WP8 DepMap/PRISM."),
        ("ISS-09", "MODERATE", "Gene Naming Drift (GSH vs GSS vs GPX4) Across Stage 2 Sheets",
         "二阶段qPCR结果\\THP-1DR Figures.xlsx[20251125 & 20251127] vs Figures1128.xlsx vs THP-1.xlsx",
         "20251125 labeled GSS as 'GSH'; 20251127 in THP-1DR Figures.xlsx mislabeled GPX4 as 'GSS' (correctly named GPX4 in Figures1128.xlsx & THP-1.xlsx).",
         "Causes GSS/GPX4 confusion and misclassified GSS as a 'metabolite' in the old ZIP package.",
         "FIXED in WP7 cleaned qPCR tables; verified identical replicate values match GSS (20251125) and GPX4 (20251127)."),
        ("ISS-10", "MODERATE", "Missing Raw 'con' Triplicates for Cell_survival_% & Early IC50 Hormesis",
         "二阶段qPCR结果\\THP-1DR Figures.xlsx[20251116 & 20251222]; IC50分析结果\\THP-1 KASUMI-1 Erastin IC50-20240618.xlsx",
         "Raw sheets 20251116/20251222 list Cell Survial for cars/era/era+Z/era+4 only (con 93.1%/94.1% appears only in Fe_MDA_ROS_processed_summary.xlsx). Also 20240618 THP-1 Erastin IC50 (83.11 uM) had only 2 positive inhibition doses due to 100 uM precipitation and low-dose hormesis.",
         "Minor audit gap for con survival raw OD; 20240618 THP-1 IC50 should be superseded by Stage 2 Prism IC50 (87.17 uM) and CARS-OE-IC50.xlsx (32.79 / 27.6 uM).",
         "DOCUMENTED: Flagged provenance in WP7 biochemical & IC50 tables; use Stage 2 Prism/Hill curves as primary IC50."),
        ("ISS-11", "MODERATE", "11 Exact Duplicate Files & Version Sprawl (425 Files, 4.70 GB)",
         "G:\\AML-CARS1\\CARS&铁死亡 笔记本电脑 (multiple folders)",
         "11 exact MD5 duplicates (<=30 MB, mostly bioinfo figures + 2 identical docx drafts + duplicate WB/qPCR files) and 3.7 GB of raw intermediate expression CSVs mixed with drafts and temp files.",
         "High risk of picking outdated/corrupted figures or drafts when assembling submission.",
         "ORGANIZED: Full 425-file categorized deduplicated catalog saved in WP7_notebook_file_catalog_cleaned.tsv without touching original files."),
        ("ISS-12", "MODERATE", "Bulk Unadjusted Co-Expression Confounded by Myelomonocytic Lineage",
         "生信分析\\step6_cars1_gsea_enrichment.csv vs WP1 & WP6",
         "Bulk unadjusted CARS1 correlations with ACSL4/LPCAT3/GPX4 suffer from Simpson's paradox driven by myelomonocytic/monocytic lineage fraction (WP1). Only POR, ATF4-ISR, PSAT1, and AIFM2-GPX4 switch survive 6-lineage deconfounding & scRNA within-state testing.",
         "Bulk unadjusted correlation cannot prove cell-intrinsic CARS1-ACSL4/GPX4 regulation in patient blasts.",
         "INTEGRATED: Pair WP1/WP6 deconfounded clinical biology (POR/AIFM2/PSAT1) with WP7 wet-lab causal THP-1 CARS1-OE evidence!"),
    ]
    df_issues = pd.DataFrame(issues, columns=[
        "issue_id", "severity", "category", "affected_files",
        "forensic_evidence", "scientific_risk", "remediation_status"
    ])
    df_issues.to_csv(OUT_NB / "WP7_Data_Cleaning_Issues_Register.tsv", sep="\t", index=False)

    # Cross-Study Integration Matrix
    # Pull quick key numbers from cleaned tables
    def q_val(cl, g, tc):
        s = df_q_sum[(df_q_sum["cell_line"] == cl) & (df_q_sum["gene"] == g) & (df_q_sum["time_condition"] == tc)]["mean_2ddCt"]
        return float(s.iloc[0]) if len(s) and pd.notna(s.iloc[0]) else np.nan

    def n29_g(sc_id, feat):
        s = df_sens[(df_sens["scenario_id"] == sc_id) & (df_sens["feature"] == feat)]
        return float(s["AUC_raw_higher_is_event"].iloc[0]), float(s["MWU_p_two_sided"].iloc[0])

    c_auc_all, c_p_all = n29_g("A_All_N29_Original", "CARS1_expr (-dCt)")
    c_auc_bio, c_p_bio = n29_g("D_NonAPL_CleanBio_N15", "CARS1_expr (-dCt)")
    a_auc_all, a_p_all = n29_g("A_All_N29_Original", "ACSL4_expr (-dCt)")
    g_auc_all, g_p_all = n29_g("A_All_N29_Original", "GCLC_expr (-dCt)")
    gs_auc_all, gs_p_all = n29_g("A_All_N29_Original", "GSS_expr (-dCt)")
    ab_auc_all, ab_p_all = n29_g("A_All_N29_Original", "ABCB1_expr (-dCt)")

    integ = [
        ("CARS1 (Core Node)",
         "TARGET 5-gene LASSO weight -0.82 (lower in Relapsed code 04); baseline OS/EFS C-index null (0.42-0.46).",
         f"OE {q_val('THP-1','CARS','CARS'):.2f}x (THP-1) / {q_val('THP-1/DR','CARS','CARS'):.2f}x (THP-1/DR) + WB confirmed; lowers Erastin IC50 87.2->32.8 uM & boosts Fe2+/MDA/ROS.",
         f"Real .xls N=29: Event vs CR AUC(higher=Ev)={c_auc_all:.3f} (lower in Event, P={c_p_all:.4f}); Clean Non-APL N=15 AUC={c_auc_bio:.3f} (P={c_p_bio:.4f}).",
         "WP1-WP6: Paired relapse drops robustly (KMT2A-r Δ=-0.27 SD, P=0.004; Non-KMT2A Δ=-0.32 SD); #1/21 AARS for AIFM2-GPX4 switch; Role B stratifier (4.10/5.0).",
         "CONCORDANT: Relapse selects for CARS1↓ ferroptosis escape; restoring CARS1 causally re-sensitizes t(9;11) AML blasts to Erastin!"),
        ("ATF4 / CHAC1 (ISR Axis)",
         "Highlighted in manuscript mechanism; not in 5-gene LASSO.",
         f"CARS-OE induces ATF4 {q_val('THP-1','ATF4','CARS'):.1f}x (THP-1, WB↑) / {q_val('THP-1/DR','ATF4','CARS'):.2f}x (DR) & CHAC1 {q_val('THP-1','CHAC1','CARS'):.2f}x / {q_val('THP-1/DR','CHAC1','CARS'):.2f}x; Erastin+4PBA surges to 162x/31x & 12x/89x.",
         "Not measured in N=29.",
         "WP1-WP6: Cell-intrinsic CARS1-ISR coupling survives 6-lineage deconfounding (β=+0.34 TARGET, +0.44 GSE17855, +0.41 BEAT); scRNA within-GMP r=+0.37; KMT2A-r ISR+CARS1+ synergistic on AIFM2.",
         "STRONG CAUSAL SYNERGY: Wet-lab proves CARS1-OE causally triggers GCN2/ATF4/CHAC1 cysteine-starvation ISR; explains WP1/WP6 patient co-expression."),
        ("CBS / CTH / MAT2A (Transsulfuration & SAM)",
         "Proposed as compensatory cysteine rescue when CARS1 is low (Hayano 2016).",
         f"CARS-OE suppresses CBS ({q_val('THP-1','CBS','CARS'):.2f}x/{q_val('THP-1/DR','CBS','CARS'):.2f}x, WB↓), CTH ({q_val('THP-1','CTH','CARS'):.2f}x/{q_val('THP-1/DR','CTH','CARS'):.2f}x), MAT2A ({q_val('THP-1','MAT2A','CARS'):.2f}x/{q_val('THP-1/DR','MAT2A','CARS'):.2f}x); 24h Era+4PBA crashes to 0.11-0.46x.",
         "Not measured in N=29.",
         "WP1/WP6: Steady-state bulk CBS/CTH deconfounded beta with CARS1 is modest/null in TARGET KMT2A-r (+0.11 NS), while PSAT1 (+0.52) & MTHFD2 (+0.43) dominate de novo Ser-Cys-1C flux.",
         "MECHANISTIC CLARIFICATION: Acute CARS1-OE blocks transsulfuration (CBS/CTH↓) as predicted by Hayano 2016, while in vivo KMT2A-r tumors also rely on PSAT1/1C serine-glycine flux (WP6)."),
        ("SLC7A11 / GCLC / GSS / GPX4 (GSH Defense)",
         f"5-gene LASSO: GCLC +1.31, GSS -1.09 (discordant signs).",
         f"CARS-OE lowers SLC7A11 ({q_val('THP-1','SLC7A11','CARS'):.2f}x/{q_val('THP-1/DR','SLC7A11','CARS'):.2f}x), GCLC ({q_val('THP-1','GCLC','CARS'):.2f}x/{q_val('THP-1/DR','GCLC','CARS'):.2f}x), GSS ({q_val('THP-1','GSS','CARS'):.2f}x/{q_val('THP-1/DR','GSS','CARS'):.2f}x), GPX4 ({q_val('THP-1','GPX4','CARS'):.2f}x/{q_val('THP-1/DR','GPX4','CARS'):.2f}x, WB↓); 24h Era+4PBA crashes GPX4 to 0.15-0.27x.",
         f"Real .xls N=29: GCLC AUC={g_auc_all:.3f} (P={g_p_all:.4f}), GSS AUC={gs_auc_all:.3f} (P={gs_p_all:.4f}).",
         "WP1/WP6: Bulk GPX4-CARS1 correlation flips sign (Simpson's paradox, deconfounded β=-0.24 TARGET KMT2A-r); steady-state tumors upregulate SLC7A11 (+0.32) & AIFM2 (+0.41) to survive high CARS1! t(9;11) has highest GPX4 (+0.68 SD).",
         "UNIFYING PARADOX RESOLUTION: Acute CARS1-OE collapses GSH-GPX4 defense in vitro; steady-state primary KMT2A-r blasts survive high CARS1 by switching from GPX4 to AIFM2 (FSP1) + SLC7A11!"),
        ("AIFM2 (FSP1) / POR / PSAT1 / DHODH (WP6 Novel Axis)",
         "Step 6 GSEA noted POR (ρ=0.61) as #1 CARS1 ferroptosis correlate, but AIFM2/PSAT1/DHODH were completely omitted from 5-gene model & wet lab.",
         "NOT MEASURED in any notebook wet-lab experiment! (Major actionable wet-lab/dry-lab gap.)",
         "Not measured in N=29.",
         "WP2/WP6: CARS1 is #1/21 AARS for AIFM2-GPX4 (β=+0.41 TARGET KMT2A-r, +0.34 BEAT); POR β=+0.56 in GSE17855 KMT2A-r; PSAT1-PSPH auxotrophy AUC=0.923 in KMT2A-r; t(9;11) co-elevates GPX4+AIFM2+PSAT1.",
         "HIGHEST-VALUE NOVELTY BRIDGE: Explains why THP-1 t(9;11) resists Erastin (IC50=87 uM vs KASUMI-1 2-4 uM) AND predicts FSP1i (iFSP1/icFSP1) + Erastin/Venetoclax synergy!"),
        ("ACSL4 / TFRC / FTH1 / HMOX1 (Iron & PUFA Peroxidation)",
         "5-gene LASSO: ACSL4 +1.33; Step 6 Lipid_Peroxidation NES=2.04.",
         f"CARS-OE spikes ACSL4 ({q_val('THP-1','ACSL4','CARS'):.1f}x/{q_val('THP-1/DR','ACSL4','CARS'):.2f}x) & TFRC ({q_val('THP-1','TFRC','CARS'):.1f}x/{q_val('THP-1/DR','TFRC','CARS'):.2f}x), lowers FTH1 ({q_val('THP-1','FTH1','CARS'):.2f}x/{q_val('THP-1/DR','FTH1','CARS'):.2f}x), boosts Fe2+ 2.4x/2.0x & MDA 3.4x/2.6x. THP-1/DR has blunted ACSL4 induction (8.4x vs 125x).",
         f"Real .xls N=29: ACSL4 AUC={a_auc_all:.3f} (P={a_p_all:.4f}).",
         "WP1/WP6: Bulk ACSL4 confounded by monocytic lineage (deconfounded β~0 in TARGET); at relapse ACSL4 rises (+0.20) while LPCAT3 drops (-0.42 in KMT2A-r), decoupling PUFA synthesis from membrane esterification!",
         "CRITICAL INSIGHT: THP-1/DR's 15-fold blunted ACSL4 induction & lower MDA despite 2.2x basal Fe2+ and 6.3x basal ROS directly mirrors WP6 KMT2A-r relapse PUFA-membrane remodeling!"),
        ("ABCB1 & Drug Resistance (DNR / Venetoclax / PI3K-mTORi)",
         "5-gene LASSO: ABCB1 +0.17; Step 7 drug sensitivity was literature-calibrated (circular).",
         f"CARS-OE+Erastin induces ABCB1 mRNA (66x/19x), yet functionally lowers THP-1/DR DNR IC50 (35.0->29.3 ng/mL); Z-VAD-FMK null (surv 32.9% vs 32.9%); 4-PBA (3 mM) POTENTIATES ferroptosis (surv 32.9->24.2%, DR 45.8->22.9%).",
         f"Real .xls N=29: ABCB1 AUC={ab_auc_all:.3f} (P={ab_p_all:.4f}).",
         "WP4/WP6 (Real BEAT 121 drugs): High CARS1 predicts Venetoclax RESISTANCE (r=+0.34, KMT2A-r r=+0.63 via BCL2A1↑/BCL2↓) and PI3K/mTORi (BEZ235, GDC-0941) & CDK-i (AT7519) SENSITIVITY!",
         "TRANSLATIONAL UPGRADE: Replace circular Step 7 with real BEAT pharmacogenomics + explain 4-PBA's paradoxical ferroptosis sensitization (HDACi + adaptive UPR collapse)."),
        ("KMT2A-r Subtype & Cell-Line Identity",
         "Notebook treated THP-1 as generic pediatric AML without analyzing KMT2A-MLLT3 / t(9;11) partner specificity.",
         "THP-1 & THP-1/DR = t(9;11) KMT2A-MLLT3 (Erastin IC50=87.2 uM); KASUMI-1 = t(8;21) RUNX1-RUNX1T1 (IC50=2.2-4.2 uM); TF-1 = erythroleukemia (massive death at 2 uM); PBMC = normal control (WB).",
         "N=29 clinical cohort has FAB (M0-M7 incl. 7 M3/APL) but lacks KMT2A fusion annotations (hospital AML原始数据.xlsx has 125 pediatric AML molecular records).",
         "WP6: KMT2A-r (N=183 TARGET, 47 GSE17855, 22 BEAT) shows extreme partner heterogeneity: t(9;11) has highest GPX4 (+0.68), AIFM2 (+0.97), PSAT1 (+1.20), whereas t(6;11) has lowest GPX4 & worst MRD!",
         "HUGE DISCOVERY: Cell-line Erastin sensitivity ranking (THP-1 87 uM >> KASUMI-1 2-4 uM ~ TF-1 2 uM) is DIRECTLY predicted by WP6's t(9;11) GPX4+AIFM2+PSAT1 triple-buffer signature!"),
    ]
    df_integ = pd.DataFrame(integ, columns=[
        "domain", "notebook_bioinfo", "notebook_wetlab",
        "notebook_clinical_N29", "antigravity_WP0_WP6", "integrated_synthesis"
    ])
    df_integ.to_csv(OUT_NB / "WP7_CrossStudy_Integration_Matrix.tsv", sep="\t", index=False)
    log_step(f"Saved Issues Register ({len(df_issues)} items) and Integration Matrix ({len(df_integ)} domains).")
    return df_issues, df_integ


# ============================================================================
# 7. PUBLICATION FIGURE: Fig10_WP7_Notebook_WetLab_Bioinfo_Integration
# ============================================================================
def make_fig10(df_q_sum, df_bio_long, df_bio_sum, df_sens):
    log_step("Generating Fig10_WP7_Notebook_WetLab_Bioinfo_Integration.png/.pdf ...")
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 10,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(17.6, 11.5), dpi=240)
    outer = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.18, 1.0], width_ratios=[1.22, 1.0],
                              hspace=0.38, wspace=0.26, left=0.055, right=0.975, top=0.900, bottom=0.068)

    # ------------------------------------------------------------------
    # PANEL A (Top-Left + Top-Right spanning or Top-Left? Let's put Panel A spanning full top row or Left!)
    # Better layout:
    #   Top-Left (row 0, col 0): Panel A — Cleaned Stage 2 qPCR log2FC Heatmap (THP-1 | THP-1/DR, 15 genes x 14 treated conds)
    #   Top-Right (row 0, col 1): Panel B — Biochemical Validation 2x2 subgrid (Fe2+, MDA, ROS, Cell Survival %)
    #   Bottom-Left (row 1, col 0): Panel C — Clinical N=29 Sensitivity + Single-Gene AUC + External Baseline Survival C-index
    #   Bottom-Right (row 1, col 1): Panel D — Multi-Layer Synthesis: Cell-Line Erastin IC50 vs WP6 Subtype Redox Buffer & Relapse Shift
    # ------------------------------------------------------------------
    # PANEL A: Cleaned Stage 2 qPCR Heatmap
    axA = fig.add_subplot(outer[0, 0])
    gene_order = [
        "CARS", "ATF4", "CHAC1", "HMOX1", "TFRC", "ACSL4", "ABCB1",
        "CBS", "CTH", "MAT2A", "SLC7A11", "GCLC", "GSS", "GPX4", "FTH1"
    ]
    conds_plot = ["CARS", "12h_CARS+E", "12h_E+Z", "12h_E+4PBA", "24h_CARS+E", "24h_E+Z", "24h_E+4PBA"]
    cond_short = ["OE", "12h\nE", "12h\nE+Z", "12h\nE+4P", "24h\nE", "24h\nE+Z", "24h\nE+4P"]

    mat = np.full((len(gene_order), len(conds_plot) * 2), np.nan)
    for gi, g in enumerate(gene_order):
        for ci, tc in enumerate(conds_plot):
            for li, cl in enumerate(["THP-1", "THP-1/DR"]):
                hit = df_q_sum[(df_q_sum["cell_line"] == cl) & (df_q_sum["gene"] == g) & (df_q_sum["time_condition"] == tc)]
                if len(hit) and pd.notna(hit["log2FC_vs_CON"].iloc[0]):
                    mat[gi, li * len(conds_plot) + ci] = float(hit["log2FC_vs_CON"].iloc[0])

    # Clip display range to [-4, +6] with symmetric diverging colormap centered at 0 via TwoSlopeNorm
    from matplotlib.colors import TwoSlopeNorm
    norm = TwoSlopeNorm(vmin=-4.0, vcenter=0.0, vmax=6.5)
    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad(color="#E2E8F0")

    im = axA.imshow(mat, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
    # Annotate cells
    for gi in range(mat.shape[0]):
        for cj in range(mat.shape[1]):
            v = mat[gi, cj]
            if np.isnan(v):
                axA.text(cj, gi, "ND", ha="center", va="center", fontsize=6.5, color="#475569", fontweight="bold")
            else:
                txt_col = "white" if (v > 3.2 or v < -2.1) else "#0F172A"
                axA.text(cj, gi, f"{v:+.1f}", ha="center", va="center", fontsize=6.4, color=txt_col)

    # Dividers: cell line divider (between col 6 and 7) & UP vs DOWN module divider (between row 6 and 7)
    axA.axvline(6.5, color="#0F172A", lw=2.0)
    axA.axhline(6.5, color="#0F172A", lw=1.6, ls="--")

    axA.set_xticks(range(14))
    axA.set_xticklabels(cond_short + cond_short, fontsize=7.0)
    axA.set_yticks(range(len(gene_order)))
    axA.set_yticklabels(gene_order, fontsize=8.0, fontweight="bold")
    axA.text(3.0, -0.92, "THP-1 (Parental, t(9;11)) — Swap Fixed", ha="center", va="bottom",
             fontsize=7.9, fontweight="bold", color="#1E3A8A")
    axA.text(10.0, -0.92, "THP-1/DR — Fake MICE HMOX1 Removed", ha="center", va="bottom",
             fontsize=7.9, fontweight="bold", color="#991B1B")
    axA.text(13.85, 3.0, "ISR / Iron /\nPUFA / Efflux ↑", ha="left", va="center", fontsize=7.4, color="#B91C1C", fontweight="bold")
    axA.text(13.85, 10.8, "Transsulf. /\nGSH-GPX4 ↓", ha="left", va="center", fontsize=7.4, color="#1D4ED8", fontweight="bold")
    axA.set_title("A. Cleaned Stage 2 Wet-Lab qPCR (log2FC vs CON; n=3/group)", loc="left", fontweight="bold", pad=24)

    cbar = fig.colorbar(im, ax=axA, fraction=0.025, pad=0.14, aspect=26)
    cbar.set_label("log2FC vs CON", fontsize=7.8)
    cbar.ax.tick_params(labelsize=7.2)

    # ------------------------------------------------------------------
    # PANEL B: Biochemical Validation 2x2 Subgrid
    # ------------------------------------------------------------------
    subB = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=outer[0, 1], hspace=0.44, wspace=0.30)
    bio_panels = [
        ("Fe2+", "Intracellular Fe²⁺ (μM)", "#2563EB", "#DC2626"),
        ("MDA", "Lipid Perox. MDA (nmol)", "#2563EB", "#DC2626"),
        ("ROS", "DCFH-DA ROS (×10³ RFU)", "#2563EB", "#DC2626"),
        ("Cell_survival_%", "Cell Survival (%)", "#2563EB", "#DC2626"),
    ]
    cond_bio = ["con", "cars", "era", "era+Z", "era+4"]
    cond_bio_lbl = ["CON", "OE", "Era", "E+Z", "E+4P"]
    x = np.arange(len(cond_bio))
    w = 0.36

    for idx, (m, ylabel, c1, c2) in enumerate(bio_panels):
        ax = fig.add_subplot(subB[idx // 2, idx % 2])
        scale = 1e-3 if m == "ROS" else 1.0
        for ci, (cl, col, offset) in enumerate([("THP-1", c1, -w/2), ("THP-1/DR", c2, +w/2)]):
            sub_s = df_bio_sum[(df_bio_sum["cell_line"] == cl) & (df_bio_sum["metric"] == m)].set_index("condition")
            means = [sub_s.loc[c, "mean"] * scale for c in cond_bio]
            sds = [sub_s.loc[c, "sd"] * scale for c in cond_bio]
            ax.bar(x + offset, means, width=w, yerr=sds, capsize=2.2, color=col, alpha=0.80,
                   edgecolor="#1E293B", lw=0.6, label=cl if idx == 0 else None, error_kw={"lw": 0.9})
            # Overlay replicate points
            for xi, c in enumerate(cond_bio):
                pts = df_bio_long[(df_bio_long["cell_line"] == cl) & (df_bio_long["metric"] == m) & (df_bio_long["condition"] == c)]["value"].values * scale
                if len(pts):
                    jitter = np.linspace(-0.07, 0.07, len(pts))
                    ax.scatter(np.full(len(pts), xi + offset) + jitter, pts, s=9, color="#0F172A", zorder=4, alpha=0.75)

        ax.set_xticks(x)
        ax.set_xticklabels(cond_bio_lbl, fontsize=7.5)
        ax.set_ylabel(ylabel, fontsize=7.8)
        ax.grid(axis="y", ls=":", alpha=0.45)
        if idx == 0:
            ax.legend(frameon=False, fontsize=7.5, loc="upper left")
            ax.set_title("B. Biochemical Ferroptosis: OE Primes, Z-VAD Null, 4-PBA Potentiates", loc="left", fontweight="bold", fontsize=9.3, pad=10)
        if m == "Cell_survival_%":
            ax.set_ylim(0, 114)
            ax.annotate("Z-VAD: NS\n4-PBA: P<0.01", xy=(3.5, 48), xytext=(2.15, 76),
                        fontsize=6.8, color="#7F1D1D", fontweight="bold",
                        bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec="#FCA5A5", lw=0.7))
        elif m == "ROS":
            ax.annotate("DR basal 6.3×", xy=(0.18, 10.5), xytext=(0.45, 19.2),
                        fontsize=6.8, color="#991B1B", fontweight="bold",
                        arrowprops=dict(arrowstyle="->", lw=0.8, color="#991B1B"))

    # ------------------------------------------------------------------
    # PANEL C (Bottom-Left): Clinical N=29 Sensitivity & External Baseline Prognostic Reconciliation
    # ------------------------------------------------------------------
    axC = fig.add_subplot(outer[1, 0])
    # Combine Relapse-State Discrimination AUCs (left group) & External Baseline Survival C-indexes (right group)
    bars_C = [
        ("TARGET Relapse\nvs CR (Int. Val)", 0.855, "#0F766E", "State AUC"),
        ("Clin N=29\nAll (Orig)", float(df_sens[(df_sens["scenario_id"]=="A_All_N29_Original")&(df_sens["feature"]=="Ferroptosis_5Gene_Score")]["AUC_raw_higher_is_event"].iloc[0]), "#0284C7", "State AUC"),
        ("Clin N=22\nNon-APL", float(df_sens[(df_sens["scenario_id"]=="B_NonAPL_N22_Original")&(df_sens["feature"]=="Ferroptosis_5Gene_Score")]["AUC_raw_higher_is_event"].iloc[0]), "#0284C7", "State AUC"),
        ("Clin N=21\nExcl Abandon", float(df_sens[(df_sens["scenario_id"]=="C_Excl_PureAbandon_N21")&(df_sens["feature"]=="Ferroptosis_5Gene_Score")]["AUC_raw_higher_is_event"].iloc[0]), "#F59E0B", "State AUC"),
        ("Clin N=15\nNon-APL Bio", float(df_sens[(df_sens["scenario_id"]=="D_NonAPL_CleanBio_N15")&(df_sens["feature"]=="Ferroptosis_5Gene_Score")]["AUC_raw_higher_is_event"].iloc[0]), "#EA580C", "State AUC"),
        ("TARGET Init\nBaseline OS", 0.445, "#64748B", "Baseline C-idx"),
        ("TCGA-LAML\nN=142 OS", 0.440, "#64748B", "Baseline C-idx"),
        ("GSE12417\nGPL96 OS", 0.459, "#64748B", "Baseline C-idx"),
        ("GSE12417\nGPL570 OS", 0.422, "#64748B", "Baseline C-idx"),
    ]
    xc = np.arange(len(bars_C))
    vals_c = [b[1] for b in bars_C]
    cols_c = [b[2] for b in bars_C]
    axC.bar(xc, vals_c, width=0.62, color=cols_c, alpha=0.88, edgecolor="#1E293B", lw=0.7)
    axC.axhline(0.50, color="#DC2626", ls="--", lw=1.2, label="Random Null (0.50)")
    axC.axvline(4.5, color="#334155", ls=":", lw=1.2)
    for xi, (lbl, v, col, grp) in enumerate(bars_C):
        if v < 0.50:
            axC.text(xi, v - 0.025, f"{v:.3f}", ha="center", va="top", fontsize=7.6, fontweight="bold", color="white")
        else:
            axC.text(xi, v + 0.018, f"{v:.3f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#0F172A")

    axC.set_xticks(xc)
    axC.set_xticklabels([b[0] for b in bars_C], fontsize=7.3)
    axC.set_ylim(0.25, 1.03)
    axC.set_ylabel("Discrimination (ROC AUC / Harrell C-index)", fontsize=8.3)
    axC.set_title("C. Reconciling 5-Gene Score: Relapse-State Classifier (Left) vs Baseline Prognosis Null (Right)",
                  loc="left", fontweight="bold", pad=10)
    axC.grid(axis="y", ls=":", alpha=0.45)

    # Group headers & callout box
    axC.text(2.0, 0.96, "Relapse / Adverse-State AUC\n(Real QuantStudio .xls verified maxDiff=0.000)",
             ha="center", va="top", fontsize=7.5, fontweight="bold", color="#0369A1",
             bbox=dict(boxstyle="round,pad=0.25", fc="#F0F9FF", ec="#7DD3FC", lw=0.8))
    axC.text(6.5, 0.96, "Baseline Diagnostic Survival C-Index\n(External Validation: 0.42–0.46, Null)",
             ha="center", va="top", fontsize=7.5, fontweight="bold", color="#334155",
             bbox=dict(boxstyle="round,pad=0.25", fc="#F1F5F9", ec="#94A3B8", lw=0.8))
    axC.text(6.5, 0.72, "Why? WP6 proves 5-gene weights\n(CARS1−, ACSL4+, GCLC+) capture\npost-relapse dynamic remodeling,\nNOT baseline risk!",
             ha="center", va="top", fontsize=7.3, color="#7C2D12",
             bbox=dict(boxstyle="round,pad=0.3", fc="#FFF7ED", ec="#FDBA74", lw=0.8))

    # ------------------------------------------------------------------
    # PANEL D (Bottom-Right): Unified Wet-Lab IC50 + WP6 Subtype & Clinical Single-Gene Bridge
    # ------------------------------------------------------------------
    subD = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 1], width_ratios=[1.05, 1.0], wspace=0.34)

    # D1: Cell-line Erastin IC50 (log scale) linking THP-1 t(9;11) resistance to WP6 triple-buffer
    axD1 = fig.add_subplot(subD[0, 0])
    ic_labels = [
        "THP-1\nt(9;11) Par.",
        "THP-1\nCARS-OE",
        "KASUMI-1\nt(8;21) r2",
        "KASUMI-1\nt(8;21) r1",
        "TF-1\nErythro*",
    ]
    ic_vals = [87.17, 32.79, 4.25, 2.20, 2.00]
    ic_cols = ["#991B1B", "#EA580C", "#2563EB", "#1D4ED8", "#7C3AED"]
    yd = np.arange(len(ic_labels))
    axD1.barh(yd, ic_vals, color=ic_cols, alpha=0.85, edgecolor="#1E293B", lw=0.7, height=0.58)
    axD1.set_xscale("log")
    axD1.set_xlim(0.8, 260)
    axD1.set_yticks(yd)
    axD1.set_yticklabels(ic_labels, fontsize=7.6, fontweight="bold")
    axD1.invert_yaxis()
    axD1.set_xlabel("Erastin IC50 / Lethal Dose (μM, log)", fontsize=7.8)
    axD1.set_title("D1. Wet-Lab Erastin IC50\nvs WP6 t(9;11) Buffer", loc="left", fontweight="bold", fontsize=9.0, pad=8)
    for yi, v in enumerate(ic_vals):
        suf = " μM*" if yi == 4 else " μM"
        axD1.text(v * 1.15, yi, f"{v:.1f}{suf}", va="center", ha="left", fontsize=7.5, fontweight="bold", color="#0F172A")
    axD1.grid(axis="x", ls=":", alpha=0.45)
    axD1.text(11.5, 3.35, "*TF-1: 2 μM 24h\n massive death.\nWP6: t(9;11) has\n peak GPX4+AIFM2\n +PSAT1 (+0.7–1.2 SD)",
              fontsize=6.5, color="#334155", va="center", ha="left",
              bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#CBD5E1", lw=0.7))

    # D2: Clinical N=29 Single-Gene Discrimination (All N=29 vs Cleanest Non-APL Bio N=15)
    axD2 = fig.add_subplot(subD[0, 1])
    genes_5 = ["CARS1_expr (-dCt)", "ACSL4_expr (-dCt)", "GCLC_expr (-dCt)", "GSS_expr (-dCt)", "ABCB1_expr (-dCt)"]
    g_short = ["CARS1\n(LASSO −)", "ACSL4\n(LASSO +)", "GCLC\n(LASSO +)", "GSS\n(LASSO −)", "ABCB1\n(LASSO +)"]
    auc_all = [float(df_sens[(df_sens["scenario_id"]=="A_All_N29_Original")&(df_sens["feature"]==g)]["AUC_in_expected_LASSO_dir"].iloc[0]) for g in genes_5]
    auc_bio = [float(df_sens[(df_sens["scenario_id"]=="D_NonAPL_CleanBio_N15")&(df_sens["feature"]==g)]["AUC_in_expected_LASSO_dir"].iloc[0]) for g in genes_5]
    yg = np.arange(len(g_short))
    bh = 0.34
    axD2.barh(yg - bh/2, auc_all, height=bh, color="#0284C7", alpha=0.86, edgecolor="#1E293B", lw=0.6, label="All N=29")
    axD2.barh(yg + bh/2, auc_bio, height=bh, color="#EA580C", alpha=0.86, edgecolor="#1E293B", lw=0.6, label="Non-APL Bio N=15")
    axD2.axvline(0.50, color="#DC2626", ls="--", lw=1.1)
    axD2.set_xlim(0.25, 1.05)
    axD2.set_yticks(yg)
    axD2.set_yticklabels(g_short, fontsize=7.4, fontweight="bold")
    axD2.invert_yaxis()
    axD2.set_xlabel("AUC in Expected LASSO Direction", fontsize=7.8)
    axD2.set_title("D2. Real Raw .xls N=29:\nPer-Gene Contribution", loc="left", fontweight="bold", fontsize=9.0, pad=18)
    for yi in range(len(g_short)):
        axD2.text(auc_all[yi] + 0.015, yi - bh/2, f"{auc_all[yi]:.2f}", va="center", fontsize=6.9, color="#0369A1", fontweight="bold")
        axD2.text(auc_bio[yi] + 0.015, yi + bh/2, f"{auc_bio[yi]:.2f}", va="center", fontsize=6.9, color="#C2410C", fontweight="bold")
    axD2.legend(frameon=False, fontsize=7.0, loc="lower center", bbox_to_anchor=(0.50, 1.00), ncol=2, handlelength=1.2, columnspacing=0.8)
    axD2.grid(axis="x", ls=":", alpha=0.45)

    fig.suptitle("WP7 Integrated Audit & Reconciliation: Notebook Wet-Lab, Real Clinical qPCR (.xls), and WP0–WP6 KMT2A-r Findings",
                 fontsize=12.6, fontweight="bold", y=0.978, color="#0F172A")

    out_png = FIGURES / "Fig10_WP7_Notebook_WetLab_Bioinfo_Integration.png"
    out_pdf = FIGURES / "Fig10_WP7_Notebook_WetLab_Bioinfo_Integration.pdf"
    fig.savefig(out_png, dpi=240)
    fig.savefig(out_pdf)
    plt.close(fig)
    log_step(f"Saved Fig10 to {out_png} & {out_pdf}.")


def main():
    log_step("Starting WP7 Cleaning, Audit, Integration & Visualization Pipeline...")
    df_q_long, df_q_sum = parse_stage2_qpcr()
    df_bio_long, df_bio_sum = parse_stage2_biochem()
    df_s1 = parse_ic50_and_stage1()
    anon, df_sens = audit_clinical_n29()
    df_issues, df_integ = build_registers_and_integration(df_q_sum, df_bio_sum, df_sens)
    make_fig10(df_q_sum, df_bio_long, df_bio_sum, df_sens)

    # Print key biochemical pairwise comparisons for report precision
    print("\n=== KEY BIOCHEMICAL PAIRWISE COMPARISONS ===")
    cols = ["cell_line", "metric", "condition", "mean", "sd", "fc_vs_con", "p_vs_con", "p_vs_era", "p_DR_vs_parent_same_cond"]
    print(df_bio_sum[cols].to_string(index=False))

    # Print key Stage 2 qPCR 24h comparison (THP-1 vs THP-1/DR, cleaned!)
    print("\n=== KEY STAGE 2 qPCR (CARS-OE & 24h, CLEANED) ===")
    subq = df_q_sum[df_q_sum["time_condition"].isin(["CARS", "24h_CARS+E", "24h_E+Z", "24h_E+4PBA"])]
    piv = subq.pivot(index="gene", columns=["cell_line", "time_condition"], values="mean_2ddCt")
    print(piv.round(2).to_string())

    # Remove temporary scratch files we created earlier if present
    for tmp in [
        OUT_ROOT / "scripts" / "_tmp_audit_xls.py",
        OUT_NB / "_dump_bioinfo_csvs.txt",
        OUT_NB / "_dump_docs_and_slides.txt",
        OUT_NB / "_dump_wetlab_and_clinical.txt",
    ]:
        if tmp.exists():
            tmp.unlink()
            log_step(f"Cleaned temporary scratch file: {tmp.name}")

    log_step("WP7 Pipeline completed cleanly!")


if __name__ == "__main__":
    main()
