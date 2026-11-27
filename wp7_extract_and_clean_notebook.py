"""WP7: Read-only audit, deduplication catalog, and structured data extraction/cleaning
of the newly added folder: G:\\AML-CARS1\\CARS&铁死亡 笔记本电脑
Strictly writes ONLY to G:\\AML-CARS1\\results\\antigravity_analysis\\notebook_integration\\.
Never modifies, deletes, or overwrites anything in the source folder.
"""
import os, sys, zipfile, hashlib, json
from pathlib import Path
import pandas as pd
import numpy as np
import openpyxl
from docx import Document
from pptx import Presentation

sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils_common import set_polite_priority, OUT_ROOT, log_step

NB = Path(r"G:\AML-CARS1\CARS&铁死亡 笔记本电脑")
DEST = OUT_ROOT / "notebook_integration"
DEST.mkdir(parents=True, exist_ok=True)


def classify_file(rel_str, ext, sz):
    rl = rel_str.lower()
    if any(k in rl for k in ["铁死亡综述\\", "acaca\\", "ireb2\\", "pebp1\\", "cs\\", "ferrdb acute myeloid leukemia\\", "identification of key ferroptosis"]):
        return "Literature_Reference"
    if rel_str.endswith(".pdf") and any(k in rl for k in ["inos", "ferrostatin", "dihydrotanshinone", "nonapoptotic", "cytoprotection"]):
        return "Literature_Reference"
    if "审稿补充分析" in rel_str:
        return "Reviewer_Supplement_ExtVal_Mediation"
    if "wb图" in rl or "figures-wb" in rl:
        return "WetLab_WesternBlot"
    if any(k in rl for k in ["qpcr", "ic50", "cck8", "fer-1 rescue", "fe_mda_ros", "lipidros", "thp-1", "thp1", "ersatin", "检测基因及蛋白", "实验方案", "实验计划", "二阶段实验", "第一阶段实验", "第二阶段实验", "项目1.pzfx", "热图"]):
        if "临床样本" in rel_str or "29samples" in rl or "ferroptosis_validation.r" in rl or "生信分析\\qpcr\\" in rl:
            return "Clinical_ExternalCohort_qPCR_N29"
        return "WetLab_InVitro_Experiments"
    if any(k in rl for k in ["临床样本", "29samples", "externalclinicalcohort", "externalcohort_roc", "aml原始数据"]):
        return "Clinical_ExternalCohort_qPCR_N29"
    if any(k in rl for k in ["manuscript", "paper_full", "cover letter", "cover_letter", "competing interests", "key points", "reproducibility_checklist", "supplementary_information", "suppfigure", "submission", "中文版", "论文.docx", "内质网应激与铁死亡", "儿童急性髓系白血病中的表达特征", "主要机制.docx", "修改需求.txt", "graphical_abstract", "机制图", "table_haematologica"]):
        return "Manuscript_and_Slides"
    if rel_str.startswith("CARS\\") or rel_str.startswith("生信分析\\"):
        if any(k in rl for k in ["step1_output", "step2_output", "step3_output", "step4_output", "step5_output", "step6_output", "step7_output", "补充\\", "code.md", "opus", "sonnet"]):
            return "Bioinfo_Pipeline_TARGET_5Gene"
        if "figures\\" in rl or "主图原始文件" in rl:
            return "Bioinfo_Figures"
        return "Bioinfo_Early_TCGA_CARS"
    if "临时文件\\" in rel_str:
        return "Temp_Working_Files"
    return "Other_Assets"


def build_catalog():
    rows = []
    hash_seen = {}
    for dirpath, dirnames, filenames in os.walk(NB):
        dirnames.sort()
        for fn in sorted(filenames):
            fp = Path(dirpath) / fn
            rel = str(fp.relative_to(NB))
            st = fp.stat()
            sz = st.st_size
            ext = fp.suffix.lower()
            cat = classify_file(rel, ext, sz)
            md5 = ""
            dup_of = ""
            if 0 < sz <= 30 * 1024 * 1024:  # hash files <= 30 MB
                h = hashlib.md5()
                with open(fp, "rb") as f:
                    for chunk in iter(lambda: f.read(65536), b""):
                        h.update(chunk)
                md5 = h.hexdigest()
                if md5 in hash_seen:
                    dup_of = hash_seen[md5]
                else:
                    hash_seen[md5] = rel
            rows.append({
                "rel_path": rel,
                "category": cat,
                "ext": ext,
                "size_KB": round(sz / 1024.0, 2),
                "mtime": pd.Timestamp(st.st_mtime, unit="s").strftime("%Y-%m-%d %H:%M"),
                "md5": md5,
                "exact_duplicate_of": dup_of,
            })
    df = pd.DataFrame(rows)
    df.to_csv(DEST / "WP7_notebook_file_catalog_cleaned.tsv", sep="\t", index=False)
    log_step(f"Cataloged {len(df)} files; exact duplicates (<=30MB): {(df['exact_duplicate_of']!='').sum()}")
    return df


def read_docx_text(path, max_paras=120):
    try:
        doc = Document(path)
        parts = []
        for p in doc.paragraphs:
            t = p.text.strip()
            if t:
                parts.append(t)
        tables_txt = []
        for ti, tbl in enumerate(doc.tables[:10]):
            t_rows = []
            for row in tbl.rows[:25]:
                cells = [c.text.strip().replace("\n", " ") for c in row.cells]
                t_rows.append(" | ".join(cells))
            tables_txt.append(f"[Table {ti+1}]\n" + "\n".join(t_rows))
        out = "\n".join(parts[:max_paras])
        if len(parts) > max_paras:
            out += f"\n... ({len(parts) - max_paras} more paragraphs truncated)"
        if tables_txt:
            out += "\n\n" + "\n\n".join(tables_txt)
        return out
    except Exception as e:
        return f"ERROR reading docx: {e}"


def read_pptx_text(path):
    try:
        prs = Presentation(path)
        slides_out = []
        for si, slide in enumerate(prs.slides, 1):
            items = []
            for shape in slide.shapes:
                if shape.has_text_frame:
                    t = shape.text_frame.text.strip()
                    if t:
                        items.append(t)
                if shape.has_table:
                    for row in shape.table.rows:
                        items.append(" | ".join(c.text.strip().replace("\n", " ") for c in row.cells))
            if items:
                slides_out.append(f"[Slide {si}] " + " // ".join(items))
        return "\n".join(slides_out)
    except Exception as e:
        return f"ERROR reading pptx: {e}"


def read_excel_summary(path, max_rows=35):
    try:
        xl = pd.ExcelFile(path, engine="openpyxl")
        out = [f"Sheets ({len(xl.sheet_names)}): {xl.sheet_names}"]
        for sh in xl.sheet_names[:8]:
            df = xl.parse(sh)
            df = df.dropna(how="all").dropna(axis=1, how="all")
            out.append(f"  -- Sheet '{sh}' shape={df.shape} --")
            if len(df) > 0:
                out.append(df.head(max_rows).to_string(index=False))
        return "\n".join(out)
    except Exception as e:
        return f"ERROR reading xlsx: {e}"


def extract_wetlab_and_clinical():
    lines = []
    # 1. ZIP package THP1_THP1dr_full_analysis_package.zip
    zp = NB / "THP1_THP1dr_full_analysis_package.zip"
    if zp.exists():
        lines.append("================ THP1_THP1dr_full_analysis_package.zip ================")
        with zipfile.ZipFile(zp) as zf:
            for fn in ["data_inventory.csv", "main_contrast_deg.csv", "main_contrast_dam.csv",
                       "deg_table.csv", "dam_table.csv", "gene_pathway_enrichment.csv",
                       "HMOX1_imputation_results.csv"]:
                if fn in zf.namelist():
                    with zf.open(fn) as f:
                        df = pd.read_csv(f)
                        lines.append(f"\n--- ZIP:{fn} shape={df.shape} ---")
                        lines.append(df.head(50).to_string(index=False))
            if "THP1_vs_THP1dr_integrated_report_CN.docx" in zf.namelist():
                tmp_docx = DEST / "_tmp_thp1dr_report.docx"
                with zf.open("THP1_vs_THP1dr_integrated_report_CN.docx") as src, open(tmp_docx, "wb") as dst:
                    dst.write(src.read())
                lines.append("\n--- ZIP:THP1_vs_THP1dr_integrated_report_CN.docx ---")
                lines.append(read_docx_text(tmp_docx, max_paras=150))
                tmp_docx.unlink(missing_ok=True)

    # 2. Wet-lab Excel & CSV files
    wet_files = [
        r"IC50分析结果\THP-1 KASUMI-1 Erastin IC50结果分析-20240618.xlsx",
        r"IC50分析结果\KASUMI-1 Erastin IC50（重复）结果分析-20240628.xlsx",
        r"Ersatin刺激THP-1和TF-1细胞对CHCA1和HMOX1基因影响qPCR检测-20241025.xlsx",
        r"THP1_Erastin_Fer1_CCK8_0-48h_q2h.xlsx",
        r"生信分析\fer-1 rescue\数据-1.xlsx",
        r"二阶段qPCR结果\CARS-OE-IC50.xlsx",
        r"二阶段qPCR结果\检测基因及蛋白.xlsx",
        r"二阶段qPCR结果\THP-1.xlsx",
        r"二阶段qPCR结果\THP-1 dr.xlsx",
        r"二阶段qPCR结果\THP-1DR Figures.xlsx",
        r"二阶段qPCR结果\Figures1128.xlsx",
        r"二阶段qPCR结果\THP1DR_log2FC_vs_CON.csv",
        r"临时文件\Fe_MDA_ROS_processed_summary.xlsx",
        r"临时文件\LipidROS_Fe_MDA_ROS_processed_summary.xlsx",
        r"实验计划分组.xlsx",
        r"二阶段实验试剂.xlsx",
    ]
    lines.append("\n================ WET-LAB EXCEL & CSV TABLES ================")
    for rel in wet_files:
        p = NB / rel
        if not p.exists():
            continue
        lines.append(f"\n##### {rel} #####")
        if p.suffix.lower() == ".csv":
            df = pd.read_csv(p)
            lines.append(f"shape={df.shape}\n" + df.to_string(index=False))
        else:
            lines.append(read_excel_summary(p, max_rows=45))

    # 3. Clinical N=29 external qPCR validation
    clin_files = [
        r"生信分析\QPCR\临床样本结果.xlsx",
        r"生信分析\QPCR\Tables.xlsx",
        r"生信分析\QPCR\临床样本结果_external_validation_processed.csv",
        r"临时文件\CT_values_29samples_5genes_GAPDH.xlsx",
        r"临时文件\Tables_Haematologica_ExternalClinicalCohort.xlsx",
    ]
    lines.append("\n================ CLINICAL N=29 EXTERNAL VALIDATION ================")
    for rel in clin_files:
        p = NB / rel
        if not p.exists():
            continue
        lines.append(f"\n##### {rel} #####")
        if p.suffix.lower() == ".csv":
            df = pd.read_csv(p)
            lines.append(f"shape={df.shape}\n" + df.to_string(index=False))
        else:
            lines.append(read_excel_summary(p, max_rows=45))

    (DEST / "_dump_wetlab_and_clinical.txt").write_text("\n".join(lines), encoding="utf-8")
    log_step("Saved _dump_wetlab_and_clinical.txt")


def extract_docs_and_slides():
    lines = []
    docs = [
        r"实验方案_v3(1).docx",
        r"二阶段qPCR结果\主要机制.docx",
        r"临时文件\Fe_MDA_ROS_Addendum.docx",
        r"临时文件\LipidROS_Fe_MDA_ROS_CCK8_Integrated_Pack.docx",
        r"临时文件\Tables_Haematologica_ExternalClinicalCohort.docx",
        r"Cancer Letters投稿\Key Points.docx",
        r"临时文件\TOP_TIER_Cell_Death_and_Disease_Submission_CARS1_Ferroptosis_Pediatric_AML.docx",
        r"A CARS1-Related Ferroptosis Gene Signature Refines Relapse Risk Stratification in Pediatric Acute Myeloid Leukemia.docx",
        r"临时文件\CARS1投稿中文版.docx",
    ]
    for rel in docs:
        p = NB / rel
        if not p.exists():
            continue
        lines.append(f"\n================ DOCX: {rel} ================")
        lines.append(read_docx_text(p, max_paras=90))

    ppts = [
        r"第一阶段实验结果汇报.pptx",
        r"第二阶段实验计划.pptx",
        r"二阶段qPCR结果\二阶段实验数据11.28.pptx",
        r"二阶段qPCR结果\THP-1DR Figures.pptx",
    ]
    for rel in ppts:
        p = NB / rel
        if not p.exists():
            continue
        lines.append(f"\n================ PPTX: {rel} ================")
        lines.append(read_pptx_text(p))

    # Also early TCGA CARS1 105 ferroptosis markers top hits
    tcga_f = NB / r"CARS\CARS\铁死亡相关性\105个铁死亡Marker与CARS的Spearman相关性系数所有结果.xlsx"
    if tcga_f.exists():
        lines.append(f"\n================ EARLY TCGA 105 FERROPTOSIS MARKERS ================")
        lines.append(read_excel_summary(tcga_f, max_rows=35))

    (DEST / "_dump_docs_and_slides.txt").write_text("\n".join(lines), encoding="utf-8")
    log_step("Saved _dump_docs_and_slides.txt")


def main():
    set_polite_priority()
    log_step("=== WP7 Notebook Audit & Extraction started ===")
    cat = build_catalog()
    print("\n=== CATEGORY SUMMARY ===")
    summary = cat.groupby("category").agg(
        n_files=("rel_path", "count"),
        n_exact_dups=("exact_duplicate_of", lambda s: (s != "").sum()),
        total_MB=("size_KB", lambda s: round(s.sum() / 1024.0, 2)),
    ).sort_values("total_MB", ascending=False)
    print(summary.to_string())
    extract_wetlab_and_clinical()
    extract_docs_and_slides()
    log_step("=== WP7 Notebook Audit & Extraction completed ===")


if __name__ == "__main__":
    main()
