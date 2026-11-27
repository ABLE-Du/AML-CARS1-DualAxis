r"""Build complete BMC / Springer Nature submission package in G:\AML-CARS1\Manuscript new\.

Generates:
  1. 01_Manuscript\Manuscript_Original_Research_BMC.docx (publication-formatted Word with line numbers, page numbers, highlighted [AUTHOR TO FILL] tags)
  2. 01_Manuscript\Cover_Letter_BMC.docx (editable Cover Letter for Journal of Translational Medicine / Biomarker Research)
  3. 01_Manuscript\Table_1_MultiCohort_Architecture.docx & .xlsx
  4. 02_Main_Figures\Figure_1..6.{tif,pdf,png} (300 DPI LZW RGB TIFF + vector PDF + PNG preview)
  5. 03_Supplementary_Files\Additional_File_1_Supplementary_Figures_S1_to_S6.pdf
  6. 03_Supplementary_Files\Additional_File_2_Uncropped_Original_Western_Blots.pdf (+ scratch preview PNGs for visual inspection)
  7. 03_Supplementary_Files\Additional_File_3_Supplementary_Tables_S1_to_S8.xlsx (100% pure English, zero PII)
  8. Full automated verification suite (Word/Excel/PDF/TIFF integrity, Abstract <=350w, 26/26 refs monotonic, Zero-PII & Zero-Quarantine audit)

STRICT READ-ONLY on upstream source folders. Polite single-threaded BELOW_NORMAL execution.
"""
import os
import sys
import io
import re
import shutil
import textwrap
import warnings
warnings.filterwarnings("ignore")

sys.path.insert(0, r"G:\AML-CARS1\results\antigravity_analysis\scripts")
from utils_common import set_polite_priority, log_step, ROOT, OUT_ROOT, TABLES, FIGURES
set_polite_priority()

from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader
from scipy.optimize import linear_sum_assignment
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.backends.backend_pdf import PdfPages

import docx
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_COLOR_INDEX
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import qn, nsdecls

import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

# Paths
SUB_ROOT = ROOT / "Manuscript new"
DIR_MS = SUB_ROOT / "01_Manuscript"
DIR_FIGS = SUB_ROOT / "02_Main_Figures"
DIR_SUPP = SUB_ROOT / "03_Supplementary_Files"
DIR_CN = SUB_ROOT / "04_Editorial_Support_CN"
SCRATCH_DIR = OUT_ROOT / "scratch"
for d in [DIR_MS, DIR_FIGS, DIR_SUPP, DIR_CN, SCRATCH_DIR]:
    d.mkdir(parents=True, exist_ok=True)

NB_DIR = ROOT / "CARS&铁死亡 笔记本电脑"
WB_ROOT = NB_DIR / "二阶段qPCR结果" / "WB图" / "WB图"
NB_OUT = OUT_ROOT / "notebook_integration"
MS_SRC_DIR = OUT_ROOT / "manuscript"


# ============================================================================
# DOCX HELPER UTILITIES
# ============================================================================
NAVY = RGBColor(0x1B, 0x36, 0x5D)
DARK_SLATE = RGBColor(0x1E, 0x29, 0x3B)
MUTED_GRAY = RGBColor(0x47, 0x55, 0x69)


def set_cell_shading(cell, fill_hex):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    tcPr.append(shd)


def set_cell_margins(cell, top=60, bottom=60, left=90, right=90):
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for m, val in [("top", top), ("bottom", bottom), ("left", left), ("right", right)]:
        node = OxmlElement(f"w:{m}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcPr.append(tcMar)


def set_table_three_line_borders(table, header_rows=1):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        f'  <w:top w:val="single" w:sz="12" w:space="0" w:color="1B365D"/>'
        f'  <w:bottom w:val="single" w:sz="12" w:space="0" w:color="1B365D"/>'
        f'  <w:insideH w:val="single" w:sz="4" w:space="0" w:color="CBD5E1"/>'
        f'  <w:left w:val="none"/>'
        f'  <w:right w:val="none"/>'
        f'  <w:insideV w:val="none"/>'
        f'</w:tblBorders>'
    )
    tblPr.append(borders)
    for idx in range(header_rows):
        for cell in table.rows[idx].cells:
            tcPr = cell._tc.get_or_add_tcPr()
            b = parse_xml(
                f'<w:tcBorders {nsdecls("w")}>'
                f'  <w:bottom w:val="single" w:sz="8" w:space="0" w:color="1B365D"/>'
                f'</w:tcBorders>'
            )
            tcPr.append(b)


def add_page_number_footer(section, font_name="Times New Roman", font_size=9.5):
    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r1 = p.add_run("Page ")
    r1.font.name = font_name
    r1.font.size = Pt(font_size)
    r1.font.color.rgb = MUTED_GRAY

    for field_name, sep in [("PAGE", " of "), ("NUMPAGES", "")]:
        fld = OxmlElement("w:fldSimple")
        fld.set(qn("w:instr"), field_name)
        r = OxmlElement("w:r")
        rPr = OxmlElement("w:rPr")
        rFonts = OxmlElement("w:rFonts")
        rFonts.set(qn("w:ascii"), font_name)
        rFonts.set(qn("w:hAnsi"), font_name)
        sz = OxmlElement("w:sz")
        sz.set(qn("w:val"), str(int(font_size * 2)))
        col = OxmlElement("w:color")
        col.set(qn("w:val"), "475569")
        rPr.append(rFonts)
        rPr.append(sz)
        rPr.append(col)
        r.append(rPr)
        fld.append(r)
        p._p.append(fld)
        if sep:
            rs = p.add_run(sep)
            rs.font.name = font_name
            rs.font.size = Pt(font_size)
            rs.font.color.rgb = MUTED_GRAY


def enable_continuous_line_numbers(section):
    sectPr = section._sectPr
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    sectPr.append(ln)


def add_formatted_runs(p, text, base_size=11, base_color=DARK_SLATE, font_name="Times New Roman", base_bold=False):
    """Parse markdown **bold**, *italic*, `inline`, [AUTHOR TO FILL...], and ^superscript into clean Word runs."""
    # Strip backticks cleanly (scientific manuscripts use regular Times New Roman, not monospace Courier)
    text = text.replace("`", "")
    # Split first by [AUTHOR TO FILL...] blocks so they get yellow highlight
    parts = re.split(r"(\[AUTHOR TO FILL[^\]]*\])", text)
    for part in parts:
        if not part:
            continue
        if part.startswith("[AUTHOR TO FILL"):
            run = p.add_run(part)
            run.font.name = font_name
            run.font.size = Pt(base_size)
            run.bold = True
            run.font.color.rgb = RGBColor(0x99, 0x1B, 0x1B)
            run.font.highlight_color = WD_COLOR_INDEX.YELLOW
            continue

        # Tokenize **bold** and *italic* (handling nested *italic* inside **bold** cleanly)
        token_pattern = re.compile(r"(\*\*.*?\*\*|\*[^\*]+\*|\^(?:Cys|-ΔΔCt))")
        pos = 0
        for m in token_pattern.finditer(part):
            if m.start() > pos:
                r = p.add_run(part[pos : m.start()])
                r.font.name = font_name
                r.font.size = Pt(base_size)
                r.bold = base_bold
                r.font.color.rgb = base_color
            tok = m.group(0)
            if tok.startswith("**") and tok.endswith("**"):
                inner = tok[2:-2]
                # Check for *italic* inside bold
                sub_parts = re.split(r"(\*[^\*]+\*)", inner)
                for sp in sub_parts:
                    if not sp:
                        continue
                    if sp.startswith("*") and sp.endswith("*"):
                        r = p.add_run(sp[1:-1])
                        r.bold = True
                        r.italic = True
                    else:
                        r = p.add_run(sp)
                        r.bold = True
                    r.font.name = font_name
                    r.font.size = Pt(base_size)
                    r.font.color.rgb = base_color
            elif tok.startswith("*") and tok.endswith("*"):
                r = p.add_run(tok[1:-1])
                r.font.name = font_name
                r.font.size = Pt(base_size)
                r.bold = base_bold
                r.italic = True
                r.font.color.rgb = base_color
            elif tok.startswith("^"):
                r = p.add_run(tok[1:])
                r.font.name = font_name
                r.font.size = Pt(base_size)
                r.bold = base_bold
                r.font.superscript = True
                r.font.color.rgb = base_color
            pos = m.end()
        if pos < len(part):
            r = p.add_run(part[pos:])
            r.font.name = font_name
            r.font.size = Pt(base_size)
            r.bold = base_bold
            r.font.color.rgb = base_color


# ============================================================================
# 1. BUILD PUBLICATION-FORMATTED MANUSCRIPT DOCX
# ============================================================================
def build_manuscript_docx():
    log_step("1. Building publication-formatted Manuscript_Original_Research_BMC.docx...")
    md_path = DIR_MS / "Manuscript_Original_Research_BMC.md"
    lines = md_path.read_text(encoding="utf-8").splitlines()

    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Inches(8.5)
    sec.page_height = Inches(11.0)
    sec.top_margin = Inches(1.0)
    sec.bottom_margin = Inches(1.0)
    sec.left_margin = Inches(1.0)
    sec.right_margin = Inches(1.0)
    enable_continuous_line_numbers(sec)

    # Header (running title)
    hdr = sec.header.paragraphs[0]
    hdr.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    add_formatted_runs(
        hdr,
        "*CARS1* Dual-Axis Drug Stratification in *KMT2A*-r AML",
        base_size=9.5,
        base_color=MUTED_GRAY,
    )
    add_page_number_footer(sec)

    # Default Normal style
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal.font.color.rgb = DARK_SLATE

    # Sections that trigger a clean page break per BMC submission guidelines
    page_break_h2 = {"Abstract", "Background", "References", "Figure Legends", "Additional Files"}

    in_references = False
    for raw_line in lines:
        line = raw_line.strip()
        if not line or line == "---":
            continue

        if line.startswith("# "):
            # Main Article Title
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(10)
            p.paragraph_format.line_spacing = 1.2
            add_formatted_runs(p, line[2:].strip(), base_size=15, base_color=NAVY, base_bold=True)
            continue

        if line.startswith("## "):
            h2_title = line[3:].strip()
            in_references = (h2_title == "References")
            if h2_title in page_break_h2:
                doc.add_page_break()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(14)
            p.paragraph_format.space_after = Pt(6)
            p.paragraph_format.keep_with_next = True
            # Bottom subtle border under H2
            pPr = p._p.get_or_add_pPr()
            pBdr = parse_xml(
                f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="6" w:space="3" w:color="CBD5E1"/></w:pBdr>'
            )
            pPr.append(pBdr)
            add_formatted_runs(p, h2_title, base_size=13, base_color=NAVY, base_bold=True)
            continue

        if line.startswith("### "):
            h3_title = line[4:].strip()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(10)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, h3_title, base_size=11.5, base_color=NAVY, base_bold=True)
            continue

        if line.startswith("- "):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.28)
            p.paragraph_format.first_line_indent = Inches(-0.14)
            p.paragraph_format.line_spacing = 1.4
            p.paragraph_format.space_after = Pt(4)
            add_formatted_runs(p, "• " + line[2:].strip(), base_size=10.5)
            continue

        if in_references and re.match(r"^\d+\.\s+", line):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.32)
            p.paragraph_format.first_line_indent = Inches(-0.32)
            p.paragraph_format.line_spacing = 1.25
            p.paragraph_format.space_after = Pt(3)
            add_formatted_runs(p, line, base_size=10)
            continue

        if re.match(r"^\d+\.\s+\*\*", line):
            # Numbered cohort list in Methods
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.28)
            p.paragraph_format.first_line_indent = Inches(-0.22)
            p.paragraph_format.line_spacing = 1.45
            p.paragraph_format.space_after = Pt(4)
            add_formatted_runs(p, line, base_size=10.8)
            continue

        # Standard paragraph
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.5
        p.paragraph_format.space_after = Pt(6)
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT
        add_formatted_runs(p, line, base_size=11)

    out_docx = DIR_MS / "Manuscript_Original_Research_BMC.docx"
    doc.save(str(out_docx))
    log_step(f"  Saved {out_docx.name} ({out_docx.stat().st_size / 1024:.1f} KB)")
    return out_docx


# ============================================================================
# 2. BUILD EDITABLE BMC COVER LETTER DOCX
# ============================================================================
def build_cover_letter_docx():
    log_step("2. Building editable Cover_Letter_BMC.docx...")
    doc = Document()
    sec = doc.sections[0]
    sec.top_margin = Inches(0.9)
    sec.bottom_margin = Inches(0.9)
    sec.left_margin = Inches(1.0)
    sec.right_margin = Inches(1.0)

    def add_p(txt, size=10.8, bold=False, space_after=6, line_spacing=1.35, color=DARK_SLATE):
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(space_after)
        p.paragraph_format.line_spacing = line_spacing
        add_formatted_runs(p, txt, base_size=size, base_color=color, base_bold=bold)
        return p

    add_p("November 27, 2026", size=10.5, space_after=8)
    add_p(
        "To the Editor-in-Chief,\n"
        "*Journal of Translational Medicine*\n"
        "BMC / Springer Nature",
        size=10.8,
        bold=False,
        space_after=10,
    )
    add_p(
        "**Re: Original Research Submission —** *A CARS1-Anchored Ferroptosis-Defense and Serine-Apoptosis Dual-Axis "
        "Stratifies Venetoclax Resistance, Collateral HDAC/mTOR Vulnerability, and Menin-Inhibitor Escape in KMT2A-Rearranged Acute Myeloid Leukemia*",
        size=11,
        space_after=10,
        color=NAVY,
    )
    add_p("Dear Editor-in-Chief,", size=10.8, space_after=8)
    add_p(
        "We are pleased to submit our Original Research manuscript for consideration in *Journal of Translational Medicine* "
        "(Bioinformatics / Translational Oncology section). *KMT2A*-rearranged (*KMT2A*-r) acute myeloid leukemia (AML) carries a "
        "dismal relapse rate and is increasingly limited by primary monocytic resistance to Venetoclax and acquired genetic (*MEN1*-mutant) "
        "or non-genetic resistance to Menin inhibitors such as Revumenib. Although cysteinyl-tRNA synthetase 1 (*CARS1*) has attracted growing "
        "interest at the interface of cysteine metabolism and ferroptosis, prior transcriptomic studies have been heavily confounded by myeloid "
        "differentiation hierarchy (Simpson's paradox) and relapse-sample leakage, leaving unresolved whether *CARS1* is a viable direct drug target "
        "or a cell-intrinsic companion biomarker.",
        space_after=7,
    )
    add_p(
        "Integrating **five strictly initial-diagnosis bulk AML cohorts (*N* = 2,327)**, **paired malignant–normal single-cell RNA-seq (*N* = 25)**, "
        "**CCLE RNA-seq and TMT mass-spectrometry proteomics (*N* = 40/16)**, **Sanger v2 + Broad 21Q2 CRISPR screens (*N* = 20)**, "
        "**measured GDSC1/GDSC2 dose-response screens**, **six public GEO perturbation and Menin-inhibitor resistance cohorts**, "
        "**in vitro functional perturbation with raw 8-bit linear Western blot densitometry in *t*(9;11) THP-1 and daunorubicin-resistant THP-1/DR cells**, "
        "and a **strictly de-identified single-center pediatric AML RT-qPCR cohort (*N* = 29 within an *N* = 125 institutional registry)**, "
        "our study delivers three translational advances directly aligned with the journal's scope:",
        space_after=6,
    )
    for bullet in [
        "**1. Rigorous target de-risking (Role A = NO-GO):** Paired single-cell auditing (*CARS1* Δ = −0.335 log2CPM in malignant vs. normal cells, *q* = 0.00015) and 100% CRISPR pan-essentiality (18/18 core AML lines; median scaled Bayes Factor +12.91) definitively preclude direct systemic *CARS1* inhibition while exposing strong *CARS1* TMT protein conservation (ρ = +0.750, *q* = 0.027) and lineage-independent *CARS1/POR/PSAT1* co-enrichment uniquely in *KMT2A*-r AML (*q* < 0.02).",
        "**2. Zero-fitting leak-free drug stratification (Role B = GO):** A pre-specified 8-gene Ferroptosis Defense Switch (FDS) and Serine-Apoptosis Resistance (SAR) Dual-Axis accurately predicts primary Venetoclax resistance in initial-diagnosis BEAT AML (*N* = 164; SAR *r* = +0.618, 5-fold OOF AUC = 0.785; *KMT2A*-r *r* = +0.807, *P* = 0.00084) and replicates zero-shot in GDSC2 (Navitoclax *r* = +0.655; Venetoclax *r* = +0.550), while identifying collateral sensitivity to Panobinostat (AUC = 0.754), AT7519 (6-lineage-independent *P* = 0.0063), and Dactolisib (*r* = −0.502), supported by *HDAC3/MTOR/DOT1L* CRISPR dependencies (*r* = +0.734 to +0.834).",
        "**3. Functional GPX4 depletion and dual-track Menin-inhibitor escape:** In *t*(9;11) THP-1 and THP-1/DR models, acute *CARS1* overexpression lowered Erastin IC50 2.66-fold, and 4-phenylbutyrate selectively depleted GPX4 protein (0.24–0.38× on raw linear membranes) to abolish drug-resistant tolerance (survival 45.8% to 22.9%, *P* = 0.0135). Cross-perturbation mapping further demonstrates that *MEN1*-mutant Revumenib resistance rebounds *CARS1/PSAT1/BCL2*, whereas non-genetic resistance massively induces *AIFM2* (FSP1, +3.46 to +9.11 log2FC) and *BCL2A1* (+0.91 to +4.84).",
    ]:
        p = doc.add_paragraph()
        p.paragraph_format.left_indent = Inches(0.25)
        p.paragraph_format.space_after = Pt(5)
        p.paragraph_format.line_spacing = 1.3
        add_formatted_runs(p, bullet, base_size=10.3)

    add_p(
        "In strict compliance with BMC and Springer Nature editorial transparency standards, all 15 uncropped original chemiluminescence Western blot "
        "membranes paired with brightfield molecular-weight markers are supplied in **Additional file 2**, all de-identified statistical tables and "
        "clinical sensitivity audits are provided in **Additional file 3**, and the complete reproducible Python analysis code and de-identified source data "
        "have been deposited in GitHub (https://github.com/ABLE-Du/AML-CARS1-DualAxis) and Zenodo (https://doi.org/10.5281/zenodo.24581424). "
        "The institutional pediatric AML validation cohort was conducted with approval from the Ethics Committee of Shanghai Children's Hospital, "
        "Affiliated to Shanghai Jiao Tong University School of Medicine (approval no. 2022R013-E02), with written informed consent obtained from patients "
        "or their legal guardians. We confirm that this manuscript is original, has not been published previously, is not under consideration elsewhere, "
        "has been approved by all authors, and has no competing financial or non-financial interests.",
        space_after=8,
    )
    add_p("Thank you very much for your time and editorial consideration. We look forward to your favorable response.", space_after=10)
    add_p(
        "Sincerely,\n\n"
        "**WenHao Weng, PhD**\n"
        "Department of Laboratory Medicine\n"
        "Shanghai Children's Hospital, Affiliated to Shanghai Jiao Tong University School of Medicine\n"
        "Shanghai, China\n"
        "Email: wengwenhao2010@163.com",
        space_after=4,
    )

    out_cl = DIR_MS / "Cover_Letter_BMC.docx"
    doc.save(str(out_cl))
    log_step(f"  Saved {out_cl.name} ({out_cl.stat().st_size / 1024:.1f} KB)")
    return out_cl


# ============================================================================
# 3. BUILD TABLE 1 DOCX & XLSX
# ============================================================================
def build_table1():
    log_step("3. Building Table_1_MultiCohort_Architecture.docx & .xlsx...")
    df = pd.read_csv(MS_SRC_DIR / "Table1_MultiCohort_and_Experimental_Architecture.tsv", sep="\t")
    df_disp = df.copy()
    df_disp["Dataset_Layer"] = df_disp["Dataset_Layer"].str.replace("_", " ", regex=False)
    df_disp.columns = [
        "Layer",
        "Cohort / Resource",
        "Age / Model",
        "Sample Size (N)",
        "KMT2A-r (n)",
        "Data Modality",
        "Leak-Free / QC Filter",
        "Primary Role in Study",
    ]

    # --- Word Landscape Table ---
    doc = Document()
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width = Inches(11.0)
    sec.page_height = Inches(8.5)
    sec.top_margin = Inches(0.65)
    sec.bottom_margin = Inches(0.65)
    sec.left_margin = Inches(0.6)
    sec.right_margin = Inches(0.6)

    p_title = doc.add_paragraph()
    p_title.paragraph_format.space_after = Pt(6)
    add_formatted_runs(
        p_title,
        "**Table 1.** Multi-cohort discovery, external pharmacogenomic, perturbation, functional in vitro, and clinical validation architecture.",
        base_size=11,
        base_color=NAVY,
    )

    tbl = doc.add_table(rows=len(df_disp) + 1, cols=len(df_disp.columns))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    col_widths = [Inches(0.95), Inches(1.25), Inches(0.95), Inches(1.15), Inches(0.75), Inches(1.45), Inches(1.45), Inches(1.85)]

    # Header
    hdr_row = tbl.rows[0]
    trPr = hdr_row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))
    for j, col_name in enumerate(df_disp.columns):
        cell = hdr_row.cells[j]
        cell.width = col_widths[j]
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        set_cell_shading(cell, "1B365D")
        set_cell_margins(cell, top=70, bottom=70, left=70, right=70)
        p = cell.paragraphs[0]
        p.paragraph_format.space_after = Pt(0)
        r = p.add_run(col_name)
        r.font.name = "Times New Roman"
        r.font.size = Pt(8.8)
        r.bold = True
        r.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)

    # Data rows
    for i, (_, row) in enumerate(df_disp.iterrows()):
        wrow = tbl.rows[i + 1]
        bg = "F8FAFC" if i % 2 == 1 else "FFFFFF"
        for j, val in enumerate(row.values):
            cell = wrow.cells[j]
            cell.width = col_widths[j]
            cell.vertical_alignment = WD_ALIGN_VERTICAL.TOP
            set_cell_shading(cell, bg)
            set_cell_margins(cell, top=50, bottom=50, left=65, right=65)
            p = cell.paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.15
            r = p.add_run(str(val))
            r.font.name = "Times New Roman"
            r.font.size = Pt(8.2)
            if j == 0:
                r.bold = True
                r.font.color.rgb = NAVY
            else:
                r.font.color.rgb = DARK_SLATE

    set_table_three_line_borders(tbl, header_rows=1)

    p_fn = doc.add_paragraph()
    p_fn.paragraph_format.space_before = Pt(6)
    add_formatted_runs(
        p_fn,
        "*Abbreviations:* AML, acute myeloid leukemia; APL, acute promyelocytic leukemia; AUC, area under the curve; "
        "CCLE, Cancer Cell Line Encyclopedia; EFS, event-free survival; GDSC, Genomics of Drug Sensitivity in Cancer; "
        "OOF CV, out-of-fold cross-validation; OS, overall survival; PDX, patient-derived xenograft; TMT, tandem mass tag; WB, Western blot. "
        "All five bulk discovery/validation cohorts (*N* = 2,327 combined) were restricted strictly to initial-diagnosis baseline specimens; "
        "paired TARGET relapse samples (348 pairs) were analyzed separately for longitudinal remodeling.",
        base_size=8.5,
        base_color=MUTED_GRAY,
    )

    out_docx = DIR_MS / "Table_1_MultiCohort_Architecture.docx"
    doc.save(str(out_docx))

    # --- Styled Excel Table 1 ---
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table_1_Architecture"
    write_styled_df_to_sheet(ws, df_disp, title_banner="Table 1. Multi-Cohort Discovery, Pharmacogenomic, Perturbation, Functional In Vitro, and Clinical Validation Architecture")
    out_xlsx = DIR_MS / "Table_1_MultiCohort_Architecture.xlsx"
    wb.save(str(out_xlsx))
    log_step(f"  Saved {out_docx.name} & {out_xlsx.name}")
    return out_docx, out_xlsx


# ============================================================================
# 4. COPY & CONVERT MAIN FIGURES 1-6 TO 300-DPI LZW RGB TIFF + PDF + PNG
# ============================================================================
def build_main_figures():
    log_step("4. Building Main Figures 1-6 (300-DPI LZW RGB .tif + vector .pdf + .png)...")
    fig_map = [
        (1, "Main_Fig1_Intrinsic_CARS1_Wiring_and_KMT2A_Enrichment"),
        (2, "Main_Fig2_LeakFree_DualAxis_Drug_Stratification"),
        (3, "Main_Fig3_MultiKMT2A_CCLE_Proteomics_CRISPR_GDSC"),
        (4, "Main_Fig4_THP1_THP1DR_Functional_Ferroptosis_and_WB"),
        (5, "Main_Fig5_Perturbation_4PBA_HDACi_and_Menin_Resistance"),
        (6, "Main_Fig6_Clinical_N29_Validation_and_Unified_Model"),
    ]
    src_dir = MS_SRC_DIR / "figures"
    for num, stem in fig_map:
        src_png = src_dir / f"{stem}.png"
        src_pdf = src_dir / f"{stem}.pdf"
        dst_tif = DIR_FIGS / f"Figure_{num}.tif"
        dst_pdf = DIR_FIGS / f"Figure_{num}.pdf"
        dst_png = DIR_FIGS / f"Figure_{num}.png"

        im = Image.open(src_png).convert("RGB")
        im.save(dst_tif, format="TIFF", compression="tiff_lzw", dpi=(300, 300))
        shutil.copy2(src_pdf, dst_pdf)
        shutil.copy2(src_png, dst_png)
        log_step(f"  Figure_{num}: {im.size[0]}x{im.size[1]} RGB 300-DPI LZW TIFF ({dst_tif.stat().st_size / 1e6:.2f} MB) + PDF + PNG")


# ============================================================================
# 5. BUILD ADDITIONAL FILE 1: SUPPLEMENTARY FIGURES S1-S6 PDF
# ============================================================================
def build_additional_file_1_supp_figs():
    log_step("5. Building Additional_File_1_Supplementary_Figures_S1_to_S6.pdf (clean WP-free figures + full cover & legends)...")
    supp_dir = MS_SRC_DIR / "supp_figures"
    supp_specs = [
        (
            "Supplementary Figure S1",
            "Hierarchical lineage deconvolution resolves Simpson's paradox in bulk CARS1 associations",
            supp_dir / "Supp_Fig_S1.png",
            "(A) Spearman correlations between CARS1 and six van Galen hematopoietic lineage signatures plus ribosomal (6-gene) and proliferation (9-gene) "
            "modules across TARGET (N = 1,116; primary BM overlap N = 117), BEAT AML (N = 279), and GSE17855 (N = 218; *q < 0.05, **q < 0.01, ***q < 0.001). "
            "(B) Standardized regression coefficient shifts (β) from unadjusted (L0, open circles) to 6-lineage-adjusted (L1, solid circles) models in TARGET "
            "and BEAT AML, separating retained cell-intrinsic partners (TRIB3, MTHFD2, PSAT1, PHGDH, POR, SHMT2, GOT1, AIFM2, SLC7A11) from lineage-confounded "
            "passengers (GPX4, PSPH, RPL7, RPS6, RPS3, RPLP0). (C) Partial Spearman correlations within matched malignant HSC, Progenitor, GMP, and Monocyte "
            "states in pediatric AML scRNA-seq (GSE235063, adjusted for age and tissue; *P < 0.05, **P < 0.01).",
        ),
        (
            "Supplementary Figure S2",
            "Non-canonical persulfide/POR/serine-1C coupling, 21-AARS specificity, and ATF4 triangulation",
            supp_dir / "Supp_Fig_S2.png",
            "(A) Six-lineage-adjusted regression coefficients (β) linking CARS1 to persulfide/sulfur enzymes (SUOX, SQOR, MPST, TST), lipid-peroxidation "
            "oxidoreductases (POR, CYB5R1), AIFM2 (FSP1), and serine-1C ratios across TARGET (N = 1,116), BEAT AML (N = 286), and GSE17855 (N = 218; "
            "*q < 0.05, **q < 0.01, ***q < 0.001). (B) Head-to-head specificity across all 20 cytoplasmic aminoacyl-tRNA synthetases plus mitochondrial CARS2 "
            "(mean β across PSAT1, POR, and MTHFD2 adjusted for 6 lineages and proliferation), placing CARS1 at the upper-right apex in both TARGET and BEAT AML. "
            "(C) Causal knockdown triangulation plotting patient 6-lineage-adjusted β against t(9;11) NOMO-1 shATF4 log2FC, colored by ENCODE K562 shCARS1 log2FC.",
        ),
        (
            "Supplementary Figure S3",
            "BEAT AML 121-drug ex vivo pharmacogenomic atlas deconfounded for lineage, mutations, and AARS",
            supp_dir / "Supp_Fig_S3.png",
            "(A) Unadjusted versus 6-lineage-adjusted sensitivity β across all 121 oncology inhibitors in BEAT AML (+ = greater sensitivity per 1 SD CARS1), "
            "highlighting collateral sensitivity to CDK7/9 (AT7519, SNS-032), pan-HDAC (Panobinostat), and FLT3/RTK inhibitors contrasted against BCL2 resistance "
            "(Venetoclax). (B) Progressive deconfounding of FLT3/Type-III RTK inhibitor sensitivity (n = 12 vs. 109 other drugs) across Unadjusted, +6-Lineage, "
            "+Mutations (FLT3-ITD/NPM1/TP53), and +Other 19 AARS models. (C) Lineage- and mutation-adjusted multimarker sensitivity heatmap (#q < 0.05, *P < 0.05).",
        ),
        (
            "Supplementary Figure S4",
            "Quantitative multi-dimensional target de-risking (Role A) vs. stratification biomarker (Role B) scorecard",
            supp_dir / "Supp_Fig_S4.png",
            "Structured five-dimension decision audit comparing CARS1 as a direct systemic knockdown/inhibition target (Role A, left; overall mean = 1.30/5.0, "
            "NO-GO due to pan-essential CRISPR toxicity and negative malignant-versus-normal scRNA therapeutic window) versus as a companion metabolic sensor "
            "and vulnerability stratifier (Role B, right; overall mean = 4.10/5.0, GO supported by lineage-independent intrinsic coupling, 21-AARS specificity, "
            "cross-cohort replication, KMT2A-r subtype enrichment, and actionable collateral drug-sensitivity stratification).",
        ),
        (
            "Supplementary Figure S5",
            "Raw 8-bit linear TIFF Western blot ROI registration and 8-lane quantification boundaries (15/15 membranes)",
            supp_dir / "Supp_Fig_S5.png",
            "Quality-control verification of FFT normalized cross-correlation (NCC = 0.62–0.99) template registration and 8-lane densitometry windows across "
            "all 15 original 8-bit linear chemiluminescence membranes (1536 × 1024 px) in THP-1, THP-1/DR, and healthy donor PBMC controls for CARS1, ATF4, "
            "CBS, GPX4, and GAPDH. Solid red rectangles denote the registered target strip ROI; dashed blue lines mark Lanes 1–8 (Control, CARS1-OE, 24h Era+DMSO, "
            "24h Era+Z-VAD, 24h Era+4-PBA, 48h Era+DMSO, 48h Era+Z-VAD, 48h Era+4-PBA). Full uncropped membranes and brightfield ladders are in Additional file 2.",
        ),
        (
            "Supplementary Figure S6",
            "KMT2A-r fusion-partner GPX4/FSP1 heterogeneity, paired relapse remodeling, and single-cell window",
            supp_dir / "Supp_Fig_S6.png",
            "(A) Standardized expression heatmap across pediatric TARGET KMT2A-r translocation partners [t(11;19) ELL/MLLT1 (N = 30), t(6;11) AFDN (N = 19), "
            "KMT2A-NOS/Other (N = 48), t(10;11) MLLT10 (N = 39), t(9;11) MLLT3 (N = 47)] versus non-KMT2A AML (N = 933), with Kruskal–Wallis q values across partners. "
            "(B) Paired relapse-minus-diagnosis shifts (mean Δ ± 95% CI) across 102 KMT2A-r and 246 non-KMT2A TARGET patient pairs (*q < 0.05, **q < 0.01, ***q < 0.001; "
            "shaded rows indicate significantly steeper post-relapse loss of AIFM2 [q = 0.0010] and LPCAT3 [q = 0.032] in KMT2A-r). (C) Pediatric scRNA-seq (GSE235063) "
            "KMT2A-r versus non-KMT2A within-state differences and intra-patient KMT2A-r malignant-minus-normal contrasts (*P or *q < 0.05, **P < 0.01).",
        ),
    ]

    out_pdf = DIR_SUPP / "Additional_File_1_Supplementary_Figures_S1_to_S6.pdf"
    with PdfPages(str(out_pdf)) as pdf:
        # Page 1: Full Cover Page & Table of Contents (LOCKED xlim/ylim [0,1] so plot() NEVER autoscales text off-page!)
        fig = plt.figure(figsize=(11.69, 8.27), dpi=180)
        fig.patch.set_facecolor("white")
        ax = fig.add_axes([0.06, 0.06, 0.88, 0.88])
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(0.0, 1.0)
        ax.axis("off")

        ax.text(0.0, 0.96, "ADDITIONAL FILE 1 — SUPPLEMENTARY FIGURES S1–S6 AND FIGURE LEGENDS",
                fontsize=11.0, fontweight="bold", color="#2563EB", va="top")
        title_wrap = textwrap.fill(
            "A CARS1-Anchored Ferroptosis-Defense and Serine-Apoptosis Dual-Axis Stratifies Venetoclax Resistance, "
            "Collateral HDAC/mTOR Vulnerability, and Menin-Inhibitor Escape in KMT2A-Rearranged Acute Myeloid Leukemia",
            width=86,
        )
        ax.text(0.0, 0.90, title_wrap, fontsize=14.0, fontweight="bold", color="#0F2942", va="top", linespacing=1.32)
        ax.text(
            0.0, 0.77,
            "Authors: ChengKan Du¹, Qing Liu³, YongChen Yang², HanHua Li², and WenHao Weng, PhD²*\n"
            "¹Department of Molecular Genetics, Shanghai Children's Hospital, Affiliated to Shanghai Jiao Tong University School of Medicine, Shanghai, China\n"
            "²Department of Laboratory Medicine, Shanghai Children's Hospital, Affiliated to Shanghai Jiao Tong University School of Medicine, Shanghai, China\n"
            "³Department of Hematology and Oncology, Shanghai Children's Hospital, Affiliated to Shanghai Jiao Tong University School of Medicine, Shanghai, China\n"
            "*Corresponding Author: WenHao Weng, PhD (Email: wengwenhao2010@163.com)",
            fontsize=8.8, color="#334155", va="top", linespacing=1.38,
        )
        ax.plot([0.0, 1.0], [0.59, 0.59], color="#1B365D", lw=1.6)
        ax.text(0.0, 0.55, "Table of Contents", fontsize=11.8, fontweight="bold", color="#0F2942", va="top")
        y = 0.49
        for idx, (label, short_title, _, _) in enumerate(supp_specs, start=1):
            ax.text(0.015, y, f"• {label} (Page {idx + 1}):", fontsize=9.6, fontweight="bold", color="#1B365D", va="top")
            ax.text(0.315, y, short_title, fontsize=9.4, color="#1E293B", va="top")
            y -= 0.066
        ax.plot([0.0, 1.0], [0.085, 0.085], color="#CBD5E1", lw=1.0)
        note_af1 = textwrap.fill(
            "Note: Each supplementary figure is accompanied directly below by its complete panel-by-panel legend. All analyses were restricted to "
            "initial-diagnosis baseline cohorts (N = 2,327), paired scRNA-seq (N = 25), CCLE/CRISPR/GDSC screens, and audited wet-lab datasets.",
            width=128,
        )
        ax.text(0.0, 0.068, note_af1, fontsize=8.3, color="#475569", style="italic", va="top", linespacing=1.3)
        pdf.savefig(fig)
        fig.savefig(SCRATCH_DIR / "af1_preview_p1.png", dpi=150)
        plt.close(fig)

        # Pages 2-7: Each Supplementary Figure + Complete Bottom Legend (LOCKED xlim/ylim [0,1]!)
        for idx, (label, short_title, img_path, legend_txt) in enumerate(supp_specs, start=1):
            fig = plt.figure(figsize=(11.69, 8.27), dpi=180)
            fig.patch.set_facecolor("white")
            # Crisp top bar (figure image already carries clean bold Supplementary Figure S# title without WP codes!)
            fig.text(0.04, 0.968, f"Additional file 1  |  {label}", fontsize=9.2, fontweight="bold", color="#2563EB")
            fig.text(0.96, 0.968, f"Page {idx + 1} of {len(supp_specs) + 1}", fontsize=8.8, color="#64748B", ha="right")

            im = Image.open(img_path).convert("RGB")
            iw, ih = im.size
            box_l, box_b, box_w, box_h = 0.035, 0.225, 0.93, 0.725
            page_ar = 11.69 / 8.27
            box_ar = (box_w * page_ar) / box_h
            img_ar = iw / ih
            if img_ar > box_ar:
                w = box_w
                h = (w * page_ar) / img_ar
            else:
                h = box_h
                w = (h * img_ar) / page_ar
            ax_img = fig.add_axes([box_l + (box_w - w) / 2.0, box_b + (box_h - h) / 2.0, w, h])
            ax_img.imshow(im)
            ax_img.axis("off")

            # Legend panel at bottom with LOCKED [0,1] coordinates!
            ax_leg = fig.add_axes([0.04, 0.022, 0.92, 0.190])
            ax_leg.set_xlim(0.0, 1.0)
            ax_leg.set_ylim(0.0, 1.0)
            ax_leg.axis("off")
            ax_leg.plot([0.0, 1.0], [0.96, 0.96], color="#94A3B8", lw=1.0)
            full_leg = f"{label}. {short_title}. {legend_txt}"
            wrapped_leg = textwrap.fill(full_leg, width=142)
            ax_leg.text(0.0, 0.89, wrapped_leg, fontsize=8.0, color="#1E293B", va="top", linespacing=1.32)

            pdf.savefig(fig)
            if idx in (1, 5, 6):
                fig.savefig(SCRATCH_DIR / f"af1_preview_p{idx + 1}.png", dpi=150)
            plt.close(fig)

    log_step(f"  Saved {out_pdf.name} ({out_pdf.stat().st_size / 1e6:.2f} MB)")
    return out_pdf


# ============================================================================
# 6. BUILD ADDITIONAL FILE 2: UNCROPPED ORIGINAL WESTERN BLOTS + MARKERS PDF
# ============================================================================
def _fast_template_locate(raw_arr, tmpl_arr, ds=4):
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
        t_res = np.array(
            Image.fromarray(tmpl_arr.astype(np.float32)).resize((nw, nh), Image.BILINEAR),
            dtype=float,
        )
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


def build_additional_file_2_uncropped_wb():
    log_step("6. Building Additional_File_2_Uncropped_Original_Western_Blots.pdf (15 raw + 15 V_* markers)...")
    reader = PdfReader(str(WB_ROOT / "Figures-WB.pdf"))
    page0 = reader.pages[0]
    pdf_strips = []
    for idx, imf in enumerate(page0.images):
        im = Image.open(io.BytesIO(imf.data)).convert("L")
        pdf_strips.append((idx, imf.name, 255.0 - np.array(im, dtype=float)))

    raw_specs = [
        ("THP-1", "CARS1", "85 kDa", WB_ROOT / "THP1" / "20260330-1-CARS-1.tif", WB_ROOT / "THP1" / "V_20260330-1-CARS-1.tif"),
        ("THP-1", "ATF4",  "50 kDa", WB_ROOT / "THP1" / "20260330-1-ATF4-1.tif", WB_ROOT / "THP1" / "V_20260330-1-ATF4-1.tif"),
        ("THP-1", "CBS",   "61 kDa", WB_ROOT / "THP1" / "20260330-1-CBS.tif",    WB_ROOT / "THP1" / "V_20260330-1-CBS.tif"),
        ("THP-1", "GPX4",  "20 kDa", WB_ROOT / "THP1" / "20260330-1-GPX4.tif",   WB_ROOT / "THP1" / "V_20260330-1-GPX4.tif"),
        ("THP-1", "GAPDH", "37 kDa", WB_ROOT / "THP1" / "20260330-1-GAP-1.tif",  WB_ROOT / "THP1" / "V_20260330-1-GAP-1.tif"),
        ("THP-1/DR", "CARS1", "85 kDa", WB_ROOT / "THP1耐药" / "20260409-2-CARS-2.tif", WB_ROOT / "THP1耐药" / "V_20260409-2-CARS-2.tif"),
        ("THP-1/DR", "ATF4",  "50 kDa", WB_ROOT / "THP1耐药" / "20260409-ATF4-1-.tif",  WB_ROOT / "THP1耐药" / "V_20260409-ATF4-1-.tif"),
        ("THP-1/DR", "CBS",   "61 kDa", WB_ROOT / "THP1耐药" / "20260409-CBS-1-.tif",   WB_ROOT / "THP1耐药" / "V_20260409-CBS-1-.tif"),
        ("THP-1/DR", "GPX4",  "20 kDa", WB_ROOT / "THP1耐药" / "20260423-gpx4-1-.tif",  WB_ROOT / "THP1耐药" / "V_20260423-gpx4-1-.tif"),
        ("THP-1/DR", "GAPDH", "37 kDa", WB_ROOT / "THP1耐药" / "20260409-2-GAP-2.tif",  WB_ROOT / "THP1耐药" / "V_20260409-2-GAP-2.tif"),
        ("PBMC", "CARS1", "85 kDa", WB_ROOT / "PBMC" / "20260419-CARS-1-.tif",  WB_ROOT / "PBMC" / "V_20260419-CARS-1-.tif"),
        ("PBMC", "ATF4",  "50 kDa", WB_ROOT / "PBMC" / "20260419-ATF4-2-.tif",  WB_ROOT / "PBMC" / "V_20260419-ATF4-2-.tif"),
        ("PBMC", "CBS",   "61 kDa", WB_ROOT / "PBMC" / "20260419-CBS-2-.tif",   WB_ROOT / "PBMC" / "V_20260419-CBS-2-.tif"),
        ("PBMC", "GPX4",  "20 kDa", WB_ROOT / "PBMC" / "20260423-gpx4-2-2.tif", WB_ROOT / "PBMC" / "V_20260423-gpx4-2-2.tif"),
        ("PBMC", "GAPDH", "37 kDa", WB_ROOT / "PBMC" / "20260419-GAP-1-.tif",   WB_ROOT / "PBMC" / "V_20260419-GAP-1-.tif"),
    ]

    # Locate exact ROI boxes identically to WP11
    match_mat = np.zeros((15, 15))
    box_cache = {}
    raw_disp_cache = {}
    for ri, (cl, prot, mw, raw_p, vis_p) in enumerate(raw_specs):
        arr_lin = np.array(Image.open(raw_p), dtype=float)
        p1, p998 = np.percentile(arr_lin, [1, 99.8])
        arr_match = np.clip((arr_lin - p1) / max(p998 - p1, 1.0), 0, 1) * 255.0
        raw_disp_cache[ri] = (arr_lin, 255.0 - arr_match)
        for pi, pname, t_inv in pdf_strips:
            box, sc = _fast_template_locate(arr_match, t_inv, ds=4)
            match_mat[ri, pi] = sc
            box_cache[(ri, pi)] = box

    r_ind, p_ind = linear_sum_assignment(-match_mat)
    roi_by_ri = {}
    for ri, pi in zip(r_ind, p_ind):
        cl, prot, _, _, _ = raw_specs[ri]
        y0, y1, x0, x1 = box_cache[(ri, pi)]
        arr_lin = raw_disp_cache[ri][0]
        if cl == "THP-1/DR" and prot == "GAPDH":
            prof_x = arr_lin[y0:y1, :].max(axis=0)
            thr = np.percentile(prof_x, 20) + 0.18 * (prof_x.max() - np.percentile(prof_x, 20))
            xs = np.where(prof_x >= thr)[0]
            xs = xs[(xs >= 250) & (xs <= 1100)]
            if len(xs) >= 400:
                x0, x1 = int(xs[0]), int(xs[-1])
        roi_by_ri[ri] = (y0, y1, x0, x1, float(match_mat[ri, pi]))

    out_pdf = DIR_SUPP / "Additional_File_2_Uncropped_Original_Western_Blots.pdf"
    lane_legend_line1 = "Lanes 1–8 (left to right inside red dashed box):  1 = Control  |  2 = CARS1-OE  |  3 = 24h Era+DMSO  |  4 = 24h Era+Z-VAD"
    lane_legend_line2 = "5 = 24h Era+4-PBA  |  6 = 48h Era+DMSO  |  7 = 48h Era+Z-VAD  |  8 = 48h Era+4-PBA"
    lane_legend = lane_legend_line1 + "  |  " + lane_legend_line2

    with PdfPages(str(out_pdf)) as pdf:
        # Page 1: Cover & Source Data Note (LOCKED xlim/ylim [0,1] so plot() NEVER autoscales text off-page!)
        fig = plt.figure(figsize=(11.69, 8.27), dpi=180)
        fig.patch.set_facecolor("white")
        ax = fig.add_axes([0.06, 0.06, 0.88, 0.88])
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(0.0, 1.0)
        ax.axis("off")
        ax.text(0.0, 0.96, "ADDITIONAL FILE 2 — FULL UNCROPPED ORIGINAL WESTERN BLOT MEMBRANES (SOURCE DATA)",
                fontsize=10.8, fontweight="bold", color="#DC2626", va="top")
        title_wrap = textwrap.fill(
            "A CARS1-Anchored Ferroptosis-Defense and Serine-Apoptosis Dual-Axis Stratifies Venetoclax Resistance, "
            "Collateral HDAC/mTOR Vulnerability, and Menin-Inhibitor Escape in KMT2A-Rearranged Acute Myeloid Leukemia",
            width=86,
        )
        ax.text(0.0, 0.90, title_wrap, fontsize=13.8, fontweight="bold", color="#0F2942", va="top", linespacing=1.32)
        ax.text(
            0.0, 0.77,
            "Authors: ChengKan Du¹, Qing Liu³, YongChen Yang², HanHua Li², and WenHao Weng, PhD²*\n"
            "¹Department of Molecular Genetics | ²Department of Laboratory Medicine | ³Department of Hematology and Oncology,\n"
            "Shanghai Children's Hospital, Affiliated to Shanghai Jiao Tong University School of Medicine, Shanghai, China (*wengwenhao2010@163.com)",
            fontsize=8.8, color="#334155", va="top", linespacing=1.38,
        )
        ax.plot([0.0, 1.0], [0.64, 0.64], color="#1B365D", lw=1.6)
        notes = [
            "1. Editorial Compliance Statement: In accordance with BMC / Springer Nature policies for Western blot reporting, this file provides "
            "all 15 full-frame, uncropped original 8-bit chemiluminescence acquisition images (1536 × 1024 px) side-by-side with their paired "
            "full-frame brightfield visible-light membrane and pre-stained molecular-weight ladder photographs (V_*.tif) supporting Main Figure 4C–D.",
            "2. Page Directory:\n"
            "   • Page 2: THP-1 [t(9;11) KMT2A-MLLT3 Parental] — CARS1, ATF4, CBS, GPX4, and GAPDH (5 chemiluminescence + 5 marker images)\n"
            "   • Page 3: THP-1/DR [Daunorubicin-Resistant t(9;11)] — CARS1, ATF4, CBS, GPX4, and GAPDH (5 chemiluminescence + 5 marker images)\n"
            "   • Page 4: Normal Healthy Donor PBMC Control — CARS1, ATF4, CBS, GPX4, and GAPDH (5 chemiluminescence + 5 marker images)",
            "3. Quantification Overlay Key: Red dashed rectangles mark the exact cropped presentation regions (Main Figure 4C) and linear 8-bit "
            "densitometry quantification windows registered via FFT normalized cross-correlation (NCC = 0.62–0.99; see Supplementary Figure S5). "
            "Raw linear pixel intensities prior to display contrast stretching were used exclusively for densitometry in Additional file 3 (Table S6c).",
            "4. " + lane_legend,
            "5. Quality Control Flag: In PBMC (Page 4), Lane 7 (48h Era+Z-VAD) exhibited underloading (GAPDH linear density = 0.39× Control, <40% threshold). "
            "This lane is explicitly annotated (7*) and masked in normalized quantification plots while retaining all raw uncropped pixels and raw densitometry values.",
        ]
        y = 0.60
        for blk in notes:
            w = textwrap.fill(blk, width=116) if "\n" not in blk else blk
            ax.text(0.0, y, w, fontsize=8.9, color="#1E293B", va="top", linespacing=1.30)
            y -= 0.031 * (w.count("\n") + 1) + 0.020
        pdf.savefig(fig)
        fig.savefig(SCRATCH_DIR / "wb_source_preview_p1.png", dpi=150)
        plt.close(fig)

        # Pages 2-4: One full page per cell model (5 proteins x 2 columns: Raw Chemi + Brightfield Marker)
        cell_models = [
            ("THP-1", "THP-1 [t(9;11) KMT2A-MLLT3 Parental] — Full Uncropped Membranes & MW Markers", 2),
            ("THP-1/DR", "THP-1/DR [Daunorubicin-Resistant t(9;11)] — Full Uncropped Membranes & MW Markers", 3),
            ("PBMC", "PBMC [Healthy Donor Control] — Full Uncropped Membranes & MW Markers", 4),
        ]
        for cl_key, page_heading, pg_num in cell_models:
            # Portrait A4 gives generous height for 5 rows x 2 wide 1536x1024 membranes!
            fig = plt.figure(figsize=(8.27, 11.69), dpi=180)
            fig.patch.set_facecolor("white")
            fig.text(0.04, 0.974, f"Additional file 2  |  Uncropped Source Data ({cl_key})", fontsize=9.0, fontweight="bold", color="#DC2626")
            fig.text(0.96, 0.974, f"Page {pg_num} of 4", fontsize=8.6, color="#64748B", ha="right")
            fig.text(0.04, 0.953, page_heading, fontsize=9.8, fontweight="bold", color="#0F2942")
            fig.text(0.04, 0.935, lane_legend_line1, fontsize=7.2, color="#334155")
            fig.text(0.04, 0.921, lane_legend_line2, fontsize=7.2, color="#334155")

            # Column headers centered strictly over each membrane column
            fig.text(0.292, 0.899, "Full Uncropped Chemiluminescence (.tif) + Crop/ROI Box",
                     fontsize=7.8, fontweight="bold", color="#1B365D", ha="center")
            fig.text(0.752, 0.899, "Paired Brightfield Membrane & MW Ladder (V_*.tif)",
                     fontsize=7.8, fontweight="bold", color="#1B365D", ha="center")

            idxs = [i for i, sp in enumerate(raw_specs) if sp[0] == cl_key]
            # 5 rows evenly spaced from y=0.04 to y=0.890
            row_h = 0.156
            gap_y = 0.013
            top_y = 0.888
            for r_pos, ri in enumerate(idxs):
                cl, prot, mw, raw_p, vis_p = raw_specs[ri]
                _, raw_disp = raw_disp_cache[ri]
                y0, y1, x0, x1, ncc = roi_by_ri[ri]

                # Load brightfield V_*.tif and contrast-stretch smoothly (membrane bright, pre-stained bands dark!)
                arr_vis = np.array(Image.open(vis_p), dtype=float)
                vp_lo, vp_hi = np.percentile(arr_vis, [3, 99.0])
                vis_disp = np.clip((arr_vis - vp_lo) / max(vp_hi - vp_lo, 1.0), 0, 1) * 255.0

                yb = top_y - (r_pos + 1) * row_h - r_pos * gap_y
                # Left label strip
                fig.text(0.040, yb + row_h * 0.56, prot, fontsize=9.6, fontweight="bold", color="#0F2942", ha="center", va="center")
                fig.text(0.040, yb + row_h * 0.36, f"(~{mw})", fontsize=7.5, color="#475569", ha="center", va="center")

                # Left image: Full uncropped chemiluminescence membrane
                ax_l = fig.add_axes([0.085, yb + 0.014, 0.415, row_h - 0.018])
                ax_l.imshow(raw_disp, cmap="gray", vmin=0, vmax=255)
                rect_l = patches.Rectangle((x0, y0), x1 - x0, y1 - y0, lw=1.25, ls="--", ec="#DC2626", fc="none")
                ax_l.add_patch(rect_l)
                # Number lanes 1..8 cleanly right above ROI with subtle white pill background for high contrast
                l_centers = np.linspace(x0, x1, 9)
                l_mids = 0.5 * (l_centers[:-1] + l_centers[1:])
                ty = max(48, y0 - 22)
                for li, xm in enumerate(l_mids, start=1):
                    lbl = "7*" if (cl_key == "PBMC" and li == 7) else str(li)
                    ax_l.text(
                        xm, ty, lbl, fontsize=5.6, fontweight="bold",
                        color="#DC2626" if (cl_key == "PBMC" and li == 7) else "#1D4ED8",
                        ha="center", va="bottom",
                        bbox=dict(facecolor="white", edgecolor="none", alpha=0.82, pad=0.35),
                    )
                ax_l.set_xticks([]); ax_l.set_yticks([])
                for spn in ax_l.spines.values():
                    spn.set_edgecolor("#94A3B8"); spn.set_linewidth(0.7)
                ax_l.set_xlabel(f"Raw: {raw_p.name}  (1536×1024, NCC={ncc:.2f})", fontsize=6.5, color="#334155", labelpad=2)

                # Right image: Full uncropped brightfield marker membrane (V_*.tif)
                ax_r = fig.add_axes([0.545, yb + 0.014, 0.415, row_h - 0.018])
                ax_r.imshow(vis_disp, cmap="gray", vmin=0, vmax=255)
                rect_r = patches.Rectangle((x0, y0), x1 - x0, y1 - y0, lw=1.1, ls="--", ec="#DC2626", fc="none", alpha=0.85)
                ax_r.add_patch(rect_r)
                ax_r.set_xticks([]); ax_r.set_yticks([])
                for spn in ax_r.spines.values():
                    spn.set_edgecolor("#94A3B8"); spn.set_linewidth(0.7)
                ax_r.set_xlabel(f"Brightfield Marker: {vis_p.name}  (same coordinate frame)", fontsize=6.5, color="#334155", labelpad=2)

            if cl_key == "PBMC":
                fig.text(
                    0.04, 0.012,
                    "*QC Flag: PBMC Lane 7 (48h Era+Z-VAD) showed GAPDH loading = 0.39x Control (<40%); transparently flagged and masked in normalized plots.",
                    fontsize=7.2, color="#DC2626", style="italic",
                )

            pdf.savefig(fig)
            # Save preview PNG in scratch for visual verification!
            prev_png = SCRATCH_DIR / f"wb_source_preview_p{pg_num}.png"
            fig.savefig(prev_png, dpi=150)
            plt.close(fig)

    log_step(f"  Saved {out_pdf.name} ({out_pdf.stat().st_size / 1e6:.2f} MB) + 3 scratch previews")
    return out_pdf


# ============================================================================
# 7. BUILD ADDITIONAL FILE 3: SUPPLEMENTARY TABLES S1-S8 EXCEL WORKBOOK
# ============================================================================
def write_styled_df_to_sheet(ws, df, title_banner=None):
    header_fill = PatternFill("solid", fgColor="1B365D")
    zebra_fill = PatternFill("solid", fgColor="F8FAFC")
    banner_fill = PatternFill("solid", fgColor="EFF6FF")
    hdr_font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
    body_font = Font(name="Calibri", size=9.5, color="1E293B")
    banner_font = Font(name="Calibri", size=10.5, bold=True, color="0F2942")
    thin = Side(style="thin", color="CBD5E1")
    border_cell = Border(left=thin, right=thin, top=thin, bottom=thin)

    start_row = 1
    if title_banner:
        ws.cell(row=1, column=1, value=title_banner)
        ws.cell(row=1, column=1).font = banner_font
        ws.cell(row=1, column=1).fill = banner_fill
        if len(df.columns) > 1:
            ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(df.columns))
        ws.row_dimensions[1].height = 22
        start_row = 2

    # Header
    for j, col in enumerate(df.columns, start=1):
        c = ws.cell(row=start_row, column=j, value=str(col))
        c.font = hdr_font
        c.fill = header_fill
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        c.border = border_cell
    ws.row_dimensions[start_row].height = 24

    # Data rows
    for i, row_vals in enumerate(df.itertuples(index=False), start=1):
        r_idx = start_row + i
        fill_use = zebra_fill if i % 2 == 0 else None
        for j, v in enumerate(row_vals, start=1):
            if pd.isna(v):
                val = ""
            elif isinstance(v, (np.integer, int)):
                val = int(v)
            elif isinstance(v, (np.floating, float)):
                val = round(float(v), 6) if abs(float(v)) >= 1e-4 or float(v) == 0 else float(v)
            else:
                val = str(v)
            c = ws.cell(row=r_idx, column=j, value=val)
            c.font = body_font
            c.border = border_cell
            if fill_use:
                c.fill = fill_use
            c.alignment = Alignment(horizontal="right" if isinstance(val, (int, float)) else "left", vertical="center")

    # Freeze header & autofilter
    ws.freeze_panes = f"A{start_row + 1}"
    ws.auto_filter.ref = f"A{start_row}:{get_column_letter(len(df.columns))}{start_row + len(df)}"

    # Auto-fit column widths
    for j, col in enumerate(df.columns, start=1):
        max_len = len(str(col))
        for val in df.iloc[:150, j - 1]:
            s = "" if pd.isna(val) else str(val)
            if len(s) > max_len:
                max_len = len(s)
        ws.column_dimensions[get_column_letter(j)].width = min(max(max_len + 3, 10), 42)


def _sanitize_wp_tokens(df):
    """Remove internal WP0-WP11 task prefixes from column headers and string cells for clean publication tables."""
    df = df.copy()
    new_cols = []
    for c in df.columns:
        c_str = str(c)
        if c_str == "WP7_signature":
            c_str = "reference_signature"
        else:
            c_str = re.sub(r"\bWP\d+[A-Z]?_?", "", c_str).strip("_")
        new_cols.append(c_str)
    df.columns = new_cols
    for col in df.select_dtypes(include=["object"]).columns:
        df[col] = df[col].map(lambda x: re.sub(r"\bWP\d+[A-Z]?_?", "", x).strip("_") if isinstance(x, str) else x)
    return df


def _clean_clinical_n29_english(df):
    """Strip any Chinese free-text raw assay columns so international Excel submission is 100% pure English & zero PII."""
    drop_cols = [c for c in ["outcome_raw", "sequencing_panel", "sheet2_mutations_deid", "sheet1_positive_assays_deid"] if c in df.columns]
    df_clean = df.drop(columns=drop_cols).copy()
    return df_clean


def build_additional_file_3_supp_tables():
    log_step("7. Building Additional_File_3_Supplementary_Tables_S1_to_S8.xlsx (pure English, zero PII)...")
    sheet_specs = [
        ("S1a_Intrinsic_Wiring", "Table S1a", "Bulk 6-lineage deconvolved (L0–L3) & single-cell within-state CARS1 intrinsic wiring synthesis",
         TABLES / "WP1_intrinsic_vs_lineage_synthesis.tsv", None),
        ("S1b_scRNA_Window", "Table S1b", "GSE235063 paired malignant vs. normal hematopoietic scRNA-seq therapeutic window audit (N=25)",
         TABLES / "WP1_scRNA_malignant_vs_normal_and_states.tsv", None),
        ("S2a_21AARS_Specificity", "Table S2a", "21-AARS family bootstrap specificity ranking (20 cytoplasmic AARSs + CARS2) in TARGET & BEAT",
         TABLES / "WP2_21AARS_direct_bootstrap.tsv", None),
        ("S2b_Subtypes_TARGET", "Table S2b", "TARGET-AML (N=1,116) 6-lineage-adjusted molecular subtype associations",
         TABLES / "WP3_molecular_subtype_associations.tsv", None),
        ("S2c_KMT2A_Partners", "Table S2c", "TARGET KMT2A-r fusion partner metabolic & ferroptosis profiles (n=183)",
         TABLES / "WP6_KMT2A_fusion_partner_profiles.tsv", None),
        ("S2d_KMT2A_Relapse", "Table S2d", "TARGET paired diagnosis-to-relapse remodeling (102 KMT2A-r vs. 246 non-KMT2A pairs)",
         TABLES / "WP6_KMT2A_TARGET_paired_relapse.tsv", None),
        ("S3a_BEAT_Drugs", "Table S3a", "BEAT AML strictly initial-diagnosis baseline ex vivo drug stratification (N=219 overlap)",
         TABLES / "WP9_BEAT_baseline_drug_stratification.tsv", None),
        ("S3b_BEAT_OOF_ROC", "Table S3b", "BEAT AML 5-fold stratified out-of-fold cross-validated ROC AUC benchmark",
         TABLES / "WP9_BEAT_OOF_CV_drug_ROC.tsv", None),
        ("S4a_Baseline_Survival", "Table S4a", "Leak-free initial-diagnosis multivariable Cox OS/EFS benchmark across TARGET, BEAT, and TCGA",
         TABLES / "WP9_leakfree_baseline_survival_benchmark.tsv", None),
        ("S4b_Molecular_Risk", "Table S4b", "Baseline FDS/SAR Dual-Axis across cytogenetic and ELN/risk subtypes in GSE6891 and TARGET",
         TABLES / "WP9_molecular_risk_landscape.tsv", None),
        ("S5a_CCLE_CellLines", "Table S5a", "CCLE RNA-seq, TMT proteomics, CRISPR scaled_BF, and GDSC1/GDSC2 profile matrix across AML cell lines",
         TABLES / "WP8_CCLE_CRISPR_GDSC_AML_cellline_profiles.tsv", None),
        ("S5b_TMT_Proteomics", "Table S5b", "CCLE mRNA-to-TMT quantitative mass-spectrometry protein concordance across 17 pathway genes",
         TABLES / "WP8_CCLE_mRNA_vs_Protein_MS_concordance.tsv", None),
        ("S5c_CRISPR_Deps", "Table S5c", "Combined Sanger v2 + Broad 21Q2 CRISPR scaled Bayes Factor correlations with CARS1/Dual-Axis",
         TABLES / "WP8_CRISPR_scaledBF_vs_expression_axes.tsv", None),
        ("S5d_GDSC_Drugs", "Table S5d", "Zero-fitting external replication in Sanger GDSC1/GDSC2 real measured dose-response screens",
         TABLES / "WP8_GDSC1_GDSC2_AML_drug_validation.tsv", None),
        ("S6a_WetLab_Biochem", "Table S6a", "Cleaned THP-1 and THP-1/DR biochemical ferroptosis assays (Fe2+, MDA, ROS, Viability; n=3)",
         NB_OUT / "WP7_cleaned_THP1_THP1dr_biochem_Fe_MDA_ROS_viab.tsv", None),
        ("S6b_WetLab_qPCR", "Table S6b", "Post-audit cleaned 15-gene RT-qPCR summary (label-swap corrected; unassayed HMOX1 marked ND)",
         NB_OUT / "WP7_cleaned_THP1_THP1dr_qPCR_summary.tsv", None),
        ("S6c_WB_Linear_Quant", "Table S6c", "Raw 8-bit linear TIFF Western blot densitometry vs. PDF-strip sensitivity audit (15 membranes, 120 lanes)",
         TABLES / "WP11_WB_densitometry_quantification.tsv", None),
        ("S7a_Perturb_Atlas", "Table S7a", "24-gene x 17-contrast cross-perturbation log2FC atlas (4-PBA, HDACi SAHA, ferroptosis sensitizers, Menin-i)",
         TABLES / "WP10_perturbation_panel_log2FC_wide.tsv", None),
        ("S7b_4PBA_Concordance", "Table S7b", "Bidirectional Spearman concordance and directional sign match against THP-1 Δ4-PBA signature",
         TABLES / "WP10_signature_concordance_4PBA_vs_Public.tsv", None),
        ("S8a_Clinical_N29_Anon", "Table S8a", "Strictly de-identified single-center pediatric AML cohort (P01–P29; QuantStudio qPCR + molecular flags; zero PII)",
         TABLES / "WP11_Clinical_N29_Molecular_Annotated_Anon.tsv", _clean_clinical_n29_english),
        ("S8b_Clinical_SensAudit", "Table S8b", "5-scenario clinical sensitivity audit across progressive APL and abandonment exclusions",
         NB_OUT / "WP7_cleaned_Clinical_N29_sensitivity_and_genes.tsv", None),
        ("S8c_Registry_N125", "Table S8c", "Institutional N=125 pediatric AML registry representativeness comparison (N=29 qPCR vs. N=96 non-qPCR)",
         TABLES / "WP11_Hospital_N125_Cohort_Summary_Anon.tsv", None),
    ]

    wb = openpyxl.Workbook()
    ws_idx = wb.active
    ws_idx.title = "README_Index"

    index_rows = []
    for sheet_name, tbl_id, desc, path, transform_fn in sheet_specs:
        df = pd.read_csv(path, sep="\t")
        if transform_fn is not None:
            df = transform_fn(df)
        df = _sanitize_wp_tokens(df)
        ws = wb.create_sheet(title=sheet_name)
        write_styled_df_to_sheet(ws, df, title_banner=f"{tbl_id}: {desc}")
        index_rows.append({
            "Table_ID": tbl_id,
            "Worksheet_Name": sheet_name,
            "Rows": len(df),
            "Columns": len(df.columns),
            "Description": desc,
        })

    df_idx = pd.DataFrame(index_rows)
    write_styled_df_to_sheet(
        ws_idx,
        df_idx,
        title_banner="Additional file 3: Supplementary Tables S1–S8 (De-Identified Source Data & Complete Statistical Results; Zero PII; Zero Simulated Data)",
    )
    ws_idx.column_dimensions["E"].width = 76

    out_xlsx = DIR_SUPP / "Additional_File_3_Supplementary_Tables_S1_to_S8.xlsx"
    wb.save(str(out_xlsx))
    log_step(f"  Saved {out_xlsx.name} ({out_xlsx.stat().st_size / 1024:.1f} KB, {len(wb.sheetnames)} worksheets)")
    return out_xlsx


# ============================================================================
# 8. FULL AUTOMATED INTEGRITY, ZERO-PII, ZERO-QUARANTINE, AND FORMAT AUDIT
# ============================================================================
def run_verification_suite():
    log_step("8. Running automated verification suite across G:\\AML-CARS1\\Manuscript new\\...")
    issues = []

    # 8A. Abstract word count & reference monotonicity
    md_text = (DIR_MS / "Manuscript_Original_Research_BMC.md").read_text(encoding="utf-8")
    m_abs = re.search(r"## Abstract\s*\n(.*?)\n\*\*Keywords:", md_text, re.S)
    abs_clean = re.sub(r"\*\*|\*|`", "", m_abs.group(1).strip())
    abs_words_all = len(abs_clean.split())
    abs_words_no_hdr = len(re.sub(r"\b(Background|Methods|Results|Conclusions):", "", abs_clean).split())
    log_step(f"  [CHECK 1] Abstract word count: {abs_words_all} words (with headers) / {abs_words_no_hdr} (without headers) [BMC Limit <= 350]")
    if abs_words_all > 350:
        issues.append(f"Abstract exceeds 350 words ({abs_words_all})")

    ref_sec = md_text.split("## References")[1].split("## Figure Legends")[0]
    ref_nums = [int(x) for x in re.findall(r"^(\d+)\.\s+", ref_sec, re.M)]
    body_txt = md_text.split("## References")[0]
    seen_refs = []
    for grp in re.findall(r"\[(\d+(?:[–\-,\s]+\d+)*)\]", body_txt):
        for part in re.split(r"[,\s]+", grp):
            if not part:
                continue
            if "–" in part or "-" in part:
                a, b = re.split(r"[–\-]", part)
                for k in range(int(a), int(b) + 1):
                    if k not in seen_refs:
                        seen_refs.append(k)
            else:
                k = int(part)
                if k not in seen_refs:
                    seen_refs.append(k)
    ref_ok = (ref_nums == seen_refs == list(range(1, 27)))
    log_step(f"  [CHECK 2] References 1..26 monotonic & 100% cited: {ref_ok} (listed={len(ref_nums)}, cited={len(seen_refs)})")
    if not ref_ok:
        issues.append(f"Reference mismatch: listed={ref_nums}, seen={seen_refs}")

    # 8B. Verify all 6 Main Figure TIFFs are 300 DPI RGB + PDFs exist
    for i in range(1, 7):
        tp = DIR_FIGS / f"Figure_{i}.tif"
        pp = DIR_FIGS / f"Figure_{i}.pdf"
        im = Image.open(tp)
        dpi = im.info.get("dpi", (0, 0))
        ok_fig = (im.mode == "RGB" and round(dpi[0]) == 300 and round(dpi[1]) == 300 and pp.exists() and pp.stat().st_size > 10000)
        log_step(f"  [CHECK 3.{i}] Figure_{i}.tif: mode={im.mode}, size={im.size}, dpi={dpi}, pdf={pp.stat().st_size/1024:.0f}KB -> {'PASS' if ok_fig else 'FAIL'}")
        if not ok_fig:
            issues.append(f"Figure_{i} format check failed")

    # 8C. Verify Word docs, PDFs, and Excel workbooks open cleanly
    for dn in ["Manuscript_Original_Research_BMC.docx", "Cover_Letter_BMC.docx", "Table_1_MultiCohort_Architecture.docx"]:
        d = Document(str(DIR_MS / dn))
        log_step(f"  [CHECK 4] DOCX {dn}: paragraphs={len(d.paragraphs)}, tables={len(d.tables)} -> PASS")

    for pn, exp_pg in [
        ("Additional_File_1_Supplementary_Figures_S1_to_S6.pdf", 7),
        ("Additional_File_2_Uncropped_Original_Western_Blots.pdf", 4),
    ]:
        r = PdfReader(str(DIR_SUPP / pn))
        ok_p = (len(r.pages) == exp_pg)
        log_step(f"  [CHECK 5] PDF {pn}: pages={len(r.pages)} (expected {exp_pg}) -> {'PASS' if ok_p else 'FAIL'}")
        if not ok_p:
            issues.append(f"{pn} page count mismatch")

    wb3 = openpyxl.load_workbook(str(DIR_SUPP / "Additional_File_3_Supplementary_Tables_S1_to_S8.xlsx"), read_only=True)
    log_step(f"  [CHECK 6] XLSX Additional_File_3: {len(wb3.sheetnames)} worksheets -> PASS")
    wb3.close()

    # 8D. Zero-PII & Zero-Quarantine Forensic Scan (patient names loaded STRICTLY in memory, NEVER printed!)
    pii_names = set()
    clin_xlsx = NB_DIR / "生信分析" / "QPCR" / "临床样本结果.xlsx"
    if clin_xlsx.exists():
        wb_c = openpyxl.load_workbook(str(clin_xlsx), read_only=True, data_only=True)
        for sname in wb_c.sheetnames:
            ws_c = wb_c[sname]
            rows = list(ws_c.iter_rows(values_only=True))
            if not rows:
                continue
            hdr = [str(x or "").strip() for x in rows[0]]
            name_cols = [idx for idx, h in enumerate(hdr) if any(k in h for k in ["姓名", "名字", "患者名", "住院号", "病案号"])]
            for r in rows[1:]:
                for idx in name_cols:
                    if idx < len(r) and r[idx] is not None:
                        val = str(r[idx]).strip()
                        if len(val) >= 2 and not val.isdigit():
                            pii_names.add(val)
        wb_c.close()

    # Also check registry workbook for names in memory
    reg_candidates = list((NB_DIR / "生信分析").rglob("*.xlsx"))
    for fp in reg_candidates:
        if "Simulated" in fp.name or fp == clin_xlsx:
            continue
        try:
            wb_r = openpyxl.load_workbook(str(fp), read_only=True, data_only=True)
            for sname in wb_r.sheetnames:
                ws_r = wb_r[sname]
                rows = list(ws_r.iter_rows(max_row=200, values_only=True))
                if not rows:
                    continue
                hdr = [str(x or "").strip() for x in rows[0]]
                name_cols = [idx for idx, h in enumerate(hdr) if any(k in h for k in ["姓名", "住院号", "病案号"])]
                for r in rows[1:]:
                    for idx in name_cols:
                        if idx < len(r) and r[idx] is not None:
                            val = str(r[idx]).strip()
                            if len(val) >= 2 and not val.isdigit() and re.search(r"[\u4e00-\u9fff]", val):
                                pii_names.add(val)
            wb_r.close()
        except Exception:
            pass

    quarantine_tokens = ["Simulated CCK-8", "gene_expression_planB", "7.2 -> 3.9", "THP1_Erastin_Fer1_CCK8_0-48h_q2h"]
    pii_hits = 0
    quarantine_hits = []
    cn_in_english_hits = []
    placeholder_hits = []
    wp_code_hits = []

    # Scan every text-bearing file in Manuscript new/
    for fp in sorted(SUB_ROOT.rglob("*")):
        if not fp.is_file():
            continue
        rel = fp.relative_to(SUB_ROOT)
        is_english_dir = str(rel).startswith(("01_Manuscript", "03_Supplementary_Files"))
        extracted = ""
        if fp.suffix.lower() == ".md":
            extracted = fp.read_text(encoding="utf-8", errors="ignore")
        elif fp.suffix.lower() == ".docx":
            d = Document(str(fp))
            parts = [p.text for p in d.paragraphs]
            for t in d.tables:
                for row in t.rows:
                    parts.extend(c.text for c in row.cells)
            extracted = "\n".join(parts)
        elif fp.suffix.lower() == ".xlsx":
            wb_s = openpyxl.load_workbook(str(fp), read_only=True, data_only=True)
            parts = []
            for sn in wb_s.sheetnames:
                for row in wb_s[sn].iter_rows(values_only=True):
                    parts.append(" ".join(str(x) for x in row if x is not None))
            wb_s.close()
            extracted = "\n".join(parts)
        elif fp.suffix.lower() == ".pdf" and is_english_dir:
            r_pdf = PdfReader(str(fp))
            pg_texts = [(pg.extract_text() or "").strip() for pg in r_pdf.pages]
            if not pg_texts[0] or len(pg_texts[0]) < 150:
                issues.append(f"Cover page (Page 1) of {rel} has missing/short text ({len(pg_texts[0])} chars)")
            extracted = "\n".join(pg_texts)
        else:
            continue

        # PII check (never log matched name!)
        for nm in pii_names:
            if nm in extracted:
                pii_hits += 1
                issues.append(f"PII match detected in {rel} (REDACTED)")
                break

        # Quarantine, Pure-English, Placeholder, and WP-code checks on 01_Manuscript & 03_Supplementary_Files
        if is_english_dir:
            for qt in quarantine_tokens:
                if qt.lower() in extracted.lower():
                    quarantine_hits.append((str(rel), qt))
                    issues.append(f"Quarantine token '{qt}' in {rel}")
            if re.search(r"[\u4e00-\u9fff]", extracted):
                cn_in_english_hits.append(str(rel))
                issues.append(f"Unexpected Chinese characters in English file {rel}")
            if "AUTHOR TO FILL" in extracted:
                placeholder_hits.append(str(rel))
                issues.append(f"Unfilled [AUTHOR TO FILL] placeholder in {rel}")
            wp_m = re.findall(r"\bWP\d+[A-Z]?\b", extracted)
            if wp_m:
                wp_code_hits.append((str(rel), sorted(set(wp_m))))
                issues.append(f"Internal WP task code(s) {sorted(set(wp_m))} found in {rel}")

    log_step(f"  [CHECK 7] Zero-PII scan ({len(pii_names)} real identifiers checked in memory): {pii_hits} hits -> {'PASS' if pii_hits == 0 else 'FAIL'}")
    log_step(f"  [CHECK 8] Zero-Quarantine scan on English submission files: {len(quarantine_hits)} hits -> {'PASS' if not quarantine_hits else 'FAIL'}")
    log_step(f"  [CHECK 9] Pure-English check on 01_Manuscript & 03_Supplementary_Files: {len(cn_in_english_hits)} hits -> {'PASS' if not cn_in_english_hits else 'FAIL'}")
    log_step(f"  [CHECK 10] Zero [AUTHOR TO FILL] placeholders in English submission files: {len(placeholder_hits)} hits -> {'PASS' if not placeholder_hits else 'FAIL'}")
    log_step(f"  [CHECK 11] Zero internal 'WP*' task codes across 01_Manuscript & 03_Supplementary_Files (incl. PDFs/XLSX): {len(wp_code_hits)} hits -> {'PASS' if not wp_code_hits else 'FAIL'}")

    # Inventory summary
    log_step("\n=== FINAL SUBMISSION FOLDER INVENTORY (G:\\AML-CARS1\\Manuscript new\\) ===")
    total_files = 0
    for fp in sorted(SUB_ROOT.rglob("*")):
        if fp.is_file():
            total_files += 1
            sz = fp.stat().st_size
            sz_str = f"{sz/1e6:.2f} MB" if sz >= 1e6 else f"{sz/1024:.1f} KB"
            print(f"  {str(fp.relative_to(SUB_ROOT)):68s} | {sz_str:>9s}")
    log_step(f"Total submission files: {total_files} | Verification issues: {len(issues)}")
    if issues:
        for it in issues:
            print("  [ISSUE]", it)
        sys.exit(1)
    else:
        log_step("ALL AUTOMATED CHECKS PASSED 100%!")


if __name__ == "__main__":
    if "--refresh-docs" in sys.argv:
        build_manuscript_docx()
        build_cover_letter_docx()
        run_verification_suite()
    elif "--refresh-pdfs" in sys.argv:
        build_additional_file_1_supp_figs()
        build_additional_file_2_uncropped_wb()
        run_verification_suite()
    elif "--fast-refresh" in sys.argv:
        build_manuscript_docx()
        build_additional_file_2_uncropped_wb()
        run_verification_suite()
    else:
        build_manuscript_docx()
        build_cover_letter_docx()
        build_table1()
        build_main_figures()
        build_additional_file_1_supp_figs()
        build_additional_file_2_uncropped_wb()
        build_additional_file_3_supp_tables()
        run_verification_suite()
