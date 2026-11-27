"""Stream-extract compact gene subsets (~450 biologically curated genes) from
TARGET ZeroStart (17,563 genes), BEAT Mech2026 (22,842 genes), and GSE17855
(GPL570 full series matrix) using line-by-line gzip streaming so peak RAM stays
under ~300 MB and concurrent workloads are unaffected.
All outputs saved strictly under results/antigravity_analysis/tables/cache/.
"""
from utils_common import *
import gzip
import re

CACHE_DIR = TABLES / "cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)


def load_vangalen_markers():
    """Parse vanGalen_TableS3.xlsx top-30 tumor-derived signatures for 6 cell types."""
    xl_path = ZEROSTART / "01_raw" / "BEAT" / "vanGalen_TableS3.xlsx"
    raw = pd.read_excel(xl_path, sheet_name=0, header=None)
    # Row 1 has sub-headers: col 5 is Tumor-derived combined GMP-like;
    # cols 7..12 are HSC-like, Progenitor-like, GMP-like (see combined), Promono-like, Monocyte-like, cDC-like
    col_map = {
        "HSC-like": 7,
        "Progenitor-like": 8,
        "GMP-like": 5,
        "Promono-like": 10,
        "Monocyte-like": 11,
        "cDC-like": 12,
    }
    markers = {}
    for name, cidx in col_map.items():
        genes = raw.iloc[2:32, cidx].dropna().astype(str).str.strip().tolist()
        genes = [g for g in genes if g and g.lower() not in ("nan", "see", "combined", "signature")]
        markers[name] = genes
    return markers


def build_curated_gene_set(vg_markers):
    """Assemble ~450 genes covering all WP1-WP4 biological hypotheses."""
    genes = set()
    # 1. Upstream 74-gene panel
    p74 = json.loads((MECH2026 / "metadata" / "TARGET_frozen_extraction_genes.json").read_text(encoding="utf-8"))
    genes.update(p74)
    # 2. All 21 AARS (20 cytosolic + CARS2) + mitochondrial AARS controls
    genes.update(ALL_AARS_21)
    genes.update(["AARS2", "DARS2", "EARS2", "FARS2", "GARS1", "HARS2", "IARS2", "KARS1",
                  "LARS2", "MARS2", "NARS2", "PARS2", "RARS2", "SARS2", "TARS2", "VARS2", "WARS2", "YARS2"])
    # 3. All panels in utils_common
    for gs in PANELS.values():
        genes.update(gs)
    # 4. All van Galen 6-lineage markers
    for gs in vg_markers.values():
        genes.update(gs)
    # 5. Extended non-canonical, persulfide, selenoprotein, iron/ferroptosis, AMPK/mTOR,
    #    MYC/ribosome, apoptosis/Venetoclax, FLT3/signaling, one-carbon/amino acid genes
    extra = [
        # Persulfide / sulfur respiration / H2S / cysteine metabolism
        "MPST", "SQOR", "SQRDL", "ETHE1", "TST", "SUOX", "CDO1", "CSAD", "GOT1", "GOT2",
        "CBS", "CTH", "SLC7A11", "SLC3A2", "SLC1A4", "SLC1A5", "SLC38A1", "SLC38A2", "SLC7A5",
        # Selenocysteine biosynthesis & selenoproteins
        "SEPHS2", "PSTK", "SEPSECS", "EEFSEC", "SECISBP2", "TXNRD1", "TXNRD2", "SELENOP",
        "SELENOS", "SELENOK", "SELENOT", "SELENOW", "MSRB1", "GPX1", "GPX4",
        # Ferroptosis / lipid / iron / antioxidant defenses
        "AIFM2", "FSP1", "GCH1", "QDPR", "PTS", "SPR", "DHODH", "COQ2", "COQ4", "PDSS1", "PDSS2",
        "POR", "CYB5R1", "ACSL4", "ACSL3", "LPCAT3", "ALOX5", "ALOX12", "ALOX15", "FADS1", "FADS2",
        "SCD", "NFE2L2", "KEAP1", "HMOX1", "NQO1", "SRXN1", "GCLC", "GCLM", "GSS", "GSR", "G6PD", "PGD", "IDH1", "IDH2", "ME1",
        "TFRC", "FTH1", "FTL", "NCOA4", "SLC40A1", "SLC11A2", "STEAP3", "IREB2", "CISD1", "CISD2",
        # Serine / 1C / glutamine / TCA anaplerosis
        "PHGDH", "PSAT1", "PSPH", "SHMT1", "SHMT2", "MTHFD1", "MTHFD1L", "MTHFD2", "MTHFD2L",
        "ALDH1L1", "ALDH1L2", "GLS", "GLS2", "GLUD1", "GPT2", "BCAT1", "BCAT2", "ASNS",
        # ISR / UPR / ER stress / ATF4 / GCN2 / PERK
        "ATF4", "EIF2AK4", "EIF2AK3", "EIF2AK1", "EIF2AK2", "EIF2S1", "ERN1", "XBP1", "ATF6",
        "DDIT3", "TRIB3", "CHAC1", "PPP1R15A", "PPP1R15B", "SESN2", "ATF3", "CEBPB", "CEBPG",
        # AMPK / CaMKK2 / mTOR / Autophagy / Lysosome
        "CAMKK2", "STK11", "PRKAA1", "PRKAA2", "PRKAB1", "PRKAB2", "PRKAG1", "PRKAG2",
        "MTOR", "RPTOR", "RICTOR", "DEPTOR", "TSC1", "TSC2", "RPS6KB1", "EIF4EBP1",
        "ULK1", "BECN1", "ATG5", "ATG7", "ATG12", "MAP1LC3B", "SQSTM1", "TFEB", "LAMP1", "LAMP2", "ATP6V1E1",
        # Ribosome / MYC / LSC / AML biology / Drug targets
        "MYC", "MAX", "EIF4E", "EIF4A1", "NPM1", "FBL", "NOP56", "BOP1",
        "BCL2", "MCL1", "BCL2L1", "BCL2A1", "BAX", "BAK1", "PMAIP1", "BBC3", "BID", "BIM", "BCL2L11",
        "FLT3", "KIT", "CSF1R", "AXL", "SYK", "BTK", "JAK2", "STAT5A", "STAT5B", "STAT3",
        "MECOM", "HOXA9", "HOXA10", "MEIS1", "KMT2A", "MLLT3", "CD34", "CD38", "CD14", "CD33", "CD68", "LYZ", "MPO", "ELANE",
        "RPL7", "RPL11", "RPL13A", "RPLP0", "RPS3", "RPS6", "MRPL12", "MRPS12", "MRPL3", "MRPS2",
    ]
    genes.update(extra)
    # Include historical aliases so we never miss a gene in older annotations
    aliases = set(AARS_OLD_TO_NEW.keys()) | {"FSP1", "SQRDL", "CARS", "MARS", "HARS", "EPRS", "SARS", "GARS", "WARS", "YARS", "AARS"}
    return genes, genes | aliases


def stream_extract_tsv_gz(path, wanted_with_aliases, out_path):
    """Stream line-by-line from a gene x sample gzipped TSV, keeping only wanted genes."""
    rows = []
    header = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\r\n").split("\t")
        for line in f:
            tab = line.find("\t")
            if tab <= 0:
                continue
            g = line[:tab].strip().strip('"')
            if g in wanted_with_aliases:
                parts = line.rstrip("\r\n").split("\t")
                parts[0] = g
                rows.append(parts)
    df = pd.DataFrame(rows, columns=header)
    gene_col = header[0]
    df = df.set_index(gene_col)
    df = df.apply(pd.to_numeric, errors="coerce")
    df = harmonize_gene_index(df)
    # Fix SQRDL -> SQOR alias if present
    if "SQRDL" in df.index and "SQOR" not in df.index:
        df = df.rename(index={"SQRDL": "SQOR"})
    df.index.name = "gene"
    df.to_csv(out_path, sep="\t", compression="gzip")
    return df.shape


def extract_gse17855_full(wanted_with_aliases, out_path):
    """Stream-extract curated genes from local GSE17855_series_matrix.txt.gz + GPL570.annot.gz.
    For multi-probe genes, selects the single probe with highest variance across samples
    (standard Affymetrix collapse) after logging/checking scale.
    """
    annot_path = MECH2026 / "review" / "geo_audit" / "inputs" / "GPL570.annot.gz"
    mat_path = MECH2026 / "review" / "geo_audit" / "inputs" / "GSE17855_series_matrix.txt.gz"

    # 1. Parse GPL570 probe -> single unambiguous gene symbol map
    probe_to_gene = {}
    in_table = False
    id_col, sym_col = None, None
    with gzip.open(annot_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                hdr = f.readline().rstrip("\r\n").split("\t")
                id_col = hdr.index("ID")
                sym_col = hdr.index("Gene symbol")
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(id_col, sym_col):
                continue
            pid = parts[id_col].strip()
            sym_raw = parts[sym_col].strip()
            if not sym_raw or "///" in sym_raw:
                continue
            sym = AARS_OLD_TO_NEW.get(sym_raw, "SQOR" if sym_raw == "SQRDL" else ("AIFM2" if sym_raw == "FSP1" else sym_raw))
            if sym in wanted_with_aliases or sym_raw in wanted_with_aliases:
                probe_to_gene[pid] = sym

    log_step(f"GPL570 matched {len(probe_to_gene)} unambiguous probes for curated gene set")

    # 2. Stream GSE17855 series matrix keeping only matched probes
    in_mat = False
    header = None
    probe_rows = []
    probe_genes = []
    with gzip.open(mat_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_mat = True
                header = [x.strip().strip('"') for x in f.readline().rstrip("\r\n").split("\t")]
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if not in_mat:
                continue
            tab = line.find("\t")
            if tab <= 0:
                continue
            pid = line[:tab].strip().strip('"')
            if pid in probe_to_gene:
                parts = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")]
                probe_rows.append(parts[1:])
                probe_genes.append(probe_to_gene[pid])

    df_p = pd.DataFrame(probe_rows, columns=header[1:]).apply(pd.to_numeric, errors="coerce")
    df_p["gene"] = probe_genes
    # Check if values are already log2-scaled (GSE17855 is RMA log2)
    vals = df_p.drop(columns=["gene"]).values
    q99 = np.nanpercentile(vals, 99)
    log_step(f"GSE17855 raw matrix q99={q99:.2f} (already log2 if <30)")
    if q99 > 30:
        num_cols = [c for c in df_p.columns if c != "gene"]
        df_p[num_cols] = np.log2(np.maximum(df_p[num_cols], 0.0) + 1.0)

    # Collapse probes per gene: pick probe with highest variance across samples
    num_cols = [c for c in df_p.columns if c != "gene"]
    df_p["_var_"] = df_p[num_cols].var(axis=1, skipna=True)
    df_best = df_p.sort_values("_var_", ascending=False).drop_duplicates(subset=["gene"], keep="first")
    df_best = df_best.drop(columns=["_var_"]).set_index("gene")
    df_best.index.name = "gene"
    df_best.to_csv(out_path, sep="\t", compression="gzip")
    return df_best.shape


def main():
    set_polite_priority()
    t0 = time.time()
    log_step("Building compact curated gene caches (streaming, low RAM)")

    vg = load_vangalen_markers()
    (CACHE_DIR / "vangalen_6lineage_markers.json").write_text(json.dumps(vg, indent=2), encoding="utf-8")
    wanted, wanted_aliases = build_curated_gene_set(vg)
    log_step(f"Curated gene set size: {len(wanted)} canonical ({len(wanted_aliases)} with aliases)")

    # 1. TARGET ZeroStart (17,563 x 1,116)
    sh_t = stream_extract_tsv_gz(
        ZEROSTART / "03_processed" / "TARGET" / "expression_symbols.tsv.gz",
        wanted_aliases,
        CACHE_DIR / "TARGET_ZeroStart_curated_expr.tsv.gz",
    )
    log_step(f"Extracted TARGET ZeroStart cache: shape={sh_t}")
    gc.collect()

    # 2. BEAT Mech2026 (22,842 x 286)
    sh_b = stream_extract_tsv_gz(
        MECH2026 / "processed" / "BEAT" / "expression.tsv.gz",
        wanted_aliases,
        CACHE_DIR / "BEAT_Mech2026_curated_expr.tsv.gz",
    )
    log_step(f"Extracted BEAT Mech2026 cache: shape={sh_b}")
    gc.collect()

    # 3. GSE17855 full GPL570 (237 samples)
    sh_g = extract_gse17855_full(
        wanted_aliases,
        CACHE_DIR / "GSE17855_full_curated_expr.tsv.gz",
    )
    log_step(f"Extracted GSE17855 full cache: shape={sh_g}")
    gc.collect()

    # Sanity-check GSE17855 CARS1 correlation with upstream 71-gene prepared file
    g_new = pd.read_csv(CACHE_DIR / "GSE17855_full_curated_expr.tsv.gz", sep="\t", index_col=0)
    g_old = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE17855_required_gene_expression.tsv.gz",
                        sep="\t", index_col=0)
    common_s = sorted(set(g_new.columns) & set(g_old.columns))
    for check_g in ["CARS1", "PSAT1", "POR", "MTHFD2", "AIFM2"]:
        if check_g in g_new.index and check_g in g_old.index:
            r = np.corrcoef(g_new.loc[check_g, common_s], g_old.loc[check_g, common_s])[0, 1]
            log_step(f"  GSE17855 cache vs upstream check [{check_g}]: r={r:.4f} (N={len(common_s)})")

    log_step(f"Cache build complete in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
