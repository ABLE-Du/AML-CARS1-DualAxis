"""Fast WP8 multi-omics & pharmacology data fetcher (cBioPortal CCLE 2019 + Sanger CMP + GDSC1/GDSC2 + local DepMap check).
Strictly read-only on upstream project directories; caches ONLY inside results/antigravity_analysis/tables/cache/.
"""
import os, sys, io, json, gzip, zipfile, time, urllib.request
sys.path.insert(0, r"G:\AML-CARS1\results\antigravity_analysis\scripts")
from utils_common import set_polite_priority, log_step, ROOT, TABLES
set_polite_priority()

import pandas as pd

CACHE = TABLES / "cache"
CACHE.mkdir(parents=True, exist_ok=True)


def check_local_depmap():
    log_step("Scanning workspace (read-only) for any pre-existing DepMap / Chronos / CCLE / PRISM / GDSC files...")
    hits = []
    for base in [ROOT / "CARS1_AML_ZeroStart", ROOT / "runs"]:
        if not base.exists():
            continue
        for dp, dns, fns in os.walk(base):
            # skip .venv or huge git dirs
            dns[:] = [d for d in dns if d not in (".venv", ".git", "__pycache__", "node_modules")]
            for fn in fns:
                low = fn.lower()
                if any(k in low for k in ["depmap", "chronos", "crispr", "ccle", "prism", "gdsc", "achilles", "cell_line", "cellline"]):
                    p = os.path.join(dp, fn)
                    hits.append((p, os.path.getsize(p) / 1e6))
    for p, mb in sorted(hits)[:40]:
        print(f"  LOCAL: {mb:7.2f} MB | {p}")
    log_step(f"Found {len(hits)} local DepMap/CCLE/CRISPR-named files.")


def download_file(url, dest):
    if dest.exists() and dest.stat().st_size > 1000:
        log_step(f"Cached: {dest.name} ({dest.stat().st_size/1e6:.2f} MB)")
        return dest
    log_step(f"Downloading {dest.name} from {url} ...")
    t0 = time.time()
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=180) as r, open(tmp, "wb") as out:
        tot = 0
        while True:
            buf = r.read(1024 * 256)
            if not buf:
                break
            out.write(buf)
            tot += len(buf)
    os.replace(tmp, dest)
    dt = max(0.1, time.time() - t0)
    log_step(f"  Done {dest.name}: {tot/1e6:.2f} MB in {dt:.1f}s ({tot/1024/dt:.0f} KB/s)")
    return dest


def cbio_json(path, payload=None):
    url = f"https://www.cbioportal.org/api{path}"
    headers = {"Accept": "application/json", "User-Agent": "Mozilla/5.0"}
    data = None
    if payload is not None:
        data = json.dumps(payload).encode("utf-8")
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers)
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode("utf-8"))


def fetch_cbioportal_ccle_aml():
    f_samp = CACHE / "ccle2019_aml_samples.tsv"
    f_mrna = CACHE / "ccle2019_aml_mrna.tsv"
    f_prot = CACHE / "ccle2019_aml_protein_ms.tsv"
    f_drug = CACHE / "ccle2019_aml_drug_auc.tsv"

    if f_samp.exists() and f_mrna.exists() and f_prot.exists() and f_drug.exists():
        log_step("All 4 cBioPortal CCLE 2019 AML tables already cached!")
        return

    log_step("Querying cBioPortal ccle_broad_2019 clinical sample metadata...")
    # Fetch sample clinical data
    clin = cbio_json("/studies/ccle_broad_2019/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY")
    dfc = pd.DataFrame(clin)
    piv = dfc.pivot_table(index="sampleId", columns="clinicalAttributeId", values="value", aggfunc="first").reset_index()
    log_step(f"  Total CCLE 2019 samples: {len(piv)}; columns={list(piv.columns)[:12]}")
    # Identify AML / Acute Myeloid Leukemia samples (+ key hematologic references like K562 flagged)
    text_cols = [c for c in ["CANCER_TYPE", "CANCER_TYPE_DETAILED", "ONCOTREE_CODE", "SAMPLE_CLASS", "TISSUE"] if c in piv.columns]
    comb = piv[text_cols].fillna("").astype(str).agg(" | ".join, axis=1).str.lower()
    sid_u = piv["sampleId"].astype(str).str.upper()
    is_aml = comb.str.contains("acute myeloid|aml|promyelocytic|erythroleukemia|megakaryoblastic|monocytic leukemia")
    # Also ensure our known AML cell lines from DepMap 24Q4 list are included!
    df_dep = pd.read_csv(CACHE / "depmap24q4_aml_models.tsv", sep="\t")
    dep_clean = set(df_dep["clean_name"].astype(str))
    piv["clean_name"] = piv["sampleId"].str.split("_").str[0].map(lambda s: "".join(c for c in str(s).upper() if c.isalnum()))
    keep = is_aml | piv["clean_name"].isin(dep_clean)
    aml_s = piv[keep].copy()
    aml_s["is_core_AML_ccle"] = is_aml[keep].astype(int)
    aml_s.to_csv(f_samp, sep="\t", index=False)
    sample_ids = aml_s["sampleId"].tolist()
    log_step(f"  Saved {len(sample_ids)} CCLE AML samples ({int(aml_s['is_core_AML_ccle'].sum())} core AML).")

    # Resolve target gene Entrez IDs via cBioPortal /genes/fetch
    target_genes = sorted({
        "CARS1", "CARS", "CARS2", "AARS1", "AARS", "DARS1", "DARS", "EPRS1", "EPRS",
        "FARSA", "FARSB", "GARS1", "GARS", "HARS1", "HARS", "IARS1", "IARS",
        "KARS1", "KARS", "LARS1", "LARS", "MARS1", "MARS", "NARS1", "NARS",
        "QARS1", "QARS", "RARS1", "RARS", "SARS1", "SARS", "TARS1", "TARS",
        "VARS1", "VARS", "WARS1", "WARS", "YARS1", "YARS",
        "AIFM2", "GPX4", "SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "CBS", "CTH", "MAT2A",
        "POR", "CYB5R1", "ACSL4", "LPCAT3", "TFRC", "FTH1", "FTL", "NCOA4", "HMOX1", "DHODH",
        "GCH1", "NFE2L2", "KEAP1", "SQSTM1", "NQO1", "TXNRD1", "TXN", "CHAC1", "ABCB1",
        "ATF4", "DDIT3", "ASNS", "TRIB3", "EIF2AK4", "PSAT1", "PHGDH", "PSPH", "SHMT1", "SHMT2",
        "MTHFD2", "MTHFD1", "SLC1A5", "SLC1A4", "GOT1", "GOT2", "GLS",
        "BCL2", "BCL2A1", "MCL1", "BCL2L1", "BCL2L11", "BAX", "BAK1", "PMAIP1", "BBC3",
        "MEN1", "KMT2A", "DOT1L", "MEIS1", "HOXA9", "HOXA10", "MYC", "FLT3", "NPM1", "ASXL1",
        "HDAC1", "HDAC2", "HDAC3", "HDAC6", "BRD4", "EP300", "MTOR", "PIK3CA", "PIK3CD", "AKT1", "CDK9",
        "CD14", "CD33", "CD34", "KIT", "LYZ", "S100A8", "S100A9", "MPO", "ELANE", "AZU1", "CD36", "ITGAM",
    })
    ginfo = cbio_json("/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", payload=target_genes)
    entrez_to_hugo = {int(g["entrezGeneId"]): g["hugoGeneSymbol"] for g in ginfo if "entrezGeneId" in g}
    entrez_ids = sorted(entrez_to_hugo.keys())
    log_step(f"  Resolved {len(entrez_ids)} Entrez gene IDs from cBioPortal.")

    # Fetch mRNA RNA-seq (RPKM)
    log_step("Fetching cBioPortal ccle_broad_2019_rna_seq_mrna ...")
    mrna_raw = cbio_json(
        "/molecular-profiles/ccle_broad_2019_rna_seq_mrna/molecular-data/fetch",
        payload={"sampleIds": sample_ids, "entrezGeneIds": entrez_ids}
    )
    dfm = pd.DataFrame(mrna_raw)
    if len(dfm):
        dfm["gene"] = dfm["entrezGeneId"].map(entrez_to_hugo)
        piv_m = dfm.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
        piv_m.to_csv(f_mrna, sep="\t")
        log_step(f"  Saved CCLE mRNA: {piv_m.shape}")

    # Fetch Mass-Spec Proteomics (ccle_broad_2019_protein_quantification)
    log_step("Fetching cBioPortal ccle_broad_2019_protein_quantification (TMT Mass-Spec Proteomics)...")
    prot_raw = cbio_json(
        "/molecular-profiles/ccle_broad_2019_protein_quantification/molecular-data/fetch",
        payload={"sampleIds": sample_ids, "entrezGeneIds": entrez_ids}
    )
    dfp = pd.DataFrame(prot_raw)
    if len(dfp):
        dfp["gene"] = dfp["entrezGeneId"].map(entrez_to_hugo)
        piv_p = dfp.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
        piv_p.to_csv(f_prot, sep="\t")
        log_step(f"  Saved CCLE Mass-Spec Proteomics: {piv_p.shape}")
    else:
        log_step("  WARN: Empty protein quantification response; trying zscores profile...")
        prot_raw = cbio_json(
            "/molecular-profiles/ccle_broad_2019_protein_quantification_zscores/molecular-data/fetch",
            payload={"sampleIds": sample_ids, "entrezGeneIds": entrez_ids}
        )
        dfp = pd.DataFrame(prot_raw)
        if len(dfp):
            dfp["gene"] = dfp["entrezGeneId"].map(entrez_to_hugo)
            piv_p = dfp.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
            piv_p.to_csv(f_prot, sep="\t")
            log_step(f"  Saved CCLE Proteomics z-scores: {piv_p.shape}")

    # Fetch CCLE Drug Treatment AUC (generic assay!)
    log_step("Fetching cBioPortal ccle_broad_2019_CCLE_drug_treatment_AUC ...")
    try:
        drugs_meta = cbio_json("/generic_assay_data/ccle_broad_2019_CCLE_drug_treatment_AUC/fetch", payload={"sampleIds": sample_ids})
        dfd = pd.DataFrame(drugs_meta)
        if len(dfd):
            dfd.to_csv(f_drug, sep="\t", index=False)
            log_step(f"  Saved CCLE Drug AUC: {dfd.shape}, unique drugs={dfd['stableId'].nunique() if 'stableId' in dfd.columns else 'NA'}")
    except Exception as e:
        log_step(f"  Note: CCLE drug generic assay endpoint err: {e}")


def inspect_gdsc2_and_sanger():
    # Download small Sanger CMP files + GDSC1 (29 MB)
    download_file("https://cog.sanger.ac.uk/cmp/download/fusions_latest.csv.gz", CACHE / "sanger_cmp_fusions_latest.csv.gz")
    download_file("https://cog.sanger.ac.uk/cmp/download/binaryDepScores.tsv.zip", CACHE / "sanger_cmp_binaryDepScores.tsv.zip")
    download_file("https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC1_fitted_dose_response_27Oct23.xlsx", CACHE / "GDSC1_fitted_dose_response_27Oct23.xlsx")

    # Quick summary of GDSC2 AML overlap
    df2 = pd.read_excel(CACHE / "GDSC2_fitted_dose_response_27Oct23.xlsx", usecols=["CELL_LINE_NAME", "SANGER_MODEL_ID", "TCGA_DESC", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME", "LN_IC50", "AUC"])
    aml2 = df2[df2["TCGA_DESC"].astype(str).str.upper().isin(["LAML", "AML"]) | df2["CELL_LINE_NAME"].astype(str).str.upper().str.replace("-", "").isin(["THP1", "NOMO1", "MOLM13", "MOLM14", "MV411", "ML2", "SHI1", "KASUMI1", "SKNO1", "ME1", "NB4", "TF1", "HL60", "U937", "OCIAML2", "OCIAML3", "KG1", "HEL", "MONOMAC6"])]
    log_step(f"GDSC2 AML subset: {len(aml2)} rows, {aml2['CELL_LINE_NAME'].nunique()} cell lines, {aml2['DRUG_NAME'].nunique()} unique drugs!")
    focus_hits = sorted(set(d for d in aml2["DRUG_NAME"].dropna().unique() if any(k in str(d).lower() for k in ["veneto", "navito", "vorino", "panob", "entino", "belin", "dactol", "pictil", "alpel", "dinaci", "cytar", "dauno", "doxor", "epirub", "bortez", "jq1", "erast", "rsl", "soraf", "quizart", "azacit", "decit", "at75", "at-75", "mcl", "azd5991", "s63845", "nutlin", "mk-2206", "taselisib", "otx"])))
    print("  GDSC2 focus drugs in AML:", focus_hits)

    # Check binaryDepScores.tsv.zip structure
    with zipfile.ZipFile(CACHE / "sanger_cmp_binaryDepScores.tsv.zip") as zf:
        print("  binaryDepScores zip members:", zf.namelist())
        with zf.open(zf.namelist()[0]) as fh:
            hdr = fh.readline().decode("utf-8", errors="ignore").strip().split("\t")
            print(f"  binaryDepScores cols ({len(hdr)}):", hdr[:10])


if __name__ == "__main__":
    check_local_depmap()
    fetch_cbioportal_ccle_aml()
    inspect_gdsc2_and_sanger()
    log_step("=== Fast WP8 fetch complete! ===")
