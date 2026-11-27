"""WP0: Patient-identity alias audit across TARGET datasets & cohort summary.
Strictly read-only on upstream files; writes only to results/antigravity_analysis/tables/.
"""
from utils_common import *
import pandas as pd
import numpy as np


def main():
    set_polite_priority()
    t0 = time.time()
    log_step("WP0 starting: TARGET alias deduplication & cohort inventory audit")

    ver_map, unver_map, alias_df = load_verified_aliases()
    all_alias_map = {**ver_map, **unver_map}

    # 1. Audit TARGET ZeroStart (N=1116)
    tz = pd.read_csv(ZEROSTART / "03_processed" / "TARGET" / "samples.tsv", sep="\t", dtype=str)
    tz["canonical_verified"] = canonicalize_target_patient(tz["patient"], ver_map)
    tz["canonical_all22"] = canonicalize_target_patient(tz["patient"], all_alias_map)
    tz["suffix"] = tz["patient"].str.split("-").str[-1]

    # 2. Audit TARGET Mech2026 overlay (N=1810) and full samples (N=2280)
    tm = pd.read_csv(MECH2026 / "processed" / "TARGET" / "samples.tsv", sep="\t", dtype=str)
    tm["canonical_verified"] = canonicalize_target_patient(tm["patient"], ver_map)
    tm["canonical_all22"] = canonicalize_target_patient(tm["patient"], all_alias_map)
    tm["suffix"] = tm["patient"].str.split("-").str[-1]

    ov = pd.read_csv(MECH2026 / "review" / "target_audit" / "TARGET_mechanism_eligibility_overlay.tsv",
                     sep="\t", dtype=str)
    ov["canonical_verified"] = canonicalize_target_patient(ov["patient"], ver_map)
    ov["canonical_all22"] = canonicalize_target_patient(ov["patient"], all_alias_map)
    ov["suffix"] = ov["patient"].str.split("-").str[-1]

    # 3. Inspect every suffix duplicate across ZeroStart and Mech2026 overlay
    dup_rows = []
    for ds_name, df in [
        ("ZeroStart_TARGET_1116", tz),
        ("Mech2026_TARGET_overlay_1810", ov),
        ("Mech2026_TARGET_primaryBM_182", ov[ov["mechanism_primary_BM_eligible"] == "True"]),
        ("Mech2026_TARGET_ext_237", ov[ov["mechanism_eligible_cohort_supported"] == "True"]),
    ]:
        suf_counts = df["suffix"].value_counts()
        dup_sufs = suf_counts[suf_counts > 1].index.tolist()
        ver_dups = df["canonical_verified"].duplicated(keep=False).sum()
        all22_dups = df["canonical_all22"].duplicated(keep=False).sum()
        for suf in sorted(dup_sufs):
            sub = df[df["suffix"] == suf]
            pats = sorted(sub["patient"].unique())
            samps = sorted(sub["sample"].unique()) if "sample" in sub.columns else sorted(sub["expression_column"].unique())
            ver_status = "verified_alias" if any(p in ver_map for p in pats) else (
                "unverified_alias_candidate" if any(p in unver_map for p in pats) else "unlisted_cross_prefix"
            )
            dup_rows.append({
                "dataset": ds_name,
                "suffix": suf,
                "n_rows": len(sub),
                "patients": "|".join(pats),
                "samples": "|".join(samps),
                "protocols": "|".join(sorted(sub["Protocol"].dropna().unique())) if "Protocol" in sub.columns else "",
                "qualification_tiers": "|".join(sorted(sub["qualification_tier"].dropna().unique())) if "qualification_tier" in sub.columns else "",
                "alias_status": ver_status,
            })
        log_step(f"{ds_name}: rows={len(df)}, unique_patient_str={df['patient'].nunique()}, "
                 f"suffix_dup_groups={len(dup_sufs)}, verified_dup_rows={ver_dups}, all22_dup_rows={all22_dups}")

    dup_df = pd.DataFrame(dup_rows)
    save_tsv(dup_df, TABLES / "WP0_target_alias_duplicates_detail.tsv")

    # 4. Build clean deduplicated patient-level summary ledger across all cohorts
    bs = pd.read_csv(MECH2026 / "processed" / "BEAT" / "samples.tsv", sep="\t", dtype=str)
    bs_z = pd.read_csv(ZEROSTART / "03_processed" / "BEAT" / "samples.tsv", sep="\t", dtype=str)
    g17 = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE17855_sample_manifest.tsv", sep="\t", dtype=str)
    sc_m = pd.read_csv(MECH2026 / "review" / "geo_audit" / "prepared" / "GSE235063_pseudobulk_manifest.tsv", sep="\t", dtype=str)

    # Check if Mech2026 TARGET_candidates (N=1704 analyzed) actually contains verified alias duplicates!
    tc_at = pd.read_csv(MECH2026 / "results" / "TARGET_candidates" / "analysis_table.tsv", sep="\t", dtype=str)
    tc_at["canonical_verified"] = canonicalize_target_patient(tc_at["patient"], ver_map)
    tc_at["suffix"] = tc_at["patient"].str.split("-").str[-1]
    tc_ver_dup_groups = tc_at[tc_at["canonical_verified"].duplicated(keep=False)]["canonical_verified"].nunique()
    tc_suf_dup_groups = tc_at[tc_at["suffix"].duplicated(keep=False)]["suffix"].nunique()

    tp_at = pd.read_csv(MECH2026 / "results" / "TARGET" / "analysis_table.tsv", sep="\t", dtype=str)
    tp_at["canonical_verified"] = canonicalize_target_patient(tp_at["patient"], ver_map)
    tp_at["suffix"] = tp_at["patient"].str.split("-").str[-1]
    tp_ver_dup_groups = tp_at[tp_at["canonical_verified"].duplicated(keep=False)]["canonical_verified"].nunique()
    tp_suf_dup_groups = tp_at[tp_at["suffix"].duplicated(keep=False)]["suffix"].nunique()

    ledger = pd.DataFrame([
        {
            "cohort": "TARGET_ZeroStart_full_transcriptome",
            "n_rows": len(tz),
            "n_genes": 17563,
            "unique_patient_raw": tz["patient"].nunique(),
            "unique_patient_verified_dedup": tz["canonical_verified"].nunique(),
            "verified_alias_dup_groups": int(tz["canonical_verified"].duplicated(keep=False).sum() // 2),
            "suffix_dup_groups": int(tz["suffix"].value_counts().gt(1).sum()),
            "note": "Full transcriptome (17,563 genes); 117 overlap primary BM 182, 159 overlap ext 237",
        },
        {
            "cohort": "TARGET_Mech2026_primaryBM",
            "n_rows": len(tp_at),
            "n_genes": 74,
            "unique_patient_raw": tp_at["patient"].nunique(),
            "unique_patient_verified_dedup": tp_at["canonical_verified"].nunique(),
            "verified_alias_dup_groups": int(tp_ver_dup_groups),
            "suffix_dup_groups": int(tp_suf_dup_groups),
            "note": "Cohort-supported untreated de novo non-APL non-MLDS BM primary",
        },
        {
            "cohort": "TARGET_Mech2026_candidates",
            "n_rows": len(tc_at),
            "n_genes": 74,
            "unique_patient_raw": tc_at["patient"].nunique(),
            "unique_patient_verified_dedup": tc_at["canonical_verified"].nunique(),
            "verified_alias_dup_groups": int(tc_ver_dup_groups),
            "suffix_dup_groups": int(tc_suf_dup_groups),
            "note": "Expanded diagnosis-labelled pediatric candidates (<18y, non-APL)",
        },
        {
            "cohort": "BEAT_Mech2026_adult",
            "n_rows": len(bs),
            "n_genes": 22842,
            "unique_patient_raw": bs["patient"].nunique() if "patient" in bs.columns else bs["patientId"].nunique(),
            "unique_patient_verified_dedup": bs["patient"].nunique() if "patient" in bs.columns else bs["patientId"].nunique(),
            "verified_alias_dup_groups": 0,
            "suffix_dup_groups": 0,
            "note": "Full transcriptome + 6 van Galen scores + 166 ex vivo drugs",
        },
        {
            "cohort": "BEAT_ZeroStart_adult",
            "n_rows": len(bs_z),
            "n_genes": 22842,
            "unique_patient_raw": bs_z["patient"].nunique() if "patient" in bs_z.columns else bs_z["patientId"].nunique(),
            "unique_patient_verified_dedup": bs_z["patient"].nunique() if "patient" in bs_z.columns else bs_z["patientId"].nunique(),
            "verified_alias_dup_groups": 0,
            "suffix_dup_groups": 0,
            "note": "Full transcriptome N=302 adult de novo",
        },
        {
            "cohort": "GSE17855_pediatric_GPL570",
            "n_rows": int((g17["association_included"] == "True").sum()),
            "n_genes": 71,
            "unique_patient_raw": g17.loc[g17["association_included"] == "True", "patient"].nunique(),
            "unique_patient_verified_dedup": g17.loc[g17["association_included"] == "True", "patient"].nunique(),
            "verified_alias_dup_groups": 0,
            "suffix_dup_groups": 0,
            "note": "Full GPL570 series matrix also cached locally (68 MB)",
        },
        {
            "cohort": "GSE235063_pediatric_scRNA_pseudobulk",
            "n_rows": len(sc_m),
            "n_genes": 74,
            "unique_patient_raw": sc_m["patient"].nunique(),
            "unique_patient_verified_dedup": sc_m["patient"].nunique(),
            "verified_alias_dup_groups": 0,
            "suffix_dup_groups": 0,
            "note": "27 pediatric patients, 73 verified specimens (2 discordant excluded), Malignant + Normal",
        },
    ])
    save_tsv(ledger, TABLES / "WP0_cohort_dedup_audit.tsv")

    # 5. Also save clean deduplicated sample inclusion lists for TARGET ZeroStart & TARGET_candidates
    # Rule: For any verified alias pair (TARGET-20 vs TARGET-21), keep TARGET-20 (canonical_id)
    tz_keep = tz.sort_values("patient").drop_duplicates(subset=["canonical_verified"], keep="first")
    save_tsv(tz_keep[["expression_column", "patient", "canonical_verified", "Protocol", "age", "sex", "tissue"]],
             TABLES / "WP0_TARGET_ZeroStart_dedup_index.tsv")

    tc_keep = tc_at.sort_values("patient").drop_duplicates(subset=["canonical_verified"], keep="first")
    save_tsv(tc_keep[["expression_column", "patient", "canonical_verified", "protocol", "age", "sex", "tissue"]],
             TABLES / "WP0_TARGET_candidates_dedup_index.tsv")

    print("\n=== WP0 COHORT DEDUP LEDGER ===")
    print(ledger.to_string(index=False))
    if len(dup_df):
        print("\n=== WP0 DUPLICATE ALIAS DETAILS ===")
        print(dup_df.to_string(index=False))
    log_step(f"WP0 completed in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
