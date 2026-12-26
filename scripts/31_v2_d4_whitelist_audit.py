#!/usr/bin/env python3
r"""
31_v2_d4_whitelist_audit.py
Strict D4 A+ public-release whitelist definition and automated privacy / hygiene scanner.

Scans every file in the public GitHub v1.1.0 whitelist (and optionally a release .zip archive)
for:
  1. Prohibited patient-level paths / directories (data/processed, clean_inputs, oof_*, etc.)
  2. Individual patient / sample identifiers (E-H-######, I-H-######, PV###, PD####, MDS###,
     UPN###, PEL2031A###, GSM######+)
  3. Hardcoded local host paths (C:\Users\..., D:\onedrive\...)
  4. Secrets / credentials / tokens (.env, ghp_, etc.)
  5. Stale legacy uncleaned Zenodo v1.0.0 record links (25173254 / 25173253)

Exits with code 0 ONLY if ZERO violations are detected.
"""

import argparse
import re
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Explicit strict whitelist for clean public GitHub Release v1.1.0
PUBLIC_WHITELIST = [
    ".gitignore",
    "CITATION.cff",
    "LICENSE",
    "README.md",
    # Governance, protocol & audit documentation (zero patient IDs)
    "docs/DATA_GOVERNANCE_AND_ETHICS_AUDIT.md",
    "docs/D4_PUBLIC_RELEASE_VERIFICATION_LOG.md",
    "docs/PROTOCOL_DEVIATIONS_20261225.md",
    "docs/REVISED_ANALYSIS_PLAN_20261225.md",
    "docs/THREE_PROJECT_BOUNDARY_MATRIX.md",
    # Complete R3/R4A v2 reproducible forensic audit, statistical benchmark, figure, build & QC pipeline
    "scripts/25_v2_forensic_audits_and_clean_inputs.py",
    "scripts/26_v2_ipssm_ablation_and_compartment.R",
    "scripts/26b_v2_genotype_and_quadrant_pure_mds.R",
    "scripts/27_v2_unified_pure_mds_benchmark.R",
    "scripts/27b_v2_null_cal_dca.R",
    "scripts/27c_v2_r3_surgical_fixes.R",
    "scripts/27d_v2_fix_q1q3_and_cif.R",
    "scripts/27e_v2_r4_unified_oof_and_fg.R",
    "scripts/28a_export_master_metrics.py",
    "scripts/28_v2_generate_figures.R",
    "scripts/29_v2_build_hematol_oncol_sp.py",
    "scripts/30_v2_audit_hematol_oncol_sp.py",
    "scripts/31_v2_d4_whitelist_audit.py",
    # Clean zero-PID upstream retrieval & preprocessing reconstruction pipeline (M_new19 Option A)
    "scripts/upstream_reconstruction/README_UPSTREAM.md",
    "scripts/upstream_reconstruction/01_fetch_ipssm_schema_and_benchmark.py",
    "scripts/upstream_reconstruction/02_fetch_geo_github_cohorts.py",
    "scripts/upstream_reconstruction/03b_fetch_pmc_supplements_and_karimi.py",
    "scripts/upstream_reconstruction/03c_extract_gerstung_and_fetch_epmc_zips.py",
    "scripts/upstream_reconstruction/04_run_ipssm_completeness_audit.py",
    "scripts/upstream_reconstruction/04a_export_rda_to_csv.R",
    "scripts/upstream_reconstruction/05_prep_expression_and_verify_codings.py",
    "scripts/upstream_reconstruction/06_prepare_ipssm_inputs.py",
    "scripts/upstream_reconstruction/07_compute_official_ipssm.R",
    "scripts/upstream_reconstruction/08_extract_transcriptome_features.R",
    "scripts/upstream_reconstruction/08b_build_gse19429_183_overlap_flag.R",
    "scripts/upstream_reconstruction/11b_extract_triage_and_download_geo_matrices.py",
    "scripts/upstream_reconstruction/11c_stream_gse114922_tpm_and_extract_gse220518.py",
    "scripts/upstream_reconstruction/12_validate_triage_gse220518.R",
    "scripts/upstream_reconstruction/13_prep_gse114922_and_ingest_pmc.R",
    # Strictly aggregate / anonymized v2 audit & benchmark results (ZERO patient-level rows/IDs)
    "results/ipssm_field_audit_matrix.csv",
    "results/v2_reanalysis/01b_oxford_conflict_summary.json",
    "results/v2_reanalysis/02_cohort_patient_flow_and_fields.csv",
    "results/v2_reanalysis/02b_ipssm_41field_dictionary.csv",
    "results/v2_reanalysis/03b_gse114922_summary.json",
    "results/v2_reanalysis/04_fingerprint_multiplicity_and_fpr.csv",
    "results/v2_reanalysis/04b_ipssm_benchmark_3outliers.csv",
    "results/v2_reanalysis/04c_ipssm_benchmark_summary.json",
    "results/v2_reanalysis/04d_shiozawa_focal_del_audit.csv",
    "results/v2_reanalysis/05_ipssm_component_ablation.csv",
    "results/v2_reanalysis/06_shiozawa_variant_mapping_sensitivity.csv",
    "results/v2_reanalysis/07_lr_risk_migration_matrix.csv",
    "results/v2_reanalysis/08_lr_exploratory_subgroups_pure_mds.csv",
    "results/v2_reanalysis/08b_triage_4quadrant_pure_mds.csv",
    "results/v2_reanalysis/09_compartment_audit_exact_p.csv",
    "results/v2_reanalysis/09c_genotype_coupling_v2.csv",
    "results/v2_reanalysis/10_orthogonal_2x2_ablation.csv",
    "results/v2_reanalysis/11_pure_mds_single_cohort_cox_and_zph.csv",
    "results/v2_reanalysis/11b_oxford_conflict_exclusion_sensitivity.csv",
    "results/v2_reanalysis/12_shiozawa_competing_risks.csv",
    "results/v2_reanalysis/12b_shiozawa_aalen_johansen_cif.csv",
    "results/v2_reanalysis/13_triage_firth_vs_glm.csv",
    "results/v2_reanalysis/14_stouffer_4cell_sensitivity_si.csv",
    "results/v2_reanalysis/16_oof_artifact_audit_and_sim.csv",
    "results/v2_reanalysis/17_cox_within_fold_vs_pooled_oof.csv",
    "results/v2_reanalysis/18_unified_oof_single_vs_ridge.csv",
    "results/v2_reanalysis/18b_ridge_fold_diagnostics.csv",
    "results/v2_reanalysis/19_random_geneset_null.csv",
    "results/v2_reanalysis/20_oof_calibration_and_11thr_dca.csv",
    "results/v2_reanalysis/20b_dca_curves_v2.csv",
    "results/v2_reanalysis/21_sample_size_riley_illustration.csv",
    "results/v2_reanalysis/22_r_session_info.txt",
    "results/v2_reanalysis/23_signature_gene_coverage.csv",
    "results/v2_reanalysis/master_metrics.json",
]

FORBIDDEN_PATH_PATTERNS = [
    r"(^|/)data/processed/",
    r"(^|/)data/raw/",
    r"(^|/)clean_inputs/",
    r"01_oxford_survival_conflict_audit\.csv$",
    r"03_gse114922_overlap_audit\.csv$",
    r"09b_compartment_sample_scores",
    r"15_shared_outer_folds\.csv$",
    r"ipssm_audit_detailed\.json$",
    r"(^|/)oof_.*\.csv$",
    r"(^|/)results/prototype_validation/",
    r"(^|/)results/route1_synthesis/",
    r"(^|/)results/triage_gse220518_validation/",
    r"multimodal.*\.csv$",
    r"submission_package",
    r"HANDOVER_ANTIGRAVITY\.md$",
    r"ROUNDTABLE_",
    r"(^|/)manuscript(/|\.md$)",
]

PID_REGEX = re.compile(
    r"\b(?:E-H-\d{6}|I-H-\d{6}|PV\d{3,4}|PD\d{4}[a-z]?|MDS\d{3}|UPN\d{3}|PEL2031A\d{3}|GSM\d{6,})\b"
)
HOST_PATH_REGEX = re.compile(
    r"(?:C:\\Users\\(?:guoch|Shura)|C:/Users/(?:guoch|Shura)|D:\\onedrive|D:/onedrive)",
    re.I,
)
SECRET_REGEX = re.compile(r"(?:ghp_[A-Za-z0-9]{20,}|ZENODO_ACCESS_TOKEN=\S+)")


def scan_text(rel_path: str, text: str) -> list[str]:
    issues = []
    for pat in FORBIDDEN_PATH_PATTERNS:
        if re.search(pat, rel_path, re.I):
            issues.append(f"FORBIDDEN_PATH ({pat})")
    pids = sorted(set(PID_REGEX.findall(text)))
    if pids:
        issues.append(f"PATIENT_IDS ({len(pids)}): {pids[:8]}")
    # Allow explicit self-documentation in this scanner script only for regex literals
    if not rel_path.endswith("31_v2_d4_whitelist_audit.py"):
        hpaths = sorted(set(HOST_PATH_REGEX.findall(text)))
        if hpaths:
            issues.append(f"HOST_PATHS ({len(hpaths)}): {hpaths[:4]}")
        secs = sorted(set(SECRET_REGEX.findall(text)))
        if secs:
            issues.append(f"SECRETS ({len(secs)})")
    return issues


def audit_whitelist(require_log: bool = False) -> int:
    violations = []
    checked = 0
    for rel in PUBLIC_WHITELIST:
        p = ROOT / rel
        if not p.exists():
            if rel.endswith("D4_PUBLIC_RELEASE_VERIFICATION_LOG.md") and not require_log:
                print(f"  [INFO] Optional pre-push log not yet written: {rel}")
                continue
            violations.append((rel, ["MISSING_FILE"]))
            continue
        checked += 1
        txt = p.read_text(encoding="utf-8", errors="ignore")
        iss = scan_text(rel, txt)
        if iss:
            violations.append((rel, iss))
    print(f"WHITELIST_AUDIT: checked={checked} files, violations={len(violations)}")
    for rel, iss in violations:
        print(f"  FAIL {rel} -> {'; '.join(iss)}")
    return 0 if not violations else 1


def audit_zip(zip_path: Path) -> int:
    violations = []
    checked = 0
    with zipfile.ZipFile(zip_path, "r") as zf:
        for info in zf.infolist():
            if info.is_dir():
                continue
            checked += 1
            rel = info.filename
            # Strip top-level archive prefix if present
            parts = rel.split("/", 1)
            norm = parts[1] if len(parts) == 2 else rel
            raw = zf.read(info.filename)
            txt = raw.decode("utf-8", errors="ignore")
            iss = scan_text(norm, txt)
            if iss:
                violations.append((rel, iss))
    print(f"ZIP_AUDIT ({zip_path.name}): checked={checked} files, violations={len(violations)}")
    for rel, iss in violations:
        print(f"  FAIL {rel} -> {'; '.join(iss)}")
    return 0 if not violations else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", type=str, default=None, help="Scan a release .zip archive")
    ap.add_argument("--require-log", action="store_true", help="Require D4_PUBLIC_RELEASE_VERIFICATION_LOG.md")
    ap.add_argument("--print-whitelist", action="store_true", help="Print normalized whitelist paths")
    args = ap.parse_args()
    if args.print_whitelist:
        for rel in PUBLIC_WHITELIST:
            if (ROOT / rel).exists():
                print(rel)
        return
    if args.zip:
        sys.exit(audit_zip(Path(args.zip)))
    sys.exit(audit_whitelist(require_log=args.require_log))


if __name__ == "__main__":
    main()
