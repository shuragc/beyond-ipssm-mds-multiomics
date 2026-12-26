#!/usr/bin/env python3
"""
28a_export_master_metrics.py
Aggregates ALL locked v2 reanalysis outputs under results/v2_reanalysis/
into a single strictly aggregate, anonymized master JSON file
(results/v2_reanalysis/master_metrics.json) with ZERO individual patient IDs
(Roundtable F_new3 & m5).
"""

import json
import math
import re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
V2_DIR = ROOT / "results" / "v2_reanalysis"
OUT_JSON = V2_DIR / "master_metrics.json"


def clean_val(v):
    if pd.isna(v):
        return None
    if isinstance(v, (int, float)):
        if math.isnan(v) or math.isinf(v):
            return None
    return v


def df_to_records(df: pd.DataFrame):
    return [{k: clean_val(v) for k, v in row.items()} for row in df.to_dict(orient="records")]


def main():
    master = {}
    master["oxford_conflict"] = json.loads((V2_DIR / "01b_oxford_conflict_summary.json").read_text(encoding="utf-8"))
    master["gse114922_summary"] = json.loads((V2_DIR / "03b_gse114922_summary.json").read_text(encoding="utf-8"))
    master["ipssm_benchmark"] = json.loads((V2_DIR / "04c_ipssm_benchmark_summary.json").read_text(encoding="utf-8"))

    ox_df = pd.read_csv(V2_DIR / "01_oxford_survival_conflict_audit.csv")
    master["oxford_conflict"]["total_paired_91"] = int(len(ox_df))
    master["oxford_conflict"]["neg_gerstung_surv_days"] = int((ox_df["Gerstung_Survival_days"].fillna(0) < 0).sum())

    csv_map = {
        "cohort_flow": "02_cohort_patient_flow_and_fields.csv",
        "field_dict": "02b_ipssm_41field_dictionary.csv",
        "fingerprint_fpr": "04_fingerprint_multiplicity_and_fpr.csv",
        "ipssm_3outliers": "04b_ipssm_benchmark_3outliers.csv",
        "shiozawa_focal_del": "04d_shiozawa_focal_del_audit.csv",
        "component_ablation": "05_ipssm_component_ablation.csv",
        "variant_mapping": "06_shiozawa_variant_mapping_sensitivity.csv",
        "lr_migration": "07_lr_risk_migration_matrix.csv",
        "lr_subgroups": "08_lr_exploratory_subgroups_pure_mds.csv",
        "triage_4quadrant": "08b_triage_4quadrant_pure_mds.csv",
        "compartment_audit": "09_compartment_audit_exact_p.csv",
        "genotype_coupling": "09c_genotype_coupling_v2.csv",
        "ablation_2x2": "10_orthogonal_2x2_ablation.csv",
        "cox_single_cohort": "11_pure_mds_single_cohort_cox_and_zph.csv",
        "oxford_excl_sens": "11b_oxford_conflict_exclusion_sensitivity.csv",
        "competing_risks": "12_shiozawa_competing_risks.csv",
        "aalen_johansen_cif": "12b_shiozawa_aalen_johansen_cif.csv",
        "triage_firth": "13_triage_firth_vs_glm.csv",
        "stouffer_4cell": "14_stouffer_4cell_sensitivity_si.csv",
        "oof_raeb1_artifact": "16_oof_artifact_audit_and_sim.csv",
        "oof_cox_artifact": "17_cox_within_fold_vs_pooled_oof.csv",
        "oof_unified": "18_unified_oof_single_vs_ridge.csv",
        "ridge_diagnostics": "18b_ridge_fold_diagnostics.csv",
        "random_null": "19_random_geneset_null.csv",
        "calibration_dca": "20_oof_calibration_and_11thr_dca.csv",
        "sample_size_approx": "21_sample_size_riley_illustration.csv",
        "gene_coverage": "23_signature_gene_coverage.csv",
    }

    for key, fname in csv_map.items():
        fp = V2_DIR / fname
        assert fp.exists(), f"Missing required v2 file: {fp}"
        df = pd.read_csv(fp)
        master[key] = df_to_records(df)

    # Hard structural & integrity assertions
    assert "Firth_penLRT_p" not in pd.read_csv(V2_DIR / "13_triage_firth_vs_glm.csv").columns
    assert master["ipssm_benchmark"]["cat_agree_n"] == 2700
    assert master["oxford_conflict"]["status_conflict"] == 14
    assert master["gse114922_summary"]["ipssm_fields_pdf_table_s1"] == 11, "M_new13: GSE114922 must be 11/41!"
    assert master["gse114922_summary"]["union_oxford_overlap"] == 69
    assert len(master["random_null"]) == 3, "F_new2: random_null must include EMK, IMP, and TIS!"
    assert len(master["aalen_johansen_cif"]) >= 12, "M_new12: Aalen-Johansen CIF must be populated!"
    assert len(master["oxford_excl_sens"]) == 54, "M_new7: Oxford exclusion sensitivity must have 54 rows!"

    # Verify Cox pooled artifact summary stats dynamically
    df17 = pd.read_csv(V2_DIR / "17_cox_within_fold_vs_pooled_oof.csv")
    master["oof_cox_artifact_summary"] = {
        "n_models": int(len(df17)),
        "n_pool_increased": int((df17["dC_pool_minus_wf"] > 0).sum()),
        "n_pool_decreased": int((df17["dC_pool_minus_wf"] < 0).sum()),
        "min_dC_shift": round(float(df17["dC_pool_minus_wf"].min()), 4),
        "max_dC_shift": round(float(df17["dC_pool_minus_wf"].max()), 4),
        "min_base_drop": round(float(df17["base_pool_minus_wf"].min()), 4),
        "max_base_drop": round(float(df17["base_pool_minus_wf"].max()), 4),
    }

    # Verify MLL_PTD exact shift invariance
    df5 = pd.read_csv(V2_DIR / "05_ipssm_component_ablation.csv")
    mll = df5[(df5["cohort_endpoint"] == "Gerstung_PureNonOv_OS") & (df5["ablation_block"] == "MLL_PTD_Only")]
    assert (mll["width_sd_w_minus_b"] == 0.0).all(), "MLL_PTD shift invariance check failed!"

    # Verify ALL 35 OOF rows have finite Q1/Med/Q3 AND satisfy exact mathematical identities (M_new17 / M_new18)
    df18 = pd.read_csv(V2_DIR / "18_unified_oof_single_vs_ridge.csv")
    assert len(df18) == 35, f"Expected 35 OOF rows, got {len(df18)}"
    assert df18["wf_rep_q25"].notna().all() and df18["wf_rep_q75"].notna().all(), "Missing Q1/Q3 in 18!"
    assert ((df18["wf_delta"] - (df18["wf_new"] - df18["wf_base"])).abs() <= 0.00015).all(), "M_new17 VIOLATION: wf_delta != wf_new - wf_base!"
    assert ((df18["pool_delta"] - (df18["pool_new"] - df18["pool_base"])).abs() <= 0.00015).all(), "M_new17 VIOLATION: pool_delta != pool_new - pool_base!"
    ridge_wf = df18[df18["model_class"] == "Nested_Ridge"].set_index("cohort_endpoint")["wf_delta"].to_dict()
    cox_non_ridge = df18[(df18["metric_type"] == "C-index") & (df18["model_class"] != "Nested_Ridge")]
    assert len(cox_non_ridge) == 25, f"Expected 25 Cox single/comparator rows, got {len(cox_non_ridge)}"
    for _, rr in cox_non_ridge.iterrows():
        exp_pair = rr["wf_delta"] - ridge_wf[rr["cohort_endpoint"]]
        assert abs(rr["paired_vs_ridge_wf_delta"] - exp_pair) <= 0.00015, f"M_new17 VIOLATION in paired diff: {rr['cohort_endpoint']} {rr['model_name']}"

    # F_new3 strict aggregate check: ZERO case-level rows in 04b/04d!
    df4b = pd.read_csv(V2_DIR / "04b_ipssm_benchmark_3outliers.csv")
    df4d = pd.read_csv(V2_DIR / "04d_shiozawa_focal_del_audit.csv")
    assert "Case_Label" not in df4b.columns and "Mechanism_Category" in df4b.columns, "04b must be strictly aggregated by Mechanism_Category!"
    assert "Case_Label" not in df4d.columns and "Gene" in df4d.columns, "04d must be strictly aggregated by Gene!"

    # F_new3 privacy check: ZERO individual patient identifiers inside master_metrics.json!
    raw_json = json.dumps(master, indent=2)
    leaked_ids = re.findall(r"\b(?:E-H-\d{6}|I-H-\d{6}|PV\d{3,4}|PD\d{4}[a-z]?|MDS\d{3}|UPN\d{3}|PEL2031A\d{3})\b", raw_json)
    assert not leaked_ids, f"F_new3 VIOLATION: individual patient IDs leaked into master_metrics.json: {set(leaked_ids)}"
    assert "IPSSM_Outlier_" not in raw_json and "Shiozawa_FocalDel_" not in raw_json, "Case-level anonymized labels must be aggregated out of master_metrics.json!"

    OUT_JSON.write_text(raw_json, encoding="utf-8")
    print(f"Successfully exported CLEAN strictly aggregate {OUT_JSON} ({OUT_JSON.stat().st_size:,} bytes, {len(master)} sections, 0 patient IDs, 0 case-level rows)")


if __name__ == "__main__":
    main()
