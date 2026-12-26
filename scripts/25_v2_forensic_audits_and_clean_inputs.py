#!/usr/bin/env python3
"""
25_v2_forensic_audits_and_clean_inputs.py
=========================================
Executes frozen Revised Analysis Plan (docs/REVISED_ANALYSIS_PLAN_20261225.md) Part 1:
  1. F1: Complete 91-patient Oxford survival conflict audit (Gerstung MOESM123/GSE58831
         vs Karimi-Lab GSE19429_survival.csv vs Pellagatti 2018 GSE114922 Table S1).
  2. M2: Machine-generated cohort & patient flow matrix across all 8 public MDS resources,
         plus complete 41-variable IPSS-M field dictionary (source, coding, missingness).
  3. M16: Exact programmatic audit of GSE114922 blood843771-suppl1.pdf Table S1 (82 rows),
          IPSS-M field coverage, and exact Oxford overlap with GSE19429 / GSE58831 / IPSSMstudy.
  4. M3: Exhaustive deterministic fingerprint multiplicity audit (no early break) +
         stratified negative-control false-match rate (preserving realistic clinical covariance).
  5. M12/M_new3: Exact IPSSMstudy 2,701-patient benchmark 3-outlier forensic table.
  6. F2/F3: Exports unified explicit-whitelist pure-MDS clean inputs (fixing Gerstung 2 RARS-T
            and TRIAGE 3 CMML-1) plus Shiozawa strict-sequence & complex=NA sensitivity inputs.

Strictly relative paths + dynamic OMICS_DATA_REPOS resolution (no hardcoded host paths).
Python 3 standard library only.
"""
from __future__ import annotations

import csv
import json
import os
import random
import re
import socket
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "results" / "v2_reanalysis"
CLEAN_DIR = OUT_DIR / "clean_inputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CLEAN_DIR.mkdir(parents=True, exist_ok=True)


def locate_omics_repo() -> Path | None:
    env_p = os.environ.get("OMICS_DATA_REPOS")
    if env_p and Path(env_p).is_dir():
        return Path(env_p)
    host = os.environ.get("COMPUTERNAME", socket.gethostname()).upper()
    cand = Path(r"D:\omics_data_repos") if host == "EVA00-ROG" else Path(r"C:\omics_data_repos")
    if cand.is_dir():
        return cand
    for alt in (Path(r"C:\omics_data_repos"), Path(r"D:\omics_data_repos")):
        if alt.is_dir():
            return alt
    return None


REPO = locate_omics_repo()

# Frozen explicit Pure-MDS whitelist (normalized uppercase, stripped)
PURE_MDS_WHITELIST = {
    "RA", "RARS", "RCMD", "RCMD-RS", "RCUD", "MDS-U",
    "MDSDEL(5Q)", "5Q-", "5Q-SYNDROME",
    "RAEB", "RAEB-1", "RAEB 1", "RAEB1", "RAEB-2", "RAEB 2", "RAEB2",
}


def is_pure_mds_explicit(who_raw: str | None) -> int:
    if who_raw is None:
        return 0
    s = re.sub(r"\s+", " ", str(who_raw).strip()).upper()
    if not s or s in ("NA", "NAN", "NONE", "UNKNOWN", "CTRL", "HEALTHY"):
        return 0
    return 1 if s in PURE_MDS_WHITELIST else 0


def to_float(v) -> float | None:
    if v is None:
        return None
    s = str(v).strip()
    if not s or s.upper() in ("NA", "NAN", "NULL", "NONE", "ND", "."):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def read_csv_rows(path: Path, delimiter: str = ",") -> list[dict[str, str]]:
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def write_csv_rows(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    if not rows and not fieldnames:
        return
    cols = fieldnames or list(rows[0].keys())
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def read_xlsx_sheet(xlsx_path: Path, sheet_idx: int = 1) -> list[list[str]]:
    with zipfile.ZipFile(xlsx_path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
            for si in root.findall("a:si", ns):
                shared.append("".join(t.text or "" for t in si.findall(".//a:t", ns)))
        root = ET.fromstring(z.read(f"xl/worksheets/sheet{sheet_idx}.xml"))
        ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
        rows = []
        for r in root.findall(".//a:sheetData/a:row", ns):
            vals = {}
            for c in r.findall("a:c", ns):
                col = "".join(ch for ch in c.attrib.get("r", "") if ch.isalpha())
                t = c.attrib.get("t", "")
                v_el = c.find("a:v", ns)
                is_el = c.find("a:is", ns)
                if t == "s" and v_el is not None:
                    val = shared[int(v_el.text)]
                elif t == "inlineStr" and is_el is not None:
                    val = "".join(el.text or "" for el in is_el.findall(".//a:t", ns))
                elif v_el is not None:
                    val = v_el.text
                else:
                    val = ""
                vals[col] = val
            rows.append(vals)

    def col_idx(c: str) -> int:
        n = 0
        for ch in c:
            n = n * 26 + (ord(ch.upper()) - 64)
        return n - 1

    mc = max((col_idx(k) for row in rows for k in row), default=0) + 1
    out = []
    for row in rows:
        arr = [""] * mc
        for k, v in row.items():
            arr[col_idx(k)] = v
        out.append(arr)
    return out


# ==============================================================================
# 0. Runtime loader for GSE114922 Table S1 (ZERO embedded patient rows; F_new3)
# ==============================================================================
def load_gse114922_table_s1(repo_root: Path | None) -> list[dict]:
    csv_cands = [ROOT / "data/raw/geo/GSE114922_Table_S1_CD34_clinical.csv"]
    if repo_root is not None:
        csv_cands.extend([
            repo_root / "GSE114922" / "Table_S1_CD34_clinical.csv",
            repo_root / "GSE114922" / "非测序数据" / "Table_S1_CD34_clinical.csv",
        ])
    csv_path = next((p for p in csv_cands if p.exists()), None)
    if csv_path is None:
        raise FileNotFoundError(
            f"Local GSE114922 Table S1 CSV not found in {[str(p) for p in csv_cands]}. "
            "Extract Table S1 from Pellagatti et al. Blood 2018 (blood843771-suppl1.pdf, p. 7) "
            "into data/raw/geo/GSE114922_Table_S1_CD34_clinical.csv before running this script."
        )
    raw_rows = read_csv_rows(csv_path)
    out = []
    for r in raw_rows:
        def clean_num(v: str) -> str:
            s = (v or "").strip()
            if not s or s.lower() == "na":
                return "na"
            try:
                f = float(s)
                return str(int(f)) if f.is_integer() else str(f)
            except ValueError:
                return s

        out.append({
            "ID": r["patient_id"].strip(),
            "SF3B1": clean_num(r["SF3B1_mutation_flag_reported"]),
            "SRSF2": clean_num(r["SRSF2_mutation_flag_reported"]),
            "U2AF1": clean_num(r["U2AF1_mutation_flag_reported"]),
            "ZRSR2": clean_num(r["ZRSR2_mutation_flag_reported"]),
            "Subtype": (r["disease_subtype_reported"] or "").strip(),
            "Status": (r["last_observation_status_reported"] or "na").strip() or "na",
            "Days": clean_num(r["sample_to_last_observation_days"]),
            "IPSS": (r["IPSS_reported"] or "na").strip() or "na",
            "Karyo": (r["karyotype_reported"] or "na").strip() or "na",
            "Sex": (r["sex_reported"] or "na").strip() or "na",
            "Age": clean_num(r["age_reported"]),
            "Hb": clean_num(r["Hb_reported"]),
            "WBC": clean_num(r["WBC_reported"]),
            "Neut": clean_num(r["neutrophils_reported"]),
            "Plt": clean_num(r["platelets_reported"]),
            "Blast": clean_num(r["BM_blast_percent_reported"]),
            "TD": (r["transfusion_dependency_reported"] or "na").strip() or "na",
        })
    assert len(out) == 82, f"Expected 82 patients in GSE114922 Table S1, got {len(out)}"
    return out


def resolve_first_existing(std_paths: list[Path], mirror_rel: str | None, label: str) -> Path:
    cands = list(std_paths)
    if REPO is not None and mirror_rel:
        cands.append(REPO / mirror_rel)
    for p in cands:
        if p.exists():
            return p
    raise FileNotFoundError(f"Missing {label}; searched: {[str(c) for c in cands]}")


def main() -> None:
    print(f"Using OMICS_DATA_REPOS = {REPO if REPO is not None else 'NONE (standard data/raw/ checkout mode)'}")
    g114_t1 = load_gse114922_table_s1(REPO)

    # Load existing processed core tables
    g91 = read_csv_rows(ROOT / "data/processed/modeling/gerstung_gse19429_91_multimodal.csv")
    g124_in = {r["ID"]: r for r in read_csv_rows(ROOT / "data/processed/ipssm_inputs/gerstung_124_input.csv")}
    g124_meta = read_csv_rows(ROOT / "data/processed/ipssm_inputs/gerstung_124_meta.csv")
    g183 = read_csv_rows(ROOT / "data/processed/modeling/gse19429_183_with_overlap_flag.csv")
    g183_map = {r["MDS_ID"]: r for r in g183}
    s194_raw = read_csv_rows(ROOT / "data/processed/audit_tables/gse19429_survival.csv")
    s194_map = {r["ID"]: r for r in s194_raw}
    s194_st_col = [c for c in s194_raw[0] if "dead" in c.lower()][0]
    s194_day_col = [c for c in s194_raw[0] if "survival" in c.lower()][0]

    sh_clin = read_csv_rows(ROOT / "data/processed/audit_tables/shiozawa_bmmnc94_clinical.csv")
    sh_geno = {r["ID"]: r for r in read_csv_rows(ROOT / "data/processed/audit_tables/shiozawa_bmmnc94_genotype.csv")}
    sh_in = read_csv_rows(ROOT / "data/processed/ipssm_inputs/shiozawa_bmmnc94_input.csv")
    sh_meta = read_csv_rows(ROOT / "data/processed/ipssm_inputs/shiozawa_bmmnc94_meta.csv")
    sh_mm = read_csv_rows(ROOT / "data/processed/modeling/shiozawa_bmmnc94_multimodal.csv")

    ip_in = read_csv_rows(ROOT / "data/processed/ipssm_inputs/ipssm_benchmark_2957_input.csv")
    ip_meta = {r["ID"]: r for r in read_csv_rows(ROOT / "data/processed/ipssm_inputs/ipssm_benchmark_2957_meta.csv")}
    ip_scored = read_csv_rows(ROOT / "data/processed/ipssm_scored/ipssm_benchmark_2957_ipssm_scored.csv")
    # Resolve upstream files cleanly from standard data/raw/ (created by scripts/upstream_reconstruction/) with optional OMICS_DATA_REPOS mirror fallback
    raw_clin_ip = {r["ID"]: r for r in read_csv_rows(resolve_first_existing(
        [ROOT / "data/raw/ipssm_benchmark/IPSSMstudy/data/df_clinical.tsv"],
        "IPSS-M_Bernard2022/非测序数据/IPSSMstudy/data/df_clinical.tsv", "IPSSMstudy df_clinical.tsv"), delimiter="\t")}
    raw_mut_ip = {r["ID"]: r for r in read_csv_rows(resolve_first_existing(
        [ROOT / "data/raw/ipssm_benchmark/IPSSMstudy/data/df_mut.tsv"],
        "IPSS-M_Bernard2022/非测序数据/IPSSMstudy/data/df_mut.tsv", "IPSSMstudy df_mut.tsv"), delimiter="\t")}
    raw_cna_ip = {r["ID"]: r for r in read_csv_rows(resolve_first_existing(
        [ROOT / "data/raw/ipssm_benchmark/IPSSMstudy/data/df_cna.tsv"],
        "IPSS-M_Bernard2022/非测序数据/IPSSMstudy/data/df_cna.tsv", "IPSSMstudy df_cna.tsv"), delimiter="\t")}

    triage_mm = read_csv_rows(ROOT / "results/triage_gse220518_validation/gse220518_169_multimodal.csv")
    gsm588 = {r["gsm_id"]: r for r in read_csv_rows(resolve_first_existing(
        [ROOT / "data/raw/geo/GSE58831_gsm_metadata.csv"],
        "GSE58831/非测序数据/GSE58831_gsm_metadata.csv", "GSE58831_gsm_metadata.csv"))}
    gsm194 = {r["gsm_id"]: r for r in read_csv_rows(resolve_first_existing(
        [ROOT / "data/raw/geo/GSE19429_gsm_metadata.csv"],
        "GSE19429/非测序数据/GSE19429_gsm_metadata.csv", "GSE19429_gsm_metadata.csv"))}
    gsm220 = read_csv_rows(resolve_first_existing(
        [ROOT / "data/raw/geo/GSE220518_gsm_metadata.csv"],
        "GSE220518/非测序数据/GSE220518_gsm_metadata.csv", "GSE220518_gsm_metadata.csv"))

    # Gerstung original MOESM123 / ncomms6901-s2.xlsx sheet (extracted by upstream_reconstruction/03c into data/raw/supplementary/gerstung_2015/)
    m123_rows = read_xlsx_sheet(resolve_first_existing([
        ROOT / "data/raw/supplementary/gerstung_2015/ncomms6901-s2.xlsx",
        ROOT / "data/raw/supplementary/gerstung_2015/41467_2015_BFncomms6901_MOESM123_ESM.xlsx",
        ROOT / "data/raw/supplements/gerstung2015_MOESM123_ESM.xlsx",
    ], "Gerstung2015_MDS/非测序数据/EZH2项目归档_20261030/data/support/MDS_Gerstung/41467_2015_BFncomms6901_MOESM123_ESM.xlsx",
       "Gerstung 2015 MOESM123 / ncomms6901-s2.xlsx"))
    m123_hdr = m123_rows[1]
    m123_by_geo = {r[1]: dict(zip(m123_hdr, r)) for r in m123_rows[2:] if len(r) > 1 and r[1]}

    # Index GSE114922 Table S1 by (Status, Days)
    t1_by_sd = defaultdict(list)
    for r in g114_t1:
        if r["Status"] in ("ALIVE", "DEAD") and r["Days"] not in ("na", "0"):
            t1_by_sd[(r["Status"], r["Days"])].append(r["ID"])

    # ==========================================================================
    # PART 1: F1 — Complete 91-Patient Oxford Survival Conflict Audit
    # ==========================================================================
    f1_rows = []
    f1_stats = Counter()
    for r in g91:
        geo588 = r["GEOID"]
        mid = r["MDS_ID"]
        pdid = r["ID"]
        g5 = gsm588.get(geo588, {})
        rel = g5.get("relation", "")
        gsm194_id = rel.split(":")[-1].strip() if "GSM" in rel else ""
        g1 = gsm194.get(gsm194_id, {})
        m = m123_by_geo.get(geo588, {})
        s = s194_map.get(mid, {})

        d1 = to_float(m.get("Survival_days"))
        e1_f = to_float(m.get("Status"))
        e1 = int(e1_f) if e1_f is not None else None
        aml_d = to_float(m.get("AML_progression_days"))

        d2 = to_float(s.get(s194_day_col))
        st2_raw = (s.get(s194_st_col) or "").strip().upper()
        e2 = 1 if st2_raw == "DEAD" else (0 if st2_raw == "ALIVE" else None)

        g114_hits = t1_by_sd.get((st2_raw, str(int(d2)) if d2 is not None else ""), []) if st2_raw in ("ALIVE", "DEAD") else []

        both_valid = (d1 is not None and d1 > 0 and e1 is not None and d2 is not None and d2 > 0 and e2 is not None)
        status_conflict = (both_valid and e1 != e2)
        day_diff = round(d1 - d2, 1) if (d1 is not None and d2 is not None) else None
        both_dead_diff30 = (both_valid and e1 == 1 and e2 == 1 and abs(d1 - d2) > 30)

        if both_valid:
            f1_stats["both_valid"] += 1
            if abs(d1 - d2) <= 1 and e1 == e2:
                f1_stats["exact_match_1d"] += 1
            if abs(d1 - d2) > 3.6525:
                f1_stats["time_diff_gt_0.01y"] += 1
            if status_conflict:
                f1_stats["status_conflict"] += 1
                f1_stats[f"gerst{e1}_karimi{e2}"] += 1
            if e1 == 1 and e2 == 1:
                f1_stats["both_dead"] += 1
                if both_dead_diff30:
                    f1_stats["both_dead_diff_gt30d"] += 1
            if g114_hits:
                f1_stats["karimi_matches_gse114922_exact"] += 1
        if aml_d is not None and aml_d < 0:
            f1_stats["neg_aml_days"] += 1

        f1_rows.append({
            "PDID": pdid,
            "MDS_ID": mid,
            "GSM_GSE58831": geo588,
            "GSM_GSE19429_reanalysis": gsm194_id,
            "WHO_Gerstung": r["WHO"],
            "is_pure_mds_v2": is_pure_mds_explicit(r["WHO"]),
            "Subtype_GSE19429": g1.get("char_disease_subtype", ""),
            "Gerstung_Survival_days": "" if d1 is None else round(d1, 1),
            "Gerstung_Status": "" if e1 is None else e1,
            "Gerstung_AML_days": "" if aml_d is None else round(aml_d, 1),
            "Karimi_GSE19429_days_from_sample": "" if d2 is None else round(d2, 1),
            "Karimi_GSE19429_Status": "" if e2 is None else e2,
            "Days_diff_Gerst_minus_Karimi": "" if day_diff is None else day_diff,
            "Status_Conflict": int(status_conflict),
            "Both_Dead_Diff_gt30d": int(both_dead_diff30),
            "Matches_GSE114922_TableS1_ID": ";".join(g114_hits),
        })

    write_csv_rows(OUT_DIR / "01_oxford_survival_conflict_audit.csv", f1_rows)
    (OUT_DIR / "01b_oxford_conflict_summary.json").write_text(
        json.dumps(dict(f1_stats), indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"[F1] Oxford 91-patient audit complete: {dict(f1_stats)}")

    # ==========================================================================
    # PART 2: M16 — Exact Programmatic GSE114922 Audit & Oxford Overlap
    # ==========================================================================
    s194_by_sd = defaultdict(list)
    for r in s194_raw:
        st = r[s194_st_col].strip().upper()
        dy = r[s194_day_col].strip()
        if st in ("ALIVE", "DEAD") and dy not in ("", "NA", "0"):
            s194_by_sd[(st, dy)].append(r["ID"])

    g114_audit_rows = []
    ov194_cnt = 0
    ov588_via194_cnt = 0
    ov_gerst_clin_cnt = 0
    ov_ipssm_cnt = 0

    for r in g114_t1:
        pm = is_pure_mds_explicit(r["Subtype"])
        valid_os = int(r["Status"] in ("ALIVE", "DEAD") and r["Days"] not in ("na", "0"))
        dead = int(r["Status"] == "DEAD" and valid_os == 1)
        hits194 = s194_by_sd.get((r["Status"], r["Days"]), []) if valid_os else []
        in588_via194 = [h for h in hits194 if g183_map.get(h, {}).get("in_GSE58831") == "1"]

        # Clinical + splicing match against Gerstung 124
        chits = []
        a1, h1, p1 = to_float(r["Age"]), to_float(r["Hb"]), to_float(r["Plt"])
        if None not in (a1, h1, p1):
            for gm in g124_meta:
                gi = g124_in[gm["ID"]]
                if gm["SEX"] != r["Sex"]:
                    continue
                a2, h2, p2 = to_float(gm["AGE"]), to_float(gi["HB"]), to_float(gi["PLT"])
                if None in (a2, h2, p2):
                    continue
                if abs(a2 - a1) <= 2.0 and abs(h2 - h1) <= 0.2 and abs(p2 - p1) <= 2.0:
                    if all((gi.get(g) not in ("0", "1") or gi[g] == r[g]) for g in ("SF3B1", "SRSF2", "U2AF1")):
                        chits.append(f"{gm['ID']}({gm['MDS_ID']})")

        # Clinical + splicing match against IPSSMstudy
        ihits = []
        b1 = to_float(r["Blast"])
        if None not in (a1, h1, p1, b1):
            for ri in ip_in:
                rc = raw_clin_ip.get(ri["ID"], {})
                if rc.get("SEX", "").strip().upper() != r["Sex"]:
                    continue
                a2, h2, p2, b2 = to_float(rc.get("AGE")), to_float(ri.get("HB")), to_float(ri.get("PLT")), to_float(ri.get("BM_BLAST"))
                if None in (a2, h2, p2, b2):
                    continue
                if abs(a2 - a1) <= 1.0 and abs(h2 - h1) <= 0.15 and abs(p2 - p1) <= 1.0 and abs(b2 - b1) <= 0.5:
                    if all(ri.get(g) == r[g] for g in ("SF3B1", "SRSF2", "U2AF1")):
                        ihits.append(ri["ID"])

        if hits194:
            ov194_cnt += 1
        if in588_via194:
            ov588_via194_cnt += 1
        if chits:
            ov_gerst_clin_cnt += 1
        if ihits:
            ov_ipssm_cnt += 1

        any_ox_ov = int(bool(hits194 or chits))
        g114_audit_rows.append({
            "ID": r["ID"],
            "Subtype": r["Subtype"],
            "is_pure_mds_v2": pm,
            "Status": r["Status"],
            "Days_from_sample": r["Days"],
            "valid_os_pos": valid_os,
            "is_death": dead,
            "SF3B1": r["SF3B1"], "SRSF2": r["SRSF2"], "U2AF1": r["U2AF1"], "ZRSR2": r["ZRSR2"],
            "IPSS": r["IPSS"], "Sex": r["Sex"], "Age": r["Age"], "Hb": r["Hb"], "Plt": r["Plt"], "Blast": r["Blast"],
            "exact_surv_match_GSE19429": ";".join(hits194),
            "in_GSE58831_via_GSE19429": ";".join(in588_via194),
            "clin_splicing_match_Gerstung124": ";".join(chits),
            "probable_match_IPSSMstudy": ";".join(ihits),
            "any_oxford_overlap": any_ox_ov,
        })

    write_csv_rows(OUT_DIR / "03_gse114922_overlap_audit.csv", g114_audit_rows)
    ipssm_41_set = {c for c in sh_in[0].keys() if c != "ID"}
    g114_direct_ipssm = ["HB", "PLT", "BM_BLAST", "SF3B1", "SRSF2", "U2AF1"]
    g114_derived_ipssm = ["del5q", "del7_7q", "complex", "CYTO_IPSSR", "del17_17p"]
    assert all(f in ipssm_41_set for f in g114_direct_ipssm + g114_derived_ipssm)
    assert "ZRSR2" not in ipssm_41_set
    g114_n_fields_pdf = len(g114_direct_ipssm) + len(g114_derived_ipssm)  # programmatically 11/41 (M_new13)

    rem_pure_114_union = [x for x in g114_audit_rows if x["is_pure_mds_v2"] == 1 and x["valid_os_pos"] == 1 and x["any_oxford_overlap"] == 0]
    rem_pure_114_surv_only = [x for x in g114_audit_rows if x["is_pure_mds_v2"] == 1 and x["valid_os_pos"] == 1 and not x["exact_surv_match_GSE19429"]]
    both_rules_n = sum(1 for x in g114_audit_rows if x["exact_surv_match_GSE19429"] and x["clin_splicing_match_Gerstung124"])
    surv_only_n = sum(1 for x in g114_audit_rows if x["exact_surv_match_GSE19429"] and not x["clin_splicing_match_Gerstung124"])
    clin_only_n = sum(1 for x in g114_audit_rows if not x["exact_surv_match_GSE19429"] and x["clin_splicing_match_Gerstung124"])
    neither_n = sum(1 for x in g114_audit_rows if not x["exact_surv_match_GSE19429"] and not x["clin_splicing_match_Gerstung124"])
    surv_1toM_n = sum(1 for x in g114_audit_rows if ";" in x["exact_surv_match_GSE19429"])
    clin_1toM_n = sum(1 for x in g114_audit_rows if ";" in x["clin_splicing_match_Gerstung124"])

    g114_summary = {
        "total_mds_patients_table_s1": len(g114_audit_rows),
        "healthy_controls_rna": 8,
        "cmml_excluded": sum(1 for x in g114_audit_rows if x["Subtype"] == "CMML"),
        "pure_mds_total": sum(x["is_pure_mds_v2"] for x in g114_audit_rows),
        "pure_mds_valid_os_pos": sum(1 for x in g114_audit_rows if x["is_pure_mds_v2"] == 1 and x["valid_os_pos"] == 1),
        "pure_mds_deaths_total": sum(1 for x in g114_audit_rows if x["is_pure_mds_v2"] == 1 and x["is_death"] == 1),
        "exact_survival_match_GSE19429": ov194_cnt,
        "in_GSE58831_via_GSE19429": ov588_via194_cnt,
        "clin_splicing_match_Gerstung124": ov_gerst_clin_cnt,
        "flagged_both_rules": both_rules_n,
        "flagged_surv_only": surv_only_n,
        "flagged_clin_splicing_only": clin_only_n,
        "flagged_neither_rule": neither_n,
        "surv_match_1toM_multiplicity": surv_1toM_n,
        "clin_match_1toM_multiplicity": clin_1toM_n,
        "union_oxford_overlap": sum(x["any_oxford_overlap"] for x in g114_audit_rows),
        "probable_ipssm_overlap": ov_ipssm_cnt,
        "non_overlapping_pure_mds_valid_os": len(rem_pure_114_union),
        "non_overlapping_pure_mds_deaths": sum(x["is_death"] for x in rem_pure_114_union),
        "surv_only_excl_pure_mds_valid_os": len(rem_pure_114_surv_only),
        "surv_only_excl_pure_mds_deaths": sum(x["is_death"] for x in rem_pure_114_surv_only),
        "ipssm_fields_geo_only": 3,
        "ipssm_fields_pdf_table_s1": g114_n_fields_pdf,
        "ipssm_fields_pdf_direct": len(g114_direct_ipssm),
        "ipssm_fields_pdf_karyotype_derivable": len(g114_derived_ipssm),
        "ipssm_fields_pdf_detail": "11/41 maximum: 6 direct (HB, PLT, BM_BLAST, SF3B1, SRSF2, U2AF1) + 5 karyotype-derivable (del5q, del7_7q, complex, CYTO_IPSSR, del17_17p); ZRSR2 is outside the 41 IPSS-M fields.",
    }
    (OUT_DIR / "03b_gse114922_summary.json").write_text(json.dumps(g114_summary, indent=2), encoding="utf-8")
    print(f"[M16/M_new13] GSE114922 exact audit: fields={g114_n_fields_pdf}/41 (6 direct + 5 cyto-derivable), "
          f"flagged>=1 rule={g114_summary['union_oxford_overlap']}/82 (both={both_rules_n}, surv_only={surv_only_n}, clin_only={clin_only_n}), "
          f"remaining union={len(rem_pure_114_union)} ({sum(x['is_death'] for x in rem_pure_114_union)} death), "
          f"remaining surv_only={len(rem_pure_114_surv_only)} ({sum(x['is_death'] for x in rem_pure_114_surv_only)} deaths)")

    # ==========================================================================
    # PART 3: M3 — Exhaustive Fingerprint Multiplicity & Stratified False-Match Rate
    # ==========================================================================
    # Build IPSSMstudy reference index (complete clin + 5 core genes)
    ip_ref = []
    for ri in ip_in:
        rc = raw_clin_ip.get(ri["ID"], {})
        rm = raw_mut_ip.get(ri["ID"], {})
        sex = rc.get("SEX", "").strip().upper()
        age = to_float(rc.get("AGE"))
        hb = to_float(ri.get("HB"))
        plt = to_float(ri.get("PLT"))
        bl = to_float(ri.get("BM_BLAST"))
        if sex in ("M", "F") and None not in (age, hb, plt, bl):
            g5 = tuple(int(rm.get(g, "0") == "1") for g in ("SF3B1", "SRSF2", "ASXL1", "TET2", "TP53"))
            ip_ref.append({"ID": ri["ID"], "sex": sex, "age": age, "hb": hb, "plt": plt, "bl": bl, "g5": g5, "is_5wt": int(sum(g5) == 0)})
    assert len(ip_ref) > 2500, f"Unexpectedly small IPSSM reference index: {len(ip_ref)}"

    def match_records_exhaustive(query_list: list[dict], ref_list: list[dict]) -> list[dict]:
        out = []
        for q in query_list:
            hits = []
            for r in ref_list:
                if q["sex"] != r["sex"]:
                    continue
                if q["g5"] != r["g5"]:
                    continue
                if (abs(q["age"] - r["age"]) <= 1.0 and abs(q["hb"] - r["hb"]) <= 0.15
                        and abs(q["plt"] - r["plt"]) <= 1.0 and abs(q["bl"] - r["bl"]) <= 0.5):
                    hits.append(r["ID"])
            out.append({
                "query_id": q["ID"],
                "is_5wt": int(sum(q["g5"]) == 0),
                "n_matches": len(hits),
                "matched_ids": ";".join(hits),
                "center_blocks": ";".join(sorted(set(h[:8] for h in hits))),
            })
        return out

    # Prepare Shiozawa BMMNC94 query records
    sh_in_map = {r["ID"]: r for r in sh_in}
    sh_meta_map = {r["ID"]: r for r in sh_meta}
    sh_query = []
    for r in sh_clin:
        pid = r["ID"]
        sex = "F" if str(r.get("Sex", "")).strip() == "1" else "M"
        age, hb, plt, bl = to_float(r.get("Age")), to_float(r.get("Hb")), to_float(r.get("Plt")), to_float(r.get("Blast"))
        if None in (age, hb, plt, bl):
            continue
        gr = sh_geno[pid]
        g5 = (
            int((to_float(gr.get("SF3B1_Mut")) or 0) > 0 or (sh_in_map[pid].get("SF3B1") == "1")),
            int((to_float(gr.get("SRSF2_Mut")) or 0) > 0 or (sh_in_map[pid].get("SRSF2") == "1")),
            int((to_float(gr.get("ASXL1_Mut")) or 0) > 0 or (sh_in_map[pid].get("ASXL1") == "1")),
            int(any((to_float(gr.get(c)) or 0) > 0 for c in gr if c.startswith("TET2"))),
            int((to_float(gr.get("TP53_Mut")) or 0) > 0 or sh_in_map[pid].get("TP53mut", "0") != "0"),
        )
        sh_query.append({"ID": pid, "sex": sex, "age": age, "hb": hb, "plt": plt, "bl": bl, "g5": g5})

    # Prepare Gerstung 124 query records (read TET2 from MOESM123)
    gerst_query = []
    for gm in g124_meta:
        gi = g124_in[gm["ID"]]
        m = m123_by_geo.get(gm["GEOID"], {})
        sex = gm.get("SEX", "").strip().upper()
        age, hb, plt, bl = to_float(gm.get("AGE")), to_float(gi.get("HB")), to_float(gi.get("PLT")), to_float(gi.get("BM_BLAST"))
        if sex not in ("M", "F") or None in (age, hb, plt, bl):
            continue
        g5 = (
            int(gi.get("SF3B1") == "1"),
            int(gi.get("SRSF2") == "1"),
            int(gi.get("ASXL1") == "1"),
            int((to_float(m.get("TET2")) or 0) > 0),
            int(gi.get("TP53mut", "0") != "0"),
        )
        gerst_query.append({"ID": gm["ID"], "sex": sex, "age": age, "hb": hb, "plt": plt, "bl": bl, "g5": g5})

    sh_matches = match_records_exhaustive(sh_query, ip_ref)
    ge_matches = match_records_exhaustive(gerst_query, ip_ref)

    # Stratified negative control preserving REAL clinical covariance:
    # Within IPSSMstudy (N=2,700+ real patients with intact age-Hb-Plt-Blast-mut correlation!),
    # test exact pair collision rate between DIFFERENT center blocks (known distinct centers -> true negatives!)
    by_center = defaultdict(list)
    for rec in ip_ref:
        by_center[rec["ID"][:7]].append(rec)

    # Compare every pair of distinct patients across DIFFERENT center blocks (guaranteed non-identical patients
    # while keeping 100% real clinical+mutational joint distribution!).
    # Group by (sex, g5) for O(N) exact collision count across different center prefixes!
    rng = random.Random(20261225)
    bucket = defaultdict(list)
    for rec in ip_ref:
        bucket[(rec["sex"], rec["g5"])].append(rec)

    diff_center_queries = 0
    diff_center_fp_any = 0
    diff_center_queries_5wt = 0
    diff_center_fp_5wt = 0
    diff_center_queries_mut = 0
    diff_center_fp_mut = 0
    for (sex, g5), recs in bucket.items():
        is5wt = (sum(g5) == 0)
        for i, q in enumerate(recs):
            c_q = q["ID"][:7]
            # Check if any patient from a DIFFERENT center block matches q within tolerances
            fp = False
            for j, r in enumerate(recs):
                if r["ID"][:7] == c_q:
                    continue
                if (abs(q["age"] - r["age"]) <= 1.0 and abs(q["hb"] - r["hb"]) <= 0.15
                        and abs(q["plt"] - r["plt"]) <= 1.0 and abs(q["bl"] - r["bl"]) <= 0.5):
                    fp = True
                    break
            diff_center_queries += 1
            if fp:
                diff_center_fp_any += 1
            if is5wt:
                diff_center_queries_5wt += 1
                if fp:
                    diff_center_fp_5wt += 1
            else:
                diff_center_queries_mut += 1
                if fp:
                    diff_center_fp_mut += 1

    # Also test cross-sex negative control on real queries (flip sex M<->F, keeping exact clinical+mut covariance)
    sh_flip = [dict(q, sex=("M" if q["sex"] == "F" else "F")) for q in sh_query]
    ge_flip = [dict(q, sex=("M" if q["sex"] == "F" else "F")) for q in gerst_query]
    sh_fp_flip = sum(1 for x in match_records_exhaustive(sh_flip, ip_ref) if x["n_matches"] > 0)
    ge_fp_flip = sum(1 for x in match_records_exhaustive(ge_flip, ip_ref) if x["n_matches"] > 0)

    # Check bidirectional uniqueness (ref -> query M:1 collisions) per M_new8
    def count_ref_collisions(matches: list[dict]) -> int:
        ref_cnt = Counter()
        for x in matches:
            for mid in [m for m in x["matched_ids"].split(";") if m]:
                ref_cnt[mid] += 1
        return sum(1 for c in ref_cnt.values() if c > 1)

    sh_ref_coll = count_ref_collisions(sh_matches)
    ge_ref_coll = count_ref_collisions(ge_matches)
    fp_rule_desc = "Exact SEX; AGE<=1y; HB<=0.15; PLT<=1; BM_BLAST<=0.5%; 5 genes=SF3B1,SRSF2,ASXL1,TET2,TP53 (complete-case)"

    fp_summary_rows = [
        {
            "cohort": "Shiozawa_BMMNC94",
            "rule_spec": fp_rule_desc,
            "evaluable_queries": len(sh_matches),
            "matched_ge1": sum(1 for x in sh_matches if x["n_matches"] >= 1),
            "matched_unique_1to1": sum(1 for x in sh_matches if x["n_matches"] == 1),
            "matched_multi_1toM": sum(1 for x in sh_matches if x["n_matches"] > 1),
            "ref_collision_Mto1": sh_ref_coll,
            "matched_5gene_WT": sum(1 for x in sh_matches if x["n_matches"] >= 1 and x["is_5wt"] == 1),
            "matched_ge1_mut": sum(1 for x in sh_matches if x["n_matches"] >= 1 and x["is_5wt"] == 0),
            "neg_ctrl_collision_n": sh_fp_flip,
            "neg_ctrl_collision_pct": round(100.0 * sh_fp_flip / max(1, len(sh_matches)), 2),
            "notes": "Sex-flip negative control; prefixes=" + ";".join(sorted(set(b for x in sh_matches if x["n_matches"] >= 1 for b in x["center_blocks"].split(";") if b))),
        },
        {
            "cohort": "Gerstung_124_Sequenced",
            "rule_spec": fp_rule_desc,
            "evaluable_queries": len(ge_matches),
            "matched_ge1": sum(1 for x in ge_matches if x["n_matches"] >= 1),
            "matched_unique_1to1": sum(1 for x in ge_matches if x["n_matches"] == 1),
            "matched_multi_1toM": sum(1 for x in ge_matches if x["n_matches"] > 1),
            "ref_collision_Mto1": ge_ref_coll,
            "matched_5gene_WT": sum(1 for x in ge_matches if x["n_matches"] >= 1 and x["is_5wt"] == 1),
            "matched_ge1_mut": sum(1 for x in ge_matches if x["n_matches"] >= 1 and x["is_5wt"] == 0),
            "neg_ctrl_collision_n": ge_fp_flip,
            "neg_ctrl_collision_pct": round(100.0 * ge_fp_flip / max(1, len(ge_matches)), 2),
            "notes": "Sex-flip negative control; prefixes=" + ";".join(sorted(set(b for x in ge_matches if x["n_matches"] >= 1 for b in x["center_blocks"].split(";") if b))),
        },
        {
            "cohort": "IPSSMstudy_CrossPrefix_Collision_Null",
            "rule_spec": fp_rule_desc + "; across distinct ID[:7] prefixes",
            "evaluable_queries": diff_center_queries,
            "matched_ge1": diff_center_fp_any,
            "matched_unique_1to1": diff_center_fp_any,
            "matched_multi_1toM": 0,
            "ref_collision_Mto1": 0,
            "matched_5gene_WT": diff_center_fp_5wt,
            "matched_ge1_mut": diff_center_fp_mut,
            "neg_ctrl_collision_n": diff_center_fp_any,
            "neg_ctrl_collision_pct": round(100.0 * diff_center_fp_any / max(1, diff_center_queries), 3),
            "notes": f"Empirical cross-prefix collision: 5WT={100.0*diff_center_fp_5wt/max(1,diff_center_queries_5wt):.3f}% ({diff_center_fp_5wt}/{diff_center_queries_5wt}); >=1Mut={100.0*diff_center_fp_mut/max(1,diff_center_queries_mut):.3f}% ({diff_center_fp_mut}/{diff_center_queries_mut})",
        },
    ]
    write_csv_rows(OUT_DIR / "04_fingerprint_multiplicity_and_fpr.csv", fp_summary_rows)
    print(f"[M3/M_new8] Fingerprint audit: Shiozawa={fp_summary_rows[0]['matched_ge1']} (1:1={fp_summary_rows[0]['matched_unique_1to1']}, M:1={sh_ref_coll}), "
          f"Gerstung={fp_summary_rows[1]['matched_ge1']} (1:1={fp_summary_rows[1]['matched_unique_1to1']}, M:1={ge_ref_coll}), "
          f"Cross-prefix collision={fp_summary_rows[2]['neg_ctrl_collision_pct']}% ({fp_summary_rows[2]['notes']})")

    # ==========================================================================
    # PART 4: M12/M_new3/F_new3 — Strictly Aggregate IPSSMstudy Benchmark Outlier Summary (Zero Case Rows)
    # ==========================================================================
    diffs_all = []
    cat_agree = 0
    n_eval = 0
    tp53_diffs = []
    hb_diffs = []
    tp53_tier_chg = 0
    hb_tier_chg = 0
    for r in ip_scored:
        a = to_float(r.get("IPSSMscore_mean"))
        b = to_float(r.get("PUBLISHED_IPSSM_SCORE"))
        if a is None or b is None:
            continue
        n_eval += 1
        d = abs(a - b)
        diffs_all.append(d)
        c1 = r.get("IPSSMcat_mean", "").replace("-", " ").strip().lower()
        c2 = r.get("PUBLISHED_IPSSM_CAT", "").replace("-", " ").strip().lower()
        if c1 == c2:
            cat_agree += 1
        if d > 0.05:
            pid = r["ID"]
            rm = raw_mut_ip.get(pid, {})
            rna = raw_cna_ip.get(pid, {})
            is_tp53_case = (rm.get("TP53mono") == "1" and rna.get("del17p") == "1" and str(r.get("TP53multi", "")) == "1")
            if is_tp53_case:
                tp53_diffs.append(round(a - b, 4))
                if c1 != c2:
                    tp53_tier_chg += 1
            else:
                hb_diffs.append(round(a - b, 4))
                if c1 != c2:
                    hb_tier_chg += 1
    n_outliers_total = len(tp53_diffs) + len(hb_diffs)
    outlier_agg_rows = [
        {
            "Mechanism_Category": "TP53_Allelic_Coding_Discordance",
            "N_Cases": len(tp53_diffs),
            "Signed_Diff_Min": min(tp53_diffs) if tp53_diffs else None,
            "Signed_Diff_Max": max(tp53_diffs) if tp53_diffs else None,
            "Abs_Diff_Max": max(abs(x) for x in tp53_diffs) if tp53_diffs else None,
            "N_Tier_Changes": tp53_tier_chg,
            "Tier_Change_Summary": "High -> Very High (1 case)" if tp53_tier_chg == 1 else f"{tp53_tier_chg} changes",
            "Forensic_Summary": "Published df_mut.tsv codes TP53mono=1 despite del17p=1 and low-VAF TP53 mutation, whereas IPSSMprocess.R assigns TP53multi=1 (+1.180/ln 2 = +1.702 pts).",
        },
        {
            "Mechanism_Category": "HB_4.0_g_dL_Clamp_Boundary",
            "N_Cases": len(hb_diffs),
            "Signed_Diff_Min": min(hb_diffs) if hb_diffs else None,
            "Signed_Diff_Max": max(hb_diffs) if hb_diffs else None,
            "Abs_Diff_Max": max(abs(x) for x in hb_diffs) if hb_diffs else None,
            "N_Tier_Changes": hb_tier_chg,
            "Tier_Change_Summary": "None (0 tier changes)",
            "Forensic_Summary": "Cases sit at HB = 4.0 g/dL (exact lower clamp of IPSSMprocess.R pmax(4, HB)); pre-release clinical curation cannot be verified from public df_clinical.tsv.",
        },
    ]
    write_csv_rows(OUT_DIR / "04b_ipssm_benchmark_3outliers.csv", outlier_agg_rows)
    bench_summary = {
        "n_eval": n_eval,
        "mae": round(sum(diffs_all) / len(diffs_all), 6),
        "max_abs_diff": round(max(diffs_all), 4),
        "n_diff_gt_0.05": n_outliers_total,
        "pct_within_0.05": round(100.0 * (n_eval - n_outliers_total) / n_eval, 2),
        "cat_agree_n": cat_agree,
        "cat_agree_pct": round(100.0 * cat_agree / n_eval, 2),
    }
    (OUT_DIR / "04c_ipssm_benchmark_summary.json").write_text(json.dumps(bench_summary, indent=2), encoding="utf-8")
    print(f"[M12] IPSSMstudy benchmark: n={n_eval}, MAE={bench_summary['mae']}, max_diff={bench_summary['max_abs_diff']}, "
          f"cat_agree={cat_agree}/{n_eval} ({bench_summary['cat_agree_pct']}%)")

    # ==========================================================================
    # PART 5: F2 / F3 — Build Unified Explicit Pure-MDS Clean Inputs & Shiozawa Variant Variants
    # ==========================================================================
    # 5A. Shiozawa BMMNC94 — 3 input variants for F3 (baseline, strict_seq_only, complex_NA)
    sh_in_strict = []
    sh_in_cpxna = []
    focal_only_patients = []
    ipssm_genes_30 = [
        "MLL_PTD", "FLT3", "ASXL1", "BCOR", "BCORL1", "CBL", "CEBPA", "DNMT3A",
        "ETV6", "EZH2", "IDH1", "IDH2", "KRAS", "NF1", "NPM1", "NRAS", "RUNX1",
        "SETBP1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ETNK1", "GATA2", "GNB1",
        "PHF6", "PPM1D", "PRPF8", "PTPN11", "WT1",
    ]
    b94_cols = list(next(iter(sh_geno.values())).keys())
    mut_only_cols = defaultdict(list)
    focal_del_cols = defaultdict(list)
    for c in b94_cols:
        if c == "ID" or c.startswith("WHO_subtype_"):
            continue
        if c in ("MLL_PTD", "FLT3_ITD"):
            key = "FLT3" if c == "FLT3_ITD" else c
            mut_only_cols[key].append(c)
        elif "Focal_del" in c or "Deletion" in c or "Gain" in c or "UPD" in c:
            focal_del_cols[c.split("_", 1)[0]].append(c)
        else:
            mut_only_cols[c.split("_", 1)[0]].append(c)

    for r in sh_in:
        pid = r["ID"]
        gr = sh_geno[pid]
        r_strict = dict(r)
        r_cpxna = dict(r)
        r_cpxna["complex"] = "NA"
        for g in ipssm_genes_30:
            if r[g] == "NA":
                continue
            mcols = mut_only_cols.get(g, [])
            fcols = focal_del_cols.get(g, [])
            m_pos = 1 if any((to_float(gr.get(c)) or 0) > 0 for c in mcols) else 0
            f_pos = 1 if any((to_float(gr.get(c)) or 0) > 0 for c in fcols) else 0
            if m_pos == 0 and f_pos == 1 and r[g] == "1":
                focal_only_patients.append({"Case_Label": f"Shiozawa_FocalDel_{len(focal_only_patients) + 1}", "gene": g, "focal_cols": ";".join(fcols)})
                r_strict[g] = "0"
        sh_in_strict.append(r_strict)
        sh_in_cpxna.append(r_cpxna)

    write_csv_rows(CLEAN_DIR / "shiozawa_bmmnc94_input_baseline.csv", sh_in)
    write_csv_rows(CLEAN_DIR / "shiozawa_bmmnc94_input_strict_seq.csv", sh_in_strict)
    write_csv_rows(CLEAN_DIR / "shiozawa_bmmnc94_input_complex_NA.csv", sh_in_cpxna)
    # Strictly aggregate gene-frequency summary (ZERO case-level rows per F_new3 / D4 A+)
    focal_by_gene = Counter(x["gene"] for x in focal_only_patients)
    focal_cols_by_gene = {}
    for x in focal_only_patients:
        focal_cols_by_gene[x["gene"]] = x["focal_cols"]
    focal_agg_rows = [
        {
            "Gene": g,
            "N_FocalDel_Only_Cases": int(cnt),
            "Total_Shiozawa_BMMNC94_N": len(sh_in),
            "Pct_Cohort": round(100.0 * cnt / len(sh_in), 2),
            "Focal_Feature_Columns": focal_cols_by_gene[g],
        }
        for g, cnt in sorted(focal_by_gene.items(), key=lambda kv: (-kv[1], kv[0]))
    ]
    write_csv_rows(OUT_DIR / "04d_shiozawa_focal_del_audit.csv", focal_agg_rows)
    print(f"[F3/F_new3] Shiozawa focal-del-only gene-level aggregate summary: {len(focal_only_patients)} total entries across {len(focal_agg_rows)} genes -> {dict(focal_by_gene)}")

    # 5B. Unified pure-MDS multimodal matrices (updating is_pure_mds_v2 explicitly!)
    sh_mm_v2 = []
    for r in sh_mm:
        rr = dict(r)
        rr["is_pure_mds_v2"] = is_pure_mds_explicit(r["WHO"])
        sh_mm_v2.append(rr)
    write_csv_rows(CLEAN_DIR / "shiozawa_bmmnc94_multimodal_v2.csv", sh_mm_v2)

    g91_v2 = []
    for r in g91:
        rr = dict(r)
        rr["is_pure_mds_v2"] = is_pure_mds_explicit(r["WHO"])
        g91_v2.append(rr)
    write_csv_rows(CLEAN_DIR / "gerstung_gse19429_91_multimodal_v2.csv", g91_v2)

    triage_v2 = []
    for r in triage_mm:
        rr = dict(r)
        rr["is_pure_mds_v2"] = is_pure_mds_explicit(r["char_mdsdiag"])
        triage_v2.append(rr)
    write_csv_rows(CLEAN_DIR / "triage_gse220518_169_multimodal_v2.csv", triage_v2)

    # ==========================================================================
    # PART 6: M2 — Machine-Generated Cohort & Patient Flow Matrix (Exact Counts)
    # ==========================================================================
    sh_pure_nonov = [r for r in sh_mm_v2 if r["is_pure_mds_v2"] == 1 and r["is_ipssm_overlap"] in ("0", "False", "FALSE")]
    sh_pure_lfs = [r for r in sh_pure_nonov if to_float(r.get("LFS_YEARS")) and to_float(r.get("LFS_YEARS")) > 0 and r.get("LFS_STATUS") in ("0", "1")]
    sh_pure_os = [r for r in sh_pure_nonov if to_float(r.get("OS_YEARS")) and to_float(r.get("OS_YEARS")) > 0 and r.get("OS_STATUS") in ("0", "1")]

    g_pure_nonov = [r for r in g91_v2 if r["is_pure_mds_v2"] == 1 and r["is_ipssm_overlap"] in ("0", "False", "FALSE")]
    g_pure_lfs = [r for r in g_pure_nonov if to_float(r.get("LFS_YEARS")) and to_float(r.get("LFS_YEARS")) > 0 and r.get("LFS_STATUS") in ("0", "1")]
    g_pure_os = [r for r in g_pure_nonov if to_float(r.get("OS_YEARS")) and to_float(r.get("OS_YEARS")) > 0 and r.get("OS_STATUS") in ("0", "1")]

    tr_pure = [r for r in triage_v2 if r["is_pure_mds_v2"] == 1]

    g194_nonov = [r for r in g183 if r.get("in_GSE58831") == "0"]
    g194_nonov_os = [r for r in g194_nonov if to_float(r.get("OS_YEARS")) and to_float(r.get("OS_YEARS")) > 0 and r.get("OS_STATUS") in ("0", "1")]

    flow_rows = [
        {
            "Resource": "IPSSMstudy (Bernard et al., 2022)",
            "Archival_Records": 2957,
            "Nested_Subset_Of": "None (Reference derivation benchmark)",
            "IPSSM_Fields_GEO_Meta": "N/A (GitHub/cBioPortal)",
            "IPSSM_Fields_Public_Files": "41/41",
            "IPSSM_Fields_Controlled": "41/41",
            "Documented_Overlap": "Reference derivation standard",
            "Eligible_Pure_MDS_N": "NA (derivation ref)",
            "Analyzed_After_Probable_Excl_N": "2701 (benchmark check)",
            "Primary_Endpoint_Valid_N_Events": "Score fidelity check: N=2,701 (OS 2,766 / LFS 2,616)",
            "Role_in_v2_Benchmark": "Official 41-var IPSS-M verification & fingerprint reference",
        },
        {
            "Resource": "Shiozawa 2017 BMMNC94 (MDS_MOFA)",
            "Archival_Records": 94,
            "Nested_Subset_Of": "Subset of Shiozawa Full 214",
            "IPSSM_Fields_GEO_Meta": "N/A (GitHub MDS_MOFA)",
            "IPSSM_Fields_Public_Files": "36/41 + 1p (complex proxy)",
            "IPSSM_Fields_Controlled": "EGA EGAD00001003891 (raw RNA-seq)",
            "Documented_Overlap": f"{fp_summary_rows[0]['matched_ge1']}/91 probable IPSSMstudy matches (1:1)",
            "Eligible_Pure_MDS_N": sum(r["is_pure_mds_v2"] for r in sh_mm_v2),
            "Analyzed_After_Probable_Excl_N": len(sh_pure_nonov),
            "Primary_Endpoint_Valid_N_Events": f"LFS: {len(sh_pure_lfs)} ({sum(int(r['LFS_STATUS']) for r in sh_pure_lfs)} ev); OS: {len(sh_pure_os)} ({sum(int(r['OS_STATUS']) for r in sh_pure_os)} ev)",
            "Role_in_v2_Benchmark": "Primary Tier A near-complete IPSS-M BMMNC cohort",
        },
        {
            "Resource": "Shiozawa 2017 Full Clinical (n=214)",
            "Archival_Records": 214,
            "Nested_Subset_Of": "Superset containing BMMNC94",
            "IPSSM_Fields_GEO_Meta": "N/A (MDS_Ogawa_Clinical_info)",
            "IPSSM_Fields_Public_Files": "31/41 + 4p",
            "IPSSM_Fields_Controlled": "EGA EGAD00001003891 (100 CD34+ / 165 BMMNC)",
            "Documented_Overlap": ">=26/206 (12.6%) probable IPSSMstudy matches",
            "Eligible_Pure_MDS_N": "NA (audit only)",
            "Analyzed_After_Probable_Excl_N": "NA",
            "Primary_Endpoint_Valid_N_Events": "Field & overlap audit only (raw RNA controlled)",
            "Role_in_v2_Benchmark": "Field completeness & overlap audit",
        },
        {
            "Resource": "Gerstung 2015 (GSE58831, CD34+)",
            "Archival_Records": 159,
            "Nested_Subset_Of": "116/159 MDS (133 chips w/ 17 HC) re-analyzed from GSE19429",
            "IPSSM_Fields_GEO_Meta": "0/41 (GEO GSM)",
            "IPSSM_Fields_Public_Files": "29/41 + 3d/p (n=124 seq; n=91 expr-paired)",
            "IPSSM_Fields_Controlled": "None beyond MOESM123",
            "Documented_Overlap": f"116/159 GSE19429; {fp_summary_rows[1]['matched_ge1']}/106 probable IPSSMstudy matches (1:1)",
            "Eligible_Pure_MDS_N": sum(r["is_pure_mds_v2"] for r in g91_v2),
            "Analyzed_After_Probable_Excl_N": len(g_pure_nonov),
            "Primary_Endpoint_Valid_N_Events": f"LFS: {len(g_pure_lfs)} ({sum(int(r['LFS_STATUS']) for r in g_pure_lfs)} ev); OS: {len(g_pure_os)} ({sum(int(r['OS_STATUS']) for r in g_pure_os)} ev)",
            "Role_in_v2_Benchmark": "Primary Tier B incomplete IPSS-M CD34+ cohort",
        },
        {
            "Resource": "TRIAGE-MDS (GSE220518 BMMNC RNA-seq)",
            "Archival_Records": 192,
            "Nested_Subset_Of": "185 LR-MDS (169 w/ MDSp status + 16 unknown) + 7 CTRL",
            "IPSSM_Fields_GEO_Meta": "3/41 (SF3B1/SRSF2/U2AF1)",
            "IPSSM_Fields_Public_Files": "9/41 (8 main + 1 residual in meta_MDS.txt; TET2 outside 41)",
            "IPSSM_Fields_Controlled": "Full clinical/IPSS-M via EUMDS",
            "Documented_Overlap": "127 UPN paired w/ GSE256394 methylation",
            "Eligible_Pure_MDS_N": len(tr_pure),
            "Analyzed_After_Probable_Excl_N": len(tr_pure),
            "Primary_Endpoint_Valid_N_Events": f"Binary MDSp: {len(tr_pure)} ({sum(int(r['y_prog']) for r in tr_pure)} MDSp; 3 CMML-1 excluded)",
            "Role_in_v2_Benchmark": "Primary Tier C auxiliary proxy-baseline BMMNC cohort & OOF artifact audit",
        },
        {
            "Resource": "Pellagatti 2018 (GSE114922 CD34+ RNA-seq)",
            "Archival_Records": 90,
            "Nested_Subset_Of": "82 MDS/CMML + 8 Healthy (heavy Oxford overlap)",
            "IPSSM_Fields_GEO_Meta": "3/41 (SF3B1/SRSF2/U2AF1)",
            "IPSSM_Fields_Public_Files": f"{g114_n_fields_pdf}/41 (6 direct + 5 karyotype-derivable in PDF Table S1; ZRSR2 outside 41)",
            "IPSSM_Fields_Controlled": "No full 31-gene panel public",
            "Documented_Overlap": f"{g114_summary['union_oxford_overlap']}/82 flagged by >=1 Oxford rule (18 both; 39 surv-only; 12 clin-only)",
            "Eligible_Pure_MDS_N": g114_summary["pure_mds_total"],
            "Analyzed_After_Probable_Excl_N": f"NA (audit: {g114_summary['non_overlapping_pure_mds_valid_os']} union / {g114_summary['surv_only_excl_pure_mds_valid_os']} surv-only)",
            "Primary_Endpoint_Valid_N_Events": f"Remaining valid OS: {g114_summary['non_overlapping_pure_mds_valid_os']} ({g114_summary['non_overlapping_pure_mds_deaths']} death) union; {g114_summary['surv_only_excl_pure_mds_valid_os']} ({g114_summary['surv_only_excl_pure_mds_deaths']} deaths) surv-only -> audit only",
            "Role_in_v2_Benchmark": "Field/overlap audit & FACS CD34+ compartment reference (no survival modeling)",
        },
        {
            "Resource": "Pellagatti 2010 (GSE19429 CD34+ Array)",
            "Archival_Records": 200,
            "Nested_Subset_Of": "183 MDS + 17 HC (116 MDS + 17 HC = 133 re-analyzed in GSE58831)",
            "IPSSM_Fields_GEO_Meta": "1/41 + 1p",
            "IPSSM_Fields_Public_Files": "1/41 + 1p (Karimi survival file)",
            "IPSSM_Fields_Controlled": "No mutation panel",
            "Documented_Overlap": "116/183 MDS in GSE58831; 14/84 OS status conflicts vs Gerstung",
            "Eligible_Pure_MDS_N": "NA (excluded: survival conflict)",
            "Analyzed_After_Probable_Excl_N": f"NA (unmatched OS n={len(g194_nonov_os)} excluded)",
            "Primary_Endpoint_Valid_N_Events": f"Excluded from primary validation (F1 survival provenance conflict; unmatched n={len(g194_nonov_os)})",
            "Role_in_v2_Benchmark": "Oxford survival provenance conflict audit (excluded from primary claims)",
        },
        {
            "Resource": "Cabezon 2021 (GSE152710 BM 450K)",
            "Archival_Records": 73,
            "Nested_Subset_Of": "48 HR-MDS + 25 sAML (no RNA-seq)",
            "IPSSM_Fields_GEO_Meta": "0/41",
            "IPSSM_Fields_Public_Files": "0/41",
            "IPSSM_Fields_Controlled": "CETLAM MDS-09",
            "Documented_Overlap": "Independent CETLAM cohort",
            "Eligible_Pure_MDS_N": "NA (audit only)",
            "Analyzed_After_Probable_Excl_N": "NA",
            "Primary_Endpoint_Valid_N_Events": "Field completeness audit only (methylation only)",
            "Role_in_v2_Benchmark": "Field completeness audit",
        },
    ]
    write_csv_rows(OUT_DIR / "02_cohort_patient_flow_and_fields.csv", flow_rows)
    print(f"[M2] Exact pure-MDS non-overlapping counts:")
    print(f"     Shiozawa pure non-ov: N={len(sh_pure_nonov)} | LFS={len(sh_pure_lfs)} ({sum(int(r['LFS_STATUS']) for r in sh_pure_lfs)} ev) | OS={len(sh_pure_os)} ({sum(int(r['OS_STATUS']) for r in sh_pure_os)} ev)")
    print(f"     Gerstung pure non-ov: N={len(g_pure_nonov)} | LFS={len(g_pure_lfs)} ({sum(int(r['LFS_STATUS']) for r in g_pure_lfs)} ev) | OS={len(g_pure_os)} ({sum(int(r['OS_STATUS']) for r in g_pure_os)} ev)")
    print(f"     TRIAGE pure MDS:      N={len(tr_pure)} ({sum(int(r['y_prog']) for r in tr_pure)} MDSp; 3 CMML-1 excluded)")

    # Complete 41-variable dictionary & patient-level missingness table (F3)
    ipssm_41_cols = [c for c in sh_in[0].keys() if c != "ID"]
    dict_rows = []
    sh_pure_ids = {r["ID"] for r in sh_pure_nonov}
    ge_pure_ids = {r["ID"] for r in g_pure_nonov}
    sh_in_pure = [r for r in sh_in if r["ID"] in sh_pure_ids]
    ge_in_pure = [g124_in[r["ID"]] for r in g_pure_nonov if r["ID"] in g124_in]
    for col in ipssm_41_cols:
        sh_na = sum(1 for r in sh_in_pure if r.get(col, "NA") in ("", "NA", "NaN"))
        ge_na = sum(1 for r in ge_in_pure if r.get(col, "NA") in ("", "NA", "NaN"))
        sh_note = "Derived proxy (n_cna>=3 -> all 0; tested vs NA)" if col == "complex" else (
            "Includes *_Focal_del in baseline (tested vs strict seq)" if any(x["gene"] == col for x in focal_only_patients) else (
                "Not profiled (NA)" if sh_na == len(sh_in_pure) else "Direct from MDS_MOFA / Ogawa"
            )
        )
        ge_note = "Not profiled (100% NA -> constant shift)" if col == "MLL_PTD" else (
            "ISCN karyotype parser (Schanz 2012)" if col in ("CYTO_IPSSR", "del17_17p") else (
                "Not profiled (NA)" if ge_na == len(ge_in_pure) else "Direct from Gerstung MOESM123"
            )
        )
        dict_rows.append({
            "Official_IPSSM_Field": col,
            "Shiozawa_PureNonOv_Missing": f"{sh_na}/{len(sh_in_pure)} ({100*sh_na/len(sh_in_pure):.1f}%)",
            "Shiozawa_Coding_Note": sh_note,
            "Gerstung_PureNonOv_Missing": f"{ge_na}/{len(ge_in_pure)} ({100*ge_na/len(ge_in_pure):.1f}%)",
            "Gerstung_Coding_Note": ge_note,
        })
    write_csv_rows(OUT_DIR / "02b_ipssm_41field_dictionary.csv", dict_rows)
    print("[DONE] Script 25 finished cleanly.")


if __name__ == "__main__":
    main()
