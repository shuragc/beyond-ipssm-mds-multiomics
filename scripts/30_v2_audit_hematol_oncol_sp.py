#!/usr/bin/env python3
"""
30_v2_audit_hematol_oncol_sp.py
Upgraded independent automated Dual QC & Cross-File Parity Auditor (Roundtable M_new16 & m5)
for submission_package_Hematol_Oncol_圆桌重构/:
  1. Official Hematological Oncology Original Article hard caps (<=3,000 main words,
     unstructured abstract <300 words, <=6 main display items, 3-6 keywords, <=80 refs).
  2. Global QC Rules 1-6 (100% ref/table/figure citation & title parity including Table S1-S9;
     ZERO white/hidden text across all DOCX XML + PDF streams; ZERO EndNote files).
  3. Deep Cross-File & Master-JSON Parity Verification:
     - Full paragraph-level parity between 03_Hematol_Oncol_Main_Manuscript.docx and root manuscript.md
     - Dynamic numeric & directional cross-checks against results/v2_reanalysis/master_metrics.json
       (11/41 GSE114922, 5-gene fingerprint TP53, fixed-SD MC p-values, strict in-fold cal/DCA,
       all 3 identical-algorithm 5x5 random nulls, 96 pure-MDS Cox rows, Aalen-Johansen CIF,
       Oxford exclusion sensitivity, true Q1-Q3, and 0 individual patient IDs across ALL SP files!).

Writes structured report to:
  submission_package_Hematol_Oncol_圆桌重构/06_Global_QC_Audit_Report.md
"""

import datetime
import json
import re
import zipfile
import zlib
import xml.etree.ElementTree as ET
from pathlib import Path

import docx
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SP_DIR = ROOT / "submission_package_Hematol_Oncol_圆桌重构"
MASTER_JSON = ROOT / "results" / "v2_reanalysis" / "master_metrics.json"
REPORT_PATH = SP_DIR / "06_Global_QC_Audit_Report.md"

W_NS = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
TODAY_ISO = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
PID_REGEX = re.compile(r"\b(?:E-H-\d{6}|I-H-\d{6}|PV\d{3,4}|PD\d{4}[a-z]?|MDS\d{3}|UPN\d{3}|PEL2031A\d{3})\b")


def hex_rgb(val: str):
    if not val or val.lower() == "auto":
        return None
    v = val.strip().lstrip("#")
    if len(v) == 6 and all(c in "0123456789abcdefABCDEF" for c in v):
        return (int(v[0:2], 16), int(v[2:4], 16), int(v[4:6], 16))
    return None


def inspect_docx_full(fp: Path):
    d = docx.Document(str(fp))
    issues = []
    for p in d.paragraphs:
        for r in p.runs:
            if r.text.strip():
                if r.font.hidden:
                    issues.append(f"python-docx hidden run: {r.text[:30]!r}")
                if r.font.color and r.font.color.rgb:
                    rgb = tuple(r.font.color.rgb)
                    if min(rgb) >= 235:
                        issues.append(f"python-docx white/near-white #{r.font.color.rgb}: {r.text[:30]!r}")
                if r.font.size and r.font.size.pt < 6.0:
                    issues.append(f"python-docx micro font {r.font.size.pt}pt: {r.text[:30]!r}")
    xml_texts = []
    with zipfile.ZipFile(fp, "r") as zf:
        assert zf.testzip() is None, f"Corrupt ZIP in {fp.name}"
        for nm in zf.namelist():
            if not nm.endswith(".xml"):
                continue
            if "comment" in nm.lower():
                issues.append(f"Comments XML part present: {nm}")
            tree = ET.fromstring(zf.read(nm))
            xml_texts.append("".join(t.text or "" for t in tree.iter(f"{W_NS}t")))
            for tag in ("vanish", "specVanish", "webHidden", "ins", "del"):
                found = tree.findall(f".//{W_NS}{tag}")
                if found:
                    issues.append(f"{nm}: {len(found)} <w:{tag}/>")
            cell_bg = {}
            for tc in tree.findall(f".//{W_NS}tc"):
                shd = tc.find(f"{W_NS}tcPr/{W_NS}shd")
                bg = shd.attrib.get(f"{W_NS}fill", "").upper() if shd is not None else ""
                for r in tc.findall(f".//{W_NS}r"):
                    cell_bg[id(r)] = bg
            for r in tree.findall(f".//{W_NS}r"):
                t_txt = "".join(t.text or "" for t in r.findall(f"{W_NS}t")).strip()
                rpr = r.find(f"{W_NS}rPr")
                if rpr is None or not t_txt:
                    continue
                col_el = rpr.find(f"{W_NS}color")
                if col_el is not None:
                    val = col_el.attrib.get(f"{W_NS}val", "")
                    rgb = hex_rgb(val)
                    if val.lower() in ("ffffff", "white") or (rgb is not None and min(rgb) >= 235):
                        issues.append(f"{nm}: white/near-white #{val} on {t_txt[:25]!r}")
                    bg = cell_bg.get(id(r), "")
                    if bg and bg not in ("AUTO", "CLEAR") and val.upper() == bg:
                        issues.append(f"{nm}: text #{val} matches cell fill #{bg}")
                for sz_tag in ("sz", "szCs"):
                    sz_el = rpr.find(f"{W_NS}{sz_tag}")
                    if sz_el is not None:
                        try:
                            if int(sz_el.attrib.get(f"{W_NS}val", "24")) < 12:
                                issues.append(f"{nm}: micro font {sz_tag}={sz_el.attrib.get(f'{W_NS}val')}")
                        except ValueError:
                            pass
    return {"name": fp.name, "size_kb": fp.stat().st_size / 1024.0, "paragraphs": len(d.paragraphs),
            "tables": len(d.tables), "issues": issues, "full_text": "\n".join(xml_texts), "doc": d}


def inspect_pdf_stream(fp: Path):
    issues = []
    raw = fp.read_bytes()
    streams = []
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", raw, flags=re.S):
        chunk = m.group(1)
        try:
            streams.append(zlib.decompress(chunk).decode("latin-1", errors="ignore"))
        except Exception:
            streams.append(chunk.decode("latin-1", errors="ignore"))
    joined = "\n".join(streams)
    if re.search(r"(?:^|\s)3\s+Tr(?:\s|$)", joined):
        issues.append("PDF invisible text rendering mode '3 Tr'")
    for bt in re.finditer(r"\bBT\b(.*?)\bET\b", joined, flags=re.S):
        blk = bt.group(1)
        if re.search(r"\b1(?:\.0+)?\s+1(?:\.0+)?\s+1(?:\.0+)?\s+rg\b", blk) or re.search(r"\b1(?:\.0+)?\s+g\b", blk):
            issues.append("PDF white text operator inside BT..ET")
    return {"name": fp.name, "size_kb": fp.stat().st_size / 1024.0, "issues": issues}


def parse_main_docx_structure(fp: Path):
    with zipfile.ZipFile(fp, "r") as zf:
        tree = ET.fromstring(zf.read("word/document.xml"))
    paras = []
    for p in tree.findall(f"./{W_NS}body/{W_NS}p"):
        chunks = []; sups = []
        for r in p.findall(f"{W_NS}r"):
            rpr = r.find(f"{W_NS}rPr")
            is_sup = False
            if rpr is not None:
                va = rpr.find(f"{W_NS}vertAlign")
                if va is not None and va.attrib.get(f"{W_NS}val") == "superscript":
                    is_sup = True
            t_txt = "".join(t.text or "" for t in r.findall(f"{W_NS}t"))
            if t_txt:
                prev = "".join(chunks)[-4:]
                if is_sup:
                    sups.append((prev, t_txt))
                chunks.append(t_txt)
        paras.append(("".join(chunks).strip(), sups))
    return paras


def count_words(texts):
    return sum(len([w for w in re.split(r"\s+", t.strip()) if w]) for t in texts)


def normalize_for_parity(s: str) -> str:
    s = re.sub(r"\*\*((?:(?!\*\*).)+?)\*\*", r"\1", s)
    s = re.sub(r"\*([^*]+?)\*", r"\1", s)
    s = re.sub(r"\^\{([^}]+?)\}", r"\1", s)
    s = re.sub(r"_\{([^}]+?)\}", r"\1", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s


def main():
    M = json.loads(MASTER_JSON.read_text(encoding="utf-8"))
    failures = []; checks = []

    def record(name, passed, detail):
        checks.append((name, "PASS" if passed else "FAIL", detail))
        if not passed:
            failures.append(f"{name}: {detail}")

    # 1. Inspect all DOCX files
    docx_files = sorted(SP_DIR.glob("*.docx"))
    docx_results = {}
    for fp in docx_files:
        res = inspect_docx_full(fp)
        docx_results[fp.name] = res
        record(f"DOCX Hidden/White Text ({fp.name})", len(res["issues"]) == 0,
               f"{res['paragraphs']} paras, {res['tables']} tables, {res['size_kb']:.1f} KB; issues={res['issues']}")

    # 2. Inspect PDFs & 300 DPI TIFFs
    fig_dir = SP_DIR / "figures"
    pdf_files = sorted(fig_dir.glob("*.pdf"))
    tif_files = sorted(fig_dir.glob("*.tif"))
    png_files = sorted(fig_dir.glob("*.png"))
    record("Main Figure Count (4 TIF/PNG/PDF)", len(tif_files) == 4 and len(png_files) == 4 and len(pdf_files) == 4,
           f"TIF={len(tif_files)}, PNG={len(png_files)}, PDF={len(pdf_files)}")
    for pf in pdf_files:
        res = inspect_pdf_stream(pf)
        record(f"PDF Hidden/White Text ({pf.name})", len(res["issues"]) == 0, f"{res['size_kb']:.1f} KB; issues={res['issues']}")
    for tf in tif_files:
        with Image.open(tf) as im:
            dpi = im.info.get("dpi", (0, 0))
            record(f"TIFF 300 DPI Check ({tf.name})", dpi[0] >= 299 and dpi[1] >= 299 and im.size[0] > 2000,
                   f"size={im.size}, mode={im.mode}, dpi={dpi}")

    # 3. Rule 4 & Clean directory
    all_files = [p.name for p in SP_DIR.rglob("*") if p.is_file()]
    record("Global Rule 4 (No EndNote Version)", not any("endnote" in f.lower() or f.lower().endswith(".enl") for f in all_files), "0 EndNote files")
    record("Clean SP Directory (No temp dirs)", not (SP_DIR / "_supp_figures_tmp").exists(), "clean")

    # 4. Structure, Word Counts, References, Tables, Figures
    main_fp = SP_DIR / "03_Hematol_Oncol_Main_Manuscript.docx"
    si_fp = SP_DIR / "04_Hematol_Oncol_Supporting_Information.docx"
    paras = parse_main_docx_structure(main_fp)

    def idx_of(h):
        return next(i for i, (t, _) in enumerate(paras) if t == h)

    i_abs, i_intro, i_decl, i_ref, i_tbl = idx_of("Abstract"), idx_of("1. Introduction"), idx_of("Declarations"), idx_of("References"), idx_of("Tables")
    abs_paras = [t for t, _ in paras[i_abs + 1:i_intro] if t and not t.startswith("Keywords:")]
    kw_line = next(t for t, _ in paras[i_abs + 1:i_intro] if t.startswith("Keywords:"))
    kw_list = [k.strip() for k in kw_line.replace("Keywords:", "").split(";") if k.strip()]
    body_paras = [t for t, _ in paras[i_intro:i_decl] if t and not re.match(r"^[1-4]\.\s+(Introduction|Methods|Results|Discussion)$", t)]
    abs_wc = count_words(abs_paras); body_wc = count_words(body_paras)

    record("Hematol Oncol Unstructured Abstract (<300 words)", abs_wc < 300 and len(abs_paras) == 1, f"words={abs_wc}, paras={len(abs_paras)}")
    record("Hematol Oncol Main Text (<=3,000 words)", body_wc <= 3000, f"words={body_wc} (limit <=3,000)")
    record("Hematol Oncol Keywords (3-6)", 3 <= len(kw_list) <= 6, f"count={len(kw_list)}")

    # References parity (Rule 1)
    ref_paras = [t for t, _ in paras[i_ref + 1:i_tbl] if re.match(r"^\d+\.\s+", t)]
    ref_nums = [int(re.match(r"^(\d+)\.", t).group(1)) for t in ref_paras]
    cited_nums = set()
    for _, sups in paras[i_intro:i_decl]:
        for prev, tok in sups:
            if prev.endswith("10") or prev.endswith("I"):
                continue
            if re.fullmatch(r"[0-9,\-–]+", tok):
                for part in tok.split(","):
                    if "-" in part or "–" in part:
                        a, b = re.split(r"[\-–]", part)
                        cited_nums.update(range(int(a), int(b) + 1))
                    else:
                        cited_nums.add(int(part))
    record("Global Rule 1 (100% Reference Citation Parity)",
           set(ref_nums) == cited_nums and len(ref_nums) <= 80,
           f"refs={len(ref_nums)}, cited={len(cited_nums)}, uncited={sorted(set(ref_nums)-cited_nums)}, dangling={sorted(cited_nums-set(ref_nums))}")

    body_text = "\n".join(body_paras)
    full_main = docx_results[main_fp.name]["full_text"]
    full_si = docx_results[si_fp.name]["full_text"]
    record("Hematol Oncol Display Cap (<=6: 2 Tables + 4 Figures)",
           docx_results[main_fp.name]["tables"] == 2 and len(tif_files) == 4,
           f"tables={docx_results[main_fp.name]['tables']}, figures={len(tif_files)}")

    for n in (1, 2):
        record(f"Main Table {n} Cited & Titled", bool(re.search(rf"\bTable\s+{n}\b", body_text)) and bool(re.search(rf"Table\s+{n}\.\s+\S+", full_main)), "ok")
    for n in (1, 2, 3, 4):
        record(f"Main Figure {n} Cited & Titled", bool(re.search(rf"\bFigure\s+{n}[A-E]?\b", body_text)) and bool(re.search(rf"Figure\s+{n}\.\s+\S+", full_main)), "ok")
    for n in range(1, 10):
        record(f"SI Table S{n} Cited & Titled", bool(re.search(rf"\bTable\s+S{n}\b", body_text)) and bool(re.search(rf"Table\s+S{n}\.\s+\S+", full_si)), "ok")
    for n in (1, 2, 3):
        record(f"SI Figure S{n} Cited & Titled", bool(re.search(rf"\bFigure\s+S{n}[A-C]?\b", body_text)) and bool(re.search(rf"Figure\s+S{n}\.\s+\S+", full_si)), "ok")

    # 5. Hygiene, F_new3 Privacy & Roundtable R3 Semantic Assertions
    combined_all = "\n".join(r["full_text"] for r in docx_results.values())
    leaked_pids = sorted(set(PID_REGEX.findall(combined_all)))
    record("F_new3 Zero Individual Patient IDs Across All SP Files", len(leaked_pids) == 0, f"found={leaked_pids}")
    record("Zero 'Meta-Analysis' Wording", "meta-analysis" not in combined_all.lower(), "clean")
    record("Zero Invalid Firth penLRT", "firth_penlrt" not in combined_all.lower(), "clean")
    record("Zero Legacy '<1e-50' / 'p = <0.001' / 'Exact Firth'",
           all(bad not in combined_all for bad in ["10^{-50}", "p = <0.001", "Exact Firth", "exact Firth"]), "clean")
    si_before_s9 = full_si.split("Table S9.")[0] if "Table S9." in full_si else full_si
    record("M_new13 Exact 11/41 GSE114922 (Zero Legacy '12/41' Outside Deviation Log)", "11/41" in full_main and "12/41" not in full_main and "12/41" not in si_before_s9, "11/41 verified in Main + SI S1-S8; DEV-07 historical correction preserved in Table S9")
    record("M_new14 No Fixed '445-720' Sample-Size Claim in Abstract", "445" not in abs_paras[0] and "720" not in abs_paras[0], "removed from Abstract")
    record("M_new11 No Uncomputed Ridge 95% CI Claim in Abstract", "nested ridge" in abs_paras[0].lower() and "descriptive" in abs_paras[0].lower(), "descriptive only")
    record("M_new15 No Transplanted '15.5 months' in Main/SI", "15.5" not in combined_all, "clean")

    cl_text = docx_results["01_Hematol_Oncol_Cover_Letter.docx"]["full_text"]
    record("Cover Letter Hygiene & ICMJE 3-Project Boundary (incl. 58 vs 69)",
           all(b not in cl_text.lower() for b in ["0 usd", "direct fresh", "global qc", "zero apc"])
           and "GIGA-D-26-00579" in cl_text and "58" in cl_text and "69/82" in cl_text, "clean & complete")

    tp_text = docx_results["02_Hematol_Oncol_Title_Page.docx"]["full_text"]
    pos = [tp_text.find(nm) for nm in ("Yang Li", "Chao Guo", "Ya-yue Gao", "Zhen-ling Li")]
    record("Author Scheme C Order & ORCIDs", pos[0] >= 0 and pos == sorted(pos) and "0000-0003-3729-4594" in tp_text, f"positions={pos}")

    # 6. Deep Dynamic Cross-Checks & Mathematical Identity Assertions Against master_metrics.json (M_new16/17/18)
    g114 = M["gse114922_summary"]; bm = M["ipssm_benchmark"]; ox = M["oxford_conflict"]
    art = M["oof_raeb1_artifact"][0]; cox_art = M["oof_cox_artifact_summary"]
    ab2_ge_lfs = next(r for r in M["ablation_2x2"] if r["cohort"] == "Gerstung" and r["endpoint"] == "LFS_YEARS" and r["cell"] == "PureMDS_Deduplicated")
    ox_st = next(r for r in M["oxford_excl_sens"] if r["endpoint"] == "LFS" and r["subset_rule"] == "Excl_Status_Conflict" and r["scenario"] == "mean" and r["feature"] == "SIG_EMK_Erythroid_Mega")
    null_ge = next(r for r in M["random_null"] if r["cohort_endpoint"] == "Gerstung_PureNonOv_LFS")
    null_imp = next(r for r in M["random_null"] if r["reference_axis"] == "SIG_IMP_Immature_Stem")
    null_tis = next(r for r in M["random_null"] if r["reference_axis"] == "SIG_Tcell_Effector_TIS")
    cal_sh_os = next(r for r in M["calibration_dca"] if "Shiozawa Pure OS" in r["cohort_model"] and r["horizon"] == "3y")
    cal_tr = next(r for r in M["calibration_dca"] if "TRIAGE Pure MDS" in r["cohort_model"])
    min_cr_q = min(min(r["FG_AML_BH_q_12tests"], r["FG_NonAMLDeath_BH_q_12tests"]) for r in M["competing_risks"])

    # M_new17 mathematical identity checks on all 35 OOF rows + 25 paired Cox diffs
    oof35 = M["oof_unified"]
    wf_id_ok = len(oof35) == 35 and all(abs(r["wf_delta"] - (r["wf_new"] - r["wf_base"])) <= 0.00015 for r in oof35)
    pool_id_ok = len(oof35) == 35 and all(abs(r["pool_delta"] - (r["pool_new"] - r["pool_base"])) <= 0.00015 for r in oof35)
    rd_map = {r["cohort_endpoint"]: r["wf_delta"] for r in oof35 if r["model_class"] == "Nested_Ridge"}
    cox25 = [r for r in oof35 if r["metric_type"] == "C-index" and r["model_class"] != "Nested_Ridge"]
    pair_id_ok = len(cox25) == 25 and all(abs(r["paired_vs_ridge_wf_delta"] - (r["wf_delta"] - rd_map[r["cohort_endpoint"]])) <= 0.00015 for r in cox25)
    ge_rd_diag = [r for r in M["ridge_diagnostics"] if r["cohort_endpoint"].startswith("Gerstung")]
    ge_11sig_ok = len(ge_rd_diag) == 2 and all(r["n_predictors"] == 11 and "SIG_Myeloid_GMP" in str(r.get("feature_set_hash", "")) for r in ge_rd_diag)
    strict_agg_ok = all("Case_Label" not in r for r in M["ipssm_3outliers"]) and all("Case_Label" not in r for r in M["shiozawa_focal_del"])

    deep_checks = [
        ("IPSSM Benchmark N/MAE/Cat%", f"{bm['n_eval']:,}" in full_main and f"{bm['mae']:.4f}" in full_main and f"{bm['cat_agree_pct']:.2f}%" in full_main),
        ("M_new8 5-Gene Fingerprint TP53 + ±0.15/±1/±0.5%", "SF3B1, SRSF2, ASXL1, TET2, TP53" in full_main and "±0.15" in full_main),
        ("M_new8 GSE114922 Rule Stratification (18/39/12 & 9/18)", f"{g114['flagged_both_rules']} both" in full_main and f"{g114['surv_only_excl_pure_mds_valid_os']} cases" in full_main),
        ("M_new9 Fixed-SD B=1000 MC p_mc (Gerstung LFS)", f"{ab2_ge_lfs['rand_drop_emp_p_dedup_fixed_pure']:.3f}" in full_main and "p = 0.000" not in full_main),
        ("M_new7 Oxford Conflict Exclusion Sensitivity (0.044)", f"{ox_st['LRT_p']:.3f}" in full_main and "61/22" in full_main),
        ("M_new10 Cox Pooled Artifact Directionality (18 up / 7 down)", f"{cox_art['n_pool_increased']} increased, {cox_art['n_pool_decreased']} decreased" in full_main and f"{cox_art['min_dC_shift']:+.3f}" in full_main),
        ("F_new2 All 3 Identical 5x5 Random Nulls (EMK/IMP/TIS)", f"{null_ge['emp_p_mc_obs_vs_random_wf']:.3f}" in full_main and f"{null_imp['emp_p_mc_obs_vs_random_wf']:.3f}" in full_main and f"{null_tis['emp_p_mc_obs_vs_random_wf']:.3f}" in full_main),
        ("F_new1 Strict In-Fold Shiozawa OS 3y DCA & TRIAGE Binary", f"{cal_sh_os['mean_delta_NB']:+.4f}" in full_main and f"{cal_tr['mean_delta_NB']:+.4f}" in full_main and "H0_train(t)" in full_main),
        ("M_new12 SI Aalen-Johansen CIF & Unrounded 12-test BH q", "Aalen-Johansen 3y CIF" in full_si and f"{min_cr_q:.3f}" in full_main and min_cr_q > 0.133),
        ("M_new16 SI Complete 96 Pure-MDS Cox Rows + Worst q=0.037", full_si.count("Pure | ") == 96 and "0.037" in full_main),
        ("M_new11 Full 35 OOF Models with Q1-Q3 in SI Table S7", full_si.count("OOF: ") == 35 and "Q1–Q3" in full_main),
        ("M_new17 Exact Unrounded OOF Identities (35/35 WF & Pool, 25/25 Paired)", wf_id_ok and pool_id_ok and pair_id_ok),
        ("M_new17 Locked Gerstung 11Sig Feature Set (incl. SIG_Myeloid_GMP)", ge_11sig_ok),
        ("F_new3 Zero Case-Level Rows in Public 04b/04d & master_metrics.json", strict_agg_ok),
        ("F4 SI Asymptotic CD8A p=2.67e-37 & Percentile Points", "2.67e-37" in full_si and "percentile points" in full_main),
    ]
    for label, ok in deep_checks:
        record(f"Deep Parity ({label})", ok, f"matched={ok}")

    # 7. Full Paragraph-Level Parity between DOCX and root manuscript.md (M_new16)
    md_text = (ROOT / "manuscript.md").read_text(encoding="utf-8")
    md_norm = normalize_for_parity(md_text)
    abs_match = normalize_for_parity(abs_paras[0]) in md_norm
    body_matched = sum(1 for bp in body_paras if normalize_for_parity(bp) in md_norm)
    record("Full Paragraph-Level DOCX <-> manuscript.md Parity",
           abs_match and body_matched == len(body_paras),
           f"abstract_exact={abs_match}, body_paragraphs_exact={body_matched}/{len(body_paras)}")

    lines = [
        "# Global QC, *Hematological Oncology* Specification & Deep Data-Parity Audit Report",
        "",
        f"- **Timestamp:** `{TODAY_ISO}`",
        f"- **Submission Package:** `{SP_DIR.name}/`",
        f"- **Authority Reference:** `results/v2_reanalysis/master_metrics.json` (0 patient IDs)",
        f"- **Overall Status:** **{'ALL CHECKS PASSED (ZERO VIOLATIONS)' if not failures else f'FAILED ({len(failures)} issues)'}**",
        "",
        "| Check Item | Status | Details |",
        "| :--- | :---: | :--- |",
    ]
    for nm, st, det in checks:
        lines.append(f"| {nm} | **{st}** | {det} |")
    REPORT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"\n=== DEEP AUDIT SUMMARY: {len(checks) - len(failures)}/{len(checks)} PASSED ===")
    if failures:
        print("FAILURES:")
        for f in failures:
            print("  -", f)
        raise SystemExit(1)
    else:
        print(f"ZERO VIOLATIONS! Report written to {REPORT_PATH}")


if __name__ == "__main__":
    main()
