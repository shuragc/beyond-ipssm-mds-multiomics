"""
06_prepare_ipssm_inputs.py
Constructs clean, official papaemmelab/ipssm-compatible input tables (41 required columns + ID)
plus aligned clinical/survival/overlap metadata tables for:
  1. IPSSMstudy benchmark (n=2,957) -- for exact 1:1 verification against official IPSSM_SCORE
  2. Shiozawa 2017 BMMNC94 (n=94; 77 pure MDS) -- joined with full OS/LFS/EFS from MDS_Ogawa_Clinical_info.xlsx
  3. Gerstung 2015 GSE58831 sequenced MDS (n=124; 91 with GSE19429 expression) -- with strict ISCN -> IPSS-R 5-tier parser
"""
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
import importlib.util

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "data" / "processed" / "ipssm_inputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

spec = importlib.util.spec_from_file_location("aud", str(ROOT / "scripts" / "04_run_ipssm_completeness_audit.py"))
aud = importlib.util.module_from_spec(spec)
spec.loader.exec_module(aud)

IPSSM_COLS_ORDERED = [
    "ID", "HB", "PLT", "BM_BLAST",
    "del5q", "del7_7q", "complex", "CYTO_IPSSR", "del17_17p",
    "TP53mut", "TP53maxvaf", "TP53loh",
    "MLL_PTD", "FLT3", "ASXL1", "BCOR", "BCORL1", "CBL", "CEBPA",
    "DNMT3A", "ETV6", "EZH2", "IDH1", "IDH2", "KRAS", "NF1", "NPM1",
    "NRAS", "RUNX1", "SETBP1", "SF3B1", "SRSF2", "STAG2", "U2AF1",
    "ETNK1", "GATA2", "GNB1", "PHF6", "PPM1D", "PRPF8", "PTPN11", "WT1",
]


def fmt(v):
    if v is None or str(v).strip() == "":
        return "NA"
    return str(v)


def write_dict_csv(rows: list, cols: list, path: Path):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: fmt(r.get(c, "NA")) for c in cols})


def map_cyto_ipssr_str(val: str) -> str:
    if aud.is_missing(val):
        return "NA"
    s = str(val).strip().lower().replace("-", " ").replace("_", " ")
    m = {
        "very good": "Very Good",
        "0": "Very Good",
        "good": "Good",
        "1": "Good",
        "int": "Intermediate",
        "intermediate": "Intermediate",
        "2": "Intermediate",
        "poor": "Poor",
        "3": "Poor",
        "very poor": "Very Poor",
        "4": "Very Poor",
    }
    return m.get(s, "NA")


def parse_gerstung_iscn_to_ipssr(row: dict) -> tuple:
    """
    Hematopathologist-audited parser deriving 5-tier CYTO_IPSSR
    ('Very Good','Good','Intermediate','Poor','Very Poor') and del17_17p (0/1/NA)
    from Gerstung 2015's Karyotype string + binary cyto flags + IPSS Cytogenetic_risk
    strictly following Schanz et al., JCO 2012 (IPSS-R cytogenetic classification).
    """
    karyo_raw = str(row.get("Karyotype", "")).strip()
    del5q = int(aud.to_float(row.get("del(5q)")) or 0) if not aud.is_missing(row.get("del(5q)")) else None
    del7 = int(aud.to_float(row.get("-7/del(7q)")) or 0) if not aud.is_missing(row.get("-7/del(7q)")) else None
    del11q = int(aud.to_float(row.get("del(11q)")) or 0) if not aud.is_missing(row.get("del(11q)")) else 0
    del12p = int(aud.to_float(row.get("del(12p)")) or 0) if not aud.is_missing(row.get("del(12p)")) else 0
    abn17 = int(aud.to_float(row.get("abn.17")) or 0) if not aud.is_missing(row.get("abn.17")) else None
    del20q = int(aud.to_float(row.get("del(20q)")) or 0) if not aud.is_missing(row.get("del(20q)")) else 0
    delY = int(aud.to_float(row.get("del(Y)")) or 0) if not aud.is_missing(row.get("del(Y)")) else 0
    cpx = int(aud.to_float(row.get("complex")) or 0) if not aud.is_missing(row.get("complex")) else None

    if aud.is_missing(karyo_raw) or karyo_raw.lower() in ("failed", "nd", "not done", "no metaphases"):
        return "NA", (str(abn17) if abn17 is not None else "NA"), 0, "missing_karyo"

    k = karyo_raw.lower().strip()
    # Explicit del17_17p
    has_del17_17p = 1 if (
        abn17 == 1 or any(p in k for p in ("-17", "17p", "i(17", "iso(17", "der(17", "der17", "del(17"))
    ) else 0

    # Normal karyotype (including non-clonal random hypodiploid loss like "46,XY[17],42-45,XY[8]" or "46,XY(25)")
    k_norm_clean = re.sub(r"[\[\(]\d+[\]\)]", "", k).strip()
    if k == "normal" or re.fullmatch(r"(?:46\s*,?\s*x[xy]|4[0-5][-~]4[4-6]\s*,?\s*x[xy]|\s|,|/|;)+", k_norm_clean):
        return "Good", str(has_del17_17p), 0, "normal"

    # Handle explicit "complex" word
    if k == "complex":
        return "Very Poor", str(has_del17_17p), 4, "complex_explicit"

    # Split subclones separated by "/" OR adjacent chromosome counts like "[9]45,XX" or "(20),43-45,XY"
    k_split = re.sub(r"([\]\)])\s*,?\s*(?=\d{2})", r"\1 / ", k)
    clones = [c.strip() for c in k_split.split("/") if c.strip()]
    max_abn = 0
    for cl in clones:
        cl_nc = re.sub(r"[\[\(]\d+[\]\)]", "", cl).strip()
        if re.fullmatch(r"(?:4[0-7](?:[-~]4[0-7])?\s*,?\s*x?[xy]*|\s|,)+", cl_nc):
            continue
        # Remove leading chromosome count & sex chroms (including "46,Y," or "47 XY," or "42-44XY,")
        body = re.sub(r"^\s*\d+(?:[~-]\d+)?\s*,?\s*[xy]{1,2}\s*(?:,\s*|$)", "", cl)
        body = re.sub(r"[\[\(]\d+[\]\)]\s*$", "", body).strip()
        if not body:
            continue
        depth = 0
        toks, cur = [], []
        for ch in body:
            if ch == "(":
                depth += 1
                cur.append(ch)
            elif ch == ")":
                depth = max(0, depth - 1)
                cur.append(ch)
            elif ch == "," and depth == 0:
                s = "".join(cur).strip()
                if s:
                    toks.append(s)
                cur = []
            else:
                cur.append(ch)
        s = "".join(cur).strip()
        if s:
            toks.append(s)
        toks = [t for t in toks if t not in ("inc", "cp", "idem", "sl", "sdl", "c") and not re.fullmatch(r"[\[\(]?\d+[\]\)]?", t)]
        # Ignore constitutional 9qh+ polymorphism when counting clonal abns unless complex=1
        toks_clonal = [t for t in toks if not re.match(r"9[qh]{2}\+", t)]
        max_abn = max(max_abn, len(toks_clonal))

    # Complex karyotype rules (Schanz et al., JCO 2012): exactly 3 -> Poor; >3 -> Very Poor
    if cpx == 1:
        if max_abn > 3:
            return "Very Poor", str(has_del17_17p), max_abn, f"complex_gt3(n={max_abn})"
        return "Poor", str(has_del17_17p), max_abn, f"complex_eq3(n={max_abn})"
    if max_abn >= 3:
        if max_abn > 3:
            return "Very Poor", str(has_del17_17p), max_abn, f"complex_gt3(n={max_abn})"
        return "Poor", str(has_del17_17p), max_abn, f"complex_eq3(n={max_abn})"

    # Monosomy 7 vs isolated del(7q) vs true 3q rearrangements (inv(3)/t(3q)/del(3q), NOT 3p!)
    has_mono7 = bool(re.search(r"(^|[,\s])-7([,\s\[\(]|$)|monosomy\s*7|der\(1;7\)", k))
    has_del7q = bool(re.search(r"del\(7\)\(q|del\(7q|7q-", k))
    has_3q = bool(re.search(r"(inv|t|del)\(3\)\(q|inv\(3;3\)|t\(3;3\)", k))

    if has_mono7 or has_3q:
        return "Poor", str(has_del17_17p), max_abn, "poor_mono7_or_3q"
    if (del7 == 1 or has_del7q) and max_abn >= 2:
        return "Poor", str(has_del17_17p), max_abn, "poor_double_del7q"

    # Very Good: isolated -Y or isolated del(11q)
    if max_abn <= 1 and (delY == 1 or del11q == 1):
        return "Very Good", str(has_del17_17p), max_abn, "very_good_iso_Y_or_11q"

    # Good: isolated del(5q), del(12p) [not 12q-!], del(20q), or double including del(5q) without -7/7q
    true_12p = (del12p == 1 and "12q" not in k)
    if max_abn <= 1 and (del5q == 1 or true_12p or del20q == 1):
        return "Good", str(has_del17_17p), max_abn, "good_iso_5q_12p_20q"
    if max_abn == 2 and del5q == 1 and del7 == 0 and not has_mono7 and not has_3q:
        return "Good", str(has_del17_17p), max_abn, "good_double_5q"

    return "Intermediate", str(has_del17_17p), max_abn, f"intermediate(n={max_abn})"


def main():
    # ==========================================================================
    # 1. Benchmark IPSSMstudy (2,957)
    # ==========================================================================
    print("=== 1. Preparing IPSSMstudy (n=2,957) ===", flush=True)
    base_b = ROOT / "data" / "raw" / "ipssm_benchmark" / "IPSSMstudy" / "data"
    with open(base_b / "df_clinical.tsv", encoding="utf-8") as f:
        iclin = list(csv.DictReader(f, delimiter="\t"))
    with open(base_b / "df_mut.tsv", encoding="utf-8") as f:
        imut = {r["ID"]: r for r in csv.DictReader(f, delimiter="\t")}
    with open(base_b / "df_cna.tsv", encoding="utf-8") as f:
        icna = {r["ID"]: r for r in csv.DictReader(f, delimiter="\t")}
    with open(base_b / "maf.tsv", encoding="utf-8") as f:
        imaf = list(csv.DictReader(f, delimiter="\t"))

    tp53_cnt = Counter()
    tp53_maxvaf = {}
    for m in imaf:
        if m.get("GENE") == "TP53":
            pid = m["ID"]
            tp53_cnt[pid] += 1
            v = aud.to_float(m.get("VAF"))
            if v is not None:
                if v > 1.0:
                    v = v / 100.0
                tp53_maxvaf[pid] = max(tp53_maxvaf.get(pid, 0.0), v)

    bench_rows = []
    bench_meta = []
    for r in iclin:
        pid = r["ID"]
        mr = imut.get(pid, {})
        cr = icna.get(pid, {})

        # TP53 state
        cnt = tp53_cnt.get(pid, 0)
        if cnt == 0 and (aud.to_float(mr.get("TP53")) or 0) > 0:
            cnt = 1
        tp53_mut_str = "0" if cnt == 0 else ("1" if cnt == 1 else "2 or more")
        vaf = tp53_maxvaf.get(pid, "0" if cnt == 0 else "NA")
        # del17_17p from df_cna del17 / del17p / iso17q or chr17
        d17 = 1 if (
            (aud.to_float(cr.get("del17p")) or 0) > 0
            or (aud.to_float(cr.get("del17")) or 0) > 0
            or (aud.to_float(cr.get("iso17q")) or 0) > 0
        ) else 0
        # TP53loh: chr17 contains del/cnLOH or TP53multi with 1 mut
        chr17_str = str(r.get("chr17", "")).lower()
        cnacs_upd = str(r.get("CNACS_gene_upd", "")).upper() + " " + str(r.get("CNACS_chrarm_upd", "")).upper()
        cnacs_loss = str(r.get("CNACS_gene_loss", "")).upper() + " " + str(r.get("CNACS_chrarm_loss", "")).upper()
        tp53_loh = 1 if (
            d17 == 1
            or "loh" in chr17_str
            or "del" in chr17_str
            or "TP53" in cnacs_upd
            or "17P" in cnacs_upd
            or "TP53" in cnacs_loss
            or "17P" in cnacs_loss
        ) else 0

        d7 = 1 if ((aud.to_float(cr.get("del7")) or 0) > 0 or (aud.to_float(cr.get("del7q")) or 0) > 0) else 0
        cpx_val = r.get("complex", "NA")
        cpx_bin = "NA" if aud.is_missing(cpx_val) else ("1" if str(cpx_val).strip().lower() in ("1", "complex", "true", "yes") else "0")

        row = {
            "ID": pid,
            "HB": r.get("HB", "NA"),
            "PLT": r.get("PLT", "NA"),
            "BM_BLAST": r.get("BM_BLAST", "NA"),
            "del5q": "1" if (aud.to_float(cr.get("del5q")) or 0) > 0 else "0",
            "del7_7q": str(d7),
            "complex": cpx_bin,
            "CYTO_IPSSR": map_cyto_ipssr_str(r.get("CYTO_IPSSR")),
            "del17_17p": str(d17),
            "TP53mut": tp53_mut_str,
            "TP53maxvaf": vaf,
            "TP53loh": str(tp53_loh),
        }
        for g in aud.IPSSM_MAIN_GENES + aud.IPSSM_RES_GENES:
            v = mr.get(g, "NA")
            if g == "FLT3":
                f_any = 1 if ((aud.to_float(mr.get("FLT3")) or 0) > 0 or (aud.to_float(mr.get("FLT3_ITD")) or 0) > 0) else 0
                row[g] = str(f_any)
            else:
                row[g] = "NA" if aud.is_missing(v) else ("1" if (aud.to_float(v) or 0) > 0 else "0")
        bench_rows.append(row)
        bench_meta.append({
            "ID": pid,
            "PUBLISHED_IPSSM_SCORE": r.get("IPSSM_SCORE", "NA"),
            "PUBLISHED_IPSSM_CAT": r.get("IPSSM", "NA"),
            "OS_YEARS": r.get("OS_YEARS", "NA"),
            "OS_STATUS": r.get("OS_STATUS", "NA"),
            "LFS_YEARS": r.get("LFS_YEARS", "NA"),
            "LFS_STATUS": r.get("LFS_STATUS", "NA"),
            "WHO_2016": r.get("WHO_2016", "NA"),
            "MDS_TYPE": r.get("MDS_TYPE", "NA"),
        })

    write_dict_csv(bench_rows, IPSSM_COLS_ORDERED, OUT_DIR / "ipssm_benchmark_2957_input.csv")
    write_dict_csv(bench_meta, list(bench_meta[0].keys()), OUT_DIR / "ipssm_benchmark_2957_meta.csv")
    print(f"  Wrote ipssm_benchmark_2957_input.csv (N={len(bench_rows)})", flush=True)

    # ==========================================================================
    # 2. Shiozawa 2017 BMMNC94 (n=94; 77 pure MDS)
    # ==========================================================================
    print("\n=== 2. Preparing Shiozawa 2017 BMMNC94 (n=94) ===", flush=True)
    _, _, _, _, bclin, bgeno, s214, smut = aud.audit_shiozawa_2017()
    s214_map = {"PV" + str(r["ID"]).strip(): r for r in s214}
    bgeno_map = {r["ID"]: r for r in bgeno}

    # Overlap IDs vs IPSSMstudy
    audit_det = json.loads((ROOT / "results" / "ipssm_audit_detailed.json").read_text(encoding="utf-8"))
    # Recompute full overlap set (not truncated to 5!)
    def get_full_overlap_ids(target_rows, fp_fn):
        idx = defaultdict(list)
        for r in iclin:
            sex = "M" if str(r.get("SEX", "")).upper().startswith("M") else ("F" if str(r.get("SEX", "")).upper().startswith("F") else None)
            age, hb, plt, bl = aud.to_float(r.get("AGE")), aud.to_float(r.get("HB")), aud.to_float(r.get("PLT")), aud.to_float(r.get("BM_BLAST"))
            if None in (sex, age, hb, plt, bl):
                continue
            idx[(sex, round(hb, 1), int(round(plt)))].append((r["ID"], age, hb, plt, bl, aud.mut_sig(imut.get(r["ID"], {}))))
        ov_ids = {}
        for tr in target_rows:
            fp = fp_fn(tr)
            if fp is None:
                continue
            tid, sex, age, hb, plt, bl, tmut = fp
            for dhb in (-0.1, 0.0, 0.1):
                for dplt in (-1, 0, 1):
                    for cid, cage, chb, cplt, cbl, cmut in idx.get((sex, round(hb + dhb, 1), int(round(plt)) + dplt), []):
                        if abs(cage - age) <= 1.0 and abs(chb - hb) <= 0.15 and abs(cplt - plt) <= 1.0 and abs(cbl - bl) <= 0.5 and cmut == tmut:
                            ov_ids[tid] = cid
                            break
                    if tid in ov_ids:
                        break
                if tid in ov_ids:
                    break
        return ov_ids

    shio_ov_ids = get_full_overlap_ids(
        bclin,
        lambda r: (
            r["ID"], "F" if str(r.get("Sex", "")).strip() == "1" else "M",
            aud.to_float(r.get("Age")), aud.to_float(r.get("Hb")), aud.to_float(r.get("Plt")), aud.to_float(r.get("Blast")),
            tuple(1 if smut.get(r["ID"], Counter())[g] > 0 else 0 for g in ("SF3B1", "SRSF2", "ASXL1", "TET2", "TP53"))
        ) if None not in (aud.to_float(r.get("Age")), aud.to_float(r.get("Hb")), aud.to_float(r.get("Plt")), aud.to_float(r.get("Blast"))) else None,
    )
    print(f"  Shiozawa BMMNC94 exact IPSSMstudy overlaps: {len(shio_ov_ids)} -> {sorted(shio_ov_ids.keys())}", flush=True)

    b94_gcols = list(bgeno[0].keys())
    cna_cols_b94 = [c for c in b94_gcols if any(x in c for x in ("_Deletion", "_Gain"))]
    gene_cols_map = defaultdict(list)
    for c in b94_gcols:
        if c == "ID" or c.startswith("WHO_subtype_"):
            continue
        if c in ("MLL_PTD", "FLT3_ITD"):
            gene_cols_map[c].append(c)
            if c == "FLT3_ITD":
                gene_cols_map["FLT3"].append(c)
        else:
            gene_cols_map[c.split("_", 1)[0]].append(c)

    shio_rows = []
    shio_meta = []
    for r in bclin:
        pid = r["ID"]
        gr = bgeno_map[pid]
        sr214 = s214_map.get(pid, {})

        n_cna = sum(1 for c in cna_cols_b94 if (aud.to_float(gr.get(c)) or 0) > 0)
        d5 = 1 if (aud.to_float(gr.get("5q_Deletion")) or 0) > 0 else 0
        d7 = 1 if (aud.to_float(gr.get("7/7q_Deletion")) or 0) > 0 else 0
        d17 = 1 if (aud.to_float(gr.get("17p_Deletion")) or 0) > 0 else 0
        upd17 = 1 if (aud.to_float(gr.get("17p_UPD")) or 0) > 0 else 0
        cpx_proxy = 1 if n_cna >= 3 else 0

        # TP53 mutation count (use exact count in MDS_Ogawa_genotype.txt + focal del in b94)
        tp53_c = smut.get(pid, Counter()).get("TP53", 0)
        tp53_focal = 1 if (aud.to_float(gr.get("TP53_Focal_del")) or 0) > 0 else 0
        if tp53_c == 0 and any((aud.to_float(gr.get(c)) or 0) > 0 for c in gene_cols_map.get("TP53", [])):
            tp53_c = 1
        tp53_mut_str = "0" if tp53_c == 0 else ("1" if tp53_c == 1 else "2 or more")
        tp53_loh = 1 if (d17 == 1 or upd17 == 1 or tp53_focal == 1) else 0

        row = {
            "ID": pid,
            "HB": r.get("Hb", "NA"),
            "PLT": r.get("Plt", "NA"),
            "BM_BLAST": r.get("Blast", "NA"),
            "del5q": str(d5),
            "del7_7q": str(d7),
            "complex": str(cpx_proxy),
            "CYTO_IPSSR": map_cyto_ipssr_str(r.get("Cyto")),
            "del17_17p": str(d17),
            "TP53mut": tp53_mut_str,
            "TP53maxvaf": "0" if tp53_c == 0 else "NA",
            "TP53loh": str(tp53_loh),
        }
        for g in aud.IPSSM_MAIN_GENES + aud.IPSSM_RES_GENES:
            cols = gene_cols_map.get(g, [])
            if cols:
                val = 1 if any((aud.to_float(gr.get(c)) or 0) > 0 for c in cols) else 0
                row[g] = str(val)
            else:
                # BCORL1, ETNK1, GNB1 absent from both b94 and genotype.txt -> mark NA for honest IPSS-M imputation
                row[g] = "NA"
        shio_rows.append(row)

        who = str(r.get("WHO", "")).strip()
        is_pure_mds = 0 if who.startswith(("CMML", "AML", "MDS/MPN", "RARS-T")) else 1
        lfs_days = aud.to_float(r.get("LFS"))
        os_days = aud.to_float(sr214.get("OS"))
        efs_days = aud.to_float(sr214.get("EFS"))
        death = int(aud.to_float(r.get("Death")) or 0)
        aml = int(aud.to_float(r.get("AML")) or 0)
        lfs_ev = 1 if (death == 1 or aml == 1) else 0
        shio_meta.append({
            "ID": pid,
            "WHO": who,
            "is_pure_mds": is_pure_mds,
            "is_ipssm_overlap": 1 if pid in shio_ov_ids else 0,
            "ipssm_matched_id": shio_ov_ids.get(pid, "NA"),
            "AGE": r.get("Age", "NA"),
            "SEX": "F" if str(r.get("Sex", "")).strip() == "1" else "M",
            "ANC": r.get("ANC", "NA"),
            "OS_YEARS": round(os_days / 365.25, 4) if os_days is not None else "NA",
            "OS_STATUS": death,
            "LFS_YEARS": round(lfs_days / 365.25, 4) if lfs_days is not None else "NA",
            "LFS_STATUS": lfs_ev,
            "AML_STATUS": aml,
            "EFS_YEARS": round(efs_days / 365.25, 4) if efs_days is not None else "NA",
            "EFS_STATUS": sr214.get("Event", "NA"),
            "shiozawa_subgroup": r.get("subgroup", "NA"),
        })

    write_dict_csv(shio_rows, IPSSM_COLS_ORDERED, OUT_DIR / "shiozawa_bmmnc94_input.csv")
    write_dict_csv(shio_meta, list(shio_meta[0].keys()), OUT_DIR / "shiozawa_bmmnc94_meta.csv")
    print(f"  Wrote shiozawa_bmmnc94_input.csv (N={len(shio_rows)}, pure_mds={sum(m['is_pure_mds'] for m in shio_meta)})", flush=True)

    # ==========================================================================
    # 3. Gerstung 2015 GSE58831 sequenced MDS (n=124; 91 matched to GSE19429_exprs)
    # ==========================================================================
    print("\n=== 3. Preparing Gerstung 2015 GSE58831 sequenced MDS (n=124) ===", flush=True)
    _, grows = aud.read_xlsx_sheet(ROOT / "data" / "raw" / "supplementary" / "gerstung_2015" / "ncomms6901-s2.xlsx", 1, 2)
    g124 = [r for r in grows if r.get("Type") == "MDS" and not aud.is_missing(r.get("PDID")) and not aud.is_missing(r.get("GEOID"))]

    gerst_ov_ids = get_full_overlap_ids(
        g124,
        lambda r: (
            r.get("PDID"), "F" if str(r.get("Gender", "")).strip() == "1" else "M",
            aud.to_float(r.get("Age")), aud.to_float(r.get("Haemoglobin")), aud.to_float(r.get("Platelet_count")), aud.to_float(r.get("BM_blasts_pct")),
            aud.mut_sig(r),
        ) if None not in (aud.to_float(r.get("Age")), aud.to_float(r.get("Haemoglobin")), aud.to_float(r.get("Platelet_count")), aud.to_float(r.get("BM_blasts_pct"))) else None,
    )
    print(f"  Gerstung 124 exact IPSSMstudy overlaps: {len(gerst_ov_ids)} -> {sorted(gerst_ov_ids.keys())}", flush=True)

    with open(ROOT / "data" / "processed" / "audit_tables" / "gse19429_survival.csv", encoding="utf-8") as f:
        ids_19429 = set(r["ID"] for r in csv.DictReader(f))

    hdr_g = set(g124[0].keys())
    gerst_rows = []
    gerst_meta = []
    cyto_audit_log = []
    for r in g124:
        pid = r["PDID"].strip()
        geoid = r["GEOID"].strip()
        m = re.search(r"(MDS\d+)", r.get("File", ""))
        mds_id = m.group(1) if m else "NA"

        cyto_ipssr, del17_17p, n_abn, note = parse_gerstung_iscn_to_ipssr(r)
        if note not in ("normal", "missing_karyo"):
            cyto_audit_log.append((pid, cyto_ipssr, del17_17p, note, r.get("Karyotype", "")))

        tp53_bin = int(aud.to_float(r.get("TP53")) or 0) if not aud.is_missing(r.get("TP53")) else None
        if tp53_bin == 0:
            tp53_mut_str, tp53_vaf, tp53_loh = "0", "0", "0"
        elif tp53_bin == 1:
            # Conservative transparent handling: known >=1 mut; if del17_17p==1 then multi-hit; else TP53loh=NA so ipssm models best/mean/worst!
            tp53_mut_str = "1"
            tp53_vaf = "NA"
            tp53_loh = "1" if del17_17p == "1" else "NA"
        else:
            tp53_mut_str, tp53_vaf, tp53_loh = "NA", "NA", "NA"

        row = {
            "ID": pid,
            "HB": r.get("Haemoglobin", "NA"),
            "PLT": r.get("Platelet_count", "NA"),
            "BM_BLAST": r.get("BM_blasts_pct", "NA"),
            "del5q": "NA" if aud.is_missing(r.get("del(5q)")) else str(int(aud.to_float(r.get("del(5q)")))),
            "del7_7q": "NA" if aud.is_missing(r.get("-7/del(7q)")) else str(int(aud.to_float(r.get("-7/del(7q)")))),
            "complex": "NA" if aud.is_missing(r.get("complex")) else str(int(aud.to_float(r.get("complex")))),
            "CYTO_IPSSR": cyto_ipssr,
            "del17_17p": del17_17p,
            "TP53mut": tp53_mut_str,
            "TP53maxvaf": tp53_vaf,
            "TP53loh": tp53_loh,
        }
        for g in aud.IPSSM_MAIN_GENES + aud.IPSSM_RES_GENES:
            if g in hdr_g and not aud.is_missing(r.get(g)):
                row[g] = "1" if (aud.to_float(r.get(g)) or 0) > 0 else "0"
            else:
                row[g] = "NA"
        gerst_rows.append(row)

        who = str(r.get("WHO_category", "")).strip()
        is_pure_mds = 0 if who.upper().startswith(("CMML", "AML", "MDS/MPN")) else 1
        os_days = aud.to_float(r.get("Survival_days"))
        os_stat = aud.to_float(r.get("Status"))
        aml_days = aud.to_float(r.get("AML_progression_days"))
        aml_stat = aud.to_float(r.get("AML_status"))
        # Construct LFS: time = min(aml_days, os_days) when aml_stat==1 else os_days; event = 1 if (os_stat==1 or aml_stat==1)
        if os_days is not None:
            lfs_days = min(os_days, aml_days) if (aml_stat == 1 and aml_days is not None) else os_days
            lfs_stat = 1 if ((os_stat == 1) or (aml_stat == 1)) else 0
        else:
            lfs_days, lfs_stat = None, None

        gerst_meta.append({
            "ID": pid,
            "GEOID": geoid,
            "MDS_ID": mds_id,
            "has_gse19429_expr": 1 if mds_id in ids_19429 else 0,
            "WHO": who,
            "is_pure_mds": is_pure_mds,
            "is_ipssm_overlap": 1 if pid in gerst_ov_ids else 0,
            "ipssm_matched_id": gerst_ov_ids.get(pid, "NA"),
            "AGE": r.get("Age", "NA"),
            "SEX": "F" if str(r.get("Gender", "")).strip() == "1" else "M",
            "ANC": r.get("Absoulte_neutrophile_count", "NA"),
            "IPSS_orig": r.get("IPSS", "NA"),
            "Karyotype": r.get("Karyotype", "NA"),
            "CYTO_NOTE": note,
            "OS_YEARS": round(os_days / 365.25, 4) if os_days is not None else "NA",
            "OS_STATUS": int(os_stat) if os_stat is not None else "NA",
            "LFS_YEARS": round(lfs_days / 365.25, 4) if lfs_days is not None else "NA",
            "LFS_STATUS": lfs_stat if lfs_stat is not None else "NA",
        })

    write_dict_csv(gerst_rows, IPSSM_COLS_ORDERED, OUT_DIR / "gerstung_124_input.csv")
    write_dict_csv(gerst_meta, list(gerst_meta[0].keys()), OUT_DIR / "gerstung_124_meta.csv")
    print(f"  Wrote gerstung_124_input.csv (N={len(gerst_rows)}, pure_mds={sum(m['is_pure_mds'] for m in gerst_meta)}, with_GSE19429_expr={sum(m['has_gse19429_expr'] for m in gerst_meta)})", flush=True)
    print(f"  Gerstung CYTO_IPSSR distribution: {Counter(r['CYTO_IPSSR'] for r in gerst_rows)}", flush=True)
    print("  Sample abnormal karyotype parses (first 15):", flush=True)
    for item in cyto_audit_log[:15]:
        print("   ", item, flush=True)


if __name__ == "__main__":
    main()
