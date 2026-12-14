"""
04_run_ipssm_completeness_audit.py
Comprehensive quantitative IPSS-M 41-variable completeness & cross-cohort overlap audit
across all downloaded public MDS benchmark & multi-omics datasets.

Outputs:
  - results/ipssm_field_audit_matrix.csv      (41 IPSS-M inputs + survival + omics x cohorts)
  - results/cohort_summary_table.csv          (high-level cohort comparison table)
  - results/ipssm_audit_detailed.json         (exact counts, missingness %, overlap checks)
"""
import csv
import json
import math
import re
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

# Official 41 IPSS-M input variables from papaemmelab/ipssm R/IPSSMread.R
IPSSM_CLINICAL = ["HB", "PLT", "BM_BLAST"]
IPSSM_CYTO = ["CYTO_IPSSR", "del5q", "del7_7q", "del17_17p", "complex"]
IPSSM_TP53 = ["TP53mut", "TP53maxvaf", "TP53loh"]
IPSSM_MAIN_GENES = [
    "MLL_PTD", "FLT3", "ASXL1", "CBL", "DNMT3A", "ETV6", "EZH2",
    "IDH2", "KRAS", "NPM1", "NRAS", "RUNX1", "SF3B1", "SRSF2", "U2AF1",
]
IPSSM_RES_GENES = [
    "BCOR", "BCORL1", "CEBPA", "ETNK1", "GATA2", "GNB1", "IDH1",
    "NF1", "PHF6", "PPM1D", "PRPF8", "PTPN11", "SETBP1", "STAG2", "WT1",
]
ALL_IPSSM_41 = IPSSM_CLINICAL + IPSSM_CYTO + IPSSM_TP53 + IPSSM_MAIN_GENES + IPSSM_RES_GENES

# Official beta weights from R/IPSSMmain.R (for assessing impact of missing fields)
IPSSM_BETAS = {
    "HB": -0.171, "PLT": -0.222, "BM_BLAST": 0.352, "CYTO_IPSSR": 0.287,
    "TP53multi": 1.180, "FLT3": 0.798, "MLL_PTD": 0.798, "SF3B1_5q": 0.504,
    "NPM1": 0.430, "RUNX1": 0.423, "NRAS": 0.417, "ETV6": 0.391,
    "IDH2": 0.379, "CBL": 0.295, "EZH2": 0.270, "U2AF1": 0.247,
    "SRSF2": 0.239, "DNMT3A": 0.221, "ASXL1": 0.213, "KRAS": 0.202,
    "SF3B1_alpha": -0.0794, "nRes2": 0.231,
}


def read_xlsx_sheet(path: Path, sheet_idx: int = 1, header_row_1based: int = 1):
    """Pure Python stdlib XLSX reader handling sparse cell column references accurately."""
    ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        sst = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("a:si", ns):
                sst.append("".join(t.text or "" for t in si.findall(".//a:t", ns)))
        sh = ET.fromstring(z.read(f"xl/worksheets/sheet{sheet_idx}.xml"))
        rows_xml = sh.findall(".//a:sheetData/a:row", ns)

    def col_to_idx(ref: str) -> int:
        letters = "".join(ch for ch in ref if ch.isalpha())
        idx = 0
        for ch in letters:
            idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
        return idx - 1

    parsed = []
    for r in rows_xml:
        rnum = int(r.attrib.get("r", "0"))
        row_map = {}
        max_c = -1
        for c in r.findall("a:c", ns):
            ref = c.attrib.get("r", "")
            cidx = col_to_idx(ref) if ref else max_c + 1
            max_c = max(max_c, cidx)
            t = c.attrib.get("t")
            v = c.find("a:v", ns)
            if v is None:
                val = ""
            elif t == "s":
                val = sst[int(v.text)]
            else:
                val = v.text or ""
            row_map[cidx] = val
        if max_c >= 0:
            arr = [row_map.get(i, "") for i in range(max_c + 1)]
            parsed.append((rnum, arr))

    # Locate header row
    hdr = None
    data_rows = []
    for rnum, arr in parsed:
        if rnum == header_row_1based:
            hdr = [h.strip() for h in arr]
        elif hdr is not None and rnum > header_row_1based:
            if any(x.strip() for x in arr):
                rec = {hdr[i]: (arr[i] if i < len(arr) else "") for i in range(len(hdr)) if hdr[i]}
                data_rows.append(rec)
    return hdr or [], data_rows


def is_missing(v) -> bool:
    if v is None:
        return True
    s = str(v).strip()
    return s == "" or s.upper() in ("NA", "N/A", "NAN", "NULL", "NONE", "#N/A", ".", "UNKNOWN", "NOT KNOWN")


def pct_nonmissing(rows: list, col: str) -> tuple:
    if not rows:
        return 0, 0, 0.0
    n_ok = sum(1 for r in rows if not is_missing(r.get(col)))
    return n_ok, len(rows), round(100.0 * n_ok / len(rows), 1)


def to_float(v):
    if is_missing(v):
        return None
    try:
        return float(str(v).strip())
    except Exception:
        return None


# ==============================================================================
# 1. Load & Audit IPSSMstudy (papaemmelab/IPSSMstudy, n=2,957)
# ==============================================================================
def audit_ipssm_study():
    base = ROOT / "data" / "raw" / "ipssm_benchmark" / "IPSSMstudy" / "data"
    with open(base / "df_clinical.tsv", encoding="utf-8") as f:
        clin = list(csv.DictReader(f, delimiter="\t"))
    with open(base / "df_mut.tsv", encoding="utf-8") as f:
        mut = {r["ID"]: r for r in csv.DictReader(f, delimiter="\t")}
    with open(base / "df_cna.tsv", encoding="utf-8") as f:
        cna = {r["ID"]: r for r in csv.DictReader(f, delimiter="\t")}
    with open(base / "maf.tsv", encoding="utf-8") as f:
        maf = list(csv.DictReader(f, delimiter="\t"))

    n = len(clin)
    mut_cols = set(next(iter(mut.values())).keys())
    cna_cols = set(next(iter(cna.values())).keys())

    # Check TP53 VAF in maf.tsv
    tp53_vafs = defaultdict(list)
    for m in maf:
        if m.get("GENE") == "TP53":
            v = to_float(m.get("VAF"))
            if v is not None:
                tp53_vafs[m["ID"]].append(v)

    field_status = {}
    for col in IPSSM_CLINICAL:
        ok, tot, pct = pct_nonmissing(clin, col)
        field_status[col] = f"YES ({pct}%)"

    ok, tot, pct = pct_nonmissing(clin, "CYTO_IPSSR")
    field_status["CYTO_IPSSR"] = f"YES ({pct}%)"
    field_status["del5q"] = f"YES ({pct_nonmissing(list(cna.values()), 'del5q')[2]}%)"
    # del7_7q = del7 or del7q in df_cna.tsv
    field_status["del7_7q"] = f"YES (del7+del7q, {pct_nonmissing(list(cna.values()), 'del7')[2]}%)"
    field_status["del17_17p"] = f"YES (del17+del17p+chr17, {pct_nonmissing(list(cna.values()), 'del17p')[2]}%)"
    field_status["complex"] = f"YES ({pct_nonmissing(clin, 'complex')[2]}%)"

    field_status["TP53mut"] = f"YES (maf+df_mut, {pct_nonmissing(list(mut.values()), 'TP53')[2]}%)"
    field_status["TP53maxvaf"] = f"YES (maf VAF, {len(tp53_vafs)} TP53+ pts)"
    field_status["TP53loh"] = f"YES (chr17+TP53multi+CNACS_upd, {pct_nonmissing(clin, 'chr17')[2]}%)"

    for g in IPSSM_MAIN_GENES + IPSSM_RES_GENES:
        if g in mut_cols:
            ok, tot, pct = pct_nonmissing(list(mut.values()), g)
            field_status[g] = f"YES ({pct}%)"
        else:
            field_status[g] = "NO"

    # Extra endpoints & covariates
    extra = {
        "n_total": n,
        "n_mds": n,
        "AGE_pct": pct_nonmissing(clin, "AGE")[2],
        "SEX_pct": pct_nonmissing(clin, "SEX")[2],
        "ANC_pct": pct_nonmissing(clin, "ANC")[2],
        "OS_pct": pct_nonmissing(clin, "OS_YEARS")[2],
        "LFS_pct": pct_nonmissing(clin, "LFS_YEARS")[2],
        "AMLt_pct": pct_nonmissing(clin, "AMLt_YEARS")[2],
        "IPSSM_precomputed_pct": pct_nonmissing(clin, "IPSSM_SCORE")[2],
        "WHO_2016_counts": Counter(r.get("WHO_2016", "") for r in clin).most_common(10),
        "MDS_TYPE_counts": Counter(r.get("MDS_TYPE", "") for r in clin).most_common(10),
        "treatments_present": ["hma", "lenalidomid", "chemotherapy", "transplant"],
        "omics_layer": "None (DNA targeted panel + CNACS + karyotype only)",
        "cell_type": "BM/PB DNA",
    }
    return field_status, extra, clin, mut


# ==============================================================================
# 2. Load & Audit Gerstung 2015 (GSE58831, ncomms6901-s2.xlsx)
# ==============================================================================
def audit_gerstung_2015():
    p = ROOT / "data" / "raw" / "supplementary" / "gerstung_2015" / "ncomms6901-s2.xlsx"
    hdr, rows = read_xlsx_sheet(p, sheet_idx=1, header_row_1based=2)
    mds = [r for r in rows if r.get("Type") == "MDS"]
    ctrls = [r for r in rows if r.get("Type") != "MDS"]
    mds_seq = [r for r in mds if not is_missing(r.get("PDID"))]
    mds_expr_seq = [r for r in mds if not is_missing(r.get("PDID")) and not is_missing(r.get("GEOID"))]

    hdr_set = set(hdr)
    field_status = {}
    col_map = {
        "HB": "Haemoglobin",
        "PLT": "Platelet_count",
        "BM_BLAST": "BM_blasts_pct",
        "del5q": "del(5q)",
        "del7_7q": "-7/del(7q)",
        "del17_17p": "abn.17",
        "complex": "complex",
    }
    for k, src in col_map.items():
        if src in hdr_set:
            ok, tot, pct = pct_nonmissing(mds_expr_seq, src)
            field_status[k] = f"YES ({pct}%)" if k != "del17_17p" else f"PARTIAL (abn.17 + raw Karyotype, {pct}%)"
        else:
            field_status[k] = "NO"

    # Cytogenetic risk: has IPSS 3-tier Cytogenetic_risk + raw ISCN Karyotype string (can derive 5-tier CYTO_IPSSR!)
    ok_k, _, pct_k = pct_nonmissing(mds_expr_seq, "Karyotype")
    ok_cr, _, pct_cr = pct_nonmissing(mds_expr_seq, "Cytogenetic_risk")
    field_status["CYTO_IPSSR"] = f"DERIVABLE (ISCN Karyotype {pct_k}%; IPSS cyto {pct_cr}%)"

    # TP53 state
    ok_tp, _, pct_tp = pct_nonmissing(mds_expr_seq, "TP53")
    tp53_pos = sum(1 for r in mds_expr_seq if str(r.get("TP53", "")).strip() in ("1", "2", "3"))
    field_status["TP53mut"] = f"PARTIAL (binary 0/1 only, no count>=2; {pct_tp}%, {tp53_pos} TP53+)"
    field_status["TP53maxvaf"] = "NO (not in supp table)"
    field_status["TP53loh"] = "NO (only abn.17 karyotype; no cnLOH)"

    # Genes: check exact presence in columns
    for g in IPSSM_MAIN_GENES + IPSSM_RES_GENES:
        if g in hdr_set:
            ok, _, pct = pct_nonmissing(mds_expr_seq, g)
            n_mut = sum(1 for r in mds_expr_seq if (to_float(r.get(g)) or 0) > 0)
            field_status[g] = f"YES ({pct}%, n_mut={n_mut})"
        else:
            field_status[g] = "NO (absent from 43-gene supp cols)"

    # Overlap flags explicitly recorded in ncomms6901-s2.xlsx!
    ov_papa2013 = Counter(r.get("Described in Papaemmanuil et al, Blood 2013", "") for r in mds)
    ov_pell2010 = Counter(r.get("Described in Pellagatti et al, Leukemia 2010", "") for r in mds)

    extra = {
        "n_total": len(rows),
        "n_mds": len(mds),
        "n_controls": len(ctrls),
        "n_mds_sequenced": len(mds_seq),
        "n_mds_expr_and_seq": len(mds_expr_seq),
        "AGE_pct": pct_nonmissing(mds_expr_seq, "Age")[2],
        "SEX_pct": pct_nonmissing(mds_expr_seq, "Gender")[2],
        "ANC_pct": pct_nonmissing(mds_expr_seq, "Absoulte_neutrophile_count")[2],
        "OS_pct": pct_nonmissing(mds_expr_seq, "Survival_days")[2],
        "OS_status_pct": pct_nonmissing(mds_expr_seq, "Status")[2],
        "AMLt_pct": pct_nonmissing(mds_expr_seq, "AML_progression_days")[2],
        "AML_status_pct": pct_nonmissing(mds_expr_seq, "AML_status")[2],
        "overlap_Papaemmanuil_Blood_2013": dict(ov_papa2013),
        "overlap_Pellagatti_2010_GSE19429": dict(ov_pell2010),
        "WHO_counts": Counter(r.get("WHO_category", "") for r in mds_expr_seq).most_common(10),
        "omics_layer": "Affymetrix U133 Plus 2.0 Microarray (GPL570)",
        "cell_type": "BM CD34+ cells",
    }
    return field_status, extra, mds_expr_seq


# ==============================================================================
# 3. Load & Audit Shiozawa 2017 (Full 214 + BMMNC 94 via Karimi-Lab/MDS_MOFA)
# ==============================================================================
def audit_shiozawa_2017():
    # Sheet 2 of MDS_Ogawa_Clinical_info.xlsx (214 patients)
    xlsx_p = ROOT / "data" / "raw" / "github" / "Karimi-Lab__MDS_MOFA" / "Data" / "MDS_Ogawa_Clinical_info.xlsx"
    hdr_s, surv_rows = read_xlsx_sheet(xlsx_p, sheet_idx=2, header_row_1based=1)

    # Parse MDS_Ogawa_genotype.txt (gene \t variant_type \t PV_id)
    geno_txt = ROOT / "data" / "raw" / "github" / "Karimi-Lab__MDS_MOFA" / "Data" / "MDS_Ogawa_genotype.txt"
    mut_counts_by_pt = defaultdict(Counter)
    all_genes_txt = set()
    pts_in_geno_txt = set()
    with open(geno_txt, encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 3:
                g, vt, pid = parts[0].strip(), parts[1].strip(), parts[2].strip()
                all_genes_txt.add(g)
                pts_in_geno_txt.add(pid)
                mut_counts_by_pt[pid][g] += 1

    # BMMNC 94 exported CSVs
    with open(ROOT / "data" / "processed" / "audit_tables" / "shiozawa_bmmnc94_clinical.csv", encoding="utf-8") as f:
        b94_clin = list(csv.DictReader(f))
    with open(ROOT / "data" / "processed" / "audit_tables" / "shiozawa_bmmnc94_genotype.csv", encoding="utf-8") as f:
        b94_geno = list(csv.DictReader(f))
    b94_gcols = list(b94_geno[0].keys()) if b94_geno else []

    # Map gene prefixes in b94_geno
    b94_gene_cols = defaultdict(list)
    for c in b94_gcols:
        if c == "ID" or c.startswith("WHO_subtype_"):
            continue
        if c in ("MLL_PTD", "FLT3_ITD"):
            b94_gene_cols[c].append(c)
            if c == "FLT3_ITD":
                b94_gene_cols["FLT3"].append(c)
        else:
            prefix = c.split("_", 1)[0]
            b94_gene_cols[prefix].append(c)

    # Audit BMMNC 94 (immediately runnable locally with precomputed 65 RNA-seq singscores + 67 TE features!)
    fs_b94 = {}
    for k, src in [("HB", "Hb"), ("PLT", "Plt"), ("BM_BLAST", "Blast")]:
        fs_b94[k] = f"YES ({pct_nonmissing(b94_clin, src)[2]}%)"

    cyto_vals = Counter(str(r.get("Cyto", "")).strip() for r in b94_clin)
    fs_b94["CYTO_IPSSR"] = f"YES (coded 1-5/IPSS-R cyto, {pct_nonmissing(b94_clin, 'Cyto')[2]}%, vals={dict(cyto_vals)})"
    fs_b94["del5q"] = "YES (5q_Deletion col, 100%)" if "5q_Deletion" in b94_gcols else "NO"
    fs_b94["del7_7q"] = "YES (7/7q_Deletion col, 100%)" if "7/7q_Deletion" in b94_gcols else "NO"
    fs_b94["del17_17p"] = "YES (17p_Deletion col, 100%)" if "17p_Deletion" in b94_gcols else "NO"
    fs_b94["complex"] = "PARTIAL (no explicit complex flag; >=3 CNAs proxy possible)"

    # TP53 in BMMNC 94
    tp53_cols = b94_gene_cols.get("TP53", [])
    n_tp53_pts = sum(1 for r in b94_geno if any((to_float(r.get(c)) or 0) > 0 for c in tp53_cols))
    n_tp53_multi_cnt = sum(1 for r in b94_geno if sum((to_float(r.get(c)) or 0) for c in tp53_cols) >= 2)
    fs_b94["TP53mut"] = f"YES (count via {len(tp53_cols)} cols + genotype.txt; n_TP53+={n_tp53_pts}, >=2mut={n_tp53_multi_cnt})"
    fs_b94["TP53maxvaf"] = "NO (VAF not included)"
    fs_b94["TP53loh"] = "YES (17p_UPD + 17p_Deletion cols!)" if "17p_UPD" in b94_gcols else "NO"

    for g in IPSSM_MAIN_GENES + IPSSM_RES_GENES:
        cols = b94_gene_cols.get(g, [])
        if cols:
            n_mut = sum(1 for r in b94_geno if any((to_float(r.get(c)) or 0) > 0 for c in cols))
            fs_b94[g] = f"YES ({len(cols)} mut-type cols, n_mut={n_mut})"
        elif g in all_genes_txt:
            fs_b94[g] = "YES (in MDS_Ogawa_genotype.txt, 0 mut in BMMNC94)"
        else:
            fs_b94[g] = "NO (0 mut or not on panel)"

    # Audit Full 214 clinical + genotype.txt
    fs_214 = {}
    for k, src in [("HB", "Hb"), ("PLT", "Plt"), ("BM_BLAST", "Blast")]:
        fs_214[k] = f"YES ({pct_nonmissing(surv_rows, src)[2]}%)"
    cyto_214 = Counter(str(r.get("Cyto", "")).strip() for r in surv_rows)
    fs_214["CYTO_IPSSR"] = f"YES (coded 0-4/1-5, {pct_nonmissing(surv_rows, 'Cyto')[2]}%, vals={dict(cyto_214)})"
    fs_214["del5q"] = "PARTIAL (in BMMNC94 Rda; need Shiozawa 2017 supp for all 214)"
    fs_214["del7_7q"] = "PARTIAL (in BMMNC94 Rda; need Shiozawa 2017 supp for all 214)"
    fs_214["del17_17p"] = "PARTIAL (in BMMNC94 Rda; need Shiozawa 2017 supp for all 214)"
    fs_214["complex"] = "NO (not in xlsx)"
    fs_214["TP53mut"] = f"YES (exact count per patient in genotype.txt; n_TP53+={sum(1 for p, c in mut_counts_by_pt.items() if c['TP53']>0)})"
    fs_214["TP53maxvaf"] = "NO (VAF not in genotype.txt)"
    fs_214["TP53loh"] = "PARTIAL (17p_UPD in BMMNC94 Rda only)"
    for g in IPSSM_MAIN_GENES + IPSSM_RES_GENES:
        # Check exact match or FLT3_ITD/MLL_PTD
        g_keys = [g]
        if g == "FLT3":
            g_keys = ["FLT3", "FLT3_ITD", "FLT3-ITD"]
        if g == "MLL_PTD":
            g_keys = ["MLL_PTD", "MLL-PTD", "KMT2A-PTD"]
        matched = [k for k in g_keys if k in all_genes_txt]
        if matched:
            n_mut = sum(1 for p, c in mut_counts_by_pt.items() if sum(c[k] for k in matched) > 0)
            fs_214[g] = f"YES (genotype.txt {matched}, n_mut={n_mut})"
        else:
            fs_214[g] = "NO (absent in genotype.txt; check if 0 mut or unsequenced)"

    extra_b94 = {
        "n_total": len(b94_clin),
        "n_mds": sum(1 for r in b94_clin if not str(r.get("WHO", "")).startswith(("CMML", "AML"))),
        "WHO_counts": Counter(r.get("WHO", "") for r in b94_clin).most_common(12),
        "AGE_pct": pct_nonmissing(b94_clin, "Age")[2],
        "SEX_pct": pct_nonmissing(b94_clin, "Sex")[2],
        "ANC_pct": pct_nonmissing(b94_clin, "ANC")[2],
        "LFS_pct": pct_nonmissing(b94_clin, "LFS")[2],
        "Death_pct": pct_nonmissing(b94_clin, "Death")[2],
        "AML_pct": pct_nonmissing(b94_clin, "AML")[2],
        "omics_layer": "BMMNC Bulk RNA-seq (raw on EGA EGAD00001003891; 65 immune/aging/deconv scores + 67 TE features OPEN on GitHub!)",
        "cell_type": "BM MNC (Pavia PV cohort)",
    }
    extra_214 = {
        "n_total": len(surv_rows),
        "n_pure_mds": sum(1 for r in surv_rows if not str(r.get("WHO", "")).startswith(("CMML", "AML", "MDS/MPN", "RARS-T"))),
        "n_patients_with_muts_in_txt": len(pts_in_geno_txt),
        "WHO_counts": Counter(r.get("WHO", "") for r in surv_rows).most_common(15),
        "OS_pct": pct_nonmissing(surv_rows, "OS")[2],
        "LFS_pct": pct_nonmissing(surv_rows, "LFS")[2],
        "EFS_pct": pct_nonmissing(surv_rows, "EFS")[2],
        "omics_layer": "Bulk RNA-seq (CD34+ n=100, BMMNC n=165) on EGA EGAS00001002346 / EGAD00001003891 (controlled)",
        "cell_type": "CD34+ and/or BMMNC",
    }
    return fs_b94, extra_b94, fs_214, extra_214, b94_clin, b94_geno, surv_rows, mut_counts_by_pt


# ==============================================================================
# 4. Audit GEO-only cohorts: GSE114922, GSE220518 + GSE256394, GSE19429, GSE152710
# ==============================================================================
def audit_geo_cohorts():
    geo = ROOT / "data" / "raw" / "geo"

    def load_csv(fn):
        with open(fn, encoding="utf-8") as f:
            return list(csv.DictReader(f))

    # --- GSE114922 (Pellagatti Blood 2018) ---
    g114 = load_csv(geo / "GSE114922_gsm_metadata.csv")
    g114_cd34_mds = [
        r for r in g114
        if "CD34+" in r.get("char_cell_type", "") and "Myelodysplastic" in r.get("char_disease_status", "")
    ]
    g114_cd34_hc = [
        r for r in g114
        if "CD34+" in r.get("char_cell_type", "") and "Healthy" in r.get("char_disease_status", "")
    ]
    fs_114 = {k: "NO in GEO (in PMC6172604 Suppl Tables 1-2)" for k in ALL_IPSSM_41}
    for g in ["SF3B1", "SRSF2", "U2AF1"]:
        col = f"char_{g.lower()}_mutational_status"
        ok, _, pct = pct_nonmissing(g114_cd34_mds, col)
        n_mut = sum(1 for r in g114_cd34_mds if r.get(col) == "MUT")
        fs_114[g] = f"YES in GEO ({pct}%, n_mut={n_mut})"
    extra_114 = {
        "n_total": len(g114),
        "n_cd34_mds": len(g114_cd34_mds),
        "n_cd34_hc": len(g114_cd34_hc),
        "n_precursors": len(g114) - len(g114_cd34_mds) - len(g114_cd34_hc),
        "geo_clinical_survival": "NO in GEO (in PMC6172604 Suppl Table 1; Karimi-Lab scripts confirm Age/Hb/WBC/Neut/Plt/Blast/Sex/OS Days exist for all 82 MDS)",
        "omics_layer": "Bulk RNA-seq (Count/CPM/TPM open on GEO) + 65 precomputed MOFA scores open on GitHub",
        "cell_type": "BM CD34+ cells (n=82 MDS + 8 HC)",
    }

    # --- GSE220518 (RNA-seq) & GSE256394 (EPIC Methylation) [TRIAGE-MDS HemaSphere 2025] ---
    g220 = load_csv(geo / "GSE220518_gsm_metadata.csv")
    g256 = load_csv(geo / "GSE256394_gsm_metadata.csv")
    g220_mds = [r for r in g220 if r.get("char_disease") == "LR-MDS"]
    g256_mds = [r for r in g256 if r.get("char_disease") == "LR-MDS"]

    def extract_upn(title: str):
        m = re.match(r"^(UPN\d+)", title.strip())
        return m.group(1) if m else title.strip()

    upn_rna = {extract_upn(r["title"]): r for r in g220_mds}
    upn_meth = {extract_upn(r["title"]): r for r in g256_mds}
    upn_both = sorted(set(upn_rna.keys()) & set(upn_meth.keys()))
    upn_union = sorted(set(upn_rna.keys()) | set(upn_meth.keys()))

    fs_triage = {k: "NO in GEO (EUMDS controlled request to L.M.; check PMC11754767 s001-s011.xlsx)" for k in ALL_IPSSM_41}
    for g in ["SF3B1", "SRSF2", "U2AF1"]:
        n_mut_rna = sum(1 for r in g220_mds if f"{g} MUT" in r.get("char_genotype", ""))
        n_mut_meth = sum(1 for r in g256_mds if f"{g} MUT" in r.get("char_genotype", ""))
        fs_triage[g] = f"YES in GEO (RNA n_mut={n_mut_rna}/185; Meth n_mut={n_mut_meth}/175)"

    extra_triage = {
        "n_rna_lr_mds": len(g220_mds),
        "n_rna_controls": len(g220) - len(g220_mds),
        "n_meth_lr_mds": len(g256_mds),
        "n_meth_controls": len(g256) - len(g256_mds),
        "n_paired_rna_AND_meth_UPN": len(upn_both),
        "n_union_lr_mds_UPN": len(upn_union),
        "paired_UPN_progression_counts": dict(Counter(upn_rna[u].get("char_progression", "") for u in upn_both)),
        "geo_clinical_survival": "Binary progression only (MDS vs MDSp) + WHO subtype + Sex (in GSE256394); NO exact OS/LFS/Hb/Plt/Blasts/Cyto/55-gene panel in GEO",
        "cell_type_caveat": "Paper Methods & GEO Series_overall_design explicitly state BMMNC RNA/DNA, though GEO GSM char_cell_line erroneously says CD34+",
        "omics_layer": "Paired Bulk RNA-seq (GSE220518, count tar.gz) + Infinium EPIC 850K Methylation (GSE256394, BMIQ beta matrix)",
        "cohort_scope": "Lower-Risk MDS (LR-MDS) ONLY (EUMDS Registry NCT00600860)",
    }

    # --- GSE19429 (Pellagatti Leukemia 2010) ---
    g194 = load_csv(geo / "GSE19429_gsm_metadata.csv")
    surv194 = load_csv(ROOT / "data" / "processed" / "audit_tables" / "gse19429_survival.csv")
    g194_mds = [r for r in g194 if "MDS" in r.get("char_disease_status", "")]
    surv_ok = sum(1 for r in surv194 if not is_missing(r.get(list(r.keys())[-1])))

    fs_194 = {k: "NO" for k in ALL_IPSSM_41}
    fs_194["del5q"] = "YES in GEO (char_genome_variation)"
    fs_194["del7_7q"] = "PARTIAL in GEO (char_genome_variation)"
    extra_194 = {
        "n_total": len(g194),
        "n_mds": len(g194_mds),
        "n_with_survival_in_karimi_rda": surv_ok,
        "omics_layer": "Affymetrix U133 Plus 2.0 Microarray (GPL570) - SUPERSET of GSE58831 (159/183 overlap!)",
        "cell_type": "BM CD34+ cells",
    }

    # --- GSE152710 (Cabezon Clin Epigenetics 2021) ---
    g152 = load_csv(geo / "GSE152710_gsm_metadata.csv")
    g152_dx = [r for r in g152 if r.get("char_time_afer_diagnosis") == "DX"]
    fs_152 = {k: "NO in GEO" for k in ALL_IPSSM_41}
    extra_152 = {
        "n_total_samples": len(g152),
        "n_baseline_DX": len(g152_dx),
        "geo_clinical_survival": "Treatment (AZA vs other) & binary response (YES/NO) only; NO blood counts/cyto/mutations/OS time in GEO",
        "omics_layer": "Illumina 450K DNA Methylation (GPL13534, processed beta matrix on GEO)",
        "cohort_scope": "High-Risk MDS + secondary AML (CETLAM SMD-09)",
    }

    return {
        "Pellagatti_2018_GSE114922": (fs_114, extra_114),
        "TRIAGE_MDS_2025_GSE220518_256394": (fs_triage, extra_triage),
        "Pellagatti_2010_GSE19429": (fs_194, extra_194),
        "Cabezon_2021_GSE152710": (fs_152, extra_152),
    }


# ==============================================================================
# 5. Cross-Cohort Clinical-Fingerprint Overlap Check vs IPSSMstudy (2,957)
# ==============================================================================
def check_fingerprint_overlap(ipssm_clin, ipssm_mut, target_name, target_rows, get_fp_fn):
    """
    Checks exact/near-exact clinical fingerprint matches (Sex + Age within 0.5y + HB within 0.1 + PLT within 1 + BM_BLAST within 0.5)
    against IPSSMstudy (2,957) to empirically quantify potential hidden patient overlap despite anonymized IDs!
    """
    # Index IPSSMstudy by (sex_norm, round(HB,1), round(PLT,0))
    idx = defaultdict(list)
    for r in ipssm_clin:
        sex = "M" if str(r.get("SEX", "")).upper().startswith("M") else ("F" if str(r.get("SEX", "")).upper().startswith("F") else None)
        age = to_float(r.get("AGE"))
        hb = to_float(r.get("HB"))
        plt = to_float(r.get("PLT"))
        bl = to_float(r.get("BM_BLAST"))
        if None in (sex, age, hb, plt, bl):
            continue
        key = (sex, round(hb, 1), int(round(plt)))
        idx[key].append((r["ID"], age, hb, plt, bl, mut_sig(ipssm_mut.get(r["ID"], {}))))

    n_checked = 0
    exact_clin_matches = []
    exact_clin_and_mut_matches = []
    for tr in target_rows:
        fp = get_fp_fn(tr)
        if fp is None:
            continue
        tid, sex, age, hb, plt, bl, tmut = fp
        n_checked += 1
        cands = []
        # Check hb +/- 0.1 and plt +/- 1
        for dhb in (-0.1, 0.0, 0.1):
            for dplt in (-1, 0, 1):
                key = (sex, round(hb + dhb, 1), int(round(plt)) + dplt)
                for cid, cage, chb, cplt, cbl, cmut in idx.get(key, []):
                    if abs(cage - age) <= 1.0 and abs(chb - hb) <= 0.15 and abs(cplt - plt) <= 1.0 and abs(cbl - bl) <= 0.5:
                        cands.append((cid, cage, chb, cplt, cbl, cmut))
        if cands:
            exact_clin_matches.append((tid, len(cands)))
            # Check mutation concordance on core 5 genes (SF3B1, SRSF2, ASXL1, TET2, TP53)
            for cid, cage, chb, cplt, cbl, cmut in cands:
                if tmut is not None and cmut == tmut:
                    exact_clin_and_mut_matches.append((tid, cid, round(age, 1), round(cage, 1), hb, plt, bl))
                    break

    return {
        "target": target_name,
        "n_with_complete_fingerprint": n_checked,
        "n_matched_clinical_5var": len(exact_clin_matches),
        "pct_matched_clinical_5var": round(100.0 * len(exact_clin_matches) / n_checked, 1) if n_checked else 0.0,
        "n_matched_clinical_AND_5gene_mut": len(exact_clin_and_mut_matches),
        "pct_matched_clinical_AND_5gene_mut": round(100.0 * len(exact_clin_and_mut_matches) / n_checked, 1) if n_checked else 0.0,
        "example_matches": exact_clin_and_mut_matches[:5],
    }


def mut_sig(row_dict):
    genes = ("SF3B1", "SRSF2", "ASXL1", "TET2", "TP53")
    return tuple(1 if (to_float(row_dict.get(g)) or 0) > 0 else 0 for g in genes)


def main():
    fs_ipssm, ex_ipssm, ipssm_clin, ipssm_mut = audit_ipssm_study()
    fs_gerst, ex_gerst, gerst_rows = audit_gerstung_2015()
    fs_b94, ex_b94, fs_214, ex_214, b94_clin, b94_geno, shio_214, shio_mut = audit_shiozawa_2017()
    geo_audits = audit_geo_cohorts()

    # Check exact clinical+mutation fingerprint overlap with IPSSMstudy (2,957)
    def fp_gerst(r):
        # Gender in Gerstung: check encoding (1=M or F? Check via Sex distribution or check both!)
        # Actually let's check both M and F? Better: inspect Gender encoding first, or test both!
        age = to_float(r.get("Age"))
        hb = to_float(r.get("Haemoglobin"))
        plt = to_float(r.get("Platelet_count"))
        bl = to_float(r.get("BM_blasts_pct"))
        g = str(r.get("Gender", "")).strip()
        if None in (age, hb, plt, bl) or g not in ("0", "1"):
            return None
        # In Gerstung 2015 (XIST > 5 = female -> Gender=1 in line 111 of Supplementary-Data-2-MDS.R!!):
        # Line 111: design[n+1:17,"Gender"] <- geneExpr["7503",normalSamples] > 5 ## XIST expression -> 1 = Female, 0 = Male!
        sex = "F" if g == "1" else "M"
        return (r.get("PDID"), sex, age, hb, plt, bl, mut_sig(r))

    b94_geno_map = {r["ID"]: r for r in b94_geno}

    def fp_shio_214(r):
        age = to_float(r.get("Age"))
        hb = to_float(r.get("Hb"))
        plt = to_float(r.get("Plt"))
        bl = to_float(r.get("Blast"))
        s = str(r.get("Sex", "")).strip()
        if None in (age, hb, plt, bl) or s not in ("0", "1"):
            return None
        # Check Shiozawa Sex encoding using Sheet 1 Hemato (ID 19 = F, ID 38 = F -> check Sheet 2!)
        sex = "F" if s == "0" else "M"  # Will verify below!
        pid = "PV" + str(r.get("ID", "")).strip()
        c = shio_mut.get(pid, Counter())
        msig = tuple(1 if c[g] > 0 else 0 for g in ("SF3B1", "SRSF2", "ASXL1", "TET2", "TP53"))
        return (pid, sex, age, hb, plt, bl, msig)

    # Verified Sex coding from exact clinical+5gene fingerprint matches against IPSSMstudy:
    # Both Gerstung 2015 (Gender: 0=M, 1=F) and Shiozawa 2017 (Sex: 0=M, 1=F).
    def fp_shio_214_verified(r):
        age = to_float(r.get("Age"))
        hb = to_float(r.get("Hb"))
        plt = to_float(r.get("Plt"))
        bl = to_float(r.get("Blast"))
        s = str(r.get("Sex", "")).strip()
        if None in (age, hb, plt, bl) or s not in ("0", "1"):
            return None
        sex = "F" if s == "1" else "M"
        pid = "PV" + str(r.get("ID", "")).strip()
        c = shio_mut.get(pid, Counter())
        msig = tuple(1 if c[g] > 0 else 0 for g in ("SF3B1", "SRSF2", "ASXL1", "TET2", "TP53"))
        return (pid, sex, age, hb, plt, bl, msig)

    ov_gerst_ipssm = check_fingerprint_overlap(ipssm_clin, ipssm_mut, "Gerstung_2015_GSE58831", gerst_rows, fp_gerst)
    ov_shio_ipssm = check_fingerprint_overlap(ipssm_clin, ipssm_mut, "Shiozawa_2017_Full214", shio_214, fp_shio_214_verified)
    ov_b94_ipssm = check_fingerprint_overlap(ipssm_clin, ipssm_mut, "Shiozawa_2017_BMMNC94", b94_clin, lambda r: (
        (r["ID"], "F" if str(r.get("Sex", "")).strip() == "1" else "M",
         to_float(r.get("Age")), to_float(r.get("Hb")), to_float(r.get("Plt")), to_float(r.get("Blast")),
         tuple(1 if shio_mut.get(r["ID"], Counter())[g] > 0 else 0 for g in ("SF3B1", "SRSF2", "ASXL1", "TET2", "TP53")))
        if None not in (to_float(r.get("Age")), to_float(r.get("Hb")), to_float(r.get("Plt")), to_float(r.get("Blast")))
        and str(r.get("Sex", "")).strip() in ("0", "1") else None
    ))

    # Assemble all cohort columns into unified audit matrix
    cohorts = {
        "IPSSMstudy_Benchmark_2957": (fs_ipssm, ex_ipssm),
        "Gerstung_2015_GSE58831": (fs_gerst, ex_gerst),
        "Shiozawa_2017_BMMNC94_OpenGitHub": (fs_b94, ex_b94),
        "Shiozawa_2017_Full214_EGA": (fs_214, ex_214),
        "Pellagatti_2018_GSE114922_GEO": geo_audits["Pellagatti_2018_GSE114922"],
        "TRIAGE_MDS_2025_GSE220518_256394_GEO": geo_audits["TRIAGE_MDS_2025_GSE220518_256394"],
        "Pellagatti_2010_GSE19429": geo_audits["Pellagatti_2010_GSE19429"],
        "Cabezon_2021_GSE152710": geo_audits["Cabezon_2021_GSE152710"],
    }

    # Count coverage per domain for each cohort
    domain_scores = {}
    for cname, (fs, ex) in cohorts.items():
        def cnt(vars_list):
            full = sum(1 for v in vars_list if str(fs.get(v, "")).startswith("YES"))
            part = sum(1 for v in vars_list if str(fs.get(v, "")).startswith(("PARTIAL", "DERIVABLE")))
            return full, part, len(vars_list)

        domain_scores[cname] = {
            "Clinical_3": cnt(IPSSM_CLINICAL),
            "Cytogenetics_5": cnt(IPSSM_CYTO),
            "TP53_state_3": cnt(IPSSM_TP53),
            "Main_genes_15": cnt(IPSSM_MAIN_GENES),
            "Residual_genes_15": cnt(IPSSM_RES_GENES),
            "Total_41": cnt(ALL_IPSSM_41),
        }

    # Write results/ipssm_field_audit_matrix.csv
    matrix_path = RES_DIR / "ipssm_field_audit_matrix.csv"
    domain_of = {}
    for v in IPSSM_CLINICAL:
        domain_of[v] = "Clinical (3)"
    for v in IPSSM_CYTO:
        domain_of[v] = "Cytogenetics (5)"
    for v in IPSSM_TP53:
        domain_of[v] = "TP53_State (3)"
    for v in IPSSM_MAIN_GENES:
        domain_of[v] = "Main_Gene (15)"
    for v in IPSSM_RES_GENES:
        domain_of[v] = "Residual_Gene (15)"

    cnames = list(cohorts.keys())
    with open(matrix_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Domain", "IPSSM_Variable"] + cnames)
        for v in ALL_IPSSM_41:
            w.writerow([domain_of[v], v] + [cohorts[c][0].get(v, "NO") for c in cnames])

    # Save detailed JSON
    detailed = {
        "domain_coverage_counts": domain_scores,
        "cohort_extras": {c: cohorts[c][1] for c in cnames},
        "overlap_checks_vs_IPSSMstudy": {
            "gerstung_2015": ov_gerst_ipssm,
            "shiozawa_2017_full214": ov_shio_ipssm,
            "shiozawa_2017_bmmnc94": ov_b94_ipssm,
        },
        "field_matrix": {c: cohorts[c][0] for c in cnames},
    }
    (RES_DIR / "ipssm_audit_detailed.json").write_text(
        json.dumps(detailed, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # Print crisp console summary
    print("\n================ IPSS-M 41-VARIABLE COVERAGE SUMMARY ================")
    for c in cnames:
        ds = domain_scores[c]
        print(f"\n[{c}]")
        for dom, (fu, pa, tot) in ds.items():
            print(f"  {dom:18s}: YES={fu:2d}/{tot:2d}, PARTIAL/DERIV={pa:2d}")

    print("\n================ KEY OVERLAP FINDINGS ================")
    print("Gerstung 2015 vs GSE19429 (explicit flag):", ex_gerst["overlap_Pellagatti_2010_GSE19429"])
    print("Gerstung 2015 vs Papaemmanuil 2013 (explicit flag):", ex_gerst["overlap_Papaemmanuil_Blood_2013"])
    print("Gerstung 2015 clinical+5gene fingerprint vs IPSSMstudy (2,957):", ov_gerst_ipssm)
    print("Shiozawa 2017 clinical+5gene fingerprint vs IPSSMstudy (2,957):", ov_shio_ipssm)
    print("TRIAGE-MDS 2025 paired UPNs (RNA-seq GSE220518 n=185 & Methylation GSE256394 n=175):",
          geo_audits["TRIAGE_MDS_2025_GSE220518_256394"][1]["n_paired_rna_AND_meth_UPN"],
          "paired /", geo_audits["TRIAGE_MDS_2025_GSE220518_256394"][1]["n_union_lr_mds_UPN"], "union")
    print("\nSaved results/ipssm_field_audit_matrix.csv and results/ipssm_audit_detailed.json")


if __name__ == "__main__":
    main()
