"""
05_prep_expression_and_verify_codings.py
1. Downloads GSE19429_exprs.rds (26.6 MB) from Karimi-Lab/MDS_MOFA via GitHub API
   (gives normalized Affymetrix expression for 183 MDS + 17 HC, covering 116/159 of GSE58831!).
2. Inspects gene_signatures_230607.xlsx (exact gene sets used by Karimi-Lab eLife 2024).
3. Empirically verifies Shiozawa `Cyto` (0..4) coding against IPSSMstudy `CYTO_IPSSR`
   using the 26 exact fingerprint-matched patients!
4. Also checks exact overlap between GSE19429 MDS001..MDS183 and Gerstung 2015's 124 sequenced MDS!
"""
import csv
import json
import re
import urllib.request
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
import importlib.util

ROOT = Path(__file__).resolve().parent.parent
GH_KARIMI = ROOT / "data" / "raw" / "github" / "Karimi-Lab__MDS_MOFA"
META_DIR = ROOT / "data" / "metadata"


def read_xlsx_all_sheets(path: Path):
    ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    out = {}
    with zipfile.ZipFile(path) as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        sheets = [(s.attrib.get("name"), i + 1) for i, s in enumerate(wb.findall(".//a:sheet", ns))]
        sst = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("a:si", ns):
                sst.append("".join(t.text or "" for t in si.findall(".//a:t", ns)))
        for sname, idx in sheets:
            sf = f"xl/worksheets/sheet{idx}.xml"
            if sf not in z.namelist():
                continue
            sh = ET.fromstring(z.read(sf))
            rows = []
            for r in sh.findall(".//a:sheetData/a:row", ns):
                vals = []
                for c in r.findall("a:c", ns):
                    t = c.attrib.get("t")
                    v = c.find("a:v", ns)
                    if v is None:
                        vals.append("")
                    elif t == "s":
                        vals.append(sst[int(v.text)])
                    else:
                        vals.append(v.text or "")
                rows.append(vals)
            out[sname] = rows
    return out


def main():
    # 1. Inspect gene_signatures_230607.xlsx
    print("=== 1. Inspecting gene_signatures_230607.xlsx ===", flush=True)
    sig_xlsx = GH_KARIMI / "Data" / "gene_signatures_230607.xlsx"
    sheets = read_xlsx_all_sheets(sig_xlsx)
    for sn, rows in sheets.items():
        print(f"  Sheet '{sn}': rows={len(rows)}, head={rows[:3]}", flush=True)

    # 2. Verify Shiozawa Cyto coding (0..4) against IPSSMstudy CYTO_IPSSR using matched patients
    print("\n=== 2. Verifying Shiozawa Cyto (0..4) vs IPSSMstudy CYTO_IPSSR ===", flush=True)
    spec = importlib.util.spec_from_file_location("aud", str(ROOT / "scripts" / "04_run_ipssm_completeness_audit.py"))
    aud = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(aud)

    _, _, iclin, imut = aud.audit_ipssm_study()
    _, _, _, _, bclin, bgeno, s214, smut = aud.audit_shiozawa_2017()
    iclin_map = {r["ID"]: r for r in iclin}
    s214_map = {"PV" + str(r["ID"]).strip(): r for r in s214}

    audit_det = json.loads((ROOT / "results" / "ipssm_audit_detailed.json").read_text(encoding="utf-8"))
    # Re-run full match list for Shiozawa 214 to verify Cyto mapping
    cyto_pairs = Counter()
    for pid, sr in s214_map.items():
        age, hb, plt, bl = aud.to_float(sr.get("Age")), aud.to_float(sr.get("Hb")), aud.to_float(sr.get("Plt")), aud.to_float(sr.get("Blast"))
        if None in (age, hb, plt, bl):
            continue
        tsex = "F" if str(sr.get("Sex", "")).strip() == "1" else "M"
        sc = smut.get(pid, Counter())
        tmut = tuple(1 if sc[g] > 0 else 0 for g in ("SF3B1", "SRSF2", "ASXL1", "TET2", "TP53"))
        for ir in iclin:
            if ir.get("SEX") != tsex:
                continue
            cage, chb, cplt, cbl = aud.to_float(ir.get("AGE")), aud.to_float(ir.get("HB")), aud.to_float(ir.get("PLT")), aud.to_float(ir.get("BM_BLAST"))
            if None in (cage, chb, cplt, cbl):
                continue
            if abs(cage - age) <= 1.0 and abs(chb - hb) <= 0.15 and abs(cplt - plt) <= 1.0 and abs(cbl - bl) <= 0.5:
                if aud.mut_sig(imut.get(ir["ID"], {})) == tmut:
                    cyto_pairs[(str(sr.get("Cyto", "")).strip(), ir.get("CYTO_IPSSR", ""))] += 1
                    break
    print("  Empirical (Shiozawa Cyto, IPSSMstudy CYTO_IPSSR) pairs:", dict(cyto_pairs), flush=True)

    # Also check Shiozawa BMMNC94 Cyto vs del5q/del7q/17p/CNA count
    bgeno_map = {r["ID"]: r for r in bgeno}
    cna_cols = [c for c in bgeno[0].keys() if any(x in c for x in ("_Deletion", "_Gain"))]
    by_cyto = {}
    for r in bclin:
        cy = str(r.get("Cyto", "")).strip()
        gr = bgeno_map.get(r["ID"], {})
        n_cna = sum(1 for c in cna_cols if (aud.to_float(gr.get(c)) or 0) > 0)
        d5 = gr.get("5q_Deletion", "0")
        d7 = gr.get("7/7q_Deletion", "0")
        d17 = gr.get("17p_Deletion", "0")
        by_cyto.setdefault(cy, []).append((n_cna, d5, d7, d17))
    for cy, vals in sorted(by_cyto.items()):
        avg_cna = sum(v[0] for v in vals) / len(vals)
        print(f"  Shiozawa BMMNC94 Cyto={cy}: n={len(vals)}, mean_CNAs={avg_cna:.2f}, del5q={sum(int(v[1]) for v in vals)}, del7q={sum(int(v[2]) for v in vals)}, del17p={sum(int(v[3]) for v in vals)}", flush=True)

    # 3. Check exact overlap of Gerstung 124 sequenced MDS with GSE19429 MDS001..MDS183
    print("\n=== 3. Checking Gerstung 124 sequenced MDS vs GSE19429_exprs sample IDs ===", flush=True)
    _, grows = aud.read_xlsx_sheet(ROOT / "data" / "raw" / "supplementary" / "gerstung_2015" / "ncomms6901-s2.xlsx", 1, 2)
    g124 = [r for r in grows if r.get("Type") == "MDS" and not aud.is_missing(r.get("PDID")) and not aud.is_missing(r.get("GEOID"))]
    mds_ids_124 = []
    for r in g124:
        m = re.search(r"(MDS\d+)", r.get("File", ""))
        mds_ids_124.append(m.group(1) if m else "")
    in_pell2010 = sum(1 for r in g124 if r.get("Described in Pellagatti et al, Leukemia 2010") == "yes")
    # Compare with GSE19429_singscores / survival IDs
    with open(ROOT / "data" / "processed" / "audit_tables" / "gse19429_survival.csv", encoding="utf-8") as f:
        ids_19429 = set(r["ID"] for r in csv.DictReader(f))
    matched_ids = [x for x in mds_ids_124 if x in ids_19429]
    print(f"  Gerstung sequenced MDS: n={len(g124)}, flag_Pell2010={in_pell2010}, exact MDSxxx match in GSE19429={len(matched_ids)}", flush=True)

    # 4. Download GSE19429_exprs.rds (26.6MB) from Karimi-Lab/MDS_MOFA via GitHub API
    print("\n=== 4. Downloading GSE19429_exprs.rds from Karimi-Lab/MDS_MOFA ===", flush=True)
    dest_rds = GH_KARIMI / "Data" / "GSE19429_exprs.rds"
    if dest_rds.exists() and dest_rds.stat().st_size > 20_000_000:
        print(f"  CACHED {dest_rds.name} ({dest_rds.stat().st_size:,} bytes)", flush=True)
    else:
        req = urllib.request.Request(
            "https://api.github.com/repos/Karimi-Lab/MDS_MOFA/git/trees/main?recursive=1",
            headers={"User-Agent": "beyond-ipssm/1.0", "Accept": "application/vnd.github+json"},
        )
        with urllib.request.urlopen(req, timeout=60) as r:
            tree = json.loads(r.read().decode("utf-8"))["tree"]
        sha = next((t["sha"] for t in tree if t["path"] == "Data/GSE19429_exprs.rds"), None)
        if sha:
            req2 = urllib.request.Request(
                f"https://api.github.com/repos/Karimi-Lab/MDS_MOFA/git/blobs/{sha}",
                headers={"User-Agent": "beyond-ipssm/1.0", "Accept": "application/vnd.github.raw"},
            )
            with urllib.request.urlopen(req2, timeout=300) as r2:
                data = r2.read()
            dest_rds.write_bytes(data)
            print(f"  OK {dest_rds.name} ({len(data):,} bytes)", flush=True)

    # Also test if GSE58831 series matrix or GSE19429_RAW is needed; check www.ncbi.nlm.nih.gov/geo/download for GSE58831
    print("\n=== 5. Checking GSE58831 expression downloadability via NCBI HTTPS ===", flush=True)
    for test_url in [
        "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE58831&format=file",
    ]:
        try:
            req = urllib.request.Request(test_url, method="HEAD", headers={"User-Agent": "beyond-ipssm/1.0"})
            with urllib.request.urlopen(req, timeout=20) as r:
                print(f"  HEAD {r.status} {test_url} -> Content-Length={r.headers.get('Content-Length')}, Type={r.headers.get('Content-Type')}", flush=True)
        except Exception as e:
            print(f"  HEAD fail {test_url}: {e}", flush=True)


if __name__ == "__main__":
    main()
