"""
11b_extract_triage_and_download_geo_matrices.py
1. Extracts and inspects all 11 Excel sheets inside PMC11754767_supplementaryFiles.zip (TRIAGE-MDS 2025).
2. Downloads GSE220518_count_MDS.tar.gz (7.77 MB) and GSE114922_TPM_table.txt.gz (21.31 MB)
   via official NCBI GEO HTTPS endpoint.
3. Checks if Europe PMC serves PMC6172604/supplementaryFiles (Pellagatti 2018 Blood).
"""
import json
import time
import urllib.parse
import urllib.request
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SUPP_TRIAGE = ROOT / "data" / "raw" / "supplementary" / "triage_mds_2025"
SUPP_PELL = ROOT / "data" / "raw" / "supplementary" / "pellagatti_2018"
MAT_DIR = ROOT / "data" / "raw" / "geo_matrices"
MAT_DIR.mkdir(parents=True, exist_ok=True)
SUPP_PELL.mkdir(parents=True, exist_ok=True)


def inspect_xlsx_summary(path: Path) -> dict:
    ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    info = {"file": path.name, "bytes": path.stat().st_size, "sheets": []}
    try:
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
                rows = sh.findall(".//a:sheetData/a:row", ns)
                preview = []
                for r in rows[:3]:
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
                    preview.append(vals[:18])
                info["sheets"].append({"name": sname, "nrows": len(rows), "preview": preview})
    except Exception as e:
        info["error"] = str(e)
    return info


def download_url(url: str, dest: Path, timeout: int = 180, retries: int = 3):
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for att in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "beyond-ipssm/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = r.read()
            dest.write_bytes(data)
            return len(data)
        except Exception as e:
            last_err = e
            if att < retries:
                time.sleep(2 * att)
    raise last_err


def main():
    # 1. Extract & inspect all 11 Excel tables of TRIAGE-MDS 2025
    print("=== 1. Extracting & inspecting TRIAGE-MDS 2025 (PMC11754767) Excel supplements ===", flush=True)
    zp = SUPP_TRIAGE / "PMC11754767_supplementaryFiles.zip"
    triage_catalog = []
    with zipfile.ZipFile(zp) as z:
        for nm in sorted(z.namelist()):
            if nm.lower().endswith((".xlsx", ".docx")):
                out_f = SUPP_TRIAGE / nm
                if not out_f.exists():
                    z.extract(nm, SUPP_TRIAGE)
                if nm.lower().endswith(".xlsx"):
                    s = inspect_xlsx_summary(out_f)
                    triage_catalog.append(s)
                    print(f"\n  [{nm}] ({s['bytes']:,} bytes):", flush=True)
                    for sh in s["sheets"]:
                        print(f"    Sheet '{sh['name']}' (rows={sh['nrows']}): row1={sh['preview'][0][:10] if sh['preview'] else []}", flush=True)
                        if len(sh["preview"]) > 1:
                            print(f"      row2={sh['preview'][1][:10]}", flush=True)

    (ROOT / "data" / "metadata" / "11_triage_supp_catalog.json").write_text(
        json.dumps(triage_catalog, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # 2. Download GSE220518_count_MDS.tar.gz and GSE114922_TPM_table.txt.gz
    print("\n=== 2. Downloading GEO RNA-seq matrices via official NCBI HTTPS ===", flush=True)
    geo_files = [
        ("GSE220518", "GSE220518_count_MDS.tar.gz"),
        ("GSE114922", "GSE114922_TPM_table.txt.gz"),
    ]
    for acc, fname in geo_files:
        dest = MAT_DIR / fname
        if dest.exists() and dest.stat().st_size > 1_000_000:
            print(f"  CACHED {fname} ({dest.stat().st_size:,} bytes)", flush=True)
            continue
        url = f"https://www.ncbi.nlm.nih.gov/geo/download/?acc={acc}&format=file&file={urllib.parse.quote(fname)}"
        try:
            sz = download_url(url, dest, timeout=240, retries=3)
            print(f"  OK {fname} ({sz:,} bytes)", flush=True)
        except Exception as e:
            print(f"  FAIL {fname}: {e}", flush=True)

    # 3. Quick check on Europe PMC supplementaryFiles for PMC6172604 (Pellagatti 2018 Blood)
    print("\n=== 3. Checking Europe PMC supplementaryFiles for PMC6172604 ===", flush=True)
    try:
        req = urllib.request.Request(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6172604/supplementaryFiles",
            headers={"User-Agent": "beyond-ipssm/1.0"},
        )
        with urllib.request.urlopen(req, timeout=30) as r:
            zdata = r.read()
        if len(zdata) > 500 and zdata[:2] == b"PK":
            pz = SUPP_PELL / "PMC6172604_supplementaryFiles.zip"
            pz.write_bytes(zdata)
            with zipfile.ZipFile(pz) as z:
                print("  OK PMC6172604 zip downloaded! Contents:", z.namelist(), flush=True)
        else:
            print(f"  Non-zip response ({len(zdata)} bytes)", flush=True)
    except Exception as e:
        print(f"  Not available via EPMC API (expected for non-OA Blood article): {e}", flush=True)


if __name__ == "__main__":
    main()
