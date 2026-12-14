"""
11a_check_geo_downloads_and_local_supps.py
1. Checks if user already placed any browser-downloaded PMC supplements in data/raw/supplementary/.
2. Performs HTTPS HEAD checks on official NCBI GEO download URLs for:
   - GSE114922 (Count_table.txt.gz, TPM_table.txt.gz)
   - GSE220518 (count_MDS.tar.gz, event.tar.gz)
   - GSE256394 (BMIQ_all.tsv.gz)
"""
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SUPP_DIR = ROOT / "data" / "raw" / "supplementary"

print("=== 1. Local supplementary files ===")
for sub in ("pellagatti_2018", "triage_mds_2025", "cabezon_2021"):
    d = SUPP_DIR / sub
    files = list(d.iterdir()) if d.exists() else []
    print(f"  {sub}: {len(files)} files -> {[f.name for f in files]}")

print("\n=== 2. NCBI GEO HTTPS download HEAD check ===")
targets = [
    ("GSE114922", "GSE114922_TPM_table.txt.gz"),
    ("GSE114922", "GSE114922_Count_table.txt.gz"),
    ("GSE220518", "GSE220518_count_MDS.tar.gz"),
    ("GSE220518", "GSE220518_event.tar.gz"),
    ("GSE256394", "GSE256394_BMIQ_all.tsv.gz"),
]
for acc, fname in targets:
    url = f"https://www.ncbi.nlm.nih.gov/geo/download/?acc={acc}&format=file&file={urllib.parse.quote(fname)}"
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "beyond-ipssm/1.0"})
        with urllib.request.urlopen(req, timeout=25) as r:
            cl = r.headers.get("Content-Length")
            mb = f"{int(cl)/1e6:.2f} MB" if cl and cl.isdigit() else str(cl)
            print(f"  OK {r.status} | {acc}/{fname} | size={mb} | type={r.headers.get('Content-Type')}")
    except Exception as e:
        print(f"  FAIL | {acc}/{fname} | {e}")
