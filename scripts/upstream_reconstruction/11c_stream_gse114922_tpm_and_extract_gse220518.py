"""
11c_stream_gse114922_tpm_and_extract_gse220518.py
1. Extracts count_MDS.txt and meta_MDS.txt from GSE220518_count_MDS.tar.gz.
2. Streams GSE114922_TPM_table.txt.gz (21.3 MB) in 64KB chunks with progress & retry.
"""
import tarfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAT_DIR = ROOT / "data" / "raw" / "geo_matrices"

# 1. Extract GSE220518
tgz = MAT_DIR / "GSE220518_count_MDS.tar.gz"
out_220 = MAT_DIR / "GSE220518"
out_220.mkdir(parents=True, exist_ok=True)
if not (out_220 / "count_MDS.txt").exists():
    with tarfile.open(tgz, "r:gz") as tf:
        tf.extractall(out_220)
    print("Extracted GSE220518 count_MDS.txt & meta_MDS.txt", flush=True)
else:
    print("GSE220518 already extracted", flush=True)

# 2. Stream GSE114922_TPM_table.txt.gz AND GSE114922_Count_table.txt.gz (for uniform CPM-vs-CPM sensitivity)
for fname, min_bytes in [("GSE114922_TPM_table.txt.gz", 20_000_000), ("GSE114922_Count_table.txt.gz", 5_000_000)]:
    dest = MAT_DIR / fname
    if dest.exists() and dest.stat().st_size > min_bytes:
        print(f"CACHED {dest.name} ({dest.stat().st_size:,} bytes)", flush=True)
    else:
        url = "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE114922&format=file&file=" + urllib.parse.quote(fname)
        for att in range(1, 4):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "beyond-ipssm/1.1"})
                with urllib.request.urlopen(req, timeout=60) as r:
                    total = int(r.headers.get("Content-Length", "0") or 0)
                    got = 0
                    tmp = dest.with_suffix(".part")
                    with open(tmp, "wb") as fh:
                        while True:
                            chunk = r.read(65536)
                            if not chunk:
                                break
                            fh.write(chunk)
                            got += len(chunk)
                            if got % (5 * 1024 * 1024) < 65536:
                                print(f"  {fname}: {got/1e6:.1f}/{total/1e6:.1f} MB", flush=True)
                    tmp.replace(dest)
                    print(f"OK {dest.name} ({got:,} bytes)", flush=True)
                    break
            except Exception as e:
                print(f"  Attempt {att} failed for {fname}: {e}", flush=True)
                time.sleep(3)
