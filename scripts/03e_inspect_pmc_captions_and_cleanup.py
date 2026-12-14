"""
03e_inspect_pmc_captions_and_cleanup.py
1. Inspects and deletes invalid HTML stubs (non-zip/non-xlsx) downloaded from pmc /bin/.
2. Extracts full Supplementary Table captions, Data Availability Statements, and exact
   gene panel / clinical variable descriptions from PMC11754767 (TRIAGE-MDS 2025)
   and PMC6172604 (Pellagatti 2018 / GSE114922) HTML pages.
"""
import json
import re
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_SUPP = ROOT / "data" / "raw" / "supplementary"
META_DIR = ROOT / "data" / "metadata"

# 1. Inspect & clean stubs
for sub in ("triage_mds_2025", "pellagatti_2018", "cabezon_2021"):
    d = RAW_SUPP / sub
    if not d.exists():
        continue
    shown = False
    for f in list(d.iterdir()):
        if f.is_file():
            head = f.read_bytes()[:200]
            if head[:2] != b"PK":  # xlsx/docx/zip always start with PK
                if not shown:
                    print(f"[{sub}] Stub sample ({f.name}, {f.stat().st_size}B):", head[:160])
                    shown = True
                f.unlink()

# 2. Extract exact Supplementary captions & Data Availability from PMC HTML
details = {}
for name, pmcid in [("triage_mds_2025", "PMC11754767"), ("pellagatti_2018", "PMC6172604"), ("cabezon_2021", "PMC7809812")]:
    url = f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        html = r.read().decode("utf-8", errors="replace")

    # Find each bin/ filename and 300 chars around it
    captions = []
    for m in re.finditer(r'href="(/articles/instance/\d+/bin/[^"]+)"', html):
        start = max(0, m.start() - 250)
        end = min(len(html), m.end() + 400)
        snippet = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html[start:end])).strip()
        captions.append({"file": m.group(1).split("/")[-1], "url": "https://pmc.ncbi.nlm.nih.gov" + m.group(1), "context": snippet})

    # Find Data Availability section
    plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    da_sec = []
    for kw in ["DATA AVAILABILITY STATEMENT", "Data availability", "Availability of data and materials", "Authorship"]:
        idx = plain.find(kw)
        if idx != -1:
            da_sec.append(plain[idx:idx + 1200])

    # Find sequencing / clinical methods
    meth_sec = []
    for kw in ["55‐gene panel", "55-gene panel", "27‐gene panel", "IPSS‐M", "IPSS-M", "Patient samples", "targeted next-generation sequencing"]:
        idx = plain.lower().find(kw.lower())
        if idx != -1:
            meth_sec.append(plain[max(0, idx - 150):idx + 600])

    details[name] = {
        "pmcid": pmcid,
        "supp_files": captions,
        "data_availability": da_sec,
        "methods_snippets": meth_sec[:6],
    }
    print(f"\n=== {name} ({pmcid}) ===")
    print(f"  Supplementary files listed ({len(captions)}):")
    seen = set()
    for c in captions:
        if c["file"] not in seen:
            seen.add(c["file"])
            print(f"    - {c['file']}: {c['context'][:220]}")
    for d in da_sec[:2]:
        print("  DATA AVAIL:", d[:500])

(META_DIR / "03e_pmc_supp_catalog.json").write_text(
    json.dumps(details, indent=2, ensure_ascii=False), encoding="utf-8"
)
print("\nSaved data/metadata/03e_pmc_supp_catalog.json")
