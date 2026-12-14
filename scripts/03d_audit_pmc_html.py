"""
03d_audit_pmc_html.py
Fetches NCBI PMC HTML pages directly for PMC11754767 (TRIAGE-MDS 2025),
PMC6172604 (Pellagatti 2018 / GSE114922), and PMC7809812 (Cabezon 2021 / GSE152710)
to extract exact Data Availability, Supplementary Table URLs, and clinical/genomic variable details.
"""
import json
import re
import urllib.request
from pathlib import Path

META_DIR = Path(__file__).resolve().parent.parent / "data" / "metadata"
RAW_SUPP = Path(__file__).resolve().parent.parent / "data" / "raw" / "supplementary"
RAW_SUPP.mkdir(parents=True, exist_ok=True)


def main():
    out = {}
    for name, pmcid in [
        ("triage_mds_2025", "PMC11754767"),
        ("pellagatti_2018", "PMC6172604"),
        ("cabezon_2021", "PMC7809812"),
    ]:
        url = f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"
        print(f"\n=== {name} ({pmcid}) ===", flush=True)
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                html = r.read().decode("utf-8", errors="replace")
            hrefs = re.findall(r'href="([^"]+)"', html)
            supp_hrefs = sorted(
                set(
                    h for h in hrefs
                    if any(k in h.lower() for k in ("bin/", "supp", "moesm", "hem3", "blood", ".xlsx", ".xls", ".csv", ".zip", "table", "github", "zenodo", "ega"))
                    and not h.startswith("#")
                )
            )
            plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
            da = re.findall(r"(?:DATA AVAILABILITY|Data availability|Supporting Information|Supplemental|Supplementary Information|Additional file).{0,900}", plain)
            panel = re.findall(r"(?:targeted|gene panel|genes were|IPSS-M|IPSS-R|cytogenetic|karyotype|somatic mutation|overall survival).{0,260}", plain, re.I)

            out[name] = {
                "pmcid": pmcid,
                "html_len": len(html),
                "supp_hrefs": supp_hrefs[:35],
                "data_avail": [x[:700] for x in da[:5]],
                "panel_mentions": [x[:240] for x in panel[:8]],
            }
            print(f"  HTML len={len(html):,}; supp_hrefs ({len(supp_hrefs)}):", flush=True)
            for h in supp_hrefs[:12]:
                print("   ", h, flush=True)
            for x in da[:3]:
                print("  DA:", x[:400], flush=True)
            for x in panel[:4]:
                print("  PANEL:", x[:220], flush=True)

            # Try downloading any direct bin/xlsx/xls/csv/zip links hosted on pmc.ncbi.nlm.nih.gov
            dl = []
            for h in supp_hrefs:
                if any(h.lower().endswith(ext) for ext in (".xlsx", ".xls", ".csv", ".tsv", ".zip", ".docx")):
                    full_u = h if h.startswith("http") else f"https://pmc.ncbi.nlm.nih.gov{h}"
                    fname = full_u.split("/")[-1].split("?")[0]
                    try:
                        req2 = urllib.request.Request(full_u, headers={"User-Agent": "Mozilla/5.0"})
                        with urllib.request.urlopen(req2, timeout=45) as r2:
                            b = r2.read()
                        if len(b) > 300 and not b[:15].lstrip().startswith(b"<!DOCTYPE"):
                            dest = RAW_SUPP / name / fname
                            dest.parent.mkdir(parents=True, exist_ok=True)
                            dest.write_bytes(b)
                            print(f"  DOWNLOADED {fname} ({len(b):,} bytes)", flush=True)
                            dl.append({"file": fname, "bytes": len(b), "url": full_u})
                    except Exception as de:
                        print(f"  (dl fail {fname}: {de})", flush=True)
            out[name]["downloaded"] = dl
        except Exception as e:
            print(f"  ERROR {name}: {e}", flush=True)
            out[name] = {"error": str(e)}

    (META_DIR / "03d_pmc_html_audit.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("\nSaved data/metadata/03d_pmc_html_audit.json", flush=True)


if __name__ == "__main__":
    main()
