"""
03_fetch_supplementary_tables.py
Pure Python 3.12 stdlib script.
Downloads:
  1. Remaining curated clinical/genotype tables & scripts from Karimi-Lab/MDS_MOFA
     (including MDS_Ogawa_Clinical_info.xlsx, GSE19429_survival_data.xls, CD34RNAseq/BMMNC Rmd scripts)
  2. Gerstung et al. (Nat Commun 2015) Supplementary Data 1 (ncomms6901-s2.xlsx) for GSE58831
  3. Checks NCBI PMC / Europe PMC for full-text Data Availability & Supplementary links of:
     - PMID 39850648 / PMC11754767 (HemaSphere 2025 TRIAGE-MDS: GSE220518 + GSE256394)
     - PMID 29930011 (Blood 2018 Pellagatti: GSE114922)
     - PMID 33446256 (CETLAM MDS-09: GSE152710)
"""
import json
import re
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_GH = ROOT / "data" / "raw" / "github" / "Karimi-Lab__MDS_MOFA"
RAW_SUPP = ROOT / "data" / "raw" / "supplementary"
META_DIR = ROOT / "data" / "metadata"
RAW_SUPP.mkdir(parents=True, exist_ok=True)
META_DIR.mkdir(parents=True, exist_ok=True)


def http_get(url: str, accept: str = "*/*", timeout: int = 120, retries: int = 3):
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "Mozilla/5.0 (compatible; beyond-ipssm-audit/1.0)", "Accept": accept},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read(), resp.headers
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(2 * attempt)
    raise last_err


def main():
    summary = {}

    # 1. Karimi-Lab/MDS_MOFA remaining files
    print("=== 1. Downloading remaining Karimi-Lab/MDS_MOFA clinical files ===", flush=True)
    try:
        tree_bytes, hdrs = http_get(
            "https://api.github.com/repos/Karimi-Lab/MDS_MOFA/git/trees/main?recursive=1",
            accept="application/vnd.github+json",
        )
        blobs = {t["path"]: t for t in json.loads(tree_bytes.decode("utf-8"))["tree"] if t["type"] == "blob"}
        want = [
            "Data/MDS_Ogawa_Clinical_info.xlsx",
            "Data/GSE19429_survival_data.xls",
            "Data/MDS_BMMNC_data/MDS_BMMNC_singscores_df_newCat.Rda",
            "Scripts/CD34RNAseq_MOFA_04012023.Rmd",
            "Scripts/BMMNC_MOFA_04012023.Rmd",
            "Scripts/merge_MDS_data.R",
            "Scripts/matrices_preparation_for_MOFA.R",
        ]
        dl = []
        for p in want:
            b = blobs.get(p)
            if not b:
                print(f"  MISSING {p}", flush=True)
                continue
            dest = RAW_GH / p
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists() and dest.stat().st_size == b.get("size", -1):
                print(f"  CACHED {p} ({dest.stat().st_size:,} bytes)", flush=True)
                dl.append(p)
                continue
            sha = b["sha"]
            data, h = http_get(
                f"https://api.github.com/repos/Karimi-Lab/MDS_MOFA/git/blobs/{sha}",
                accept="application/vnd.github.raw",
            )
            dest.write_bytes(data)
            print(f"  OK {p} ({len(data):,} bytes; rem={h.get('X-RateLimit-Remaining')})", flush=True)
            dl.append(p)
        summary["karimi_extra"] = dl
    except Exception as e:
        print("  ERROR Karimi extra:", e, flush=True)
        summary["karimi_extra_error"] = str(e)

    # 2. Gerstung 2015 Nature Communications Supplementary Table (ncomms6901-s2.xlsx)
    print("\n=== 2. Downloading Gerstung 2015 ncomms6901 Supplementary Data (GSE58831 clinical+mutations) ===", flush=True)
    gerstung_urls = [
        "https://www.nature.com/articles/ncomms6901",
    ]
    gerstung_ok = False
    try:
        html_bytes, _ = http_get("https://www.nature.com/articles/ncomms6901", timeout=60)
        html = html_bytes.decode("utf-8", errors="replace")
        esm_links = sorted(set(re.findall(r'https://static-content\.springer\.com/esm/[^"\']+\.(?:xlsx|xls|csv|tsv|txt)', html)))
        print(f"  Found {len(esm_links)} Springer ESM links:", flush=True)
        for u in esm_links:
            print("   ", u, flush=True)
            fname = u.split("/")[-1]
            dest = RAW_SUPP / "gerstung_2015" / fname
            dest.parent.mkdir(parents=True, exist_ok=True)
            try:
                data, _ = http_get(u, timeout=120)
                dest.write_bytes(data)
                print(f"    OK {fname} ({len(data):,} bytes)", flush=True)
                gerstung_ok = True
            except Exception as de:
                print(f"    FAIL {fname}: {de}", flush=True)
        summary["gerstung_esm_links"] = esm_links
    except Exception as e:
        print("  ERROR scraping Nature article page:", e, flush=True)

    if not gerstung_ok:
        try:
            data, _ = http_get("https://www.nature.com/ncomms/2015/150109/ncomms6901/extref/ncomms6901-s2.xlsx", timeout=120)
            dest = RAW_SUPP / "gerstung_2015" / "ncomms6901-s2.xlsx"
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
            print(f"  OK fallback ncomms6901-s2.xlsx ({len(data):,} bytes)", flush=True)
            gerstung_ok = True
        except Exception as e:
            print("  ERROR fallback ncomms6901-s2.xlsx:", e, flush=True)
    summary["gerstung_ok"] = gerstung_ok

    # 3. Query Europe PMC API for PMC11754767 (TRIAGE-MDS 2025), PMID 29930011 (Pellagatti 2018), PMID 33446256 (GSE152710)
    print("\n=== 3. Checking Europe PMC metadata & supplementary links for key papers ===", flush=True)
    epmc_results = {}
    for pmid in ["39850648", "29930011", "33446256", "28827407"]:  # 28827407 = Shiozawa 2017 Blood
        try:
            url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:{pmid}&format=json&resultType=core"
            raw, _ = http_get(url, timeout=60)
            obj = json.loads(raw.decode("utf-8"))
            res = obj.get("resultList", {}).get("result", [])
            if res:
                r0 = res[0]
                pmcid = r0.get("pmcid")
                print(f"  PMID {pmid} -> PMCID={pmcid}, journal={r0.get('journalTitle')}, year={r0.get('pubYear')}, OA={r0.get('isOpenAccess')}", flush=True)
                epmc_results[pmid] = {
                    "pmcid": pmcid,
                    "title": r0.get("title"),
                    "doi": r0.get("doi"),
                    "year": r0.get("pubYear"),
                    "isOpenAccess": r0.get("isOpenAccess"),
                }
                if pmcid:
                    # Fetch PMC HTML page to discover supplementary file links
                    try:
                        pmc_html_bytes, _ = http_get(f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/", timeout=60)
                        pmc_html = pmc_html_bytes.decode("utf-8", errors="replace")
                        supp_links = sorted(set(re.findall(r'https?://[^"\'\s<>]+\.(?:xlsx|xls|csv|tsv|zip|pdf)', pmc_html)))
                        # Filter likely supplementary files
                        supp_links = [u for u in supp_links if any(k in u.lower() for k in ("bin", "supp", "moesm", "hem3", "blood", "table", "data", "static-content", "pmc.ncbi"))]
                        epmc_results[pmid]["pmc_supp_links"] = supp_links[:30]
                        print(f"    PMC supp links ({len(supp_links)}):", supp_links[:8], flush=True)
                        # Extract Data Availability section snippet if present
                        m = re.search(r'(Data Availability.{0,1500})', re.sub(r'<[^>]+>', ' ', pmc_html), re.I)
                        if m:
                            epmc_results[pmid]["data_availability_snippet"] = re.sub(r'\s+', ' ', m.group(1))[:1000]
                    except Exception as pe:
                        epmc_results[pmid]["pmc_fetch_error"] = str(pe)
        except Exception as e:
            print(f"  ERROR EPMC {pmid}: {e}", flush=True)
            epmc_results[pmid] = {"error": str(e)}
    summary["epmc"] = epmc_results

    (META_DIR / "03_supplementary_fetch_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("\nDone! Saved data/metadata/03_supplementary_fetch_summary.json", flush=True)


if __name__ == "__main__":
    main()
