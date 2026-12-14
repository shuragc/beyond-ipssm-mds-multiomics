"""
03b_fetch_pmc_supplements_and_karimi.py
Fetches:
  1. Karimi-Lab/MDS_MOFA remaining clinical tables & Rmd scripts (using cached tree JSON + GitHub API blobs)
  2. Europe PMC fullTextXML & PMC supplementary tables for:
     - PMID 25574665 (Gerstung 2015, GSE58831 -> ncomms6901-s2.xlsx via PMC!)
     - PMC11754767 (TRIAGE-MDS HemaSphere 2025, GSE220518 + GSE256394)
     - PMC6172604  (Pellagatti Blood 2018, GSE114922)
     - PMC7809812  (Cabezon Clin Epigenetics 2021, GSE152710)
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


def http_get(url: str, accept: str = "*/*", timeout: int = 120, retries: int = 5):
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
                time.sleep(3 * attempt)
    raise last_err


def find_pmc_supp_in_xml(pmcid: str, xml_text: str):
    # Extract supplementary-material hrefs & labels
    supps = []
    for m in re.finditer(r'<supplementary-material[^>]*>.*?</supplementary-material>', xml_text, re.S | re.I):
        blk = m.group(0)
        hrefs = re.findall(r'xlink:href="([^"]+)"', blk)
        label = re.findall(r'<label>(.*?)</label>', blk, re.S)
        cap = re.findall(r'<caption[^>]*>(.*?)</caption>', blk, re.S)
        cap_clean = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', cap[0])).strip() if cap else ""
        supps.append({
            "label": re.sub(r'<[^>]+>', '', label[0]).strip() if label else "",
            "hrefs": hrefs,
            "caption": cap_clean[:300],
        })
    # Also find any xlink:href pointing to xlsx/xls/csv/tsv/zip/docx/pdf
    extra_hrefs = sorted(set(re.findall(r'xlink:href="([^"]+\.(?:xlsx|xls|csv|tsv|zip|txt|docx|pdf))"', xml_text, re.I)))
    # Extract Data Availability / GitHub / Zenodo / EGA / GEO mentions
    plain = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', xml_text))
    da_matches = re.findall(r'(?:DATA AVAILABILITY|Data availability|Supplementary Information|availability of data).{0,1200}', plain, re.I)
    urls = sorted(set(re.findall(r'https?://[^\s<>"\')]+', plain)))
    interesting_urls = [u for u in urls if any(k in u.lower() for k in ("github", "zenodo", "figshare", "dryad", "ega", "geo", "ncbi", "wiley", "springer", "nature", "ash", "hematolog", "mds"))]
    return {
        "supplementary_materials": supps,
        "extra_hrefs": extra_hrefs,
        "data_availability": [d[:800] for d in da_matches[:3]],
        "interesting_urls": interesting_urls[:25],
    }


def main():
    out = {}

    # 1. Karimi-Lab/MDS_MOFA extra files
    print("=== 1. Fetching remaining Karimi-Lab/MDS_MOFA files ===", flush=True)
    try:
        tree_bytes, _ = http_get(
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
        got = []
        for p in want:
            b = blobs.get(p)
            if not b:
                continue
            dest = RAW_GH / p
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists() and dest.stat().st_size == b.get("size", -1):
                print(f"  CACHED {p}", flush=True)
                got.append(p)
                continue
            data, h = http_get(
                f"https://api.github.com/repos/Karimi-Lab/MDS_MOFA/git/blobs/{b['sha']}",
                accept="application/vnd.github.raw",
            )
            dest.write_bytes(data)
            print(f"  OK {p} ({len(data):,} bytes; rem={h.get('X-RateLimit-Remaining')})", flush=True)
            got.append(p)
        out["karimi_extra"] = got
    except Exception as e:
        print("  ERROR Karimi:", e, flush=True)
        out["karimi_error"] = str(e)

    # 2. Look up Gerstung 2015 PMCID via Europe PMC
    print("\n=== 2. Querying Europe PMC fullTextXML for 4 key papers ===", flush=True)
    papers = {
        "gerstung_2015": {"pmid": "25574665"},
        "triage_mds_2025": {"pmid": "39850648", "pmcid": "PMC11754767"},
        "pellagatti_2018": {"pmid": "29930011", "pmcid": "PMC6172604"},
        "cabezon_2021": {"pmid": "33446256", "pmcid": "PMC7809812"},
    }
    epmc_out = {}
    for name, info in papers.items():
        pmcid = info.get("pmcid")
        if not pmcid:
            try:
                raw, _ = http_get(
                    f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:{info['pmid']}&format=json",
                    timeout=60,
                )
                res = json.loads(raw.decode("utf-8")).get("resultList", {}).get("result", [])
                if res:
                    pmcid = res[0].get("pmcid")
            except Exception as e:
                print(f"  Lookup failed for {name}: {e}", flush=True)
        print(f"\n--- {name} (PMID={info['pmid']}, PMCID={pmcid}) ---", flush=True)
        rec = {"pmid": info["pmid"], "pmcid": pmcid}
        if pmcid:
            try:
                xml_bytes, _ = http_get(
                    f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
                    timeout=90,
                )
                xml_text = xml_bytes.decode("utf-8", errors="replace")
                (RAW_SUPP / f"{name}_{pmcid}.xml").write_text(xml_text, encoding="utf-8")
                parsed = find_pmc_supp_in_xml(pmcid, xml_text)
                rec.update(parsed)
                print(f"  XML saved ({len(xml_bytes):,} bytes); supp_materials={len(parsed['supplementary_materials'])}, extra_hrefs={parsed['extra_hrefs']}", flush=True)
                for s in parsed["supplementary_materials"][:8]:
                    print(f"    SUPP: {s['label']} | hrefs={s['hrefs']} | {s['caption'][:120]}", flush=True)
                if parsed["data_availability"]:
                    print(f"    DATA AVAIL: {parsed['data_availability'][0][:300]}", flush=True)

                # Attempt to download xlsx/xls/csv/zip supplementary files directly from PMC bin
                all_hrefs = list(parsed["extra_hrefs"])
                for s in parsed["supplementary_materials"]:
                    for h in s["hrefs"]:
                        if h not in all_hrefs:
                            all_hrefs.append(h)
                dl_supps = []
                for h in all_hrefs:
                    if not any(h.lower().endswith(ext) for ext in (".xlsx", ".xls", ".csv", ".tsv", ".txt", ".zip")):
                        continue
                    fname = h.split("/")[-1]
                    if h.startswith("http"):
                        urls_try = [h]
                    else:
                        urls_try = [
                            f"https://pmc.ncbi.nlm.nih.gov/articles/instance/{pmcid[3:]}/bin/{fname}",
                            f"https://cdn.ncbi.nlm.nih.gov/pmc/blobs/{pmcid}/{fname}",
                            f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles",
                        ]
                    dest = RAW_SUPP / name / fname
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    for u in urls_try[:2]:
                        try:
                            bdata, _ = http_get(u, timeout=120, retries=2)
                            if len(bdata) > 500 and not bdata[:15].lstrip().startswith(b"<!DOCTYPE"):
                                dest.write_bytes(bdata)
                                print(f"    DOWNLOADED {fname} ({len(bdata):,} bytes) from {u}", flush=True)
                                dl_supps.append({"file": fname, "bytes": len(bdata), "url": u})
                                break
                        except Exception as de:
                            print(f"    (try failed {u}: {de})", flush=True)
                rec["downloaded_supps"] = dl_supps
            except Exception as e:
                print(f"  fullTextXML failed for {pmcid}: {e}", flush=True)
                rec["xml_error"] = str(e)
                # Try Europe PMC supplementaryFiles zip directly if available
            # Also check Europe PMC supplementaryFiles endpoint for gerstung & triage_mds
            if not rec.get("downloaded_supps") and name in ("gerstung_2015", "triage_mds_2025", "cabezon_2021"):
                try:
                    u_zip = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
                    zdata, zh = http_get(u_zip, timeout=180, retries=2)
                    if len(zdata) > 1000 and zdata[:2] == b"PK":
                        zpath = RAW_SUPP / name / f"{pmcid}_supplementaryFiles.zip"
                        zpath.parent.mkdir(parents=True, exist_ok=True)
                        zpath.write_bytes(zdata)
                        print(f"    DOWNLOADED EPMC supp zip: {zpath.name} ({len(zdata):,} bytes)", flush=True)
                        rec["epmc_supp_zip"] = str(zpath)
                except Exception as ze:
                    print(f"    EPMC supp zip not available for {pmcid}: {ze}", flush=True)
        epmc_out[name] = rec
    out["epmc_papers"] = epmc_out

    (META_DIR / "03b_pmc_supplements_summary.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("\nSaved data/metadata/03b_pmc_supplements_summary.json", flush=True)


if __name__ == "__main__":
    main()
