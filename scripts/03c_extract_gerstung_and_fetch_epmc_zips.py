"""
03c_extract_gerstung_and_fetch_epmc_zips.py
1. Extracts ncomms6901-s2.xlsx from PMC4338540_supplementaryFiles.zip (Gerstung 2015 / GSE58831)
2. Quickly queries Europe PMC fullTextXML + supplementaryFiles zip (fast 45s timeout) for:
   - PMC11754767 (TRIAGE-MDS HemaSphere 2025: GSE220518 + GSE256394)
   - PMC6172604  (Pellagatti Blood 2018: GSE114922)
   - PMC7809812  (Cabezon Clin Epigenetics 2021: GSE152710)
"""
import json
import re
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_SUPP = ROOT / "data" / "raw" / "supplementary"
META_DIR = ROOT / "data" / "metadata"


def http_get(url: str, timeout: int = 45):
    req = urllib.request.Request(url, headers={"User-Agent": "beyond-ipssm-audit/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read(), resp.headers


def main():
    res = {}

    # 1. Unzip Gerstung 2015 PMC4338540_supplementaryFiles.zip
    g_zip = RAW_SUPP / "gerstung_2015" / "PMC4338540_supplementaryFiles.zip"
    if g_zip.exists():
        with zipfile.ZipFile(g_zip) as z:
            names = z.namelist()
            print("Gerstung 2015 zip contents:", names, flush=True)
            for nm in names:
                if nm.endswith((".xlsx", ".xls", ".txt", ".csv")):
                    z.extract(nm, RAW_SUPP / "gerstung_2015")
            res["gerstung_zip_files"] = names

    # 2. Fetch Europe PMC XML + supplementaryFiles zip for the other 3 papers
    for name, pmcid in [
        ("triage_mds_2025", "PMC11754767"),
        ("pellagatti_2018", "PMC6172604"),
        ("cabezon_2021", "PMC7809812"),
    ]:
        print(f"\n=== {name} ({pmcid}) ===", flush=True)
        rec = {"pmcid": pmcid}
        # XML
        try:
            xml_bytes, _ = http_get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML", timeout=45)
            xml_text = xml_bytes.decode("utf-8", errors="replace")
            (RAW_SUPP / f"{name}_{pmcid}.xml").write_text(xml_text, encoding="utf-8")
            plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml_text))
            supps = re.findall(r'xlink:href="([^"]+\.(?:xlsx|xls|csv|tsv|zip|txt|docx|pdf))"', xml_text, re.I)
            da = re.findall(r"(?:DATA AVAILABILITY|Data availability|Supplementary).{0,900}", plain, re.I)
            rec["xml_bytes"] = len(xml_bytes)
            rec["supp_hrefs"] = sorted(set(supps))
            rec["data_availability"] = [d[:600] for d in da[:3]]
            print(f"  XML OK ({len(xml_bytes):,} bytes); supp_hrefs={rec['supp_hrefs']}", flush=True)
            for d in rec["data_availability"][:2]:
                print("  DA:", d[:260], flush=True)
        except Exception as e:
            print(f"  XML failed: {e}", flush=True)
            rec["xml_error"] = str(e)

        # Supplementary zip
        try:
            zdata, _ = http_get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles", timeout=90)
            if len(zdata) > 500 and zdata[:2] == b"PK":
                out_dir = RAW_SUPP / name
                out_dir.mkdir(parents=True, exist_ok=True)
                zp = out_dir / f"{pmcid}_supplementaryFiles.zip"
                zp.write_bytes(zdata)
                with zipfile.ZipFile(zp) as z:
                    names = z.namelist()
                    for nm in names:
                        if nm.lower().endswith((".xlsx", ".xls", ".csv", ".tsv", ".txt")):
                            z.extract(nm, out_dir)
                print(f"  SUPP ZIP OK ({len(zdata):,} bytes): {names}", flush=True)
                rec["supp_zip_files"] = names
            else:
                print(f"  SUPP ZIP non-zip response ({len(zdata)} bytes)", flush=True)
        except Exception as e:
            print(f"  SUPP ZIP not available: {e}", flush=True)
            rec["supp_zip_error"] = str(e)

        res[name] = rec

    (META_DIR / "03c_epmc_supps.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\nDone!", flush=True)


if __name__ == "__main__":
    main()
