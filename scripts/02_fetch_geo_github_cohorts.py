"""
02_fetch_geo_github_cohorts.py
Pure Python 3.12 stdlib using NCBI GEO acc.cgi (SOFT metadata) and GitHub REST API (api.github.com).
Fetches:
  - GEO Series + GSM metadata tables for:
    GSE58831, GSE19429, GSE114922, GSE220518, GSE256394, GSE256396, GSE152710
  - GitHub repository trees & key clinical/mutation metadata files for:
    gerstung-lab/MDS-expression, Karimi-Lab/MDS_MOFA
"""
import csv
import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_GEO = ROOT / "data" / "raw" / "geo"
RAW_GH = ROOT / "data" / "raw" / "github"
META_DIR = ROOT / "data" / "metadata"
RAW_GEO.mkdir(parents=True, exist_ok=True)
RAW_GH.mkdir(parents=True, exist_ok=True)
META_DIR.mkdir(parents=True, exist_ok=True)


def http_get(url: str, accept: str = "*/*", timeout: int = 120, retries: int = 3):
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "beyond-ipssm-audit/1.0", "Accept": accept},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                rem = resp.headers.get("X-RateLimit-Remaining")
                return resp.read(), rem
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(2 * attempt)
    raise last_err


def fetch_geo_soft(gse: str, targ: str = "self", view: str = "full") -> str:
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ={targ}&form=text&view={view}"
    data, _ = http_get(url, timeout=180)
    return data.decode("utf-8", errors="replace")


def parse_series_soft(text: str) -> dict:
    info = {
        "title": [],
        "summary": [],
        "overall_design": [],
        "type": [],
        "pubmed_id": [],
        "platform_id": [],
        "sample_ids": [],
        "supplementary_files": [],
        "relations": [],
        "submission_date": [],
        "last_update_date": [],
    }
    key_map = {
        "!Series_title": "title",
        "!Series_summary": "summary",
        "!Series_overall_design": "overall_design",
        "!Series_type": "type",
        "!Series_pubmed_id": "pubmed_id",
        "!Series_platform_id": "platform_id",
        "!Series_sample_id": "sample_ids",
        "!Series_supplementary_file": "supplementary_files",
        "!Series_relation": "relations",
        "!Series_submission_date": "submission_date",
        "!Series_last_update_date": "last_update_date",
    }
    for line in text.splitlines():
        if " = " in line:
            k, v = line.split(" = ", 1)
            k = k.strip()
            v = v.strip()
            if k in key_map:
                info[key_map[k]].append(v)
    return info


def parse_gsm_soft(text: str):
    records = []
    cur = None
    all_cols = []
    seen_cols = set()

    def add_col(c):
        if c not in seen_cols:
            seen_cols.add(c)
            all_cols.append(c)

    add_col("gsm_id")
    for line in text.splitlines():
        if line.startswith("^SAMPLE = "):
            if cur is not None:
                records.append(cur)
            cur = {"gsm_id": line.split(" = ", 1)[1].strip()}
        elif cur is not None and line.startswith("!Sample_") and " = " in line:
            k, v = line.split(" = ", 1)
            k = k.replace("!Sample_", "").strip()
            v = v.strip()
            if k == "characteristics_ch1":
                if ":" in v:
                    ck, cv = v.split(":", 1)
                    col = "char_" + ck.strip().lower().replace(" ", "_").replace("/", "_")
                    add_col(col)
                    if col in cur and cur[col] != cv.strip():
                        cur[col] = f"{cur[col]}; {cv.strip()}"
                    else:
                        cur[col] = cv.strip()
                else:
                    add_col("char_unparsed")
                    cur["char_unparsed"] = (cur.get("char_unparsed", "") + "; " + v).strip("; ")
            elif k in ("title", "source_name_ch1", "organism_ch1", "platform_id", "molecule_ch1", "library_strategy", "instrument_model", "relation"):
                add_col(k)
                if k in cur and cur[k] != v:
                    cur[k] = f"{cur[k]}; {v}"
                else:
                    cur[k] = v
            elif k == "description":
                add_col("description")
                cur["description"] = (cur.get("description", "") + " | " + v).strip(" | ")
            elif k.startswith("supplementary_file"):
                add_col("supplementary_files")
                cur["supplementary_files"] = (cur.get("supplementary_files", "") + "; " + v).strip("; ")
    if cur is not None:
        records.append(cur)
    return records, all_cols


def write_csv(records: list, cols: list, dest: Path):
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in records:
            w.writerow(r)


def gh_fetch_selected(owner: str, repo: str, max_downloads: int = 12):
    info_bytes, rem = http_get(f"https://api.github.com/repos/{owner}/{repo}", accept="application/vnd.github+json", timeout=60)
    br = json.loads(info_bytes.decode("utf-8")).get("default_branch", "main")
    tree_bytes, rem = http_get(
        f"https://api.github.com/repos/{owner}/{repo}/git/trees/{br}?recursive=1",
        accept="application/vnd.github+json",
        timeout=60,
    )
    tree = json.loads(tree_bytes.decode("utf-8")).get("tree", [])
    files = [{"path": t["path"], "size": t.get("size", 0), "sha": t["sha"]} for t in tree if t["type"] == "blob"]
    print(f"  {owner}/{repo} ({br}): {len(files)} files (rate rem: {rem})", flush=True)
    for f in files:
        print(f"    [tree] {f['path']} ({f['size']:,} bytes)", flush=True)

    # Prioritize README + clinical/mutation/metadata/RData/csv/tsv/txt files
    def score_file(f):
        p = f["path"].lower()
        sz = f["size"]
        if sz > 35_000_000:
            return -1
        if p == "readme.md":
            return 100
        if any(k in p for k in ("clinical", "mut", "meta", "cyto", "surv", "patient", "sample", "mds", "pheno", "data")):
            if p.endswith((".csv", ".tsv", ".txt", ".xlsx", ".xls", ".rdata", ".rda", ".rds")):
                return 90
        if p.endswith((".rdata", ".rda", ".rds", ".csv", ".tsv", ".xlsx")):
            return 70
        if p.endswith((".r", ".rmd", ".txt")) and sz < 2_000_000:
            return 40
        return 0

    ranked = sorted([f for f in files if score_file(f) > 0], key=lambda x: (-score_file(x), x["size"]))
    downloaded = []
    out_base = RAW_GH / f"{owner}__{repo}"
    for f in ranked[:max_downloads]:
        dest = out_base / f["path"]
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists() and dest.stat().st_size == f["size"]:
            print(f"    CACHED {f['path']} ({f['size']:,} bytes)", flush=True)
            downloaded.append({"path": f["path"], "bytes": f["size"]})
            continue
        try:
            data, rem = http_get(
                f"https://api.github.com/repos/{owner}/{repo}/git/blobs/{f['sha']}",
                accept="application/vnd.github.raw",
                timeout=180,
            )
            dest.write_bytes(data)
            downloaded.append({"path": f["path"], "bytes": len(data)})
            print(f"    OK {f['path']} ({len(data):,} bytes; rate rem: {rem})", flush=True)
        except Exception as e:
            print(f"    FAIL {f['path']}: {e}", flush=True)
    return {"branch": br, "total_files": len(files), "files": [{"path": f["path"], "size": f["size"]} for f in files], "downloaded": downloaded}


def main():
    gse_list = ["GSE58831", "GSE19429", "GSE114922", "GSE220518", "GSE256394", "GSE256396", "GSE152710"]
    geo_summary = {}

    for gse in gse_list:
        print(f"\n=== Fetching GEO {gse} ===", flush=True)
        try:
            self_txt = fetch_geo_soft(gse, targ="self", view="full")
            (RAW_GEO / f"{gse}_series.soft.txt").write_text(self_txt, encoding="utf-8")
            s_info = parse_series_soft(self_txt)
            print(f"  Title: {s_info['title']}", flush=True)
            print(f"  N samples: {len(s_info['sample_ids'])}, Platforms: {s_info['platform_id']}, PMIDs: {s_info['pubmed_id']}", flush=True)
            print(f"  Supp files: {s_info['supplementary_files']}", flush=True)

            gsm_txt = fetch_geo_soft(gse, targ="gsm", view="brief")
            (RAW_GEO / f"{gse}_gsm.soft.txt").write_text(gsm_txt, encoding="utf-8")
            recs, cols = parse_gsm_soft(gsm_txt)
            csv_path = RAW_GEO / f"{gse}_gsm_metadata.csv"
            write_csv(recs, cols, csv_path)
            print(f"  Parsed GSM metadata: N={len(recs)}, cols={len(cols)}", flush=True)
            print(f"  Columns: {cols}", flush=True)

            geo_summary[gse] = {
                "series_info": {k: v for k, v in s_info.items() if k != "sample_ids"},
                "n_samples_listed": len(s_info["sample_ids"]),
                "gsm_table_shape": [len(recs), len(cols)],
                "gsm_columns": cols,
            }
        except Exception as e:
            print(f"  ERROR fetching {gse}: {e}", flush=True)
            geo_summary[gse] = {"error": str(e)}

    gh_summary = {}
    for owner, repo in [("gerstung-lab", "MDS-expression"), ("Karimi-Lab", "MDS_MOFA")]:
        print(f"\n=== Fetching GitHub {owner}/{repo} ===", flush=True)
        try:
            res = gh_fetch_selected(owner, repo, max_downloads=12)
            gh_summary[f"{owner}/{repo}"] = res
        except Exception as e:
            print(f"  ERROR fetching {owner}/{repo}: {e}", flush=True)
            gh_summary[f"{owner}/{repo}"] = {"error": str(e)}

    (META_DIR / "02_geo_github_summary.json").write_text(
        json.dumps({"geo": geo_summary, "github": gh_summary}, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print("\nSaved summary to data/metadata/02_geo_github_summary.json", flush=True)


if __name__ == "__main__":
    main()
