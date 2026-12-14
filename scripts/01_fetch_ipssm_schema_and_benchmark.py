"""
01_fetch_ipssm_schema_and_benchmark.py
Pure Python 3.12 stdlib using official GitHub REST API (api.github.com) with
Accept: application/vnd.github.raw (supports blobs up to 100MB, respects system SSL_CERT_FILE & proxy).
Downloads:
  1. Official IPSS-M R package schema & example files (papaemmelab/ipssm)
  2. Official IPSS-M study benchmark cohort (papaemmelab/IPSSMstudy:
     df_clinical.tsv, df_mut.tsv, df_cna.tsv, maf.tsv, iwg-pm-targets.bed)
"""
import json
import time
import urllib.request
import urllib.error
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw" / "ipssm_benchmark"
META_DIR = ROOT / "data" / "metadata"
RAW_DIR.mkdir(parents=True, exist_ok=True)
META_DIR.mkdir(parents=True, exist_ok=True)


def gh_request(url: str, accept: str = "application/vnd.github+json", timeout: int = 120, retries: int = 3):
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url,
                headers={
                    "User-Agent": "beyond-ipssm-audit/1.0",
                    "Accept": accept,
                },
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                rem = resp.headers.get("X-RateLimit-Remaining")
                data = resp.read()
                return data, rem
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(2 * attempt)
    raise last_err


def gh_tree(owner: str, repo: str, branch: str = "main"):
    data, rem = gh_request(f"https://api.github.com/repos/{owner}/{repo}/git/trees/{branch}?recursive=1", timeout=60)
    tree = json.loads(data.decode("utf-8")).get("tree", [])
    return tree, rem


def gh_download_blob(owner: str, repo: str, sha: str, dest: Path):
    dest.parent.mkdir(parents=True, exist_ok=True)
    data, rem = gh_request(
        f"https://api.github.com/repos/{owner}/{repo}/git/blobs/{sha}",
        accept="application/vnd.github.raw",
        timeout=180,
    )
    dest.write_bytes(data)
    return len(data), rem


def main():
    summary = {}

    # 1. papaemmelab/ipssm
    print("=== 1. Downloading papaemmelab/ipssm via GitHub API ===", flush=True)
    tree, rem = gh_tree("papaemmelab", "ipssm", "main")
    blobs = {t["path"]: t for t in tree if t["type"] == "blob"}
    print(f"  Tree loaded: {len(blobs)} files (rate remaining: {rem})", flush=True)
    summary["papaemmelab_ipssm"] = {"files": list(blobs.keys())}

    want_ipssm = [
        "README.md",
        "inst/extdata/IPSSMexample.csv",
        "R/IPSSMread.R",
        "R/IPSSMprocess.R",
        "R/IPSSMmain.R",
        "R/IPSSMannotate.R",
        "R/Nres.R",
        "R/IPSSMwrapper.R",
    ]
    for p in want_ipssm:
        if p in blobs:
            dest = RAW_DIR / "ipssm_pkg" / p
            if dest.exists() and dest.stat().st_size == blobs[p].get("size", -1):
                print(f"  CACHED {p} ({dest.stat().st_size:,} bytes)", flush=True)
                continue
            sz, rem = gh_download_blob("papaemmelab", "ipssm", blobs[p]["sha"], dest)
            print(f"  OK {p} ({sz:,} bytes; rate remaining: {rem})", flush=True)

    # 2. papaemmelab/IPSSMstudy
    print("\n=== 2. Downloading papaemmelab/IPSSMstudy via GitHub API ===", flush=True)
    tree, rem = gh_tree("papaemmelab", "IPSSMstudy", "main")
    blobs = {t["path"]: t for t in tree if t["type"] == "blob"}
    print(f"  Tree loaded: {len(blobs)} files (rate remaining: {rem})", flush=True)
    summary["papaemmelab_IPSSMstudy"] = {
        "files": [{"path": k, "size": v.get("size", 0)} for k, v in blobs.items()]
    }

    want_study = [
        "README.md",
        "data/README.md",
        "data/df_clinical.tsv",
        "data/df_mut.tsv",
        "data/df_cna.tsv",
        "data/maf.tsv",
        "bed/iwg-pm-targets.bed",
    ]
    for p in want_study:
        if p in blobs:
            dest = RAW_DIR / "IPSSMstudy" / p
            if dest.exists() and dest.stat().st_size == blobs[p].get("size", -1):
                print(f"  CACHED {p} ({dest.stat().st_size:,} bytes)", flush=True)
                continue
            sz, rem = gh_download_blob("papaemmelab", "IPSSMstudy", blobs[p]["sha"], dest)
            print(f"  OK {p} ({sz:,} bytes; rate remaining: {rem})", flush=True)

    (META_DIR / "01_ipssm_benchmark_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("\nDone! Saved data/metadata/01_ipssm_benchmark_summary.json", flush=True)


if __name__ == "__main__":
    main()
