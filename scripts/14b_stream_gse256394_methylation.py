"""
14b_stream_gse256394_methylation.py
Single-pass HTTPS streaming extraction of zero-leakage genome-wide epigenetic
metrics and published clock CpG submatrices from GSE256394_BMIQ_all.tsv.gz
(175 LR-MDS + 7 age-matched healthy controls; Illumina EPIC 850K BMIQ beta values).

No 1 GB raw archive is retained on disk; streaming uses <50 MB RAM.
Outputs:
  - data/processed/modeling/gse256394_genomewide_metrics.csv
  - data/processed/modeling/gse256394_clock_cpgs_beta.csv
  - data/metadata/14_gse256394_stream_summary.json
"""
import csv
import json
import math
import os
import ssl
import time
import urllib.request
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CLOCK_LIST = ROOT / "data" / "raw" / "epigenetic_clocks" / "target_clock_cpgs.txt"
OUT_GW = ROOT / "data" / "processed" / "modeling" / "gse256394_genomewide_metrics.csv"
OUT_CLOCK = ROOT / "data" / "processed" / "modeling" / "gse256394_clock_cpgs_beta.csv"
OUT_META = ROOT / "data" / "metadata" / "14_gse256394_stream_summary.json"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE256nnn/GSE256394/suppl/GSE256394_BMIQ_all.tsv.gz"


def main():
    t0 = time.time()
    target_cpgs = set(
        ln.strip() for ln in CLOCK_LIST.read_text(encoding="utf-8").splitlines() if ln.strip()
    )
    print(f"Loaded {len(target_cpgs)} target clock CpGs.", flush=True)

    ca = os.environ.get("SSL_CERT_FILE") or os.environ.get("REQUESTS_CA_BUNDLE")
    ctx = ssl.create_default_context(cafile=ca) if ca else ssl.create_default_context()

    def open_range(offset: int):
        last_err = None
        for att in range(1, 10):
            hdrs = {"User-Agent": "beyond-ipssm/1.0"}
            if offset > 0:
                hdrs["Range"] = f"bytes={offset}-"
            req = urllib.request.Request(URL, headers=hdrs)
            try:
                return urllib.request.urlopen(req, context=ctx, timeout=90)
            except Exception as e:
                last_err = e
                wait = min(2 * att, 15)
                print(f"  [retry {att}/9 at offset={offset:,}] {type(e).__name__}: {e} (wait {wait}s)", flush=True)
                time.sleep(wait)
        raise last_err

    resp = open_range(0)
    total_bytes = int(resp.headers.get("Content-Length", 0))
    print(f"Streaming {URL} ({total_bytes / 1024 / 1024:.2f} MB) with Range-resume...", flush=True)

    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
    buf = ""
    header = None
    ctrl_indices = []
    n_samples = 0

    # Per-sample accumulators (all zero-leakage: unsupervised or CTRL-only anchored)
    n_valid = []
    sum_b = []
    sum_b2 = []
    sum_ent = []
    cnt_inter = []
    cnt_low = []
    cnt_high = []
    sum_drift_mad = []
    sum_drift_l2 = []
    n_drift = []
    sum_ctrl_high = []
    n_ctrl_high = []
    sum_ctrl_low = []
    n_ctrl_low = []
    sum_ctrl_mid = []
    n_ctrl_mid = []

    n_probes = 0
    n_probes_ctrl_high = 0
    n_probes_ctrl_low = 0
    n_probes_ctrl_mid = 0
    n_clock_hit = 0
    bytes_read = 0
    last_log_mb = 0
    inv_ln2 = 1.0 / math.log(2.0)

    OUT_CLOCK.parent.mkdir(parents=True, exist_ok=True)
    clock_fh = OUT_CLOCK.open("w", encoding="utf-8", newline="")
    clock_writer = csv.writer(clock_fh)

    try:
        while True:
            try:
                chunk = resp.read(1048576)  # 1 MB compressed chunks
            except Exception as read_err:
                print(f"  [stream interrupted at {bytes_read:,}/{total_bytes:,}] {read_err}; resuming...", flush=True)
                try:
                    resp.close()
                except Exception:
                    pass
                resp = open_range(bytes_read)
                continue
            if not chunk and total_bytes > 0 and bytes_read < total_bytes:
                print(f"  [early EOF at {bytes_read:,}/{total_bytes:,}] resuming via Range...", flush=True)
                try:
                    resp.close()
                except Exception:
                    pass
                resp = open_range(bytes_read)
                continue
            if not chunk:
                tail = dec.flush()
                if tail:
                    buf += tail.decode("utf-8", errors="replace")
                lines = buf.splitlines()
                buf = ""
            else:
                bytes_read += len(chunk)
                text = dec.decompress(chunk).decode("utf-8", errors="replace")
                buf += text
                nl = buf.rfind("\n")
                if nl == -1:
                    continue
                lines = buf[:nl].splitlines()
                buf = buf[nl + 1 :]

            for line in lines:
                if not line:
                    continue
                parts = line.split("\t")
                if header is None:
                    header = [p.strip().strip('"') for p in parts]
                    sample_ids = header[1:]
                    n_samples = len(sample_ids)
                    ctrl_indices = [i for i, s in enumerate(sample_ids) if s.upper().startswith("C")]
                    print(
                        f"Header parsed: n_samples={n_samples}, ctrl_cols={[sample_ids[i] for i in ctrl_indices]}",
                        flush=True,
                    )
                    n_valid = [0] * n_samples
                    sum_b = [0.0] * n_samples
                    sum_b2 = [0.0] * n_samples
                    sum_ent = [0.0] * n_samples
                    cnt_inter = [0] * n_samples
                    cnt_low = [0] * n_samples
                    cnt_high = [0] * n_samples
                    sum_drift_mad = [0.0] * n_samples
                    sum_drift_l2 = [0.0] * n_samples
                    n_drift = [0] * n_samples
                    sum_ctrl_high = [0.0] * n_samples
                    n_ctrl_high = [0] * n_samples
                    sum_ctrl_low = [0.0] * n_samples
                    n_ctrl_low = [0] * n_samples
                    sum_ctrl_mid = [0.0] * n_samples
                    n_ctrl_mid = [0] * n_samples
                    clock_writer.writerow(["CpG"] + sample_ids)
                    continue

                if len(parts) != n_samples + 1:
                    continue
                cpg = parts[0].strip().strip('"')
                n_probes += 1

                # Parse row floats fast
                vals = [None] * n_samples
                for idx in range(n_samples):
                    sv = parts[idx + 1]
                    if sv and sv != "NA" and sv != "NaN":
                        try:
                            fv = float(sv)
                            vals[idx] = fv
                        except ValueError:
                            pass

                if cpg in target_cpgs:
                    n_clock_hit += 1
                    clock_writer.writerow([cpg] + ["" if v is None else f"{v:.6f}" for v in vals])

                # Compute healthy-control mean (strictly zero MDS patient labels used!)
                c_sum = 0.0
                c_cnt = 0
                for ci in ctrl_indices:
                    cv = vals[ci]
                    if cv is not None:
                        c_sum += cv
                        c_cnt += 1
                c_mean = (c_sum / c_cnt) if c_cnt >= 5 else None

                is_ch = c_mean is not None and c_mean >= 0.85
                is_cl = c_mean is not None and c_mean <= 0.10
                is_cm = c_mean is not None and (0.20 < c_mean < 0.80)
                if is_ch:
                    n_probes_ctrl_high += 1
                elif is_cl:
                    n_probes_ctrl_low += 1
                elif is_cm:
                    n_probes_ctrl_mid += 1

                for idx in range(n_samples):
                    v = vals[idx]
                    if v is None:
                        continue
                    n_valid[idx] += 1
                    sum_b[idx] += v
                    sum_b2[idx] += v * v
                    if v < 0.20:
                        cnt_low[idx] += 1
                    elif v > 0.80:
                        cnt_high[idx] += 1
                    else:
                        cnt_inter[idx] += 1
                    # Clamped binary Shannon entropy
                    vc = 1e-6 if v < 1e-6 else (1.0 - 1e-6 if v > 1.0 - 1e-6 else v)
                    sum_ent[idx] += -(vc * math.log(vc) + (1.0 - vc) * math.log(1.0 - vc)) * inv_ln2
                    if c_mean is not None:
                        diff = v - c_mean
                        sum_drift_mad[idx] += abs(diff)
                        sum_drift_l2[idx] += diff * diff
                        n_drift[idx] += 1
                        if is_ch:
                            sum_ctrl_high[idx] += v
                            n_ctrl_high[idx] += 1
                        elif is_cl:
                            sum_ctrl_low[idx] += v
                            n_ctrl_low[idx] += 1
                        elif is_cm:
                            sum_ctrl_mid[idx] += v
                            n_ctrl_mid[idx] += 1

            mb = bytes_read // (100 * 1024 * 1024)
            if mb > last_log_mb:
                last_log_mb = mb
                elapsed = time.time() - t0
                pct = (100.0 * bytes_read / total_bytes) if total_bytes else 0.0
                print(
                    f"  Progress: {bytes_read/1024/1024:.0f}/{total_bytes/1024/1024:.0f} MB ({pct:.1f}%) | "
                    f"probes={n_probes:,} | clock_hits={n_clock_hit:,} | elapsed={elapsed:.1f}s",
                    flush=True,
                )

            if not chunk:
                break
    finally:
        clock_fh.close()
        resp.close()

    # Write per-sample genome-wide epigenetic summary table
    with OUT_GW.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "col_id", "UPN_or_CTRL", "is_ctrl", "n_valid_probes",
            "METH_Global_Mean", "METH_Global_SD",
            "METH_Shannon_Entropy", "METH_Intermed_Frac",
            "METH_LowBeta_Frac", "METH_HighBeta_Frac",
            "METH_CTRL_Meth_Mean", "METH_Global_Hypo_Loss",
            "METH_DeNovo_Hyper_Gain", "METH_CTRL_Mid_Mean",
            "METH_Epigenetic_Drift_MAD", "METH_Epigenetic_Drift_RMS",
        ])
        for i, sid in enumerate(header[1:]):
            nv = max(n_valid[i], 1)
            mu = sum_b[i] / nv
            var = max(sum_b2[i] / nv - mu * mu, 0.0)
            sd = math.sqrt(var)
            ent = sum_ent[i] / nv
            f_int = cnt_inter[i] / nv
            f_lo = cnt_low[i] / nv
            f_hi = cnt_high[i] / nv
            ch_mu = sum_ctrl_high[i] / max(n_ctrl_high[i], 1)
            cl_mu = sum_ctrl_low[i] / max(n_ctrl_low[i], 1)
            cm_mu = sum_ctrl_mid[i] / max(n_ctrl_mid[i], 1)
            mad = sum_drift_mad[i] / max(n_drift[i], 1)
            rms = math.sqrt(sum_drift_l2[i] / max(n_drift[i], 1))
            is_c = 1 if sid.upper().startswith("C") else 0
            upn = sid if is_c else f"UPN{sid}"
            w.writerow([
                sid, upn, is_c, n_valid[i],
                f"{mu:.6f}", f"{sd:.6f}",
                f"{ent:.6f}", f"{f_int:.6f}",
                f"{f_lo:.6f}", f"{f_hi:.6f}",
                f"{ch_mu:.6f}", f"{1.0 - ch_mu:.6f}",
                f"{cl_mu:.6f}", f"{cm_mu:.6f}",
                f"{mad:.6f}", f"{rms:.6f}",
            ])

    elapsed = time.time() - t0
    summary = {
        "source_url": URL,
        "bytes_streamed": bytes_read,
        "elapsed_sec": round(elapsed, 2),
        "n_samples": n_samples,
        "n_controls": len(ctrl_indices),
        "n_probes_total": n_probes,
        "n_probes_ctrl_high_ge085": n_probes_ctrl_high,
        "n_probes_ctrl_low_le010": n_probes_ctrl_low,
        "n_probes_ctrl_mid_020_080": n_probes_ctrl_mid,
        "n_target_clock_cpgs": len(target_cpgs),
        "n_clock_cpgs_matched": n_clock_hit,
        "outputs": [str(OUT_GW.relative_to(ROOT)), str(OUT_CLOCK.relative_to(ROOT))],
    }
    OUT_META.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("DONE!", json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
