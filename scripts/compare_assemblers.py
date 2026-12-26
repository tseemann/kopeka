#!/usr/bin/env python3
"""Benchmark kopeka (raw input) vs myloasm & raven (rasusa 100x) across all 13 test datasets."""

import glob
import json
import os
import re
import subprocess
import sys
import time

ROOT = "/Users/tseemann/Documents/kopeka"
KOPEKA_BENCH = "/tmp/kopeka_bench"
CMP_BASE = "/tmp/kopeka_cmp"
MM2 = os.path.join(ROOT, "third_party/minimap2/minimap2")
EVAL = os.path.join(ROOT, "scripts/eval_assembly.py")
ENV_BIN = "/Users/tseemann/miniforge3/envs/kopeka_bench/bin"
RASUSA = os.path.join(ENV_BIN, "rasusa")
MYLOASM = os.path.join(ENV_BIN, "myloasm")
RAVEN = os.path.join(ENV_BIN, "raven")

# Precomputed exact raw total bases from seqkit stats across all 13 test FASTQ.gz files
RAW_TOTAL_BP = {
    "Acinetobacter_baumannii": 640342787,
    "Bacillus_cereus": 279042041,
    "Enterobacter_hormaechei": 3292540978,
    "Escherichia_coli": 1695770878,
    "Klebsiella_pneumoniae": 1921577347,
    "Listeria_innocua": 3101717815,
    "Neisseria_gonorrhoeae": 374387676,
    "Providencia_rettgeri": 4229264691,
    "Pseudomonas_aeruginosa": 2152239479,
    "Salmonella_enterica": 874146874,
    "Shigella_flexneri": 1517717438,
    "Staphylococcus_aureus": 283268633,
    "Vibrio_cholerae": 693960444,
}


def ref_size_bp(ref_path):
    tot = 0
    with open(ref_path) as f:
        for line in f:
            if not line.startswith(">"):
                tot += len(line.strip())
    return tot


def run_timed(cmd, stdout_path=None, timeout_sec=300):
    """Run command with /usr/bin/time -l on macOS, returning (elapsed_sec, peak_rss_mb, rc, stderr)."""
    full_cmd = ["/usr/bin/time", "-l"] + cmd
    t0 = time.monotonic()
    try:
        if stdout_path:
            with open(stdout_path, "wb") as out_f:
                proc = subprocess.run(full_cmd, stdout=out_f, stderr=subprocess.PIPE, timeout=timeout_sec)
        else:
            proc = subprocess.run(full_cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=timeout_sec)
        elapsed = time.monotonic() - t0
        stderr_txt = proc.stderr.decode("utf-8", errors="replace")
        rss_mb = 0.0
        m = re.search(r"(\d+)\s+maximum resident set size", stderr_txt)
        if m:
            rss_mb = int(m.group(1)) / (1024.0 * 1024.0)
        return elapsed, rss_mb, proc.returncode, stderr_txt
    except subprocess.TimeoutExpired:
        elapsed = time.monotonic() - t0
        if stdout_path and os.path.exists(stdout_path):
            os.remove(stdout_path)
        return elapsed, 0.0, -9, f"TIMEOUT (>{timeout_sec}s)"


def eval_asm(ref_path, asm_path, json_path=None):
    if not os.path.exists(asm_path) or os.path.getsize(asm_path) == 0:
        return None
    cmd = ["python3", EVAL, ref_path, asm_path, MM2]
    if json_path:
        cmd.append(json_path)
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return json.loads(proc.stdout)


def main():
    threads = sys.argv[1] if len(sys.argv) > 1 else "8"
    only_samples = set(sys.argv[2:]) if len(sys.argv) > 2 else None

    os.makedirs(os.path.join(CMP_BASE, "reads_100x"), exist_ok=True)
    rasusa_times = {"Acinetobacter_baumannii": 22.2}
    rt_path = os.path.join(CMP_BASE, "rasusa_times.json")
    if os.path.exists(rt_path):
        with open(rt_path) as f:
            rasusa_times.update(json.load(f))
    samples = sorted(glob.glob(os.path.join(ROOT, "test/*")))
    all_results = []

    for sdir in samples:
        if not os.path.isdir(sdir):
            continue
        name = os.path.basename(sdir)
        if only_samples and name not in only_samples:
            continue
        fqs = sorted(glob.glob(os.path.join(sdir, "*.fastq.gz")))
        ref = os.path.join(sdir, "reference.fasta")
        if not fqs or not os.path.exists(ref):
            continue

        raw_fq = fqs[0]
        ref_bp = ref_size_bp(ref)
        raw_bp = RAW_TOTAL_BP.get(name, 0)
        raw_depth = raw_bp / ref_bp if ref_bp else 0.0

        print(f"\n[cmp] === {name} (ref={ref_bp/1e6:.2f} Mb, raw={raw_depth:.0f}x) ===", file=sys.stderr, flush=True)

        # 1. Downsample to 100x with rasusa if raw_depth > 105x
        ds_fq = os.path.join(CMP_BASE, "reads_100x", f"{name}.fastq.gz")
        rasusa_sec = 0.0
        if raw_depth > 105.0:
            if not os.path.exists(ds_fq):
                print(f"[cmp]   rasusa 100x ({raw_depth:.0f}x -> 100x)...", file=sys.stderr, flush=True)
                rasusa_sec, _, rc, err = run_timed([
                    RASUSA, "reads", "-c", "100", "-g", str(ref_bp), "-s", "42",
                    "-o", ds_fq, raw_fq
                ])
                if rc != 0:
                    print(f"[cmp]   rasusa FAILED: {err[-300:]}", file=sys.stderr)
                    continue
                print(f"[cmp]   rasusa done in {rasusa_sec:.1f}s", file=sys.stderr, flush=True)
            else:
                rasusa_sec = rasusa_times.get(name, 0.0)
                print(f"[cmp]   reusing existing 100x reads (rasusa={rasusa_sec:.1f}s)", file=sys.stderr, flush=True)
            sub_fq = ds_fq
        else:
            sub_fq = raw_fq

        # 2. Kopeka (already run on raw input)
        kop_fna = os.path.join(KOPEKA_BENCH, name, "contigs.fna")
        kop_json = os.path.join(KOPEKA_BENCH, name, "contigs.json")
        kop_res = eval_asm(ref, kop_fna, kop_json)
        with open(kop_json) as f:
            kop_meta = json.load(f)
        kop_res["circular_contigs"] = kop_meta.get("assembly", {}).get("circular_contigs", 0)

        # 3. Raven (on 100x rasusa reads)
        rav_dir = os.path.join(CMP_BASE, "raven", name)
        os.makedirs(rav_dir, exist_ok=True)
        rav_fa = os.path.join(rav_dir, "assembly.fasta")
        rav_meta_path = os.path.join(rav_dir, "meta.json")
        if os.path.exists(rav_meta_path):
            with open(rav_meta_path) as f:
                rm = json.load(f)
            rav_sec, rav_rss, rav_rc = rm["time_sec"], rm["peak_rss_mb"], rm.get("rc", 0)
            print(f"[cmp]   reusing raven ({rav_sec:.1f}s, rc={rav_rc})", file=sys.stderr, flush=True)
        else:
            print(f"[cmp]   running raven -t {threads}...", file=sys.stderr, flush=True)
            rav_sec, rav_rss, rav_rc, err = run_timed(
                [RAVEN, "-t", threads, "--disable-checkpoints", sub_fq],
                stdout_path=rav_fa,
                timeout_sec=300
            )
            if rav_rc != 0:
                print(f"[cmp]   raven FAILED (rc={rav_rc}): {err[-300:]}", file=sys.stderr, flush=True)
            with open(rav_meta_path, "w") as f:
                json.dump({"time_sec": rav_sec, "peak_rss_mb": rav_rss, "rasusa_sec": rasusa_sec, "rc": rav_rc}, f)
            print(f"[cmp]   raven done in {rav_sec:.1f}s (RSS {rav_rss:.0f} MB, rc={rav_rc})", file=sys.stderr, flush=True)
        rav_res = eval_asm(ref, rav_fa) if rav_rc == 0 else None
        if rav_res:
            rav_res["time_sec"] = round(rav_sec, 2)
            rav_res["peak_rss_mb"] = round(rav_rss, 1)
        elif rav_rc == -9:
            rav_res = {"status": "TIMEOUT (>300s)"}

        # 4. Myloasm (on 100x rasusa reads)
        myl_dir = os.path.join(CMP_BASE, "myloasm", name)
        myl_fa = os.path.join(myl_dir, "assembly_primary.fa")
        myl_meta_path = os.path.join(myl_dir, "meta.json")
        if os.path.exists(myl_meta_path):
            with open(myl_meta_path) as f:
                mm = json.load(f)
            myl_sec, myl_rss, myl_rc = mm["time_sec"], mm["peak_rss_mb"], mm.get("rc", 0)
            print(f"[cmp]   reusing myloasm ({myl_sec:.1f}s, rc={myl_rc})", file=sys.stderr, flush=True)
        else:
            print(f"[cmp]   running myloasm -t {threads}...", file=sys.stderr, flush=True)
            myl_sec, myl_rss, myl_rc, err = run_timed([
                MYLOASM, sub_fq, "-o", myl_dir, "-t", threads, "--clean-dir", "-l", "warn"
            ], timeout_sec=300)
            if myl_rc != 0:
                print(f"[cmp]   myloasm FAILED (rc={myl_rc}): {err[-300:]}", file=sys.stderr, flush=True)
            os.makedirs(myl_dir, exist_ok=True)
            with open(myl_meta_path, "w") as f:
                json.dump({"time_sec": myl_sec, "peak_rss_mb": myl_rss, "rasusa_sec": rasusa_sec, "rc": myl_rc}, f)
            print(f"[cmp]   myloasm done in {myl_sec:.1f}s (RSS {myl_rss:.0f} MB, rc={myl_rc})", file=sys.stderr, flush=True)
        myl_res = eval_asm(ref, myl_fa) if myl_rc == 0 else None
        if myl_res:
            myl_res["time_sec"] = round(myl_sec, 2)
            myl_res["peak_rss_mb"] = round(myl_rss, 1)
        elif myl_rc == -9:
            myl_res = {"status": "TIMEOUT (>300s)"}

        all_results.append({
            "sample": name,
            "ref_bp": ref_bp,
            "raw_bp": raw_bp,
            "raw_depth": round(raw_depth, 1),
            "rasusa_sec": round(rasusa_sec, 2),
            "kopeka": kop_res,
            "myloasm": myl_res,
            "raven": rav_res,
        })

    out_json = os.path.join(CMP_BASE, "results.json")
    with open(out_json, "w") as f:
        json.dump(all_results, f, indent=2)

    print("\n### Per-Sample Comparison (kopeka on raw reads; myloasm & raven on rasusa 100x)\n")
    print("| Sample | Ref (Mb) | Raw Depth | Tool | Time (s) | RSS (MB) | Contigs | N50 (kb) | Genome% | Replicons | Dup | Misasm | BaseQV | 1kb Exact% | 1kb >=99.5% |")
    print("|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for row in all_results:
        for tool in ["kopeka", "myloasm", "raven"]:
            r = row[tool]
            if not r or "status" in r:
                st = r["status"] if (r and "status" in r) else "FAIL"
                print(f"| {row['sample']} | {row['ref_bp']/1e6:.2f} | {row['raw_depth']:.0f}x | {tool} | {st} | - | - | - | - | - | - | - | - | - | - |")
                continue
            print(
                f"| {row['sample']} | {row['ref_bp']/1e6:.2f} | {row['raw_depth']:.0f}x | **{tool}** | "
                f"{r['time_sec']:.1f} | {r['peak_rss_mb']:.0f} | {r['asm_contigs']} | "
                f"{r['asm_n50']/1000:.1f} | {r['genome_fraction_pct']:.2f}% | {r['replicons_recovered']} | "
                f"{r['dup_ratio']:.3f} | {r['misassemblies']} | Q{r['base_qv']:.1f} | "
                f"{r['gene1kb_exact_pct']:.1f}% | {r['gene1kb_995_pct']:.1f}% |"
            )


if __name__ == "__main__":
    main()
