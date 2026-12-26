#!/usr/bin/env python3
"""Run kopeka on all ONT test samples and evaluate against reference.fasta."""

import glob
import json
import os
import subprocess
import sys

ROOT = "/Users/tseemann/Documents/kopeka"
KOPEKA = os.path.join(ROOT, "kopeka")
MM2 = os.path.join(ROOT, "third_party/minimap2/minimap2")
EVAL = os.path.join(ROOT, "scripts/eval_assembly.py")
OUT_BASE = "/tmp/kopeka_bench"


def main():
    args = sys.argv[1:]
    reuse = False
    if "--reuse" in args:
        reuse = True
        args.remove("--reuse")

    threads = args[0] if len(args) > 0 else "8"
    extra_args = args[1:]

    samples = sorted(glob.glob(os.path.join(ROOT, "test/*")))
    results = []

    for sdir in samples:
        if not os.path.isdir(sdir):
            continue
        name = os.path.basename(sdir)
        fqs = sorted(glob.glob(os.path.join(sdir, "*.fastq.gz")))
        ref = os.path.join(sdir, "reference.fasta")
        if not fqs or not os.path.exists(ref):
            print(f"[bench] Skipping {name} (no *.fastq.gz or reference.fasta)", file=sys.stderr)
            continue

        outdir = os.path.join(OUT_BASE, name)
        fna = os.path.join(outdir, "contigs.fna")
        js = os.path.join(outdir, "contigs.json")

        if reuse and os.path.exists(fna) and os.path.exists(js):
            print(f"[bench] Reusing existing assembly for {name}", file=sys.stderr)
        else:
            cmd = [KOPEKA, "-j", threads, "-o", outdir] + extra_args + fqs
            print(f"\n[bench] === {name} ===", file=sys.stderr)
            subprocess.run(cmd, check=True)

        ev = subprocess.run(
            ["python3", EVAL, ref, fna, MM2, js],
            capture_output=True, text=True, check=True
        )
        res = json.loads(ev.stdout)
        with open(js) as f:
            meta = json.load(f)
        res["sample"] = name
        res["circular_contigs"] = meta.get("assembly", {}).get("circular_contigs", 0)
        res["mean_q"] = meta.get("input_reads", {}).get("mean_q", 0.0)
        res["est_g_mb"] = meta.get("settings", {}).get("estimated_genome_bp", 0) / 1e6
        results.append(res)

    print("\n| Sample | Ref (Mb) | EstG (Mb) | Time (s) | RSS (MB) | Contigs (Circ) | N50 (kb) | NA50 (kb) | Genome% | Replicons | Dup | Misasm | BaseID% | BaseQV | MM/100k | Indel/100k | 1kb Exact% | 1kb >=99.5% |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in results:
        print(
            f"| {r['sample']} | {r['ref_total_bp']/1e6:.2f} | {r['est_g_mb']:.2f} | {r['time_sec']:.1f} | {r['peak_rss_mb']:.0f} | "
            f"{r['asm_contigs']} ({r['circular_contigs']}) | {r['asm_n50']/1000:.1f} | {r['na50']/1000:.1f} | "
            f"{r['genome_fraction_pct']:.2f}% | {r['replicons_recovered']} | "
            f"{r['dup_ratio']:.3f} | {r['misassemblies']} | "
            f"{r['base_identity_pct']:.3f}% | Q{r['base_qv']:.1f} | "
            f"{r['mismatches_per_100kb']:.1f} | {r['indels_per_100kb']:.1f} | "
            f"{r['gene1kb_exact_pct']:.1f}% | {r['gene1kb_995_pct']:.1f}% |"
        )


if __name__ == "__main__":
    main()
