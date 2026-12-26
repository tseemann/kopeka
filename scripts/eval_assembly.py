#!/usr/bin/env python3
"""Evaluate a kopeka assembly against a finished reference.fasta using minimap2."""

import json
import math
import os
import re
import subprocess
import sys
from collections import defaultdict


def read_fasta(path):
    seqs = {}
    name = None
    chunks = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks).upper()
    return seqs


def compute_n50(lengths):
    if not lengths:
        return 0
    s = sorted(lengths, reverse=True)
    half = (sum(s) + 1) // 2
    acc = 0
    for l in s:
        acc += l
        if acc >= half:
            return l
    return s[-1]


def merge_intervals(ivs):
    if not ivs:
        return []
    ivs = sorted(ivs)
    merged = [list(ivs[0])]
    for s, e in ivs[1:]:
        if s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return merged


def parse_cigar_stats(cigar_str):
    # Requires --eqx so = is match, X is mismatch, I is ins, D is del
    eq = x = ins_b = del_b = ins_ev = del_ev = 0
    small_ins_b = small_del_b = 0
    for m in re.finditer(r"(\d+)([MIDNSHP=X])", cigar_str):
        n = int(m.group(1))
        op = m.group(2)
        if op == "=":
            eq += n
        elif op == "X":
            x += n
        elif op == "I":
            ins_b += n
            ins_ev += 1
            if n <= 50:
                small_ins_b += n
        elif op == "D":
            del_b += n
            del_ev += 1
            if n <= 50:
                small_del_b += n
    return eq, x, ins_b, del_b, ins_ev, del_ev, small_ins_b, small_del_b


def evaluate(ref_path, asm_path, mm2_bin, json_path=None):
    ref_seqs = read_fasta(ref_path)
    asm_seqs = read_fasta(asm_path)

    ref_total = sum(len(s) for s in ref_seqs.values())
    asm_total = sum(len(s) for s in asm_seqs.values())
    asm_n50 = compute_n50([len(s) for s in asm_seqs.values()])

    # Align assembly to reference with minimap2 -x asm5 --eqx -c
    cmd = [mm2_bin, "-x", "asm5", "-c", "--eqx", "--secondary=no", "-t", "4", ref_path, asm_path]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)

    ref_cov_ivs = defaultdict(list)
    asm_cov_ivs = defaultdict(list)
    aln_blocks_by_q = defaultdict(list)

    total_eq = total_x = total_ins_b = total_del_b = total_ins_ev = total_del_ev = 0
    total_small_ins_b = total_small_del_b = 0
    total_aligned_ref_bases = 0
    aligned_block_lens = []

    # Track per-reference-position error mask for 1kb genotyping window test
    ref_err_pos = {name: set() for name in ref_seqs}

    for line in proc.stdout.splitlines():
        if not line:
            continue
        cols = line.split("\t")
        qname = cols[0]
        qlen = int(cols[1])
        qs = int(cols[2])
        qe = int(cols[3])
        strand = cols[4]
        tname = cols[5]
        tlen = int(cols[6])
        ts = int(cols[7])
        te = int(cols[8])
        mlen = int(cols[9])
        blen = int(cols[10])

        cigar = None
        tp = None
        for tag in cols[12:]:
            if tag.startswith("cg:Z:"):
                cigar = tag[5:]
            elif tag.startswith("tp:A:"):
                tp = tag[5:]

        if tp and tp != "P":
            continue
        if blen < 200:
            continue

        ref_cov_ivs[tname].append((ts, te))
        asm_cov_ivs[qname].append((qs, qe))
        aln_blocks_by_q[qname].append((qs, qe, strand, tname, tlen, ts, te))
        aligned_block_lens.append(qe - qs)
        total_aligned_ref_bases += (te - ts)

        if cigar:
            eq, x, ib, db, ie, de, sib, sdb = parse_cigar_stats(cigar)
            total_eq += eq
            total_x += x
            total_ins_b += ib
            total_del_b += db
            total_ins_ev += ie
            total_del_ev += de
            total_small_ins_b += sib
            total_small_del_b += sdb

            # Mark exact reference positions with errors for gene-window test
            rpos = ts
            err_set = ref_err_pos[tname]
            for m in re.finditer(r"(\d+)([MIDNSHP=X])", cigar):
                n = int(m.group(1))
                op = m.group(2)
                if op == "=":
                    rpos += n
                elif op == "X":
                    for k in range(n):
                        err_set.add(rpos + k)
                    rpos += n
                elif op == "D":
                    for k in range(n):
                        err_set.add(rpos + k)
                    rpos += n
                elif op == "I":
                    err_set.add(rpos)

    # Reference coverage & replicon recovery
    ref_covered = 0
    replicons_recovered = 0
    replicon_details = []
    for tname, seq in ref_seqs.items():
        merged = merge_intervals(ref_cov_ivs[tname])
        cov = sum(e - s for s, e in merged)
        ref_covered += cov
        frac = 100.0 * cov / len(seq) if seq else 0.0
        if frac >= 95.0:
            replicons_recovered += 1
        replicon_details.append((tname, len(seq), frac))

    asm_aligned = 0
    for qname, seq in asm_seqs.items():
        merged = merge_intervals(asm_cov_ivs[qname])
        asm_aligned += sum(e - s for s, e in merged)

    genome_frac = 100.0 * ref_covered / ref_total if ref_total else 0.0
    dup_ratio = total_aligned_ref_bases / ref_covered if ref_covered else 0.0
    unaligned_pct = 100.0 * (asm_total - asm_aligned) / asm_total if asm_total else 0.0
    na50 = compute_n50(aligned_block_lens)

    # Count structural misassemblies (excluding circular wrap-around on same replicon)
    misassemblies = 0
    for qname, blocks in aln_blocks_by_q.items():
        if len(blocks) < 2:
            continue
        blocks.sort(key=lambda b: b[0])
        for a, b in zip(blocks, blocks[1:]):
            q1s, q1e, s1, t1, tl1, r1s, r1e = a
            q2s, q2e, s2, t2, tl2, r2s, r2e = b
            if t1 != t2:
                misassemblies += 1
            elif s1 != s2:
                misassemblies += 1
            else:
                # Check if circular origin wrap-around
                if s1 == "+":
                    is_wrap = (r1e >= tl1 - 2000 and r2s <= 2000)
                    dist = abs(r2s - r1e)
                else:
                    is_wrap = (r1s <= 2000 and r2e >= tl1 - 2000)
                    dist = abs(r1s - r2e)
                if not is_wrap and dist > 2000:
                    misassemblies += 1

    # Base accuracy & QV
    denom = total_eq + total_x + total_ins_b + total_del_b
    err_bases = total_x + total_ins_b + total_del_b
    identity = 100.0 * total_eq / denom if denom else 0.0
    err_rate = err_bases / denom if denom else 1.0
    qv = -10.0 * math.log10(max(err_rate, 1e-7))
    small_denom = total_eq + total_x + total_small_ins_b + total_small_del_b
    small_err = total_x + total_small_ins_b + total_small_del_b
    small_identity = 100.0 * total_eq / small_denom if small_denom else 0.0
    small_qv = -10.0 * math.log10(max(small_err / small_denom if small_denom else 1.0, 1e-7))
    mm_per_100kb = 1e5 * total_x / denom if denom else 0.0
    indel_ev_per_100kb = 1e5 * (total_ins_ev + total_del_ev) / denom if denom else 0.0

    # 1 kb gene-window exact match & >=99.5% identity test across all reference replicons
    win_total = 0
    win_exact = 0
    win_995 = 0
    for tname, seq in ref_seqs.items():
        L = len(seq)
        merged = merge_intervals(ref_cov_ivs[tname])
        err_set = ref_err_pos[tname]
        step = max(1000, L // 500)
        for pos in range(0, L - 1000, step):
            win_total += 1
            # Check if [pos, pos+1000) is fully covered
            covered = any(s <= pos and e >= pos + 1000 for s, e in merged)
            if not covered:
                continue
            errs = sum(1 for p in range(pos, pos + 1000) if p in err_set)
            if errs == 0:
                win_exact += 1
            if errs <= 5:
                win_995 += 1

    run_meta = {}
    if json_path and os.path.exists(json_path):
        with open(json_path) as f:
            run_meta = json.load(f)

    result = {
        "ref_total_bp": ref_total,
        "ref_replicons": len(ref_seqs),
        "asm_contigs": len(asm_seqs),
        "asm_total_bp": asm_total,
        "asm_n50": asm_n50,
        "na50": na50,
        "genome_fraction_pct": round(genome_frac, 3),
        "replicons_recovered": f"{replicons_recovered}/{len(ref_seqs)}",
        "dup_ratio": round(dup_ratio, 4),
        "unaligned_pct": round(unaligned_pct, 3),
        "misassemblies": misassemblies,
        "identity_pct": round(identity, 4),
        "qv": round(qv, 1),
        "base_identity_pct": round(small_identity, 4),
        "base_qv": round(small_qv, 1),
        "snps": total_x,
        "indels": total_ins_ev + total_del_ev,
        "mismatches_per_100kb": round(mm_per_100kb, 2),
        "indels_per_100kb": round(indel_ev_per_100kb, 2),
        "gene1kb_exact_pct": round(100.0 * win_exact / win_total, 2) if win_total else 0.0,
        "gene1kb_995_pct": round(100.0 * win_995 / win_total, 2) if win_total else 0.0,
        "time_sec": run_meta.get("performance", {}).get("time_total_sec", None),
        "peak_rss_mb": run_meta.get("performance", {}).get("peak_rss_mb", None),
        "replicons": [(n, l, round(f, 2)) for n, l, f in replicon_details],
    }
    return result


if __name__ == "__main__":
    if len(sys.argv) < 4:
        print(f"Usage: {sys.argv[0]} <ref.fasta> <contigs.fna> <minimap2_bin> [contigs.json]")
        sys.exit(1)
    res = evaluate(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
    print(json.dumps(res, indent=2))
