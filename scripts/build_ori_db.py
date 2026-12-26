#!/usr/bin/env python3
"""
Fetch and cluster a compact, diverse orientation protein database from UniProtKB
for rotating circular chromosomes, chromids, plasmids, and phages in kopeka:
  - dnaA (bacterial chromosomes)
  - cdc6/orc1 (archaeal chromosomes)
  - parA/rctB (secondary chromosomes / chromids / megaplasmids)
  - repA/B/C/E/L/N/U (plasmid replication initiation proteins)
  - terL (bacteriophage terminase large subunit)
  - mobA (plasmid relaxase fallback)

Outputs a gzip-compressed C++ byte array header: src/ori_db_data.hpp
Format inside the gzipped payload: tab-separated lines:
  <category>\t<gene>\t<seq>\n
where category is one of: dnaA, cdc6, parA, rep, terL, mobA
"""

import gzip
import os
import ssl
import sys
import urllib.parse
import urllib.request
from collections import defaultdict

CTX = ssl.create_default_context()

QUERIES = [
    # (category, gene_label, uniprot_query, min_len, max_len, max_fetch, max_keep)
    ("dnaA", "dnaA", "gene_exact:dnaA AND taxonomy_id:2 AND reviewed:true", 350, 620, 500, 350),
    ("dnaA", "dnaA", "protein_name:\"Chromosomal replication initiator protein DnaA\" AND taxonomy_id:2 AND fragment:false", 350, 620, 500, 200),
    ("cdc6", "cdc6", "(gene_exact:cdc6 OR gene_exact:orc1 OR protein_name:\"Origin recognition complex\") AND taxonomy_id:2157 AND fragment:false", 280, 560, 500, 150),
    ("parA", "parA", "(gene_exact:parA OR gene_exact:soj OR gene_exact:rctB OR protein_name:\"Chromosome-partitioning ATPase\") AND taxonomy_id:2 AND reviewed:true", 190, 700, 500, 200),
    ("rep",  "repA", "(gene_exact:repA OR gene_exact:repB OR gene_exact:repC OR gene_exact:repE OR gene_exact:repL OR gene_exact:repN OR gene_exact:repU) AND taxonomy_id:2 AND fragment:false", 140, 600, 500, 300),
    ("rep",  "repA", "(protein_name:\"Replication initiation protein\" OR protein_name:\"Plasmid replication\") AND taxonomy_id:2 AND fragment:false", 140, 600, 500, 250),
    ("terL", "terL", "(gene_exact:terL OR protein_name:\"Terminase large subunit\") AND taxonomy_id:10239 AND fragment:false", 350, 820, 500, 250),
    ("mobA", "mobA", "(gene_exact:mobA OR gene_exact:mobL OR protein_name:\"Mobilization protein MobA\") AND taxonomy_id:2 AND fragment:false", 200, 750, 350, 120),
]


def fetch_fasta(query, size=500):
    url = (
        "https://rest.uniprot.org/uniprotkb/search?"
        + urllib.parse.urlencode({"query": query, "format": "fasta", "size": str(size)})
    )
    req = urllib.request.Request(url, headers={"User-Agent": "kopeka-ori-db/0.1"})
    with urllib.request.urlopen(req, context=CTX, timeout=60) as r:
        text = r.read().decode("utf-8", errors="ignore")
    seqs = []
    hdr = None
    chunks = []
    for line in text.splitlines():
        if line.startswith(">"):
            if hdr is not None:
                seqs.append((hdr, "".join(chunks)))
            hdr = line[1:]
            chunks = []
        elif line:
            chunks.append(line.strip().upper())
    if hdr is not None:
        seqs.append((hdr, "".join(chunks)))
    return seqs


def extract_gene_name(hdr, fallback):
    for tok in hdr.split():
        if tok.startswith("GN="):
            g = tok[3:].strip()
            if g and len(g) <= 12:
                return g
    return fallback


def cluster_proteins(entries, k=5, jaccard_thresh=0.18, max_keep=300):
    """Fast greedy k-mer clustering (~60% AA identity) keeping diverse representatives."""
    # Sort by length descending (prefer full-length proteins)
    entries = sorted(entries, key=lambda x: len(x[2]), reverse=True)
    index = defaultdict(list)
    reps = []
    rep_kmers = []

    for cat, gene, seq in entries:
        if len(reps) >= max_keep:
            break
        # Reject sequences with non-standard ambiguous residues
        if any(c not in "ACDEFGHIKLMNPQRSTVWY" for c in seq):
            continue
        kmers = {seq[i:i + k] for i in range(0, len(seq) - k + 1)}
        if not kmers:
            continue
        # Count shared k-mers with existing reps
        hit_counts = defaultdict(int)
        for km in kmers:
            for rid in index.get(km, ()):
                hit_counts[rid] += 1
        redundant = False
        for rid, shared in hit_counts.items():
            union = len(kmers) + len(rep_kmers[rid]) - shared
            if union > 0 and (shared / union) >= jaccard_thresh:
                redundant = True
                break
        if not redundant:
            rid = len(reps)
            reps.append((cat, gene, seq))
            rep_kmers.append(kmers)
            for km in kmers:
                index[km].append(rid)
    return reps


def main():
    by_cat = defaultdict(list)
    for cat, fallback_gene, query, min_l, max_l, max_fetch, _ in QUERIES:
        print(f"Fetching [{cat}] ({query[:60]}...)...", flush=True)
        try:
            raw = fetch_fasta(query, size=max_fetch)
        except Exception as e:
            print(f"  WARN: fetch failed: {e}", file=sys.stderr)
            continue
        kept = 0
        for hdr, seq in raw:
            if min_l <= len(seq) <= max_l:
                gname = extract_gene_name(hdr, fallback_gene)
                by_cat[cat].append((cat, gname, seq))
                kept += 1
        print(f"  fetched={len(raw)}, len-filtered={kept}", flush=True)

    caps = {"dnaA": 400, "cdc6": 150, "parA": 200, "rep": 400, "terL": 250, "mobA": 120}
    all_reps = []
    for cat in ("dnaA", "cdc6", "parA", "rep", "terL", "mobA"):
        reps = cluster_proteins(by_cat[cat], k=5, jaccard_thresh=0.18, max_keep=caps[cat])
        print(f"Category {cat:5s}: {len(by_cat[cat]):4d} raw -> {len(reps):3d} non-redundant reps", flush=True)
        all_reps.extend(reps)

    payload = "".join(f"{cat}\t{gene}\t{seq}\n" for cat, gene, seq in all_reps).encode("ascii")
    gz_bytes = gzip.compress(payload, compresslevel=9)
    print(f"Total reps: {len(all_reps)} | Raw: {len(payload)/1024:.1f} KB | Gzipped: {len(gz_bytes)/1024:.1f} KB", flush=True)

    out_hpp = os.path.join("src", "ori_db_data.hpp")
    with open(out_hpp, "w") as f:
        f.write("#pragma once\n")
        f.write("// Auto-generated by scripts/build_ori_db.py from UniProtKB.\n")
        f.write(f"// Contains {len(all_reps)} non-redundant dnaA/cdc6/parA/rep/terL/mobA proteins.\n")
        f.write("#include <cstddef>\n#include <cstdint>\n\n")
        f.write("namespace kopeka {\n\n")
        f.write(f"static constexpr size_t ORI_DB_RAW_SIZE = {len(payload)}u;\n")
        f.write(f"static constexpr size_t ORI_DB_GZ_SIZE  = {len(gz_bytes)}u;\n")
        f.write("static const uint8_t ORI_DB_GZ[] = {\n")
        for i in range(0, len(gz_bytes), 16):
            chunk = gz_bytes[i:i + 16]
            f.write("    " + ", ".join(f"0x{b:02x}" for b in chunk) + ",\n")
        f.write("};\n\n} // namespace kopeka\n")
    print(f"Wrote {out_hpp}", flush=True)


if __name__ == "__main__":
    main()
