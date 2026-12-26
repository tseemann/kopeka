[![CI](https://github.com/tseemann/kopeka/actions/workflows/CI.yml/badge.svg)](https://github.com/tseemann/kopeka/actions/workflows/CI.yml)
[![Release](https://img.shields.io/github/v/release/tseemann/kopeka?include_prereleases)](https://github.com/tseemann/kopeka/releases)
[![Language: C++17](https://img.shields.io/badge/language-C%2B%2B17-00599C.svg?logo=cplusplus)](https://isocpp.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

# kopeka

<img src="kopeka-logo.jpg" alt="kopeka logo" width="256" align="right" />

A fast, multithreaded Unix CLI tool for assembling haploid microbial genomes from long ONT or PacBio HiFi reads, powered by `libminimap2`.

## Overview

`kopeka` is inspired by `miniasm` and designed to produce genotyping-ready assemblies (suitable for MLST, AMR, and core-genome typing) in seconds on a laptop while staying well under 8 GB RAM:

1. **Streaming FASTQ.gz Ingestion & Quality-Adaptive Budgeting**: Uses an asynchronous double-buffered gzip reader (SIMD-accelerated `zlib-ng` when available, with automatic fallback to `zlib`), a streaming k-mer genome size estimator (`estG`), an anti-spike-in coverage sketch, and disjoint long/short/polishing/plasmid reservoirs. Automatically adapts across 4 quality tiers (`noisy_r9`, `mid_ont`, `hq_r10`, `ultra_hq`) plus low-depth (`< 20×`) fallback.
2. **All-vs-All Overlap Detection (`libminimap2`)**: Builds an in-memory `mm_idx_t` and runs multithreaded `ava-ont` overlapping with `MM_F_NO_DUAL`, fold-back chimera filtering, and continuous `mean_q`-adaptive `(k, w)` minimizers.
3. **Read Trimming & Bi-Directed String Graph**: Sweep-line coverage trimming, containment removal, Myers' transitive edge reduction, iterative tip trimming, bubble popping, short-overlap pruning, low-depth spur compaction, and unitig-level read-threading across repeat bridges.
4. **Hybrid Pileup + SIMD POA + R9 RLE Polishing**: Runs `mean_q`-adaptive rounds of `lr:hq` / `map-ont` / `map-hifi` CIGAR polishing with circular origin padding, 80× high-copy plasmid capping, per-contig convergence gating, fused NEON/AVX2 banded affine-gap Partial Order Alignment (POA) on dirty windows, and quality-weighted R9 homopolymer RLE consensus.
5. **Small Plasmid Rescue & Circular Overhang Trimming**: Maps a dedicated short-read reservoir (`700 bp–20 kb`) against assembled contigs, applies Iterative Length-Mode Seed-and-Subtract to unmapped reads, trims circular overhangs and tandem concatemers, verifies circularity, and polishes circular replicons across the origin (`circular=true`).
6. **Circular Origin Reorientation (`dnaA`/`cdc6`/`rep`/`terL`/`parA`/`mobA`)**: Reorients circular contigs onto the `+` strand starting at canonical replication/packaging genes (`dnaA` for bacterial chromosomes, `cdc6`/`orc1` for archaea, `repA–U`/`parA`/`mobA` for plasmids, `terL` for phages) using an embedded UniProtKB protein database and a pure C++17 6-frame reduced-alphabet + BLOSUM62 Smith-Waterman engine (enabled by default, including in `--fast`; disable with `--no-rotate`).

## Installation

Install via [Bioconda](https://bioconda.github.io/):

```bash
conda install -c bioconda -c conda-forge kopeka
```

To compile from source on Linux or macOS (`x86_64` AVX2 / `arm64` NEON), see [BUILD.md](BUILD.md).

## Usage

```bash
# Standard mode (auto genome size, auto quality tier, full plasmid rescue)
kopeka -j 8 -o out reads.fastq.gz

# Fast chromosome-focused R10 genotyping preset (~6-12s for 4-5 Mb bacteria)
kopeka -j 8 --fast -o out reads.fastq.gz

# Help & version
kopeka -h            # Basic options
kopeka -H            # Full help including advanced tuning options
kopeka -V            # Version and linked libraries
kopeka --citation    # Citation information
```

### Basic Options (`-h` / `--help`)

| Flag | Description | Default |
|---|---|---|
| `-o, --outdir DIR` | Output directory (`contigs.fna`, `contigs.gfa`, `contigs.json`) | `kopeka_out` |
| `-j, --threads INT` | Number of CPU threads | all CPUs |
| `-g, --genome-size FLOAT` | Estimated genome size in Mbp (`0` = auto-estimate) | `0` |
| `--fast` | Fast chromosome-focused preset (`-p 1`, `--no-plasmid-rescue`, `-l 2500`, tighter depth caps) | off |
| `-v, --verbose` | Verbose logging | off |
| `-V, --version` | Print version and linked libraries | — |
| `--citation` | Print citation information | — |
| `-h, --help` | Show basic help | — |
| `-H, --help-long` | Show all options including advanced settings | — |

Run `kopeka -H` (or see [Advanced Options](#advanced-options--h---help-long) below) for all advanced read-selection, overlap, polishing, rotation, and filtering flags (`-l`, `-q`, `-c`, `--polish-mb`, `--max-input-mb`, `--min-ovlp`, `-p`, `--no-polish`, `--no-plasmid-rescue`, `--no-rotate`, `-m`, `-d`, `--keep-redundant`).

## Outputs

- **`contigs.fna`**: Polished contigs in FASTA format with `len=`, `depth=`, `circular=true|false`, and (when reoriented) `rotated=<gene>` header tags (e.g. `>ctg00001 len=2882300 depth=31.2 circular=true rotated=dnaA`, or `cdc6`/`repA`/`terL`/`parA`/`mobA`).
- **`contigs.gfa`**: Assembly graph in GFA v1.0 format (`S` segments with `LN:i:` and `dp:f:` tags; `L` links including circular self-links).
- **`contigs.json`**: Structured JSON report containing:
  - `tool`: `name`, `version`, `minimap2_version`
  - `settings`: CLI arguments, resolved budgets, `estimated_genome_bp`, `fast_mode`
  - `input_reads`: read/base counts, `n50`, `gc_percent`, `mean_q`, k-mer estimator peak/valley
  - `quality_profile`: auto-selected `tier` (`noisy_r9` / `mid_ont` / `hq_r10` / `ultra_hq`) and scaled parameters
  - `overlaps`, `graph`, `polishing`, `plasmid_rescue`: per-stage counts
  - `rotation`: `enabled`, `rotated_contigs`, and per-contig `gene`, `strand`, `shift_bp`, and `aa_identity_pct`
  - `assembly`: `contigs`, `circular_contigs`, `total_bp`, `n50`, `l50`, `n90`, `l90`, `gc_percent`, `mean_depth`
  - `performance`: per-stage wall times (`time_*_sec`, including `time_rotate_sec`) and `peak_rss_mb`

## Benchmark Highlights (`-j 8`, Apple Silicon)

Tested across **27 finished BioSample-matched datasets** (21 bacteria including plasmids, 1 archaeon, 5 haploid eukaryotes, spanning R9 Q7.8–Q13, R10 Q18–Q23, and PacBio Revio HiFi Q32) — see [BENCHMARK.md](BENCHMARK.md) for the full results table, `15×–30×` low-depth stress-tests, `--fast` comparisons, and direct NCBI Assembly / SRA links.

- **R10 Bacteria** (1.7–8.6 Mb): `Q33–Q56`, `97.0–100.0%` 1 kb gene accuracy (`≥99.5%` id), `11–48 s`, `1.7–3.5 GB` RAM.
- **PacBio Revio HiFi** (*C. jejuni*, Q32.0): `0` SNPs, `2` indels, `2/2` circular replicons, `Q49.9`, `100.0%` 1 kb genes in **9.2 s** (`1.5 GB`).
- **Low-depth R10 (20×)**: Closes *L. innocua*, *K. pneumoniae* (5/5 circular), and *B. pertussis* (1/1 circular, `Q49.3`) in `8–18 s`.
- **Peak Memory**: `≤ 4.74 GB` across all 27 datasets (including 19–23 Mb eukaryotes).

## Advanced Options (`-H` / `--help-long`)

Most users only need the basic options above; `kopeka` automatically scales these parameters from estimated genome size, read N50, and `mean_q`. Pass any of the following flags to override the defaults:

| Flag | Description | Default |
|---|---|---|
| `-l, --min-len INT` | Minimum input read length in bp | `1000` (`--fast`: `2500`) |
| `-q, --min-q FLOAT` | Minimum input read mean Q-score (`-1` = auto from `mean_q`) | `-1` |
| `-c, --asm-mb INT` | Target bases (Mb) for overlap assembly pool (`0` = auto) | `0` |
| `--polish-mb INT` | Target bases (Mb) for polishing read pool (`0` = auto) | `0` |
| `--max-input-mb INT` | Stop reading input after N Mb (`-1` = auto `200× G`, `0` = read all) | `-1` |
| `--min-ovlp INT` | Minimum overlap length in bp | `1500` |
| `-p, --polish-rounds INT` | Number of polishing rounds (`-1` = auto from `mean_q`, `0` = off) | `-1` (`--fast`: `1`) |
| `--no-polish` | Disable polishing (same as `-p 0`) | off |
| `--no-plasmid-rescue` | Disable unmapped small-plasmid rescue pass | off |
| `--no-rotate` | Disable circular contig reorientation (`dnaA`/`cdc6`/`rep`/`terL`/`parA`) | off |
| `-m, --min-contig INT` | Minimum output contig length in bp | `500` |
| `-d, --min-depth FLOAT` | Minimum output contig read depth | `3.0` |
| `--keep-redundant` | Do not deduplicate contained contigs | off |

## Etymology

**kopeka** (*kōpeka*) is the Cook Islands Māori name for the [Atiu swiftlet](https://en.wikipedia.org/wiki/Atiu_swiftlet) (*Aerodramus sawtelli*), a small, fast-flying bird endemic to the island of [Atiu](https://en.wikipedia.org/wiki/Atiu) in the [Cook Islands](https://en.wikipedia.org/wiki/Cook_Islands). It spends its days flying continuously on the wing and navigates the total darkness of its makatea limestone nesting caves using [echolocation](https://en.wikipedia.org/wiki/Animal_echolocation) — a fitting namesake for a fast, lightweight assembler that uses rapid alignment signals to resolve circular chromosomes and plasmids.

## Disclosure

This software was developed using Google Antigravity with the Neon model in Medium thinking mode, through many days of close iterative design, benchmarking, and refinement with the author.

## License

`kopeka` is free software released under the [GNU General Public License v3.0](LICENSE).

## Code of Conduct

Please note that this project is released under a [Contributor Code of Conduct](CODE_OF_CONDUCT.md). By participating in this project you agree to abide by its terms.
