# kopeka Benchmarks

All benchmarks were run on Apple Silicon (`arm64`, 8 threads via `-j 8`) using `kopeka v0.1.0` (`libminimap2 2.31-r1302`) and evaluated against each sample's BioSample-matched finished reference assembly with [`scripts/eval_assembly.py`](scripts/eval_assembly.py).

## 1. Full 27-Dataset Benchmark (Bacteria, Archaea & Haploid Eukaryotes)

Covers **21 bacteria** (including multi-chromosome, linear 71% GC *Streptomyces*, sub-1 Mb *Mycoplasmoides*, and 9-replicon *Enterococcus faecium*), **1 archaeon**, and **5 haploid eukaryotes** across legacy ONT R9 (`Q7.8–Q13.0`), transitional ONT (`Q14.3–Q16.8`), modern ONT R10.4.1 SUP (`Q17.8–Q22.6`), and PacBio Revio HiFi (`Q32.0`).

| Sample | Domain | Reference | Reads (SRA) | Raw Depth | Read N50 | Mean Q | Ref (Mb) | EstG (Mb) | Contigs (Circ) | Replicons | N50 (kb) | Genome% | Misasm | SNPs | Indels | Base QV | 1kb ≥99.5% | Time | Peak RSS |
| :--- | :---: | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Acinetobacter_baumannii | Bact | [GCF_061231915.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_061231915.1/) | [DRR1076708](https://www.ncbi.nlm.nih.gov/sra/DRR1076708) | 158.6× | 16.5 kb | 21.6 | 4.04 | 3.85 | 5 (3c) | 3/3 | 4013.7 | 99.95% | 2 | 221 | 174 | 37.6 | 99.3% | 21.6s | 2.59 GB |
| Bacillus_cereus | Bact | [GCF_062090882.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_062090882.1/) | [DRR1090349](https://www.ncbi.nlm.nih.gov/sra/DRR1090349) | 53.3× | 5.4 kb | 20.0 | 5.24 | 4.83 | 13 (5c) | 3/3 | 4482.1 | 99.97% | 1 | 68 | 111 | 43.3 | 99.7% | 35.6s | 2.95 GB |
| Bordetella_pertussis | Bact | [GCF_047550995.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_047550995.1/) | [SRR32181461](https://www.ncbi.nlm.nih.gov/sra/SRR32181461) | 159.3× | 17.1 kb | 22.6 | 4.11 | 3.56 | 1 (1c) | 1/1 | 4105.2 | 100.00% | 0 | 5 | 30 | 44.7 | 100.0% | 29.6s | 2.10 GB |
| Burkholderia_arboris | Bact | [GCF_984667835.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_984667835.1/) | [ERR17405060](https://www.ncbi.nlm.nih.gov/sra/ERR17405060) | 79.7× | 10.1 kb | 21.0 | 8.64 | 8.23 | 7 (3c) | 5/5 | 2037.9 | 99.92% | 2 | 65 | 57 | 45.0 | 99.8% | 41.0s | 2.96 GB |
| Campylobacter_jejuni | Bact | [GCF_032875135.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_032875135.1/) | [SRR27136105](https://www.ncbi.nlm.nih.gov/sra/SRR27136105) | 122.5× | 28.1 kb | 17.8 | 1.74 | 1.64 | 4 (3c) | 4/4 | 1719.2 | 100.00% | 0 | 148 | 225 | 36.0 | 99.2% | 11.4s | 1.74 GB |
| Campylobacter_jejuni_HiFi | Bact | [GCF_061258355.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_061258355.1/) | [DRR1084170](https://www.ncbi.nlm.nih.gov/sra/DRR1084170) | 206.9× | 8.9 kb | 32.0 | 1.78 | 1.84 | 2 (2c) | 2/2 | 1731.7 | 100.00% | 0 | 0 | 2 | 49.9 | 100.0% | 9.2s | 1.50 GB |
| Candida_auris | Euk | [CM076438.1](https://www.ncbi.nlm.nih.gov/nuccore/CM076438.1) | [SRR14008616](https://www.ncbi.nlm.nih.gov/sra/SRR14008616) | 74.9× | 13.7 kb | 10.4 | 12.41 | 14.19 | 17 (2c) | 7/7 | 2258.9 | 99.55% | 7 | 10,306 | 156,519 | 17.4 | 1.0% | 185.5s | 4.52 GB |
| Cryptococcus_neoformans | Euk | [GCA_056632835.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056632835.1/) | [SRR35627066](https://www.ncbi.nlm.nih.gov/sra/SRR35627066) | 68.9× | 21.8 kb | 18.9 | 18.97 | 17.98 | 21 (1c) | 14/14 | 1381.7 | 99.74% | 2 | 329 | 1,204 | 38.7 | 99.0% | 97.1s | 4.47 GB |
| Cryptosporidium_parvum | Euk | [GCA_035232765.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_035232765.1/) | [SRR13777123](https://www.ncbi.nlm.nih.gov/sra/SRR13777123) | 189.2× | 12.6 kb | 11.2 | 9.26 | 8.76 | 85 (0c) | 8/8 | 207.8 | 98.93% | 37 | 6,305 | 68,450 | 20.8 | 39.7% | 178.9s | 4.74 GB |
| Enterobacter_hormaechei | Bact | [GCA_025898765.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_025898765.1/) | [SRR32486094](https://www.ncbi.nlm.nih.gov/sra/SRR32486094) | 189.7× | 12.2 kb | 19.9 | 5.38 | 5.11 | 4 (3c) | 4/4 | 5036.7 | 99.95% | 1 | 163 | 179 | 39.3 | 97.0% | 33.8s | 2.98 GB |
| Enterococcus_faecium | Bact | [GCF_038441105.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_038441105.1/) | [SRR26465563](https://www.ncbi.nlm.nih.gov/sra/SRR26465563) | 177.1× | 9.2 kb | 14.5 | 3.12 | 3.06 | 12 (9c) | 9/9 | 2832.5 | 100.00% | 1 | 129 | 2,873 | 29.2 | 96.7% | 47.1s | 2.55 GB |
| Escherichia_coli | Bact | [GCF_988243235.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_988243235.1/) | [ERR15423955](https://www.ncbi.nlm.nih.gov/sra/ERR15423955) | 189.1× | 9.2 kb | 21.5 | 5.37 | 5.07 | 7 (4c) | 5/5 | 4254.9 | 99.69% | 3 | 168 | 308 | 33.2 | 97.8% | 40.6s | 3.38 GB |
| Halorubrum_sodomense | Arch | [GCF_982480525.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_982480525.1/) | [ERR17000584](https://www.ncbi.nlm.nih.gov/sra/ERR17000584) | 69.0× | 30.6 kb | 16.8 | 3.02 | 2.35 | 1 (1c) | 1/1 | 3019.7 | 100.00% | 0 | 121 | 96 | 40.9 | 99.8% | 19.6s | 1.70 GB |
| Klebsiella_pneumoniae | Bact | [GCA_021935535.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_021935535.1/) | [SRR32486200](https://www.ncbi.nlm.nih.gov/sra/SRR32486200) | 188.6× | 10.9 kb | 19.5 | 5.99 | 5.65 | 5 (5c) | 5/5 | 5369.4 | 99.93% | 1 | 110 | 116 | 42.8 | 99.3% | 48.7s | 2.61 GB |
| Listeria_innocua | Bact | [SAMN46906078](https://www.ncbi.nlm.nih.gov/biosample/SAMN46906078) | [SRR32486273](https://www.ncbi.nlm.nih.gov/sra/SRR32486273) | 178.9× | 8.9 kb | 19.9 | 2.97 | 2.66 | 2 (2c) | 2/2 | 2882.3 | 99.89% | 0 | 0 | 9 | 56.3 | 99.7% | 20.7s | 2.47 GB |
| Mycobacterium_tuberculosis | Bact | [GCF_040209395.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_040209395.1/) | [SRR29081088](https://www.ncbi.nlm.nih.gov/sra/SRR29081088) | 165.9× | 5.4 kb | 10.4 | 4.43 | 4.73 | 1 (1c) | 1/1 | 4426.0 | 99.93% | 1 | 263 | 5,111 | 28.2 | 97.2% | 110.5s | 2.53 GB |
| Mycoplasmoides_gallisepticum | Bact | [GCF_051549595.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_051549595.1/) | [SRR31748512](https://www.ncbi.nlm.nih.gov/sra/SRR31748512) | 86.8× | 3.9 kb | 15.3 | 0.95 | 0.92 | 3 (0c) | 1/1 | 740.2 | 100.00% | 0 | 44 | 52 | 38.3 | 99.6% | 11.8s | 1.20 GB |
| Nakaseomyces_glabratus | Euk | [GCA_041121665.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_041121665.1/) | [SRR14163069](https://www.ncbi.nlm.nih.gov/sra/SRR14163069) | 79.7× | 14.7 kb | 11.2 | 12.62 | 7.43 | 32 (2c) | 12/13 | 658.7 | 98.08% | 13 | 5,906 | 68,154 | 21.3 | 48.4% | 139.8s | 2.96 GB |
| Neisseria_gonorrhoeae | Bact | [GCF_978047335.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_978047335.1/) | [ERR16137087](https://www.ncbi.nlm.nih.gov/sra/ERR16137087) | 168.2× | 13.9 kb | 20.8 | 2.23 | 2.04 | 4 (2c) | 2/2 | 1580.2 | 99.99% | 0 | 296 | 275 | 34.1 | 98.4% | 17.0s | 1.69 GB |
| Plasmodium_falciparum | Euk | [GCA_030710455.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_030710455.1/) | [SRR22042391](https://www.ncbi.nlm.nih.gov/sra/SRR22042391) | 47.8× | 58.8 kb | 7.8 | 23.35 | 13.29 | 52 (2c) | 16/27 | 1039.9 | 98.34% | 73 | 19,025 | 106,952 | 19.3 | 36.3% | 333.3s | 3.64 GB |
| Providencia_rettgeri | Bact | [GCA_047954555.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_047954555.1/) | [SRR32486258](https://www.ncbi.nlm.nih.gov/sra/SRR32486258) | 196.4× | 8.5 kb | 19.9 | 4.47 | 4.39 | 2 (2c) | 2/2 | 4318.2 | 99.88% | 1 | 1 | 15 | 53.7 | 99.8% | 27.8s | 2.98 GB |
| Pseudomonas_aeruginosa | Bact | [GCF_060374365.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_060374365.1/) | [SRR33903839](https://www.ncbi.nlm.nih.gov/sra/SRR33903839) | 184.9× | 33.9 kb | 20.8 | 7.69 | 7.11 | 3 (1c) | 2/2 | 7166.0 | 99.72% | 0 | 1 | 99 | 35.4 | 97.5% | 38.8s | 2.95 GB |
| Salmonella_enterica | Bact | [GCF_062091068.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_062091068.1/) | [DRR1060994](https://www.ncbi.nlm.nih.gov/sra/DRR1060994) | 174.4× | 7.6 kb | 12.4 | 5.01 | 5.11 | 6 (2c) | 2/2 | 3778.6 | 100.00% | 2 | 788 | 7,265 | 27.2 | 94.8% | 73.9s | 3.96 GB |
| Shigella_flexneri | Bact | [GCA_013918545.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_013918545.1/) | [SRR32486158](https://www.ncbi.nlm.nih.gov/sra/SRR32486158) | 183.0× | 7.2 kb | 19.6 | 4.83 | 4.42 | 8 (8c) | 7/8 | 4583.0 | 99.88% | 2 | 2 | 21 | 47.7 | 99.1% | 33.7s | 3.31 GB |
| Staphylococcus_aureus | Bact | [GCF_062090729.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_062090729.1/) | [SRR41751672](https://www.ncbi.nlm.nih.gov/sra/SRR41751672) | 98.5× | 10.3 kb | 14.3 | 2.88 | 2.71 | 3 (0c) | 1/2 | 1785.1 | 99.86% | 1 | 237 | 199 | 36.6 | 99.0% | 24.4s | 2.57 GB |
| Streptomyces_microflavus | Bact | [GCF_986280525.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_986280525.1/) | [ERR17355867](https://www.ncbi.nlm.nih.gov/sra/ERR17355867) | 164.8× | 17.7 kb | 13.0 | 7.92 | 7.09 | 14 (0c) | 1/1 | 1135.4 | 99.83% | 8 | 1,533 | 2,946 | 30.2 | 96.2% | 94.0s | 4.65 GB |
| Vibrio_cholerae | Bact | [GCF_044905055.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_044905055.1/) | [SRR24462668](https://www.ncbi.nlm.nih.gov/sra/SRR24462668) | 164.3× | 3.6 kb | 12.9 | 4.22 | 4.18 | 9 (2c) | 3/3 | 2233.8 | 99.96% | 2 | 2,701 | 2,616 | 27.9 | 94.7% | 69.1s | 4.03 GB |

### Notes
- **Peak RAM**: ≤ `4.74 GB` across all 27 datasets (including 19–23 Mb eukaryotic genomes).
- **Replicons**: Number of reference replicons (chromosomes + plasmids) recovered at ≥ 90% aligned length.
- **1kb ≥99.5%**: Percentage of non-overlapping 1 kb reference windows assembled with ≤ 5 total base/indel errors (a proxy for MLST/AMR gene genotyping readiness).
- **Base QV**: Phred-scaled consensus accuracy (`-10 log10(error_rate)`) computed from small substitutions and indels across aligned bases.

## 2. Fast Preset (`--fast`, `zlib-ng`, `-j 8`)

Chromosome-focused genotyping preset (`-p 1`, `--no-plasmid-rescue`, `-l 2500`, tighter depth caps; circular reorientation remains enabled):

| Sample | Mode | IO | Total Time | Peak RSS | Contigs (Circ) | Replicons | Genome% | Misasm | SNPs | Indels | Base QV | 1kb ≥99.5% |
| :--- | :--- | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Listeria_innocua | default | 4.6s | 21.4s | 1.98 GB | 2 (2c) | 2/2 | 99.89% | 0 | 0 | 9 | 56.3 | 99.7% |
| Listeria_innocua | **`--fast`** | 3.1s | **8.9s** | 1.53 GB | 2 (2c) | 2/2 | 99.87% | 0 | 5 | 17 | 43.6 | **100.0%** |
| Klebsiella_pneumoniae | default | 8.3s | 44.5s | 2.73 GB | 5 (5c) | 5/5 | 99.93% | 1 | 110 | 113 | 42.8 | 99.3% |
| Klebsiella_pneumoniae | **`--fast`** | 4.1s | **19.4s** | 2.05 GB | 4 (4c) | 4/5 | 99.96% | 0 | 137 | 207 | 40.3 | **99.7%** |
| Bordetella_pertussis | default | 8.6s | 49.9s | 1.92 GB | 1 (1c) | 1/1 | 100.00% | 0 | 4 | 30 | 44.7 | 100.0% |
| Bordetella_pertussis | **`--fast`** | 8.5s | **21.7s** | 2.25 GB | 1 (1c) | 1/1 | 100.00% | 0 | 6 | 38 | 42.3 | **99.8%** |

## 3. Low-Depth Stress-Test (`15× / 20× / 30×`, `-j 8`)

Subsampled reads with adaptive `< 20×` low-depth fallback enabled:

| Sample (Tier / Mean Q) | Depth | EstG (Mb) | Contigs (Circ) | Replicons | Genome% | Misasm | Base QV | 1kb ≥99.5% |
| :--- | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: |
| Listeria_innocua (`hq_r10`, Q19.9) | 15× | 2.83 | 4 (1c) | 2/2 | 99.77% | 0 | 44.5 | 99.0% |
| Listeria_innocua (`hq_r10`, Q19.9) | 20× | 2.77 | 2 (1c) | 2/2 | 99.66% | 1 | 43.6 | 98.3% |
| Listeria_innocua (`hq_r10`, Q19.9) | 30× | 2.80 | 2 (2c) | 2/2 | 99.84% | 1 | 46.2 | 99.7% |
| Klebsiella_pneumoniae (`hq_r10`, Q19.5) | 15× | 5.48 | 6 (4c) | 5/5 | 99.93% | 0 | 39.3 | 99.0% |
| Klebsiella_pneumoniae (`hq_r10`, Q19.5) | 20× | 5.64 | 5 (5c) | 5/5 | 99.95% | 0 | 40.5 | 98.4% |
| Klebsiella_pneumoniae (`hq_r10`, Q19.5) | 30× | 5.83 | 5 (5c) | 5/5 | 99.97% | 0 | 41.0 | 97.9% |
| Bordetella_pertussis (`hq_r10`, Q22.6) | 15× | 3.23 | 3 (0c) | 1/1 | 99.91% | 0 | 48.1 | 99.8% |
| Bordetella_pertussis (`hq_r10`, Q22.6) | 20× | 3.23 | 1 (1c) | 1/1 | 99.96% | 0 | 49.3 | 99.8% |
| Bordetella_pertussis (`hq_r10`, Q22.6) | 30× | 3.31 | 1 (0c) | 1/1 | 99.95% | 0 | 47.6 | 99.8% |
| Enterococcus_faecium (`mid_ont`, Q14.5) | 15× | 2.97 | 21 (8c) | 9/9 | 98.75% | 0 | 26.5 | 90.8% |
| Enterococcus_faecium (`mid_ont`, Q14.5) | 20× | 3.10 | 13 (7c) | 9/9 | 99.29% | 0 | 27.6 | 94.8% |
| Enterococcus_faecium (`mid_ont`, Q14.5) | 30× | 3.13 | 9 (9c) | 9/9 | 99.92% | 0 | 28.7 | 97.2% |
| Mycobacterium_tuberculosis (`noisy_r9`, Q10.4) | 15× | 4.82 | 9 (0c) | 1/1 | 99.71% | 0 | 22.7 | 64.0% |
| Mycobacterium_tuberculosis (`noisy_r9`, Q10.4) | 20× | 4.64 | 29 (1c) | 1/1 | 98.53% | 0 | 23.4 | 71.2% |
| Mycobacterium_tuberculosis (`noisy_r9`, Q10.4) | 30× | 4.50 | 2 (1c) | 1/1 | 99.91% | 1 | 25.6 | 86.4% |
