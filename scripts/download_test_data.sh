#!/usr/bin/env bash
# Download additional complete bacterial reference genomes (with plasmids) and
# associated ONT reads into test/<Species>/ matching the existing kopeka test layout:
#   test/<Species>/reference.fasta
#   test/<Species>/<reads>.fastq.gz
#
# Includes:
#   - 8 diverse NCBI RefSeq + ONT (R10.4.1) species via `datasets` + `sracha`
#   - 3 Ryan Wick Trycycler R9.4.1 rapid ONT isolates (small genome, tiny plasmids,
#     and short-N50/repeat stress test) via Monash Bridges (doi:10.26180/13543754)
#
# Usage:
#   ./scripts/download_test_data.sh                           # download all 11 samples
#   ./scripts/download_test_data.sh --trycycler               # download only the 3 Trycycler R9.4.1 samples
#   ./scripts/download_test_data.sh --ncbi                    # download only the 8 NCBI samples
#   ./scripts/download_test_data.sh Vibrio_cholerae Haemophilus_M1C132_1

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
TEST_DIR="${ROOT_DIR}/test"

# Ensure base conda/miniforge bin is on PATH if not already activated
for p in "${HOME}/miniforge3/bin" "${HOME}/mambaforge/bin" "${HOME}/miniconda3/bin" "${HOME}/anaconda3/bin"; do
    if [[ -d "${p}" && ":${PATH}:" != *":${p}:"* ]]; then
        export PATH="${p}:${PATH}"
    fi
done

# Format: "Species_Name|RefSeq_Assembly|SRA_Run|BioSample"
NCBI_SAMPLES=(
    "Staphylococcus_aureus|GCF_062090729.1|SRR41751672|SAMN37368066"
    "Escherichia_coli|GCF_988243235.1|ERR15423955|SAMEA118770119"
    "Pseudomonas_aeruginosa|GCF_060374365.1|SRR33903839|SAMN48953766"
    "Salmonella_enterica|GCF_062091068.1|DRR1060994|SAMD01927793"
    "Acinetobacter_baumannii|GCF_061231915.1|DRR1076708|SAMD01945148"
    "Vibrio_cholerae|GCF_044905055.1|SRR24462668|SAMN34993723"
    "Bacillus_cereus|GCF_062090882.1|DRR1090349|SAMD01944268"
    "Neisseria_gonorrhoeae|GCF_978047335.1|ERR16137087|SAMN22824089"
)

# Ryan Wick Trycycler / Small-plasmid-Nanopore R9.4.1 rapid ONT isolates
# Source: Monash Bridges doi:10.26180/13543754
TRYCYCLER_ASM_URL="https://ndownloader.figshare.com/files/25992704"        # assemblies.tar.gz (8.9 MB)
TRYCYCLER_READS_URL="https://ndownloader.figshare.com/files/25992998"      # tech_rep_1_rapid_reads.tar (4.6 GB)
# Format: "Dir_Name|Fasta_In_Tar|Barcode"
TRYCYCLER_SAMPLES=(
    "Enterobacter_kobei_MSB1_1B|Enterobacter_kobei_MSB1_1B.fasta|barcode03"
    "Haemophilus_M1C132_1|Haemophilus_unknown_M1C132_1.fasta|barcode04"
    "Serratia_marcescens_17-147-1671|Serratia_marcescens_17-147-1671.fasta|barcode08"
)

FILTER_ARGS=()
ONLY_NCBI=0
ONLY_TRYCYCLER=0
for arg in "$@"; do
    case "${arg}" in
        --ncbi)      ONLY_NCBI=1 ;;
        --trycycler) ONLY_TRYCYCLER=1 ;;
        *)           FILTER_ARGS+=("${arg}") ;;
    esac
done

should_run() {
    local sp="$1"
    if [[ ${#FILTER_ARGS[@]} -eq 0 ]]; then
        return 0
    fi
    for arg in "${FILTER_ARGS[@]}"; do
        if [[ "${arg}" == "${sp}" ]]; then
            return 0
        fi
    done
    return 1
}

download_ncbi_sample() {
    local species="$1"
    local gcf="$2"
    local run="$3"
    local biosample="$4"

    local outdir="${TEST_DIR}/${species}"
    local ref_fa="${outdir}/reference.fasta"
    local fq_gz="${outdir}/${run}.fastq.gz"

    mkdir -p "${outdir}"
    echo "============================================================"
    echo "[download] ${species} (${biosample} | ${gcf} | ${run})"
    echo "============================================================"

    # 1. Reference genome (chromosome + plasmids) via NCBI datasets
    if [[ -s "${ref_fa}" ]]; then
        echo "[download] Reference already exists: ${ref_fa} (skipping)"
    else
        local tmp_zip="${outdir}/${gcf}.zip"
        local tmp_fa="${outdir}/reference.fasta.tmp"
        rm -f "${tmp_zip}" "${tmp_fa}"

        echo "[download] Fetching reference ${gcf} with datasets..."
        datasets download genome accession "${gcf}" --include genome --filename "${tmp_zip}"
        unzip -p "${tmp_zip}" "ncbi_dataset/data/${gcf}/*.fna" > "${tmp_fa}"

        if [[ ! -s "${tmp_fa}" ]]; then
            echo "[download] ERROR: failed to extract FASTA from ${tmp_zip}" >&2
            rm -f "${tmp_zip}" "${tmp_fa}"
            exit 1
        fi
        mv "${tmp_fa}" "${ref_fa}"
        rm -f "${tmp_zip}"
        echo "[download] Saved ${ref_fa} ($(grep -c '^>' "${ref_fa}") replicons)"
    fi

    # 2. ONT reads via sracha
    if [[ -s "${fq_gz}" ]]; then
        echo "[download] Reads already exist: ${fq_gz} (skipping)"
    else
        echo "[download] Fetching ONT reads ${run} with sracha..."
        (
            cd "${outdir}"
            sracha get "${run}"
        )

        # Normalize filename if sracha produced <run>_1.fastq.gz or uncompressed <run>.fastq
        if [[ ! -s "${fq_gz}" ]]; then
            if [[ -s "${outdir}/${run}_1.fastq.gz" ]]; then
                mv "${outdir}/${run}_1.fastq.gz" "${fq_gz}"
            elif [[ -s "${outdir}/${run}.fastq" ]]; then
                gzip -f "${outdir}/${run}.fastq"
            fi
        fi

        rm -f "${outdir}/${run}.sra"

        if [[ ! -s "${fq_gz}" ]]; then
            echo "[download] ERROR: expected ${fq_gz} after running sracha get ${run}" >&2
            exit 1
        fi
        echo "[download] Saved ${fq_gz} ($(du -h "${fq_gz}" | cut -f1))"
    fi
}

download_trycycler_samples() {
    local need_refs=()
    local need_reads=()

    for entry in "${TRYCYCLER_SAMPLES[@]}"; do
        IFS='|' read -r dir_name fa_name bc <<< "${entry}"
        if ! should_run "${dir_name}"; then
            continue
        fi
        mkdir -p "${TEST_DIR}/${dir_name}"
        if [[ ! -s "${TEST_DIR}/${dir_name}/reference.fasta" ]]; then
            need_refs+=("${entry}")
        else
            echo "[download] Reference already exists: ${TEST_DIR}/${dir_name}/reference.fasta (skipping)"
        fi
        if [[ ! -s "${TEST_DIR}/${dir_name}/${bc}_r9_rapid.fastq.gz" ]]; then
            need_reads+=("${entry}")
        else
            echo "[download] Reads already exist: ${TEST_DIR}/${dir_name}/${bc}_r9_rapid.fastq.gz (skipping)"
        fi
    done

    # 1. Fetch curated reference FASTAs (8.9 MB archive)
    if [[ ${#need_refs[@]} -gt 0 ]]; then
        echo "============================================================"
        echo "[download] Fetching Trycycler reference assemblies (8.9 MB)..."
        echo "============================================================"
        local tmp_asm="${TEST_DIR}/.trycycler_assemblies.tar.gz"
        curl -fL --progress-bar "${TRYCYCLER_ASM_URL}" -o "${tmp_asm}"
        for entry in "${need_refs[@]}"; do
            IFS='|' read -r dir_name fa_name bc <<< "${entry}"
            local dest="${TEST_DIR}/${dir_name}/reference.fasta"
            tar -xOzf "${tmp_asm}" "${fa_name}" > "${dest}.tmp"
            mv "${dest}.tmp" "${dest}"
            echo "[download] Saved ${dest} ($(grep -c '^>' "${dest}") replicons)"
        done
        rm -f "${tmp_asm}"
    fi

    # 2. Stream-demultiplex R9.4.1 rapid ONT reads in a single pass (no 4.6 GB tar kept on disk)
    if [[ ${#need_reads[@]} -gt 0 ]]; then
        echo "============================================================"
        echo "[download] Streaming & demultiplexing Trycycler R9.4.1 rapid reads (4.6 GB)..."
        echo "============================================================"
        local spec_args=()
        for entry in "${need_reads[@]}"; do
            IFS='|' read -r dir_name fa_name bc <<< "${entry}"
            spec_args+=("${bc}=${TEST_DIR}/${dir_name}/${bc}_r9_rapid.fastq.gz")
        done

        curl -fL "${TRYCYCLER_READS_URL}" \
            | tar -xOf - tech_rep_1_rapid_reads.fastq.gz \
            | gzip -dc \
            | python3 -c '
import subprocess, sys, os

targets = {}
procs = {}
counts = {}
for arg in sys.argv[1:]:
    bc, path = arg.split("=", 1)
    tmp_path = path + ".tmp"
    tag = f"barcode={bc}".encode()
    f = open(tmp_path, "wb")
    p = subprocess.Popen(["gzip", "-1"], stdin=subprocess.PIPE, stdout=f)
    targets[tag] = (bc, path, tmp_path, f, p)
    counts[bc] = 0

stdin = sys.stdin.buffer
while True:
    h = stdin.readline()
    if not h:
        break
    s = stdin.readline()
    plus = stdin.readline()
    q = stdin.readline()
    if not q:
        break
    # Barcode tag is at the end of the header line (e.g. "barcode=barcode04")
    idx = h.rfind(b"barcode=")
    if idx != -1:
        tag = h[idx:].strip()
        hit = targets.get(tag)
        if hit is not None:
            bc, path, tmp_path, f, p = hit
            p.stdin.write(h)
            p.stdin.write(s)
            p.stdin.write(plus)
            p.stdin.write(q)
            counts[bc] += 1

for tag, (bc, path, tmp_path, f, p) in targets.items():
    p.stdin.close()
    rc = p.wait()
    f.close()
    if rc != 0:
        raise RuntimeError(f"gzip failed for {bc}")
    os.replace(tmp_path, path)
    print(f"[download] Saved {path} ({counts[bc]} reads)", flush=True)
' "${spec_args[@]}"
    fi
}

# Run NCBI downloads unless --trycycler was passed alone
if [[ ${ONLY_TRYCYCLER} -eq 0 ]]; then
    need_ncbi=0
    for entry in "${NCBI_SAMPLES[@]}"; do
        IFS='|' read -r species _ _ _ <<< "${entry}"
        if should_run "${species}"; then
            need_ncbi=1
            break
        fi
    done
    if [[ ${need_ncbi} -eq 1 ]]; then
        for cmd in sracha datasets unzip; do
            if ! command -v "${cmd}" >/dev/null 2>&1; then
                echo "[download] ERROR: required command '${cmd}' not found in PATH." >&2
                exit 1
            fi
        done
        for entry in "${NCBI_SAMPLES[@]}"; do
            IFS='|' read -r species gcf run biosample <<< "${entry}"
            if should_run "${species}"; then
                download_ncbi_sample "${species}" "${gcf}" "${run}" "${biosample}"
            fi
        done
    fi
fi

# Run Trycycler downloads unless --ncbi was passed alone
if [[ ${ONLY_NCBI} -eq 0 ]]; then
    for cmd in curl tar gzip python3; do
        if ! command -v "${cmd}" >/dev/null 2>&1; then
            echo "[download] ERROR: required command '${cmd}' not found in PATH." >&2
            exit 1
        fi
    done
    download_trycycler_samples
fi

echo ""
echo "[download] All requested test datasets are ready in ${TEST_DIR}/"
