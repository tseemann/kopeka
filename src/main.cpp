#include "types.hpp"
#include "fastq.hpp"
#include "overlap.hpp"
#include "graph.hpp"
#include "polish.hpp"
#include "plasmid.hpp"
#include "rotate.hpp"

#include "minimap.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <getopt.h>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <sys/resource.h>
#include <thread>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr const char* KOPEKA_VERSION = "0.1.0";

double now_sec() {
    using clk = std::chrono::steady_clock;
    return std::chrono::duration<double>(clk::now().time_since_epoch()).count();
}

double get_peak_rss_mb() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) != 0) return 0.0;
#ifdef __APPLE__
    return static_cast<double>(ru.ru_maxrss) / (1024.0 * 1024.0);
#else
    return static_cast<double>(ru.ru_maxrss) / 1024.0;
#endif
}

std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (char c : s) {
        switch (c) {
            case '"':  out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:   out.push_back(c); break;
        }
    }
    return out;
}

struct AssemblyStats {
    size_t contigs = 0;
    size_t circular_contigs = 0;
    uint64_t total_bp = 0;
    uint32_t max_bp = 0;
    uint32_t min_bp = 0;
    double mean_bp = 0.0;
    uint32_t n50 = 0;
    size_t l50 = 0;
    uint32_t n90 = 0;
    size_t l90 = 0;
    double gc_percent = 0.0;
    double mean_depth = 0.0;
};

AssemblyStats compute_assembly_stats(const std::vector<kopeka::Contig>& contigs) {
    AssemblyStats st;
    st.contigs = contigs.size();
    if (contigs.empty()) return st;

    std::vector<uint32_t> lens;
    lens.reserve(contigs.size());
    uint64_t gc = 0;
    double depth_weighted = 0.0;

    for (const auto& c : contigs) {
        uint32_t l = static_cast<uint32_t>(c.seq.size());
        lens.push_back(l);
        st.total_bp += l;
        if (c.circular) st.circular_contigs++;
        depth_weighted += c.mean_depth * l;
        for (char b : c.seq) {
            if (b == 'G' || b == 'C' || b == 'g' || b == 'c') ++gc;
        }
    }

    std::sort(lens.begin(), lens.end(), std::greater<uint32_t>());
    st.max_bp = lens.front();
    st.min_bp = lens.back();
    st.mean_bp = static_cast<double>(st.total_bp) / static_cast<double>(st.contigs);
    st.gc_percent = (st.total_bp > 0) ? (100.0 * static_cast<double>(gc) / static_cast<double>(st.total_bp)) : 0.0;
    st.mean_depth = (st.total_bp > 0) ? (depth_weighted / static_cast<double>(st.total_bp)) : 0.0;

    uint64_t half = (st.total_bp + 1) / 2;
    uint64_t p90 = static_cast<uint64_t>(std::ceil(st.total_bp * 0.90));
    uint64_t acc = 0;
    for (size_t i = 0; i < lens.size(); ++i) {
        acc += lens[i];
        if (st.n50 == 0 && acc >= half) {
            st.n50 = lens[i];
            st.l50 = i + 1;
        }
        if (st.n90 == 0 && acc >= p90) {
            st.n90 = lens[i];
            st.l90 = i + 1;
        }
    }
    return st;
}

bool write_outputs(
    const kopeka::Config& cfg,
    int argc, char** argv,
    const kopeka::InputStats& in_stats,
    const kopeka::OverlapStats& ov_stats,
    const kopeka::GraphStats& gr_stats,
    const kopeka::PolishStats& pol_stats,
    const kopeka::PlasmidStats& pl_stats,
    const kopeka::RotateStats& rot_stats,
    const std::vector<kopeka::Contig>& contigs,
    const std::vector<kopeka::GfaLink>& gfa_links,
    kopeka::Timings& timings
) {
    double t0 = now_sec();
    std::error_code ec;
    fs::create_directories(cfg.out_dir, ec);
    if (ec) {
        std::cerr << "[kopeka] ERROR: cannot create output directory '" << cfg.out_dir
                  << "': " << ec.message() << "\n";
        return false;
    }

    const fs::path fna_path = fs::path(cfg.out_dir) / "contigs.fna";
    const fs::path gfa_path = fs::path(cfg.out_dir) / "contigs.gfa";
    const fs::path json_path = fs::path(cfg.out_dir) / "contigs.json";

    // 1. Write contigs.fna
    {
        std::ofstream out(fna_path);
        if (!out) {
            std::cerr << "[kopeka] ERROR: cannot write " << fna_path << "\n";
            return false;
        }
        for (const auto& c : contigs) {
            out << ">" << c.name
                << " len=" << c.seq.size()
                << " depth=" << std::fixed << std::setprecision(1) << c.mean_depth
                << " circular=" << (c.circular ? "true" : "false");
            if (!c.rotated_gene.empty()) {
                out << " rotated=" << c.rotated_gene;
            }
            out << "\n";
            const size_t L = c.seq.size();
            for (size_t i = 0; i < L; i += 80) {
                out.write(c.seq.data() + i, static_cast<std::streamsize>(std::min<size_t>(80, L - i)));
                out.put('\n');
            }
        }
    }

    // 2. Write contigs.gfa (GFA v1.0)
    {
        std::ofstream out(gfa_path);
        if (!out) {
            std::cerr << "[kopeka] ERROR: cannot write " << gfa_path << "\n";
            return false;
        }
        out << "H\tVN:Z:1.0\n";
        for (const auto& c : contigs) {
            out << "S\t" << c.name << "\t" << c.seq
                << "\tLN:i:" << c.seq.size()
                << "\tdp:f:" << std::fixed << std::setprecision(2) << c.mean_depth << "\n";
        }
        for (const auto& lk : gfa_links) {
            if (lk.from_id < contigs.size() && lk.to_id < contigs.size()) {
                out << "L\t" << contigs[lk.from_id].name << "\t" << lk.from_orient
                    << "\t" << contigs[lk.to_id].name << "\t" << lk.to_orient
                    << "\t" << lk.overlap << "M\n";
            }
        }
    }

    timings.output_sec = now_sec() - t0;
    timings.total_sec = timings.io_sec + timings.overlap_sec + timings.trim_sec +
                        timings.graph_sec + timings.polish_sec + timings.plasmid_sec +
                        timings.rotate_sec + timings.output_sec;
    timings.peak_rss_mb = get_peak_rss_mb();

    // 3. Write contigs.json
    const AssemblyStats ast = compute_assembly_stats(contigs);
    {
        std::ofstream out(json_path);
        if (!out) {
            std::cerr << "[kopeka] ERROR: cannot write " << json_path << "\n";
            return false;
        }
        out << std::fixed;
        out << "{\n";
        out << "  \"tool\": {\n";
        out << "    \"name\": \"kopeka\",\n";
        out << "    \"version\": \"" << KOPEKA_VERSION << "\",\n";
        out << "    \"minimap2_version\": \"" << MM_VERSION << "\"\n";
        out << "  },\n";
        out << "  \"settings\": {\n";
        out << "    \"argv\": [";
        for (int i = 0; i < argc; ++i) {
            if (i > 0) out << ", ";
            out << "\"" << json_escape(argv[i]) << "\"";
        }
        out << "],\n";
        out << "    \"input_files\": [";
        for (size_t i = 0; i < cfg.input_files.size(); ++i) {
            if (i > 0) out << ", ";
            out << "\"" << json_escape(cfg.input_files[i]) << "\"";
        }
        out << "],\n";
        out << "    \"outdir\": \"" << json_escape(cfg.out_dir) << "\",\n";
        out << "    \"threads\": " << cfg.threads << ",\n";
        out << "    \"requested_genome_size_mb\": " << std::setprecision(3) << cfg.genome_size_mb << ",\n";
        out << "    \"genome_size_auto\": " << (in_stats.genome_size_auto ? "true" : "false") << ",\n";
        out << "    \"estimated_genome_bp\": " << in_stats.estimated_genome_bp << ",\n";
        out << "    \"min_read_len\": " << cfg.min_read_len << ",\n";
        out << "    \"min_read_q\": " << std::setprecision(1) << in_stats.chosen_min_read_q << ",\n";
        out << "    \"asm_target_mb\": " << std::setprecision(2) << (in_stats.chosen_asm_target_bases / 1e6) << ",\n";
        out << "    \"polish_target_mb\": " << std::setprecision(2) << (in_stats.chosen_polish_target_bases / 1e6) << ",\n";
        out << "    \"max_input_mb\": " << std::setprecision(2) << (in_stats.chosen_max_input_bases / 1e6) << ",\n";
        out << "    \"min_ovlp\": " << cfg.min_ovlp << ",\n";
        out << "    \"polish_rounds\": " << cfg.polish_rounds << ",\n";
        out << "    \"min_contig_len\": " << cfg.min_contig_len << ",\n";
        out << "    \"min_contig_depth\": " << std::setprecision(1) << cfg.min_contig_depth << ",\n";
        out << "    \"fast_mode\": " << (cfg.fast_mode ? "true" : "false") << "\n";
        out << "  },\n";

        out << "  \"input_reads\": {\n";
        out << "    \"total_reads\": " << in_stats.total_reads << ",\n";
        out << "    \"total_bases\": " << in_stats.total_bases << ",\n";
        out << "    \"passed_reads\": " << in_stats.passed_reads << ",\n";
        out << "    \"passed_bases\": " << in_stats.passed_bases << ",\n";
        out << "    \"min_len\": " << in_stats.min_len << ",\n";
        out << "    \"max_len\": " << in_stats.max_len << ",\n";
        out << "    \"mean_len\": " << std::setprecision(2) << in_stats.mean_len << ",\n";
        out << "    \"n50\": " << in_stats.n50 << ",\n";
        out << "    \"gc_percent\": " << std::setprecision(3) << in_stats.gc_percent << ",\n";
        out << "    \"mean_q\": " << std::setprecision(2) << in_stats.mean_q << ",\n";
        out << "    \"asm_reads\": " << in_stats.asm_reads << ",\n";
        out << "    \"asm_bases\": " << in_stats.asm_bases << ",\n";
        out << "    \"asm_n50\": " << in_stats.asm_n50 << ",\n";
        out << "    \"polish_reads\": " << in_stats.polish_reads << ",\n";
        out << "    \"polish_bases\": " << in_stats.polish_bases << ",\n";
        out << "    \"kmer_est_k\": " << in_stats.kmer_est_k << ",\n";
        out << "    \"kmer_est_valley\": " << in_stats.kmer_est_valley << ",\n";
        out << "    \"kmer_est_peak\": " << in_stats.kmer_est_peak << "\n";
        out << "  },\n";

        out << "  \"quality_profile\": {\n";
        out << "    \"tier\": \"" << in_stats.qprof.tier << "\",\n";
        out << "    \"mean_q\": " << std::setprecision(2) << in_stats.qprof.mean_q << ",\n";
        out << "    \"asm_cov_x\": " << std::setprecision(1) << in_stats.qprof.asm_cov_x << ",\n";
        out << "    \"polish_cov_x\": " << std::setprecision(1) << in_stats.qprof.polish_cov_x << ",\n";
        out << "    \"overlap_k\": " << in_stats.qprof.overlap_k << ",\n";
        out << "    \"overlap_w\": " << in_stats.qprof.overlap_w << ",\n";
        out << "    \"polish_preset\": \"" << in_stats.qprof.polish_preset << "\",\n";
        out << "    \"polish_rounds_auto\": " << in_stats.qprof.polish_rounds << ",\n";
        out << "    \"polish_bw\": " << in_stats.qprof.polish_bw << ",\n";
        out << "    \"polish_bw_long\": " << in_stats.qprof.polish_bw_long << ",\n";
        out << "    \"polish_zdrop\": " << in_stats.qprof.polish_zdrop << ",\n";
        out << "    \"ins_min_top_frac\": " << std::setprecision(3) << in_stats.qprof.ins_min_top_frac << "\n";
        out << "  },\n";

        out << "  \"overlaps\": {\n";
        out << "    \"minimap2_k\": " << ov_stats.mm_k << ",\n";
        out << "    \"minimap2_w\": " << ov_stats.mm_w << ",\n";
        out << "    \"raw_overlaps\": " << ov_stats.raw_overlaps << ",\n";
        out << "    \"trimmed_reads\": " << ov_stats.trimmed_reads << ",\n";
        out << "    \"contained_reads\": " << ov_stats.contained_reads << ",\n";
        out << "    \"dovetail_overlaps\": " << ov_stats.dovetail_overlaps << "\n";
        out << "  },\n";

        out << "  \"graph\": {\n";
        out << "    \"vertices\": " << gr_stats.vertices << ",\n";
        out << "    \"initial_arcs\": " << gr_stats.initial_arcs << ",\n";
        out << "    \"transitive_removed\": " << gr_stats.transitive_removed << ",\n";
        out << "    \"tips_removed\": " << gr_stats.tips_removed << ",\n";
        out << "    \"bubbles_popped\": " << gr_stats.bubbles_popped << ",\n";
        out << "    \"short_arcs_removed\": " << gr_stats.short_arcs_removed << ",\n";
        out << "    \"raw_unitigs\": " << gr_stats.raw_unitigs << ",\n";
        out << "    \"gfa_segments\": " << contigs.size() << ",\n";
        out << "    \"gfa_links\": " << gfa_links.size() << "\n";
        out << "  },\n";

        out << "  \"polishing\": {\n";
        out << "    \"rounds\": " << pol_stats.rounds << ",\n";
        out << "    \"total_alignments\": " << pol_stats.total_alignments << ",\n";
        out << "    \"subs_corrected\": " << pol_stats.subs_corrected << ",\n";
        out << "    \"ins_corrected\": " << pol_stats.ins_corrected << ",\n";
        out << "    \"del_corrected\": " << pol_stats.del_corrected << ",\n";
        out << "    \"redundant_removed\": " << pol_stats.redundant_removed << ",\n";
        out << "    \"low_depth_removed\": " << pol_stats.low_depth_removed << "\n";
        out << "  },\n";

        out << "  \"plasmid_rescue\": {\n";
        out << "    \"enabled\": " << (cfg.rescue_plasmids ? "true" : "false") << ",\n";
        out << "    \"unmapped_reads\": " << pl_stats.unmapped_reads << ",\n";
        out << "    \"clusters_found\": " << pl_stats.clusters_found << ",\n";
        out << "    \"plasmids_rescued\": " << pl_stats.plasmids_rescued << ",\n";
        out << "    \"plasmids_circular\": " << pl_stats.plasmids_circular << ",\n";
        out << "    \"tandems_trimmed\": " << pl_stats.tandems_trimmed << "\n";
        out << "  },\n";

        out << "  \"rotation\": {\n";
        out << "    \"enabled\": " << (rot_stats.enabled ? "true" : "false") << ",\n";
        out << "    \"rotated_contigs\": " << rot_stats.rotated_contigs << ",\n";
        out << "    \"contigs\": [";
        bool first_rot = true;
        for (const auto& c : contigs) {
            if (c.rotated_gene.empty()) continue;
            if (!first_rot) out << ", ";
            first_rot = false;
            out << "{\"name\": \"" << json_escape(c.name) << "\", \"gene\": \"" << json_escape(c.rotated_gene)
                << "\", \"strand\": \"" << c.rotated_strand << "\", \"shift_bp\": " << c.rotated_shift_bp
                << ", \"aa_identity_pct\": " << std::setprecision(1) << c.rotated_aa_id << "}";
        }
        out << "]\n";
        out << "  },\n";

        out << "  \"assembly\": {\n";
        out << "    \"fasta_file\": \"contigs.fna\",\n";
        out << "    \"gfa_file\": \"contigs.gfa\",\n";
        out << "    \"json_file\": \"contigs.json\",\n";
        out << "    \"contigs\": " << ast.contigs << ",\n";
        out << "    \"circular_contigs\": " << ast.circular_contigs << ",\n";
        out << "    \"total_bp\": " << ast.total_bp << ",\n";
        out << "    \"max_bp\": " << ast.max_bp << ",\n";
        out << "    \"min_bp\": " << ast.min_bp << ",\n";
        out << "    \"mean_bp\": " << std::setprecision(2) << ast.mean_bp << ",\n";
        out << "    \"n50\": " << ast.n50 << ",\n";
        out << "    \"l50\": " << ast.l50 << ",\n";
        out << "    \"n90\": " << ast.n90 << ",\n";
        out << "    \"l90\": " << ast.l90 << ",\n";
        out << "    \"gc_percent\": " << std::setprecision(3) << ast.gc_percent << ",\n";
        out << "    \"mean_depth\": " << std::setprecision(2) << ast.mean_depth << "\n";
        out << "  },\n";

        out << "  \"performance\": {\n";
        out << "    \"time_io_sec\": " << std::setprecision(4) << timings.io_sec << ",\n";
        out << "    \"time_overlap_sec\": " << std::setprecision(4) << timings.overlap_sec << ",\n";
        out << "    \"time_trim_sec\": " << std::setprecision(4) << timings.trim_sec << ",\n";
        out << "    \"time_graph_sec\": " << std::setprecision(4) << timings.graph_sec << ",\n";
        out << "    \"time_polish_sec\": " << std::setprecision(4) << timings.polish_sec << ",\n";
        out << "    \"time_plasmid_sec\": " << std::setprecision(4) << timings.plasmid_sec << ",\n";
        out << "    \"time_rotate_sec\": " << std::setprecision(4) << timings.rotate_sec << ",\n";
        out << "    \"time_output_sec\": " << std::setprecision(4) << timings.output_sec << ",\n";
        out << "    \"time_total_sec\": " << std::setprecision(4) << timings.total_sec << ",\n";
        out << "    \"peak_rss_mb\": " << std::setprecision(2) << timings.peak_rss_mb << "\n";
        out << "  }\n";
        out << "}\n";
    }

    return true;
}

void print_usage(const char* prog) {
    std::cerr
        << "kopeka " << KOPEKA_VERSION << " - fast long-read haploid bacterial genome assembler (libminimap2 " << MM_VERSION << ")\n\n"
        << "Usage:\n"
        << "  " << prog << " [options] -o <outdir> <reads.fastq.gz> [reads2.fastq.gz ...]\n\n"
        << "Basic options:\n"
        << "  -o, --outdir DIR        Output directory for contigs.fna, contigs.gfa, contigs.json [kopeka_out]\n"
        << "  -j, --threads INT       Number of CPU threads [" << std::max(1u, std::thread::hardware_concurrency()) << "]\n"
        << "  -g, --genome-size FLOAT Estimated genome size in Mbp (0 = auto-estimate) [0]\n"
        << "      --fast              Fast chromosome-focused preset (1 polish round, no plasmid rescue, tighter caps)\n"
        << "  -v, --verbose           Verbose logging\n"
        << "  -V, --version           Print version and exit\n"
        << "      --citation          Print citation information and exit\n"
        << "  -h, --help              Show basic help and exit\n"
        << "  -H, --help-long         Show all options including advanced settings\n";
}

void print_usage_long(const char* prog) {
    std::cerr
        << "kopeka " << KOPEKA_VERSION << " - fast long-read haploid bacterial genome assembler (libminimap2 " << MM_VERSION << ")\n\n"
        << "Usage:\n"
        << "  " << prog << " [options] -o <outdir> <reads.fastq.gz> [reads2.fastq.gz ...]\n\n"
        << "Basic options:\n"
        << "  -o, --outdir DIR        Output directory for contigs.fna, contigs.gfa, contigs.json [kopeka_out]\n"
        << "  -j, --threads INT       Number of CPU threads [" << std::max(1u, std::thread::hardware_concurrency()) << "]\n"
        << "  -g, --genome-size FLOAT Estimated genome size in Mbp (0 = auto-estimate) [0]\n"
        << "      --fast              Fast chromosome-focused preset (1 polish round, no plasmid rescue, tighter caps)\n\n"
        << "Read selection & coverage budgets:\n"
        << "  -l, --min-len INT       Minimum input read length in bp [1000] (--fast: 2500)\n"
        << "  -q, --min-q FLOAT       Minimum input read mean Q-score (-1 = auto from mean_q) [-1]\n"
        << "  -c, --asm-mb INT        Target bases (Mb) for overlap assembly pool (0 = auto) [0]\n"
        << "      --polish-mb INT     Target bases (Mb) for polishing read pool (0 = auto) [0]\n"
        << "      --max-input-mb INT  Stop reading input after N Mb (-1 = auto 200x G, 0 = read all) [-1]\n\n"
        << "Overlap, polishing & filtering:\n"
        << "      --min-ovlp INT      Minimum overlap length in bp [1500]\n"
        << "  -p, --polish-rounds INT Number of polishing rounds (-1 = auto from mean_q, 0 = off) [-1]\n"
        << "      --no-polish         Disable polishing (same as -p 0)\n"
        << "      --no-plasmid-rescue Disable unmapped small-plasmid rescue pass\n"
        << "      --no-rotate         Disable circular contig reorientation (dnaA/cdc6/rep/terL/parA)\n"
        << "  -m, --min-contig INT    Minimum output contig length in bp [500]\n"
        << "  -d, --min-depth FLOAT   Minimum output contig read depth [3.0]\n"
        << "      --keep-redundant    Do not deduplicate contained contigs\n\n"
        << "Misc:\n"
        << "  -v, --verbose           Verbose logging\n"
        << "  -V, --version           Print version and exit\n"
        << "      --citation          Print citation information and exit\n"
        << "  -h, --help              Show basic help and exit\n"
        << "  -H, --help-long         Show this full help message and exit\n";
}

void print_citation() {
    std::cout
        << "kopeka " << KOPEKA_VERSION << "\n"
        << "  Fast long-read haploid microbial genome assembler.\n"
        << "  https://github.com/tseemann/kopeka\n\n"
        << "Powered by libminimap2 (" << MM_VERSION << "):\n"
        << "  Li H (2018). Minimap2: pairwise alignment for nucleotide sequences.\n"
        << "  Bioinformatics 34(18):3094-3100. https://doi.org/10.1093/bioinformatics/bty191\n";
}

} // namespace

int main(int argc, char** argv) {
    kopeka::Config cfg;
    cfg.threads = static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));

    static struct option long_opts[] = {
        {"outdir",         required_argument, nullptr, 'o'},
        {"threads",        required_argument, nullptr, 'j'},
        {"genome-size",    required_argument, nullptr, 'g'},
        {"fast",           no_argument,       nullptr, 1007},
        {"polish-rounds",  required_argument, nullptr, 'p'},
        {"min-contig",     required_argument, nullptr, 'm'},
        {"min-depth",      required_argument, nullptr, 'd'},
        {"asm-mb",         required_argument, nullptr, 'c'},
        {"polish-mb",      required_argument, nullptr, 1001},
        {"max-input-mb",   required_argument, nullptr, 1002},
        {"min-len",        required_argument, nullptr, 'l'},
        {"min-q",          required_argument, nullptr, 'q'},
        {"min-ovlp",       required_argument, nullptr, 1003},
        {"no-polish",      no_argument,       nullptr, 1004},
        {"keep-redundant", no_argument,       nullptr, 1005},
        {"no-plasmid-rescue", no_argument,    nullptr, 1006},
        {"no-rotate",      no_argument,       nullptr, 1009},
        {"citation",       no_argument,       nullptr, 1008},
        {"verbose",        no_argument,       nullptr, 'v'},
        {"version",        no_argument,       nullptr, 'V'},
        {"help",           no_argument,       nullptr, 'h'},
        {"help-long",      no_argument,       nullptr, 'H'},
        {nullptr,          0,                 nullptr, 0}
    };

    bool user_set_polish = false;
    bool user_set_min_len = false;
    int opt;
    while ((opt = getopt_long(argc, argv, "o:j:g:p:m:d:c:l:q:vVhH", long_opts, nullptr)) != -1) {
        switch (opt) {
            case 'o': cfg.out_dir = optarg; break;
            case 'j': cfg.threads = std::max(1, std::atoi(optarg)); break;
            case 'g': cfg.genome_size_mb = std::max(0.0, std::atof(optarg)); break;
            case 'p': cfg.polish_rounds = std::atoi(optarg); user_set_polish = true; break;
            case 'm': cfg.min_contig_len = std::max(1, std::atoi(optarg)); break;
            case 'd': cfg.min_contig_depth = std::max(0.0, std::atof(optarg)); break;
            case 'c': {
                int v = std::atoi(optarg);
                cfg.asm_target_bases = (v > 0) ? (static_cast<uint64_t>(v) * 1000000ULL) : 0ULL;
                break;
            }
            case 1001: {
                int v = std::atoi(optarg);
                cfg.polish_target_bases = (v > 0) ? (static_cast<uint64_t>(v) * 1000000ULL) : 0ULL;
                break;
            }
            case 1002: {
                int v = std::atoi(optarg);
                if (v == 0) {
                    cfg.read_all_input = true;
                    cfg.max_input_bases = 0ULL;
                } else if (v > 0) {
                    cfg.read_all_input = false;
                    cfg.max_input_bases = static_cast<uint64_t>(v) * 1000000ULL;
                } else {
                    cfg.read_all_input = false;
                    cfg.max_input_bases = 0ULL;
                }
                break;
            }
            case 'l': cfg.min_read_len = std::max(100, std::atoi(optarg)); user_set_min_len = true; break;
            case 'q': cfg.min_read_q = std::atof(optarg); break;
            case 1003: cfg.min_ovlp = std::max(200, std::atoi(optarg)); break;
            case 1004: cfg.polish_rounds = 0; user_set_polish = true; break;
            case 1005: cfg.keep_redundant = true; break;
            case 1006: cfg.rescue_plasmids = false; break;
            case 1007: cfg.fast_mode = true; break;
            case 1008: print_citation(); return 0;
            case 1009: cfg.rotate_circular = false; break;
            case 'v': cfg.verbose = true; break;
            case 'V':
                std::cout << "kopeka " << KOPEKA_VERSION << " (libminimap2 " << MM_VERSION
#ifdef KOPEKA_USE_ZLIB_NG
                          << ", zlib-ng"
#else
                          << ", zlib"
#endif
#if defined(__ARM_NEON) || defined(__aarch64__)
                          << ", NEON"
#elif defined(__AVX2__)
                          << ", AVX2"
#else
                          << ", scalar"
#endif
                          << ")\n";
                return 0;
            case 'h':
                print_usage(argv[0]);
                return 0;
            case 'H':
                print_usage_long(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (cfg.fast_mode) {
        cfg.rescue_plasmids = false;
        if (!user_set_polish) cfg.polish_rounds = 1;
        if (!user_set_min_len) cfg.min_read_len = 2500;
    }

    for (int i = optind; i < argc; ++i) {
        cfg.input_files.emplace_back(argv[i]);
    }

    if (cfg.input_files.empty()) {
        std::cerr << "[kopeka] ERROR: no input FASTQ/FASTA files specified.\n\n";
        print_usage(argv[0]);
        return 1;
    }

    kopeka::Timings timings;
    kopeka::InputStats in_stats;
    kopeka::OverlapStats ov_stats;
    kopeka::GraphStats gr_stats;
    kopeka::PolishStats pol_stats;
    kopeka::PlasmidStats pl_stats;
    kopeka::RotateStats rot_stats;

    std::vector<kopeka::Read> asm_reads;
    std::vector<kopeka::Read> polish_reads;
    std::vector<kopeka::Read> plasmid_reads;

    std::cerr << "[kopeka] v" << KOPEKA_VERSION << " | threads=" << cfg.threads
              << " | out=" << cfg.out_dir << "\n";

    // Stage 1: Load & select reads
    double t0 = now_sec();
    if (!kopeka::load_reads(cfg, asm_reads, polish_reads, plasmid_reads, in_stats)) {
        return 1;
    }
    // Low-depth noisy fallback: if auto min_read_q discarded >20% of bases leaving < 18x depth,
    // reload once with a softened quality floor so low-depth R9 runs don't starve the overlap graph.
    if (cfg.min_read_q < 0.0 && in_stats.estimated_genome_bp > 0 &&
        in_stats.passed_bases < 18ULL * in_stats.estimated_genome_bp &&
        in_stats.total_bases * 4ULL > in_stats.passed_bases * 5ULL) {
        double soft_q = std::max(6.0, in_stats.mean_q - 2.5);
        if (soft_q + 0.5 < in_stats.chosen_min_read_q) {
            cfg.min_read_q = soft_q;
            asm_reads.clear(); polish_reads.clear(); plasmid_reads.clear();
            in_stats = kopeka::InputStats{};
            if (!kopeka::load_reads(cfg, asm_reads, polish_reads, plasmid_reads, in_stats)) {
                return 1;
            }
        }
    }
    // Low-depth graph & depth-filter relaxation (< 20x surviving depth; zero effect on >= 20x runs)
    if (in_stats.estimated_genome_bp > 0 &&
        in_stats.passed_bases < 20ULL * in_stats.estimated_genome_bp) {
        cfg.min_span = std::min(cfg.min_span, 2);
        cfg.min_contig_depth = std::min(cfg.min_contig_depth, 2.0);
    }
    timings.io_sec = now_sec() - t0;
    std::cerr << "[kopeka] IO (" << std::fixed << std::setprecision(2) << timings.io_sec << "s): "
              << in_stats.total_reads << " reads (" << (in_stats.total_bases / 1e6) << " Mb, N50="
              << in_stats.n50 << ", meanQ=" << in_stats.mean_q << " [" << in_stats.qprof.tier << "]); "
              << (in_stats.genome_size_auto ? "estG=" : "userG=")
              << (in_stats.estimated_genome_bp / 1e6) << " Mb"
              << (in_stats.genome_size_auto ? (" (peak=" + std::to_string(in_stats.kmer_est_peak) + ")") : "")
              << "; selected " << in_stats.asm_reads << " asm (" << (in_stats.asm_bases / 1e6)
              << " Mb, N50=" << in_stats.asm_n50 << ") + " << in_stats.polish_reads << " polish ("
              << (in_stats.polish_bases / 1e6) << " Mb)\n";

    // Stage 2: All-vs-all overlaps + trimming + containment removal
    std::vector<kopeka::Overlap> dovetails;
    std::vector<uint32_t> contained_counts;
    kopeka::find_overlaps_and_trim(
        cfg, in_stats, asm_reads, dovetails, contained_counts,
        ov_stats, timings.overlap_sec, timings.trim_sec
    );
    std::cerr << "[kopeka] Overlap (" << timings.overlap_sec << "s, k=" << ov_stats.mm_k
              << " w=" << ov_stats.mm_w << "): " << ov_stats.raw_overlaps << " raw -> "
              << "Trim (" << timings.trim_sec << "s): " << ov_stats.trimmed_reads << " kept, "
              << ov_stats.contained_reads << " contained, " << ov_stats.dovetail_overlaps << " dovetails\n";

    // Stage 3: String graph construction, simplification & unitig extraction
    t0 = now_sec();
    std::vector<kopeka::Contig> contigs;
    std::vector<kopeka::GfaLink> gfa_links;
    kopeka::build_and_extract_unitigs(
        cfg, asm_reads, dovetails, contained_counts, contigs, gfa_links, gr_stats
    );
    // Free assembly reads & overlaps before polishing to keep peak RAM low
    asm_reads.clear(); asm_reads.shrink_to_fit();
    dovetails.clear(); dovetails.shrink_to_fit();
    timings.graph_sec = now_sec() - t0;
    std::cerr << "[kopeka] Graph (" << timings.graph_sec << "s): "
              << gr_stats.raw_unitigs << " raw unitigs (trans=" << gr_stats.transitive_removed
              << ", tips=" << gr_stats.tips_removed << ", bubbles=" << gr_stats.bubbles_popped
              << ", short=" << gr_stats.short_arcs_removed << ")\n";

    // Stage 4: Polishing & post-polishing filtering
    t0 = now_sec();
    kopeka::polish_and_filter_contigs(
        cfg, in_stats, polish_reads, contigs, gfa_links, pol_stats
    );
    polish_reads.clear(); polish_reads.shrink_to_fit();
    timings.polish_sec = now_sec() - t0;
    std::cerr << "[kopeka] Polish (" << timings.polish_sec << "s, " << pol_stats.rounds
              << " rounds): " << pol_stats.total_alignments << " alns, "
              << pol_stats.subs_corrected << " subs, " << pol_stats.ins_corrected << " ins, "
              << pol_stats.del_corrected << " del; " << contigs.size() << " contigs\n";

    // Stage 5: Small plasmid rescue & circular overhang/tandem trimming
    t0 = now_sec();
    kopeka::rescue_small_plasmids(
        cfg, in_stats, plasmid_reads, contigs, gfa_links, pl_stats
    );
    plasmid_reads.clear(); plasmid_reads.shrink_to_fit();
    timings.plasmid_sec = now_sec() - t0;
    if (cfg.rescue_plasmids) {
        std::cerr << "[kopeka] Plasmid (" << timings.plasmid_sec << "s): "
                  << pl_stats.unmapped_reads << " unmapped -> " << pl_stats.clusters_found
                  << " clusters -> " << pl_stats.plasmids_rescued << " rescued ("
                  << pl_stats.plasmids_circular << " circular), " << pl_stats.tandems_trimmed
                  << " tandems trimmed\n";
    }

    // Stage 6: Reorient circular contigs to dnaA/cdc6/rep/terL/parA on '+' strand
    t0 = now_sec();
    kopeka::rotate_circular_contigs(cfg, contigs, gfa_links, rot_stats);
    timings.rotate_sec = now_sec() - t0;
    if (cfg.rotate_circular && rot_stats.rotated_contigs > 0) {
        std::cerr << "[kopeka] Rotate (" << std::fixed << std::setprecision(2) << timings.rotate_sec
                  << "s): " << rot_stats.rotated_contigs << " circular contigs reoriented\n";
    }

    // Stage 7: Write outputs
    if (!write_outputs(cfg, argc, argv, in_stats, ov_stats, gr_stats, pol_stats, pl_stats, rot_stats, contigs, gfa_links, timings)) {
        return 1;
    }

    const AssemblyStats ast = compute_assembly_stats(contigs);
    std::cerr << "[kopeka] Done in " << timings.total_sec << "s (peak RSS "
              << std::setprecision(1) << timings.peak_rss_mb << " MB): "
              << ast.contigs << " contigs (" << ast.circular_contigs << " circular), "
              << ast.total_bp << " bp, N50=" << ast.n50 << ", depth=" << ast.mean_depth << "x\n";

    return 0;
}
