/* Waypoint v0.1.0 CLI wrapping the frozen Revision 17 exact aligner.
 * Algorithm headers in core/ are untouched Rev17 sources.
 */
#include "../core/dispatcher.hpp"
#include "bench.hpp"
#include "cpu_guard.h"
#include "fasta.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <string>
#include <sys/resource.h>
#include <unistd.h>
#include <vector>

namespace {

constexpr const char* WP_VERSION = "0.1.0";
constexpr const char* WP_WFA2_COMMIT = "f2f535b1";

long self_peak_kib() {
#ifdef __linux__
    char buf[4096];
    int fd = ::open("/proc/self/status", O_RDONLY);
    if (fd < 0) return -1;
    ssize_t n = ::read(fd, buf, sizeof(buf) - 1);
    ::close(fd);
    if (n <= 0) return -1;
    buf[n] = '\0';
    char* p = std::strstr(buf, "VmHWM:");
    return p ? std::strtol(p + 6, nullptr, 10) : -1;
#else
    struct rusage r {};
    if (::getrusage(RUSAGE_SELF, &r) != 0) return -1;
#ifdef __APPLE__
    return static_cast<long>((r.ru_maxrss + 1023) / 1024);
#else
    return static_cast<long>(r.ru_maxrss);
#endif
#endif
}

struct ScoringConfig {
    bool explicit_mode = false;
    bool dual = false;
    bool set_x = false, set_o = false, set_e = false, set_o2 = false, set_e2 = false;
    int x = 4;
    int o = 6;
    int e = 2;
    int o2 = 0;
    int e2 = 0;
    std::string ends = "global";
};

bool parse_int_arg(const char* val, int& out) {
    if (!val || *val == '\0') return false;
    char* end = nullptr;
    long v = std::strtol(val, &end, 10);
    if (*end != '\0' || v < 0 || v > 1000000) return false;
    out = static_cast<int>(v);
    return true;
}

bool validate_scoring(ScoringConfig& cfg, std::string& err) {
    std::string ends_lo = cfg.ends;
    for (char& c : ends_lo) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (ends_lo != "global" && ends_lo != "end-to-end") {
        err = "unsupported end condition '" + cfg.ends +
              "'; waypoint v0.1.0 supports global (end-to-end) alignment only";
        return false;
    }

    if (!cfg.explicit_mode && (cfg.set_o2 || cfg.set_e2)) {
        if (cfg.o2 != 0 || cfg.e2 != 0) cfg.dual = true;
    }
    if (cfg.dual) {
        if (!cfg.set_o2) cfg.o2 = 24;
        if (!cfg.set_e2) cfg.e2 = 1;
        if (cfg.x != 4 || cfg.o != 6 || cfg.e != 2 || cfg.o2 != 24 || cfg.e2 != 1) {
            std::ostringstream oss;
            oss << "waypoint v0.1.0 freezes Rev17 dual-affine penalties at x=4,o=6,e=2,o2=24,e2=1; got "
                << "x=" << cfg.x << ",o=" << cfg.o << ",e=" << cfg.e
                << ",o2=" << cfg.o2 << ",e2=" << cfg.e2;
            err = oss.str();
            return false;
        }
    } else {
        if (cfg.x != 4 || cfg.o != 6 || cfg.e != 2 || cfg.o2 != 0 || cfg.e2 != 0) {
            std::ostringstream oss;
            oss << "waypoint v0.1.0 freezes Rev17 single-affine penalties at x=4,o=6,e=2 "
                << "(or dual-affine x=4,o=6,e=2,o2=24,e2=1 with --dual); got "
                << "x=" << cfg.x << ",o=" << cfg.o << ",e=" << cfg.e
                << ",o2=" << cfg.o2 << ",e2=" << cfg.e2;
            err = oss.str();
            return false;
        }
    }
    return true;
}

void print_top_help() {
    std::printf(
        "waypoint %s (Rev17 frozen; pinned WFA2-lib %s)\n"
        "Exact global (end-to-end) single-affine and dual-affine pairwise DNA aligner.\n\n"
        "Usage:\n"
        "  waypoint align [options] <a.fa> <b.fa>\n"
        "  waypoint align [options] --batch <pairs.tsv|->\n"
        "  waypoint bench [options] <a.fa> <b.fa>\n"
        "  waypoint bench [options] --tsv <pairs.tsv>\n"
        "  waypoint --version | --help\n\n"
        "End conditions:\n"
        "  Global (end-to-end) only in v0.1.0. Semi-global, local, infix, and extension\n"
        "  modes are not supported and are rejected with exit code 2.\n\n"
        "Scoring models (frozen Rev17 exact penalties):\n"
        "  Single-affine (default): x=4, o=6, e=2\n"
        "  Dual-affine (--dual):    x=4, o=6, e=2, o2=24, e2=1\n\n"
        "Input rules:\n"
        "  - FASTA files must start with a '>' header. Lowercase acgtn is normalized to ACGTN.\n"
        "  - 'N' is treated as a literal base matching WFA2 (N==N costs 0, N!=ACGT costs 4).\n"
        "  - Other IUPAC codes (R,Y,S,W,K,M,B,D,H,V,U), gap symbols, and >1,000,000 bp are rejected.\n"
        "  - 'waypoint align' requires exactly 1 record per FASTA; 'waypoint bench' supports paired\n"
        "    multi-record FASTA files or a TSV of pairs.\n\n"
        "CIGAR convention (extended CIGAR):\n"
        "  '=' match, 'X' mismatch, 'D' consumes sequence A, 'I' consumes sequence B.\n\n"
        "Run 'waypoint align --help' or 'waypoint bench --help' for subcommand options.\n",
        WP_VERSION, WP_WFA2_COMMIT);
}

void print_align_help() {
    std::printf(
        "Usage: waypoint align [options] <a.fa> <b.fa>\n"
        "       waypoint align [options] --batch <pairs.tsv|->\n\n"
        "Align two single-record FASTA DNA sequences exactly (global end-to-end only).\n\n"
        "Options:\n"
        "  --mode <single|dual>   Scoring model (default: single)\n"
        "  --dual                 Use dual gap-affine scoring (x=4,o=6,e=2,o2=24,e2=1)\n"
        "  -x, --mismatch <int>   Mismatch penalty (default: 4; must be 4 in v0.1.0)\n"
        "  -o, --gap-open <int>   Gap open penalty (default: 6; must be 6 in v0.1.0)\n"
        "  -e, --gap-extend <int> Gap extend penalty (default: 2; must be 2 in v0.1.0)\n"
        "  --o2, --gap-open2 <n>  Second gap open penalty (24 selects dual-affine)\n"
        "  --e2, --gap-extend2 <n> Second gap extend penalty (1 selects dual-affine)\n"
        "  --ends <global>        End condition (global / end-to-end only in v0.1.0)\n"
        "  --json                 Emit JSON output instead of tab-separated text\n"
        "  --batch <tsv|->        Align TSV pairs (id\\tA\\tB or A\\tB) and print id\\tscore\\tcigar\n"
        "  -h, --help             Show this help\n");
}

void print_bench_help() {
    std::printf(
        "Usage: waypoint bench [options] <a.fa> <b.fa>\n"
        "       waypoint bench [options] --tsv <pairs.tsv>\n\n"
        "Benchmark Waypoint against pinned BiWFA (WFA2-lib commit %s), running each tool\n"
        "in its own isolated OS process with identical global end-to-end scoring.\n\n"
        "Options:\n"
        "  --tsv <file>           TSV of pairs (id\\tseq_a\\tseq_b, seq_a\\tseq_b, or FASTA paths)\n"
        "  --out <results.csv>    CSV output path (default: waypoint-bench.csv; '-' for stdout)\n"
        "  --reps <int>           Interleaved repetitions per pair and tool (default: 5)\n"
        "  --biwfa <path>         Explicit path to waypoint-biwfa helper binary\n"
        "  --mode <single|dual>   Scoring model (default: single)\n"
        "  --dual                 Use dual gap-affine scoring (x=4,o=6,e=2,o2=24,e2=1)\n"
        "  -x/-o/-e/--o2/--e2     Penalty flags (must match frozen Rev17 single or dual tuple)\n"
        "  --ends <global>        End condition (global / end-to-end only in v0.1.0)\n"
        "  -h, --help             Show this help\n",
        WP_WFA2_COMMIT);
}

bool parse_common_scoring_flag(int& i, int argc, char** argv, ScoringConfig& cfg, std::string& err) {
    const char* arg = argv[i];
    auto need_val = [&](const char*& val) -> bool {
        if (i + 1 >= argc) {
            err = std::string("missing value for option '") + arg + "'";
            return false;
        }
        val = argv[++i];
        return true;
    };

    if (std::strcmp(arg, "--dual") == 0) {
        cfg.explicit_mode = true;
        cfg.dual = true;
        return true;
    }
    if (std::strcmp(arg, "--mode") == 0) {
        const char* v = nullptr;
        if (!need_val(v)) return false;
        cfg.explicit_mode = true;
        if (std::strcmp(v, "single") == 0) cfg.dual = false;
        else if (std::strcmp(v, "dual") == 0) cfg.dual = true;
        else {
            err = std::string("invalid --mode '") + v + "' (expected 'single' or 'dual')";
            return false;
        }
        return true;
    }
    if (std::strcmp(arg, "-x") == 0 || std::strcmp(arg, "--mismatch") == 0) {
        const char* v = nullptr;
        if (!need_val(v) || !parse_int_arg(v, cfg.x)) {
            if (err.empty()) err = std::string("invalid integer for ") + arg;
            return false;
        }
        cfg.set_x = true;
        return true;
    }
    if (std::strcmp(arg, "-o") == 0 || std::strcmp(arg, "--gap-open") == 0) {
        const char* v = nullptr;
        if (!need_val(v) || !parse_int_arg(v, cfg.o)) {
            if (err.empty()) err = std::string("invalid integer for ") + arg;
            return false;
        }
        cfg.set_o = true;
        return true;
    }
    if (std::strcmp(arg, "-e") == 0 || std::strcmp(arg, "--gap-extend") == 0) {
        const char* v = nullptr;
        if (!need_val(v) || !parse_int_arg(v, cfg.e)) {
            if (err.empty()) err = std::string("invalid integer for ") + arg;
            return false;
        }
        cfg.set_e = true;
        return true;
    }
    if (std::strcmp(arg, "--o2") == 0 || std::strcmp(arg, "--gap-open2") == 0) {
        const char* v = nullptr;
        if (!need_val(v) || !parse_int_arg(v, cfg.o2)) {
            if (err.empty()) err = std::string("invalid integer for ") + arg;
            return false;
        }
        cfg.set_o2 = true;
        return true;
    }
    if (std::strcmp(arg, "--e2") == 0 || std::strcmp(arg, "--gap-extend2") == 0) {
        const char* v = nullptr;
        if (!need_val(v) || !parse_int_arg(v, cfg.e2)) {
            if (err.empty()) err = std::string("invalid integer for ") + arg;
            return false;
        }
        cfg.set_e2 = true;
        return true;
    }
    if (std::strcmp(arg, "--ends") == 0) {
        const char* v = nullptr;
        if (!need_val(v)) return false;
        cfg.ends = v;
        return true;
    }
    if (std::strcmp(arg, "--local") == 0 || std::strcmp(arg, "--semi-global") == 0 ||
        std::strcmp(arg, "--semiglobal") == 0 || std::strcmp(arg, "--infix") == 0 ||
        std::strcmp(arg, "--extension") == 0 || std::strcmp(arg, "--free-ends") == 0) {
        cfg.ends = arg + 2;
        return true;
    }
    return false;
}

int run_internal_bench_worker(int argc, char** argv) {
    if (argc != 3 || (std::strcmp(argv[2], "A") != 0 && std::strcmp(argv[2], "D") != 0)) {
        std::fprintf(stderr, "error: internal bench worker requires A or D\n");
        return 2;
    }
    const bool dual = (*argv[2] == 'D');
    std::string a, b;
    if (!std::getline(std::cin, a) || !std::getline(std::cin, b)) {
        std::fprintf(stderr, "error: internal bench worker expected two lines on stdin\n");
        return 2;
    }
    if (!a.empty() && a.back() == '\r') a.pop_back();
    if (!b.empty() && b.back() == '\r') b.pop_back();

    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    Profile prof{};
    Costs costs = dual ? Costs{4, 6, 2, 24, 1} : Costs{4, 6, 2, 0, 0};
    Result r = dispatch(a, b, costs, prof);
    auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - t0).count();
    long pk = self_peak_kib();

    std::string cerr;
    if (!wp::verify_cigar_ops(a, b, dual, r.score, r.ops, cerr)) {
        std::fprintf(stderr, "error: Waypoint CIGAR verification failed: %s\n", cerr.c_str());
        return 5;
    }

    std::printf("%d\t%lld\t%ld\t%zu\t%s\n",
                r.score, static_cast<long long>(ns), pk, r.ops.size(), prof.method);
    return 0;
}

int run_align_batch(const std::string& batch_path, const ScoringConfig& cfg) {
    std::ifstream file_in;
    std::istream* in = nullptr;
    if (batch_path == "-") {
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        in = &std::cin;
    } else {
        file_in.open(batch_path, std::ios::binary);
        if (!file_in) {
            std::fprintf(stderr, "error: cannot open batch TSV '%s'\n", batch_path.c_str());
            return 2;
        }
        in = &file_in;
    }

    Costs costs = cfg.dual ? Costs{4, 6, 2, 24, 1} : Costs{4, 6, 2, 0, 0};
    std::string line;
    size_t line_no = 0;
    while (std::getline(*in, line)) {
        ++line_no;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;

        size_t t1 = line.find('\t');
        if (t1 == std::string::npos) {
            std::fprintf(stderr, "error: batch line %zu missing tab separator\n", line_no);
            return 2;
        }
        size_t t2 = line.find('\t', t1 + 1);
        std::string id, raw_a, raw_b;
        if (t2 == std::string::npos) {
            id = std::to_string(line_no);
            raw_a = line.substr(0, t1);
            raw_b = line.substr(t1 + 1);
        } else {
            id = line.substr(0, t1);
            raw_a = line.substr(t1 + 1, t2 - t1 - 1);
            raw_b = line.substr(t2 + 1);
        }

        std::string a, b, err;
        if (!wp::normalize_and_validate_seq(raw_a, a, "batch:" + std::to_string(line_no) + " A", err) ||
            !wp::normalize_and_validate_seq(raw_b, b, "batch:" + std::to_string(line_no) + " B", err)) {
            std::fprintf(stderr, "error: %s\n", err.c_str());
            return 2;
        }

        Profile prof{};
        Result r = dispatch(a, b, costs, prof);
        std::string cigar = wp::rle_cigar(r.ops);
        std::printf("%s\t%d\t%s\n", id.c_str(), r.score, cigar.c_str());
    }
    return 0;
}

int cmd_align(int argc, char** argv) {
    ScoringConfig cfg;
    bool json_out = false;
    std::string batch_path;
    std::vector<std::string> pos;

    for (int i = 2; i < argc; ++i) {
        const char* arg = argv[i];
        if (std::strcmp(arg, "-h") == 0 || std::strcmp(arg, "--help") == 0) {
            print_align_help();
            return 0;
        }
        if (std::strcmp(arg, "--json") == 0) {
            json_out = true;
            continue;
        }
        if (std::strcmp(arg, "--batch") == 0) {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "error: missing value for --batch\n");
                return 2;
            }
            batch_path = argv[++i];
            continue;
        }
        std::string ferr;
        if (parse_common_scoring_flag(i, argc, argv, cfg, ferr)) continue;
        if (!ferr.empty()) {
            std::fprintf(stderr, "error: %s\n", ferr.c_str());
            return 2;
        }
        if (arg[0] == '-' && arg[1] != '\0') {
            std::fprintf(stderr, "error: unknown option '%s' for 'waypoint align'\n", arg);
            return 2;
        }
        pos.emplace_back(arg);
    }

    std::string serr;
    if (!validate_scoring(cfg, serr)) {
        std::fprintf(stderr, "error: %s\n", serr.c_str());
        return 2;
    }

    if (!batch_path.empty()) {
        if (!pos.empty() || json_out) {
            std::fprintf(stderr, "error: --batch cannot be combined with positional FASTA arguments or --json\n");
            return 2;
        }
        return run_align_batch(batch_path, cfg);
    }

    if (pos.size() != 2) {
        std::fprintf(stderr, "error: 'waypoint align' requires exactly two FASTA files: <a.fa> <b.fa>\n");
        return 2;
    }

    std::vector<wp::FastaRecord> ra, rb;
    std::string err;
    if (!wp::parse_fasta_file(pos[0], ra, err) || !wp::parse_fasta_file(pos[1], rb, err)) {
        std::fprintf(stderr, "error: %s\n", err.c_str());
        return 2;
    }
    if (ra.size() != 1) {
        std::fprintf(stderr,
            "error: %s contains %zu FASTA records; 'waypoint align' requires exactly 1 record per file "
            "(use 'waypoint bench' for paired multi-record FASTA files)\n",
            pos[0].c_str(), ra.size());
        return 2;
    }
    if (rb.size() != 1) {
        std::fprintf(stderr,
            "error: %s contains %zu FASTA records; 'waypoint align' requires exactly 1 record per file "
            "(use 'waypoint bench' for paired multi-record FASTA files)\n",
            pos[1].c_str(), rb.size());
        return 2;
    }

    Costs costs = cfg.dual ? Costs{4, 6, 2, 24, 1} : Costs{4, 6, 2, 0, 0};
    Profile prof{};
    Result res = dispatch(ra[0].seq, rb[0].seq, costs, prof);
    std::string cigar = wp::rle_cigar(res.ops);

    if (json_out) {
        std::cout << "{\"version\":\"" << WP_VERSION << "\""
                  << ",\"model\":\"" << (cfg.dual ? "dual" : "single") << "\""
                  << ",\"ends\":\"global\""
                  << ",\"penalties\":{\"x\":" << cfg.x << ",\"o\":" << cfg.o << ",\"e\":" << cfg.e;
        if (cfg.dual) std::cout << ",\"o2\":" << cfg.o2 << ",\"e2\":" << cfg.e2;
        std::cout << "},\"query\":{\"name\":\"" << wp::json_escape(ra[0].name)
                  << "\",\"length\":" << ra[0].seq.size() << "}"
                  << ",\"target\":{\"name\":\"" << wp::json_escape(rb[0].name)
                  << "\",\"length\":" << rb[0].seq.size() << "}"
                  << ",\"score\":" << res.score
                  << ",\"cigar\":\"" << cigar << "\"}\n";
    } else {
        std::cout << "query\t" << ra[0].name << '\n'
                  << "target\t" << rb[0].name << '\n'
                  << "query_len\t" << ra[0].seq.size() << '\n'
                  << "target_len\t" << rb[0].seq.size() << '\n'
                  << "model\t" << (cfg.dual ? "dual" : "single") << '\n'
                  << "ends\tglobal\n"
                  << "score\t" << res.score << '\n'
                  << "cigar\t" << cigar << '\n';
    }
    return 0;
}

int cmd_bench(int argc, char** argv) {
    ScoringConfig cfg;
    std::string tsv_path;
    std::string csv_path = "waypoint-bench.csv";
    std::string biwfa_path;
    int reps = 5;
    std::vector<std::string> pos;

    for (int i = 2; i < argc; ++i) {
        const char* arg = argv[i];
        if (std::strcmp(arg, "-h") == 0 || std::strcmp(arg, "--help") == 0) {
            print_bench_help();
            return 0;
        }
        if (std::strcmp(arg, "--tsv") == 0) {
            if (i + 1 >= argc) { std::fprintf(stderr, "error: missing value for --tsv\n"); return 2; }
            tsv_path = argv[++i];
            continue;
        }
        if (std::strcmp(arg, "--out") == 0 || std::strcmp(arg, "--csv") == 0) {
            if (i + 1 >= argc) { std::fprintf(stderr, "error: missing value for %s\n", arg); return 2; }
            csv_path = argv[++i];
            continue;
        }
        if (std::strcmp(arg, "--biwfa") == 0) {
            if (i + 1 >= argc) { std::fprintf(stderr, "error: missing value for --biwfa\n"); return 2; }
            biwfa_path = argv[++i];
            continue;
        }
        if (std::strcmp(arg, "--reps") == 0) {
            if (i + 1 >= argc || !parse_int_arg(argv[++i], reps) || reps < 1) {
                std::fprintf(stderr, "error: --reps must be a positive integer\n");
                return 2;
            }
            continue;
        }
        std::string ferr;
        if (parse_common_scoring_flag(i, argc, argv, cfg, ferr)) continue;
        if (!ferr.empty()) {
            std::fprintf(stderr, "error: %s\n", ferr.c_str());
            return 2;
        }
        if (arg[0] == '-' && arg[1] != '\0') {
            std::fprintf(stderr, "error: unknown option '%s' for 'waypoint bench'\n", arg);
            return 2;
        }
        pos.emplace_back(arg);
    }

    std::string serr;
    if (!validate_scoring(cfg, serr)) {
        std::fprintf(stderr, "error: %s\n", serr.c_str());
        return 2;
    }

    std::vector<wp::InputPair> pairs;
    std::string err;
    if (!tsv_path.empty()) {
        if (!pos.empty()) {
            std::fprintf(stderr, "error: pass either --tsv <pairs.tsv> or <a.fa> <b.fa>, not both\n");
            return 2;
        }
        if (!wp::parse_tsv_pairs(tsv_path, pairs, err)) {
            std::fprintf(stderr, "error: %s\n", err.c_str());
            return 2;
        }
    } else {
        if (pos.size() != 2) {
            std::fprintf(stderr, "error: 'waypoint bench' requires <a.fa> <b.fa> or --tsv <pairs.tsv>\n");
            return 2;
        }
        std::vector<wp::FastaRecord> ra, rb;
        if (!wp::parse_fasta_file(pos[0], ra, err) || !wp::parse_fasta_file(pos[1], rb, err)) {
            std::fprintf(stderr, "error: %s\n", err.c_str());
            return 2;
        }
        if (ra.size() != rb.size()) {
            std::fprintf(stderr,
                "error: FASTA record count mismatch (%s has %zu, %s has %zu)\n",
                pos[0].c_str(), ra.size(), pos[1].c_str(), rb.size());
            return 2;
        }
        pairs.reserve(ra.size());
        for (size_t k = 0; k < ra.size(); ++k) {
            std::string pid = (ra[k].name == rb[k].name) ? ra[k].name : (ra[k].name + "_vs_" + rb[k].name);
            pairs.push_back({pid, std::move(ra[k].seq), std::move(rb[k].seq)});
        }
    }

    std::string self_exe = wp::get_self_exe(argv[0]);
    return wp::run_bench_command(self_exe, biwfa_path, pairs, cfg.dual, reps, csv_path);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        print_top_help();
        return 2;
    }
    const char* cmd = argv[1];
    if (std::strcmp(cmd, "-h") == 0 || std::strcmp(cmd, "--help") == 0) {
        print_top_help();
        return 0;
    }
    if (std::strcmp(cmd, "-V") == 0 || std::strcmp(cmd, "--version") == 0) {
        std::printf("waypoint %s (Rev17 frozen; WFA2-lib v2.3 commit %s)\n", WP_VERSION, WP_WFA2_COMMIT);
        return 0;
    }
    if (std::strcmp(cmd, "--internal-bench-worker") == 0) {
        return run_internal_bench_worker(argc, argv);
    }
    if (std::strcmp(cmd, "align") == 0) {
        return cmd_align(argc, argv);
    }
    if (std::strcmp(cmd, "bench") == 0) {
        return cmd_bench(argc, argv);
    }
    std::fprintf(stderr, "error: unknown subcommand '%s' (expected 'align' or 'bench'; see 'waypoint --help')\n", cmd);
    return 2;
}
