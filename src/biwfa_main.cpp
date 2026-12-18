/* Standalone pinned BiWFA (WFA2-lib commit f2f535b1) worker binary.
 * Used by `waypoint bench` so BiWFA always runs in its own isolated OS process
 * with identical global end-to-end affine/dual-affine scoring.
 */
#include "fasta.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <iostream>
#include <string>
#include <sys/resource.h>
#include <unistd.h>

extern "C" {
void* make_wfa(int x, int o, int e, int o2, int e2);
int run_wfa(void* obj, const char* a, int n, const char* b, int m, char** data, int* length);
void free_wfa(void* obj);
}

static long peak_kib() {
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

static void print_usage() {
    std::fprintf(stderr,
        "waypoint-biwfa 0.1.0 (WFA2-lib v2.3 commit f2f535b1, global end-to-end BiWFA)\n"
        "Usage:\n"
        "  waypoint-biwfa <A|D>           align one pair from stdin (two lines: A\\nB\\n)\n"
        "  waypoint-biwfa --batch <A|D>   align TSV pairs (id\\tA\\tB or A\\tB) from stdin\n"
        "  waypoint-biwfa --version       print version\n");
}

int main(int argc, char** argv) {
    if (argc == 2 && (std::strcmp(argv[1], "--version") == 0 || std::strcmp(argv[1], "-V") == 0)) {
        std::printf("waypoint-biwfa 0.1.0 (WFA2-lib v2.3 commit f2f535b1)\n");
        return 0;
    }
    if (argc == 2 && (std::strcmp(argv[1], "--help") == 0 || std::strcmp(argv[1], "-h") == 0)) {
        print_usage();
        return 0;
    }

    bool batch = false;
    const char* mode_arg = nullptr;
    if (argc == 2) {
        mode_arg = argv[1];
    } else if (argc == 3 && std::strcmp(argv[1], "--batch") == 0) {
        batch = true;
        mode_arg = argv[2];
    } else {
        print_usage();
        return 2;
    }

    if (std::strcmp(mode_arg, "A") != 0 && std::strcmp(mode_arg, "D") != 0) {
        std::fprintf(stderr, "error: mode must be A (single-affine 4,6,2) or D (dual-affine 4,6,2,24,1)\n");
        return 2;
    }
    const bool dual = (*mode_arg == 'D');

    if (batch) {
        void* wf = dual ? make_wfa(4, 6, 2, 24, 1) : make_wfa(4, 6, 2, 0, 0);
        if (!wf) {
            std::fprintf(stderr, "error: failed to allocate WFA2 aligner\n");
            return 1;
        }
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        std::string line;
        size_t idx = 0;
        while (std::getline(std::cin, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            ++idx;
            std::string id, a, b;
            size_t t1 = line.find('\t');
            if (t1 == std::string::npos) {
                std::fprintf(stderr, "error: line %zu missing tab separator\n", idx);
                free_wfa(wf);
                return 2;
            }
            size_t t2 = line.find('\t', t1 + 1);
            if (t2 == std::string::npos) {
                id = std::to_string(idx);
                a = line.substr(0, t1);
                b = line.substr(t1 + 1);
            } else {
                id = line.substr(0, t1);
                a = line.substr(t1 + 1, t2 - t1 - 1);
                b = line.substr(t2 + 1);
            }
            char* data = nullptr;
            int len = 0;
            int sc = run_wfa(wf, a.data(), static_cast<int>(a.size()), b.data(), static_cast<int>(b.size()), &data, &len);
            if (sc < 0) {
                std::fprintf(stderr, "error: BiWFA failed on %s\n", id.c_str());
                free_wfa(wf);
                return 5;
            }
            std::printf("%s\t%d\n", id.c_str(), sc);
        }
        free_wfa(wf);
        return 0;
    }

    std::string a, b;
    if (!std::getline(std::cin, a) || !std::getline(std::cin, b)) {
        std::fprintf(stderr, "error: expected two newline-delimited sequences on stdin\n");
        return 2;
    }
    if (!a.empty() && a.back() == '\r') a.pop_back();
    if (!b.empty() && b.back() == '\r') b.pop_back();

    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    void* wf = dual ? make_wfa(4, 6, 2, 24, 1) : make_wfa(4, 6, 2, 0, 0);
    if (!wf) {
        std::fprintf(stderr, "error: failed to allocate WFA2 aligner\n");
        return 1;
    }
    char* data = nullptr;
    int len = 0;
    int sc = run_wfa(wf, a.data(), static_cast<int>(a.size()), b.data(), static_cast<int>(b.size()), &data, &len);
    if (sc < 0) {
        free_wfa(wf);
        std::fprintf(stderr, "error: BiWFA alignment failed\n");
        return 5;
    }
    std::string ops(data, static_cast<size_t>(len));
    std::replace(ops.begin(), ops.end(), 'M', '=');
    free_wfa(wf);
    auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - t0).count();
    long pk = peak_kib();

    std::string cerr;
    if (!wp::verify_cigar_ops(a, b, dual, sc, ops, cerr)) {
        std::fprintf(stderr, "error: BiWFA CIGAR verification failed: %s\n", cerr.c_str());
        return 5;
    }

    std::printf("%d\t%lld\t%ld\t%zu\tbiwfa\n", sc, static_cast<long long>(ns), pk, ops.size());
    return 0;
}
