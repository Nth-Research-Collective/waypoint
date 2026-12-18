#pragma once

#include "fasta.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits.h>
#include <signal.h>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/utsname.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif

namespace wp {

struct WorkerResult {
    int score = -1;
    long long ns = 0;
    long peak_kib = -1;
    size_t ops_len = 0;
    std::string route;
};

struct BenchRow {
    std::string id;
    size_t len_a = 0;
    size_t len_b = 0;
    int score_wp = -1;
    int score_bi = -1;
    bool agree = false;
    int reps = 0;
    double wp_med_ms = 0.0;
    double bi_med_ms = 0.0;
    double speedup = 0.0;
    double wp_min_ms = 0.0;
    double wp_max_ms = 0.0;
    double bi_min_ms = 0.0;
    double bi_max_ms = 0.0;
    long wp_peak_kib = 0;
    long bi_peak_kib = 0;
    bool wp_slower = false;
};

inline std::string get_self_exe(const char* argv0) {
#ifdef __linux__
    char buf[PATH_MAX];
    ssize_t n = ::readlink("/proc/self/exe", buf, sizeof(buf) - 1);
    if (n > 0) {
        buf[n] = '\0';
        return std::string(buf);
    }
#elif defined(__APPLE__)
    uint32_t sz = 0;
    _NSGetExecutablePath(nullptr, &sz);
    if (sz > 0) {
        std::string buf(sz, '\0');
        if (_NSGetExecutablePath(buf.data(), &sz) == 0) {
            char realp[PATH_MAX];
            if (::realpath(buf.c_str(), realp)) return std::string(realp);
            return std::string(buf.c_str());
        }
    }
#endif
    return argv0 ? std::string(argv0) : std::string("waypoint");
}

inline bool is_executable_file(const std::string& p) {
    struct stat st {};
    return ::stat(p.c_str(), &st) == 0 && S_ISREG(st.st_mode) && ::access(p.c_str(), X_OK) == 0;
}

inline std::string find_biwfa_binary(const std::string& self_exe, const std::string& explicit_path) {
    if (!explicit_path.empty()) return explicit_path;
    size_t slash = self_exe.find_last_of('/');
    if (slash != std::string::npos) {
        std::string sibling = self_exe.substr(0, slash + 1) + "waypoint-biwfa";
        if (is_executable_file(sibling)) return sibling;
    }
    const char* path_env = std::getenv("PATH");
    if (path_env) {
        std::string path_str(path_env);
        size_t start = 0;
        while (true) {
            size_t colon = path_str.find(':', start);
            std::string dir = (colon == std::string::npos)
                                  ? path_str.substr(start)
                                  : path_str.substr(start, colon - start);
            if (!dir.empty()) {
                std::string cand = dir + "/waypoint-biwfa";
                if (is_executable_file(cand)) return cand;
            }
            if (colon == std::string::npos) break;
            start = colon + 1;
        }
    }
    return "waypoint-biwfa";
}

inline bool write_all(int fd, const char* data, size_t len) {
    size_t off = 0;
    while (off < len) {
        ssize_t n = ::write(fd, data + off, len - off);
        if (n < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        off += static_cast<size_t>(n);
    }
    return true;
}

inline bool run_isolated_worker(
    const std::string& exe,
    const std::vector<std::string>& args,
    const std::string& payload,
    WorkerResult& out,
    std::string& err) {
    int in_pipe[2] = {-1, -1};
    int out_pipe[2] = {-1, -1};
    int err_pipe[2] = {-1, -1};
    if (::pipe(in_pipe) != 0 || ::pipe(out_pipe) != 0 || ::pipe(err_pipe) != 0) {
        err = "pipe() failed";
        return false;
    }

    pid_t pid = ::fork();
    if (pid < 0) {
        err = "fork() failed";
        ::close(in_pipe[0]); ::close(in_pipe[1]);
        ::close(out_pipe[0]); ::close(out_pipe[1]);
        ::close(err_pipe[0]); ::close(err_pipe[1]);
        return false;
    }

    if (pid == 0) {
        ::dup2(in_pipe[0], STDIN_FILENO);
        ::dup2(out_pipe[1], STDOUT_FILENO);
        ::dup2(err_pipe[1], STDERR_FILENO);
        ::close(in_pipe[0]); ::close(in_pipe[1]);
        ::close(out_pipe[0]); ::close(out_pipe[1]);
        ::close(err_pipe[0]); ::close(err_pipe[1]);

        std::vector<char*> argv;
        argv.reserve(args.size() + 2);
        argv.push_back(const_cast<char*>(exe.c_str()));
        for (const auto& a : args) argv.push_back(const_cast<char*>(a.c_str()));
        argv.push_back(nullptr);
        ::execv(exe.c_str(), argv.data());
        std::fprintf(stderr, "execv(%s) failed: %s\n", exe.c_str(), std::strerror(errno));
        ::_exit(127);
    }

    ::close(in_pipe[0]);
    ::close(out_pipe[1]);
    ::close(err_pipe[1]);

    bool wrote = write_all(in_pipe[1], payload.data(), payload.size());
    ::close(in_pipe[1]);

    std::string stdout_buf, stderr_buf;
    char tmp[4096];
    for (;;) {
        ssize_t n = ::read(out_pipe[0], tmp, sizeof(tmp));
        if (n > 0) stdout_buf.append(tmp, static_cast<size_t>(n));
        else if (n == 0) break;
        else if (errno != EINTR) break;
    }
    ::close(out_pipe[0]);

    for (;;) {
        ssize_t n = ::read(err_pipe[0], tmp, sizeof(tmp));
        if (n > 0) stderr_buf.append(tmp, static_cast<size_t>(n));
        else if (n == 0) break;
        else if (errno != EINTR) break;
    }
    ::close(err_pipe[0]);

    int status = 0;
    struct rusage ru {};
    while (::wait4(pid, &status, 0, &ru) < 0 && errno == EINTR) {}

    if (!wrote) {
        err = "failed writing sequence pair to worker '" + exe + "'" +
              (stderr_buf.empty() ? "" : (": " + stderr_buf));
        return false;
    }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        std::ostringstream oss;
        oss << "worker '" << exe << "' failed";
        if (WIFEXITED(status)) oss << " (exit " << WEXITSTATUS(status) << ")";
        else if (WIFSIGNALED(status)) oss << " (signal " << WTERMSIG(status) << ")";
        if (!stderr_buf.empty()) oss << ": " << stderr_buf;
        err = oss.str();
        return false;
    }

    while (!stdout_buf.empty() && (stdout_buf.back() == '\n' || stdout_buf.back() == '\r')) {
        stdout_buf.pop_back();
    }
    std::vector<std::string> fields;
    size_t pos = 0;
    while (true) {
        size_t t = stdout_buf.find('\t', pos);
        if (t == std::string::npos) {
            fields.push_back(stdout_buf.substr(pos));
            break;
        }
        fields.push_back(stdout_buf.substr(pos, t - pos));
        pos = t + 1;
    }
    if (fields.size() < 5) {
        err = "malformed worker output from '" + exe + "': " + stdout_buf;
        return false;
    }

    out.score = std::stoi(fields[0]);
    out.ns = std::stoll(fields[1]);
    long self_kib = std::stol(fields[2]);
    out.ops_len = static_cast<size_t>(std::stoull(fields[3]));
    out.route = fields[4];
#ifdef __APPLE__
    long ru_kib = static_cast<long>((ru.ru_maxrss + 1023) / 1024);
#else
    long ru_kib = static_cast<long>(ru.ru_maxrss);
#endif
    out.peak_kib = std::max(self_kib, ru_kib);
    return true;
}

inline double quantile_sorted(const std::vector<double>& sorted, double q) {
    if (sorted.empty()) return 0.0;
    if (sorted.size() == 1) return sorted[0];
    double pos = q * static_cast<double>(sorted.size() - 1);
    size_t lo = static_cast<size_t>(std::floor(pos));
    size_t hi = static_cast<size_t>(std::ceil(pos));
    double frac = pos - static_cast<double>(lo);
    return sorted[lo] * (1.0 - frac) + sorted[hi] * frac;
}

inline double median_vec(std::vector<double> v) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

inline int run_bench_command(
    const std::string& self_exe,
    const std::string& biwfa_opt,
    const std::vector<InputPair>& pairs,
    bool dual,
    int reps,
    const std::string& csv_path) {
    ::signal(SIGPIPE, SIG_IGN);

    std::string biwfa_exe = find_biwfa_binary(self_exe, biwfa_opt);
    if (!is_executable_file(biwfa_exe)) {
        std::fprintf(stderr,
            "error: cannot find pinned BiWFA helper '%s'. Install with 'make install' or pass --biwfa <path>.\n",
            biwfa_exe.c_str());
        return 2;
    }

    const std::string mode_char = dual ? "D" : "A";
    const std::string model_name = dual ? "dual" : "single";

    std::vector<BenchRow> rows;
    rows.reserve(pairs.size());
    size_t exact_agree = 0;
    size_t mismatches = 0;

    for (const auto& pair : pairs) {
        std::string payload;
        payload.reserve(pair.a.size() + pair.b.size() + 2);
        payload.append(pair.a);
        payload.push_back('\n');
        payload.append(pair.b);
        payload.push_back('\n');

        std::vector<double> wp_ms, bi_ms;
        wp_ms.reserve(static_cast<size_t>(reps));
        bi_ms.reserve(static_cast<size_t>(reps));
        long wp_pk = 0, bi_pk = 0;
        int wp_score = -1, bi_score = -1;

        for (int r = 0; r < reps; ++r) {
            bool wp_first = (r % 2 == 0);
            for (int step = 0; step < 2; ++step) {
                bool run_wp = (step == 0) ? wp_first : !wp_first;
                WorkerResult wr;
                std::string werr;
                bool ok = run_wp
                    ? run_isolated_worker(self_exe, {"--internal-bench-worker", mode_char}, payload, wr, werr)
                    : run_isolated_worker(biwfa_exe, {mode_char}, payload, wr, werr);
                if (!ok) {
                    std::fprintf(stderr, "error on pair '%s': %s\n", pair.id.c_str(), werr.c_str());
                    return 3;
                }
                if (run_wp) {
                    if (wp_score >= 0 && wp_score != wr.score) {
                        std::fprintf(stderr, "error: nondeterministic Waypoint score on '%s': %d vs %d\n",
                                     pair.id.c_str(), wp_score, wr.score);
                        return 3;
                    }
                    wp_score = wr.score;
                    wp_ms.push_back(static_cast<double>(wr.ns) / 1e6);
                    wp_pk = std::max(wp_pk, wr.peak_kib);
                } else {
                    if (bi_score >= 0 && bi_score != wr.score) {
                        std::fprintf(stderr, "error: nondeterministic BiWFA score on '%s': %d vs %d\n",
                                     pair.id.c_str(), bi_score, wr.score);
                        return 3;
                    }
                    bi_score = wr.score;
                    bi_ms.push_back(static_cast<double>(wr.ns) / 1e6);
                    bi_pk = std::max(bi_pk, wr.peak_kib);
                }
            }
        }

        BenchRow row;
        row.id = pair.id;
        row.len_a = pair.a.size();
        row.len_b = pair.b.size();
        row.score_wp = wp_score;
        row.score_bi = bi_score;
        row.agree = (wp_score == bi_score);
        row.reps = reps;
        row.wp_med_ms = median_vec(wp_ms);
        row.bi_med_ms = median_vec(bi_ms);
        row.speedup = (row.wp_med_ms > 0.0) ? (row.bi_med_ms / row.wp_med_ms) : 0.0;
        row.wp_min_ms = *std::min_element(wp_ms.begin(), wp_ms.end());
        row.wp_max_ms = *std::max_element(wp_ms.begin(), wp_ms.end());
        row.bi_min_ms = *std::min_element(bi_ms.begin(), bi_ms.end());
        row.bi_max_ms = *std::max_element(bi_ms.begin(), bi_ms.end());
        row.wp_peak_kib = wp_pk;
        row.bi_peak_kib = bi_pk;
        row.wp_slower = (row.speedup < 1.0);
        if (row.agree) ++exact_agree;
        else ++mismatches;
        rows.push_back(std::move(row));
    }

    // Write CSV
    std::ofstream csv_file;
    std::ostream* csv_out = nullptr;
    bool csv_to_stdout = (csv_path == "-");
    if (csv_to_stdout) {
        csv_out = &std::cout;
    } else {
        csv_file.open(csv_path);
        if (!csv_file) {
            std::fprintf(stderr, "error: cannot open CSV output path '%s'\n", csv_path.c_str());
            return 2;
        }
        csv_out = &csv_file;
    }

    *csv_out << "pair_id,model,len_a,len_b,score_wp,score_biwfa,score_agree,reps,"
             << "wp_median_ms,biwfa_median_ms,speedup_biwfa_over_wp,"
             << "wp_min_ms,wp_max_ms,biwfa_min_ms,biwfa_max_ms,"
             << "wp_peak_kib,biwfa_peak_kib,wp_slower\n";
    *csv_out << std::fixed << std::setprecision(4);
    for (const auto& r : rows) {
        *csv_out << csv_escape(r.id) << ','
                 << model_name << ','
                 << r.len_a << ','
                 << r.len_b << ','
                 << r.score_wp << ','
                 << r.score_bi << ','
                 << (r.agree ? "true" : "false") << ','
                 << r.reps << ','
                 << r.wp_med_ms << ','
                 << r.bi_med_ms << ','
                 << r.speedup << ','
                 << r.wp_min_ms << ','
                 << r.wp_max_ms << ','
                 << r.bi_min_ms << ','
                 << r.bi_max_ms << ','
                 << r.wp_peak_kib << ','
                 << r.bi_peak_kib << ','
                 << (r.wp_slower ? "true" : "false") << '\n';
    }
    if (csv_file.is_open()) csv_file.close();

    // Compute summary statistics
    std::vector<double> wp_meds, bi_meds, speedups, wp_pks, bi_pks;
    std::vector<const BenchRow*> slower_rows;
    size_t pk_higher = 0;
    for (const auto& r : rows) {
        wp_meds.push_back(r.wp_med_ms);
        bi_meds.push_back(r.bi_med_ms);
        speedups.push_back(r.speedup);
        wp_pks.push_back(static_cast<double>(r.wp_peak_kib));
        bi_pks.push_back(static_cast<double>(r.bi_peak_kib));
        if (r.wp_slower) slower_rows.push_back(&r);
        if (r.wp_peak_kib > r.bi_peak_kib) ++pk_higher;
    }
    std::sort(wp_meds.begin(), wp_meds.end());
    std::sort(bi_meds.begin(), bi_meds.end());
    std::sort(speedups.begin(), speedups.end());
    std::sort(wp_pks.begin(), wp_pks.end());
    std::sort(bi_pks.begin(), bi_pks.end());
    std::sort(slower_rows.begin(), slower_rows.end(),
              [](const BenchRow* a, const BenchRow* b) { return a->speedup < b->speedup; });

    struct utsname uts {};
    ::uname(&uts);

    std::ostream& sum = csv_to_stdout ? std::cerr : std::cout;
    sum << std::fixed;
    sum << "=== Waypoint v0.1.0 Benchmark Summary ===\n";
    sum << "Platform:        " << uts.sysname << " " << uts.machine << "\n";
    sum << "Baseline:        BiWFA (WFA2-lib v2.3 commit f2f535b1, ultralow, isolated process)\n";
    sum << "Scoring:         " << (dual ? "dual-affine (x=4,o=6,e=2,o2=24,e2=1)" : "single-affine (x=4,o=6,e=2)")
        << ", ends=global\n";
    sum << "Pairs / Reps:    " << rows.size() << " pairs, " << reps << " interleaved reps per tool\n";
    if (!csv_to_stdout) sum << "CSV output:      " << csv_path << "\n";
    sum << "Score agreement: " << exact_agree << "/" << rows.size()
        << " exact (" << mismatches << " mismatches)\n";
    sum << std::setprecision(3);
    sum << "Median runtime:  Waypoint " << quantile_sorted(wp_meds, 0.50) << " ms"
        << " | BiWFA " << quantile_sorted(bi_meds, 0.50) << " ms"
        << " | Median speedup (BiWFA/WP): " << std::setprecision(2) << quantile_sorted(speedups, 0.50) << "x\n";
    sum << std::setprecision(3);
    sum << "Slow cases:      Waypoint p95 " << quantile_sorted(wp_meds, 0.95) << " ms"
        << " | Waypoint max " << wp_meds.back() << " ms"
        << " | Min speedup: " << std::setprecision(2) << speedups.front() << "x"
        << " | Waypoint slower pairs: " << slower_rows.size() << "/" << rows.size() << "\n";
    sum << std::setprecision(1);
    sum << "Peak RSS (med):  Waypoint " << quantile_sorted(wp_pks, 0.50) << " KiB ("
        << (quantile_sorted(wp_pks, 0.50) / 1024.0) << " MiB)"
        << " | BiWFA " << quantile_sorted(bi_pks, 0.50) << " KiB ("
        << (quantile_sorted(bi_pks, 0.50) / 1024.0) << " MiB)\n";
    sum << "Peak RSS (max):  Waypoint " << wp_pks.back() << " KiB ("
        << (wp_pks.back() / 1024.0) << " MiB)"
        << " | BiWFA " << bi_pks.back() << " KiB ("
        << (bi_pks.back() / 1024.0) << " MiB)"
        << " | WP > BiWFA: " << pk_higher << "/" << rows.size() << "\n";

    if (!slower_rows.empty()) {
        sum << "Pairs where Waypoint is slower than BiWFA:\n";
        for (const BenchRow* r : slower_rows) {
            sum << "  - " << r->id << " (" << r->len_a << "/" << r->len_b << " bp): "
                << std::setprecision(3) << "WP=" << r->wp_med_ms << " ms, BiWFA=" << r->bi_med_ms << " ms ("
                << std::setprecision(2) << r->speedup << "x), peak="
                << r->wp_peak_kib << "/" << r->bi_peak_kib << " KiB\n";
        }
    }

    if (mismatches > 0) {
        std::fprintf(stderr, "error: %zu score mismatches detected between Waypoint and BiWFA\n", mismatches);
        return 3;
    }
    return 0;
}

}  // namespace wp
