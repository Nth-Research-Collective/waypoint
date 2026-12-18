/* 100,000-pair exactness fuzzer driving the INSTALLED `waypoint` and `waypoint-biwfa`
 * binaries over pipes (in chunks to avoid pipe deadlock).
 * Verifies exact score equality against pinned BiWFA AND full RLE CIGAR replay
 * on every single pair across single-affine and dual-affine scoring.
 */
#include "fasta.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <errno.h>
#include <fcntl.h>
#include <mutex>
#include <random>
#include <signal.h>
#include <sstream>
#include <string>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <vector>

namespace {

bool replay_rle_cigar(
    const std::string& a,
    const std::string& b,
    bool dual,
    int claimed_score,
    const std::string& rle,
    std::string& err) {
    size_t i = 0, j = 0, p = 0;
    long long score = 0;
    while (p < rle.size()) {
        size_t q = p;
        while (q < rle.size() && rle[q] >= '0' && rle[q] <= '9') ++q;
        if (q == p || q >= rle.size()) {
            err = "malformed RLE CIGAR: " + rle;
            return false;
        }
        size_t len = static_cast<size_t>(std::stoull(rle.substr(p, q - p)));
        char op = rle[q];
        p = q + 1;
        if (op == '=') {
            if (i + len > a.size() || j + len > b.size()) { err = "'=' out of bounds"; return false; }
            if (std::memcmp(a.data() + i, b.data() + j, len) != 0) { err = "'=' mismatch"; return false; }
            i += len; j += len;
        } else if (op == 'X') {
            if (i + len > a.size() || j + len > b.size()) { err = "'X' out of bounds"; return false; }
            for (size_t t = 0; t < len; ++t) {
                if (a[i + t] == b[j + t]) { err = "'X' on equal bases"; return false; }
            }
            score += 4LL * static_cast<long long>(len);
            i += len; j += len;
        } else if (op == 'D') {
            if (i + len > a.size()) { err = "'D' out of bounds"; return false; }
            score += dual ? std::min(6LL + 2LL * static_cast<long long>(len), 24LL + static_cast<long long>(len))
                          : (6LL + 2LL * static_cast<long long>(len));
            i += len;
        } else if (op == 'I') {
            if (j + len > b.size()) { err = "'I' out of bounds"; return false; }
            score += dual ? std::min(6LL + 2LL * static_cast<long long>(len), 24LL + static_cast<long long>(len))
                          : (6LL + 2LL * static_cast<long long>(len));
            j += len;
        } else {
            err = std::string("bad CIGAR op: ") + op;
            return false;
        }
    }
    if (i != a.size() || j != b.size()) { err = "CIGAR does not span full global pair"; return false; }
    if (score != static_cast<long long>(claimed_score)) {
        err = "CIGAR score " + std::to_string(score) + " != " + std::to_string(claimed_score);
        return false;
    }
    return true;
}

std::mutex g_fork_mu;

void set_cloexec(int fd) {
    int flags = ::fcntl(fd, F_GETFD);
    if (flags >= 0) ::fcntl(fd, F_SETFD, flags | FD_CLOEXEC);
}

bool run_pipe_batch(
    const std::string& exe,
    const std::vector<std::string>& args,
    const std::string& stdin_data,
    std::string& stdout_data,
    std::string& err) {
    int in_p[2], out_p[2], err_p[2];
    pid_t pid = -1;
    {
        std::lock_guard<std::mutex> lk(g_fork_mu);
        if (::pipe(in_p) != 0 || ::pipe(out_p) != 0 || ::pipe(err_p) != 0) {
            err = "pipe failed";
            return false;
        }
        set_cloexec(in_p[0]); set_cloexec(in_p[1]);
        set_cloexec(out_p[0]); set_cloexec(out_p[1]);
        set_cloexec(err_p[0]); set_cloexec(err_p[1]);

        pid = ::fork();
        if (pid < 0) {
            ::close(in_p[0]); ::close(in_p[1]);
            ::close(out_p[0]); ::close(out_p[1]);
            ::close(err_p[0]); ::close(err_p[1]);
            err = "fork failed";
            return false;
        }
        if (pid == 0) {
            ::dup2(in_p[0], STDIN_FILENO);
            ::dup2(out_p[1], STDOUT_FILENO);
            ::dup2(err_p[1], STDERR_FILENO);
            std::vector<char*> argv;
            argv.push_back(const_cast<char*>(exe.c_str()));
            for (const auto& a : args) argv.push_back(const_cast<char*>(a.c_str()));
            argv.push_back(nullptr);
            ::execvp(exe.c_str(), argv.data());
            ::_exit(127);
        }
        ::close(in_p[0]);
        ::close(out_p[1]);
        ::close(err_p[1]);
    }

    // Write in a separate thread so stdout/stderr reading cannot deadlock on pipe buffers
    bool write_ok = true;
    std::thread writer([&]() {
        size_t off = 0;
        while (off < stdin_data.size()) {
            ssize_t n = ::write(in_p[1], stdin_data.data() + off, stdin_data.size() - off);
            if (n < 0) {
                if (errno == EINTR) continue;
                write_ok = false;
                break;
            }
            off += static_cast<size_t>(n);
        }
        ::close(in_p[1]);
    });

    stdout_data.clear();
    std::string stderr_data;
    char buf[8192];
    for (;;) {
        ssize_t n = ::read(out_p[0], buf, sizeof(buf));
        if (n > 0) stdout_data.append(buf, static_cast<size_t>(n));
        else if (n == 0) break;
        else if (errno != EINTR) break;
    }
    ::close(out_p[0]);
    for (;;) {
        ssize_t n = ::read(err_p[0], buf, sizeof(buf));
        if (n > 0) stderr_data.append(buf, static_cast<size_t>(n));
        else if (n == 0) break;
        else if (errno != EINTR) break;
    }
    ::close(err_p[0]);
    writer.join();

    int status = 0;
    while (::waitpid(pid, &status, 0) < 0 && errno == EINTR) {}
    if (!write_ok || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        err = "child '" + exe + "' failed (status=" + std::to_string(status) + "): " + stderr_data;
        return false;
    }
    return true;
}

std::string rand_dna(std::mt19937_64& rng, int len, bool with_n) {
    static const char* A4 = "ACGT";
    static const char* A5 = "ACGTN";
    const char* alpha = with_n ? A5 : A4;
    int mod = with_n ? 5 : 4;
    std::string s(static_cast<size_t>(len), 'A');
    for (int i = 0; i < len; ++i) s[static_cast<size_t>(i)] = alpha[rng() % mod];
    return s;
}

std::string mutate_dna(std::mt19937_64& rng, const std::string& a, double div, bool with_n) {
    static const char* A4 = "ACGT";
    static const char* A5 = "ACGTN";
    const char* alpha = with_n ? A5 : A4;
    int mod = with_n ? 5 : 4;
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::string b;
    b.reserve(a.size() + 32);
    size_t i = 0;
    while (i < a.size()) {
        double u = U(rng);
        if (u < div * 0.55) {
            char c = alpha[rng() % mod];
            if (c == a[i]) c = alpha[(rng() + 1) % mod];
            b.push_back(c);
            ++i;
        } else if (u < div * 0.78) {
            size_t g = 1 + (rng() % 20);
            if (rng() % 5 != 0) g = 1 + (rng() % 3);
            i += std::min(g, a.size() - i);
        } else if (u < div) {
            size_t g = 1 + (rng() % 20);
            if (rng() % 5 != 0) g = 1 + (rng() % 3);
            for (size_t t = 0; t < g; ++t) b.push_back(alpha[rng() % mod]);
        } else {
            b.push_back(a[i++]);
        }
    }
    return b;
}

void gen_pair(std::mt19937_64& rng, int idx, std::string& a, std::string& b) {
    int fam = idx % 10;
    bool with_n = (fam == 8);
    if (fam == 0) {
        // Short exact/near-exact including empty and 1-bp edge cases
        int n = static_cast<int>(rng() % 32);
        a = rand_dna(rng, n, false);
        b = mutate_dna(rng, a, 0.08, false);
    } else if (fam == 1) {
        // Low-div medium (micro/nano/wide/cuts)
        int n = 40 + static_cast<int>(rng() % 220);
        a = rand_dna(rng, n, false);
        b = mutate_dna(rng, a, 0.03, false);
    } else if (fam == 2) {
        // Higher divergence (sweep/wide/bi)
        int n = 30 + static_cast<int>(rng() % 130);
        a = rand_dna(rng, n, false);
        b = mutate_dna(rng, a, 0.16, false);
    } else if (fam == 3) {
        // Opposing deletion + insertion (plateau/SV)
        int n = 100 + static_cast<int>(rng() % 220);
        a = rand_dna(rng, n, false);
        b = mutate_dna(rng, a, 0.02, false);
        int g1 = 15 + static_cast<int>(rng() % 35);
        int g2 = 15 + static_cast<int>(rng() % 35);
        if (static_cast<int>(b.size()) > g1 + 30) {
            int p1 = 10 + static_cast<int>(rng() % (b.size() - g1 - 15));
            b.erase(static_cast<size_t>(p1), static_cast<size_t>(g1));
            int p2 = 5 + static_cast<int>(rng() % (b.size() - 8));
            b.insert(static_cast<size_t>(p2), rand_dna(rng, g2, false));
        }
    } else if (fam == 4) {
        // Pure periodic / tandem repeat (cycle/directed)
        int per = 1 + static_cast<int>(rng() % 12);
        std::string unit = rand_dna(rng, per, false);
        int reps_a = 6 + static_cast<int>(rng() % 22);
        int reps_b = std::max(1, reps_a + static_cast<int>(rng() % 7) - 3);
        a.clear(); b.clear();
        for (int r = 0; r < reps_a; ++r) a += unit;
        for (int r = 0; r < reps_b; ++r) b += unit;
        if (rng() % 2 == 0) b = mutate_dna(rng, b, 0.03, false);
    } else if (fam == 5) {
        // Homopolymer / low-complexity
        char base = "ACGT"[rng() % 4];
        int n = 5 + static_cast<int>(rng() % 120);
        int m = 5 + static_cast<int>(rng() % 120);
        a.assign(static_cast<size_t>(n), base);
        b.assign(static_cast<size_t>(m), base);
        if (n > 4 && rng() % 2 == 0) a[rng() % n] = "ACGT"[(rng() + 1) % 4];
        if (m > 4 && rng() % 2 == 0) b[rng() % m] = "ACGT"[(rng() + 2) % 4];
    } else if (fam == 6) {
        // Dual-affine crossover gap (12..36 bp gap)
        int n = 80 + static_cast<int>(rng() % 200);
        a = rand_dna(rng, n, false);
        b = mutate_dna(rng, a, 0.02, false);
        int g = 12 + static_cast<int>(rng() % 24);
        if (rng() % 2 == 0 && static_cast<int>(b.size()) > g + 20) {
            b.erase(static_cast<size_t>(10 + rng() % (b.size() - g - 15)), static_cast<size_t>(g));
        } else {
            b.insert(static_cast<size_t>(rng() % (b.size() + 1)), rand_dna(rng, g, false));
        }
    } else if (fam == 7) {
        // Cuts-scale 600..1200 bp pair on 1/5 of fam 7, 250..600 bp otherwise
        int n = ((idx / 10) % 5 == 0) ? (600 + static_cast<int>(rng() % 600))
                                      : (250 + static_cast<int>(rng() % 350));
        a = rand_dna(rng, n, false);
        b = mutate_dna(rng, a, 0.03, false);
    } else if (fam == 8) {
        // ACGTN alphabet including N bases
        int n = 20 + static_cast<int>(rng() % 180);
        a = rand_dna(rng, n, true);
        b = mutate_dna(rng, a, 0.06, true);
    } else {
        // Unrelated random
        int n = 10 + static_cast<int>(rng() % 80);
        int m = 10 + static_cast<int>(rng() % 80);
        a = rand_dna(rng, n, false);
        b = rand_dna(rng, m, false);
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "Usage: fuzz_installed <waypoint-bin> <waypoint-biwfa-bin> [total_pairs=100000]\n");
        return 2;
    }
    ::signal(SIGPIPE, SIG_IGN);

    const std::string wp_bin = argv[1];
    const std::string bi_bin = argv[2];
    const int total_pairs = (argc >= 4) ? std::atoi(argv[3]) : 100000;
    const int half = total_pairs / 2;
    const int nworkers = std::max(1, std::min(4, static_cast<int>(std::thread::hardware_concurrency())));

    auto t0 = std::chrono::steady_clock::now();
    std::atomic<int> checked{0};
    std::atomic<int> failed{0};

    auto worker_fn = [&](int tid) {
        std::mt19937_64 rng(2026121701ULL + static_cast<uint64_t>(tid) * 0x9e3779b97f4a7c15ULL);
        const int chunk = 2000;
        for (int mode_idx = 0; mode_idx < 2 && !failed.load(); ++mode_idx) {
            const bool dual = (mode_idx == 1);
            const int total_mode = (mode_idx == 0) ? half : (total_pairs - half);
            const int lo = (total_mode * tid) / nworkers;
            const int hi = (total_mode * (tid + 1)) / nworkers;
            const std::vector<std::string> wp_args = dual
                ? std::vector<std::string>{"align", "--dual", "--batch", "-"}
                : std::vector<std::string>{"align", "--batch", "-"};
            const std::vector<std::string> bi_args = {"--batch", dual ? "D" : "A"};

            for (int base = lo; base < hi && !failed.load(); base += chunk) {
                int n = std::min(chunk, hi - base);
                std::vector<std::string> ids(static_cast<size_t>(n));
                std::vector<std::string> as(static_cast<size_t>(n));
                std::vector<std::string> bs(static_cast<size_t>(n));
                std::string wp_in, bi_in;
                wp_in.reserve(static_cast<size_t>(n) * 320);
                bi_in.reserve(static_cast<size_t>(n) * 320);

                for (int k = 0; k < n; ++k) {
                    ids[static_cast<size_t>(k)] = (dual ? "D_" : "A_") + std::to_string(base + k);
                    gen_pair(rng, base + k, as[static_cast<size_t>(k)], bs[static_cast<size_t>(k)]);
                    std::string a_send = as[static_cast<size_t>(k)];
                    if ((base + k) % 17 == 0) {
                        for (char& ch : a_send) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
                    }
                    wp_in += ids[static_cast<size_t>(k)] + "\t" + a_send + "\t" + bs[static_cast<size_t>(k)] + "\n";
                    bi_in += ids[static_cast<size_t>(k)] + "\t" + as[static_cast<size_t>(k)] + "\t" + bs[static_cast<size_t>(k)] + "\n";
                }

                std::string wp_out, bi_out, wp_err, bi_err;
                bool wp_ok = false, bi_ok = false;
                std::thread t_wp([&]() { wp_ok = run_pipe_batch(wp_bin, wp_args, wp_in, wp_out, wp_err); });
                std::thread t_bi([&]() { bi_ok = run_pipe_batch(bi_bin, bi_args, bi_in, bi_out, bi_err); });
                t_wp.join();
                t_bi.join();

                if (!wp_ok) { std::fprintf(stderr, "FAIL: %s\n", wp_err.c_str()); failed.store(1); return; }
                if (!bi_ok) { std::fprintf(stderr, "FAIL: %s\n", bi_err.c_str()); failed.store(1); return; }

                std::istringstream sw(wp_out), sb(bi_out);
                std::string lw, lb;
                for (int k = 0; k < n; ++k) {
                    if (!std::getline(sw, lw) || !std::getline(sb, lb)) {
                        std::fprintf(stderr, "FAIL: truncated output at %s\n", ids[static_cast<size_t>(k)].c_str());
                        failed.store(1);
                        return;
                    }
                    size_t tw1 = lw.find('\t');
                    size_t tw2 = (tw1 == std::string::npos) ? std::string::npos : lw.find('\t', tw1 + 1);
                    size_t tb1 = lb.find('\t');
                    if (tw1 == std::string::npos || tw2 == std::string::npos || tb1 == std::string::npos) {
                        std::fprintf(stderr, "FAIL: malformed line at %s\n", ids[static_cast<size_t>(k)].c_str());
                        failed.store(1);
                        return;
                    }
                    std::string wid = lw.substr(0, tw1);
                    int wsc = std::stoi(lw.substr(tw1 + 1, tw2 - tw1 - 1));
                    std::string wcig = lw.substr(tw2 + 1);
                    std::string bid = lb.substr(0, tb1);
                    int bsc = std::stoi(lb.substr(tb1 + 1));

                    if (wid != ids[static_cast<size_t>(k)] || bid != ids[static_cast<size_t>(k)]) {
                        std::fprintf(stderr, "FAIL: id mismatch %s vs %s\n", wid.c_str(), bid.c_str());
                        failed.store(1);
                        return;
                    }
                    if (wsc != bsc) {
                        std::fprintf(stderr, "SCORE MISMATCH on %s: waypoint=%d biwfa=%d (len %zu/%zu)\n",
                                     wid.c_str(), wsc, bsc, as[static_cast<size_t>(k)].size(), bs[static_cast<size_t>(k)].size());
                        failed.store(1);
                        return;
                    }
                    std::string rerr;
                    if (!replay_rle_cigar(as[static_cast<size_t>(k)], bs[static_cast<size_t>(k)], dual, wsc, wcig, rerr)) {
                        std::fprintf(stderr, "CIGAR REPLAY FAIL on %s: %s\n", wid.c_str(), rerr.c_str());
                        failed.store(1);
                        return;
                    }
                    checked.fetch_add(1, std::memory_order_relaxed);
                }
            }
        }
    };

    std::vector<std::thread> pool;
    pool.reserve(static_cast<size_t>(nworkers));
    for (int t = 0; t < nworkers; ++t) pool.emplace_back(worker_fn, t);
    for (auto& th : pool) th.join();

    if (failed.load()) return 1;
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("INSTALLED_FUZZ_PASS: %d/%d exact (single=%d, dual=%d, workers=%d, 0 score mismatches, 0 CIGAR errors, %.2fs)\n",
                checked.load(), total_pairs, half, total_pairs - half, nworkers, secs);
    return 0;
}
