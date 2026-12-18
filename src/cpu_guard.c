/* Baseline x86-64 CPU feature guard (compiled WITHOUT -mavx2 / -mbmi2).
 * Runs before main() via constructor(101) so an unsupported x86_64 CPU exits
 * cleanly with an error message instead of SIGILL or silent misbehavior.
 */
#include "cpu_guard.h"

#include <stdio.h>
#include <string.h>
#include <unistd.h>

static void append_missing(char* buf, size_t cap, const char* name) {
    if (!buf || cap == 0) return;
    size_t cur = strlen(buf);
    size_t add = strlen(name);
    if (cur > 0 && cur + 2 < cap) {
        buf[cur++] = ',';
        buf[cur++] = ' ';
        buf[cur] = '\0';
    }
    if (cur + add < cap) {
        memcpy(buf + cur, name, add + 1);
    }
}

int waypoint_check_x86_v3_features(
    uint32_t max_leaf,
    uint32_t leaf1_ecx,
    uint64_t xcr0,
    uint32_t leaf7_ebx,
    uint32_t max_ext_leaf,
    uint32_t ext1_ecx,
    char* missing_buf,
    size_t missing_cap) {
    if (missing_buf && missing_cap > 0) missing_buf[0] = '\0';
    int ok = 1;

    if (max_leaf < 7) {
        append_missing(missing_buf, missing_cap, "CPUID leaf 7 (AVX2/BMI2)");
        ok = 0;
    }
    if ((leaf1_ecx & (1u << 20)) == 0) {
        append_missing(missing_buf, missing_cap, "SSE4.2");
        ok = 0;
    }
    if ((leaf1_ecx & (1u << 22)) == 0) {
        append_missing(missing_buf, missing_cap, "MOVBE");
        ok = 0;
    }
    if ((leaf1_ecx & (1u << 23)) == 0) {
        append_missing(missing_buf, missing_cap, "POPCNT");
        ok = 0;
    }
    if ((leaf1_ecx & (1u << 12)) == 0) {
        append_missing(missing_buf, missing_cap, "FMA");
        ok = 0;
    }
    if ((leaf1_ecx & (1u << 28)) == 0) {
        append_missing(missing_buf, missing_cap, "AVX");
        ok = 0;
    }
    if ((leaf1_ecx & (1u << 27)) == 0 || (xcr0 & 0x6ULL) != 0x6ULL) {
        append_missing(missing_buf, missing_cap, "OSXSAVE/YMM");
        ok = 0;
    }
    if (max_leaf >= 7) {
        if ((leaf7_ebx & (1u << 3)) == 0) {
            append_missing(missing_buf, missing_cap, "BMI1");
            ok = 0;
        }
        if ((leaf7_ebx & (1u << 5)) == 0) {
            append_missing(missing_buf, missing_cap, "AVX2");
            ok = 0;
        }
        if ((leaf7_ebx & (1u << 8)) == 0) {
            append_missing(missing_buf, missing_cap, "BMI2");
            ok = 0;
        }
    }
    if (max_ext_leaf < 0x80000001u || (ext1_ecx & (1u << 5)) == 0) {
        append_missing(missing_buf, missing_cap, "LZCNT");
        ok = 0;
    }
    return ok;
}

#if defined(__x86_64__) || defined(_M_X64)
static void run_cpuid(uint32_t leaf, uint32_t subleaf,
                      uint32_t* a, uint32_t* b, uint32_t* c, uint32_t* d) {
    __asm__ volatile("cpuid"
                     : "=a"(*a), "=b"(*b), "=c"(*c), "=d"(*d)
                     : "a"(leaf), "c"(subleaf));
}

static uint64_t read_xcr0(void) {
    uint32_t lo = 0, hi = 0;
    __asm__ volatile(".byte 0x0f, 0x01, 0xd0" : "=a"(lo), "=d"(hi) : "c"(0));
    return ((uint64_t)hi << 32) | (uint64_t)lo;
}

__attribute__((constructor(101)))
static void waypoint_cpu_guard_init(void) {
    uint32_t eax = 0, ebx = 0, ecx = 0, edx = 0;
    run_cpuid(0, 0, &eax, &ebx, &ecx, &edx);
    uint32_t max_leaf = eax;

    uint32_t leaf1_ecx = 0;
    if (max_leaf >= 1) {
        run_cpuid(1, 0, &eax, &ebx, &ecx, &edx);
        leaf1_ecx = ecx;
    }

    uint64_t xcr0 = 0;
    if ((leaf1_ecx & (1u << 27)) != 0) {
        xcr0 = read_xcr0();
    }

    uint32_t leaf7_ebx = 0;
    if (max_leaf >= 7) {
        run_cpuid(7, 0, &eax, &ebx, &ecx, &edx);
        leaf7_ebx = ebx;
    }

    run_cpuid(0x80000000u, 0, &eax, &ebx, &ecx, &edx);
    uint32_t max_ext_leaf = eax;
    uint32_t ext1_ecx = 0;
    if (max_ext_leaf >= 0x80000001u) {
        run_cpuid(0x80000001u, 0, &eax, &ebx, &ecx, &edx);
        ext1_ecx = ecx;
    }

    char missing[256];
    if (!waypoint_check_x86_v3_features(
            max_leaf, leaf1_ecx, xcr0, leaf7_ebx, max_ext_leaf, ext1_ecx,
            missing, sizeof(missing))) {
        fprintf(stderr,
                "error: waypoint v0.1.0 requires an x86_64 CPU with AVX2 and BMI2 "
                "(x86-64-v3); missing: %s\n",
                missing);
        fflush(stderr);
        _exit(2);
    }
}
#endif
