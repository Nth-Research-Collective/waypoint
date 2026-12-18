#include "cpu_guard.h"

#include <assert.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    char missing[256];
    const uint32_t full_l1 = (1u << 12) | (1u << 20) | (1u << 22) | (1u << 23) | (1u << 27) | (1u << 28);
    const uint64_t full_xcr0 = 0x6ULL;
    const uint32_t full_l7 = (1u << 3) | (1u << 5) | (1u << 8);
    const uint32_t full_ext1 = (1u << 5);

    /* Full x86-64-v3 must pass */
    assert(waypoint_check_x86_v3_features(7, full_l1, full_xcr0, full_l7, 0x80000001u, full_ext1, missing, sizeof(missing)) == 1);
    assert(missing[0] == '\0');

    /* Missing AVX2 must fail and name AVX2 */
    assert(waypoint_check_x86_v3_features(7, full_l1, full_xcr0, full_l7 & ~(1u << 5), 0x80000001u, full_ext1, missing, sizeof(missing)) == 0);
    assert(strstr(missing, "AVX2") != NULL);

    /* Missing BMI2 must fail and name BMI2 */
    assert(waypoint_check_x86_v3_features(7, full_l1, full_xcr0, full_l7 & ~(1u << 8), 0x80000001u, full_ext1, missing, sizeof(missing)) == 0);
    assert(strstr(missing, "BMI2") != NULL);

    /* OS disabled YMM state (XCR0 bit 2 clear) must fail and name OSXSAVE/YMM */
    assert(waypoint_check_x86_v3_features(7, full_l1, 0x2ULL, full_l7, 0x80000001u, full_ext1, missing, sizeof(missing)) == 0);
    assert(strstr(missing, "OSXSAVE/YMM") != NULL);

    /* Old CPU with max_leaf < 7 must fail */
    assert(waypoint_check_x86_v3_features(6, full_l1, full_xcr0, 0, 0x80000001u, full_ext1, missing, sizeof(missing)) == 0);
    assert(strstr(missing, "CPUID leaf 7") != NULL);

    printf("CPU_GUARD_TESTS_PASS (5/5)\n");
    return 0;
}
