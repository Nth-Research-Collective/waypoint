#ifndef WAYPOINT_CPU_GUARD_H
#define WAYPOINT_CPU_GUARD_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Pure feature-mask checker for x86-64-v3 (AVX2 + BMI2 + OSXSAVE/YMM).
 * Returns 1 if all required features are present, 0 otherwise and writes a
 * comma-separated list of missing features into missing_buf.
 */
int waypoint_check_x86_v3_features(
    uint32_t max_leaf,
    uint32_t leaf1_ecx,
    uint64_t xcr0,
    uint32_t leaf7_ebx,
    uint32_t max_ext_leaf,
    uint32_t ext1_ecx,
    char* missing_buf,
    size_t missing_cap);

#ifdef __cplusplus
}
#endif

#endif
