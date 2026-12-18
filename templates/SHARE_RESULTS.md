# Share Your Waypoint v0.1.0 Benchmark Results

Run `waypoint bench` on your own pairs (single-affine and/or dual-affine) and share the summary below along with the generated CSV.

## Environment

- **Waypoint version:** `waypoint --version`
- **CPU model and architecture:** (e.g., AMD EPYC 9254 x86_64 AVX2, AWS Graviton4 aarch64 NEON)
- **OS and compiler:** (e.g., Ubuntu 24.04, GCC 13.2)
- **Dataset description:** (read technology, sequence length range, approximate divergence, repeat/SV characteristics, pair count)
- **Command run:** (e.g., `waypoint bench --reps 5 --out bench.csv a.fa b.fa` or `--dual --tsv pairs.tsv`)

## Required Numbers (copy directly from `waypoint bench` summary)

1. **Score agreement:** `<X>/<N> exact (<0> mismatches)`
2. **Median runtime:** Waypoint `<ms>` ms | BiWFA `<ms>` ms | **Median speedup (BiWFA/WP):** `<X.XX>x`
3. **Slow cases:** Waypoint p95 `<ms>` ms | Waypoint max `<ms>` ms | Min speedup `<X.XX>x` | Waypoint slower pairs `<K>/<N>`
4. **Every pair where Waypoint is slower than BiWFA (`speedup < 1.0`):**
   - `<pair_id> (<len_a>/<len_b> bp): WP=<ms> ms, BiWFA=<ms> ms (<ratio>x), peak=<wp_kib>/<bi_kib> KiB`
5. **Peak memory (RSS):**
   - Median: Waypoint `<KiB/MiB>` | BiWFA `<KiB/MiB>`
   - Max: Waypoint `<KiB/MiB>` | BiWFA `<KiB/MiB>` | WP > BiWFA: `<M>/<N>`

## Attachments

- Attach the raw CSV written by `--out <results.csv>`.
- If any slow case is shareable, describe its structure (tandem repeats, mixed-divergence blocks, large skewed indels, or short read length).
