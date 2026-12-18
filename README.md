# Waypoint v0.1.0

Exact global (end-to-end) single gap-affine and dual gap-affine pairwise DNA aligner, packaged from frozen **Waypoint Revision 17** (`core/REV17_CHECKSUMS.sha256`) with a pinned **BiWFA** benchmark baseline (`WFA2-lib v2.3`, commit `f2f535b183ef3142c04a1428755dd2008b316ba7`).

## Supported Platforms and Install

Waypoint v0.1.0 supports Linux (and macOS arm64) on:

- **`x86_64` with AVX2 and BMI2** (`-march=x86-64-v3 -mavx2 -mbmi2 -mno-avx512f`, zero AVX-512 instructions). A baseline `x86-64` startup guard checks CPUID and OS YMM state before entering `main()`; if the CPU lacks AVX2 or BMI2, `waypoint` exits cleanly with code `2` and an error message instead of `SIGILL` or wrong output.
- **`arm64` / `aarch64` with NEON** (`-march=armv8-a+simd` on Linux, `-mcpu=apple-m1` on macOS).

### Build and install (one command)

Requires a C/C++20 compiler (`gcc`/`g++` or `clang`/`clang++`) and `make`. No internet access is required; pinned `WFA2-lib` is vendored under `third_party/WFA2-lib`.

```sh
make && sudo make install PREFIX=/usr/local
```

This installs two binaries into `$(PREFIX)/bin`:
- `waypoint`: the Waypoint CLI (`align` and `bench`)
- `waypoint-biwfa`: standalone pinned BiWFA worker (`WFA2-lib v2.3` commit `f2f535b1`) used by `waypoint bench`

To install to a user-local directory without `sudo`:

```sh
make && make install PREFIX="$HOME/.local"
```

## Usage

### 1. Align two FASTA sequences (`waypoint align`)

Global (end-to-end) alignment only in v0.1.0.

```sh
# Single gap-affine (default: x=4, o=6, e=2)
waypoint align a.fa b.fa

# Single gap-affine, JSON output
waypoint align --json a.fa b.fa

# Dual gap-affine (x=4, o=6, e=2, o2=24, e2=1)
waypoint align --dual a.fa b.fa
waypoint align --o2 24 --e2 1 --json a.fa b.fa
```

#### Scoring and end-condition flags

- `--mode single|dual` (default: `single`)
- `--dual` (shorthand for `--mode dual`, sets `o2=24, e2=1`)
- `-x, --mismatch <int>` (default `4`; frozen at `4` in v0.1.0)
- `-o, --gap-open <int>` (default `6`; frozen at `6` in v0.1.0)
- `-e, --gap-extend <int>` (default `2`; frozen at `2` in v0.1.0)
- `--o2, --gap-open2 <int>` (`24` selects dual-affine)
- `--e2, --gap-extend2 <int>` (`1` selects dual-affine)
- `--ends global` (default `global` / `end-to-end`; any other end condition such as `local`, `semi-global`, `infix`, or `extension` is rejected with exit code `2`)

### 2. Benchmark on your own pairs (`waypoint bench`)

`waypoint bench` runs `waypoint` and pinned `waypoint-biwfa` (`WFA2-lib v2.3` commit `f2f535b1`, ultralow memory mode, identical global end-to-end scoring) **each in its own isolated OS process**, with interleaved repetitions (`--reps`, default `5`). It checks exact score agreement on every pair, writes a per-pair CSV, and prints a summary.

```sh
# Paired FASTA files (1 or more paired records)
waypoint bench --reps 5 --out results_single.csv examples/sample_a.fa examples/sample_b.fa

# Dual-affine on a TSV of pairs
waypoint bench --dual --reps 5 --out results_dual.csv --tsv examples/sample_pairs.tsv
```

## Input Rules

- **FASTA format:** Files must begin with a `>` header line. Unheadered raw text and FASTQ (`@`) files are rejected with exit code `2`.
- **Multi-record FASTA:** `waypoint align` requires **exactly 1 record** per FASTA file (0 or >1 records are rejected). `waypoint bench` accepts paired multi-record FASTA files with identical record counts.
- **TSV format (`--tsv`):** Tab-separated rows of `pair_id<TAB>seq_a<TAB>seq_b` or `seq_a<TAB>seq_b` (optional header row and `#` comments allowed). If the two sequence columns point to existing single-record FASTA files on disk, `waypoint bench` loads those FASTA files.
- **Alphabet and case:** Lowercase `a, c, g, t, n` are normalized to uppercase `A, C, G, T, N`. Whitespace (` `, `\t`, `\r`, `\n`) inside sequence lines is stripped.
- **`N` handling:** `N` is treated as a literal 5th base matching WFA2 (`N == N` has cost `0`; `N != A/C/G/T` has mismatch cost `x = 4`).
- **Unsupported characters and lengths:** IUPAC ambiguity codes (`R, Y, S, W, K, M, B, D, H, V, U`), gap symbols (`-`, `*`), digits, non-ASCII bytes, and sequences longer than `1,000,000` bp are rejected with exit code `2` and an error naming the record and 1-based base position.

## Output Format

### `waypoint align` text output

Tab-separated key-value lines:

```text
query	seqA
target	seqB
query_len	80
target_len	32
model	single
ends	global
score	102
cigar	32=48D
```

### `waypoint align --json` output

Single-line JSON object:

```json
{"version":"0.1.0","model":"single","ends":"global","penalties":{"x":4,"o":6,"e":2},"query":{"name":"seqA","length":80},"target":{"name":"seqB","length":32},"score":102,"cigar":"32=48D"}
```

### Extended CIGAR convention

- `=` : matching base consuming both sequence A and sequence B (cost `0`)
- `X` : mismatching base consuming both sequence A and sequence B (cost `x = 4`)
- `D` : gap consuming sequence A (cost `6 + 2L` single; `min(6 + 2L, 24 + L)` dual)
- `I` : gap consuming sequence B (cost `6 + 2L` single; `min(6 + 2L, 24 + L)` dual)

### `waypoint bench` CSV and summary

The CSV contains one row per pair:
`pair_id,model,len_a,len_b,score_wp,score_biwfa,score_agree,reps,wp_median_ms,biwfa_median_ms,speedup_biwfa_over_wp,wp_min_ms,wp_max_ms,biwfa_min_ms,biwfa_max_ms,wp_peak_kib,biwfa_peak_kib,wp_slower`

The summary prints:
1. Score agreement (`exact/total` and mismatch count; exits non-zero on any mismatch)
2. Median runtime for Waypoint and BiWFA and median speedup (`BiWFA / Waypoint`)
3. Slow cases: Waypoint p95 ms, Waypoint max ms, min speedup, and every pair where Waypoint is slower than BiWFA
4. Median and max peak RSS (KiB and MiB) for both tools and count of pairs where Waypoint peak RSS exceeds BiWFA

To share benchmark results from your own data, fill in `templates/SHARE_RESULTS.md`.

## Known Limits and Performance Scope

- **Global alignment only:** v0.1.0 supports global (end-to-end) alignment only. Semi-global, local, infix, and extension alignment are not supported.
- **Frozen Rev17 penalties:** v0.1.0 supports only single-affine `(x=4, o=6, e=2)` and dual-affine `(x=4, o=6, e=2, o2=24, e2=1)`.
- **Long-read speedup scope:** The published `10x` headline speedup over BiWFA is a **pooled median** across tested long-read mixes (`10-500 kbp`, `1-15%` measured divergence): on M1 Max NEON, `12.25x` single / `71.49x` dual on the fixed 30-pair grid and `12.96x` / `71.92x` across five fresh seeds (`11.67x` / `43.82x` fixed and `10.99x` / `31.02x` fresh seeds on x86_64 AVX2). Individual regimes vary: synthetic ONT-like single-affine medians are `7.3x-9.0x` on M1 Max and `5.2x-5.3x` on x86_64 AVX2.
- **Known slow regimes (slower than BiWFA and higher peak memory):** Inside `1-15%` divergence at `60-180 kbp`, reads dominated by long pure tandem-repeat islands (around one-third of read length), sharp mixed-divergence blocks (1-2% alternating with 22-26%), or extreme multi-kbp skewed indels can widen the sweep or fall back to BiWFA, causing speedups below `1.0x` (measured down to `0.16x` single and `0.55x` dual vs BiWFA on M1 Max) and higher peak RSS than BiWFA (up to ~18 MiB above BiWFA on fallback). Short and near-identical pairs can also lose to unidirectional WFA2 or `bitfront` warm caches.
- **Memory:** On standard long reads (`10-500 kbp`, `1-15%` divergence), Waypoint uses less peak RSS than BiWFA on nearly all pairs, using checkpointed traceback; on fallback to BiWFA (high divergence `>20%`, large tandem islands, or sharp mixed-divergence blocks), peak RSS includes both Waypoint's attempt buffers and BiWFA's state.

## Testing

Run the full test suite (CPU guard unit test, CLI tests, 100,000-pair exactness fuzz from the installed binary against pinned WFA2 BiWFA, and all 12 frozen Rev17 verification suites):

```sh
make test
```

To test the installed binaries under `$(PREFIX)/bin` explicitly:

```sh
make test WAYPOINT_BIN=/usr/local/bin/waypoint BIWFA_BIN=/usr/local/bin/waypoint-biwfa
```

## How to Cite

If you use Waypoint in academic or industry work, cite the Zenodo publication (`CITATION.cff` is included in this repository):

> Nth Research Collective (2026). *Waypoint: Exact Gap-Affine DNA Alignment with a 10× Median Speedup over BiWFA on a Mixed Long-Read Benchmark* (v0.1.0). DOI: [`10.5281/zenodo.25363807`](https://doi.org/10.5281/zenodo.25363807).

See [`CITATION.cff`](CITATION.cff) for structured BibTeX/CFF authorship metadata matching the Zenodo record.

*Research-system disclosure:* Waypoint was developed with material assistance from Beyond (operated by Nth Research Collective).

## License

Waypoint is licensed under the **MIT License** (see [`LICENSE`](LICENSE), `Copyright (c) 2026 Nth Research Collective`).

Third-party dependency licensing is documented in [`THIRD_PARTY.md`](THIRD_PARTY.md): vendored `third_party/WFA2-lib` (`v2.3`, commit `f2f535b1`) is licensed under the MIT License (`Copyright (c) 2017 Santiago Marco-Sola`, preserved in `third_party/WFA2-lib/LICENSE`), which permits redistribution alongside MIT-licensed code.
