# Waypoint usage reference

Full flags, input rules and output formats for `waypoint` v0.1.0. Start with the [README](../README.md).

## Commands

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

## Testing

Run the full test suite (CPU guard unit test, CLI tests, 100,000-pair exactness fuzz from the installed binary against pinned WFA2 BiWFA, and all 12 frozen Rev17 verification suites):

```sh
make test
```

To test the installed binaries under `$(PREFIX)/bin` explicitly:

```sh
make test WAYPOINT_BIN=/usr/local/bin/waypoint BIWFA_BIN=/usr/local/bin/waypoint-biwfa
```
