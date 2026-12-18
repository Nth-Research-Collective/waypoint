<div align="center">

# Waypoint

**Exact DNA alignment for long reads. A median 10× faster than BiWFA, with the same optimal score.**

[![Paper DOI](https://img.shields.io/badge/paper-10.5281%2Fzenodo.25363807-1f6feb)](https://doi.org/10.5281/zenodo.25363807)
[![CI](https://github.com/Nth-Research-Collective/waypoint/actions/workflows/ci.yml/badge.svg)](https://github.com/Nth-Research-Collective/waypoint/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-2ea043)](LICENSE)
![Platforms](https://img.shields.io/badge/linux-x86__64%20AVX2%20%C2%B7%20arm64-6e7781)

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/speedup-dark.svg">
  <img alt="Median speedup over BiWFA on five fresh seeds, 83 long read pairs per bar. Single-affine: 12.96x on Apple M1 Max, 10.99x on x86_64 AVX2. Dual-affine: 71.92x on Apple M1 Max, 31.02x on x86_64 AVX2." src="docs/speedup-light.svg" width="760">
</picture>

</div>

Waypoint computes exact global gap-affine and dual gap-affine alignments of two DNA sequences. It returns the optimal score and a CIGAR. On long reads it is a median 10× faster than BiWFA, the standard exact method. On 50 to 500 kbp HiFi reads with dual-affine scoring, the median is 151×.

|  | Single-affine | Dual-affine |
|---|---:|---:|
| Fresh seeds, Apple M1 Max | **12.96×** | **71.92×** |
| Fresh seeds, x86_64 AVX2 | **10.99×** | **31.02×** |
| 50 to 500 kbp composite HiFi, M1 Max | **36.98×** | **151.43×** |

Median speedup over BiWFA on reads of 10 to 500 kbp at 1 to 15% divergence. 0 wrong scores in 1,000,000 adversarial fuzz pairs checked against WFA2. Full method and every measured loss are in the [paper](https://doi.org/10.5281/zenodo.25363807).

## Install

Linux on x86_64 (AVX2 and BMI2) or arm64. Needs a C++20 compiler and `make`. Builds offline.

```sh
git clone https://github.com/Nth-Research-Collective/waypoint.git
cd waypoint
make && sudo make install PREFIX=/usr/local
```

No `sudo`: use `make install PREFIX="$HOME/.local"`. On an x86_64 CPU without AVX2 or BMI2, `waypoint` exits with code 2 and a clear error. It never runs an unsupported path.

## Align two sequences

```sh
waypoint align a.fa b.fa            # single-affine: x=4, o=6, e=2
waypoint align --dual a.fa b.fa     # dual-affine:   x=4, o=6, e=2, o2=24, e2=1
waypoint align --json a.fa b.fa
```

```text
query       seqA
target      seqB
query_len   80
target_len  32
model       single
ends        global
score       102
cigar       32=48D
```

## Test it on your own data

`waypoint bench` runs Waypoint and a pinned BiWFA (WFA2-lib v2.3, vendored) on your pairs. Each tool runs in its own process with the same scoring and end conditions.

```sh
waypoint bench --reps 5 --out results.csv reads_a.fa reads_b.fa
waypoint bench --dual --tsv pairs.tsv --out results.csv
```

The summary reports four things:

1. Score agreement on every pair. The command exits non-zero on any mismatch.
2. Median runtime of both tools and the median speedup.
3. Slow cases: p95, max, and every pair where Waypoint is slower.
4. Peak memory of both tools.

We want to know where the speedup holds on real pipelines, and where it does not. Fill in [`templates/SHARE_RESULTS.md`](templates/SHARE_RESULTS.md) and open an issue.

## Where Waypoint is slower

Waypoint is not faster on every read. Read this before you deploy it.

- **Tandem repeats and mixed-divergence blocks.** On a structured suite of 38 hard pairs at 60 to 180 kbp, the median falls to 0.82× (single) and 0.96× (dual). 22 of the 38 are slower than BiWFA, and 24 use more peak memory.
- **ONT-like reads at 20 to 50 kbp, single-affine.** The median is 7.31× on M1 Max and 5.21× on x86_64.
- **Short or near-identical pairs.** These can lose to bitfront 0.3.0 with warm caches, by fractions of a millisecond.

## Limits of v0.1.0

- Global (end-to-end) alignment only. Local, semi-global and extension modes exit with an error.
- Fixed penalties: single-affine `4,6,2` and dual-affine `4,6,2,24,1`.
- One record per FASTA for `align`. A, C, G, T and N only. Other IUPAC codes are rejected with the record name and position. Maximum 1,000,000 bp per sequence.

Full input rules, output formats and bench CSV columns: [`docs/USAGE.md`](docs/USAGE.md).

## How exactness is checked

- `make test` checks 100,000 random pairs against WFA2 with the installed binary, plus the CLI tests and 12 frozen verification suites.
- The paper adds 1,000,000 adversarial fuzz pairs and 2,663,562 independent differential calls, with 0 wrong scores.
- CI builds and tests on Linux x86_64 and arm64 on every push.

## Cite

> Nth Research Collective (2026). *Waypoint: Exact Gap-Affine DNA Alignment with a 10× Median Speedup over BiWFA on a Mixed Long-Read Benchmark.* Zenodo. https://doi.org/10.5281/zenodo.25363807

GitHub reads [`CITATION.cff`](CITATION.cff) for the "Cite this repository" button.

## License

MIT. See [`LICENSE`](LICENSE). The vendored WFA2-lib is MIT-licensed. See [`THIRD_PARTY.md`](THIRD_PARTY.md).

Waypoint was developed by [Nth Research Collective](https://nthresearch.org) with Beyond, its research system. Read the [announcement](https://nthresearch.org/blog/introducing-waypoint-exact-dna-alignment/).
