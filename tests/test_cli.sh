#!/bin/sh
set -eu

WP="${1:-./bin/waypoint}"
BI="${2:-./bin/waypoint-biwfa}"

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

fail() {
    echo "CLI_TEST_FAIL: $1" >&2
    exit 1
}

expect_fail() {
    desc="$1"
    shift
    if "$@" >"$TMP/out" 2>"$TMP/err"; then
        fail "expected failure for: $desc"
    fi
}

echo "=== CLI Test 1: --version and --help ==="
"$WP" --version | grep -q "waypoint 0.1.0" || fail "bad --version"
"$WP" --help | grep -qi "global (end-to-end) only" || fail "--help missing global-only notice"
"$WP" align --help | grep -qi "global" || fail "align --help missing global notice"
"$WP" bench --help | grep -qi "BiWFA" || fail "bench --help missing BiWFA notice"

echo "=== CLI Test 2: align text and --json (single & dual) ==="
cat >"$TMP/a.fa" <<'EOF'
>seqA description ignored
ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
EOF
cat >"$TMP/b.fa" <<'EOF'
>seqB
ACGTACGTACGTACGTACGTACGTACGTACGT
EOF
"$WP" align "$TMP/a.fa" "$TMP/b.fa" >"$TMP/single.txt"
grep -q "^score	102$" "$TMP/single.txt" || fail "single score expected 102 (6+2*48), got $(cat "$TMP/single.txt")"
grep -q "^model	single$" "$TMP/single.txt" || fail "single model line missing"
grep -q "^ends	global$" "$TMP/single.txt" || fail "ends global line missing"

"$WP" align --dual "$TMP/a.fa" "$TMP/b.fa" >"$TMP/dual.txt"
grep -q "^score	72$" "$TMP/dual.txt" || fail "dual score expected 72 (24+1*48), got $(cat "$TMP/dual.txt")"
grep -q "^model	dual$" "$TMP/dual.txt" || fail "dual model line missing"

"$WP" align --o2 24 --e2 1 "$TMP/a.fa" "$TMP/b.fa" >"$TMP/dual2.txt"
grep -q "^score	72$" "$TMP/dual2.txt" || fail "--o2 24 --e2 1 did not select dual"

"$WP" align --json "$TMP/a.fa" "$TMP/b.fa" >"$TMP/single.json"
grep -q '"score":102' "$TMP/single.json" || fail "JSON single score missing"
grep -q '"ends":"global"' "$TMP/single.json" || fail "JSON ends missing"
grep -q '"query":{"name":"seqA","length":80}' "$TMP/single.json" || fail "JSON query missing"

"$WP" align --dual --json "$TMP/a.fa" "$TMP/b.fa" >"$TMP/dual.json"
grep -q '"score":72' "$TMP/dual.json" || fail "JSON dual score missing"
grep -q '"o2":24,"e2":1' "$TMP/dual.json" || fail "JSON dual penalties missing"

echo "=== CLI Test 3: lowercase normalization, N handling, empty sequence ==="
printf '>loA\nacgtnn\n' >"$TMP/lo_a.fa"
printf '>upB\nACGTNN\n' >"$TMP/lo_b.fa"
"$WP" align "$TMP/lo_a.fa" "$TMP/lo_b.fa" | grep -q "^score	0$" || fail "lowercase+N exact match should score 0"

printf '>nA\nNNN\n' >"$TMP/n_a.fa"
printf '>gB\nGGG\n' >"$TMP/g_b.fa"
"$WP" align "$TMP/n_a.fa" "$TMP/g_b.fa" | grep -q "^score	12$" || fail "NNN vs GGG should score 12"

printf '>emptyA\n' >"$TMP/empty_a.fa"
printf '>fourB\nACGT\n' >"$TMP/four_b.fa"
"$WP" align "$TMP/empty_a.fa" "$TMP/four_b.fa" | grep -q "^score	14$" || fail "empty vs ACGT should score 14"

echo "=== CLI Test 4: strict rejection of unsupported flags and inputs ==="
expect_fail "unsupported mismatch -x 5" "$WP" align -x 5 "$TMP/a.fa" "$TMP/b.fa"
expect_fail "unsupported gap-open -o 8" "$WP" align -o 8 "$TMP/a.fa" "$TMP/b.fa"
expect_fail "unsupported dual --o2 20" "$WP" align --dual --o2 20 "$TMP/a.fa" "$TMP/b.fa"
expect_fail "unsupported --ends local" "$WP" align --ends local "$TMP/a.fa" "$TMP/b.fa"
expect_fail "unsupported --ends semi-global" "$WP" align --ends semi-global "$TMP/a.fa" "$TMP/b.fa"
expect_fail "unsupported --local" "$WP" align --local "$TMP/a.fa" "$TMP/b.fa"
expect_fail "unsupported --infix" "$WP" align --infix "$TMP/a.fa" "$TMP/b.fa"

printf '>r1\nACGT\n>r2\nTGCA\n' >"$TMP/multi.fa"
expect_fail "multi-record FASTA in align" "$WP" align "$TMP/multi.fa" "$TMP/b.fa"

printf 'ACGTACGT\n' >"$TMP/raw.txt"
expect_fail "unheadered raw sequence" "$WP" align "$TMP/raw.txt" "$TMP/b.fa"

printf '@read1\nACGT\n+\nIIII\n' >"$TMP/fastq.fq"
expect_fail "FASTQ input rejected" "$WP" align "$TMP/fastq.fq" "$TMP/b.fa"

printf '>iupac\nACGTRYSW\n' >"$TMP/iupac.fa"
expect_fail "IUPAC ambiguity codes rejected" "$WP" align "$TMP/iupac.fa" "$TMP/b.fa"

printf '>gap\nACGT-ACGT\n' >"$TMP/gap.fa"
expect_fail "gap symbol rejected" "$WP" align "$TMP/gap.fa" "$TMP/b.fa"

echo "=== CLI Test 5: waypoint bench (FASTA and TSV, single & dual) ==="
"$WP" bench --biwfa "$BI" --reps 3 --out "$TMP/fa_bench.csv" examples/sample_a.fa examples/sample_b.fa >"$TMP/fa_sum.txt"
grep -q "Score agreement:" "$TMP/fa_sum.txt" || fail "bench summary missing score agreement"
grep -q "0 mismatches" "$TMP/fa_sum.txt" || fail "bench reported score mismatch"
grep -q "Median runtime:" "$TMP/fa_sum.txt" || fail "bench summary missing median runtime"
grep -q "Slow cases:" "$TMP/fa_sum.txt" || fail "bench summary missing slow cases"
grep -q "Peak RSS" "$TMP/fa_sum.txt" || fail "bench summary missing peak RSS"
head -n 1 "$TMP/fa_bench.csv" | grep -q "pair_id,model,len_a,len_b,score_wp,score_biwfa,score_agree" || fail "CSV header mismatch"

"$WP" bench --dual --biwfa "$BI" --reps 3 --out "$TMP/tsv_bench.csv" --tsv examples/sample_pairs.tsv >"$TMP/tsv_sum.txt"
grep -q "0 mismatches" "$TMP/tsv_sum.txt" || fail "TSV dual bench reported score mismatch"
grep -q ",dual," "$TMP/tsv_bench.csv" || fail "TSV dual bench CSV missing dual rows"

echo "CLI_TESTS_PASS (all 5 groups)"
