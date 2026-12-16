#!/usr/bin/env bash
# Check that the pipeline's poly-T k-mer counts equal the original method
# (STRling pull_region -> samtools fasta -> 48 jellyfish count/query runs) on the
# end-to-end test inputs. Run tests/run_e2e.sh first to download them.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
TEST_DIR="${TEST_DIR:-$REPO/tests/e2e_data}"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

# input file, reference, region
cases=()
for f in "$TEST_DIR"/input/*.cram; do cases+=("$f $TEST_DIR/chr19.fa chr19:44399792-45399826"); done
for f in "$TEST_DIR"/input_b37/*.bam; do cases+=("$f $TEST_DIR/b37_19.fa 19:44903049-45903083"); done
[[ -e "${cases[0]%% *}" ]] || { echo "No test inputs in $TEST_DIR; run tests/run_e2e.sh first" >&2; exit 1; }

fail=0
for c in "${cases[@]}"; do
  read -r input ref region <<< "$c"
  id="$(basename "$input")"
  # same subset as the pipeline's subset_cram rule
  samtools view -h -T "$ref" -b -o "$work/sub.bam" "$input" "$region"
  samtools index "$work/sub.bam"

  # original method
  strling pull_region -f "$ref" -o "$work/strling.bam" "$work/sub.bam" "$region" 2> "$work/strling.log"
  samtools fasta -f 4 "$work/strling.bam" > "$work/reads.fa" 2>/dev/null
  samtools fasta -F 4 "$work/strling.bam" >> "$work/reads.fa" 2>/dev/null
  : > "$work/original.txt"
  for i in $(seq 3 50); do
    jellyfish count -m "$i" -s 10M -t 4 -C -o "$work/k.jf" "$work/reads.fa"
    jellyfish query "$work/k.jf" "$(printf '%*s' "$i" | tr ' ' 'T')" | awk -v i="$i" '{print i"\t"$2}' >> "$work/original.txt"
  done

  # pipeline method (rule polyT_kmer)
  samtools fasta -F 0x900 "$work/sub.bam" 2>/dev/null | python "$REPO/scripts/count_polyT.py" > "$work/new.txt"

  n="$(grep -c '^>' "$work/reads.fa")"
  if cmp -s "$work/original.txt" "$work/new.txt"; then
    echo "[strling] $id: identical k-mer counts ($n reads)"
  else
    echo "[strling] $id: DIFFERENT"; diff "$work/original.txt" "$work/new.txt" | head; fail=1
  fi
done
exit "$fail"
