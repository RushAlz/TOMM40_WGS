#!/usr/bin/env bash
# End-to-end test on two 1000 Genomes GRCh38 CRAMs (HG00096, NA12878), using the
# pixi environments. Downloads only chr19 of the reference and the TOMM40 region
# of each CRAM (~100 MB). Data are cached in $TEST_DIR (default: tests/e2e_data).
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TEST_DIR="${TEST_DIR:-$REPO/tests/e2e_data}"
CORES="${CORES:-4}"
REGION="chr19:44399792-45399826"
REF_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
declare -a SAMPLES=(
  "HG00096 https://ftp.sra.ebi.ac.uk/vol1/run/ERR324/ERR3240114/HG00096.final.cram"
  "NA12878 https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram"
)

mkdir -p "$TEST_DIR/input"
cd "$TEST_DIR"

if [[ ! -s chr19.fa.fai ]]; then
  echo "[e2e] Fetching chr19 of GRCh38"
  samtools faidx "$REF_URL" chr19 > chr19.fa.tmp && mv chr19.fa.tmp chr19.fa
  samtools faidx chr19.fa
fi

for s in "${SAMPLES[@]}"; do
  read -r id url <<< "$s"
  if [[ ! -s "input/$id.GRCh38.cram.crai" ]]; then
    echo "[e2e] Fetching $REGION of $id"
    samtools view -h -T chr19.fa -C -o "input/$id.GRCh38.cram" "$url" "$REGION"
    samtools index "input/$id.GRCh38.cram"
  fi
done
rm -f ./*.crai  # remote index copies left by htslib

rm -rf results
"$REPO/TOMM40_WGS" --pixi --input_wgs "input/*.cram" --ref_fasta chr19.fa \
  --genome_build GRCh38 --output_dir results --cores "$CORES"

SUMMARY=results/predictions/tomm40_predictions_summary.tsv
column -t "$SUMMARY"
python - "$SUMMARY" <<'EOF'
import sys
import pandas as pd
df = pd.read_csv(sys.argv[1], sep="\t")
assert sorted(df.sample_id) == ["HG00096", "NA12878"], df.sample_id.tolist()
assert df.tomm40_genotype.str.fullmatch(r"(S|L|VL)/(S|L|VL)").all(), df.tomm40_genotype.tolist()
assert (df.A1 <= df.A2).all()
print("[e2e] OK")
EOF
