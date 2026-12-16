#!/usr/bin/env bash
# End-to-end tests with the pixi environments, on 1000 Genomes data:
#  - HG00096 and NA12878 GRCh38 CRAMs: glob, single file, sample table and config file inputs
#  - the same samples from b37 BAMs, also renamed to chr19 to test the GRCh37 and hg19 builds
#  - input errors the launcher and Snakefile must reject
# Downloads only chr19 of each reference and the TOMM40 region of each alignment (~200 MB),
# cached in $TEST_DIR (default: tests/e2e_data).
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TEST_DIR="${TEST_DIR:-$REPO/tests/e2e_data}"
CORES="${CORES:-4}"
RUN="$REPO/TOMM40_WGS --pixi --cores $CORES"
G38_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
B37_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz"
G38_CRAMS=(
  "HG00096 https://ftp.sra.ebi.ac.uk/vol1/run/ERR324/ERR3240114/HG00096.final.cram"
  "NA12878 https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram"
)
B37_BAMS=(
  "HG00096 https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/data/HG00096/high_coverage_alignment/HG00096.wgs.ILLUMINA.bwa.GBR.high_cov_pcr_free.20140203.bam"
  "NA12878 https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/data/NA12878/high_coverage_alignment/NA12878.mapped.ILLUMINA.bwa.CEU.high_coverage_pcr_free.20130906.bam"
)

mkdir -p "$TEST_DIR/input" "$TEST_DIR/input_b37" "$TEST_DIR/input_chr37"
cd "$TEST_DIR"

# --- Test data --------------------------------------------------------------
if [[ ! -s chr19.fa.fai ]]; then
  echo "[e2e] Fetching chr19 of GRCh38"
  samtools faidx "$G38_URL" chr19 > chr19.fa.tmp && mv chr19.fa.tmp chr19.fa && samtools faidx chr19.fa
fi
if [[ ! -s b37_19.fa.fai ]]; then
  echo "[e2e] Fetching chromosome 19 of hs37d5"
  samtools faidx "$B37_URL" 19 > b37_19.fa.tmp && mv b37_19.fa.tmp b37_19.fa && samtools faidx b37_19.fa
fi
if [[ ! -s chr37_19.fa.fai ]]; then  # same sequence named chr19, for GRCh37/hg19
  sed 's/^>19/>chr19/' b37_19.fa > chr37_19.fa && samtools faidx chr37_19.fa
fi
for s in "${G38_CRAMS[@]}"; do
  read -r id url <<< "$s"
  if [[ ! -s "input/$id.GRCh38.cram.crai" ]]; then
    echo "[e2e] Fetching TOMM40 region of $id (GRCh38 CRAM)"
    samtools view -h -T chr19.fa -C -o "input/$id.GRCh38.cram" "$url" "chr19:44399792-45399826"
    samtools index "input/$id.GRCh38.cram"
  fi
done
for s in "${B37_BAMS[@]}"; do
  read -r id url <<< "$s"
  if [[ ! -s "input_b37/$id.b37.bam.bai" ]]; then
    echo "[e2e] Fetching TOMM40 region of $id (b37 BAM)"
    samtools view -h -b -o "input_b37/$id.tmp.bam" "$url" "19:44903049-45903083"
    samtools addreplacerg -r "@RG\tID:$id\tSM:$id\tLB:lib1" -o "input_b37/$id.b37.bam" "input_b37/$id.tmp.bam"
    rm "input_b37/$id.tmp.bam"
    samtools index "input_b37/$id.b37.bam"
  fi
  if [[ ! -s "input_chr37/$id.GRCh37.bam.bai" ]]; then
    samtools view -H "input_b37/$id.b37.bam" | sed -E 's/SN:([0-9]+|X|Y|MT)([[:space:]])/SN:chr\1\2/' > "input_chr37/$id.hdr.sam"
    samtools reheader "input_chr37/$id.hdr.sam" "input_b37/$id.b37.bam" > "input_chr37/$id.GRCh37.bam"
    rm "input_chr37/$id.hdr.sam"
    samtools index "input_chr37/$id.GRCh37.bam"
  fi
done
rm -f ./*.bai ./*.crai ./*.gzi ./hs37d5.fa.gz.fai  # remote index copies left by htslib

# --- Helpers ----------------------------------------------------------------
check() {  # check <results dir> <sample ids...>
  local out="$1"; shift
  python - "$out" "$@" <<'EOF'
import gzip, sys
import pandas as pd
out, ids = sys.argv[1], sorted(sys.argv[2:])
df = pd.read_csv(f"{out}/predictions/tomm40_predictions_summary.tsv", sep="\t")
assert sorted(df.sample_id) == ids, df.sample_id.tolist()
assert df.tomm40_genotype.str.fullmatch(r"(S|L|VL)/(S|L|VL)").all(), df.tomm40_genotype.tolist()
assert (df.A1 <= df.A2).all()
for i in ids:
    # HipSTR may skip the locus (too few informative reads for stutter training); it is not used by the model
    lines = list(gzip.open(f"{out}/HipSTR/{i}.TOMM40polyT.maxflankindel09.vcf.gz", "rt"))
    assert any(l.startswith("#CHROM") for l in lines), f"HipSTR: invalid VCF for {i}"
    calls = [l for l in lines if not l.startswith("#")]
    assert len(calls) <= 1 and all(c.split("\t")[9].split(":")[0] not in (".", "./.") for c in calls), f"HipSTR call for {i}"
    print(f"HipSTR {i}: {'called' if calls else 'no call (locus skipped)'}")
    kmers = pd.read_csv(f"{out}/jellyfish/{i}/{i}.polyT_kmer.txt", sep="\t", header=None)
    assert list(kmers[0]) == list(range(3, 51)) and kmers[1].iloc[0] > 0, f"k-mer counts for {i}"
print(df.to_string(index=False))
EOF
}
genotypes() { cut -f1,7 "$1/predictions/tomm40_predictions_summary.tsv"; }
expect_fail() {  # expect_fail <message substring> <command...>
  local msg="$1"; shift
  if "$@" > err.log 2>&1; then echo "[e2e] FAIL: expected an error for: $*"; exit 1; fi
  grep -q -- "$msg" err.log || { echo "[e2e] FAIL: error message '$msg' not found:"; tail -5 err.log; exit 1; }
  echo "[e2e] OK rejects: $msg"
}

rm -rf results_*

# --- GRCh38 CRAMs: glob -----------------------------------------------------
echo "[e2e] GRCh38, --input_wgs glob"
$RUN --input_wgs "input/*.cram" --ref_fasta chr19.fa --genome_build GRCh38 --output_dir results_glob > run.log 2>&1 || { tail -30 run.log; exit 1; }
check results_glob HG00096 NA12878
ls results_glob | grep -q '^HG00096$' && { echo "[e2e] FAIL: temporary subset CRAM folder left behind"; exit 1; }

# --- single file, default build (GRCh38) and default output dir -------------
echo "[e2e] single file, defaults"
mkdir -p results_single && (cd results_single && $RUN --input_wgs ../input/NA12878.GRCh38.cram --ref_fasta ../chr19.fa > ../run.log 2>&1) || { tail -30 run.log; exit 1; }
check results_single/results NA12878

# --- sample table with custom IDs --------------------------------------------
echo "[e2e] --input_table"
printf 'sample_id\tpath\nS1\t%s\nS2\t%s\n' "$PWD/input/HG00096.GRCh38.cram" "$PWD/input/NA12878.GRCh38.cram" > samples.tsv
$RUN --input_table samples.tsv --ref_fasta chr19.fa --output_dir results_table > run.log 2>&1 || { tail -30 run.log; exit 1; }
check results_table S1 S2

# --- config file only ---------------------------------------------------------
echo "[e2e] --configfile"
printf 'input_table: "samples.tsv"\noutput_dir: "results_config"\ngenome_build: "GRCh38"\nref_fasta: "chr19.fa"\n' > test_config.yaml
$RUN --configfile test_config.yaml > run.log 2>&1 || { tail -30 run.log; exit 1; }
check results_config S1 S2

# --- b37, GRCh37 and hg19 BAMs ------------------------------------------------
echo "[e2e] b37 BAMs"
$RUN --input_wgs "input_b37/*.bam" --ref_fasta b37_19.fa --genome_build b37 --output_dir results_b37 > run.log 2>&1 || { tail -30 run.log; exit 1; }
check results_b37 HG00096 NA12878
for build in GRCh37 hg19; do
  echo "[e2e] $build BAMs"
  $RUN --input_wgs "input_chr37/*.bam" --ref_fasta chr37_19.fa --genome_build "$build" --output_dir "results_$build" > run.log 2>&1 || { tail -30 run.log; exit 1; }
  check "results_$build" HG00096 NA12878
  # same reads and sequence, only contig names differ: results must match b37
  diff <(genotypes results_b37) <(genotypes "results_$build") || { echo "[e2e] FAIL: $build differs from b37"; exit 1; }
  cmp -s results_b37/jellyfish/NA12878/NA12878.polyT_kmer.txt "results_$build/jellyfish/NA12878/NA12878.polyT_kmer.txt" || { echo "[e2e] FAIL: $build k-mers differ"; exit 1; }
done

# --- input errors ---------------------------------------------------------------
echo "[e2e] input errors"
expect_fail "No input files found" $RUN --input_wgs "input/none*.cram" --ref_fasta chr19.fa --output_dir results_err -n
expect_fail "genome_build must be one of" $RUN --input_wgs "input/*.cram" --ref_fasta chr19.fa --genome_build hg38 --output_dir results_err -n
printf 'sample_id\tpath\nS1\t%s\nS1\t%s\n' input/HG00096.GRCh38.cram input/NA12878.GRCh38.cram > dup.tsv
expect_fail "Duplicated sample IDs: S1" $RUN --input_table dup.tsv --ref_fasta chr19.fa --output_dir results_err -n
printf 'id\tfile\nS1\tx\n' > badcols.tsv
expect_fail "must have 'sample_id' and 'path'" $RUN --input_table badcols.tsv --ref_fasta chr19.fa --output_dir results_err -n
expect_fail "Cores must be a positive integer" $RUN --input_wgs "input/*.cram" --cores x
rm -rf results_err dup.tsv badcols.tsv err.log

echo "[e2e] GRCh38 vs b37 genotypes (different sequencing runs of the same samples):"
paste <(genotypes results_glob) <(genotypes results_b37 | cut -f2)
echo "[e2e] OK"
