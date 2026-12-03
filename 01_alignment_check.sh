#!/bin/bash
#SBATCH --job-name=LaxOa_alignQC
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/ad16566/Khyathi_data/logs/alignQC_%j.out
#SBATCH --error=/scratch/ad16566/Khyathi_data/logs/alignQC_%j.err
#SBATCH --mail-user=ad16566@uga.edu
#SBATCH --mail-type=END,FAIL

# STEP 1 - check the competitive alignment (GBS, Lakota x Oaxaca)
#   1. are all samples in sample_list.txt aligned? (missing / empty / unfinished .tmp)
#   2. alignments per sample (low-coverage libraries)
#   3. share of alignments per haplotype per sample
#      offspring ~50% Lakota / ~50% Oaxaca; a parent is ~95% one side
# Nothing is removed - this only writes tables.
# Submit:  sbatch 01_alignment_check_LaxOa.sh

set -euo pipefail

OUTDIR="/scratch/ad16566/Khyathi_data"
PAF="$OUTDIR/minimap2_results/paf"
QC="$OUTDIR/minimap2_results/qc"
SAMPLELIST="$OUTDIR/sample_list.txt"
mkdir -p "$QC"

#################################################################################
# 1. Completeness
#################################################################################
# expected sample names (same naming as the alignment script)
while read -r f; do basename "$f" .txt.trimmed_seqs.txt; done < "$SAMPLELIST" | sort > "$QC/expected.txt"

# finished, non-empty PAFs
ls "$PAF" | grep '\.filtered\.paf$' | sed 's/\.filtered\.paf$//' | sort > "$QC/done_all.txt"
find "$PAF" -name '*.filtered.paf' -empty -printf '%f\n' | sed 's/\.filtered\.paf$//' | sort > "$QC/empty.txt"
comm -23 "$QC/done_all.txt" "$QC/empty.txt" > "$QC/done.txt"

# expected but no finished PAF (never ran, failed or timed out)
comm -23 "$QC/expected.txt" "$QC/done_all.txt" > "$QC/missing.txt"
# half-written files left by killed tasks
ls "$PAF" | grep '\.tmp$' > "$QC/leftover_tmp.txt" || true

#################################################################################
# 2./3. Alignments and haplotype split per sample
#   target name = Genotype_Hap_Chr, e.g. Lakota_Mahan_Chr01, Oaxaca_Hap1_Chr05
#   Lakota_Major also has scaffolds in the reference -> counted separately
#################################################################################
SUM="$QC/alignment_summary.tsv"
printf "sample\tnAlign\tLakota_Mahan\tLakota_Major\tOaxaca_Hap1\tOaxaca_Hap2\tMajor_scaffold\tpctLakota\tpctMahan\tpctMajor\tpctHap1\tpctHap2\n" > "$SUM"

while read -r s; do
  awk -v s="$s" 'BEGIN{FS="\t"}
    { split($6, a, "_"); h = a[1] "_" a[2]
      if (a[3] ~ /^scaffold/) { sc++; next }
      c[h]++; t++ }
    END{
      lak = c["Lakota_Mahan"] + c["Lakota_Major"]
      p = (t > 0) ? 100 / t : 0
      printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.1f\t%.1f\t%.1f\t%.1f\t%.1f\n", s, t,
        c["Lakota_Mahan"], c["Lakota_Major"], c["Oaxaca_Hap1"], c["Oaxaca_Hap2"], sc,
        lak*p, c["Lakota_Mahan"]*p, c["Lakota_Major"]*p, c["Oaxaca_Hap1"]*p, c["Oaxaca_Hap2"]*p }' \
    "$PAF/${s}.filtered.paf" >> "$SUM"
done < "$QC/done.txt"

#################################################################################
# Report (also in the .out log)
#################################################################################
echo "================ COMPLETENESS ================"
echo "samples in sample_list.txt : $(wc -l < "$QC/expected.txt")"
echo "finished, non-empty PAFs   : $(wc -l < "$QC/done.txt")"
echo "empty PAFs                 : $(wc -l < "$QC/empty.txt")      -> $QC/empty.txt"
echo "missing PAFs               : $(wc -l < "$QC/missing.txt")      -> $QC/missing.txt"
echo "leftover .tmp files        : $(wc -l < "$QC/leftover_tmp.txt")      -> $QC/leftover_tmp.txt"
echo "PAFs not in sample_list    : $(comm -13 "$QC/expected.txt" "$QC/done_all.txt" | wc -l)"

echo
echo "================ ALIGNMENTS PER SAMPLE (MAPQ 60, chromosomes only) ================"
tail -n +2 "$SUM" | cut -f2 | sort -n | awk '{v[NR]=$1} END{
  printf "min %d | 10%% %d | 25%% %d | median %d | 75%% %d | 90%% %d | max %d\n",
    v[1], v[int(NR*.1)+1], v[int(NR*.25)+1], v[int(NR*.5)+1], v[int(NR*.75)+1], v[int(NR*.9)+1], v[NR] }'
echo
echo "20 samples with the fewest alignments:"
tail -n +2 "$SUM" | sort -t$'\t' -k2,2n | head -20 | cut -f1,2,8

echo
echo "================ % OF ALIGNMENTS TO LAKOTA (offspring ~50) ================"
tail -n +2 "$SUM" | awk -F'\t' '{b=int($8/10)*10; if(b==100)b=90; n[b]++}
  END{for(b=0;b<=90;b+=10) printf "%3d-%3d%%  %d\n", b, b+10, n[b]+0}'
echo
echo "Possible parents / off-type samples (Lakota < 20% or > 80%):"
tail -n +2 "$SUM" | awk -F'\t' '$8 < 20 || $8 > 80' | sort -t$'\t' -k8,8n | cut -f1,2,8-12 \
  | tee "$QC/possible_parents_offtypes.tsv"

echo
echo "Major scaffold share (median % of all MAPQ-60 hits):"
tail -n +2 "$SUM" | awk -F'\t' '{print 100*$7/($2+$7+1e-9)}' | sort -n | awk '{v[NR]=$1} END{printf "%.2f%%\n", v[int(NR/2)+1]}'

echo
echo "Full table: $SUM"