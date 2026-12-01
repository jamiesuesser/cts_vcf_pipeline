#!/bin/bash
# VCF quality stats + checks (one SLURM job). Submitted by run_pipeline.py after the run finishes.
# Args: VCF OUT_DIR BCFTOOLS_BIN [TARGETS_BED EXPECTED_IDS GROUPS_FILE MIN_DEPTH MAX_MISSING GROUP_NAME]
# Outputs (in OUT_DIR):
#   stats.txt            full `bcftools stats -s -` report
#   summary_numbers.tsv  overall counts (samples, records, SNPs, indels, ...)
#   tstv.tsv             Ts/Tv
#   per_sample.tsv       per sample: hom-ref, hom-alt, het, Ts, Tv, indels, mean depth, ..., missing
#   sites.tsv.gz         per site: CHROM POS TYPE QUAL DP QD FS MQ SOR F_MISSING MAF FILTER
#                        (passing sites are written as PASS; snpArcher leaves them as ".")
#   filter_counts.txt    number of sites per FILTER value
#   n_samples.txt        number of samples
#   vcf_check/           checks that the VCF is complete and sensible (was vcf_check.sh):
#     vcf_check.txt        report; every check line starts with OK or WARN
#     samples_in_vcf.txt, expected_samples.txt, sample_differences.txt
#     stats_pass.txt       bcftools stats on passing sites only
#     per_sample_pass.tsv  sample, group, mean_depth, het_rate, missing_frac (passing sites)
#     group_averages.txt, flagged_samples.tsv
#SBATCH -t 12:00:00
#SBATCH -c 4
#SBATCH --mem=16G
set -euo pipefail

VCF=$1; OUT=$2; BCFTOOLS=$3
BED=${4:-}; IDS=${5:-}; GRPFILE=${6:-}; MIN_DEPTH=${7:-6}; MAX_MISS=${8:-0.5}; GROUP_NAME=${9:-samples}
mkdir -p "$OUT"

# bcftools plugins (+fill-tags) live next to the binary in conda installs
export BCFTOOLS_PLUGINS="${BCFTOOLS_PLUGINS:-$(dirname "$BCFTOOLS")/../libexec/bcftools}"

"$BCFTOOLS" stats -s - --threads 4 "$VCF" > "$OUT/stats.txt"
grep '^SN'   "$OUT/stats.txt" | cut -f3- > "$OUT/summary_numbers.tsv"
grep '^TSTV' "$OUT/stats.txt" | cut -f3- > "$OUT/tstv.tsv"
grep '^PSC'  "$OUT/stats.txt" | cut -f3- > "$OUT/per_sample.tsv"

"$BCFTOOLS" +fill-tags "$VCF" -- -t F_MISSING,MAF \
  | "$BCFTOOLS" query -f '%CHROM\t%POS\t%TYPE\t%QUAL\t%INFO/DP\t%INFO/QD\t%INFO/FS\t%INFO/MQ\t%INFO/SOR\t%INFO/F_MISSING\t%INFO/MAF\t%FILTER\n' \
  | awk 'BEGIN{FS=OFS="\t"} $12=="." {$12="PASS"} {print}' \
  | gzip > "$OUT/sites.tsv.gz"

"$BCFTOOLS" query -l "$VCF" | wc -l > "$OUT/n_samples.txt"
zcat "$OUT/sites.tsv.gz" | cut -f12 | sort | uniq -c | sort -k1,1nr > "$OUT/filter_counts.txt"

# ------------------------------------------------------------------ checks
# A failing check is reported as WARN; it never stops the job.
C="$OUT/vcf_check"; mkdir -p "$C"
R="$C/vcf_check.txt"
: > "$R"
say() { echo "$*" | tee -a "$R"; }
say "VCF check: $VCF"
say "made: $(date '+%Y-%m-%d %H:%M')"

# 1. file intact + indexed
if gzip -t "$VCF" 2>/dev/null; then say "OK   file is intact (gzip test passed)"; else say "WARN file is damaged (gzip test failed)"; fi
if [ -e "$VCF.tbi" ] || [ -e "$VCF.csi" ]; then say "OK   index file present"; else say "WARN no .tbi/.csi index"; fi
say "     records: $("$BCFTOOLS" index -n "$VCF" 2>/dev/null || echo NA)"

# 2. samples match the run's sample sheet
"$BCFTOOLS" query -l "$VCF" | sort > "$C/samples_in_vcf.txt"
if [ -n "$IDS" ] && [ -s "$IDS" ]; then
    sort -u "$IDS" > "$C/expected_samples.txt"
    comm -3 "$C/expected_samples.txt" "$C/samples_in_vcf.txt" \
        | awk -F'\t' '$1!=""{print "missing_from_vcf\t"$1} $2!=""{print "not_in_sample_sheet\t"$2}' \
        > "$C/sample_differences.txt"
    n_vcf=$(wc -l < "$C/samples_in_vcf.txt"); n_exp=$(wc -l < "$C/expected_samples.txt")
    if [ -s "$C/sample_differences.txt" ]; then
        say "WARN samples differ: $n_vcf in VCF, $n_exp in sample sheet - see sample_differences.txt"
    else
        say "OK   samples: $n_vcf in VCF, same as the sample sheet"
    fi
else
    say "     samples: $(wc -l < "$C/samples_in_vcf.txt") in VCF (no sample list to compare)"
fi

# 3. FILTER counts (from the full site table above)
say "     sites per FILTER value:"
sed 's/^/       /' "$OUT/filter_counts.txt" | tee -a "$R"

# 4. no variants outside the target BED
if [ -n "$BED" ] && [ -s "$BED" ]; then
    n_out=$("$BCFTOOLS" view -H -T "^$BED" "$VCF" | wc -l || echo NA)
    if [ "$n_out" = 0 ]; then say "OK   no variants outside the target BED"; else say "WARN $n_out variants outside the target BED"; fi
fi

# 5. stats on passing sites (snpArcher writes passing sites as ".", so keep "." and PASS)
"$BCFTOOLS" view -f .,PASS --threads 4 -Ou "$VCF" | "$BCFTOOLS" stats -s - > "$C/stats_pass.txt"
say "     passing sites: $(grep -P '^SN\t0\tnumber of records:' "$C/stats_pass.txt" | cut -f4)"
say "     passing SNPs:  $(grep -P '^SN\t0\tnumber of SNPs:' "$C/stats_pass.txt" | cut -f4)"
say "     Ts/Tv (passing): $(grep -P '^TSTV\t0' "$C/stats_pass.txt" | cut -f5)"

# 6. per-sample table (passing sites). Group = column 2 of GROUPS_FILE (TSV with a
#    header, column 1 = sample ID), else GROUP_NAME.
awk -F'\t' -v def="$GROUP_NAME" -v gf="${GRPFILE:-/dev/null}" 'FILENAME==gf{if(FNR>1){gsub(/\r/,""); g[$1]=$2}; next}
  /^PSC/{called=$4+$5+$6; tot=called+$14
    grp=($3 in g)?g[$3]:def
    printf "%s\t%s\t%.1f\t%.4f\t%.4f\n",$3,grp,$10,(called?$6/called:0),(tot?$14/tot:0)}' \
  "${GRPFILE:-/dev/null}" "$C/stats_pass.txt" \
  | sort -u -k1,1 | (echo -e "sample\tgroup\tmean_depth\thet_rate\tmissing_frac"; cat) > "$C/per_sample_pass.tsv"

# 7. group averages
awk -F'\t' 'NR>1{n[$2]++; d[$2]+=$3; h[$2]+=$4; m[$2]+=$5}
  END{printf "%-12s %5s %10s %9s %9s\n","group","n","depth","het","missing";
      for(k in n) printf "%-12s %5d %10.1f %9.4f %9.4f\n",k,n[k],d[k]/n[k],h[k]/n[k],m[k]/n[k]}' \
  "$C/per_sample_pass.tsv" > "$C/group_averages.txt"
say "     group averages (passing sites):"
sed 's/^/       /' "$C/group_averages.txt" | tee -a "$R"

# 8. flagged samples
awk -F'\t' -v d="$MIN_DEPTH" -v m="$MAX_MISS" 'NR==1 || $3<d || $5>m' "$C/per_sample_pass.tsv" > "$C/flagged_samples.tsv"
n_flag=$(( $(wc -l < "$C/flagged_samples.tsv") - 1 ))
if [ "$n_flag" = 0 ]; then
    say "OK   no samples below ${MIN_DEPTH}x mean depth or above ${MAX_MISS} missing"
else
    say "WARN $n_flag sample(s) below ${MIN_DEPTH}x mean depth or above ${MAX_MISS} missing - see flagged_samples.tsv"
fi

echo "done: $OUT"
