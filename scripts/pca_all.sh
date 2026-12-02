#!/bin/bash
# PCA with every PC (one SLURM job). Submitted by run_pipeline.py after the run finishes.
# snpArcher's QC step only keeps the top 10 PCs (plink2 --pca 10) for its dashboard.
# This reruns plink2 on the same input with the same sample filters and asks for as
# many PCs as there are samples left after --mind (plink2 stops with "Too few samples"
# if asked for more), so all eigenvalues are written.
# Args: PLINK2 INPUT_VCF N_PCS MIND OUT_DIR
# Outputs (in OUT_DIR): plink_all.eigenval, plink_all.eigenvec, plink_all.log, pca_all_summary.txt
#SBATCH -t 4:00:00
#SBATCH -c 4
#SBATCH --mem=16G
set -euo pipefail

PLINK2=$1; VCF=$2; NPCS=$3; MIND=$4; OUT=$5
mkdir -p "$OUT"

# Same filters as snpArcher's QC "plink" rule (modules/qc/Snakefile), except --pca count
"$PLINK2" --vcf "$VCF" --pca "$NPCS" --out "$OUT/plink_all" \
    --vcf-half-call missing \
    --mind "$MIND" \
    --allow-extra-chr --autosome-num 95 \
    --const-fid --bad-freqs --threads 4

n_val=$(wc -l < "$OUT/plink_all.eigenval")
n_vec=$(( $(wc -l < "$OUT/plink_all.eigenvec") - 1 ))
{
    echo "PCA with all PCs"
    echo "made: $(date '+%Y-%m-%d %H:%M')"
    echo "input: $VCF"
    echo "PCs requested: $NPCS (samples left after --mind $MIND, from results/qc/plink.fam)"
    echo "eigenvalues written: $n_val"
    echo "samples in eigenvec: $n_vec"
    if [ "$n_val" = "$NPCS" ] && [ "$n_vec" = "$NPCS" ]; then
        echo "OK   one eigenvalue per sample"
    else
        echo "WARN counts don't match - see plink_all.log"
    fi
} | tee "$OUT/pca_all_summary.txt"
