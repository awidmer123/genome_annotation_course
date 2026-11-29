#!/bin/bash
#SBATCH --job-name=dotplot_chr4
#SBATCH --partition=pibu_el8
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=logs/24_%x_%j.out
#SBATCH --error=logs/24_%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=andri.widmer@unifr.ch

# Gene-based dotplot of Chr4 (Mh-0 vs TAIR10 and Taz-0) from the GENESPACE pan-gene table.
# Submit from the project root: sbatch scripts/24_dotplot_chr4.sh
set -euo pipefail

WORKDIR=/data/users/$USER/genome_annotation_course
COURSEDIR=/data/courses/genome_annotation_resources/2026

cd "$WORKDIR"
apptainer exec --cleanenv --bind "$WORKDIR" --bind "$COURSEDIR" --pwd "$WORKDIR" \
    "$COURSEDIR/containers/Annotation_analysis_R4.4.sif" \
    Rscript --vanilla scripts/24_dotplot_chr4.R