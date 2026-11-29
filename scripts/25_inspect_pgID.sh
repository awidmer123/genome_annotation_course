#!/bin/bash
#SBATCH --job-name=inspect_pgID
#SBATCH --partition=pibu_el8
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=logs/25_%x_%j.out
#SBATCH --error=logs/25_%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=andri.widmer@unifr.ch

# Inspect one copy-variable pan-gene entry: members, tandem arrangement in Mh-0,
# TAIR10 function, and UniProt function / Pfam / GO / AED / protein length of each Mh-0 copy.
# Submit from the project root:  sbatch scripts/25_inspect_pgID.sh 16400
# Result: output/comparisons/pgID_<id>/summary.txt (also printed to the log)
set -euo pipefail

PGID=${1:-16400}

WORKDIR=/data/users/$USER/genome_annotation_course
COURSEDIR=/data/courses/genome_annotation_resources/2026
FINALDIR="$WORKDIR/output/09_MAKER/final"
FUNC_GFF="$WORKDIR/output/comparisons/filtered.genes.Uniprot.gff3"
PROTEINS="$FINALDIR/assembly.all.maker.proteins.fasta.renamed.filtered.fasta"
TAIR10_PEP="$COURSEDIR/data/TAIR10_pep_20110103_representative_gene_model"
ANALYSIS_SIF="$COURSEDIR/containers/Annotation_analysis_R4.4.sif"
OUT="$WORKDIR/output/comparisons/pgID_${PGID}"
mkdir -p "$OUT"
cd "$WORKDIR"

{
echo "########## pan-gene entry $PGID ##########"
echo

# 1. members, copy numbers and tandem check (R)
apptainer exec --cleanenv --bind "$WORKDIR" --bind "$COURSEDIR" --pwd "$WORKDIR" "$ANALYSIS_SIF" \
    Rscript --vanilla scripts/25_inspect_pgID.R "$PGID" "$OUT"

# 2. TAIR10 function (from the description in the TAIR10 protein FASTA headers)
echo
echo "== TAIR10 gene(s) and description =="
while read -r tid; do
    [[ -z "$tid" ]] && continue
    grep -m1 "^>${tid}" "$TAIR10_PEP" | sed 's/^>//' || echo "$tid: no header found"
    echo "   https://www.arabidopsis.org/locus?name=${tid%%.*}"
done < "$OUT/tair10_ids.txt"

# 3. each Mh-0 copy: UniProt function, Pfam, GO, AED (from the functional GFF) + protein length
echo
echo "== Mh-0 copies: function, domains, AED, protein length =="
while read -r gid; do
    [[ -z "$gid" ]] && continue
    echo "--- $gid"
    grep -P "\tmRNA\t.*ID=${gid}-R[A-Z]+;" "$FUNC_GFF" | cut -f9 | tr ';' '\n' \
        | grep -E "^(ID|Note|Dbxref|Ontology_term|_AED)=" | sed 's/^/   /' \
        || echo "   (no mRNA found in functional GFF)"
    awk -v g="$gid" '/^>/{if(id!="")print id, len; id=""; len=0;
                          split(substr($1,2),a," "); if(a[1] ~ "^"g"-R") id=a[1]; next}
                     id!=""{len+=length($0)}
                     END{if(id!="")print id, len}' "$PROTEINS" \
        | awk '{print "   protein length " $1 ": " $2 " aa"}'
done < "$OUT/mh0_ids.txt"

echo
echo "Members table: $OUT/members.tsv"
} 2>&1 | tee "$OUT/summary.txt"