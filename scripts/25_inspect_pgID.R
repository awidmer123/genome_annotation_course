# Inspect one pan-gene entry (pgID) from the GENESPACE pan-gene table.
# Called by 25_inspect_pgID.sh: Rscript 25_inspect_pgID.R <pgID> <out_dir>
# Writes:
#   members.tsv     all genes of the entry in all genomes (flag, position, gene order)
#   mh0_ids.txt     Mh-0 gene IDs
#   tair10_ids.txt  TAIR10 gene IDs
# and prints whether the Mh-0 copies are neighbours (tandem array).

suppressPackageStartupMessages(library(data.table))

args   <- commandArgs(trailingOnly = TRUE)
pg_id  <- as.numeric(args[1])
outdir <- args[2]
wd     <- "/data/users/awidmer/genome_annotation_course/output/comparisons/GENESPACE"
focal  <- "Mh_0"

# fread cannot open .gz without R.utils, so decompress with base R
pg <- fread(text = readLines(gzfile(file.path(wd, "pangenes", "TAIR10_pangenes.txt.gz"))))
x  <- pg[pgID == pg_id][order(genome, chr, start)]
if (nrow(x) == 0) stop("pgID ", pg_id, " not found")

cat("== Members of pgID", pg_id, "==\n")
print(x[, .(genome, id, flag, chr, start, end, ord)], nrows = 200)

cat("\n== Copies per genome (all / PASS + array) ==\n")
print(x[, .(all = uniqueN(id), pass_array = uniqueN(id[flag %in% c("PASS", "array")])),
        by = genome])

# tandem check: are the Mh-0 copies consecutive in gene order on the same contig?
mh <- unique(x[genome == focal, .(id, chr, start, end, ord, flag)])[order(chr, ord)]
mh[, genes_between := ord - shift(ord) - 1, by = chr]
cat("\n== Mh-0 copies in gene order (genes_between = 0 means direct neighbours) ==\n")
print(mh)
n_contigs <- uniqueN(mh$chr)
max_gap   <- suppressWarnings(max(mh$genes_between, na.rm = TRUE))
if (n_contigs == 1 && is.finite(max_gap) && max_gap <= 2) {
  cat("-> All Mh-0 copies lie next to each other on", mh$chr[1], ": tandem array\n")
} else {
  cat("-> Mh-0 copies are spread (", n_contigs, "contig(s), max",
      max_gap, "genes in between): not a simple tandem array\n")
}

fwrite(x[, .(genome, id, flag, og, chr, start, end, ord)],
       file.path(outdir, "members.tsv"), sep = "\t")
writeLines(unique(mh$id), file.path(outdir, "mh0_ids.txt"))
writeLines(unique(x[genome == "TAIR10", id]), file.path(outdir, "tair10_ids.txt"))