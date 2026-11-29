# Gene-based dotplot of chromosome 4: Mh-0 vs TAIR10 (Col-0) and Mh-0 vs Taz-0.
# Uses syntenic (PASS) genes from the GENESPACE pan-gene table: one dot = one gene pair
# assigned to the same pan-gene entry. Mh-0 is on the x-axis, the other genome on the
# y-axis. A diagonal running downwards = inverted orientation.
# The hk4S inversion should appear as an inverted block at the start of Chr4 against
# Taz-0, but as a straight diagonal against TAIR10 (Mh-0 and Col-0 share the inversion).
# Outputs:
#   fig11_dotplot_chr4        all Mh-0 contigs on Chr4 (one panel per contig)
#   fig11b_dotplot_chr4_zoom  same, first 5 Mb of Chr4
#   fig11c_dotplot_<contig>   only the contig carrying the inversion

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

wd      <- "/data/users/awidmer/genome_annotation_course/output/comparisons/GENESPACE"
out_dir <- "/data/users/awidmer/genome_annotation_course/report/graphics"
focal   <- "Mh_0"
others  <- c("TAIR10", "Taz_0")
chrom   <- "Chr4"
contig  <- "contig_65"          # Mh-0 contig carrying the inversion (name as in the BED)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# fread cannot open .gz without R.utils (not in the container and not installable),
# so decompress with base R and let fread parse the text (separator auto-detected)
pg <- fread(text = readLines(gzfile(file.path(wd, "pangenes", "TAIR10_pangenes.txt.gz"))))
pg <- pg[flag == "PASS" & interpChr == chrom]
pg[, pos := (start + end) / 2 / 1e6]          # gene midpoint in Mb

mh  <- pg[genome == focal, .(pgID, mh_chr = chr, mh_pos = pos)]
oth <- pg[genome %in% others, .(pgID, genome, o_chr = chr, o_pos = pos)]
d   <- merge(mh, oth, by = "pgID", allow.cartesian = TRUE)
d[, genome := factor(genome, levels = others, labels = c("TAIR10 (Col-0)", "Taz-0"))]

# ---- 1. all Mh-0 contigs with a meaningful number of Chr4 genes, ordered along TAIR10 ----
keep <- d[genome == "TAIR10 (Col-0)", .(n = .N, med = median(o_pos)), by = mh_chr][n >= 50]
da <- d[mh_chr %in% keep$mh_chr]
da[, mh_chr := factor(mh_chr, levels = keep[order(med), mh_chr])]

cat("Gene pairs per contig and genome:\n"); print(da[, .N, by = .(genome, mh_chr)])

p <- ggplot(da, aes(mh_pos, o_pos)) +
  geom_point(size = 0.3, alpha = 0.6, colour = "#2166ac") +
  facet_grid(genome ~ mh_chr, scales = "free_x", space = "free_x") +
  labs(x = "Mh-0 contig position (Mb)", y = paste(chrom, "position (Mb)"),
       title = paste("Syntenic genes on", chrom, "- Mh-0 vs TAIR10 and Taz-0")) +
  theme_bw(base_size = 10) +
  theme(panel.spacing = unit(0.15, "lines"), strip.text.x = element_text(size = 7))

ggsave(file.path(out_dir, "fig11_dotplot_chr4.pdf"), p, width = 9, height = 5.5)
ggsave(file.path(out_dir, "fig11_dotplot_chr4.png"), p, width = 9, height = 5.5, dpi = 300)

# ---- 2. zoom on the first 5 Mb of Chr4 (hk4S region) in the other genome ----
pz <- p %+% da[o_pos <= 5] + labs(title = paste("Start of", chrom, "(first 5 Mb)"))
ggsave(file.path(out_dir, "fig11b_dotplot_chr4_zoom.pdf"), pz, width = 9, height = 5.5)
ggsave(file.path(out_dir, "fig11b_dotplot_chr4_zoom.png"), pz, width = 9, height = 5.5, dpi = 300)

# ---- 3. only the inversion contig ----
dc <- d[mh_chr == contig]
if (nrow(dc) == 0) {
  warning("No genes on ", contig, ". Contigs found: ", paste(unique(mh$mh_chr), collapse = ", "))
} else {
  pc <- ggplot(dc, aes(mh_pos, o_pos)) +
    geom_point(size = 0.8, alpha = 0.7, colour = "#2166ac") +
    facet_wrap(~ genome, ncol = 2, scales = "free_y") +
    labs(x = paste("Mh-0", contig, "position (Mb)"), y = paste(chrom, "position (Mb)"),
         title = paste("Mh-0", contig, "vs", chrom, "of TAIR10 and Taz-0")) +
    theme_bw(base_size = 10)
  ggsave(file.path(out_dir, paste0("fig11c_dotplot_", contig, ".pdf")), pc, width = 8, height = 4)
  ggsave(file.path(out_dir, paste0("fig11c_dotplot_", contig, ".png")), pc, width = 8, height = 4, dpi = 300)
}

message("saved fig11 dotplots to ", out_dir)