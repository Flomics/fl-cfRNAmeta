#!/usr/bin/env Rscript
#
# Scatter plot of NG80 against sequencing depth (reads mapped to the genome), one point per
# sample, coloured by dataset batch. Prints the overall and per-batch Spearman correlations.
#
# Usage: Rscript src/ng80_vs_mapped_reads.R <sampleinfo.tsv> <per_sample_metadata.tsv> <ng80.tsv> <out_dir>
#   sampleinfo.tsv           snakeDA sampleinfo, e.g. tables/sampleinfo_all-batches.tsv
#   per_sample_metadata.tsv  tables/cfRNA-meta_per_sample_metadata.tsv
#   ng80.tsv                 tables/genes_contributing_to_percentage_reads_no_spike_ins.tsv
#   out_dir                  created if missing; gets ng80_vs_mapped_reads.{png,svg}
#
# Run from the root of the repo (reads src/dataset_mappings.json).

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript src/ng80_vs_mapped_reads.R <sampleinfo.tsv> <per_sample_metadata.tsv> <ng80.tsv> <out_dir>")
}
sampleinfo_file <- args[1]
metadata_file   <- args[2]
ng80_file       <- args[3]
out_dir         <- args[4]

if (!"Arial" %in% systemfonts::system_fonts()$family) {
  stop("Arial is not installed")
}

source("src/load_dataset_mappings.R")
ds_maps <- load_dataset_mappings("src/dataset_mappings.json")

data     <- read.delim(sampleinfo_file, sep = "\t", fileEncoding = "UTF-8")
metadata <- read.delim(metadata_file, sep = "\t", fill = TRUE)

# The sampleinfo has more samples than the filtered study set; keep the metadata's.
data <- merge(data[data$sample_id %in% metadata$run, ],
              metadata[, c("run", "dataset_batch")],
              by.x = "sample_id", by.y = "run", suffixes = c("_sampleinfo", ""))
cat("Samples:", nrow(data), "\n")

# STAR unique + multi-mapped: every read placed on the genome, the same denominator
# boxplots_fig2.R uses for the multimapping percentage.
data$mapped_reads <- data$number_of_uniquely_mapped_reads + data$number_of_multimapped_reads
# NG80 from the raw-count table, as in the Figure 2 boxplot (boxplots_fig2.R). The sampleinfo's
# own NG80 column differs from it by a few genes in ~10% of samples.
ng80_table <- read.delim(ng80_file, sep = "\t")
data$ng80 <- ng80_table$number_of_genes_contributing_to_80._of_reads[
  match(data$sample_name, ng80_table$Sample)]
if (anyNA(data$ng80)) {
  stop(sum(is.na(data$ng80)), " samples have no NG80 in ", ng80_file)
}

present_batches <- ds_maps$core_order[ds_maps$core_order %in% data$dataset_batch]
data$dataset_batch <- factor(data$dataset_batch, levels = present_batches)

# Spearman is rank-based, so it is the same on the log axes as on the raw values.
overall <- cor.test(data$mapped_reads, data$ng80, method = "spearman", exact = FALSE)
cat(sprintf("Overall Spearman rho = %.3f, p = %.2g\n", overall$estimate, overall$p.value))

per_batch <- do.call(rbind, lapply(split(data, data$dataset_batch), function(d) {
  if (nrow(d) < 3) return(NULL)
  ct <- cor.test(d$mapped_reads, d$ng80, method = "spearman", exact = FALSE)
  data.frame(dataset_batch = d$dataset_batch[1], n = nrow(d),
             rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 2))
}))
cat("\nPer-batch Spearman correlations:\n")
print(per_batch, row.names = FALSE)

cor_label <- sprintf("Spearman ρ = %.2f", overall$estimate)

p <- ggplot(data, aes(x = mapped_reads, y = ng80, colour = dataset_batch)) +
  geom_point(size = 1.2, alpha = 0.75, stroke = 0) +
  # -Inf/Inf positions become NaN on log scales, so anchor to the data range instead.
  annotate("text", x = min(data$mapped_reads), y = max(data$ng80), label = cor_label,
           hjust = 0, vjust = 1, size = 3.5, family = "Arial") +
  scale_x_log10(labels = label_number(scale_cut = cut_short_scale())) +
  scale_y_log10(labels = label_comma()) +
  annotation_logticks(sides = "bl", linewidth = 0.3, colour = "grey50") +
  scale_colour_manual(values = ds_maps$datasetsPalette[present_batches],
                      labels = ds_maps$datasetsLabels[present_batches],
                      breaks = present_batches) +
  labs(x = "Reads mapped to the human genome", y = "NG80", colour = "Dataset") +
  theme_minimal(base_size = 12, base_family = "Arial") +
  theme(
    axis.title       = element_text(face = "bold"),
    legend.title     = element_text(face = "bold"),
    legend.text      = element_text(size = 8),
    legend.key.height = unit(0.8, "lines"),
    panel.grid.minor = element_blank(),
    plot.background  = element_rect(fill = "white", colour = "white")
  ) +
  # Larger, opaque legend keys: the points themselves are small and translucent.
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2.5, alpha = 1)))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(out_dir, "ng80_vs_mapped_reads.png"), p,
       width = 8, height = 6, dpi = 600, device = ragg::agg_png)
ggsave(file.path(out_dir, "ng80_vs_mapped_reads.svg"), p,
       width = 8, height = 6, device = svglite::svglite)
