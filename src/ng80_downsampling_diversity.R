#!/usr/bin/env Rscript
#
# NG80, Gini index and Shannon entropy of the downsampled libraries (NG80 vs sequencing depth),
# against two measures of depth: fragments mapped to the transcriptome (Salmon) and to the genome
# (QC table Mapped_fragments). One point per library (full samples and their random subsets),
# coloured by dataset batch. Writes a table with every value and one plot per metric and depth.
#
# Usage: Rscript src/ng80_downsampling_diversity.R <sampleinfo.tsv> <out_dir> <results_dir> [<results_dir> ...]
#   sampleinfo.tsv  tables/sampleinfo_all-batches.tsv (dataset_batch of each sample_id)
#   out_dir         created if missing; gets ng80_downsampling_metrics.tsv and
#                   ng80_downsampling_{ng80,gini,shannon}_vs_{transcriptome,genome}.{png,svg}
#   results_dir     fl-rnaseq outdir(s): star_salmon/salmon.merged.gene_counts.tsv,
#                   star_salmon/<sample>/aux_info/meta_info.json and Flomics_QC/QC_table.tsv are read
#
# Subsets are named <sample_id>_p<proportion>_i<seed> (fl-download-fastq --downsample).
# Run from the root of the repo (reads src/dataset_mappings.json).

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript src/ng80_downsampling_diversity.R <sampleinfo.tsv> <out_dir> <results_dir> [<results_dir> ...]")
}
sampleinfo_file <- args[1]
out_dir         <- args[2]
results_dirs    <- args[-(1:2)]

if (!"Arial" %in% systemfonts::system_fonts()$family) {
  stop("Arial is not installed")
}

source("src/load_dataset_mappings.R")
ds_maps <- load_dataset_mappings("src/dataset_mappings.json")

# Same computation as src/ng80.R
ng80 <- function(counts) {
  counts <- counts[!is.na(counts)]
  counts <- sort(counts, decreasing = TRUE)
  length(which(cumsum(counts) <= 0.8 * sum(counts))) + 1
}

# Same functions as src/diversity_scatterplots.R (shannon_vegan, gini_ineq)
shannon <- function(counts) {
  counts <- counts[!is.na(counts) & counts >= 0]
  vegan::diversity(counts, index = "shannon")
}
gini <- function(counts) {
  counts <- counts[!is.na(counts) & counts >= 0]
  if (length(counts) == 0 || sum(counts) == 0) return(NA)
  ineq::Gini(counts)
}

# All genes, spike-ins included: the gene set of the published NG80 values
# (tables/genes_contributing_to_percentage_reads_no_spike_ins.tsv) and of diversity_scatterplots.R.
per_run <- lapply(results_dirs, function(dir) {
  counts <- fread(file.path(dir, "star_salmon", "salmon.merged.gene_counts.tsv"), sep = "\t")
  samples <- setdiff(names(counts), c("gene_id", "gene_name"))
  # Salmon quantifies STAR's transcriptome BAM: num_processed is the fragments mapped to the transcriptome
  depth <- vapply(samples, function(s) {
    jsonlite::fromJSON(file.path(dir, "star_salmon", s, "aux_info", "meta_info.json"))$num_processed
  }, numeric(1))
  # Fragments on the genome, primary alignments without duplicates (bedtools module, samtools -F3332)
  qc <- read.delim(file.path(dir, "Flomics_QC", "QC_table.tsv"), check.names = FALSE)
  data.frame(
    library            = samples,
    run_dir            = dir,
    transcriptome_reads = unname(depth),
    genome_fragments   = qc$Mapped_fragments[match(samples, qc$Sample)],
    ng80               = vapply(samples, function(s) ng80(counts[[s]]), numeric(1)),
    gini               = vapply(samples, function(s) gini(counts[[s]]), numeric(1)),
    shannon            = vapply(samples, function(s) shannon(counts[[s]]), numeric(1)),
    row.names          = NULL
  )
})
data <- do.call(rbind, per_run)
if (anyNA(data$genome_fragments)) {
  stop("No Mapped_fragments in the QC table for: ", paste(data$library[is.na(data$genome_fragments)], collapse = ", "))
}
if (anyDuplicated(data$library)) {
  stop("Libraries in more than one results_dir: ", paste(unique(data$library[duplicated(data$library)]), collapse = ", "))
}

subset_re <- "^(.+)_p(0\\.[0-9]+)_i([0-9]+)$"
is_subset <- grepl(subset_re, data$library)
data$sample_id  <- sub(subset_re, "\\1", data$library)
data$proportion <- 1
data$seed       <- NA_integer_
data$proportion[is_subset] <- as.numeric(sub(subset_re, "\\2", data$library[is_subset]))
data$seed[is_subset]       <- as.integer(sub(subset_re, "\\3", data$library[is_subset]))

sampleinfo <- read.delim(sampleinfo_file, sep = "\t", fileEncoding = "UTF-8")
data$dataset_batch <- sampleinfo$dataset_batch[match(data$sample_id, sampleinfo$sample_id)]
if (anyNA(data$dataset_batch)) {
  stop("No dataset_batch in ", sampleinfo_file, " for: ", paste(unique(data$sample_id[is.na(data$dataset_batch)]), collapse = ", "))
}
unmapped <- setdiff(data$dataset_batch, names(ds_maps$datasetsPalette))
if (length(unmapped) > 0) {
  stop("dataset_batch without a colour in dataset_mappings.json: ", paste(unmapped, collapse = ", "))
}

data <- data[order(match(data$dataset_batch, ds_maps$core_order), data$sample_id, -data$proportion, data$seed), ]
# Label and colour of each batch so the table alone is enough to redraw the plots
data$dataset_label  <- unname(ds_maps$datasetsLabels[data$dataset_batch])
data$dataset_colour <- unname(ds_maps$datasetsPalette[data$dataset_batch])
# fl-rnaseq run name: the results dir, or its parent when it is called results/
data$run <- basename(normalizePath(data$run_dir))
data$run <- ifelse(data$run == "results", basename(dirname(normalizePath(data$run_dir))), data$run)
cols <- c("library", "sample_id", "dataset_batch", "dataset_label", "dataset_colour", "proportion",
          "transcriptome_reads", "genome_fragments", "ng80", "gini", "shannon", "run")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.table(data[, cols], file.path(out_dir, "ng80_downsampling_metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat("Libraries:", nrow(data), "from", length(unique(data$sample_id)), "samples\n")

present_batches <- ds_maps$core_order[ds_maps$core_order %in% data$dataset_batch]
data$dataset_batch <- factor(data$dataset_batch, levels = present_batches)

metrics <- list(
  ng80    = list(label = "NG80",                               log_y = TRUE),
  gini    = list(label = "Gini index",                         log_y = FALSE),
  shannon = list(label = "Shannon entropy (natural logarithm)", log_y = FALSE)
)

depths <- list(
  transcriptome = list(col = "transcriptome_reads", label = "Reads mapped to the transcriptome (millions)"),
  genome        = list(col = "genome_fragments",    label = "Fragments mapped to the genome (millions)")
)

for (d in names(depths)) for (m in names(metrics)) {
  data$depth <- data[[depths[[d]]$col]]
  # The line joins each sample's depths (mean of the two seeds per proportion)
  path <- aggregate(data[[m]], by = list(sample_id = data$sample_id, dataset_batch = data$dataset_batch,
                                         depth = ave(data$depth, data$sample_id, data$proportion)),
                    FUN = mean)
  names(path)[names(path) == "x"] <- m

  p <- ggplot(data, aes(x = depth / 1e6, y = .data[[m]], colour = dataset_batch)) +
    geom_line(data = path, aes(group = sample_id), linewidth = 0.3, alpha = 0.6) +
    geom_point(size = 1.4, alpha = 0.8, stroke = 0) +
    scale_x_log10(labels = label_number(drop0trailing = TRUE)) +
    annotation_logticks(sides = if (metrics[[m]]$log_y) "bl" else "b", linewidth = 0.3, colour = "grey50") +
    scale_colour_manual(values = ds_maps$datasetsPalette[present_batches],
                        labels = ds_maps$datasetsLabels[present_batches],
                        breaks = present_batches) +
    labs(x = depths[[d]]$label, y = metrics[[m]]$label, colour = "Dataset") +
    theme_minimal(base_size = 12, base_family = "Arial") +
    theme(
      axis.title        = element_text(face = "bold"),
      legend.title      = element_text(face = "bold"),
      legend.text       = element_text(size = 8),
      legend.key.height = unit(0.8, "lines"),
      panel.grid.minor  = element_blank(),
      plot.background   = element_rect(fill = "white", colour = "white")
    ) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2.5, alpha = 1, linewidth = 0)))
  if (metrics[[m]]$log_y) {
    p <- p + scale_y_log10(labels = label_comma())
  }

  out <- file.path(out_dir, paste0("ng80_downsampling_", m, "_vs_", d))
  ggsave(paste0(out, ".png"), p, width = 8, height = 6, dpi = 600, device = ragg::agg_png)
  ggsave(paste0(out, ".svg"), p, width = 8, height = 6, device = svglite::svglite)
}
