# ============================================================================
# Differential Transcript Usage: youth vs adult, controlling for study
# Salmon -> SummarizedExperiment -> edgeR (version 4) pipeline
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(edgeR)
  library(data.table)
  library(SummarizedExperiment)
})

# ---------------------------------------------------------
# 1. Set import paths and metadata
# ---------------------------------------------------------
salmon_base <- "/Volumes/OGVFB_BG/EiaD_2026/salmon_quant/"
salmon_dirs <- list.dirs(salmon_base, recursive = FALSE)

nmeta <- data.table::fread('paper/2026/analysis/data/2026_05_28_EiaD.meta.tsv.gz')

nmeta_filter <- nmeta %>%
  filter(sample_accession %in% basename(salmon_dirs)) %>%
  filter(Organism == 'Homo sapiens', Tissue == 'Retina') %>%
  filter(is.na(Perturbation) | Perturbation == 'MGS 1')

nmeta_filter <- nmeta_filter %>%
  mutate(Age = case_when(Source %in% c("Organoid", "ESC") ~ 'Fetal', TRUE ~ Age))

nmeta_filter$study_accession <- factor(nmeta_filter$study_accession)
nmeta_filter$Age <- factor(nmeta_filter$Age, levels = c("Adult", "Fetal"))

# ---------------------------------------------------------
# 2. Read in counts / bootstraps using catchSalmon
# ---------------------------------------------------------
y <- catchSalmon(paste0(salmon_base, nmeta_filter$sample_accession))

# ---------------------------------------------------------
# 3. Extract Transcript Annotations
# ---------------------------------------------------------
anno <- data.table::fread(paste0(salmon_base, nmeta_filter$sample_accession[1], "/quant.sf"))
anno$Gene     <- sapply(anno$Name, function(x) strsplit(x, '\\|')[[1]][6])
anno$GeneID   <- sapply(anno$Name, function(x) strsplit(x, '\\|')[[1]][2])
anno$Transcript <- sapply(anno$Name, function(x) strsplit(x, '\\|')[[1]][1])

# ---------------------------------------------------------
# 4. Build SummarizedExperiment Object
# ---------------------------------------------------------
se <- SummarizedExperiment(
  assays = list(counts = y$counts / y$annotation$Overdispersion,
                raw_counts = y$counts),
  rowData = DataFrame(
    TXNAME = anno$Transcript,
    GENEID = anno$GeneID,
    Gene   = anno$Gene,
    Length = anno$Length,
    EffectiveLength = anno$EffectiveLength
  ),
  colData = nmeta_filter
)

# Add in Transcript Fraction

# pull counts and tx length
counts_mat <- assays(se)$raw_counts
eff_len <- rowData(se)$EffectiveLength

# scale counts by length (long tx, more reads on average)
length_adjusted_counts <- counts_mat / eff_len

# sum collapse to gene level
gene_totals <- rowsum(length_adjusted_counts, group = rowData(se)$GENEID)
gene_totals_aligned <- gene_totals[rowData(se)$GENEID, ]

# transcript fraction time!
transcript_fractions <- length_adjusted_counts / gene_totals_aligned
transcript_fractions[is.nan(transcript_fractions)] <- 0

# load into SE
assay(se, "tx_fraction") <- transcript_fractions


stopifnot(!anyNA(rowData(se)$GENEID)) # All transcripts must map to a gene

# ---------------------------------------------------------
# 5. Filter (Expressed & Multi-isoform genes)
# ---------------------------------------------------------
keep_expr <- filterByExpr(se, group = se$Age)
se_filter <- se[keep_expr, ]
dim(se_filter)

tx_per_gene <- table(rowData(se_filter)$GENEID)
multi_tx_genes <- names(tx_per_gene)[tx_per_gene >= 2]
se_filter <- se_filter[rowData(se_filter)$GENEID %in% multi_tx_genes, ]

message("Retained ", nrow(se_filter), " transcripts across ",
        length(unique(rowData(se_filter)$GENEID)), " multi-isoform genes")

# ---------------------------------------------------------
# 6. Normalize Library Sizes
# ---------------------------------------------------------
# normLibSizes only returns a DGEList
dge <- normLibSizes(se_filter)

# ---------------------------------------------------------
# 7. Design Matrix
# ---------------------------------------------------------
design <- model.matrix(~ study_accession + Age, data = colData(se_filter))
colnames(design) <- make.names(colnames(design))
coef_of_interest <- grep("^Age", colnames(design), value = TRUE)
stopifnot(length(coef_of_interest) == 1L)
message("Testing coefficient: ", coef_of_interest)

qr_d <- qr(design)
stopifnot(qr_d$rank == ncol(design))

# ---------------------------------------------------------
# 8. Dispersion & QL Fit
# ---------------------------------------------------------

dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design, robust = TRUE)

# ---------------------------------------------------------
# 9. diffSpliceDGE (DTU Analysis)
# ---------------------------------------------------------
sp <- diffSpliceDGE(
  fit,
  coef   = coef_of_interest,
  geneid = "GENEID",
  exonid = "TXNAME"
)

topsplice_simes <- topSpliceDGE(sp, test = "Simes", number = Inf)
topsplice_gene   <- topSpliceDGE(sp, test = "gene",  number = Inf)
topsplice_exon   <- topSpliceDGE(sp, test = "exon",  number = Inf)

# ---------------------------------------------------------
# 10. Transcript-level DE
# ---------------------------------------------------------
qlf_tx <- glmQLFTest(fit, coef = coef_of_interest)
tx_de  <- topTags(qlf_tx, n = Inf, sort.by = "PValue")$table

# ---------------------------------------------------------
# 11. Gene-level DE (Summarized Experiment Approach)
# ---------------------------------------------------------
all_gene_lookup <- rowData(se)$GENEID
gene_counts <- rowsum(assay(se, 'raw_counts'), group = all_gene_lookup, reorder = FALSE, na.rm = FALSE)
gene_counts <- gene_counts[!is.na(rownames(gene_counts)), ]

# Build gene-level SummarizedExperiment
se_g <- SummarizedExperiment(
  assays = list(counts = gene_counts),
  rowData = DataFrame(
    GeneID = rownames(gene_counts),
    Gene = unique(data.frame(GeneID = rowData(se)$GENEID,
                             Gene = rowData(se)$Gene))[match(rownames(gene_counts),
                                                             unique(data.frame(GeneID = rowData(se)$GENEID,
                                                                               Gene = rowData(se)$Gene))$GeneID), "Gene"]
  ),
  colData = colData(se)
)

se_g <- se_g[filterByExpr(se_g, group = se_g$Age), ]
dge_g <- normLibSizes(se_g)
dge_g <- estimateDisp(dge_g, design)
fit_g   <- glmQLFit(dge_g, design, robust = TRUE)
qlf_g   <- glmQLFTest(fit_g, coef = coef_of_interest)
gene_de <- topTags(qlf_g, n = Inf, sort.by = "PValue")$table


# ----------------------------
# 12. Output
# ----------------------------

# write se
saveRDS(se, file = 'paper/2026/analysis/data/eiad_retina_adult_fetal.se.rds')


# gene_de is gene level differential expression
# tx_de is transcript level differential expression
# topslice_exon is transcript level differential usage that reports which
#   transcript is differentially used
# topslice_gene and topslice_simes are two different metrics which report
#   which genes have differential transcript usage

fdr_threshold <- 0.05
# merging tables together and doing a quick categorization
pan_diff_table <- topsplice_gene |> select(GENEID, Gene,  FDR.ts_gene = FDR) |>
  inner_join(topsplice_simes |> select(GENEID, FDR.ts_simes = FDR), by = 'GENEID') |>
  inner_join(topsplice_exon |> select(GENEID, TXNAME, FDR.ts_exon = FDR, logFC.ts_exon = logFC), by = 'GENEID') |>
  left_join(gene_de |> select(GENEID = GeneID, logFC.gene_de = logFC, FDR.gene_de = FDR), by = 'GENEID') |>
  left_join(tx_de |> select(TXNAME, logFC.gtx_de = logFC, FDR.tx_de = FDR), by = 'TXNAME') |>
  mutate(
    Gene_DTU_Sig = (FDR.ts_simes < fdr_threshold) | (FDR.ts_gene < fdr_threshold),

    Category = case_when(
      FDR.gene_de < fdr_threshold & !Gene_DTU_Sig ~ "DE only (No DTU)",
      FDR.gene_de < fdr_threshold & Gene_DTU_Sig  ~ "Both (DE + DTU)",
      FDR.gene_de >= fdr_threshold & Gene_DTU_Sig ~ "DTU only (No DE)",
      TRUE ~ "None")) |>
  as_tibble()

out <- list(pan_diff_table, gene_de, tx_de, topsplice_exon, topsplice_gene, topsplice_simes)
names(out) <- c('pan_diff_table', 'gene_de', 'tx_de', 'topsplice_exon', 'topsplice_gene', 'topsplice_simes')
saveRDS(out, file = 'paper/2026/analysis/data/eiad_retina_adult_vs_fetal_tx_diff.rds')
