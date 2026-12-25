# ============================================================================
# Differential Transcript Usage: youth vs adult, controlling for study
# Salmon (with bootstraps) -> edgeR catchSalmon -> diffSpliceDGE
# ============================================================================
#
# Requires per-sample Salmon output produced with bootstraps, e.g.
#   salmon quant ... --numBootstraps 100 ...
# (Gibbs sampling --numGibbsSamples also works.)
#
# Inputs expected:
#   - samples.csv:  sample_id, age_group ("youth"/"adult"), study, salmon_dir
#   - tx2gene.csv:  TXNAME, GENEID
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(edgeR)          # >= 4.0 for catchSalmon + diffSpliceDGE
  library(data.table)
})

# ---------------------------------------------------------
# 1. Set import paths and metadata
# ---------------------------------------------------------
salmon_base <- "/Volumes/OGVFB_BG/EiaD_2026/salmon_quant/"
salmon_dirs <- list.dirs(salmon_base, recursive = FALSE)
# Create or load your metadata
# Must contain columns for the samples, the covariate (Study), and the condition (AgeGroup)
nmeta <- data.table::fread('paper/2026/analysis/data/2026_05_28_EiaD.meta.tsv.gz')

# filter to:
# exists in salmon_dirs
# Retina (not AMD)
nmeta_filter <- nmeta %>%
  filter(sample_accession %in% basename(salmon_dirs)) %>%
  filter(Organism == 'Homo sapiens', Tissue == 'Retina') %>%
  filter(is.na(Perturbation) | Perturbation == 'MGS 1')
# set organoid and ESC as fetal
nmeta_filter <- nmeta_filter %>% mutate(Age = case_when(Source %in% c("Organoid", "ESC") ~ 'Fetal',
                                                        TRUE ~ Age))
# Set factors (ensure the control/reference group is first)
nmeta_filter$study_accession <- factor(nmeta_filter$study_accession)
nmeta_filter$Age <- factor(nmeta_filter$Age, levels = c("Adult", "Fetal"))


# ---------------------------------------------------------
# 2. read in counts / bootstraps
# ---------------------------------------------------------
# catchSalmon reads the counts and uses the bootstraps to capture quantification uncertainty
y <- catchSalmon(paste0(salmon_base, nmeta_filter$sample_accession))

# ---------------------------------------------------------
# 3. Add Transcript-to-Gene Mapping
# ---------------------------------------------------------

anno <- data.table::fread(paste0(salmon_base, nmeta_filter$sample_accession[1], "/quant.sf"))
anno$Gene <- sapply(anno$Name,function(x) strsplit(x,'\\|')[[1]][6])
anno$GeneID <- sapply(anno$Name,function(x) strsplit(x,'\\|')[[1]][2])
anno$Transcript <- sapply(anno$Name,function(x) strsplit(x,'\\|')[[1]][1])


# ---------------------------------------------------------
# 4. Build DGEList; divide counts by per-tx overdispersion
# ---------------------------------------------------------

dge <- DGEList(counts=y$counts/y$annotation$Overdispersion,
               samples = nmeta_filter,
               genes = data.frame(TXNAME = anno$Transcript,
                                  GENEID = anno$Gene,
                                  ENSEMBL = anno$GeneID,
                                  Length = anno$Length ,
                                  EffectiveLength = anno$EffectiveLength))

stopifnot(!anyNA(dge$genes$GENEID))

# ---------------------------------------------------------
# 5. Filter
# ---------------------------------------------------------
# For DTU, also drop genes with only one expressed transcript (nothing to test).
keep_expr <- filterByExpr(dge, group = nmeta_filter$Age)
dge <- dge[keep_expr, , keep.lib.sizes = FALSE]
dim(dge)


tx_per_gene <- table(dge$genes$ENSEMBL)
multi_tx_genes <- names(tx_per_gene)[tx_per_gene >= 2]
dge <- dge[dge$genes$ENSEMBL %in% multi_tx_genes, , keep.lib.sizes = FALSE]
message("Retained ", nrow(dge), " transcripts across ",
        length(unique(dge$genes$ENSEMBL)), " multi-isoform genes")

# ---------------------------------------------------------
# 6. Normalize
# ---------------------------------------------------------
dge <- normLibSizes(dge)

# ---------------------------------------------------------
# 7. Design: control for study, test age_group
# ---------------------------------------------------------
# Using ~ study_accession + Age puts Age last; its coefficient is the contrast
# of interest (youth vs adult), already adjusted for study.
design <- model.matrix(~ study_accession + Age, data = nmeta_filter)
colnames(design) <- make.names(colnames(design))
coef_of_interest <- grep("^Age", colnames(design), value = TRUE)
stopifnot(length(coef_of_interest) == 1L) # safety
message("Testing coefficient: ", coef_of_interest)

# Quick sanity check: design is full rank and study isn't confounded with age.
qr_d <- qr(design)
stopifnot(qr_d$rank == ncol(design))

# ---------------------------------------------------------
# 8. Dispersion + QL fit
# ---------------------------------------------------------
# "the quasi-likelihood (QL) pipeline provides strict error rate control
# by accounting for the uncertainty associated with the dispersion estimation."
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design, robust = TRUE)

# ---------------------------------------------------------
# 9. diffSpliceDGE
# tests:
#   "exon" gives exon-level tests for each exon.
#   "gene" gives gene-level tests for each gene.
#   "Simes" gives genewise p-values derived from the exon-level tests after Simes adjustment for each gene.
# ---------------------------------------------------------
sp <- diffSpliceDGE(
  fit,
  coef    = coef_of_interest,
  geneid  = "GENEID",
  exonid  = "TXNAME"
)
topsplice_simes <- topSpliceDGE(sp, test = "Simes", number = Inf)
topslice_gene     <- topSpliceDGE(sp, test = "gene",  number = Inf)
topslice_exon <- topSpliceDGE(sp, test = "exon", number = Inf)

# ---------------------------------------------------------
# 10. Transcript DE
# ---------------------------------------------------------
qlf_tx <- glmQLFTest(fit, coef = coef_of_interest)
tx_de  <- topTags(qlf_tx, n = Inf, sort.by = "PValue")$table

# ---------------------------------------------------------
# 11. Gene DE
# Aggregate the overdispersion-corrected transcript counts to gene level, then
# run the same pipeline as tx_de
# ---------------------------------------------------------
all_gene_lookup <- sapply(row.names(y$annotation), function(x) strsplit(x, '\\|')[[1]][2])
gene_counts <- rowsum(y$counts / y$annotation$Overdispersion, group = all_gene_lookup,
                      reorder = FALSE, na.rm = FALSE)
gene_counts <- gene_counts[!is.na(rownames(gene_counts)), ]

dge_g <- DGEList(counts=gene_counts,
                     samples = nmeta_filter,
                     genes = data.frame(GeneID = row.names(gene_counts),
                                        row.names = row.names(gene_counts)))

rn_backup <- row.names(dge_g$genes)
dge_g$genes <- dge_g$genes |>
  # add gene name
  left_join(anno |> select(GeneID, Gene) |> unique(), by = c("GeneID"))
row.names(dge_g$genes) <- rn_backup

dge_g <- normLibSizes(dge_g)
dge_g <- estimateDisp(dge_g, design)
fit_g   <- glmQLFit(dge_g, design, robust = TRUE)
qlf_g   <- glmQLFTest(fit_g, coef = coef_of_interest)
gene_de <- topTags(qlf_g, n = Inf, sort.by = "PValue")$table

# ---------------------------------------------------------
# 12. Per-transcript expression per condition
# ---------------------------------------------------------
y_expr  <- DGEList(counts = y$counts, samples = nmeta_filter)
y_expr  <- normLibSizes(y_expr)
logcpm  <- cpm(y_expr, log = TRUE, prior.count = 1)

# remove study effects while preserving age contrast.
logcpm_adj <- removeBatchEffect(
  logcpm,
  batch  = nmeta_filter$study_accession,
  design = model.matrix(~ Age, data = nmeta_filter)
)

is_fetal <- nmeta_filter$Age == "Fetal" # Matches factor level (Adult vs Fetal)

tx_expr  <- data.frame(
  TXNAME             = sapply(row.names(y$annotation), function(x) strsplit(x, '\\|')[[1]][1]),
  GENEID             = sapply(row.names(y$annotation), function(x) strsplit(x, '\\|')[[1]][6]),
  logCPM_adult_raw   = rowMeans(logcpm[,     !is_fetal, drop = FALSE]),
  logCPM_fetal_raw   = rowMeans(logcpm[,      is_fetal, drop = FALSE]),
  logCPM_adult_adj   = rowMeans(logcpm_adj[, !is_fetal, drop = FALSE]),
  logCPM_fetal_adj   = rowMeans(logcpm_adj[,  is_fetal, drop = FALSE]),
  row.names = NULL
)
tx_expr$logFC_obs_adj <- tx_expr$logCPM_fetal_adj - tx_expr$logCPM_adult_adj

# Attach model-based logFC + FDR
tx_expr <- merge(tx_expr,
                 tx_de[, c("TXNAME", "logFC", "PValue", "FDR")],
                 by = "TXNAME", all.x = TRUE, sort = FALSE)

names(tx_expr)[names(tx_expr) == "logFC"] <- "logFC_model"

tx_expr <- tx_expr %>%
  group_by(GENEID) %>%
  mutate(
    #  log-CPM back to linear space
    lin_adult = 2^(logCPM_adult_adj),
    lin_fetal = 2^(logCPM_fetal_adj),
    # sum up
    sum_adult = sum(lin_adult, na.rm = TRUE),
    sum_fetal = sum(lin_fetal, na.rm = TRUE),
    # usage calc
    pct_usage_adult = ifelse(sum_adult > 0, (lin_adult / sum_adult) * 100, 0),
    pct_usage_fetal = ifelse(sum_fetal > 0, (lin_fetal / sum_fetal) * 100, 0)
  ) %>%
  ungroup() %>%
  select(-lin_adult, -lin_fetal, -sum_adult, -sum_fetal)



message("DTU genes      (Simes FDR<0.05): ",
        sum(topsplice_simes$FDR < 0.05, na.rm = TRUE))
message("DE  genes      (FDR<0.05):       ",
        sum(gene_de$FDR < 0.05, na.rm = TRUE))
message("DE  transcripts (FDR<0.05):      ",
        sum(tx_de$FDR < 0.05, na.rm = TRUE))





# ---- 11. Save ----------------------------------------------------------------
dir.create("results", showWarnings = FALSE)
saveRDS(y,     "results/dgelist_tx.rds")
saveRDS(dge_g,    "results/dgelist_gene.rds")
saveRDS(fit,   "results/glmqlfit_tx.rds")
saveRDS(fit_g, "results/glmqlfit_gene.rds")
saveRDS(sp,    "results/diffspliceDGE.rds")

fwrite(gene_dtu_simes, "results/dtu_gene_simes.tsv", sep = "\t")
fwrite(gene_dtu_F,     "results/dtu_gene_F.tsv",     sep = "\t")
fwrite(tx_dtu,         "results/dtu_transcript.tsv", sep = "\t")
fwrite(tx_de,          "results/de_transcript.tsv",  sep = "\t")
fwrite(gene_de,        "results/de_gene.tsv",        sep = "\t")


fwrite(tx_expr, "results/expression_per_tx_per_condition.tsv", sep = "\t")
saveRDS(logcpm_adj, "results/logcpm_adjusted_tx.rds")
