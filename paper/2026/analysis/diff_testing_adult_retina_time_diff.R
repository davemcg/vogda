# ============================================================================
# Adult retina aging: genes / transcripts / junctions that change with age
# Salmon -> edgeR (QL) ; DGE (primary), DTU via diffSpliceDGE, junction DU
# Design: ~ study + sex + age_decade   (3 informative studies)
# Post-hoc: directional sanity check on held-out samples (descriptive only)
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(SummarizedExperiment)
  library(HDF5Array)
  library(txdbmaker)
  library(GenomicFeatures)
  library(GenomicRanges)
  library(BiocParallel)
  library(tidyverse)
})

bp <- MulticoreParam(workers = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "3")))


# ---------------------------------------------------------------------------
# 0. Parameters
# ---------------------------------------------------------------------------
salmon_base   <- "salmon_quant/"
gtf_path      <- "/data/mcgaugheyd/genomes/GRCh38/gencode.v47.primary_assembly.annotation.gtf.gz"
meta_path     <- "/home/mcgaugheyd/git/EiaD_build/data/2026_12_04_EiaD.meta.tsv.gz"
sj_h5_path    <- "build_outputs/se_sj_human.20261202.hdf5/"
out_dir       <- "vogda"
stamp         <- format(Sys.Date(), "%Y%m%d")
fdr_threshold <- 0.05
n_sig_genes   <- 100      # genes per direction used in the sanity-check signature

# Studies with no within-study age (by decade) variation (see age x study table)
drop_studies  <- c("SRP331221",   # 5 samples, all < 40
                   "SRP107937")   # 8 samples, all > 80
age_scale <- 10           # logFC = change per 10 years

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. Metadata
# ---------------------------------------------------------------------------
nmeta <- data.table::fread(meta_path) |> as_tibble()
names(nmeta)[tolower(names(nmeta)) == "sub_tissue"] <- "sub_tissue"
names(nmeta)[tolower(names(nmeta)) == "sex_predict"]        <- "sex"

# 1a. All retina samples (one row per sample_accession); kept for the
#     post-hoc sanity check
all_meta <- nmeta |>
  filter(Organism == "Homo sapiens",
         Tissue   == "Retina",
         is.na(Perturbation) | Perturbation == "MGS 1",
         !is.na(Age_Years)) |>
  group_by(across(!c(run_accession, gtex_sra_run_accession,
                     gtex_accession, sample_title))) |>
  summarise(run_accession            = paste0(unique(run_accession), collapse = ","),
            gtex_sra_run_accession   = paste0(unique(gtex_sra_run_accession), collapse = ", "),
            gtex_accession           = paste0(unique(gtex_accession), collapse = ", "),
            sample_title             = paste0(unique(sample_title), collapse = ", "),
            .groups = "drop") |>
  mutate(Age_Years = as.numeric(Age_Years))
print(count(all_meta, sub_tissue, Perturbation, sex))
stopifnot(!anyDuplicated(all_meta$sample_accession))

# 1b. Main analysis cohort
nmeta_filter <- all_meta |> filter(!study_accession %in% drop_studies)

# SRP098761: macula + peripheral from the same donors (identical age/sex counts
# per region). Keep ONE sample per donor: macula. Each (age, sex) should appear
# exactly twice here, once per region.
pairing_check <- nmeta_filter |>
  filter(study_accession == "SRP098761") |>
  count(Age_Years, sex, sub_tissue)
print(pairing_check)

nmeta_filter <- nmeta_filter |>
  filter(!(study_accession == "SRP098761" & !(sub_tissue %in% "Macula"))) |>
  filter(!is.na(sex))     # model.matrix would silently drop NA rows

nmeta_filter <- nmeta_filter |>
  mutate(study_accession = droplevels(factor(study_accession)),
         sex             = droplevels(factor(sex)),
         age_decade      = Age_Years / age_scale)

meta_df <- as.data.frame(nmeta_filter)
rownames(meta_df) <- meta_df$sample_accession

# 1c. Held-out samples (not used in any model fit)
heldout_meta <- all_meta |>
  filter(!sample_accession %in% meta_df$sample_accession) |>
  mutate(group = case_when(
    study_accession %in% drop_studies ~ paste0("heldout_", study_accession),
    TRUE                              ~ paste0("heldout_", study_accession, "_",
                                               tolower(sub_tissue))))
heldout_df <- as.data.frame(heldout_meta)
rownames(heldout_df) <- heldout_df$sample_accession

message("Main cohort samples: ", nrow(meta_df), " ; held-out: ", nrow(heldout_df))
print(table(meta_df$study_accession,
            cut(meta_df$Age_Years, c(0, 40, 60, 70, 80, 100))))
print(table(meta_df$study_accession, meta_df$sex))
print(table(heldout_df$group))

full_formula     <- ~ study_accession + sex + age_decade
coef_of_interest <- "age_decade"

# ---------------------------------------------------------------------------
# 2. Helper: edgeR QL fit + test of the age coefficient
# ---------------------------------------------------------------------------
run_edger_age <- function(counts, genes, meta, formula = full_formula,
                          coef = coef_of_interest) {
  meta   <- droplevels(meta)
  design <- model.matrix(formula, data = meta)
  colnames(design) <- make.names(colnames(design))
  stopifnot(qr(design)$rank == ncol(design), coef %in% colnames(design))

  dge  <- DGEList(counts = counts, genes = genes)
  keep <- filterByExpr(dge, design = design)
  dge  <- dge[keep, , keep.lib.sizes = FALSE]
  dge  <- normLibSizes(dge)
  dge  <- estimateDisp(dge, design)
  fit  <- glmQLFit(dge, design, robust = TRUE)
  qlf  <- glmQLFTest(fit, coef = coef)
  list(dge = dge, design = design, fit = fit,
       table = topTags(qlf, n = Inf, sort.by = "PValue")$table)
}

# ---------------------------------------------------------------------------
# 3. Transcript counts (catchSalmon) and annotation
# ---------------------------------------------------------------------------
# Main cohort only: overdispersion estimates must not see held-out samples
y <- catchSalmon(paste0(salmon_base, meta_df$sample_accession))
colnames(y$counts) <- meta_df$sample_accession

# GENCODE fasta header: ENST|ENSG|OTTHUMG|OTTHUMT|tx_name|gene_name|length|biotype|
tx_names <- rownames(y$counts)
parts    <- data.table::tstrsplit(tx_names, "|", fixed = TRUE)
tx_anno  <- tibble(TXNAME = parts[[1]], GENEID = parts[[2]], Gene = parts[[6]])
stopifnot(!anyNA(tx_anno$GENEID), nrow(tx_anno) == nrow(y$counts))

tx_counts_scaled <- y$counts / y$annotation$Overdispersion
rownames(tx_counts_scaled) <- tx_anno$TXNAME
tx_counts_raw <- y$counts
rownames(tx_counts_raw) <- tx_anno$TXNAME

se <- SummarizedExperiment(
  assays  = list(counts = tx_counts_scaled, raw_counts = tx_counts_raw),
  rowData = DataFrame(tx_anno),
  colData = DataFrame(meta_df)
)

# ---------------------------------------------------------------------------
# 4. PRIMARY analysis: gene-level differential expression with age
# ---------------------------------------------------------------------------
gene_counts <- rowsum(tx_counts_raw, group = tx_anno$GENEID, reorder = FALSE)
gene_map    <- tx_anno |> distinct(GENEID, .keep_all = TRUE) |> select(GENEID, Gene)
gene_info   <- gene_map[match(rownames(gene_counts), gene_map$GENEID), ] |>
  as.data.frame()
rownames(gene_info) <- gene_info$GENEID

gene_res <- run_edger_age(gene_counts, gene_info, meta_df)
gene_de  <- gene_res$table
message("Gene DE: ", sum(gene_de$FDR < fdr_threshold), " genes at FDR<", fdr_threshold,
        " (", nrow(gene_de), " tested)")

# QC: structure left after removing study + sex?
lcpm_gene <- cpm(gene_res$dge, log = TRUE)
lcpm_adj  <- removeBatchEffect(lcpm_gene,
                               batch  = meta_df$study_accession,
                               batch2 = meta_df$sex,
							   design = model.matrix(~ age_decade, meta_df))
#plotMDS(lcpm_adj, pch = 16, col = as.integer(meta_df$study_accession))

# ---------------------------------------------------------------------------
# 5. Robustness: per-study slopes and leave-one-study-out
# ---------------------------------------------------------------------------
studies <- levels(meta_df$study_accession)

per_study <- bplapply(studies, function(s) {
  m <- meta_df[meta_df$study_accession == s, ]
  f <- if (nlevels(droplevels(m$sex)) > 1) ~ sex + age_decade else ~ age_decade
  r <- run_edger_age(gene_counts[, rownames(m)], gene_info, m, formula = f)
  r$table |> select(GENEID, logFC, FDR) |> mutate(study = s)
}, BPPARAM = bp) |> bind_rows()

per_study_wide <- per_study |>
  pivot_wider(names_from = study, values_from = c(logFC, FDR))

loso <- bplapply(studies, function(s) {
  m <- meta_df[meta_df$study_accession != s, ]
  r <- run_edger_age(gene_counts[, rownames(m)], gene_info, m)
  r$table |> select(GENEID, logFC, FDR) |> mutate(left_out = s)
}, BPPARAM = bp) |> bind_rows()

loso_summary <- loso |>
  inner_join(gene_de |> select(GENEID, logFC_full = logFC), by = "GENEID") |>
  group_by(left_out) |>
  summarise(n_sig        = sum(FDR < fdr_threshold),
            cor_logFC    = cor(logFC, logFC_full, use = "complete.obs"),
            sign_concord = mean(sign(logFC) == sign(logFC_full)),
            .groups = "drop")
print(loso_summary)

direction_consistent <- per_study |>
  group_by(GENEID) |>
  summarise(all_same_sign = n() == length(studies) && n_distinct(sign(logFC)) == 1L)
gene_de <- gene_de |> left_join(direction_consistent, by = "GENEID")

# ---------------------------------------------------------------------------
# 6. Differential transcript usage (DTU) with age
# ---------------------------------------------------------------------------
dge_tx <- DGEList(counts = assay(se, "counts"),
                  genes  = as.data.frame(rowData(se)))
design <- model.matrix(full_formula, data = meta_df)
colnames(design) <- make.names(colnames(design))
stopifnot(qr(design)$rank == ncol(design))

keep_tx <- filterByExpr(dge_tx, design = design)
dge_tx  <- dge_tx[keep_tx, , keep.lib.sizes = FALSE]
multi   <- names(which(table(dge_tx$genes$GENEID) >= 2))
dge_tx  <- dge_tx[dge_tx$genes$GENEID %in% multi, , keep.lib.sizes = FALSE]
message("DTU: ", nrow(dge_tx), " transcripts in ",
        length(unique(dge_tx$genes$GENEID)), " multi-isoform genes")

dge_tx <- normLibSizes(dge_tx)
dge_tx <- estimateDisp(dge_tx, design)
fit_tx <- glmQLFit(dge_tx, design, robust = TRUE)

sp <- diffSpliceDGE(fit_tx, coef = coef_of_interest,
                    geneid = "GENEID", exonid = "TXNAME")
topsplice_simes <- topSpliceDGE(sp, test = "Simes", number = Inf)
topsplice_gene  <- topSpliceDGE(sp, test = "gene",  number = Inf)
topsplice_exon  <- topSpliceDGE(sp, test = "exon",  number = Inf)

tx_de <- topTags(glmQLFTest(fit_tx, coef = coef_of_interest),
                 n = Inf, sort.by = "PValue")$table

# ---------------------------------------------------------------------------
# 7. Splice junctions: SAME samples, filters computed on retina only
# ---------------------------------------------------------------------------
sj <- HDF5Array::loadHDF5SummarizedExperiment(sj_h5_path)

stopifnot("sample_accession" %in% colnames(colData(sj)))
sj_ret <- sj[, colData(sj)$sample_accession %in% meta_df$sample_accession]
stopifnot(setequal(unique(sj_ret$sample_accession), meta_df$sample_accession))

sj_mat    <- assay(sj_ret, "counts")
annot_vec <- rowData(sj_ret)$annot
ns        <- ncol(sj_mat)

study_f    <- factor(sj_ret$study_accession)
study_seen <- vapply(split(seq_len(ns), study_f),
                     function(ix) rowSums(sj_mat[, ix, drop = FALSE] >= 5L) > 0L,
                     logical(nrow(sj_mat)))
n_studies_seen <- rowSums(study_seen)
n_studies      <- nlevels(study_f)

ann_keep <- annot_vec == 1L & rowSums(sj_mat >= 5L) >= 0.10 * ns
nov_keep <- annot_vec == 0L & rowSums(sj_mat >= 5L) >= 0.25 * ns &
  n_studies_seen >= n_studies
keep_rows <- ann_keep | nov_keep
message("Junctions retained: ", sum(ann_keep), " annotated + ", sum(nov_keep), " novel")

sj_f <- sj_ret[keep_rows, ]
sj_f <- sj_f[!is.na(rowData(sj_f)$GENEID) & rowData(sj_f)$GENEID != "", ]

sj_counts <- as.matrix(assay(sj_f, "counts"))
sj_counts <- t(rowsum(t(sj_counts), group = sj_f$sample_accession))
sj_counts <- sj_counts[, meta_df$sample_accession, drop = FALSE]
sj_genes  <- as.data.frame(rowData(sj_f))

if (file.exists(gtf_path)) {
  txdb         <- txdbmaker::makeTxDbFromGFF(file = gtf_path, format = "gtf")
  flat_introns <- unlist(GenomicFeatures::intronsByTranscript(txdb, use.names = TRUE))
  flat_introns$transcript_id <- names(flat_introns)
  sj_gr <- GRanges(sj_genes$chr, IRanges(sj_genes$start, sj_genes$end), sj_genes$strand)
  ol    <- findOverlaps(sj_gr, flat_introns, type = 'equal', ignore.strand = FALSE)
  txs   <- tapply(flat_introns$transcript_id[subjectHits(ol)], queryHits(ol),
                  function(x) paste(unique(x), collapse = ","))
  sj_genes$TRANSCRIPT_ID <- NA_character_
  sj_genes$TRANSCRIPT_ID[as.integer(names(txs))] <- txs
} else warning("GTF not found; junctions not annotated with transcripts")

dge_sj  <- DGEList(counts = sj_counts, genes = sj_genes)
keep_sj <- filterByExpr(dge_sj, design = design)
dge_sj  <- dge_sj[keep_sj, , keep.lib.sizes = FALSE]
dge_sj  <- normLibSizes(dge_sj)
dge_sj  <- estimateDisp(dge_sj, design)
fit_sj  <- glmQLFit(dge_sj, design, robust = TRUE)

sp_sj <- diffSpliceDGE(fit_sj, coef = coef_of_interest,
                       geneid = "GENEID", exonid = "jid")
sj_topsplice_exon  <- topSpliceDGE(sp_sj, test = "exon",  number = Inf)
sj_topsplice_gene  <- topSpliceDGE(sp_sj, test = "gene",  number = Inf)
sj_topsplice_simes <- topSpliceDGE(sp_sj, test = "Simes", number = Inf)

lcpm_sj   <- cpm(dge_sj, log = TRUE)
lcpm_sj_a <- removeBatchEffect(lcpm_sj, batch = meta_df$study_accession,
                               batch2 = meta_df$sex,
							   design = model.matrix(~ age_decade, meta_df))
sj_count_summary <- tibble(
  jid         = dge_sj$genes$jid,
  mean_cpm    = rowMeans(cpm(dge_sj)),
  mean_raw    = rowMeans(dge_sj$counts),
  cor_adj_age = apply(lcpm_sj_a, 1, cor, y = meta_df$age_decade)
)
sj_topsplice_exon <- sj_topsplice_exon |> left_join(sj_count_summary, by = "jid")

# ---------------------------------------------------------------------------
# 8. Combined gene table
# ---------------------------------------------------------------------------
pan_diff_table <- topsplice_gene |>
  select(GENEID, Gene, FDR.ts_gene = FDR) |>
  inner_join(topsplice_simes |> select(GENEID, FDR.ts_simes = FDR), by = "GENEID") |>
  inner_join(topsplice_exon  |> select(GENEID, TXNAME,
                                       FDR.ts_exon = FDR, logFC.ts_exon = logFC),
             by = "GENEID") |>
  left_join(gene_de |> select(GENEID, logFC.gene_de = logFC, FDR.gene_de = FDR,
                              all_same_sign), by = "GENEID") |>
  left_join(tx_de |> select(TXNAME, logFC.tx_de = logFC, FDR.tx_de = FDR),
            by = "TXNAME") |>
  mutate(
    DTU_sig = (FDR.ts_simes < fdr_threshold) | (FDR.ts_gene < fdr_threshold),
    DE_sig  = !is.na(FDR.gene_de) & FDR.gene_de < fdr_threshold,
    Category = case_when(
      DE_sig  & !DTU_sig ~ "DE only (No DTU)",
      DE_sig  &  DTU_sig ~ "Both (DE + DTU)",
      !DE_sig &  DTU_sig ~ "DTU only (No DE)",
      TRUE               ~ "None")
  ) |>
  as_tibble()

# ---------------------------------------------------------------------------
# 9. POST-HOC directional sanity check on held-out samples (DESCRIPTIVE ONLY)
#    Held-out = SRP331221 (young), SRP107937 (old, peripheral), and the
#    SRP098761 peripheral samples (same donors as the macula samples, so NOT
#    independent). Scores for the main cohort are in-sample (circular) and are
#    shown only for reference. Confounded with study/region: no p-values.
# ---------------------------------------------------------------------------
# 9a. Quantify held-out samples. Separate catchSalmon call so held-out samples
#     do not influence the main-cohort overdispersion estimates.
y_ho <- catchSalmon(paste0(salmon_base, heldout_df$sample_accession))
colnames(y_ho$counts) <- heldout_df$sample_accession
stopifnot(identical(rownames(y_ho$counts), rownames(y$counts)))

gene_counts_ho <- rowsum(y_ho$counts, group = tx_anno$GENEID, reorder = FALSE)
stopifnot(identical(rownames(gene_counts_ho), rownames(gene_counts)))

gene_counts_all <- cbind(gene_counts, gene_counts_ho)

# 9b. Normalised log-CPM for all samples over the genes tested in the main model
tested_genes <- gene_de$GENEID
dge_all <- DGEList(counts = gene_counts_all[tested_genes, ])
dge_all <- normLibSizes(dge_all)
lcpm_all <- cpm(dge_all, log = TRUE)

# 9c. Signature from the main-cohort result (top genes per direction)
up_genes <- gene_de |> filter(FDR < fdr_threshold, logFC > 0) |>
  slice_min(PValue, n = n_sig_genes, with_ties = FALSE) |> pull(GENEID)
down_genes <- gene_de |> filter(FDR < fdr_threshold, logFC < 0) |>
  slice_min(PValue, n = n_sig_genes, with_ties = FALSE) |> pull(GENEID)
stopifnot(length(up_genes) >= 10, length(down_genes) >= 10)
message("Signature: ", length(up_genes), " up, ", length(down_genes), " down")

# 9d. Within-sample rank-based score (percentile rank across expressed genes)
rank_pct <- apply(lcpm_all, 2, rank) / nrow(lcpm_all)
score <- colMeans(rank_pct[up_genes, , drop = FALSE]) -
  colMeans(rank_pct[down_genes, , drop = FALSE])

score_df <- bind_rows(
  meta_df    |> transmute(sample_accession, study_accession, Age_Years, sex,
                          group = "main_cohort (in-sample)"),
  heldout_df |> transmute(sample_accession, study_accession, Age_Years, sex, group)
) |>
  mutate(score = score[sample_accession])

# 9e. Descriptive summaries
score_summary <- score_df |>
  group_by(group) |>
  summarise(n = n(), median_age = median(Age_Years),
            mean_score = mean(score), sd_score = sd(score), .groups = "drop")
print(score_summary)

# Within-study association (main cohort, in-sample, for reference only)
main_cor <- score_df |>
  filter(group == "main_cohort (in-sample)") |>
  group_by(study_accession) |>
  summarise(spearman_age = cor(score, Age_Years, method = "spearman"), .groups = "drop")
print(main_cor)

# Expected pattern: heldout_SRP331221 (young) lowest, heldout_SRP107937 (old)
# at/above the top of the main-cohort range, main-cohort score rises with age.
p_score <- ggplot(score_df, aes(Age_Years, score, colour = group, shape = study_accession)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_smooth(data = ~ filter(.x, group == "main_cohort (in-sample)"),
              aes(group = study_accession), method = "lm", se = FALSE,
              linewidth = 0.4, colour = "grey40") +
  labs(x = "Age (years)", y = "Age-signature score (up - down, rank-based)",
       title = "Directional sanity check on held-out samples",
       subtitle = "Descriptive only; confounded with study/region; main cohort is in-sample") +
  theme_bw()
#print(p_score)
ggsave(file.path(out_dir, paste0("heldout_signature_score.", stamp, ".pdf")),
       p_score, width = 8, height = 5)

# ---------------------------------------------------------------------------
# 10. Save
# ---------------------------------------------------------------------------
saveRDS(se, file.path(out_dir, paste0("eiad_retina_adult_age.se.", stamp, ".rds")))
saveRDS(list(
  sample_meta        = meta_df,
  heldout_meta       = heldout_df,
  gene_de            = gene_de,
  per_study_gene_de  = per_study_wide,
  loso_gene_de       = loso,
  loso_summary       = loso_summary,
  tx_de              = tx_de,
  topsplice_exon     = topsplice_exon,
  topsplice_gene     = topsplice_gene,
  topsplice_simes    = topsplice_simes,
  pan_diff_table     = pan_diff_table,
  sj_topsplice_exon  = sj_topsplice_exon,
  sj_topsplice_gene  = sj_topsplice_gene,
  sj_topsplice_simes = sj_topsplice_simes,
  sj_count_summary   = sj_count_summary,
  signature          = list(up = up_genes, down = down_genes),
  heldout_scores     = score_df,
  heldout_score_summary = score_summary
), file = file.path(out_dir, paste0("eiad_retina_adult_age.diff.", stamp, ".rds")))
message("Done.")
