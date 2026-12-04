# ============================================================================
# Differential Transcript & Splice Junction Usage: fetal vs adult retina
# Unit of replication = STUDY (study x Age pseudobulk), design ~ Age
# Salmon -> SummarizedExperiment -> edgeR (version 4) pipeline
# Integrated with Splice Junction Differential Testing (EiaD Splice Diff)
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(edgeR)
  library(data.table)
  library(SummarizedExperiment)
  library(HDF5Array)
  library(txdbmaker)
  library(GenomicFeatures)
  library(GenomicRanges)
  library(tximport)
})

# ---------------------------------------------------------
# 1. Paths and sample metadata (single source of truth)
# ---------------------------------------------------------
out_se    <- 'vogda/eiad_retina_adult_fetal.se.20261204.rds'
out_table <- 'vogda/eiad_retina_adult_vs_fetal_tx_diff.20261204.rds'

salmon_base <- "salmon_quant/"

gtf_path <- '/data/mcgaugheyd/genomes/GRCh38/gencode.v47.primary_assembly.annotation.gtf.gz'
meta     <- '/home/mcgaugheyd/git/EiaD_build/data/2026_12_04_EiaD.meta.tsv.gz'

sj_h5_path <- "build_outputs/se_sj_human.20261202.hdf5"

nmeta <- data.table::fread(meta)

nmeta_filter <- nmeta %>%
  filter(Organism == 'Homo sapiens') %>%
  filter(Tissue == 'Retina') %>%
  filter(is.na(Perturbation) | Perturbation == 'MGS 1') %>%
  group_by(across(!c(run_accession,
                     gtex_sra_run_accession,
                     gtex_accession,
                     sample_title))) |>
  summarise(run_accession = paste0(unique(run_accession), collapse = ','),
            gtex_sra_run_accession = paste0(unique(gtex_sra_run_accession), collapse = ', '),
            gtex_accession =  paste0(unique(gtex_accession), collapse = ', '),
            sample_title  =  paste0(unique(sample_title), collapse = ', ')) |>
  ungroup()

# --- Single, explicit definition of Age
message("Age x Source before recoding:")
print(table(nmeta_filter$Age, nmeta_filter$Source, useNA = "always"))

nmeta_filter <- nmeta_filter %>%
  mutate(Age = case_when(Source %in% c("Organoid", "ESC") ~ 'Fetal',
                         TRUE ~ as.character(Age)))

unexpected_age <- setdiff(unique(nmeta_filter$Age), c("Adult", "Fetal"))
if (length(unexpected_age) > 0 || anyNA(nmeta_filter$Age)) {
  stop("Age has NA or unexpected values: ",
       paste(unique(c(unexpected_age, if (anyNA(nmeta_filter$Age)) "NA")), collapse = ", "),
       ". Recode or exclude these explicitly rather than letting them drop out.")
}
stopifnot(!anyDuplicated(nmeta_filter$sample_accession))

# --- Restrict to samples present in BOTH the Salmon output and the SJ object
sj <- HDF5Array::loadHDF5SummarizedExperiment(sj_h5_path)   # lazy; cheap
stopifnot("sample_accession" %in% colnames(colData(sj)))

have_salmon <- file.exists(file.path(salmon_base, nmeta_filter$sample_accession, "quant.sf"))
have_sj     <- nmeta_filter$sample_accession %in% colData(sj)$sample_accession
message(sprintf("Samples: %d in metadata | %d with Salmon | %d with SJ | %d in both",
                nrow(nmeta_filter), sum(have_salmon), sum(have_sj), sum(have_salmon & have_sj)))
if (any(!(have_salmon & have_sj))) {
  message("Dropping samples missing from one data type:\n  ",
          paste(nmeta_filter$sample_accession[!(have_salmon & have_sj)], collapse = ", "))
}
nmeta_filter <- nmeta_filter[have_salmon & have_sj, ]

nmeta_filter$study_accession <- factor(tolower(nmeta_filter$study_accession))
nmeta_filter$Age <- factor(nmeta_filter$Age, levels = c("Adult", "Fetal"))

message("Study x Age (samples):")
print(table(nmeta_filter$study_accession, nmeta_filter$Age))

# ---------------------------------------------------------
# 1b. Study x Age pseudobulk definition (shared by all analyses)
# ---------------------------------------------------------
nmeta_filter$pb_id <- paste(nmeta_filter$study_accession, nmeta_filter$Age, sep = "__")

pb_meta <- nmeta_filter |>
  group_by(pb_id, study_accession, Age) |>
  summarise(n_samples = n(),
            sample_accessions = paste(sample_accession, collapse = ","),
            .groups = "drop") |>
  as.data.frame()
rownames(pb_meta) <- pb_meta$pb_id
pb_meta$Age <- factor(pb_meta$Age, levels = c("Adult", "Fetal"))

message("Pseudobulk units per Age group (studies):")
print(table(pb_meta$Age))
stopifnot(all(table(pb_meta$Age) >= 3))

# sample x pseudobulk indicator matrix: mat %*% pb_ind sums samples within study x Age
pb_ind <- sapply(pb_meta$pb_id, function(i) as.numeric(nmeta_filter$pb_id == i))
rownames(pb_ind) <- nmeta_filter$sample_accession
colnames(pb_ind) <- pb_meta$pb_id

pb_sum <- function(mat) {
  stopifnot(identical(colnames(mat), rownames(pb_ind)))
  mat <- as.matrix(mat)
  out <- mat %*% pb_ind
  colnames(out) <- colnames(pb_ind)
  out
}

# Single design for all pseudobulk analyses
design <- model.matrix(~ Age, data = pb_meta)
colnames(design) <- make.names(colnames(design))
coef_of_interest <- grep("^Age", colnames(design), value = TRUE)
stopifnot(length(coef_of_interest) == 1L, qr(design)$rank == ncol(design))
message("Testing coefficient: ", coef_of_interest, " (positive = higher in Fetal)")

# ---------------------------------------------------------
# 2. Read in transcript counts / bootstraps using catchSalmon
# ---------------------------------------------------------
y <- catchSalmon(file.path(salmon_base, nmeta_filter$sample_accession))
colnames(y$counts) <- nmeta_filter$sample_accession

# ---------------------------------------------------------
# 3. Transcript annotations & SEs (sample-level and pseudobulk)
# ---------------------------------------------------------
anno <- data.table::fread(file.path(salmon_base, nmeta_filter$sample_accession[1], "quant.sf"))
anno$Gene       <- sapply(anno$Name, function(x) strsplit(x, '\\|')[[1]][6])
anno$GeneID     <- sapply(anno$Name, function(x) strsplit(x, '\\|')[[1]][2])
anno$Transcript <- sapply(anno$Name, function(x) strsplit(x, '\\|')[[1]][1])
stopifnot(!anyNA(anno$GeneID), identical(anno$Name, rownames(y$counts)))

tx_rowdata <- DataFrame(
  TXNAME = anno$Transcript,
  GENEID = anno$GeneID,
  Gene   = anno$Gene,
  Length = anno$Length,
  EffectiveLength = anno$EffectiveLength
)

# Sample-level SE (kept for reference / downstream use)
se <- SummarizedExperiment(
  assays = list(counts = y$counts / y$annotation$Overdispersion,
                raw_counts = y$counts),
  rowData = tx_rowdata,
  colData = S4Vectors::DataFrame(nmeta_filter)
)

# Pseudobulk counts: overdispersion-scaled (for testing) and raw (for fractions)
pb_scaled <- pb_sum(assay(se, "counts"))
pb_raw    <- pb_sum(assay(se, "raw_counts"))

# Transcript fractions at pseudobulk level (each study contributes equally downstream)
length_adj    <- pb_raw / tx_rowdata$EffectiveLength
gene_totals   <- rowsum(length_adj, group = tx_rowdata$GENEID)
tx_frac_pb    <- length_adj / gene_totals[tx_rowdata$GENEID, ]
tx_frac_pb[is.nan(tx_frac_pb)] <- 0

se_pb <- SummarizedExperiment(
  assays = list(counts = pb_scaled, raw_counts = pb_raw, tx_fraction = tx_frac_pb),
  rowData = tx_rowdata,
  colData = S4Vectors::DataFrame(pb_meta)
)

# ---------------------------------------------------------
# 4. Transcript filtering (expressed & multi-isoform genes) on pseudobulk
# ---------------------------------------------------------
dge_all <- DGEList(counts = pb_scaled, genes = as.data.frame(tx_rowdata))

keep_expr   <- filterByExpr(dge_all, design = design)
tx_per_gene <- table(tx_rowdata$GENEID[keep_expr])
multi_genes <- names(tx_per_gene)[tx_per_gene >= 2]
keep_tx     <- keep_expr & tx_rowdata$GENEID %in% multi_genes

dge <- dge_all[keep_tx, , keep.lib.sizes = FALSE]
message("Retained ", nrow(dge), " transcripts across ",
        length(unique(dge$genes$GENEID)), " multi-isoform genes")

# ---------------------------------------------------------
# 5/6. Normalize, dispersion, QL fit, DTU (diffSpliceDGE)
# ---------------------------------------------------------
dge <- normLibSizes(dge)
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design, robust = TRUE)

sp <- diffSpliceDGE(fit, coef = coef_of_interest, geneid = "GENEID", exonid = "TXNAME")

topsplice_simes <- topSpliceDGE(sp, test = "Simes", number = Inf)
topsplice_gene  <- topSpliceDGE(sp, test = "gene",  number = Inf)
topsplice_exon  <- topSpliceDGE(sp, test = "exon",  number = Inf)

# ---------------------------------------------------------
# 7. Transcript-level DE
# ---------------------------------------------------------
qlf_tx <- glmQLFTest(fit, coef = coef_of_interest)
tx_de  <- topTags(qlf_tx, n = Inf, sort.by = "PValue")$table

# ---------------------------------------------------------
# 7b. Gene-level DE on study x Age pseudobulk
#     lengthScaledTPM counts guard against isoform-switching length artifacts
#     (offsets do not aggregate cleanly across samples)
# ---------------------------------------------------------
quant_files <- file.path(salmon_base, nmeta_filter$sample_accession, "quant.sf")
names(quant_files) <- nmeta_filter$sample_accession

tx2gene <- data.frame(TXNAME = anno$Name, GENEID = anno$GeneID)

txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene,
                countsFromAbundance = "lengthScaledTPM", txOut = FALSE)
stopifnot(identical(colnames(txi$counts), as.character(nmeta_filter$sample_accession)))

gene_pb <- pb_sum(txi$counts)

gene_lookup <- unique(data.frame(GeneID = anno$GeneID, Gene = anno$Gene))
gene_lookup <- gene_lookup[!duplicated(gene_lookup$GeneID), ]

dge_g <- DGEList(gene_pb, genes = gene_lookup[match(rownames(gene_pb), gene_lookup$GeneID), ])
dge_g <- dge_g[filterByExpr(dge_g, design = design), , keep.lib.sizes = FALSE]
dge_g <- normLibSizes(dge_g)
dge_g <- estimateDisp(dge_g, design)
fit_g <- glmQLFit(dge_g, design, robust = TRUE)
qlf_g <- glmQLFTest(fit_g, coef = coef_of_interest)
gene_de <- topTags(qlf_g, n = Inf, sort.by = "PValue")$table

# ============================================================================
# 8. Splice Junctions: subset to the SAME samples first, then filter
# ============================================================================
message("Subsetting SJ object to analysis samples...")

sj_sub <- sj[, match(nmeta_filter$sample_accession, colData(sj)$sample_accession)]
stopifnot(identical(as.character(colData(sj_sub)$sample_accession),
                    as.character(nmeta_filter$sample_accession)))

colData(sj_sub)$Age             <- nmeta_filter$Age
colData(sj_sub)$study_accession <- nmeta_filter$study_accession
colnames(sj_sub)                <- nmeta_filter$sample_accession

# ---- Junction filtering parameters (sample-level, retina-only denominators) ----
min_reads_ann   <- 5L
min_frac_ann    <- 0.10
min_reads_nov   <- 5L
min_frac_nov    <- 0.25
min_reads_study <- 5L
min_studies_nov <- 3L     # novel junctions must be seen in MORE than this many studies

sj_mat    <- assay(sj_sub, "counts")
annot_vec <- rowData(sj_sub)$annot
n_samp    <- ncol(sj_mat)

ann_keep <- annot_vec == 1L & (rowSums(sj_mat >= min_reads_ann) >= min_frac_ann * n_samp)

study_seen <- vapply(
  split(seq_len(n_samp), colData(sj_sub)$study_accession),
  function(ix) rowSums(sj_mat[, ix, drop = FALSE] >= min_reads_study) > 0L,
  logical(nrow(sj_mat))
)
n_studies_seen <- rowSums(study_seen)

nov_keep <- annot_vec == 0L &
  (rowSums(sj_mat >= min_reads_nov) >= min_frac_nov * n_samp) &
  (n_studies_seen > min_studies_nov)

sj_sub <- sj_sub[ann_keep | nov_keep, ]
message("Retained ", sum(rowData(sj_sub)$annot == 1L), " annotated + ",
        sum(rowData(sj_sub)$annot == 0L), " novel junctions (n=", n_samp, " samples)")

# ---------------------------------------------------------
# Annotate junctions with transcripts: EXACT intron match only
# ---------------------------------------------------------
stopifnot(file.exists(gtf_path))
message("Annotating splice junctions with transcripts (exact intron match)...")

txdb         <- txdbmaker::makeTxDbFromGFF(file = gtf_path, format = "gtf")
tx_introns   <- GenomicFeatures::intronsByTranscript(txdb, use.names = TRUE)
flat_introns <- unlist(tx_introns)
flat_introns$transcript_id <- names(flat_introns)

sj_rd  <- rowData(sj_sub)
sj_str <- as.character(sj_rd$strand)
sj_str[!sj_str %in% c("+", "-")] <- "*"

sj_gr <- GRanges(
  seqnames = sj_rd$chr,
  ranges   = IRanges(start = sj_rd$start, end = sj_rd$end),
  strand   = sj_str
)

olaps <- GenomicRanges::findOverlaps(sj_gr, flat_introns, type = "equal", ignore.strand = FALSE)

ann_idx    <- which(sj_rd$annot == 1L)
frac_match <- mean(ann_idx %in% queryHits(olaps))
message(sprintf("%.1f%% of annotated junctions matched an intron exactly", 100 * frac_match))
if (frac_match < 0.80) {
  warning("Low exact-match rate for annotated junctions: check 0- vs 1-based coordinates ",
          "(try IRanges(start = start + 1, end = end)) and the GTF/annotation version.")
}

tx_by_sj <- split(flat_introns$transcript_id[subjectHits(olaps)], queryHits(olaps))
tx_by_sj <- lapply(tx_by_sj, unique)

rowData(sj_sub)$TRANSCRIPT_ID <- NA_character_
rowData(sj_sub)$TRANSCRIPT_ID[as.integer(names(tx_by_sj))] <-
  vapply(tx_by_sj, paste, character(1), collapse = ",")
rowData(sj_sub)$N_TRANSCRIPTS <- 0L
rowData(sj_sub)$N_TRANSCRIPTS[as.integer(names(tx_by_sj))] <- lengths(tx_by_sj)

# ============================================================================
# 9. Junction DGE on study x Age pseudobulk
# ============================================================================
sj_sub <- sj_sub[!is.na(rowData(sj_sub)$GENEID) & rowData(sj_sub)$GENEID != "", ]

n_multi <- sum(grepl(",", rowData(sj_sub)$GENEID))
if (n_multi > 0) message(n_multi, " junctions have multi-gene GENEID; consider excluding.")

sj_pb <- pb_sum(assay(sj_sub, "counts"))

dge_sj <- edgeR::DGEList(counts = sj_pb, genes = as.data.frame(rowData(sj_sub)))

keep_sj_expr <- edgeR::filterByExpr(dge_sj, design = design)
dge_sj       <- dge_sj[keep_sj_expr, , keep.lib.sizes = FALSE]
dge_sj       <- edgeR::normLibSizes(dge_sj)

dge_sj <- edgeR::estimateDisp(dge_sj, design)
fit_sj <- edgeR::glmQLFit(dge_sj, design, robust = TRUE)

sp_sj <- edgeR::diffSpliceDGE(fit_sj, coef = coef_of_interest, geneid = "GENEID", exonid = "jid")

sj_topsplice_exon  <- edgeR::topSpliceDGE(sp_sj, test = "exon",  number = Inf)
sj_topsplice_gene  <- edgeR::topSpliceDGE(sp_sj, test = "gene",  number = Inf)
sj_topsplice_simes <- edgeR::topSpliceDGE(sp_sj, test = "Simes", number = Inf)

# ---------------------------------------------------------
# 10. Junction group-level summaries (means across STUDY-level pseudobulk units)
# ---------------------------------------------------------
group_vec_sj <- pb_meta$Age

cpm_mat_sj <- edgeR::cpm(dge_sj)
cpm_by_group <- vapply(
  split(seq_along(group_vec_sj), group_vec_sj),
  function(idx) rowMeans(cpm_mat_sj[, idx, drop = FALSE]),
  numeric(nrow(cpm_mat_sj))
) |>
  as.data.frame() |>
  rename_with(~ paste0("mean_cpm_", .x))

raw_by_group <- vapply(
  split(seq_along(group_vec_sj), group_vec_sj),
  function(idx) rowMeans(dge_sj$counts[, idx, drop = FALSE]),
  numeric(nrow(dge_sj$counts))
) |>
  as.data.frame() |>
  rename_with(~ paste0("mean_raw_", .x))

sj_count_summary <- bind_cols(
  jid = dge_sj$genes$jid,
  cpm_by_group,
  raw_by_group
)

sj_topsplice_exon <- sj_topsplice_exon %>%
  left_join(sj_count_summary, by = "jid")

# ---------------------------------------------------------
# 11. Output generation & saving
# ---------------------------------------------------------
system("mkdir -p vogda")
saveRDS(list(se_sample = se, se_pb = se_pb), file = out_se)

fdr_threshold   <- 0.05
lfc_threshold   <- log2(1.5)   # gene-level |log2FC| to call "DE"
dfrac_threshold <- 0.10        # max |Δ transcript fraction| within a gene to call "DTU"

# --- Δ transcript fraction: mean across STUDY-level units (equal weight per study) ---
frac_kept <- tx_frac_pb[keep_tx, , drop = FALSE]
tx_delta <- tibble(
  TXNAME           = dge$genes$TXNAME,
  GENEID           = dge$genes$GENEID,
  mean_frac_Adult  = rowMeans(frac_kept[, pb_meta$Age == "Adult", drop = FALSE]),
  mean_frac_Fetal  = rowMeans(frac_kept[, pb_meta$Age == "Fetal", drop = FALSE])
) |>
  mutate(delta_frac = mean_frac_Fetal - mean_frac_Adult)

gene_dtu_effect <- tx_delta |>
  group_by(GENEID) |>
  summarise(max_abs_delta_frac = max(abs(delta_frac)), .groups = "drop")

pan_diff_table <- topsplice_gene |>
  dplyr::select(GENEID, Gene, FDR.ts_gene = FDR) |>
  inner_join(topsplice_simes |> dplyr::select(GENEID, FDR.ts_simes = FDR), by = 'GENEID') |>
  inner_join(topsplice_exon  |> dplyr::select(GENEID, TXNAME, FDR.ts_exon = FDR, logFC.ts_exon = logFC), by = 'GENEID') |>
  left_join(tx_delta |> dplyr::select(TXNAME, mean_frac_Adult, mean_frac_Fetal, delta_frac), by = 'TXNAME') |>
  left_join(gene_dtu_effect, by = 'GENEID') |>
  left_join(gene_de |> dplyr::select(GENEID = GeneID, logFC.gene_de = logFC, FDR.gene_de = FDR), by = 'GENEID') |>
  left_join(tx_de   |> dplyr::select(TXNAME, logFC.tx_de = logFC, FDR.tx_de = FDR), by = 'TXNAME') |>
  mutate(
    DE_tested    = !is.na(FDR.gene_de),
    Gene_DE_Sig  = DE_tested & FDR.gene_de < fdr_threshold & abs(logFC.gene_de) >= lfc_threshold,
    Gene_DTU_Sig = ((FDR.ts_simes < fdr_threshold) | (FDR.ts_gene < fdr_threshold)) &
      max_abs_delta_frac >= dfrac_threshold,
    Category = case_when(
      !DE_tested & Gene_DTU_Sig   ~ "DTU (gene DE not tested)",
      !DE_tested                  ~ "Not tested for DE; no DTU",
      Gene_DE_Sig & Gene_DTU_Sig  ~ "Both (DE + DTU)",
      Gene_DE_Sig                 ~ "DE only (No DTU)",
      Gene_DTU_Sig                ~ "DTU only (No DE)",
      TRUE                        ~ "None"
    )
  ) |>
  as_tibble()

out <- list(
  pan_diff_table     = pan_diff_table,
  gene_de            = gene_de,
  tx_de              = tx_de,
  topsplice_exon     = topsplice_exon,
  topsplice_gene     = topsplice_gene,
  topsplice_simes    = topsplice_simes,
  sj_topsplice_exon  = sj_topsplice_exon,
  sj_topsplice_gene  = sj_topsplice_gene,
  sj_topsplice_simes = sj_topsplice_simes,
  sj_count_summary   = sj_count_summary,
  sample_table       = nmeta_filter,
  pb_meta            = pb_meta,
  design             = design,
  thresholds         = list(fdr = fdr_threshold, lfc = lfc_threshold, dfrac = dfrac_threshold)
)

saveRDS(out, file = out_table)
message("Done!")
