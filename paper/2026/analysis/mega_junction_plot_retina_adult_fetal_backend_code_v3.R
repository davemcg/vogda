# ============================================================================
# Backend for the fetal vs adult retina differential-junction "mega plot" (v3)
#
# v2 -> v3:
#   * "Next most used junction": the most-used OTHER junction sharing the
#     target's donor/acceptor (or in its gene, psi_mode = "gene"), if it passes
#     comp_min_reads and comp_min_frac. Shown in the PSI panel (side by side),
#     the cpm stack, the gene model, the heatmap overlay, and the plot window.
#   * Study legend removed from the PSI panel (points still coloured by study).
#   * Gene-model panel shows the WHOLE gene, with the heatmap window shaded.
#     (A heatmap exon/junction overlay was tried and dropped: it would need
#     changes inside supeRwig.)
#
# v1 -> v2 (still in place): single sample source of truth (diff_res$sample_table),
# resources built once, gene+strand-restricted exon matching, minus-strand
# window fix, PSI panel, stats in the title, tryCatch around every panel.
#
# NOT RUN against your data (no R / HDF5 data in my sandbox).
# ============================================================================

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

# ----------------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------------

safe_panel <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    message("[panel failed: ", label, "] ", conditionMessage(e))
    ggplot() +
      annotate("text", x = 0, y = 0, size = 3, hjust = 0.5,
               label = paste0(label, " failed:\n", conditionMessage(e))) +
      theme_void()
  })
}

subset_to_analysis_samples <- function(se, st, label) {
  ids <- if ("sample_accession" %in% colnames(colData(se))) {
    as.character(colData(se)$sample_accession)
  } else {
    colnames(se)
  }
  m    <- match(st$sample_accession, ids)
  keep <- !is.na(m)
  message(sprintf("%s: %d / %d analysis samples found", label, sum(keep), nrow(st)))
  if (mean(keep) < 0.9) {
    warning(label, ": <90% of analysis samples found - check sample_accession ",
            "naming between this object and diff_res$sample_table")
  }
  se <- se[, m[keep]]
  colnames(se) <- st$sample_accession[keep]
  for (cn in intersect(c("Age", "study_accession", "Source"), names(st))) {
    colData(se)[[cn]] <- st[[cn]][keep]
  }
  se
}

age_label_fun <- function(Age, Source, model_sources) {
  ifelse(Age == "Fetal" & Source %in% model_sources,
         paste0("Fetal (", Source, ")"), as.character(Age))
}

# ----------------------------------------------------------------------------
# supeRwig context (built once; one copy per junction-annotation mode)
# ----------------------------------------------------------------------------

make_ctx <- function(cfg, st, ref_only) {
  ctx <- supeRwig:::build_context(
    se_dir      = cfg$se_dir,
    sj_se_dir   = cfg$sj_se_dir,
    bigwig_base = cfg$bigwig_base,
    anno_fst    = cfg$anno_fst,
    bigwig_ext  = cfg$bigwig_ext,
    n_workers   = cfg$n_workers
  )

  meta <- ctx$eiad_meta
  if ("sample_accession" %in% names(meta)) {
    meta <- meta |> dplyr::filter(sample_accession %in% st$sample_accession)
    mi   <- match(meta$sample_accession, st$sample_accession)
    meta$Age <- age_label_fun(st$Age[mi], st$Source[mi], cfg$model_sources)
  } else {
    warning("ctx$eiad_meta has no sample_accession column; falling back to the ",
            "v1 hard-coded filters (NOT guaranteed to match the stats).")
    meta <- meta |> dplyr::filter(Tissue == "Retina",
                                  Sub_Tissue != "Endothelial" | is.na(Sub_Tissue))
    meta$Age[is.na(meta$Age)] <- meta$Source[is.na(meta$Age)]
  }
  ctx$eiad_meta <- meta

  if (ref_only) {
    ctx$sj_row_meta <- ctx$sj_row_meta[SummarizedExperiment::rowData(ctx$sj_se)$annot == 1, ]
  }
  ctx
}

# ----------------------------------------------------------------------------
# Build every expensive resource once
# ----------------------------------------------------------------------------

build_mega_resources <- function(cfg, cts, exon, sj, diff_res) {

  st <- as.data.frame(diff_res$sample_table)
  need <- c("sample_accession", "Age", "study_accession")
  stopifnot(all(need %in% names(st)))
  if (!"Source" %in% names(st)) st$Source <- NA_character_
  st$Age <- as.character(st$Age)

  cts_ana  <- subset_to_analysis_samples(cts,  st, "gene cpm")
  exon_ana <- subset_to_analysis_samples(exon, st, "exon cpm")
  sj_ana   <- subset_to_analysis_samples(sj,   st, "junction")

  exon_rd <- as.data.table(as.data.frame(rowData(exon)))
  exon_rd[, id := rownames(exon)]
  stopifnot(all(c("Chr", "start", "end", "strand", "gene_name") %in% names(exon_rd)))
  exon_rd[, `:=`(start = as.integer(start), end = as.integer(end))]

  sj_rd <- as.data.table(as.data.frame(rowData(sj_ana)))
  sj_rd[, row_i := .I]
  keep_cols <- intersect(c("row_i", "jid", "chr", "start", "end", "strand",
                           "SYMBOL", "GENEID", "annot"), names(sj_rd))
  sj_rd <- sj_rd[, ..keep_cols]
  sj_rd[, `:=`(start = as.integer(start), end = as.integer(end))]
  if (!"GENEID" %in% names(sj_rd)) sj_rd[, GENEID := NA_character_]
  setkey(sj_rd, jid)

  diff_tab <- as.data.table(as.data.frame(diff_res$sj_topsplice_exon))

  list(
    cfg = cfg,
    cts = cts, cts_ana = cts_ana, exon_ana = exon_ana, sj_ana = sj_ana,
    exon_rd = exon_rd, sj_rd = sj_rd,
    diff_tab = diff_tab,
    st = st,
    ctx_ref = make_ctx(cfg, st, ref_only = TRUE),
    ctx_all = make_ctx(cfg, st, ref_only = FALSE)
  )
}

# ----------------------------------------------------------------------------
# Upstream / downstream exon: boundary match inside the junction's gene+strand
#   Assumes junction start/end = first/last INTRON base (1-based, STAR style).
# ----------------------------------------------------------------------------

resolve_boundary_exons <- function(jstart, jend, jstrand, .gene, .chr, exon_rd) {
  ex <- exon_rd[gene_name == .gene & Chr == .chr]
  if (jstrand %in% c("+", "-")) ex <- ex[strand == jstrand]
  if (nrow(ex) == 0) return(NULL)

  left_cand  <- ex[start < jstart]
  right_cand <- ex[end   > jend]
  if (nrow(left_cand) == 0 || nrow(right_cand) == 0) return(NULL)

  left  <- left_cand [which.min(abs(end   - (jstart - 1L)))]
  right <- right_cand[which.min(abs(start - (jend   + 1L)))]
  dl <- left$end    - (jstart - 1L)
  dr <- right$start - (jend   + 1L)

  minus <- identical(jstrand, "-")
  list(left = left, right = right, dl = dl, dr = dr,
       upstream   = if (minus) right else left,
       downstream = if (minus) left  else right,
       up_off     = if (minus) dr else dl,
       down_off   = if (minus) dl else dr,
       exact      = (dl == 0L && dr == 0L))
}

check_coordinate_convention <- function(res, n = 2000, seed = 1) {
  set.seed(seed)
  rd <- res$sj_rd[annot == 1 & !is.na(SYMBOL) & SYMBOL != ""]
  rd <- rd[sample.int(nrow(rd), min(n, nrow(rd)))]
  off <- lapply(seq_len(nrow(rd)), function(i) {
    b <- resolve_boundary_exons(rd$start[i], rd$end[i], as.character(rd$strand[i]),
                                rd$SYMBOL[i], rd$chr[i], res$exon_rd)
    if (is.null(b)) c(dl = NA_integer_, dr = NA_integer_) else c(dl = b$dl, dr = b$dr)
  })
  off <- as.data.frame(do.call(rbind, off))
  list(
    n_no_match       = sum(is.na(off$dl)),
    left_offset_tab  = sort(table(pmax(pmin(off$dl, 5), -5)), decreasing = TRUE),
    right_offset_tab = sort(table(pmax(pmin(off$dr, 5), -5)), decreasing = TRUE)
  )
}

# ----------------------------------------------------------------------------
# PSI for the target junction AND its "next most used" competitor
#   Denominator (shared by both): target + every junction on the same
#   chr/strand sharing its donor or acceptor ("shared_site"), or every junction
#   in the gene ("gene"). So PSI_target + PSI_competitor <= 1.
#   Competitor = highest total-read OTHER junction in that set, kept only if
#     total reads >= cfg$comp_min_reads   (default 20)   AND
#     total reads / total reads of the whole set >= cfg$comp_min_frac (0.05)
#   Study-level values pool counts within study x Age (matches pseudobulk test).
# ----------------------------------------------------------------------------

psi_tables <- function(num, den, st, min_den, model_sources) {
  samp <- data.frame(
    sample_accession = st$sample_accession,
    study_accession  = st$study_accession,
    Age              = factor(st$Age, levels = c("Adult", "Fetal")),
    Source           = st$Source,
    num              = as.numeric(num),
    den              = as.numeric(den),
    stringsAsFactors = FALSE
  )
  samp$psi <- ifelse(samp$den >= min_den, samp$num / samp$den, NA_real_)

  pool <- function(d) {
    d |>
      dplyr::group_by(study_accession, Age) |>
      dplyr::summarise(num = sum(num), den = sum(den), n_samples = dplyr::n(),
                       .groups = "drop") |>
      dplyr::mutate(psi = ifelse(den >= min_den, num / den, NA_real_))
  }
  pb      <- pool(samp)
  pb_tiss <- pool(samp[!(samp$Source %in% model_sources), ])

  mean_psi <- function(p, grp) {
    v <- p$psi[p$Age == grp & !is.na(p$psi)]
    if (length(v)) mean(v) else NA_real_
  }
  pa <- mean_psi(pb, "Adult"); pf <- mean_psi(pb, "Fetal"); pft <- mean_psi(pb_tiss, "Fetal")
  list(
    samp = samp, pb = pb,
    stats = tibble::tibble(
      psi_Adult = pa, psi_Fetal = pf, delta_psi = pf - pa,
      psi_Fetal_tissue_only = pft, delta_psi_fetal_tissue_only = pft - pa,
      n_studies_Adult = sum(pb$Age == "Adult" & !is.na(pb$psi)),
      n_studies_Fetal = sum(pb$Age == "Fetal" & !is.na(pb$psi)))
  )
}

junction_psi <- function(jid_of_interest, res, mode = res$cfg$psi_mode) {
  cfg <- res$cfg
  rd  <- res$sj_rd
  j   <- rd[.(jid_of_interest)]
  if (nrow(j) == 0 || is.na(j$row_i[1])) stop("junction not in sj object: ", jid_of_interest)
  j <- j[1]

  cset <- if (mode == "gene" && !is.na(j$GENEID) && j$GENEID != "") {
    rd[GENEID == j$GENEID]
  } else {
    rd[chr == j$chr & strand == j$strand & (start == j$start | end == j$end)]
  }
  self <- which(cset$jid == jid_of_interest)
  m <- as.matrix(SummarizedExperiment::assay(res$sj_ana[cset$row_i, ], "counts"))

  st <- res$st
  stopifnot(identical(colnames(m), as.character(st$sample_accession)))
  den <- colSums(m)
  min_den <- cfg$psi_min_denom %||% 10

  tgt <- psi_tables(m[self, ], den, st, min_den, cfg$model_sources)

  # ---- next most used junction (past threshold)
  comp <- NULL
  tot  <- rowSums(m)
  others <- setdiff(seq_len(nrow(m)), self)
  if (length(others) > 0) {
    best <- others[which.max(tot[others])]
    if (tot[best] >= (cfg$comp_min_reads %||% 20) &&
        tot[best] / sum(tot) >= (cfg$comp_min_frac %||% 0.05)) {
      comp <- psi_tables(m[best, ], den, st, min_den, cfg$model_sources)
      comp$jid   <- cset$jid[best]
      comp$total <- tot[best]
    }
  }

  summ <- dplyr::bind_cols(
    tibble::tibble(jid = jid_of_interest, n_competing = nrow(cset) - 1L),
    tgt$stats,
    tibble::tibble(
      comp_jid         = if (is.null(comp)) NA_character_ else comp$jid,
      comp_total_reads = if (is.null(comp)) NA_real_ else comp$total,
      comp_psi_Adult   = if (is.null(comp)) NA_real_ else comp$stats$psi_Adult,
      comp_psi_Fetal   = if (is.null(comp)) NA_real_ else comp$stats$psi_Fetal,
      comp_delta_psi   = if (is.null(comp)) NA_real_ else comp$stats$delta_psi)
  )
  list(summary = summ, samp = tgt$samp, pb = tgt$pb, mode = mode, comp = comp)
}

# Side-by-side PSI panels: selected junction | next most used junction.
# Points are coloured by study but the study legend is intentionally dropped.
psi_plot <- function(p, plot_theme = NULL) {
  s <- p$summary
  # Use the SAME theme object geyser put on the all-tissue plot (if supplied).
  # An empty plot$theme means geyser relies on the session default theme.
  base_theme <- if (is.null(plot_theme)) {
    theme_bw(base_size = 11)
  } else if (length(plot_theme) == 0) {
    theme_get()
  } else {
    plot_theme
  }
  if (s$n_competing == 0) {
    return(ggplot() + annotate("text", x = 0, y = 0, size = 3.5,
      label = "No other junction shares this donor/acceptor\n(PSI undefined; use psi_mode = 'gene')") +
      theme_void())
  }
  lab_t <- "Selected junction"
  lab_c <- if (!is.null(p$comp)) paste0("Next most used\n", p$comp$jid) else NULL

  samp <- dplyr::mutate(p$samp, panel = lab_t)
  pb   <- dplyr::mutate(p$pb,   panel = lab_t)
  if (!is.null(p$comp)) {
    samp <- dplyr::bind_rows(samp, dplyr::mutate(p$comp$samp, panel = lab_c))
    pb   <- dplyr::bind_rows(pb,   dplyr::mutate(p$comp$pb,   panel = lab_c))
  }
  samp$panel <- factor(samp$panel, levels = c(lab_t, lab_c))
  pb$panel   <- factor(pb$panel,   levels = c(lab_t, lab_c))
  samp <- samp[!is.na(samp$psi), ]
  pb   <- pb[!is.na(pb$psi), ]

  ggplot(samp, aes(Age, psi)) +
    geom_jitter(width = 0.15, height = 0, colour = "grey70", size = 0.8, alpha = 0.7) +
    geom_point(data = pb, aes(fill = study_accession, size = den),
               shape = 21, colour = "black", alpha = 0.9,
               position = position_jitter(width = 0.08, height = 0, seed = 1)) +
    stat_summary(data = pb, aes(y = psi), fun = mean,
                 geom = "point", shape = 95, size = 10, colour = "black") +
    facet_wrap(~panel, nrow = 1) +
    scale_size_continuous(range = c(2, 6), guide = "none") +
    scale_y_continuous(limits = c(0, 1)) +
    guides(fill = "none") +                       # study legend removed
    labs(x = NULL, y = "PSI") +
    base_theme +
    theme(legend.position = "none",
          strip.text = element_text(size = 8),
          plot.subtitle = element_text(size = 8, colour = "grey30"))
}

# ----------------------------------------------------------------------------
# Gene-model panel: the WHOLE gene (all exons of the gene on this chr/strand),
# with the heatmap's genomic window (heat_win) shaded. Target junction arc on
# top, next most used junction arc below (needs ggtranscript >= 0.99 for
# junction.orientation = "top"/"bottom"; if your version lacks it, delete those
# two arguments).
# ----------------------------------------------------------------------------

super_tx_panel <- function(g, chr, jrow, bnd, heat_win, res, title, crow = NULL) {
  .g <- g; .chr <- chr
  ex <- res$exon_rd[gene_name == .g & Chr == .chr]
  if (jrow$strand %in% c("+", "-")) ex <- ex[strand == jrow$strand]
  ex <- unique(ex, by = c("start", "end"))
  if (nrow(ex) == 0) stop("no exons found for ", g)
  ex[, exon_status := fifelse(id == bnd$upstream$id, "Upstream exon",
                       fifelse(id == bnd$downstream$id, "Downstream exon", "Other exons"))]
  ex[, tx_idx := 1]
  marked <- ex[exon_status != "Other exons"]
  marked[, mid_x := (start + end) / 2]

  # full gene extent (include junction/competitor ends in case they fall outside annotated exons)
  xs <- c(ex$start, jrow$start, if (!is.null(crow)) crow$start)
  xe <- c(ex$end,   jrow$end,   if (!is.null(crow)) crow$end)
  gene_pad <- 0.02 * (max(xe) - min(xs))
  win <- c(min(xs) - gene_pad, max(xe) + gene_pad)

  strand_val <- jrow$strand
  spine <- data.table(draw_start = if (strand_val == "-") max(xe) else min(xs),
                      draw_end   = if (strand_val == "-") min(xs) else max(xe), tx_idx = 1)
  jdf <- data.table(start = as.numeric(jrow$start), end = as.numeric(jrow$end),
                    tx_idx = 1, label = jrow$jid)
  hw <- data.table(xmin = heat_win[1], xmax = heat_win[2])

  p <- ggplot() +
    geom_rect(data = hw, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              fill = "#F0E442", alpha = 0.35) +
    geom_segment(data = spine, aes(x = draw_start, xend = draw_end, y = tx_idx, yend = tx_idx),
                 colour = "grey40", linewidth = 0.6,
                 arrow = arrow(length = unit(0.08, "inches"), type = "closed",
                               ends = if (strand_val == "-") "first" else "last")) +
    geom_rect(data = ex, aes(xmin = start - 0.5, xmax = end + 0.5,
                             ymin = tx_idx - 0.2, ymax = tx_idx + 0.2),
              fill = "grey75", colour = "black", linewidth = 0.3) +
    geom_point(data = marked, aes(x = mid_x, y = tx_idx - 0.35, colour = exon_status), size = 3) +
    ggtranscript::geom_junction(data = jdf, aes(xstart = start, xend = end, y = tx_idx),
                                colour = "#D55E00", linewidth = 0.8, junction.y.max = 1,
                                junction.orientation = "top") +
    geom_label(data = jdf, aes(x = (start + end) / 2, y = 1.35, label = label),
               colour = "#D55E00", fill = "white", size = 3,
               label.padding = unit(0.15, "lines"), linewidth = 0.2)

  if (!is.null(crow)) {
    cdf <- data.table(start = as.numeric(crow$start), end = as.numeric(crow$end),
                      tx_idx = 1, label = paste0("next: ", crow$jid))
    p <- p +
      ggtranscript::geom_junction(data = cdf, aes(xstart = start, xend = end, y = tx_idx),
                                  colour = "#CC79A7", linewidth = 0.8, junction.y.max = 1,
                                  junction.orientation = "bottom") +
      geom_label(data = cdf, aes(x = (start + end) / 2, y = 0.25, label = label),
                 colour = "#CC79A7", fill = "white", size = 3,
                 label.padding = unit(0.15, "lines"), linewidth = 0.2)
  }

  p +
    scale_colour_manual(values = c("Upstream exon" = "#0072B2", "Downstream exon" = "#009E73"),
                        name = NULL) +
    scale_y_continuous(breaks = NULL, expand = expansion(add = c(0.5, 0.6))) +
    scale_x_continuous(expand = expansion(mult = 0),
                       labels = function(x) format(x, big.mark = ",", scientific = FALSE)) +
    coord_cartesian(xlim = win, clip = "off") +
    labs(x = paste0("Genomic coordinate (", chr, ", ", strand_val, " strand)"), y = NULL,
         title = title) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          legend.position = "bottom", plot.title = element_text(face = "bold", size = 12))
}

# ----------------------------------------------------------------------------
# The mega plot for one junction. Returns list(plot, summary).
# pad_left / pad_right = bp added to the LEFT / RIGHT (genomic) edge of the window.
# ----------------------------------------------------------------------------

mega_maker <- function(jid_of_interest, res,
                       pad_left = 1000, pad_right = 1000,
                       max_samples_heatmap = 5,
                       group_col = "Age") {

  cfg  <- res$cfg
  jrow <- res$sj_rd[.(jid_of_interest)][1]
  drow <- res$diff_tab[jid == jid_of_interest][1]
  g    <- jrow$SYMBOL
  if (is.na(g) || g == "") stop("junction has no SYMBOL: ", jid_of_interest)
  annot_lab <- if (!is.na(jrow$annot) && jrow$annot == 1) "annotated" else "novel"

  bnd <- resolve_boundary_exons(jrow$start, jrow$end, as.character(jrow$strand),
                                g, jrow$chr, res$exon_rd)
  if (is.null(bnd)) stop("could not find flanking exons for ", jid_of_interest)

  # ---- PSI + next most used junction
  psi <- tryCatch(junction_psi(jid_of_interest, res), error = function(e) {
    message("[psi failed] ", conditionMessage(e)); NULL })
  comp_id <- if (!is.null(psi) && !is.null(psi$comp)) psi$comp$jid else NULL
  crow    <- if (!is.null(comp_id)) res$sj_rd[.(comp_id)][1] else NULL

  # ---- window (optionally widened to include the competitor junction)
  xs <- c(bnd$left$start, bnd$right$start, jrow$start)
  xe <- c(bnd$left$end,   bnd$right$end,   jrow$end)
  if (!is.null(crow) && isTRUE(cfg$comp_in_window %||% TRUE)) {
    xs <- c(xs, crow$start); xe <- c(xe, crow$end)
  }
  win <- c(min(xs) - pad_left, max(xe) + pad_right)

  # ---- title / subtitle (positive logFC = higher in Fetal)
  fmt <- function(x, d = 2) ifelse(is.na(x), "NA", formatC(x, digits = d, format = "g"))
  title <- sprintf("%s | %s | %s", g, jid_of_interest, annot_lab)
  subtitle <- sprintf(
    "edgeR diffSplice: logFC (Fetal vs Adult) = %s, FDR = %s%s%s%s",
    fmt(drow$logFC), fmt(drow$FDR),
    if (!is.null(psi)) sprintf(" | PSI Adult %s -> Fetal %s (dPSI %s; fetal-tissue-only dPSI %s)",
                               fmt(psi$summary$psi_Adult), fmt(psi$summary$psi_Fetal),
                               fmt(psi$summary$delta_psi), fmt(psi$summary$delta_psi_fetal_tissue_only)) else "",
    if (!is.null(comp_id)) sprintf(" | next junction %s (dPSI %s)", comp_id, fmt(psi$summary$comp_delta_psi)) else "",
    if (!bnd$exact) sprintf(" | flanking-exon boundary offsets: up %+d bp, down %+d bp",
                            bnd$up_off, bnd$down_off) else "")

  # ---- gene expression panels
  shared <- new.env()   # lets panels pass objects out of safe_panel()'s promise
  shared$theme <- NULL
  body_plot <- safe_panel({
    r <- geyser::geyser_boxplot(
      rse = res$cts, features = g, groupings = c("Tissue"), slot = "cpm",
      feature_col = "gene_name", color_by = "Tissue", color_palette = "okabe",
      expression_scale = TRUE, show_points = TRUE, point_size = 0.5,
      data_source_name = "EiaD")
    shared$theme <- r$plot$theme    # geyser's own theme, captured BEFORE my tweaks
    r$plot + coord_flip() +
      theme(plot.margin = unit(c(1, 1, 1, 20), "pt"),
            axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
      labs(caption = "")
  }, "body expression")

  retina_gene_plot <- safe_panel({
    r <- geyser::geyser_boxplot(
      rse = res$cts_ana, features = g, groupings = c(group_col), slot = "cpm",
      feature_col = "gene_name", color_by = "Source", color_palette = "okabe",
      expression_scale = TRUE, show_points = TRUE, point_size = 0.5,
      data_source_name = "EiaD")
    r$plot + coord_flip() +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5), legend.position = "bottom") +
      labs(caption = "") + ggtitle(paste0(g, " gene expression (analysis samples)"))
  }, "retina gene expression")

  psi_panel <- safe_panel({
    if (is.null(psi)) stop("PSI unavailable")
    psi_plot(psi, plot_theme = shared$theme)
  }, "PSI")

  # ---- upstream exon / junction / [next junction] / downstream exon (cpm) stack
  one_box <- function(se, feature, ttl) {
    r <- geyser::geyser_boxplot(
      rse = se, features = feature, groupings = c(group_col), slot = "cpm",
      feature_col = "row names", color_by = "Source", color_palette = "okabe",
      expression_scale = TRUE, show_points = TRUE, point_size = 0.5,
      data_source_name = "EiaD")
    r$plot + coord_flip() + ggtitle(ttl) + labs(caption = "") +
      theme(legend.position = "none")
  }
  up_id   <- bnd$upstream$id
  down_id <- bnd$downstream$id
  no_x    <- theme(axis.title.x = element_blank())

  stack_list <- list(
    safe_panel(one_box(res$exon_ana[up_id, ], up_id,
                       paste0("Upstream exon (cpm)",
                              if (bnd$up_off != 0) sprintf(" [%+d bp]", bnd$up_off) else "")) + no_x,
               "upstream exon"),
    safe_panel(one_box(res$sj_ana[jid_of_interest, ], jid_of_interest,
                       "Selected junction (cpm)") + no_x, "junction cpm")
  )
  if (!is.null(comp_id)) {
    stack_list[[length(stack_list) + 1]] <-
      safe_panel(one_box(res$sj_ana[comp_id, ], comp_id,
                         paste0("Next most used junction (cpm): ", comp_id)) + no_x,
                 "next junction cpm")
  }
  stack_list[[length(stack_list) + 1]] <-
    safe_panel(one_box(res$exon_ana[down_id, ], down_id,
                       paste0("Downstream exon (cpm)",
                              if (bnd$down_off != 0) sprintf(" [%+d bp]", bnd$down_off) else "")),
               "downstream exon")
  stack_plot <- Reduce(`/`, stack_list)

  # ---- coverage heatmap (no overlay; supeRwig itself would need changes for that)
  ctx <- if (!is.na(jrow$annot) && jrow$annot == 1) res$ctx_ref else res$ctx_all
  heat <- safe_panel({
    b <- supeRwig:::plot_region_heatmap(
      ctx = ctx, max_samples = max_samples_heatmap, chr = jrow$chr,
      start = win[1], end = win[2], facet_cols = c("Tissue", "Age"),
      palette = "magma", show_transcripts = TRUE, show_column_axis = FALSE)
    patchwork::wrap_elements(full = grid::grid.grabExpr(ComplexHeatmap::draw(b)))
  }, "coverage heatmap")

  # ---- gene model: the ENTIRE gene; the heatmap window is shaded on it
  tx_plot <- safe_panel(super_tx_panel(g, jrow$chr, jrow, bnd, win, res,
                                       paste0(g, " gene model (full gene; shaded = heatmap window)"), crow),
                        "gene model")

  # Letters follow the order added:
  # A body, B retina gene, C PSI, D stack, E heatmap, F gene model
  # Row 1 = gene model (short), row 2 = A (half width) | B | C, row 3 = stack | heatmap (tall)
  layout <- "
FFFFFFFFFFFF
AAAAAABBBCCC
DDDDDEEEEEEE
"
  hts <- cfg$row_heights %||% c(1.1, 2.4, 6.5)
  full <- suppressWarnings(
    body_plot + retina_gene_plot + psi_panel + stack_plot + heat + tx_plot +
      plot_layout(design = layout, heights = hts) +
      plot_annotation(title = title, subtitle = subtitle,
                      theme = theme(plot.title = element_text(face = "bold", size = 16),
                                    plot.subtitle = element_text(size = 10)))
  )

  summ <- tibble::tibble(
    jid = jid_of_interest, SYMBOL = g, annot = jrow$annot,
    logFC = drow$logFC, FDR = drow$FDR,
    exons_exact = bnd$exact, up_off = bnd$up_off, down_off = bnd$down_off
  )
  if (!is.null(psi)) summ <- dplyr::left_join(summ, psi$summary, by = "jid")
  list(plot = full, summary = summ)
}

