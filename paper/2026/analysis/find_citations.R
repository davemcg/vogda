# install.packages(c("httr", "jsonlite", "xml2", "readr"))
library(httr)
library(jsonlite)
library(xml2)
library(readr)

EU      <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
API_KEY <- "8d33dae565ca3a523495197da36cc085d308"                       # optional NCBI key: 10 req/s instead of 3
DELAY   <- if (nzchar(API_KEY)) 0.12 else 0.4

eu <- function(tool, ...) {
  Sys.sleep(DELAY)
  q <- list(...)
  if (nzchar(API_KEY)) q$api_key <- API_KEY
  r <- RETRY("GET", paste0(EU, tool), query = q, times = 3, quiet = TRUE)
  stop_for_status(r)
  content(r, as = "text", encoding = "UTF-8")
}

# SRA study accession -> BioProject (+ SRA uid for fallback)
get_bioproject <- function(study) {
  ids <- fromJSON(eu("esearch.fcgi", db = "sra",
                     term = paste0(study, "[Accession]"),
                     retmode = "json"))$esearchresult$idlist
  if (length(ids) == 0) return(list(bp = NA_character_, uid = NA_character_))
  x  <- eu("esummary.fcgi", db = "sra", id = ids[1])
  x  <- gsub("&lt;", "<", gsub("&gt;", ">", x, fixed = TRUE), fixed = TRUE)
  m  <- regmatches(x, regexpr("<Bioproject>PRJ[A-Z0-9]+</Bioproject>", x))
  bp <- if (length(m)) gsub("</?Bioproject>", "", m) else NA_character_
  list(bp = bp, uid = ids[1])
}

linked_pmids <- function(dbfrom, id) {
  j <- fromJSON(eu("elink.fcgi", dbfrom = dbfrom, db = "pubmed",
                   id = id, retmode = "json"), simplifyVector = FALSE)
  out <- character()
  for (ls in j$linksets)
    for (d in ls$linksetdbs)
      out <- c(out, unlist(d$links))
  unique(out)
}

get_pmids <- function(bp, uid) {
  out <- character()
  if (!is.na(bp)) {
    buid <- fromJSON(eu("esearch.fcgi", db = "bioproject",
                        term = paste0(bp, "[Project Accession]"),
                        retmode = "json"))$esearchresult$idlist
    if (length(buid)) out <- linked_pmids("bioproject", buid[1])
  }
  if (length(out) == 0 && !is.na(uid)) out <- linked_pmids("sra", uid)
  sort(unique(out))
}

get_authors <- function(pmid) {
  doc <- read_xml(eu("efetch.fcgi", db = "pubmed", id = pmid, retmode = "xml"))
  au  <- xml_find_all(doc, ".//AuthorList/Author")
  nm  <- vapply(au, function(a) {
    ln <- xml_text(xml_find_first(a, "LastName"))
    ini <- xml_text(xml_find_first(a, "Initials"))
    if (is.na(ln)) return(NA_character_)
    trimws(paste(ln, ifelse(is.na(ini), "", ini)))
  }, character(1))
  nm[!is.na(nm)]
}

# ---- read study list (file is latin-1, not UTF-8) ----
meta <- read_tsv("paper/2026/analysis/data/2026_05_28_EiaD.meta.tsv.gz",
                 locale = locale(encoding = "latin1"),
                 col_types = cols(.default = "c"),
                 col_select = c(study_accession, study_title),
                 progress = FALSE)
studies <- meta[!duplicated(meta$study_accession), ]

# ---- look up each study ----
res <- lapply(seq_len(nrow(studies)), function(i) {
  s <- studies$study_accession[i]
  message(sprintf("[%d/%d] %s", i, nrow(studies), s))
  tryCatch({
    b  <- get_bioproject(s)
    pm <- get_pmids(b$bp, b$uid)
    if (length(pm)) {
      a <- get_authors(pm[1])
      data.frame(study_accession = s, bioproject = b$bp,
                 PMID = paste(pm, collapse = ";"),
                 first_author = if (length(a)) a[1] else NA,
                 last_author  = if (length(a)) a[length(a)] else NA,
                 n_pmids = length(pm), study_title = studies$study_title[i],
                 stringsAsFactors = FALSE)
    } else {
      data.frame(study_accession = s, bioproject = b$bp, PMID = NA,
                 first_author = NA, last_author = NA, n_pmids = 0,
                 study_title = studies$study_title[i], stringsAsFactors = FALSE)
    }
  }, error = function(e) {
    data.frame(study_accession = s, bioproject = NA, PMID = NA,
               first_author = NA, last_author = NA, n_pmids = NA,
               study_title = paste("ERROR:", conditionMessage(e)),
               stringsAsFactors = FALSE)
  })
})
res <- do.call(rbind, res)

write_tsv(res, "study_pmids.tsv", na = "NA")
print(res[, c("study_accession", "PMID", "first_author", "last_author", "n_pmids")],
      row.names = FALSE)
