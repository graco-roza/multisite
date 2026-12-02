# Shared data preparation and helpers for the TREAM case study (sourced by 01_metrics.R and 04_slopes.R).
suppressMessages({library(data.table); pkgload::load_all(".", quiet = TRUE)})
D <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data/dataset7_tream_bagit/data"
TAX <- Sys.getenv("TAXRES", "family")                    # "family" (all records at family level) or "finest" (finest consistent resolution per programme, see 00_taxonomy.R)
stopifnot(TAX %in% c("family", "finest")); UNIT <- if (TAX == "family") "families" else "taxa"
OUT <- paste0("dev/case_studies/tream_haase2023/results_", TAX); dir.create(file.path(OUT, "figures"), showWarnings = FALSE, recursive = TRUE)
BREAK <- 2010L; WMAX <- 10L; PAIRMAX <- 50000L; BUDGET <- 2000L
args <- commandArgs(TRUE)

# ---- data: same family-level community as the benchmark (family, or group when the family is blank; abundances summed per site and year) -------------------------------------
sl <- fread(file.path(D, "TREAM_siteLevel.csv"), encoding = "Latin-1"); sl[, site := as.character(site_id)]
sl[, programme := fifelse(is.na(study_id) | study_id == "", "unassigned", study_id)]
dup <- c("100000309", "100000308")                                   # duplicated locations named in the data descriptor
tx <- fread(file.path(D, "TREAM_allTaxa.csv"), encoding = "Latin-1"); setnames(tx, "site_id", "site"); tx[, site := as.character(site)]
tx <- tx[abundance > 0 & !site %in% dup & site %in% sl$site]; tx[, fam := fifelse(Family %in% c("", NA), Group, Family)]
if (TAX == "family") {
  cm <- tx[, .(abundance = sum(abundance)), by = .(site, year, fam)]; cm <- merge(cm, sl[, .(site, programme)], by = "site")
} else {                                                              # finest consistent resolution within each programme (00_taxonomy.R)
  source("dev/case_studies/tream_haase2023/00_taxonomy.R"); tx <- merge(add_ranks(tx), sl[, .(site, programme)], by = "site")
  tx <- rbindlist(lapply(split(tx, tx$programme), harmonise_programme)); cm <- tx[, .(abundance = sum(abundance)), by = .(site, year, programme, fam = node)]
}
progs <- sort(unique(sl$programme)); if (length(args)) progs <- intersect(progs, args)

# ---- helpers --------------------------------------------------------------------------------------------------------------------------------------------------------------
pair_list <- function(n) {                                             # fixed list of site pairs (all, or a reproducible subset when very many)
  if (n < 2L) return(matrix(integer(), 0, 2)); tot <- choose(n, 2)
  if (tot <= PAIRMAX) return(t(combn(n, 2)))
  set.seed(1); z <- unique(t(replicate(PAIRMAX * 1.2, sort(sample.int(n, 2L))))); z[seq_len(PAIRMAX), , drop = FALSE]
}
spatial_by_year <- function(p, sites, set) {                            # mean spatial dissimilarity per year over the SAME fixed list of pairs (those with both sites sampled that year)
  si <- match(sites, p$sites); pr <- pair_list(length(si)); if (!nrow(pr)) return(NULL)
  rows <- lapply(seq_along(p$times), function(t) {
    i1 <- p$index[si[pr[, 1]], t]; i2 <- p$index[si[pr[, 2]], t]; ok <- !is.na(i1) & !is.na(i2); if (!any(ok)) return(NULL)
    A <- cbind(i1[ok], i2[ok]); s <- pr[ok, , drop = FALSE]
    inc <- .zst_account(p$x + 0, A, A, "incidence")$endpoint; zn <- inc[, "Z0"] / inc[, "alpha0"]
    here <- unique(c(s[, 1], s[, 2])); lz <- zeta_lczd(p$a[p$index[si[here], t], , drop = FALSE], 2L, "relative")     # package function: exact order-2 relative-abundance dissimilarity and local contributions
    data.frame(set = set, year = p$times[t], pairs = sum(ok), sites_in_pairs = length(here), zeta_norm_incidence = mean(zn), dissim_incidence = mean(1 - zn),
               dissim_relative = mean(lz$expected_dissimilarity), lczd_max = max(lz$LCZD), lczd_cv = stats::sd(lz$relative_distinctiveness))
  })
  do.call(rbind, rows)
}
decompose <- function(comm, interval, metric) {                         # existing framework: exact accounting of the change in dissimilarity between pairs of dates
  tr <- st_transitions(comm, time = "year", interval = interval, q = 2L, budget = BUDGET, metric = metric, seed = 1L)
  dc <- st_decompose(tr); list(contrasts = dc$contrasts, overall = dc$metacommunity)
}

