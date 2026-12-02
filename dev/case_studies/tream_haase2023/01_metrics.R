# TREAM case study (extends Haase et al. 2023, Nature 620:582): does stagnation in local richness and abundance coexist with regional compositional reorganisation?
# Strictly descriptive. Every monitoring programme (study_id) is analysed on its own, with no minimum number of sites beyond the 2 sites that an order-2 combination needs.
# Usage: Rscript dev/case_studies/tream_haase2023/01_metrics.R [programme ...]   (no arguments: all programmes)
suppressMessages({library(data.table); pkgload::load_all(".", quiet = TRUE)})
D <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data/dataset7_tream_bagit/data"
OUT <- "dev/case_studies/tream_haase2023/results"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
BREAK <- 2010L; WMAX <- 10L; PAIRMAX <- 50000L; BUDGET <- 2000L
args <- commandArgs(TRUE)

# ---- data: same family-level community as the benchmark (family, or group when the family is blank; abundances summed per site and year) -------------------------------------
sl <- fread(file.path(D, "TREAM_siteLevel.csv"), encoding = "Latin-1"); sl[, site := as.character(site_id)]
sl[, programme := fifelse(is.na(study_id) | study_id == "", "unassigned", study_id)]
dup <- c("100000309", "100000308")                                   # duplicated locations named in the data descriptor
tx <- fread(file.path(D, "TREAM_allTaxa.csv"), encoding = "Latin-1"); setnames(tx, "site_id", "site"); tx[, site := as.character(site)]
tx <- tx[abundance > 0 & !site %in% dup & site %in% sl$site]; tx[, fam := fifelse(Family %in% c("", NA), Group, Family)]
cm <- tx[, .(abundance = sum(abundance)), by = .(site, year, fam)]; cm <- merge(cm, sl[, .(site, programme)], by = "site")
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
    inc <- .zst_account(p$x + 0, A, A, "incidence")$endpoint; rel <- .zst_account(p$a, A, A, "relative")$endpoint
    zn <- inc[, "Z0"] / inc[, "alpha0"]; dr <- rel[, "D0"]
    lcz <- tapply(c(dr, dr), c(s[, 1], s[, 2]), mean)                    # local contribution of each site: its mean relative-abundance dissimilarity to the other sampled sites
    data.frame(set = set, year = p$times[t], pairs = sum(ok), sites_in_pairs = length(lcz), zeta_norm_incidence = mean(zn), dissim_incidence = mean(1 - zn),
               dissim_relative = mean(dr), lczd_relative = mean(lcz), lczd_relative_sd = stats::sd(lcz))
  })
  do.call(rbind, rows)
}
decompose <- function(comm, interval, metric) {                         # existing framework: exact accounting of the change in dissimilarity between pairs of dates
  tr <- st_transitions(comm, time = "year", interval = interval, q = 2L, budget = BUDGET, metric = metric, seed = 1L)
  dc <- st_decompose(tr); list(contrasts = dc$contrasts, overall = dc$metacommunity)
}

# ---- one programme ---------------------------------------------------------------------------------------------------------------------------------------------------------
run <- function(g) {
  long <- cm[programme == g]; sites <- sort(unique(long$site)); yrs <- sort(unique(long$year))
  if (!nrow(long)) return(list(coverage = data.table(programme = g, country = paste(unique(sl[programme == g, Country]), collapse = "/"), sites = sl[programme == g, .N], site_years = 0L, status_local = "no data", status_spatial = "no data", status_change = "no data",
    note = "sites listed in the site table have no community records")))
  st <- list(programme = g, status_local = "ok", status_spatial = "ok", status_change = "ok", note = ""); note <- character()
  W <- dcast(long, site + year ~ fam, value.var = "abundance", fill = 0); W <- as.data.frame(W); W <- W[, c("site", "year", names(which(colSums(W[, -(1:2), drop = FALSE]) > 0)))]
  # windows: equal length on both sides of 2010, as long as the programme was sampled on both sides
  w <- min(WMAX, BREAK - min(yrs), max(yrs) - BREAK + 1L); pre <- if (w >= 1) (BREAK - w):(BREAK - 1L) else integer(); post <- if (w >= 1) BREAK:(BREAK + w - 1L) else integer()
  ypre <- intersect(yrs, pre); ypost <- intersect(yrs, post)
  core <- if (length(ypre) && length(ypost)) intersect(unique(long[year %in% ypre, site]), unique(long[year %in% ypost, site])) else character()
  if (!length(core)) { st$status_local <- "no pre/post comparison"; note <- c(note, if (w < 1) "programme was not sampled on both sides of 2010" else "no site sampled in both windows") }
  sets <- list(all = sites, core = core)
  # local: annual means per set
  loc <- rbindlist(lapply(names(sets), function(s) { z <- long[site %in% sets[[s]], .(richness = .N, abundance = sum(abundance)), by = .(site, year)]; if (!nrow(z)) return(NULL)
    z[, .(set = s, n_sites = .N, richness = mean(richness), richness_sd = sd(richness), abundance = mean(abundance), log_abundance = mean(log(abundance))), by = year] }))
  # spatial: annual, order 2
  p <- .st_input(W, NULL, "site", "year", TRUE)$p
  sp <- NULL; if (length(sites) >= 2L) { sp <- rbindlist(lapply(names(sets), function(s) if (length(sets[[s]]) >= 2L) spatial_by_year(p, sets[[s]], s))) } else { st$status_spatial <- "not calculable"; note <- c(note, "one site: no pair of sites for order-2 zeta") }
  if (!is.null(sp) && !nrow(sp)) sp <- NULL
  # change: lag-1 transitions across the whole record (trajectory) and all pairs of dates inside each window (comparison)
  traj <- list(); win <- list()
  for (s in names(sets)) for (m in c("incidence", "relative")) {
    S <- sets[[s]]; if (length(S) < 2L) next
    sub <- W[W$site %in% S, ]
    r <- tryCatch(decompose(sub, 1, m)$contrasts, error = function(e) NULL)
    if (!is.null(r)) traj[[paste(s, m)]] <- data.frame(set = s, metric = m, r[, c("initial", "final", "lag", "combinations", "H", "F", "N", "A", "K", "C", "D0", "D1")])
    if (s == "core") for (wn in c("pre", "post")) {
      wy <- if (wn == "pre") ypre else ypost; sw <- sub[sub$year %in% wy, ]; if (length(unique(sw$year)) < 2L) next
      lags <- sort(unique(round(as.vector(dist(sort(unique(sw$year)))), 8)))
      r <- tryCatch(decompose(sw, lags, m), error = function(e) NULL); if (is.null(r)) next
      o <- r$overall; win[[paste(wn, m)]] <- data.frame(set = s, metric = m, window = wn, years = paste(range(wy), collapse = "-"), sampled_years = length(unique(sw$year)), date_pairs = nrow(r$contrasts), combinations = o$combinations, mean_lag = o$lag,
                                                        o[, c("H", "F", "N", "A", "K", "C")])
    }
  }
  traj <- if (length(traj)) rbindlist(traj) else NULL; win <- if (length(win)) rbindlist(win) else NULL
  if (is.null(traj)) { st$status_change <- "not calculable"; note <- c(note, "no pair of consecutive years with at least 2 sites sampled in both") }
  else if (is.null(win) || !all(c("pre", "post") %in% win$window)) { st$status_change <- "trajectory only"; note <- c(note, "fewer than 2 sampled years in a window: no pre/post comparison of change") }
  cov <- data.table(programme = g, country = paste(unique(sl[programme == g, Country]), collapse = "/"), sites = length(sites), site_years = nrow(long), first_year = min(yrs), last_year = max(yrs), sampled_years = length(yrs),
    taxonomic_resolution = paste(names(table(sl[programme == g, TaxonomicRes])), table(sl[programme == g, TaxonomicRes]), sep = ":", collapse = " "), window_years = w, window_pre = if (w >= 1) paste(range(pre), collapse = "-") else NA,
    window_post = if (w >= 1) paste(range(post), collapse = "-") else NA, sampled_years_pre = length(ypre), sampled_years_post = length(ypost), core_sites = length(core),
    status_local = st$status_local, status_spatial = st$status_spatial, status_change = st$status_change, note = paste(note, collapse = "; "))
  cat(sprintf("%-14s sites %4d | years %2d | window %2d | core %4d | %s / %s / %s\n", g, length(sites), length(yrs), w, length(core), st$status_local, st$status_spatial, st$status_change))
  list(coverage = cov, local = loc[, programme := g], spatial = if (!is.null(sp)) cbind(programme = g, sp), trajectory = if (!is.null(traj)) cbind(programme = g, traj), window = if (!is.null(win)) cbind(programme = g, win))
}
res <- lapply(progs, function(g) tryCatch(run(g), error = function(e) { cat(g, "FAILED:", conditionMessage(e), "\n"); NULL }))
stack <- function(k) rbindlist(lapply(res, `[[`, k), fill = TRUE)
suffix <- if (length(args)) "_test" else ""
for (k in c("coverage", "local", "spatial", "trajectory", "window")) fwrite(stack(k), file.path(OUT, paste0(c(coverage = "coverage_table", local = "annual_local", spatial = "annual_spatial", trajectory = "annual_change_lag1", window = "window_change_allpairs")[[k]], suffix, ".csv")))
