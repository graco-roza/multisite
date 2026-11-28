source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
source(file.path(base, "phase5_model/scripts/archives.R"))
spatial_blocks <- function(site, x, y, n = 3L) { z <- ord <- order(x, y); z[ord] <- cut(seq_along(ord), n, labels = FALSE); setNames(z, site) }
moth_root <- file.path(base, "phase4b_annual_metacommunities"); lake_root <- file.path(base, "phase4_swedish_lakes")
only <- strsplit(Sys.getenv("ST6_STAGE", "moths,joint,describe,process"), ",")[[1]]
fast <- nzchar(Sys.getenv("ST6_FAST"))

anchored_all <- function(p, dataset, budget, lag = 1) {
  tt <- p$times
  bind_rows(lapply(seq_len(length(tt) - 1L), function(h) {
    if (abs(tt[h + 1] - tt[h] - lag) > 1e-8) return(NULL)
    i <- which(!is.na(p$index[, h])); j <- which(!is.na(p$index[, h + 1]))
    pr <- as.matrix(expand.grid(i = i, j = j)); pr <- pr[pr[, 1] != pr[, 2], , drop = FALSE]
    total <- nrow(pr)
    available <- mean(!is.na(p$index[cbind(pr[, 2], h)]))
    if (total > budget) pr <- .st6_seeded(700 + h, pr[sample.int(total, budget), , drop = FALSE])
    x <- st6_anchored(p, tt[h], tt[h + 1], pr, draws = 4L, seed = 40L + h)
    bind_rows(lapply(intersect(c("incidence", "abundance"), dimnames(x$phi)[[2]]), function(m) {
      f <- matrix(x$phi[, m, ], nrow(pr), dimnames = list(NULL, dimnames(x$phi)[[3]]))
      ok <- complete.cases(f)
      data.frame(dataset, metric = m, initial = tt[h], final = tt[h + 1], pairs = total, sampled = nrow(pr),
        identifiable = available, attributed = mean(ok), cross = mean(x$observed[, m], na.rm = TRUE),
        cross_attributed = mean(x$observed[ok, m]), reference = mean(x$initial[ok, m]),
        process = colnames(f), net = colMeans(f[ok, , drop = FALSE]),
        positive = colMeans(pmax(f[ok, , drop = FALSE], 0)), negative = colMeans(pmax(-f[ok, , drop = FALSE], 0)),
        error = x$efficiency_error)
    }))
  }))
}
annual_spatial <- function(p, dataset) bind_rows(lapply(p$times, function(t) {
  ids <- which(p$records$time == t)
  if (length(ids) < 2L) return(NULL)
  d <- st6_dissimilarity(p, t(combn(ids, 2)))
  data.frame(dataset, time = t, communities = length(ids), t(colMeans(d[, c("incidence", "turnover", "nestedness", "abundance", "occupancy", "numerical"), drop = FALSE], na.rm = TRUE)))
}))
pair_table <- function(p, dataset, comb) {
  d <- as.data.frame(st6_dissimilarity(p, comb$idx)); cf <- st6_configuration(p, comb$idx)
  d$class <- cf$class; d$lag <- cf$L
  list(summary = bind_rows(lapply(split(d, d$class), function(u) data.frame(dataset, class = u$class[1], rows = nrow(u),
         defined = sum(is.finite(u$incidence)), incidence = mean(u$incidence, na.rm = TRUE), turnover = mean(u$turnover, na.rm = TRUE),
         nestedness = mean(u$nestedness, na.rm = TRUE), abundance = mean(u$abundance, na.rm = TRUE), occupancy = mean(u$occupancy, na.rm = TRUE),
         numerical = mean(u$numerical, na.rm = TRUE), sd_incidence = sd(u$incidence, na.rm = TRUE), zero_sharing = mean(u$zeta == 0)))),
       lag = bind_rows(lapply(split(d, list(d$class, d$lag), drop = TRUE), function(u) data.frame(dataset, class = u$class[1], lag = u$lag[1],
         rows = nrow(u), incidence = mean(u$incidence, na.rm = TRUE), turnover = mean(u$turnover, na.rm = TRUE), abundance = mean(u$abundance, na.rm = TRUE)))),
       pairs = data.frame(comb$idx, cf[, c("class", "L")], round(d$incidence, 6)))
}

if ("moths" %in% only) {
  p <- st5_moth_archive(moth_root)
  comb <- st6_combinations(p, 2, exhaustive = TRUE)
  stopifnot(nrow(p$x) == 282L, nrow(comb$idx) == 39621L, all(st6_counts(p, 2) == table(comb$class)), st6_counts(p, 2)["spatial"] == 1551)
  t5 <- pair_table(p, "moths", comb)
  names(t5$pairs) <- c("a", "b", "class", "lag", "incidence")
  data.table::fwrite(data.frame(id = seq_len(nrow(p$x)), p$records[c("site", "time")]), file.path(phase, "results", "moth_observations.csv"))
  data.table::fwrite(t5$pairs, file.path(phase, "results", "moth_pairs.csv.gz"))
  write_result(cbind(dataset = "moths", st6_eligibility(p, comb)), "moth_coverage")
  write_result(t5$summary, "moth_summary"); write_result(t5$lag, "moth_lag")
  write_result(annual_spatial(p, "moths"), "moth_annual")
  write_result(anchored_all(p, "moths", Inf), "moth_anchored")
  # Comparisons available to the Phase V separate analyses.
  v5 <- c(spatial = 1551, temporal = nrow(st5_responses(p, st5_support(p, "local", budget = Inf))$rows), mixed = 0)
  write_result(data.frame(class = names(v5), phase5 = v5, phase6 = as.integer(st6_counts(p, 2))), "moth_previous")
  write_result(bind_rows(lapply(c(3, 4, 6), function(q) {
    cb <- st6_combinations(p, q, 4000L, seed = q); d <- st6_dissimilarity(p, cb$idx)
    cbind(cb$counts, incidence = as.vector(tapply(d[, "incidence"], cb$class, mean)[cb$counts$class]),
          zero_sharing = as.vector(tapply(d[, "zeta"] == 0, cb$class, mean)[cb$counts$class]))
  })), "moth_orders")
}

lake <- st5_lake_archive(lake_root)
geography <- unique(read.csv(file.path(lake_root, "data/processed/lake_geography.csv"))[c("EU_ID", "latitude", "longitude")])
coords <- as.matrix(geography[!duplicated(geography$EU_ID), 2:3]); rownames(coords) <- geography$EU_ID[!duplicated(geography$EU_ID)]
sets <- names(lake$inputs)
B <- if (fast) 300L else 2000L

if ("joint" %in% only) {
  tasks <- rbind(
    expand.grid(dataset = sets, metric = "incidence", q = 2L, seed = 1:5, geo = FALSE, stringsAsFactors = FALSE),
    expand.grid(dataset = sets, metric = c("turnover", "abundance"), q = 2L, seed = 1L, geo = FALSE, stringsAsFactors = FALSE),
    expand.grid(dataset = sets, metric = "incidence", q = 2L, seed = 1L, geo = TRUE, stringsAsFactors = FALSE),
    expand.grid(dataset = sets, metric = "incidence", q = c(3L, 4L, 6L), seed = 1L, geo = FALSE, stringsAsFactors = FALSE))
  if (fast) tasks <- tasks[tasks$dataset == sets[1] & tasks$seed == 1, ]
  res <- run_tasks(nrow(tasks), function(i) {
    k <- tasks[i, ]; p <- lake$inputs[[k$dataset]]$p
    key <- data.frame(dataset = k$dataset, seed = k$seed, geography = k$geo)
    opt <- st6_options(coords = if (k$geo) coords, geo = "haversine", geo_ref = 100)
    out <- lapply(c("spatial", "temporal", "forward"), function(m) {
      v <- st6_validate(p, k$q, k$metric, m, lake$blocks, budget = B, test_budget = B, inner_budget = B %/% 2L,
                        blocks = if (m == "spatial") 3L else 4L, inner_blocks = 3L, opt = opt, deviations = !k$geo, seed = 100L * k$seed)
      im <- st6_importance(v)
      list(data.frame(key, v$scores), data.frame(key, im))
    })
    list(scores = bind_rows(lapply(out, `[[`, 1)), importance = bind_rows(lapply(out, `[[`, 2)))
  })
  collect(res, "lake_joint")
}

if ("describe" %in% only) {
  joint_scores <- read_result("lake_joint_scores")
  desc <- run_tasks(length(sets), function(i) {
    n <- sets[i]; p <- lake$inputs[[n]]$p
    cov <- bind_rows(lapply(c(2, 3, 4, 6), function(q) cbind(dataset = n, st6_eligibility(p, st6_combinations(p, q, B, seed = 3)))))
    cb <- st6_combinations(p, 2, 20000L, seed = 4)
    # All spatial and temporal pairs are summarized; mixed pairs are sampled.
    tab <- pair_table(p, n, cb)
    # Curves from the joint fit on every community, with the temporal-block penalty median.
    use <- joint_scores$dataset == sets[i] & joint_scores$model == "M1" & joint_scores$method == "temporal" &
      joint_scores$q == 2 & joint_scores$metric == "incidence" & !joint_scores$geography
    lam <- median(joint_scores$lambda[use])
    stopifnot(is.finite(lam))
    basis <- st6_basis(p, seq_len(nrow(p$x)))
    curves <- bind_rows(lapply(1:5, function(s) {
      cc <- st6_combinations(p, 2, 4000L, seed = 60 + s); z <- st6_data(p, cc); d <- st6_design(p, cc$idx, basis)
      co <- st6_coefficients(st6_fit(z, d, lam))
      get <- function(nm) ifelse(nm %in% names(co), co[nm], 0)
      bind_rows(lapply(basis$vars, function(v) {
        x <- seq(quantile(p$env[, v], .01, na.rm = TRUE), quantile(p$env[, v], .99, na.rm = TRUE), length.out = 60)
        sp <- .st6_spline(basis, v, x)
        data.frame(dataset = n, seed = s, lambda = lam, predictor = v, value = x, position = get(paste0(v, ":P")) * sp$z,
                   spread = drop(sp$B %*% sapply(paste0(v, ":S", 1:3), get)), time = get("time"),
                   pi_temporal = get("pi_temporal"), pi_mixed = get("pi_mixed"))
      }))
    }))
    part <- bind_rows(lapply(c(2, 4), function(q) {
      cc <- st6_combinations(p, q, 2000L, seed = 9)
      a <- st6_spread_partition(p, cc$idx, basis)
      bind_rows(lapply(names(a), function(v) bind_rows(lapply(st6_classes, function(cl) {
        m <- apply(a[[v]], c(1, 3), sum)[cc$class == cl, , drop = FALSE]
        data.frame(dataset = n, q, class = cl, predictor = v, part = st6_classes, mean_spread = colMeans(m, na.rm = TRUE))
      }))))
    }))
    list(coverage = cov, summary = tab$summary, lag = tab$lag, curves = curves, partition = part, annual = annual_spatial(p, n),
         basis = data.frame(dataset = n, warning = if (length(basis$warnings)) basis$warnings else NA_character_))
  })
  collect(desc, "lake")
}

if ("process" %in% only) {
  tasks <- expand.grid(dataset = sets, part = c("incidence", "abundance", "crossed", "anchored", "agreement"), stringsAsFactors = FALSE)
  if (fast) tasks <- tasks[tasks$dataset == sets[1], ]
  res <- run_tasks(nrow(tasks), function(i) {
    k <- tasks[i, ]; p <- lake$inputs[[k$dataset]]$p
    if (k$part == "anchored") return(list(anchored = anchored_all(p, k$dataset, 200L)))
    r <- st5_responses(p, st5_support(p, "change", lag = 1, budget = if (fast) 40L else 240L), TRUE, draws = 4L)
    z <- if (k$part == "crossed") st5_crossed_data(r) else st5_extract(r, if (k$part == "abundance") "abundance" else "incidence")
    if (k$part == "agreement") {
      # Change implied by the joint model against the conditional process model on identical held-out rows.
      rows <- lapply(c("temporal", "forward"), function(m) {
        pm <- st6_process_model(TRUE)
        v <- pm$st5_validate(p, z, m, lake$blocks, blocks = 4L)
        bind_rows(lapply(v$folds, function(d) {
          pr <- st5_predict(pm$.st5_refit(d), d$te, d$b); j <- d$j
          A <- do.call(rbind, d$te$rows$a)[j, ]; Bm <- do.call(rbind, d$te$rows$b)[j, ]
          dates <- unique(unlist(d$te$rows$dates))
          train <- if (m == "forward") which(p$records$time < min(dates)) else which(!p$records$time %in% dates)
          cb <- st6_combinations(p, 2, B, obs = train, seed = 77); zz <- st6_data(p, cb); bs <- st6_basis(p, train)
          # The process fold penalty criterion is endpoint loss, so a fixed light penalty is used here.
          f <- st6_fit(zz, st6_design(p, cb$idx, bs), 1e-3)
          m0 <- st6_predict(f, st6_design(p, A, bs)); m1 <- st6_predict(f, st6_design(p, Bm, bs))
          obs <- d$te$y[j] - d$te$baseline[j]
          data.frame(dataset = k$dataset, method = m, fold = d$label, rows = length(j), sd_change = sd(obs),
            rmse_zero = sqrt(mean(obs^2)), rmse_process = sqrt(mean((pr$change[j] - obs)^2)), rmse_joint = sqrt(mean((m1 - m0 - obs)^2)),
            cor_process = cor(pr$change[j], obs), cor_joint = cor(m1 - m0, obs), cor_between = cor(m1 - m0, pr$change[j]))
        }))
      })
      return(list(agreement = bind_rows(rows)))
    }
    out <- lapply(c("spatial", "temporal", "forward"), function(m) lapply(c(without_T = FALSE, with_T = TRUE), function(T) {
      pm <- st6_process_model(T)
      v <- pm$st5_validate(p, z, m, lake$blocks, mode = if (k$part == "crossed") "crossed" else "coherent", blocks = 4L)
      if (!nrow(v$scores)) return(NULL)
      key <- data.frame(dataset = k$dataset, response = k$part, design = if (T) "with_T" else "without_T", row.names = NULL)
      im <- if (T) rbind(pm$st5_importance(v), pm$st5_importance(v, "group")) else pm$st5_importance(v)
      list(data.frame(key, v$scores), data.frame(key, method = m, im))
    }))
    out <- unlist(out, recursive = FALSE)
    sm <- bind_rows(lapply(split(seq_along(z$y), z$rows$initial), function(u) cbind(dataset = k$dataset, response = k$part,
      initial = z$rows$initial[u[1]], rows = length(u), st5_process_summary(z$phi[u, , drop = FALSE]))))
    list(scores = bind_rows(lapply(out, `[[`, 1)), importance = bind_rows(lapply(out, `[[`, 2)), summary = sm)
  })
  collect(res, "lake_process")
}
