# 10_rank_rep.R: scenario definitions, truth calibration, reference importance and one replicate of the ranking-recovery validation.
source("revision_ranking/00_rank_common.R")
N_TR <- 500L; N_TE <- 300L; C_TR <- 3000L; C_TE <- 2000L; TRIALS <- 300L; U_SD <- .25; NRES <- 6L; FRAC <- .8
REF <- list(n_pop = 2500L, c_pop = 8000L, n_te = 2000L, c_te = 4000L)
# ---- scenarios: gen = known | meta; rho = latent correlation among X1-X4; kind = contrast | equal; k = zeta order
SCEN <- rbind(
  expand.grid(gen = c("known", "meta"), kind = c("contrast", "equal"), rho = 0, k = c(2L, 5L), stringsAsFactors = FALSE) |> transform(role = "principal"),
  expand.grid(gen = c("known", "meta"), kind = "contrast", rho = .7, k = c(2L, 5L), stringsAsFactors = FALSE) |> transform(role = "principal"),
  expand.grid(gen = c("known", "meta"), kind = "contrast", rho = c(.3, .9), k = 2L, stringsAsFactors = FALSE) |> transform(role = "sensitivity"),
  expand.grid(gen = c("known", "meta"), kind = "contrast", rho = 0, k = c(3L, 10L), stringsAsFactors = FALSE) |> transform(role = "sensitivity"))
SCEN$id <- sprintf("%s_%s_r%02d_k%02d", SCEN$gen, SCEN$kind, round(100 * SCEN$rho), SCEN$k); SCEN$num <- seq_len(nrow(SCEN)); stopifnot(!anyDuplicated(SCEN$id))
# ---- known-parameter truth (calibrated once per order and kind, at rho = 0)
TARGET <- list(  # reference shares of attributed D2 (spread, position) per relevant predictor: total response (T) and heterogeneity response (H)
  contrast = list(T = rbind(X1 = c(.45, .05), X2 = c(.03, .25), X3 = c(.08, .08)), H = rbind(X1 = c(.02, .04), X2 = c(.02, .22), X3 = c(.30, .05))),
  equal    = list(T = rbind(X1 = c(.10, .10), X2 = c(.10, .10), X3 = c(.10, .10)), H = rbind(X1 = c(.10, .10), X2 = c(.10, .10), X3 = c(.10, .10))))
POP_BASIS <- local({ set.seed(31); g <- gen_env5(3000L, 0); list(g = g, sets = rand_sets(seq_len(3000L), 10L, 500L)) })
popref <- function(k, type) { s <- POP_BASIS$sets[, seq_len(k), drop = FALSE]; if (type == "comp") comp_design(POP_BASIS$g$E, POP_BASIS$g$xy, s) else pos_design(POP_BASIS$g$E, POP_BASIS$g$xy, s) }
Xof <- function(d, type) zetaGDUM:::.position_layout(if (type == "comp") d else d$int, TRUE)$X
known_truth_resp <- function(E, xy, sets, tr, ref_design, noise, uT = NULL, uS = NULL) {   # component truth/noisy response
  d <- comp_design(E, xy, sets, ref_design); X <- Xof(d, "comp"); eT <- drop(X %*% tr$bT); eS <- drop(X %*% tr$bS)
  if (noise) { mT <- rowMeans(matrix(uT[sets], nrow(sets))); mS <- rowMeans(matrix(uS[sets], nrow(sets))); yT <- rbinom(nrow(sets), TRIALS, plogis(eT + mT)) / TRIALS; yS <- rbinom(nrow(sets), TRIALS, plogis(eS + mS)) / TRIALS
  } else { yT <- plogis(eT); yS <- plogis(eS) }
  H <- yT * yS; mk_resp(cbind(total = yT, occupancy = yT - H, heterogeneity = H), d$idx) }
known_pos_resp <- function(E, xy, sets, beta, ref_design, noise, uT = NULL) {            # single-response position truth (incidence / relative abundance)
  d <- pos_design(E, xy, sets, ref_design); eta <- drop(Xof(d, "pos") %*% beta)
  y <- if (noise) rbinom(nrow(sets), TRIALS, plogis(eta + rowMeans(matrix(uT[sets], nrow(sets))))) / TRIALS else plogis(eta)
  list(y = y, trials = rep(TRIALS, length(y)), keep = rep(TRUE, length(y))) }
term_share <- function(h, resp) { z <- h[h$response == resp, ]; sapply(c("spread", "position"), function(tm) sapply(RELEVANT, function(p) { v <- z$relative[z$predictor == p & z$term == tm]; if (length(v)) v else NA_real_ })) }
calibrate_known <- function(k, kind, iters = 9L) {
  f <- sprintf("revision_ranking/logs/truth_%s_k%02d.rds", kind, k); if (file.exists(f)) return(readRDS(f)); set.seed(500 + k)
  ref <- popref(k, "comp"); nm <- colnames(Xof(ref, "comp")); aT <- rep(.8, 5); bT_ <- rep(.4, 5); aS <- rep(.8, 5); bS_ <- rep(.4, 5); aT[4:5] <- bT_[4:5] <- aS[4:5] <- bS_[4:5] <- 0
  g <- gen_env5(1500L, 0); gt <- gen_env5(1000L, 0); sp <- rand_sets(seq_len(1500L), k, 4000L); st <- rand_sets(seq_len(1000L), k, 2000L); X0 <- Xof(comp_design(g$E, g$xy, sp, ref), "comp")
  build <- function() { bT <- set_int(beta_vec(nm, aT, bT_), X0, c(.45, .60, .75, .88, .95)[match(k, c(2, 3, 5, 10, 20))]); bS <- set_int(beta_vec(nm, aS, bS_), X0, .35); list(bT = bT, bS = bS) }
  run <- function(tr) { for (att in 1:8) { if (att > 1) { g <<- gen_env5(1500L, 0); gt <<- gen_env5(1000L, 0); sp <<- rand_sets(seq_len(1500L), k, 4000L); st <<- rand_sets(seq_len(1000L), k, 2000L) }
      y <- known_truth_resp(g$E, g$xy, sp, tr, ref, FALSE); yt <- known_truth_resp(gt$E, gt$xy, st, tr, ref, FALSE); dtr <- comp_design(g$E, g$xy, sp); dte <- comp_design(gt$E, gt$xy, st, dtr)
      fit <- ugdm_fit_components(dtr, y, "coherent"); h <- ugdm_component_importance(fit, dtr, y, evaluation = dte, evaluation_response = yt, resolution = "hierarchy", exact_max = 8L, seed = 1)$hierarchy; if (!anyNA(h$absolute)) return(h) }
    stop("calibration: coalition fits keep failing") }
  good <- NULL
  for (it in seq_len(iters)) { tr <- build(); h <- tryCatch(run(tr), error = function(e) NULL); if (is.null(h)) { cat("cal: fit failure, keeping last good truth\n"); break }; good <- list(tr = tr, h = h, sc = list(aT = aT, bT = bT_, aS = aS, bS = bS_)); tg <- TARGET[[kind]]
    dev <- max(abs(c(term_share(h, "total") - cbind(tg$T[, 1], tg$T[, 2]), term_share(h, "heterogeneity") - cbind(tg$H[, 1], tg$H[, 2]))), na.rm = TRUE); cat("cal", kind, "k", k, "it", it, "max deviation from targets", round(dev, 3), "\n"); if (dev < .04) break
    # update total-response scales, then heterogeneity-response scales (heterogeneity depends on both)
    cur <- term_share(h, "total"); cat("cal", kind, "k", k, "it", it, "T", round(c(cur), 3), "| scales", round(c(aT[1:3], bT_[1:3]), 2), "\n"); aT[1:3] <- aT[1:3] * (pmax(tg$T[, 1], 1e-3) / pmax(cur[, "spread"], 1e-3))^.6; bT_[1:3] <- bT_[1:3] * (pmax(tg$T[, 2], 1e-3) / pmax(abs(cur[, "position"]), 1e-3))^.6
    curH <- term_share(h, "heterogeneity"); aS[1:3] <- aS[1:3] * (pmax(tg$H[, 1], 1e-3) / pmax(curH[, "spread"], 1e-3))^.6; bS_[1:3] <- bS_[1:3] * (pmax(tg$H[, 2], 1e-3) / pmax(abs(curH[, "position"]), 1e-3))^.6
    cl <- function(v) { v[1:3] <- pmin(pmax(v[1:3], .1), 6); v }; aT <- cl(aT); bT_ <- cl(bT_); aS <- cl(aS); bS_ <- cl(bS_) }
  tr <- good$tr; tr$hist <- list(cur = term_share(good$h, "total"), curH = term_share(good$h, "heterogeneity")); sc <- good$sc;  X0p <- Xof(pos_design(g$E, g$xy, sp[, 1:k, drop = FALSE]), "pos"); nmp <- colnames(X0p)
  tr$bInc <- set_int(beta_vec(nmp, sc$aT, sc$bT), X0p, .55); tr$bRel <- set_int(beta_vec(nmp, sc$aS, sc$bS), X0p, .45); tr$scales <- sc   # position-framework truths: incidence ~ total-response blocks, relative abundance ~ heterogeneity-response blocks
  saveRDS(tr, f); tr }
# ---- metacommunity parameter sets (calibrated for 'equal' at each principal order)
calibrate_meta <- function(k, kind) { if (kind == "contrast") return(META); f <- sprintf("revision_ranking/logs/meta_equal_k%02d.rds", k); if (file.exists(f)) return(readRDS(f)); set.seed(700 + k)
  par <- META; g <- gen_env5(1500L, 0); gt <- gen_env5(1000L, 0); sp <- rand_sets(seq_len(1500L), k, 4000L); st <- rand_sets(seq_len(1000L), k, 2000L)
  for (it in 1:10) { cn <- meta_counts(g$E, par); ct <- meta_counts(gt$E, par); y <- ugdm_component_response(cn, sp); yt <- ugdm_component_response(ct, st); dtr <- comp_design(g$E, g$xy, sp); dte <- comp_design(gt$E, gt$xy, st, dtr)
    fit <- ugdm_fit_components(dtr, y, "coherent"); h <- ugdm_component_importance(fit, dtr, y, evaluation = dte, evaluation_response = yt, resolution = "predictor", exact_max = 8L, seed = 1)$predictors; sh <- sapply(RELEVANT, function(p) h$absolute[h$response == "total" & h$predictor == p]); sh <- pmax(sh, 1e-5)
    cat("meta equal k", k, "it", it, round(sh / sum(sh), 3), "\n"); t <- mean(sh); par$m1 <- par$m1 * (t / sh[1])^.8; par$m3 <- par$m3 * (t / sh[3])^.8; par$s2 <- par$s2 * (t / sh[2])^.8; par$s2 <- min(max(par$s2, 2), 60) }
  saveRDS(par, f); par }
# ---- reference importance: same estimand on a large independent population
make_ref <- function(sc) { f <- sprintf("revision_ranking/tables/ref_%s.csv", sc$id); if (file.exists(f)) return(read.csv(f)); for (att in 1:8) { r <- make_ref1(sc, att); if (!anyNA(r$absolute)) break; message("reference attempt ", att, " had failed coalitions; resampling") }; if (anyNA(r$absolute)) stop("reference failed"); r$attempt <- att; r$cell <- sc$id; write.csv(r, f, row.names = FALSE); r }
make_ref1 <- function(sc, att) { set.seed(9e5 + sc$num + 1000 * att); k <- sc$k
  gp <- gen_env5(REF$n_pop, sc$rho); gt <- gen_env5(REF$n_te, sc$rho); sp <- rand_sets(seq_len(REF$n_pop), k, REF$c_pop); st <- rand_sets(seq_len(REF$n_te), k, REF$c_te); out <- list()
  if (sc$gen == "known") { tr <- calibrate_known(k, sc$kind); rc <- popref(k, "comp"); rp <- popref(k, "pos")
    yc <- known_truth_resp(gp$E, gp$xy, sp, tr, rc, FALSE); ytc <- known_truth_resp(gt$E, gt$xy, st, tr, rc, FALSE)
    prs <- list(incidence = list(tr$bInc, tr$bInc), relative = list(tr$bRel, tr$bRel)); pr <- lapply(names(prs), function(n) list(tr = known_pos_resp(gp$E, gp$xy, sp, prs[[n]][[1]], rp, FALSE), te = known_pos_resp(gt$E, gt$xy, st, prs[[n]][[2]], rp, FALSE))); names(pr) <- names(prs)
  } else { par <- calibrate_meta(k, sc$kind); cn <- meta_counts(gp$E, par); ct <- meta_counts(gt$E, par); yc <- ugdm_component_response(cn, sp); ytc <- ugdm_component_response(ct, st)
    pr <- list(incidence = list(tr = ugdm_response(cn, sp, "total"), te = ugdm_response(ct, st, "total")), relative = list(tr = ugdm_response(cn, sp, "relative"), te = ugdm_response(ct, st, "relative"))) }
  dtr <- comp_design(gp$E, gp$xy, sp); dte <- comp_design(gt$E, gt$xy, st, dtr); out[[1]] <- imp_component(dtr, yc, dte, ytc, 1)
  dp <- pos_design(gp$E, gp$xy, sp); dpt <- pos_design(gt$E, gt$xy, st, dp)
  for (rn in names(pr)) { a <- pr[[rn]]$tr; b <- pr[[rn]]$te; ka <- a$keep; kb <- b$keep; d1 <- if (all(ka)) dp else NULL
    if (!all(ka)) { dp1 <- pos_design(gp$E, gp$xy, sp[ka, , drop = FALSE]); dpt1 <- pos_design(gt$E, gt$xy, st[kb, , drop = FALSE], dp1) } else { dp1 <- dp; dpt1 <- dpt }
    out[[length(out) + 1]] <- imp_position(dp1, a$y[ka], a$trials[ka], dpt1, b$y[kb], b$trials[kb], rn, 1) }
  r <- bind_rows(out); r$predictor[r$predictor == "geographic_distance"] <- "distance"; r }
# ---- one replicate
run_rep <- function(sc, rep) {
  sd0 <- 1e5 * sc$num + rep; set.seed(sd0); k <- sc$k; known <- sc$gen == "known"
  gtr <- gen_env5(N_TR, sc$rho); gte <- gen_env5(N_TE, sc$rho); uT <- rnorm(N_TR, 0, U_SD); uS <- rnorm(N_TR, 0, U_SD); uTe <- rnorm(N_TE, 0, U_SD); uSe <- rnorm(N_TE, 0, U_SD)
  if (known) { tr <- calibrate_known(k, sc$kind); rc <- popref(k, "comp"); rp <- popref(k, "pos") } else { par <- calibrate_meta(k, sc$kind); cnt_tr <- meta_counts(gtr$E, par); cnt_te <- meta_counts(gte$E, par) }
  response_sets <- function(sites, sets, E, xy, which, u1, u2, cnt) {      # returns list(comp = ..., incidence = ..., relative = ...) for the given sets
    if (known) list(comp = known_truth_resp(E, xy, sets, tr, rc, TRUE, u1, u2), incidence = known_pos_resp(E, xy, sets, tr$bInc, rp, TRUE, u1), relative = known_pos_resp(E, xy, sets, tr$bRel, rp, TRUE, u2))
    else list(comp = ugdm_component_response(cnt, sets), incidence = ugdm_response(cnt, sets, "total"), relative = ugdm_response(cnt, sets, "relative")) }
  one <- function(tr_sites, res_id, seed) {
    set.seed(seed); sets_tr <- rand_sets(tr_sites, k, C_TR); sets_te <- rand_sets(seq_len(N_TE), k, C_TE)
    Etr <- gtr$E; xytr <- gtr$xy; Rtr <- response_sets(NULL, sets_tr, Etr, xytr, NULL, uT, uS, if (known) NULL else cnt_tr); Rte <- response_sets(NULL, sets_te, gte$E, gte$xy, NULL, uTe, uSe, if (known) NULL else cnt_te)
    dtr <- comp_design(Etr, xytr, sets_tr); dte <- comp_design(gte$E, gte$xy, sets_te, dtr); r1 <- imp_component(dtr, Rtr$comp, dte, Rte$comp, seed, if (res_id == 0L) "hierarchy" else "predictor"); out <- list(r1)
    if (res_id == 0L) for (rn in c("incidence", "relative")) { a <- Rtr[[rn]]; b <- Rte[[rn]]; ka <- a$keep; kb <- b$keep
      dp <- pos_design(Etr, xytr, sets_tr[ka, , drop = FALSE]); dpt <- pos_design(gte$E, gte$xy, sets_te[kb, , drop = FALSE], dp); out[[length(out) + 1]] <- imp_position(dp, a$y[ka], a$trials[ka], dpt, b$y[kb], b$trials[kb], rn, seed) }
    r <- bind_rows(out); r$resample <- res_id; r }
  est <- list(one(seq_len(N_TR), 0L, sd0)); set.seed(sd0 + 77)
  for (b in seq_len(if (sc$role == "principal") NRES else 0L)) { sub <- sort(sample.int(N_TR, round(FRAC * N_TR))); est[[b + 1]] <- tryCatch(one(sub, b, sd0 + 100 + b), error = function(e) NULL) }
  r <- bind_rows(est); r$predictor[r$predictor == "geographic_distance"] <- "distance"; r$cell <- sc$id; r$rep <- rep; r }
