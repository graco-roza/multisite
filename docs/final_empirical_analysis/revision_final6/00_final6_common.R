# 00_final6_common.R: Figure 6 finalisation with environmentally balanced combination sampling (principal additive package; no interactions).
# The support rules are those of revision_fig6/01_support_machinery.R (>= 10 common profiles, >= 3 grid points, >= 0.20 log10 width, >= 2 spread bins, per-predictor and joint nearest-neighbour support, positions 10/35/100 ug/L), generated programmatically from that file so that nothing is re-typed or relaxed.
source("revision_fig6/00_fig6_common.R")
.src <- readLines("revision_fig6/01_support_machinery.R"); .i <- grep("^prepare<-function\\(pool,tx,k,d\\)\\{", .src); .txt <- paste(.src[.i:length(.src)], collapse = "\n")
.txt <- sub("prepare<-function(pool,tx,k,d){", "prepare_idx<-function(pool,tx,k,d,idx,write=TRUE){", .txt, fixed = TRUE)
.txt <- sub(" idx<-sample_sets(nrow(E),k,6000,seed=7000+k)\n", "\n", .txt, fixed = TRUE); stopifnot(!grepl("sample_sets", .txt))
.txt <- sub(" write.csv(data.frame(pool=pool", " if(write)write.csv(data.frame(pool=pool", .txt, fixed = TRUE); stopifnot(grepl("if(write)write.csv", .txt, fixed = TRUE)); eval(parse(text = .txt))
# ---- balanced sampler: verbatim from revision_sampling/00_sim_common.R (commit e0b9380). Targets mean TP 0.8-2.3 (step 0.1) x spread 0.05-1.30 (step 0.05) on the log10 scale; infeasible cells skipped, tolerances not relaxed.
pair_spread <- function(x) { k <- length(x); if (k == 2) return(abs(diff(x))); mean(dist(x)) }
shape_q <- function(k, type) { p <- (seq_len(k) - .5) / k
  v <- switch(type, even = seq(-1, 1, length.out = k), normal = qnorm(p), low = qbeta(p, 1, 2.5), up = qbeta(p, 2.5, 1), ends = c(rep(-1, ceiling(k / 2)), rep(1, floor(k / 2))) + seq(-.05, .05, length.out = k))
  v <- v - mean(v); v / pair_spread(v) }
SHAPES <- c("even", "normal", "low", "up", "ends")
bal_sets <- function(tp, k, C, tol = .05, w = .03, max_try = 15L * C) {
  n <- length(tp); ord <- order(tp); sv <- tp[ord]; out <- matrix(NA_integer_, C, k); got <- 0L; tries <- 0L; rg <- range(tp); mg <- seq(.8, 2.3, by = .1); sg <- seq(.05, 1.3, by = .05)
  while (got < C && tries < max_try) { tries <- tries + 1L; m <- sample(mg, 1); s <- sample(sg, 1); tx <- m + s * shape_q(k, sample(SHAPES, 1)); if (min(tx) < rg[1] || max(tx) > rg[2]) next
    used <- logical(n); sel <- integer(k); okk <- TRUE
    for (i in seq_len(k)) { a <- findInterval(tx[i] - w, sv) + 1L; b <- findInterval(tx[i] + w, sv); cand <- if (b >= a) a:b else integer(); cand <- cand[!used[ord[cand]]]
      if (length(cand)) j <- cand[sample.int(length(cand), 1L)] else { p <- findInterval(tx[i], sv); cand <- max(1L, p - k):min(n, p + k + 1L); cand <- cand[!used[ord[cand]]]; if (!length(cand)) { okk <- FALSE; break }; j <- cand[which.min(abs(sv[cand] - tx[i]))] }
      sel[i] <- ord[j]; used[ord[j]] <- TRUE }
    if (!okk) next; xs <- tp[sel]; if (abs(mean(xs) - m) > tol || abs(pair_spread(xs) - s) > tol) next
    got <- got + 1L; out[got, ] <- sel }
  list(idx = out[seq_len(got), , drop = FALSE], tries = tries) }
CSET <- c(4000L, 6000L, 16000L); SAMP <- c("random", "balanced")
make_idx <- function(sampler, E, k, C, s) { if (sampler == "random") { idx <- sample_sets(nrow(E), k, C, seed = 7000 + k + 1000 * s); list(idx = idx, tries = NA_integer_) } else { set.seed(8000L + k + 100L * s + C %% 997L); bal_sets(E$TP, k, C) } }
