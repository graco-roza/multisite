# Phase V paired design plus the mean local environmental reorganisation of the combination.
st6_process_design <- function(p, z, basis, lag_ref = 1, reorganisation = TRUE) {
  d <- st5_design(p, z, basis, lag_ref)
  if (!reorganisation || !z$type %in% c("change", "shared")) return(d)
  A <- do.call(rbind, z$rows$a)
  B <- do.call(rbind, z$rows$b)
  for (v in basis$vars) {
    s <- .st6_spline(basis, v, p$env[, v])$B
    x <- matrix(0, nrow(A), 3L)
    # Columns are aligned site and survey positions, so the mean is over k sites and m surveys.
    for (j in seq_len(ncol(A))) x <- x + abs(s[B[, j], , drop = FALSE] - s[A[, j], , drop = FALSE]) / ncol(A)
    colnames(x) <- paste0(v, ":T", 1:3)
    d$x <- cbind(d$x, x)
    d$columns <- rbind(d$columns, data.frame(name = colnames(x), predictor = v, group = "local_reorganisation"))
  }
  d
}

# Phase V validation with the design function replaced. No fitting code is duplicated.
st6_process_model <- function(reorganisation = TRUE) {
  envir <- new.env(parent = environment(st5_validate))
  for (f in c("st5_validate", "st5_tune", ".st5_fold_data", ".st5_refit", "st5_importance")) {
    g <- get(f, environment(st5_validate)); environment(g) <- envir; assign(f, g, envir)
  }
  envir$st5_design <- function(p, z, basis, lag_ref = 1) st6_process_design(p, z, basis, lag_ref, reorganisation)
  envir
}

# Exact Shapley over allocation draws for dissimilarities between a fixed historical community (i,a)
# and the later community (j,b). Classification uses every site observed at both dates.
st6_anchored <- function(p, a, b, pairs = NULL, draws = 8L, exact_limit = 32L, seed = 31L) {
  ta <- match(a, p$times); tb <- match(b, p$times)
  if (anyNA(c(ta, tb)) || a >= b) stop("Use two ordered recorded times.")
  region <- which(!is.na(p$index[, ta]) & !is.na(p$index[, tb]))
  anchors <- which(!is.na(p$index[, ta]))
  later <- which(!is.na(p$index[, tb]))
  if (is.null(pairs)) {
    pairs <- as.matrix(expand.grid(i = anchors, j = later))
    pairs <- pairs[pairs[, 1] != pairs[, 2], , drop = FALSE]
  }
  if (any(!pairs[, 1] %in% anchors | !pairs[, 2] %in% later)) stop("Both communities of a pair must be observed.")
  abundance <- !is.null(p$a)
  proc <- st3_processes[seq_len(if (abundance) 4L else 3L)]
  metrics <- if (abundance) c("incidence", "turnover", "nestedness", "abundance", "occupancy", "numerical")
             else c("incidence", "turnover", "nestedness")
  ids <- cbind(p$index[cbind(pairs[, 1], ta)], p$index[cbind(pairs[, 2], tb)])
  observed <- st6_dissimilarity(p, ids)[, metrics, drop = FALSE]
  n <- nrow(pairs)
  phi <- array(NA_real_, c(n, length(metrics), length(proc)), dimnames = list(NULL, metrics, proc))
  base <- matrix(NA_real_, n, length(metrics), dimnames = list(NULL, metrics))
  supported <- pairs[, 2] %in% region
  error <- 0
  if (any(supported)) {
    M <- if (abundance) p$a / pmax(rowSums(p$a), .Machine$double.xmin) else p$x + 0
    A <- M[p$index[region, ta], , drop = FALSE]; B <- M[p$index[region, tb], , drop = FALSE]
    panel <- st_panel(array(rbind(A, B), c(length(region), 2L, ncol(A)),
      dimnames = list(p$sites[region], NULL, colnames(M))), times = c(a, b))
    masks <- st3_allocations(st3_plan(panel, 1L, 2L), exact_limit, draws, seed)$masks
    anchor_rows <- unique(pairs[supported, 1])
    fixed <- M[p$index[anchor_rows, ta], , drop = FALSE]
    idx <- cbind(match(pairs[supported, 1], anchor_rows), length(anchor_rows) + match(pairs[supported, 2], region))
    storage.mode(idx) <- "integer"
    d <- length(proc); sets <- 0:(2^d - 1L)
    size <- vapply(sets, function(s) sum(bitwAnd(s, 2L^(0:(d - 1L))) > 0), 0)
    none <- matrix(0L, 0L, 0L)
    value <- function(m) st6_diversity_cpp(rbind(fixed, m), idx, abundance, none)[, metrics, drop = FALSE]
    total <- 0; f0 <- NULL
    for (mask in masks) {
      F <- lapply(sets, function(s) {
        m <- A; r <- bitwAnd(mask, s) != 0L; m[r] <- B[r]; value(m)
      })
      f0 <- F[[1]]; f1 <- F[[length(F)]]
      part <- lapply(seq_len(d), function(j) {
        s <- which(bitwAnd(sets, 2L^(j - 1L)) == 0L)
        Reduce(`+`, lapply(s, function(u) factorial(size[u]) * factorial(d - size[u] - 1) / factorial(d) *
          (F[[u + 2L^(j - 1L)]] - F[[u]])))
      })
      error <- max(error, abs(Reduce(`+`, part) - (f1 - f0)), na.rm = TRUE)
      # A combination with any undefined coalition has no attribution.
      bad <- !is.finite(Reduce(`+`, F))
      part <- lapply(part, function(x) { x[bad] <- NA_real_; x })
      total <- total + array(unlist(part), c(dim(f0), d))
    }
    phi[supported, , ] <- total / length(masks)
    base[supported, ] <- f0
    if (max(0, abs(f1 - observed[supported, , drop = FALSE]), na.rm = TRUE) > 1e-10) stop("Anchored endpoint disagrees.")
    if (error > 1e-10) stop("Anchored Shapley additivity failed.")
  }
  list(pairs = data.frame(anchor = p$sites[pairs[, 1]], site = p$sites[pairs[, 2]], a, b, supported),
       ids = ids, observed = observed, initial = base, phi = phi, efficiency_error = error)
}
