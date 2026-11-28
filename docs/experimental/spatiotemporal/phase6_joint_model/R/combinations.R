st6_classes <- c("spatial", "temporal", "mixed")

.st6_seeded <- function(seed, code) {
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (is.null(old)) rm(list = ".Random.seed", envir = .GlobalEnv)
          else assign(".Random.seed", old, envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  force(code)
}

# Integer site codes and numeric times for the observed communities, in row order.
st6_keys <- function(p) list(site = match(p$records$site, p$sites), time = p$records$time)

# Exact sizes of the complete combination space, by configuration.
st6_counts <- function(p, q = 2L, obs = seq_len(nrow(p$x))) {
  key <- st6_keys(p)
  spatial <- sum(choose(tabulate(match(key$time[obs], p$times)), q))
  temporal <- sum(choose(tabulate(key$site[obs]), q))
  c(spatial = spatial, temporal = temporal, mixed = choose(length(obs), q) - spatial - temporal)
}

# Configuration of arbitrary combinations of distinct observations.
st6_configuration <- function(p, idx, coords = NULL, geo = c("euclidean", "haversine")) {
  geo <- match.arg(geo)
  key <- st6_keys(p)
  storage.mode(idx) <- "integer"
  if (anyNA(idx) || any(idx < 1L | idx > nrow(p$x))) stop("Combinations must index observed communities.")
  xy <- matrix(numeric(), 0L, 2L)
  if (!is.null(coords)) {
    coords <- as.matrix(coords)
    xy <- coords[match(p$records$site, rownames(coords)), , drop = FALSE]
    if (!is.numeric(xy) || anyNA(xy)) stop("Coordinates must be numeric and named by site.")
  }
  z <- as.data.frame(st6_configuration_cpp(idx, key$site, key$time, xy, geo == "haversine"))
  z$class <- factor(ifelse(z$m == 1, "spatial", ifelse(z$k == 1, "temporal", "mixed")), st6_classes)
  z
}

.st6_lag_ok <- function(time, idx, lag) {
  if (is.null(lag) || !nrow(idx)) return(rep(TRUE, nrow(idx)))
  pr <- utils::combn(ncol(idx), 2)
  Reduce(`&`, lapply(seq_len(ncol(pr)), function(j) {
    d <- abs(time[idx[, pr[1, j]]] - time[idx[, pr[2, j]]])
    d == 0 | (d >= lag[1] & d <= lag[2])
  }))
}

# Combinations of the observation space. `future` requests bridging combinations that contain at
# least one observation flagged FALSE (historical) and at least one flagged TRUE.
st6_combinations <- function(p, q = 2L, budget = 1000L, classes = st6_classes, exhaustive = FALSE,
                             obs = seq_len(nrow(p$x)), lag = NULL, future = NULL, seed = 1L,
                             limit = 2e7) {
  if (length(q) != 1L || !is.finite(q) || q < 2 || q != floor(q)) stop("The zeta order must be an integer of at least two.")
  if (length(budget) != 1L || is.na(budget) || budget < 1 || budget != floor(budget)) stop("The budget must be a positive integer or infinite.")
  if (anyDuplicated(obs) || !all(obs %in% seq_len(nrow(p$x)))) stop("Observations must be distinct and observed.")
  if (!is.null(lag) && (length(lag) != 2L || anyNA(lag) || any(lag < 0) || lag[1] > lag[2])) stop("Use an ordered nonnegative lag range.")
  classes <- match.arg(classes, st6_classes, several.ok = TRUE)
  q <- as.integer(q)
  obs <- as.integer(sort(obs))
  key <- st6_keys(p)
  counts <- st6_counts(p, q, obs)
  approximate <- setNames(rep(FALSE, 3L), st6_classes)
  groups <- list(spatial = split(obs, key$time[obs]), temporal = split(obs, key$site[obs]))
  bridging <- function(i) {
    if (is.null(future)) return(rep(TRUE, nrow(i)))
    f <- rowSums(matrix(future[i], nrow(i)))
    f > 0 & f < ncol(i)
  }
  if (!is.null(future)) {
    sp <- function(ids) choose(length(ids), q) - choose(sum(future[ids]), q) - choose(sum(!future[ids]), q)
    counts["spatial"] <- sum(vapply(groups$spatial, sp, 0))
    counts["temporal"] <- sum(vapply(groups$temporal, sp, 0))
    counts["mixed"] <- sp(obs) - counts["spatial"] - counts["temporal"]
  }
  admissible <- function(i) bridging(i) & .st6_lag_ok(key$time, i, lag)
  pure <- function(i, v) rowSums(matrix(v[i], nrow(i)) != v[i[, 1]]) == 0
  enumerate <- function(class) {
    if (counts[[class]] > limit) stop("Exhaustive enumeration exceeds the limit.")
    if (class != "mixed") {
      z <- do.call(rbind, lapply(groups[[class]], function(g)
        if (length(g) >= q) matrix(g[t(utils::combn(length(g), q))], ncol = q)))
      if (is.null(z)) z <- matrix(0L, 0L, q)
    } else {
      if (choose(length(obs), q) > limit) stop("Exhaustive enumeration exceeds the limit.")
      z <- if (q == 2L) {
        n <- length(obs)
        cbind(rep.int(obs[-n], (n - 1L):1L), obs[sequence((n - 1L):1L, 2L:n)])
      } else matrix(obs[t(utils::combn(length(obs), q))], ncol = q)
      z <- z[!pure(z, key$site) & !pure(z, key$time), , drop = FALSE]
    }
    z[admissible(z), , drop = FALSE]
  }
  draw <- function(class, n) {
    if (class != "mixed") {
      g <- groups[[class]]
      w <- choose(lengths(g), q)
      g <- g[w > 0]; w <- w[w > 0]
      pick <- sample.int(length(g), n, TRUE, w)
      z <- matrix(unlist(lapply(pick, function(j) g[[j]][sample.int(length(g[[j]]), q)])), ncol = q, byrow = TRUE)
    } else {
      # Uniform over distinct sets, because every set has the same number of ordered draws.
      z <- matrix(obs[sample.int(length(obs), n * q, TRUE)], ncol = q)
      dup <- rep(FALSE, n)
      for (a in seq_len(q - 1L)) for (b in (a + 1L):q) dup <- dup | z[, a] == z[, b]
      z <- z[!dup, , drop = FALSE]
      z <- z[!pure(z, key$site) & !pure(z, key$time), , drop = FALSE]
    }
    z
  }
  sample_class <- function(class) {
    got <- list(); n <- 0L; proposed <- 0L; kept <- 0L
    while (n < budget && proposed < 400 * budget + 4000) {
      z <- draw(class, max(64L, min(budget * 4L, 20000L)))
      ok <- admissible(z)
      proposed <- proposed + nrow(z); kept <- kept + sum(ok)
      got[[length(got) + 1L]] <- z[ok, , drop = FALSE]
      n <- n + sum(ok)
    }
    z <- do.call(rbind, got)
    list(z = z[seq_len(min(budget, nrow(z))), , drop = FALSE], rate = kept / max(proposed, 1))
  }
  out <- .st6_seeded(seed, lapply(classes, function(class) {
    if (counts[[class]] < 1) return(list(z = matrix(0L, 0L, q), m = 0, full = TRUE))
    if (exhaustive || !is.finite(budget) ||
        (counts[[class]] <= budget && (class != "mixed" || choose(length(obs), q) <= limit))) {
      z <- enumerate(class)
      return(list(z = z, m = nrow(z), full = TRUE))
    }
    s <- sample_class(class)
    # With lag limits the eligible number is the space size times the acceptance rate.
    m <- counts[[class]]
    if (!is.null(lag)) {
      m <- m * s$rate
      approximate[[class]] <<- TRUE
    }
    list(z = s$z, m = m, full = FALSE)
  }))
  idx <- st6_sort_rows(do.call(rbind, lapply(out, `[[`, "z")))
  drawn <- vapply(out, function(o) nrow(o$z), 0L)
  table <- data.frame(q, class = classes, possible = vapply(out, `[[`, 0, "m"), drawn,
                      exhaustive = vapply(out, `[[`, TRUE, "full"),
                      approximate_count = approximate[classes],
                      natural_weight = vapply(out, `[[`, 0, "m") / pmax(drawn, 1L), row.names = NULL)
  list(idx = idx, class = factor(rep(classes, drawn), st6_classes), counts = table, q = q)
}

# Balanced: each supported class has equal total weight. Natural: rows weigh M_c / B_c.
st6_weights <- function(class, weighting = c("balanced", "natural"), natural = NULL,
                        importance = rep(1, length(class))) {
  weighting <- match.arg(weighting)
  if (!length(class) || any(!is.finite(importance) | importance <= 0)) stop("Invalid weights or empty fit.")
  class <- droplevels(class)
  w <- importance / ave(importance, class, FUN = mean)
  w <- if (weighting == "balanced") w / as.numeric(table(class)[as.character(class)])
       else w * natural[as.character(class)]
  w / sum(w)
}

st6_eligibility <- function(p, comb, env = TRUE) {
  ids <- unique(as.vector(comb$idx))
  complete <- if (env && ncol(p$env)) rowSums(!is.finite(p$env)) == 0 else rep(TRUE, nrow(p$x))
  cbind(comb$counts, observations = nrow(p$x), observations_used = length(ids),
        observations_environment = sum(complete))
}
