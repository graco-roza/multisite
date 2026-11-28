# Data for one fit: combinations, responses and natural row weights.
st6_data <- function(p, comb, metric = "incidence") {
  if (!nrow(comb$idx)) stop("No combinations.")
  list(idx = comb$idx, class = comb$class, y = st6_dissimilarity(p, comb$idx, metric == "dominance")[, metric],
       natural = setNames(comb$counts$natural_weight, comb$counts$class), metric = metric, q = comb$q)
}

st6_valid <- function(z, design) which(!design$missing & is.finite(z$y))

# Unified fractional-logistic regression with the Phase V optimizer and penalty.
st6_fit <- function(z, design, lambda = .01, columns = colnames(design$x),
                    weighting = "balanced", deviation_penalty = 10) {
  if (!is.finite(lambda) || lambda <= 0) stop("Use a positive ridge penalty.")
  i <- st6_valid(z, design)
  if (length(i) < 4L) stop("Too few supported combinations.")
  w <- st6_weights(z$class[i], weighting, z$natural)
  prep <- .st5_prepare(design$x[i, columns, drop = FALSE], w)
  dev <- colnames(prep$X) %in% design$columns$name[design$columns$group == "deviation"]
  prep$shrink <- ifelse(dev, 1 / sqrt(deviation_penalty), 1)[-1]
  prep$X[, -1] <- sweep(prep$X[, -1, drop = FALSE], 2, prep$shrink, "*")
  fit <- .st5_fractional(prep$X, z$y[i], w, lambda)
  list(total = fit, prep = prep[c("center", "scale", "shrink", "constant", "rank")], lambda = lambda,
       n = length(i), columns = colnames(prep$X), weighting = weighting)
}

st6_linear <- function(fit, x) {
  a <- x[, names(fit$prep$center), drop = FALSE]
  a <- sweep(sweep(a, 2, fit$prep$center), 2, fit$prep$scale, "/")
  cbind(1, sweep(a, 2, fit$prep$shrink, "*"))
}

st6_predict <- function(fit, design) {
  X <- st6_linear(fit, design$x)
  X[design$missing, ] <- NA_real_
  if (!is.null(fit$total$constant)) return(ifelse(design$missing, NA_real_, fit$total$constant))
  plogis(drop(X %*% fit$total$coef))
}

# Coefficients on the original design scale.
st6_coefficients <- function(fit) if (is.null(fit$total$coef)) NULL else
  setNames(fit$total$coef[-1] * fit$prep$shrink / fit$prep$scale, names(fit$prep$center))

# Held-out loss by comparison type. `overall` gives supported classes equal weight.
st6_loss <- function(z, mu, i) {
  ce <- .st5_ce(z$y[i], mu[i])
  floor <- .st5_ce(z$y[i], z$y[i])
  se <- (z$y[i] - mu[i])^2
  cls <- droplevels(z$class[i])
  by <- function(v) tapply(v, cls, mean)
  out <- data.frame(class = levels(cls), n = as.integer(table(cls)), ce = as.vector(by(ce)),
                    entropy = as.vector(by(floor)), mse = as.vector(by(se)),
                    bias = as.vector(by(mu[i] - z$y[i])))
  nat <- z$natural[levels(cls)] * table(cls); nat <- as.vector(nat / sum(nat))
  total <- function(label, w) data.frame(class = label, n = sum(out$n), ce = sum(w * out$ce),
    entropy = sum(w * out$entropy), mse = sum(w * out$mse), bias = sum(w * out$bias))
  rbind(out, total("overall", rep(1 / nrow(out), nrow(out))), total("overall_natural", nat))
}
