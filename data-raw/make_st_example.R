# Simulated example for the spatiotemporal functions: 40 lakes x 12 years x 90 species, set in southern Finland.
# Temperature differs among lakes (colder to the north) and warms through time; nutrients differ among lakes and fluctuate; transparency is an inert variable.
# Species respond to temperature and nutrients; transparency has no effect. Counts are 1 + Poisson(3) wherever a species is present.
set.seed(2024)
n <- 40L; years <- 2008:2019; nt <- length(years); S <- 90L
lakes <- sprintf("lake%02d", seq_len(n))
space <- data.frame(lon = round(runif(n, 22, 30), 3), lat = round(runif(n, 60, 66), 3), row.names = lakes)
temp_site <- 14 - 0.6 * (space$lat - 60) + rnorm(n, 0, .8)
trend <- 0.08 * (years - min(years)) + as.numeric(stats::filter(rnorm(nt + 5, 0, .4), .4, "recursive"))[-(1:5)]
nutr_site <- rnorm(n, 30, 10); nutr_year <- as.numeric(stats::filter(rnorm(nt + 5, 0, 3), .5, "recursive"))[-(1:5)]
temperature <- outer(temp_site, trend, "+"); nutrients <- pmax(outer(nutr_site, nutr_year, "+") + rnorm(n * nt, 0, 2), 2)
transparency <- matrix(rnorm(n * nt, 2.5, .6), n)
z1 <- (temperature - mean(temperature)) / sd(temperature); z2 <- (nutrients - mean(nutrients)) / sd(nutrients)
eta0 <- rnorm(S, -.6, .8); bT <- rnorm(S, 0, 1.4); bN <- rnorm(S, 0, 1.2)
X <- array(0L, c(n, nt, S)); z <- matrix(rnorm(n * S), n)
for (t in seq_len(nt)) {
  z <- .85 * z + sqrt(1 - .85^2) * matrix(rnorm(n * S), n)
  X[, t, ] <- z < qnorm(plogis(rep(eta0, each = n) + outer(z1[, t], bT) + outer(z2[, t], bN)))
}
X <- X * (1L + array(rpois(length(X), 3), dim(X)))
key <- data.frame(site = rep(lakes, nt), year = rep(years, each = n), stringsAsFactors = FALSE)
community <- cbind(key, matrix(X, n * nt, S, dimnames = list(NULL, sprintf("sp%03d", seq_len(S)))))
community <- community[rowSums(community[, -(1:2)]) > 0, ]
predictors <- cbind(key, temperature = round(as.vector(temperature), 2), nutrients = round(as.vector(nutrients), 1), transparency = round(as.vector(transparency), 2))
st_example <- list(community = community, predictors = predictors, space = space)
save(st_example, file = "data/st_example.rda", compress = "xz")
