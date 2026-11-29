# Grouped attribution. The Phase VIII Shapley routine groups design columns by their `predictor` label, so a scheme only relabels the
# columns of the unchanged design. Schemes: "predictor" (as designed), "type" (position, spread, and for changes their initial and change blocks),
# "theme" (climate, land cover, built surface). A scheme never changes a column or a fit; it changes only which columns are removed together.
st9_themes <- c(temp_breed = "climate", prec_breed = "climate", forest = "landcover", wetland = "landcover", water = "landcover", built = "built")
st9_relabel <- function(columns, scheme) {
  if (scheme == "predictor") return(columns)
  n <- columns$name; k <- columns$predictor != ""
  if (scheme == "theme") columns$predictor[k] <- unname(st9_themes[columns$predictor[k]])
  if (scheme == "type") columns$predictor[k] <- ifelse(grepl(":dP$", n[k]), "change_position", ifelse(grepl(":dS[123]$", n[k]), "change_spread",
    ifelse(grepl(":T[123]$", n[k]), "reorganisation", ifelse(grepl(":S[123]$", n[k]), "spread", "position"))))
  columns
}
st9_groups <- function(scheme, change = FALSE, vars = getOption("st9.vars", st9_predictors)) {
  switch(scheme, predictor = setNames(as.list(vars), vars), theme = list(climate = "climate", landcover = "landcover", built = "built"),
    type = if (change) list(initial_position = "position", initial_spread = "spread", change_position = "change_position", change_spread = "change_spread")
           else list(position = "position", spread = "spread"))
}
# Run `f` with the Phase VIII design relabelled for a scheme, restoring it afterwards.
st9_with <- function(scheme, f) {
  orig <- get("st8_design", globalenv()); on.exit(assign("st8_design", orig, globalenv()))
  assign("st8_design", function(...) { d <- orig(...); d$columns <- st9_relabel(d$columns, scheme); d }, globalenv()); f()
}
# Phase VIII dynamic validation for a scheme (grouped Shapley under the scheme's blocks).
st9_validate <- function(p, z, scheme = "predictor", ...) {
  groups <- st9_groups(scheme, change = z$type == "change"); if (scheme == "predictor") groups <- NULL
  st9_with(scheme, function() st8_validate(p, z, groups = groups, ...))
}
