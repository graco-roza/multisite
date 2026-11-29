# Dataset A -> ST-MS-GDUM input. Unit = ICES rectangle-year; each unit is rarefied to `k` randomly drawn hauls (default 1)
# so that sampling effort is identical across units. Absent from the haul catch = absent; unsampled rectangle-years are not in the panel.
st11_fish_input <- function(dir = Sys.getenv("ST11_DIR"), k = 1L, seed = 1L, min_years = 0L, drop_years = integer()) {
  pan <- readRDS(file.path(dir, "A_panel_hauls.rds")); sst <- readRDS(file.path(dir, "A_sst.rds")); h <- pan$hauls; x <- pan$cpue
  h <- h[!h$Year %in% drop_years, ]
  if (min_years > 0) { ny <- tapply(h$Year, h$StatRec, function(y) length(unique(y))); h <- h[h$StatRec %in% names(ny)[ny >= min_years], ] }
  set.seed(seed); key <- paste(h$StatRec, h$Year); pick <- unlist(lapply(split(seq_len(nrow(h)), key), function(i) if (length(i) <= k) i else sample(i, k)))
  h <- h[sort(pick), ]; ky <- unique(paste(h$StatRec, h$Year)); idx <- match(paste(h$StatRec, h$Year), ky)
  sp <- sort(unique(x$aphia)); M <- matrix(0, nrow(h), length(sp)); xx <- x[x$haul %in% h$haul, ]
  M[cbind(match(xx$haul, h$haul), match(xx$aphia, sp))] <- xx$cpue
  ab <- rowsum(M, idx, reorder = TRUE) / as.vector(table(idx)); colnames(ab) <- sp
  u <- h[match(seq_along(ky), idx), c("StatRec", "Year", "rect_lat", "rect_lon")]
  dep <- as.vector(tapply(h$Depth, idx, mean)); t <- sst$sst_q1[match(paste(u$StatRec, u$Year), paste(sst$StatRec, sst$year))]
  E <- cbind(sst = t, log_depth = log(dep)); keep <- rowSums(ab > 0) > 0 & complete.cases(E)
  rec <- data.frame(site = u$StatRec, time = u$Year)[keep, ]
  p <- st5_input(rec, abundance = ab[keep, , drop = FALSE], env = E[keep, , drop = FALSE])
  xy <- as.matrix(unique(u[, c("StatRec", "rect_lat", "rect_lon")])[, 2:3]); rownames(xy) <- unique(u[, c("StatRec", "rect_lat", "rect_lon")])$StatRec; colnames(xy) <- c("latitude", "longitude")
  list(p = p, coords = xy[p$sites, , drop = FALSE], units = u[keep, ], dropped = sum(!keep))
}
