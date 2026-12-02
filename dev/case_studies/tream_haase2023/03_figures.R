# One trajectory figure per programme; 2010 is the dashed vertical line. Core sites (sampled both before and after 2010) solid, all sites in the programme light.
suppressMessages(library(data.table)); TAX <- Sys.getenv("TAXRES", "family"); R <- paste0("dev/case_studies/tream_haase2023/results_", TAX); UNIT <- if (TAX == "family") "families" else "taxa"; FD <- file.path(R, "figures"); dir.create(FD, showWarnings = FALSE)
cov <- fread(file.path(R, "coverage_table.csv")); loc <- fread(file.path(R, "annual_local.csv")); sp <- fread(file.path(R, "annual_spatial.csv")); tj <- fread(file.path(R, "annual_change_lag1.csv"))
col <- c(core = "#0072B2", all = "#9DB9CF"); col2 <- c(a = "#D55E00", b = "#0072B2"); safe <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)
for (g in cov$programme) {
  cv <- cov[programme == g]; L <- loc[programme == g][order(set, year)]; S <- sp[programme == g][order(set, year)]; T1 <- tj[programme == g][order(set, metric, final)]; if (!nrow(L)) next
  xl <- range(c(L$year, T1$final), na.rm = TRUE)
  png(file.path(FD, paste0("trajectory_", safe(g), ".png")), 2400, 1500, res = 200); par(mfrow = c(2, 3), mar = c(3.6, 4.4, 2.2, 3.4), oma = c(0, 0, 1.6, 0), mgp = c(2.4, 0.7, 0), las = 1, cex.main = 0.95)
  ln <- function(d, y, main, ylab, ...) { plot(NA, xlim = xl, ylim = range(unlist(lapply(split(d, d$set), function(z) z[[y]])), na.rm = TRUE) * c(1, 1) + c(-1e-9, 1e-9), main = main, xlab = "Year", ylab = ylab, ...)
    for (s in c("all", "core")) { z <- d[set == s]; if (nrow(z)) { lines(z$year, z[[y]], col = col[s], lwd = 2); points(z$year, z[[y]], col = col[s], pch = 16, cex = 0.8) } }; abline(v = 2010, lty = 2) }
  ok <- function(d) !is.null(d) && nrow(d) > 0
  ln(L, "richness", paste0("Local richness (", UNIT, ")"), "mean per site")
  ln(L, "abundance", "Local total abundance", "mean per site")
  if (ok(S)) ln(S, "dissim_incidence", "Spatial dissimilarity, incidence (1 - normalised zeta)", "mean over site pairs") else { plot.new(); title("Spatial dissimilarity"); text(.5, .5, "not calculable") }
  if (ok(S)) { ln(S, "dissim_relative", "Spatial dissimilarity, relative abundance (LCZD)", "mean over site pairs") } else { plot.new(); title("Relative abundance"); text(.5, .5, "not calculable") }
  Ti <- T1[metric == "incidence" & set == "core"]; Ta <- T1[metric == "incidence" & set == "all"]
  if (ok(Ti)) { yl <- range(c(Ti$H, Ti$F, Ta$H, Ta$F), na.rm = TRUE); yl[2] <- yl[2] + diff(yl) * 0.25; plot(NA, xlim = xl, ylim = yl, main = "Gross change, consecutive years (incidence)", xlab = "Year", ylab = "mean per site pair"); abline(v = 2010, lty = 2)
    for (z in list(Ta, Ti)) if (nrow(z)) { lw <- if (identical(z, Ti)) 2 else 1; lines(z$final, z$H, col = col2["a"], lwd = lw, lty = if (identical(z, Ti)) 1 else 3); lines(z$final, z$F, col = col2["b"], lwd = lw, lty = if (identical(z, Ti)) 1 else 3) }
    legend("topleft", c("homogenisation", "differentiation", "all sites (dotted)"), col = c(col2["a"], col2["b"], "grey50"), lty = c(1, 1, 3), lwd = 2, bty = "n", cex = 0.7)
    yl <- range(c(Ti$N, Ta$N), na.rm = TRUE); plot(NA, xlim = xl, ylim = yl, main = "Net change and cancelled share", xlab = "Year", ylab = "net change (F - H)"); abline(v = 2010, lty = 2); abline(h = 0, col = "grey75")
    lines(Ta$final, Ta$N, col = col["all"], lwd = 1); lines(Ti$final, Ti$N, col = col["core"], lwd = 2); par(new = TRUE); plot(Ti$final, Ti$C, type = "l", col = "#999999", lty = 2, axes = FALSE, xlab = "", ylab = "", xlim = xl, ylim = c(0, 1)); axis(4, col = "grey50", col.axis = "grey40"); mtext("cancelled share", 4, 2.6, cex = 0.7, las = 0, col = "grey40")
  } else { plot.new(); title("Gross change"); text(.5, .5, "not calculable"); plot.new(); title("Net change"); text(.5, .5, "not calculable") }
  mtext(sprintf("%s: %d sites, %d site-years, %d-%d (dashed line: 2010; solid: sites sampled before and after 2010; light: all sites)", g, cv$sites, cv$site_years, cv$first_year, cv$last_year), outer = TRUE, line = 0.2, cex = 0.8, adj = 0)
  dev.off()
}
cat("figures:", length(list.files(FD, "^trajectory_")), "\n")
