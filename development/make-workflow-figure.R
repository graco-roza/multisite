# Run from the repository root with multisite installed.
library(multisite)

x <- rbind(A = c(7, 3, 0), B = c(4, 2, 4), C = c(1, 0, 9), D = c(5, 3, 2))
k <- 3
sets <- sample_sets(nrow(x), k)
set <- sets[1, , drop = FALSE]
parts <- drop(msgdum_component_response(x, set))
composition <- c(1 - parts["total"], parts["occupancy"], parts["heterogeneity"])
env <- c(5.3, 6.2, 7.1, 6.6)

forest <- "#164B38"
teal <- "#226866"
ochre <- "#9B622B"
ink <- "#3A5348"
paper <- "#F4F8F3"
rule <- "#D7E3DD"

png("man/figures/multisite-workflow.png", width = 1680, height = 545, res = 175,
    bg = paper, type = "cairo")
par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", family = "sans", fg = ink)
plot.new()
plot.window(c(0, 12), c(0, 4))
text(c(.48, 4.45, 8.44), rep(3.43, 3),
     c("Site × taxon table", "Shared composition", "Environmental geometry"),
     font = 2, adj = 0, cex = 1.15, col = forest)
segments(c(4.05, 8.04), .47, c(4.05, 8.04), 3.60, col = rule, lwd = 1)
text(c(.48, 4.45, 8.44), rep(3.03, 3),
     c("Counts at four example sites", "Three sites per set", "Predictor values for the same set"),
     adj = 0, cex = .78, col = ink)

taxa <- c("Diatom", "Green", "Flagellate")
tile <- grDevices::colorRampPalette(c("#FFFFFF", "#5A8E76"))(max(x) + 1)
for (s in seq_len(nrow(x))) {
  row <- 2.45 - .49 * (s - 1)
  text(.54, row, rownames(x)[s], col = forest, font = 2, cex = .82)
  for (j in seq_len(ncol(x))) {
    start <- .8 + .98 * (j - 1)
    rect(start, row - .21, start + .9, row + .21, col = tile[x[s, j] + 1],
         border = if (s %in% set) forest else rule, lwd = if (s %in% set) 1 else .6)
    text(start + .45, row, x[s, j], col = "#133328", cex = .88)
  }
}
text(.8 + .98 * (0:2) + .45, .60, taxa, col = ink, cex = .75)

breaks <- 4.46 + 3.15 * c(0, cumsum(composition))
colors <- c(forest, ochre, teal)
rect(breaks[-4], 2.06, breaks[-1], 2.66, col = colors, border = paper)
for (j in seq_along(colors)) {
  y <- 1.65 - .43 * (j - 1)
  points(4.53, y, pch = c(15, 17, 19)[j], col = colors[j], cex = .95)
  text(4.72, y, c("Shared abundance", "Occupancy-associated",
                  "Abundance heterogeneity")[j], adj = 0, cex = .82, col = ink)
}

xpos <- function(value) 8.55 + (value - 5) / 2.5 * 2.93
sampled <- env[set]
segments(xpos(5), 1.75, xpos(7.5), 1.75, col = ink, lwd = 1.1)
arrows(xpos(7.42), 1.75, xpos(7.5), 1.75, length = .055, col = ink)
points(xpos(sampled), rep(1.75, k), pch = 19, col = forest, cex = 1.48)
text(xpos(sampled), 1.47, rownames(x)[set], col = ink, cex = .82)
arrows(xpos(min(sampled)), 2.22, xpos(max(sampled)), 2.22,
       code = 3, angle = 25, length = .08, col = teal, lwd = 1.5)
text(xpos(mean(sampled)), 2.48, "Within-set spread", col = teal, cex = .82)
segments(xpos(mean(sampled)), 1.27, xpos(mean(sampled)), .98, col = ochre, lwd = 2)
text(xpos(mean(sampled)), .71, "Mean position", col = ochre, cex = .82)
invisible(dev.off())
