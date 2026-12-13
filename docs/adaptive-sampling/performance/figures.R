library(ggplot2)
library(patchwork)
library(multisite)
root <- "docs/adaptive-sampling/performance"
benchmark_results <- read.csv(file.path(root, "benchmark-results.csv"))
benchmark_results$dimensions <- factor(
  benchmark_results$dimensions,
  levels = c(7, 17, 39),
  labels = c("7 dimensions", "17 dimensions", "39 dimensions")
)
benchmark_theme <- theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "bottom")
p_time <- ggplot(benchmark_results, aes(budget, seconds, colour = method)) +
  geom_line(linewidth = .9) + geom_point(size = 2) +
  facet_wrap(~dimensions) +
  scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  scale_y_log10() +
  labs(x = "Sampled combinations", y = "Runtime (seconds)", colour = NULL) +
  benchmark_theme
p_memory <- ggplot(benchmark_results, aes(budget, peak_memory_mb, colour = method)) +
  geom_line(linewidth = .9) + geom_point(size = 2) +
  facet_wrap(~dimensions) +
  scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  scale_y_log10() +
  labs(x = "Sampled combinations", y = "Peak memory (MiB)", colour = NULL) +
  benchmark_theme
p <- p_time / p_memory + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
ggsave(file.path(root, "benchmark.png"), p, width = 10, height = 7, dpi = 180, bg = "white")
args <- commandArgs(TRUE)
if (length(args)) {
  d <- readRDS(args[1L])
  ggsave(file.path(root, "ecological-coverage.png"), plot(d, type = "coverage"),
         width = 8, height = 4.8, dpi = 180, bg = "white")
  write.csv(as.data.frame(summary(d)), file.path(root, "ecological-summary.csv"), row.names = FALSE)
  write.csv(d$uncertainty$history, file.path(root, "ecological-checkpoints.csv"), row.names = FALSE)
}
