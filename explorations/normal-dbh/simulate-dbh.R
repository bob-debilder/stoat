# STOAT: The normal distribution — simulated tree diameters
# Run from the directory containing this script: Rscript simulate-dbh.R
# Base R only. Outputs are overwritten deterministically.
set.seed(20261229)

n_plots <- 50L
lambda <- 20
mu <- 30
sigma <- 10

# Candidate trees per plot are independent Poisson counts.
n <- rpois(n_plots, lambda)
plot_ids <- sprintf("P%02d", seq_len(n_plots))
candidates <- data.frame(
  plot_id = rep(plot_ids, n),
  tree_id = sequence(n),
  dbh_cm = rnorm(sum(n), mean = mu, sd = sigma)
)
# Delete (do not resample) negative candidates. Tree IDs are stable.
removed <- candidates$dbh_cm < 0
negative_counts <- tabulate(match(candidates$plot_id[removed], plot_ids), nbins = n_plots)
retained <- candidates[!removed, , drop = FALSE]
rm(candidates, removed)

# One row per retained tree; one row per plot, including empty plots if any.
write.csv(retained, "dbh-tree-data.csv", row.names = FALSE)
plot_stats <- do.call(rbind, lapply(seq_len(n_plots), function(i) {
  x <- retained$dbh_cm[retained$plot_id == plot_ids[i]]
  data.frame(plot_id = plot_ids[i], candidate_trees = n[i],
             deleted_negative = negative_counts[i], retained_trees = length(x),
             mean_dbh_cm = if (length(x)) mean(x) else NA_real_,
             sd_dbh_cm = if (length(x) > 1) sd(x) else NA_real_)
}))
write.csv(plot_stats, "dbh-plot-summary.csv", row.names = FALSE, na = "")

# Theoretical moments of the left-truncated generating normal.
a <- (0 - mu) / sigma
p_negative <- pnorm(a)
ratio <- dnorm(a) / (1 - p_negative)
truncated_mean <- mu + sigma * ratio
truncated_sd <- sigma * sqrt(1 + a * ratio - ratio^2)

x <- retained$dbh_cm
cat(sprintf("Candidate trees: %d; deleted: %d; retained: %d\n", sum(n), sum(negative_counts), length(x)))
cat(sprintf("Sample mean: %.4f cm; sample SD: %.4f cm; range %.4f–%.4f cm\n", mean(x), sd(x), min(x), max(x)))
cat(sprintf("Candidate count: min %d, max %d, mean %.2f; retained count: min %d, max %d, mean %.2f\n", min(n), max(n), mean(n), min(plot_stats$retained_trees), max(plot_stats$retained_trees), mean(plot_stats$retained_trees)))
cat(sprintf("Truncated mean: %.4f; truncated SD: %.4f; P(X < 0): %.6f\n", truncated_mean, truncated_sd, p_negative))
cat(sprintf("Negative candidate occurred in plot(s): %s\n", paste(plot_ids[negative_counts > 0], collapse=", ")))
cat(sprintf("Plot means: %.4f to %.4f\n", min(plot_stats$mean_dbh_cm, na.rm=TRUE), max(plot_stats$mean_dbh_cm, na.rm=TRUE)))
stopifnot(nrow(plot_stats) == 50L, all(x >= 0), length(x) == sum(n) - sum(negative_counts))

# Graphics: consistent grayscale, legible labelling, and 2x display resolution.
dir.create("figures", showWarnings = FALSE)
start <- function(name) {
  png(file.path("figures", name), width = 1500, height = 900, res = 160, type = if (Sys.info()[["sysname"]] == "Darwin") "quartz" else "cairo")
  par(mar = c(4.5, 4.7, 1.2, 1), mgp = c(2.7, 0.8, 0), las = 1,
      col.axis = "#333333", col.lab = "#222222", family = "sans")
}

start("dbh-histogram.png")
hist(x, breaks = seq(0, 65, 5), probability = TRUE, col = "#dadada", border = "white",
     main = "", xlab = "Diameter at breast height (cm)", ylab = "Probability density", xlim = c(-10, 70), ylim = c(0, 0.05))
curve(dnorm(x, mu, sigma), from = -10, to = 70, add = TRUE, col = "#222222", lwd = 2.6)
abline(v = 0, lty = 3, col = "#666666", lwd = 1.2)
abline(v = mean(x), lty = 2, lwd = 1.6, col = "#555555")
legend("topright", legend = c("Retained DBH", "Generating normal", "Sample mean"),
       fill = c("#dadada", NA, NA), border = c(NA, NA, NA), lty = c(NA, 1, 2), lwd = c(NA, 2.6, 1.6),
       col = c("#dadada", "#222222", "#555555"), bty = "n", cex = .8)
dev.off()

start("dbh-qq.png")
# Reference line is the generating normal, not a fitted quartile line.
q <- qnorm(ppoints(length(x)), mean = mu, sd = sigma)
plot(q, sort(x), pch = 16, cex = 0.5, col = adjustcolor("#333333", alpha.f = 0.6), asp = 1,
     xlab = "Theoretical N(30, 10²) quantiles (cm)", ylab = "Observed DBH quantiles (cm)", main = "")
abline(0, 1, lwd = 1.6, lty = 2, col = "#555555")
dev.off()

start("dbh-plot-means.png")
plot(seq_len(n_plots), plot_stats$mean_dbh_cm, pch = 19, cex = .85, col = "#333333", xlab = "Plot number",
     ylab = "Mean retained DBH (cm)", main = "", ylim = c(15, 45), xlim = c(0, 51))
# The interval is the pointwise approximate 95% sampling band under the untruncated model.
valid <- plot_stats$retained_trees > 0
half_width <- 1.96 * sigma / sqrt(plot_stats$retained_trees[valid])
segments(seq_len(n_plots)[valid], mu - half_width, seq_len(n_plots)[valid], mu + half_width,
         col = "#aaaaaa", lwd = 1)
abline(h = mu, lty = 2, col = "#555555", lwd = 1.5)
points(seq_len(n_plots), plot_stats$mean_dbh_cm, pch = 19, cex = .85, col = "#333333")
legend("bottomright", c("Simulated plot mean", "Approximate 95% sampling band", "Generating mean"),
       pch = c(19, NA, NA), lty = c(NA, 1, 2), col = c("#333333", "#aaaaaa", "#555555"), bty = "n", cex = .8)
dev.off()
