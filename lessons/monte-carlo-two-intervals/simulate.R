# Reproduce the browser lesson's intervals from its fictional return draws.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) {
  stop("Usage: Rscript simulate.R [fictional-returns.csv]", call. = FALSE)
}
script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
folder <- if (length(script) == 1L) dirname(sub("^--file=", "", script)) else "."
input <- if (length(args) == 1L) args[[1L]] else file.path(folder, "fictional-returns.csv")
file <- read.csv(input, colClasses = "numeric")
stopifnot(identical(names(file), "return_percent"),
          nrow(file) == 10000L, all(is.finite(file$return_percent)))

known_sd <- 8 # model standard deviation in percentage points
results <- lapply(c(100L, 1000L, 10000L), function(n) {
  draws <- head(file$return_percent, n)
  span <- quantile(draws, probs = c(0.025, 0.975), names = FALSE, type = 7)
  estimate <- mean(draws)
  margin <- qnorm(0.975) * known_sd / sqrt(n)
  data.frame(
    sample_size = n,
    outcome_low = span[1L],
    outcome_high = span[2L],
    mean_low = estimate - margin,
    mean_high = estimate + margin
  )
})
write.table(do.call(rbind, results), sep = ",", quote = FALSE, row.names = FALSE)
