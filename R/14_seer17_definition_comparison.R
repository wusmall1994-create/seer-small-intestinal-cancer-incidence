args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
input <- args[1]
output <- args[2]
dir.create(output, recursive = TRUE, showWarnings = FALSE)

# Reuse the exact SEER 8 estimation function without running that workflow.
source_file <- "R/13_30_39_definition_bridge.R"
for (expr in parse(source_file)) {
  if (is.call(expr) && identical(expr[[1]], quote(`<-`)) &&
      identical(expr[[2]], quote(fit_window))) eval(expr)
}
stopifnot(exists("fit_window"))

ids <- paste0("10", LETTERS[1:8])
age <- c(rep("30-39", 3), rep("20-49", 3), "30-39", "20-49")
definitions <- c(rep(c("C17 all histologies", "Adenocarcinoma including NOS",
                     "Adenocarcinoma excluding NOS"), 2), rep("SEER Small Intestine recode", 2))
series <- setNames(lapply(seq_along(ids), function(i) {
  paths <- Sys.glob(file.path(input, paste0(ids[i], "_*.txt")))
  stopifnot(length(paths) == 1)
  x <- read.delim(paths, check.names = FALSE)
  stopifnot(identical(x[[1]], 2000:2023))
  d <- data.frame(year = x[[1]], count = x[["Count"]], population = x[["Population"]],
                  rate = x[["Age-Adjusted Rate"]], se = x[["Standard Error"]],
                  definition_id = ids[i], definition = definitions[i])
  stopifnot(all(is.finite(as.matrix(d[1:5]))), all(d$population > 0),
            all(d$count >= 0), all(d$count == floor(d$count)), all(d$rate >= 0),
            all(d$se >= 0))
  d
}), ids)

for (pair in list(c("A","B"), c("B","C"), c("A","G"), c("D","E"), c("E","F"), c("D","H"))) {
  a <- series[[paste0("10", pair[1])]]
  b <- series[[paste0("10", pair[2])]]
  stopifnot(all(a$population == b$population), all(a$count >= b$count))
}
for (pair in list(c("D","A"), c("E","B"), c("F","C"), c("H","G"))) {
  a <- series[[paste0("10", pair[1])]]
  b <- series[[paste0("10", pair[2])]]
  stopifnot(all(a$population > b$population), all(a$count >= b$count))
}

results <- do.call(rbind, lapply(seq_along(ids), function(i) {
  younger <- age[i] == "30-39"
  start <- if (younger) 2010L else 2001L
  end <- if (younger) 2019L else 2021L
  label <- if (younger) "Koh calendar window" else "Yasinzai calendar window"
  out <- rbind(fit_window(series[[i]], start, end, label),
               fit_window(series[[i]], 2000L, 2023L, "Full period"))
  out$age_years <- age[i]
  out
}))
results <- results[order(results$age_years, -results$start_year, results$definition_id,
                         decreasing = FALSE), ]
write.csv(results, file.path(output, "SEER17_definition_bridge_results.csv"), row.names = FALSE)
format_ci <- function(est, low, high) sprintf("%.2f (%.2f to %.2f)", est, low, high)
lines <- c("# SEER 17 definition comparison",
           "", paste("Software:", R.version.string), "",
           "Annual change uses Poisson log-linear regression with a population offset and Pearson dispersion floored at 1. These are crude count-based trend estimates.",
           "Absolute change is the difference between the last and first five annual age-adjusted rate means, per million person-years. Approximate intervals propagate annual SEs assuming independence.",
           "Intervals are nominal within-series intervals. Nested definitions and overlapping age groups were not tested against each other.",
           "The SEER 17 comparison shares catchment with SEER 8. The literature windows align calendar years and age bands, with registry coverage, release, case definitions and modeling potentially differing.",
           "", "| Age | Years | Export | Definition | Cases | Annual change, % (95% CI) | Absolute change per million (95% CI) |",
           "|---|---|---|---|---:|---:|---:|")
for (i in seq_len(nrow(results))) {
  r <- results[i, ]
  lines <- c(lines, sprintf("| %s | %d-%d | %s | %s | %d | %s | %s |",
    r$age_years, r$start_year, r$end_year, r$definition_id, r$definition, r$cases,
    format_ci(r$annual_change_percent, r$annual_change_lcl, r$annual_change_ucl),
    format_ci(r$absolute_change_per_million, r$absolute_change_per_million_lcl, r$absolute_change_per_million_ucl)))
}
writeLines(lines, file.path(output, "SEER17_definition_bridge_table.md"))
