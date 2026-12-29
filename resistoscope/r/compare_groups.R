#!/usr/bin/env Rscript
# ResistoScope statistics: compare feature prevalence between groups (base R only).
#
# Usage: Rscript compare_groups.R <results_dir> [min_group_size] [alpha]
#
# For each comparison (strict, expanded), feature type and pair of groups:
# two-sided Fisher exact test, conditional odds ratio with 95% CI, and
# Benjamini-Hochberg FDR across all tests of one comparison and feature type.
# If samples.csv has a 'cluster' column, the tests are repeated with one sample
# per cluster and group (the first sample ID in alphabetical order).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("usage: Rscript compare_groups.R <results_dir> [min_group_size] [alpha]")
}
results <- args[1]
min_n <- if (length(args) >= 2) as.integer(args[2]) else 10L
alpha <- if (length(args) >= 3) as.numeric(args[3]) else 0.05
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "C.UTF-8")))

read_table <- function(name) {
  read.csv(file.path(results, "tables", name), check.names = FALSE,
           colClasses = "character", na.strings = character(0), encoding = "UTF-8")
}

samples <- read_table("samples.csv")
out <- file.path(results, "stats")
unlink(out, recursive = TRUE)
dir.create(out, showWarnings = FALSE)

comparisons <- c(strict = "group_strict", expanded = "group_expanded")
kinds <- c("determinant", "gene_family", "drug_class", "mechanism")

one_per_cluster <- function(s, column) {
  s <- s[order(s$sample_id, method = "radix"), ]
  key <- ifelse(s$cluster == "", paste0("sample:", s$sample_id),
                paste0("cluster:", s$cluster))
  s[!duplicated(data.frame(key, s[[column]])), ]
}

test_one <- function(a, n1, b, n2) {
  # a and b: samples with the feature in group 1 and group 2
  if (a + b == 0 || a + b == n1 + n2) {
    return(c(odds_ratio = NA, ci_low = NA, ci_high = NA, p_value = 1))
  }
  ft <- fisher.test(matrix(c(a, b, n1 - a, n2 - b), nrow = 2))
  c(odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1],
    ci_high = ft$conf.int[2], p_value = ft$p.value)
}

run_tests <- function(dereplicate) {
  blocks <- list()
  skipped <- list()
  skip <- function(comparison, g1, g2, reason) {
    skipped[[length(skipped) + 1]] <<- data.frame(
      comparison = comparison, group_1 = g1, group_2 = g2, reason = reason)
  }
  for (comparison in names(comparisons)) {
    column <- comparisons[[comparison]]
    s <- if (dereplicate) one_per_cluster(samples, column) else samples
    groups <- sort(unique(s[[column]][s[[column]] != "Unknown"]), method = "radix")
    if (length(groups) < 2) {
      skip(comparison, paste(groups, collapse = "; "), "", "fewer than two groups")
      next
    }
    pairs <- list()
    for (pair in combn(groups, 2, simplify = FALSE)) {
      sizes <- c(sum(s[[column]] == pair[1]), sum(s[[column]] == pair[2]))
      if (min(sizes) < min_n) {
        skip(comparison, pair[1], pair[2],
             sprintf("group sizes %d and %d; minimum is %d", sizes[1], sizes[2], min_n))
      } else {
        pairs[[length(pairs) + 1]] <- pair
      }
    }
    if (length(pairs) == 0) next
    for (kind in kinds) {
      name <- paste0(kind, "_matrix.csv")
      if (!file.exists(file.path(results, "tables", name))) next
      m <- read_table(name)
      features <- setdiff(names(m), c("sample_id", "group_strict", "group_expanded"))
      values <- matrix(as.integer(unlist(m[features], use.names = FALSE)), nrow = nrow(m))
      rows <- list()
      for (pair in pairs) {
        i1 <- match(s$sample_id[s[[column]] == pair[1]], m$sample_id)
        i2 <- match(s$sample_id[s[[column]] == pair[2]], m$sample_id)
        n1 <- length(i1)
        n2 <- length(i2)
        a <- colSums(values[i1, , drop = FALSE])
        b <- colSums(values[i2, , drop = FALSE])
        stat <- t(mapply(test_one, a, n1, b, n2))
        rows[[length(rows) + 1]] <- data.frame(
          comparison = comparison, feature_type = kind, feature = features,
          group_1 = pair[1], group_2 = pair[2],
          group_1_present = a, group_1_total = n1, group_1_pct = 100 * a / n1,
          group_2_present = b, group_2_total = n2, group_2_pct = 100 * b / n2,
          difference_pp = 100 * a / n1 - 100 * b / n2, stat,
          row.names = NULL, check.names = FALSE)
      }
      block <- do.call(rbind, rows)
      block$q_value <- p.adjust(block$p_value, method = "BH")
      block$significant <- ifelse(block$q_value < alpha, "yes", "no")
      blocks[[length(blocks) + 1]] <- block[order(block$q_value, -abs(block$difference_pp)), ]
    }
  }
  list(tests = do.call(rbind, blocks), skipped = do.call(rbind, skipped))
}

save_results <- function(result, suffix) {
  if (!is.null(result$tests)) {
    file <- file.path(out, paste0("group_tests", suffix, ".csv"))
    write.csv(result$tests, file, row.names = FALSE)
    cat(sprintf("\n%s\n", basename(file)))
    counts <- aggregate(significant ~ comparison + feature_type, data = result$tests,
                        FUN = function(x) sprintf("%d of %d", sum(x == "yes"), length(x)))
    names(counts)[3] <- sprintf("tests with q < %g", alpha)
    print(counts, row.names = FALSE)
  }
  if (!is.null(result$skipped)) {
    write.csv(result$skipped, file.path(out, paste0("skipped_comparisons", suffix, ".csv")),
              row.names = FALSE)
    cat("\nSkipped comparisons:\n")
    print(result$skipped, row.names = FALSE)
  }
}

save_results(run_tests(FALSE), "")
if ("cluster" %in% names(samples)) {
  clustered <- samples[samples$cluster != "", ]
  mixed <- sum(tapply(clustered$group_expanded, clustered$cluster,
                      function(x) length(unique(x[x != "Unknown"])) > 1))
  if (isTRUE(mixed > 0)) {
    cat(sprintf("\nNOTE: %d cluster(s) occur in more than one group.\n", mixed))
  }
  save_results(run_tests(TRUE), "_dereplicated")
}
writeLines(c(sprintf("min_group_size: %d", min_n), sprintf("alpha: %g", alpha),
             capture.output(sessionInfo())), file.path(out, "r_session.txt"))
cat(sprintf("\nStatistics written to %s\n", out))
