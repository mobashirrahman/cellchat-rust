#!/usr/bin/env Rscript
## `computeRegionDistance` against pinned upstream, `identical()` on the whole result.
##
## Upstream calls `BiocNeighbors::queryKNN`/`findKNN` with `AnnoyParam()`; the port answers the
## same searches from `r-core::annoy`. Annoy is approximate but deterministic in the BiocNeighbors
## CellChat runs on, so upstream is a real oracle and the comparison is `identical()`, not a
## tolerance.
##
## Every configuration is classified before it is compared, because a pass-through compared with
## upstream is upstream compared with itself and passes vacuously:
##
##   * `rust`     -- `.cellchatrs_region_decline()` accepted it; the result must be identical and
##                   no "answered from upstream" warning may be raised.
##   * `declined` -- the shim hands it to upstream with a warning. Counted, and required to be a
##                   small minority, but not credited as evidence.
##   * `error`    -- upstream raises; the port must raise the same message.
##
## The grid varies every argument the function has, over layouts built to stress the Annoy path:
## duplicate coordinates (zero margins), a Visium-like lattice (tied distances), clustered and
## uniform clouds, a declared-but-absent group level, one to three samples.
##
## Usage: Rscript tests/parity/check_region_annoy.R [n_configs]   (default 400)
suppressWarnings(suppressMessages(library(cellchatrs)))

args <- commandArgs(trailingOnly = TRUE)
n_cfg <- if (length(args) >= 1L) as.integer(args[[1]]) else 400L

up <- cellchatrs::cellchatrs_upstream_computeRegionDistance
port <- cellchatrs::computeRegionDistance
decline <- get(".cellchatrs_region_decline", envir = asNamespace("cellchatrs"))

layout <- function(kind, n) {
  switch(kind,
    uniform = matrix(runif(2 * n, 0, 3000), n),
    clustered = {
      ctr <- matrix(runif(10, 0, 4000), 5)
      ctr[sample(5, n, TRUE), ] + matrix(rnorm(2 * n, sd = 120), n)
    },
    visium = {
      g <- as.matrix(expand.grid(seq(0, 100 * 60, by = 100), seq(0, 87 * 60, by = 87)))
      g[sample(nrow(g), n), ]
    },
    duplicates = {
      base <- matrix(round(runif(n, 0, 1500)), ceiling(n / 2))
      base[sample(nrow(base), n, TRUE), ]
    })
}

one_config <- function(seed) {
  set.seed(seed)
  n <- sample(c(20L, 60L, 150L, 400L, 900L), 1)
  kind <- sample(c("uniform", "clustered", "visium", "duplicates"), 1)
  coords <- layout(kind, n)
  storage.mode(coords) <- "double"
  ng <- sample(1:7, 1)
  lv <- paste0("G", seq_len(ng))
  ## A declared level with no cells, in a random position: upstream's `level.use` compaction.
  levs <- if (runif(1) < 0.3) c(lv, "Gabsent") else lv
  group <- factor(sample(lv, n, TRUE), levels = sample(levs))
  ns <- sample(1:3, 1)
  samples <- factor(sample(paste0("S", seq_len(ns)), n, TRUE))
  pick <- function(...) { o <- list(...); o[[sample(length(o), 1)]] }
  list(
    coordinates = coords,
    meta = data.frame(group = group, samples = samples),
    interaction.range = pick(NULL, 250, 800, 5000),
    ratio = pick(NULL, 1, 0.5, runif(ns, 0.2, 2)),
    tol = pick(NULL, 0, 32.5, runif(ns, 0, 50)),
    k.min = pick(0, 1, 3, 10),
    contact.dependent = pick(TRUE, FALSE),
    contact.range = pick(NULL, 100, 300),
    contact.knn.k = pick(NULL, NULL, 1, 4, 8),
    do.symmetric = pick(TRUE, FALSE)
  )
}

run <- function(f, a) {
  w <- character()
  v <- withCallingHandlers(
    tryCatch(do.call(f, a), error = function(e) structure(list(msg = conditionMessage(e)), class = "err")),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  list(value = v, warnings = w)
}

tally <- c(rust = 0L, declined = 0L, error = 0L)
bad <- character()
for (i in seq_len(n_cfg)) {
  a <- one_config(1000L + i)
  u <- run(up, a)
  p <- run(port, a)
  if (inherits(u$value, "err")) {
    tally[["error"]] <- tally[["error"]] + 1L
    if (!inherits(p$value, "err") || !identical(u$value$msg, p$value$msg))
      bad <- c(bad, sprintf("config %d: upstream raised '%s', port did not match", i, u$value$msg))
    next
  }
  why <- do.call(decline, unname(a[c("coordinates", "meta", "interaction.range", "ratio", "tol",
                                     "k.min", "contact.dependent", "contact.range",
                                     "contact.knn.k", "do.symmetric")]))
  if (!is.null(why)) {
    tally[["declined"]] <- tally[["declined"]] + 1L
    if (!any(grepl("answered from upstream", p$warnings, fixed = TRUE)))
      bad <- c(bad, sprintf("config %d: declined (%s) without a warning", i, why))
    next
  }
  tally[["rust"]] <- tally[["rust"]] + 1L
  if (any(grepl("answered from upstream", p$warnings, fixed = TRUE)))
    bad <- c(bad, sprintf("config %d: accepted but answered from upstream", i))
  if (!identical(u$value, p$value)) {
    du <- u$value$d.spatial; dp <- p$value$d.spatial
    bad <- c(bad, sprintf("config %d: not identical (d.spatial differs in %d entries, adj.contact in %d)",
                          i, sum(!(is.na(du) & is.na(dp)) & (is.na(du) != is.na(dp) | du != dp), na.rm = TRUE),
                          sum(u$value$adj.contact != p$value$adj.contact)))
  }
}

cat(sprintf("computeRegionDistance vs upstream: %d configs -- %d through Rust, %d declined, %d upstream errors\n",
            n_cfg, tally[["rust"]], tally[["declined"]], tally[["error"]]))
## The verdict line `scripts/parity_report.py` parses. Declined configurations are not counted as
## comparisons: they compare upstream with itself.
if (tally[["rust"]] < 0.8 * (n_cfg - tally[["error"]]))
  bad <- c(bad, sprintf("only %d of %d non-error configs reached the Rust path", tally[["rust"]],
                        n_cfg - tally[["error"]]))
n_compared <- tally[["rust"]] + tally[["error"]]
cat(sprintf("REGION: %d failing comparisons out of %d\n", length(bad), n_compared))
if (length(bad)) {
  cat(bad, sep = "\n")
  quit(status = 1L)
}
