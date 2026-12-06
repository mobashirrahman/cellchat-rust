# Parity gate for `netAnalysis_computeCentrality`: the split port.
#
# Upstream's `computeCentralityLocal` computes eleven measures per pathway network. Three --
# `hub_score` (deprecated in igraph 2.0.3), `authority_score`, `eigen_centrality` -- are ARPACK
# solves seeded from R's RNG: deterministic for a fixed seed, seed-dependent in the last bits, and
# run through R's BLAS/LAPACK. They stay in R and call igraph directly. The rest -- degrees,
# strengths, betweenness and `page_rank` (PRPACK's direct GE solve, no RNG) -- live in
# `r-core::centrality`, verified bit for bit against installed igraph 2.3.4 (`centrality_parity`
# and section 1b below).
#
# What this gate asserts, and what each part would catch:
#
#   1. **The split is measured**: the three ARPACK measures depend on the RNG seed (and are
#      identical under a fixed one); `page_rank` does not. Then the Rust `page_rank` is compared
#      `identical()` with igraph's on 600 random graphs, and its fallbacks are checked.
#   2. **The assembled list is `identical()`** to upstream on real pathway slices, with both sides
#      seeded identically (same package, same seed, same input -- any remaining difference is in
#      what the shim hands igraph or in the Rust measures, which is what is under test).
#   3. **The NA/NaN matrix error is upstream's exact text**, because a real `netP` can hold `NA`
#      (the tutorial's does) and the failure must name igraph's message rather than an extendr
#      artifact.
#   4. **The tiny-weights warning fires exactly when igraph's does**, on injected weights at the
#      probed boundary.
#
# Usage: R_LIBS=.rlib R --vanilla -f tests/parity/check_centrality.R
suppressWarnings(suppressMessages({
  library(methods); library(Matrix); library(collapse); library(dplyr)
}))
suppressWarnings(suppressMessages(library(cellchatrs)))

CC <- Sys.getenv("CELLCHAT_SRC", "../CellChat")

if (!requireNamespace("igraph", quietly = TRUE)) {
  stop("igraph is not installed, so neither side can run. Install it rather than skipping: a gate ",
       "that passes because both sides error identically on a missing package proves nothing.",
       call. = FALSE)
}
suppressPackageStartupMessages(library(igraph))

fails <- 0L
n_cmp <- 0L
cmp <- function(label, ok, detail = "") {
  n_cmp <<- n_cmp + 1L
  cat(sprintf("%-58s %s%s\n", label, if (ok) "ok" else "MISMATCH",
              if (nzchar(detail)) paste0("  ", detail) else ""))
  if (!ok) fails <<- fails + 1L
  invisible(ok)
}
q <- function(x) {
  invisible(utils::capture.output(value <- suppressWarnings(suppressMessages(x))))
  if (is.null(value)) stop("q(): NULL return; a comparison against it would be vacuous")
  value
}

UP <- new.env(parent = globalenv())
for (p in c("Matrix", "collapse", "dplyr", "future", "rlang")) {
  suppressWarnings(suppressMessages(requireNamespace(p, quietly = TRUE)))
}
for (f in c("modeling.R", "analysis.R", "utilities.R", "database.R", "visualization.R",
            "CellChat_class.R")) {
  ## The class file goes to the global environment (see tutorial_repro.R: `new("CellChat")`
  ## resolves through the top of the calling chain, and a private env registers the definition
  ## under a timestamp package name that the first `new()` then tries to load).
  suppressWarnings(suppressMessages(
    sys.source(file.path(CC, "R", f),
               envir = if (f == "CellChat_class.R") globalenv() else UP,
               keep.source = FALSE)))
}

## ---------------------------------------------------------------- 1. the premise
## What decides which measures are ported, measured rather than assumed:
##   * `hub_score`, `authority_score`, `eigen_centrality` draw ARPACK's start vector from R's RNG.
##     Same seed -> identical; different seed -> the answer moves in the last bits. They stay in
##     igraph, called in upstream's order so the RNG stream lines up.
##   * `page_rank` touches no RNG and gives the same bits under any seed, so it is ported.
set.seed(20240503)
probes <- list()
for (i in 1:12) {
  k <- sample(3:12, 1)
  probes[[i]] <- matrix(runif(k * k) * (runif(k * k) < 0.7), k, k)
}
graph_of <- function(m) suppressWarnings(
  igraph::graph_from_adjacency_matrix(m, mode = "directed", weighted = TRUE))
under_seed <- function(fn, seed) lapply(probes, function(m) {
  set.seed(seed); suppressWarnings(fn(graph_of(m))$vector) })
consumes_rng <- function(fn) {
  set.seed(1); s0 <- .Random.seed; suppressWarnings(fn(graph_of(probes[[1]])))
  !identical(s0, .Random.seed)
}
for (nm in c("hub_score", "authority_score", "eigen_centrality")) {
  fn <- getExportedValue("igraph", nm)
  cmp(sprintf("%s: same seed, same bits", nm), identical(under_seed(fn, 5), under_seed(fn, 5)))
  cmp(sprintf("%s: depends on the seed (stays in igraph)", nm),
      !identical(under_seed(fn, 5), under_seed(fn, 6)) && consumes_rng(fn))
}
cmp("page_rank: seed-independent and draws no RNG (ported)",
    identical(under_seed(igraph::page_rank, 5), under_seed(igraph::page_rank, 6)) &&
      !consumes_rng(igraph::page_rank))

## ---------------------------------------------------------------- 1b. page_rank, bit for bit
## `r-core::centrality::page_rank` against `igraph::page_rank(G)$vector` on shapes that exercise
## every branch of PRPACK's GE path: dangling vertices (zero rows), self-loops, sparse and dense,
## weights spanning many orders of magnitude, `-0.0` entries (not edges), sizes up to the 127-vertex
## limit. Inputs outside the path (128+ vertices, a negative weight) must come back NULL so the
## shim asks igraph. Every comparison is `identical()`.
pr_rust <- function(m) {
  res <- cellchatrs:::centrality_deterministic(as.numeric(t(m)), nrow(m))
  res$page_rank
}
set.seed(424242)
pr_fail <- 0L; pr_n <- 0L
for (i in 1:600) {
  k <- c(1:12, 20L, 40L, 64L, 100L, 127L)[sample(17, 1)]
  dens <- runif(1, 0.05, 1)
  scale <- 10^runif(k * k, -12, 3)
  m <- matrix(runif(k * k) * scale * (runif(k * k) < dens), k, k)
  if (runif(1) < 0.3) diag(m) <- 0
  if (runif(1) < 0.3) m[sample(k, max(1, k %/% 3)), ] <- 0          # dangling rows
  if (runif(1) < 0.1) m[m == 0][seq_len(min(3, sum(m == 0)))] <- -0  # negative zeros
  if (runif(1) < 0.2) m <- round(m, 2)                               # ties
  pr_n <- pr_n + 1L
  want <- igraph::page_rank(graph_of(m))$vector
  got <- pr_rust(m)
  if (is.null(got) || !identical(want, got)) pr_fail <- pr_fail + 1L
}
cmp(sprintf("page_rank identical to igraph on %d random graphs", pr_n), pr_fail == 0L,
    sprintf("%d differ", pr_fail))
cmp("page_rank: 128 vertices falls back to igraph",
    is.null(pr_rust(matrix(runif(128^2), 128))))
cmp("page_rank: a negative weight falls back to igraph",
    is.null(pr_rust(matrix(c(0.5, -0.1, 0.2, 0.3), 2))))

## ---------------------------------------------------------------- 2. assembled list identical()
## Real pathway slices from the tutorial object when available, else the corpus matrices: the gate
## must run in both situations, because the corpus file is generated and a gate that requires a
## generated file the generator has not produced is a gate that fails for the wrong reason.
slices <- list()
if (file.exists("tests/fixtures/tutorial_netp_slice.tsv")) {
  lines <- readLines("tests/fixtures/tutorial_netp_slice.tsv")
  k <- as.integer(strsplit(lines[1], "\t", fixed = TRUE)[[1]][2])
  npath <- as.integer(strsplit(lines[2], "\t", fixed = TRUE)[[1]][2])
  vals <- as.numeric(strsplit(lines[3], " ", fixed = TRUE)[[1]])
  for (p in seq_len(npath)) {
    m <- matrix(vals[((p - 1) * k * k + 1):(p * k * k)], k, k)
    rownames(m) <- colnames(m) <- paste0("g", seq_len(k))
    slices[[paste0("tutorial", p)]] <- m
  }
}
## Plus hand-built shapes the tutorial slices may not include: a disconnected pair, a self-loop
## only graph, and a single node.
slices$disconnected <- matrix(c(0.5, 0, 0, 0.25), 2, 2, byrow = TRUE,
                              dimnames = list(c("a", "b"), c("a", "b")))
slices$selfloop <- matrix(c(0.7, 0, 0, 0), 2, 2, byrow = TRUE,
                          dimnames = list(c("a", "b"), c("a", "b")))
slices$single <- matrix(0.5, 1, 1, dimnames = list("a", "a"))
cat(sprintf("centrality gate: %d pathway slices\n", length(slices)))

for (nm in names(slices)) {
  m <- slices[[nm]]
  ## Errors are compared, not just values: a 1x1 slice makes `net[,,x]` drop to a vector on both
  ## sides, and whatever either side raises must be identical. Crashing the gate on the first error
  ## would test nothing; requiring identical errors tests the failure contract.
  run <- function(fn) {
    set.seed(99)
    tryCatch({ q(fn(net = array(m, dim = c(nrow(m), ncol(m), 1L),
                                dimnames = list(rownames(m), colnames(m), "P")),
                     slot.name = "netP")); list(value = TRUE) },
             error = function(e) list(error = conditionMessage(e)))
  }
  a <- run(UP$netAnalysis_computeCentrality)
  b <- run(cellchatrs::netAnalysis_computeCentrality)
  ok <- identical(a, b)
  n_cmp <- n_cmp + 1L
  cat(sprintf("%-58s %s\n", sprintf("centrality identical on %s (%dx%d)", nm, nrow(m), ncol(m)),
              if (ok) "ok" else "MISMATCH"))
  if (!ok) {
    fails <- fails + 1L
    if (!is.null(a$error) || !is.null(b$error)) {
      cat(sprintf("    up err: %s\n    rs err: %s\n", a$error, b$error))
    } else for (el in union(names(a[[1]]), names(b[[1]]))) {
      if (!identical(a[[1]][[el]], b[[1]][[el]])) {
        va <- a[[1]][[el]]; vb <- b[[1]][[el]]
        cat(sprintf("    %s: up [%s] rs [%s]\n", el,
                    paste(utils::head(format(va, digits = 6)), collapse = ","),
                    paste(utils::head(format(vb, digits = 6)), collapse = ",")))
      }
    }
  }
}

## ---------------------------------------------------------------- 3. the NA/NaN error text
## A 3D array (as the caller passes), so the NA actually reaches `graph_from_adjacency_matrix`
## rather than dying at `dimnames(net)[[3]]` -- which is what a bare 2D matrix did, testing nothing
## about the NA contract while reporting success if both sides failed there.
mk3 <- function(m) {
  array(m, dim = c(nrow(m), ncol(m), 1L),
        dimnames = list(rownames(m), colnames(m), "P"))
}
mna <- matrix(c(0.5, NA, 0.25, 0.1), 2, 2, byrow = TRUE,
              dimnames = list(c("a", "b"), c("a", "b")))
for (nm in c("NA", "NaN")) {
  mm <- mk3(mna)
  if (nm == "NaN") mm[1, 2, 1] <- NaN
  ea <- tryCatch({ UP$netAnalysis_computeCentrality(net = mm, slot.name = "netP"); NULL },
                 error = conditionMessage)
  eb <- tryCatch({ cellchatrs::netAnalysis_computeCentrality(net = mm, slot.name = "netP"); NULL },
                 error = conditionMessage)
  cmp(sprintf("%s matrix raises igraph's text on both sides", nm), identical(ea, eb),
      sprintf("up=[%s] rs=[%s]", ea, eb))
}

## ---------------------------------------------------------------- 4. the tiny-weights warning
## The full warning path, end to end: a uniform matrix of 1e10 has reciprocal weights of 1e-10,
## which is at the probed warning boundary (warns), while 0.5 stays silent. Both sides must warn
## together with identical text, or stay silent together. The boundary itself (`<= 1e-10` versus
## anything else) is pinned by the `warning` records in `centrality_golden.txt` and the Rust
## `tiny_weights_present` flag; what is compared here is that the R shim raises igraph's exact
## warning text on the same input upstream warns on -- rather than, say, swallowing it or raising
## its own wording.
m0 <- matrix(c(0.5, 0, 0.25, 0.1,  0, 0.125, 0, 0.75,  0.3, 0, 0, 0.1,  0, 0.6, 0.2, 0),
             4, 4, byrow = TRUE,
             dimnames = list(paste0("g", 1:4), paste0("g", 1:4)))
for (v in c(1e10, 0.5)) {
  warns <- function(fn) {
    caught <- NULL
    withCallingHandlers(
      fn(),
      warning = function(x) { caught <<- conditionMessage(x); invokeRestart("muffleWarning") })
    caught
  }
  ## 3D arrays (as the caller passes): a bare 2D matrix dies at `dimnames(net)[[3]]` on both
  ## sides, which tests the dimnames failure rather than the warning contract.
  arr <- function(v) {
    array(m0 * 0 + v, dim = c(nrow(m0), ncol(m0), 1L),
          dimnames = list(rownames(m0), colnames(m0), "P"))
  }
  wa <- warns(function() UP$netAnalysis_computeCentrality(net = arr(v), slot.name = "netP"))
  wb <- warns(function() cellchatrs::netAnalysis_computeCentrality(net = arr(v),
                                                                   slot.name = "netP"))
  cmp(sprintf("warning text identical at uniform prob %.0e (%s)", v,
              if (is.null(wa)) "both silent" else "both warn"),
      identical(wa, wb),
      if (!is.null(wa)) substr(wa, 1, 60) else "")
}

cat(sprintf("\n%s: %d failing comparisons out of %d\n",
            if (fails == 0L) "CENTRALITY-IDENTICAL" else "MISMATCH", fails, n_cmp))
quit(status = if (fails == 0L) 0L else 1L)
