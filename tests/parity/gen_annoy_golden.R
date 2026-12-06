#!/usr/bin/env Rscript
## Golden corpus for `r-core::annoy`: BiocNeighbors' own `queryKNN` and `findKNN` with
## `BNPARAM = AnnoyParam()`, which is exactly what upstream `computeRegionDistance` calls.
##
## Annoy is approximate, but in the BiocNeighbors that CellChat runs against (1.20.x, Bioconductor
## 3.18) it is deterministic: the projections come from a Kiss64 generator with a compiled-in
## seed and the build is single-threaded. So the approximate answer is a fixed function of the
## input, and this corpus records that function's output for the Rust port to reproduce bit for
## bit. The generator checks the determinism claim itself before writing anything: every search is
## run twice and the two answers must be identical, so a BiocNeighbors that stops being
## deterministic fails here rather than producing a corpus that pins one random draw.
##
## Point sets are chosen to break a random-projection tree rather than to exercise one: exact
## duplicates (zero margins, so the coin-flip side), a regular lattice (every distance tied), a
## collinear run, one-dimensional data, every point identical (the random-side fallback), and the
## degenerate sizes where Annoy's `load` rediscovers a different number of roots than were built
## (one item; fewer items than fit in a leaf). Plus realistic spatial layouts at CellChat's sizes.
##
## Coordinates are written with 17 significant digits, which round-trips a double exactly, and
## RNG use is confined to generating the inputs, which are then written out in full.
##
## Usage: Rscript tests/parity/gen_annoy_golden.R [out]   (default tests/fixtures/annoy_golden.txt)
suppressWarnings(suppressMessages(library(BiocNeighbors)))

args <- commandArgs(trailingOnly = TRUE)
out_path <- if (length(args) >= 1L) args[[1]] else "tests/fixtures/annoy_golden.txt"

num <- function(v) paste(trimws(formatC(as.numeric(v), digits = 17, format = "g")), collapse = "\t")
int <- function(v) paste(as.integer(v), collapse = "\t")

lines <- character()
emit <- function(...) lines[[length(lines) + 1L]] <<- paste(..., sep = "\t")

twice <- function(f) {
  a <- f(); b <- f()
  if (!identical(a, b)) stop("BiocNeighbors Annoy is not deterministic on this input")
  a
}

add_case <- function(name, X, Q = NULL, query_k = c(1L, 5L), find_k = c(1L, 3L, 6L)) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  n <- nrow(X); d <- ncol(X)
  emit("CASE", name, n, d)
  emit("X", num(t(X)))
  if (is.null(Q)) Q <- X
  Q <- as.matrix(Q); storage.mode(Q) <- "double"
  for (k in query_k) {
    kk <- min(k, n)              # `.refine_k(query = TRUE)` caps at nrow(X), with a warning
    r <- twice(function() suppressWarnings(
      queryKNN(X, Q, k = k, BNPARAM = AnnoyParam(), get.index = TRUE, get.distance = TRUE)))
    emit("QUERY", kk, nrow(Q))
    emit("Q", num(t(Q)))
    emit("I", int(t(r$index)))
    emit("D", num(t(r$distance)))
  }
  for (k in find_k) {
    kk <- min(k, n - 1L)         # `.refine_k(query = FALSE)` caps at nrow(X) - 1
    if (kk < 1L) next            # upstream errors here ("'k' must be positive")
    r <- twice(function() suppressWarnings(
      findKNN(X, k = k, BNPARAM = AnnoyParam(), get.index = TRUE, get.distance = TRUE)))
    emit("FIND", kk)
    emit("I", int(t(r$index)))
    emit("D", num(t(r$distance)))
  }
  emit("END")
}

set.seed(20261205)

## ---- degenerate sizes: the `load` root scan finds 100, 99, or 50 roots depending on n vs K = d + 2
add_case("one_item", matrix(c(1.5, -2.25), 1), Q = rbind(c(0, 0), c(1.5, -2.25), c(10, 10)))
for (n in 2:5) add_case(sprintf("small_n%d_d2", n), matrix(rnorm(2 * n), n),
                         Q = matrix(rnorm(2 * 7), 7))
add_case("small_n3_d1", matrix(c(0.5, -1, 3), 3), Q = matrix(c(0, 2, -5, 0.5), 4))
add_case("n4_d2_is_K", matrix(c(0, 1, 0, 1, 0, 0, 1, 1), 4), Q = matrix(runif(10), 5))
add_case("n5_d2_K_plus_1", matrix(c(0, 1, 0, 1, 0.5, 0, 0, 1, 1, 0.5), 5), Q = matrix(runif(10), 5))

## ---- ties and zero margins
add_case("all_identical", matrix(rep(c(3, 4), each = 40), 40), Q = rbind(c(3, 4), c(0, 0)))
add_case("duplicate_pairs", {x <- matrix(rnorm(60), 30); rbind(x, x)})
add_case("lattice_10x10", as.matrix(expand.grid(0:9, 0:9)),
         Q = rbind(as.matrix(expand.grid(0:9, 0:9))[1:20, ] + 0.5, c(4.5, 4.5)))
add_case("collinear", cbind(seq(0, 10, length.out = 60), 0), Q = cbind(runif(15, -1, 11), runif(15)))
add_case("one_dim", matrix(sort(runif(80)), 80), Q = matrix(runif(20), 20))
add_case("integer_grid_visium", {
  g <- as.matrix(expand.grid(seq(0, 2000, by = 100), seq(0, 1700, by = 87)))
  g[sample(nrow(g), 250), ]
}, Q = as.matrix(expand.grid(seq(30, 1900, by = 211), seq(10, 1600, by = 199))))

## ---- realistic layouts at the sizes computeRegionDistance sees
add_case("uniform_200_d2", matrix(runif(400, 0, 1000), 200), Q = matrix(runif(300, 0, 1000), 150))
add_case("clusters_600_d2", {
  ctr <- matrix(runif(12, 0, 5000), 6)
  ctr[rep(1:6, each = 100), ] + matrix(rnorm(1200, sd = 150), 600)
}, Q = matrix(runif(400, 0, 5000), 200), find_k = c(1L, 6L, 10L))
add_case("uniform_3000_d2", matrix(runif(6000, 0, 10000), 3000), Q = matrix(runif(1000, 0, 10000), 500),
         query_k = 1L, find_k = c(6L))
add_case("gauss_300_d3", matrix(rnorm(900), 300), Q = matrix(rnorm(150), 50))
add_case("gauss_150_d7", matrix(rnorm(1050), 150), Q = matrix(rnorm(140), 20))
add_case("tiny_scale", matrix(runif(200) * 1e-30, 100), Q = matrix(runif(20) * 1e-30, 10))
add_case("huge_scale", matrix(runif(200) * 1e30, 100), Q = matrix(runif(20) * 1e30, 10))
add_case("float_rounding", matrix(1 + runif(200) * 1e-7, 100), Q = matrix(1 + runif(20) * 1e-7, 10))

writeLines(c(sprintf("# BiocNeighbors %s, R %s. Generated by tests/parity/gen_annoy_golden.R.",
                     as.character(packageVersion("BiocNeighbors")), getRversion()),
             lines), out_path)
cat("wrote", out_path, "with", sum(startsWith(lines, "CASE")), "cases\n")
