# cellchatrs 0.2.0

Not yet tagged; changes since `v0.1.0`.

- The package no longer needs the original CellChat. It bundles the pinned upstream source
  and databases, defines the `CellChat` class itself, and installs beside the original
  without touching it. Load it with `library(cellchatrs)`.
- For a few days the development version was itself named `CellChat` (version 2.2.0). That
  was reverted: installing it replaced the authors' package in a shared library.
- S4 objects are stamped with the package that defined their class, so objects made here
  say `cellchatrs` where the original's say `CellChat`; every slot is identical. New
  `cellchatrs_adopt()` rewrites that one attribute, in either direction, for objects that
  cross between the two packages.
- `CellChatDB.human`, `CellChatDB.mouse`, `CellChatDB.zebrafish`, `PPI.human` and
  `PPI.mouse` are exported and bound on load to the bundled upstream copies, read on first
  use, so bare names work in every install route as they do under upstream's `LazyData`.
  `data(CellChatDB.human)` warns in a built install, which has no `data/` directory.
- `computeRegionDistance` is Rust-backed and `identical()` to upstream. The Annoy index that
  `BiocNeighbors::queryKNN`/`findKNN(BNPARAM = AnnoyParam())` builds is reproduced bit for bit
  in `r-core::annoy` (Kiss64 projections, `f32` storage, the load-time root rescan, the search
  heap's tie order). Annoy proved deterministic in the BiocNeighbors CellChat runs on, so
  upstream is a real oracle: a 22-case corpus from BiocNeighbors itself, 400 randomized
  configurations against pinned upstream, and the spatial `computeCommunProb` on the authors'
  visium data, whose `net` was previously off in 1,682 of 8,576 `Prob` entries, now `identical()`.
  The exact k-d tree remains as `cellchatrs_computeRegionDistance_exact`.
- `page_rank` centrality is Rust-backed: PRPACK's Gaussian-elimination solve reproduced bit for bit
  (72 corpus cases, 600 random graphs `identical()` to igraph 2.3.4), used with igraph 2.3.x and
  handed to igraph otherwise. The 0.1.0 note below was wrong about why: the centrality solvers do not
  vary run to run on their own. `hub`, `authority` and `eigen` depend on R's RNG state (identical
  under a fixed seed) and on R's BLAS, so they still call igraph; `page_rank` uses neither.
- Fixed in the spatial path, all found by that differential gate: `ratio[k]`/`tol[k]` past the
  end are `NA` as in R, not recycled; a `NULL` `interaction.range` selects nothing rather than
  everything; a `NULL` `tol` with a non-`NULL` `ratio` no longer panics; `contact.knn.k` builds
  neighbour lists only when `contact.dependent` is `TRUE`; and with `do.symmetric = FALSE` the
  returned `adj.contact` and `d.spatial` are no longer transposed (this also affected
  `cellchatrs_computeRegionDistance_exact`).
- `parity.json` separates compatibility quantities from alternative-algorithm checks: 150
  quantities, all 150 at a passing rung, plus 12 checks of the exact spatial path.
  `package.independent_dropin` was rerun after the spatial change against the original installed
  beside this package: 25 byte comparisons and 109 public signatures match.

# cellchatrs 0.1.0

First public release: a drop-in, output-identical accelerator for CellChat inference.

## What it is

- `computeCommunProb()` and the surrounding numerics reimplemented in Rust (`r-core`,
  zero R dependency), exposed through an R package that overrides the matching CellChat
  functions. Existing CellChat code runs unchanged.
- Verified by 160 machine-checkable parity quantities (`parity.json`): `identical()` on
  whole S4 objects across a 200-configuration matrix, an installed-shim differential gate,
  metamorphic and fuzz suites, an independent-RNG stream, a full tutorial reproduction,
  and a standalone CLI checked against upstream.
- Measured speedups at the tutorial default `nboot = 100` on the pinned host (8c/16t AMD
  Zen 2, taskset-pinned, five timed repeats after a discarded warm-up, medians with
  bootstrap CIs, each run recording the host's per-core busy fractions): kernel 42.1x
  (human skin, 7,563 cells) and 26.1x (mouse wound, 21,557 cells); full pipeline 16.7x and
  9.7x with stated Amdahl limits of 24.8x and 13.3x.

## Corrections the evidence forced

- Upstream's approximate spatial neighbour search (Annoy) carries a reproducible bias:
  42/64 inter-group distances differ (2.8% max), moving 19.6% of `Prob` entries (1.0% of
  peak) on the authors' visium data. The port uses an exact k-d tree.
- `Prob` scores are unbounded above (observed max 2025.1); they are scores, not
  probabilities, and the port reproduces them unclamped.
- Four centrality measures (`hub`, `authority`, `eigen`, `page_rank`) call igraph
  directly: they are iterative solvers whose output varies run to run. Degrees, strengths
  and betweenness are ported bit-exact.
- `identifyOverExpressedGenes(do.fast = TRUE)` delegates to presto (a normal
  approximation, not a faster Wilcoxon); both branches select the same features on
  fixtures.
- With the I/O floor measured in seconds, downsampling large datasets for runtime
  reasons is unnecessary.

## Scope limits (locked, see PLAN.md 14.1)

Visualization and the Shiny app stay upstream R code. Plotting functions are not
overridden; numeric slots feeding the plots are all verified.
