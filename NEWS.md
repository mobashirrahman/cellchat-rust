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
- `parity.json` separates compatibility quantities from alternative-algorithm checks: 148
  quantities, all 148 at a passing rung, plus 12 checks of the exact spatial path.
  `package.independent_dropin` needs the original installed beside this package; the
  committed ledger was generated with it, and a run without it records that one as untested.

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
