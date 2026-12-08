# ROADMAP

## Current State (Implemented)
- Metric‑regularized MDL loss, ternary carrier penalty, and contraction‑aware options in `pda_mdl_light_transport_test.py`.
- Two‑stage diffusion → projection training mode.
- Kernel‑operator learning stub (K‑based model).
- Quadtree ultrametric renderer with vectorized + numba paths.
- Bounce‑cost modeling to simulate multi‑bounce kernel expense.
- Benchmarks: sparsity sweeps, size sweeps (up to 2048), and quality quantiles (q25/q50/q75/q99).
- Optional refinement loop for quadtree quality and an error‑boost refinement loop in training (`--refine_training`).

## Near‑Term (Next 1–2 Iterations)
- Add quality‑targeted refinement (stop when q99 ≤ target or leaves ≥ min).
- Make multi‑frame training TV/metric loss well‑defined (batched or per‑frame aggregation).
- Integrate refinement into the rendering/training loop (render → error → refine → retrain).
- Improve sparsity controls to avoid leaf collapse while preserving speed.

## Longer‑Term
- GPU kernel for block traversal + rendering.
- Operator learning integrated into the main pipeline (K(x, view) as primary invariant).
- Metric‑aware contraction diagnostics in training visualizations.

## Native P0 ownership and continuation
The original experiments above remain the historical research baseline. The controlling native geometry-first roadmap is [RTX_P0_ROADMAP.md](RTX_P0_ROADMAP.md). All native renderer and GPU work belongs in dashiRTX (`native/`), not SLR; proof ownership remains in dashi_agda. The standalone Rust crate and acceptance examples are source-written, not GPU-qualified.

The active P0 now includes retained world-space K and causal signed residual charts, not only geometry. See [native/TRANSPORT_PROOF.md](native/TRANSPORT_PROOF.md) and the updated controlling roadmap for the concrete finite-model implementation and remaining physical/GPU cuts.

## Superseding research direction
Geometry-derived transport representation is the controlling P0, not diffuse-site expansion. See [PRIOR_ART.md](PRIOR_ART.md) and [RTX_P0_ROADMAP.md](RTX_P0_ROADMAP.md) for attributed sources, executed finite controls and remaining obligations.
