# DASHI game engine / RTX consumer boundary (2026-12-08)

DASHI / Johl Brown programme. dashiRTX's existing master is an experimental Python rendering research repository, not an existing native game engine. Do not add game-rule semantics here. The native owner is SLR; Agda owns proofs. This file is the consumer roadmap.

## Reuse existing implementations
- `quadtree_ultrametric_renderer.py`: QNode, subdivide, gather_leaves, node_stats; use a spatial hierarchy for display/refresh demand, not a claim that its blocks are sufficient for chess.
- `pda_mdl_light_transport_test_fixed.py`: reproject, signed_frontier, importance_map, persistent h; transport existing observer data, distinguish additions/removals, request refresh on dependency intersections.
- `metric_lyapunov_quadtree_demo.py`: compute_metric, loss_and_grad_u, lyapunov_metric_train; prioritise work by error/importance/cost. Learned masks never certify omission of rule checks. The metric regularizer's derivative is not included in the prototype gradient; do not import a convergence claim from it.
- `benchmark_report.py`: compare sparse/dense execution including hierarchy construction and refresh overhead, not just kernel time.

## Native receiver contract
A versioned native frame supplies state identity, parent identity, observer identity, changed coordinates, dependency masks, exact/heuristic status, acquisition cost and current payloads. A consumer may retain a payload only when its complete declared dependency projection is unchanged and its producer certifies adequacy for that query. Nonlocal rays, pins, check, castling, repetition, row/column/box constraints, and rule metadata are not spatially local by default. A missed update must invalidate; budget exhaustion remains unresolved.

Chess, Sudoku, Go and rendering can share scheduling and observation transport, not rules. Chess search interval bounds are relative to a declared horizon/value semantics; MDL priority is not a minimax bound. Go requires its own ko/scoring rule identity. Spectral board operators require nonperiodic boundary treatment.

## Gates
1. Agda source proof + exact-head kernel receipt (open).
2. SLR native dependency-indexed replay and bounded minimax core (source work in sibling branch; native execution open).
3. Actual chess adapter: legal moves, perft, full history and adjudication; Sudoku: propagation and exhaustive uniqueness; Go: rules and ko (open).
4. Native stable frame ABI, full-vs-incremental equality and stale-frame refusal (open).
5. RTX native client and interactive visualization, no parallel Python semantics (open).
6. Dense/sparse matched workloads, wall time, memory, invalidation cost, equal output and visual error budgets (open).
7. Stockfish reference, game strength and independent controls (open).

Branches: `research/dashi-game-kernel-20261208` in [SLR](https://github.com/chboishabba/slr/tree/research/dashi-game-kernel-20261208) and [dashi_agda](https://github.com/chboishabba/dashi_agda/tree/research/dashi-game-kernel-20261208). No GPU run, performance claim or kernel certification from this document.


## Go consumer (2026-12-08)
Use SLR #89's Go module as sole rules/state producer. Renderer must support nonperiodic 2–19 board widths, black/white/empty, captured-stone delta and changed support, and distinguish exact liberties/area scoring from heuristic influence. Existing 8x8 mask is not a 19x19 ABI; extend via clipped/padded spatial cells with true board extent, never toroidal wrap. Same board/turn may have different legal moves due to superko: invalidate legal-move layer on history change even if geometry agrees. Reuse formal observer/pointwise reopening in Agda #1584. No renderer implementation or frame acceptance yet.
