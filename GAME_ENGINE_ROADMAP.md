# DASHI game engine / RTX consumer boundary (2026-12-08)

DASHI / Johl Brown programme. dashiRTX is the sole native game implementation owner, alongside the existing rendering experiments. Native rules and search are Rust under `native/game` and `native/sudoku`; Python and shaders are consumers only. Agda owns formal proofs; dashiCORE retains its existing compute/device backend. SLR is not a game development or build dependency. All earlier SLR references below are historical provenance, not active ownership.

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
2. dashiRTX native dependency-indexed replay and bounded minimax core (source-written; native execution open).
3. Actual chess adapter: legal moves, perft, full history and adjudication; Sudoku: propagation and exhaustive uniqueness; Go: rules and ko (open).
4. Native stable frame ABI, full-vs-incremental equality and stale-frame refusal (open).
5. RTX native client and interactive visualization, no parallel Python semantics (open).
6. Dense/sparse matched workloads, wall time, memory, invalidation cost, equal output and visual error budgets (open).
7. Stockfish reference, game strength and independent controls (open).

Branches: `research/dashi-game-kernel-20261208` in [dashiRTX](https://github.com/chboishabba/dashiRTX/tree/research/dashi-game-kernel-20261208) and [dashi_agda](https://github.com/chboishabba/dashi_agda/tree/research/dashi-game-kernel-20261208). No GPU run, performance claim or kernel certification from this document.


## Go consumer (2026-12-08)
Use the migrated dashiRTX Go module as sole rules/state producer. Renderer must support nonperiodic 2–19 board widths, black/white/empty, captured-stone delta and changed support, and distinguish exact liberties/area scoring from heuristic influence. Existing 8x8 mask is not a 19x19 ABI; extend via clipped/padded spatial cells with true board extent, never toroidal wrap. Same board/turn may have different legal moves due to superko: invalidate legal-move layer on history change even if geometry agrees. Reuse formal observer/pointwise reopening in Agda #1584. No renderer implementation or frame acceptance yet.

## Native DGF1 consumer source now committed in SLR #89
SLR owns the codec, ordered receiver and native ASCII/quadtree display view. No duplicate rule semantics added to RTX. The frame is a full snapshot correctness baseline; sparse display update does NOT imply sparse transport or sublinear end-to-end cost.

DGF1 wire (LE):
- magic 4 bytes; stream ID 16; seq u64; parent-present u8; parent u64 (zero if absent); dirty squares u64; metadata-dirty u8.
- square payload 64 bytes, a1=0; 0 empty; 1..6 white PNBRQK; 7..12 black pnbrqk.
- side u8 (0 white,1 black), white castling u8 and black castling u8 (0 none,1 king,2 queen,3 both), effective legal EP target index+1 u8 (0 none).
- halfmove u32, fullmove u32, complete-history u8, claimed u8, outcome u8 (0 ongoing,1 white mate,2 black mate,3 stalemate,4 conservative dead material,5 fivefold,6 75-move,7 claimed).
- history count u32 followed by that many 68-byte position keys (square payload + four rule coordinates). Header exactly 129 bytes; total 129+68*n, 1<=n<=16384.
- Initial seq 0, no parent, all square bits set, metadata dirty. Later frames must match stream, immediate parent and next seq. Receiver recomputes exact square differences and metadata equality; invalid/stale frames rejected without replacing retained view. Metadata-only draw claims update status without redrawing squares. Unique stream identifier required; not authenticated.

Native reference consumer: `cargo run --release --manifest-path native/game/Cargo.toml -- view-frames < /tmp/game.dgf` (run from dashiRTX checkout). Source-written producer, decoder and dense/incremental comparator. Independently executed 4,096 mask and 4,160 spatial-refresh cases in finite Python model, not native execution. No native graphical renderer, GPU or performance receipt yet. Next: compile, frame interoperability, actual native texture/scene upload, observer-dependent nonlocal overlay invalidation and measured total cost including decoding/full snapshot traffic.


## Go retained geometry continuation
SLR #89 now has canonical D4 value keys with simultaneous history transform, exact-value shared memo and group cache invalidation by support+rim intersection with placement/capture dirty set. Renderer must distinguish oriented frame identity from canonical value identity; do not display memoized canonical orientation as original placement. A two-singleton-eye certificate is conditional and recheckable, not ownership; retain geometry only on admitted exact dependencies, retain legal-move layer only on history-aware identity. Full Go frame producer, regional solver, rendering and GPU acceptance remain open.


## Go regional fixed-point continuation
SLR #89 supplies oriented persistent DAG, incremental simultaneous history orbit keys, indexed group lookup, and conservative Benson-style initially empty-region pass-alive certificates. Visualize distinct vital regions (not point counts), original orientation, certificate-vs-heuristic layers, and unresolved omitted groups; never label omitted groups dead. Go frame ABI, regional dependency transport, actual rendering and GPU acceptance remain open. Native CLI exposes matched search comparator but no performance result yet.

## Compact transport and native nonlocal overlay continuation
SLR #89 now source-writes DGD1, AttackIndex, and resident chess Runtime. The same admitted board change refreshes display cells via binary quadtree and geometric attack overlays via reverse ray-prefix incidence. For sliders only the ray through the first occupied square is a dependency; changes beyond a retained blocker do not reopen that ray. Metadata remains a separate observer. Go and Sudoku use shared oriented acquisition DAG; game-specific display adapters still open.

DGD1: initial DGF1 checkpoint followed by compact successor(s). LE header: magic 4; stream 16; parent sequence u64; dirty square mask u64; side/castleW/castleB/ep 4 bytes; half/full u32; complete/claimed/outcome 3 bytes; history retained-prefix count u32; appended key count u32. Fixed 59 bytes. Payload: new square codes in ascending dirty-bit order, then appended 68-byte keys. Receiver reconstructs previous retained prefix + suffix and derives next sequence, validates bounds/metadata and rejects incorrect parent. Forward ordinary move 129 bytes, undo 61, metadata-only claim 59, given stated payload counts. Not authenticated; compact input cannot independently certify absent producer changes. SLR runtime checks reconstructed frame against full producer result; snapshot construction and copy costs remain. No native renderer/GPU execution yet.

Local model verification: 4,096 board transitions / 262,144 ray comparisons with independent geometry oracle, 4,096 structural delta round trips and wrong-parent refusals; no native Rust receipt. Next graphical weld: use validated native view payload and attack-target dirty mask for resident texture/scene update, not new Python game semantics; benchmark wall-time including wire/validation/dependency refresh/draw, compare dense output. SLR session and compact stream CLI are source-written acceptance paths.


## Go bounded residency and regional admission
Go native producer now retains exact compressed history trie roots and one-placement regional geometry certificates. Reuse capture overlays only with matching signed dependencies; global legal-action overlays still require current mover, terminal and receiving whole-board history admission. DAG optional logical node/edge caps may refuse expansion; an unresolved interval is not a dead region. Root compaction preserves reachable bounds but loses detached search roots. No byte/GPU budget, Go frame implementation or actual renderer acceptance yet.


## Go regional trajectory continuation
Historical SLR #89 supplied replayable RegionalLine geometry with per-step receiver history admission, hot-path bounded shared regional cache, and lazy search DAG payload accounting. Renderer may reuse per-step patches only with admitted predecessor, exact signed dependencies and global metadata checks; a recorded line is not a solved tactical branch family. Accounted payload excludes temporary allocations and allocator overhead; no hard byte/GPU limit claimed. Go oriented frame producer and native renderer/protocol remain open.

## Demand-first runtime residency continuation
SLR resident chess now uses lazy graph successors, logical node/edge capacity, exact-value retirement and explicit root/witness reopening, persistent chronology/count roots. DGF1/DGD1 wire and spatial/attack observer are unchanged. Search budget/residency refusal is not a renderer failure or game outcome; no synthetic terminal status. Existing exact board/metadata observer continues to publish admitted game transitions independent of unresolved search. Future native graphical overlay should expose search interval and stop reason separately from game metadata; account scene/texture, graph, shared history and transient acquisition bytes in one physical admission ledger. Independent finite graph and AVL models executed, no Rust/Agda or GPU receipt. Native graphical integration remains open.


## Go geometry scheduler and tactical witness continuation
SLR #89 now exposes integer nonperiodic heat influence as heuristic only, opt-in DAG ordering, and whole-board bounded first-capture proof replay (including all universal responses). Renderer should distinguish influence, acquired exact capture-within-horizon witness, unresolved and conservative pass-alive; no heuristic territory or unbounded death classification. No native Go frame/GPU producer yet, no FFT dispatch or native performance claim. Existing shared DAG and rule owner remain authoritative.

## Resource ledger continuation
SLR #89 now source-writes a shared inventory ledger with configurable per-DAG accounted payload cap and declared external reservation. Search resident state uses the existing compact DGD1/attack/view runtime; resource-refused root change is rejected before publication and does not become game status. `DASHI_GAME_EXTERNAL_RESERVE_BYTES` can reserve a declared renderer/other consumer allowance, but no RTX graphical allocation is connected to it yet. Do not present this as actual process/VRAM admission. CLI opt-in requested allocator telemetry covers host allocation requests, not physical GPU, driver, stack or allocator overhead. Next graphical weld: native renderer-owned resource inventory (scene buffers, textures, pipelines, staging, in-flight work); bind reservations to actual lifecycle and final retirement, include frame scratch and external ownership in physical ledger; validate matched dense/sparse total cost. No GPU or native execution receipt.


## Capture response quotient continuation
SLR #89 owns history-aware target-stabilized capture response classes and exact terminal/horizon outcome contraction. Renderer may show each representative with its covered original coordinates, preserving oriented actions and marking terminal outcome equivalence distinct from spatial symmetry. No arbitrary exterior-to-pass equivalence; no omitted branch proof. Existing shared resource ledger controls declared payload, not RSS or GPU. Native renderer/frame/protocol and actual performance remain unaccepted.

## Native host staging lifecycle continuation
Historical SLR #89 supplied actual native serialized host staging buffers in its resident Runtime, with explicit stage_checkpoint / stage_transition / staged_bytes / complete_staging. The host buffer length is reserved against the DAG's external allowance before fallible allocation; capacity reconciled before publishing a ticket. DGF1 first checkpoint is 197 bytes with one historical key; ordinary DGD1 move is 129 encoded bytes (allocated capacity can differ). The host buffer stays live across later game frames until its own owner-scoped ticket is acknowledged. Stage-demo uses synchronous host acknowledgement, not a Vulkan fence. No duplicate rule or serialization semantics in RTX. Actual device resource allocation, native Vulkan submission, fence/timeline completion binding, swapchain/texture rendering, host/device ownership handoff and whole-process/device admission remain open. A declared scratch reservation now exists in the migrated game kernel but is not a physical bound. Native source not compiled; no GPU acceptance. Next renderer must consume staged bytes through the native owner, prove upload completion before acknowledging, bind actual device storage and retirement into the resource ledger and compare dense/selective rendering.

## Whole-endpoint implementation tranche

Original spatial PDA/MDL donors remain; actual new source: native SLR #89 `render_tiles.rs` / `tile-stream` produces DGR1 from admitted frame and attack observations, incremental 128x128 native raster with dense audit. `shaders/game_tiles.comp` is an exact descriptor receiver; `game_vulkan_bridge.py` is transport glue only, uses actual existing ResidentStream and its fence receipt, rejects wrong sequence and pixel mismatch. Pin corrected dashiCORE #7 b8ac431acfd03acf837a0e6aac3a1da738ba9364 (stacked on #6; original LILA pin unchanged). This source actually defines native GPU dispatch rather than a future interface. No compilation or device run. Independent CPU model 256 transitions / 4,194,304 pixel checks passed; not shader execution. Full descriptor upload and readback are for acceptance. Actual GUI/window and device completion acknowledgement to in-process host ticket, sparse upload, complete allocator/device retirement remain open. Device invocation only on separately admitted current lease, after host acceptance and with explicit queue family and policy, finite fence plus bounded parent supervision.

Controlling whole-system P0: https://github.com/chboishabba/dashi_agda/blob/research/dashi-game-kernel-20261208/Docs/roadmaps/GameWholeEndpointReverseSolve20261208.md .

## Go variable board endpoint source
Historical SLR #89 supplied GoRaster in the original render_tiles.rs, independently replayed DGC1/DGG1 rules state, exact heat descriptors, radius-four dirty support and DGR2 fixture writer. DGR2 record: magic DGR2, u64 seq, u32 n (2..19), 12 u32 dirty mask (unused bits zero), 4 u32 descriptors per active tile (background/grid/stone/flags), n*n*256 u32 native expected RGBA pixels. GPU input omits seq and reference pixels; size/mask/descriptors only. go_tiles.comp rasterizes descriptors, not Go rules. Existing game_vulkan_bridge.py selects DGR1 or DGR2, same pinned dashiCORE #7 ResidentStream, exact fence+pixel acceptance; refuses mixed ABI, board size changes, missing checkpoint and invalid dirty support. Host fixtures source-written at 3/9/19, independent model 192 transitions / 7,389,184 pixel comparisons executed. No native/GLSL compile or GPU execution claimed. Host fixture staging acknowledgement is synchronous host consumption, NOT device fence acknowledgement. Remaining actual GPU compile/fenced fixture, combined host/device admission, in-process ticket acknowledgement and window presentation. Whole-endpoint P0 roadmap in Agda #1584 is authoritative.

## Go transactional receiver continuation
SLR GoRaster now previews replay under exact receiver owner/predecessor/sequence, checks the complete signed cell inventory and radius-four heat support, applies sparse field transport and publishes only after validation. Stale/foreign proposal and wrong-delta tests are source-written. Original DGR2 ABI and Vulkan backend pin unchanged. Host ticket lifetime remains distinct from actual device fence completion; no GPU run or shader qualification. Actual in-process acknowledgement and physical allocation remain P0.

## Go multi-region tactical source continuation
SLR #89 now admits conservative pass-alive multi-region capture cuts, independently rechecked, and DGP1 tag 2 life-aware quotient (legacy tags unchanged). A renderer may display certified retained stones and vital regions, distinguishing original region support from remaining empty residual points; do not classify omitted chains as dead or infer territory/seki. DGR2 descriptor ABI/device path unchanged. Independent finite geometry control executed; actual shader/device and fence-ticket acceptance still open.

## Ownership correction and Go concrete witness continuation
Native migration landed at 07cc40021f7d53e87c9aee5dfb25501251930818: 45 game files byte-identical to former SLR head 56509428, all 16 Sudoku files byte-identical to newer donor a4642565. Both old PRs #88/#89 closed, zero changed files; #89 cleanup cee4e0da restored base tree. Main untouched. The parallel migration then normalized the actual locations to native/game and native/sudoku and packages to dashi-game-kernel and dashi-sudoku; no duplicate crates. New Go implementation exclusively here: go_witness.rs constructs two-phase attack cell arrays, exclusive signed deltas, captured closure and invader liberty paths from predecessor/successor-bound native receipts, and fixed vital-region spanning trees with all coordinate incidences. Native proof audit uses the life witness. Agda goLowerAttackList constructs GoMoveShape and exact before/after lists from GoAttackRule and unique-hit enumeration. Native tests include malformed witnesses and arbitrary chain-root vital paths; no native compile or kernel receipt. Re-executed independent first-event model (12,675 valid boards, 15,442 capture-boundary controls, 1,876 preserved legal attacks) passed. Next: concrete finite Agda rule/adjacency witness ingestion, history/D4 and DAG correspondence, native acceptance and actual device/resource receipts. No new game code in SLR.
