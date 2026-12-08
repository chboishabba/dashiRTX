# Controlling P0 correction — geometric transport representation (2026-12-08)

This section supersedes earlier geometry-first / diffuse-site / codec prioritization below. The original research objective is reusable geometry-derived transport under declared observer queries. NeRF and splats are strong evidence of the power of representations, not proof of arbitrary relighting or DASHI superiority. All established methods are credited and mathematically reconciled in [PRIOR_ART.md](PRIOR_ART.md). Native dashiRTX now owns exact finite mirror-word compilation, affine tile aperture admission and texture-only refinement, scalar transfer monomial grouping, and ordered radiance-block composition. Proof owner [dashi_agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588), head 1101bf25f5c20f2603960cb7f305f3835356dbd8. See P0-A–D in PRIOR_ART.md for exact unpaid obligations. Do not expand the old Q16/codec lane before testing actual geometry-derived light transport and coverage. Run local native optical example only after source/proof acceptance; no CI. All renderer code remains dashiRTX. No source changes to SLR.

## Historical P0 ledger (retained for provenance)
# dashiRTX — super-cheap light transport P0 (2026-12-08)

Johl Brown / DASHI. Renderer and research roadmap. dashiRTX owns all native rendering code, GPU execution, tests and benchmarks; dashi_agda owns proofs. SLR is not a renderer owner or dependency. No new Python rendering semantics. Keep legacy Python scripts as research/training oracles.

## Pinned convergence
- [dashiRTX #6](https://github.com/chboishabba/dashiRTX/pull/6) is the controlling native renderer PR; implementation in `native/`.
- [Agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588) finite visibility proof, head ef6096e8c10f27f040ab65e00fab6a32b1130be5.
- [dashiRTX #5](https://github.com/chboishabba/dashiRTX/pull/5) game consumer; [#3](https://github.com/chboishabba/dashiRTX/pull/3) held-out receipt.
- Master baseline 5290965210e2013514088fe7aaace867c1ef5983. Game-producer staging may be an interoperability reference, but renderer resource ownership and GPU submission belong here.

## Actual defects and solved construction
The original pda_mdl_light_transport_test_fixed.py stores normalized ray distance but unprojects it as camera axial depth. Its reproject_luma takes newly rendered depth1. Therefore it is not a production sparse visibility algorithm. The quadtree benchmark uses simulated bounce work and block averages; fewer leaves are not actual light transport or end-to-end quality evidence.

Native replacement: integer unnormalized pinhole rays (u,v,f); exact discriminant and triangle barycentric predicates, declared floating axial depth and stable ID tie; primitive AABB cone rejection. Recursively partition nonperiodic rectangles. Near-plane crossing retained, behind-eye primitives rejected. For a positive hit t*d with z>0, projected tile intervals bound possible x/y; equality retained. Every changed primitive contributes old and new support (miss padding for insertion/deletion). Outside union no change to hit set. Inside union, if the old winner survives unchanged or was a miss, only new geometric competitors need acquisition; if winner invalidated, reopen all candidate geometry. Constant-colour material-only update never traces. Integer principal-point shift with fixed origin/focal/scene retains identical rays and reopens exposed strips. Physical camera translation currently full-reopens. Native owner/parent/sequence delta supplies shift and disjoint replacement rectangles to trusted in-process receiver; stale/wrong-owner/missed delta refused. Authoritative local edits avoid full old/new snapshot comparison; admitted local edits now use retained bidirectional tile incidence; fallback scans the scene when index capacity refuses.

## Remaining exact P0 max-cut (reverse from presentation)
| Endpoint | Current state | Concrete remaining weld |
| --- | --- | --- |
| Primary observer | Mixed sphere/triangle source, finite fold proofs written | Agda signed integer cone inequality, machine range bound, rectangle partition and candidate support alignment, exact Rust finite order/refinement correspondence, local kernel/native receipt |
| Persistent acquisition | Retained hit, local edits and sparse patch source | Admitted tile index implemented; remaining persistent BVH node bounds, generation-owned transforms and nearest-depth lower bound; exact fallback remains scene-wide |
| Camera motion | Exact integer principal shift source | General rigid transform and swept ray/occluder cone; conservative world-hit radiance reuse with reacquisition; no current-frame truth dependency |
| Secondary light | No native shadow/indirect kernel | Segment visibility dependency including changed blocker; direct lighting/BSDF; path identity and proposal support/weights; signed secondary residual and explicit estimator bias/variance; cross-band/material dependency |
| Observer budget | Existing exact/quantitative owners, held-out receipt | Concrete error norm and pointwise max/tail/temporal criteria; omission bound, budget refusal unresolved; triadic signed residual and actual replay; MDL ranks work, not visibility proof |
| Native presentation | Trusted CPU resident delta source | Versioned wire/texture formats and GPU shift+patch submission, native staging/resource retirement under actual fences, scene/texture/queue/scratch budgets |
| RX 580 | No GPU run | Software compute traversal, integer bound lowering/outward rounding and capability admission; compare with optimized raster/software BVH and path reuse; no RT hardware dependency |
| Physical acceptance | Model controls only | Native compile/run, exact/dense comparator, then hardware p50/p95/p99, total frame time, memory, wire and presentation, static/sparse/dense adversarial scenes; quality at matched budget |

## Recovered DASHI owners and attribution
- dashi_agda master RTXLightTransportRefinementExact / RTXQuantitativeRefinementExact / QueryIndexedProjectionAdequacyExact; #636 actual rendering receipt, #854 adaptive transport source atlas, #1584 exact observer/dominance, #1585 polynomial transport (requires actual intertwiner), #1581 weighted refinement. Do not duplicate generic factorization or assume renderer refinement is exact for radiance.
- Kajiya (1986), The Rendering Equation, DOI 10.1145/15886.15902, physical integral; Wald et al. (2006), coherent grid traversal, DOI 10.1145/1179352.1141913, prior frustum/packet traversal. ReSTIR GI (2021), DOI 10.1111/cgf.14378 and ReSTIR PT Enhanced (2026), https://research.nvidia.com/labs/rtr/publication/lin2026restirptenhanced/, spatiotemporal statistical reuse. The DASHI novelty candidate is the observer-relative signed reopening and witness/error authority weld, not packet culling or reservoir sampling itself.

## Acceptance receipts (non-promotion)
Historical model figures carried forward from prior roadmap (not rerun or independently verified in this migration): 224595 sphere ray predicates vs separate roots; 18122 positive-hit support controls; 180 random transitions, 128340 pixel equalities, 914779 dense vs 27661 incremental primitive tests + 9930 support tests; 425 integer shifts / 49725 pixel comparisons; 110500 triangle/rational-plane comparisons, 14248 positive hits in support. These are not native Rust or GPU timings and do not prove physical global illumination. No native compiler or Agda kernel available in this session. No CI run requested.

Run from dashiRTX checkout after source proof review:
- cargo test --release --manifest-path native/Cargo.toml
- cargo run --release --manifest-path native/Cargo.toml --example acceptance
The benchmark reports native update+local receiver time separately from dense reference, primitive tests, support tests, scene records, nodes, writes, patches and reused/reacquired winners. No arbitrary FPS or speed target invented; final comparison must satisfy matched observer quality and total cost on target hardware.

## Superseding P0 order: Nanite-style geometry virtualization (2026-12-08 continuation)
The primary ray kernel is terminal acquisition, not the whole renderer. Original dashiRTX master contains adaptive quadtree/ultrametric accumulation, persistent frontier refinement and object lightfield prototypes. Existing formal donors: RecursiveRadixHypervoxel (rank, depth, coarse/relative address join), LightTransportFibreClosure (typed geometry/material/spectral/visibility/transport closure gates), RTXLightTransportRefinementExact and RTXQuantitativeRefinementExact. dashiRTX #4 supplies packed ternary support precedent. Actual 3D virtual geometry is now source-written in dashiRTX, not claimed already executed in Python.

| Endpoint | Updated status | Remaining terminal |
|---|---|---|
| Implicit geometry | Shared rank-3 ternary DAG, depth-indexed placements, homogeneous solid/empty collapse, 27-bit occupancy, exact integer cube extent | Mutable sparse placement overrides, inter-instance sharing, address/generation-owned pages |
| Coarse visibility | Exact rational ray-box and nearest bound; front-face whole tile and single-candidate planar triangle coverage | Multiple roots and mesh clusters, general orientation, exact/interval order across geometry types |
| Observer LOD | Separate constant-colour RGB-only per-channel epsilon palette; background included unless coverage proved; unresolved explicit | General mesh simplification/seam and silhouette coverage, depth/normal/BRDF bounds, perceptual/temporal policy |
| Sparse acquisition | Resumable pending prefix stack; retained exact/colour tile frontier; local edit bidirectional tile index | Mutable radix old/new prefix incidence, camera sweeps, index lifecycle/streaming, shared mesh cluster DAG |
| Physical light transport | Existing receipt-gated formal fibre closure recovered | Actual direct illumination, shadow blocker/segment reopening, BSDF, indirect path proposal and correction; PDA–MDL paid refinement |
| GPU/presentation | Native CPU Frame deltas and virtual tile patches; explicit dense composite | Sparse multi-root presentation and actual resident Vulkan compute/raster, arithmetic/capability and physical allocation/fence proof |
| Acceptance | Independent finite/rational model controls executed; Rust and Agda source written | Local Rust/Agda compile/run and optimized baseline, hardware quality/time/memory receipts |

Representation control: Menger depth d has 20^d occupied fine cells and d+2 shared grammar nodes. Not a total memory/runtime claim. Historical independent model figures (not rerun or independently verified in this migration): 1,275 exact ray comparisons against expanded six-face oracle, 510,000 expanded box tests vs 30,835 implicit node visits (16.54x work-count ratio); 668 solid tiles / 8,609 pixels, 32,896 scalar intervals, 10,000 triangle tile controls / 37,527 admitted barycentric pixels, 3,000 index layouts / 226,977 direct tile comparisons. Source-only native controls and benchmarks committed; no local compiler available. No physical lighting, GPU, full Nanite, or FPS claim.

Source owners: [dashiRTX #6](https://github.com/chboishabba/dashiRTX/pull/6) `native/src/virtual_geometry.rs`, `tile_index.rs`, `lib.rs`, `examples/virtual_acceptance.rs`; [Agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588) `RTXVirtualRadixGeometryExact.agda` and updated proof roadmap. The latter proves closed ternary axis/cube coverage and address recovery, grouped hit fold, homogeneous observation collapse, channel envelope bound and known/unresolved distinction; actual signed rational geometry, native correspondence, and kernel acceptance remain open.

Prior art: Laine & Karras, Efficient Sparse Voxel Octrees (2010), https://research.nvidia.com/publication/2010-02_efficient-sparse-voxel-octrees ; Kämpe, Sintorn & Assarsson, High Resolution Sparse Voxel DAGs (2013), DOI 10.1145/2461912.2462024; Karis, Stubbe & Wihlidal, A Deep Dive into Nanite Virtualized Geometry (SIGGRAPH 2021), https://advances.realtimerendering.com/s2021/ . DAG compression and hierarchical geometry are established prior art. DASHI-specific candidate is observer-relative exact/bounded geometry plus signed transport reopening and receipt-gated light fibres, not the invention of virtual geometry.

Local source acceptance command (after proof/dev cut): cargo test --release --manifest-path native/Cargo.toml ; cargo run --release --manifest-path native/Cargo.toml --example virtual_acceptance . Do not replace existing game engine consumer branch or Python semantics.

## Repository ownership correction
All native renderer implementation, acceptance tests, benchmark examples and runtime roadmap reside in this repository under `native/`. The mistakenly placed SLR renderer crate is superseded by dashiRTX #6. Do not add renderer code to SLR. Keep formal proofs in dashi_agda and treat external game producers as clients of explicit observation interfaces only. No SLR Cargo dependency. This relocation does not establish native compilation or GPU acceptance.


## Retained light-transport and causal residual continuation
The original cheap-rendering design is not merely a ray hierarchy. It retains world-space K, uses causal predictor charts and pays for signed residual support. See [native/TRANSPORT_PROOF.md](native/TRANSPORT_PROOF.md) for actual mathematical cut, model controls, original donor sources, precise limitations and remaining P0. This continuation stays entirely in dashiRTX; the formal sibling is [dashi_agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588) at ef6096e8c10f27f040ab65e00fab6a32b1130be5.

| Endpoint | Implemented source | Actual remaining |
| --- | --- | --- |
| Geometry-gated K | Q16 finite diffuse site graph; exact integer sphere/triangle open-segment gates; patch quadrature; old/new blocker reopening | Automatic mesh/site compiler, moving sites/coefficients, persistent segment incidence, general materials |
| Persistent transport | Reverse incoming/outgoing row dependencies, sparse emission/visibility updates and exact finite-layer replay | Physical quadrature/error, general BSDF/path fibres and native acceptance |
| Observer bound | Geometric tail and posterior contraction bound for quantized graph; paid row-budget refinement, explicit refusal | Radiometric/temporal/spectral observer budget, joint PDA-MDL work selection |
| Retained presentation | Primary delta + changed site reverse tile lookup, generation-safe lit view, Unknown refusal | Virtual/ordinary composition, GPU-resident lit patch and fence ownership |
| Causal charts | Raw/copy/sparse/ternary actual byte selection, gated signs, multiple reference IDs, paid translation; addressed sparse no-shift packet and transactional in-place replay | Variable hierarchical charts, sparse shift, reference ownership across sessions, context entropy/rANS, GPU lowering |

Native local acceptance: `cargo run --release --manifest-path native/Cargo.toml --example transport_acceptance`. It compares offscreen blocker changes, source-only updates and removal with matched presentation, reports acquisition/view/codec costs separately, and tests causal shift replay. Independent finite model controls executed; Rust/Agda compilers unavailable in the current environment, so source is not marked natively or formally accepted. Do not treat fixed-site display or work/byte model ratios as physical quality or target-device speedup.
