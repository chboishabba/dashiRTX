# dashiRTX — super-cheap light transport P0 (2026-12-08)

Johl Brown / DASHI. Consumer and research roadmap. Native product code lives in SLR, proof ownership in dashi_agda. No new Python rendering semantics. Keep legacy Python scripts as research/training oracles.

## Pinned convergence
- [SLR #90](https://github.com/chboishabba/slr/pull/90) native crates/sl-rtx, source head fe09360b1d583ad31e97aa1dd7e9562eb157d362.
- [Agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588) finite visibility proof, head 2c820050de1401562a6e61de83b72eea3d69d13e.
- [dashiRTX #5](https://github.com/chboishabba/dashiRTX/pull/5) game consumer; [#3](https://github.com/chboishabba/dashiRTX/pull/3) held-out receipt.
- Master baseline 5290965210e2013514088fe7aaace867c1ef5983. SLR #89 already owns game staging and resource ledger; no duplicate staging protocol here.

## Actual defects and solved construction
The original pda_mdl_light_transport_test_fixed.py stores normalized ray distance but unprojects it as camera axial depth. Its reproject_luma takes newly rendered depth1. Therefore it is not a production sparse visibility algorithm. The quadtree benchmark uses simulated bounce work and block averages; fewer leaves are not actual light transport or end-to-end quality evidence.

Native replacement: integer unnormalized pinhole rays (u,v,f); exact discriminant and triangle barycentric predicates, declared floating axial depth and stable ID tie; primitive AABB cone rejection. Recursively partition nonperiodic rectangles. Near-plane crossing retained, behind-eye primitives rejected. For a positive hit t*d with z>0, projected tile intervals bound possible x/y; equality retained. Every changed primitive contributes old and new support (miss padding for insertion/deletion). Outside union no change to hit set. Inside union, if the old winner survives unchanged or was a miss, only new geometric competitors need acquisition; if winner invalidated, reopen all candidate geometry. Constant-colour material-only update never traces. Integer principal-point shift with fixed origin/focal/scene retains identical rays and reopens exposed strips. Physical camera translation currently full-reopens. Native owner/parent/sequence delta supplies shift and disjoint replacement rectangles to trusted in-process receiver; stale/wrong-owner/missed delta refused. Authoritative local edits avoid full old/new snapshot comparison; admitted local edits now use retained bidirectional tile incidence; fallback scans the scene when index capacity refuses.

## Remaining exact P0 max-cut (reverse from presentation)
| Endpoint | Current state | Concrete remaining weld |
| --- | --- | --- |
| Primary observer | Mixed sphere/triangle source, finite fold proofs written | Agda signed integer cone inequality, machine range bound, rectangle partition and candidate support alignment, exact Rust finite order/refinement correspondence, local kernel/native receipt |
| Persistent acquisition | Retained hit, local edits and sparse patch source | Resident candidate index and reverse primitive-to-tile incidence; BVH node bounds, generation-owned transforms, nearest-depth lower bound; remove O(scene) root scan on sparse edit |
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
Independent local Python model: 224595 sphere ray predicates vs separate roots; 18122 positive-hit support controls; 180 random transitions, 128340 pixel equalities, 914779 dense vs 27661 incremental primitive tests + 9930 support tests; 425 integer shifts / 49725 pixel comparisons; 110500 triangle/rational-plane comparisons, 14248 positive hits in support. These are not native Rust or GPU timings and do not prove physical global illumination. No native compiler or Agda kernel available in this session. No CI run requested.

Run from SLR checkout after source proof review:
- cargo test --release --manifest-path crates/sl-rtx/Cargo.toml
- cargo run --release --manifest-path crates/sl-rtx/Cargo.toml --example acceptance
The benchmark reports native update+local receiver time separately from dense reference, primitive tests, support tests, scene records, nodes, writes, patches and reused/reacquired winners. No arbitrary FPS or speed target invented; final comparison must satisfy matched observer quality and total cost on target hardware.

## Superseding P0 order: Nanite-style geometry virtualization (2026-12-08 continuation)
The primary ray kernel is terminal acquisition, not the whole renderer. Original dashiRTX master contains adaptive quadtree/ultrametric accumulation, persistent frontier refinement and object lightfield prototypes. Existing formal donors: RecursiveRadixHypervoxel (rank, depth, coarse/relative address join), LightTransportFibreClosure (typed geometry/material/spectral/visibility/transport closure gates), RTXLightTransportRefinementExact and RTXQuantitativeRefinementExact. dashiRTX #4 supplies packed ternary support precedent. Actual 3D virtual geometry is now source-written in SLR, not claimed already executed in Python.

| Endpoint | Updated status | Remaining terminal |
|---|---|---|
| Implicit geometry | Shared rank-3 ternary DAG, depth-indexed placements, homogeneous solid/empty collapse, 27-bit occupancy, exact integer cube extent | Mutable sparse placement overrides, inter-instance sharing, address/generation-owned pages |
| Coarse visibility | Exact rational ray-box and nearest bound; front-face whole tile and single-candidate planar triangle coverage | Multiple roots and mesh clusters, general orientation, exact/interval order across geometry types |
| Observer LOD | Separate constant-colour RGB-only per-channel epsilon palette; background included unless coverage proved; unresolved explicit | General mesh simplification/seam and silhouette coverage, depth/normal/BRDF bounds, perceptual/temporal policy |
| Sparse acquisition | Resumable pending prefix stack; retained exact/colour tile frontier; local edit bidirectional tile index | Mutable radix old/new prefix incidence, camera sweeps, index lifecycle/streaming, shared mesh cluster DAG |
| Physical light transport | Existing receipt-gated formal fibre closure recovered | Actual direct illumination, shadow blocker/segment reopening, BSDF, indirect path proposal and correction; PDA–MDL paid refinement |
| GPU/presentation | Native CPU Frame deltas and virtual tile patches; explicit dense composite | Sparse multi-root presentation and actual resident Vulkan compute/raster, arithmetic/capability and physical allocation/fence proof |
| Acceptance | Independent finite/rational model controls executed; Rust and Agda source written | Local Rust/Agda compile/run and optimized baseline, hardware quality/time/memory receipts |

Representation control: Menger depth d has 20^d occupied fine cells and d+2 shared grammar nodes. Not a total memory/runtime claim. Native independent CPU model: 1,275 exact ray comparisons against expanded six-face oracle, 510,000 expanded box tests vs 30,835 implicit node visits (16.54x work-count ratio); 668 solid tiles / 8,609 pixels, 32,896 scalar intervals, 10,000 triangle tile controls / 37,527 admitted barycentric pixels, 3,000 index layouts / 226,977 direct tile comparisons. Source-only native controls and benchmarks committed; no local compiler available. No physical lighting, GPU, full Nanite, or FPS claim.

Source owners: [SLR #90](https://github.com/chboishabba/slr/pull/90) `crates/sl-rtx/src/virtual_geometry.rs`, `tile_index.rs`, `lib.rs`, `examples/virtual_acceptance.rs`; [Agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588) `RTXVirtualRadixGeometryExact.agda` and updated proof roadmap. The latter proves closed ternary axis/cube coverage and address recovery, grouped hit fold, homogeneous observation collapse, channel envelope bound and known/unresolved distinction; actual signed rational geometry, native correspondence, and kernel acceptance remain open.

Prior art: Laine & Karras, Efficient Sparse Voxel Octrees (2010), https://research.nvidia.com/publication/2010-02_efficient-sparse-voxel-octrees ; Kämpe, Sintorn & Assarsson, High Resolution Sparse Voxel DAGs (2013), DOI 10.1145/2461912.2462024; Karis, Stubbe & Wihlidal, A Deep Dive into Nanite Virtualized Geometry (SIGGRAPH 2021), https://advances.realtimerendering.com/s2021/ . DAG compression and hierarchical geometry are established prior art. DASHI-specific candidate is observer-relative exact/bounded geometry plus signed transport reopening and receipt-gated light fibres, not the invention of virtual geometry.

Local source acceptance command (after proof/dev cut): cargo test --release --manifest-path crates/sl-rtx/Cargo.toml ; cargo run --release --manifest-path crates/sl-rtx/Cargo.toml --example virtual_acceptance . Do not replace existing game engine consumer branch or Python semantics.
