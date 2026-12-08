# dashiRTX — super-cheap light transport P0 (2026-12-08)

Johl Brown / DASHI. Consumer and research roadmap. Native product code lives in SLR, proof ownership in dashi_agda. No new Python rendering semantics. Keep legacy Python scripts as research/training oracles.

## Pinned convergence
- [SLR #90](https://github.com/chboishabba/slr/pull/90) native crates/sl-rtx, source head e9b66753cafe56360a1ad99f8cab93dcdd6d0af6.
- [Agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588) finite visibility proof, head ec36042eb0b2e81cc438fe56b8f606ac31cd7172.
- [dashiRTX #5](https://github.com/chboishabba/dashiRTX/pull/5) game consumer; [#3](https://github.com/chboishabba/dashiRTX/pull/3) held-out receipt.
- Master baseline 5290965210e2013514088fe7aaace867c1ef5983. SLR #89 already owns game staging and resource ledger; no duplicate staging protocol here.

## Actual defects and solved construction
The original pda_mdl_light_transport_test_fixed.py stores normalized ray distance but unprojects it as camera axial depth. Its reproject_luma takes newly rendered depth1. Therefore it is not a production sparse visibility algorithm. The quadtree benchmark uses simulated bounce work and block averages; fewer leaves are not actual light transport or end-to-end quality evidence.

Native replacement: integer unnormalized pinhole rays (u,v,f); exact discriminant and triangle barycentric predicates, declared floating axial depth and stable ID tie; primitive AABB cone rejection. Recursively partition nonperiodic rectangles. Near-plane crossing retained, behind-eye primitives rejected. For a positive hit t*d with z>0, projected tile intervals bound possible x/y; equality retained. Every changed primitive contributes old and new support (miss padding for insertion/deletion). Outside union no change to hit set. Inside union, if the old winner survives unchanged or was a miss, only new geometric competitors need acquisition; if winner invalidated, reopen all candidate geometry. Constant-colour material-only update never traces. Integer principal-point shift with fixed origin/focal/scene retains identical rays and reopens exposed strips. Physical camera translation currently full-reopens. Native owner/parent/sequence delta supplies shift and disjoint replacement rectangles to trusted in-process receiver; stale/wrong-owner/missed delta refused. Authoritative local edits avoid full old/new snapshot comparison; current root candidate filtering still scans the scene.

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
