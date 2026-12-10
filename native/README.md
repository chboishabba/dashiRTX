# dashiRTX native geometric frontier — P0
Johl Brown / DASHI. Source-written; native compilation and GPU acceptance pending.

## Decisive cut
The legacy Python fixed renderer stores normalized ray distance and consumes it as camera axial z. Its reproject_luma also takes current oracle depth. Neither is a cheap production visibility proof. Keep that script as a historical training oracle, not runtime authority.
This native crate uses unnormalized d=(u,v,f), integer sphere/triangle/camera coordinates and axial depth f*t. Direct constant-colour primary hits only; no lighting/shadow, scene instancing, or physically based radiance. Exact support predicates are i128; admitted inputs bound each coordinate and radius to 1e6 and screen/focal to 4096, so all dot and discriminant intermediates fit i128. Floating closest depth and tie policy are a declared finite comparator, not exact real ordering.

## Whole-system roadmap (reverse from matched presentation)
- P0.0 primary hit observation: ray-positive-root and cone support proof below; compare native dense/sparse, odd extents, insertion/removal/material and camera changes. Source written, native run open.
- P0.1 signed disocclusion: old and new changed supports must reopen; occluder deletion may expose unchanged background. Both full old/new comparison and authoritative local edit API implemented. Local edits avoid full snapshot comparison and use the admitted tile index; fallback scans current candidates at root. Surviving nearest-hit and old-miss reduce ray tests to changed competitors; recolour does zero ray tests. Integer principal-point shift with fixed origin/focal/scene reuses identical rays; other camera changes fall back to full refinement. Resident reverse support incidence now implemented (see continuation below). Next camera-motion reuse requires changed ray identities or conservative swept cones, not depth-only reprojection.
- P0.2 general scene: integer two-sided triangle intersection and common projected AABB implemented, rational model controls executed. Remaining: resident BVH, outward-rounded transformed bounds, instances/transform generations, camera rotation, and GPU lowering; dynamic light/shadow segment reverse dependencies. Nearest-depth dominance after conservative near/far bounds. No omitted competitor.
- P0.3 radiance: actual rendering equation, signed residuals, path proposal density/support and unbiased correction or explicit consumer bias bound. Reuse path identity, not just primary ID. Distinguish exact visibility from statistical radiance. Spatial/temporal reservoirs and learned PDA–MDL only prioritize, never certify omission.
- P0.4 compose residual bounds: use existing RTXQuantitativeRefinementExact, RTXLightTransportRefinementExact and GameResidualKernelExact / QueryIndexedProjectionAdequacyExact. Per-step bound must be instantiated; stable transport under a declared operator may use #1585 polynomial intertwining, not assume scene evolution commutes. Require pointwise max/tail error plus color/normal/depth and temporal stability. For finite budget, unresolved pixels explicitly labelled, no hidden oracle.
- P0.5 native Vulkan compute lowering: RX 580 software traversal, resident tile/index/radiance buffers, batched dirty dispatch, fence-scoped retention, renderer-owned staging and resource graph (game staging in SLR #89 is reference only); no physical VRAM admission or actual GPU execution in this cut. Exact wide-integer predicate cannot be blindly lowered to 32-bit shader; prove bounded fixed-point or outward rounding.
- P0.6 matched baseline: native full and incremental, optimized software BVH/raster primary and ReSTIR baseline for secondary transport; total CPU/GPU/wire/presentation cost and p95 latency, peak residency and quality, adversarial dense motion. No universal sublinear or speed claim. Zero scene change does zero ray tests and writes; full scene comparison remains charged for snapshot API. Empty local edit avoids scene scan.
- P0.7 formal/native/device acceptance: local Agda kernel, local cargo tests, then hardware receipts, no CI requirement.

## Mathematical cut
For positive hit p=t*d, primitive AABB contains p. If zmax<=0 no positive hit; if zmin<=0<zmax retain conservatively. Otherwise u=f*p_x/p_z lies in the tile interval. Necessarily f*xmax >= min(u_lo*zmin,u_lo*zmax) and f*xmin <= max(u_hi*zmin,u_hi*zmax); similarly y. Contrapositive gives omitted primitive is miss for every ray in tile, including equality at boundaries. Recursive rectangles partition the integer pixel grid, clipped nonperiodically. Thus filtered candidate list preserves all positive hits. Outside union of old and new support for changed primitive records, every changed record is a miss on both sides; unchanged records have the same hit. With fixed camera and deterministic winner, retained output equals matched dense result. Camera identity includes origin, focal and principal point; changed identity invalidates all except admitted exact integer principal-point shift. Constant per-object color is local; shadow/indirect paths require additional supports. This is a written mathematical argument, not a kernel receipt.

## Attribution
Kajiya, The Rendering Equation (1986), DOI 10.1145/15886.15902: physical integral, not DASHI allocation.
Wald et al., Ray Tracing Animated Scenes using Coherent Grid Traversal (2006), DOI 10.1145/1179352.1141913: prior packet/frustum traversal; integer old/new reopening weld here is a DASHI implementation, not a novelty claim about frustum culling.
Ouyang et al., ReSTIR GI (2021), DOI 10.1111/cgf.14378; Lin et al., ReSTIR PT Enhanced (2026), https://research.nvidia.com/labs/rtr/publication/lin2026restirptenhanced/ : statistical spatiotemporal reuse; not a deterministic visibility proof.
Existing DASHI owners: dashi_agda #636 (RTX quantitative/exact interfaces), #854 (adaptive transport atlas), #1584 (observer adequacy), #1585 (polynomial transport), #1581 (weighted refinement); dashiRTX #3 held-out receipt, #5 consumer roadmap; SLR #89 host staging is game-producer reference only, not a renderer owner or dependency.
Run locally: cargo test --release --manifest-path native/Cargo.toml
Benchmark: cargo run --release --manifest-path native/Cargo.toml --example acceptance
No native compilation claim.

## Retained native frame consumer
Frame emits owner-scoped sequence/parent, optional exact integer principal-point shift and disjoint rectangular replacement patches. ResidentView checks immediate predecessor and owner, applies shift and patches from the trusted live Frame, and refuses missed/stale/cross-owner deltas. Checkpoint is a full copy. No new full-frame validation in production path. Local CPU copy count is charged; GPU transfer bytes, wire encoding, staging tickets, actual device resources, and presentation remain open. Full scene edits validate every identity/primitive/capacity before semantic publication; allocation panic recovery is not guaranteed.

## Source-written formal weld
[dashi_agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588): exact finite minimum fold, survivor and old miss, omitted-miss filter, old/new pointwise equality and instantiation of existing RTXLightTransportRefinementExact. Integer geometry-to-fold and floating depth rank correspondence remain open; not kernel accepted.

## Independent model checks (2026-12-08)
Historical model figures carried forward from the prior roadmap; not rerun or independently verified by this migration, and not Rust or Agda receipts. Sphere ray predicates checked against separate quadratic roots: 224,595 comparisons, 18,122 positive hits with conservative support at pixel and ancestor rectangles. 180 random transitions / 128,340 matched pixel comparisons, 914,779 dense primitive tests versus 27,661 incremental primitive tests, plus 9,930 support tests, 2,300 nodes and 46,510 pixel writes. Small move 206 vs 1,426 primitive tests; material-only zero ray tests; deletion 26 vs 713. Integer shift/complement replay: 425 shifts, 49,725 pixel comparisons. Triangle predicate vs independent rational plane intersection and oriented half-plane inclusion: 110,500 comparisons, 14,248 positive hits, all in conservative support. No host runtime timing or GPU speed claim. Model control not native execution or proof of physical rendering.

## P0 correction: virtualize geometry above terminal ray acquisition (2026-12-08)
Source: `src/virtual_geometry.rs`, `src/tile_index.rs`; exact observer module in [dashi_agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588), head ef6096e8c10f27f040ab65e00fab6a32b1130be5.

- Rank-3 ternary geometry grammar, backward-only shared DAG, implicit placements with integer cubic extents, depth <=12, canonical homogeneous empty/solid collapse, 27-bit occupancy mask. Node identity is distinct from placement. Menger depth d has 20^d occupied unit-address cells and d+2 grammar nodes. No expanded leaves needed to start.
- Exact outside-camera ray-box entry with signed rational slab intersections, depth-first increasing radix address tie and conservative nearest-depth dominance. For a later prefix, entry >= existing exact hit admits omission. Coarse front-face rectangle coverage yields one exact tile (root object ID, axial depth, RGB), not fine leaf ID. Fully covered constant-depth triangle also gives one exact tile when it is the only supported candidate. Conventional triangle dense comparator canonicalizes constant axial depth.
- Exact virtual frontier retains known patches; unresolved singleton retains actual pending prefix stack and nearest witness. Budget is charged node visits, not time or memory. Region splitting and stack resume ensure finite work on finite admitted geometry, but no universal cheap worst case. Nontrivial grammar/camera change needs new frontier; no mutable radix edit/temporal patch transport yet. Composite into existing finite Frame explicitly dense, distinct root ID, unknown remains unknown.
- Separate colour-only frontier: cached channel minima/maxima for descendants, include background unless a solid guarantees every ray hits; cone exclusion removes impossible child palette. If budget interrupts support scan, use full root palette+background. Midpoint and radius ceil((hi-lo)/2) per channel, tile admitted only if max radius <= epsilon. No approximation to depth, identity, normals or indirect illumination. Standalone geometry/background; not a promise about composed arbitrary mesh colour or temporal error. Budget refusal unresolved; no oracle input.
- Ordinary triangle/sphere local edits now use resident bidirectional primitive/tile incidence, clipped nonperiodic 8x8 tiles. Index maps only conservatively supported primitive IDs, update old/new tile union, retain winner and test changed candidates via existing terminal reducer. No scene-wide candidate pass for admitted edits; material edits use retained index. Index construction and camera changes charged separately. Cap one million logical links (two copies, containers and overhead not physical memory limit). If cap refused discard incomplete index, use exact legacy traversal. No recovery after allocator panic.
- Front-face and triangle coverage mathematical cut: affine halfplanes attain extrema at rectangle corners; every admitted pixel satisfies all halfplanes. Cube union of 27 closed child boxes covers parent; outside-camera entry of union equals earliest child entry. Shared boundary ties follow stable increasing address, root identity observer does not distinguish same-colour subdivision. Palette midpoint endpoint bounds imply pointwise RGB L-infinity error; do not promote into radiometric physical truth.
- Historical model figures carried forward from the prior roadmap (not rerun or independently verified by this migration): 1,275 exact rational ray comparisons against independent six-face expanded oracle, 510,000 expanded-box tests vs 30,835 implicit node tests; 668 solid coverage tiles / 8,609 pixels; all 32,896 ordered 8-bit scalar intervals; 10,000 planar triangle tile controls, 1,585 admitted / 37,527 exact barycentric pixel checks; 3,000 clipped incidence layouts / 226,977 direct tile comparisons. These are work counts, not native wall-clock or GPU receipts.

Attribution: Laine & Karras, Efficient Sparse Voxel Octrees (2010), https://research.nvidia.com/publication/2010-02_efficient-sparse-voxel-octrees ; Kämpe, Sintorn & Assarsson, High Resolution Sparse Voxel DAGs (2013), DOI 10.1145/2461912.2462024; Karis, Stubbe & Wihlidal, A Deep Dive into Nanite Virtualized Geometry (SIGGRAPH 2021), https://advances.realtimerendering.com/s2021/ . Existing DAG compression, ray hierarchy and virtualized geometry are prior art; DASHI-specific weld is rank/depth address, observer-specific exact or bounded colour admission, signed dependency reopening and receipt ownership. Original DASHI donors RecursiveRadixHypervoxel, LightTransportFibreClosure, dashiRTX #4 packed support oracles; no claim of direct C oracle equivalence for the 27-bit mask.

### Remaining P0
1. Mutable radix placement overrides and prefix dependency reopening (old/new occupied support); per-view virtual patch replay, root generation and multi-instance admission.
2. Arbitrary mesh cluster hierarchy, shared topology and simplification error bounds including silhouette, depth, normals/material, screen-space projection and seam coverage; streamable pages, selective raster/compute for small triangles. Procedural cubes and single-candidate constant-depth tiles are not full Nanite.
3. Combine virtual and ordinary visibility without dense presentation; nearest dominance across roots with exact/interval ordering, temporal camera motion and conservative swept support.
4. Actual shadow segment and light path fibres, direct lighting, BSDF and statistical/bounded radiance; PDA–MDL scheduling on conservative residual and cost, not learned omission. Attach LightTransportFibreClosure gates.
5. Native Vulkan compute/raster lowering, capability and arithmetic correspondence, GPU residency and staging/fence lifetime, actual memory and presentation metrics on RX 580.
6. Local Agda + Rust execution, then matched native/GPU acceptance. No CI. Native example `cargo run --release --manifest-path native/Cargo.toml --example virtual_acceptance`.


## Retained light-transport and causal residual continuation
The original cheap-rendering design is not merely a ray hierarchy. It retains world-space K, uses causal predictor charts and pays for signed residual support. See [TRANSPORT_PROOF.md](TRANSPORT_PROOF.md) for actual mathematical cut, model controls, original donor sources, precise limitations and remaining P0. This continuation stays entirely in dashiRTX; the formal sibling is [dashi_agda #1588](https://github.com/chboishabba/dashi_agda/pull/1588) at ef6096e8c10f27f040ab65e00fab6a32b1130be5.

| Endpoint | Implemented source | Actual remaining |
| --- | --- | --- |
| Geometry-gated K | Q16 finite diffuse site graph; exact integer sphere/triangle open-segment gates; patch quadrature; old/new blocker reopening | Automatic mesh/site compiler, moving sites/coefficients, persistent segment incidence, general materials |
| Persistent transport | Reverse incoming/outgoing row dependencies, sparse emission/visibility updates and exact finite-layer replay | Physical quadrature/error, general BSDF/path fibres and native acceptance |
| Observer bound | Geometric tail and posterior contraction bound for quantized graph; paid row-budget refinement, explicit refusal | Radiometric/temporal/spectral observer budget, joint PDA-MDL work selection |
| Retained presentation | Primary delta + changed site reverse tile lookup, generation-safe lit view, Unknown refusal | Virtual/ordinary composition, GPU-resident lit patch and fence ownership |
| Causal charts | Raw/copy/sparse/ternary actual byte selection, gated signs, multiple reference IDs, paid translation; addressed sparse no-shift packet and transactional in-place replay | Variable hierarchical charts, sparse shift, reference ownership across sessions, context entropy/rANS, GPU lowering |

Native local acceptance: `cargo run --release --manifest-path native/Cargo.toml --example transport_acceptance`. It compares offscreen blocker changes, source-only updates and removal with matched presentation, reports acquisition/view/codec costs separately, and tests causal shift replay. Independent finite model controls executed; Rust/Agda compilers unavailable in the current environment, so source is not marked natively or formally accepted. Do not treat fixed-site display or work/byte model ratios as physical quality or target-device speedup.

## First-principles transport representation
See [../PRIOR_ART.md](../PRIOR_ART.md). Native `optical_chart.rs` compiles finite ordered planar mirror charts and whole-tile affine guards; `operator_chart.rs` shares scalar transfer monomial and ordered alpha algebra. Run `cargo run --release --manifest-path native/Cargo.toml --example optical_acceptance` after native/formal source acceptance. The example compares the selected word against a dense physical reference, not an optimized renderer or complete scene. No GPU claims.


## First-hit spectral visual demo (source-written)

The CORE integration example uses the actual closed opaque oriented
scene solver, retained field bounds, first-hit camera and original CIE
observer. It requires a sibling dashiCORE checkout with native_fourier
at the integration dependency path. Native execution not yet verified.

From repository root, after local build qualification:

    cargo test --release --manifest-path native/Cargo.toml
    cargo test --release --manifest-path native/integration/dashicore/Cargo.toml
    cargo run --release --manifest-path native/integration/dashicore/Cargo.toml --example oriented_visual_demo -- oriented_demo

The example writes 00_coarse, 01_refined, 02_moved, 03_moved_cold,
each with _admitted.ppm, _preview.ppm, _status.ppm. Preview midpoint
is not an admitted code; magenta unresolved and amber spectral
status remain explicit. The console records surface admission,
geometry/spectral refusals, acquisition and revision work, and
warm/cold common admitted surface pixels. Zero common admitted
surface pixels is inconclusive. No GPU or timing claim.

Executed independent visual target (not native/certified):
[before/after reference](tests/oriented_visual_reference.svg),
reproduce with `python native/tests/rtx_visual_reference.py <output.svg>`.
The three-band NumPy finite quadrature reference is only a diagnostic
target. The controlling [P0 roadmap](../RTX_P0_ROADMAP.md) defines
the build, first native image, admission quality, persistent
presentation and Vulkan milestones.


### Complexity-aware visual demo arguments

The existing integration example accepts output directory, image
width, height, spatial split depth (1..4), angular acquisition
budget (5..1023). Default 48x32, depth 1, budget 31. Example
after native build acceptance:

    cargo run --release --manifest-path native/integration/dashicore/Cargo.toml --example oriented_visual_demo -- oriented_demo_192 192 128 3 127

Hold physical refinement fixed when sweeping pixel count, then sweep
physical depth/budget separately. More display samples alone do not
improve physical shadow resolution. The dense camera hit map survives
same-scene refinement; blocker changes invalidate it. A separate
regional tile pass tries a common exact CIE code for a bundle before
splitting, writes admitted/status images and compares common codes
with the dense baseline. Unresolved pixels remain explicit.
Stage receipts print geometry, field, angular, camera, observer,
logical retained storage, output bytes and host times; logical
inventory is not allocated/device bytes. Compare coverage first.
Native execution and new higher-resolution images are not yet
verified. See controlling complexity acceptance in ../RTX_P0_ROADMAP.md.


### Resident tile and reverse-dependency demo

The oriented demo retains a binary camera cover across static replay
and the moved-blocker stage. Old/new blocker misses can preserve
entire subtrees of geometry, while colour receipts are generation
gated. Static replay has a separate admitted/status image pair
and reports ray/CIE reuse; moved warm and moved cold tile codes
are compared on their common admitted surface pixels. Pending
resident rows, fair sweeps and reverse link changes are reported
separately. Dense PPM materialization remains explicit. See the
controlling roadmap for nonlocal invalidation, remaining scans
and matched-fidelity acceptance; native output not yet executed.


### Next integration phase

Keep the current pinhole demo as the D0/D1 build and first-image gate.
The controlling RTX_P0_ROADMAP.md section "Controlling integration
phase: bidirectional optical fibres and delta rendering" adds D2a
shared screen/world hierarchy and chart registration, D2b recursive
endpoint residual acquisition, D2c finite-aperture bokeh, D3 optical
resident delta patches, D4 Vulkan and D5 wave/edge and material
extensions. Bokeh and edge diffraction are planned, not command-line
features of the current example. Do not imply they were rendered.
Focus/aperture edits must share physical state when valid, but
invalidate observer receipts and reopen complete affected support;
native dense PPM and actual resident sparse patches are separate
presentation costs. Record equivalent physical fidelity and coverage
before reporting acquisition or speed improvements.


### Caustic and multiscale physics controls

[Controlling roadmap](../RTX_P0_ROADMAP.md) now includes D5a/D6a-D6d:
physical caustic producer, finite world dynamics, conservative 369
space-time hierarchy and coupled optics/delta demo. Standalone
native/src/caustic_chart.rs and coarse_flow.rs supply restricted
fold/height-ray detector integration, signed geometry edits and
scalar conservation controls. Not a native physical lens, NS
solver or completed renderer; native tests unexecuted.
Independent executed models:
[fold and coarse flow](tests/caustic_flow_reference.py),
[boundary error](tests/caustic_boundary_reference.py),
[height-ray edits](tests/height_ray_reference.py),
[visual proof/control](tests/caustic_flow.svg) and its
[generator](tests/caustic_flow_visual.py). Python/SymPy checks
and visual inspection performed locally, no CI. Continue to D0/D1
first native room; do not block on the expanded physics phase.


### Source-attributed paper integration controls

See [controlling roadmap](../RTX_P0_ROADMAP.md), "Paper cross-pollination".
Weighted and paired caustic observations, retained single-plane
detector patches, exact beam moments and coherent power innovation,
guided finite reservoir, time flux register/reflux and common-measure
mass/momentum deposition extend the existing native owners.
[Independent exact reference](tests/rtx_paper_crosspollination_reference.py)
was run locally (11,803 checks); native tests remain unexecuted.
These are restricted finite kernels, not the eight complete paper
solvers or a physical image. The original D0/D1 gate remains.


### Restricted physical water detector demonstration

[Controlling roadmap](../RTX_P0_ROADMAP.md), D6c physical
surface-to-optics weld. LinearSurface evolves classical periodic
linear characteristics; SnellFacet derives bounded planar ray
projection and unpolarized Fresnel flux, WaterDetector stages
old/new facet support, WaterView applies immediate-predecessor
patches. The native example is source-written, not executed:

    cargo run --release --manifest-path native/Cargo.toml --example water_detector_demo -- water_demo

Produces time-by-detector-bin admitted, diagnostic preview and
status PPMs. A fixed linear diagnostic intensity code is not
CIE. Cold comparison, conservation, receiver writes, geometry
incidences and dense output bytes are reported separately.
[Executed independent reference](tests/water_caustic_reference.py)
and [viewed visual control](tests/water_caustic.svg) with
[generator](tests/water_caustic_visual.py) are committed;
no native image or physical long-wave accuracy claim. No D6c
requirement blocks the original D0/D1 room.


### 2D dispersive water detector

See [controlling roadmap](../RTX_P0_ROADMAP.md), D6c dispersive 2D.
The native example is source-written and not compiled here:

    cargo run --release --manifest-path native/Cargo.toml --example plane_water_demo -- plane_water_demo 5

It writes 52x52 detector admitted, preview and width PPM frames,
checks cold/warm and static replay, prints mode/geometry/retained
term/subdivision and presentation counts. Flux is normalized to
incident irradiance, diagnostic only, not CIE or a native camera.
[Reference](tests/plane_water_reference.py) executed locally,
[viewed SVG](tests/plane_water.svg) and [generator](tests/plane_water_visual.py)
committed and hash-verified. The reference uses exact quantized planar
surface optics and a floating linear gravity-capillary mode proposal;
no certified smooth fluid solution. First room D0/D1 remains immediate.


### Checked clipping and source-only endpoint acquisition

See [controlling roadmap](../RTX_P0_ROADMAP.md), D6c checked
clipping/369 endpoint pull. PlaneDetector default uses checked
rational source-polygon clipping with conservative dyadic fallback;
new_with_method exposes the previous dyadic comparator.
new_selected avoids constructing dense detector-bin rows;
observe_rect consumes retained source-region summaries.
conditional_smooth_error and observe_smooth_rect require explicit
same-revision physical evidence, not a certificate of floating
modal samples. [Clipping control](tests/plane_clip_reference.py),
[regional control](tests/plane_region_reference.py) and
[viewed affine visual](tests/plane_clip.svg) with
[generator](tests/plane_clip_visual.py) were executed locally.
Native regressions remain unexecuted. Original native room gate
and optical-to-camera frame integration remain outstanding.


### Camera-conditioned caustic demonstration

See [roadmap](../RTX_P0_ROADMAP.md), D2/D3/D6c camera weld.
Source-only PlaneDetector, finite sampled thin lens, exact
integer receiver footprints, original Frame/ResidentView and
bundled CIE display admission. Native example (not executed here):

    cargo run --release --manifest-path native/Cargo.toml --example caustic_camera_demo -- caustic_camera_demo

Outputs colour and admission PPM for focused, defocused,
principal-shifted, moving and static states; prints separate
source, camera, acquisition and receiver-copy work. Unknown
is magenta, not an admitted physical colour.
[Exact reference](tests/plane_camera_reference.py),
[visual generator](tests/plane_camera_visual.py) and
[viewed reference](tests/plane_camera.svg) are committed.
Projection scale64 improves numerical reference admission;
not certified smooth fluid or native qualification.


### Progressive caustic camera and selective precision

See [controlling roadmap](../RTX_P0_ROADMAP.md), D2/D3/D6c
shared source/demand cut. The existing caustic_camera_demo now
writes progressive and precision stages, checks completed
shared/lattice equality and restores baseline before focus,
camera and physical edits. Reports positive/uncertain/dark
support separately with admitted counts and acquisition costs.
Native example unexecuted here. [Batch reference](tests/plane_batch_reference.py),
[lattice and precision reference](tests/plane_lattice_reference.py)
and [inspected progressive visual](tests/plane_batch.svg) are
locally executed/inspected and hash-verified. No native/continuum
acceptance or timing claim.


### D0–D3 local acceptance entry point

Run from the RTX checkout, with the existing native Rust toolchain
and local sibling dashiCORE checkout. No network access or CI is
used. See [qualification driver](qualify_native.py) and
[controlling roadmap](../RTX_P0_ROADMAP.md).

    python3 native/qualify_native.py --out /tmp/rtx-native-qualification-01

Choose a fresh output directory for every run; previous evidence is
never treated as a successful retry. Default per-stage timeout is
90 seconds (override explicitly with --timeout if necessary). Build
cache persists in the regular local Cargo target directories.
The driver checkpoints report.json, records logs and, where GNU
time exists, whole-process resource measurements. Both CPU demos
write their actual PPM images into the report directory. A missing
local CORE checkout does not prevent standalone camera execution,
but prevents the complete combined gate from passing.

D1 requires real nonempty admission; D2 checks 90% of confirmed-lit
plus uncertain camera support and 90% of geometrically resolved
room surfaces, excluding dark or escape as appropriate. D3 checks
scalar and cold camera replay, precision restore, static zero
acquisition/copies and nonvacuous matched room coverage. It does
not assert a speedup. Inspect native images, status masks, logs and
configuration before claiming performance. A nonzero exit or
incomplete report is not acceptance. Driver self-test:
python3 native/qualify_native.py --self-test.

Current environment preflight: cargo/rustc unavailable; D0
blocked and D1–D3 unexecuted. Independent numerical references
remain verified, not native evidence.
