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


## Discrete-to-wave weld and actual RTX lowering (2026-12-08)

Preserve the original physical transport objective; coherent field propagation is a further representation, not a replacement of incoherent radiance, specular unfolding or PRT. For a complete future-equivalent finite state s (including coherence mode, frequency, direction, polarization, material and geometry generation as necessary), aggregate amplitudes before applying the outgoing linear operator. For A the field propagator and Gamma the source mutual-coherence matrix, Gamma_out=A Gamma A*; detector intensity follows projection, not prior to it. Different incoherent modes add powers, not amplitudes. Nonfactorability: +1 and -1 have the same intensity but interfere with a +1 reference to give 4 and 0. Cancellation of a complete current-state sum does not license deletion of its dependencies under future edits.

New native wave_chart.rs implements checked Gaussian-integer complex aggregation on a supplied layered graph, retained prefix and transactionally recomputed suffix, plus weighted incoherent-mode power. For a graph with V vertices and E edges the forward propagation visits E edges and initializes V states; graph acquisition, integer bit growth and storage are separate. Forty repeated two-edge layers represent 2^40 histories with 80 edge evaluations, but this is a structured abstract control, not a physical scene speedup. Suffix replacement currently clones and validates the entire chart; work count is propagation only. A new angular_spectrum.rs supplies actual geometry-derived coefficients for a uniform periodic sampled transverse plane: A=F^-1 diag(exp(i z sqrt(k^2-kx^2-ky^2))) F, forward-decaying evanescent branch, radix-2 FFT O(N log N), O(N) transfer storage. No arbitrary geometry or continuum error receipt. Use actual DASHI resident Fourier owner for GPU lowering, not another FFT architecture.

Proof sibling RTXCoherentTransportExact.agda (PR #1588): original integer-pair carrier, scalar and quarter-turn linearity, complex multiplication by composition and sum, path-family aggregation theorem, phase-observation negative control. Source-authored only; Rust and Agda not compiled. Independent local Python model: 2000 exact graph/edit comparisons with explicit path enumeration; 384 finite plane direct-DFT vs NumPy FFT comparisons, max absolute error 1.5120243089790736e-14 and norm nonincrease in these fixtures. Not exact-head Rust or GPU tests.

Reverse from actual rendering P0:
1. Acquire beam/patch and direction/frequency state support with existing virtual geometry, optical chart and visibility frontier; extend to oriented planes and curved surface interval cones. Use region-to-region wave tracing (Steinberg/Pharr 2026) as direct comparator. For planar separable regions use sampled spectral chart; elsewhere derive local diffraction/scattering blocks with certified support and residuals. No supplied path-word enumeration as final acquisition.
2. Compose physical coefficients: calibrated optical path lengths, Fresnel/Jones interfaces, diffraction and angular transport, quadrature, spectral/polarization/coherence observation. For perturbation delta length, phase chord <= min(2,k|delta length|); for amplitude A and residual r, | |A+r|^2-|A|^2 | <= 2|A||r|+|r|^2. Sum certified field errors before intensity; account for cross terms or demonstrate incoherence. Periodic FFT requires padding/aliasing/window/continuum and rounding bounds; no scalar-to-vector Maxwell promotion.
3. Preserve reverse incidence of zero sums, old/new geometry support and every contributing operator, use actual defect identity Delta psi_next=A_new Delta psi + Delta A psi_old and sparse downstream propagation. Retained suffix implementation is only a first exact control, not full sparse update.
4. Lower resident hierarchy/frontier and FFT/sparse matrix blocks to Vulkan compute. RTX-capable devices use KHR ray query/pipeline for unresolved geometric witness acquisition; Polaris gfx803 uses compute BVH or advertised software RT only after capability and stability admission. Separate hardware traversal, shader coherence/SER, cache/reservoir baselines, and graph contraction. Include transfer acquisition, updates, memory, all GPU synchronization/presentation, p50/p95/p99 and matched quality; no hidden oracle.
5. Compare ordinary GI with optimized RTXPT (SHaRC/ReSTIR/SER) and compute software BVH; compare wave optical fixtures against direct quadrature and generalized-ray/elliptical-cone prior art. Native/proof kernel then local hardware qualification; no CI, no SLR changes. Do not claim full renderer completion or generic exponential savings.


## Regional acquisition and signed reopening continuation — 2026-12-08

Native region_transfer.rs derives the diffuse coefficient enclosure for parallel facing source/receiver rectangles at positive gap z. For every receiver point the source integral of V z^2/(z^2+|x-y|^2)^2 is enclosed by outward Q40 integer bounds; 1/pi remains separate. At blocker height t the entire segment footprint is ((z-t)R+tS)/z; strictly disjoint footprint proves clear against that blocker, full containment by one blocker proves blocked, otherwise unresolved. All blockers in the admitted model must be opaque rectangles parallel to the source/receiver in the open slab; unsupported geometry refused. Source subdivision splits largest bound width first without sampling any individual ray; all leaves are summed with disjoint interiors; budget exhaustion returns the enclosure and tolerance_met=false. Receiver-wide variation can prevent convergence, requiring receiver subdivision. Q40 arithmetic, finite coordinate range, and integer cell minimum limit remain explicit. No general oriented/curved/BRDF or multiple scattering claim.

wave_chart.rs now adds SparseResident: fixed-topology edge-slot weights and input edits, indexed outgoing dependencies, exact per-edge new product minus old product, sparse destination sums, retained zero/cancelled contributions, staged publication on arithmetic success. Topology insertion/removal outside existing slots requires rebuild; all layers are inspected and ordered maps incur cost; edge counts are not total time. No GPU run. Source-authored Agda operatorDefect/unchangedEdge in RTXCoherentTransportExact and projected segment monotonicity plus finite sum enclosure in RTXRegionalTransferExact. Continuum integration, signed translation, integer range and native correspondence still open; no kernel run.

Local independent Python model (native/tests/model_region_defect.py): 28,800 rational pointwise kernel enclosure comparisons, 1,800 regions; 4 fully blocked / 3,154 clear / 417 mixed individual blocker cases. 1,200 simultaneous source and coefficient edits match independent full small integer-complex replay at every layer; 57,315 affected edge visits vs 168,000 dense edge visits. This is an executed source-equivalent model, not exact-head Rust or GPU acceptance. No claim of universal speedup. Python complex values in this bounded fixture represent small Gaussian integers exactly.

Next single acquisition chain: (1) use shared projected support to construct receiver subdivision, indexed old/new blocker edit reopening, and source coefficient assembly into retained transport rows; (2) extend the source/receiver chart to general oriented geometry with conservative support and affine/interval quadrature; (3) acquire coherent regional kernels using existing sampled angular spectrum for separable planes, low-rank Helmholtz/Fresnel blocks with certified residual on eligible regions, and generalized-ray/elliptical cone acquisition from attributed Steinberg/Pharr where unresolved; (4) connect directional BSDF, material and coherence fibres, actual radiometric observer budgets and resident Vulkan FFT/sparse operators; (5) run native and Agda then target GPU matched-quality acquisition/update/total-frame comparisons. Existing prior-art sources and native/proof ownership retained. No SLR or CI changes.


## Conditional Shannon / acquisition comparator (2026-12-08)

Comparator for existing P0, not a new renderer objective or a codec-first detour. Recover merged Agda #177 (triadic gated support/sign factorization, https://github.com/chboishabba/dashi_agda/pull/177) and existing ResidualCodec/MultiscaleTheoremDepthRoadmap owners; exact factorization is not universal Shannon optimality. Classical source coding/rate distortion attribution: Shannon 1948/1959; Cover & Chiang, "Duality between channel capacity and rate distortion with two-sided state information" (2002), https://isl.stanford.edu/people/cover/papers/paper118.pdf . Rendering prior art: "Information theoretic refinement criteria for image synthesis", https://upcommons.upc.edu/entities/publication/a104705a-36d5-4d6f-9f40-de5328a7f7fa . Do not claim information-guided rendering itself novel.

Fix a finite declared ensemble of scene/edit worlds W, causal shared state S (including retained operator, geometry and known current queries), observer Q and deterministic quantized target Y=O_Q(W). For each shared state s, define the reachable output fibre F_s={O_Q(w):w admissible given s}. Lossless fixed-length worst-case description lower bound ceil(log2 |F_s|); expected prefix-code lower bound H(Y|S), achievable asymptotically under an appropriate source model. Under declared distortion d, conditional rate-distortion R(D|S)=inf I(Y;Yhat|S) over channels with E[d]<=D; finite worst-case alternative is log2 minimum covering number of reachable outputs by allowed distortion balls. Do not conflate expected and worst-case or assume iid pixels. If S includes the entire deterministic scene and observer, H(Y|S)=0 even though rendering may be computationally expensive. Source coding is not a ray/FLOP/time lower bound. For a fixed binary-query acquisition interface with no other unknown information, transcript must distinguish output classes; expected bits >= H(Y|S), worst-case >= ceil(log2 |F_s|), but permitted queries can force much higher cost. State full query interface and costs, compare oracle information bound separately from actual geometry acquisition and arithmetic. Do not count Monte Carlo noise as physical source entropy.

Use codec exact support/sign benchmark as a controlled ensemble: exactly r changed of N independently addressable binary-alternative observations, uniform supports/signs => log2 binomial(N,r)+r bits, ceiling for fixed length. N=2073600, r=20736 => exact 188261 bits, 0.0907894483 bits/pixel. This is a particular combinatorial ensemble, not a measured RTX entropy. If the same changed pixels are controlled by one unknown binary light switch, reachable output count <=2 and exact lower bound at most one bit; deterministic known switch => zero innovation. General geometry-bound output support must be derived from actual admissible states, not pixel count. For multi-view/relight define joint observer query family; fixed-view colour equality cannot certify transport equivalence.

Benchmark paired baseline and compiled paths at equal observer distortion: (i) output/residual entropy or exact reachable class count for finite fixtures, (ii) total serialized bits including support, signed payload, model/dictionary, initial geometry/transport cache and updates not shared by comparator, (iii) held-out causal cross entropy as model-dependent achievable estimate, NOT a universal entropy lower bound, (iv) actual acquisition work/query transcript bits, region bounds, terminal ray/edge counts, arithmetic, memory, setup and update costs, (v) total GPU frame/presentation time. Report amortized setup over stated horizon and persistent memory independently. For diffuse interval and coherent residual charts, bound the observer error before selecting refinements; compare candidate split by expected reduction in remaining observer uncertainty or certified error per incremental cost, without treating entropy reduction as a correctness proof. Separate screen residual bits, transport-state innovation bits, and query/compute costs. Reuse existing causal chart, wave and region owners; no SLR or CI. This ledger is a design comparator, not a native benchmark or a proof of global optimality.


## Superseding optimization clarification — computation first, full renderer side information (2026-12-08)

The physical scene-derived predictor is NOT new: original DASHI Docs/archive/domain-notes/LightCodecTransportDischarge.md explicitly identifies the renderer chart as a local physical transport closure and its residual as a light-transport defect; reuse must be receipt-gated and side information paid. Original paper-family PR #1567 head ab54d65a1bf84fcc8aa8a740f418d64986855d81 (Paper 1, Paper 8, Paper 0) already carries scoped coherent and finite transport consumers; exact no-dense-oracle wording not located in those inspected manuscripts. Retain the original no-hidden-residual target and the existing RTX roadmap's explicit prohibition of current-frame dense reference input. Do not promote a physical theorem from the analogy.

Codec donor audit: dashitest main compression/video_bench.py, compression/triadic_pipeline.md, video_bench_reuse.py, JAX/codec.py, compression/mdl_sideinfo.py establish actual YCoCg-R, signed temporal residuals, block translation search and 3x pyramids, balanced ternary planes, gated support/sign, spatial/temporal/cross-plane context rANS, NEW/SAME/REUSE dictionary experiments, motion/lag/quadtree MDL costs and GPU symbol interface. Similarity/affine parameter cost functions exist; not proof of complete warp implementations. Partial-plane hashes in inspected reuse experiments are candidate signatures, NOT full payload equality witnesses (require collision-safe validation before exact reuse). Current search did not verify full modern codec tool parity or later matched-rate receipts. Do not freeze the early 0.146 bpc experiment as endpoint or call it universal Shannon optimality.

Primary objective: minimize end-to-end computational acquisition/application/presentation at matched physical/temporal observer fidelity, explicit latency/memory/energy budgets and update horizon. Shannon and MDL are diagnostic/policy inputs, not the terminal objective. On horizon T account for setup/compile, auxiliary buffer production, geometry edits/AS builds, actual acquisition, arithmetic, memory traffic, synchronization, reconstruction and presentation. Distinguish throughput/latency/energy; do not sum overlapping GPU durations as wall time. Lower bounds tied to declared machine, precision, query model, output interface, precomputation/storage budgets. No unconstrained global computational optimum claim.

Side-information register (source-owned generation, availability time, cost and invalidation separately): engine object/instance transforms including previous pose, camera/projection/jitter, animation/skinning, geometry/meshlet/LOD and BVH refits, UV/texture/material/light/emission edits; V-buffer primitive/instance IDs and barycentrics, depth, world position, normals/tangent/roughness/albedo/metallic, motion vectors (surface, virtual reflected, refracted), disocclusion and reactive masks; direct and indirect radiance, throughput/PDF, hit distance, path-space layers, ReSTIR samples/weights, cache state, previous reconstructions, exposure, variance and temporal confidence; existing DASHI optical aperture charts, regional enclosures, sparse signed dependency graph, FFT transfer, incidence. Current-frame buffers are NOT free merely because an existing RTX pipeline generates them: charge acquisition or use equal shared externally supplied inputs; disallow expensive current-frame truth as hidden oracle. Surface motion does not imply specular motion or shadow correctness; offscreen blockers/light changes invalidate via old/new transport support, including zero/cancelled dependencies. Screen-space guides are observations, not proof of complete world state.

Primary actual comparators: NVIDIA RTXPT Design https://github.com/NVIDIA-RTX/RTXPT/blob/main/Docs/Design.md (V-buffer, layered path guides, SHaRC, DLSS-RR and ReSTIR fallback), NRD https://github.com/NVIDIA-RTX/NRD (motion, depth, normals, roughness, hit distance), NVIDIA primary surface replacement https://developer.nvidia.com/blog/?p=19536 (virtual motion through specular chains), Gradient-Domain ReSTIR PT https://research.nvidia.com/labs/rtr/publication/wang2026gradient/ (gradient sparsity and selective reuse), attributed classical temporal coherence https://doi.org/10.1111/j.1467-8659.2012.03075.x . These techniques already exploit scene-derived side information and structured reuse; compare incremental certified physical acquisition rather than claiming their invention. For RX580 use comparable native compute/raster/software BVH and declared supported features, no RTX hardware assumption.

Comparator ladder: pixel-only -> causal codec history -> same supplied motion -> same G/V-buffer guides -> same world geometry/edit stream -> same retained transport/prior computation. Report held-out conditional cross-entropy at each level using the same quantized observer, distinguish model mismatch from true entropy; incremental side-information production is charged. Record rate/distortion AND actual work/distortion frontiers. Static/camera-only/object motion/deformation/offscreen blocker/light-only/material-only/specular/disocclusion/frequency/coherence/adversarial edits. Separate initial acquisition, unchanged, sparse, dense and presentation passes. Output N explicit pixel writes has an interface-dependent Omega(N) write count even if innovation is zero; compressed resident blocks can avoid rewriting unchanged pixels but not magically remove a required full scanout. Use byte/word traffic and parallel critical path bounds where justified.

Exact finite discrimination control (local Python, exhaustive for n=16,64,256,1024,4096; 5456 hidden positions): one uniformly unknown active region among n=2^k; entropy k bits. Singleton membership questions require n-1 worst-case and (n-1)(n+2)/(2n) expected optimal count; exact half-region membership queries take k. At n=4096: 12 bits, 4095 worst singleton queries vs 12 region queries, singleton mean 8390655/4096. These are distinct admitted query interfaces with unit query count, not physical ray work or an assertion that every geometric region query is cheap. Region acquisition cost must be proven/measured. This is the direct weld from information bound to computational query geometry. No Rust/Agda/GPU acceptance in this clarification.

Next concrete implementation, no extra ontology: extend existing regional and optical support compiler to consume source-owned object/camera/material generations, retain primitive/barycentric and virtual reflected coordinates where available, use old/new swept support and reverse incidence before pixel writes, route current-frame V-buffer work through a costed acquisition action, then compare the full side-information ladder with matched-quality optimized baselines. Continue low-rank coherent kernel and resident Vulkan lowering under the same objective; entropy coding remains subordinate. No SLR or CI changes.


## Hyperfabric endpoint demand pull — original observer-conditioned transport weld (2026-12-08)

User-origin architecture: a pixel is the endpoint of a resolution-limited transport fibre/bundle, not an isolated point ray. Pull sensor footprint, time/spectral/angle and error demand backward through ordered interactions; return physical contributions forward. Original owners inspected: master Docs/bridges/ObserverConditionedTransport.md, DASHI/Physics/ObserverConditionedTransportBridge.agda, DASHI/Core/ConsumerRelativeReductionKernelExact.agda (stepCommutes, observationFactors, consumerFuturePreserved, ExactResidualReopening); Hyperfabric #1291 e637a9a2725d54ae538f9cc8be342d12a4db8d17 DASHI/Biology/SelfIndexingHyperfabricTetrationExact.agda (typed Path, transport, residualAt, resolutionAt), DASHI/Codec/IndexedCubeHyperfibreExact.agda (typed walk, endpoint/residual agreement and terminal reopen; explicitly no cross-index time law). Do not equate all optical footprints with the selected 3/6/9 cube or assume path-order commutation. No unmerged donor imports.

Existing optical_chart fixed mirror word and affine aperture proof is the exact first geometric carrier: pull an entire sensor tile through the composed unfolded transform and intersect each ordered aperture; retain clipping, blocker incidence and rejected/unresolved support. General oriented geometry, aperture crossing, glossy/volume branches, caustic singularities and coherent interactions require certified additional regional branches, not a single ray or monotonic resolution assumption. Local footprint differential J and covariance J Sigma J^T (linearization only); curved/nonlinear map remainder bounded or refine. A magnifying mirror may demand finer source detail; rough reflection may reduce angular bandwidth, but small bright/occluding features or phase can remain observable. Source LOD is not fixed by projected area alone. Classical prior art: Igehy, Tracing Ray Differentials (1999), DOI 10.1145/311535.311555; Amanatides cone tracing (1984); Akenine-Moller et al., Texture Level of Detail Strategies for Real-Time Ray Tracing (2019), https://research.nvidia.com/publication/2019-03_texture-level-detail-strategies-real-time-ray-tracing ; Akenine-Moller et al., Improved Shader and Texture Level of Detail Using Ray Cones (2021), https://jcgt.org/published/0010/01/01/ ; Boksansky et al. refraction ray cones (2021), https://research.nvidia.com/publication/2021-08_refraction-ray-cones-texture-level-detail ; Veach path-space measurement/adjoint transport (1997). The distinctive candidate weld is persistent future-safe residual-bearing indexed transport and acquisition, not invention of footprint tracing or adjoints.

Native wave_chart.rs 3d68367baa2824b09d1d8e9d0fd7d07f0a53942d: PullIndex builds incoming incidence on an immutable acquired layered chart; endpoint pulls exact bilinear detector row c back using c_i=c_(i+1) A_i, without evaluating source amplitudes or enumerating path words. Structural edges/sources include all reachable zero slots and cancellation, coefficient support only nonzero entries; observe acquires only nonzero coefficient source values. source_error_bound uses checked integer sum ||c_j||_1 eps_j. Fixed-chart row identity follows associative/distributive finite algebra (existing RTXCoherentTransportExact); Hermitian adjoint equivalent after conjugating row; amplitude detector followed by power, not an intensity-linear assertion. Separate independent coherent modes. For operator changes, old/new incidence must reopen even presently zero coefficients; row cache must be bound to chart version and observer; returned rows are snapshots, not dynamically invalidated objects. Build and acquisition cost included, not omitted. Local independent small Gaussian-integer model: 1200 exact detector equalities and 1200 L1 residual inequalities; 19912 structurally reached edges vs 150000 complete edges on seeded n=16, depth=5, 25 edges/layer random fixtures. Python model only; no native compiler or Agda/kernel/GPU execution. No full scene speedup.

Error control for fixed operator Y=<g,L>: local unresolved source block B with certified residual norm eps_B incurs <=||g_B||_* eps_B; sum over blocks and add operator, quadrature, geometry and coherent intensity error. Coherent detector intensity uses |a+r|^2-|a|^2 bounded by 2|a||r|+|r|^2. Pullback of observer sensitivity through operator adjoint gives resolution-weighted dual demand; structural support still needed for future edits. For joint observers use max/weighted norm or shared row subspace with certified residual; no per-pixel duplicate row explosion. Observer-equivalence only under declared query/action horizon; future changes reopen fine residuals. Next concrete weld: source-owned pixel/tile footprint and multi-bounce exact aperture clipping, geometric source region address and conservative weighted bounds before evaluating source texture/material; share overlapping demands across pixels, use indexed old/new edits, low-rank/coherent regional kernels and GPU resident sparse operators. No dense current-frame reference oracle, no SLR or CI.


## Full-pipeline virtualized transport / source-directed coarse section access (2026-12-08)

User-origin clarification: Nanite-like virtualized resolution across physical transport, not polygons alone. Compare Epic Nanite virtualized geometry and working with Nanite content (screen-driven hierarchy), virtual textures and Lumen as distinct established systems; classical Igehy ray differentials, NVIDIA Akenine-Moller ray cones, Suykens/Willems path differentials (https://graphics.cs.kuleuven.be/publications/PATHDIFF/), hierarchical radiosity and multiresolution operator representations are prior art. Not a claim of invention of screen-space LOD or complete engine replacement.

Do not rebuild pullback/sheaf machinery. Master inspected LocalFibreHyperfabricExact (TypedHyperfabricCore vertex/edge stalks, compatible sections, local refinement and ordered crossings); LocalGlobalBundleGluingExact (StageValuationBundleAtlas.BundleSheaf compatibleLocalFamilyGluesAndRestricts); JInvariantSheafHyperformAdmissibleDescentExact (ChartRestrictionCategory, PresheafInterface, CompatibleOverlap, admissible gluing and Base369 coarse/fine self-pullback); earlier #1291 indexed residual reopening. Coarse optical section is a consumer summary over a cover, not literally a sheaf by mere nesting; restrictions and overlap compatibility must be witnessed. Pullback of demand, pushforward/aggregation of measured contributions, gluing of compatible local sections are different maps. Existing native virtual_geometry.rs radix-3 shared DAG and observer patch/palette certificates remain the geometry owner. No new ontology.

For affine footprint F, observer sample spacing h and map Jacobian J, source footprint axes scale with singular values of J times h; allow direct coarse filtered source accesses at corresponding footprint resolution, not an arbitrary point downsample. Nonlinear remainder, anisotropy, texture/BRDF/spectral variation, visibility and coherence can require further refinement. Joint pixel tile demand must retain distinctions among endpoint samples unless certified equivalent; don't conflate tile average and per-pixel image. For linear fixed transport, local block mean xbar is sufficient if observer weight is constant there. In general sum g_j x_j = xbar sum g_j + sum (g_j-gbar)(x_j-xbar); bound the latter by Cauchy-Schwarz or certified residual norms, retain signed cross terms and ordered interactions. A coarse source summary is an addressable section and optional residual/child references, not a request to compute descendants each frame. Source summary construction/cache/edits and traffic charged separately; if only raw fine source is available, direct coarse query is not free.

Native optical_chart.rs commit 03635ab923e877a5cc7085c7d681ce43c48f9fd7 + private footprint accessor followup: uses existing affine whole-tile admission, final unfolded reflection chart and exact rational corner coordinates. pull_source_box supports continuous uniform rectangular direction footprint (caller provides actual edges, not inclusive pixel-centre semantics), fixed axis-aligned mirror word, fully visible emitter perpendicular to z, source square 3^depth and integer texel boundaries. Affine constant Jacobian yields exact uniform source box mean, constant mirror throughput applied as rational at end. Refuse mixed visibility, oblique emitter, fractional boundary or invalid depth. SourceBox.filter traverses only boundary radix nodes, directly reads source-owned RGB sums for fully contained nodes, never their descendants; budget failure refuses rather than inventing result. Source callback must supply exact sums on same emitter/version/texture with parent=sum of nine disjoint children; range check is NOT provenance validation. Returned numerator/denominator exact. Native Rust fixture mirror z=3, emitter z=-3 virtual z=9, depth8 full 6561^2 footprint uses one source callback if summary exists; one child region also one read plus hierarchy tests. Not a general physical observer or arbitrary fractional filter. Source model independently executed locally: 1500 random aligned rectangle sums match summed-area direct reference, 204671 summary reads vs 1146807 fine texels, 13 root accesses depth0..12, 500 exact reflection coordinate controls. Model only, no rustc/cargo or Agda/GPU acceptance. Actual source hierarchy generation, revision binding, shared multi-endpoint frontier and update invalidation still to wire.

Next: source-owned hierarchical sections (lazy/direct coarse producer or prefiltered persistent source with versioned parent-child compatibility; no dense reference runtime input), geometric footprint selection per endpoint/tile, shared demand union with restriction and exact overlap-safe ownership (avoid double counting); upgrade to fractional/anisotropic and general oriented/curved/BRDF/wave operator bounds; old/new support and cache invalidation; low rank/coherent and resident Vulkan lowering. Computational optimality at matched observer fidelity remains P0, Shannon subordinate. Benchmark Nanite+Lumen/optimized RTXPT where appropriate, source build and presentation included; no universal subpixel or polycount-independent theorem. No SLR or CI.


## Correction: pre-existing multiscale transport and restriction owners (2026-12-08)

Supersedes any wording implying that restriction, reopening, scale-indexed operators, or observer-conditioned multiscale transport need to be invented. Master and target-branch source audit: DASHI/Core/MultiscaleMDL.agda owns project/lift/project-lift, ResidualCodec and join-split, KernelTower.project-kernel; DASHI/Foundations/StratifiedResolutionTowerExact.agda owns inverse systems, movable coarse/fine cuts and stratified fibres; DASHI/Core/CoarseFineRelativeFibreExact.agda owns exact reopening and coarse dynamics/consumer factorisation; DASHI/Foundations/RecursiveRadixHypervoxel.agda owns arbitrary-rank addresses, coarsen/fineBlock/joinAddress/SubSuperVoxel, SiblingAggregation, CrossObjectJoin; DASHI/Core/ApproximateMultiscaleNaturality.agda owns bounded scale commutation and additive metric error; src/DASHI/Physics/ObserverConditionedMultiscaleTransport.agda (blob 2e5d10b2ed5099bd6e4b8b7152f6a0b8b569765a; same on target) already owns MultiscaleObserverSystem, projection-is-observer-equivalent, ObserverConditionedResidualMDL, ObserverKernelTower and CrossFrameMultiscaleTransport. Its observation stability is a supplied premise, not a physical fidelity theorem. DASHI/Programmes/RTXLightTransportRefinementExact.agda owns iterated observation-preserving refinement. Existing weighted averaging/pullback/orthogonal split owner DASHI/Analysis/WeightedCoarseFineOrthogonalExact.agda (df48ffeb, target available) and DASHI/Physics/Common/CoarseDynamicsCommutatorExact.agda (bc05d2ff, target available) own adjoint pair, P,Q, zero residual mean, orthogonality, defect square and neutral-residual implies exact commutation. Preserve their original Mallat, Bogachev, Kato-Ponce, Feshbach attribution. Fourier #1576 at 723c632ef195246907b1ed9fb4d1ed90f606ff7c actual GeometricFourierCoarseFineMaskExact proves arbitrary finite constant-weight sum factorisation and exact sum/tail reopening; donor not silently imported.

Native existing transport.rs Kernel already has contractive RGB diffuse recurrence, layer access, infinite_model_error_bound, refine_to_error with paid row budget and admission, sparse geometry/emission update and LitView delta publication. virtual_geometry.rs native rank-3 DAG, optical_chart.rs whole-tile aperture and SourceBox direct coarse summary, operator_chart.rs ordered composition and scalar factor groups, wave_chart.rs finite sparse and endpoint pull, angular_spectrum.rs FFT diagonal propagation remain owners. None alone establishes a complete multiresolution light-transport engine or direct access to every coupled scale.

Concrete source instantiation (Agda commit aec89cd55526f45606a826a613635a3e9f11cd98, DASHI/Programmes/RTXTwoCellOperatorInstanceExact.agda): reuse original weighted two-point averaging and DefectControlledSquare on actual arbitrary rational 2x2 linear transfer A=[[a,b],[c,d]]. With R=(1/2,1/2), L=(1,1)^T, A_c=RAL=(a+b+c+d)/2, exact RA x=A_c R x+((a+c-b-d)/2)*((x1-x2)/2). Uniform-source defect neutral gives existing exact commutation theorem, original averagePullback supplies liftRestricts. Source-written, not Agda kernel accepted. Local independent Python Fraction exhaustive 5^6=15625 cases a,b,c,d,x1,x2 in [-2,2] passed; 10800 had nonzero commutator residual. Neither local cargo nor Agda available; no GPU/CI. No native code change in this audit. General linear identity R_out A x=(R_out A L_in) R_in x+R_out A(I-L_in R_in)x; source/target scale may differ; do not drop cross-scale couplings or assume composing compressed steps equals compressing full composition. Existing owner identities govern this; physical operator acquisition, actual weighted norms and persistent source summary generation remain unpaid.

Actual remaining RTX P0 narrowed to: (1) connect source-owned versioned physical summary producers to existing direct hierarchy addressing, (2) construct actual coarse transfer blocks and certified off-diagonal/commutator residuals from geometry/material/wave, with independent spatial/angular/spectral/time indices and no dense-reference runtime oracle, (3) unify native shared demand/old-new incidence and sparse update across existing owners, (4) qualify native and formal source, resident Vulkan, matched-quality total cost versus optimized RTX/Nanite+Lumen comparators. No new generic formalism, no SLR. Computational optimality remains controlling, information/MDL subordinate.


## P0 actual source-owned sections and coarse regional physical transfer (2026-12-08)

Reuse existing restriction/lift, residual and mass-enclosure owners; no replacement abstraction. SourceTexture in native/src/optical_chart.rs (d481d582514845ed3eaa8d2d85c2adaa6fd1b879, followup 4d22d42f6e6d598474096ff22d3f2777008945e3) specializes existing virtual_geometry backward-only grammar to rank-2 uniform/9-child sections. Bottom-up exact integer sum for intrinsic height h; at placement depth d>=h scale by 9^(d-h). Source-owned exact summary, not a caller-supplied unverified callback. Query directly follows the addressed prefix; uniform nodes terminate early, no fine materialization. SourceTexture.edit_texel path copies one placed texel's ancestors, not every occurrence of shared grammar; <=depth+1 appended sections, generation increments on actual change. Explicit capacity, no GC yet, source construction O(grammar size), no claim cheap acquisition of arbitrary unstructured textures. SourceResident borrows immutable optical Chart, owns SourceTexture, compiles each fully admitted aligned footprint through existing SourceBox.filter. Per-batch cache deduplicates exact source-cell reads, per-endpoint disjoint covers preserve distinct weights and outputs; reverse incidence on source cells. Edit probes only changed texel's ancestor addresses, stages signed numerator replacements for each affected endpoint, then commits source path and rows. No geometry rechecks needed for source-only edit. Geometry changes require releasing resident and rebuilding; fractional/oblique/mixed visibility still refused. No claim of multi-chart global cache, adaptive observer footprint acquisition, or old/new geometry delta qualification. SourceBatchWork separates geometry counts, cover tests, references, unique reads, actual node visits; edit reports new nodes, lookup counts, old visits, affected rows. Initial grammar construction not measured in reported model work.

Native region_transfer.rs 792889db09fbff1d2b65c71d49cfb419654ee942 acquire_textured consumes the same source-owned texture. Parallel facing rectangles, integer-aligned piecewise constant RGB source, opaque parallel blockers, fixed geometry. For each cell area a and nonnegative exact source mean m=sum/count, existing regional Q40 bounds l,h enclose a times pointwise kernel extrema; weighted integral belongs to [floor(l*m),ceil(h*m)]. This is valid for arbitrary correlated fine texture and transport weights, not a mean-field substitution. Source mass zero or wholly blocked gives exact zero (blocked requires no source read). Best-first 9-child refinement by maximum channel interval width; budget returns sound non-admitted interval if needed; unit-cell residual and receiver variation can prevent tolerance. Receipt contains source generation, geometry/blocker work, source reads and visits, tolerance. Source placement mapping supplied by caller; generation is local, no cross-owner receipt authentication. Integral omits 1/pi like original region owner, byte radiance units, no general BRDF or multi-bounce claim. Quotient/remainder multiplication avoids intermediate product overflow; existing bool conversion made explicit. Existing formal RTXRegionalTransferExact extended fe8b3bd51a9ef49f999814c435b6420809045d90 with MassPoint, massTotal, weightedTotal, massLower/massUpper/massEnclosure reusing scaleBound and mergeCoefficients. Finite nonnegative numerator proof, not continuum or fixed-point lowering proof; source-written, kernel unavailable.

Independent local Python script native/tests/model_source_weld.py 8ad9d1197210ac5993f258c696e5e15660654311 mirrors DAG placement/cell sums, single-leaf edits and exact rational regional point quadrature. Actual run: 120 ensembles, 2400 initial plus 19200 after edits = 21600 endpoint sum equalities; 960 edits; 96713 initial source-cell references vs 54509 distinct within-batch cells; 3473 affected rows vs 19200 full row updates. 400 regional fixtures with 800 coarse/fine enclosure comparisons to independent four-point-per-texel quadrature, 31 completely blocked roots. Not continuous quadrature accuracy or compiled Rust/GPU performance. No cargo/rustc/Agda available, no CI or SLR changes.

Next same-object P0: fractional/anisotropic source footprints, source section range/phase and weighted spectral error, direct low-rank coherent regional operator acquisition, shared receiver/operator demands and old/new geometry incidence (including zero dependencies), resident Vulkan lowering and matched-fidelity measured compute frontier. Current two physical consumers share source representation, not yet a unified complete physical operator graph. Keep source build/memory/update/presentation cost explicit; no dense rendered reference runtime input. For coherent field, source RGB sums alone insufficient; use original signed/complex wave and Fourier owners, not a scalar radiance substitution.


## Literal physical optics reconciliation and coherent regional acquisition (2026-12-08)

Recovered original optics owners on master: DASHI/Physics/Optics/GeometricalOpticsRefractionLensPrismExact.agda (Snell/critical/dispersion/lens receipts); FresnelAngularSpectrumPropagationExact (same-geometry, wavelength, distance and field validity receipts); DiffuserPhysicalForwardWeldExact (same detector encoder); FourierPixelBidirectionalExact (phase/intensity separation, finite quadrature); OpticalPhenomenaKernelBridge (physical regime/material/boundary source ledger); DASHI/Physics/Closure/LightTransportFibreClosure (geometry/material/spectral/visibility fibres, mixing modes and closure gates). StationaryPhaseMirrorGratingToyReceipt canonical compiler uses unit placeholders; not a numerical physical implementation. Do not conflate candidate receipts with solved optics. Closed donor PRs #1111 (6a8476fe), #1272 (c008ef39), #1475 (97522840) inspected. #1111 body reports real Waller PSF source H finite audit (44/44 numerical depth rank, condition 255.2689), not all-scene injectivity. #1272 source finite phase-sensitive Fourier control; #1475 actual script scripts/check_optical_moire_full_maxwell_propagation.py (blob 97a4d1793e016a65d8e4bbf50c648c5fba4831e7) constructs longitudinal E, B=k×E/omega and checks all four vacuum Maxwell residuals, selected synthetic parameters, not measured device calibration. Original optics authors retain attribution: Dev and Shen DOI 10.1038/s41377-026-02533-w; Glauser et al DOI 10.1038/s41586-026-10681-7. Active Fourier #1576 at 723c632e owns selected outputs/radix/Fourier rechart; no silent transplant or duplicate production FFT.

Native angular_spectrum.rs 2830c10f8ace6e400c5787a6748a9a2d5f1a63cc adds RegionalWave on the same scalar physical wavelength/distance carrier, distinct free-space half-space vs existing periodic PlaneChart. First Rayleigh-Sommerfeld kernel H=-(1/2pi) d_z(exp(ikr)/r), exp(-i omega t), z>0; classical source context https://doi.org/10.1515/nanoph-2020-0348 and https://arxiv.org/abs/2111.06951 ; Fresnel/Bluestein comparator https://doi.org/10.1038/s41377-020-00362-z ; directional low rank is prior art https://www.sciencedirect.com/science/article/abs/pii/S0021999111001021 . Coaxial parallel rectangles; dimensionless q=kz, s=|x-y|²/z², normalized RS after removing carrier exp(iq) and scale k/(2pi z) is exp(iq(sqrt(1+s)-1))*(1/(q*(1+s)^(3/2))-i/(1+s)). Fresnel normalized kernel -i exp(iq s/2). Exact phase distance remainder z+s_phys/(2z)-r=s_phys²/(2z(r+z)²)<=s_phys²/(8z³), s_phys=|x-y|². With S=max s, base normalized pointwise error <=1/q+S/(1+S)+min(2,q*S²/8). Separate source/receiver quadratic chirps and cross exp(-i(t_x u_x v_x+t_y u_y v_y)); degree m Taylor remainder <=tau^(m+1)/(m+1)! with tau=t_x+t_y, t_j=q*a_j*b_j for normalized half widths and normalized coordinates in [-1,1]. Rank upper count (m+1)(m+2)/2, geometry-only minimal degree within this expansion and max_degree<=32, tau<=16, q<=1e12. Refuses when tolerance cannot be paid; no global optimal rank claim. Source moments acquired once in O(Nr), observer O(r) per endpoint, carrier and physical normalization restored before returning amplitude. Source currently finite already acquired complex weighted samples, not source-owned multilevel moment generation yet. For analytic pointwise kernel error epsilon, field error <=epsilon*(k/(2pi z))*sum |weighted source amplitudes|; intensity error 2|approx|e+e². This is analytical exact-real error evaluated in f64, not outward rounding certificate, continuum quadrature, arbitrary visibility, or vector diffraction validation. Near-field/large-angle/high-rank fallback must use existing physical producer or further certified geometry subdivision, not pretend zero. No claim that free-space RS equals finite periodic FFT.

Native angular_spectrum.rs 1a69713c35053e3b0bf9707fe939936012fe2700 adds VacuumModes, directly supplied TE/TM coefficients and selected Fourier bins, same signed_bin/Complex/fft2 owners. For K=(u,v,w), w=sqrt(1-u²-v²) outgoing or positive imaginary evanescent; s=(-v/t,u/t,0), p=s×K, t=hypot(u,v), normal-incidence basis explicit. E=a*s+b*p, cB=-a*p+b*s; K·K=1, K·E=K·cB=0, K×E=cB, K×cB=-E in complex bilinear algebra. No division by kz, grazing allowed; no physically unsupported deletion of evanescent modes. Forward phase/decay; direct selected endpoint O(M), grid inverse original FFT for six components, normalized spectral coefficient convention explicit. E electric norm squared not general irradiance. Homogeneous monochromatic vacuum, selected source spectrum supplied, no full material Maxwell solver, arbitrary scene acquisition, or sparse truncation error theorem. #1475 tangential-field method divides by kz for propagating support; TE/TM parametrization removes grazing singularity when TE/TM are the source coordinates, not an assertion arbitrary tangential source can be inverted.

Local independent executed models: native/tests/model_regional_wave.py commit d228480dd793125e3d9f1ea57bc559f5719e1918: 208 admitted /32 refused geometric cases; 638976 kernel pair checks, 9984 coherent endpoint checks; max detector error/bound 0.24652786942502092; median rank 3, range 1..325. Dense pair count 638976 vs 252784 source+endpoint moment terms (2.52776x count ratio, not timing; some admitted high rank cases more expensive, no optimal cost selection yet). native/tests/model_vacuum_modes.py 5621505c2a808afac9325249e0d60c23ddab3098: 3127 mode checks (1878 propagating,23 grazing,1226 evanescent), 960 direct vs FFT endpoint checks; max normalized Maxwell residual 1.3068811661203087e-15, max complex component endpoint discrepancy 1.120344752080919e-12. Python/NumPy controls, not native execution. Formal RTXCoherentTransportExact extended 3b21133c6018f97fe488270d0cdb24ad0a43d2f8 with rational phase numerator identity and vector double-cross first-component polynomial identity (cyclic rest), source-written not kernel accepted; no analytic norm proof claim. No rustc/cargo/agda available in current container; no CI or SLR changes.

Next P0: integrate geometry-side source phase/moment producers and radix restriction, persistent cross-region source moments and chart revisions, optical fractional/anisotropic footprints and actual Snell/Fresnel material and aperture admission, receiver hierarchy and mixed coherent/incoherent observation with declared detector model; use actual work-cost selection including fallback for high ranks; old/new geometry support; Vulkan resident Fourier and sparse execution, local exact-head compilation and matched-fidelity timing. This advances scalar regional and selected vector physical acquisition, not a completed optical pipeline. Continue original no-dense-reference and full side-info computational optimality target.


## P0 source-owned coherent moment restriction, signed edits, and same-target cost selection (2026-12-08)

Reopened #6 at 4c402fc1 and #1588 at 7d40a4bb. Reuse previous literal RS/Maxwell angular_spectrum owner, existing SourceCell radix address, RecursiveRadixHypervoxel, MultiscaleMDL/CoarseFineRelativeFibreExact and Fourier #1576. Existing BishopExponentialBinomialCoefficientExact (blob 9a859cd7) and BishopExponentialCauchyProductExact (117a4bd2) own general binomial/exponential coefficient machinery, not a ready native wave moment producer. External provenance: Engquist & Ying, Fast Directional Multilevel Algorithms for Oscillatory Kernels, DOI 10.1137/07068583X; Fast Directional Algorithms for the Helmholtz Kernel, https://web.stanford.edu/~lexing/Wave07Long.pdf ; classical multipole moment-to-moment translation and polynomial Fresnel methods, https://opg.optica.org/ol/abstract.cfm?uri=ol-47-15-3776 . Not invention of FMM, polynomial diffraction or binomial translation.

Native angular_spectrum.rs caf57c81055ca803bec68e136f4411919713eed3: MomentSource uses immutable backward-only complex uniform/branch grammar, caches normalized unchirped polynomial moments M[p,q]=mean(f*u^p*v^q) on reachable (grammar node, placement height), local coordinates texel centres in [-1,1]^2, plus mean abs(f). Child local coordinates map via u_parent=(2i-2)/3+u_child/3 and analog y. Parent M is mean of 9 translated children; affine-power coefficients generated by multiplication recurrence, separable translation T_x M T_y^T, no expanded source scan for compressed grammar. Each summary holds (degree+1)^2 complex values, degree<=24, depth<=12, 2M cached complex values budget, actual translation terms and cache hits reported. Same aligned SourceCell directly reads local moments and L1. Does not identify a complex mean with a nonnegative radiance mass. Source grammar construction is paid; arbitrary dense field can have large grammar/cost. Native moment producer shares address convention, not yet a common generic RGB/complex DAG implementation.

RegionalWave.moments_from_section contracts the unchirped moments with Taylor source-chirp polynomial exp(i*(a_x*u²+a_y*v²)), a_j=q*width_j²/2, tau=sum a_j. Minimal chirp degree within stored degree/range (cross degree+2m<=source.degree), real-phase Taylor tail eta<=tau^(m+1)/(m+1)!. Chart cross error epsilon already bounds original normalized RS-vs-separated model. Product correction <=eta*(1+epsilon) since cross polynomial magnitude <=1+original cross tail<=1+epsilon. Final analytical field bound=(epsilon+eta*(1+epsilon))*mean_abs(f)*total_quadrature_weight*k/(2pi z). Restores common phase, retains complex signed sums. Explicit total equal-sample quadrature weight and caller weld cell physical centre/half widths to chart; not a general off-axis chart or continuum quadrature guarantee. Cached moments independent of wavelength/receiver geometry; chirp contraction paid per query, no per-texel visit. RegionalMoments is immutable snapshot; after edit caller must reacquire, no automatic invalidation yet. Analytic bound evaluated in f64 excludes machine roundoff; not certified outward interval.

Native d4b5e814cd38875e6c555c8fe98d9a5cf32bcc4f adds MomentSource.edit_texel: local placement path-copy, stage all ancestors, update each local M by delta_f*u^p*v^q/9^h, recompute L1 from nine children, checked capacity/generation, preserves unchanged shared placements. At most depth+1 new sections and depth*(degree+1)^2 corrected moment coefficients, no subtree re-evaluation; repeated f64 signed updates require roundoff/refresh policy, old sections retained (GC pending). No multi-chart dependency graph automatic refresh. observe_regional_batch selects same finite free-space RS direct versus separated using arithmetic term-count proxy min(NP,r(N+P)) among admitted routes; direct fallback evaluates literal normalized RS with stable sqrt phase difference, refuses invalid range. No periodic FFT substitution (different target), no hardware-calibrated cost optimality, direct branch model_error=0 excludes numerical and quadrature error. Native unit tests authored, not executed.

Independent local Python/NumPy model native/tests/model_coherent_source.py 5d9ad42d1bfe12be8bdb0f059c8b44ab1ffc1e35 actually run: 60 source grammars, 87120 coefficient comparisons, 300 subsection queries, 360 root signed edit comparisons, 480 scalar diffraction endpoints; max coefficient discrepancy 1.6504651808933464e-15, max detector error/bound 0.061201281564592355. 894 initial cached summaries vs 110700 represented texels in small fixtures (different cost units); uniform depth8/12 9/13 summaries for 43046721/282429536481 represented texels, exact normalized mass and second moment controls. Model checks root edits, native placement path-copy source-written with unit test, not independently native executed. No claimed walltime speedup. Formal RTXCoherentTransportExact d11fa610eb518d3ccd9fe75781bebdc8d72ed017 adds arbitrary-degree rational affine coefficient evaluation recurrence coeffsExact (Horner, evalScale/evalAdd/evalAffine) and fixed linear momentSourceEdit reuse. Source-written, kernel unverified, full 2D weighted gluing + analytic bound + rounding correspondence separate. No cargo/rustc/agda available, no CI/SLR.

Next P0 actual remaining: bind section physical placement and source generation to shared chart demand/resident invalidation; off-axis regional coherent expansion and subdivision (keep literal RS target, no periodic substitution), full weighted gluing and analytic/machine error lowering; fractional optical footprint and physical Snell/Fresnel materials; unify source and geometry incidence across optical/diffuse/coherent and temporal operators; resident Vulkan selected Fourier/sparse transport, exact-head acceptance, calibrated cost selection and matched-fidelity end-to-end benchmarking. Source hierarchy and scalar regional acquisition are no longer unimplemented; keep computational optimality controlling, no dense reference runtime oracle.


## P0 complexity comparator — NVIDIA RTXPT 1.9 / RTXDI 3.2 and existing Fourier/Helmholtz owners (2026-12-08)

Do not claim NVIDIA is inherently superlinear in output pixels: with fixed internal/display ratio, bounded per-ray traversal/shading, bounded path and reuse work, and scene-update costs no larger than O(n), RTXPT can already be Theta(n) for explicit frame output. Distinguish display n, internal m, traced fraction f, primary/delta prepass work, path/shadow rays, cache-update paths, acceleration structures, light sampling, neural reconstruction and presentation. Source: https://github.com/NVIDIA-RTX/RTXPT/blob/main/Docs/Design.md and https://github.com/NVIDIA-RTX/RTXPT/releases ; November 2026 https://developer.nvidia.com/blog/whats-new-for-game-developers-ai-animation-and-rtx-tools-2/ (RTXPT 1.9 / RTXDI 3.2). Main path pass f in {1/4,1/2,3/4,1}; primary and pure delta continuations are in separate V-buffer prepass; SHaRC update one path per 4x4 internal block, early cache termination. Not a universal ray count or speed. ReSTIR and cache reuse, adaptive light sampling, SER, OMM, CLAS / Mega Geometry, DLSS-RR count as baseline, not omitted. Strong adjacent research comparators: https://research.nvidia.com/labs/rtr/publication/wang2026levelofdetail/ (LoD-aware path reuse, July 2026); https://research.nvidia.com/labs/rtr/publication/wang2026gradient/ (gradient-domain reuse); https://research.nvidia.com/labs/rtr/publication/lin2026restirptenhanced/ ; https://research.nvidia.com/labs/rtr/publication/steinberg2026pathintegral/ (wave region-to-region elliptical cones). No claim these are all integrated in one shipping pipeline.

Hyperfabric target T = O(n + setup/H + paid edit work + paid unique frontier acquisition + sum of retained application costs), H amortization horizon. For a finite observer/source DAG, topological application with constant-size payloads costs O(V+E+n); variable ranks and bytes must be charged, as must graph/index acquisition and exact old/new invalidation. A full screen radix-9 tree with L leaves has (9L-1)/8 nodes, but that alone does not bound joint source-receiver interactions, rank, lookup cost or path branching. Genuine P0 theorem: at declared error, sum of weighted paid interactions, discovery and updates <= C*n over declared admitted scene family/horizon, C independent of hidden fine G. More useful than claiming a different exponent: physical work can be O(k+delta) with k<<n on reusable scenes, while explicit output remains Omega(n). Lower control n=1, arbitrary G independent unseen contributors needs Omega(G) raw acquisition absent aggregates/change receipts. No unconditional optimality.

Recent owners inspected: dashi_agda #1576 723c632ef195246907b1ed9fb4d1ed90f606ff7c (selected Fourier, mixed radix, conductor/quotient, CRT/chirp and rechart); dashiCORE #5 ef87b6813d204cd4d52a68ce25ac0fa4ea9e1d17 actual gpu_dashi_selected.py (literal backward CT DAG, deduplicated stage predecessor addresses, preserves consumer order, conservative metadata/traffic selector vs full + gather, dense inputs still needed for one generic Fourier output), gpu_dashi_cached_query.py (retained exact tensor/extension partition binding), gpu_dashi_spectral_delta.py (balanced-trit tensor phase/sign prediction plus explicit sparse corrections; not ordinary cyclic complex FFT, make_receipt scans source unless producer supplies changes). docs/DASHI_FOURIER_NATIVE_P0.md and formal roadmap include resident Vulkan, strict VkFFT gate and extracted host constructor tests; no compiled GPU speed claim. Existing selected FFT and resident plans should be reused, not a competing FFT; direct field selected modes, low-rank regions and periodic FFT are costed alternatives only when same target/boundary/sampling held. Dense arbitrary N-input Fourier remains O(N log N) conventional route; selected output cut can be O(N log(2+k)) upper for bounded radix balanced transform with k outputs (sum live nodes <= sum min(N,k*b^j), not necessarily optimal and full metadata plan creation charged), one fresh arbitrary output Omega(N). Known sparse changes d and retained k output bins admit O(d*k) correction and exact cyclic shift phase O(k) (ordinary complex floating implementation needs numerical qualification, existing tensor trit delta distinct). If quotient factorization or support reduces actual input to q, cost depends on q, not original N, under exact source-owned receipts.

Helmholtz master DASHI/Physics/ShiftDiscreteHelmholtzSurface.agda blob 45f20bd0 defines finite negative Laplacian eigenmode and residual, and ShiftWaveRefinementHierarchy blob 0dfe9421 gives 3-to-5 embedded stencil consistency on lifted fields. Not continuum outgoing Green's function, general spectral completeness, high-frequency directional FMM or residual stability. Combine literal physical RS/Maxwell optics and recent Fourier owners; need same discrete operator, boundary/radiation condition and stability (norm of inverse or suitable goal adjoint), source/receiver block directional residual and total interaction count. Near resonance small PDE residual need not imply small observer error. Off-axis phase extraction around centre separation d, H=(I-uu^T)/R for norm Hessian, u=d/R; after linear plane-wave demodulation remainder <= |h|²/(2*(R-|h|)) for |h|<R; directional admissibility k*diam²/R controls rank; must also retain amplitude and source/receiver residual, and near interactions. No proof of global linear high-frequency Helmholtz solve.

Benchmark ledger: same resolution and observer error, same hardware where supported (software compute path on RX580 separately from Blackwell hardware RT; no hardware parity inference), same assets/materials/visibility and edit stream, same output and temporal latency, cold vs amortized memory/traffic/setup, prepass and AS/light setup, actual ray/visibility queries, unique section acquisitions/edge/coeff work, cache updates, full GPU timestamps and output bytes. Compare RTXPT 1.9 with real subsampling/SHaRC/RR plus RTXDI 3.2 ReSTIR PT configuration independently where applicable; geometry LoD and wave research separate matching targets. Sweep G at fixed n, n at fixed physical field, roughness/bounce, source rank, disocclusion and lighting edit, frequency and geometry separation; compare median and worst tail and matched-fidelity reference. No runtime dense reference oracle. No SLR/CI or implementation/performance execution in this comparator audit.


## ReSTIR / LoD source formalization and deterministic-first geometric supersession (2026-12-08)

Original source inspected: Yu-Chen Wang, Markus Kettunen, Daqi Lin, Chris Wyman, Lifan Wu, Shuang Zhao, Real-Time Level-of-Detail Rendering with ReSTIR, SIGGRAPH 2026, DOI 10.1145/3799902.3811100, https://research.nvidia.com/labs/rtr/publication/wang2026levelofdetail/ . Full paper pp.3–5 Eq(1–6), Algorithm 1, Sec4.4 inspected including rendered pages. Credit Chao 1982 weighted reservoir sampling; Talbot et al 2005 RIS; Bitterli et al 2020 ReSTIR DOI 10.1145/3386569.3392481; Lin et al 2022 GRIS DOI 10.1145/3528223.3530158; Liu et al 2025 reservoir splatting and original hybrid shift. The Wang paper holds each object's LOD fixed within a frame to keep a common path space; it acknowledges per-ray footprint selection but does not implement that generalization. Primary and reconnection vertices use instance/UV and partial bijective correspondence, greedy closest unmatched pair for overlapping UV inverse sets, auxiliary UV BVH, Jacobian product of local differential surface-area ratios. These are source contributions, not DASHI inventions. Reported RTX3090 1080p equal-time comparison, not a DASHI benchmark.

Existing master owners rechecked: DashiRTXAdaptiveTransportSourceAtlasExact, AttributedSourceCore, IndexedCubeGeometryChartExact (reversible Chart and liftSquare), ConsumerRelativeReductionKernelExact, MultiscaleMDL, weighted coarse/fine and existing physical chart/residual carriers. No existing ReSTIR-specific master search hit; do not introduce a new generic chart ontology. Formal DASHI/Programmes/RTXReSTIRLodExact.agda 453b130a72e1d88d7660774e7158d99415b66770 reuses AttributedSourceCore and IndexedCubeGeometryChartExact.Chart over a common admitted canonical U, proves inverse and composition using original decodeEncode/encodeDecode, finite rational conditionalTerm and conditionalExpectation by termwise probability-weight cancellation, residualSplit and areaTransport. Premises: probability*total=target*corrected factor, target*reciprocal=1; input UCW, support coverage, positivity and normalized sampling law must separately hold. Not a continuous GRIS or unbiased-renderer proof. Source-written, Agda kernel unavailable.

Native restir_lod.rs 62fb7a173bc2f40491cfed4b892c2d5eefe9e3c4, exported 8f2721a29820c8ebea5ddb598b17b6d43619838d: finite source-supplied UV point fibres, instance grouping, positive discrete area measure. match_uv enumerates candidate edges within each group, sorts by squared distance and canonical frame-order ID tie-break, consumes greedily equivalent to repeated closest pair; forward/reverse maps same retained matching, explicit unmatched and candidate-edge budget. Discrete area ratios new/old with exact u64 numerators/denominators, not a continuous tangent or geometry producer. Cost O(sum a_g b_g log(2+a_g b_g)) plus group/index costs; full point-list scan paid. match_sections keyed by source-owned instance, UV, sheet; rejects absent/duplicate identity, no pair-distance searches, O((A+B)log(A+B)) BTreeMap construction/lookups, not constant total setup. Both are finite samples, not mesh intersection/UV inversion nor physical visibility admission. Common canonical chart only on admitted support, not forced identity of merged or missing surface sheets. Pairwise inverse does NOT imply compositional coherence: exact tie-free 1D example three two-point sets A=(0,1), B=(0,3), C=(1,3), same UV group; greedy A->B and B->C preserve index, A->C swaps. All four distances distinct within each pair. Thus stable canonical sheet or residual-aware overlap is stronger than independently rematched partial bijections; not a defect in paper's stated pairwise reuse goal.

Reservoir::new constructs cumulative integer weights w_i=target_i*factor_i, common factor denominator D, rejects positive factor/zero proxy conservatively, exact u128 checked weight sum; estimate selects with caller-supplied uniform ticket, binary search, evaluates only selected signed integrand f, returns rational W*f/(D*target_i). All-zero refuses; not uniform RNG, no full continuous UCW producer or actual ReSTIR PT integration. Conditional expectation=sum f_i*factor_i/D regardless candidate correlation; unconditional unbiasedness requires correct source UCWs, support/MIS normalization, conditioning, shift and physical target. residual_estimate adds separately acquired exact baseline, uses signed residual integrand. Continuous deterministic-first control variate I=integral g + integral(f-g), proposal q>0 on residual support, variance (integral (f-g)^2/q - (integral(f-g))^2)/M for iid fresh draws; zero residual implies exact zero variance, smaller residual may reduce variance but not automatically with arbitrary q. Use exact regional transport first, then bound remaining defect or sample only unresolved support with correct density. Never drop a currently zero/cancelled structural dependency. A coarse approximate geometry is not automatically an unbiased estimate of finest scene: retain same-target difference, fresh support for unmatched branches, correct area and path Jacobians, visibility/material changes and source revisions. No claim deterministic approach beats full ReSTIR universally.

Actual local independent Python Fraction execution: 1200 candidate lists, 1159 nonzero lists, 2318 exact conditional expectation checks (ordinary and residual), 41 all-zero cases, 24 exact-baseline zero-variance cases, 1500 finite greedy-vs-sort matching controls, reciprocal area factors, unmatched support negative control. Reproduction native/tests/model_restir_lod.py 525d53a8fd1194862c9444e307abe3b343ea934d. Separate exhaustive search gave tie-free three-level counterexample above. Rust/Agda unavailable (command lookup), no compiled/GPU/CI/SLR acceptance. Model tests not continuous paper reproduction.

P0 weld rather than generic reinvention: persistent physical chart IDs and independent resolution selection for each observer and operator; use same-source restriction/weighted commutation residual and common underlying measure, avoid all fine candidate enumeration by source-owned sections; use retained chart version/old-new support to update only affected regional operators. Adaptive residual policy: direct exact or bounded regional operator, then geometric subdivision or corrected ReSTIR on unresolved support; cost selection includes baseline acquisition, proposal generation, Jacobians, visibility, all retained dependencies, statistical variance and deterministic bias separately. Shared hierarchical screen/source dual traversal with charged joint frontier and actual rank; no universal pixel-linear proof. Compare against actual Wang/Falcor or RTXDI ReSTIR baseline, including UV BVH and native prepass, at matched finest-target observer fidelity, same assets/edit sequence and device where possible. Continue Helmholtz directional phase, existing selected Fourier and physical optics, native GPU execution and calibrated frontier benchmark. Do not divert into constructing a full standalone ReSTIR renderer before core P0 geometry acquisition.


## Joint source/observer frontier — deterministic residual-first physical acquisition (2026-12-09)

Reopened native #6 at 861067af and formal #1588 at c98befc9. Reuse original virtual_geometry colour frontier and primary tile_index conservative old/new incidence, optical_chart SourceTexture and SourceCell, existing region_transfer geometry kernel and outward Q40 mass bounds; no replacement tree or rendering equation. ReSTIR remains separately attributed residual estimator, not a required main-pass operation.

Native region_transfer.rs d491ab5df0dc0191ddaa715de572bcaec717aef4 introduces acquire_joint on the SAME parallel-plane diffuse kernel z²/r⁴ (1/pi omitted), opaque parallel rectangular blockers, source aligned piecewise constant RGB and receiver inclusive integer point lattice. Refactors existing visibility/cell to receiver-parameterized cell_at, no geometry cloning. Pair task = receiver rectangle P x source radix cell B. Source split replaces task with nine disjoint source cells; receiver split replaces with two disjoint integer-sample rectangles (not continuous pixel-area filter). Shared receiver tree nodes created once; retain pair interval at its receiver node, sum ancestor contributions once after traversal; compact disjoint patches with RGB bounds, actual width admission flag, source generation. All source-only sum reads deduplicated per acquisition via BTreeMap; geometry/blocker tests paid per pair. Fully blocked pair reads no source. Pair width allowance floor(tolerance*source_cell_texel_count/root_texel_count); at any receiver the terminal source cells partition source, sum allowances <= tolerance. If budget/irreducible point prevents admission, retain valid bound and report failure where final patch width > tolerance. No silent drop or statistical substitute. Budget reserves pending pairs so full cover completed even when cap reached. Depth-first size-based split heuristic, not optimal policy. Bounds are continuous source integral enclosures for admitted piecewise constant source and point receivers; no general BRDF, receiver-area, multiple bounce or wave result. Source geometry mapping supplied, not validated against external texture identity. All source and geometry borrowed immutable during acquisition; receipt is snapshot, no automatic cross-frame persistence, old/new edit propagation or ReSTIR invocation yet.

Exact structural accounting: with s source splits, r receiver-pair splits, visited pair count J=1+9s+2r, terminal pairs L=1+8s+r. Distinct receiver nodes V<=2n-1 for n integer receiver positions; shared source reads U<=J; actual cost charges J geometric tests, blocker tests, J ordered-map references O(log(2+U)) each, source hierarchy visits, V once-through interval accumulation and eventual n output writes. Unlike per-pair pixel materialization, accumulation is O(J+V) fixed RGB arithmetic; cannot infer J=O(n) from receiver tree bound. Need bound total weighted pair work and index/lookup costs, and prove independence of hidden fine source complexity on declared family. Replace map lookups with costed direct/address cache where admitted, not assume O(1). Pair budget is cap, not fidelity success guarantee. Pointwise tolerance is width, so midpoint error <= width/2 if expressed exactly. For residual sampling, a bound on integral alone does not certify pointwise control-variate integrand or sampling support; derive actual same-measure integrand/UCW and source provenance before integrating restir_lod.

Independent Python Fraction model native/tests/model_joint_frontier.py c73a73de3f7eb8fff1b7aa38d58fabbf3d0ee3b6 executed in local runtime: 180 synthetic scenes x four budgets (720), 6848 exact point-centre quadrature enclosure comparisons and receiver covers, exact disjoint receiver/source texel partition enumerated for each small control, 46856 pair tests, 43662 nonblocked source references vs 7279 unique cache addresses within acquisitions, 21159 unresolved terminal-pair stops including irreducible leaves. 256/4096/65536/1048576 receiver samples in structural far-field family (gap=10*side, fixed 9x9 source, absolute Q40 width tolerance 2^40) each admitted at root with one pair and one source summary; geometry changes with receiver extent and signal decreases, NOT fixed-scene or relative-fidelity scaling, model checks root inequalities only, no dense output generation. Model calculates mass from dense small fixtures, cache counts not wall-time or compiled source visits. Formal RTXRegionalTransferExact 39ea3bcbe06abd69f6d79ac0550860c21c02fee1 adds Budgeted/PointwiseCut, addBudgeted/sumBudgeted and cutAdmitted using existing Enclosed/plus and Nat addition monotonicity. Source splits add, receiver selects one child; geometric selection and partition proof, area-share floor theorem and machine correspondence remain separate. Written proof source, not kernel accepted. Local tool preflight no cargo/rustc/agda; no native compiler, GPU, CI or SLR run.

Next P0: persistent joint pair receipts with source and geometry versions and old/new blocker coverage, affected source ancestor propagation and interval correction/reacquisition; direct-index cache and cost-based source-vs-receiver split selection; extend same frontier to existing optical and directional Helmholtz/Maxwell/Fourier owners with physical error budgets; derive same-target signed residual integrand and proper support/measure for optional ReSTIR, no sampling where admitted deterministic bound suffices. Need actual fixed-scene scaling sweep at matched absolute and relative/display tolerance and matched RTXPT/ReSTIR, native/formal compile, Vulkan lowering and end-to-end measurements. No universal pixel-linear claim.


## Resident joint transport — old/new support, source edits and fixed-scene density (2026-12-09)

Supersedes the previous nonresident joint-cut statement. Controlling prior owners rechecked: native region_transfer.rs (joint geometry/mass acquisition), optical_chart.rs SourceTexture (exact source summaries and path-copy edits), tile_index.rs (old/new conservative incidence), wave_chart.rs (retain zero dependencies), formal RTXRegionalTransferExact and its mixMono/Enclosed/PointwiseCut. No new generic renderer or alternate transport law. No subagents available; reasoning, visual inspection, native changes, Agda changes and independent verification executed directly. Scope is the existing parallel-plane diffuse model with rectangular opaque blockers, aligned nonnegative RGB source and point receivers. ITIL/ISO/NIST/quality/accessibility goals used as traceable change ownership, explicit scope, validation and risk controls; no standards certification claim.

Native region_transfer.rs commits a6a6c01a73eae24e972fca387fb2a3ab98ac3f51 and 37003382da06d72465df7365b5968fc024a83485 retain the actual terminal pairs, geometry-only Q40 kernel bounds, exact mass cache and receiver node local totals. JointResident owns region and SourceTexture; public publish returns source and geometry generation, current per-patch width admission, and charges receiver tree traversal. Source texel edit probes only its placed radix ancestors, updates every cached ancestor including nonterminal cache entries, and replaces affected live pairs using exact signed mass delta and outward-rounded multiplication. Blocked pairs remain retained, with no unnecessary source read. On blocker deletion/unblocking the current source mass is acquired if missing. Source transaction preflights capacity/generation, stages changes, then commits. The duplicate old-texel lookup through the original SourceTexture edit API is charged; no geometry re-evaluation on source edits. Geometry edits validate replacement/deletion/insertion, clone/validate blocker list (paid), use the original acquisition task tree as a support index, and re-evaluate only leaves whose projected footprint intersects old OR new blocker at their respective planes. Parent footprint encloses descendant footprints; pruning disjoint parents cannot hide changed child. Exact interval endpoint replacement total-old+new, not subtraction of uncertain actual radiance. Geometry/source generations are local to owning resident, not global identity. No new all-pair matching or external dirty mask. Fixed cut may become inadmissible after edit: publish reports this; explicit refine currently REBUILDS the cut, not yet local re-refinement. Publication remains O(V), explicit dense output O(n). Native test source 20d279c7df2f505ce904eb03140d752114bbc977 covers blocked-zero edit then unblock, mixed replay and fixed physical density; native compiler unavailable.

Formal RTXRegionalTransferExact commits 39767fc52dd469b4367b9dd500f58c63ba261ceb and 6549f6c812c19bcc31a50d5b12053d470550a287 add missBelow/missAbove (actual mixture monotonicity), outsideUnion (Boolean visibility unchanged on both misses), replaceBalance, zeroReopens and removeRetained/replaceExact (exact Nat subtract-and-replace when the old term belongs to total). No new postulate, solver or generic interface. Source-written; Agda kernel not executed. Full native correspondence and cross-channel source identity remain separate.

Independent exact model native/tests/model_joint_resident.py commit 270c26d92cb96a544dbd5a0e8c3307ca5276eebf, blob 75e8a3b12f2b7da6e8268aa3b6ac614ea11465ea verified identical to locally executed script. 72 scenes, 432 source + 432 blocker edits (864 mixed edits), 51252 full fixed-cut pair replay equalities, 4960 independent rational centre-quadrature checks, 4000 projection checks; critical blocked-zero source edit then unblock PASS. Source affected pairs 2370 vs 25626 full terminal-pair visits; blocker affected pairs 3538 vs 25626 full pair reacquisitions; support traversal 8353 nodes vs 44940 full tree nodes, 1488 pruned subtrees. These are logical counts from one scalar exact model; cache lookups, blocker records, actual shader operations, memory traffic and publication not claimed free. Prior model_joint_frontier.py 720 traversals / 6848 point checks and model_restir_lod.py 2318 expectation /1500 matching checks rerun PASS. No native GPU or Agda/Lean kernel acceptance, no CI/SLR.

Stronger fixed-physical-scene density control: physical receiver [0,1]^2, source [0,9]^2, gap 100, radiance 100, no blocker. For n samples per axis use integer unit 1/(n-1), source extent 9(n-1), gap 100(n-1). The geometry/kernel area integral is invariant under this uniform unit conversion: area scales lambda², z² scales lambda², squared distance squared scales lambda⁴. Integer root Q40 interval exactly [862435181100,890604418500] for all n=16,64,256,1024,4096 (256 through 16777216 receiver samples). Relative width versus lower endpoint 0.03266244005035986; fixed width tolerance <=5% of lower. One pair test, one source summary and one compact patch throughout; no changing physical distance or vanishing signal. Absolute model width constant. Structural analytic count on restricted smooth fixed scene, not rendering time or arbitrary scene scaling. This is actual progress toward physical acquisition independent of output sampling density. Both explicit presentation and arbitrary-scene worst case remain separate.

P0 next: (i) locally reopen only invalidated terminal interactions when new bound no longer meets tolerance, with exact partition and budget transfer; (ii) integrate costed directional Helmholtz, selected Fourier and optical refraction into the same region-demand support and version system without duplicating owners; (iii) derive same-measure residual integrand/support before optional ReSTIR; (iv) native compiled acceptance, resident Vulkan and matched-fidelity RTXPT/ReSTIR benchmarks with scene complexity and output density varied independently. Status: current implementation and formal source conditional/sourceBacked (not leafClosed/paid); independent model checks executed. No universal O(n) proof and no NVIDIA performance superiority claim.

Architecture component view: [RTX_JOINT_RESIDENT.puml](docs/RTX_JOINT_RESIDENT.puml). Visual proof generator: [visual_joint_support.py](docs/visual_joint_support.py), rendered and inspected locally. Independent executable control: [model_joint_resident.py](native/tests/model_joint_resident.py). Native owner: [region_transfer.rs](native/src/region_transfer.rs). PlantUML source not rendered here (tool unavailable).


## Local refinement of retained physical interactions — 2026-12-09

Reopened native #6 at 23c4e9d1 and formal #1588 at bf2b23df. This replaces the prior limitation that refine rebuilt the entire joint cut. Reuses JointResident, JointCut, SourceTexture, PairSupport, PointwiseCut and existing retained-addend replacement. No new generic architecture.

Native region_transfer.rs c4caa8b0cabe117e9f0dbff90f5775c50c8a0f97: JointResident.refine(max_pairs) now grows the existing support tree within a TOTAL retained-tree capacity (<=1M), not a new-test quota; smaller capacity never evicts existing cut. The previous cold rebuild remains explicitly named rebuild. Pair slots stable for all unaffected interactions; first child reuses removed parent's pair slot, other children append. RetainedPair stores the acquisition task index. BTreeSet source incidence allows local removal/reinsertion. Ordered dirty set contains only refinable pairs whose local width exceeds the area-share allowance; initialized once on build, updated when source/geometry edits replace a pair and when new children are installed. A split stages all child geometry bounds and exact source sums before removing the parent, then updates receiver local totals, task tree and reverse incidence. Binary receiver split selects one child at each receiver; radix source split adds all nine children. Receiver nodes are shared if already split. No full cut scan/rebuild during refinement. Explicit counters for candidate inspections, new pair tests, blocker tests, summary references, reads/visits, new receiver nodes and pending refinable pairs. Per-split transaction, not an atomic transaction spanning multiple completed splits; an error restores pending candidate(s), preserving completed splits. Queue uses stable slot order and the existing span/budget heuristic, not an optimal work selector. A pair can exceed its local area allowance even if final summed observer width passes; this conservative queue may overrefine if invoked anyway. Publication is authoritative for global admission and still traverses receiver tree. Source edits don't retrace existing geometry; subsequent refinement pays new child geometry. Empty queue does not imply tolerance success (irreducible leaves). No coarsening, physical phase/wave integration, or universal linear bound claimed.

Formal RTXRegionalTransferExact.agda ec84a50e6ced0de39a3200e990b3da424de526e4 extends the actual PointwiseCut evaluator with local context substitution, monotonic allowance replacement, value equality under same physical contribution, and localCutAdmitted. AreaShare/counts/quotas/sumScaledQuotas/floorSharesFit establish integer floor budget conservation by cross multiplication, arbitrary finite lists, with exact partition count and parent quotient upper inequality supplied. Receiver quota selection is not a sum across disjoint receiver regions. These proof terms are source-written, kernel-unverified; native product partition correspondence remains an obligation, independently tested below.

Independent local Python exact model native/tests/model_local_refine.py fd8bc840d93960da80f2a854ce3705069e4d1e05, corrected literal rounding regression at 06b8a3c8ca4095237d9e99afe195fa3eb8d196ed (blob 629543130903dd690c13783c0e1c7b66028aef8a matches executed local bytes). 60 scenes x five rounds = 300 rounds, each source and blocker edit then local refinement at varying budget; 627 splits, 1807 new child evaluations, 4341 unchanged previously locally admitted pair comparisons, 8692 full same-cut pair replay equalities, 698 independent exact rational quadrature enclosure comparisons, 147330 exhaustively enumerated product-domain entries without omissions or duplicates. Initial existing-tree node count summed across rounds 11378; not an equal-final-cut cold-rebuild benchmark. Model reconstructs its candidate list and uses FIFO, whereas native retains ordered dirty slots; no native queue/performance acceptance inferred. Independent 20000 randomized integer floor budget partitions and SymPy replacement identity also passed. Visual generator native/tests/visual_local_refine.py c2558784b35b7c71b9fd2bdcd33d856aaa5c1dd6 rendered and inspected locally: eight receiver positions x 81 source texels; 22 retained pairs before, seven locally over-budget, six splits /19 new child tests /35 retained pairs after. Fifteen locally admitted pairs unchanged; new children may remain unresolved. The plot shows product coverage, not physical rendered pixels.

New genuine numerical obstruction: literal native-range Q40 scene, point receiver, source [0,3]^2, gap 2000000, unit RGB. Parent interval [2,3]; splitting source into nine unit squares gives summed interval [0,9]. Both enclose the same physical integral, independent outward rounding enlarges width from 1 to 9. Executed exact integer Python control and authored Rust regression b98697918e43b31945ad37858dd686845e86fa24. No unconditional monotonic interval-width claim; final publication checks actual width. Next highest-alpha numerical weld: retain parent envelope as a current-generation constraint or use exact/higher precision accumulation before outward rounding, compare cost and invalidation accounting. Do not intersect bounds belonging to different physical generations.

Remaining P0: costed tighter bounds and local coarsening/re-admission; directional Helmholtz and selected Fourier integration into the actual resident frontier; optical refraction and general visibility; same-measure residual-only ReSTIR; native/Vulkan compiled acceptance; matched-quality NVIDIA comparisons. SourceBacked/conditional, not kernel-paid. No subagents, CI, SLR, native compilation or Agda/Lean kernel execution. Standards are design/process targets, not certified compliance.

Local refinement source: [region_transfer.rs](native/src/region_transfer.rs). Independent controls: [model_local_refine.py](native/tests/model_local_refine.py). Visual proof generator: [visual_local_refine.py](native/tests/visual_local_refine.py). Existing architecture view: [RTX_JOINT_RESIDENT.puml](docs/RTX_JOINT_RESIDENT.puml).


## Generation-safe receiver envelopes and admission-aware refinement — 2026-12-09

Reopened native #6 at 70f47f0d and formal #1588 at 0df21a58. Repair actual Q40 nonmonotonicity in region_transfer.rs; reuse ReceiverNode/JointCut/JointResident and formal Enclosed/Budgeted. Point receiver, source [0,3]^2, gap 2000000, unit radiance: coarse [2,3], nine independently rounded child contributions sum to [0,9]. Retain both constraints rather than presuming subdivision tightens rounding.

Native 16ccdd4a405f0a0e6d790f504e43b10f985b1f63, c908e651adeeaa18845021f5d0ffac19fa3070cf retain an optional ReceiverEnvelope on receiver nodes. A snapshot bounds COMPLETE source contribution for every sample in that node, not an extra additive local term. Before local refinement with available capacity and pending candidates, walk existing receiver leaves, intersect raw accumulated bounds with inherited valid constraints, snapshot effective bounds at leaves. Appended descendants restrict the same complete observation. Publication sums current local terms first, intersects applicable ancestor envelopes at final receiver leaves. Both source and geometry revisions must match within owning resident; any actual edit conservatively invalidates ALL old envelopes by tag mismatch, without tree clearing. Rebuild discards envelopes. Contradictory constraints refuse admission and count conflicts; raw data on conflict is diagnostic, not certified. Counterexample publishes [2,3] after raw sum widens to [0,9]. Non-widening across same-revision local refine rounds, not arbitrary cold rebuilds or changed states.

If all receiver leaves pass, return without new geometry tests even with locally excessive pairs. Mixed admission: reverse receiver-node fold marks a region if every current descendant leaf passes; defer locally excessive pairs contained there, leaving them indexed for future revisions. Appended nodes not covered by snapshot admission array are conservatively not skipped. RefineWork charges snapshot_nodes, snapshot_patches, admission_fold_nodes, candidates, admitted_candidates_skipped, envelope_checks/conflicts and actual pair tests. Publication O(V), snapshot/fold O(V) per attempted refinement round, O(V) retained envelope memory. Sparse source/blocker edits retain existing accounting; envelope invalidation global/conservative. Local constraint repair across changes, repeated-admission fast path, coarsening remain opportunities. Native regressions 8f79ba57 and ca5d1260 cover global quota excess and mixed admission; nested same-revision refinement, both invalidations, conflict tests authored but not compiled.

Formal RTXRegionalTransferExact.agda abecb000a416bac52269b2065ec2ec8c4c7626ea extends Enclosed with common-value meet, containment in both arguments, preservation of Budgeted allowance, same-owning-physical-function revision transport. Common-value equality supplies nonempty intersection, not just numeric overlap. Same receiver restriction and native generation correspondence remain separate; source not kernel accepted.

Independent Python model native/tests/model_receiver_envelopes.py ee26e4af2bbc42608efed823911aba83a62def37, blob 875cf9de3abd08bfef3d5a54a0d7fd29db614629 matches executed local bytes. 36 scenes, 108 revision checks, 216 rounds, 2676 exact rational centre-quadrature containment + non-widening comparisons, 125 already-admitted round skips (not necessarily all dirty), 516 splits/1438 child tests. Random ensemble had zero strict tightening versus raw current intervals; literal Q40 counterexample does tighten [0,9] to [2,3]. Stale source and geometry controls and global-admitted/local-quota fixture passed. Additional independent mixed fixture (source [-3,0]^2, receiver row 0..15, gap 10, source first texel 255 and rest zero, tolerance SCALE/10, initial capacity 90) exhibited one refinable candidate in admitted region and one unresolved; native selective test authored, not executed. Model uses scalar resident and FIFO local refinement, no native queue/performance or continuous quadrature accuracy claim. Visual generator 0aab90a590b4cca96014f8311c012a35eb909fb1, blob 51821d32c44cdc8b6e090d48f5442012f4acff56, rendered and inspected. No native/Agda/Lean execution, CI, SLR or subagents. SourceBacked/conditional, not leafClosed.

Next P0: local coarsening and bounded cost selection, retain/correct useful constraints across localized revisions without stale evidence; directional Helmholtz and selected Fourier integration into resident frontier, physical refraction, same-measure residual-only ReSTIR, Vulkan execution and matched-fidelity NVIDIA comparison. Do not endlessly optimize restricted diffuse model at expense of cross-carrier/native gates. Standards remain traceable design/quality objectives, not certification.

Native owner: [region_transfer.rs](native/src/region_transfer.rs). Independent test: [model_receiver_envelopes.py](native/tests/model_receiver_envelopes.py). Visual proof: [visual_receiver_envelopes.py](native/tests/visual_receiver_envelopes.py). Existing component view: [RTX_JOINT_RESIDENT.puml](docs/RTX_JOINT_RESIDENT.puml).


## Directional curvature admission — 2026-12-09

The directional source/receiver product cut in angular_spectrum.rs previously
used a rank-one constant remainder after extracting the exact selected phase.
Keep that owner and fallback partition; first try rank one, then six
phase-weighted moments (1,x,y,x²,xy,y²), then subdivide if neither error
allowance fits. No alternate physical kernel, dense FFT or source expansion
is required for the shared radix grammar. Native commits f1aa4923 and
a53e278f; formal sibling 69479b67 in RTXCoherentTransportExact.agda.

Let R be centre distance, q=kR, u the transverse unit-direction components,
d=(receiver offset-source offset)/R, l=u.d, t=actual distance/R,
a a bound on |d| with a<1/2, b=1-a and H=|d|²-l².
The exact remaining distance e=t-1-l=H/(t+1+l). Since t≥b and
1+l≥b, e≤a²/(2b), and |e-H/2|≤a³/(2b).
The normalized kernel after carrier extraction is
A(t) exp(i q e), A(t)=1/(q t³)-i/t².
Use A(1)+A'(1)l+i A(1) q H/2. Its six-coordinate separated
representation follows by expanding H in source and receiver offsets.
Let M2=a(2-a)/b², M3=a(3-3a+a²)/b³,
M=M2+M3/q, phi=q a²/(2b). The bound is
3a²/b⁴+a²/b+(6a²/b⁵+1.5a²/b)/q
+M min(2,phi)+|A(1)|(phi²/2+q a³/(2b)).
This follows from Taylor remainders for t^-2,t^-3 and exp(i theta),
and the product defect; exact-real analysis, not outward-rounded f64.
The retained moments fold through the existing affine child map, with
the directional character evaluated at child frequency /3 and multiplied
by the placement phase. Signed source edits update the six coordinates
through existing ancestor incidence. Source L1 bound remains conservative.
Cache identity includes coordinate family. Existing query budget counts
summaries, not arithmetic; logical moment, summary-coordinate and
edge-coordinate counts are separately charged. Fixed six-slot row storage
is not a sixfold compression guarantee for rank-one-only scenes.

Independent model b857de0e, blob f566ac2ffcf5730afe376313a2e44d621c37b178:
48,600 kernel checks, 600 separated moment checks, 3,600 signed edit
coordinate checks, 600 child-fold coordinates, 60 complete observations
against dense quadrature with exact source coverage, and budget refusal.
All executed locally in Python/SymPy; the committed model blob matches
the executed local file. At half-widths 0.5,1,2,4,8 mm, wavelength 1 mm,
gap 10 m, offset (10,0) m and tolerance 0.001, rank-one pair counts are
1,43,259,4147,227059; adaptive pair counts 1,1,1,1,43.
At 8 mm logical retained moment coordinates 216 versus 186624 rank-one
rows. Model counts, not native timing, storage or GPU speed claims.
The first-admissible rank selector is not a calibrated optimal-cost selector.
Visual generator acb7c65c was executed and the output inspected.

Status: SourceBacked/conditional, not leafClosed. Four exact rational
polynomial identities written in the existing Agda owner; analytic
inequalities, machine roundoff, physical detector/visibility composition,
and native/kernel acceptance remain open. No CI, subagents, SLR changes,
or standards certification. Do not extend rank indefinitely before
measuring acquisition/reconstruction cost. Next integration: compose the
existing finite mirror-word/visibility and material operators with the
coherent and diffuse frontiers; retain coherence until detector power,
explicitly bound residuals and refuse unresolved coverage. Then integrate
edit-local coarsening and resident Vulkan with matched quality comparison.

Native owner: [angular_spectrum.rs](native/src/angular_spectrum.rs).
Reproduction: [model](native/tests/rtx_quadratic_model.py) and
[visual explanation](native/tests/rtx_quadratic_visual.py).
Existing architecture: [component view](docs/RTX_JOINT_RESIDENT.puml).
Prior art: Engquist and Ying (2007), directional low rank,
https://doi.org/10.1137/07068583X; directional interpolation and compression,
https://onlinelibrary.wiley.com/doi/full/10.1002/nla.2575.
The DASHI-specific integration is selected radix-character acquisition,
signed reopening and observer admission, not invention of directional low rank.


## Spectral material response and retained directional chirp — 2026-12-09

Spectral transport is the underlying physical representation, RGB a terminal observer projection, not a material-state authority. Existing LightTransportFibreClosure already has material/spectral fibres and passivity, positivity, visibility and residual gates. Existing Fourier PR [#1576](https://github.com/chboishabba/dashi_agda/pull/1576) / [dashiCORE #5](https://github.com/chboishabba/dashiCORE/pull/5) own selected-output, conductor detail, mixed radix, chirp-Z and native lowering. Reuse them; no competing FFT backend. Existing MomentSource character cache is per query; a continuous off-grid frequency cannot be aliased to a cyclic index without an explicit error/coordinate rule.

Finite incoherent energy-bin operator: K=D+sum_l emission_l excitation_l^T+R, with nonnegative diagonal/factors and sparse signed correction R. Bin values represent integrated energy, not photon number or spectral density; angular/spatial measure must be accounted for before admission. Positivity checks only corrected negative entries; column sums of K no larger than common denominator guarantee passive total energy. Native operator_chart.rs c2603a66 checks these gates with checked integer arithmetic and returns an exact common-denominator numerator. Apply O(Nr+s) logical arithmetic, compile O(Nr+sr+s log s) upper bound, no dense matrix. Does not train a decoder or establish a physical measured material law. Coherent amplitudes remain in their separate carrier until square-law detection. A learned latent may propose coefficients but only physical residual/admission authorizes omission.

Retained chirp: previous rank-six model linearizes exp(i q H/2), which is insufficient at visible wavelengths even for small patches. With d=(receiver-source)/R, t=distance/R, l=u.d, H=d^T Q d, Q=I-uu^T, q=kR, |d|<=a<1/2, b=1-a, exact e=t-1-l=H/(t+1+l). Keep exp(i q H/2), approximate A(t)=1/(q t^3)-i/t^2 by A(1)+A'(1)l. Bound:
E=3a^2/b^4+a^2/b+(6a^2/b^5+1.5a^2/b)/q
 + (|A(1)|+|A'(1)|a) min(2,q a^3/(2b)).
Proof: same Taylor amplitude remainder and exact distance defect as existing directional chart, plus unit-modulus chirp and |exp(ix)-exp(iy)|<=min(2,|x-y|). Source/receiver chirps separate from bilinear Fourier character exp(-i q r^T Q s). The original carrier and linear amplitude must also be retained. At half-width 1 mm, offset (10,0) m, gap 10 m, wavelengths 700, 550, 400 nm, E=0.000508223, 0.000646785, 0.000889270 respectively; old rank-six sufficient bound 3.22533,5.22382,9.87524. At half-width 4 mm, chirp bound at 400 nm is 0.0570081 and refuses tolerance 0.001. Not an unconditional visible-light admission or native cost result. For a complete wavelength band use extrema of q and 1/q conservatively. Original graph used 1 mm wavelength.

Affine chirp child x=a+B v (scalar B=1/3): f'=B(f+2Qa), Q'=B^2 Q; placement phase f.a+a^TQa. Unlike pure character, child frequency depends on placement, so same grammar node/depth alone does not authorize cross-placement memoization. Full key includes local chirp, frequency, coefficient family, source revision and normalization. General bilinear Q can require nonuniform Fourier queries; admitted aligned grids can use existing selected transform or chirp-Z, else pay direct fallback. Prechirp construction, band selection, retained queries and edits must be charged.

Optical delay: at fixed coherence mode and wavelength-dependent amplitude treated as constant or separated basis, E(k)=sum_p a_p exp(i k L_p). Detector output is weighted sum of |E(k)|², equivalently a weighted path-pair sum by optical delay difference. Compute field FFT then power instead of enumerating all path pairs on an admitted uniform wavenumber/delay grid. Keep exact central carrier exp(i k0 L_p), quantize only detuning. For delay approximation L'_p, amplitude error <= |k-k0| sum_p |a_p| |L_p-L'_p|; power bound 2|Ehat| eps+eps². Dispersion, varying amplitudes, partially coherent mode mixtures and wavelength quadrature need separate bounds. Finite cyclic grid alias/units explicit, not all real delays periodic. Sparse/shared delay radix DFT recurrence F_N(k)=sum_{r=0}^2 exp(2pi i k r/N) F_{N/3,r}(k mod N/3). Cache by canonical coefficient node, length and suffix frequency on this grid. Dense coefficient construction is charged; sparse/dag upstream acquisition and runtime backend still open.

Formal sibling commits f63f54f0/3005dc32 (source atlas), ceecf74b/4d12701b/0be815ef (finite spectral control integral, scalar composition, coherent cross term, delay/chirp polynomial laws, early projection counterexample, GP fixed-weight update, factorized relight, nonlinear illumination/LOD counterexamples). These are finite source-written adapters and ring identities, not full formalization or reproduction of neural training, actual analytic/kernel acceptance or CIE calibration.
Model 95445c62: 4 initial symbolic identities, 1500 integer material comparisons to dense, 2 physical admission refusals, 1304 random selected Fourier outputs; repetitive 6561-bin fixture, 81 selected outputs, 60 unique DAG nodes, 298 memoized subqueries and 870 child edges versus 531441 direct terms (dense construction excluded from subquery count); 8100 detuning bounds, 100 detector pair identities/power bounds; additional symbolic chirp child law, 24300 chirp kernel/separation comparisons and 8100 child-phase comparisons. Independent Python/NumPy/SymPy local execution, no native or kernel receipt. No performance promotion; first-admissible higher rank may cost more, and arbitrary dense data may offer little sharing.
Status sourceBacked/conditional. Next P0: native chirp producer consumes existing Fourier selected plan, full physical spectral-coherent-diffuse composition with visibility and material changes, fit an actual reusable decoder to measured/procedural reference (held-out illumination, material, geometry), certify its residual, Vulkan acceptance and matched PBRT spectral / optimized RTX comparison. No new renderer owner, no SLR, CI, GPU or standards certification.

Owners: [operator_chart.rs](native/src/operator_chart.rs), [angular_spectrum.rs](native/src/angular_spectrum.rs), [model](native/tests/rtx_spectral_model.py), [attribution](PRIOR_ART.md). Chirp is a derived/tested model, not yet a native directional frontier variant.


## 369 spectral observer and selected chirp integration — 2026-12-09

Retain original Hyperfabric query semantics and physical owner. Reopened master
NSCross369OrientationBridgeExact (literal complex-vector cyclic orientation),
NSTriadKN369HighHighGramBridgeReceipt (signed modal energy/helicity and
non-promotion of the separate Gram eigenvalue obligation), ns_transfer_capture_and_shell_schur_audit
(gross vs signed transfer and weighted Schur candidate), NS PR #1279. Reuse the
mathematical principle: retain signed amplitudes before quadratic observation,
use actual operator and residual norm, not a sign-profile surrogate. No NS
analytic/Clay result imported or claimed. Complex3 is not cyclic C3; tensor
characters are not automatically cyclic characters. Original Waleffe and
classical Fourier attribution retained.

Native chirp source 5b3d65bf / abc2d317 integrates a third chart into existing
DirectionalFrontier after rank-one and six-moment refusal. Retains full
quadratic phase with linear amplitude, uses three selected source moments.
At each child the exact affine phase transports f and Q; key includes
grammar identity, remaining depth, f and Q (all bits; singleton phase zero).
Where sum of absolute local quadratic coefficients fits allocated phase
allowance, use existing quadratic_character fold, dropping only local chirp
within allowance. Reserve half geometric slack for this approximation.
Endpoint queries may still be dense, or refuse their shared summary budget.
Geometry admission does not guarantee cheap acquisition. Retain current
source generation, update mass conservatively, reacquire deferred chirp
queries after edits. No persistent endpoint-query cache or GPU claim.
The independent fold model used 92–820 summaries on 27² physical fixtures;
model memoization and three-coordinate arithmetic differ from native
six-coordinate pure-character fallback; not a speed or native receipt.

Original dashiCORE #5 gains Selected64 in 44d56064: recursively evaluate
actual gather/stage predecessors, memo by stage and output index, preserve
inverse normalization, finite input and explicit state budget. Dense input
validation, plan roots/gather construction and map costs are charged. The
new local sibling integration crate (3a1d24ed, 3018670d, e5386117) consumes
this original stage plan for aligned optical delay and 2D chirp batches.
Main standalone RTX crate stays dependency-free. Delay carrier retained at
exact physical L, detuning grid has nonperiodic support guard, reverse FFT
index for positive optical phase, signed frequency and error envelope.
AlignedChirpPlane prephases 3 dense source moment arrays once; selected
x frequencies reused over rows, then selected y frequencies per x.
It uses the exact physical ChirpQuery of DirectionalWave, centered texel
phase correction, and refuses off-grid frequency defects exceeding model
tolerance. Dense prephase and source acquisition explicitly charged.
No arbitrary nonuniform FFT or transparent device dispatch; selection is CPU
reference. Native core and RTX compile gates remain open, no silent fallback.

SpectralObserver 93a088ea pulls nonnegative detector rows backward through
existing admitted D+UV^T+R energy-bin materials in reverse order. Numerator
exact with checked denominator products; no intermediate spectrum necessary.
For arbitrary finite frozen linear queries W, exact quotient x~y iff
W(x-y)=0; choose a basis of row span for rank(W) sufficient linear coordinates.
Any linear representation that factors every row must have rank at least
rank(W). This is representational minimality, not end-to-end work optimality.
Terminal nonlinear quantization only after physical integration. Uniform
floor code admission clips to [0,1] and tests monotone endpoints; use actual
display-transfer threshold preimages for calibrated sRGB/HDR. RGB8 alphabet
2^24, fixed-length ternary 16 trits (3^15<2^24<=3^16), Shannon 1948
source entropy depends on declared distribution and decoder side info; no
universal 24-bit physical-spectrum claim, no proof of optimum renderer.
Existing QueryIndexedProjectionAdequacyExact and ColourProjectionDiagnosticsExact
are reused in 62b94dbd, proving monotone same-code admission on Enclosed and
a concrete four-bin three-channel query collision separated by a filter.
CIE 1931 2-degree matching data source added, calibration not executed.
Real display gamut and nonlinear tone map must be specified.

459dde02 composes coherent contributions within identical (bin, mode), then
squares once, weights independent modes and adds diffuse energy before
pulled detector rows. 16402227 connects original RegionalObservation fields
and amplitude error to analytical power bounds:
(max(0,|Ehat|-eps))² <= |E|² <= (|Ehat|+eps)².
Sum amplitude errors within mode before power; sum independent mode/diffuse
energy envelopes after power. Floating result is not machine-certified
and cannot directly authorize exact integer code admission. Physical
mode identity, spectral/spatial quadrature, units, visibility, material
uncertainty remain explicit. No path-pair enumeration in runtime receiver.

Material fitting c0c27a7e uses meaningful convex coordinates of two admitted
physical response anchors, not arbitrary averages of neural codes. With
d=B-A, y=reference-A over training entries, D=sum d², C=sum dy,
choose t on integer weight grid [0,W] minimizing sum(t*d-W*y)²:
nearest integer to W*C/D, clipped, ties lower; D=0 chooses zero. Exact
checked arithmetic, sample cost including sparse correction scan, training
loss not a held-out bound. Convex response mixture retains positivity and
passivity and joins same reverse detector chain; geometric mixing semantics
must be admitted separately. Fit weight may be reused, its loss cannot be
transferred to different anchors. Actual procedural affine fit model tested
on held-out response/illumination; nonlinear family is a negative control.
Not a reproduction of GMS, NPRT, NeRFactor or either neural material paper.

Formal b982ac07: arbitrary finite rectangular rational matrix pullback
and same fixed-bin reverse chain, fixed solved GP posterior normal
equation, convex response dot linearity, exact least-squares square identity,
finite NCV probability*correction=residual expectation by induction,
compiled coherent path power via original compiledEqualsExpanded.
62b94dbd uses original Enclosed and QueryIndexedProjectionAdequacyExact.
Formal kernel acceptance outstanding; external network/GP covariance
optimization, GPLVM, measured BRDF latent training, neural importance
sampling and full analytic inequalities not reproduced or verified.
Sources registry 0915bf52 credits Shannon and CIE, prior neural sources
retained. No arbitrary latent average premise used as architecture.

Independent Python/NumPy/SymPy controls: 272632ec model blob
14ade33643143ee721d5c6996538837cd2921e8a matches local executed bytes:
1200 reverse detector channels, 10000 quantizer interval controls,
300 held-out affine material observations (maximum coefficient error
3.885780586188048e-16), 72 visible chirp observations incl source edits,
1 targeted small-curvature fallback, budget refusal, 100 Gram comparisons,
1500 exact grid minima versus exhaustive grid, 1500 convex/mixed detector
comparisons, 1500 regional coherent/diffuse detector enclosures; metamer
and nonlinear held-out negative controls passed. Some intervals cross
codes and are correctly not admitted. Model checks, not native execution.
14b8ca8a core model blob 7faf5a25e3677b9762377a84ba92dbfa5ed26e5e:
2048 selected stage outputs, 1700 delay bounds, 2160 aligned chirp
coordinates, budget refusal. Visualization 055581f2 blob
494d77dbbd037ddff3c6ea3e56051b6ae55fd31a generated and inspected.
Both model blobs and visual generator match committed bytes.

Remaining terminal P0: native/Agda/Lean compilation and source repair,
calibrated CIE and actual display code thresholds plus outward arithmetic;
full optical word/visibility and material boundary acquisition (including
refraction, polarization, multiple scattering); compose actual wave
coherence mode and spectral/diffuse source producers, not just receivers;
learn broader measured/procedural material response with certified residual
and original-paper training interfaces; cache/reopen/coarsen across
geometry/material revisions; original resident Vulkan and matched PBRT/RTX/
VkFFT quality, total runtime and memory benchmarks. SourceBacked/conditional,
not leafClosed. No CI, GPU, SLR changes, subagents, or standards certification.

Owners: [angular_spectrum.rs](native/src/angular_spectrum.rs), [operator_chart.rs](native/src/operator_chart.rs),
[local CORE integration](native/integration/dashicore/Cargo.toml),
[observer model](native/tests/rtx_observer_chirp_model.py),
[core model](native/tests/rtx_core_selected_model.py),
[visual](native/tests/rtx_observer_visual.py), [prior art](PRIOR_ART.md).
Local compile (after source review): cargo test --release --manifest-path native/Cargo.toml ;
cargo test --release --manifest-path native/integration/dashicore/Cargo.toml
requires sibling dashiCORE checkout on PR #5 including 44d56064.


## Exact terminal sRGB8 admission and finite coherent producer — 2026-12-09

The physical cut remains the existing 369/Hyperfabric regional support
owner. No new renderer. Fixed observer normalization and physical
revision are mandatory. Exact native integer admission 5efa4bd1 uses
all 255 transition preimages for clipped nearest-code sRGB8, ties up.
For transition t=(j+1/2)/255 the linear branch compares x*12.92 with
t; nonlinear branch compares x^5 with ((t+0.055)/1.055)^12.
Each table entry is the first Q40 grid integer satisfying that exact
comparison. The tiny rounded-standard knee discontinuity does not
change the nearest 8-bit code (10) on either side. The Q40 input
floor/ceiling uses checked multiplication or bounded long division,
and clipped endpoints share a code only if every value in the
enclosure has that code. The conservative grid may refuse an exact
rational lying within one grid unit of a transition. Refusal is not
an incorrect colour. Signed rational D65 XYZ to linear-sRGB matrix
is applied by choosing endpoints according to coefficient sign and
then clipping. This is a declared display transfer, not HDR,
adaptation, tone mapping, ICC calibration or CIE spectral quadrature.

5efa4bd1 adds exact complex rectangles and energy intervals on
declared common integer units. Sum each coherent (bin,mode) group
before squaring; minimum square is zero for an interval containing
zero, else minimum endpoint square. Independent modes add energies
with declared nonnegative weights. All integer products/sums refuse
overflow. aac4779a consumes existing wave_chart pulled amplitude
rows and certified source L1 residuals, then the exact spectral
observer; counts coefficient visits. Geometry/weight/phase and
physical source uncertainty must already be bounded by the producer.
No claim of certification for floating chirp/FFT input or arbitrary
partially coherent scene. 023b1357 attaches the same code admission
to actual existing Q40 diffuse JointResident publication and
refinement. A declared white normalization maps the original linear
RGB radiance units to display-linear one. Existing same-revision
envelopes intersect; conflicts refuse. Colour policy may refine when
the original radiometric queue is empty, and skips already resolved
receiver subtrees. It snapshots admission once per call, so newly
resolved leaves may incur additional acquisition before next round.
No measured speedup or global work optimum.

Formal 14968d80 extends the original RTXRegionalTransferExact
Enclosed owner with threshold counting monotonicity, subinterval
code preservation including same-observation meet, nonnegative
square, weighted independent-mode and diffuse energy enclosures.
Absolute-coordinate bound extraction from signed rectangles, exact
sRGB cut-table correspondence, native compiler and Agda kernel
acceptance remain separate. No new postulates or competing interval
owner.

Independent exact-rational model 995c31ec: 765 threshold endpoint/
crossing checks, 4000 rational interval checks (3762 admitted),
12000 signed XYZ corner/channel checks, 2500 coherent rectangle
and explicit pair-power identities, 1500 weighted detector
enclosures. All passed locally; committed model blob
1cd60087d9ff765db92b0c65f651ab583fb3c68b matches executed bytes.
Table independently regenerated with matching length, sum and
index-weighted sum. One Q40 unit spanning the 100/101 threshold
refuses, whereas normalized interval [1,5] admits saturated code
255. SVG 976a4b48 was rendered and inspected; exact source SVG
blob 18acbc1fba737c90979d4567fd7577cba8d957b5 matches committed
bytes. No native/Agda/Lean/GPU compilation or execution.

Remaining P0: exact signed physical field and spectral source
calibration (CIE 1 nm data and energy measure), machine-enclosed
chirp/FFT and transcendental weights, persistent colour-query
admission summaries and coarsening/revision-local envelope reuse,
physical material/refraction/polarization/multiple-scattering
acquisition and certified learned operator residuals, resident
Vulkan and matched PBRT/RTX quality/time/memory comparison.
Retain the original paper owners and their full learning obligations;
do not promote finite inference proofs to full neural training.

Owners: [operator chart](native/src/operator_chart.rs), [regional producer](native/src/region_transfer.rs), [exact model](native/tests/rtx_exact_display_model.py), [inspected figure](native/tests/rtx_exact_display.svg), [prior art](PRIOR_ART.md).


## Bounded Fourier, directional geometry and calibrated CIE observer — 2026-12-09

This continues the original 369/Hyperfabric physical cut; no new
renderer or Fourier stage topology. Previous round numerical source
commits: CORE 34cca0c2 shares its selected predecessor traversal between
floating and bounded carriers; 0cde55f9 adds checked outward Q40 complex
rectangles, exact quadrant reduction and bounded Taylor roots with lazy
plan-owned root reuse. Machin rational pi window
[3454217652357,3454217652358]/2^40; degree-21 Taylor remainder on
[0,pi/2] at most 2^22/22! < 2^-40. No libm accuracy premise.
RTX 4d89bc34 consumes the bounded plan for integer optical delay ticks:
retain exact carrier turns, quantize detuning delays, enclose the
phase defect with 2*pi*|delta f|*sum L1(a)*|L-Lgrid|. Convert its
complex rectangles to the existing spectral observer on Q80 energy
units. No arbitrary real-delay or continuum quadrature claim.
Independent 450758e2 model blob 9755f1e1cbd6d8a43468f027f8a9ade9aab7ae2e:
2120 root, 719 selected mixed-radix, 540 optical-delay comparisons
against 80-digit oracle; exact cancellation, inverse normalization
and budget refusal. Widest tested root coordinate interval 19 Q40
units. Exact rational Machin and Taylor constants independently checked.
dd7ff329 adds CIE decimal parser, nonnegative row pullback and cell
hulls; regrid rational energy without clipping, avoiding intermediate
Q80 denominators in the XYZ conversion. 4e42d34e independent synthetic
grid model blob 4b4d3bb0a0a92b4d0d1f45fe9491ee92eec9d0ae: 5000
unclipped regrids, 9000 cell samples, 600 observer enclosures, incorrect
checksum refusal. Both earlier models rerun locally.

Current round CORE 6e6db0fe extends the same interval carrier with
rational quotient, square, integer sqrt, upper norm and phase turns.
An interval of turns wider than a full turn conservatively returns the
unit coordinate square; otherwise reduce the lower endpoint exactly
and widen by 2*pi*interval width. Checked overflow refuses. Root cache
is immutable mathematical data; source/query memo is per execution.
An unsuccessful query can still have generated reusable roots; no
transactional budget or timing guarantee across calls.

RTX dd44edc5 / 83f06ac0 exposes the bounded counterpart of existing
DirectionalWave retained chirp in the existing CORE integration crate.
Length units and cycles per length are explicit Q40 enclosures, not
promoted floating estimates. Enclose R, normalized source/receiver
coordinates, direction, curvature, carrier, scale and the original
Rayleigh–Sommerfeld sufficient kernel error; refuse geometry outside
a<1/2 or kernel tolerance. Preserve complete quadratic phase and three
linear-amplitude moments. Aligned frequency differences of m/2 turns
on centered texels reuse the original selected mixed-radix stages
with shared centered-grid phase; a bounded frequency residual adds
explicit phase error. Off-grid requests have a charged dense direct
fold with separate term budget. Initial three dense moment arrays and
source phase construction are paid. The bounded counterpart is not yet
the sparse MomentSource grammar frontier or a GPU dispatcher.
No implicit certification of f64 DirectionalWave results.
18bb50e5 model blob 727ed509f68f832fc66fe3ed43fb1b2039a9ba77 matches
locally executed source. 96 comparisons of enclosed directional output
with 80-digit original scalar RS quadrature, at 400/550/700 nm and
1/0.5 mm half-width, 10 m offset and 10 m gap. Q40 sufficient normalized
kernel bounds respectively at 1 mm: .0009098809041461209,
.0006617752360398299, .0005200005680308095; at .5 mm:
.00020213956941006472, .00014702151202072855, .0001155254785771831.
All six below .001. Model exercises center-aligned selected
transform and direct off-grid fold; does not exercise every nonzero
aligned bin in the new native adapter or native overflow guards.
SVG 886b58e8 rendered and inspected; source blob
bfc352be0b79a74aa1c958edb4c6c375ab3adf45 matches committed bytes.

Formal 99716a84 extends RTXCoherentTransportExact, using the existing
BishopMachinCrossEnvelopeBishopOrderExact original Machin real and
all-stage 4/25^n bound, n=16, not another pi definition. Midpoint
6908435304715/2^41 and radius 1/2^41: exact rational finite slack
and absolute-value triangle give the native Q40 closed ball.
Concrete scaled Taylor remainder integer comparison and centered
character numerator identity added. Source-written; kernel replay,
original trig-period semantic weld and ordered interval/analytic
stage correctness still separate.

Official CIE data acquisition closed at byte-identity scope.
e5262117 vendors unchanged 471-row 360..830 nm 1 nm table via
public colortool mirror, official SHA-256
fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1;
committed Git blob 9b4e3f73b4bb412a762a6d03cb8060bfea652a6e
matches mirror. 4f003dc2/5b7b38f8 attribution CC BY-SA 4.0,
original DOI and byte-preserving CRLF git attribute. 1baab3af
exposes bundled CIE data and native regression source for original
metadata sample 479 nm. 835c2cae independent exact BigInt model
executed on committed table: 960 XYZ enclosures, 11520 cell sample
checks, 960 signed RGB/display checks (493 channel admissions);
same model function retained with local Node checksum wrapper.
The data is nominal observer calibration, not monitor or full scene
calibration. Physical source energy units, quadrature and D65 white
normalization/adaptation are not inferred by the model.

Remaining P0: original sparse regional frontier integration of
bounded chirp, persistent colour admission summaries, local revision
reopening and coarsening; bounded source/material/refraction/
polarization/multiple scattering acquisition; exact spectral measure
and white normalization; broader learned response fit with certified
residual and original-paper obligations; native Rust/Agda/Lean
compile and proof repair, resident Vulkan and matched PBRT/RTX
quality/time/memory comparison. No native, kernel, CI or GPU
execution; no claim of end-to-end renderer or work optimality.

Owners: [bounded chirp](native/integration/dashicore/src/bounded_chirp.rs), [bounded model](native/tests/rtx_bounded_chirp_model.py), [figure](native/tests/rtx_bounded_chirp.svg), [Fourier model](native/tests/rtx_bounded_fourier_model.py), [CIE data](native/data/README.md), [exact CIE model](native/tests/rtx_cie_calibrated_model.js), [prior art](PRIOR_ART.md).


## Bounded sparse source reuse and Paper 9 donor audit — 2026-12-09

Reopened the current Paper 9 manuscript and original PR #1546
(research/pi-p0-consolidated-gmp-master-20261123), not only the older
Machin roadmap. Its December 3 entry identifies the intended source
terminal CM163BishopHecke41OriginalGlobalAcceptanceExact with original
period, sameReal and allRaw/allExpanded; kernel acceptance remains open.
Paper9StablePrefixTreeExact (blob 0f345684), Paper9IndependentReplayReuseExact
(66befdcb), and Paper9FiniteEndpointAdmissionExact (a9be9559) expose
same-leaf reassociation, same decoded key/checked plan uniqueness, and
strict endpoint bucket checks. Reuse the principle of fixed literal
source identity and sufficient terminal observation. These are donor
patterns, not imported claims that interval arithmetic is associative or
that the π byte parser certifies RTX. The Q40 Machin enclosure remains
adequate; no arbitrary-precision π runtime dependency added. Chudnovsky
same-real and NTT/CRT backend acceptance are independent Paper 9 gates.
The historical binary-split and power-two/C3 negative controls remain:
no external fastest-π claim and no automatic ternary speedup.

06be11ee exposes read-only immutable node identity and source cover
from existing MomentSource and DirectionalFrontier. 6971e35c adds
BoundedSparseFrontier to the existing CORE integration owner, not a new
source tree. The original floating partition proposes a complete source
cover; bounded chart re-evaluation at the original physical world
endpoint uses exact-binary64 input semantics, Q40 boxes and refuses
rather than trusting floating moments or floating error. Source leaf
values enclose the actual represented binary64 numbers; external
physical calibration errors remain separate. Geometry fixed for this
wrapper. Source edits use original copy-on-write; old node indices
remain immutable and cache private to one owner. Memo key contains node,
height, both linear and all three quadratic interval endpoints; h=0
canonicalizes all phases. Retention has a capacity cap; missed or
unretained summaries count against explicit acquisition budget. Small
quadratic phase in turns is removed only with an explicit error
2*pi*sum(abs(q))*source L1 mass on all three normalized moments. Exact
affine translation restricts linear frequency and quadratic phase to
each 1/3 child; no fine source materialization in the bounded fold.
Construction of the existing floating cut still costs work, and
bounded chart failure has no adaptive bounded split fallback yet.

93b1e0d4 avoids rounding wavelength before reciprocal. For positive
normal binary64 wavelength m*2^e, enclose the exact reciprocal directly
on Q40 using integer numerator/denominator. For represented 400 nm,
prior reciprocal interval width 6250004294827 Q40 units (~5.684 cycles/m),
new width one Q40 unit (~9.09e-13 cycles/m). This is a representation
improvement, not a claim about physical wavelength uncertainty.

9f69aeb4 independent executed model blob
2672389cc6d35336562ede4178468abffad544db matches local Git blob:
84 sparse moment comparisons with 65-digit reference, 45 nonzero
aligned/negative/aliased Fourier moment checks, five exact reciprocal
checks, repeated-query zero new summaries, budget refusal and identical
cold rebuild bounds. In 81x81 repeated grammar fixture, cold build
1550 summaries; three separate placed edits each six new summaries
and 32 cache hits, fresh rebuild 1551/1552/1553. Counts exclude chart
setup, support traversal, source edit, memory and lookup cost; no
speedup claim. This tests the sparse moment fold and centered transform
model, not a full native bounded frontier replay. SVG 21c1092a rendered
and inspected, source blob 7007ecc279626bb59a043d014da4e738e647e024
matches committed bytes.

fd26f24b retains a complete colour admission stamp in the existing
JointResident (source revision, geometry revision, white normalization).
A matching stamp returns already admitted with zero receiver snapshot
traversal and zero new pair tests; any committed split invalidates it.
Changed physical revision or display normalization cannot match.
Native regression source covers repeat and changed normalization and
geometry. Full patch publication remains proportional to output
patches, partial-region incremental admission and cross-edit envelope
transport remain open. c35fd8b4 extends original Agda coherent owner
with arbitrary-scale affine phase polynomial identity and first-moment
translation via rational ring solver. No kernel run, no interval
reassociation asserted.

Next P0: bounded producer construction and adaptive splitting without
pre-acquiring float charts; persistent endpoint/region admission
incremental update, revision-local receiver envelope transport and
coarsening; physical source normalization, material uncertainty,
refraction, polarization and multiple scattering, certified learned
residuals; native compilation, pinned kernel, resident Vulkan and
matched PBRT/RTX quality/runtime/memory. No CI, GPU, SLR or subagents.

Owners: [original source grammar](native/src/angular_spectrum.rs), [bounded sparse consumer](native/integration/dashicore/src/bounded_chirp.rs), [regional admission](native/src/region_transfer.rs), [executed model](native/tests/rtx_sparse_bounded_model.py), [inspected figure](native/tests/rtx_sparse_reuse.svg).


## Endpoint-driven bounded producer — 2026-12-09

The existing BoundedSparseFrontier now has a direct MomentSource constructor;
no DirectionalFrontier or DirectionalResident construction is required.
Compatibility construction consumes and discards already-built floating rows.
The pointwise query starts from the original root SourceCell, tries the Q40
physical chart at the actual receiver endpoint and subdivides all nine
source children on geometry/tolerance refusal. At a finite quadrature leaf
the source sample lies at the exact cell center, so chart extent is zero
while physical area is retained separately. Other numerical errors refuse.
Source edits go through the original MomentSource and preserve immutable
grammar identities. Independent caps charge attempted charts and new
summaries; zero summary budget permits cache-only replay. No partial
field is returned on refusal. Written regression checks complete cut
counts, root refusal, endpoint domain, finite direct RS comparison and
cache-only replay.

Scope: pointwise finite quadrature only. MomentSource still builds legacy
floating moment blocks; they are not used as certificates. No receiver
region admission, persistent geometry cut, physical material acquisition
or arbitrary precision fallback yet. No native compiler or Agda kernel
available in this environment; native tests are source-written, not run.
Next: grammar-only source construction/edit separation, persistent
regional support and local envelope reuse, actual bounded material
interaction and calibrated comparison. No CI or GPU.


### Grammar-only native source construction

MomentSource::new_grammar uses the same original validation, placement
and append-only source IDs, but does not materialize floating moment
blocks. Its edit stages only the replacement leaf and ancestor nodes,
then publishes root/generation atomically after capacity checks.
Legacy materialized MomentSource behavior is retained; missing legacy
moment sections refuse. The bounded producer regression now starts from
grammar-only construction and checks zero eager summaries, a depth-3
edit of four nodes with zero floating moment corrections, retained reuse
and identical cold bounds. Native compilation remains unexecuted.


### Fixed-endpoint retained support and local sum replacement

A bounded endpoint observation now retains one complete physical support
plan under the owner-fixed geometry and exact binary64 endpoint key.
The plan is capped by the caller's retention limit (separate from the
memo entries at that same limit). An unchanged query returns its
retained sum without chart, address, or moment acquisition. A placed
edit finds the unique covering row through radix-3 ancestor lookups
and marks it dirty. Multiple edits union their dirty rows. Replay
refreshes only those rows, using the existing bounded moment memo.
It stages all changes before publishing the new sum. For an additive
interval sum the exact lower and upper integer endpoints can be
replaced separately: (L-l+l', H-h+h'); interval subtraction would
unnecessarily reintroduce the old enclosure width. Checked arithmetic
refuses overflow. A failed replay preserves the dirty set and old
unpublished sum. Cold reconstruction comparator clears both caches.

Native regression source checks zero-work repeats, one-row reopening,
zero-summary-budget refusal and cold equality. This is fixed endpoint
retention, not general cross-geometry or receiver-region coarsening.
The support cap charges new chart attempts and separately bounds dirty
row replay; retained rows and moment summaries have separate counters.
Native tests remain unexecuted.


### Complete finite material residual certificate

The existing operator_chart already owns passive diagonal + low-rank +
signed-correction material operators, convex material mixtures, exact
finite-grid fitting and reverse detector transport. The previous fit
receipt reported training error only. CertifiedMaterialMixture now
binds the decoded operator to a complete row-major finite reference
enclosure on the same original spectral bins and numerator units.
It charges n*n entry acquisition, checks complete coverage and upper
column passivity, and records a column L1 residual bound including
unseen/off-diagonal response entries. For every nonnegative detector,
the pulled-row defect is at most max(detector)*column residual.
A full spectral output enclosure also uses the same low-rank apply
plus a common L1 residual cap, with explicit source denominator.
Both outputs use the existing EnergyInterval and terminal admission
convention. Written tests exercise zero training loss with nonzero
held-out residual, coverage and nonpassivity refusals, exact reference
detector and output inclusion for a source interval.

Scope: the supplied full reference box is an input, not a generated
physical calibration. No continuous wavelength/angular generalization,
automatic material acquisition, Fresnel, polarization or multiple
scattering claim. Full reference acquisition is dense and explicitly
charged; runtime replay is factorized. Native tests not executed.


### Executed independent retained-cut and material residual model

Local Python exact-integer model: 48 complete mixed-depth cuts, 960
placed edits with unique covering row and exact cold sum equality,
960 staged-publication invariance checks, and 80,000 exhaustive
two-bin passive detector residual inequalities (denominator 3).
Model blob 19565bf82d11f74fbba9844ab15ee7e2bdaf6d79 matches the
executed local Git blob. These checks are for discrete geometry and
integer residual arithmetic only; not native execution, Q40 optical
chart verification or physical calibration.


### Bounded dielectric interface (restricted physical acquisition)

Added bounded_material::BoundedInterface in the existing local CORE
integration, using the same selected_bounds Interval/ComplexBox.
Classical Snell/Fresnel for positive-index nonmagnetic isotropic
lossless half spaces, one wavelength and caller-supplied oriented
local s/p basis. Below critical, signed s/p reflection and
power-normalized real transmission retain coherent phase; TIR
uses complex (a-i*b)/(a+i*b) for distinct polarization phase and
zero propagating transmitted power. A box straddling critical angle
refuses instead of choosing a physical branch. The same bounded
complex fields can enter the existing endpoint transport. This is
not an electric-field or radiance normalization, not global basis
transport, not a geometric refraction search, no evanescent coupling,
absorption, rough surface, or multiple-scattering claim. Written
normal-incidence, Brewster-angle, TIR-phase and refusal regressions.
Prior art PBRT 4e and Mitsuba 3 polarization; native unexecuted.


Independent local Q40 interface model blob
f9cc21081bca7611b4475366bf9fdfcc5eed26ec matches the executed
Git blob. 2,000 refractive-index/cosine fixtures: 1,280 propagating,
717 TIR, three critical refusals, 19,970 scalar enclosures compared
with 75-digit Decimal evaluation and one wide critical-box refusal.
This is independent interval-model evidence, not native or
experimentally calibrated electromagnetic transport.


### Common-frame Jones composition and bounded coherent return

BoundedJones is the same Q40 complex field carrier as BoundedInterface,
with explicit 2x2 ordered composition, local s/p reflection/transmission,
and bounded phase-turn rotation. Positive active rotation maps (x,y)
to (c*x-s*y,s*x+c*y); a passive coordinate rotation uses the opposite
angle. The producer must supply physically compatible oriented frames.
Two final orthogonal detector components receive distinct mode IDs;
histories of each component still sum coherently before power, and
original ensemble weights must be duplicated. No global frame geometry
or vector Maxwell propagation is asserted.

For a supplied fixed common-frame return operator K, compute an upper
bound q on the induced max-component complex L1 norm using row sums.
Only q<1 admits the infinite coherent series; after steps explicit
returns the omitted field has norm <= q*||last||/(1-q). The same
Q40 rectangle is widened on each coordinate. Refuses noncontractive
cases (including some physically stable operators) and arithmetic
overflow, rather than interpreting passivity as strict contraction.
This restricted return operator is not full multiple-scattering
geometry discovery, roughness or a general cavity solver. Native
source tests cover rotation, noncommuting anisotropic interface order,
inverse rotation, coherent tail, noncontraction, distinct orthogonal
power and same-mode cancellation. Native not executed.


### Uniform bounded receiver-box acquisition

The same BoundedSparseFrontier now accepts an exact Q40 closed box in
normalized receiver coordinates. Every source chart consumes the
entire world offset enclosure, giving a uniform POINTWISE finite
Rayleigh-Sommerfeld quadrature field enclosure for every receiver
point in that box. This is not an integrated receiver mean and can
be wider than a dedicated receiver Taylor expansion. The original
point query keeps its exact binary64 key; region queries use all four
Q40 endpoint integers. The same retained source cut and edit-row
reopening apply to either demand. Only one demand is retained.
Written native tests cover repeat, edit, cold equality and direct
finite quadrature at nine points, plus invalid receiver-domain
refusal. No native run. Adaptive multi-region receiver cuts,
coarsening, geometry edits and physical source normalization remain.


### Multi-demand retained receiver support and inverse incidence

BoundedSparseFrontier retains a map of exact point or Q40 region demand
keys. The shared total row cap is the existing cache limit; immutable
moment summaries have their own cap at that limit. A new demand that
cannot fit its entire support plan is computed but not retained (no
partial plan). Placed source edits query the radix-3 ancestor addresses
against the inverse map from placed source row to retained receiver
demands. Exactly one row per retained demand becomes dirty, without
scanning receiver trees or rebuilding charts. All affected keys are
staged before the original grammar edit. Region release removes its
incidence entries and support rows, retaining immutable summary memo.
Written tests cover two simultaneous region plans, two row reopenings,
unchanged hits, release and cold equality. Native unexecuted.
Adaptive receiver subdivision and observation coarsening are next;
no physical geometry edit or general visibility claim.


### Bounded receiver restriction, admission and coarsening

The same BoundedSparseFrontier now constructs an adaptive receiver cut
on exact closed Q40 boxes. Each region first requests its uniform
pointwise field enclosure. A caller-supplied sound fixed observation
classifier may admit the region; otherwise split its longest receiver
axis at an exact grid midpoint. Source children still ADD; receiver
children represent alternative domains and are never added. Every
pending region is represented in the final cover, including unresolved
leaves and numerical refusals. Region count and full per-attempt support
and summary reservations bound work, including failed attempts. The
reported actual counters count successful acquisitions only.
Equal admitted sibling codes coarsen to the parent with the hull of
their field enclosures; no assertion that interval reassociation gives
equal field boxes. Retained source-row plans persist across calls and
edits, whereas observation classification is rerun, so a changed
display policy cannot reuse an old code. The cut itself is not yet a
persistent revision-local admission tree and cannot infer a physical
classifier from an arbitrary callback. Native regression source covers
budget refusal, coarsening, cache-only replay, changed classifier and
local edit reopening. No native execution.


### Bounded reverse detector chain and original CIE terminal

SpectralStage now admits CertifiedMaterialMixture as a bounded stage.
Exact-only compilation refuses that variant rather than silently using
the learned nominal response. The paired lower/upper observer rows
pull through ALL stages in reverse physical order; for a certified
stage, its column residual bounds are applied to both detector ends.
The reference operators are nonnegative, so the lower detector is
monotone below every actual detector and the upper detector above it.
All original exact material/mixture stages reuse their existing pull.
The original Cie1931Samples::compile now uses this bounded row path
and still publishes via the existing Q40 XYZ/sRGB terminal. No
replacement CIE or material representation. Written native tests
exercise two uncertain stages with an exact material between them,
interval detector coefficients and refusal of an exact-only path.
Denominator overflow refuses; no intermediate rounded material chain
or continuous angular response claim. Native not executed.


## Independent exact algebra and geometry acceptance — 2026-12-09

The locally executed independent Fraction model
native/tests/rtx_jones_receiver_chain_model.py has Git blob
650a4ca4d8bf24b22f9734c28060afad9d7a2cc0. It checked 1,000 rational
rotation/power/inverse identities, 500 ordered matrix compositions,
6,000 finite coherent-return residual identities, 72,000 finite omitted
return bounds, 500 coherent cancellations, 44,891 finite receiver
cover memberships, 500 same-code coarsenings, 2,000 inverse-incidence
edits over five mixed-depth source cuts, and 6,000 three-stage detector
pullback enclosure checks. This is independent exact-rational evidence,
not native Q40 execution, Agda acceptance, physical calibration, or
hardware performance evidence.

Formal specialist a805e8ae retains concurrent dielectric identities,
adds JonesFrameExact, CoherentReturnExact.nextReturn and
ReceiverObservationCoarsening in the original coherent/regional owners.
Outstanding P0: concrete calibrated multispectral region classifier
and persistent code admission tree, revision-local geometry and
visibility edits for bounded coherent support, physically generated
oriented interfaces/refraction paths and wavelength-dependent response,
general scattering discovery and norms, calibrated radiometry,
native compilation/tests and Agda kernel, resident Vulkan and
matched quality/time/memory comparison. No CI, GPU or SLR changes.


## Geometric word compression and direct coherent solve — 2026-12-09

Reconciled user P0: compress geometry first, then transport; retain
secondary optical sources and solve signed scene defects; use aligned
field sections and actual observation admission. Native optical_chart
now discovers a compressed alternating mirror word directly from the
literal restricted three-surface scene. Unfolded rational endpoint,
Euclidean floor crossing count, parity, exact rational squared length,
and affine nonreflecting-axis aperture extrema; rejects wall/exit ties,
other geometry, and aperture uncertainty. This is a conservative
finite planar corridor certificate, not general mirror-word discovery.
No individual reflection allocation or scan. Geometry uses the original
Surface/Ray/scene validation and does not interpret RGB as amplitude.

BoundedJones powers a fixed invariant common-frame operator by binary
composition, consumes MirrorRun counts, and adds direct 2x2 complex
adjugate fixed-point solve plus residual enclosure with existing
strict contraction norm. A singular/unresolved determinant refuses;
a formal algebraic inverse does not by itself establish convergence.
The physical phase, frame and material invariance remain supplied
premises. Native tests written, not executed. Next: physical phase
from compressed length, exact oriented frame binding, secondary-source
residual transport, phase-aligned sections and concrete CIE admission.


### Direct path phase and two-patch secondary source residual

The compressed MirrorRun's exact rational squared length now enters
the existing Q40 phase-turn producer as one homogeneous path length.
The caller supplies cycles per original geometry unit (including
refractive index); Jones wall responses include the necessary basis
transport but must not duplicate propagation phase. No phase is
computed per omitted leg. Q40 range/refusal remains explicit.

PassivePair and PassivePairResident are a restricted two-patch real
nonnegative energy consumer of the existing bounded linear solve.
No RGB/amplitude substitution: common integrated energy units and
positive transport coefficients, column passivity and strict row
contraction are checked. Outgoing fields solve X=E+TX. On emission
or coupling edits, choose a fixed midpoint candidate of the previous
enclosure and solve the complete signed new residual
(I-T') delta = E'+T' x-x. This includes any old approximation error.
Commit generation only after the new enclosure succeeds; unchanged
edits replay the old enclosure. Source-written tests cover bounce
coupling, source off, occlusion/reopening, cold analytic values and
atomic refusal. This is not general scene geometry or a performance
claim: two-patch direct solve has constant cost either way. General
sparse surface graph acquisition, retained operator factorization,
observer-selective residual updates, and physical calibration remain.


MirrorRun geometry receipt fields are private; public accessors expose
the certified endpoint, wall IDs, length and reflection count without
allowing safe Rust callers to construct arbitrary geometry receipts.
Jones coefficients remain supplied in the certified first/second order;
no material identity or physical frame validation is claimed.


### Concrete multispectral receiver admission and phase-aligned sections

SpectralReceiver binds multiple existing bounded source frontiers
to the original CIE observer. Each additive source contribution has
explicit bin, coherence mode and common phase mapping. Receiver
coordinate charts must match; physical spectral measure, phase and
radiometric calibration remain supplied premises. Missing fields are
never zero. Same-field overlap meets enclosures; additive fields
sum via the original coherent endpoint owner. This is the forward
section counterpart of aperture synthesis, not a phase retrieval
implementation or claimed superresolution.

At each receiver node the actual bounded CIE/sRGB observer tests
all acquired fields. Child regions inherit sound parent enclosures
for the same revision; missing fields are acquired first, then
a width/weight ordering heuristic. A refreshed same-field box
intersects its parent enclosure; contradictions refuse. Stop
acquiring when the actual colour is determined. Otherwise split the
receiver domain; unresolved regions remain explicit. Equal child
codes coarsen. Underlying source plans remain revision-safe and
persistent. Parent priors are call-local; no stale priors cross
edits. Region/field counts and full per-attempt reservations bound
acquisition; actual counters report successful work. Regression
source checks complete coverage refusal, actual CIE black admission,
cache replay and phase/overlap distinctions. No native execution.
This is a restricted common-frame calibrated-input consumer, not
automatic spectral/phase calibration or general optical geometry.


### Revision-local spectral admission persistence

SpectralReceiver retains partial field and terminal code receipts keyed
by exact receiver-box endpoints. Each retained field carries its own
source generation, so a source edit invalidates only that contributor's
enclosures while unchanged contributors survive. Complete/coarsened
code stamps require the owning scene revision, including diffuse
changes; the observer, phase mappings and mode weights are immutable.
A matching admitted region skips field acquisition and observer
evaluation entirely. An unresolved region can continue from its
previous partial field receipt. Default retained slot limit 1,000,000,
explicitly configurable; no eviction of other owners. Source support
plans still use their existing inverse incidence. Tests written for
partial continuation, unchanged zero-work admission, source-local
reopening and diffuse-only reclassification. Native not executed.
No general geometry edit or calibration inference.


### Passive secondary-source network with compressed return components

PassiveNetwork consumes the existing wave_chart Layer/Edge topology
with exact nonnegative Q40 energy coefficients (zero imaginary part).
Fixed structural support includes zero-weight slots. Validate global
energy column sums <=1 and strict incoming row sums <1. Iterative
Kosaraju discovers strongly connected components; each eligible 1- or
2-state component is solved by the existing direct PassivePair owner.
Larger SCCs explicitly refuse. Topologically solve the condensation
graph, not a bounce expansion. A local emission/edge edit stages
changed row/column sums, re-solves affected components and propagates
changed enclosures only to structural successors. No cold full-field
reconstruction or scan of unrelated components. Equal interval boxes
permit reuse of downstream sound enclosures, not equality of unknown
physical values. Hitscan can read already solved surface_energy in
Q40 units; caller owns hit/geometry and physical energy calibration.
Written 128-surface fixture (64 independent two-state loops), structural
zero reopening, cold equality, atomic refusal and large SCC refusal.
No native execution or runtime speed claim. Remaining general SCC
solve, bounded geometry coefficient acquisition, angular/spectral
surface state and end-to-end radiometry.


### Geometry-acquired bounded passive coefficients

The passive network now accepts explicit Q40 coefficient boxes over
the original Layer topology; the old exact constructor is retained.
Upper row/column sums certify convergence and passivity for every
matrix in the box. Local edge edits update upper sums and retain
the same SCC support and sparse reopening. The original Region
producer exposes physical patch areas. acquire_diffuse_energy
consumes its complete source-integral enclosure (all receiver
points), multiplies by the receiver/source area ratio and receiver
reflectance, and divides by the existing Machin pi enclosure. This
encloses the average coupling for a declared uniform Lambertian
patch model with integrated energy units. It is NOT a proof that
arbitrary surfaces are spatially uniform; general scene acquisition,
patch approximation residual and oriented geometry remain open.
The receipt includes original region acquisition cost/tolerance.
Surface energy can be converted exactly to the existing Q80
coherent observer units without conflating energy and amplitude.
Written clear/blocked geometry test, both-edge zero reopening,
cold equality and exact diffuse energy regrid. Native not executed.


### Source-wide physical field prior before chart acquisition

For r>=z, the original finite Rayleigh-Sommerfeld kernel
z(1-i*2*pi*nu*r) exp(i*2*pi*nu*r)/(2*pi*r^3) has magnitude
at most 1/(2*pi*z^2)+nu/z. Multiply by aperture area and the
original grammar's mean complex L1 mass to bound both field
coordinates at every receiver point. The zero-phase sparse
memo acquires that mass without a directional chart; exact zero
mass admits a zero field immediately. A unit-modulus phase
alignment preserves the bound. Q40 arithmetic refuses range
failures. New acquire_with_coarse_priors obtains/reuses these
per-source generation-bound envelopes, then uses the actual
CIE admission before acquiring narrower directional fields.
Missing priors never become zero. Coarse reservation/summary
counters are independent of directional chart counters.
Written dark-source prior test and exact 3-4-5 compressed path
phase test. Native unexecuted. This is a conservative physical
prior, not arbitrary source or geometry compression optimality.


## Executed independent compressed geometry and passive-network model

Local Python Fraction source native/tests/rtx_compressed_model.py
(blob 0f996e5bd97c16e52a02e4f3cb6aa09c464720b2) exercised 1,944
exact rational corridor vs sequential traversal fixtures; direct
large positive/negative counts 333,333 and 333,000; 500 binary
matrix powers, 500 real adjugate solves and 500 residual bounds.
One million invariant blocks use 26 matrix products in the model.

Local Python Fraction source native/tests/rtx_passive_prior_model.py
(blob 40e06f69a4d062f3c4313927704c20de0e96decd) exercised 18,850
SCC reachability comparisons on 300 random graphs; 80 finite
12-state networks, 1,200 edits, 1,280 exact cold equalities;
1,746 local component solves vs 7,200 cold component solves
for the edit cohort; 2,000 rational RS magnitude majorant
checks and 500 per-source revision invalidation checks.
Counts exclude geometry, allocation, interval bit-complexity,
presentation and native execution; no runtime speedup claim.
Both committed blobs checked against the executed local Git hashes.

Current native P0: compressed restricted mirror geometry and direct
returns, physical passive uniform-patch coupling, SCC-local reuse,
common phase sections and actual persistent CIE admission now source
written. Remaining general oriented geometry/path discovery, arbitrary
SCC solver, spatial/angular closure residuals, calibrated physical
phase/radiometry, geometry-revision support and selective acquisition
of unresolved physical coefficients. Native/kernel acceptance and
resident Vulkan matched-quality timing remain outstanding.


## Virtualized pointwise diffuse surface sections — 2026-12-09

The preceding uniform integrated-energy model is retained, but no longer
needed as a closure assumption for the new restricted two-plane solver.
SurfaceSectionResident partitions the literal original parallel rectangles
into closed finite leaves (disjoint interiors), each with declared
constant emission/reflectance. Outgoing radiosity DENSITY may vary at every
point. Region's uniform-in-receiver source-integral bounds give
nonnegative matrix boxes for the pointwise comparison equations; no
area ratio is applied. Strict upper row contraction and positive interval
Schur pivots are checked; a <=64-state block solve encloses the lower and
upper comparison solutions and thus the continuum fixed point under the
declared diffuse integral model. No arbitrary spatial uniformity claim.
Refinement preserves same-physical-scene parent bounds by intersection.
Material/emission edits invalidate old physical fields but retain kernel
pairs. Blocker edits invalidate old/new projected footprint pairs using
original intersects_footprint; stage the cache and scene before publication.
Hitscan reads pointwise enclosure, hull at shared boundaries. Full dense
block solve after cut change, no sublinear claim. Native written tests
only. Remaining: certified observer-directed patch selection, coarse
residual solve, general orientation, spectral integration and acceptance.


### Hitscan pointwise residual observation and actual spectral admission

A local probe evaluates the original fixed-point equation at the
requested point using retained surface field enclosures and point-to-
source Region kernel bounds. It intersects the result with the prior
leaf enclosure, without a global block solve. Point kernels share the
geometry-only cache and original blocker footprint invalidation.
SurfaceBand binds a wavelength bin and explicit calibrated density-to-
detector gain; acquire_surface_colour feeds complete bounded diffuse
energy to the existing CIE terminal. Test the coarse prior before any
probe, then probe unresolved bands, then split a selected surface
section only when still needed. Scores order work, not certify it;
actual colour admission is the certificate. Probe/split caps and
underlying <=64-state solve cap are explicit. Caller owns common
physical chart and complete spectral support (omitted bins are zero
by declared model). No coherent-field conversion. Native unexecuted.


### Executed independent pointwise surface model

Local Python Fraction/Q40 reference model native/tests/rtx_surface_section_model.py
Git blob cb40201f97c238dd76d7fa9db26634bd8bd94e09:
120 finite two-plane quadrature fixtures (58 nonuniform), 960 coarse
point inclusions, 1,920 fine point inclusions, 1,440 parent-meet
checks, 960 local point-equation probe checks, and 1,353 direct
positive Schur coordinate inclusions over 300 additional random
matrices. Exact independent dense Gauss-Jordan comparison; Q40
model arithmetic uses unbounded Python integers, not native i128
range acceptance. Geometry fixture uses rational pi surrogate 22/7
and exact finite point-sampled block mass extrema, not the actual
native Region kernel or a continuum experiment. No GPU or CI.


## Retained positive comparison factor and bordered refinement

PositiveFactor retains a checked interval inverse of I-T for the actual
nonnegative comparison coefficient box. Cold positive elimination
applies to all identity RHS columns; emission-only edits use the retained
inverse. To split coordinate p, retain the unchanged principal block
using R_uu-R_up R_pu/R_pp. Nonnegative inverse entries and diagonal >=1
are justified by strict contraction; intersect those constraints.
Border with two children: U=C T_uf, V=T_fu C, Z=(I-T_ff-T_fu U)^-1,
new inverse [[C+UZV,UZ],[ZV,Z]]. Unchanged coefficients must agree
exactly; acquire only new row/column geometry. Positive pivots and
determinant checked in interval arithmetic. Successful border uses
quadratic matrix products, not cold cubic factorization; dependency
inflation can refuse and explicitly fall back to cold factor. Separate
cold/bordered/refused counts and retained coefficient count.
Same-scene parent intersection remains mandatory. Current cap 64,
dense inverse storage and complete row check remain; not an H-matrix
or general sublinear scene algorithm. Native regressions written.


### Deferred local physical equation refinement

The actual SurfaceColour acquisition now uses refine_local rather than
forcing the global comparison inverse to the finer leaf count.
For a selected parent, compute the two child receiver rows using the
complete retained source enclosures, then intersect each result with
its parent. No same-plane transfer in this restricted geometry.
All other leaf enclosures remain valid and unchanged. tighten_local
can propagate one selected row's newer constraints without a dense
matrix. Local section cap 4096; per-pair kernel acquisition retains
its existing explicit budget. No fine inverse or fine contraction
proof is needed for same-scene interval meets. The old coarse factor
is retained but its dimension is checked before all use; explicit
rebase_factor or global refine can cold-rebase <=64 leaves. Material
and blocker edits still require a global rebase when a current factor
is absent; above 64 they refuse, not silently reuse stale bounds.
Observation loop uses actual CIE admission and local refinements.
Native regression source checks no block products, unchanged sibling,
local propagation, explicit rebase, and stale-factor refusal/rebuild.


### Analytic plane contraction and signed revision transport on deferred cuts

For two facing diffuse planes, the full-plane nonnegative kernel has
unit mass: integral_0^infty 2*z^2*r/(z^2+r^2)^2 dr=1. Finite support
and blockers only reduce it. Thus the physical operator has sup norm
at most max reflectance, independent of interval row overestimation.
Strict reflectance <1 enables a safe coarse field prior even if the
two-state comparison inverse refuses (e.g. near touching surfaces).
The failed cold attempt is counted, but its detailed geometry work
is not exposed by the previous error API. Local probes/splits tighten
the prior without a dense inverse.

For an emission/material edit, bound the signed defect on the old
physical solution by |delta E|+|delta rho|*old global field upper.
For a blocker edit, use the union of old/new footprints against the
opposite-plane root hull; affected rows have defect <=rho*old upper
since |V'-V|<=1 and full-plane mass <=1. Unaffected rows have zero
direct defect, not zero indirect change. The new global difference
radius is max defect/(1-q_new), improved per row by defect_i+rho_i
times that radius. Widen old enclosures and intersect the new analytic
prior; clear stale factor. The deferred-cut edit path can therefore
operate beyond the <=64 dense factor cap, up to local section cap,
when strict analytic contraction holds. Cache invalidation still
scans retained pairs; no general sublinear geometry revision claim.
Explicit residual edit also available on a current factor. Existing
current-factor edit route retained. Physical parameter identities on
unchanged sections are required. Full-plane analytic proof and
machine/continuum correspondence still not kernel accepted.


### Independent execution receipt: retained factor and local revisions

Local Python exact Fraction/Q40 model rtx_border_local_model.py,
blob 4e9fd5293e30312479cf8a83b1f0d18c5017df55: 100 fixtures x
5 consecutive borders (500 successes, zero pivot refusals in this
cohort), 40,500 inverse entry inclusions (lower, upper, interior
coefficient selections), 13,500 cold inverse entry inclusions;
100 separate finite positive transport fixtures x10 local splits,
3,200 refined-point inclusions, 8,800 unchanged-point inclusions,
2,000 same-witness meets. Local rtx_revision_residual_model.py,
blob 5a15671e6478d7eff366e64db1e30ae10b78ae3d: 160 finite
networks x5 signed emission/material/visibility changes, 6,400
coordinate difference and new prior inclusions. Python integers
are unbounded; exact finite reference matrices, not native i128,
GPU or continuum qualification. Formal specialist 67ca871b contains
the retained entry and same-witness cover algebra. No CI used.


### Persistent source hierarchy and bounded complete interaction cuts

SurfaceSectionResident retains the binary source tree with stable
node IDs, leaf-index incidence and internal hulls of pointwise fields.
Hull is not a sum or average. Every field publication refreshes the
tree; local tightening/split updates ancestor hulls. Hitscan uses
tree point lookup, including both sides of shared boundaries.
hierarchical_row starts from the whole opposite surface, with a
sound Region kernel bound times the hull of its complete source
field. A source-node split replaces its exact contribution endpoints
by the sum of two child contributions; meet each complete total.
No omitted subtree is dropped. Kernel mass <=1 is a safe extra
analytic constraint. Explicit node budget <=8191; counters include
all attempted successful node acquisitions/cache hits and internal
opens. refine_virtual computes only the two selected receiver rows
using bounded complete source cuts. Actual CIE consumer first probes
one source node, doubles the node budget on unresolved observations,
and uses bounded virtual splits. Legacy full-leaf probes/splits
remain reference paths. Source tree lookup is proportional to visited
tree nodes, but leaf Vec insertion and full physical revision hull
refresh are still linear; geometry cache invalidation scans retained
pairs. No general sublinear guarantee. Native tests source-written.


### Independent complete hierarchical row receipt

Executed exact finite model native/tests/rtx_hierarchical_row_model.py
(blob a7eb4d0be324900380a91db1f6a714d71f686321) on 120 fixtures,
696 budgeted queries, 4,518 cut replacement/coverage checks.
Full-budget cohort: 6,241 acquired nodes vs 8,783 full binary tree
nodes, 58 root-only stops (including uniform-field and occlusion
cases). Every query encloses the exact finite source sum and
increasing budgets never widen the retained meet. Counts are
model node visits, not native geometry execution or frame timing.
Actual Rust integration and Agda kernel remain unexecuted.


## Reconciled P0 after retained operator virtualization

Formal head 2197c020 extends original coherent/regional owners
with RetainedSchurExact, DeferredSurfaceRows, HierarchicalSourceCut
and PlaneMassNumerator. Algebra and finite enclosure bodies are
source-written, not kernel accepted. Classical hierarchical
radiosity and conservative physical radiosity bounds explicitly
attributed in PRIOR_ART.md.

A/B: same-scene virtual source/receiver cuts, local equation meets,
retained inverse borders and physical edit defects now source
written for restricted two-plane diffuse geometry. Remaining:
persistent active source-cut continuation across observer probes
(currently repeats bounded traversal with cached geometry);
nonlinear/large-scale factor conditioning, generalized geometry
visibility incidence and nonparallel surface acquisition.
C: general oriented interface geometry, angular response, coherent
and diffuse scene weld, measured/calibrated radiometry remain.
D: Rust compilation, native regression execution, analytic
continuum and machine correspondence, Agda kernel acceptance.
E: resident Vulkan dispatch, bounded host/device lifecycle and
matched rendering quality/time/memory comparison. No CI or GPU
execution; no SLR edits. The 58 root-only stops refer to full-budget
queries (not necessarily distinct fixtures), and the 6241/8783
node counts compare against a complete binary-tree traversal,
not an optimized leaf-only or GPU baseline.


## Retained active source partitions and exact endpoint continuation

SurfaceSectionResident now owns bounded active source cuts keyed by
receiver plane/rectangle and exact reflectance endpoints. Retain each
active node's contribution, source hull and child topology, total
endpoint sum, best same-physical-revision meet, split priority and
hint ranking. Stable probe calls reuse the active cut without
replaying root, old terms or validation scan; increasing cumulative
budgets acquire only new children. Same-scene tree changes check
active snapshots and replace changed terms exactly, including newly
openable nodes. Physical generation changes discard old best meets;
unchanged valid terms may be reused. Blocker edits mark old/new
projected active pair footprints after successful scene publication.
Dirty refresh exceeding the per-call node cap restarts at root with
no stale physical bounds; same-revision best can survive. Smaller
budget can reuse a previously tighter cut. Retained active slots
independently capped by existing cache_limit; full cuts not retained
if capacity exhausted. Counters expose replay, validation, refresh,
restart and geometry tests. Current mutation checks scan active
terms, and blocker invalidation scans retained cuts; no inverse
incidence or sublinear global revision claim. Written native
regressions for progressive replay, edits, exact blocked recovery,
budget and release. Native unexecuted.


## Oriented planar geometry and geometry-derived dielectric frames

New bounded_oriented is a consumer of the original Q40 Interval,
BoundedInterface, BoundedJones and optical_chart Surface carriers.
Integer orthogonal rectangle charts admit nonparallel orientation;
normal from exact edge cross product, strict affine separation from
corner projection or AABB separation. For every receiver point in a
normalized chart rectangle, acquire complete source-region bounds
on the front-side Lambertian cos(theta_r)cos(theta_s)/(pi*r^2)
integral. Opaque axis-aligned blocker segment footprints enclose
crossings; fully blocked is exact zero, unresolved gives zero
lower bound, disjoint is clear. If interval distance cannot exclude
zero despite affine separation, use the planar cosine-weighted
solid-angle upper mass 1, not an unbounded division. Complete
source cut uses exact endpoint replacement and meet. Density and
uniform integrated-energy consumers remain distinct; the latter
can feed original PassiveNetwork. No arbitrary scene visibility
claim: declared blockers complete for the pair.

OrientedInterface derives incidence cosine, reflected direction,
Snell transmission direction and common s/p basis from actual
integer incident direction and oriented patch. Exact normal
incidence uses chart tangent gauge; oblique s from raw cross
product, p=s cross direction, retaining existing Fresnel convention.
TIR has no propagating branch. Exact collinearity/positive direction
required for incident-frame Jones transition. No next-hit discovery
or automatically bound outgoing-to-incoming path yet. Written
native tests include nonparallel mass, full occlusion, backface,
normal and oblique incidence, TIR and shared-ray frame checks.
Analytic planar mass bound and geometric continuum correspondence
remain proof obligations; native compiler unavailable.


### One mixed diffuse/coherent point admission

SpectralReceiver::acquire_mixed_point uses the same original CIE
observer with additional physical SurfaceBand diffuse fields,
generation-checked coherent sparse frontier fields, optional fixed
coherent endpoints (compressed specular/Jones receipts) and the
owner's existing additional diffuse background. SurfaceBand
explicit gain and exact Q40->Q80 energy regrid; never interpret
diffuse energy as complex amplitude. Reuse original checked
EnergyInterval addition (made public to repair the existing
cross-crate private method call). All coherent fields of a common
bin/mode sum before power via original collect_energy_bounds.
Missing fields never zero. Try complete coarse/retained field
enclosures first, then acquire missing coherent fields or alternate
bounded coherent and diffuse refinement; actual CIE admission is
the only terminal. Diffuse uses retained hierarchical point cuts
and bounded virtual splits. Independent per-owner reservations.
Mixed codes never become standard SpectralReceiver cached codes;
retained coherent bounds remain reusable. Caller binds common
physical receiver chart, complete source ownership, mode/phase
identity and radiometric units; not full automatic scene coupling.
Written native test covers coherent cancellation, no work on dark
diffuse and isolation from standard observation cache. Unexecuted.


### Executed independent retained-cut continuation

Local native/tests/rtx_retained_cut_model.py (blob
107fe44e077aa4b3f12731fc8787c9ed1e3d44c2) executed with exact
integer geometry mass and source hulls: 150 fixtures x6 progressive
budgets, 900 cold-equivalent progressive results, 9378 retained vs
17928 cold term acquisitions, 900 stable zero-acquisition replays.
150 same-scene narrowing queries and 1200 physical revision queries
preserved exact finite containment; 4258 refreshed terms and 552
budgeted restarts in those mutation cohorts. Complete source cover
and exact active endpoint sum checked at every query. Newly openable
unchanged-hull root exercised separately. Reference uses active scans
even on stable calls; counts refer to term acquisition only, not
validation or native runtime. No native or hardware execution.


### Executed oriented and mixed observation model

Local native/tests/rtx_oriented_mixed_model.py (blob
44ff34ebf463a9a931f7460edda562b2c2ff4e7f) executes independent
unbounded-integer Q40 and exact rational sampled geometry:
180 nonparallel patch fixtures, 58,320 sampled kernel/area
inclusions, 19,440 exact segment visibility classifications,
1,620 complete child quadrature comparisons. Pi reference is a
rational inside the Machin enclosure, not an assertion of exact
continuum quadrature. 300 ray fixtures: 1,707 component checks
against exact rational reflection and 60-digit Decimal Snell
reference, including TIR and critical interval refusal. 300
mixed energy fixtures: 1,500 exact numerator bin inclusions
with coherent grouping before power and Q40->Q80 diffuse regrid.
No native i128, continuum, kernel or GPU qualification.
Formal head 7f13ab56 adds retained endpoint, revision meet,
oriented vector and mixed energy algebra in existing owners.


## Reconciled P0 — persistent cuts, oriented acquisition, mixed observer

A/B: retained complete source partitions, exact endpoint continuation,
same-scene best meets and budgeted revision reopening are now
source-written; finite reference receipts are committed. Active
dependency checks after tree mutation and blocker marking still scan
retained terms. Inverse-indexed dirty incidence and scalable cache
eviction/compaction remain. The current virtual surface field solver
remains restricted to two facing parallel surfaces.

C: oriented separated integer orthogonal rectangular pair acquisition,
nonparallel diffuse cosine kernels, opaque axis-aligned blocker
enclosures, and geometry-derived dielectric incidence and s/p ray
frames are source-written. The original passive network can consume
bounded oriented coupling coefficients in the declared uniform-energy
model. Arbitrarily oriented blocker/triangle scene discovery, persistent
general oriented spatial surface-field solve, outgoing-to-next-hit
path/frame binding, rough/angular scattering, and physical coupling
between coherent and diffuse sources remain. Mixed-point admission
combines diffuse sections, coherent frontier fields and optional
compressed specular endpoints in the original energy/CIE owner,
not yet a general closed scene solver. No measured radiometry or
automatic spatial/phase registration.

D/E: no native Rust or Agda compiler in the current environment;
source-written tests and formal bodies are not accepted. Independent
finite integer/Fraction/Decimal models executed and pinned; no CI,
native i128, GPU or Vulkan execution, and no SLR edits. Formal head
7f13ab56. Next: compile and repair original owners when local
toolchains are available; general oriented persistent field acquisition,
geometric path/frame closure, and resident Vulkan admission.


## Persistent oriented surface forest and mixed observer — 2026-12-09

Native 17287b9b adds OrientedSceneResident, stable source-tree node
IDs, complete per-receiver source forest cuts, exact endpoint
replacement, ancestor hulls, local row meets and normalized hitscan.
All distinct separated patch pairs are present (same planar patch has
zero self transfer). Unlike the two-plane route, admission explicitly
certifies the SUM of pairwise upper row masses after receiver
reflectance, q<1; independent unit planar masses cannot establish a
unit scene mass when projected directions overlap. Prior is
max(E)/(1-q). No automatic first-hit occlusion or arbitrary-scene
claim. Up to 64 patches, 4096 total nodes, 262144 retained terms,
bounded pair acquisition and aggregate constructor caps.

6dcdf698 adds bounded round-robin leaf sweeps and normalized point
probes; 60aa3e64 shares the original calibrated energy regrid;
b7243edc routes OrientedSurfaceBand through the original mixed
SpectralReceiver admission loop, preserving coherent amplitude
grouping, generation-safe field reuse, and no mixed code caching
as a standard code. 82b19850 adds source regressions. One oriented
scene per supplied spectral band, common chart and calibration remain
caller premises. The observer probes selected receiver leaves; fair
global sweeps are explicit, not yet automatic dependency scheduling.

2f53b193 retains complete active source cuts and geometric terms on
material revisions, discards old best meets by generation, and
reopens only terms not certified clear of old/new blocker geometry.
Root pair recertification and all dirty marks are staged before
publication. All fields reset to a new certified prior (no signed
difference-radius reuse yet). Dirty terms beyond a query budget leave
the current valid field unchanged and the old cut pending; no stale
total admitted. Unchanged source support remains resident. Native
de6d691b adds combined-mass refusal and selective blocker tests.
Root pair and active term invalidation still scan; region metadata
is rebuilt on blocker edits; no sublinear work claim.

Independent exact finite reference: initial local model 100 scenes,
5000 operations, 201588 field inclusions, 3255 cut openings,
200 emission revisions. Revised committed native/tests/
rtx_oriented_scene_revision_model.py (c0dd0df4, exact local Git blob
e4b3692318b02d454a81b872dfc9f75d5c1ae9e2) executes 100 scenes,
5000 operations, 207106 field inclusions, 2980 cut openings,
200 emission edits, 200 finite visibility-matrix edits, 133 dirty
reopens, 25 insufficient dirty-budget cases, 5934 retained-term
instances across material revisions. Exact Fraction Gauss-Jordan
comparison against every retained node, complete cut checks and
endpoint sum checks. The model recalculates finite masses for term
comparison and uses separate dirty/open budgets: not a native
acquisition-count or runtime comparison. No physical blocker or
continuum proof in this finite matrix model.

Formal e1b4cb82 extends RTXRegionalTransferExact.OrientedSceneForest
using original finite product, sum, same-value meet and exact
replacement lemmas. Strict real integral contraction and native
machine correspondence still external, formal body not kernel checked.

Remaining P0: certify combined first-hit angular support (or stronger
weighted row certificate), scalable inverse-indexed interaction graph
and automatic observer-directed source/receiver dependency scheduling;
signed physical revision radius on oriented fields; general scene
visibility/path discovery and outgoing-to-next-hit frame closure;
rough/angular scattering and full coupled diffuse/coherent equations;
radiometric calibration and analytic/kernel/native/Vulkan acceptance.
No native Rust compiler or Agda toolchain available; no CI, GPU or SLR
changes. Native regressions source-written only.


## Weighted contraction and signed oriented physical revision — 2026-12-10

Native 5d857855 replaces the oriented scene's scalar row prior with a
retained SceneCertificate: complete nonnegative Q40 upper matrix A,
strictly positive exact Q40 weights w, upper weighted row sums,
q<1 and per-surface field caps. Unweighted w=1 is the first candidate.
If refused, bounded recurrence w <- 1+A w proposes further weights
(at most 64 updates, weight cap 2^20, outward checked arithmetic).
Every candidate is certified independently, not a complete spectral
radius decision procedure. Weighted cap_i = w_i max_j(E_j/w_j)/(1-q).
The underlying physical integral domination remains conditional on
the existing regional kernel and complete declared support premises.
No assertion of general first-hit visibility or passive conservation.

Revision d = (E'-E)+(T'-T)X is computed on the retained old physical
field. Material edits use the signed emission/reflectance difference
and old incoming field bound; affected blocker pairs use the interval
difference of two integrals of the SAME old field; unaffected pairs
have zero direct defect. For opaque insertion/removal d has the
appropriate nonpositive/nonnegative sign (d9e00fef); replacement is
not necessarily monotone. With the new certificate, take a normalized
defect interval containing zero and all d_i/w_i, divide by 1-q,
intersect each weighted global shift with its signed local equation
d_i + [0, (A'w)_i]*normalizedShift, then meet old field + shift with
the new physical prior. Stage all fields before publication.
Old cut best values still invalidate by generation, and dirty
geometry still requires complete budgeted refresh. No direct
same-witness meet between different physical revisions.

340d4fff integrates four-hop reverse influence in weighted root
coordinates into actual oriented point acquisition. One upstream row
at most per unresolved probe shares its term budget; the receiver
then performs a zero-new-acquisition refresh. Alternate receiver
and upstream split hints; scoring uses normalized source field width.
The influence is only ordering, not a certified attribution or
convergence/complexity claim. Existing complete cuts and CIE admission
remain authoritative; fair explicit sweeps remain available.
6f89dd3a and 53b4a37c expose dependency_rows in shared observer work.
Native source tests cover weighted admission vs unweighted refusal,
one-surface signed revision, upstream shared budget and monotone
blocker insertion/removal. All native tests are unexecuted.

Independent executed native/tests/rtx_weighted_revision_model.py
(954c4e72; verified Git blob a4d8e5e8c0ee537914f650993fb14112a568a13c)
uses Q40 unbounded integer interval operations and exact Fraction
Gauss-Jordan solutions on 100 finite nonnormal 3–6-surface scenes,
two spatial cells per surface. 100/100 initial weighted admissions,
1200 revisions, 32832 old/difference/new point inclusions;
300 positive and 300 negative emission revisions, 300 finite
visibility coefficient reductions, 300 unchanged-scene controls.
Explicit unstable matrix refusal. Positive/negative/zero sign
assertions passed. This is a finite comparison model, not native
i128, physical blocker, reflectance-edit, scheduler performance or
continuum validation. The reference does not use the extra monotone
blocker sign clip (which remains a source-written native refinement).

Formal dea687f9 adds WeightedSceneComparison: complete weighted
positive row majorant by finite induction and transported same-new-
witness meet. Reuses RTXCoherentTransportExact.RetainedSchurExact.
physicalRevision for the signed algebra, with existing source-cut
revision and enclosure owners. Real resolvent positivity/contraction,
signed interval translation and machine correspondence remain
separate from the finite Nat seams. Agda not kernel checked.

Remaining: tighter/scalable root mass certificate (first-hit angular
support or stronger weights/region subdivision), inverse indexed
dependencies and quantitative acquisition progress, general scene
visibility/path discovery and outgoing-to-next-hit frame closure,
rough/angular scattering and coupled coherent/diffuse equations,
measured radiometry, analytic and native/kernel acceptance, resident
Vulkan and matched-quality timing. No CI, native Rust or Agda
execution, GPU benchmarks or SLR edits.


## Closed opaque first-hit scene and retained angular cover — 2026-12-10

Native f08ecfdc introduces explicit new_first_hit (legacy independent
pair semantics preserved). Each distinct separated oriented rectangle
pair includes all other scene patches as two-sided opaque open-leg
occluders. Back faces absorb rather than transmit. Unresolved interval
crossings lower visibility to zero without dropping possible mass.
The full opaque first-hit model has exclusive angular support and
therefore a joint row bound rho_i * max_j(w_j), intersected with the
ordinary complete weighted pair upper bound. The prior now can use
max reflectance <1 without requiring all pair upper estimates to
sum below one. Analytic chart/measure correspondence remains external.

eb45f76d adds a retained complete angular cut per receiver leaf:
five faces of a unit cube in the local orthonormal receiver frame
cover the outward hemisphere up to null seams. The unnormalized
direction's cosine mass Jacobian is z/(pi |d|^4). Each angular cell
has a nearest strictly ordered hit (front-facing source or absorbed),
escape, or unresolved; unresolved contributes once using the common
source field upper cap. The complete incoming integral also meets
the exclusive hemisphere cap. Resolved hit UV intervals consume
the hull of every intersected source leaf. New angular cells have
an independent explicit acquisition budget; split replaces a cell
with both children; old geometry persists across material changes.
Angular cuts currently clear on blocker edits (pair cuts still
selectively reopen), and receiver splits retire their old angular cut.
Maximum 8191 active cells per cut, 262144 across cuts; budget is new
cell acquisitions, not a time bound. Nearest classifier currently
refuses a bundle if any candidate is ambiguous even if some of those
candidates could be proved farther away by a tighter classifier.
The same nearest opaque-hit classifier supplies first_hit_ray for
camera observations, not yet a persistent camera/tile implementation.
d4d0fac8 validates shared blocker chart admissibility and writes tests
for opaque back-face occlusion, angular replay, joint cap and edit
reuse. Native tests unexecuted.

Independent executed native/tests/rtx_first_hit_model.py (6ff7dfe7,
verified exact local/repository blob edf617ef00823d39dc3564ef4f3f70173e1a7709):
20 axis-aligned rational fixtures, 6400 complete angular cells,
2337 resolved and 4063 unresolved, 7011 exact ray-label comparisons
on resolved cells, 19200 point Jacobian enclosures and 20 complete
mass enclosures of 1. All assertions passed; this is exact rational
sample checking, not native Q40, arbitrary oriented geometry,
analytic cube-face integration or completeness of angular admission.
Formal ecf6dc9a FirstHitAngularCover supplies exclusive finite labels,
eligible mass <= complete support and common field cap; real geometry,
null seams, first-hit/area change of variables and machine bounds
remain open. No Agda kernel execution.

## Actual visual demo milestone — from physical field to camera image

Native integration example oriented_visual_demo.rs (89884f15,
9802623d) is source-written against the actual first-hit scene owner,
not the old per-pixel toy renderer. Five separated rectangular
patches (floor/back/two side walls/emitter), movable opaque blocker,
three declared synthetic point-energy spectral bins 450/550/610 nm,
48x32 perspective-camera pixels. Uses the original CIE observer and
Q40->Q80 energy numerator conversion; no invented RGB lighting
operator. This first demo consumes solved diffuse domain enclosures
directly at the camera, not the mixed coherent acquisition loop.
Coarse, refined, moved-warm and moved-cold stages generate separate
admitted, midpoint diagnostic preview and status PPMs. White status
means admitted surface code; amber spectral unresolved; magenta
geometry unresolved; dark grey escape/absorbed. Midpoint is explicitly
noncertified, not a substitute for admission. Same-scene prior admitted
codes must persist; warm/cold common admitted codes must match;
zero common admitted surface pixels is inconclusive. The example
currently rerenders camera pixels each stage; no resident presentation
or performance claim.

Independent ACTUAL sampled reference render executed with NumPy:
native/tests/rtx_visual_reference.py (08a35f77, verified blob
1d07175a659e98f25c06d8732ca973ef57fcabeb), generated
native/tests/oriented_visual_reference.svg (25e43893, verified blob
e1b83c7271fa4106818a6bcea4eadc0d2e951910). Same room and blocker
x=4 -> x=7, 720 quadrature sites, 3 spectral point bins, 96x64 pixels;
2696 changed pixels. Finite sampled upper row sums after material
weight 0.5295914253519527 and 0.5342892014269034; floating residual
rounded to zero after 40 updates. This is a deliberately separate
floating finite quadrature/nearest-site reference, not a continuous
error bound, native renderer output, speed comparison, or measured
radiometry. Its purpose is an actual visual target and shadow/colour
motion sanity check. Uses bundled CIE rows and a floating standard
XYZ-to-sRGB matrix; exact admission only in the native observer.

### Demo-first execution gates (supersede broad feature accumulation)

D0 — Local build closure: pin the sibling dashiCORE native_fourier
revision, cargo test --release for standalone and integration crates;
repair native compilation, range refusals and actual first-hit/
revision regressions. No CI. Execute relevant Agda modules separately;
do not label the analytic continuum premises closed by finite proofs.

D1 — First physical CPU image: run the new integration example; commit
actual PPM or converted PNG images and exact command/head/receipt.
Require nonzero admitted surface pixels (not escape), show explicit
unresolved status, demonstrate visible direct/indirect diffuse
illumination and blocker motion. Keep diagnostic preview separate.
Current source is ready for build qualification; no native frame
has been produced in this environment.

D2 — Improve admission before adding materials: measure geometry vs
spectral unresolved counts and width; tighten near/far candidate
dominance, source-side angular cover, spatial receiver subdivision,
upstream dependency refinement. Use bounded scheduling until a
predeclared coverage target (initial target >=90% of geometrically
resolved surface pixels at 48x32) or report the remaining width/cap
blockers. Never admit approximate codes as exact. Compare against
independent dense same-model reference and warm/cold new scene;
point-sampled reference is diagnostic, not exact continuum oracle.

D3 — Persistent visual consumer: weld actual camera hit/domain and
spectral receipts into existing Frame/ResidentView, tile incidence
and generation-safe patches. Move blocker/light and camera; verify
cold/warm matched admitted output, no stale pixels, report row/term/
angular acquisitions, dirty tiles, memory and bytes separately.
Incremental scene transport is source-written; demo currently
rerenders every pixel.

D4 — Resident Vulkan: lower bounded kernels and presentation through
existing native device infrastructure, compile on actual RX 580,
qualify arithmetic and host/device lifecycle, then measure cold vs
warm frame time and matched quality vs an ordinary reference.
No unmeasured RTX-like or GPU performance claims.

D5 — Extend image content only after D1–D3: geometric reflected
next-hit paths and frame closure, specular dielectric/mirror demo,
then rough/angular scattering and fully coupled diffuse/coherent
spectral equations. General mesh/virtual geometry composition,
automatic registration and measured calibration remain separate.
No need to finish all D5 before demonstrating restricted diffuse
transport. Analytic continuum and Agda acceptance proceed alongside
native implementation; current finite lemmas not kernel accepted.
No SLR changes, CI, native compiler or GPU execution.


## Demo complexity acceptance — 2026-12-10 (controlling P0 clarification)

The earlier computational-optimality objective remains controlling, not
superseded by first-image delivery: minimize total geometry discovery,
compilation, physical interaction, retained state, revision, observer,
and presentation costs at the SAME declared fidelity. Target
T_epsilon(n)=O(n+K_epsilon+Delta_epsilon) only under an explicit
admitted scene family and accounted amortized setup; reusable physical
acquisition/revision ideally o(n), not a theorem for arbitrary scenes.
Explicit dense output requires Omega(n) writes. Distinguish compressed
tile output or resident patch presentation from dense materialization.
Shannon/MDL measures representation and side-information costs, not
the computational lower bound on acquiring a physical witness.

### Source audit and current improvements

For S separated patches, B extra blockers, L surface tree nodes,
P active source terms, A angular cells, n display pixels, J weight
candidates: initial construction explicitly creates S(S-1) directed
pairs and copies O(S^2(S+B)) occluder metadata. Each actual pair cell
may test O(S+B) blockers; acquisition cap does not erase queue or
arithmetic work. Weighted root certificate O(J S^2), J<=65;
candidate matrix slots counted (not instruction counts). Row
tightening clones and scans the active source cut, and still scans
priority candidates at every source split. Root/cut inventory
scans, field ancestor publications and sweep nodes also cost work.
A blocker edit scans all pairs and active pair terms, re-certifies
root weights and transports every node, clears all angular cuts.
These are NOT inverse-indexed selective complexity bounds.
Four-hop influence scoring visits dense root matrices and source
nodes; this scheduling path is not fully counted by demo row
receipts. No universal small-frontier or cheap-discovery claim.

2d11f74c replaces repeated angular contribution refolds and linear
priority scans with exact stored endpoint replacements and ordered
queue entries, on an immutable current source-field snapshot within
each probe. A retained starting cut of A cells with k splits performs
A+2k term evaluations and priority considerations, versus
A+sum_{j=1}^k(A+j) full term evaluations. Ordered tree queue adds
O((A+k) log(A+k)) upper bound, plus geometry, source domain visits,
copying and field publication. No claim about time or convergence.
Root-cap scan and cut inventory are still repeated per probe.
Independent executed finite reference b8844673, verified Git blob
431e90c073e8f49b1044bb4a58993cac96677d8e, 20 seeds per split count:

| Splits | Full term evaluations | Incremental evaluations |
| ---: | ---: | ---: |
| 16 | 4420 | 740 |
| 64 | 48100 | 2660 |
| 256 | 683620 | 10340 |
| 1024 | 10598500 | 41060 |

81600 exact assertions passed (full fold equality, truth containment,
complete witness sum). Synthetic nonnegative integer cells, not
actual angular scene geometry, native Q40 range, timing or GPU.
258.1x at 1024 splits is a term-evaluation ratio only.

50683171, 8f775b46 expose cold pair/kernel/blocker/copy and matrix
slot counts, retained row clone/scan/priority/sweep/root-mass hits,
revision pair/term scans and discarded angular cells, ancestor writes
and logical inventory. Angular receipts additionally expose actual
candidate tests, domain visits, term evaluations and priority entries.
These count named work only; tree comparisons, allocation, memory
traffic and instruction counts still require instrumentation.
93e436a8 separates camera candidate tests, CIE and preview evaluations,
domain-tree visits, cached hits, file bytes and wall-clock stage
measurements. Same-scene camera hit cache reused across refinement,
invalidated wholesale before blocker changes; dense cache O(n).
f3eb1e7f adds actual regional camera tile admission: interval ray
bundle over all pixel centres, complete hit-domain field hull and
same CIE code test. Whole tile only if common code or proven
escape/absorbed; otherwise binary split to individual pixels.
No dense oracle input; dense comparator used AFTER acquisition.
For n pixels at most 2n-1 visited binary nodes; worst-case can cost
more than dense; no guaranteed sublinear claim. Count terminal
tiles, bundle candidate tests, CIE calls, domain visits, output
pixels/bytes, and dense-only/tile-only/common admissions. The current
tile path is cold each render, does not retain tile hierarchy or
patch presentation yet. 83cca24f adds separate resolution,
spatial split depth and angular acquisition budget arguments;
e47d7778 prints the angular receipt. Higher image resolution alone
does not refine physical penumbrae. Native source-written, not run.

### Acceptance ladder: complexity is a gate at EVERY stage

D0 compile standalone/integration and Agda locally; record build
heads and all refusals. D1 actual image with stage-specific work
receipt; distinguish admitted and diagnostic. D2 jointly sweep
display resolution (48x32, 96x64, 192x128, 384x256), spatial
depth and angular budget separately; report geometric/spectral
coverage over ALL pixels as well as resolved surface denominator,
common codes and mismatch/refusal counts. Equal admitted coverage
and same physical chart/units, distortion and output mode before
timing ratios. Compare dense and region paths including failed
coarse queries, queue/scan/copy, and file/presentation cost separately.
Do not equate a larger image with higher optical fidelity.
D3 retain camera/tile and physical dependency indexes; move blocker,
light and camera; compare warm vs cold at equal accepted fidelity.
Charge full old/new incidence discovery, affected dependency
closure, actual tile/pixel updates, cache capacity/eviction and
initial build, resident bytes and traffic; measure amortized setup
over explicit horizon and report static replay separately.
D4 measure resident Vulkan on RX580 at matched fidelity including
uploads, dispatches, sync, timestamp queries, allocation and
presentation. Compare strong ordinary baselines (NVIDIA RTXPT,
RTXDI and Nanite/Lumen where hardware/semantics appropriate);
no direct hardware parity claim. D5 expand material models without
dropping the accounting. No performance acceptance on fewer
acquisitions alone.

The next actual architectural P0 is persistent regional camera/tile
and inverse source/receiver/occluder incidence, plus eliminating
row-cut scan/copy and repeated certificate/geometry metadata work.
Then share spectral-independent geometry across bands, and integrate
the existing virtual geometry / Fourier / causal residual owners
rather than treating the five-patch demo as general geometry.
Maintain the original rate-compute-distortion ledger including
model/side info, signed innovations, transmitted bytes, actual
memory and amortized costs. No SLR changes, CI or native/GPU execution.


## Reverse source incidence and resident regional camera — 2026-12-10

d1c46bb9 maintains one reverse (source node, receiver row) link per
active source term, with a constant-time logical term-count read.
Opening a source term stages the removal of its parent and insertion
of its children; transient staged links cancel. Retiring a receiver
cut removes all its links. Source topology changes and changed field
hulls (including ancestor hulls) notify their actual subscribers.
The current generation, pending membership and available split
reservation determine the stable row fast path: zero cut copies,
zero term scans and zero new acquisitions when no work is needed.
A pending row still clones and scans its complete cut. A per-query
ordered split queue avoids rescanning it at every split. This is
not yet a persistent per-term dirty queue or a transactional
in-place cut update.

fb3adc41/3fff3047 add bounded pending-row processing; fair sweeps
remain necessary for cold and optional refinement. A physical
revision seeds all retained rows, so no local-revision closure
claim. Pending budget inspection scans dirty flags and is counted.
Topology refinement reports link removals/notifications. Ordered
set operations, node visits and link storage count separately.
The material edit API still does not return a full work receipt;
refining a receiver also retires its angular cut (discarded-cell
count not yet exposed on the split receipt).

df25dc62 adds a persistent binary TileResident to the restricted
fixed-camera demo, not yet the general Frame/ResidentView owner.
Retained leaves cache first-hit geometry and spectral outcomes.
Static replay consumes existing receipts, without new first-hit
or CIE calls, and still visits the tree and writes dense output.
An admitted code remains true under same-witness field tightening.
Spectral refusal is retried after the field epoch changes. Physical
revision invalidates colour by generation. Old/new blocker miss
certificates (314febce) can exclude an entire camera subtree from
geometry reopening; ambiguous support descends to its leaves.
The tree does not yet coarsen or have a source-field-to-tile reverse
index; all colour receipts are reconsidered after physical edits.
The camera owner assumes the same fixed camera, three bands with
the same geometry and its explicit edit stream; not a general
cross-owner receipt protocol. Dense materialization is still
Theta(n), and tree visits may be Theta(n). Blocker guard worst case
visits the entire retained tree; spatially localized misses can
make it much cheaper. Counts are actual logical counters when
native demo runs, not current timing evidence.

223e888a integrates counted split/reverse inventory, indexed warm
pending passes plus fair passes, static tile replay and warm/cold
tile checks in the existing demo. Common admitted code equality
does not establish matched coverage; zero common remains inconclusive.
No new native image or GPU result was produced.

Executed independent integer model 527a8033
(native/tests/rtx_reverse_tile_model.mjs; fetched blob
cce25dd76a1674e7465e420a02d960cfc93949fc):
40 incidence fixtures, 8000 source/topology mutations, 256 rows
and 128 sources per fixture; 2048000 dense row discovery checks
versus 126500 reverse notifications, 1914160 stable row replays,
16000 link mutations. 100 separate one-dimensional screen support
fixtures, 4096 leaves each: 409600 flat leaf tests vs 17528 binary
guard visits, 2106 excluded subtrees. All 2056100 assertions passed.
The fixed deterministic synthetic topology and 1D interval support
are not scene distributions, actual optical guard counts, timing,
or a native/compiler receipt. Reference fold for pending rows
is deliberately dense; only stable replay equality and reverse
membership are tested, not a sparse within-row solver.

Next P0: per-term dirty incidence and staged in-place updates;
share geometry metadata across bands/pairs; inverse blocker
support discovery over physical interactions (currently scans all
root pairs/terms and clears all angular cuts); local signed field
majorants and source-domain-to-image dependencies; coarsening
and actual Frame/ResidentView patch presentation. Compile and run
D0-D2 before claiming native acceptance; run warm/cold at matched
coverage and report actual memory/traffic/time on the target.
No SLR changes, CI, native compiler or GPU execution.


## Controlling integration phase: bidirectional optical fibres and delta rendering — 2026-12-10

User-origin clarification: the camera's projected resolution constrains
world-geometry acquisition, and world geometry constrains possible camera
observations. Extend virtualized geometry to every optical interaction.
This supersedes treating the current isolated diffuse room/TileResident
as the final architecture, not its existing D0-D2 execution gates.

### Unified acquisition contract

Start with a camera region, aperture/shutter sample domain, spectral
band and observer error/code target. Intersect the screen hierarchy with
the source-owned world hierarchy (frustum/projected support, conservative
occlusion and nearest-hit). A frustum only supplies candidate primary
visibility, not a global illumination cull: offscreen emitters, blockers,
reflections and scattering remain reachable. A hit yields a typed
surface/chart footprint, not just an object ID or one representative ray.
Pull through ordered material/reflection/refraction/angular/wave maps;
push physical contributions forward on the same witness. Share demand
unions by canonical source addresses while retaining each endpoint's
weights, phase, chart, ownership and error budget. Split screen, world,
aperture, angular, wavelength or interaction coordinates according to
remaining observer error and charged incremental work, not a fixed scan
order. Fallback to terminal rays, quadrature or literal wave evaluation
when no regional certificate suffices. Do not assume arbitrary paths
commute, are reversible, or can be losslessly merged.

Reuse virtual_geometry.rs Frontier/ColourFrontier; optical_chart.rs
Chart.acquire_tile, pull_source_box, SourceTexture/SourceResident;
wave_chart.rs PullIndex/PulledRow; angular_spectrum.rs RegionalWave,
RegionalMoments/MomentSource; oriented scene field forest, first-hit
angular cuts, weighted contraction, reverse source subscribers and
pending rows; mixed SpectralReceiver and actual Frame/ResidentView/LitView
delta owners. Current interfaces are restricted and not all compatible:
typed stable geometry/chart registration and interval correspondence
are deliverables, not assumed. No parallel renderer or replacement FFT.

For a fixed positive diffuse operator X=E+TX, linear pre-CIE endpoint
functional P, Z=P+ZT, approximate field Xhat, residual r=E+T Xhat-Xhat:
Y-Yhat=Zr. Weighted contraction gives a complete tail bound; use
componentwise upper Z and local signed residual enclosures to bound
observer error. For A upper comparison, Aw<=qw, P nonnegative, tail
after powers 0..m in Zr is bounded by
(Pw)*q^(m+1)/(1-q)*max_i |r_i|/w_i. This bound uses the actual admitted
physical operator/measure, or a sound comparison on it; a clipped joint
row cap alone is NOT a componentwise adjoint matrix certificate.
For varying P or T, explicitly transport delta rather than pretending
the fixed-operator identity covers edits. Tile common-code admission is
stronger than tile mean; preserve per-pixel targets or declare distortion.
For coherent amplitudes propagate complex corrections before detector
power, with |delta power| <= 2|F||delta F|+|delta F|^2. Never combine
incoherent energy as amplitude. Replace four-hop heuristic only after
certified residual and tail producer is integrated. Compare cost-normalized
error reduction policies; no global greedy optimality claim.

### Physical bokeh: first new integrated optical demonstrator

Finite aperture and focus are part of endpoint demand, not postprocessing.
For ideal thin lens f>0, z,z_f>f and pupil diameter a, image distance
v(z)=fz/(z-f); sensor at v(z_f); geometric blur diameter
c=a*|1-v(z_f)/v(z)|=a*f*|z-z_f|/[z*(z_f-f)]. Convert to pixel units using
sensor pitch. Use this as a footprint/LOD proposal, NOT a standalone
error certificate. Actual endpoint is pixel footprint x pupil region x
shutter x spectral measure. Pull to surfaces using common focus-plane
geometry, bound visibility/throughput over the complete aperture;
independent aperture contributions integrate radiance for incoherent
geometric optics. Depth discontinuities, partially occluded pupil,
aperture shape/vignetting, anamorphic footprints and high-frequency
sources require residual opening. Avoid reusing a center-ray hit across
a pupil without a complete visibility witness. Focus plane sharp in the
geometric model, not zero diffraction blur at finite wavelength.
Reuse GeometricalOpticsRefractionLensPrismExact (thin lens/Snell/dispersion
receipt, not a numerical solver), AsphericSagSurfaceNormalExact,
AsphericCausticManipulationExact and existing Fresnel/Jones frames.
For wave optics use complex pupil A(u) exp(i phi_lambda(u)) including
defocus; propagate amplitude through the original physical Fresnel/RS
or admitted Fourier chart, then square within coherence modes. A
depth-dependent PSF convolution is admissible only on an appropriate
incoherent, approximately shift-invariant chart with bounded remainder;
not a global screen blur at occlusion boundaries. Include finite detector
support, energy normalization/throughput, sampling, aliasing and tail
bounds. Use existing selected-output FFT/region moment owners.

Visual acceptance: three depths with fine texture and isolated bright
highlights, foreground occluder, circular and polygonal apertures,
rack focus and aperture changes; pinhole comparison, focus-plane
sharpness, measured geometric blur diameter, finite-aperture dense
reference, energy/coverage and occlusion checks. Wave pupil Airy
control separate from geometrical defocus. Demonstrate reduced world
detail acquisition only at matched observer fidelity, report source
summary build cost and aperture integration work. Higher display
resolution alone does not satisfy these requirements.

### Boundary optics: edge refraction versus diffraction

Do not conflate interface Snell/Fresnel refraction, finite-source
geometric penumbra, aperture/knife-edge wave diffraction, and caustic
normal forms. They can all be represented by indexed boundary fibres
but have different physical operators and regimes. A geometric
occlusion receipt bounds ray transport only; it is not a proof of zero
wavefield in a shadow. Mark boundary support and wavelength/geometry
scale; use local scalar diffraction reference (straightedge Fresnel
integrals), then existing RegionalWave/RegionalMoments/Maxwell TE/TM
routes on admitted geometry, with phase and polarization, validity,
error and overlap/no-double-counting conditions. Use direct full
aperture integration as comparator; do not simply add a diffraction
term to a geometric field without a justified decomposition.
CatastropheDiffractionNormalFormExact (Berry-Upstill fold/Airy,
cusp/Pearcey) is a typed regime seam, NOT a numerical evaluator
or universal edge model. OpticalPhenomenaKernelBridge,
FresnelAngularSpectrumPropagationExact and MultiscaleApertureSynthesis-
KernelBridge supply source/regime/measurement seams; the last explicitly
retains wavelength, support, noise and phase calibration constraints.
See prior OpticalMoireMaxwellKKMaxCut20261107 for same-field and
boundary-source discipline. Cross-pollinate passive optical/radio
boundary propagation only with actual geometry/material/wavelength
registration. Exact earlier user-referenced radar edge-refractance
owner not located in this audit: do not claim adopted radar theorem
or measured equivalence. Record it as a donor-recovery task, not a
blocking prerequisite for the optical straightedge demo.
External controls: PBRT v4 Projective Camera Models
https://www.pbr-book.org/4ed/Cameras_and_Film/Projective_Camera_Models ;
MIT Foundations of Computer Vision Lenses https://visionbook.mit.edu/lenses.html ;
NIST DLMF 7.SB1 https://dlmf.nist.gov/7.SB1 ;
ITU-R P.526-16 diffraction (radio regime reference, not optical validation)
https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.526-16-202511-I%21%21TOC-HTM-E.htm .
Diffraction comparison deliverable: slit/straightedge, geometric shadow
vs wavelength-dependent wave response, aperture change, near/far regime
and energy/phase error against independent reference. No universal
edge or full Maxwell solver claimed.

### Delta-rendering is the presentation and compute contract

Retain the original owner/parent/sequence, exact integer principal
shift and disjoint patch receiver; extend it to actual optical state.
Current tile cache retains geometry and same-generation codes, but
reconsiders colour globally after edits; it is not yet sparse optical
presentation. Source/world-to-field-to-aperture/tile reverse incidence
must include old AND new support, unresolved/zero/cancelled paths,
disocclusion and reflected/refracted/blurred footprints. Camera motion
changes P, source/material changes E or T, focus/aperture changes P
(and possibly camera-optics chart), geometry edits may change both.
For fixed common physical chart:
(I-T_new) delta X = delta E + delta T X_old,
delta Y = P_new delta X + delta P X_old.
Transport signed corrections on the same physical witness; never meet
different revisions directly. Apply prior/shift/warp only if its
validity is proved; otherwise predict and bound/reopen residual.
No stale colour from primary-visibility-only clearance. Separate
static replay, camera-only, focus/aperture-only, material/light,
moving blocker, offscreen changes, specular motion and disocclusion.
Return versioned disjoint changed regions/codes or explicit Unknown;
stale, wrong-owner, missing sequence and overlapping replacements
refused. No unchanged pixel rewrite in resident patch mode; full
scanout or explicit dense output charged separately. Reuse prior
dashitest signed YCoCg-R/support/ternary/context codec and Fourier
delta owners as attributed in earlier ledger; coded bits, metadata,
initial cache, shared source data and GPU transfer measured separately
from physical acquisition. No hidden current-frame truth oracle.

### Deliverable order (controlling; retain D0-D5 identifiers)

D0 build/qualification: local Rust tests, pinned CORE dependency and
Agda owners; no CI. D1 actual bounded pinhole CPU room image and
unresolved mask, dense reference and native receipts. Do not block
D0/D1 on lens or edge effects.
D2a unified primary pull: weld virtual geometry to TileResident and
surface chart, share projected footprint queries/geometry across bands,
exact complete-cover/candidate tests, region vs terminal comparator.
D2b recursive transport pull: one diffuse receiver-to-source-to-emitter
fixture with shared demand union, forward field and backward residual
certificate; replace four-hop heuristic for admitted positive model;
matched-code/error and complete tail comparisons. Per-term reverse
dirty incidence, inverse blocker support and staged updates charged.
D2c finite-aperture bokeh: geometric thin-lens first, rack focus/iris,
aperture-region visibility and source-LOD comparisons. Wave aperture
PSF/edge extension below; do not hide unresolved pixels.
D3 delta rendering: integrate original Frame/ResidentView/LitView
and actual optical generation/sequence/patch protocol. Retain shared
geometry, material, field and aperture receipts; source-to-image
inverse incidence and old/new support, tile coarsening, camera/focus/
blocker/light changes; warm vs independent cold same-fidelity frames.
Report resident patch bytes and actual changed writes separately from
dense output. D3 can overlap D2 after first native image.
D4 resident Vulkan on RX580: native compute/raster/selected Fourier
and patch submission, GPU lifecycle/fences, actual memory/traffic,
dispatch, latency, matched-fidelity comparators. No hardware RT
assumption. D5 extend mirror/refraction/path-frame closure, rough/
coherent coupling and wave aperture/edge diffraction (D5a straightedge
and pupil control before general materials); use same observer and
delta protocol. No D5 requirement blocks first diffuse demo.

Every gate keeps the original complexity objective:
T_epsilon <= charged setup/H + discovery + unique acquired sections
+ retained application + residual closure + actual presentation.
Dense explicit n-pixel output requires Omega(n) writes; regional or
resident updates need not. Record n, scene size, active geometry and
interaction nodes, aperture cells, rank/frequency/coherence modes,
failed proposals, index operations, bytes and time. Sweep display
resolution separately from focus/aperture and physical detail.
Compare equivalent physical model and accepted fidelity, not blur
versus sharp images; include worst-case fallback and offscreen/global
closure. No universal sublinear theorem or performance promotion.
This is a roadmap/source crosswalk only; no native code, kernel
execution, GPU benchmark or new formal acceptance in this update.


## Controlling cross-domain implementation phase: caustics and multiscale world dynamics (2026-12-10)

This extends D2/D3/D5, not a replacement for D0/D1. No separate
renderer, universal physics theorem, new FFT or alternate NS Clay
programme. Read user attachments as proposed comparison: Phasis-like
sparse multiscale cells, conservative transfers, subcycling and learned
effective laws; exact Phasis repository, license and claimed named
implementation structures were not independently verified. Treat as
candidate inspiration, not adopted code or proof. Camera-conditioned
detail is a rendering criterion, not a license to stop evolving unseen
physical state. Offscreen changes can later affect visible observations,
collisions, pressure, illumination or gameplay.

### Actual prior-owner audit and gap

Agda master TrajectoryProjectionCausticExact (blob 7f2d363e) distinguishes
projection criticality, stationary action, source weighting, interference
and distinct histories. AsphericCausticManipulationExact (cefe1852) and
InverseCausticNumericalProducerExact (ebb9537e) specify ray maps, target
flux and same-source residuals; their string evidence fields are not
computed analytic proofs. CatastropheDiffractionNormalFormExact supplies
fold/Airy and cusp/Pearcey regime labels, not integral evaluation.
CausticFreeformSourceAtlasExact already attributes Light in Power and
Zhou/Sun/Deng/Zhang surface-source design (2026). Retain these owners.
Use actual surface normals, Fresnel/Jones frame and path law before
classifying a physical caustic. Need complete branches, visibility,
finite-aperture source/detector measure, flux/étendue and polarization
where required. Critical determinant alone is not an energy estimate,
and fold/cusp degeneracy needs derivative/transversality checks.

NS donor: master Docs/roadmaps/NS369SimilarityCertificateReplay20261127.md,
PR #1279 original orientation/Gram/finite Euler-Galerkin adapter; #1543
signed rate donor, #1291 indexed geometry, #1551 similarity/multishell.
Lean #123 signed curl and R854 consumers, coercive/adjoint and quadratic
inverse bodies are source-written donor math, not a fluid runtime or
independent continuum solution. Reuse original NSTriadKNComplex3Galerkin-
EquationAudit and signed three-grade/curl/triad shells; do not infer
continuum NS regularity, blowup or a universal closure from finite
calculations. CoarseDynamicsCommutatorExact retains the commuting defect;
its canonical rational example is not a physical fluid solver. 369
radix hierarchy in 1D 3, 2D 9, 3D 27 children, orientation/face incidence
and signed residuals; 3/6/9 physics labels not automatically identical
to spatial arity. Existing native virtual geometry and source summaries
remain owners. Native Fourier P0 (selected-output FFT, resident plans,
strict VkFFT comparison, normalization and boundary checks) is donor,
not another FFT to implement. Bishop exact Machin binary splitting
scripts/check_bishop_fast_pi_binary_split.py (513ba638) and
check_bishop_fast_pi_sympy.py retain rational interval and Gaussian
identity; same-source Bishop real semantics are distinct. For optical
phase theta=2*pi*ell/lambda, use an outward pi interval and path-length
interval with same units; error <= 2*pi_upper*delta_ell/lambda +
2*delta_pi*|ell|/lambda (if lambda exact and delta_pi encloses chosen pi
approximation). Chord <= min(2,phase error); wavelength uncertainty,
amplitude, accumulation, aliasing and quadrature separately charged.
Do not make fastest-pi throughput a per-ray computation or claim it
proves the fastest FFT. Cache phase constants at precision keyed by
actual error budget; benchmark bit complexity and shared setup.

### Executed finite progress (not a physical lens or 3D Navier-Stokes run)

Native src/caustic_chart.rs 39b3472b/1e6e5831, exported 1437cdd7:
fold normal form f(s)=s^2+shift, uniform integer source points
[-radius,radius]. Strict half-open prefix on |s| via monotone binary
search; both branches retained, zero counted once. Exact selected bin
mass prefix(right)-prefix(left); O(log N) predicates per edge, O(m log N)
for m selected bins, no dense source enumeration. Shift delta returns
signed nonzero mass changes with complete edge scan still charged.
Continuous uniform [-1,1] with normalized source flux, x=s^2:
CDF sqrt(x) for 0<=x<=1; bin sqrt(b)-sqrt(a). Integer outward sqrt
bracket with input/scale <=2^40, intermediates <=2^120; no point
Jacobian division at the fold. No wave Airy evaluator, no arbitrary
source measure/physical map producer. For same measure and
|g-f|<=delta, eroded B-=[a+delta,b-delta) (empty if reversed)
and dilated B+=[a-delta,b+delta) give exact inclusion
f^-1(B-) subset g^-1(B) subset f^-1(B+); native bounded_bin for
finite uniform lattice. Use projection error to decide coarse admission
even at singularity. Nonuniform weight requires existing source prefix/
moment producer; delta mass and spectral/energy transfer need explicit
normalization and chart registration.

Native src/coarse_flow.rs ea206a1b/b3842178, exported 733d5407:
restricted periodic scalar nonnegative quantized Burgers-like experiment,
face flux floor(u^2/(2*den)), checked ranges, u<=den input. Same shared
face used once; fine step u'_i=u_i+F_(i-1)-F_i. Block balance
M'=M+F_left-F_right, internal faces cancel. Resident boundary_step
uses block masses and already acquired boundary fluxes, O(block count)
without interior scan; discovery or flux prediction is not free.
Retained moments n,M,Q=sum(u^2), exact merge and variance numerator
nQ-M^2=sum_{i<j}(u_i-u_j)^2. Counterexample [4,4,4] and [0,4,8] have
same mass 12 but next block mass 12 vs 9 with left incoming 1.
Permutation [8,4,0] has identical mass and quadratic (indeed all
permutation-invariant moments) as [0,4,8] but next mass 13. Therefore
even moment-rich coarse law cannot infer boundary flux from unordered
statistics. Need oriented boundary traces, subgrid residual and time
flux registers; learned graduation is a proposal, not closure proof.
For equal-volume velocity vectors M=sum u,Q=sum uu^T,
nQ-MM^T=sum_{i<j}(u_i-u_j)(u_i-u_j)^T. PSD unresolved stress is exact
but its divergence/transport needs actual face and time data. Do not
assume vector velocity energy equals mass-weighted kinetic energy in
variable-density flow. Integer conservation does not imply continuum
accuracy, incompressibility or stable pressure/energy dynamics.

Formal source-written in existing Agda owners (specialist branch):
TrajectoryProjectionCausticExact.DetectorFluxPartition 3c19d803/38fb2186
proves disjoint detector split flux conservation and pointwise
eroded/dilated guards on Nat chart; geometric classification, signed/
real measure and machine correspondence still separate.
CoarseDynamicsCommutatorExact.FiniteFluxSeam 0e296520/bf0c3d94 proves
shared-face balance composition, concrete mass-only and mass+quadratic
nonfactorability. No new postulates. Not kernel checked; no Lean
duplicate introduced. Cross-prover use original NS source owners;
do not mark Clay obligations closed.

Independent local verification, no CI: native/tests/caustic_flow_reference.py
119a33df (blob df8d8b8018ea49abc8f52d702f44b1c200375015), 34527
assertions, 7963 bins (both old/new dense checks), 8000 block seams,
2000 rational square-root brackets and symbolic three-cell identity.
native/tests/caustic_boundary_reference.py c03eed66 (blob
2b48730fb7cb59342ab9ce147ab2890f5982183c), 5802 assertions including
5000 perturbed-bin enclosures, 800 resident block boundary comparisons,
permutation obstruction and exact 3x3 tensor identity. Total 40329.
native/tests/caustic_flow_visual.py (8d8c3a6d, blob c84f045158fac060b59161d2ab16f699e4c03ceb)
and [viewed visual proof/control](native/tests/caustic_flow.svg)
(fa98df81, blob a75557c5979f6bb07f628381c307dce4a08a71a2) generated
locally, inspected, corrected detector label, re-viewed, exact hashes
matched. SVG shows normal-form projection and scalar periodic step,
not native renderer output. All native regressions unexecuted:
Rust, Agda and Lean unavailable here. No GPU, CI, SLR changes.

### C4-style component and data ownership view

```plantuml
@startuml
rectangle "World dynamics (retained)" as W
rectangle "369 region / face / time hierarchy" as H
rectangle "Geometry & optical chart" as G
rectangle "Forward physical transport" as T
rectangle "Endpoint aperture / tile demand" as P
rectangle "Observer + resident delta presentation" as V
rectangle "Native Fourier / phase constants" as F
W --> H : conservative step + signed residual
H --> G : surface, normals, boundary uncertainty
G --> T : ordered optical interactions
P --> G : projected support / reverse demand
P --> T : backward influence and residual budget
F --> W : selected spectral operators
F --> T : regional wave propagation
T --> V : physical enclosures
V --> P : reopen only failed admission
H --> V : versioned affected support
@enduml
```
This is a component/dataflow diagram, not a claim of implemented
interface completeness. Keep authoritative physical state separate from
camera and presentation state, source IDs/units/version/order stable.
Formal ZKP-style work contract: O=physical and endpoint observables,
R=required matched-fidelity result, C=existing code owners, S=retained
world and camera state, L=indexed spatial/temporal/spectral carrier,
P=coarse proposal, G=admitted residual guard, F=unpaid error/cost gap.
Precondition same physical law, chart/units, complete support and
declared error; invariants conservative face ownership and signed
residual, flux branch uniqueness, spectral coherence, generation;
postcondition accepted observation or explicit Unknown, not silently
discarded fine state. Separate model risk, resource risk and actual
acceptance. ISO/ITIL/NIST/quality requirements are design inputs:
traceable provenance, change/revision controls, input/range validation,
fail-closed error, accessibility/plain language status, reproducible
tests and matched quality. No audited certification or compliance claim.

### Phases and exact remaining implementation/analytic welds

D0/D1 unchanged: compile and run existing native pinhole room;
do not require a physics engine to make the first actual native image.
D2a/b joint screen/world pull, shared geometry across bands, certified
observer residual, per-term and blocker inverse incidence as above.
D2c physical aperture/bokeh, complete visibility, rack focus and
optical detail-versus-cost demonstration.
D3 resident optical delta: camera/physical state revisions separated,
old/new source and observation support, original Frame/ResidentView
patch protocol, warm/cold matched fidelity and changed-write accounting.
D4 Vulkan on RX580: existing CORE/FFT, fences, resident resources, time
and traffic, compare strong baselines at matched model/error. No
hardware ray tracing assumption.

D5a caustic producer: (1) connect finite detector pullback to actual
surface and SourceResident measure; ray-map derivation using Snell/
reflection and geometric frame, derivative interval and branch
coverage, finite source/pupil/visibility; (2) adaptive fold/cusp
normal-form chart with map-error certificate, not inverse Jacobian at
criticality; verify preimage flux/energy, detector integration and
normalization against independent dense path/finite-aperture reference;
(3) physical Airy/Pearcey/straightedge wave transition with quantitative
validity/remainder and common amplitude/power chart, selected-output
Fourier/RS (not unqualified periodic FFT); (4) inverse manipulation via
existing numerical producer, actual same-surface ray law, target
residual, integrability, boundary/visibility and finite source. No
fresh conditional inverse theorem instead of producing these residuals.
Visual controls: moving glass/water/curved reflector, caustic fold
motion, extended light, edge and focus changes, actual native admitted
image + uncertainty map, compare ReSTIR/manifold and wave references.

D6a world physics kernel (parallel with D5 after D1): finite periodic
incompressible velocity/vorticity solver from actual NS Galerkin owner,
conservative divergence/pressure projection, discrete energy and
advection/viscosity balance, zero mode and alias/dealias, stable step
condition; start 2D periodic finite fixture then 3D signed curl/triad
operator. Use existing FFT for periodic pressure/diffusion with
same discretized symbol, nonperiodic/multiphase need boundary-aware
operator/multigrid rather than periodic substitution. Compare manufactured
solution, dense same-model timestep, conservation and convergence
against refinement. This is engineering, not a solution of Clay.

D6b 369 space-time adaptive dynamics: conservative integrated face
fluxes and time subcycling (coarse step spans an integer number of
fine steps, reflux with exact same shared integrated flux), prolong/
restrict preserving mass/momentum and explicitly accounted energy/
charge where model applies, positivity/CFL, local closure residual
including ordered face traces, pressure/nonlocal influence and memory.
Use coarse predictor only under a posteriori physical and requested
observable error and time-horizon guard; reopen on failure, no
camera-only deletion of future physical influence. Learned sparse
regression is optional proposal with independent residual/long-horizon
validation, not training-set-only acceptance. Compare AMR, adaptive
particle-grid, VOF/phase-field, vortex particle-mesh; do not require
all solvers. Record fine fallback and nonlocal coupling cost.

D6c coupled demo: evolving shallow-water/heightfield surface from
declared physical dynamics -> normal/curvature/displacement enclosures
-> actual refracted/reflected map -> detector caustic and aperture
observation. Start one-way fluid-to-optics coupling; optical force/
heating feedback only with physical constitutive law and conserved
exchange. Exact detector support error and old/new geometry/field
innovation -> existing reverse incidence -> resident changed tiles.
Demonstrate moving water caustics, rack focus, offscreen dynamics and
cold/warm replay. Same source and physical time chart, explicit
disocclusion, no fabricated rendered result. Add inverse wave-shape
manipulation only via admitted source/target residuals.

D6d scale/world engine integration: deterministic generation with
stable source identity and mutable state persistence; distinguish
procedural content from solved physical evolution and learned effective
law from exact renormalization. Multiscale collision/rigid body and
coupled media follow validated core. No assertion of quantum-to-universe
physics or universal generator. Original complexity P0 remains:
charge setup/H, active hierarchy/face/triad/optical modes, physical
steps (including subcycles), acquisition/discovery, closure, memory,
actual resident updates and dense presentation. Report error vs cost,
held-out temporal horizon, conservation drift, coverage/refusals,
cold/warm same-fidelity performance and fallback. Native compiler,
analytic continuum and physical calibration acceptance are separate.

### Source comparisons (2025-2026)

Guided ReSTIR FG+ (Kern et al., EGSR 2026):
https://diglib7.eg.org/items/f4bbd38a-fda9-4c43-afc9-dd31e3c5eec1 ;
Steinberg/Pharr Wave Tracing (2026):
https://research.nvidia.com/labs/rtr/publication/steinberg2026pathintegral/ ;
Hong et al. Sample Space Partitioning and Spatiotemporal Resampling
for Specular Manifold Sampling (2025):
https://research.nvidia.com/labs/rtr/publication/hong2025partition/ ;
Zhou et al. Computational Caustic Design for Surface Light Source
(2026 journal, 2025 preprint): https://arxiv.org/abs/2511.09361 ;
Sun/Deng/Zhang Double-Freeform Lens Design (2026 preprint):
https://arxiv.org/abs/2604.00831 ;
Cirrus adaptive hybrid particle-grid flow maps (2025):
https://doi.org/10.1145/3731190 ;
Adaptive Phase-Field-FLIP (2025):
https://www.animation.rwth-aachen.de/publication/0594/ ;
adaptive vortex particle-mesh (2026):
https://doi.org/10.1016/j.cma.2025.118638 .
These are algorithmic/physical comparators, not adopted implementation
or evidence of relative speed. Preserve classical finite-volume/reflux,
LES stress, pushforward measure, fold normal form and binary search
attribution, plus previous source ledgers. No universal optimality.


### Same-round heightfield-to-caustic continuation

e5a43cc4/7b46c620 extend the existing caustic_chart with a restricted
continuous piecewise-affine paraxial HeightRayChart. Source nodes
equally spaced, projected y_j=base*j+gain*(h_(j+1)-h_(j-1)),
clamped endpoint slopes, uniform unit flux per source segment.
This is the slope-dependent small-angle/fixed-depth approximation
with a declared gain, not the exact physical Snell map; derive
physical gain from spacing, indices and propagation distance and
bound slope/depth/normal/refraction errors before admission. Linear
interpolation of nodal projected positions admits reversed and
collapsed segments. Detector mass per segment = overlap length /
absolute projected width; a collapsed segment is a unit atom in
exactly one half-open bin. Outward integer interval at supplied
scale; no division by zero. Source measure, gain/units and boundary
convention explicit. Signed local height edit changes at most two
projected nodes and four adjacent segments. Retain one reusable
HeightRayDelta with old/new endpoints, evaluate per-bin old/new
contribution endpoints and replace exactly in the retained total.
No single-bin mutation that loses old geometry before other bins
consume it. Owner/sequence and detector inverse incidence still
external; initial bin mass scans all segments, bin discovery not
free. This is a numerical seam toward D6c, not a time-integrated
fluid-to-water renderer. Fluid state and height not equated.

Independent height_ray_reference.py d5b34367 (blob
421aea7c17f69df93ac1ebafc7c81ca59f42551f), exact Fraction source-
coordinate clipping vs projected interval and outward Q10 mass
bounds. 100 fixtures, 2000 local edits, 8000 bin updates, 22000
assertions. Warm endpoint sums equal full cold sums; exact affine
mass contained; all untouched nodes/segments unchanged. 58352
old+new local segment evaluations vs 264240 cold evaluations
(4.53x ratio, excludes initial acquisition, bin selection, memory,
geometry update and actual execution overhead). No native timing
or full scene, exact Snell, wave, physical fluid or continuum claim.
Combined independent checks this round 62329. Actual next weld is
bind HeightRayChart to existing source summary, stable world
surface IDs, physical refraction receipt and detector reverse
incidence, not another generic model. Formal pullback and
shared-face proof remain unexecuted; native and Agda not accepted.


## Paper cross-pollination: paired optical fibres, regional waves and conservative space-time transfer — 2026-12-10

Continuation of D2/D3/D5/D6. Read Zhou et al. and Sun et al. full
HTML method sections, Steinberg/Pharr publisher weak-local path
integral and beam sections, and the accessible author/publisher
descriptions of Hong et al., Kern et al., Cirrus, PF-FLIP and
adaptive VPM. Full method/implementation audit of the latter five
is not complete. These are attributed finite extensions, not
claims of reproducing eight complete algorithms. No donor code
copied. Preserve original geometry, proof and source authority.

| Original paper (authors retain authorship) | Adopted finite seam | Still unpaid |
| --- | --- | --- |
| Zhou, Sun, Deng, Zhang, Computational Caustic Design for Surface Light Source, TVCG 2026, [DOI](https://doi.org/10.1109/TVCG.2025.3633081), arXiv:2511.09361v2 | nonnegative segment flux, weighted pullback and weighted revision | fit actual extended emitter, differentiable flux, boundary constraints, optical law and lens normal integrability |
| Sun, Deng, Zhang, Double-Freeform Lens Design for Angular-Spatial Control of Light Fields, 2026, [arXiv:2604.00831](https://arxiv.org/abs/2604.00831) | same-source dual-plane measurement; exact marginal insufficiency counterexample | paired OT construction, actual double surface Snell paths, incident mass and geometric barrier |
| Steinberg, Pharr, Wave Tracing: Generalizing The Path Integral To Wave Optics, CGF 2026, [DOI](https://doi.org/10.1111/cgf.70322) | exact one-axis covariance shear and signed coherent power | actual Gaussian/Wigner mode measure, elliptical cones, weak-local regime and omitted-tail bounds, footprint scattering and polarized propagation |
| Hong, Duan, Wang, Yuksel, Zeltner, Lin, Sample Space Partitioning and Spatiotemporal Resampling for Specular Manifold Sampling, SIGGRAPH Asia 2025, [DOI](https://doi.org/10.1145/3757377.3763927) | retained proposal + positive exploration support in existing finite reservoir | actual tile-constrained Newton manifold walk, Bernoulli/MIS/UCW laws and root coverage |
| Kern, Brüll, Kastning, Grosch, Guided ReSTIR FG+, EGSR 2026, [DOI](https://doi.org/10.2312/SR20261001) | same conditional reservoir seam and old/new detector support | photon path backprojection, random replay, temporal/spatial shift density and visibility, many-light candidate discovery |
| Wang, Feng, Li, Zhu, Cirrus, TOG 2025, [DOI](https://doi.org/10.1145/3731190) | affine map composition/delta algebra, same-measure deposition, temporal flux register | actual hybrid coarse grid long-range and fine particle long/short map/gradient transport, impulse recovery, pressure and interpolation |
| Braun, Bender, Thuerey, Adaptive Phase-Field-FLIP, TOG 2025, [DOI](https://doi.org/10.1145/3730854) | consistent signed momentum/mass deposition and reflux | actual two-phase mass/momentum law, phase-field and density contrast pressure solver, adaptive FLIP transfers |
| Balty, Duponcheel, Chatelain, adaptive multiresolution VPM, CMAME 2026, [DOI](https://doi.org/10.1016/j.cma.2025.118638) | conservative transfer and temporal interface balance | actual wavelet indicators, vortex moments, particle split/coarsening, boundary-aware elliptic solve and convergence |

### Implemented in the original owners, not a new architecture

Native caustic_chart.rs 640a9b76: HeightRayChart::new_weighted adds
nonnegative fixed segment flux, both branches/atoms preserved.
Mass and local edit receipts use the same weights. joint_mass
intersects two source-parameter preimages on the SAME segment
with a second paraxial gain; outward endpoint rounding preserves
bounds. Not independent detector marginal multiplication.
Agda AsphericCausticManipulationExact.PairedDetectorFlux
2f550049 proves marginal partition and explicit nonfactorability:
two equal-flux parallel vs crossing rays have identical first and
second marginal mass, distinct joint low-low mass. Source atlas
3c320831 registers Sun et al. alongside original Zhou reference.
The source-parameter intersection also applies to aperture,
two-view and temporal ray demands; do not identify shared source
coordinates by numerical equality alone across different owners.

Native caustic_chart.rs ec26d7a5/4de4fb6a/f505a56f: HeightDetector
owns chart, validated immutable detector partition, scale and
retained outward mass endpoints. Cold build is O(S*m) segment
evaluations for S segments and m bins, with explicit reservation.
One height edit affects <=2 projected nodes and <=4 segments.
Old/new projected support maps by binary search to <=8 index
ranges, merge/count union BEFORE allocating bin list; refuse if
over budget. For k affected bins discovery O(log m+k) at fixed
stencil and bounded number of ranges, update O(k) segment work
(no full partition scan or scene clone); public standalone
affected_bins still charges partition validation. Stage endpoint
replacement and restore old geometry on refusal; changed mass
intervals emitted as sparse parent/generation patch. Cold output
and actual rendered image still separate. Conservative closed
support can reopen one extra bin. Full support can be global;
current chart only paraxial and fixed weights. Joint observation
still scans all segments and no dual-plane resident delta.
Owner identity across detector instances and existing Frame/
ResidentView/CIE patch integration remain open. Generation alone
is not a globally unique owner. No native execution.

Native wave_chart.rs d3300f76: BeamMoments on one transverse
coordinate (x,c,k) transforms under x'=x+t*kcoord:
x'=x+2tc+t²k, c'=c+tk, k'=k for covariance entries. Preserve
determinant xk-c² and compose under t addition. This is classical
symplectic shear algebra, not an implementation of Steinberg/
Pharr's weakly-local approximation. Explicit integer range and
PSD admission; physical uncertainty relation, units and
multidimensional covariance/scattering remain separate.
Wave::power_delta computes 2 Re(conj(A)*dA)+|dA|² in the existing
coherent mode. Agda ShiftDiscreteWaveStep.RegionalMomentAlgebra
4df85657 supplies rational ring proofs of determinant preservation,
composition, and signed power; source e52ea9e9. Classical identities,
not novel claims. Need physical phase and normalization from Bishop
and CORE FFT owners, not another Fourier implementation.

Native restir_lod.rs 38ebce30: Reservoir::guided adds nonzero
exploration floor to current target plus retained prior on the
same enumerated candidates, then uses original conditional estimator.
All correction factors and current integrands must be fresh;
uniform ticket law, actual support coverage and geometric shifts
remain external. Proposal has no authority over omitted paths or
certified bounds. Agda RTXReSTIRLodExact.guidedExpectation 12f07420
reuses conditionalExpectation: if complete corrected sums agree,
expected estimates agree for different candidate proposals.
Sources c16b82af. No proof of global GRIS, temporal independence,
variance improvement or physical unbiased rendering.

Native coarse_flow.rs 960cad1f: TimeRegister accumulates actual
shared fine boundary flux across integer substeps; synchronize
uses existing boundary_step. reflux replaces provisional old
integrated flux by new shared fine flux with signed corrections.
subcycle executes ALL fine scalar cells and reports both fine
cell and coarse boundary counts; no adaptive speed claim.
Native c9f0976e: deposit uses one common denominator and a
partition of nonnegative supplied stencil weights; transports
mass and all signed momentum components without child rounding.
Conserved output numerator is den times original units; charge
dense output and all stencil visits. No automatic stencil
producer, pressure, energy conservation or physical FLIP/NS
claim. Agda CoarseDynamicsCommutatorExact.TemporalFluxComposition
6e83e22e supplies rational ring proofs for consecutive flux balance,
reflux, affine flow-map composition/delta, and weight distributivity.
Sources 9abd70d3. Reuse actual 369 signed/ordered faces and original
NS Galerkin owners; no continuum Clay claim. Time steps, density,
boundary and trajectory map semantics need independent checks.

### Independent verification

Local Python/SymPy run native/tests/rtx_paper_crosspollination_reference.py
09dc16d3, exact blob 52b5c50db4295a9525547daf25b7cbd233a5da08
verified: 11,803 checks (1000 weighted joint bounds, 9000 old/new
support-bin checks, 800 temporal/reflux checks, 500 deposition,
500 conditional estimator identities, 3 symbolic covariance and
power checks). These are exact finite controls, not native
execution. New HeightDetector rollback/cold comparison regressions
source-written; local model checks support, not the complete Rust
transaction. No compilers available, no CI, GPU, SLR or Lean edits.
No native timings or measured visual claim. No new postulates.

### Remaining exact welds, priority order

D0/D1 retain immediate first native room and actual image.
D2a/b join screen/world candidates, paired physical footprints,
source calibration and complete observer residual. D2c finite
aperture/dual-plane paired support and bokeh. D3 weld HeightDetector
patch to original optical field -> CIE -> Frame/ResidentView,
stable owner IDs and old/new support; measure actual changed writes.
D5a/b use Sun/Zhou original surface optimizer equations as the
physical producer (flux fit, normal integrability, two-plane OT,
actual Snell ray residual, visibility); retain complete branches.
Use Hong/Kern guidance to order acquisition, never replace a
complete bound with sampled estimates. Use Steinberg/Pharr
region/beam construction and actual weak-local scattering law
with explicit coherence and discarded-tail residual; compare
dense wave and physical caustic references; cache phase/FFT.
D6a/b/c weld Cirrus hybrid flow maps and PF-FLIP conservative
deposition / adaptive pressure to original 369/Galerkin and
VPM multiresolution detail; actual divergence/pressure/energy,
map Jacobian and temporal consistency first. Derive coupled
height/normals and true optical ray map from that physical state,
then resident detector and frame deltas. No physics pruning on
camera visibility alone. D4 actual Vulkan on target and matched
fidelity/coverage cost retained. Report discovery, setup, state,
reopened support, stencil/beam/FFT work, and presentation separately.

Sources retain authorship, original theorem assumptions and actual
publication status. All finite algebra, source-attributed donor
extensions and local implementations distinguished. Existing
formal source registry extended in its original modules. Not a
complete paper formalization, no claims of independent proof or
publication of donor theorems. Cross-pollination remains in
specialist branch; do not merge wholesale into master or claim
verified kernel acceptance.


## D6c physical surface-to-optics weld: first linear-wave control (2026-12-10)

Native dd1610b5 extends coarse_flow::LinearSurface with exact
periodic right/left characteristic translation for the classical
linearized shallow-water equations, c=sqrt(gH), Courant number 1.
eta=r+l, q/c=r-l; independently rotate characteristic arrays
with offset rather than integrate arbitrary numerical advection.
Conserves sums of eta, q/c and eta²+(q/c)². Initial max |r| +
max |l| <= H/10 controls amplitude, not long-wave/continuum error.
Optical height uses piecewise-linear nodal reconstruction of these
samples, a declared separate model. Physical preview scans all n
samples to detect changed heights; no sparse physics-discovery
claim. Even an instantaneously flat surface can retain nonzero
momentum and future influence. No nonlinear pressure, NS, actual
Cirrus/FLIP/VPM solver, or new Clay result.

Native ad5de1a0 extends caustic_chart with SnellFacet/WaterDetector.
Periodically continued piecewise-planar height strip; vertical
uniform incident flux (one unit per equal-width facet), single
lossless dielectric interface a/b=n_i/n_t, 0<a<b<=16, horizontal
absorbing detector at depth H, no intervening objects, diffraction,
multiple reflection, coherence, finite-source or absorption.
Admissible |height|<=dx/4 and <=H/10, hence |slope|<=1/2.
For d=dx, h=height difference, R²=b²d²+(b²-a²)h², transmitted
horizontal/downward slope s=h(R-ad)/(dR+ah²). Since |s|<=|h/d|
and global Lipschitz <=1/2, no second interface hit before
detector within periodic continuation. Only one period illuminated;
detector can extend beyond its horizontal extent. Physical ray
map affine on each planar facet, separate endpoint pairs at
normal discontinuities, not forced continuous through vertices.
Root bracket exact integer Q20 with bounded ranges; monotone
ratio endpoint bounds, signed floor/ceil. Map error <= maximum
outward endpoint width on that segment. Erode/dilate bins using
existing caustic pullback, then multiply nonnegative Fresnel
transmission brackets T=1-(Rs+Rp)/2 for unpolarized lossless
incidence. Output flux numerator denominator Q². Does not
normalize by detector area or equate radiance with flux. No
Fresnel/Jones amplitude or CIE observer claim.
Source law attribution: classical linear shallow water (LeVeque
et al. Clawpack Riemann book,
https://www.clawpack.org/riemann_book/html/Shallow_water.html );
classical Snell/Fresnel (Born & Wolf, Principles of Optics;
https://www.rp-photonics.com/fresnel_equations.html ).
Original eight-paper author/DOI ledger above unchanged. These
are restricted physical controls, not their complete algorithms.

Agda 58e25d00 VerticalIncidentFacet in original
GeometricalOpticsRefractionLensPrismExact proves rational
tangential/normal numerators, root monotonicity cross-product
and affine endpoint error identities. ea9b3fd8
LinearSurfaceConservation in CoarseDynamicsCommutatorExact proves
list-sum rotation and characteristic energy identity. Source-
written, not kernel-checked. Real normalization, sqrt interval
machine correspondence, Lipschitz global non-reentry and full
model error remain analytic obligations.

WaterDetector owns physical state, facets, immutable detector
partition, mass intervals, owner and generation. Cold acquisition
uses binary-search support per facet and evaluates only its
intersecting bins (not S*m dense pair scan). A time step stages
changed heights, union of adjacent facets, and old/new support
ranges before publication. Enforces facet and segment-bin incidence
budget; refusals leave time, geometry, mass, generation unchanged.
Physical sample scan and changed-height list construction still
dense O(n); budget is not a full runtime cap. For n samples,
m bins, k affected facets and I old+new incidence visits, work
includes O(n+k log n+k log m+I log m) upper-bound ordered map
accounting, fixed-range root searches, allocations and changed
bin copies. Full support/global wave motion may defeat sparsity.
Cold setup O(n log m+I_cold+m) plus fixed-range roots and allocation.
3bed6a7c WaterView follows original Frame/ResidentView immediate-
predecessor and owner protocol using producer-owned last patch;
checkpoint dense, subsequent apply writes only changed detector
intervals. Patch cloned once for returned receipt and retained
producer copy, charge both. No external transport authentication
or actual RGB/Frame weld. Code diagnostic is not CIE.

Independent local reference b67ad652, exact blob
ac5e76e512f3cede9eb9383418f09363fc494832:
water_caustic_reference.py ran 6721 assertions (1000 facet
fixtures, 6000 high-precision vector-optics endpoint/Fresnel/bin
checks, 360 conserved states and 360 exact warm/cold detector
comparisons, one symbolic energy identity). mpmath 60-digit
comparison with small numerical tolerance is high-precision
control, not interval proof; warm/cold arithmetic exact integers.
203939 old+new local segment-bin evaluations vs 320956 cold
evaluations over same 360 frames (1.57x count ratio). Excludes
initial build, physical sample scan, sqrt, range/index work,
memory, presentation and timing. Not native execution.
[Viewed SVG](native/tests/water_caustic.svg) 6c11462f exact blob
1b1bffe23821a2d0344b5b67a5e5f05553e7f900; generator a903e11a
blob 956c5bf8f837d25e4f1c6d3e549ad2c6933759f1. Rendered locally,
viewed, revised to show signed flux relative to flat water at
same scale, re-viewed, committed identical blobs. Peak midpoint
change 0.120 incident-facet units. No strong caustic fold or
long-wave physical validity claimed for this visual fixture.
Native source example 6bfc6aa6 generates time x detector
admitted/preview/status PPM, independent cold check each frame,
actual changed receiver writes and dense output bytes. Initial
Gaussian sample generation diagnostic; same integers warm/cold.
No native compiler or GPU execution; first actual native room
D0/D1 unchanged.

### Controlling remaining welds after this round

D6c now has a numerical physical-law producer for a restricted
linear-wave/planar-ray model. Do not replace with another general
receipt. Next: (1) improve physical validity, actual long-wave
regime and nonlinear or dispersive free surface with measured
model error; classical gravity/capillary dispersion and
finite periodic Galerkin pressure/velocity from original NS369,
not just arbitrary animated heights. (2) Extend 1D strip to 2D
surface facets/finite aperture and wavelength-dependent optical
law, complete visibility and weighted source measure, piecewise
affine polygon pushforward with certified overlap, folds and
proper determinant/criticality tests. (3) Use the existing
fold/paired source and wave owners to control curvature, true
caustic formation, diffraction and coherence. Weak smooth
long-wave small-amplitude geometry may not generate strong
bottom caustics: paraxial derivative
1+(1-eta)[(h')²+(H+h)h''] stays positive when curvature
effect small. Do not claim a fold from an illumination bump.
(4) Weld WaterView detector intervals to actual spectral
observer and existing Frame/ResidentView patch owner with
physical flux-to-radiance/area normalization and shared geometry,
and report CIE admission and actual changed screen writes.
(5) Introduce sparse characteristic support where physically
valid, conservative 369 face/time flux registers and nonlinear
pressure closure, compare to same physical model. D5 source
fit/OT, manifold/Guided ReSTIR and wave tracing remain actual
paper producer work, not discharged by these finite controls.
D4 matched-fidelity resident Vulkan remains unexecuted.
No SLR, CI, Lean or master merge.


## D6c: dispersive 2D surface and bounded detector triangles (2026-12-10)

Implemented in existing owners; no independent renderer or Fourier
engine. Native coarse_flow.rs eb9f0587 adds DispersiveSurface with
classical finite-depth inviscid linear gravity-capillary dispersion
omega²=(g k + sigma/rho k³)tanh(k H), nonzero integer wavevectors on
periodic square, analytic travelling mode time addresses. SI depth,
spacing, amplitude and surface tension/rho; explicit integer length
unit for rounded nodal heights, amplitude/steepness and Nyquist caps.
Classical sources: Cambridge DAMTP Mathematical Tripos II capillary
gravity waves (https://www.damtp.cam.ac.uk/user/hinch/teaching/D24c.pdf);
UT Austin Capillary Waves
https://farside.ph.utexas.edu/teaching/315/Waves/node87.html .
Selected-mode floating synthesis O(n² M), no rigorous transcendental,
FFT, nonlinear or time/space continuum error certificate. Exact
quantized planar mesh is a separate optical input; do not promote the
smooth-mode model to its reconstruction. Modal phase remains the seam
for original Bishop phase bounds and CORE selected FFT (not yet wired).

Native caustic_chart/plane.rs 6bea96cd, exposed acbda9b2, extends
Snell/Fresnel on periodic triangular facets, vertical uniform incident
light through one lossless interface a/b<1, horizontal absorbing
detector. Source flux one per equal-area triangle. For d=dx and
g=(height differences in x,y), R²=b²d²+(b²-a²)||g||²,
horizontal/downward direction is g*(R-ad)/(dR+a||g||²).
Use existing integer root bracket and Fresnel reflectance enclosure;
independent facet endpoints preserve discontinuous normals. Height
cap dx/4 implies each slope <=1/2, global Lipschitz <=sqrt(1/2);
transmitted horizontal/downward slope norm <= surface gradient norm,
so no second interface crossing under periodic continuation. One
illuminated period; finite detector may omit escaped flux. No other
objects, absorption, wavelength dispersion, coherent or wave model.
Flux-to-irradiance normalization by actual detector area relative
to source triangle area is explicit in diagnostic; not radiance/CIE.

Critical distinction: on one planar facet gradient p is constant and
ray map is x+(H+h)c p with c>=0. Jacobian I+c p p^T has
determinant 1+c||p||²>=1. No internal planar fold for this law;
neighboring facets overlap due to changing normals. For the smooth
ideal graph at stationary points (p=0), exact Snell map derivative
I+(H+h)(1-a/b) Hessian(h). For h=A cos(kx)+B cos(ky+phase),
A=220um, B=180um, H=.8m, period .036m, a/b=.75, determinant signs
are opposite at simultaneous maximum and x-minimum/y-maximum.
Rational 3.14<pi<3.15 inequalities checked: both diagonal entries
negative at maximum; first positive, second negative at mixed
stationary point. By continuity a critical point exists on the
smooth chart. This does NOT establish fold transversality/cusp type,
uniform smooth-to-mesh flux error or wave diffraction validity.
Formal source 6ab93962 PlanarFacetJacobian in existing Snell owner:
rank-one determinant, root ratio cross-product, barycentric endpoint
defect. ad595b5b ModalEnergyAlgebra in existing coarse dynamics:
rotation norm identity. Unit-circle, real derivative, interval and
machine correspondence and generic critical type remain separate.
No kernel acceptance.

Detector rectangle pullback operates in complete source triangle
coordinates, with 4 equal-area dyadic children. Vertex error shared
under barycentric interpolation; full inclusion/exclusion and
unresolved area upper bound. No division by projected determinant
or loss of collapsed source measure. Half-open bounds explicitly
handle constant-coordinate and nonconstant affine extrema. Depth
<=10; output denominator Q20 times 4^depth. Independent exact
rational polygon clipping in SOURCE parameter coordinates is oracle;
native uses bounded subdivision, not exact polygon intersection.
Next numerical optimization: checked rational clipping of eroded/
dilated source halfspaces with dyadic fallback, charge both. Avoid
yet another representation or sampling-only approximation.

PlaneDetector owns time, physical mode owner, nodal geometry, facet
enclosures, fixed detector edges and retained endpoint sums. Old/new
support and incident-square dependency cover stage full update before
publication. Explicit owner/generation predecessor PlaneView copies
only changed bins. Original first implementation re-evaluated old
subdivision contributions; 471f1bfc retains per-facet nonzero-upper
bin terms and reads them for endpoint subtraction, evaluates only
NEW changed facets. Limits 2,000,000 resident terms, read/facet/node
budgets (each separately bounded), semantic refusal leaves state
unchanged. Staged memory can include both new and old term rows;
record actual bytes separately. Dense selected-mode grid and changed
sample discovery still O(n² M+n²), candidate facet visits and root
brackets charged even when facet enclosure unchanged; support
binary searches O(log m_x+log m_y) per facet, I new incidences,
V dyadic subdivision nodes, R retained old term reads, B touched
bins with ordered-map operations O((I+R) log B) plus output changes.
No general global-wave speedup, no claim all edits sparse.
Initial setup O(n² M+n² log m+V_cold+m_x m_y) with separate
retained terms and presentation; depth worst-case 4^depth per
incidence. Cache rows remove old repeated acquisition but cost memory.

Independent exact model d6baec7c
[native/tests/plane_water_reference.py](native/tests/plane_water_reference.py)
blob 2671a7f775c0b09944023345d97bd5960b687c64: 2611 counted checks
(500 exact Fraction source polygon bounds for perturbed/possibly
degenerate maps, 2100 55-digit independent vector-optics endpoint
and Fresnel checks, five warm/cold integer frame comparisons, one
symbolic determinant and five rational smooth criticality/steepness
sign checks). Model reference also checks all untouched facets.
Revised retained cache warm nodes 55,069 vs cold 70,813 after
initialization over four moving and one static transition; 1,689
old retained term reads, final 500 retained terms; counts not
timings, static cold included in comparison. Original uncached
warm was 107,114 nodes and more expensive than cold. Count all
memory, candidate scans and physical synthesis separately.
Viewed [visual reference](native/tests/plane_water.svg) d33828f3
blob 864c49e502238c66398e54bf72e750967a277246, generator 58c166a1
blob 69b03a7cb984ba298a83455b504a9b5f6d7df599; generated locally,
inspected, revised display scale and re-viewed, both blobs exact
matches. 18x18 surface over 36x36mm, detector 52x52 1mm squares,
one period, depth 5; t=0 and .025s peak lower irradiance
16.565 and 31.538 times flat incident irradiance, midpoints
18.834 and 35.715. Width visual separate with declared display
curve; grid artifacts and finite aperture/crop explicit, no smooth
physical validation. Native example df15c92c writes diagnostic
admitted/preview/width images, warm/cold and static replay, stage
counts and timings when run. No native Rust/Agda/Lean compilation,
GPU, CI or SLR changes. No new postulates. Original eight-paper
attribution and remaining paper-algorithm scope unchanged.

Next controlling welds (do not defer D0/D1):
D2/D3: shared region geometry and actual observer/Frame delta,
multi-band flux-to-radiance calibration and CIE; no dense
frame reconstruction for sparse patches. D5/D6c: reduce excessive
triangle boundary work via exact clipped parameter area and
coarse-to-fine shared region tree; normal/curvature interpolation
error, smooth map enclosure, fold/cusp derivative tests and
wave transition; finite-aperture and extended source support.
D6a/b: actual NS369 finite Galerkin pressure/advection, adaptive
space-time flux and particle/grid coupling, nonlinear/dissipative
error. Replace selected floating mode proposal with original
Bishop/CORE phase/FFT producer and retain mode/geometry error,
measure selection versus dense FFT. Linear dispersive control
does not solve those. D4 still target native Vulkan after first
room image and matched fidelity. Do not confuse optical wavelength
with fluid spatial wavenumber. This round advances finite physical
and detector kernel, not a full-paper implementation or Clay proof.

### Moving-only accounting and modal control reconciliation

Independent plane_water_modal_reference.py (blob
445b7bcd1cb9948d65c1bf10addef95eba618242) executed and pinned:
cold initial 12,720 subdivision nodes; four moving transitions
55,069 cold and exactly 55,069 warm NEW subdivision nodes;
static comparison 15,744 cold and zero warm subdivision nodes.
Thus the combined 70,813-to-55,069 count improvement is entirely
static replay. Cached moving optical work equals cold subdivision
work and additionally reads old terms; it is NOT a moving-scene
speedup. Native static call still samples the dense surface and
compares samples, not zero total work. Global traveling modes move
essentially every facet. Localized wave packets/physical support,
coarse source summaries and checked polygon clipping are next
distinct optimization obligations. Report matched moving/static
costs independently. Additional test: 49 exact rational rotation
cases and symbolic norm identity; independent NumPy FFT of 41
unrounded two-mode snapshots (different wavenumbers) preserves
zero mean and weighted spectral potential-energy diagnostic to
declared numerical tolerance. Angular frequencies 35.42408275
and 56.48232578 rad/s; quantization within half length unit.
This is not a native FFT or nonlinear conservation certificate.


## D6c: exact bounded source clipping and retained 369 endpoint pull

Native caustic_chart/plane/clip.rs e61d236b implements checked i128
homogeneous convex halfspace clipping of the unit SOURCE triangle.
Original algorithm credit: Ivan E. Sutherland and Gary W. Hodgman,
Reentrant Polygon Clipping, CACM 17(1), 1974, pp.32–42,
https://doi.org/10.1145/360767.360802. No donor code copied.
Four affine detector constraints, at most seven polygon vertices;
strict half-open constant-coordinate handling, zero-area boundaries
for nonconstant affine coordinates. Homogeneous crossing with
opposite signs, gcd reduction, rational shoelace and final outward
rounding to denominator 4^depth. Same source measure; no division
by projected Jacobian. Erode/dilate by map-error radius then apply
Fresnel transmission interval. Checked overflow or unsupported
intermediate -> full dyadic fallback, never partial clipped result.
65455b4f integrates default CheckedClip and explicit Dyadic baseline,
whole-facet guards, separate root/clip/fallback/node counts and
combined integration budget. One bounded clip attempt can finish
before its charge is checked; not a hard wall-clock deadline.
Exact repeated time address returns empty owner/epoch patch with
zero physical samples or optical acquisition. Static compare and
moving compare separate.

Independent [clipping reference](native/tests/plane_clip_reference.py)
aee5e07c blob 065a9cb70f6b484e534d38987aa0b0ad69ce8d0c: 1500 randomized
fixtures, 4387 exact assertions incl 113 checked-range fallbacks,
degenerate maps, independent Fraction source clipping and same
quantization enclosure nesting. Eight moving warm/cold comparisons
and two static replays (depths 3 and 5). Four moving transitions
at depth 3: 70,531 clip/guard steps versus 55,069 dyadic visits,
summed flux interval widths 1,938,352,629 vs 15,648,072,981 integer
units (same Q20*64 denominator). At depth 5: 70,531 clip/guard
steps versus 237,901 dyadic visits; widths 3,697,945,628 vs
63,342,982,513 (same Q20*1024 denominator). No moving fallback in
those fixtures. Ratios 3.37 counted steps and 17.13 width at depth
5; depth 3 has MORE clipping steps and tighter widths. GCD and
integer arithmetic costs differ, not runtime or universal speedup.
Local [viewed visual proof/control](native/tests/plane_clip.svg)
0af72d94 (blob 056494fdeddd672a504d8085087f608a3f410925) and
[generator](native/tests/plane_clip_visual.py) e38ef8e3 (blob
9dd13a1ce94839cb13a53872371f5436b6f1937a) generated, inspected,
revised and viewed again. Nominal area 309/800; one-unit map error.
Depth 5 clip [394,397]/1024 vs dyadic [342,439]/1024; 43 vs 365
counts. This is a source integration visual, not native camera.

Native region.rs 80dd666d, plane.rs a9e73bd3 and 0cc791b7:
complete disjoint 3x3 source regions over square-cell pairs of
triangles, each with detector hull and summed transmission.
Retained postorder parent/child tree, discover affected ancestor
union with budget before commit, refresh only those summaries.
Projected hulls may overlap: measure belongs to source cover.
observe_rect consumes entirely included node flux, rejects
disjoint hull, opens only unresolved child/leaf; exact ordinary
query agrees with flat per-facet sum. new_selected builds retained
world geometry/tree without dense detector-bin rows at setup or
evolution. Still dense physical mode synthesis, geometry creation
and change scan; selected observations are requested separately,
not automatically revision-patched to a resident pixel frame.
Existing dense detector path unchanged in ownership, new clipping
default and region index charged. Static repeated address does
not resample. Memory O(n²) geometry/region nodes; full overlap
may require every leaf. For Q visited regions, V visited clip/
fallback operations, F leaf facets, selected query O(Q+V) at
bounded arity, with fixed-width integer/gcd cost separate.
Update ancestor discovery/refresh O(k log n) visits before
dedup, ordered-set cost charged; dense physical discovery remains.
Do not infer sublinear whole-frame rendering.

Independent [regional reference](native/tests/plane_region_reference.py)
49bd5afe exact blob 29e4ebff38c220aa63a36ee69f458420c95cafd9:
27x27 cells, 1458 facets, 820 region nodes, 12 states with 11
synthetic single-height edits (NOT a fluid speed test). 214
coverage/refresh checks, 168 rectangle queries, of which 144
selected rectangles total 4869 region visits, 1778 terminal
facets, 62917 leaf integration steps vs 209952 flat facet tests,
271091 flat steps. Full-cover and far-disjoint cases root only.
142 ancestor discovery visits and 87 unique refreshes across
edits. Cold tree and flat query comparisons exact. Setup and
source evolution are not included; no claim over strong spatial
index comparator or native timing.

### Conditional smooth geometric residual (same source chart)

On right isosceles source triangles with spacing d, true C² height
h, Hessian operator norm <= L, each nodal error <= eps, linear
interpolant h_p, derive |h-h_p| <= L d²+eps by barycentric Taylor,
||grad h-grad h_p|| <= 2Ld+3eps/d by two finite differences and
triangle diameter sqrt(2)d. Under 0<eta=n_i/n_t<1, transmitted
horizontal/downward slope s(p) is radial, magnitude
tan(phi), phi=theta-asin(eta sin theta), theta=atan ||p||.
0<=phi<=theta and 0<=dphi/dtheta<=1; radial derivative
sec²(phi)/(1+||p||²)*dphi/dtheta <=1, tangential factor
tan(phi)/||p||<=1. Thus s is nonexpansive, including origin.
For smooth height |h|<=A<D, globally ||grad h||<1 and planar
slope norm <=sqrt(1/2), no second hit before detector by
Lipschitz graph argument. Ray map x+(D+h)s(grad h) has same-source
error <= (Ld²+eps)+(D+A)(2Ld+3eps/d). No singular Jacobian inverse.
Unpolarized Fresnel T: on slope norm <=1, cos theta>=1/sqrt(2),
transmitted cosine>=cos theta, each amplitude ratio (u-v)/(u+v)
has |u'|,|v'|<=1 w.r.t. theta, denominator>=cos theta.
|dR/dtheta|<=4/(u+v)<6; use conservative 12 Lipschitz bound
for T wrt gradient. Expand T by min(1,12(2Ld+3eps/d)).
Standard P1 interpolation estimate context:
https://people.math.ethz.ch/~hiptmair/tmp/NPDE/NPDE16_Notes/NPDE16_Chapter_V.pdf .
No novelty claim for classical interpolation or Snell/Fresnel.

SmoothError conditional integer Q20 Hessian/slope and length
bounds, outward ceilings, owner/revision-bound tokens via
conditional_smooth_error (300504bf); observe_smooth_rect
expands hulls and flux bounds, rejects mismatched source epoch.
This is conditional on the caller actually proving the global
Hessian, slope, height and SAME nodal reconstruction error,
including phase rounding. Does not certify those inputs or
automatically adapt the physical mesh. Conservative global bound
may be vacuous; as d shrinks Ld improves but fixed nodal error/d
worsens. Need joint phase/nodal precision and local curvature
refinement, not endlessly subdivide a fixed approximation.
Independent 1000 sampled quadratic graphs / 4000 floating
diagnostic interpolation and vector-optical checks plus one
symbolic weighted residual; not a continuum proof.

Agda ad762504 RegionalPullbackAlgebra in original
TrajectoryProjectionCausticExact: homogeneous linear form,
opposed crossing, shoelace edge split, exact parent replacement.
ca5e2efe SmoothProjectionResidual in original Snell owner:
exact ray-map difference decomposition. Classical sources retain
credit; no new postulates, full polygon topology, machine
correspondence and real analytic proof remain unaccepted.
Rust regressions include half-open collapsed maps, tighter
enclosures, cold replay, refusal, static zero work, selected
constructor and wrong-owner/stale smooth guard. Native and Agda
not compiled here; independent Python arithmetic is not native
execution. No CI, GPU, Lean or SLR changes.

Next controlling work: D0/D1 actual native room still independent
and immediate. D2/D3 integrate selected endpoint rectangles into
actual camera/aperture geometry, shared demand union and spectral/
CIE/Frame delta, not a second renderer. D5/D6c derive authenticated
local analytic phase/height/Hessian bounds from existing Bishop/
CORE Fourier producer, implement adaptive geometry acquisition
with true same-source refinement and source-area weights,
derivative/critical-type and wave-validity bounds. Do not equate
more clipping precision with reduced underlying physical error.
D6a/b original NS369 finite dynamics and nonlinear pressure/
adaptive particle-grid closure remain. D4 native Vulkan matched
quality/time/memory. Preserve previous eight-paper attribution.


## D2/D3/D6c camera-conditioned caustics and actual resident Frame weld

Native d99917b5 extends PlanePatch with complete producer-owned
old/new changed-facet support, even for source-only acquisition.
plane/camera.rs 8829def1/d252356c/f795e9fc/45602f44 joins the
original Camera, Frame, ResidentView and operator_chart CIE
owners to PlaneDetector; no second primary renderer. Restricted
unobstructed Lambertian plane, fixed +z camera axis, uniform
pixel response, finite weighted pupil (<=32 samples); all receiver
footprints lie in the admitted plane. Classical ideal thin-lens
x=o+Zu+a(1-Z/F), Z receiver distance, F focus distance, a pupil
offset, u pinhole slope. Pixel footprint pitch Z/focal, integral
even pitch and integral pupil shifts required, refuse other grids.
At Z=F pupil demands coincide; defocus shifts exact rectangles.
Source measure one per equal-area triangle, relative irradiance
normalized by source triangle area d²/2, receiver area pitch²
and total pupil weight. ReceiverSpectrum compiles the original
bundled CIE point samples to XYZ once; positive achromatic
irradiance scales this factor outward before original signed
display admission. Caller-normalized spectrum/exposure includes
Lambertian albedo/pi and ideal throughput; not measured spectral
radiometry, wavelength-specific refraction or white adaptation.
Unknown colour has an explicit admission bit; magenta diagnostic
is never admitted physical colour.

Retain unique rectangle keys, weighted pixel rows and inverse
dependencies. Source revision uses old AND new support, grouping
translated pixel lattices by residue mod pitch, union rectangles
with y sweep / active x interval merge before enumerating demands.
Count raw candidate links, emitted unique links, event/active
interval visits, reverse dependencies, region/clip/fallback work
and changed colour pixels/writes separately. For P pixels, A
distinct pupil shifts, layout and inverse graph O(P A) links,
U<=P A cached demands, O(k A) raw support ranges for k changed
facets. Sweep worst-case quadratic active visits in range count;
ordered-map overhead and actual emitted keys charged. No
universal sublinear bound. Focus and camera moves rebuild dense
layout and stage all colour codes; reuse exact footprint keys
only at same pitch and source epoch. recamera calls original
Frame::update; original shift_overlap generalized to Copy
(0415df7b) also transports the admission sideband. Count primary
copies and changed optical writes separately. Nonshift camera
moves use full primary update. sync stages consumer replacement
before publish; producer already committed, refusal leaves
consumer at predecessor and retry possible if source hasn't
skipped; otherwise checkpoint. Same-time source patch and
unchanged lens/camera can emit zero optical acquisitions/writes.
No hidden dense equality check on hot path. World evolution
still dense O(n² M+n²) when time changes.

SmoothReview (45602f44) uses same-owner/revision conditional
SmoothError on selected footprints, counts planar/smooth
unresolved and newly blocked codes, returns changed-footprint
reopening demands. Preserves planar cache; explicitly restore
planar before sparse sync, camera or lens edits; no stale smooth
evidence reused. All selected demands queried in this mode;
not automatic physical mesh refinement or authenticated local
curvature/phase evidence.

6ddc746c adds immutable projection subunit scale 1..1024 to
new_selected_precise. Keep world rectangles public, scale
internally, round projected endpoints outward on finer grid,
scale smooth error and convert old/new support outward back
to world units. Same source measure, denominator and physical
mesh; projection precision is not smooth physical accuracy.
Independent plane_water_reference.py optional scale 3976107b,
default 2611-count prior fixture rerun unchanged.

Independent camera reference dae7f134 (blob
31f8fd4ffad707395cb08bf9c247983f765d1ad7), 8582 assertions:
rational lens and shared weighting, old/new support, residue
union, exact flux warm/cold and spectral factor controls.
8x8 focus fixture 64 ->96 unique demands, 64 reused,32 new,
320 pupil links after defocus. Six deliberately visible
synthetic local edits:54 queries vs576 cold; 360 raw ranges,
1440 overlapping candidate links vs54 emitted, 756 sweep
visits,106 changed flux pixels (NOT native frame writes).
Separate global transition 47/96 queries,162 changed facets,
1620 ranges,284 raw links,216 sweep visits,47 emitted,56 changed
flux pixels. Static 0/96. Synthetic edits are not fluid
evolution performance; no speedup claim from these counts.

Visual generator 34030d35 blob c9d1c450d9e538656e7291cf983945770a919401:
2053 exact principal-shift row identities,18000 high-precision
endpoint and world-support checks (55-digit comparison with
tolerance, not machine/real proof). Combined primary counted
checks 28635, plus previous 2611 regression. Viewed SVG
0f50180d blob 3536082987fa48e91c52eb09ee4ba68046cd3918 verified
identical to local generated file, pixel-accurate preview and
separate admission status. 26x26 pixels, 18x18 surface,
illustrative 550/610nm CIE weights and finite pupil.
Projection scale 1,16,64,256,1024 focused single-code reference
400,647,660,668,668 of676. At scale64 sum irradiance enclosure
width 0.03759 vs1.29143 at scale1 (~34.35x tighter), clip/guard
98330 vs98933 steps, no arithmetic fallback in fixture; excludes
region visits and timing. Scale64 focus/defocus 660/676,
moving 669/676. 676 ->884 unique focus/defocus footprints,
676 reused and208 new; region work still charged. Peak lower
irradiance 10.94x focused,4.60x defocused,8.69x moving.
High-precision numerical sRGB comparison only; not native exact
display admission and includes dark background. Do not infer
D2 accepted or illuminated-subset >=90% from these counts.
Projection arithmetic refined, physical geometry unchanged.

Native example ae3c0d51/8f636b6b uses precise64, actual Frame/CIE
and resident replay, focus/shift/moving/static, cold comparison
and separate admission PPM, work/time reporting when executed.
Native tests source-written: wrong-owner/epoch, refusal,
principal shift, smooth review restore, precision, warm/cold.
Agda 663d34a2 original GeometricalOpticsRefractionLensPrismExact
.CameraFootprintAlgebra: rational thin-lens numerator, focus
collapse, shared footprint, principal shift, spectral factor,
weighted revision. No new postulates; not kernel checked.
Attribution: Pharr, Jakob and Humphreys, Physically Based
Rendering 4th ed., projective camera models / thin lens,
https://www.pbr-book.org/4ed/Cameras_and_Film/Projective_Camera_Models ;
CIE 018:2019 Table 6, DOI https://doi.org/10.25039/CIE.DS.xvudnb9b
(original bundled table licensing retained). Classical thin-lens,
range union and positive spectral linearity are prior art, no
copied donor code. Previous eight-paper attribution unchanged.

Next delivery: D0/D1 actual native room and new restricted
camera demo remain unexecuted; D2 admission must report illuminated
support separately and at matched physical fidelity, not just
display-code agreement over background. D3 restricted camera
delta path implemented in source; general occluder/visibility,
arbitrary camera/lens grids, continuous pupil, wavelength-specific
paths and measured radiometry outstanding. Authenticate local
phase/height/curvature evidence from Bishop/CORE, adapt physical
mesh with same-source area/flux and correct reverse incidence.
Selected-frame admission-driven refinement and shared region
demand across neighbouring footprints remain open. D6a/b actual
NS369 nonlinear dynamics, pressure and adaptive conservative
closure; D5 prior physical paper methods/wave regime remain.
D4 RX580 Vulkan matched fidelity/time/memory including discovery
and physical work. No native/Agda/Lean compilers here, no CI,
GPU, SLR or master changes, no subagents available. Standards
remain design requirements, not audited compliance.


## D2/D3/D6c — shared source/demand cut, regular lattice and selective precision

Native batch.rs ab74dbb2/71e2e9d0/c00f77d2/51af2da2 adds a
resumable dual-tree traversal over the ORIGINAL source hierarchy
and a balanced median demand tree. Classical dual-tree context:
Ryan Curtin, William March, Parikshit Ram, David Anderson,
Alexander Gray, Charles Isbell, Tree-Independent Dual-Tree
Algorithms, ICML 2013, PMLR 28(3), 1435–1443,
https://proceedings.mlr.press/v28/curtin13.html .
No copied implementation or novelty claim for dual-tree pruning,
median selection, range search, or priority heaps.

Each pending (source node, demand node) contributes [0,U] to
EACH descendant demand, where U is the complete source transmission
upper times the integration denominator. Source split partitions
that upper among source children. Demand split transfers the
same upper to exactly one descendant path per demand; observations
are not summed together. Disjoint projected hull rejects a whole
pair; source hull contained in every demand (common intersection)
settles the summed interval; terminal pair uses original checked
clipping/dyadic fallback. Lazy ancestry sums avoid copying every
descendant at each pair. Positive lower increases and upper
decreases for every demand; completed result matches independent
regional acquisition. Heap priority is U times demand count
(coarse mass-driven, NOT a calibrated pixel-admission optimal
scheduler). Snapshot explicitly materializes all demand intervals,
2U-1 nodes; no free sublinear snapshot claim. Owner/generation
and denominator checked; stale continuation refused, including
same-time new generation. Failed terminal integration leaves
that pair intact; earlier completed private steps remain valid,
but no partial camera publication. Peak pending cap 2,000,000.
Build uses median selection, O(U log U) build visits with selection
comparisons separately charged; pair work O(P log H) heap plus
terminal integration, H peak frontier, worst-case product of
source/demand tree sizes. Build, integration and snapshot counts
are separate, not hard wall-clock/memory qualification.

Independent [batch reference](native/tests/plane_batch_reference.py)
1f032ff2, blob 39129e73368ce722cdd41334c5d5cd66090f9d01,
27,444 counted checks (including repeated completed snapshots):
30 randomized fixtures with arbitrary overlapping/duplicate
rectangles and complete cover, exact nested integer intervals and
completed equality; three camera frames and monotone single-code
numerical-reference statuses. Focused 676 demands: 6,709 shared
pairs vs10,500 independent region visits; 98,330 terminal
integration steps both, 7,088 demand build visits, peak 2,299
pending pairs, explicit snapshots 1,351 nodes each. Defocused
884 demands: 7,024 vs10,708 region visits, same98,330 integration;
moving 884: 6,812 vs12,498, same98,164 integration. Demand build,
heap and snapshot overhead can offset shared traversal savings.
This is why complete regular-grid acquisition uses a DIFFERENT
lower-overhead lattice traversal; not a second physical solver.

Regular lattice path (51af2da2, 26209f6a) indexes actual demanded
keys by Euclidean residues mod pitch, row, and column. One
source walk per distinct residue; source hull yields inclusive
integer candidate spans, half-open detector membership, coarse
existence check only, enumerate actual selected keys at leaves.
Entire source node inside one footprint settles summarized mass;
other cells in same lattice disjoint. Different residue groups
are independent observations, not additive physical measures.
Supports sparse holes and translated grids; no scan of absent
cells. Complexity O(U log U) ordered index build plus O(G N)
worst-case source node visits, actual row/key visits with ordered
lookup cost, terminal integration; G distinct residues, N source
nodes, U keys. No general sublinear full-frame claim.
Focused: 415 source nodes,748 rows,1405 key visits,676 index
links vs10,500 independent region visits; equal98,330 terminal
integration. Defocus same counts except884 index links and
10,708 independent visits. Moving:415 nodes,747 rows,1425 keys,
884 links vs12,498 independent visits, same98,164 integration.
25.3x is region visits only, NOT total runtime or equivalent
operation reduction. Source sampling, index and layout build,
integer/GCD cost, colour and output all charged separately.

Camera 0be433f9/37582f7e: original CausticCamera::new now uses
lattice for complete multi-key requests, scalar for one key;
sync, relens and recamera batch only dirty/missing demands.
new_progressive/refine use retained BatchPull on fixed source
epoch, preserve previously admitted colour, refresh only unresolved
dependent pixels with narrowed flux; snapshot still scans full
demand cut and reverse dependencies. Complete cut required before
source/lens/camera/smooth changes; stale source requires checkpoint.
Camera work includes source pair, build/selection, snapshot,
lattice nodes/rows/keys/index links, peak queue, reprojected
facets, dependency and actual Frame writes. Initial progressive
construction still materializes primary Frame and dense layout.

IlluminationAdmission reports positive lower flux, possible
positive but zero lower, and zero upper (proven dark), with
separate admitted counts. This is incoming irradiance support,
not calibrated luminance or an independent visibility proof.
Independent reference at projection64, depth8:
focused384/400=96.0% confirmed illuminated,276 dark admitted;
defocused544/560=97.14%,116 dark; moving493/500=98.6%,176 dark.
No uncertain support after complete acquisition in these fixtures.
At progressive focused checkpoints128/1152/5248/6709 pairs,
positive admitted/positive=0/0,0/0,32/224,384/400; uncertain
676/524/197/0; dark0/152/255/276. Do not use 0/0 as success.
[Viewed SVG](native/tests/plane_batch.svg) 09a9bfce,
blob 328d30587df66f6bc09916d8495f8f2e3836424f exact local match.
Generated, viewed and revised horizontal-run representation,
then viewed again; not native output.

Selective arithmetic refinement (26209f6a/37582f7e):
observe_lattice_at uses retained coarse hulls as complete
physical support, reprojects only opened terminal facets from
the SAME retained heights at a finer multiple of base projection
scale <=1024, caches each fine facet once per call across keys.
Fresnel, source measure, denominator and physical mesh unchanged.
Coarse exclusion/inclusion still sound even when fine hull
overextends; intersect old/new per-demand intervals. Camera
refine_precision selects only keys of unresolved pixels,
retains meets as same-epoch overlay; already admitted pixels
unchanged. Explicit restore_precision before source sync, lens/
camera moves or smooth qualification; restoration uses affected
reverse incidence only. No stale fine geometry reuse or claim
fine overlay survives physical revisions. No automatic precision
schedule or certified smooth physical error reduction. Both
progressive snapshot and precision demand selection still scan
dense demand/pixel lists. Fine facet cache is per acquisition,
not yet retained across passes or generations.

Independent [lattice/precision reference and visual generator]
(native/tests/plane_lattice_reference.py) d671300d, blob
2b5bf34f0cc79837bfb9f1c4f7c77dd4374b6189 exact local match.
8,784 counted checks:4,532 exact lattice/scalar comparisons
(2,088 sparse translated randomized, 2,444 camera),196 nonempty
same-source coarse/local/global-fine interval intersections,
4,056 single-code monotonic status controls. At precision256,
focused16 selected demands,120/648 distinct reprojected facets,
4,476 integration steps,392/400 illuminated admitted (98%).
1024:8 demands,96 facets,3,550 integration steps, no additional
admission. Defocus256:68 demands,346 facets,14,282 steps,
550/560;1024:44 demands,252 facets,10,124 steps,551/560.
Moving256:35 demands,190 facets,7,304 steps,495/500;1024:25
demands,138 facets,5,170 steps,495/500. Same 648 physical
facets; counts exclude layout/row/colour and actual runtime.
Further precision escalation not justified on plateau; remaining
quantization, Fresnel width, mass rounding and display boundary
diagnosis needed before additional numerical work. No claim
that the residual pixels necessarily require physical mesh refinement.

Agda bf136982 original TrajectoryProjectionCausticExact.
SharedPairCutAlgebra source-written rational parent-upper split,
demand ancestry, weighted replacement, lattice scaling and
constructive Nat endpoint monotonicity. No new postulates;
full tree coverage/half-open lattice/machine correspondence
and kernel acceptance remain outstanding. Native example
9c1a0205 progressive stages, exact completed/lattice comparison,
selected precision passes and restore, then focus/shift/moving/
static cold replay with positive/uncertain/dark metrics, source/
camera/receiver timings on actual execution. Rust tests
source-written for batch nesting, stale revision, sparse lattice,
frame convergence and precision restoration. Native Rust and
Agda/Lean unavailable here; local independent Python checks
only, no CI/GPU/SLR/master changes or subagents.

### Controlling next delivery

D0/D1 execute native room and this progressive camera example.
D2 illuminated-only numerical-reference threshold exceeded
on restricted quantized water fixture, NOT native acceptance.
D3 native matched cold/warm/precision restore, source/lattice/
snapshot/output timings, bytes and peak queue required. Improve
progressive scheduling by actual unresolved demand, avoid dense
snapshots and retain authenticated local arithmetic precision
across edits; original owner/epoch constraints preserved.
D5/D6c authenticate local Bishop/CORE phase, height and curvature,
same-source adaptive mesh with conservative area/flux, continuous
aperture/general occlusion/spectral path and measured radiometry.
D6a/b NS369 actual nonlinear pressure/advection and conservative
adaptive dynamics remain open; D4 RX580 Vulkan matched fidelity
after native gate. Previous eight-paper attribution retained.


## D0–D3 execution gate — native qualification round

Prioritize execution of the existing restricted renderer. Do not
expand physical scope to compensate for missing native evidence.

Source audit found three concrete qualification gaps: room exit
success could be vacuous with zero admitted surfaces; camera cold
comparison shared the lattice acquisition; and no enforced 90%
admission or matched-coverage gate existed. Changes:
- 3eed0559: CausticCamera::audit_scalar independently acquires each
  canonical completed footprint with observe_rect, compares every
  raw flux interval, then compares all original CIE colour codes and
  admission bits. Explicit logical inventory counts pixels, demands,
  precision overlay, pupil/reverse links and pending pairs. This is
  an acquisition comparator sharing the same physical kernel and
  display observer, not an independent continuum oracle.
- b765f35d: camera demonstration emits named nonvacuous admission,
  scalar and replay evidence for focused, defocused, shifted,
  moving and static frames; precision-restore audit; progressive
  stall/round limit; zero static source samples/facets, optical
  queries and receiver copies; separate warm, cold and audit work.
- 2c2800cc: room demo exposes common admitted coverage and mismatch
  counts for dense and tiled warm/cold, static replay and refined
  surface evidence. Common-code agreement without equal coverage
  is not matched-fidelity evidence.

[Local qualification driver](native/qualify_native.py) a3a16627,
Git blob 452bb3ce0b16389ce1f5c9eb71836b2c6310dd1c, uses only Python
standard library and existing local Cargo toolchain. Offline Cargo,
no CI, no installer, no SLR, no GPU. Explicit fresh output directory;
90-second per-stage default deadline, process-group termination,
atomic report.json checkpoints, build/test/run logs, optional GNU
time resource logs, local RTX/CORE revision and dirty-state inventory.
Normal local Cargo cache can be reused on subsequent runs, but evidence
must come from a fresh directory. Standalone camera qualification
can still run when the sibling CORE checkout is missing. No claim
that a 90-second stage cap proves a renderer real-time deadline.

D0: build all targets and run library/integration tests in both
standalone and CORE integration crates. D1: nonzero admitted
confirmed-lit camera pixels in all named phases and nonzero
admitted refined/moved room surfaces; validate actual P6 image
payloads and status masks. D2: camera confirmed-positive admitted
over positive plus uncertain illumination >=90% (conservative
denominator), separately report proven-dark; room accepted over
resolved geometric surfaces >=90% in refined/moved/cold, retain
geometry-unresolved and escape counts. D3: exact camera scalar,
cold and resident replay, precision restoration, zero static
sampling/acquisition/copies, exact static image; room nonzero
common and identical warm/cold admission coverage and codes,
tile coverage and static image comparison. D3 driver pass is
finite correctness/coverage evidence with work and timing logs,
not a numeric speedup, allocator-memory proof or GPU acceptance.
Full successful driver run requires all four gates. Distinct
missing, incomplete, timeout and failure evidence retained.

Executed locally: driver four unittest methods pass (camera gate
including missing/duplicate and zero illumination; P6 payload;
room nonvacuous/coverage/code mismatch; actual pass/fail/timeout
subprocesses). Driver blob matches executed file. Re-ran original
batch reference 27,444 and lattice/precision reference 8,784
counted checks, both exit 0 and original committed blobs match.
Actual driver preflight exits 2, D0 blocked, D1–D3 not_run:
cargo/rustc absent from PATH and filesystem; Rust distribution
host DNS unavailable. Preflight is not a checkout/native run.
Do not label D1–D3 passed. No new Agda theorem or kernel acceptance.
No new native output fabricated. Native source audit and qualification
driver are delivery infrastructure; they do not discharge compilation.

Next action: use the already configured local sibling dashiCORE
checkout and native toolchain to execute the driver in
[native instructions](native/README.md). Inspect actual first
failing stage, fix that concrete defect before broadening physics.
If room D1/D2 fails, distinguish geometric unresolved from
spectral unresolved and inspect the native status mask; do not
retune synthetic exposure or lower the target just to pass.
If room D3 fails on coverage, converge both retained and cold to
the same criterion before comparing costs. Retain the matched
configuration, timing and resource logs. Camera precision overlays
still must restore before source revision; persistent fine
transport and adaptive physical geometry remain unpaid, Vulkan D4
deferred behind D0–D3 native acceptance.
