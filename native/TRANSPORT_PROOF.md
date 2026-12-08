# Retained transport and causal-chart proof cut

## Source and ownership

Read the original dashiRTX README, AGENTS, ROADMAP, TODO, quadtree/MDL training code, object_lightfield_demo.py, kernel demo, animation/refinement code, dashiRTX #4 compact ternary and SWAR oracles, and the original retained-predictor design recovered from the project discussion. The repository's binary RTX reference PDF could not be fetched by the available connector or public raw URL; do not claim its contents were reread. dashiRTX owns all renderer implementation. Existing proof owners are RecursiveRadixHypervoxel, LightTransportFibreClosure, RTXQuantitativeRefinementExact and TriadicScalarCompactCodecReferenceExact. No SLR dependency.

The original goal is to reuse causal, kernel-generated predictors and world-relative light fibres, selecting paid chart operations and sparse balanced-ternary residuals. Geometry virtualization is the acquisition boundary, not the end product. Screen partitions may be dyadic while geometry addresses and residual arithmetic are triadic. Avoid enumerating an ambient hypothesis tower or tracing all rays merely to discover which residuals are small.

## Actual finite model

Each world-space site has a fixed position, emission E, and a set of directed transport links. A geometry gate tests the open segment between sites. Sphere uses exact integer quadratic minimization including interior tangency, ignoring contact only at endpoints. Triangle uses signed barycentric/segment tests and coplanar affine halfplane clipping. A primitive AABB must overlap the segment AABB if it obstructs the segment. An old/new bound union therefore contains every potentially changed gate, including a newly inserted blocker and deletion of the only blocker. The current CPU implementation compares primitive snapshots and scans link supports; these costs are charged. It is not yet a persistent segment BVH.

The patch constructor samples Lambertian transport using axis-unit normals and source area; it uses 113/355 for inverse pi, floors Q16 coefficients and rejects row sums above 1/2. Sites are supplied by the caller, not discovered by an automatic mesh chart compiler. Point quadrature, coefficient quantization and the finite geometric model are explicit approximations to physical transport. A changed site-bound primitive refuses stale quadrature; moved sites or changed reflectance require a rebuild. Material RGB in the primary buffer is not the physical BRDF. No general physical energy or quadrature convergence claim.

For scale S=65536, q=max incoming sum/S <=1/2, nonnegative integer emissions E and visible quantized coefficients W, the retained target is

    X_0 = E
    X_(n+1)[i] = E[i] + floor(sum_j W[i,j] X_n[j] / S).

Each channel is independent. Since ||E|| <=65535 and q<=1/2, every integer iterate is at most 131070. The largest sum before division is at most 32768*131070 < 2^32; Rust accumulates u64. No signed subtractive rounding ambiguity. A changed emission, changed visibility gate or changed active predecessor is sufficient to wake the row. Other rows retain identical emission and each term in their weighted sum; applying the same floor preserves equality. Induction over layers establishes incremental/full finite-target equality. Recompute each selected row once; unchanged rounded outputs extinguish propagation.

Let F(x)=E+(W/S)x and x* the unique real fixed point of this *same quantized graph*. The row sum bound makes F q-contractive in sup norm. Finite depth n has ideal tail at most ||E|| q^(n+1)/(1-q), and accumulated floor error at most (1-q^n)/(1-q) < 1/(1-q) for n>=1 (zero for n=0). A posteriori, for n>=1, ||F(X_n)-X_n|| <= q||X_n-X_(n-1)||+1, hence ||X_n-x*|| <= (qD+1)/(1-q). Take the minimum of outward-rounded upper bounds. Integer fixed point may stall above an requested epsilon: refuse, don't invent additional precision. Budget is row evaluations; layer copies, bound scans and edge visits are separate counters. The admission is in linear radiance units, not sRGB error or continuous-rendering quality.

A fixed site colour is a declared coarse object observer. Missing site mappings are Unknown. Primary view identity and kernel revision are separate; immediate predecessor checks prevent replay against stale state. Lit view applies primary shift/patches and reuses primary reverse tile incidence to update changed site IDs, with explicit full fallback if the index was refused. World-space geometry outside the camera can still change visible transport.

## Causal chart lowering

For byte values x,p, r=x-p is in [-255,255]. Repeated Euclidean remainder mod 3, choosing remainder 2 as -1 and carrying, yields six balanced digits because (3^6-1)/2=364. A 64-scalar block stores occupied plane bits, support masks and compact sign bits in increasing active index order. Reconstruct by summing signed powers of three and adding the exact causal reference. Each full block chooses the shortest actual raw/copy/sparse-replace/ternary representation, including side bytes. A full raw packet is an explicit rate cap. The reference generation names an exact trusted prior buffer; no cryptographic authentication is claimed. The image chart may pay for an integer shift and background fill only if the complete packet is shorter. Wrong warp remains an exact residual target. This is rate-only MDL at distortion zero, not an entropy-optimal rANS codec.

The sparse chart path uses actual changed pixel indices from LitView. Only touched reference blocks are acquired; each block address and header is paid. Receiver validates extent, predecessor, increasing block addresses, padding, sign counts, value ranges and complete packet consumption before applying any block. Unchanged receiver bytes need not be scanned or copied. If the sparse packet exceeds the full raw chart size, refuse and allow an explicit dense fallback. Shift currently uses the full image-chart path. Unknown cannot be encoded as a known pixel.

## Formal acceptance

Agda PR #1588 head ef6096e8c10f27f040ab65e00fab6a32b1130be5 contains RTXRetainedTransportChartsExact (concrete Q16 row sum, stable-row retained equality, arbitrary positional support/gated-sign plane round trip), alongside existing exact visibility and virtual radix modules. Real-valued contraction, signed segment predicate machine correspondence, complete dirty closure and native packet implementation correspondence still require kernel proof/acceptance. Do not label source-written theorem bodies as checked.

Independent model checks executed in the analysis container (not native Rust):
- 1,200 sparse source/edge changes, 259,200 layer equalities, 155,240 sparse vs 230,400 dense row evaluations; 28,800 numerical bound checks; 19,998 rational sphere-segment controls.
- 250 adaptive refinement cases, 15,232 layer equalities, 12,609 sparse vs 15,232 dense row evaluations, 19,232 bound checks, 138 row-budget refusals, 10 fixed points above requested tolerance.
- All 65,536 ordered byte pairs, 12,800 block replay cases, 416,000 scalar round trips; chosen raw/copy/sparse/ternary counts 2988/2854/2162/4796; 179,536 encoded block bytes vs 428,800 raw block bytes (block payload only; excludes full packet headers, not workload-native compression).
These are deterministic finite model checks, not native compiler or physical GPU receipts.

## Remaining decisive implementation

1. World-relative chart compiler: actual mesh/virtual geometry -> patch/site placement, material/normal footprints, visibility segments and outward bounds. Move sites and change coefficients with generation-owned old/new segment and row dependencies rather than rebuilding all. Persistent link incidence, indexed acquisition and allocation costs. General mesh cluster LOD, mutable radix placements and virtual/ordinary scene composition remain open.
2. Native actual physical-light model: non-axis normals, finite area quadrature and radiometric error controls, direct emitters, specular/rough materials, spectral observer, stochastic/path residual correction where needed. No promotion from finite-site point quadrature. Reuse LightTransportFibreClosure gates, not a separate semantics.
3. PDA/MDL scheduler: pay row, site, warp, trit-plane, side-info and GPU costs under an actual observer distortion budget; retain q99/max and temporal quality, hierarchical variable blocks, multi-frame causal lags and support-adaptive entropy coding. Sparse no-shift codec source now exists; sparse shift and resident texture upload remain.
4. Vulkan RX 580: portable bounded arithmetic/packed masks, resident geometry/transport/chart data, dirty dispatch and actual fence lifecycle, measure matched native CPU/GPU end-to-end with real lights. No CI. No RT hardware assumption.

Reproduce independent test-only models from the repository root: `python3 native/tests/model_transport.py`, `python3 native/tests/model_charts.py`, `python3 native/tests/model_refine.py`. These are independent finite controls, not production Python renderer paths.
