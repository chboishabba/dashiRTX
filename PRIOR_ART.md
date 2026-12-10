# Transport representation: first-principles source atlas and proof obligations

Controlling objective: compile the light relationships already determined by a scene into a reusable representation; acquire only the distinctions needed by a declared observer. Original discussion (2026-03-02, pp. 136, 174, 179, 183): invariant kernel, nested MDL, off-screen red source returning through two reflections, map dependency manifold queried by viewpoint. The older hand-painted Gaussian importance hotspot (pp. 186–187) is not a physical transport oracle. Preserve prior experiments as controls, not as architectural commitments.

## Attribution and common mathematical model

External results are named at the construction they supply. Their reported quality and speed belong to their stated scenes, software, hardware, acquisition budgets and observers. No claim that a DASHI formalization verifies an external implementation. No external code copied. Kajiya's rendering equation remains attributed through existing Agda source atlas; the new atlas extends it. Distinguish external results, finite DASHI realizations, and new conjectures.

1. James T. Kajiya, *The Rendering Equation* (1986), DOI 10.1145/15886.15902. For fixed geometry G and material M, L = E + T(G,M)L, where T integrates incident radiance weighted by BRDF, cosine and visibility. With a valid inverse, observer image I_v = P_v (I-T)^(-1) E. For finite bounce B use H_B = P_v sum_{k=0}^B T^k. No arbitrary uniform contraction constant follows from this formulation. A real operator bound or separate finite target is required.
2. Heckbert and Hanrahan, *Beam Tracing Polygonal Objects* (1984), https://publications.ri.cmu.edu/beam-tracing-polygonal-objects . For a plane n·x=h with unit n, R(x)=x-2(n·x-h)n, d'=(I-2nn^T)d. Unfold a word w=(m1,...,mk) with F_0=Id and F_j=F_(j-1)∘R_mj. For an observer ray r(t)=o+td, physical leg j is F_j^(-1)r(t). A finite aperture at j must be hit at increasing parameter t_j; every competing nearer hit in that physical leg must be excluded. The final F_k alone is insufficient. Our exact native axis-plane version below is a bounded realization of established optical unfolding, not invention of virtual images or beam tracing.
3. Porter and Duff, *Compositing Digital Images* (1984), DOI 10.1145/800031.808606. Ordered premultiplied colour and transmission (C,tau) compose as (C_a+tau_a C_b,tau_a tau_b). Identity (0,1). Associative, not commutative. Tail for 0<=background<=B has per-channel bound tau B. For nonnegative physical scattering this is only the readout algebra, not the full transport equation.
4. Hanrahan, Salzman and Aupperle, *A Rapid Hierarchical Radiosity Algorithm* (1991), https://graphics.stanford.edu/papers/rad/ . Form factor kernel of diffuse patches F_AB = (1/area(A)) integral_A integral_B V cos(theta_A)cos(theta_B)/(pi r^2) dA dB. Hierarchical form-factor approximation splits interactions subject to error; no claim of universal cheap dense transport. DASHI candidate: query-indexed, material-aware directional block representations and signed dependency reopening, with costs paid.
5. Sloan, Kautz and Snyder, *Precomputed Radiance Transfer for Real-Time Rendering in Dynamic, Low-Frequency Lighting Environments* (2002), https://www.microsoft.com/en-us/research/publication/precomputed-radiance-transfer-real-time-rendering-dynamic-low-frequency-lighting-environments/ . Fixed transport row h_v in a lighting basis, e=sum e_j phi_j, I_v=sum h_vj e_j. For a diffuse receiver the row can represent visibility, cosine and interreflection; glossy transfer may be matrix-valued. Do not treat fixed low-frequency transfer as arbitrary material/geometry update. Exact finite linear coordinate grouping is implemented in operator_chart.rs.
6. Ng, Ramamoorthi and Hanrahan, *All-frequency shadows using non-linear wavelet lighting approximation* (2003), DOI 10.1145/882262.882280; *Triple Product Wavelet Integrals for All-Frequency Relighting* (2004), https://graphics.berkeley.edu/papers/Ng-TPW-2004-07/ . For an orthonormal basis, <h,e>=sum h_j e_j; omitted set R has |sum_R h_j e_j|<=||h_R||_2 ||e_R||_2. Three-factor direct lighting uses sum_{ijk} l_i v_j b_k integral phi_i phi_j phi_k; no generic diagonal reduction. Basis support/error determines sparsity; reuse existing DASHI wavelet and spectral owners before implementing any new basis.
7. Iwasaki, Dobashi, Yoshimoto and Nishita, *Precomputed Radiance Transfer for Dynamic Scenes Taking into Account Light Interreflection* (2007), https://diglib.eg.org/items/f008ee57-4485-440a-966d-d8c57caa5334 . Rigid object transport separates local response and inter-object coupling; for object blocks L_i=E_i+sum_j T_ij(g_i,g_j)L_j. Local coordinates can persist; cross-object visibility and relative-pose transforms must be refreshed. This is a mathematical abstraction, not a claim to reproduce their full algorithm.
8. Sun et al., *Interactive Relighting with Dynamic BRDFs* (2007), DOI 10.1145/1276377.1276411. Expand each material in basis coordinates b_{m,k}. A finite path integral becomes a sum of coefficients times e_j times products of material coordinates. Group identical monomials ONLY after acquiring geometry and preserving noncommuting/path-order data where required. With bounded material coordinates one can bound the omitted coefficient sum. High-frequency specular terms require separate directional treatment. Native TransferRow implements exact scalar monomial merging, not a PTT fitter or tensor decomposition.
9. Rodriguez, Leimkühler, Prakash, Wyman, Shirley and Drettakis, *Glossy Probe Reprojection for Interactive Global Illumination* (2020), DOI 10.1145/3414685.3417823. Retained multi-glossy probe paths are reprojected into observer coordinates; separate low-roughness precompute and adaptive runtime bilateral filtering. Represent readout as P_v K_probe E plus a residual dependent on reprojection, roughness and visibility. Probe samples are not interchangeable across disocclusions. Ideal specular chart is the zero-roughness geometry control; finite lobes need a bounded angular measure, not a guessed blur.
10. Mildenhall et al., *NeRF: Representing Scenes as Neural Radiance Fields for View Synthesis* (2020), DOI 10.1007/978-3-030-58452-8_24. Learned field (sigma(x),c(x,d)); C(r)=integral exp(-integral sigma) sigma(r(t)) c(r(t),d) dt. Discrete segment alpha_i=1-exp(-sigma_i delta_i), C=sum_i T_i alpha_i c_i + T_end bg, T_i=product_{j<i}(1-alpha_j). Finite ordered block algebra is shared with splats, but integration, density approximation, inverse ambiguity and view coverage are separate. Standard baked NeRF is not a general relightable scene.
11. Müller, Rousselle, Novák and Keller, *Real-time Neural Radiance Caching for Path Tracing* (2021), DOI 10.1145/3450626.3459812; Müller, Evans, Schied and Keller, *Instant neural graphics primitives with a multiresolution hash encoding* (2022), DOI 10.1145/3528223.3530127. Retain inexpensive field coordinates and online cache predictions; use as candidate proposal/readout, not authority for unobserved dynamics. Costs include training, lookup, cache refresh and fallback. No compulsory neural network.
12. Kerbl, Kopanas, Leimkühler and Drettakis, *3D Gaussian Splatting for Real-Time Radiance Field Rendering* (2023), DOI 10.1145/3592433. Each primitive has mean mu, positive covariance Sigma, opacity and view-dependent colour. Under local camera linearization, Sigma_screen = J R Sigma R^T J^T; projected weight alpha_i(u)=opacity_i exp(-1/2 (u-mu_i)^T Sigma_screen^-1(u-mu_i)). Ordered tile compositing shares item 3. Local linearization, truncation, depth sorting, visibility and colour are independent error sources. Strong novel-view speed/quality does not imply correct dynamic relighting. No fixed ternary voxel representation mandated.
13. Hu, Gai, Wang and Li, *Dynamic Global Illumination for Interactive Gaussian Splatting Scenes in Real Time* (IEEE TVCG July 2026, 32(7), 6919–6931), DOI 10.1109/TVCG.2026.3689199, https://hineven.github.io/3DGS_GI/ . Hybrid Gaussian/mesh surface transport, stochastic opacity hits, hardware splat rasterization, screen/world cache, multi-bounce diffuse and one-bounce glossy. Authors report 43 FPS at 1920x1088 on RTX 3090 for 1.57M in-frustum Gaussians; temporal ghosting/glossy flicker remain limitations. Comparator on comparable content; not a claim about RX580. This directly rules out claiming splat-based relighting, hybrid cached GI, or geometry virtualization alone as DASHI novelty.

## One geometry-forward weld, not alternative inverse theories

For a query family Q (view, emitter, BRDF, transform, blocker and requested error), the retained representation must preserve the relevant response, not merely the training image. Use existing QueryIndexedProjectionAdequacyExact / IntersectionalNonFactorability. Example transfer rows (1,0) and (1,1) both give 1 for e=(1,0), but 0 and 1 at e=(0,1). Baked image is insufficient for relighting. Similarly perpendicular mirror compositions have same endpoint transform but different ordered aperture acceptance. Ordered alpha blocks cannot be sorted by an arbitrary algebraic quotient.

Use existing RecursiveRadixHypervoxel for address/refinement where useful, LightTransportFibreClosure for geometry/material/spectral/visibility/transport receipts, RTXQuantitativeRefinementExact for composed error, existing RTXFiniteVisibilityFrontierExact for terminal ordering, and DashiRTXAdaptiveTransportSourceAtlasExact for Kajiya attribution. Historical PR #165 observer-conditioned transport, #198 multiscale transport, #636 RTX refinement, #854 source atlas; master pinned 78b77e939ce81ebdc958243e8294ac20bc1670af. Current formal sibling #1588 adds exact finite scalar/affine composition and nonfactorability witnesses; source written, not typechecked. No new generic inverse theorem.

Coarse-to-fine transport over actual geometry: exact transforms for delta specular; low-rank/separable or basis coefficients for smooth transfer; ordered radiance blocks for volume/splat readout; terminal visibility/integration at unresolved boundary. These are domain-specific realizations of one operator, not competing renderers. Merge only if the admitted query family permits it. A positive omitted-path envelope or signed norm bound must pay the residual. For a finite transfer block A and approximate B, |(A-B)e| <= row_abs_sum(A-B)||e||_infty; use low-rank only when error is bounded cheaply, not after paying full dense acquisition. Under justified invertibility, H_new-H_old = H_new (T_new-T_old) H_old for H=(I-T)^(-1). This gives a real dynamic residual route; not a runtime speed theorem. Observer leverage is adjoint transport P_v H (or H^* P_v^* in dual form), not source brightness alone.

## Implemented exact optical cut

native/src/optical_chart.rs compiles a supplied ordered word (<=8 axis-aligned finite rectangular mirrors), transforms apertures and emitter into one unfolded chart, and retains all potentially intervening rectangles in each prefix's conservative domain/emitter tube. No enumeration of all words. Ray-to-chart query compares exact rational parameters, preserves nearest-ID ties, returns a terminal 8x8 emitter texture coordinate and product of channel gains; animated texture lookup is independent of geometry. Opaque blocker insertion/removal edits only the per-leg candidate set. Mirror/emitter changes require recompilation. The explicit dense reference reflects the physical ray independently; a rejected word is not a global miss. General normals, curved reflection, area/roughness, mixed diffuse paths and complete chart discovery remain open.

For fixed o, signed delta plane-offset and ray d=(x,y,f), n=abs(delta), D=sign(delta)*d_axis. A positive hit has D>0 and for each coordinate i:
  (o_i-lo_i)D+n d_i >=0,
  (hi_i-o_i)D-n d_i >=0.
Two positive hit parameters n_a/D_a < n_b/D_b iff n_b D_a-n_a D_b>0. Every inequality is affine in (x,y); evaluate its extrema at four tile corners. Truth values are all/none/mixed; combine conjunction and negation conservatively (not just test the full visibility Boolean at corners). An admitted tile may reuse all aperture/visibility proofs; split only for texture coordinates. A coordinate (linear numerator)/(positive linear denominator) on a convex rectangle is a convex combination of its corner values with denominator-weighted barycentric weights. Thus same half-open texture bin at every corner guarantees a common texel. acquire_tile recursively emits disjoint constant-hit or rejected-word patches. It does not allocate a dense frame or call a full ray oracle to discover the coarse answer.

Native operator_chart.rs: merge scalar coefficients for identical source/material monomials, checked u128; ordered alpha blocks use (C,T,D) and combine (C_a D_b+T_a C_b,T_a T_b,D_a D_b), up to 15 byte-alpha leaves, one final integer division. Tail bound ceil(255 T/D); exact finite arithmetic only, not a trained NeRF or Gaussian projector.

Independent local Python model executed in this continuation: 33,750 word queries against exact physical point-by-point reflection (76 admitted), 10,000 ordered rational compositing/tail controls, 2,000 scalar transfer quotient controls, 4,800 broad tile classifications (4,712 rejected, 88 mixed, 0 fully visible; 42,648 decided pixel checks), 121 targeted fully visible tiles (4,356 independent physical pixel equalities). These are model controls, not native or GPU receipts. Broad random controls alone would not have exercised positive tile admission. Rust and Agda compiler binaries unavailable in this environment.

## Acceptance hierarchy and remaining decisive lemmas

P0-A: compile full query coverage for actual finite room geometry (mirror word discovery by conservative beam intersection, direct/diffuse support and off-screen light, finite mesh aperture). Prove signed affine-extrema, positive-denominator ordering and tube containment in Agda and connect exact native predicates. Current single-word chart deliberately refuses global completeness. Bound candidate construction, retention and dynamic reverse incidence across many charts. Compare against optimized planar/beam rasterization, not just unindexed ray loops.

P0-B: establish geometry-derived coefficient acquisition and error envelope for diffuse/glossy/material transport, including near-field singularity, visibility discontinuity and anisotropy; use PRT/PTT/wavelet/low-rank only when actual coefficient and residual acquisition cost is lower. Use physical reference at matching illumination, geometry and observer. General Gaussian projection/culling, density-to-alpha quadrature, sorted depth uncertainty and relightable field parameters are unpaid; attach ordered-block algebra rather than implement a parallel renderer.

P0-C: query-conditioned coarse scheduler: minimize acquisition, retained memory, update, frame/presentation and rate costs under predeclared radiance/tail/temporal error. Pay preprocessing/training, side information, invalidation, data movement and peak memory. Use the same renderer/query semantics and stress tests for all representations. Reuse existing held-out receipt PR #3. For finite F, require C_build + sum(C_query+C_update+C_present) < sum(C_baseline) at matched observer quality. Compare established PRT, beam tracing, ordinary raster/RT, NeRF/3DGS novel-view, dynamic-GI splats, cache-based GI where their query contracts overlap. Separate train/build from inference, not all methods are relightable.

P0-D: native Rust/Agda local check first, then shared dashiCORE Vulkan backend on RX580 with real timing, allocation and quality receipts. No CI, no SLR code. No universal sublinear claim, no extrapolation from synthetic work counts. Until P0-A/B paid, fixed-site Q16 kernel and causal codec remain subordinate experiments; don't force q<=1/2 or byte ternary carriers onto the physical model.

Independent control source: `python3 native/tests/model_optical_charts.py` (the executed Fraction-based model above). Formal sibling now includes constructive normalized oriented affine extrema (`minimumBound`, `maximumBound`, `allHalfplane`, `noneHalfplane`), not just a conditional inverse criterion. Signed machine coefficient normalization and exact geometry predicate correspondence remain open. Formal head 1101bf25f5c20f2603960cb7f305f3835356dbd8.


## Coherent transport and real RTX (2026-12-08)

- Joseph W. Goodman, *Introduction to Fourier Optics*, angular-spectrum propagation: decompose a monochromatic scalar field into transverse Fourier modes, propagate each by exp(i z sqrt(k^2-kx^2-ky^2)), selecting the decaying branch for evanescent modes. This is established scalar Helmholtz optics, not a DASHI invention. The periodic sampled plane and finite FFT are a restricted realization, not a general Maxwell solver.
- Shlomi Steinberg, Ravi Ramamoorthi, Benedikt Bitterli, Eugene d'Eon, Ling-Qi Yan, Matt Pharr, *A Generalized Ray Formulation For Wave-Optical Light Transport*, ACM TOG 43(6), 2024, DOI 10.1145/3687902, https://www.shlomisteinberg.com/2023/03/27/rtplt/ . Backward weakly-local generalized-ray observation for wave-optical distributions, including partial coherence. Not a claim our finite chart implements their generalized rays.
- Shlomi Steinberg and Matt Pharr, *Wave Tracing: Generalizing The Path Integral To Wave Optics*, Computer Graphics Forum / Eurographics, April 2026, https://research.nvidia.com/labs/rtr/publication/steinberg2026pathintegral/ . Bilinear path-pair interference and weakly-local region-to-region elliptical cone transport. This is a direct wave-optical comparator and source for future region acquisition; no implementation or reproduction claim.
- NVIDIA RTX hardware BVH traversal and triangle intersection: https://developer.nvidia.com/blog/?p=11872 ; Vulkan ray traversal https://docs.vulkan.org/spec/latest/chapters/raytraversal.html . NVIDIA RTXPT reference https://github.com/NVIDIA-RTX/RTXPT/blob/main/Docs/Design.md already combines primary visibility, BSDF/NEE, ReSTIR, SHaRC and SER; compare against optimized reuse, not straw-man naive brute force. RADV documents software RT emulation on older devices https://docs.mesa3d.org/drivers/radv.html . Do not assume hardware RT or extension availability on gfx803; capability-gate and use resident compute.
- Original DASHI owners at Agda master 78b77e939ce81ebdc958243e8294ac20bc1670af: Docs/WaveAlgorithmFormalism.md, ShiftDiscreteWaveStep, ShiftFinitePathSum, Base369WaveContinuousSymbolicCodingExact, TrialecticWavePhaseGroupoidPresheafExact. Symbolic indexing retains exact payload, cancellation needs a witness, intensity projection is downstream. The integer Euler update is not physically unitary. Classical field superposition, dynamic programming and Fourier diagonalization are prior art; candidate DASHI contribution is certified observer-specific acquisition and reopening across these representations.


## Spectral materials and learned response operators — 2026-12-09

Original sources, distinct from DASHI extensions:

- Zsolnai-Fehér, Wonka, Wimmer, *Gaussian Material Synthesis*, SIGGRAPH 2018, https://doi.org/10.1145/3197517.3201307 . Gaussian process preference regression, CNN fixed-setup material previews, local 2D GPLVM exploration. Fixed posterior mean m(z)+k(z,Z)^T(K+noise)^(-1)(y-m(Z)) is affine in observations with fixed covariance; solve/covariance and CNN/GPLVM training are not reproduced.
- Zhang, Srinivasan, Deng, Debevec, Freeman, Barron, *NeRFactor*, 2021, https://doi.org/10.1145/3478513.3480496 . Recover normals, visibility, albedo and BRDF with unknown illumination from multi-view images. Fixed-state finite radiance term is cos(theta)*visibility*BRDF*incident illumination; factors can be shared, but inverse identifiability and physical law accuracy are not guaranteed by rendering loss.
- Rainer, Bousseau, Ritschel, Drettakis, *Neural Precomputed Radiance Transfer*, 2022, https://doi.org/10.1111/cgf.14480 . Fixed-scene small neural shaders conditioned on G-buffer and environment lighting. Model the physical fixed-state response as a linear operator; a generic nonlinear neural shader is not automatically linear in illumination.
- Zeltner, Rousselle, Weidlich, Clarberg, Novák, Bitterli, Evans, Davidovič, Kallweit, Lefohn, *Real-Time Neural Appearance Models*, 2023, https://arxiv.org/abs/2305.02678 . Hierarchical latent textures, BRDF decoder and separate importance sampling decoder. Nonlinear decoder does not generally commute with latent averaging; retain response-space residual. Do not infer passivity from neural prediction.
- Yu, Munkberg, Hasselgren, Cummings, Marschner, Weidlich, *Toward Richer Material Generation via Procedural Data Enhancement*, SIGGRAPH 2026, https://arxiv.org/abs/2606.14988 . Procedural multi-lobe non-diffuse enhancement, two latent textures, shared 6D space and universal pretrained MLP. These learned coordinates are not the six spatial moment coordinates.
- Müller, Rousselle, Keller, Novák, *Neural Control Variates*, SIGGRAPH Asia 2020, https://doi.org/10.1145/3414685.3417804 . Same-measure control-variate integral plus signed residual; unbiased stochastic correction requires exact control integral, support and weights. Deterministic residual admission is distinct from unbiasedness.
- Hullin et al., *Acquisition and Analysis of Bispectral Bidirectional Reflectance and Reradiation Distribution Functions*, SIGGRAPH 2010, https://doi.org/10.1145/1833349.1778834 . Wavelength conversion and angular dependence are established prior art. Pharr, Jakob, Humphreys, *Physically Based Rendering*, fourth edition (2023), https://www.pbr-book.org/4ed/Radiometry%2C_Spectra%2C_and_Color/Color . Spectral transport and terminal color projection are established practice.
- Goodman, *Introduction to Fourier Optics*: Fresnel chirp / angular-spectrum propagation; Engquist and Ying directional Helmholtz low rank (prior directional section). Bluestein chirp convolution is classical, e.g. https://rocm.docs.amd.com/projects/rocFFT/en/docs-6.1.0/design/bluestein.html . Interferogram Fourier transform in optical path difference versus wavenumber is classical Fourier transform spectroscopy (NIST, https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=915098). No novelty claim about the transforms themselves.

DASHI integration uses existing LightTransportFibreClosure, RTXCoherentTransportExact, QueryIndexedProjectionAdequacyExact, signed residual owners, RecursiveRadixHypervoxel, TriadicDepthOneCharacters and original Fourier PR #1576 (Agda) / dashiCORE #5 (native), including selected output, conductor detail, chirp-Z/Bluestein and mixed radix. Do not conflate cyclic Z/(3^d) characters with tensor (Z/3)^d characters. No duplicated production FFT. See [controlling roadmap](RTX_P0_ROADMAP.md) for exact finite runtime and test boundaries.


## Observer information and 369 source reuse (2026-12-09)

Claude E. Shannon, *A Mathematical Theory of Communication*, Bell System Technical Journal 27 (1948), 379–423 and 623–656,
https://doi.org/10.1002/j.1538-7305.1948.tb01338.x and
https://doi.org/10.1002/j.1538-7305.1948.tb00917.x : source entropy and coding
limits under declared probability and coding class, not renderer runtime.
CIE, *CIE 1931 colour-matching functions, 2 degree observer*, CIE 018:2019
Table 6, 1 nm, https://www.cie.co.at/datatable/cie-1931-colour-matching-functions-2-degree-observer :
reference observer for future calibrated tristimulus integration. Test
four-bin observer is synthetic. NeRFactor, GMS, NPRT, real-time neural
appearance, richer materials and neural control variates source lineage
above verified against original publication/project pages. Their specific
trained pipelines are not reproduced. Exact response mixture fitting is a
DASHI finite consumer, not those authors' original neural algorithm.
Adjoint linear transport, convex passive mixtures and pruned Cooley–Tukey
are established mathematics. DASHI contribution candidate is the
query-indexed composition and persistent residual reopening, not invention
of linear algebra, Fourier or entropy. Existing NS helical/Gram donors
preserve Waleffe attribution and their own unproved analytic gates.
See [controlling roadmap](RTX_P0_ROADMAP.md) for executed evidence and
remaining requirements.


## Exact terminal display transfer

IEC 61966-2-1 sRGB standard transfer and primaries; W3C CSS Color Module
Level 4, https://www.w3.org/TR/css-color-4/#color-conversion-code,
D65 XYZ-to-linear-sRGB rational sample matrix and standard transfer.
DASHI specializes this established conversion to clipped nearest
8-bit code admission on rational enclosures, with a generated Q40
threshold table. It does not reproduce CSS perceptual gamut mapping
or certify a monitor. The integer threshold comparison and signed
observer pullback are ordinary ordered algebra; the integration with
existing generation-safe regional acquisition is the DASHI-specific
construction. See [roadmap](RTX_P0_ROADMAP.md) and
[exact independent model](native/tests/rtx_exact_display_model.py).


## Bounded phase and nominal spectral calibration

John Machin (1706), classical arctangent identity; Errett Bishop
and Douglas Bridges, *Constructive Analysis*, Springer 1985,
DOI 10.1007/978-3-642-61667-9; Zachary Murray, *Constructive Analysis
in the Agda Proof Assistant*, arXiv:2205.08354. Reuse original
Bishop Machin construction and geometric source remainder. Quadrant
reduction, Taylor remainder, interval arithmetic and centered DFT
phase are established methods. Existing Rayleigh–Sommerfeld and
directional Helmholtz lineage above retained. CIE 2019, *Colour-matching
functions of CIE 1931 standard colorimetric observer*, DOI
10.25039/CIE.DS.xvudnb9b, official table CC BY-SA 4.0; byte-identical
mirror recovered with official checksum. See [data attribution](native/data/README.md).
DASHI-specific integration is selective query-indexed bounded
physical transport and exact observer admission, not invention of
these mathematical methods or CIE calibration. See [roadmap](RTX_P0_ROADMAP.md).


### Bounded polarized dielectric interface

- Pharr, Jakob, Humphreys, *Physically Based Rendering*, 4th ed.,
  [Specular Reflection and Transmission](https://pbr-book.org/4ed/Reflection_Models/Specular_Reflection_and_Transmission):
  classical Snell and Fresnel laws and distinction between amplitude
  and flux/radiance.
- Mitsuba 3, [Polarization](https://mitsuba.readthedocs.io/en/stable/src/key_topics/polarization.html):
  oriented s/p bases, polarization-dependent reflection phase and TIR.

The local contribution is checked Q40 enclosures and conservative
regime refusal in the existing bounded coherent carrier, not new
physical interface equations.


### Coherent polarization composition and return tails

Konijnenberg, Adam and Urbach, *BSc Optics*, section 4.3,
[Creating and Manipulating Polarisation States](https://interactivetextbooks.tudelft.nl/interactive-optics/content/Chap4_Polarisation/Polarization_2022_01Clean.html):
Jones rotations and basis transformation. Mitsuba 3 polarization
documentation explains frame alignment for Stokes/Mueller transport;
this implementation retains Jones complex amplitudes instead.
The matrix geometric-series tail for a strict induced norm is
classical Neumann series analysis. DASHI-specific integration is
bounded acquisition and reuse in the existing coherent carrier.


### Hierarchical radiosity and conservative physical field bounds

- P. Hanrahan, D. Salzman, L. Aupperle, *A Rapid Hierarchical Radiosity
  Algorithm*, SIGGRAPH 1991, pp. 197–206,
  https://graphics.stanford.edu/papers/rad/ . Adaptive hierarchical
  form-factor acquisition is established prior art.
- D. Lischinski, B. Smits, D. P. Greenberg, *Bounds and Error Estimates
  for Radiosity*, SIGGRAPH 1994, pp. 67–74,
  https://doi.org/10.1145/192161.192176 . Conservative bounds on the
  exact radiosity function, including propagated interreflection
  errors, are established prior art.
- Principal inverse deletion, block Schur complementation,
  positive elimination, and contraction/resolvent estimates are
  classical numerical linear algebra and operator theory.

The local contribution is integration into the original indexed
DASHI surface/field owners with outward Q40 bounds, same-witness
meets, explicit complete source cuts, revision receipts, and
actual calibrated-input CIE admission. No claim to invent
hierarchical radiosity or conservative radiosity error estimation.


### Oriented rectangular and mixed spectral transport

The front-facing Lambertian cosine-product form factor and reciprocal
solid-angle geometry are classical radiometry/radiosity (hierarchical
radiosity and conservative bounds above). Geometric reflection,
Snell refraction, and s/p polarization frame conventions retain the
PBRT and Mitsuba references above. The local integration derives
bounds from oriented integer charts in the existing Q40 carrier,
keeps conservative visibility refusal, and combines calibrated-input
diffuse energy with mode-grouped coherent amplitudes at the original
CIE observer. No invention of these physical laws, arbitrary-scene
closure, or optical calibration claim.


### Persistent many-surface interaction forest

General positive radiosity equations, hierarchical interaction
refinement, contraction and exact field bounds inherit the Hanrahan,
Salzman, Aupperle and Lischinski, Smits, Greenberg references above.
The local construction combines complete retained source forest cuts,
combined row-mass admission, revision-local geometry reuse and common
mixed spectral admission. Independent per-pair solid-angle bounds
are not a proof of combined physical conservation without first-hit
visibility. No novelty claim for positive fixed points or
hierarchical radiosity, and no native performance claim.


### Weighted positive scene contraction and signed revisions

Positive diagonal scaling, weighted sup norms, the Collatz–Wielandt
upper bound for nonnegative matrices (Perron–Frobenius theory),
Neumann resolvent positivity and fixed-point perturbation identities
are classical operator/matrix analysis. The bounded candidate
w <- 1+A w is a truncated positive Neumann construction, not a
new eigenvalue theorem. The local contribution is the checked Q40
certificate on the existing complete geometric interaction forest,
same-new-witness signed revision transport, and bounded upstream
refinement in the original mixed spectral observer. The four-hop
influence is an acquisition heuristic, not an adjoint error estimate
or optimality result. Existing hierarchical radiosity attribution
and explicit native/continuum acceptance boundaries are retained.


### First-hit angular cover and visual admission

Classical Lambertian cosine-weighted hemisphere integration,
first-visible-surface solid-angle change of variables, cube-map
direction charts, ray-plane intersections and conservative interval
visibility are established geometric/radiometric methods. Existing
hierarchical radiosity, PBRT and CIE attribution above retained.
DASHI-specific integration is exclusive complete angular support
with retained cuts and a checked joint/weighted row cap, generation-
safe physical fields and common spectral admission; no invention
of the underlying rendering equation or cube mapping. The finite
sampled NumPy visual reference is a diagnostic implementation using
bundled CIE point samples, not a certified renderer or new optical law.


### Reverse dependency and persistent regional camera receipts

Reverse incidence, event-driven incremental dataflow/worklists,
hierarchical visibility and conservative bounding-volume subtree
exclusion are established algorithmic methods. Local integration
combines active physical cut ownership, changed-hull notifications,
same-witness colour reuse and old/new blocker exclusion under the
original exact observer. No novelty claim for inverse indexes,
dirty propagation, binary subdivision or sparse scene updates in
general. Existing hierarchical radiosity and virtual geometry
attribution retained. Synthetic discovery counts do not establish
physical-scene or matched-fidelity runtime optimality.


### Observer-conditioned bokeh, edge optics and delta presentation (2026-12-10)

Thin-lens depth of field, finite aperture integration, pupil diffraction
and straightedge Fresnel diffraction are classical. Controls:
PBRT v4 Projective Camera Models
https://www.pbr-book.org/4ed/Cameras_and_Film/Projective_Camera_Models ;
MIT Foundations of Computer Vision, Lenses https://visionbook.mit.edu/lenses.html ;
NIST DLMF 7.SB1 https://dlmf.nist.gov/7.SB1 ;
ITU-R P.526-16 diffraction (separate radio regime)
https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.526-16-202511-I%21%21TOC-HTM-E.htm .
Berry-Upstill catastrophe optics DOI 10.1016/S0079-6638(08)70215-4
already attributed in Agda CatastropheDiffractionNormalFormExact.
Reuse the original hierarchical and importance-driven radiosity,
bidirectional path tracing, Nanite, Fourier and delta codec lineage
above. Adjoint residual estimates are classical numerical analysis;
new local work is the shared observer-relative chart/receipt and
signed residual reopening across geometry, aperture, material,
wave transport and resident patches. No novelty claim for bokeh,
defocus, diffraction, adjoints or temporal patch updates themselves.
Specific earlier radar edge-refractance donor remains unlocated;
no claim that radio and optical physical boundary solutions coincide.


### Caustic projection, conservative multiscale flow and delta height maps

Classical fold catastrophe normal form, pushforward measures,
half-open preimage partitions, scalar conservation laws (Burgers/
Godunov), finite-volume face cancellation, Berger-Colella AMR/
reflux, LES covariance and multiresolution solvers retain original
attribution. Recent comparisons and source links are in
[the controlling roadmap](RTX_P0_ROADMAP.md). Caustic design source
atlas already includes Light in Power and extended-source design;
Guided ReSTIR FG+ 2026 and manifold path sampling are concrete
rendering comparators, not invented here. The local contribution
is a restricted numerical pullback, map-error guard at a singular
projection, retained old/new segment endpoint delta and explicit
coarse-state nonfactorability with oriented flux ownership. No
novelty claim for square-root fold distribution, finite-volume
telescoping, covariance or ordinary binary search. Phase constants
and selected FFT reuse existing Bishop and CORE owners; no fastest
performance claim. Phasis details in user attachment remain
unverified, not source adoption.


### Eight-paper cross-pollination (2026-12-10)

Full author, source, adoption and remaining-method table in
[RTX_P0_ROADMAP.md](RTX_P0_ROADMAP.md), "Paper cross-pollination".
Zhou/Sun/Deng/Zhang retain extended-source caustic design; Sun/Deng/
Zhang retain double-freeform design; Steinberg/Pharr retain bilinear
and weakly-local wave tracing; Hong/Duan/Wang/Yuksel/Zeltner/Lin
retain partitioned SMS; Kern/Brüll/Kastning/Grosch retain Guided
ReSTIR FG+; Wang/Feng/Li/Zhu retain Cirrus; Braun/Bender/Thuerey
retain adaptive PF-FLIP; Balty/Duponcheel/Chatelain retain adaptive
VPM. Local finite weighted detector, paired support, classical
moment shear, signed power, conditional proposal and conservative
deposition/reflux identities are not the complete paper methods.
No copied donor code, no novelty claim for classical identities,
no performance/physical/kernel promotion. DOI and source attribution
also registered in respective Agda owners.


### Physical linear surface and planar dielectric control

Classical linearized shallow-water characteristics and periodic
transport (Clawpack Riemann book,
https://www.clawpack.org/riemann_book/html/Shallow_water.html ),
Snell refraction, lossless Fresnel power (Born & Wolf,
Principles of Optics; https://www.rp-photonics.com/fresnel_equations.html )
and conservative pushforward measure remain classical results.
Local contribution: finite integer root/flux enclosure on
admitted planar facets, conservative characteristic evolution,
source-owned old/new detector incidence and generation-bound
receiver, not invention of those laws. Original Zhou/Sun,
Steinberg/Pharr, Hong/Kern, Cirrus, PF-FLIP, VPM authorship and
remaining algorithm obligations retained. No full-paper,
nonlinear NS, long-wave accuracy, wave or performance claim.


### Dispersive 2D water and source-domain detector triangles

Classical inviscid gravity-capillary dispersion with finite depth,
Snell/Fresnel, affine triangle pullback, convex clipping and
rank-one determinant identity remain classical. Sources and exact
scope in [RTX_P0_ROADMAP.md](RTX_P0_ROADMAP.md), D6c dispersive 2D.
Local extension is bounded source-domain triangle acquisition and
retained facet-bin endpoint replacement under evolving 2D mode
geometry. Original eight-paper authorship, adopted finite seams
and unpaid actual algorithms retained. No novelty claim for the
classical physical laws, subdivision, clipping or modal synthesis.
No continuum, native performance or wave/Clay acceptance claim.


### Source-polygon clipping and smooth ray-map residual

Ivan E. Sutherland and Gary W. Hodgman, Reentrant Polygon
Clipping, CACM 17(1), 1974, DOI
https://doi.org/10.1145/360767.360802: classical convex halfspace
clipping retains original authorship. Standard P1 interpolation,
shoelace area, homogeneous arithmetic and Snell/Fresnel remain
classical. Local extension is checked exact source-domain
integration with interval error, retained 369 region summaries
and revision-bound conditional smooth residual; no donor code
copied. Full analytic, arithmetic and performance boundaries in
[controlling roadmap](RTX_P0_ROADMAP.md). Previous optical/fluid
paper attribution unchanged.


### Camera aperture, shared demand and spectral admission

Classical ideal thin-lens camera: Matt Pharr, Wenzel Jakob and
Greg Humphreys, Physically Based Rendering, 4th ed.,
https://www.pbr-book.org/4ed/Cameras_and_Film/Projective_Camera_Models .
CIE 018:2019 Table 6, DOI https://doi.org/10.25039/CIE.DS.xvudnb9b,
existing bundled table attribution and licensing retained.
Range union, weighted averaging, positive spectral linearity
and subunit arithmetic are classical. Local integration:
source-owned footprint reuse, old/new support union and original
resident Frame/CIE revision, conditional smooth admission.
No donor code copied; no full physical or performance claim.
See [roadmap](RTX_P0_ROADMAP.md) for tests and exact scope.


### Shared source/demand and regular-lattice acquisition

Curtin, March, Ram, Anderson, Gray and Isbell,
Tree-Independent Dual-Tree Algorithms, ICML 2013,
PMLR 28(3), 1435–1443,
https://proceedings.mlr.press/v28/curtin13.html .
Classical dual-tree pruning, median selection, range searches,
priority queues, interval meets and lattice indexing are prior
art. Local extension is complete source-measure pair cuts with
per-demand lazy upper replacement, camera-lattice dispatch and
revision-bound selected arithmetic refinement in the original
Frame/CIE pipeline. No copied donor code or full paper
reproduction claim. See [roadmap](RTX_P0_ROADMAP.md) for
finite assumptions, work accounting and acceptance boundary.
