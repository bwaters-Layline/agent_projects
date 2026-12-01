# SU2 vs Chex audit: numerical methods (spatial and temporal discretisation, solvers, convergence acceleration)

> Part of the [SU2 → Chex gap audit](README.md). Area code **NUM**. Item IDs are stable references used by the master backlog.


Scope: convective fluxes, reconstruction, gradients, limiters, time integration (pseudo-time and
time-accurate dual time), linear solvers and preconditioners, Jacobians, Newton–Krylov, multigrid,
mixed precision, vectorisation and threading, convergence monitoring. Turbulence, moving grids and
unsteady physics models, adjoint/optimisation and I/O are covered by other audits. Viscous
discretisation is mentioned only where it changes a numerics decision.

Sources read. Chex: `README.md`, `CONTEXT.md`, `docs/theory/{spatial-discretization,
time-stepping-and-multigrid,newton-krylov,euler-equations}.md`, `docs/dev/euler-spatial/
{numerical-fluxes,limiters,reconstruction,kernels-and-simd}.md`, `docs/dev/euler-solver/
{linear-algebra,newton,performance}.md`, and the headers in `src/solvers/{euler,physics,time,
linalg,multigrid,heat,strand}`. SU2 (the checkout in `pr_su2/SU2`, a recent `develop`-era tree
that already has FGCRODR, int8-quantised LU-SGS, GPU ILU, MG early exit, adaptive MG damping,
MG implicit lines and outlier mitigation): `config_template.cfg`,
`SU2_CFD/{include,src}/numerics{,_simd}/flow/convection/*`, `SU2_CFD/include/numerics/util.hpp`,
`SU2_CFD/include/limiters/*`, `SU2_CFD/include/gradients/*`, `SU2_CFD/src/solvers/{CEulerSolver,
CSolver}.cpp`, `SU2_CFD/include/solvers/CFVMFlowSolverBase.{hpp,inl}`,
`SU2_CFD/src/integration/{CMultiGridIntegration,CNewtonIntegration}.cpp`,
`Common/{include,src}/linear_algebra/*`, `Common/src/geometry/CMultiGridGeometry.cpp`.

---

## 1. Core differences

### 1.1 Philosophy

**SU2** is a general-purpose, vertex-centred, edge-based, unstructured finite-volume code. Its
numerics are a **catalogue**: about 20 convective schemes, 8 limiters, 3 gradient methods, 6
Krylov/smoother choices, 6 preconditioners, and implicit Euler (backward Euler in pseudo-time with
an assembled first-order Jacobian and ILU-preconditioned FGMRES) as the main solver. Multigrid
(agglomeration FAS with implicit smoothers) and a matrix-free Newton–Krylov mode are added on top.
Spatial accuracy stops at second order (MUSCL with kappa, on a gradient). The code is robust and
very configurable, but much of it is heuristic: damping factors, a "Jacobian fix factor", CFL
flip-flop detection, non-physical edge counters and statistical outlier mitigation.

**Chex** is a Cart3D-style cell-centred cut-cell code with few options, each carefully designed.
It has five fluxes and a k-exact moment reconstruction up to fourth order with a face quadrature
that is exact for quadratics. Its limiters are May–Berger LP/QP vector limiters that preserve
linear data on cut cells. The pseudo-time smoother is a multistage scheme with optimised
coefficients (separate families for first-order, reconstructed and lagged operators). FAS
multigrid runs on exact sibling agglomeration with telescoping. The code also has p-multigrid,
nonlinear GMRES (Anderson) acceleration, implicitly preconditioned RK stages (Chiew–Aftosmis), and
pseudo-transient Newton–Krylov. That last one supports an exact matrix-free JVP (the adjoint's
forward pass), Eisenstat–Walker forcing, Armijo line search and SER. Everything is deterministic
(bitwise independent of thread count) and runs on Kokkos Serial, OpenMP and CUDA.

The gaps in Chex are therefore mostly **breadth**, not quality:

- no time-accurate integration of any kind;
- no Roe, AUSM, SLAU or JST family, and no low-Mach treatment;
- the only Krylov method is (F)GMRES;
- no native ILU or SGS preconditioner for the flow (HYPRE only, which needs MPI);
- no per-cell CFL or under-relaxation in the implicit paths;
- Newton is restricted to the Van Leer fluxes, because only those have exact first-order
  Jacobians;
- no Cauchy (functional) convergence criteria;
- SIMD packets exist only for the Van Leer fluxes, not for the default HLLC.

### 1.2 Convective fluxes

| Scheme | SU2 | Chex | Notes |
|---|---|---|---|
| Rusanov / local Lax–Friedrichs | `LAX-FRIEDRICH` (centred, with a 1st-order sensor `LAX_SENSOR_COEFF`) | `llf` (upwind-reconstructed Rusanov) | SU2's LAX is a centred scheme with scalar dissipation. Chex's is a two-state Riemann flux. |
| JST (scalar 2nd/4th-difference dissipation) | `JST` (SIMD), `JST_KE` (no 4th order), `JST_MAT` (matrix dissipation), `LD2` | none | Needs an undivided Laplacian and a pressure sensor. On octree, 2:1 and cut cells the Laplacian is irregular. Low value for Chex except as a reference scheme. |
| Roe | `ROE` (SIMD) with `ROE_KAPPA`, Mavriplis/Harten `ENTROPY_FIX_COEFF`, `ROE_LOW_DISSIPATION` | none | The industry baseline. Its Jacobian is also the usual preconditioner matrix. |
| L2Roe, LMRoe | yes (`roe.cpp`) | none | Low-Mach Roe: velocity jumps scaled by `zeta = clamp(M, 0.05, 1)`. |
| Roe–Turkel | `TURKEL_PREC` plus `LOW_MACH_PREC` (Weiss–Smith time-derivative preconditioning) | none | Low-Mach accuracy and convergence. |
| HLLC | `HLLC`, `CUpwGeneralHLLC_Flow` (real gas), with analytic Jacobians | `hllc` (default; Davis wave speeds) | Chex's has exact consistency. There is no HLLC Jacobian, so Newton cannot use HLLC. |
| AUSM family | `AUSM`, `AUSMPLUSUP`, `AUSMPLUSUP2`, `AUSMPLUSM` (NEMO only), with approximate or `USE_ACCURATE_FLUX_JACOBIANS` | none | All-speed, robust at hypervelocity, no carbuncle. |
| SLAU, SLAU2 | yes (optional low-dissipation sensor) | none | All-speed without a cut-off Mach number. |
| Flux-vector splitting | `SW` (Steger–Warming), `MSW` (pressure-switched) | `van_leer`, `van_leer_hanel` (with sonic fix; SIMD; exact 1st-order Jacobians) | Chex's Van Leer path is better engineered than SU2's FVS. |
| Acoustic / impedance Riemann | none | `colella` (CGF type) | **Chex only.** |
| Low-Mach velocity correction | `LOW_MACH_CORR` (Rieper, applied after reconstruction to any upwind scheme) | none | Cheap and general. |
| Entropy fix | Mavriplis eigenvalue floor (Roe, JST_MAT) | Harten-type sonic fix (Van Leer only) | |
| Carbuncle cure | MSW switch, AUSM/SLAU | none (HLLC is the default and is carbuncle-prone on grid-aligned strong shocks) | Matters on Cartesian meshes. |
| Exact free-stream consistency | not guaranteed bitwise | bitwise, tested for every flux | **Chex leads.** |

### 1.3 Reconstruction, gradients, limiters

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Spatial order (FV) | 2 (MUSCL) | 1–4: linear least squares, 2-exact and 3-exact moment reconstruction, and a quadratic-exact face rule | **Chex leads by a wide margin.** SU2 reaches higher order only in its separate FEM-DG solver. |
| MUSCL kappa / U-MUSCL | `MUSCL_KAPPA_FLOW` in [-1, 1] (blend of gradient projection and central difference) | none (pure gradient extrapolation) | On uniform Cartesian faces kappa = 1/3 gives third-order 1-D truncation for free. |
| Order ramp | `RAMP_MUSCL` (ITERATION or SMOOTH_FUNCTION, power) | coarse-order switch after N orders of convergence, FMG startup, GradEval mask | Chex has no continuous 1st-to-2nd-order blend. |
| Gradient methods | Green–Gauss, weighted least squares (1/d²), unweighted LS; separate `NUM_METHOD_GRAD_RECON` | LS with 1/\|d\| weights, column scaling, truncated one-sided Jacobi SVD, pseudo-inverse precomputed, widened stencil on short cut cells, boundary constraint rows (Dirichlet, Neumann) | **Chex leads** on cut-cell robustness. It lacks weighting options and a symmetry-plane correction. |
| Symmetry-plane gradient correction | `correctGradientsSymmetry.hpp` | none (a `u·n` condition cannot be a per-component row) | Mirror rows would fix this. |
| Variables reconstructed | primitives (T, u, p); rho and H recomputed or one-sided | conserved (unlimited) or (rho, u, p) (limited) | |
| Limiters | Venkatakrishnan (eps from a global reference length), Venkat–Wang (eps from the solution range), Barth–Jespersen, van Albada edge, Nishikawa R3/R4/R5, sharp-edges and wall-distance geometric factors (adjoint), `LIMITER_ITER` freeze | BJ, minmod, van Leer (default), van Albada, sine, Venkatakrishnan (local h, dimensional K); vector (directional) limiting; May–Berger LP or QP on cut cells; recentred coarse–fine; first-layer; bound softening; buffering; freezing by orders or cycles; neighbour-centroid sampling (linearity-preserving) | **Chex leads** on cut cells. SU2's Venkat–Wang (dimensionless eps) and Nishikawa R-limiters are the only things worth porting. |
| Non-physical reconstruction | edge-wise fallback to 1st order with 20-iteration hysteresis (`UpdateNonPhysicalEdgeCounter`); also a Roe-average sound-speed test | per-face-point fallback to the cell average with no memory; optional θ-scaled conservative quadratic | Hysteresis is missing in Chex. |
| Statistical outlier mitigation | `OUTLIER_MITIGATION_PARAM` (temperature beyond N standard deviations: MUSCL off, entropy-fix-like dissipation) | none | |
| Positivity in the limiter | none | LP positivity rows at boundary faces (rho, p) | **Chex leads.** |

### 1.4 Time integration and steady-state acceleration

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Explicit multistage (pseudo-time) | `RUNGE-KUTTA_EXPLICIT` with user `RK_ALPHA_COEFF` | optimal 1st-order, reconstructed and Cart3D-lagged families; user coefficients; Courant rescaled per stage count; lagged gradient and limiter | **Chex leads.** |
| Explicit Euler | `EULER_EXPLICIT` | a 1-stage scheme is possible | |
| Classical RK4, time-accurate | `CLASSICAL_RK4_EXPLICIT` | none | Chex has **no time accuracy at all**. |
| Implicit Euler (backward Euler, local Δτ) | default: assembled J1 plus FGMRES/ILU | Newton with the compact J1 and `jvp=compact`; implicit RK stages | |
| Dual time stepping, 1st/2nd order | `DUAL_TIME_STEPPING-1ST/2ND_ORDER`, `UNST_CFL_NUMBER`, `TIME_STEP` | none | P1 gap. |
| Harmonic balance | `HARMONIC_BALANCE`, `HB_PRECONDITION` | none | |
| Local time stepping | yes, with `MAX_DELTA_TIME` | yes (face-summed Λ, CFL·V/Λ, so the volume never appears in a denominator; designed for slivers) | Equivalent. |
| CFL adaptation | **per point**: grow or shrink by local under-relaxation, linear-solver convergence, nonlinear flip-flop detection and reset (`CFL_ADAPT_PARAM`) | **global**: SER or tanh ramp (Newton), tanh ramp (implicit stages); RK positivity retries cut offending cells' steps tenfold and recover by ×1.25 | Chex lacks per-cell implicit CFL. |
| Under-relaxation | per point, `MAX_UPDATE_FLOW` (rho and internal energy) | Newton: one **global** step length α from the admissibility cap (0.2), then Armijo backtracking | A single sliver can shrink Chex's whole step. SU2 has no line search ("TODO" in `CNewtonIntegration`). |
| Implicit-preconditioned RK stages | none | block Jacobi and Jacobi sweeps, matrix-free GMRES stages (Fréchet), stage V-cycle preconditioner, hybrid explicit start | **Chex leads.** |
| Nonlinear GMRES / Anderson | none for the flow (only quasi-Newton in multizone or discrete adjoint) | `ResidualMinimization` around FAS | **Chex leads.** |
| Residual or correction smoothing | MG correction Jacobi smoothing (`MG_CORRECTION_SMOOTH`) | linear (limited) prolongation; no correction smoothing | |

### 1.5 Linear algebra

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Krylov | FGMRES, RESTARTED_FGMRES, **FGCRODR** (deflated recycling), BCGSTAB, CG, SMOOTHER, nested inner solver (`LINEAR_SOLVER_INNER`) | `RegionGmres` (restarted, right-preconditioned, flexible option, CGS or CGS2 with one reduction per column, robust breakdown detection, status codes). CG and BiCGStab exist **only in the heat solver**. | Chex's GMRES is better engineered. SU2 has more kinds. |
| Preconditioners | Jacobi, ILU(k) (threaded: block decomposition or level scheduling), LU-SGS, linelet (tridiagonal lines from walls), PaStiX direct, quantised Q_LU_SGS and Q_JACOBI | block Jacobi; HYPRE ILU(k) or BoomerAMG on the block-scaled matrix (MPI builds only); native `BlockIlu0` (adjoint only; host factorisation, GPU level-scheduled solves via a Kokkos graph, RCM option); linear RK-multigrid preconditioner with exact JVPs | No native ILU or SGS for the flow Newton or the stages. |
| GPU linear algebra | CUDA FGMRES with GPU Jacobi, ILU (factorised by coloured Gauss–Seidel sweeps) and LU-SGS (level scheduled), multi-seed RCM | the whole solver on Kokkos CUDA; GMRES on device; `BlockIlu0` solves on device but factorisation on host; HYPRE GPU not wired | Chex leads overall. SU2 leads on device ILU factorisation. |
| Mixed precision | `su2mixedfloat` (float matrix and preconditioner, double residual); int8 per-row quantisation of off-diagonal blocks | `CHEX_PRECISION=FLOAT` (the whole code); `CHEX_GRADIENT_PRECISION=FLOAT` (gradient storage); `DistributedBlockMatrix<B, float>` for the adjoint | Chex has no float preconditioner inside a double flow solve. |
| Jacobian | per-scheme analytic first-order Jacobians (Roe, HLLC, AUSM approximate or numerical, centred with `CENTRAL_JACOBIAN_FIX_FACTOR`) | compact first-order: Rusanov linearisation for any flux, exact for Van Leer; exact 2nd-order JVP via the adjoint's forward pass; FD JVP | **Chex leads** on the exact JVP. SU2 leads on the per-scheme J1. |

### 1.6 Newton–Krylov

| Feature | SU2 `CNewtonIntegration` | Chex `EulerNewton` |
|---|---|---|
| JVP | FD on the residual, with `nkRelaxation` blending 1st and 2nd order (MUSCL relaxation) | FD (forward or central), compact, **exact** (adjoint forward) |
| Preconditioner | an inner Krylov or smoother solve on the assembled J1 with ILU, LU-SGS or Jacobi, to a tolerance (`NEWTON_KRYLOV_IPARAM/DPARAM`) | block Jacobi, HYPRE ILU or AMG, forward linear RK multigrid |
| Forcing | fixed tolerance, relaxed by a factor while the residual is high | Eisenstat–Walker choice 2 with safeguards and a floor |
| Globalisation | per-point under-relaxation plus per-point CFL adaptation; no line search | global admissibility cap plus Armijo on the unsteady residual; reject and cut CFL |
| Startup | N preconditioner-only (approximate Newton) iterations until the residual drops by `startup residual drop` | FAS multigrid startup |
| Krylov recycling | FGCRODR deflation | none |
| Flux restriction | any scheme | Van Leer only |

### 1.7 Multigrid

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Hierarchy | vertex agglomeration with boundary-seeded priority queues (`CMultiGridGeometry`, `CMultiGridQueue`); `MG_IMPLICIT_LINES` (agglomerate along stretched lines); `MG_MIN_MESHSIZE` global | exact sibling agglomeration (parent of complete sibling sets; connected fine regions inside the parent); exact volumes, centroids and face vectors; telescoping to fewer ranks; snapped partitions so transfers are local | **Chex leads** for octrees. SU2's line agglomeration matters for anisotropic or viscous meshes. |
| Cycles | V, W, FULLMG with promotion on convergence or stagnation | γ-cycles (V, W, W on the top levels only), FMG startup (`fmg_cycles`, `fmg_tolerance`) | |
| Smoother | implicit Euler with a linear solver on every level (or RK), early exit by RMS ratio or stagnation (`MG_SMOOTH_EARLY_EXIT`) | multistage RK (optionally implicit-preconditioned); fixed pre- and post-sweeps; more sweeps on the coarsest level | |
| Transfers | injection plus `MG_DAMP_RESTRICTION` and `MG_DAMP_PROLONGATION` (adaptive EMA damping), Jacobi correction smoothing | volume-weighted restriction, summed defect, linear prolongation (BJ-limited between coarse levels) | Chex's transfers are principled. SU2's damping is heuristic. |
| Coarse operator | 1st order on coarse levels | 1st order by default; switches to higher order after N orders; p-multigrid level | **Chex leads.** |
| Per-level CFL | `MG_CFL_SCALING` | stage-count rescaling only | |
| Linear MG preconditioner for Krylov | none | stage V-cycle; forward adjoint MG for Newton | **Chex leads.** |

### 1.8 Performance and parallel

| Feature | SU2 | Chex |
|---|---|---|
| SIMD | `numerics_simd`: JST family, Roe, MSW (AVX/AVX-512 `simd::Array` lanes, coloured edge groups) | host SIMD packets for Van Leer regular faces, limiter and slope regions; scalar Kokkos elsewhere; **not HLLC** |
| Threading | OpenMP with edge colouring (`EDGE_COLORING_GROUP_SIZE`) or a reduction strategy; separate preconditioner thread count | Kokkos: each face flux stored once, then a per-region gather in a fixed order; **deterministic** with no atomics |
| GPU | linear solver only | the whole solver (residual, RK, MG, GMRES, adjoint), device-aware MPI |
| Reproducibility | not bitwise | bitwise across thread counts; LP tie-breaking independent of partition |

### 1.9 Convergence monitoring

| Feature | SU2 | Chex |
|---|---|---|
| Residual criteria | `CONV_RESIDUAL_MINVAL` on log10 RMS of selected fields; per-variable RMS and **MAX with location** | relative 2-norm of the integrated residual; optional volume-weighted RMS; absolute tolerance; convergence factor per cycle |
| Functional (Cauchy) criteria | `CONV_FIELD` (any of CD, CL, ...), `CONV_CAUCHY_ELEMS`, `CONV_CAUCHY_EPS`, `CONV_STARTITER`; windowed time-averaged Cauchy for unsteady (`CONV_WINDOW_*`) | none in the flow solver (a `WindowedMean` exists in adaptation for aero.csh-style averaging) |
| Linear-solver diagnostics | iterations and achieved residual feed the CFL controller | full `KrylovReport` (statuses, reduction counts); reported but not fed back to a CFL controller |

### 1.10 Where Chex leads (honest list)

1. **Spatial accuracy.** k-exact moment reconstruction to order 4, with cut-cell moments and a
   quadratic-exact face quadrature; MMS-verified. SU2's FVM is second order.
2. **Cut-cell-aware limiting.** Linearity-preserving neighbour-centroid sampling; May–Berger LP
   and QP vector limiters with positivity rows; Cart3D recentred coarse–fine and first-layer
   treatments; deterministic tie-breaking. SU2's limiters are scalar and point-based.
3. **Gradient robustness.** Truncated SVD rather than normal equations, column scaling, widened
   stencils for short cut cells, constraint rows.
4. **Smoother design.** Multistage coefficients optimised for the actual operator family, with
   automatic family selection and Courant rescaling. SU2 takes user coefficients.
5. **Multigrid.** Exact agglomeration, linear prolongation, principled FAS defect restriction,
   p-multigrid, adaptive coarse order, telescoping, local transfers by construction. SU2 needs
   damping factors and adaptive damping to keep its cycle stable.
6. **Acceleration.** NGMRES/Anderson recombination; implicit-preconditioned RK stages with a
   Fréchet operator and a stage V-cycle.
7. **Newton.** Exact second-order JVP with no differencing error; Eisenstat–Walker forcing; Armijo
   line search on the unsteady residual; a forward linear-MG preconditioner with exact products;
   breakdown-robust FGMRES with explicit statuses.
8. **Determinism and GPU.** The whole solver is portable (Kokkos CUDA) and bitwise reproducible
   across thread counts. SU2 offloads only the linear solver.
9. **Consistency.** Exact free-stream preservation, tested bitwise for every flux.

### 1.11 Cut-cell considerations that shape the roadmap

- **Small cells and time accuracy.** Local stepping hides slivers in pseudo-time. Any
  *time-accurate* explicit scheme needs a global Δt bounded by the smallest cell unless
  something stabilises it (state redistribution, flux redistribution or h-box). Implicit dual
  time is unconditionally stable in physical time, so it is the natural first unsteady
  capability. The inner pseudo-time loop keeps local Δτ.
- **Global versus local relaxation.** Chex's Newton step length is global. On meshes with
  1e-13 volume-fraction slivers, one cell can throttle the whole update. SU2-style per-cell
  under-relaxation and per-cell CFL decouple that.
- **Stencils for new schemes.** JST's undivided Laplacian, kappa-MUSCL and edge limiters assume
  an "edge" from centroid i to centroid j. On cut and 2:1 faces the centroid offset is not
  aligned with the face normal. Restrict such schemes to regular faces, or use the
  `owner_to_neighbour` lattice offset already in `face_flux_frame`.
- **Gradient accuracy near walls.** Symmetry and slip-wall gradients are biased because no
  boundary row is written. Mirror (reflected) rows are a cheap fix.
- **Determinism versus Gauss–Seidel.** Every SGS, ILU or LU-SGS item must use colouring or level
  scheduling with a fixed order, so the result does not depend on the thread count. Chex chose
  Jacobi for this reason.
- **New fluxes have to land in every path.** Regular-face scalar kernel, SIMD packet (optional),
  general `EulerFaceEvaluator`, moment kernels at orders 3–4, streamed embedded residual, and the
  compact-Jacobian branch. The adjoint operator also needs differentiation support (that part
  belongs to the adjoint audit).

---

## 2. Roadmap items

Grouped by area; the priority is per item. Titles are unique so dependencies can name them.

### A. Convective fluxes

<a id="NUM-001"></a>

### NUM-001 · Roe flux with entropy fix and dissipation scaling
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-072](01-physics-and-solver-types.md#PHY-072). Master-backlog rating **P1 / S**. PHY item bundles Roe/AUSM/SLAU; see also the NUM AUSM and SLAU items.
- **What to implement:** Add `RoeFlux` to `Chex_EulerFlux_K.H`:
  Φ = ½(F_L + F_R)·n − ½(1−κ_Roe)·P|Λ|P⁻¹ ΔU, with Roe averages (√ρ weighting).
  - Entropy fix options: Mavriplis floor |λ_k| ≥ δ(|u_n| + a), as in SU2's `ENTROPY_FIX_COEFF`;
    Harten's parabolic fix (λ² + δ²)/(2δ) below δ.
  - Roe-average sound-speed positivity: fall back to HLLE or LLF when ã² ≤ 0.
  - Exact consistency (ΔU = 0 gives an identically zero dissipation term), following the HLLC
    pattern.
  - Implement the dissipation as wave strengths times right eigenvectors (cheaper than the full
    P|Λ|P⁻¹ product).
  - Options: `euler.flux = "roe"`, `euler.roe.entropy_fix = {none, mavriplis, harten}`,
    `euler.roe.entropy_coefficient`, `euler.roe.kappa`.
  - Tests: consistency, supersonic upwinding, Sod and 1-D shock-tube order, positivity under
    rarefaction, MMS order 2–4.
- **SU2 reference:** `SU2_CFD/include/numerics_simd/flow/convection/upwind.hpp` (`CRoeScheme`),
  `SU2_CFD/src/numerics/flow/convection/roe.cpp` (`CUpwRoeBase_Flow`, `CUpwRoe_Flow`),
  `SU2_CFD/include/numerics_simd/flow/convection/common.hpp` (`roeAveragedVariables`, `pMatrix`,
  `pMatrixInv`).
- **Chex integration points:** `src/solvers/physics/Chex_EulerFlux_K.H`; `NumericalFluxKind` and
  `kFluxes` in `Chex_EulerConfig.{H,cpp}`; dispatch in `evaluate_with_order`
  (`Chex_EulerSolver.cpp`) and `launch_euler_core_order` (`Chex_EulerFaceEval_K.H`); the
  compact-Jacobian branch (see "Analytic first-order Jacobians for HLLC, Roe and AUSM fluxes");
  the adjoint operator's supported-flux list. GPU: branch-free eigenvalue clipping.

<a id="NUM-002"></a>

### NUM-002 · HLLE and HLLE+ fluxes and a hybrid HLLC/HLLE carbuncle cure
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:**
  - Add HLLE (Einfeldt wave speeds from Roe averages) as a positively conservative, carbuncle-free
    flux.
  - Add a shock-sensor hybrid: on faces where a pressure-ratio sensor
    θ = min(p_L, p_R)/max(p_L, p_R) < θ_c and the face normal is roughly normal to the shock,
    blend HLLC → HLLE (the Nishikawa–Kitamura rotated Riemann solver, or the Quirk hybrid).
  - Alternatively add HLLEM (HLLE plus contact and shear anti-diffusion with a shock-sensor
    switch).
  - Options: `euler.flux = "hlle" | "hllc_hybrid"`, `euler.carbuncle_sensor`.
  - Tests: Quirk odd–even decoupling test; a 2-D blunt-body bow shock on a Cartesian mesh aligned
    with the shock (HLLC carbuncle reproducer); consistency.
- **SU2 reference:** nearest analogue is `CMSWScheme` in
  `SU2_CFD/include/numerics_simd/flow/convection/upwind.hpp` (pressure-sensor switch between SW
  and MSW, `MSW_ALPHA`); `hllc.cpp` for the HLLC wave-speed estimates.
- **Chex integration points:** `Chex_EulerFlux_K.H`. The sensor needs both cell averages, which
  the face kernel has. A sensor that needs neighbour-of-neighbour data breaks the one-pass face
  structure, so keep it face-local. Cut-cell faces: use the face unit normal.

<a id="NUM-003"></a>

### NUM-003 · AUSM+-up and AUSM+-up2 all-speed fluxes
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Liou's AUSM+-up:
  - interface sound speed a_F from a* = sqrt(2(γ−1)/(γ+1)·H);
  - split Mach polynomials M±(4), with β = 1/8;
  - pressure splits P±(5), with α = 3/16(−4 + 5f_a²);
  - pressure diffusion M_p = −(K_p/f_a)·max(1 − σM̄², 0)·Δp/(ρ_F a_F²);
  - velocity diffusion P_u = −K_u P⁺P⁻ 2ρ_F f_a a_F Δu_n.
  
  M_ref² = min(1, max(M̄², M_∞²)), with M_∞ the free-stream (cut-off) Mach. Mass flux
  ṁ = a_F(max(M_F, 0)ρ_L + min(M_F, 0)ρ_R). Up2 replaces P_u with the √(ū²)·(P⁺ + P⁻ − 1)ρ_F a_F
  pressure term. Must return exact F(U)·n when L = R; check that P_u and M_p vanish exactly.

  Options: `euler.flux = "ausm_plus_up" | "ausm_plus_up2"`, `euler.ausm.{kp, ku, sigma}`, plus a
  cut-off Mach defaulting to the free stream.

  Tests: consistency; low-Mach (M = 0.01) cylinder pressure field scaling (p' ~ M² expected);
  shock tube; hypersonic cylinder (no carbuncle).
- **SU2 reference:** `SU2_CFD/src/numerics/flow/convection/ausm_slau.cpp`
  (`CUpwAUSMPLUS_SLAU_Base_Flow`, `CUpwAUSMPLUSUP_Flow::ComputeMassAndPressureFluxes`,
  `CUpwAUSMPLUSUP2_Flow`, `ApproximateJacobian`, `AccurateJacobian`).
- **Chex integration points:** `Chex_EulerFlux_K.H`; config tables. The Jacobian falls into the
  Rusanov preconditioner branch unless "Analytic first-order Jacobians for HLLC, Roe and AUSM
  fluxes" is done. The many `max`/`min` branches are non-smooth, so Newton with
  `jvp=finite_difference` may need held switches: document this. The free-stream Mach must be
  available in `GasModel` or the flux struct.

<a id="NUM-004"></a>

### NUM-004 · SLAU and SLAU2 fluxes
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** AUSM+-up and AUSM+-up2 all-speed fluxes
- **Depends on (IDs):** [NUM-003](#NUM-003)
- **What to implement:** Shima–Kitamura SLAU and SLAU2, with no cut-off Mach:
  - χ = (1 − M̃)², M̃ = min(1, |ū|/ā);
  - mass flux ṁ = ½(ρ_L(u_L + |V̄_n|⁺) + ρ_R(u_R − |V̄_n|⁻) − (χ/ā)Δp), with g-weighted |V̄_n|;
  - pressure p̃ = p̄ + ½(β⁺ − β⁻)(p_L − p_R) + (1 − χ)(β⁺ + β⁻ − 1)p̄ for SLAU, or
    √(ū²)(β⁺ + β⁻ − 1)ā ρ̄ for SLAU2.
  
  Share the mass/pressure-split base class with AUSM (`ComputeMassAndPressureFluxes` pattern).
  Option `euler.flux = "slau" | "slau2"`. Tests as for AUSM.
- **SU2 reference:** `ausm_slau.cpp` (`CUpwSLAU_Flow`, `CUpwSLAU2_Flow`).
- **Chex integration points:** as for AUSM. A shared `AusmFamilyFlux<Variant>` template keeps one
  code path for the device and SIMD.

<a id="NUM-005"></a>

### NUM-005 · Low-Mach Roe variants (L2Roe, LMRoe) and the Rieper low-Mach velocity correction
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Roe flux with entropy fix and dissipation scaling
- **Depends on (IDs):** [NUM-001](#NUM-001)
- **What to implement:**
  1. Rieper's correction, generic for any flux: after reconstruction, replace the face velocities
     by ū ± z·Δu/2 with z = min(1, max(M_L, M_R)). Option `euler.low_mach_correction`.
  2. L2Roe (Oßwald et al.): scale the shear and normal velocity jumps in the wave strengths by
     ζ = clamp(max(M_L, M_R), 0.05, 1).
  3. LMRoe: the Rieper fix inside Roe.
  
  The correction must be applied after the limiter and positivity steps and keep exact
  consistency (Δu = 0 means no change).

  Tests: inviscid low-Mach (M = 0.001–0.1) cylinder and NACA 0012 — Cp converges to the
  incompressible potential solution and the pressure fluctuation scales as M²; unchanged
  transonic results.
- **SU2 reference:** `SU2_CFD/src/numerics/flow/convection/roe.cpp` (`CUpwL2Roe_Flow`,
  `CUpwLMRoe_Flow`); `SU2_CFD/src/solvers/CEulerSolver.cpp`
  (`CEulerSolver::LowMachPrimitiveCorrection`, its call in `Upwind_Residual`).
- **Chex integration points:** `Chex_EulerFaceState_K.H` (one place, after
  `reconstruct_limited_state`) so every path picks it up; the SIMD packets in `Chex_EulerSIMD.H`
  must replicate it bit for bit. The adjoint must differentiate it (adjoint audit).

<a id="NUM-006"></a>

### NUM-006 · Low-Mach preconditioning (Roe–Turkel and Weiss–Smith time-derivative preconditioning)
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** Roe flux with entropy fix and dissipation scaling; Analytic first-order
- **Depends on (IDs):** [NUM-001](#NUM-001)
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-073](01-physics-and-solver-types.md#PHY-073). Master-backlog rating **P2 / L**.
  Jacobians for HLLC, Roe and AUSM fluxes
- **What to implement:** Weiss–Smith preconditioning Γ of the pseudo-time derivative, with
  β² = min(1, max(M², k·M_∞², M_lim²)).
  - Dissipation is computed with the preconditioned eigensystem (Roe–Turkel:
    |Γ⁻¹A| in place of |A|).
  - The local time step uses the preconditioned spectral radius
    λ' = ½(|u_n|(1 + β²) + sqrt(u_n²(1 − β²)² + 4β²a²)).
  - For implicit and Newton paths, add Γ·V/Δτ to the diagonal block (SU2 `SetPreconditioner`
    builds Γ⁻¹ in conservative variables).
  - The preconditioner affects only the pseudo-time path, so the steady solution is unchanged
    except through the dissipation.
  - Options: `euler.low_mach_preconditioning`, `euler.turkel.{beta_min, beta_max}`.
  - Tests: the convergence rate at M = 0.01 matches M = 0.5 within a factor of 2; a pressure
    field independent of M.
- **SU2 reference:** `SU2_CFD/src/numerics/flow/convection/roe.cpp` (`CUpwTurkel_Flow`);
  `SU2_CFD/src/solvers/CEulerSolver.cpp` (`SetPreconditioner`, `PrepareImplicitIteration` with
  `LowMachPrec`); `config_template.cfg` (`LOW_MACH_PREC`, `MIN_ROE_TURKEL_PREC`,
  `MAX_ROE_TURKEL_PREC`).
- **Chex integration points:**
  - `EulerPseudoTime::update_time_scales` (Λ), since the multistage stability analysis assumes
    the unpreconditioned spectrum;
  - the RK coefficient families may need retuning;
  - `EulerPrecondition` (diagonal block) and `EulerNewton` (`D_k`);
  - FAS: the coarse levels need the same Γ.
  
  In the integrated-residual convention, V never appears in the denominator, so Γ multiplies Λ
  consistently.

<a id="NUM-007"></a>

### NUM-007 · Steger–Warming and modified Steger–Warming flux-vector splitting
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:**
  - Steger–Warming: F± = A±U with eigenvalue splitting λ± = ½(λ ± sqrt(λ² + ε²)).
  - MSW: evaluate A± at a pressure-weighted average state that switches to SW across shocks
    (weight w = ½/(α(Δp/min p)² + 1), with `MSW_ALPHA`).
  
  Main value: the exact, simple analytic Jacobian, which is a good compact preconditioner for
  other fluxes, and a dissipative FVS option. Tests: consistency (SW is consistent by
  construction), shock tube.
- **SU2 reference:** `SU2_CFD/src/numerics/flow/convection/fvs.cpp` (`CUpwMSW_Flow`);
  `SU2_CFD/include/numerics_simd/flow/convection/upwind.hpp` (`CMSWScheme`).
- **Chex integration points:** `Chex_EulerFlux_K.H`, `Chex_EulerJacobian_K.H` (an exact
  split-flux Jacobian alongside Van Leer's).

<a id="NUM-008"></a>

### NUM-008 · JST centred scheme family (scalar, matrix, KE) as a reference scheme
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** none
- **What to implement:**
  - Central flux of the averaged state plus dissipation
    ε₂(U_j − U_i) − ε₄(L_j − L_i), with the undivided Laplacian L_i = Σ_j(U_j − U_i).
  - Pressure sensor ν_i = |Σ(p_j − p_i)|/Σ(p_j + p_i), ε₂ = κ₂ max(ν_i, ν_j)·s₂,
    ε₄ = max(0, κ₄ − ε₂)·s₄, with SU2's neighbour-count stretching factors
    s₂ = 3(n_i + n_j)/(n_i n_j) and s₄ = s₂²/4.
  - Scaling by the face spectral radius (scalar) or P|Λ|P⁻¹ with an entropy floor (JST_MAT).
  - JST_KE drops the ε₄ term.
  
  Cut-cell caveats: the undivided Laplacian of a sliver is dominated by its large neighbours, so
  weight by face area, and use the stretched-mesh correction for 2:1 faces. Restrict to orders 1
  and 2 (there is no reconstruction, so `order` is ignored). This is a separate residual pass
  (Laplacian and sensor) before the face pass, so the residual gets a new prepass slot.

  Mainly useful for verification against SU2 and Jameson-style literature results, and as
  low-dissipation smooth-flow numerics.
- **SU2 reference:** `SU2_CFD/include/numerics_simd/flow/convection/centered.hpp`
  (`CCenteredBase`, `CJSTScheme`, `CJSTmatScheme`, `CJSTkeScheme`, `CLaxScheme`);
  `SU2_CFD/src/solvers/CEulerSolver.cpp` (`SetUndivided_Laplacian`,
  `SetCentered_Dissipation_Sensor`, `Centered_Residual`); `config_template.cfg`
  (`JST_SENSOR_COEFF`, `LAX_SENSOR_COEFF`, `CENTRAL_JACOBIAN_FIX_FACTOR`).
- **Chex integration points:** a new prepass in `EulerResidual` next to the gradient fit (its
  ghosts need a fill); face kernels; the compact Jacobian (the SU2 scalar Jacobian
  `scalarDissipationJacobian` with a fix factor). Low priority, because upwind schemes already
  cover the use cases.

<a id="NUM-009"></a>

### NUM-009 · Kinetic-energy- and entropy-preserving split fluxes
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Not in SU2 FV (SU2 offers only `JST_KE` and `LD2` as low-dissipation
  options). Add Chandrashekar or Ranocha entropy-conservative and kinetic-energy-preserving
  two-point fluxes, plus matrix or scalar entropy-stable dissipation scaled by a sensor. These
  are the natural route to the future LES/DES work (scale-resolving, owned by another audit) and
  to entropy-stable cut-cell schemes. Tests: entropy conservation on periodic isentropic vortex;
  KE preservation on Taylor–Green (needs time accuracy).
- **SU2 reference:** `centered.hpp` (`CJSTkeScheme`); `Common/include/option_structure.hpp`
  (`CENTERED::LD2`).
- **Chex integration points:** `Chex_EulerFlux_K.H`; requires "Explicit time-accurate
  Runge–Kutta with small-cut-cell stabilisation" to be meaningful.

### B. Jacobians and implicit operators

<a id="NUM-010"></a>

### NUM-010 · Analytic first-order Jacobians for HLLC, Roe and AUSM fluxes
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** Roe flux with entropy fix and dissipation scaling
- **Depends on (IDs):** [NUM-001](#NUM-001)
- **What to implement:** Today `compact_jacobian` has two branches: exact Van Leer, and a Rusanov
  linearisation for everything else. Because of that, `EulerNewton` rejects HLLC, the default
  flux. Add exact or approximate first-order Jacobian blocks:
  - **Roe:** ∂Φ/∂U_L = ½A_L + ½|Ã|, ∂Φ/∂U_R = ½A_R − ½|Ã| (frozen-|Ã| approximation, as SU2
    does), with an optional exact derivative.
  - **HLLC:** the Batten–Lambert–Causon analytic HLLC Jacobian, as in SU2's `CUpwHLLC_Flow`.
  - **AUSM / SLAU:** SU2's `ApproximateJacobian`, and `AccurateJacobian` (FD of the mass and
    pressure functions).
  
  Then relax the `EulerNewton` restriction: allow any flux, with first-order Newton quadratic
  only for exact Jacobians. Add `euler.newton.preconditioner_jacobian = exact | rusanov |
  van_leer`, so HLLC can be preconditioned with a Van Leer J1 (SU2-style mixing).

  Tests: blocks against central FD of the flux to 1e-7; `test_first_order_newton_is_quadratic`
  extended to each exact flux.
- **SU2 reference:** `SU2_CFD/src/numerics/flow/convection/hllc.cpp` (Jacobian section of
  `CUpwHLLC_Flow::ComputeResidual`); `roe.cpp` (`CUpwRoeBase_Flow::ComputeResidual`);
  `ausm_slau.cpp` (`ApproximateJacobian`, `AccurateJacobian`); `numerics_simd/.../upwind.hpp`
  (`inviscidProjJac` with kappa).
- **Chex integration points:**
  - `src/solvers/physics/Chex_EulerJacobian_K.H`;
  - `EulerResidual::compact_jacobian`, `apply_compact_operator` and `assemble_compact_jacobian`;
  - `Chex_EulerNewton.cpp` (construction checks);
  - boundary faces (wall, far-field characteristic ghost) need the same per-flux treatment;
  - `Chex_BlockMatrixTest` (assembled equals applied).

<a id="NUM-011"></a>

### NUM-011 · Diagonal-dominance controls for the compact Jacobian
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Analytic first-order Jacobians for HLLC, Roe and AUSM fluxes
- **Depends on (IDs):** [NUM-010](#NUM-010)
- **What to implement:** SU2 multiplies the central-scheme Jacobian's dissipation part by
  `CENTRAL_JACOBIAN_FIX_FACTOR` (around 4) to buy CFL, and uses `ROE_KAPPA` in the Jacobian.
  Expose `euler.newton.jacobian_dissipation_factor` (scales the |Ã| or S·I part of J1 only, not
  the residual), so the preconditioner can be made more diagonally dominant at high CFL on slivers.
  Tests: unchanged converged solution; iteration counts versus CFL.
- **SU2 reference:** `numerics_simd/flow/convection/centered.hpp` (`fixFactor`,
  `scalarDissipationJacobian`); `config_template.cfg` (`CENTRAL_JACOBIAN_FIX_FACTOR`).
- **Chex integration points:** `Chex_EulerJacobian_K.H`; Newton and implicit-stage configs.

### C. Reconstruction, gradients, limiters

<a id="NUM-012"></a>

### NUM-012 · Venkatakrishnan–Wang limiter with a dimensionless epsilon
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Chex's Venkatakrishnan ε² = (K h)³ is dimensional (a documented
  pitfall: K must be rescaled with units and length scale). Add Wang's variant:
  ε² = (K·(u_max − u_min))², with the global range of each limited variable taken by an MPI
  min/max reduction once per evaluation (SU2 `CLimiterDetails<VENKATAKRISHNAN_WANG>::preprocess`).
  Also offer SU2's global-reference-length form, ε² = (K·L_ref)³ with `limiter_length`. Both are
  unit-free once the range is used.

  Options: `euler.limiter = "venkatakrishnan_wang"`, with `limiter_k` reinterpreted (SU2 default
  0.05). The range reduction must be deterministic, which max/min are.

  Tests: invariance under a units change (scale ρ and p by 1e5); smooth-extremum test; affine
  untouched.
- **SU2 reference:** `SU2_CFD/include/limiters/CLimiterDetails.hpp`
  (`CLimiterDetails<LIMITER::VENKATAKRISHNAN_WANG>`, `LimiterHelpers::venkatFunction`);
  `SU2_CFD/include/limiters/computeLimiters_impl.hpp`.
- **Chex integration points:** `src/solvers/physics/Chex_Limiter_K.H` (`limiter_factor`,
  `axis_limiter_factor`); `Chex_EulerSIMD.H` (`regular_limiter_factors` must replicate it, or an
  unknown kind silently becomes BJ); `Chex_EulerLimiterFactors.cpp` (one collective range pass
  before the factors); config tables. Under the LP vector limiter, Venkatakrishnan-type smoothing
  applies only to regular cells; document this.

<a id="NUM-013"></a>

### NUM-013 · Nishikawa R3/R4/R5 limiters
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Venkatakrishnan–Wang limiter with a dimensionless epsilon
- **Depends on (IDs):** [NUM-012](#NUM-012)
- **What to implement:** Nishikawa's R_p limiters (2022): φ = (Δ₊^p + ε_p + Δ₊S_p)/(Δ₊^p +
  ε_p + Δ₋(Δ₊^{p−1} + S_p)), with S₃ = 4Δ₋², S₄ = 2Δ₋(Δ₊² − 2Δ₋(Δ₊ − 2Δ₋)), and so on, and
  φ = 1 when Δ₊ > 2Δ₋. They are smoother than Venkatakrishnan near smooth extrema and
  differentiable (good for Newton and the adjoint). ε_p = (K·L)^{p+1}, or a range-based form.

  Add to the scalar family and to `axis_limiter_factor` (with the knee shift so affine data
  gives exactly 1). Tests: as for the other limiters, plus accuracy at a smooth extremum (MMS
  with an extremum).
- **SU2 reference:** `CLimiterDetails.hpp` (`r3Function`, `r4Function`, `r5Function`,
  `CLimiterDetails<NISHIKAWA_R3/R4/R5>`).
- **Chex integration points:** `Chex_Limiter_K.H`, `Chex_EulerSIMD.H`, the `kLimiterNames` table.

<a id="NUM-014"></a>

### NUM-014 · Edge-based van Albada limiter (no point limiter pass)
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** SU2's `VAN_ALBADA_EDGE` limits each face reconstruction individually:
  φ = (Δ² + ε + p·Δ)/(p² + Δ² + ε), with p the U-MUSCL projected increment and Δ = u_j − u_i. No
  separate factor pass, no min over neighbours, no ghost fill of factors: the cheapest limiter
  and fully local, which suits GPUs.

  Not monotone on cut cells (it does not bound against all neighbours). Offer it for regular
  faces as `euler.limiter_regular = "edge_van_albada"`, with the LP kept on cut cells.
  Tests: shock tube; affine untouched (it is not exact for affine data unless Δ equals the
  projection; on regular faces with central slopes it is).
- **SU2 reference:** `SU2_CFD/include/numerics/util.hpp` (`muscl<MusclLimiter::EDGE>`,
  `reconstruct`).
- **Chex integration points:** regular-face kernels and SIMD packets
  (`Chex_EulerSolver.cpp`, `Chex_EulerSIMD.H`). Interaction with `forms_regular_limiter`
  (transient gradients) is natural, because it needs no stored factors.

<a id="NUM-015"></a>

### NUM-015 · U-MUSCL kappa reconstruction on regular faces
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** On uncut same-level faces (the slope regions, where the gradient is the
  central difference), reconstruct with
  u_L = u_i + ½[(1−κ)(∇u_i·d − Δ/2) + (1+κ)Δ/2], where Δ = u_j − u_i. κ = 1/3 gives a
  third-order 1-D truncation error at second-order cost; κ = 0 is Fromm; κ = −1 is fully
  upwind.

  Option `euler.muscl_kappa` (default 0, so current results are unchanged). On cut and 2:1 faces
  keep κ = 0 or use the lattice offset. With the vector limiter, apply the limiter to the
  κ-blended increment (as SU2 does: the limiter multiplies the U-MUSCL projection).

  Tests: 1-D advection truncation-error order on a uniform mesh; MMS on a Cartesian box.
- **SU2 reference:** `SU2_CFD/include/numerics/util.hpp` (`umusclProjection`, `muscl`);
  `CLimiterDetails.hpp` (`reconstructionIncrement` with kappa); `config_template.cfg`
  (`MUSCL_KAPPA_FLOW`).
- **Chex integration points:** regular-face kernels (`regular_face_kernel`, SIMD packets).
  Exactness tests for affine data must still pass (any κ is exact for linear data when the
  gradient is exact). Recheck the multistage family stability (the operator's symbol changes
  with κ).

<a id="NUM-016"></a>

### NUM-016 · Continuous order ramp (first-to-second-order blend)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** A global scalar ω ∈ [0, 1] multiplying the reconstruction deviation,
  W_f = W̄ + ω·θ·(P(x_f) − W̄), ramped by iteration count:
  - `ITERATION`: min(1, it/N)^p;
  - `SMOOTH_FUNCTION`: [½(1 − cos(π·min(1, it/N)))]^p;
  - or by orders of residual drop.
  
  Applies to fine and coarse levels and to Newton. Also usable as the "NK relaxation" blend (see
  "Newton–Krylov operator relaxation"). Options `euler.order_ramp.{start, length, power, kind}`.
  Tests: ω = 0 reproduces order 1 bitwise; ω = 1 reproduces order 2 bitwise.
- **SU2 reference:** `config_template.cfg` (`RAMP_MUSCL`, `RAMP_MUSCL_COEFF`, `RAMP_MUSCL_POWER`,
  `KIND_MUSCL_RAMP`); `SU2_CFD/include/numerics_simd/flow/convection/upwind.hpp` (`umusclRamp`
  passed to `reconstructPrimitives`); `CConfig::GetMUSCLRampValue`.
- **Chex integration points:** `euler_face_state` in `Chex_EulerFaceState_K.H` (the one body all
  paths call) and the SIMD packets. The adjoint and exact JVP treat ω as a constant. Interacts
  with `freeze_limiter` and FMG (document the ordering).

<a id="NUM-017"></a>

### NUM-017 · Hysteresis on non-physical reconstruction fallbacks
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Chex replaces an inadmissible face-point state by the cell average,
  memorylessly, each evaluation. Near convergence this can chatter like a switching limiter.
  Add SU2's counter: per face side, on a failure set count = N (SU2: 21) and decrement each
  evaluation; while count > 0, use first order on that face side. Also add SU2's Roe-average
  sound-speed test (H̃ − ½ũ² < 0) as an extra inadmissibility trigger for the Roe and HLLC
  families.

  Store an `int8` per face side; only live evaluations update it (stages do not count twice).
  Determinism is fine, because the update is per face. Options `euler.positivity_hold`
  (iterations, 0 = off). Tests: the counter decays; no change on smooth cases.
- **SU2 reference:** `SU2_CFD/include/variables/CFlowVariable.hpp`
  (`UpdateNonPhysicalEdgeCounter`); `SU2_CFD/include/numerics_simd/flow/convection/common.hpp`
  (`reconstructPrimitives`: the neg_p_or_rho and neg_sound_speed tests);
  `CEulerSolver::Upwind_Residual`.
- **Chex integration points:** `Chex_EulerFaceState_K.H`; the execution plan's
  `inadmissible_sides` already records failures per regular face for frozen stages, so extend it
  to a counter for all faces. Interacts with the adjoint (held like the limiter).

<a id="NUM-018"></a>

### NUM-018 · Statistical outlier mitigation
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Hysteresis on non-physical reconstruction fallbacks
- **Depends on (IDs):** [NUM-017](#NUM-017)
- **What to implement:** Every F iterations, compute the global mean and standard deviation of T
  (or p/ρ). Regions beyond Nσ get a mitigation level (uint8, 255 at first detection, ±1 per
  update). Mitigation scales the reconstruction (θ ← θ·(1 − m/255)) and can add Rusanov-like
  dissipation. This is for impulsive starts on complex cut geometries where slivers produce wild
  states. Options `euler.outlier_mitigation = {start, frequency, print, nsigma}`. Print the
  histogram table.
- **SU2 reference:** `SU2_CFD/src/solvers/CEulerSolver.cpp` (`IdentifySolutionOutliers`,
  mitigation use in `Upwind_Residual`); `SU2_CFD/include/variables/CEulerVariable.hpp`
  (`OutlierMitigation`, `MAX_OUTLIER_MITIGATION`); `config_template.cfg`
  (`OUTLIER_MITIGATION_PARAM`).
- **Chex integration points:** a new region field; `Chex_EulerLimiterFactors.cpp` (multiply into
  θ and φ); collective reductions. Excluded from the adjoint (held).

<a id="NUM-019"></a>

### NUM-019 · Least-squares weighting options
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Chex weights rows by 1/|d|. Add `euler.gradient_weight = inverse_distance
  | inverse_distance_squared | unweighted` (SU2: 1/|d|² or 1). 1/|d|² gives more weight to the
  close neighbours of slivers (sometimes better for accuracy, worse for conditioning; Chex's SVD
  handles conditioning). This is a cheap experiment for cut-cell gradient accuracy studies.
  Tests: exactness for linear data under every weighting; MMS gradient error on cut cells.
- **SU2 reference:** `SU2_CFD/include/gradients/computeGradientsLeastSquares.hpp` (the `weighted`
  flag, inverse squared distance); `config_template.cfg` (`NUM_METHOD_GRAD`,
  `NUM_METHOD_GRAD_RECON`).
- **Chex integration points:** `src/solvers/reconstruction/Chex_LeastSquaresReconstruction.H`
  (weights applied before the SVD); `Chex_MomentReconstruction.H` for consistency. Coefficient
  pooling is unaffected.

<a id="NUM-020"></a>

### NUM-020 · Green–Gauss gradient option (with cut-cell correction)
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** ∇u_i = (1/V_i)Σ_f ū_f A_f n_f, with face values from distance-weighted
  averages. On uncut uniform cells this equals the central difference (no benefit over the
  current slope regions). On cut cells plain Green–Gauss is not exact for linear data, so add
  an iterative correction (face value u_f = ū + ∇u·(x_f − x̄), two or three iterations) or
  restrict it to uncut cells. Its main purpose is future viscous face gradients and comparison
  with SU2 (SU2's default `NUM_METHOD_GRAD = GREEN_GAUSS`). Also make the gradient used for
  reconstruction configurable separately from an auxiliary gradient (SU2's
  `NUM_METHOD_GRAD_RECON`), which the viscous solver will need.
- **SU2 reference:** `SU2_CFD/include/gradients/computeGradientsGreenGauss.hpp`;
  `CFVMFlowSolverBase::SetPrimitive_Gradient_GG` and `SetPrimitive_Gradient_LS`.
- **Chex integration points:** `src/solvers/reconstruction/` (a new `GreenGaussGradient.H`).
  Wall faces need the wall-state value (Chex deliberately avoids this for LS). Low priority.

<a id="NUM-021"></a>

### NUM-021 · Symmetry and slip-wall mirror rows in the gradient fit
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Chex cannot express u·n = 0 as a per-component LS row, so symmetry and
  slip walls contribute nothing, and wall-normal gradients are one-sided. Following SU2's
  `correctGradientsSymmetry`, add a **mirror-neighbour row set**: for a symmetry or slip-wall
  face, add a virtual neighbour at the reflected centroid x' = x_i − 2((x_i − x_f)·n)n, with
  value the reflected state (scalars unchanged; velocity u' = u − 2(u·n)n).
  - Because the reflection couples velocity components, solve the vector fit in a rotated
    frame, or post-correct the gradient: ∇u ← ∇u − n⊗[n·(∇u·n)] for the normal-normal part, as
    SU2 does.
  - For scalars (ρ, p) the mirror row is a plain Neumann row g·n = 0, which Chex's `Normal` row
    kind already supports.
  - Options `euler.symmetry_gradient = none | neumann | mirror`.
  - Tests: an exact solution symmetric about a plane yields exact gradients; the cut-wall
    pressure Cp error on a slip-wall cylinder (and the entropy error) decreases.
- **SU2 reference:** `SU2_CFD/include/gradients/correctGradientsSymmetry.hpp`;
  `CFVMFlowSolverBase::BC_Sym_Plane`.
- **Chex integration points:** `BoundaryRowKind` and the row plan in
  `Chex_LeastSquaresReconstruction.H` and `Chex_MomentReconstruction.H` (currently `Value` and
  `Normal` per component); `EulerBoundaryRowGroups`. The adjoint must differentiate the extra
  rows. GPU: precomputed coefficients, so no runtime cost.

<a id="NUM-022"></a>

### NUM-022 · Geometric limiter modifiers (sharp-edge and wall-distance factors)
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** SU2 multiplies limiter factors by a raised-sine function of distance to
  sharp edges or walls (`SHARP_EDGES`, `WALL_DISTANCE`; mainly for the adjoint and sensitivities).
  For Chex, a region-wise geometric factor g_i ∈ [0, 1] (from distance to a crease or trailing
  edge of the input surface, which the mesher knows exactly) could force extra limiting at
  geometric singularities where cut cells and reconstruction misbehave. Store it once per mesh.
  Options `euler.limiter_geometric = none | sharp_edges`, `ref_sharp_edges`.
- **SU2 reference:** `CLimiterDetails.hpp` (`CLimiterDetails<SHARP_EDGES>`,
  `CLimiterDetails<WALL_DISTANCE>`, `raisedSine`); `config_template.cfg` (`REF_SHARP_EDGES`).
- **Chex integration points:** the mesher's crease detection (geometry); `Chex_EulerLimiterFactors.cpp`.

### D. Time integration

<a id="NUM-023"></a>

### ✅ NUM-023 · Dual time stepping (BDF1 and BDF2) for time-accurate flow
- **Status:** ✅ 2026-12-01: Upstream: `[euler.unsteady]` (chex #149): BDF1/BDF2 dual time with FAS or pseudo-time subiterations, the term in the operator on every level, round-off-aware step convergence, step history CSV. Still open: Newton-Krylov subiterations and variable steps.
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** none (better with "Per-cell CFL adaptation and local under-relaxation for
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-045](03-boundary-conditions-unsteady-motion.md#BND-045), [PHY-044](01-physics-and-solver-types.md#PHY-044). Master-backlog rating **P1 / L**. Implicit dual time first: unconditionally stable on slivers.
  implicit solves" and "Native block ILU(k) preconditioner for flow Newton and implicit stages")
- **What to implement:** Physical time levels n−1, n, n+1 with the unsteady residual
  R*(U) = V_i(c₀U − c₁Uⁿ + c₂Uⁿ⁻¹)/Δt + R(U), where (c₀, c₁, c₂) = (1, 1, 0) for BDF1 and
  (3/2, 2, 1/2) for BDF2. Each physical step is solved as a steady problem in pseudo-time with
  every existing accelerator:
  - FAS: the physical source term c₁Uⁿ − c₂Uⁿ⁻¹, times V/Δt, is restricted like a forcing; the
    coarse level carries its own V_H c₀/Δt term.
  - Implicit RK stages.
  - Newton: D_k ← Λ/CFL + c₀V/Δt.
  - NGMRES.

  Required pieces:
  - **Inner RK stability.** Treat the physical term point-implicitly (Melson–Sanetrik–Atkins):
    Δτ_eff = Δτ/(1 + c₀α_kΔτ/Δt).
  - **Time step.** A physical Δt from a fixed value or a CFL number (`UNST_CFL_NUMBER`: global
    min of V/Λ times the CFL, which is set by the smallest cells, so warn about slivers). SU2
    also caps Δτ ≤ (2/3)Δt.
  - **Inner convergence.** By orders of drop or by Cauchy on the functional; maximum inner
    iterations.
  - **Restart.** Store Uⁿ⁻¹.
  - **Startup.** The first step is BDF1.
  - Time-dependent boundary data hooks belong to the unsteady-physics audit.

  Cut cells: unconditionally stable in physical time, so slivers are fine. For slivers V/Δt is
  tiny relative to Λ, so they remain quasi-steady (acceptable). Integrated residual: the V term
  appears in the numerator only.

  Tests: temporal order 1 and 2 on the convected isentropic vortex (MMS in time); conservation;
  a steady limit identical to the steady solver.
- **SU2 reference:** `SU2_CFD/include/solvers/CFVMFlowSolverBase.inl`
  (`SetResidual_DualTime`, `PushSolutionBackInTime`); `CFVMFlowSolverBase.hpp`
  (`SetTime_Step_impl`, dual-time Δτ cap); `CNewtonIntegration::Preconditioner` (the
  `dt1st`/`dt2nd` diagonal); `Common/include/option_structure.hpp` (`TIME_MARCHING`);
  `config_template.cfg` (`TIME_MARCHING`, `TIME_STEP`, `UNST_CFL_NUMBER`, `INNER_ITER`,
  `TIME_ITER`, `MAX_TIME`).
- **Chex integration points:**
  - new `src/solvers/time/Chex_EulerDualTime.{H,cpp}` owning the time levels;
  - the integrated source in `EulerMultigrid::solve` (`integrated_source` already exists);
  - `EulerPseudoTime::update_time_scales` (point-implicit physical term);
  - `EulerNewton` (diagonal shift);
  - `EulerPrecondition` (diagonal);
  - `BlockIlu0` (already supports a diagonal shift "dual-time V/Δτ term");
  - checkpoint format (`docs/dev/euler-solver/checkpoint.md`);
  - adaptation and solution transfer of two time levels (another audit).
  
  The GPU is unaffected (element-wise terms).

<a id="NUM-024"></a>

### NUM-024 · Explicit time-accurate Runge–Kutta with small-cut-cell stabilisation
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-046](03-boundary-conditions-unsteady-motion.md#BND-046), [BND-047](03-boundary-conditions-unsteady-motion.md#BND-047). Master-backlog rating **P2 / L**. Needs state redistribution (SRD) for slivers.
- **What to implement:**
  - Global-Δt explicit SSP-RK2/SSP-RK3 (Shu–Osher) and classical RK4 (SU2
    `CLASSICAL_RK4_EXPLICIT`) with full storage, as `euler.time.scheme = ssp_rk3 | rk4`.
  - Because cut-cell slivers would force Δt → 0, add state redistribution (SRD, Berger &
    Giuliani 2021; weighted SRD) or flux redistribution as a post-stage operator.
    - For each small cell (volume fraction < 1/2), form a merging neighbourhood and replace
      cell values by a conservative, linearity-preserving average.
    - Chex's exact cut geometry, centroids and moments make the neighbourhood weights and the
      linear correction straightforward.
    - The Δt is then based on full cells only.
  - Options for the SRD threshold and weights.
  - Tests: conservation to round-off; second-order accuracy on a moving vortex past a cut
    cylinder; stability at CFL 0.9 of the full cell with 1e-6 slivers.
- **SU2 reference:** `SU2_CFD/src/solvers/CEulerSolver.cpp` (`ClassicalRK4_Iteration`,
  `Explicit_Iteration<CLASSICAL_RK4_EXPLICIT>`); `config_template.cfg` (`TIME_DISCRE_FLOW`). SU2
  has no small-cell stabilisation (body-fitted meshes).
- **Chex integration points:** `src/solvers/time/Chex_RungeKutta.cpp` (the low-storage form is
  pseudo-time only; add a separate full-storage time-accurate path); a new `Chex_StateRedistribution`
  in `src/solvers/time/` using `MeshGeometry` moments; ghost fills between stages; GPU-friendly
  (neighbourhood tables built once per mesh as a ragged table).

<a id="NUM-025"></a>

### NUM-025 · Time-accurate local time stepping by refinement level (subcycling)
- **Priority:** P3
- **Difficulty:** XL
- **Depends on:** Explicit time-accurate Runge–Kutta with small-cut-cell stabilisation
- **Depends on (IDs):** [NUM-024](#NUM-024)
- **What to implement:** Berger–Oliger-style subcycling by octree level, or multirate
  (ADER-style) local time stepping with flux registers at coarse–fine interfaces. Faces between
  levels accumulate time-integrated fluxes so conservation is exact. This is a natural fit for
  octrees and gives large savings for deep refinement. SU2 has it only for FEM-DG
  (`LEVELS_TIME_ACCURATE_LTS`).
- **SU2 reference:** `config_template.cfg` (`LEVELS_TIME_ACCURATE_LTS`, `TIME_DISCRE_FEM_FLOW =
  ADER_DG`); `SU2_CFD/src/solvers/CFEM_DG_EulerSolver.cpp`.
- **Chex integration points:** the execution plan (face groups per level pair); a flux-register
  field; MPI scheduling per level. Large redesign of the time loop.

<a id="NUM-026"></a>

### NUM-026 · Harmonic balance for time-periodic flows
- **Priority:** P3
- **Difficulty:** XL
- **Depends on:** Dual time stepping (BDF1 and BDF2) for time-accurate flow
- **Depends on (IDs):** [NUM-023](#NUM-023)
- **Duplicate of:** [BND-051](03-boundary-conditions-unsteady-motion.md#BND-051) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** N = 2K + 1 time instances solved simultaneously as coupled steady
  problems, with spectral source S_i = V Σ_j D_ij U_j (the Fourier differentiation matrix for
  period T). Each instance has its own residual and FAS. The HB source is lagged or treated
  implicitly. SU2's `HB_PRECONDITION` adds a block-diagonal preconditioner. Pseudo-time
  stability needs Δτ ≤ CFL·V/(Λ + V·ω_max).

  Only meaningful with moving or periodic boundary conditions (another audit), but the solver
  side is numerics. Tests: an oscillating-pressure far-field case compared with dual time.
- **SU2 reference:** `SU2_CFD/src/drivers/CDriver.cpp` (`CHBDriver::SetHarmonicBalance`,
  `StabilizeHarmonicBalance`, `ComputeHBOperator`); `config_template.cfg` (`TIME_INSTANCES`,
  `HB_PERIOD`, `HB_PRECONDITION`).
- **Chex integration points:** an instance dimension on `RegionField` (component count N·(d+2))
  or N solvers; an MG and Newton coupling term.

<a id="NUM-027"></a>

### NUM-027 · Higher-order implicit time integration (ESDIRK, BDF variable step)
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Dual time stepping (BDF1 and BDF2) for time-accurate flow
- **Depends on (IDs):** [NUM-023](#NUM-023)
- **What to implement:** ESDIRK3/4 (Kennedy–Carpenter), with each stage solved by the dual-time
  machinery; variable-step BDF2 coefficients; embedded error estimators for adaptive Δt. Not in
  SU2 FV. Tests: temporal order 3 and 4 on the vortex.
- **SU2 reference:** none (SU2 only has BDF1 and BDF2).
- **Chex integration points:** `Chex_EulerDualTime` stage loop.

### E. CFL control and relaxation

<a id="NUM-028"></a>

### NUM-028 · Per-cell CFL adaptation and local under-relaxation for implicit solves
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Replace or augment Chex's global step length α and global CFL in
  `EulerNewton` and the implicit RK stages with SU2's local scheme:
  - **Local under-relaxation.** After the linear solve, per region,
    ω_i = min(1, r_max/max(|Δρ|/ρ, |Δ(ρe)|/(ρe))), with ρe from the new and old momentum
    (`MAX_UPDATE_FLOW`, default 0.2), and ω < 1e-10 set to 0.
  - **Local CFL.** CFL_i ← CFL_i·f with f = f_down if ω_i < 0.1 or global "reduce", f = 1 if
    0.1 ≤ ω_i < 1 or the linear solve was not converged, else f_up; clamp to
    [CFL_min, CFL_max]; reset all to CFL_min on a large residual increase.
  - **Combination with the line search.** Keep Armijo on the locally relaxed update
    U + αΩΔU as an option (`euler.newton.relaxation = global | local | local_then_armijo`).
  
  This decouples slivers and boundary cells from the bulk, so one cell no longer throttles the
  update. D_k becomes diag(Λ_i/CFL_i). Determinism: purely local, plus one global reduce for
  the flags.

  Tests: the NACA 0012 and ellipsoid Newton solves converge in fewer steps; no regression in
  final residual; a sliver-heavy mesh (the 815k ellipsoid) no longer stalls at a small α.
- **SU2 reference:** `SU2_CFD/src/solvers/CEulerSolver.cpp` (`ComputeUnderRelaxationFactor`);
  `SU2_CFD/src/solvers/CSolver.cpp` (`AdaptCFLNumber`); `CFVMFlowSolverBase.inl`
  (`CompleteImplicitIteration`); `config_template.cfg` (`CFL_ADAPT`, `CFL_ADAPT_PARAM`,
  `MAX_UPDATE_FLOW`).
- **Chex integration points:** `src/solvers/time/Chex_EulerNewton.cpp` (`admissible_step`, the
  CFL law, the shift); `Chex_EulerPseudoTime.cpp` (`m_courant` scalar → region field);
  `EulerImplicitStep`. The FAS coarse levels need per-level CFL fields (restrict as a min or a
  volume mean). Adjoint: the frozen CFL field must be reproduced if the adjoint reuses the
  pseudo-time operator.

<a id="NUM-029"></a>

### NUM-029 · Linear-convergence-aware and oscillation-aware CFL controller
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Extend Chex's SER and tanh laws with SU2's extra signals:
  - grow the CFL only if the linear solve met its tolerance (linRes < linTol), and shrink it if
    linRes > 1.2·linTol;
  - reset to CFL_min if linRes > 0.99 (the linear solve made no progress);
  - detect nonlinear flip-flop: keep the last N values of Δlog₁₀‖R‖, and if the sign changes
    exceed N/4 with a total change > −0.5, reduce; if the total change exceeds +2 orders, reset.
  
  Options `euler.newton.courant.{linear_gate, oscillation_window}`. Works with the global CFL
  now and the per-cell CFL later. Tests: a case with forced limiter chatter shows a CFL
  reduction rather than a stall.
- **SU2 reference:** `SU2_CFD/src/solvers/CSolver.cpp` (`AdaptCFLNumber`: `reduceCFL`,
  `resetCFL`, `canIncrease`, `NonLinRes_Series`).
- **Chex integration points:** `Chex_EulerNewton.cpp` (Courant update step 7), using the
  `KrylovReport` relative reduction already returned; the implicit-stage tanh ramp in
  `EulerPseudoTime::set_outer_cycle`.

<a id="NUM-030"></a>

### NUM-030 · Newton–Krylov operator relaxation (blended first/second-order JVP)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Continuous order ramp (first-to-second-order blend)
- **Depends on (IDs):** [NUM-016](#NUM-016)
- **What to implement:** SU2's `nkRelaxation`: the FD JVP is taken on a residual whose MUSCL
  increment is scaled by ω_NK ∈ [0.05, 1], with a separate reference residual R_ω(U). It is
  adapted automatically: ω ← 0.9ω if the linear solve misses its tolerance, else
  ω ← min(1, max(1.05ω, 0.05)). This gives a defect-correction-like, better-conditioned operator
  early on and true Newton later. In Chex, implement it as `jvp.kind = finite_difference` on the
  blended operator (needs the order ramp ω), or as an exact JVP with ω applied to the
  reconstruction deviation. Tests: same converged answer (the RHS is always the full-order
  residual); fewer rejected steps from free stream.
- **SU2 reference:** `SU2_CFD/src/integration/CNewtonIntegration.cpp` (`MultiGrid_Iteration`:
  `nkRelaxation`, `autoRelaxation`, `LinSysResRelax`); `config_template.cfg`
  (`NEWTON_KRYLOV_DPARAM` fifth entry).
- **Chex integration points:** `Chex_EulerNewton.cpp` (`FiniteDifferenceJacobian`,
  `ExactJacobian`); `EulerResidual` (the ramp parameter).

<a id="NUM-031"></a>

### NUM-031 · Approximate-Newton startup with the assembled preconditioner
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Native block ILU(k) preconditioner for flow Newton and implicit stages
- **Depends on (IDs):** [NUM-037](#NUM-037)
- **What to implement:** SU2's NK startup runs N iterations in which the update is only the
  preconditioner solve on J1 (backward Euler with the approximate Jacobian, no matrix-free
  products), until the residual drops by a given number of orders (`NEWTON_KRYLOV_IPARAM[0]`,
  `DPARAM[0]`). Chex starts with FAS instead. Adding `euler.newton.startup = "approximate"` gives
  an option when multigrid is unavailable (strand or overset coupled meshes, or a single level).
  Then reset the CFL to its initial value at the end of startup (as SU2 does).
- **SU2 reference:** `CNewtonIntegration.cpp` (`startupPeriod`, `Preconditioner_impl`,
  `endStartup`).
- **Chex integration points:** the `NewtonStartup` enum in `Chex_EulerNewton.H`.

### F. Linear solvers

<a id="NUM-032"></a>

### NUM-032 · BiCGStab and CG in the shared linear-algebra layer
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Move the heat solver's BiCGStab and CG into `src/solvers/linalg`, as
  `RegionBicgstab` and `RegionCg` with the `RegionLinearOperator` and `RegionPreconditioner`
  interfaces, a `KrylovReport` and status codes, and batched reductions (two per iteration for
  BiCGStab with fused dots).
  - BiCGStab is useful when memory is tight (GPU, large Krylov spaces) and for nonsymmetric
    stage systems with a fixed preconditioner. Note that it is not flexible.
  - SU2 allows inner BCGSTAB only with flexible outer solvers.
  - Options `linear.solver = gmres | fgmres | bicgstab`.
  
  Tests: the same systems as `RegionGmres`; float builds (BiCGStab is sensitive to breakdown,
  so add a restart on ρ ≈ 0).
- **SU2 reference:** `Common/src/linear_algebra/CSysSolve.cpp` (`BCGSTAB_LinSolver`,
  `CG_LinSolver`).
- **Chex integration points:** `src/solvers/linalg/Chex_Krylov.{H,cpp}`;
  `src/solvers/heat/Chex_HeatSolver.H` (reuse); Newton, implicit-stage and adjoint config
  parsing.

<a id="NUM-033"></a>

### NUM-033 · Krylov subspace recycling (FGCRO-DR) across Newton steps and adjoint solves
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [ADJ-044](04-adjoint-design-adaptation.md#ADJ-044). Master-backlog rating **P2 / M**.
- **What to implement:** Flexible GCRO-DR (Carvalho, Parks): at the end of each restart cycle,
  extract k harmonic Ritz vectors (the smallest-magnitude eigenpairs of the small
  generalised problem). Keep U_k and C_k = AU_k (orthonormal), project each new right-hand side
  onto C_k, and run FGMRES in the complement.
  - Reuse U_k across Newton steps (the operator changes slowly) and across dual-time steps.
  - Recompute C_k = AU_k when the operator changes (one block of k products).
  - The k×k eigenproblem runs on the host (LAPACK or Eigen-like; Chex has a Jacobi SVD already).
  - Options `linear.recycle = k` (SU2 `LINEAR_SOLVER_RESTART_DEFLATION`, default 4).
  
  This helps most with stiff, slowly converging adjoint and Newton systems. Tests: a sequence
  of related systems shows a reduced iteration count; identical results with k = 0.
- **SU2 reference:** `Common/src/linear_algebra/CSysSolve.cpp` (`FGCRODR_LinSolverImpl`,
  `FGCRODR_LinSolver`, `FgcrodrMode`); `CNewtonIntegration.cpp` (`useDeflation`);
  `config_template.cfg` (`LINEAR_SOLVER = FGCRODR`, `LINEAR_SOLVER_RESTART_FREQUENCY`,
  `LINEAR_SOLVER_RESTART_DEFLATION`).
- **Chex integration points:** `Chex_Krylov.cpp` (`RegionGmres` workspace: add U_k and C_k
  fields); `EulerNewton`; `EulerAdjoint` (the adjoint audit may claim it, so coordinate). GPU:
  block orthogonalisation is k dot products, batched into one reduction.

<a id="NUM-034"></a>

### NUM-034 · Nested inner-solver preconditioning
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Native block ILU(k) preconditioner for flow Newton and implicit stages
- **Depends on (IDs):** [NUM-037](#NUM-037)
- **What to implement:** Use an inner, loosely converged Krylov solve on the assembled
  D + J1 (inner GMRES or BiCGStab with ILU, LU-SGS or block Jacobi, to a tolerance of around 0.1
  or a few iterations) as the preconditioner of the outer matrix-free FGMRES. This is SU2's NK
  design (`NEWTON_KRYLOV_IPARAM[1]`, `DPARAM[1]`, `LINEAR_SOLVER_INNER`). Chex already uses a
  flexible outer solver, so it is a `RegionPreconditioner` wrapping a `RegionGmres` plus
  operator. Options `linear.preconditioner = inner_gmres`, `linear.inner.{iterations, tolerance,
  preconditioner}`. Tests: Newton iteration counts drop compared with plain block Jacobi; HYPRE
  is not needed.
- **SU2 reference:** `CNewtonIntegration.cpp` (`Preconditioner`, `Preconditioner_impl`,
  `precondIters`, `precondTol`); `CSysSolve.cpp` (`SetupInnerSolver`).
- **Chex integration points:** `Chex_EulerNewton.cpp` (`NewtonPreconditionerKind`);
  `Chex_Krylov.H`. Two GMRES workspaces, so watch the memory on the GPU.

<a id="NUM-035"></a>

### NUM-035 · Stationary smoother mode for linear solves
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Multicolour block symmetric Gauss–Seidel (LU-SGS) preconditioner and smoother
- **Depends on (IDs):** [NUM-038](#NUM-038)
- **What to implement:** SU2's `LINEAR_SOLVER = SMOOTHER`: x ← x + ω M⁻¹(b − Ax) for a fixed
  number of sweeps, with any preconditioner M as the smoother and a relaxation factor
  (`LINEAR_SOLVER_SMOOTHER_RELAXATION`). Chex has Jacobi sweeps for stages only. Generalise it
  to a `RegionStationary` solver usable by Newton, the stages and the adjoint.
- **SU2 reference:** `CSysSolve.cpp` (`Smoother_LinSolver`).
- **Chex integration points:** `Chex_Krylov.{H,cpp}`; `EulerPrecondition` (unify the Jacobi
  sweeps).

<a id="NUM-036"></a>

### NUM-036 · Communication-avoiding and pipelined GMRES
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Beyond SU2.
  - Pipelined GMRES (Ghysels): overlap the single global reduction with the next operator and
    preconditioner application.
  - Or s-step GMRES with a Newton basis and block CGS.
  
  Chex already does one reduction per Arnoldi column. Pipelining hides even that at large rank
  counts. Keep the existing breakdown detection. Tests: identical convergence (to rounding) at
  small s; strong-scaling benchmark.
- **SU2 reference:** none.
- **Chex integration points:** `Chex_Krylov.cpp`; MPI non-blocking allreduce in the field layer.

### G. Preconditioners

<a id="NUM-037"></a>

### NUM-037 · Native block ILU(k) preconditioner for flow Newton and implicit stages
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Today ILU for the flow is available only through HYPRE (which requires
  MPI, and whose GPU path is not wired), while a native `BlockIlu0` already exists for the
  adjoint's `DistributedBlockMatrix`. Provide `BlockIlu<B>` on `BlockRegionMatrix<B>`:
  - block ILU(0), and ILU(k) by symbolic level-of-fill on the region graph;
  - natural, RCM or multi-seed RCM ordering;
  - rank-local factorisation (block Jacobi across ranks; optional overlap);
  - solves by dependency levels on the GPU (reuse the Kokkos-graph level scheduler) and
    sequentially on the host;
  - refactorisation each Newton step and lagged factorisation every N steps (as HYPRE's
    `setup_interval`).
  
  SU2's threading lesson: block decomposition (each thread factors its own block) changes
  results with the thread count, while level scheduling keeps them fixed. Chex should use level
  scheduling for determinism.

  Options: `linear.preconditioner = "ilu"`, `linear.ilu.{fill, ordering}`. Also wire it as the
  implicit-stage preconditioner (`ImplicitSolverKind::GMRES` with an ILU right preconditioner).

  Tests: same iterations at 1 and N threads; Newton on the ellipsoid without HYPRE; float
  storage variant.
- **SU2 reference:** `Common/src/linear_algebra/CSysMatrix.cpp` (`BuildILUPreconditioner`,
  `ComputeILUPreconditioner`); `CSysMatrixGPU.cu` (`IluFactorColorKernel`, `IluForwardKernel`,
  `IluBackwardKernel`); `Common/include/linear_algebra/CPreconditioner.hpp`
  (`CILUPreconditioner`); `config_template.cfg` (`LINEAR_SOLVER_ILU_FILL_IN`,
  `LINEAR_SOLVER_ILU_LEVEL_SCHEDULING`, `RCM_NUM_SEEDS`).
- **Chex integration points:** `src/solvers/linalg/Chex_BlockMatrix.{H,cpp}`;
  `Chex_DistributedBlockMatrix.{H,cpp}` (factor out `BlockIlu0` to share it);
  `Chex_EulerNewton.cpp` (`NewtonPreconditionerKind`); `Chex_EulerPrecondition.cpp`.
  Block-scale the matrix by diag⁻¹ as the HYPRE path does.

<a id="NUM-038"></a>

### NUM-038 · Multicolour block symmetric Gauss–Seidel (LU-SGS) preconditioner and smoother
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Block SGS on D + J1: a forward sweep (D + L)y = b, then a backward
  sweep (D + U)x = Dy. Ordering by graph colouring, so it is deterministic and parallel:
  - red-black (2^d colours) for uncut uniform regions using the lattice parity;
  - greedy or smallest-last colouring for cut and 2:1 regions (reuse `StrandLineStructure`'s
    colouring code).
  
  Uses:
  - as a Krylov preconditioner (SU2 `LU_SGS`);
  - as the implicit-stage solver in place of block Jacobi
    (`ImplicitSolverKind::SymmetricGaussSeidel`), the Swanson–Turkel–Rossow RK/implicit
    smoother. SGS sweeps damp much better than Jacobi and allow a lower ε (a higher effective
    CFL);
  - as a FAS smoother on coarse levels.
  
  Matrix-free variant: Jameson–Yoon LU-SGS with the Rusanov-type off-diagonals (no assembled
  matrix), (D ± ½(A ± ρI)) splits, which needs only the cell spectral radius. That suits the
  GPU and memory.

  Tests: iteration counts against Jacobi; result independent of thread count; stage stability
  at ε = 0.1.
- **SU2 reference:** `CSysMatrix.cpp` (`BuildLU_SGSPreconditioner`,
  `ComputeLU_SGSPreconditionerForward` and `Backward`); `CSysMatrixGPU.cu`
  (`LU_SGS_ForwardKernel`, `LU_SGS_BackwardKernel`, level scheduling); `CPreconditioner.hpp`
  (`CLU_SGSPreconditioner`); `config_template.cfg` (`LINEAR_SOLVER_PREC = LU_SGS`,
  `LINEAR_SOLVER_PREC_THREADS`).
- **Chex integration points:** `Chex_BlockMatrix.H` (colour sets as `EntitySubset`s);
  `Chex_EulerPrecondition.{H,cpp}`; `EulerMultigrid` stage V-cycle smoother;
  `src/solvers/strand/Chex_StrandLineStructure.cpp` (reuse the colouring).

<a id="NUM-039"></a>

### NUM-039 · Device-side ILU factorisation and multi-seed RCM ordering
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Native block ILU(k) preconditioner for flow Newton and implicit stages
- **Depends on (IDs):** [NUM-037](#NUM-037)
- **What to implement:** `BlockIlu0` factorises on the host, which costs a transfer and is
  serial. Port SU2's GPU approach:
  - an iterative (Chow–Patel) ILU computed by a few coloured Gauss–Seidel sweeps over the
    nonzeros on the device, warm-started from the previous factorisation (the matrix changes
    little between Newton steps; SU2 `LINEAR_SOLVER_ILU_GPU_SWEEPS`);
  - triangular solves by levels;
  - multi-seed RCM (BFS from k farthest-point seeds) to cut the level count, and so the kernel
    launches (`RCM_NUM_SEEDS`).
  
  Not bitwise equal to the exact ILU. Gate it behind an option.
- **SU2 reference:** `Common/src/linear_algebra/CSysMatrixGPU.cu` (`IluFactorColorKernel`,
  `BuildILUPreconditionerGPU`, `ComputeILUPreconditionerGPU`); `config_template.cfg`
  (`LINEAR_SOLVER_ILU_GPU_SWEEPS`, `RCM_NUM_SEEDS`).
- **Chex integration points:** `Chex_DistributedBlockMatrix.cpp` (`BlockIlu0`) and the new flow
  ILU; the Kokkos-graph level submission already exists.

<a id="NUM-040"></a>

### NUM-040 · Mixed-precision preconditioner and matrix storage
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Native block ILU(k) preconditioner for flow Newton and implicit stages
- **Depends on (IDs):** [NUM-037](#NUM-037)
- **Consolidated:** this is the canonical item for an overlap; also covered by [MSH-071](05-meshing-parallel-io-infrastructure.md#MSH-071). Master-backlog rating **P2 / M**.
- **What to implement:** Store D + J1, its ILU or SGS factors, and block-Jacobi inverses in
  `float` while the residual, Newton update and Krylov basis stay in `double`. This is SU2's
  `su2mixedfloat` (a float `CSysMatrix` used only for preconditioning). It halves the
  preconditioner bandwidth. `DistributedBlockMatrix<B, float>` already proves the pattern in
  Chex.
  - Make `BlockRegionMatrix<B, V>` templated on storage.
  - Convert vectors at the preconditioner boundary (fused into the apply kernel).
  - Optionally run the inner Krylov solve in float (with "Nested inner-solver preconditioning").
  - Option `linear.preconditioner_precision = float | double`.
  
  Tests: Newton converges to the same 1e-12 residual; preconditioner apply time halves on the
  GPU.
- **SU2 reference:** `Common/include/code_config.hpp` (`su2mixedfloat`);
  `Common/include/linear_algebra/CSysSolve.hpp` (`HandleTemporariesIn` and `Out`, `Solve` with
  mixed types); `CNewtonIntegration.cpp` (`MixedScalar`).
- **Chex integration points:** `Chex_BlockMatrix.{H,cpp}`; `BlockJacobiPreconditioner`;
  `HypreBlockPreconditioner` (HYPRE is double, so this is the native path only).

<a id="NUM-041"></a>

### NUM-041 · Quantised (int8) off-diagonal block storage
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Mixed-precision preconditioner and matrix storage; Multicolour block symmetric
- **Depends on (IDs):** [NUM-040](#NUM-040)
  Gauss–Seidel (LU-SGS) preconditioner and smoother
- **What to implement:** SU2's `Q_LU_SGS` and `Q_JACOBI`: off-diagonal blocks are stored as int8
  values with a per-row biased binary exponent (encoding on the fly during assembly), while
  diagonal blocks stay full precision. This makes the matrix about 3× smaller than mixed
  precision. It needs good non-dimensionalisation (Chex is dimensional, so scale rows by the
  diagonal first; the block-scaled matrix diag⁻¹M has entries of order one). It is a
  bandwidth win for SGS sweeps on the GPU. Tests: SGS iteration counts within 10% of float.
- **SU2 reference:** `Common/include/linear_algebra/CSysMatrix.hpp` (`EncodeQuantRow`, the
  quantised block accessor, `quantized_mode`); `CSysMatrixGPU.cu`
  (`QuantizedBlockLDU_SpMV_kernel`, `QuantizeDiagonalBlocksKernel`); `config_template.cfg`
  (`LINEAR_SOLVER_PREC = Q_LU_SGS`).
- **Chex integration points:** `Chex_BlockMatrix.H`. Only for preconditioning, never for the
  operator.

<a id="NUM-042"></a>

### NUM-042 · Line-implicit (linelet) preconditioning on the octree
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Native block ILU(k) preconditioner for flow Newton and implicit stages
- **Depends on (IDs):** [NUM-037](#NUM-037)
- **What to implement:** SU2 builds lines of strongly coupled points from walls (following
  stretched elements) and solves block-tridiagonal systems along them (Thomas algorithm), with
  Jacobi elsewhere. For the inviscid octree this is low value: cells are isotropic, and
  anisotropic leaves are rare. It becomes important with viscous anisotropic refinement or
  thin cut-cell layers. Chex already has line-implicit smoothing on **strand** meshes
  (`StrandLineStructure`), so generalise it: build lines across anisotropically refined leaves
  (by the leaf aspect ratio from `CellKey` levels) and through wall-adjacent cut cells, then
  reuse the strand line solver.
- **SU2 reference:** `Common/src/geometry/CGeometry.cpp` (`CGeometry::GetLineletInfo`, linelet construction); `Common/src/linear_algebra/CSysMatrix.cpp` (`BuildLineletPreconditioner`,
  `ComputeLineletPreconditioner`); `CPreconditioner.hpp` (`CLineletPreconditioner`).
- **Chex integration points:** `src/solvers/strand/Chex_StrandLineStructure.{H,cpp}` (generalise
  it); `Chex_BlockMatrix.H`; the viscous roadmap (another audit).

<a id="NUM-043"></a>

### NUM-043 · Sparse direct solve for small problems and the coarsest multigrid level
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** SU2 wraps PaStiX as a preconditioner (an exact LU on the assembled
  Jacobian, refactorised periodically). For Chex:
  1. a direct block-sparse LU (SuperLU_DIST, MUMPS or PaStiX, optional third-party libraries)
     for 2-D verification cases and for Newton on small meshes;
  2. an exact solve on the telescoped single-rank coarsest level of the linear stage V-cycle
     and the adjoint MG, instead of N smoothing sweeps.
  
  Options `linear.preconditioner = "direct"`, `multigrid.coarse_solver = "direct"`.
- **SU2 reference:** `Common/src/linear_algebra/CPastixWrapper.cpp`; `CSysMatrix.cpp`
  (`BuildPastixPreconditioner`, `ComputePastixPreconditioner`); `CPreconditioner.hpp`
  (`CPastixPreconditioner`).
- **Chex integration points:** `src/solvers/linalg/` (a new wrapper behind
  `CHEX_ENABLE_<LIB>`); `EulerMultigrid::StageVcycle`; `AdjointMultigrid`. Host only.

### H. Multigrid

<a id="NUM-044"></a>

### NUM-044 · Implicit smoothing of prolongated corrections
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** After prolongation, smooth the correction e on the fine level with a few
  Jacobi sweeps of the implicit Laplacian smoother
  e_i ← (e_i⁰ + ε Σ_j e_j)/(1 + ε n_i) (SU2 `MG_CORRECTION_SMOOTH`, `MG_SMOOTH_COEFF = 1.25`),
  keeping boundary values unsmoothed. Chex already uses linear prolongation, but on coarse cut
  agglomerates (where geometry is lost) and across telescoped levels the correction can be rough.
  Weight the neighbours by face area to handle 2:1 and cut faces. Per-level sweep counts. Tests:
  the cycle convergence factor on cut-cell cases with and without smoothing; no effect on the
  fixed point.
- **SU2 reference:** `SU2_CFD/src/integration/CMultiGridIntegration.cpp`
  (`SmoothProlongated_Correction`); `config_template.cfg` (`MG_CORRECTION_SMOOTH`,
  `MG_SMOOTH_COEFF`).
- **Chex integration points:** `EulerMultigrid::prolong_correction`
  (`Chex_EulerMultigrid.cpp`); `LevelTransfer`. Ghost fills between sweeps.

<a id="NUM-045"></a>

### NUM-045 · Multigrid smoothing early exit and per-level Courant scaling
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:**
  1. Early exit (SU2 `MG_SMOOTH_EARLY_EXIT`, `MG_SMOOTH_RES_THRESHOLD`,
     `MG_SMOOTH_STAGNATION_TOL`): stop pre- and post-smoothing on a level when its defect RMS
     falls below a threshold times its initial value, or stagnates. This mainly helps
     coarse-level work in W-cycles. It needs one reduction per sweep, which the defect norm
     already costs on the history.
  2. Per-level Courant factor (`MG_CFL_SCALING`), on top of Chex's stage-count rescaling.
  
  Options in `[euler.multigrid]`. Tests: equal or better work-to-convergence.
- **SU2 reference:** `CMultiGridIntegration.cpp` (`prePostEarlyExit`, `PreSmoothing`,
  `PostSmoothing`, `SetCoarseGridCFL`); `config_template.cfg`.
- **Chex integration points:** `EulerMultigrid::descend`; `EulerPseudoTime::smooth`.

<a id="NUM-046"></a>

### NUM-046 · Full-multigrid promotion on convergence or stagnation
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Chex's FMG startup runs `fmg_cycles` per level, with `fmg_tolerance`.
  Add SU2's two promotion criteria:
  - the active level's residual dropped by X orders since it became active
    (`MG_STARTUP_CONVERGENCE`);
  - the ratio of successive residuals exceeded s for N consecutive cycles (stagnation:
    `MG_STARTUP_STAGNATION`, `MG_STARTUP_STAGNATION_ITER`).
  
  Also ramp the CFL over the startup iterations on each level (SU2 ramps every level, the finest
  included, over `MG_STARTUP_ITER`).
- **SU2 reference:** `CMultiGridIntegration.cpp` (`MonitorFullMG_Startup`); `config_template.cfg`
  (`MG_STARTUP_*`).
- **Chex integration points:** `EulerMultigrid::full_multigrid_start`.

<a id="NUM-047"></a>

### NUM-047 · Directional (semi-) and line agglomeration for anisotropic leaves
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** none
- **What to implement:** Chex's `CellKey` carries a refinement level per axis, so anisotropic
  leaves exist. Sibling agglomeration then coarsens isotropically. For strongly anisotropic
  regions, coarsening only along the fine direction (semi-coarsening) restores the h-ellipticity
  of the coarse problem. SU2's `MG_IMPLICIT_LINES` paves the coarse grid with advancing fronts
  along stretched lines. Implement a per-parent choice that merges only the siblings along the
  axis of finest spacing, with exact geometry sums as now. This matters for the viscous future.
- **SU2 reference:** `Common/src/geometry/CMultiGridGeometry.cpp` (agglomeration with the
  implicit-lines option); `CMultiGridQueue.cpp`; `config_template.cfg` (`MG_IMPLICIT_LINES`,
  `MG_MIN_MESHSIZE`).
- **Chex integration points:** `src/solvers/multigrid/Chex_MeshHierarchy.cpp` (`build`); snap
  logic in the distribution map (a semi-coarsened parent has fewer children).

<a id="NUM-048"></a>

### NUM-048 · Adaptive restriction and prolongation damping (fallback only)
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** SU2 scales the restricted residual and the prolongated correction by
  damping factors (default 0.5 each), adapted by an EMA of the cross-cycle residual ratio
  (×0.92 if the ratio is ≥ 1.05, ×1.02 if it is < 0.95, clamped to [0.1, 0.9]). Chex's FAS is
  consistent without damping, but a correction relaxation ω_c (U_h += ω_c P e) with the same
  adaptive law is a cheap safety valve for difficult cut-cell coarse levels, alongside the
  existing `reject_unphysical_corrections`. Default off.
- **SU2 reference:** `CMultiGridIntegration.cpp` (`applyGlobalTrend`, `adaptDampingFactors`);
  `config_template.cfg` (`MG_DAMP_RESTRICTION`, `MG_DAMP_PROLONGATION`).
- **Chex integration points:** `EulerMultigrid::prolong_correction`.

### I. Convergence monitoring

<a id="NUM-049"></a>

### NUM-049 · Cauchy convergence criteria on functionals
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [OUT-008](06-outputs-postprocessing-workflows.md#OUT-008) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Stop the steady (or inner dual-time) solve when chosen functionals (CL,
  CD, CM, or any `EulerFunctional`) have converged:
  - keep the last N values of |f_k − f_{k−1}|/|f_k|, and stop when their mean is below ε
    (`CONV_CAUCHY_ELEMS`, `CONV_CAUCHY_EPS`), after a start iteration (`CONV_STARTITER`);
  - combine with the residual criterion, with OR or AND semantics;
  - for unsteady cases, use a windowed time-averaged Cauchy (`CONV_WINDOW_*`), reusing
    `WindowedMean`;
  - report which criterion fired.
  
  Options `[euler.convergence] fields = ["cd", "cl"], cauchy_elements, cauchy_epsilon,
  start_cycle, residual_orders`. Tests: synthetic histories; it fires on a converging ellipsoid
  run.
- **SU2 reference:** `SU2_CFD/src/output/COutput.cpp` (`ConvergenceMonitoring`, `MonitorTimeConvergence`, `cauchySerie`,
  `WndCauchy_Serie`); `config_template.cfg` (`CONV_FIELD`, `CONV_RESIDUAL_MINVAL`,
  `CONV_STARTITER`, `CONV_CAUCHY_ELEMS`, `CONV_CAUCHY_EPS`, `CONV_WINDOW_*`).
- **Chex integration points:** `src/solvers/time/Chex_EulerSolveSession.{H,cpp}`; the
  `CycleMonitor` callback in `EulerMultigrid`; `EulerNewton::solve`; `EulerFunctional`
  evaluation per cycle (cheap: a surface sum). Must be collective and identical on every rank.

<a id="NUM-050"></a>

### NUM-050 · Per-equation RMS and maximum residual with location
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [OUT-002](06-outputs-postprocessing-workflows.md#OUT-002) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Report, per conserved component, the RMS and the maximum |R_i|/V_i
  (rate form) or |R_i|, with the region's global index and centroid (SU2 tracks `idxMax` per
  variable). Cut-cell debugging depends on knowing *which* cell stalls (usually a sliver). Add
  the same for the linear-solver relative reduction and the CFL range (min, max, mean, once the
  CFL is local). This is a deterministic reduction (max with a tie-break by global index).
- **SU2 reference:** `SU2_CFD/include/solvers/CFVMFlowSolverBase.hpp`
  (`PrepareImplicitIteration_impl`: `ResidualReductions_PerThread`,
  `ResidualReductions_FromAllThreads`); `CSolver::SetResidual_RMS`; the screen output fields
  `RMS_*`, `MAX_*`.
- **Chex integration points:** `EulerResidualReport`; history output (coordinate with the I/O
  audit for the format).

### J. Performance, vectorisation, parallel

<a id="NUM-051"></a>

### NUM-051 · SIMD packet kernels for HLLC and the new fluxes
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Host SIMD packets exist only for Van Leer (`is_van_leer_flux_v`), so the
  **default** HLLC flux always runs scalar kernels on CPU builds. Write HLLC packets with the
  branches turned into selects (the star-state selection by the signs of S_L, S_M and S_R),
  bit-identical to the scalar path as the existing contract requires. Generalise the packet
  infrastructure so a flux's `evaluate` can be instantiated on a `simd<Real>` type (SU2's
  `numerics_simd` template-on-`Double` design), avoiding hand duplication for Roe, AUSM and
  SLAU. Tests: `test_partial_and_full_evaluations_agree` for HLLC; a throughput benchmark.
- **SU2 reference:** `SU2_CFD/include/numerics_simd/CNumericsSIMD.hpp` and `.cpp`;
  `numerics_simd/flow/convection/{upwind,centered,common}.hpp` (flux templates on
  `simd::Array`); `Common/include/parallelization/vectorization.hpp`.
- **Chex integration points:** `src/solvers/euler/Chex_EulerSIMD.H`; `Chex_EulerFlux_K.H`
  (template the arithmetic on a scalar type); `docs/dev/euler-spatial/kernels-and-simd.md`.

<a id="NUM-052"></a>

### NUM-052 · Internal reference scaling for numerical constants
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Chex runs dimensional, so several *numerical* constants carry units or
  scale: the Venkatakrishnan K, the FD step's ‖U‖ scale, tolerances on the absolute residual,
  quantisation, and positivity floors. Introduce reference scales (ρ_∞, a_∞, L_ref) used inside
  the numerics:
  - nondimensional ε for limiters;
  - a per-component scaled norm for the FD step h = √ε(1 + ‖D_ref⁻¹U‖)/‖D_ref⁻¹v‖ (SU2 uses the
    RMS of the solution);
  - scaled residual norms.
  
  The physics is unchanged. Tests: solutions and iteration counts are invariant under a units
  change (SI to scaled).
- **SU2 reference:** `SU2_CFD/src/integration/CNewtonIntegration.cpp` (`ComputeFinDiffStep`);
  `CConfig` non-dimensionalisation (`REF_DIMENSIONALIZATION`, the `GetRefElemLength` use in
  limiters).
- **Chex integration points:** `Chex_EulerConfig.H` (reference scales); `Chex_Limiter_K.H`;
  `Chex_EulerNewton.cpp` (`FiniteDifferenceJacobian`); Krylov norms (optional diagonal scaling).

<a id="NUM-053"></a>

### NUM-053 · Kokkos-portable colouring utilities for Gauss–Seidel-type kernels
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** A shared, deterministic colouring of the region graph:
  - lattice-parity colours for uncut regions;
  - greedy or smallest-last colouring for the remainder;
  - colour classes stored as `EntitySubset<RegionTag>`;
  - a colouring of the face graph for any future scatter kernel.
  
  Needed by SGS, ILU-on-GPU and implicit correction smoothing. SU2's edge-colouring experience
  (`EDGE_COLORING_GROUP_SIZE`, an efficiency threshold of 0.875) suggests grouping colours into
  blocks of contiguous ids for cache locality. Chex's face-store-then-gather residual stays as
  is; it is deterministic and needs no colouring.
- **SU2 reference:** `Common/include/toolboxes/graph_toolbox.hpp` (`colorSparsePattern`);
  `CFVMFlowSolverBase::HybridParallelInitialization`; `config_template.cfg`
  (`EDGE_COLORING_GROUP_SIZE`, `EDGE_COLORING_RELAX_DISC_ADJ`).
- **Chex integration points:** `src/base/` (a ragged-table colouring helper); generalise
  `StrandLineStructure`'s colouring.

---

### Summary of item counts

- A. Fluxes: 9 (Roe; HLLE and hybrid; AUSM+-up; SLAU; low-Mach Roe and correction; Turkel
  preconditioning; SW and MSW; JST family; KEP and entropy-conservative).
- B. Jacobians: 2.
- C. Reconstruction and limiters: 11 (Venkatakrishnan–Wang; Nishikawa; edge van Albada; kappa;
  order ramp; non-physical hysteresis; outlier mitigation; LS weighting; Green–Gauss; symmetry
  mirror rows; geometric limiter modifiers).
- D. Time integration: 5 (dual time; explicit RK with SRD; subcycling LTS; harmonic balance;
  ESDIRK).
- E. CFL and relaxation: 4 (local CFL and under-relaxation; CFL controller; NK relaxation;
  approximate-Newton startup).
- F. Linear solvers: 5 (BiCGStab and CG; FGCRO-DR; nested inner; stationary smoother;
  pipelined GMRES).
- G. Preconditioners: 7 (native ILU; multicolour SGS and LU-SGS; device ILU and RCM; mixed
  precision; int8 quantisation; linelet; direct solve).
- H. Multigrid: 5 (correction smoothing; early exit and level CFL; FMG promotion; semi- and line
  agglomeration; adaptive damping).
- I. Convergence: 2 (Cauchy; per-equation RMS and max with location).
- J. Performance: 3 (HLLC SIMD; reference scaling; colouring utilities).

**Total: 53 roadmap items.**
- **P1 (8):** Roe flux; analytic first-order Jacobians; Venkatakrishnan–Wang; dual time
  stepping; per-cell CFL and under-relaxation; native block ILU; multicolour SGS and LU-SGS;
  Cauchy criteria.
- **P2 (22).**
- **P3 (23).**
