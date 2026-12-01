# Audit: adjoint, sensitivities, shape optimisation, parameterisation, geometric constraints, error estimation and adaptation (SU2 8.6.0 vs Chex)

> Part of the [SU2 → Chex gap audit](README.md). Area code **ADJ**. Item IDs are stable references used by the master backlog.


Scope: what Chex should borrow from SU2 (and, where SU2 has nothing worth borrowing, from Cart3D practice) in the area of
adjoint solvers, design sensitivities, shape parameterisation, geometric constraints, optimisation drivers, and output-error
estimation / mesh adaptation as a workflow.

Sources read: Chex `README.md`, `CONTEXT.md`, `docs/theory/{adjoint,mesh-adaptation,boundary-conditions}.md`,
`docs/dev/adjoint-adaptation/*.md`, `docs/user/adaptation-workflow.md`, `docs/user/configuration/{adjoint,adapt}.md`,
`docs/dev/mesh/refinement.md`, `src/mesh/Chex_CutLinearization.H`, `src/solvers/{adjoint,adaptation}/*`,
`app/chex_adapt.cpp`, `app/chex_gradient.cpp`. SU2 checkout is v8.6.0 "Harrier" (commit 6c0e5c5, 2026-10-30):
`SU2_CFD/src/solvers/CDiscAdj*.cpp`, `CAdj*Solver.cpp`, `CGradientSmoothingSolver.cpp`, `SU2_CFD/src/drivers/CDiscAdj*Driver.cpp`,
`SU2_DEF/src/drivers/CDiscAdjDeformationDriver.cpp`, `Common/src/grid_movement/*`, `Common/include/basic_types/ad_structure.hpp`,
`Common/include/option_structure.hpp` (`ENUM_OBJECTIVE`), `config_template.cfg`, `SU2_PY/SU2/{opt,eval,run}`,
`SU2_PY/*.py`, `TestCases/{optimization_euler,optimization_rans,disc_adj_*,grad_smooth,multiple_ffd,fixed_cl,deformation,Tutorials/design}`.

Important factual correction to the brief: **this SU2 checkout contains no mesh adaptation at all.** There is no
`mesh_adaptation_amg.py`, no pyAMG interface, no `ERROR_ESTIMATE`/`KIND_ADAPT` options and no metric/Hessian computation
in `SU2_CFD` or `Common` (grep for `amg`, `pyamg`, `mesh_adapt`, `Hessian`, `METRIC` finds only an unrelated FFD/data-driven
fluid use and a commented-out `su2run.adaptation(config)` in `SU2_PY/SU2/eval/functions.py:204`). The metric-based AMG
workflow lived on a separate SU2 feature branch (pyAMG/AMG-io, Loseille/INRIA) and the old `SU2_MSH` adaptation was removed
in v7. The comparison below therefore compares Chex against *SU2's historical/branch* metric-based approach in principle,
and states plainly that on current master SU2 has nothing.

---

## 1. Core differences

### 1.1 Overall philosophy

SU2's design capability is built on **operator-overloading algorithmic differentiation (CoDiPack)** applied to the whole
fixed-point iteration of the primal solver. `CDiscAdjSinglezoneDriver::Run` records one primal iteration on a tape
(`SetRecording`, `MainRecording`), then repeatedly seeds the objective (`SetAdjObjFunction`), runs `AD::ComputeAdjoint()`,
and extracts the adjoint (`IterateDiscAdj`, `CDiscAdjSolver::ExtractAdjoint_Solution`), optionally accelerated by
`CQuasiNewtonInvLeastSquares` or, in multizone, by FGCRODR (`CDiscAdjMultizoneDriver::KrylovInnerIters`). Because the tape
covers *everything* in the iteration (turbulence model, limiters, grid metrics, boundary conditions, multizone transfers),
the adjoint is automatically consistent for every physics SU2 has, and **volume-mesh coordinate sensitivities**
fall out (`CDiscAdjSolver::SetSensitivity` reads `geometry->nodes->GetAdjointSolution`). Those are then pulled back through
an adjoint of the elasticity mesh deformation (`CDiscAdjMeshSolver`) to the surface, and projected onto design variables
by recording the surface deformation on a second tape (`CDiscAdjDeformationDriver::SetProjection_AD`, formerly SU2_DOT).
The optimisation loop is a Python project/design cache (`SU2_PY/SU2/opt/project.py`) around SciPy SLSQP
(`SU2_PY/SU2/opt/scipy_tools.py::scipy_slsqp`), calling the C++ executables (CFD, CFD_AD, DEF, DOT, GEO) as subprocesses.

Chex follows **Cart3D**: a **hand-derived discrete adjoint** of the steady second-order Euler residual
(Nemec–Aftosmis–Murman–Pulliam AIAA 2005-0877), formed matrix-free by running the residual in reverse
(`EulerAdjointOperator::apply`), with face Jacobians closed-form for van Leer and stored as float blocks from local
central differences for other fluxes/BCs, a coloured finite-difference assembled `J^T` fallback, GMRES with ILU/HYPRE/dual
multigrid preconditioning, and a dual RK-multigrid built as the transpose of the primal cycle (Giles). Everything is
Kokkos device-resident (the assembled path is host-bound per colour). On top of the adjoint Chex has the full Cart3D
**output-based adaptation** machinery (embedded-mesh adjoint-weighted residual, three adjoint interpolants, corrected
functional and error bar, decreasing-threshold / growth-budget marking, far-field masking, cut-cell weighting,
steering-mesh loose solves, final-mesh extra refinements, `aero.csh` controls) and a streamed embedded residual for
memory. Sensitivities exist but are **verification-scale**: one design direction per run, replicated mesh, central
differences of the residual along an analytic cut-geometry tangent, unlimited reconstruction only.

The short version:

* **Chex is clearly ahead** on output-error estimation and adaptation (SU2 master has none), on dual-solver design
  (transpose-consistent multigrid, GPU matrix-free reverse pass), and on the structural advantage of a cut-cell mesher
  for shape design (no volume mesh deformation, no mesh-adjoint, no negative-volume failures, robust large shape changes).
* **SU2 is far ahead** on everything downstream of `psi`: per-node surface sensitivity fields, a parameterisation library
  (FFD, Hicks–Henne, CST, rotation/translation/scale, surface file), gradient projection, geometric constraint functions,
  objective library, multipoint/multi-objective handling, gradient smoothing, an optimisation driver, AD-based consistency
  for viscous/RANS/unsteady/multiphysics, and verification utilities (finite differences, direct differentiation, tape tests).
* Chex currently **cannot run an optimisation**: there is no design-variable abstraction, no surface sensitivity field,
  no gradient for more than one direction per mesh build, no geometric constraints, and no driver.

### 1.2 Adjoint formulation and solver

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Adjoint type | Discrete via CoDiPack operator-overloading AD of the full iteration (`CDiscAdjSolver`, `CDiscAdjSinglezoneDriver`); continuous adjoint for Euler/NS/RANS (`CAdjEulerSolver`, `CAdjNSSolver`, `CAdjTurbSolver`) legacy | Hand-derived discrete adjoint of the steady Euler residual (`EulerAdjointOperator`, `EulerAdjoint`) | Chex's is exact to round-off for supported schemes and verified by dot-product tests on every solve (`adjoint.verify`). |
| Transpose product | Tape reversal of one fixed-point iteration (includes the primal preconditioner, so it is the adjoint of the *iteration*, converging like the primal) | Matrix-free reverse face pass `J^T psi` (no tape, no Jacobian); coloured-FD assembled `J^T` fallback | Chex solves the true linear adjoint system, decoupled from the primal iteration; SU2 FGMRES/FGCRODR in multizone uses tape-products as operator. |
| GPU | None (CoDiPack is CPU-only; OpenMP via OpDiLib) | Kokkos CUDA/OpenMP matrix-free reverse and forward products | **Chex leads.** AD tapes are memory-bound and do not map to GPUs; hand-derived reverse kernels do. |
| Linear solver | Fixed-point + quasi-Newton (`CQuasiNewtonInvLeastSquares`), `DISCADJ_LIN_SOLVER` FGMRES/BCGSTAB with ILU/Jacobi for inner linear systems; FGCRODR in multizone | Restarted GMRES(128) with block-ILU(0) of first-order `J^T`, HYPRE ILU, or one dual-multigrid cycle; or dual RK multigrid with FMG start and residual-minimisation acceleration | Chex's is closer to a production Newton–Krylov adjoint. SU2's recycling (GCRO-DR) across outer iterations is worth borrowing for multi-RHS/design loops. |
| Multigrid duality | Agglomeration MG for adjoint only implicitly via taped primal iteration | Explicit transpose restriction/prolongation (`DualRestriction`, `transpose`, `transpose_fine`), duality tested (`test_multigrid_duality`) | **Chex leads.** |
| Limiter treatment | `FROZEN_LIMITER_DISC` optional; default differentiates the limiter (Venkatakrishnan is differentiable) | Limiter frozen at converged values (Nemec 2005) | Freezing is only first-order consistent; shape sensitivities in Chex currently forbid limited second order. |
| Turbulence | `FROZEN_VISC_DISC=NO` default: fully differentiated turbulence model; continuous `CAdjTurbSolver` | No viscous/turbulent flow (removed; to be reimplemented) | Hand-derived RANS adjoint is the largest future cost in Chex; frozen-turbulence must be avoided. |
| Unsteady adjoint | Yes: reverse time loop, `UNST_ADJOINT_ITER`, windowed time-averaged objectives (`WINDOW_FUNCTION`, `WINDOW_START_ITER`) | None (steady only). `Chex_WindowedMean.H` exists for adapt reporting only | |
| Multizone / multiphysics adjoint | `CDiscAdjMultizoneDriver` (CHT, FSI, turbomachinery), cross terms (`InitializeCrossTerms`, `UpdateCrossTerm`) | Single-physics Euler only; no heat adjoint; no strand/overset adjoint (`docs/dev/strand/coupled-solvers.md`: "no adjoint") | |
| Consistency verification | `CHECK_TAPE_TYPE` / `TapeTest` (`CDiscAdjMultizoneDriver::TapeTest`), `finite_differences.py`, `direct_differentiation.py` (`DIRECT_DIFF` forward-mode AD) | Dot-product and directional-derivative checks every solve; per-operator unit tests against coloured `J`; FD oracles for sensitivities in unit tests | Chex lacks an end-to-end "remesh-and-resolve" finite-difference driver and a forward/tangent mode for verification at scale. |
| Precision | Double; mixed-precision linear algebra (`su2mixedfloat`) | `float` stored blocks and `J^T`, `Real` arithmetic; float builds | Fine; document gradient-accuracy floor. |

### 1.3 Sensitivities and design-variable projection

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| What is differentiated w.r.t. | All volume node coordinates (AD) then surface via mesh-adjoint | One surface-vertex displacement field per run (`[linearization] displacements` or `translation`), via analytic cut-geometry tangent (`analytical_cut_geometry_tangent`) | Chex needs a reverse geometry pass to get `dJ/dX_v` for *all* surface vertices at once. |
| Volume mesh deformation needed | Yes: `CVolumetricMovement` (linear elasticity `CLinearElasticity`, RBF `CRadialBasisFunctionInterpolation`), plus its adjoint `CDiscAdjMeshSolver` | **No** — the octree leaf set is held and only cut cells change | **Structural Chex advantage**: no mesh-quality failures, no elasticity solve/adjoint, arbitrarily large shape changes by remeshing. |
| Surface sensitivity output | `surface_sens` (normal projection, `CDiscAdjSolver::SetSurface_Sensitivity`), `volume_sens`, `Sens_Geo` norm per marker | CSV of scalar `objective`, `adjoint_residual`, `total` and per-region `dR/ds` rows | Chex has no visualisable surface sensitivity map. |
| Design-variable projection | `SetProjection_AD` (tape of `CSurfaceMovement::SetSurface_Deformation` with DVs as inputs), `SetProjection_FD` | None | Needs a parameterisation layer with vertex-Jacobian transpose. |
| Free-stream sensitivities | AoA as a registered AD input; fixed-CL mode with `DCL_DALPHA` correction | `linearize_free_stream_euler`: Mach, alpha, beta by central difference of `psi^T R` | Comparable; Chex lacks fixed-CL. |
| Gradient smoothing | `CGradientSmoothingSolver` (Sobolev / Laplace–Beltrami on volume, surface, or DV space; `SMOOTH_GRADIENT`, `SOBOLEV_MODE`) | None | |
| Sharp-edge treatment | `SENS_REMOVE_SHARP`, `ADJ_SHARP_LIMITER_COEFF` | n/a | Cut-cell exact geometry keeps creases; still need TE sensitivity handling. |
| Scaling | Fully distributed | Replicated whole mesh, state and re-cut on every rank (`docs/dev/adjoint-adaptation/sensitivities.md`, "verification-scale") | Blocker for production design. |
| Limited 2nd order | Supported | Aborts (frozen limiter inconsistent with re-cut geometry) | Blocker for transonic design. |

### 1.4 Parameterisation and geometric constraints

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| FFD | `CFreeFormDefBox` with Bezier (`CBezierBlending`) / B-spline (`CBSplineBlending`) blending, nested boxes, `FFD_CONTROL_POINT`, `FFD_CAMBER`, `FFD_THICKNESS`, `FFD_TWIST`, `FFD_ROTATION`, `FFD_NACELLE`, `FFD_GULL`, `FFD_ANGLE_OF_ATTACK`, cylindrical/spherical coords, fixed planes, continuity, intersection prevention (`CheckFFDIntersections`, `calculateJacobianDeterminant`) | None | FFD on a watertight triangulation is exactly what a cut-cell code needs. |
| Analytic 2D DVs | `HICKS_HENNE`, `SURFACE_BUMP`, `CST`, `PARABOLIC`, `AIRFOIL` (`CSurfaceMovement::SetHicksHenne`, `SetCST`, ...) | None | |
| Global DVs | `TRANSLATION`, `ROTATION`, `SCALE`, `SURFACE_FILE` | `translation` vector, `displacements` file (one mode) | |
| Component-based DVs | Not native (single mesh) | `chex_intersect` builds the wetted union of components; no motion/derivative through it | Cart3D-style component DVs (wing incidence, position) need a linearised intersection. |
| Geometric functions | `SU2_GEO` (`CPhysicalGeometry::Compute_Wing`, `Compute_Fuselage`, `Compute_Nacelle`, `CGeometry::ComputeAirfoil_Section`): area, thickness, chord, t/c, twist, volume, curvature, dihedral, per station; gradients by finite differences (`GEO_MODE=GRADIENT`) | None (volume/area exist only as mesh diagnostics) | Chex can do these exactly and with analytic gradients on the triangulation. |

### 1.5 Objectives

| Feature | SU2 (`ENUM_OBJECTIVE`) | Chex (`FunctionalKind`) | Notes |
|---|---|---|---|
| Forces/moments | DRAG, LIFT, SIDEFORCE, FORCE_X/Y/Z, MOMENT_X/Y/Z, EFFICIENCY, THRUST, TORQUE, FIGURE_OF_MERIT | lift, drag, side, force, moment (arbitrary axis), pressure, lift_plus_drag, lift_over_drag (with Cart3D `optLD` exponent/bias), composite | Comparable for inviscid; Chex has component and box selectors. |
| Transform | `OBJECTIVE_WEIGHT`, `CUSTOM_OBJFUNC` expression, `OPT_CONSTRAINT` penalties | `W (P - T)^N`, one-sided bounds, Cart3D form 1, composite of terms (Cart3D `$__Design_Info`) | Chex's transform is good; no expression parser. |
| Inverse design | `INVERSE_DESIGN_PRESSURE` (target Cp file), `INVERSE_DESIGN_HEATFLUX` | None | |
| Off-body | `EQUIVALENT_AREA`, `NEARFIELD_PRESSURE` (`MARKER_NEARFIELD`) | `point_pressure`, `line_pressure` sensors (cell-average sample, trapezoid) | Chex's sensors are piecewise constant in space: fine for adaptation, noisy for shape gradients. |
| Internal flow | SURFACE_MASSFLOW, TOTAL_PRESSURE, UNIFORMITY, SECONDARY, MOM_DISTORTION, PRESSURE_DROP, species | None (no inflow/engine BCs) | Depends on propulsion BCs. |
| Thermal | TOTAL_HEATFLUX, MAXIMUM_HEATFLUX, AVG_TEMPERATURE | None (heat solver has no functional/adjoint) | |
| Multipoint | `MULTIPOINT_*` lists, `SU2_PY/SU2/eval/functions.py::multipoint` | Multiple objectives per flow state only | |

### 1.6 Optimisation workflow

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Driver | `shape_optimization.py` -> `SU2.opt.Project` (design folders, caching, restart), `scipy_slsqp/cg/bfgs/powell` | None | |
| Function/gradient evaluation | `SU2.eval.functions/gradients` (adjoint, findiff, directdiff, geometry, multipoint, stability) | `chex_euler` adjoint + one-direction `[linearization]` | |
| Python API | `pySU2` (pywrapper), FSI tools | None | |
| Constraints | `OPT_CONSTRAINT` (=, <, >) with scaling, geometric + aerodynamic | None | |
| Warm starts across designs | Restart files (same mesh topology after deformation) | `SolutionTransfer` requires nested refinement; design steps change cut leaves | Needs a non-nested octree transfer. |

### 1.7 Error estimation and adaptation (Chex leads)

| Feature | SU2 (master: none; branch pyAMG) | Chex | Notes |
|---|---|---|---|
| Error estimate | None on master. Historical branch: feature-based Hessian metric (Mach/pressure), optional goal-oriented (adjoint-weighted Hessian) metric | Embedded-mesh adjoint-weighted residual (Nemec–Aftosmis 2007/2008/2013/2014) with linear/quadratic/moment interpolants, corrected functional, `E_J = C |J_corr - J_H|` error bar, tau-extrapolation alternative | **Chex leads decisively**: output error *estimate with a correction and stopping criterion*. |
| Mesh operations | Branch: anisotropic remeshing of simplices with metric (pyAMG), solution interpolation | Octree leaf splitting (isotropic in `chex_adapt`), exact re-cut against geometry, 2:1 balance by the mesher, limited-linear transfer | SU2-branch anisotropy is the one thing metric AMG does that Chex's adaptation does not. Chex's mesher already supports directional (per-axis) leaves. |
| Strategy | Branch: fixed complexity schedule | Decreasing threshold, growth-budget ranking (Cart3D `mesh_growth`), propagate cycles, buffers, fill, level and region caps, early loose solves, final-mesh xref, error-safety stop | **Chex leads.** |
| Multiple outputs | Branch: one metric | Per-functional tolerances, `adapt/error/both` roles, all must converge | **Chex leads.** |
| Coarsening | Branch: yes (remeshing reduces size where metric allows) | No derefinement | Gap for unsteady and for design loops. |
| Memory | n/a | Streamed embedded residual by leaf blocks | **Chex leads.** |
| Viscous/BL | Branch: anisotropic BL metric | Not applicable until viscous returns; strands planned for near-body | |

### 1.8 AD vs hand-derived adjoint: trade-offs that drive the roadmap

* **GPU.** Tape-based AD (CoDiPack) is fundamentally CPU/serial-tape oriented; SU2 has no GPU adjoint. Chex's
  hand-derived reverse kernels run on CUDA through Kokkos. This is a real, durable advantage and should be kept.
  The recommended hybrid is **local forward-mode AD inside kernels** (dual numbers templated on the scalar type, e.g.
  Sacado-style or a small in-house `Dual<N>` that is `KOKKOS_INLINE_FUNCTION`-clean) to produce the *face/point Jacobians*
  that the hand-written reverse face pass consumes. That replaces the float central-difference blocks (`m_face_blocks`)
  with exact derivatives, removes step-size tuning, and makes new fluxes/BCs (and later viscous/turbulent point terms)
  adjoint-ready without hand algebra, while the global data flow (reverse face pass, ghost accumulation, reconstruction
  transpose, fit transpose) stays hand-written. This mirrors SU2's preaccumulation (`AD::StartPreacc`/`EndPreacc` around
  numerics kernels) without a tape.
* **Consistency maintenance.** SU2 gets consistency for free whenever primal code changes; Chex must keep the reverse
  pass in lock-step with every residual feature. The `supported()` list (`order > 2`, exact boundary rows, non-Full
  reconstruction scope, conservative quadratic, wall quadrature) is the visible cost. Process items (CI gate, coverage
  matrix) are on the roadmap.
* **Viscous/RANS.** The SU2 experience (and literature, e.g. Dwight & Brezillon) is that frozen-turbulence adjoints give
  gradients with errors of tens of percent and can have the wrong sign for separated/transonic cases. Chex must plan a
  fully linearised turbulence model, including the wall-distance dependence on geometry (which for a cut-cell code is a
  distance to the triangulation and is differentiable w.r.t. vertex positions), from the start.
* **Limiters.** Frozen limiter adjoint (Chex) is exact for the frozen operator but the shape gradient of a limited
  scheme is then approximate; SU2 differentiates Venkatakrishnan by default. Chex should offer a differentiable limiter
  (Venkatakrishnan / smooth Michalak–Ollivier-Gooch) for design runs and keep frozen limiting for adaptation.

### 1.9 Shape optimisation with a cut-cell mesher (Cart3D approach)

The design loop for Chex should be: **parameters alpha -> surface triangulation X(alpha) (parameterisation) ->
(optionally) component intersection -> remesh (re-cut, optionally on a frozen leaf set) -> flow -> adjoint -> reverse
cut-geometry pass giving dJ/dX_v for every surface vertex -> dJ/dalpha = (dX/dalpha)^T dJ/dX**. No volume mesh is
deformed and no mesh adjoint is solved; the "mesh sensitivity" is local to cut cells, which is exactly what Nemec &
Aftosmis (AIAA 2006-3456 / 2008) do in Cart3D. Pitfalls specific to cut cells that the roadmap addresses:
(i) remeshing makes J(alpha) piecewise-smooth with small jumps whenever a cut topology changes (small-cell merging,
leaf classification flips) — keep the leaf set frozen within a line search and remesh between major iterations;
(ii) sliver cells give large but legitimate local sensitivities — smooth on the surface, not in the volume;
(iii) the reverse geometry pass must handle combinatorial events gracefully (one-sided derivative, not abort);
(iv) component intersection creates vertices whose positions depend on two components (linearised pierce points);
(v) mesh-adaptation must be integrated (adapt the initial design, reuse the adapted refinement list, re-adapt
periodically, and use the AWR error estimate to set gradient/objective tolerances).

---

## 2. Roadmap items

Items are grouped by theme; titles are unique and referenced in "Depends on".

### A. Sensitivity infrastructure

<a id="ADJ-001"></a>

### ADJ-001 · Finite-difference remesh gradient check driver
- **Priority:** P0 (critical)
- **Difficulty:** S (days)
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [OUT-057](06-outputs-postprocessing-workflows.md#OUT-057). Master-backlog rating **P0 / S**.
- **What to implement:** A driver (C++ `chex_fd_check` or Python `tools/chex_fd_check.py`) that, for a list of displacement modes (or later design variables), builds the perturbed surface at `+h` and `-h`, either (a) re-meshes from scratch or (b) re-cuts on the reference leaf set (`recut_fixed_leaf_stencil`-style), converges flow to machine-level tolerance on each, evaluates `J`, and compares the central difference with the adjoint total `dJ/ds` from `[linearization]`, printing relative error for a sweep of steps (1e-2..1e-8 of reference length) to expose the truncation/round-off "V" curve. Output a CSV (`mode,h,J_plus,J_minus,fd,adjoint,rel_err`). Mode (a) quantifies remeshing noise vs. gradient; mode (b) is the true verification of the adjoint. Add CTest acceptance on the 2D NACA0012 and a 3D box/ellipsoid at first and second order. This is SU2's `finite_differences.py` + `SU2.eval.gradients.findiff` equivalent and is required before any optimisation work can be trusted.
- **SU2 reference:** `SU2_PY/finite_differences.py`, `SU2_PY/SU2/eval/gradients.py::findiff`, `config_template.cfg` `FIN_DIFF_STEP`.
- **Chex integration points:** `app/chex_euler.cpp` objective loop, `src/mesh/Chex_CutLinearization.{H,cpp}`, `src/solvers/adjoint/Chex_CutCellSensitivity.cpp`, `tests/python/`. Must converge flow far tighter than defaults; float builds should be excluded.

<a id="ADJ-002"></a>

### ADJ-002 · Reverse-mode cut-cell geometry linearisation (all-vertex surface sensitivity)
- **Priority:** P0 (critical)
- **Difficulty:** L (1–3 months)
- **Depends on:** Analytic geometric partial of the residual
- **Depends on (IDs):** [ADJ-003](#ADJ-003)
- **What to implement:** The adjoint (transpose) of `analytical_cut_geometry_tangent`: given geometry adjoints (bar of region volumes, centroids, face measure vectors, face centroids, wall-facet area vectors/centroids) accumulate `dJ/dX_v` for every surface-triangulation vertex in one pass. Per cut leaf the chain is: vertex -> clipped fragment vertices (Sutherland–Hodgman intersection points are linear-fractional in the triangle vertices; leaf planes fixed) -> facet moments (divergence-theorem polygon integrals) -> region volume/centroid and face aperture vectors/centroids. Implement as a device kernel over cut leaves that recomputes the local clip and applies the hand-derived (or locally forward-AD-derived) transpose, atomically scattering into a per-vertex `dJ/dX` array (or a two-pass gather by vertex->leaf CSR for determinism). Handle `exact`, `crossings`, `faceted` reconstruction modes (crossings is simplest: wall vertices lie on cell edges). Combinatorial events (a vertex exactly on a leaf plane, a fragment vanishing) use a one-sided rule and set a flag counted in the report rather than aborting. Output: `SurfaceSensitivity` (per vertex vector, plus per-triangle normal projection). Tests: dot-product test `<bar g, T v> = <T^T bar g, v>` against the existing forward tangent for random `v`, and the remesh FD driver.
- **SU2 reference:** `SU2_CFD/src/solvers/CDiscAdjSolver.cpp::SetSensitivity` (node-coordinate adjoints from the tape), `SU2_CFD/src/solvers/CDiscAdjMeshSolver.cpp` (mesh-adjoint pull-back — the step Chex does *not* need).
- **Chex integration points:** new `src/mesh/Chex_CutLinearizationAdjoint.{H,cpp}` next to `Chex_CutLinearization`; geometry kernels in `src/mesh/` (clipping/moments); `src/solvers/adjoint/Chex_CutCellSensitivity.cpp`. GPU caveat: clipping is currently host-side with OpenMP in CUDA builds ("exact clipping and embedded-block construction use the host threads"); start host/OpenMP, port the per-leaf kernel later. Must be distributed (owned cut leaves only, vertex sums reduced to vertex owners).

<a id="ADJ-003"></a>

### ADJ-003 · Analytic geometric partial of the residual
- **Priority:** P0 (critical)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** A reverse pass `bar_geom = (dR/dgeom)^T psi` at fixed U: for each face, `dPhi/dA_f` (flux depends linearly on the measure vector through the normal and magnitude — closed form for van Leer/HLLC/Roe via the rotated-flux formulation) and the dependence of reconstruction on centroids (`x_f - x_i` terms and least-squares fit weights depend on centroids) and of time-step/volume scaling. Also `dJ/dgeom` for wall functionals (weights `w_f · p A_f`, moment arms `x_f - x0`). Replaces the current "central difference of `R` at fixed U on `±step` tangent meshes" in `linearize_cut_cell_euler`, which costs two residual evaluations per direction and needs a step. Provide a forward version too and test both against the existing FD path.
- **SU2 reference:** handled implicitly by AD of `CGeometry` metric computations (dual-grid normals/volumes recorded on tape in `CDiscAdjSinglezoneDriver::SetRecording` with `RECORDING::MESH_COORDS`).
- **Chex integration points:** `src/solvers/adjoint/Chex_EulerAdjointOperator.{H,cpp}` (reuse stored face states and fit transpose), `src/solvers/reconstruction/Chex_LeastSquaresReconstruction.H` (fit derivative w.r.t. centroids), `Chex_EulerFunctional.cpp`. Device-resident; deterministic accumulation via `GhostAccumulator`.

<a id="ADJ-004"></a>

### ADJ-004 · Distributed cut-cell sensitivity
- **Priority:** P0 (critical)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Reverse-mode cut-cell geometry linearisation (all-vertex surface sensitivity)
- **Depends on (IDs):** [ADJ-002](#ADJ-002)
- **What to implement:** Remove the "gather everything to every rank, recut the whole mesh on `ParallelContext::self()`" design of `linearize_cut_cell_euler`. Each rank re-linearises only its owned cut leaves (the octree leaf set is unchanged so ownership is unchanged), uses ghost-filled psi/U for the stencil, and contributes partial vertex sensitivities which are summed by a reduction over the triangulation's vertex index (the surface is replicated today; a sparse all-reduce or owner-computes by vertex partition). Keep the replicated path as a test oracle (`world` vs `self` comparison already exists).
- **SU2 reference:** `CDiscAdjSolver::SetSurface_Sensitivity` (marker-local, MPI `Allreduce` of `Sens_Geo`).
- **Chex integration points:** `src/solvers/adjoint/Chex_CutCellSensitivity.cpp`, `src/parallel/`, `src/geometry/Chex_Geometry.H` (vertex ownership). MPI cost dominated by surface size, not volume.

<a id="ADJ-005"></a>

### ADJ-005 · Batched multi-direction forward shape tangents
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Quick win before the reverse pass lands: accept `[linearization] modes = "modes.txt"` with K displacement fields (or K `[[linearization.mode]]` tables), build the reference re-cut once, then loop the analytic tangent per mode, emitting one CSV row per (functional, mode). Amortises the reference re-cut and gives a usable gradient for small DV counts (K < ~20). Keep it after the reverse pass as an independent verification path (forward vs reverse inner-product test).
- **SU2 reference:** `SU2_DEF/src/drivers/CDiscAdjDeformationDriver.cpp::SetProjection_FD` (loops DVs).
- **Chex integration points:** `src/base/Chex_Config.cpp` (`MesherConfig` linearization keys), `Chex_CutCellSensitivity.{H,cpp}`, `docs/user/configuration/adjoint.md`.

<a id="ADJ-006"></a>

### ADJ-006 · Surface sensitivity output
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** Reverse-mode cut-cell geometry linearisation (all-vertex surface sensitivity)
- **Depends on (IDs):** [ADJ-002](#ADJ-002)
- **What to implement:** Write `dJ/dX_v` (vector) and its normal projection `dJ/dn` per vertex and per triangle (area-normalised) as a VTP of the input triangulation (and optionally on the wetted `eb_vtp`), one array per functional, plus a per-component L2 norm summary (SU2's `Sens_Geo`). Keys: `adjoint.output.surface_sensitivity_vtp`, `..._csv`. Also write psi on the wall and surface Cp in the same file for design inspection. This is the single most useful diagnostic for designers and for checking gradient smoothness.
- **SU2 reference:** `CDiscAdjSolver::SetSurface_Sensitivity`, outputs `SURFACE_SENS_FILENAME`, `VOLUME_SENS_FILENAME`, `CFlowOutput` sensitivity fields.
- **Chex integration points:** `src/io/Chex_VTK.H` writers, `app/chex_euler.cpp`. Vertex arrays live on the replicated triangulation; write from IO rank.

<a id="ADJ-007"></a>

### ADJ-007 · Limiter-consistent shape sensitivities at second order
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Analytic geometric partial of the residual
- **Depends on (IDs):** [ADJ-003](#ADJ-003)
- **What to implement:** Lift the abort for limited second-order reconstruction in `linearize_cut_cell_euler`. Option 1 (frozen-limiter consistent): hold the limiter factor `phi` per `RegionKey` from the converged state when evaluating `dR/dgeom`, documenting that the gradient is that of the frozen operator. Option 2 (exact): add a differentiable limiter (Venkatakrishnan with `K`, or smooth Barth–Jespersen variants) whose derivative is included in both `J^T` (unfreeze in the reverse pass) and `dR/dgeom`. Provide `adjoint.limiter_mode = frozen|differentiated`. Verify with the FD driver on a transonic NACA0012 (M=0.8, alpha=1.25), the SU2 standard test.
- **SU2 reference:** `config_template.cfg` `FROZEN_LIMITER_DISC`, `VENKAT_LIMITER_COEFF`, `LIMITER_ITER`; `TestCases/optimization_euler/steady_naca0012`.
- **Chex integration points:** `src/solvers/physics/Chex_Limiter_K.H`, `Chex_LpLimiter_K.H`, `EulerResidual::freeze_limiter`, `EulerAdjointOperator` (reverse through phi), `Chex_CutCellSensitivity.cpp`.

<a id="ADJ-008"></a>

### ADJ-008 · Sensitivities for sensors, bounded selectors and ratio functionals
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Analytic geometric partial of the residual
- **Depends on (IDs):** [ADJ-003](#ADJ-003)
- **What to implement:** Remove the current aborts in `linearize_cut_cell_euler` for `point_pressure`/`line_pressure` sensors (needs the sensor's region assignment to be held fixed — document piecewise behaviour), bounded `lower/upper` wall selectors (face-in-box membership held fixed; contribution of faces crossing the box boundary is discontinuous — warn), and `lift_over_drag` (apply the quotient rule from separate lift and drag sensitivities at the driver level, as `chex_adapt` already does for values).
- **SU2 reference:** `SU2_CFD/src/solvers/CFVMFlowSolverBase.inl` objective evaluation (all objectives differentiable through AD).
- **Chex integration points:** `src/solvers/adjoint/Chex_CutCellSensitivity.cpp`, `Chex_EulerFunctional.cpp`, `docs/dev/adjoint-adaptation/extending.md` restriction list.

<a id="ADJ-009"></a>

### ADJ-009 · Robust handling of cut-topology events in linearisation
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Reverse-mode cut-cell geometry linearisation (all-vertex surface sensitivity)
- **Depends on (IDs):** [ADJ-002](#ADJ-002)
- **What to implement:** Today a topology change between `±step` aborts. For design, a finite fraction of cut leaves sit near events (tiny fragments, vertices near leaf planes, small-cell merge thresholds). Implement: detection of near-degenerate leaves (distance-to-event below tolerance), one-sided derivatives there, a count/fraction report, and an option to exclude such leaves' contributions with a warning. Also make small-cell merging/linking decisions sticky w.r.t. the reference design during a line search (store merge map by `RegionKey`).
- **SU2 reference:** none directly (SU2's fixed-topology deformation avoids this; its analogue is `calculateJacobianDeterminant` negative-volume checks in `CSurfaceMovement`).
- **Chex integration points:** `src/mesh/Chex_CutLinearization.cpp`, small-cell merging in the mesher, `FixedLeafCutStencil`.

<a id="ADJ-010"></a>

### ADJ-010 · Analytic free-stream sensitivities
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Replace the central differences in `linearize_free_stream_euler` by an exact `psi^T dR/dU_inf · dU_inf/dp` through the far-field boundary flux reverse pass (the boundary face Jacobian w.r.t. the ghost state is already available as stored blocks), and analytic `dJ/dp` for the frame rotation and `q_inf`. Keep the FD path as test oracle. Add Reynolds/temperature later when viscous returns.
- **SU2 reference:** `CDiscAdjSolver::RegisterVariables` (registers Mach, AoA, sideslip, pressure, temperature as AD inputs), `ExtractAdjoint_Variables`.
- **Chex integration points:** `src/solvers/adjoint/Chex_FreeStreamSensitivity.cpp`, `EulerAdjointOperator` boundary face blocks.

<a id="ADJ-011"></a>

### ADJ-011 · Fixed-lift mode and its adjoint correction
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-034](03-boundary-conditions-unsteady-motion.md#BND-034). Master-backlog rating **P1 / M**.
- **What to implement:** (1) Primal: `euler.fixed_cl.{enabled,target_cl,update_frequency,dcl_dalpha}` that adjusts alpha during the solve (secant/Newton on CL with damping) to hit the target lift. (2) Adjoint: the gradient of drag at constant lift, `dCD/dx|_CL = dCD/dx - (dCD/dalpha)/(dCL/dalpha) dCL/dx`, either by solving a second adjoint for lift (cheap, Chex already supports multiple functionals) or by SU2's approach of a combined objective `CD - (dCD/dalpha / dCL/dalpha) CL`. Use existing alpha sensitivities from `linearize_free_stream_euler`. This is the standard aerodynamic design formulation and removes the need for an explicit lift equality constraint.
- **SU2 reference:** `config_template.cfg` `FIXED_CL_MODE`, `DCL_DALPHA`, `ITER_DCL_DALPHA`; `TestCases/fixed_cl/naca0012`; fixed-CL handling in `CFVMFlowSolverBase`/`CEulerSolver::FixedCL_Convergence`.
- **Chex integration points:** `src/solvers/euler/Chex_EulerConfig.{H,cpp}` (`free_stream_velocity_from_mach`), flow solve session, `app/chex_euler.cpp`, `app/chex_adapt.cpp` (adapting at fixed lift — alpha changes between meshes must be transferred).

<a id="ADJ-012"></a>

### ADJ-012 · Tangent-linear (direct differentiation) mode
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Analytic geometric partial of the residual
- **Depends on (IDs):** [ADJ-003](#ADJ-003)
- **What to implement:** Solve `J dU/ds = -dR/ds` with the existing exact forward product (`EulerAdjointOperator::forward`) and the Newton machinery (`MultigridDirection::Forward`, GMRES), giving `dJ_k/ds` for many outputs at once and dU/ds fields for visualisation. Useful when DVs are few and outputs many (constraints, multipoint loads), and as an independent check on the adjoint (`dJ/ds` forward vs reverse must agree to solver tolerance). Config `[linearization] method = adjoint|tangent`.
- **SU2 reference:** `SU2_PY/direct_differentiation.py`, `SU2_PY/SU2/eval/gradients.py::directdiff`, `DIRECT_DIFF` option, `AD::ComputeAdjointForward`.
- **Chex integration points:** `src/solvers/time/Chex_EulerNewton.{H,cpp}`, `Chex_AdjointMultigrid` forward mode, `Chex_CutCellSensitivity.cpp`.

<a id="ADJ-013"></a>

### ADJ-013 · Iteration-error correction of functionals
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Report `J - psi^T R(U)` for partially converged flows (the adjoint correction for iterative error), and use it on steering meshes in `chex_adapt` and inside optimisation line searches with loose flow tolerances. Print alongside `J` and record in history CSVs. Trivial given a `psi` and the residual.
- **SU2 reference:** none (SU2 does not do this); literature: Pierce & Giles adjoint error correction.
- **Chex integration points:** `app/chex_adapt.cpp` (early_flow_* steering solves), `app/chex_euler.cpp`.

### B. Design parameterisation

<a id="ADJ-014"></a>

### ADJ-014 · Design-variable abstraction and parameterisation Jacobian
- **Priority:** P0 (critical)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** A host-side library `src/design/` with `class Parameterisation { int count(); void apply(span<const Real> alpha, const Surface& baseline, Surface& out); void jacobian_transpose(span<const Vec> dJdX, span<Real> dJdalpha); void jacobian(span<const Real> dalpha, span<Vec> dX); }`, a `DesignVariables` container (name, value, lower/upper bounds, scale, kind, component/patch selector), a TOML schema `[[design.variable]]` with `kind = translation|rotation|scale|ffd_control_point|ffd_camber|ffd_thickness|ffd_twist|hicks_henne|cst|bump|mode_file`, and a composite parameterisation that chains several. `apply` writes a `.chexsurf` that the mesher reads, so geometry update is just "write a new surface and re-mesh". Unit-test each kind's `jacobian_transpose` with a dot-product test against `jacobian` and against finite differences of `apply`.
- **SU2 reference:** `Common/src/grid_movement/CSurfaceMovement.cpp::SetSurface_Deformation`, `ApplyDesignVariables`, `SetSurface_Derivative`; `config_template.cfg` `DV_KIND`, `DV_PARAM`, `DV_VALUE`, `DEFINITION_DV`; `SU2_DEF/src/drivers/CDiscAdjDeformationDriver.cpp::SetProjection_AD` (DV-to-surface Jacobian transpose via tape).
- **Chex integration points:** new `src/design/`, `src/geometry/Chex_Geometry.H` surface representation, `tools/geometry` (`chexgeom` transform code can be reused for rigid DVs). Host-only, no Kokkos needed.

<a id="ADJ-015"></a>

### ADJ-015 · Global rigid and scaling design variables per component
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** Design-variable abstraction and parameterisation Jacobian
- **Depends on (IDs):** [ADJ-014](#ADJ-014)
- **What to implement:** Translation, rotation about an arbitrary axis/point (angle in degrees), and anisotropic scale about a point, applied per geometry component (component id from `chex_intersect`/surface patch). Analytic Jacobians. These give e.g. wing incidence, tail position, keel/foil rake — the Cart3D component-based design workflow.
- **SU2 reference:** `CSurfaceMovement::SetTranslation`, `SetRotation`, `SetScale`; DV kinds `TRANSLATION` (1), `ROTATION` (2), `SCALE_GRID`.
- **Chex integration points:** `src/design/`, component ids in the surface (`component_id` arrays), `chex_intersect` input (`[[intersect.component]]`).

<a id="ADJ-016"></a>

### ADJ-016 · Free-form deformation boxes on the triangulation
- **Priority:** P1 (high)
- **Difficulty:** L (1–3 months)
- **Depends on:** Design-variable abstraction and parameterisation Jacobian
- **Depends on (IDs):** [ADJ-014](#ADJ-014)
- **What to implement:** FFD lattices (trivariate Bernstein/Bezier and B-spline of configurable degree per direction) defined by 8 corner points (3D) or 4 (2D), with: parametric-coordinate inversion of every enclosed surface vertex (Newton with tolerance/iterations, cached in a file so it is computed once per baseline), control-point displacement DVs (`ffd_control_point` with i,j,k and direction), derived DVs (camber, thickness, twist about an axis, rotation, gull), fixed i/j/k planes for continuity at box boundaries (C0/C1/C2 as SU2's `FFD_CONTINUITY`), nested (parent/child) boxes, cylindrical/spherical lattices for nacelles/bodies, and box export as VTK for inspection. Jacobian `dX_v/dP_ijk` is the blending basis value (sparse, store per vertex). Tests: identity at zero DVs, reproduction of affine motions, Jacobian dot-product tests.
- **SU2 reference:** `Common/src/grid_movement/CFreeFormDefBox.cpp`, `CBezierBlending.cpp`, `CBSplineBlending.cpp`, `CSurfaceMovement::SetParametricCoord`, `SetFFDCPChange`, `SetFFDCamber`, `SetFFDThickness`, `SetFFDTwist`, `SetFFDRotation`, `SetFFDNacelle`, `SetFFDGull`, `ReadFFDInfo`/`WriteFFDInfo`, `CheckFFDDimension`; options `FFD_DEFINITION`, `FFD_DEGREE`, `FFD_BLENDING`, `FFD_BSPLINE_ORDER`, `FFD_CONTINUITY`, `FFD_FIX_I/J/K`, `FFD_COORD_SYSTEM`, `FFD_TOLERANCE`, `FFD_ITERATIONS`; `SU2_PY/set_ffd_design_var.py`; `TestCases/multiple_ffd`, `TestCases/Tutorials/design/cylindrical_ffd`.
- **Chex integration points:** `src/design/Chex_FreeFormDeformation.{H,cpp}`; surface I/O in `src/geometry/`. Watertightness is preserved automatically (vertices move, connectivity does not) but self-intersection must be checked (see "Deformed-surface validity checks").

<a id="ADJ-017"></a>

### ADJ-017 · Analytic 2D airfoil design variables
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Design-variable abstraction and parameterisation Jacobian
- **Depends on (IDs):** [ADJ-014](#ADJ-014)
- **What to implement:** Hicks–Henne bumps (upper/lower side, location, width exponent), CST (Kulfan) upper/lower coefficients with class function, and a generic sine bump, applied normal to the chord in 2D builds (and spanwise-extruded in 3D for wing sections). Needed for the classic 2D verification/tutorial cases and for comparisons with SU2 results.
- **SU2 reference:** `CSurfaceMovement::SetHicksHenne`, `SetCST`, `SetSurface_Bump`, `SetHicksHenneCamber`; `TestCases/optimization_euler/steady_naca0012` (`DEFINITION_DV` Hicks–Henne set), `TestCases/Tutorials/design/cst`.
- **Chex integration points:** `src/design/`; 2D surfaces are polylines in `CHEX_SPACEDIM=2` builds.

<a id="ADJ-018"></a>

### ADJ-018 · Mode-file and user displacement-basis design variables
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** Design-variable abstraction and parameterisation Jacobian
- **Depends on (IDs):** [ADJ-014](#ADJ-014)
- **What to implement:** Generalise today's `[linearization] displacements` (single file) to N basis modes, each a per-vertex displacement field; DV `alpha_k` scales mode k. Supports externally generated parameterisations (CAD-derived modes, POD modes, structural modes for aeroelastic shape) and makes Chex usable from external optimisation frameworks immediately.
- **SU2 reference:** `DV_KIND = SURFACE_FILE`, `DV_FILENAME`, `CSurfaceMovement::SetExternal_Deformation`.
- **Chex integration points:** `src/base/Chex_Config.cpp` linearization keys (deprecate in favour of `[design]`), `src/design/`.

<a id="ADJ-019"></a>

### ADJ-019 · Linearised component intersection
- **Priority:** P1 (high)
- **Difficulty:** L (1–3 months)
- **Depends on:** Design-variable abstraction and parameterisation Jacobian, Global rigid and scaling design variables per component
- **Depends on (IDs):** [ADJ-014](#ADJ-014), [ADJ-015](#ADJ-015)
- **What to implement:** When components move independently (rigid DVs or FFD on one component), the wetted surface from `chex_intersect` changes connectivity only at intersection curves. Provide the derivative of every *constructed* vertex (pierce point of edge e of component A through triangle t of component B) w.r.t. the vertices of e and t (closed-form linear-fractional derivative of the line–plane intersection), and map original vertices identically. Then `dJ/dX_component = P^T dJ/dX_wetted` where P is this sparse Jacobian. Keep the intersection topology fixed for the derivative (the derivative exists while no constraint crossing changes) and detect topology changes between designs. Write the map alongside the wetted surface (`intersect.output.surface_jacobian`).
- **SU2 reference:** none (SU2 meshes are single-body boundary-conforming); Cart3D's `intersect` + design framework (Nemec & Aftosmis, "Parallel adjoint framework for aerodynamic shape optimization of component-based geometry", AIAA 2011-1249) is the model.
- **Chex integration points:** `app/chex_intersect.cpp` and its host library (pierce-point construction, Shewchuk predicates — derivative uses the floating construction, not the predicates), `src/design/`. Host-only.

<a id="ADJ-020"></a>

### ADJ-020 · CAD-based parameterisation interface
- **Priority:** P2 (medium)
- **Difficulty:** XL (3+ months)
- **Depends on:** Design-variable abstraction and parameterisation Jacobian, Mode-file and user displacement-basis design variables
- **Depends on (IDs):** [ADJ-014](#ADJ-014), [ADJ-018](#ADJ-018)
- **What to implement:** Couple to a parametric CAD kernel (ESP/EGADS or OpenCASCADE) to regenerate a watertight tessellation for given CAD parameters and compute tessellation sensitivities `dX_v/dalpha` (by ESP's analytic sensitivities or finite differences of the tessellation with fixed topology/parametric coordinates). Output feeds the mode-file path. Include validation of watertightness and closure via `chex-surface check`. This is how Cart3D does production design (ESP + Cart3D).
- **SU2 reference:** none in-tree (SU2 relies on FFD); `SU2_PY` external DV file workflow only.
- **Chex integration points:** `tools/geometry` (CGAL-based `chexgeom`), a new optional TPL, `src/design/`. Licence/build complexity; keep optional.

<a id="ADJ-021"></a>

### ADJ-021 · Deformed-surface validity checks and intersection prevention
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Free-form deformation boxes on the triangulation
- **Depends on (IDs):** [ADJ-016](#ADJ-016)
- **What to implement:** After `Parameterisation::apply`, check self-intersection (reuse `chex_intersect` self-intersection tests or `chex-surface check`), minimum triangle quality, orientation, and FFD lattice Jacobian positivity (no folding of the FFD map). Return a "design infeasible" status to the optimiser (with a soft penalty or line-search backtracking) rather than aborting. Optionally a constraint that keeps FFD control points from crossing (SU2's intersection prevention).
- **SU2 reference:** `CSurfaceMovement::CheckFFDIntersections`, `calculateJacobianDeterminant`, `FFD_INTPREV`, `FFD_INTPREV_ITER`, `FFD_INTPREV_DEPTH`; `TestCases/Tutorials/design/intersection_prevention`.
- **Chex integration points:** `src/design/`, `app/chex_intersect.cpp`, `tools/geometry/src/Inspect.cpp`.

<a id="ADJ-022"></a>

### ADJ-022 · Surface gradient (Sobolev) smoothing
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Surface sensitivity output
- **Depends on (IDs):** [ADJ-006](#ADJ-006)
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-083](01-physics-and-solver-types.md#PHY-083). Master-backlog rating **P2 / M**.
- **What to implement:** Solve `(eps1 I - eps2 Delta_S) g_smooth = g` on the surface triangulation (cotangent Laplace–Beltrami, P1 FEM mass matrix) with optional Dirichlet on patch boundaries/sharp edges, either on vertex sensitivities (`surface` mode) or in DV space by projecting the operator (`dv` mode: `(dX/dalpha)^T M^{-1} ...`, SU2's `ApplyGradientSmoothingDV`). Cut-cell sensitivities are noisy at sliver cells; smoothing is especially valuable for vertex-based or dense FFD parameterisations. Keys `design.smoothing.{mode,epsilon1,epsilon2,dirichlet_patches}`. Host CG with Jacobi is sufficient (surface systems are small).
- **SU2 reference:** `SU2_CFD/src/solvers/CGradientSmoothingSolver.cpp` (`ApplyGradientSmoothingSurface`, `ApplyGradientSmoothingDV`, `Compute_Surface_StiffMatrix`, `RecordParameterizationJacobian`, `ProjectDVtoMesh`, `ProjectMeshToDV`), options `SMOOTH_GRADIENT`, `SOBOLEV_MODE`, `SMOOTHING_EPSILON1/2`, `SMOOTH_ON_SURFACE`, `DIRICHLET_SURFACE_BOUNDARY`; `TestCases/grad_smooth/{naca0012,oneram6}`.
- **Chex integration points:** `src/design/Chex_SobolevSmoothing.{H,cpp}`, surface connectivity from `src/geometry/`.

<a id="ADJ-023"></a>

### ADJ-023 · Sharp-edge sensitivity treatment
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** Surface sensitivity output
- **Depends on (IDs):** [ADJ-006](#ADJ-006)
- **What to implement:** Detect sharp edges/trailing edges on the triangulation (dihedral angle threshold, reuse the mesher's `sharp_feature` detection) and optionally zero or limit vertex sensitivities within a distance `adjoint.sharp_edge_distance` (multiple of local leaf size), since inviscid adjoints are singular at sharp trailing edges and the normal is ill-defined.
- **SU2 reference:** `SENS_REMOVE_SHARP`, `ADJ_SHARP_LIMITER_COEFF`, `REF_SHARP_EDGES`; `CDiscAdjSolver::SetSensitivity` (`GetSharpEdge_Distance`).
- **Chex integration points:** `src/mesh/` sharp-feature refinement code, `src/design/`.

### C. Geometric constraints

<a id="ADJ-024"></a>

### ADJ-024 · Exact geometric functionals with analytic gradients
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Design-variable abstraction and parameterisation Jacobian
- **Depends on (IDs):** [ADJ-014](#ADJ-014)
- **What to implement:** A `GeometricFunctional` library evaluated on the (component) triangulation with analytic `dG/dX_v`: enclosed volume (divergence theorem, exact), wetted area, projected/planform area, section cuts by planes (plane–triangle intersection polylines) giving section area, maximum thickness, thickness at chord stations, chord, t/c, twist (LE–TE angle), leading-edge radius approximation, and per-station results for `N` stations between bounds; fuselage/nacelle sections by axis-normal planes. Gradients chain through `jacobian_transpose` to DVs. Output `geometry_functionals.csv` and gradient CSV; config `[[design.geometric]] kind=..., component=..., station=...`. Tests vs analytic shapes (sphere volume, NACA thickness).
- **SU2 reference:** `SU2_GEO/src/SU2_GEO.cpp`, `Common/src/geometry/CPhysicalGeometry.cpp::Compute_Wing`, `Compute_Fuselage`, `Compute_Nacelle`, `Compute_Wing_LeadingTrailing`, `Common/src/geometry/CGeometry.cpp::ComputeAirfoil_Section`; options `GEO_MARKER`, `GEO_DESCRIPTION`, `GEO_LOCATION_STATIONS`, `GEO_BOUNDS`, `GEO_NUMBER_STATIONS`, `GEO_MODE`; objective names `AIRFOIL_THICKNESS`, `WING_VOLUME`, `STATION#_THICKNESS`, etc. Note SU2 computes geometric gradients by finite differences (`GEO_MODE=GRADIENT`) — Chex can do better analytically.
- **Chex integration points:** new `src/design/Chex_GeometricFunctional.{H,cpp}`; reuses plane-cut code in `tools/geometry/src/Plane.cpp` concepts. Host-only.

<a id="ADJ-025"></a>

### ADJ-025 · Point-thickness and clearance constraints
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Exact geometric functionals with analytic gradients
- **Depends on (IDs):** [ADJ-024](#ADJ-024)
- **What to implement:** Thickness along a user-given ray through a point (distance between the two surface crossings), minimum distance between two components (clearance, e.g. foil-to-hull), and bounding-box containment of a component (packaging volumes). Analytic gradients via the crossing triangles' barycentric coordinates. Cart3D's design framework uses exactly such thickness constraints.
- **SU2 reference:** `STATION#_THICKNESS`, `WING_MIN_THICKNESS` (station-based only).
- **Chex integration points:** `src/design/Chex_GeometricFunctional.cpp`; BVH from the mesher (`src/geometry/`) for ray queries.

### D. Objectives

<a id="ADJ-026"></a>

### ADJ-026 · Inverse-design surface pressure objective
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** `kind = "inverse_cp"`: `J = sum_f w_f (Cp_f - Cp*_f)^2 A_f` over covered wall faces, with target Cp given per surface vertex/triangle (file, interpolated to wall-face centroids at setup by closest-point on the triangulation, robust to remeshing). It is not linear in the wall fluxes, so implement as a state-dependent wall functional: `add_state_gradient` for the wall pressure (reconstructed wall state, reversed through the same reconstruction transpose as the residual's wall flux). Also an output of the current surface Cp for generating targets.
- **SU2 reference:** `INVERSE_DESIGN_PRESSURE` (`ENUM_OBJECTIVE` 5), `INV_DESIGN_CP`, `TestCases/optimization_euler/steady_inverse_design`; `CFVMFlowSolverBase` `Set_Heat_Flux`/`SetInverseDesign`.
- **Chex integration points:** `src/solvers/adjoint/Chex_EulerFunctional.{H,cpp}` (new kind per `docs/dev/adjoint-adaptation/extending.md` "state-dependent" path), `EulerAdjointOperator::functional_gradient`; streamed estimate routing (`whole_mesh_only`).

<a id="ADJ-027"></a>

### ✅ ADJ-027 · Reconstructed off-body pressure sensors and near-field signatures
- **Status:** ✅ 2026-12-01: `sensor_sample = "linear"` (unlimited least-squares reconstruction at the sample point, adjoint through fixed stencil weights) on point, line and equivalent-area sensors: [chex PR #193](https://github.com/ankithadas/chex/pull/193). Not done: cylinder (azimuthal) sensors and the O(samples x regions) owner search.
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **Duplicate of:** [OUT-046](06-outputs-postprocessing-workflows.md#OUT-046) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Replace the cell-average sample in `point_pressure`/`line_pressure` with a limited-linear (or unlimited) reconstructed point value using the region's gradient, differentiated through the reconstruction transpose; this makes sensor outputs smooth under shape change. Add `cylinder_pressure` (several lines on a cylinder around the body at given azimuths, SU2's `MARKER_NEARFIELD`/`FIX_AZIMUTHAL_LINE`) and an equivalent-area post-processor (Whitham F-function to Ae) with target-Ae objective `J = sum (Ae - Ae*)^2` for low-boom design. Chex already adapts on line sensors (Wintzer et al.); this extends them to design.
- **SU2 reference:** `EQUIVALENT_AREA`, `NEARFIELD_PRESSURE`, `MARKER_NEARFIELD`, `FIX_AZIMUTHAL_LINE`, `CFVMFlowSolverBase`/`CEulerSolver::SetEquivalentArea` (legacy), `TestCases/optimization_euler/equivalentarea_naca64206`.
- **Chex integration points:** `src/solvers/adjoint/Chex_EulerFunctional.cpp` sensor code (`add_state_gradient`), sensor host setup (O(samples x regions) scan should become a BVH/leaf lookup).

<a id="ADJ-028"></a>

### ADJ-028 · Composite objectives with sensor and state terms
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** `composite` currently accepts only free-stream-referenced wall kinds. Extend to sensors and state-dependent terms by summing `add_state_gradient` contributions with the chain factors, and to terms with different reference pressures in the streamed estimate (carry per-term constant). This gives SU2's `OPT_COMBINE_OBJECTIVE` (one adjoint for a weighted sum) for every kind.
- **SU2 reference:** `OBJECTIVE_FUNCTION` lists with `OBJECTIVE_WEIGHT`, `OPT_COMBINE_OBJECTIVE`; `TestCases/optimization_euler/multiobjective_wedge`.
- **Chex integration points:** `detail::EulerFunctionalSetup::initialize_composite`, `Chex_StreamedEmbeddedResidual.cpp`.

<a id="ADJ-029"></a>

### ADJ-029 · Custom objective expressions
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Composite objectives with sensor and state terms
- **Depends on (IDs):** [ADJ-028](#ADJ-028)
- **What to implement:** `kind = "expression"`, `expression = "CD + 10*max(0.4 - CL, 0)^2"` over named functionals; parse with the existing TOML expression grammar (constants/arithmetic already exist), evaluate, and differentiate symbolically/by forward dual numbers to get the chain factors applied to each term's weights (one adjoint). Useful for penalty-based constraint handling and KS aggregation.
- **SU2 reference:** `CUSTOM_OBJFUNC` (`ENUM_OBJECTIVE` 31), `TestCases/user_defined_functions`.
- **Chex integration points:** `src/parser/` expression evaluator, `Chex_EulerFunctional.cpp`.

<a id="ADJ-030"></a>

### ADJ-030 · Constraint aggregation functionals
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** Inverse-design surface pressure objective
- **Depends on (IDs):** [ADJ-026](#ADJ-026)
- **What to implement:** KS or p-norm aggregation of pointwise surface quantities (e.g. minimum Cp to limit suction peaks/cavitation inception on hydrofoils, maximum local Mach on the wall for shock strength), implemented as state-dependent wall functionals with `add_state_gradient`.
- **SU2 reference:** `STRESS_PENALTY` (KS for FEA), `MAXIMUM_HEATFLUX` (p-norm), `CUSTOM_OBJFUNC` with `fmax`.
- **Chex integration points:** `Chex_EulerFunctional.{H,cpp}`.

<a id="ADJ-031"></a>

### ✅ ADJ-031 · Internal-flow surface objectives
- **Status:** ✅ 2026-12-01: Upstream: `mass_flow` functional. Added in [chex PR #195](https://github.com/ankithadas/chex/pull/195): `total_pressure`, `total_pressure_recovery`, `flow_uniformity`, `momentum_distortion`, `pressure_drop` on powered components, with adjoint. Not done: domain-side variants; the functional uses the configured, not the steered, velocity.
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none (but requires inflow/outflow/engine boundary conditions, outside this audit)
- **What to implement:** Once Chex has mass-flow/total-pressure inflow and engine face BCs: mass flow, mass-averaged total pressure, uniformity, distortion, pressure drop over a named domain side or embedded patch, as state-dependent face functionals.
- **SU2 reference:** `SURFACE_MASSFLOW`, `SURFACE_TOTAL_PRESSURE`, `SURFACE_UNIFORMITY`, `SURFACE_MOM_DISTORTION`, `SURFACE_PRESSURE_DROP` (`ENUM_OBJECTIVE` 28–56), `CFlowOutput::SetAnalyzeSurface`.
- **Chex integration points:** `Chex_EulerFunctional.cpp`, `docs/theory/boundary-conditions.md` (subsonic outflow exists; no inflow).

<a id="ADJ-032"></a>

### ADJ-032 · Heat-equation functionals and adjoint
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Functionals for `chex_heat`: total heat flux through a patch, average temperature over a component/box. The two-point-flux Laplacian is symmetric, so the adjoint solve reuses CG/MG/HYPRE with a new RHS; add shape sensitivity through the cut-geometry tangent (face area/centroid derivatives enter the two-point flux) and adjoint-based adaptation for heat. Excellent cheap test-bed for the reverse geometry pass and for the design driver.
- **SU2 reference:** `TOTAL_HEATFLUX`, `AVG_TEMPERATURE`, `CDiscAdjSolver` for heat, `TestCases/disc_adj_heat`.
- **Chex integration points:** `src/solvers/heat/Chex_HeatSolver.{H,cpp}`, `app/chex_heat.cpp`, adaptation criterion hook (`docs/dev/adjoint-adaptation/extending.md`).

### E. Optimisation driver and workflow

<a id="ADJ-033"></a>

### ADJ-033 · Optimisation driver with design cache
- **Priority:** P0 (critical)
- **Difficulty:** L (1–3 months)
- **Depends on:** Design-variable abstraction and parameterisation Jacobian, Reverse-mode cut-cell geometry linearisation (all-vertex surface sensitivity), Distributed cut-cell sensitivity
- **Depends on (IDs):** [ADJ-002](#ADJ-002), [ADJ-014](#ADJ-014), [ADJ-004](#ADJ-004)
- **What to implement:** A Python package (`tools/chex_design/`) and/or C++ app `chex_design` providing: a project directory with one folder per design (surface, mesh refinement list, flow/adjoint checkpoints, functionals, gradients) and a cache keyed by DV vector so repeated evaluations are free; `obj_f`, `obj_df`, `con_ceq/cieq` and their gradients; DV scaling and bounds; SLSQP via SciPy as baseline plus pyOptSparse (SNOPT/IPOPT) adapters; objective/constraint definition in TOML (`[design.objective]`, `[[design.constraint]] function = "CL", type = ">=", value = 0.5, scale = ...`); restart from the project state; history CSV and per-iteration surface/sensitivity VTP. Function evaluation = write surface -> `chex_mesh`/`chex_euler` (or in-process via the Python API) -> functionals; gradient = adjoint per objective/constraint + reverse geometry + `jacobian_transpose`. Acceptance case: inviscid NACA0012 drag minimisation at M=0.8, alpha=1.25 with thickness and lift constraints (SU2 `steady_naca0012` analogue) and an ONERA M6 FFD case.
- **SU2 reference:** `SU2_PY/shape_optimization.py`, `SU2_PY/SU2/opt/project.py` (`Project`, `obj_f`, `obj_df`, `con_cieq`, design folders), `SU2_PY/SU2/opt/scipy_tools.py::scipy_slsqp`, `SU2_PY/SU2/eval/{functions,gradients,design}.py`, `SU2_PY/SU2/run/*.py`; `config_template.cfg` `OPT_OBJECTIVE`, `OPT_CONSTRAINT`, `OPT_GRADIENT_FACTOR`, `OPT_BOUND_UPPER/LOWER`, `OPT_ITERATIONS`, `OPT_ACCURACY`; `TestCases/optimization_euler/*`.
- **Chex integration points:** `app/` (new app or Python tool), `tools/`, `app/chex_euler.cpp` outputs (functional/gradient CSVs must be machine-readable and stable), `docs/user/` new design workflow page.

<a id="ADJ-034"></a>

### ADJ-034 · Python API bindings
- **Priority:** P2 (medium)
- **Difficulty:** L (1–3 months)
- **Depends on:** Optimisation driver with design cache
- **Depends on (IDs):** [ADJ-033](#ADJ-033)
- **Duplicate of:** [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** pybind11 module exposing: load config, set surface (numpy vertex array), build mesh (optionally on a given leaf set), solve flow (warm start from previous), solve adjoint(s), get functionals, get surface sensitivities, transfer state. Keeps Kokkos/MPI initialised across design iterations (avoids per-evaluation process start and GPU context cost), enables coupling with OpenMDAO/MPhys for aero-structural design.
- **SU2 reference:** `SU2_PY/pySU2` (`CSinglezoneDriver`/`CDiscAdjSinglezoneDriver` Python wrapper), `TestCases/py_wrapper`, `SU2_PY/FSI_tools`.
- **Chex integration points:** `src/driver/Chex_Application.H`, `Chex_MeshAcquisition.H`, `Chex_ProgramInputs.H`; MPI communicator injection via `ParallelContext`.

<a id="ADJ-035"></a>

### ADJ-035 · Warm start across non-nested design meshes
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **Duplicate of:** [MSH-026](05-meshing-parallel-io-infrastructure.md#MSH-026) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** `SolutionTransfer` requires every new leaf to be an old leaf or descendant. Between designs, the same base lattice is used but cut leaves, region splits, and possibly refinement change. Implement a general octree-to-octree transfer: for each new region find the old leaf containing (or ancestor/descendants overlapping) its centroid by `CellKey` lookup, choose the old region in that leaf whose fluid boundary contains the centroid (reuse the split-leaf parent-witness logic), and evaluate the old limited-linear reconstruction there; volume-weighted averaging when the old leaves are finer. Use it for flow and adjoint warm starts in the optimiser and for re-adaptation. Also preserve the adapted refinement request across designs (`leaves_in` already exists) with geometry-relative keys where the surface moved.
- **SU2 reference:** SU2 reuses restart files on the deformed same-topology mesh (`RESTART_SOL`, `SU2_PY/SU2/run/direct.py` restarts); no direct analogue.
- **Chex integration points:** `src/solvers/adaptation/Chex_SolutionTransfer.{H,cpp}` (`TransferPolicy`), `Chex_TransferState_K.H`, `Chex_DeviceRecordExchange.H` for cross-rank lookups.

<a id="ADJ-036"></a>

### ADJ-036 · Mesh adaptation in the design loop
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Optimisation driver with design cache, Warm start across non-nested design meshes
- **Depends on (IDs):** [MSH-026](05-meshing-parallel-io-infrastructure.md#MSH-026), [ADJ-033](#ADJ-033)
- **What to implement:** Driver policies following Nemec & Aftosmis (adjoint-based adaptive shape optimisation): (a) adapt the baseline to tolerance on the objective *and* constraint functionals (multi-functional adaptation exists), then (b) freeze the requested refinement list and re-mesh each design on it (geometry-relative re-anchoring of the list so refinement follows the moving surface), (c) re-adapt when the AWR error estimate of any functional exceeds a fraction of the current optimisation step's predicted improvement or every N iterations, and (d) report the error bar with every functional so the optimiser's convergence tolerance is never tighter than the discretisation error. Uses `chex_adapt` as a library rather than a program.
- **SU2 reference:** none in SU2 (no adaptation); Cart3D `aero.csh` + design framework is the model.
- **Chex integration points:** `app/chex_adapt.cpp` (`run_adapt` should become callable), `Chex_MeshAdaptation.{H,cpp}`, `adapt.leaves_in/out`.

<a id="ADJ-037"></a>

### ADJ-037 · Gradient-noise control for remeshed designs
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** Optimisation driver with design cache
- **Depends on (IDs):** [ADJ-033](#ADJ-033)
- **What to implement:** Policy and tooling: within a line search, re-cut on the reference leaf set (no refinement changes) so J(alpha) is smooth; between major iterations allow full re-mesh; measure noise by evaluating J at a few tiny perturbations (store in history); enforce flow/adjoint convergence tolerances tied to the optimiser tolerance; prefer DV scaling such that steps move vertices by a fraction of the minimum cut-leaf size. Document in a design-workflow user page.
- **SU2 reference:** `OPT_RELAX_FACTOR`, `OPT_LINE_SEARCH_BOUND`, `OPT_GRADIENT_FACTOR` (scaling knobs only).
- **Chex integration points:** driver; mesher fixed-leaf re-cut entry point (`recut_fixed_leaf_stencil` generalised to a production `LeafSetMesher` call).

<a id="ADJ-038"></a>

### ADJ-038 · Multipoint design
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Optimisation driver with design cache
- **Depends on (IDs):** [ADJ-033](#ADJ-033)
- **What to implement:** Weighted objectives/constraints over several flow conditions (Mach, alpha or fixed CL, sideslip), each with its own mesh (or shared adapted refinement), flow, adjoints, evaluated in parallel (separate MPI sub-communicators or job array). Config `[[design.point]] mach=..., alpha=..., weight=...`; functional names suffixed per point. Sensitivities summed with weights.
- **SU2 reference:** `MULTIPOINT_MACH_NUMBER`, `MULTIPOINT_AOA`, `MULTIPOINT_WEIGHT`, `MULTIPOINT_TARGET_CL`, `MULTIPOINT_MESH_FILENAME`; `SU2_PY/SU2/eval/functions.py::multipoint`, `gradients.py::multipoint`; `TestCases/optimization_euler/multipoint_naca0012`.
- **Chex integration points:** driver; `ParallelContext` splitting (`src/parallel/`).

<a id="ADJ-039"></a>

### ADJ-039 · Error-aware optimisation using corrected functionals
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Mesh adaptation in the design loop
- **Depends on (IDs):** [ADJ-036](#ADJ-036)
- **What to implement:** Research option: optimise the adjoint-corrected functional `J_corr` (available from the embedded estimate) instead of `J_H`, and use the error bar `E_J` in a trust-region acceptance test (accept a step only if the predicted improvement exceeds the combined error bars). Requires the gradient of `J_corr` (ignore second-order terms, or approximate) — document as approximate.
- **SU2 reference:** none.
- **Chex integration points:** `Chex_AdjointErrorEstimate.{H,cpp}`, driver.

<a id="ADJ-040"></a>

### ADJ-040 · Design tutorial and benchmark cases
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** Optimisation driver with design cache, Free-form deformation boxes on the triangulation, Analytic 2D airfoil design variables
- **Depends on (IDs):** [ADJ-016](#ADJ-016), [ADJ-033](#ADJ-033), [ADJ-017](#ADJ-017)
- **What to implement:** Add `cases/verification_validation/design/` with (1) 2D NACA0012 inviscid transonic drag minimisation with Hicks–Henne DVs and thickness constraint, (2) 2D inverse design to a target Cp, (3) ONERA M6 or a simple wing FFD drag minimisation at fixed CL, (4) a component-placement case (rigid DVs with intersection). Compare final drag and gradients with SU2 runs of `TestCases/optimization_euler/steady_naca0012` and `steady_oneram6` (documented reference numbers). Add short CTest smoke versions (2 optimiser iterations).
- **SU2 reference:** `TestCases/optimization_euler/{steady_naca0012,steady_oneram6,steady_inverse_design}`, `TestCases/Tutorials/design/*`.
- **Chex integration points:** `cases/`, `tests/python/`, `docs/user/tutorials/`.

### F. Adjoint solver extensions

<a id="ADJ-041"></a>

### ADJ-041 · Kernel-local forward AD for face and point Jacobians
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **Duplicate of:** [PHY-003](01-physics-and-solver-types.md#PHY-003) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** A `Dual<T, N>` forward-mode scalar (value + N tangents, `KOKKOS_INLINE_FUNCTION` everywhere, no heap) or adoption of Trilinos Sacado's Kokkos-aware SFad, and templating of the flux functions (`Chex_EulerFlux_K.H`), boundary ghost-state functions and limiter kernels on the scalar type. Use it to compute the per-face `dPhi/dU_L`, `dPhi/dU_R` blocks exactly (replace central differences in `m_face_blocks`), the boundary blocks, and the geometric partials `dPhi/dA`. Keep storage in float if desired but compute in double. Gains: no step-size sensitivity, exact `adjoint.verify` agreement, and every new flux/BC (and later viscous point terms) is adjoint-ready by construction. Benchmark register pressure on CUDA (N=5 tangents per side).
- **SU2 reference:** `Common/include/basic_types/ad_structure.hpp` (`AD::StartPreacc`, `SetPreaccIn`, `SetPreaccOut`, `EndPreacc` — local Jacobian preaccumulation around numerics), `externals/codi` (CoDiPack forward types `RealForward` used for `DIRECT_DIFF`).
- **Chex integration points:** `src/solvers/physics/Chex_EulerFlux_K.H`, `src/solvers/adjoint/Chex_EulerAdjointOperator.cpp` (face block construction), `src/base/` (new `Chex_Dual.H`). Compile-time cost and CUDA register spills are the risks.

<a id="ADJ-042"></a>

### ADJ-042 · Adjoint coverage for all residual features
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Kernel-local forward AD for face and point Jacobians
- **Depends on (IDs):** [PHY-003](01-physics-and-solver-types.md#PHY-003)
- **What to implement:** Extend `EulerAdjointOperator::supported` to third order (moment reconstruction), exact boundary constraint rows, non-`Full` reconstruction scopes, conservative quadratic, and wall quadrature, so the matrix-free path (device, scalable) covers every scheme and the host-bound coloured-FD path becomes a test oracle only. Each extension ships with `test_matrix_free_cases` entries and forward/reverse duality tests.
- **SU2 reference:** n/a (AD covers everything automatically) — this is the maintenance cost of the hand-derived route.
- **Chex integration points:** `Chex_EulerAdjointOperator.{H,cpp}`, `src/solvers/reconstruction/Chex_MomentReconstruction.H`, `Chex_FaceQuadrature.H`, `tests/solvers/Chex_AdjointTest.cpp`.

<a id="ADJ-043"></a>

### ADJ-043 · Adjoint consistency CI gate
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** A CTest label `adjoint-consistency` that, for a matrix of (flux, order, limiter, BC kinds, reconstruction modes, 2D/3D, Serial/OpenMP/CUDA, 1/2/4 ranks), runs the dot-product test, the directional-derivative test, and a functional-gradient test with hard tolerances (currently `adjoint.verify` only prints). Adds a policy: a new residual option must either pass or be added to `supported()`'s rejection list with a test that the rejection fires. Equivalent of SU2's tape test in spirit.
- **SU2 reference:** `CDiscAdjMultizoneDriver::TapeTest`, `TapeTestGatherErrors`, `CHECK_TAPE_TYPE`, `CHECK_TAPE_VARIABLES`; `TestCases/serial_regression_AD.py`, `parallel_regression_AD.py`.
- **Chex integration points:** `tests/solvers/Chex_AdjointTest.cpp`, CMake test labels, `.github/` workflows.

<a id="ADJ-044"></a>

### ADJ-044 · Multiple right-hand-side and recycled Krylov adjoint solves
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **Duplicate of:** [NUM-033](02-numerical-methods.md#NUM-033) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** With several objectives/constraints (often 3–10 in design), solve the adjoints together: share the linearisation and ILU (already shared?), and add either block GMRES or GCRO-DR subspace recycling across RHS and across optimisation iterations (operator changes slowly between designs). Measure iteration savings on the multi-functional adaptation cases.
- **SU2 reference:** `CSysSolve::FGCRODR_LinSolver` used in `CDiscAdjMultizoneDriver::KrylovInnerIters` (`FgcrodrMode::SAME_MAT`), `Common/src/linear_algebra/CSysSolve.cpp`.
- **Chex integration points:** `src/solvers/adjoint/Chex_EulerAdjoint.cpp` (`RegionGmres`), `app/chex_euler.cpp` objective loop, `app/chex_adapt.cpp`.

<a id="ADJ-045"></a>

### ADJ-045 · Quasi-Newton acceleration of the dual fixed-point iteration
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Offer SU2's inverse-least-squares quasi-Newton (IQN-ILS/Anderson) on the dual multigrid outer iteration as an alternative to the existing `acceleration_depth` residual minimisation; compare robustness on transonic cases where the dual RK-MG stalls.
- **SU2 reference:** `Common/include/toolboxes/CQuasiNewtonInvLeastSquares.hpp`, `CDiscAdjSinglezoneDriver::Run` (`fixPtCorrector`), `QUASI_NEWTON_NUM_SAMPLES`.
- **Chex integration points:** `src/solvers/multigrid/Chex_AdjointMultigrid.cpp`.

<a id="ADJ-046"></a>

### ADJ-046 · Device-resident distributed adjoint preconditioning
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** Native block ILU(0) is rank-local (iterations grow with ranks) and HYPRE GPU is "separate work". For production GPU adjoints: device block-ILU with level scheduling or ParILU (iterative ILU, GPU-friendly), block-Jacobi + dual multigrid preconditioner on device, and an overlapping additive-Schwarz option. Track GMRES iterations vs. rank count in the benchmark suite.
- **SU2 reference:** `DISCADJ_LIN_PREC` (ILU, JACOBI, LU_SGS), `Common/src/linear_algebra/CPreconditioner.cpp`.
- **Chex integration points:** `src/solvers/linalg/Chex_DistributedBlockMatrix.{H,cpp}` (`BlockIlu0`), `Chex_HypreBlockPreconditioner.cpp`, `chex_adjoint_ilu_benchmark`.

<a id="ADJ-047"></a>

### ADJ-047 · Adjoint robustness for transonic flows
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Limiter-consistent shape sensitivities at second order
- **Depends on (IDs):** [ADJ-007](#ADJ-007)
- **What to implement:** Diagnostics and fixes for adjoint stalls near shocks and sonic lines: monitoring of the adjoint field's growth near walls/shock feet, optional adjoint residual smoothing, first-order fallback rows near flagged cells, tighter ILU shift heuristics (`adjoint.ilu_shift` auto), and a regression set of hard cases (transonic NACA0012, RAE2822 inviscid, ONERA M6 at M=0.84).
- **SU2 reference:** `ADJ_JST_SENSOR_COEFF`, `CONV_NUM_METHOD_ADJFLOW`, `INCONSISTENT_DISC` (deliberately inconsistent dissipation for robustness — not recommended but instructive).
- **Chex integration points:** `Chex_EulerAdjoint.cpp`, `Chex_AdjointMultigrid.cpp`, `cases/verification_validation/`.

<a id="ADJ-048"></a>

### ADJ-048 · Adjoint restart files
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Write/read psi per functional in the flow-checkpoint format (versioned, rank-count independent, keyed by region) so `chex_euler` and the design driver can warm start adjoints across runs and restart after failures; include the functional spec hash to reject mismatches. (In-memory warm start already exists in `chex_adapt`.)
- **SU2 reference:** `SOLUTION_ADJ_FILENAME`, `RESTART_ADJ_FILENAME`, `CDiscAdjSolver::LoadRestart`.
- **Chex integration points:** `src/io/Chex_FlowCheckpoint.cpp`, `EulerAdjoint::set_initial_guess`.

<a id="ADJ-049"></a>

### ADJ-049 · Viscous adjoint (laminar Navier–Stokes)
- **Priority:** P1 (high)
- **Difficulty:** L (1–3 months)
- **Depends on:** Kernel-local forward AD for face and point Jacobians (and the reimplementation of viscous flow, outside this audit)
- **Depends on (IDs):** [PHY-003](01-physics-and-solver-types.md#PHY-003)
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-015](01-physics-and-solver-types.md#PHY-015). Master-backlog rating **P1 / L**.
- **What to implement:** When viscous terms return, design the viscous discretisation with its adjoint from day one: reverse pass for face-gradient viscous fluxes (average-plus-jump face gradients from cell gradients), the cut-wall viscous flux (wall-normal gradient model on cut cells, which is the hardest part), adiabatic/isothermal wall BC Jacobians, skin-friction and heat-flux functionals with `add_state_gradient`, and their geometry partials. Viscous objectives: drag including friction, heat flux.
- **SU2 reference:** `CAdjNSSolver.cpp` (continuous), discrete via AD of `CNSSolver`; options `FROZEN_VISC_CONT`; `TestCases/disc_adj_rans`, `TestCases/cont_adj_navierstokes`.
- **Chex integration points:** `src/solvers/euler/` (future NS), `Chex_EulerAdjointOperator.cpp` (new face kind), `Chex_EulerFunctional.cpp`.

<a id="ADJ-050"></a>

### ADJ-050 · Fully linearised turbulence-model adjoint (no frozen turbulence)
- **Priority:** P1 (high)
- **Difficulty:** XL (3+ months)
- **Depends on:** Viscous adjoint (laminar Navier–Stokes)
- **Depends on (IDs):** [ADJ-049](#ADJ-049)
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-040](01-physics-and-solver-types.md#PHY-040). Master-backlog rating **P1 / XL**. No frozen turbulence.
- **What to implement:** For the first RANS model (SA likely), a coupled mean-flow/turbulence adjoint: reverse passes for turbulence convection/diffusion/source terms, eddy-viscosity coupling into the mean-flow viscous flux, the turbulence-to-mean and mean-to-turbulence off-diagonal blocks, and **the wall-distance sensitivity**: on a cut-cell mesh `d(x)` is the distance to the triangulation, so `dd/dX_v` is analytic (closest-point on triangle/edge/vertex) and must enter both the residual adjoint and the shape sensitivity. Provide `adjoint.frozen_turbulence = false` default with `true` only for experiments, and document the known gradient errors of frozen turbulence. If strands carry the boundary layer, the turbulence adjoint must live on strands too.
- **SU2 reference:** `FROZEN_VISC_DISC = NO` (default), `CAdjTurbSolver.cpp` (continuous), `CTurbSASolver` differentiated by AD; `CGeometry::ComputeWallDistance` registered on tape for mesh sensitivities; `TestCases/disc_adj_rans`, `TestCases/optimization_rans`.
- **Chex integration points:** future turbulence solver, `Chex_EulerAdjointOperator`, wall-distance computation, `Chex_CutLinearization` reverse.

<a id="ADJ-051"></a>

### ADJ-051 · Strand and overset adjoint
- **Priority:** P2 (medium)
- **Difficulty:** XL (3+ months)
- **Depends on:** Reverse-mode cut-cell geometry linearisation (all-vertex surface sensitivity)
- **Depends on (IDs):** [ADJ-002](#ADJ-002)
- **What to implement:** Adjoint of the strand solver and the coupled Cartesian/strand system: transpose of overset interpolation (donor -> receiver becomes receiver -> donor scatter), hole/fringe rows, strand residual reverse pass, and geometry sensitivity through strand growth (strand roots move with surface vertices; pointing directions and the constrained elastic smoothing depend on the surface — linearise or freeze strand directions and document). Adjoint-based adaptation of the Cartesian part with strand error contributions. This is the path to viscous design on Chex.
- **SU2 reference:** none directly (SU2 multizone sliding-interface adjoint `CDiscAdjMultizoneDriver` cross terms is the closest structural analogue).
- **Chex integration points:** `docs/dev/strand/*`, strand solver sources, `chex_strand_euler`, overset interpolation code.

<a id="ADJ-052"></a>

### ADJ-052 · Unsteady adjoint with checkpointing
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** XL (3+ months)
- **Depends on:** none (requires time-accurate Euler, outside this audit)
- **What to implement:** When dual-time Euler exists: reverse time integration of the dual-time adjoint, binomial checkpointing (Revolve) of states to bound memory, time-averaged and windowed objectives (Hann, Hann-square, bump windows for faster convergence of periodic averages), and adjoint-based space-time adaptation as research follow-up.
- **SU2 reference:** `UNST_ADJOINT_ITER`, `WINDOW_FUNCTION`, `WINDOW_START_ITER`, `CDiscAdjMultizoneDriver::SetExternalToDualTimeDer`, `TestCases/disc_adj_euler/naca0012_pitching`, `TestCases/optimization_euler/pitching_naca64a010`.
- **Chex integration points:** `src/solvers/time/`, `src/solvers/adaptation/Chex_WindowedMean.H` (reuse window logic).

<a id="ADJ-053"></a>

### ADJ-053 · Multiphysics coupled adjoint (conjugate heat transfer)
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** L (1–3 months)
- **Depends on:** Heat-equation functionals and adjoint
- **Depends on (IDs):** [ADJ-032](#ADJ-032)
- **What to implement:** If fluid/solid conjugate heat transfer is added, a block Gauss–Seidel or monolithic Krylov adjoint with cross terms at the interface, mirroring SU2's multizone discrete adjoint structure.
- **SU2 reference:** `CDiscAdjMultizoneDriver::{InitializeCrossTerms,UpdateCrossTerm,HandleDataTransfer,KrylovInnerIters}`, `TestCases/coupled_cht`.
- **Chex integration points:** `src/solvers/heat/`, future coupling layer.

### G. Error estimation and adaptation

<a id="ADJ-054"></a>

### ADJ-054 · Anisotropic output-based adaptation
- **Priority:** P2 (medium)
- **Difficulty:** L (1–3 months)
- **Depends on:** none
- **What to implement:** The mesher already builds directional leaves (`refinement.anisotropic`, `Chex_DirectionalMesher`), but `chex_adapt` only requests isotropic splits. Add directional decisions: for each tagged leaf, choose the split mask from (a) per-direction embedded estimates (evaluate the AWR contribution of embedded meshes split along each axis separately — 3 extra streamed residuals in 3D, using the existing streamed machinery), or (b) a cheap proxy: the directional second differences (Hessian diagonal) of the adjoint-weighted residual or of the primal along each axis (Cart3D/Aftosmis–Berger directional refinement; SU2-branch metric idea restricted to axis-aligned). Respect `max_aspect_ratio` and per-axis balance. Needs `SolutionTransfer` for directional children and the embedded mesh definition for anisotropic working meshes (split once per active axis). Large payoff for shocks, wakes and sonic-boom signatures.
- **SU2 reference:** none on master; historical pyAMG/AMG branch (anisotropic metric from Hessian, goal-oriented metric). Literature: Loseille & Alauzet; Aftosmis & Berger AIAA 2002-0863 (directional refinement).
- **Chex integration points:** `src/solvers/adaptation/Chex_MeshAdaptation.{H,cpp}` (`refinement_keys` returning per-axis children), `Chex_StreamedEmbeddedResidual.cpp`, `Chex_SolutionTransfer.cpp`, `src/mesh/Chex_DirectionalMesher.*` (currently replicated host construction — scalability caveat).

<a id="ADJ-055"></a>

### ADJ-055 · Mesh coarsening in adaptation
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** Allow derefinement of previously adapted leaves whose error contribution is far below target (e.g. `r_k < lambda_coarsen`, all siblings agree, respecting geometric minimum levels and 2:1 balance), so meshes adapted for an earlier design/flow condition can relax. Transfer by conservative volume-weighted restriction (the agglomeration machinery already sums exactly). Config `adapt.coarsen_threshold`, `adapt.coarsen_cycles`.
- **SU2 reference:** none on master (metric remeshing implicitly coarsens).
- **Chex integration points:** `Chex_MeshAdaptation.cpp`, the requested-refinement list (`adapt.leaves_out` format), `Chex_SolutionTransfer.cpp` (restriction direction).

<a id="ADJ-056"></a>

### ADJ-056 · Feature-based metric criterion for comparison
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** A third `adapt.criterion = "hessian"`: compute a least-squares Hessian of a scalar (Mach, density, pressure) per region, form the interpolation-error estimate `e_k = h_k^2 |H_k|` (or `L_p` normalised, Loseille–Alauzet style), map to the existing refinement-parameter interface. Gives a direct comparison with SU2-branch/pyAMG-style feature-based adaptation and a fallback when an adjoint is unavailable (strands, early prototypes of new physics).
- **SU2 reference:** historical SU2 pyAMG branch (`mesh_adaptation_amg.py`, `ADAP_SENSOR`, `ADAP_COMPLEXITY`); not present in v8.6.0.
- **Chex integration points:** `docs/dev/adjoint-adaptation/extending.md` "Adding a refinement criterion"; `src/solvers/reconstruction/` (quadratic fit exists for moment interpolant).

<a id="ADJ-057"></a>

### ADJ-057 · Error-estimate effectivity verification suite
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Automated studies reporting effectivity `(J_h - J_H) / (J_corr - J_H)` and bound effectivity `|J_exact - J_H| / E` across uniform and adapted sequences, with `J_exact` from Richardson extrapolation or an analytic case (supersonic vortex, ellipsoid `C_L + C_D = 0`), for each interpolant (`linear`, `quadratic`, `moment`) and aggregation. Publish plots in docs and guard regressions in CI (slow label).
- **SU2 reference:** none.
- **Chex integration points:** `cases/verification_validation/adjoint_adaptation`, `tests/python/Chex_AdaptationAcceptanceTest.py`, `tools/` plotting.

<a id="ADJ-058"></a>

### ADJ-058 · Sensitivity error estimate
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** L (1–3 months)
- **Depends on:** Reverse-mode cut-cell geometry linearisation (all-vertex surface sensitivity), Mesh adaptation in the design loop
- **Depends on (IDs):** [ADJ-002](#ADJ-002), [ADJ-036](#ADJ-036)
- **What to implement:** Research: estimate discretisation error in `dJ/dalpha` (second-adjoint or embedded-mesh evaluation of the sensitivity) and use it to adapt for gradient accuracy, or at least to detect when a gradient's discretisation error exceeds its magnitude (common near optimum).
- **SU2 reference:** none.
- **Chex integration points:** `Chex_AdjointErrorEstimate.cpp`, `Chex_CutCellSensitivity.cpp`.

<a id="ADJ-059"></a>

### ADJ-059 · Device-resident marking
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** `tag_above` and `target_refinement_keys` use host mirrors and an all-gather of leaf scores. Replace with device sort/select (Kokkos sort, parallel scan) and a distributed selection (histogram-based threshold search with reductions instead of all-gathering every score), which removes an O(N) host gather at large rank counts.
- **SU2 reference:** none.
- **Chex integration points:** `src/solvers/adaptation/Chex_MeshAdaptation.cpp`.

<a id="ADJ-060"></a>

### ADJ-060 · Heat-solver adaptation
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** Heat-equation functionals and adjoint
- **Depends on (IDs):** [ADJ-032](#ADJ-032)
- **What to implement:** Route `chex_adapt` (or a sibling) to the heat solver with the AWR estimate on the embedded mesh; serves as a simple, symmetric verification case for adaptation plumbing and for students.
- **SU2 reference:** none.
- **Chex integration points:** `app/chex_adapt.cpp` solver abstraction, `src/solvers/heat/`.

### H. Outputs, documentation and UX

<a id="ADJ-061"></a>

### ADJ-061 · Gradient and design-history outputs
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** Design-variable abstraction and parameterisation Jacobian
- **Depends on (IDs):** [ADJ-014](#ADJ-014)
- **What to implement:** Stable, machine-readable outputs: `gradient.csv` (`functional,dv_name,dv_kind,value,derivative,explicit,adjoint_part`), `functionals.csv` with error bars, `design_history.csv` from the driver, and JSON sidecars for tooling. Include the current DV vector and a hash of surface + config so caches are safe.
- **SU2 reference:** `GRAD_OBJFUNC_FILENAME` (`of_grad`), `SU2_DEF` `OutputGradient`, `SU2_PY/SU2/io/state.py`, `history_project.csv`.
- **Chex integration points:** `app/chex_euler.cpp`, `src/io/`.

<a id="ADJ-062"></a>

### ADJ-062 · Adjoint field visualisation outputs
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** In `chex_euler`, write per-functional adjoint components (`adjoint_<name>_rho`, ...) and the adjoint-weighted residual indicator (even without adapting) to the volume VTU, plus surface adjoint on the EB VTP — standard diagnostics for checking adjoint correctness (e.g. reversed-flow structures, singular lines from trailing edges).
- **SU2 reference:** `VOLUME_ADJ_FILENAME`, `SURFACE_ADJ_FILENAME`, `CAdjFlowOutput`.
- **Chex integration points:** `app/chex_euler.cpp`, `src/io/Chex_VTK.H`, output config.

<a id="ADJ-063"></a>

### ADJ-063 · Design workflow documentation
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** Optimisation driver with design cache
- **Depends on (IDs):** [ADJ-033](#ADJ-033)
- **What to implement:** `docs/theory/shape-design.md` (Lagrangian, cut-cell geometry linearisation forward and reverse, parameterisations, why no mesh deformation is needed, remeshing noise), `docs/user/design-workflow.md` (end-to-end case), `docs/user/configuration/design.md` (all `[design]` keys), developer pages under `docs/dev/design/` mirroring the adjoint-adaptation section structure (files table, invariants, tests).
- **SU2 reference:** SU2 tutorials (`TestCases/Tutorials/design`), `config_template.cfg` design sections.
- **Chex integration points:** `docs/`, Sphinx toctrees, `last_verified`/`code_paths` front matter convention.

<a id="ADJ-064"></a>

### ADJ-064 · Freestream and shape sensitivity in chex_adapt
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Reverse-mode cut-cell geometry linearisation (all-vertex surface sensitivity)
- **Depends on (IDs):** [ADJ-002](#ADJ-002)
- **What to implement:** Let `chex_adapt` compute sensitivities on the final adapted mesh (it already has converged flow and adjoint there), avoiding a separate `chex_euler` restart; report sensitivities per cycle to show their mesh convergence (a useful design-readiness check).
- **SU2 reference:** none.
- **Chex integration points:** `app/chex_adapt.cpp` end of run, `Chex_FreeStreamSensitivity.cpp`, `Chex_CutCellSensitivity.cpp`.

---

## 3. Notes on priority ordering (suggested phases)

1. **Phase 1 (verify and scale sensitivities):** Finite-difference remesh gradient check driver; Analytic geometric partial of the residual; Batched multi-direction forward shape tangents; Adjoint consistency CI gate.
2. **Phase 2 (all-vertex gradients):** Reverse-mode cut-cell geometry linearisation; Distributed cut-cell sensitivity; Surface sensitivity output; Limiter-consistent shape sensitivities; Kernel-local forward AD.
3. **Phase 3 (design):** Design-variable abstraction; rigid/FFD/airfoil/mode DVs; Exact geometric functionals; Fixed-lift mode; Optimisation driver; Warm start across non-nested meshes; Gradient-noise control; tutorials/benchmarks.
4. **Phase 4 (adaptive design and breadth):** Mesh adaptation in the design loop; Linearised component intersection; inverse Cp; reconstructed sensors; multipoint; Sobolev smoothing; anisotropic output-based adaptation; coarsening.
5. **Phase 5 (physics):** Viscous adjoint, fully linearised turbulence adjoint, strand/overset adjoint, unsteady adjoint — each gated on the corresponding primal capability.
