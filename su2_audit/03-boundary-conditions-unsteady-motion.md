# SU2 → Chex audit: boundary conditions, operating modes, unsteady & moving bodies, propulsion, turbomachinery, multizone coupling

> Part of the [SU2 → Chex gap audit](README.md). Area code **BND**. Item IDs are stable references used by the master backlog.


Scope of this audit: boundary conditions; free-stream/operating modes (fixed CL, sweeps); unsteady and moving-body
capability (rigid motion, rotating frames, gusts, harmonic balance, sliding/overset motion); turbomachinery; actuator
disks and propulsion BCs; multizone/multiphysics coupling. Out of scope (other agents): viscous/turbulence physics,
spatial schemes, linear solvers, adjoint/design, I/O. Where an item touches those, it is cross-referenced, not designed.

Sources read. Chex: `README.md`, `CONTEXT.md`, `docs/theory/{boundary-conditions,euler-equations,overset-coupling}.md`,
`docs/dev/euler-spatial/{boundary-conditions,walls,state-and-gas-model}.md`, `docs/dev/mesh/boundary-patches.md`,
`docs/dev/strand/overview.md`, `docs/user/configuration/{euler,euler-output,euler-solvers,heat,strand-flow,adjoint}.md`,
`src/solvers/euler/Chex_EulerConfigTables.H` (`EulerBoundaryKind`), `src/solvers/adaptation/Chex_SolutionTransfer.H`,
`src/parser/Chex_Expression.H`. SU2: `config_template.cfg`; `SU2_CFD/src/solvers/CEulerSolver.cpp` (BC_* and
propulsion/turbo/fixed-CL code); `SU2_CFD/include/solvers/CFVMFlowSolverBase.inl` (BC_Sym_Plane, BC_Periodic,
BC_Fluid_Interface, BC_Custom, SetResidual_DualTime); `SU2_CFD/src/iteration/CFluidIteration.cpp` (gust, fixed-CL
monitor, aeroelastic); `Common/src/grid_movement/CVolumetricMovement.cpp` (Rigid_*); `Common/src/geometry/CGeometry.cpp`
(SetRotationalVelocity, SetTranslationalVelocity, SetGridVelocity); `SU2_CFD/src/drivers/{CDriver,CMultizoneDriver,
CSinglezoneDriver}.cpp` (CHBDriver); `Common/src/interface_interpolation/*`; `SU2_CFD/src/interfaces/*`;
`SU2_CFD/include/numerics/flow/flow_sources.hpp`; `SU2_CFD/include/drivers/CDriverBase.hpp` (python API).

---

## 1. Core differences

### 1.1 Philosophy

**SU2** is an unstructured, vertex-centred (median-dual) code whose boundary conditions are attached to user-named
*markers* that come from the mesh file. Every BC is a function `BC_<Kind>(geometry, solver, numerics, config, marker)`
looping over the marker's vertices, building a ghost/boundary state (usually by characteristic or Riemann-invariant
reasoning) and calling the convective numerics, plus its own Jacobian contribution. Because the mesh is arbitrary,
any surface can carry any condition: inlets, outlets, engine faces, actuator disks (as two coincident internal
markers), periodic pairs, mixing-plane interfaces, sliding interfaces. Moving-body capability comes from the ALE
formulation with a grid-velocity field on every node (rigid motion, rotating frames, deforming meshes via linear
elasticity/RBF) and dual-time stepping with a GCL-consistent volume source; time-periodic flows also via harmonic
balance. Multiphysics is a zone/interface framework (`CMultizoneDriver`, `CInterface` subclasses,
`CInterpolator` family) plus a Python wrapper (pysu2) used for FSI and preCICE coupling.

**Chex** is a Cart3D-style Cartesian octree with *exact* cut cells. The boundary set is structurally restricted:
the six sides of the domain box (`BoundaryPatch::DomainSide`), the walls of each geometry component
(`BoundaryPatch::Surface(component)`), and untagged walls. The patch identity is robust (never derived from geometry
tolerances, survives repartition/coarsening/restart), and every BC is a ghost state fed through the *same* two-state
numerical flux (a carefully argued design: free-stream preservation to the bit, upwind dissipation at every
boundary, no undamped FAS loops). But the BC menu is small: `freestream` (non-characteristic), `exact`
(characteristic against a posed analytic state — effectively the Riemann-invariant far field when the problem is
uniform), `symmetry`, `outflow` (back pressure with outgoing acoustic invariant), `extrapolate`, and `Coupled`
(overset/strand-join). **Every embedded wall is a slip wall**; there is no way today to make a geometry component an
inlet, exhaust, fan face or actuator disk. There is **no periodic connectivity** in the mesher, **no time-accurate
integration at all** in the Euler solver ("There is no time-accurate integration", theory/euler-equations.md), no
grid velocity / ALE, no rotating frame, no fixed-CL, no sweep driver, no propulsion or turbomachinery features, and
the strand/overset connectivity is computed once for static bodies.

### 1.2 Where Chex leads (be honest)

| Area | Chex | SU2 |
|---|---|---|
| Geometry-to-mesh | Automatic exact cut-cell octree from watertight triangulations, component intersection (`chex_intersect`), no mesh file needed | Requires an externally generated body-fitted mesh; markers come from the mesher |
| Overset | Strand near-body + Cartesian off-body, implicit hole cutting, regular fringe, convex barycentric (unit-gain) interpolation, exchange / lockstep-FAS (Henshaw coarse-grid coupling) / composite Newton outer solvers; *conservative join* alternative | **No overset/chimera at all.** Relative motion only via sliding-mesh interfaces (`CSlidingMesh`) between zones |
| BC design rigor | Every ghost state is a correction to the interior; satisfied interior is its own ghost to the bit; boundary stability tests (`Chex_EulerBoundaryStabilityTest.cpp`) | BCs built ad hoc per marker; many BCs (e.g. engine inflow, actdisk) are heuristic damped iterations |
| Patch identity | Topological, invariant under repartition/coarsening; coarse-level patch-preserving agglomeration | Per-marker vertex lists; MG agglomeration respects markers too |
| Output-based adaptation | Adjoint-weighted cut-cell adaptation (`chex_adapt`) with conservative solution transfer | Not in mainline SU2 (no anisotropic/goal-oriented adaptation built in) |
| Free-stream derivatives | `adjoint.xsensit` gives dJ/dM, dJ/dα, dJ/dβ — directly usable for a Newton fixed-CL update | Fixed-CL estimates dCL/dα by finite differences at the end of the run (`ITER_DCL_DALPHA`) |
| GPU | Kokkos Serial/OpenMP/CUDA for mesher-adjacent solver, adjoint, strand solve | CPU (MPI+OpenMP; some SIMD), no GPU path for these features |

These leads shape the roadmap: moving bodies in Chex should **ride on the overset/strand infrastructure** (where SU2
has nothing comparable) and on **body-fixed non-inertial frames** (which need no re-cutting), with true moving cut
boundaries a later, research-grade item.

### 1.3 Boundary conditions

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Slip wall (Euler) | `MARKER_EULER` → `BC_Euler_Wall` = `BC_Sym_Plane` (CFVMFlowSolverBase.inl); grid-velocity aware | Embedded wall: mirror state through two-state flux (`wall_flux=riemann`), `pressure`, `average` | Chex wall treatment is more carefully damped; no wall velocity support |
| Symmetry plane | `MARKER_SYM` (same as Euler wall), arbitrary surface | Box side only (`symmetry`) | Chex cannot put a symmetry plane on an embedded component |
| Far field (characteristic) | `MARKER_FAR` → `BC_Far_Field`: Riemann invariants R± = u·n ± 2c/(γ−1), entropy & tangential velocity from upwind side; grid-velocity corrected | `exact` with `problem.kind=uniform` + `exact_boundary=characteristic` (`characteristic_ghost`) is equivalent; `freestream` is full-state (non-characteristic) | Parity in substance; naming and default differ (default is non-characteristic `freestream`) |
| Subsonic outlet, static pressure | `MARKER_OUTLET` → `BC_Outlet` | Box side `outflow` + global `euler.back_pressure` | Chex: one back pressure for all outlets; no per-patch value |
| Subsonic inlet, total conditions | `MARKER_INLET`, `INLET_TYPE=TOTAL_CONDITIONS` → `BC_Inlet` (Pt, Tt, direction; R+ extrapolated) | **Missing** | Needed for any internal flow / nozzle / duct / powered nacelle |
| Mass-flow inlet | `INLET_TYPE=MASS_FLOW` (ρ, |V|, direction) | **Missing** | |
| Inlet profile from file | `SPECIFIED_INLET_PROFILE`, `CMarkerProfileReaderFVM`, spanwise interpolation (`INLET_INTERPOLATION_FUNCTION`) | **Missing** | |
| Supersonic inlet | `MARKER_SUPERSONIC_INLET` (T, p, V) | Partly: `freestream`/`exact` sides when the posed state is supersonic | Only the global free stream / one analytic problem |
| Supersonic outlet | `MARKER_SUPERSONIC_OUTLET` (extrapolate) | `extrapolate`; `outflow` degenerates correctly | Parity |
| Generic Riemann BC family | `MARKER_RIEMANN` → `BC_Riemann` kinds: TOTAL_CONDITIONS_PT, DENSITY_VELOCITY, STATIC_PRESSURE, STATIC_SUPERSONIC_INFLOW_PT/PD, MIXING_IN/OUT, RADIAL_EQUILIBRIUM | **Missing** | |
| Non-reflecting (Giles) | `MARKER_GILES` → `PreprocessBC_Giles`, `BC_Giles`, spatial Fourier, MASS_FLOW_OUTLET, relaxation factors | **Missing** (Chex `outflow` is locally non-reflecting 1-D) | |
| Outlet with target mass flow | Giles `MASS_FLOW_OUTLET`; incompressible `MARKER_OUTLET` mass-flow target; engine `FAN_FACE_MDOT` | **Missing** | |
| Periodic (translational / rotational) | `MARKER_PERIODIC` (rotation centre, angles, translation), `BC_Periodic` via periodic halo comm | **Missing** (no periodic connectivity in mesher; `Chex_EulerConfigTables.H` comment) | Translational periodicity is natural for an octree; rotational is not |
| Streamwise periodic (driven) | `KIND_STREAMWISE_PERIODIC` PRESSURE_DROP / MASSFLOW (incompressible) | **Missing** | |
| Moving wall / wall velocity | `MARKER_MOVING`, `SURFACE_MOVEMENT=MOVING_WALL`, `MARKER_SHROUD` | **Missing** | |
| Engine inflow (fan face) | `MARKER_ENGINE_INFLOW`, `ENGINE_INFLOW_TYPE` FAN_FACE_MACH/PRESSURE/MDOT, damped pressure iteration (`BC_Engine_Inflow`) | **Missing** | Embedded-component BC in Chex |
| Engine exhaust | `MARKER_ENGINE_EXHAUST` (Tt, Pt), `ENGINE_EXHAUST_TO_INLET` | **Missing** | |
| Actuator disk | `MARKER_ACTDISK` (double internal surface), `ACTDISK_TYPE` VARIABLES_JUMP / BC_THRUST / DRAG_MINUS_THRUST / VARIABLE_LOAD / BLADE_ELEMENT; `BC_ActDisk`, `BC_ActDisk_VariableLoad`, `SetActDisk_BCThrust`, `ReadActDisk_InputFile`, `SetActDisk_BEM_VLAD`, `Set_MPI_ActDisk` | **Missing** | Zero-thickness surfaces are not part of the watertight cut-cell model; source-term disks fit better |
| Near-field / equivalent area | `MARKER_NEARFIELD`, `EQUIV_AREA` | Line sensors only (`[[euler.sensor]] line_pressure`) | Sonic-boom signature; overlaps I/O agent |
| Internal / interface | `MARKER_INTERNAL`, `MARKER_FLUID_INTERFACE` (`BC_Fluid_Interface`), `MARKER_ZONE_INTERFACE` | `Coupled` face kind (strand join, overset); `coupled_walls` not readable from TOML | |
| Custom / Python BC | `MARKER_CUSTOM` (`BC_Custom`), `MARKER_PYTHON_CUSTOM`, python `SetMarkerCustomInletFlowVar*` | **Missing**; but Chex has an expression parser (`Chex_Expression.H`) | |
| Wall thermal (heat flux / isothermal / heat transfer / CHT) | `BC_HeatFlux_Wall`, `BC_Isothermal_Wall`, `BC_HeatTransfer_Wall`, `BC_ConjugateHeat_Interface` (CNSSolver.cpp) | Heat solver only (fixed T or adiabatic); flow is inviscid | Depends on viscous work (other agent) |
| BC ramps | `RAMP_OUTLET`, `RAMP_MOTION_FRAME`, `RAMP_OUTLET_COEFF` | **Missing** | |
| Region initialisation | `SUBSONIC_ENGINE` cylinder init | `initial = problem | free_stream` | |

### 1.4 Operating modes

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Free stream spec | Mach/AoA/sideslip, `FREESTREAM_OPTION` (T or ρ), Reynolds, `REF_DIMENSIONALIZATION` | density, pressure, velocity or mach/alpha/beta; nothing non-dimensionalised | Chex lacks T/altitude spec |
| Fixed-CL | `FIXED_CL_MODE`, `TARGET_CL`, `DCL_DALPHA`, `UPDATE_AOA_ITER_LIMIT`, `ITER_DCL_DALPHA`, `EVAL_DOF_DCX`, `DCD_DCL_VALUE` (CEulerSolver::SetFarfield_AoA, FixedCL_Convergence; CFluidIteration::MonitorFixed_CL) | **Missing** | Chex `xsensit` can provide exact dCL/dα |
| Polar / sweep | `SU2_PY/compute_polar.py` (scripted restarts) | **Missing** (only `--set` overrides) | Cut-cell mesh is α-independent → cheap warm-started sweeps |
| Thrust / power targets | `BC_THRUST`, `DRAG_MINUS_THRUST`, `UPDATE_BCTHRUST`, `NETTHRUST_DBCTHRUST` | **Missing** | |
| Body force / gravity | `BODY_FORCE`, `CSourceBodyForce`, `CSourceGravity` | **Missing** | |
| Axisymmetric | `AXISYMMETRIC`, `CSourceAxisymmetric_Flow` | **Missing** (2D is planar only) | Exact region moments make this attractive in Chex |
| Vorticity confinement | `VORTICITY_CONFINEMENT`, `CSourceVorticityConfinement` | **Missing** | |
| Steady rotating frame | `GRID_MOVEMENT=ROTATING_FRAME`, `CSourceRotatingFrame_Flow`, `SetRotatingFrame_GCL` | **Missing** | |
| Steady translation | `STEADY_TRANSLATION`, `MACH_MOTION` | **Missing** | |

### 1.5 Unsteady & moving bodies

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Physical time stepping | `TIME_MARCHING` = TIME_STEPPING / DUAL_TIME_STEPPING-1ST/2ND; `TIME_STEP`, `MAX_TIME`, `UNST_CFL_NUMBER`, `INNER_ITER`; `SetResidual_DualTime` | **None** (steady only; heat solver has implicit Euler transient) | Foundational gap |
| GCL / ALE | Edge-based GCL in `SetResidual_DualTime` (dynamic grid), grid velocities in every flux & BC | **None** | |
| Rigid motion | `RIGID_MOTION` (rotation, pitching, plunging, translation: `Rigid_Rotation/Pitching/Plunging/Translation`) | **None** | Chex can do this without re-cut in a body-fixed frame |
| Deforming mesh | linear elasticity / RBF volumetric movement, FFD | N/A (cut-cell: re-cut) | |
| Gust | `WIND_GUST`, `GUST_TYPE` TOP_HAT/SINE/ONE_M_COSINE/VORTEX/EOG via field velocity method (`CFluidIteration::SetWind_GustField`) | **None** | |
| Aeroelastic | Typical-section pitch/plunge (`SetDualTime_Aeroelastic`, `AeroelasticDeform`), FSI via multizone or pysu2 | **None** | |
| Harmonic balance | `CHBDriver` (`SetHarmonicBalance`, `StabilizeHarmonicBalance`), `TIME_INSTANCES`, `OMEGA_HB`, `HB_PRECONDITION` | **None** | |
| Sliding mesh | `CSlidingMesh`, `CSlidingInterface` | **None** | Overset is Chex's natural route |
| Overset with motion | **None** | Static overset only (connectivity once; single rank, host) | Biggest strategic opportunity for Chex |
| Moving embedded boundary | N/A | **None** | Research-grade (cell clearing/covering, SRD) |
| Time averaging | `WINDOW_START_ITER`, `WINDOW_FUNCTION` | `Chex_WindowedMean.H` exists for adaptation estimates only | |

### 1.6 Propulsion, turbomachinery, multizone

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Engine performance | `GetPower_Properties` (mass flow, MFR, ram drag, gross/net thrust, power, distortion `DISTORTION_RACK`) | **None** | |
| Turbo performance | `CTurboOutput`, `CTurboIteration`, `TURBO_PERF_KIND`, mixed-out averaging (`MixedOut_Average`, `TurboAverageProcess`) | **None** | Low priority for a cut-cell external-aero code |
| Mixing plane | `CMixingPlane` interpolator, `CMixingPlaneInterface`, `MARKER_MIXINGPLANE_INTERFACE` | **None** | |
| Multizone driver | `CMultizoneDriver` (block Gauss–Seidel `RunGaussSeidel`, Jacobi `RunJacobi`, `TransferData`, `OuterConvergence`) | `CoupledEulerSolver` (strand ↔ octree only) with exchange/lockstep/Newton | Chex's coupled solver is more sophisticated but special-purpose |
| Interface interpolation | `CNearestNeighbor`, `CIsoparametric`, `CRadialBasisFunction`, `CMirror`, `CSlidingMesh`, `CMixingPlane` | Overset barycentric donor stencils (`Chex_OversetTransfer.H`) | |
| CHT | `MARKER_CHT_INTERFACE`, `CConjugateHeatInterface` | Separate heat solver, no coupling | Needs viscous flow first |
| FSI / Python | pysu2 (`CDriverBase`: marker coords, loads, `SetMarkerCustomInletFlowVar*`, rotation rates), preCICE adapters, `fsi_computation.py` | **None** | |

---

## 2. Roadmap items

Ordering: infrastructure → BCs → propulsion → operating modes → unsteady/motion → turbomachinery → coupling.
Priorities assume Chex's target is external aerodynamics (Cart3D niche) first, internal/powered flow second,
turbomachinery last.

<a id="BND-001"></a>

### ✅ BND-001 · Per-component BC assignment on embedded surfaces
- **Status:** ✅ 2026-12-01: Upstream: `[[euler.surface_bc]]` (chex #150, #152) applies state, stagnation, back_pressure, velocity and mass_flow conditions to named geometry components.
- **Priority:** P0
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Let each geometry component (already a distinct `BoundaryPatch::Surface(component)`) carry any boundary condition, not only the slip wall. Add a `[[euler.surface_boundary]]` (array of tables) with `component = N` (or a list / name from the geometry file) and `kind = "wall" | "symmetry" | "outflow" | "inlet_total" | "inlet_massflow" | "supersonic_inlet" | "fan_face" | "exhaust" | "extrapolate" | ...` plus kind-specific parameters. In `EulerResidualKernels::initialize`, extend the patch-resolution lambda so a surface-component face maps to the configured `EulerBoundaryKind` instead of unconditionally `Wall`; split such faces out of `WallGroup` into a new "embedded-boundary" group (or let the domain kernel handle any non-wall face, which already uses the generic ghost-through-flux path). Faces of non-wall kinds must be excluded from wall force integration (or integrated separately as "momentum flux through inlet/exhaust" for thrust bookkeeping). Tests: free-stream preservation on a sphere whose component is switched to `freestream`/`exact` (uniform flow passes through unchanged), duct with inlet/outlet caps as separate components, coarsening preserves per-component kinds (already guaranteed by patch-preserving agglomeration). This is how Cart3D does powered boundary conditions (inflow/outflow on component faces of the closed triangulation) and is the enabling change for every internal-flow and propulsion item below.
- **SU2 reference:** `config_template.cfg` MARKER_* section; marker→BC dispatch in `SU2_CFD/src/integration/CIntegration.cpp` (`Space_Integration` switch over `GetMarker_All_KindBC`).
- **Chex integration points:** `src/solvers/euler/Chex_EulerConfig.{H,cpp}` (new table, validation), `Chex_EulerConfigTables.H` (`EulerBoundaryKind`), `Chex_EulerSolver.cpp` (`initialize`, groups), `Chex_EulerFaceEval_K.H` (route cut-surface faces to `domain`-style evaluation with the cut face's measure vector), `Chex_EulerFaceFlux.cpp`, loads in `src/solvers/adjoint/Chex_EulerFunctional.H` (exclude non-wall components from CL/CD or report separately), `Chex_EulerCompactJacobian.cpp` and `src/solvers/adjoint/Chex_EulerAdjointOperator.cpp` (linearisation per kind), strand solver (`src/solvers/strand/Chex_StrandEuler.cpp`) must at least refuse non-wall components when strands are grown from them (strands should not grow from an inlet cap). Cut-cell caveat: inlet/exhaust caps are flat faces cut through possibly tiny cut cells — the volume-fraction `average_kappa` safeguards apply; GPU: condition byte per face is already device-resident.

<a id="BND-002"></a>

### ✅ BND-002 · Per-patch boundary parameters and patch-integrated reductions
- **Status:** ✅ 2026-12-01: Upstream: `[[euler.surface_bc]]` (chex #150, #152) takes per-component parameters; `EulerSurfaceFlows` integrates mass, momentum and energy per component, and `component_<id>_mass_flow` joins the loads columns.
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** Per-component BC assignment on embedded surfaces
- **Depends on (IDs):** [BND-001](#BND-001)
- **What to implement:** Replace the single global `euler.back_pressure` with per-patch parameter records: a small device array `BoundaryParams[patch_code]` (struct of p_b, Pt, Tt, flow direction, ṁ target, ρ, V, relaxation factors, current iterated values) indexed by `BoundaryPatch::code()`. Add a host-side reduction utility that integrates over all faces of a patch (owned faces only, `face_owner < owned_region_count`) the mass flux ṁ = Σ ρu·A, area, area-/mass-averaged p, Pt, Tt, Mach, momentum flux — the building block for every target-mass-flow, fan-face-Mach, thrust and engine-performance item. Expose these as history columns. Tests: mass conservation through a duct (ṁ_in + ṁ_out = 0 to round-off at convergence), MPI invariance of the reductions.
- **SU2 reference:** `CEulerSolver::GetPower_Properties`; `CFlowOutput` marker-analyze (`MARKER_ANALYZE`, `MARKER_ANALYZE_AVERAGE`); `CConfig::GetInflow_Pressure/GetInflow_Mach` per-marker stored iterates.
- **Chex integration points:** `Chex_EulerConfig`, `Chex_EulerSolver.cpp`, `src/solvers/euler/Chex_EulerPostprocess.cpp` (reductions, history), `Chex_ParallelFor.H` reductions; parameters captured by value in kernels (as `free_stream()` is). Domain-side patches get the same per-side parameters (e.g. `xhi` back pressure distinct from `yhi`).

<a id="BND-003"></a>

### BND-003 · Characteristic far field as a named, default-able condition
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Today the characteristic far field exists only as `exact` + `problem.kind = uniform` + `exact_boundary = characteristic`, while the default `freestream` is the full-state (non-characteristic) condition the docs warn against. Add `kind = "characteristic"` (alias `riemann_farfield`) that builds the ghost from R⁺/R⁻ of the free stream and interior (SU2 `BC_Far_Field`: R± = u·n ± 2c/(γ−1), entropy and tangential velocity from the upwind side, supersonic faces take one side whole), with an optional grid-velocity correction Qn = V∞·n − w·n for later ALE work. Consider making it the documented default for external flow. Tests: reuse `characteristic_ghost` tests; uniform-flow preservation; reflection test of an acoustic pulse.
- **SU2 reference:** `SU2_CFD/src/solvers/CEulerSolver.cpp` `CEulerSolver::BC_Far_Field`.
- **Chex integration points:** `Chex_EulerFlux_K.H` (`characteristic_ghost` already exists — reuse with the free stream as the exact state), `Chex_EulerConfig.cpp` (`kBoundaryKinds`), compact Jacobian & adjoint operator (already handle `Exact` characteristic — share code). Strand standalone envelope far field should use the same ghost.

<a id="BND-004"></a>

### BND-004 · 2D far-field point-vortex correction
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Characteristic far field as a named, default-able condition
- **Depends on (IDs):** [BND-003](#BND-003)
- **What to implement:** (Not in SU2; standard in Cart3D/FUN3D.) For 2D lifting cases on modest domains, correct the far-field velocity with the compressible point-vortex field of circulation Γ = ½ CL c V∞ (Thomas & Salas 1986): u_far = V∞ + Γ β/(2π r) · f(θ, M), with pressure/density from isentropic relations; Γ updated each iteration from the current lift. Reduces domain-size sensitivity of CL/CD for airfoil validation. Tests: CL independence from domain size for NACA 0012 subsonic.
- **SU2 reference:** none (SU2 lacks it); cite FUN3D/Cart3D practice.
- **Chex integration points:** `Chex_AnalyticState_K.H` (a new `point_vortex_farfield` problem kind evaluated per quadrature point via the `Exact` path), loads from `Chex_EulerFunctional`; adjoint: Γ depends on CL — either freeze in adjoint or add the coupling term.

<a id="BND-005"></a>

### ✅ BND-005 · Subsonic total-pressure / total-temperature inlet
- **Status:** ✅ 2026-12-01: Upstream: `stagnation` (Cart3D `PowerStagBC`) in `[[euler.surface_bc]]` (chex #150, #152): p_t, T_t, inflow along the component normal.
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** Per-component BC assignment on embedded surfaces; Per-patch boundary parameters and patch-integrated reductions
- **Depends on (IDs):** [BND-002](#BND-002), [BND-001](#BND-001)
- **What to implement:** Ghost from imposed Pt, Tt and flow direction d (unit vector, or "normal" flag like SU2 `INLET_USE_NORMAL`), with the outgoing invariant R⁺ = u_i·n_in − 2c_i/(γ−1) (sign per inward normal) extrapolated from the interior; solve the quadratic for |V| from the total enthalpy H_t = c_pT_t and R⁺ (SU2's formulation: `BC_Inlet` TOTAL_CONDITIONS), then T = T_t − V²/(2c_p), p = P_t (T/T_t)^{γ/(γ−1)}. Write as a correction to the interior so a satisfied state is its own ghost (Chex invariant). Handle reverse flow robustly (clip to zero inflow velocity / switch to outflow ghost). Config: `kind = "inlet_total"`, `total_pressure`, `total_temperature` (or `total_density`), `direction`. Tests: 1-D nozzle (quasi-1D exact solution via cut-cell converging-diverging duct), uniform-state preservation, adjoint consistency (dual-consistency of the BC linearisation).
- **SU2 reference:** `CEulerSolver::BC_Inlet` (`INLET_TYPE::TOTAL_CONDITIONS` branch, ~line 7227); `BC_Riemann` `TOTAL_CONDITIONS_PT`.
- **Chex integration points:** new `inlet_total_ghost` in `src/solvers/physics/Chex_EulerFlux_K.H`; `EulerFaceEvaluator::domain` case; Jacobian (`Chex_EulerJacobian_K.H`, `Chex_EulerCompactJacobian.cpp`, Van Leer helpers), adjoint operator. Needs γ, R from `GasModel` (Tt requires `gas_constant` to be meaningful — currently only used for output; document unit consistency).

<a id="BND-006"></a>

### ✅ BND-006 · Mass-flow inlet
- **Status:** ✅ 2026-12-01: Upstream: `mass_flow` (Cart3D `PowerMFRBC`) in `[[euler.surface_bc]]` (chex #150, #152).
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Subsonic total-pressure / total-temperature inlet
- **Depends on (IDs):** [BND-005](#BND-005)
- **What to implement:** Two variants: (a) SU2 style `INLET_TYPE=MASS_FLOW` — impose ρ and |V| along d, extrapolate pressure via R⁺; (b) a target-ṁ inlet that iterates Pt (damped secant on the patch-integrated ṁ) so the user gives ṁ and Tt directly, which is what engineers usually know. Use the per-patch iterate storage; update every `bc_update_interval` iterations (SU2 `BC_EVAL_FREQ`). Tests: duct with prescribed ṁ reaches target to tolerance; MPI invariance.
- **SU2 reference:** `CEulerSolver::BC_Inlet` (`INLET_TYPE::MASS_FLOW`, ~line 7352).
- **Chex integration points:** as for the total inlet; solver-session hook for between-cycle BC updates (`src/solvers/time/Chex_EulerSolveSession.cpp`); multigrid: coarse levels must use the fine-level iterate (freeze within a cycle) to keep FAS consistent.

<a id="BND-007"></a>

### ✅ BND-007 · Supersonic inlet with per-patch primitive state
- **Status:** ✅ 2026-12-01: Components: `state` (`SurfBC`) in `[[euler.surface_bc]]` (upstream #150, #152). Domain sides: `state` / `supersonic_inlet` with `[euler.boundary.state.<side>]` in [chex PR #191](https://github.com/ankithadas/chex/pull/191), two-state flux as far field, through the compact Jacobian, adjoint and multigrid.
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Per-component BC assignment on embedded surfaces
- **Depends on (IDs):** [BND-001](#BND-001)
- **What to implement:** `kind = "supersonic_inlet"` with (T or ρ, p, V) per patch, imposed whole (all characteristics incoming). Abort/warn if the normal Mach on any face is subsonic. Today only the global free stream or the single analytic problem can be imposed. Useful for inlet/isolator and jet cases. Tests: free-stream preservation; supersonic wedge with inflow face.
- **SU2 reference:** `CEulerSolver::BC_Supersonic_Inlet`; `BC_Riemann` `STATIC_SUPERSONIC_INFLOW_PT/PD`.
- **Chex integration points:** `Chex_EulerFaceEval_K.H` (whole-state ghost, same as `FarField` with a per-patch state), config, Jacobian/adjoint trivial (ghost independent of interior).

<a id="BND-008"></a>

### ✅ BND-008 · Supersonic outlet alias and outlet validation
- **Status:** ✅ 2026-12-01: `supersonic_outlet` alias and the end-of-run `extrapolate`-side check in [chex PR #184](https://github.com/ankithadas/chex/pull/184).
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Accept `supersonic_outlet` as an alias of `extrapolate`, and emit a per-patch diagnostic (fraction of faces with subsonic normal Mach) for `extrapolate`/`supersonic_outlet` patches so users learn when the choice is wrong. Trivial but closes a usability gap vs SU2 marker vocabulary.
- **SU2 reference:** `CEulerSolver::BC_Supersonic_Outlet`.
- **Chex integration points:** `Chex_EulerConfig.cpp` value table, `Chex_EulerPostprocess.cpp` diagnostic.

<a id="BND-009"></a>

### ✅ BND-009 · Per-patch static-pressure outlet and target-mass-flow outlet
- **Status:** ✅ 2026-12-01: Components: `back_pressure` and steered `velocity` in `[[euler.surface_bc]]` (upstream #150, #152). Domain sides: per-side `[euler.boundary.back_pressure]` in [chex PR #190](https://github.com/ankithadas/chex/pull/190), through the residual, compact Jacobian, adjoint and multigrid. A mass-flow target on a domain side is not included.
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Per-patch boundary parameters and patch-integrated reductions
- **Depends on (IDs):** [BND-002](#BND-002)
- **What to implement:** (a) Move `back_pressure` into per-patch parameters so several outlets (and embedded components such as a nacelle fan face used as a sink) can have different pressures. (b) Add `outflow_massflow`: back pressure updated between cycles by p_b ← p_b + κ (∂p/∂ρ)(ṁ − ṁ_target)/A (SU2 Giles MASS_FLOW_OUTLET) or a damped secant, with relaxation `relax`. Ramp option for robustness. Tests: duct reaches target ṁ; adjoint of a frozen-p_b BC is unchanged (document that the outer controller is not differentiated).
- **SU2 reference:** `CEulerSolver::BC_Outlet`; `BC_Giles` `MASS_FLOW_OUTLET` (~line 6715); `BC_Engine_Inflow` `FAN_FACE_MDOT` damped update.
- **Chex integration points:** `outflow_ghost` in `Chex_EulerFlux_K.H` (unchanged, parameterised), `Chex_EulerSolveSession.cpp` controller, history columns.

<a id="BND-010"></a>

### BND-010 · Riemann boundary-condition family
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Subsonic total-pressure / total-temperature inlet; Per-patch static-pressure outlet and target-mass-flow outlet
- **Depends on (IDs):** [BND-009](#BND-009), [BND-005](#BND-005)
- **What to implement:** A single characteristic BC that takes a data-kind flag (SU2 `MARKER_RIEMANN`): TOTAL_CONDITIONS_PT, DENSITY_VELOCITY, STATIC_PRESSURE, STATIC_SUPERSONIC_INFLOW_PT/PD. Build the boundary state by characteristic decomposition about the interior state (eigenvectors of the normal flux Jacobian), replacing incoming characteristic amplitudes with those implied by the data — more general than the invariant-based forms and the right base for non-ideal gases later. Can supersede the individual inlet/outlet forms internally while keeping friendly aliases. Tests: each sub-kind against 1-D exact solutions; reflection coefficient test with acoustic pulses.
- **SU2 reference:** `CEulerSolver::BC_Riemann` (line ~5258), `BC_TurboRiemann`.
- **Chex integration points:** `Chex_EulerFlux_K.H` (eigenvector helpers — Van Leer/HLLC code may already have pieces), Jacobian via the compact-Jacobian helpers or by AD-style finite difference for the frozen preconditioner.

<a id="BND-011"></a>

### BND-011 · Giles non-reflecting boundary conditions
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Riemann boundary-condition family; Domain-side sub-patches and arbitrary-plane boundary patches
- **Depends on (IDs):** [BND-016](#BND-016), [BND-010](#BND-010)
- **What to implement:** Giles (1990) steady 2-D/quasi-3-D non-reflecting BCs: average the boundary state (area/mass/mixed-out), impose the 1-D characteristic jump on the average, and the Fourier-mode (pitchwise) non-reflecting correction on the harmonics (`SPATIAL_FOURIER`), with under-relaxation for average and Fourier parts. Primarily for turbomachinery and for close-in outflow planes. In Chex the pitchwise direction is a Cartesian axis on a box side, which actually makes the Fourier decomposition simpler than on unstructured spans. Tests: oblique acoustic wave exits without reflection; cascade.
- **SU2 reference:** `CEulerSolver::PreprocessBC_Giles`, `BC_Giles` (line ~6388), `GILES_EXTRA_RELAXFACTOR`, `TurboAverageProcess`, `MixedOut_Average`.
- **Chex integration points:** new host+device reduction over a box side binned along the pitch axis; `Chex_EulerFaceEval_K.H`; per-patch state. Multigrid: freeze averaged quantities per cycle.

<a id="BND-012"></a>

### BND-012 · Radial-equilibrium outlet
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Giles non-reflecting boundary conditions
- **Depends on (IDs):** [BND-011](#BND-011)
- **What to implement:** Outlet pressure distributed along span by dp/dr = ρ v_θ²/r from a hub pressure, integrated over spanwise bins. Turbomachinery only.
- **SU2 reference:** `BC_Giles`/`BC_TurboRiemann` `RADIAL_EQUILIBRIUM`, `RadialEquilibriumPressure`.
- **Chex integration points:** spanwise binning utility from the Giles item.

<a id="BND-013"></a>

### BND-013 · Translational periodic boundaries
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** none
- **Duplicate of:** [MSH-005](05-meshing-parallel-io-infrastructure.md#MSH-005) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Let any box axis be periodic (`mesh.periodic = [true, false, false]`). In the octree this is natural: neighbour finding wraps the `CellKey` lattice coordinate modulo the root extent on that axis; 2:1 balance and refinement propagation must also wrap; the Hilbert partition/halo pattern must treat wrapped neighbours as ordinary neighbours (with a coordinate shift recorded per face for centroid-offset/reconstruction stencils). Cut geometry must itself be periodic (user responsibility; verify by checking matching cut topology on both sides, or by clipping geometry to the periodic box and tiling triangles across). Faces across the periodic seam become *interior* faces (no BC), so all BC/Jacobian/adjoint/multigrid code works unchanged — that is the big advantage over SU2's halo-based periodic BC. Agglomeration must merge across the seam consistently. Use cases: infinite-span wings/sections (2.5D), cascades (axial periodicity), grid-convergence MMS with periodic analytic solutions, isotropic vortex convection tests for the future unsteady solver (essential verification!). Tests: isentropic vortex advection over a periodic box (needs unsteady), steady periodic MMS, partition invariance.
- **SU2 reference:** `MARKER_PERIODIC`; `CFVMFlowSolverBase::BC_Periodic` (CFVMFlowSolverBase.inl ~1318), periodic preprocessing in `CPhysicalGeometry` (`SetPeriodicBoundary`), `InitiatePeriodicComms`/`CompletePeriodicComms` in `CSolver.cpp`.
- **Chex integration points:** `src/mesh/Chex_Mesher.cpp`, `Chex_DirectionalMesher.cpp`, `Chex_FlatKeyMap_K.H`, face pairing in `Chex_CutCellBuilder.cpp`, `src/mesh/Chex_Coarsen.cpp`, `src/parallel/Chex_HaloPattern.cpp`, `Chex_DistributedTree.cpp`, `MeshGeometry` (centroid offsets across the seam: owner-to-neighbour vector must add the period), reconstruction stencils (`src/solvers/reconstruction/*`), writers (avoid seam-spanning cells in VTK). `BoundaryPatch` for periodic sides becomes `None` (interior). Verify `Chex_Verify.cpp` closure with wrapped faces.

<a id="BND-014"></a>

### BND-014 · Rotational periodic boundaries
- **Priority:** P3
- **Difficulty:** XL
- **Depends on:** Translational periodic boundaries; Moving strand grids with dynamic overset connectivity
- **Depends on (IDs):** [BND-055](#BND-055), [MSH-005](05-meshing-parallel-io-infrastructure.md#MSH-005)
- **What to implement:** A sector of a rotor/propeller/turbomachine with rotational periodicity. A Cartesian box cannot be cut along a sector plane, so the only practical route in Chex is interpolation: cells within a fringe depth of the periodic planes (embedded as non-wall components or as a cylindrical-sector domain cut) receive from their rotated images via the overset donor machinery (state velocity rotated by the sector angle). Non-conservative; document. Alternative: solve full annulus with rotating frame. Honest assessment: low value vs cost; only if rotor/turbo becomes a target.
- **SU2 reference:** `MARKER_PERIODIC` rotation centre/angles; `CPhysicalGeometry::SetPeriodicBoundary`; periodic comms rotate vectors.
- **Chex integration points:** `src/mesh/Chex_OversetConnectivity.cpp` (self-donor with transform), `src/solvers/strand/Chex_OversetTransfer.H` (rotate momentum on transfer).

<a id="BND-015"></a>

### BND-015 · Streamwise-periodic driven flow
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Translational periodic boundaries; Body-force and gravity source terms
- **Depends on (IDs):** [PHY-056](01-physics-and-solver-types.md#PHY-056), [MSH-005](05-meshing-parallel-io-infrastructure.md#MSH-005)
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-076](01-physics-and-solver-types.md#PHY-076). Master-backlog rating **P3 / M**.
- **What to implement:** Periodic channel driven by a uniform pressure-gradient source β (momentum source −β·e and energy source −β·u), either fixed (PRESSURE_DROP) or iterated to hit a mass flow (MASSFLOW). Mostly an incompressible/viscous verification case (pipe/channel); low priority until viscous returns.
- **SU2 reference:** `KIND_STREAMWISE_PERIODIC`, `STREAMWISE_PERIODIC_*`; `CSourceIncStreamwise_Periodic` in `flow_sources.hpp`.
- **Chex integration points:** source-term pass (see body force item), periodic mesher.

<a id="BND-016"></a>

### BND-016 · Domain-side sub-patches and arbitrary-plane boundary patches
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Per-component BC assignment on embedded surfaces
- **Depends on (IDs):** [BND-001](#BND-001)
- **What to implement:** Today a domain side has one condition. Allow a box side to be split into rectangles (or polygons) each with its own condition (e.g. an inflow window on `xlo`, wall elsewhere for wind-tunnel / test-section models; a jet exit on a side). Implementation: at emission time (`pair_leaf`), tag each domain-side face with a sub-patch index by testing its face rectangle against user rectangles — exactly, because faces are axis-aligned and the octree can be refined to align with rectangle edges (add the rectangle edges as refinement constraints so no face straddles a boundary). Encode as additional `BoundaryPatch` codes (`DomainSide` + sub-index) in the dense ordinal. Alternative cheaper path: users make such regions geometry components (already handled by the first item). Tests: patch round-trip through records, coarsening merges only within a sub-patch.
- **SU2 reference:** arbitrary markers from mesh file (`MARKER_*` by tag).
- **Chex integration points:** `src/mesh/Chex_VolumeMesh.H` (`BoundaryPatch` codes), `Chex_FaceComponents.{H,cpp}` (`DomainSideComponentBase` range), `Chex_Coarsen.cpp` (`boundary_group`), `Chex_MeshRecords.cpp`, `docs/dev/mesh/boundary-patches.md`.

<a id="BND-017"></a>

### BND-017 · Moving-wall (wall-velocity) slip condition
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Per-component BC assignment on embedded surfaces
- **Depends on (IDs):** [BND-001](#BND-001)
- **What to implement:** Slip wall with prescribed wall velocity w (translation + Ω×(x−x₀) per component): impose (u − w)·n = 0 by mirroring the *relative* normal velocity, (ρu)_g = ρu − 2ρ((u − w)·n)n, and add the wall work p w·n to energy through the flux. Needed for rotating frames (stationary shroud vs rotating blades: SU2 `MARKER_SHROUD`), body-fixed non-inertial frames, and the transpiration BC. Keep the free-stream-preserving property: a state satisfying (u−w)·n=0 must be its own ghost. Tests: a rotating cylinder in a rotating frame gives a uniform field; Jacobian/adjoint update (`van_leer_reflected_wall_jacobian` generalised).
- **SU2 reference:** `CFVMFlowSolverBase::BC_Sym_Plane` (grid-velocity handling), `SURFACE_MOVEMENT=MOVING_WALL`, `MARKER_MOVING`, `MARKER_SHROUD`, `CGeometry::SetWallVelocity`.
- **Chex integration points:** `Chex_EulerFaceEval_K.H` (`wall`), `Chex_EulerFlux_K.H`, compact Jacobian, adjoint operator, strand wall kernel (`Chex_StrandKernels_K.H`), loads (pressure force unchanged; add wall power output).

<a id="BND-018"></a>

### BND-018 · Transpiration boundary condition for small-amplitude motion and deformation
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Moving-wall (wall-velocity) slip condition; Dual time stepping (BDF1/BDF2) with FAS and Newton inner iterations
- **Depends on (IDs):** [NUM-023](02-numerical-methods.md#NUM-023), [BND-017](#BND-017)
- **What to implement:** Represent small surface deflections δ(x,t) and rotations without moving or re-cutting the mesh: on the undeformed cut surface impose a modified normal n' (rotated by the local surface slope change) and normal velocity w·n' = ∂δ/∂t·n (Lighthill/Stephens transpiration; widely used for flutter/aero-servo-elastic and control-surface deflection in Cartesian codes). Enables flutter, control-surface sweeps and modal aeroelastic analysis on a fixed Chex mesh, and is fully compatible with the adjoint (no geometry change). Inputs: per-component rigid deflection (hinge axis, angle) or modal shapes on the surface triangulation interpolated to cut wall faces. Tests: small-α pitch via transpiration vs true α change (linear agreement), oscillating flap vs reference.
- **SU2 reference:** none directly (SU2 deforms meshes); related `SURFACE_MOVEMENT`, `MARKER_NORMAL_DISPL`, `CSurfaceMovement::AeroelasticDeform`.
- **Chex integration points:** wall face → input triangle mapping (facets carry their source triangle; for `solver_only()` meshes store per-wall-face mode data at build time), `Chex_EulerFaceEval_K.H` wall kernel, functional/loads (forces still on undeformed area; document), adjoint (consistent).

<a id="BND-019"></a>

### BND-019 · Expression-defined and time-dependent boundary data
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Per-patch boundary parameters and patch-integrated reductions
- **Depends on (IDs):** [BND-002](#BND-002)
- **What to implement:** Allow any BC parameter to be an expression in (x, y, z, t, iteration) using Chex's existing expression parser (`src/parser/Chex_Expression.H`, already supports `[constants]`): e.g. `total_pressure = "1.2 + 0.1*sin(2*pi*t/T)"`, `velocity = ["...", "..."]`. For device kernels, compile expressions to a small stack-machine bytecode stored in a device View and evaluated per quadrature point (or pre-tabulate per face per evaluation for static-in-time data). Covers SU2's custom/Python BC use cases, spatially varying inflow, and time-periodic forcing. Tests: expression constant ≡ number to the bit; device/host agreement.
- **SU2 reference:** `CFVMFlowSolverBase::BC_Custom`, `MARKER_PYTHON_CUSTOM`, `CDriverBase::SetMarkerCustomInletFlowVar0/1/Direction`, `CConfig` `INLET_FILENAME`.
- **Chex integration points:** `src/parser/Chex_Expression.{H,cpp}` (device evaluator), `Chex_EulerConfig.cpp`, `Chex_EulerFaceEval_K.H`.

<a id="BND-020"></a>

### BND-020 · Inlet profiles from file
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Per-component BC assignment on embedded surfaces; Subsonic total-pressure / total-temperature inlet
- **Depends on (IDs):** [BND-005](#BND-005), [BND-001](#BND-001)
- **What to implement:** Read per-point inlet data (x, Pt, Tt, direction; or radial profiles r ↦ (Pt, Tt, flow angles) with 1-D linear/Akima/cubic interpolation) and map to face quadrature points of the patch by nearest/IDW interpolation (cut-cell faces have arbitrary centroids, so no "matching tolerance" approach as SU2 uses for vertices). Optionally write a template file listing face centroids (SU2 writes `inlet.dat` templates). Store per-face parameter arrays (FaceField over the patch faces). Tests: constant-profile file ≡ uniform BC; boundary-layer inflow profile reproduces.
- **SU2 reference:** `SU2_CFD/src/CMarkerProfileReaderFVM.cpp`, `SPECIFIED_INLET_PROFILE`, `INLET_INTERPOLATION_FUNCTION`, `INLET_INTERPOLATION_DATA_TYPE`, `CSolver::LoadInletProfile`.
- **Chex integration points:** `src/io/` new reader, per-face parameter field, `Chex_EulerFaceEval_K.H`. Re-mapping after adaptation (faces change) — redo mapping on every new mesh.

<a id="BND-021"></a>

### BND-021 · BC and frame ramping
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Per-patch boundary parameters and patch-integrated reductions
- **Depends on (IDs):** [BND-002](#BND-002)
- **What to implement:** Linear/cosine ramp of any BC target (back pressure, Pt, ṁ, rotation rate, thrust) from a start value over N iterations with an update frequency, to avoid start-up transients that crash strongly loaded internal flows. Config: `ramp = {start = ..., iterations = ..., every = ...}` on any parameter.
- **SU2 reference:** `RAMP_OUTLET`, `RAMP_OUTLET_COEFF`, `RAMP_MOTION_FRAME`, `CFluidIteration::UpdateRamps`.
- **Chex integration points:** `Chex_EulerSolveSession.cpp`, per-patch parameter update; adjoint uses final values only.

<a id="BND-022"></a>

### BND-022 · Region-based initial conditions
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** `[[euler.initial_region]]` with a shape (box, cylinder, sphere, or an expression predicate) and a state (Mach/p/T or primitive) to override the initial field — SU2's `SUBSONIC_ENGINE` cylinder is the canonical use (start the nacelle internal flow subsonic). Also useful for shock-tube/blast and jet start-up. Evaluate using region centroids (or exact sub-volume fractions via region moments for smooth blending).
- **SU2 reference:** `SUBSONIC_ENGINE`, `SUBSONIC_ENGINE_CYL`, `SUBSONIC_ENGINE_VALUES` (CEulerSolver::SetInitialCondition).
- **Chex integration points:** `src/driver/Chex_FlowInitialization.cpp`, `Chex_AnalyticInitial.H`.

<a id="BND-023"></a>

### ✅ BND-023 · Engine fan-face (inflow) boundary condition
- **Status:** ✅ 2026-12-01: Upstream: a fan face is `back_pressure` or a steered `velocity` condition (Cart3D `InletPressRatioBC` / `InletVelocityBC` + `TargetMFR`) in `[[euler.surface_bc]]` (chex #150, #152), with the post-shock lockout.
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** Per-component BC assignment on embedded surfaces; Per-patch boundary parameters and patch-integrated reductions
- **Depends on (IDs):** [BND-002](#BND-002), [BND-001](#BND-001)
- **What to implement:** On a nacelle's fan-face component (flow leaves the domain into the engine), impose a static pressure p_ff that is iterated so that the patch-averaged Mach (FAN_FACE_MACH), mass flow (FAN_FACE_MDOT) or pressure (FAN_FACE_PRESSURE) hits the target: p ← (1−κ)p + κ(p − (1 − M/M_target)p_base) with damping κ (SU2 `DAMP_ENGINE_INFLOW`), updated every `bc_update_interval` iterations; the ghost is Chex's `outflow_ghost` at p_ff. Cart3D's powered-nacelle practice is the same. Output fan-face Mach, ṁ, Pt recovery, MFR = ṁ/(ρ∞V∞A_highlight). Tests: flow-through nacelle with fan face/exhaust; target Mach reached; MPI invariance.
- **SU2 reference:** `CEulerSolver::BC_Engine_Inflow` (line ~7839), `ENGINE_INFLOW_TYPE`, `MARKER_ENGINE_INFLOW`, `DAMP_ENGINE_INFLOW`, `HIGHLITE_AREA`, `GetPower_Properties`.
- **Chex integration points:** per-component BC, reductions, `Chex_EulerSolveSession.cpp` controller; multigrid FAS must hold p_ff fixed within a cycle; adjoint sees a frozen pressure outlet.

<a id="BND-024"></a>

### ✅ BND-024 · Engine exhaust (nozzle plenum) boundary condition
- **Status:** ✅ 2026-12-01: Upstream: a nozzle plenum is `stagnation` (`PowerStagBC`) in `[[euler.surface_bc]]` (chex #150, #152).
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Subsonic total-pressure / total-temperature inlet
- **Depends on (IDs):** [BND-005](#BND-005)
- **What to implement:** On an exhaust/plenum component impose nozzle total pressure and total temperature (NPR/NTR relative to free stream) as a total-conditions inflow, direction = inward face normal by default. Optional `exhaust_to_inlet` mass coupling (next item). Separate γ for hot exhaust is out of scope (single-gas model) — document. Output gross thrust = ∮(ρ(u·n)u + (p − p∞)n) dA over exhaust patches.
- **SU2 reference:** `CEulerSolver::BC_Engine_Exhaust` (line ~8070), `MARKER_ENGINE_EXHAUST`, `DAMP_ENGINE_EXHAUST`.
- **Chex integration points:** reuse `inlet_total_ghost`; loads/thrust bookkeeping in `Chex_EulerPostprocess.cpp`.

<a id="BND-025"></a>

### BND-025 · Exhaust-to-inlet mass-flow coupling
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Engine fan-face (inflow) boundary condition; Engine exhaust (nozzle plenum) boundary condition
- **Depends on (IDs):** [BND-024](#BND-024), [BND-023](#BND-023)
- **What to implement:** Couple ṁ_exhaust = ṁ_fanface (+ bleed fraction) by iterating the exhaust Pt (or the fan-face target ṁ) each BC update, so a through-flow-balanced engine is simulated with a single user target. Outer controller with damping.
- **SU2 reference:** `ENGINE_EXHAUST_TO_INLET`; `GetPower_Properties`.
- **Chex integration points:** solve-session controller over per-patch params.

<a id="BND-026"></a>

### ✅ BND-026 · Propulsion performance outputs
- **Status:** ✅ 2026-12-01: Engine/inlet/nozzle performance outputs per powered component and engine family (mass-flow ratio, area/mass-averaged p, p_t, T_t, recovery, ram drag, gross/net thrust, power) in `[euler.propulsion]` CSV and end-of-run printout: [chex PR #189](https://github.com/ankithadas/chex/pull/189). Distortion indices and capture-area ratios remain (BND-027).
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Per-patch boundary parameters and patch-integrated reductions
- **Depends on (IDs):** [BND-002](#BND-002)
- **Consolidated:** this is the canonical item for an overlap; also covered by [OUT-050](06-outputs-postprocessing-workflows.md#OUT-050). Master-backlog rating **P2 / S**.
- **What to implement:** History/loads columns per propulsion patch: ṁ, area-/mass-averaged p, Pt, Tt, Mach, MFR, ram drag ṁV∞, gross thrust, net thrust, ideal power, and actuator-disk thrust/torque/power. Also "force breakdown with and without powered surfaces" (pressure on walls vs momentum through powered faces) so CL/CD bookkeeping matches industrial conventions.
- **SU2 reference:** `CEulerSolver::GetPower_Properties` (line ~2762), `CFlowOutput` engine fields.
- **Chex integration points:** `Chex_EulerPostprocess.cpp`, `[euler.loads]` options (`components` list already exists), `docs/user/configuration/euler-output.md`.

<a id="BND-027"></a>

### BND-027 · Fan-face distortion metrics
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Propulsion performance outputs
- **Depends on (IDs):** [BND-026](#BND-026)
- **Consolidated:** this is the canonical item for an overlap; also covered by [OUT-042](06-outputs-postprocessing-workflows.md#OUT-042). Master-backlog rating **P3 / S**.
- **What to implement:** Sample Pt on a rake (rings × spokes) on the fan face and compute DC60, IDC/IDR (SAE ARP1420), as SU2 `DISTORTION_RACK`. Uses the existing sensor sampling infrastructure (`[[euler.sensor]]`).
- **SU2 reference:** `DISTORTION_RACK`, distortion code in `GetPower_Properties`.
- **Chex integration points:** sensor code in `Chex_EulerPostprocess.cpp`.

<a id="BND-028"></a>

### BND-028 · Actuator disk as a volumetric source term
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-057](01-physics-and-solver-types.md#PHY-057). Master-backlog rating **P1 / M**. Exact disk/cell overlap volumes are cheap in Chex.
- **What to implement:** Model a propeller/rotor as a disk of radius R, hub radius r_h, thickness t, centre c and axis a, applied as momentum and energy sources over the regions it intersects: per unit volume f = (f_a(r) a + f_θ(r) e_θ + f_r e_r)/(2π r t), energy source f·u. Exact volume weights come for free in Chex: compute the overlap volume of each region with the disk cylinder (clip region polytope / leaf box against a slab ∩ annulus; or sample with Gauss points), so total thrust/torque are exact regardless of cut topology — a clean cut-cell advantage. Loadings: uniform thrust (Ct), Goldstein/optimal (Hoekstra/Stoll) radial shape, user table from file (variable load). This is the recommended Chex route because SU2's double-surface internal boundary needs a zero-thickness surface which the watertight cut-cell model does not have. Tests: momentum-theory check — induced velocity and pressure jump vs actuator theory; thrust integral exact; free-stream preserved with zero load; GPU/CPU equality.
- **SU2 reference:** conceptually `BC_ActDisk_VariableLoad` (force distribution Fa, Ft, Fr from `ReadActDisk_InputFile`); SU2 has no source-based disk for compressible flow.
- **Chex integration points:** new source-term pass in the residual (`Chex_EulerSolver.cpp`; there is currently no general volume source pass beyond test MMS sources — make one: `add_sources(state, residual)` used by body force, rotating frame, axisymmetric too), compact Jacobian (energy source depends on u), adjoint operator (source linearisation; disk geometry parameters as design variables later), multigrid (restrict sources consistently: sum fine source volumes), adaptation (refine to disk — add disk as refinement region in mesher config).

<a id="BND-029"></a>

### BND-029 · Actuator disk with radial load distribution from file
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Actuator disk as a volumetric source term
- **Depends on (IDs):** [BND-028](#BND-028)
- **What to implement:** Read SU2-compatible `actuatordisk.dat` (r/R, dCt/dr, dCp/dr, dCr/dr, advance ratio J, centre, axis) and convert to f_a(r), f_θ(r), f_r(r) as SU2 does (Fa = 2ρ∞V∞²/(J²π) dCt/dr …). Compatibility with SU2 input lets users reuse SU2/XROTOR data.
- **SU2 reference:** `CEulerSolver::ReadActDisk_InputFile` (line ~4140), `ACTDISK_FILENAME`, `ACTDISK_TYPE=VARIABLE_LOAD`.
- **Chex integration points:** `src/io/` reader, disk source item.

<a id="BND-030"></a>

### BND-030 · Blade-element-momentum (BEM) coupled actuator disk
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Actuator disk with radial load distribution from file
- **Depends on (IDs):** [BND-029](#BND-029)
- **What to implement:** Every N iterations sample the local inflow (axial and tangential velocity at disk radial stations, averaged azimuthally, or per azimuth for non-axial inflow — a "virtual blade" model), compute local blade angle of attack from section twist + pitch, interpolate Cl/Cd(α) tables, compute dT/dr and dQ/dr with Prandtl tip/hub loss, and update the disk loads. Input: SU2 `BEM_PROP_FILENAME` format (blades, diameter, hub radius, sections r/chord/twist, polar tables), RPM, blade pitch at 0.75R. Azimuth-resolved variant handles incidence/edgewise flow (important for VTOL/tilt-rotor). Tests: isolated propeller CT/CP vs XROTOR; convergence of the coupled loop.
- **SU2 reference:** `CEulerSolver::SetActDisk_BEM_VLAD` (line ~4341), `MARKER_ACTDISK_BEM_CG`, `MARKER_ACTDISK_BEM_AXIS`, `BEM_PROP_BLADE_ANGLE`, `BEM_FREQ`; `SU2_PY/OptimalPropeller.py`.
- **Chex integration points:** disk source item; sampling via region-containment search (`src/solvers/adaptation/Chex_RegionContainment.H`) on the device; adjoint: freeze loads (document) or differentiate BEM explicitly.

<a id="BND-031"></a>

### BND-031 · Thrust / power / drag-minus-thrust disk targets
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Actuator disk as a volumetric source term; Propulsion performance outputs
- **Depends on (IDs):** [BND-028](#BND-028), [BND-026](#BND-026)
- **What to implement:** Outer controller that scales disk loading to hit a target thrust, power, or net (drag − thrust) for trimmed powered-on configurations (SU2 `BC_THRUST`, `DRAG_MINUS_THRUST`, `UPDATE_BCTHRUST`, `NETTHRUST_DBCTHRUST`). Can be combined with fixed-CL for a full longitudinal trim.
- **SU2 reference:** `CEulerSolver::SetActDisk_BCThrust` (line ~3692).
- **Chex integration points:** solve-session controllers (shared with fixed-CL).

<a id="BND-032"></a>

### BND-032 · Double-surface actuator-disk jump boundary on a thin disk component
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Per-component BC assignment on embedded surfaces
- **Depends on (IDs):** [BND-001](#BND-001)
- **What to implement:** SU2-style pressure/temperature jump across a disk: model the disk as a thin closed component (a short cylinder of thickness ≈ one fine cell) whose upstream face is a fan-face-like outflow and downstream face a total-conditions inflow with Δp, ΔT (VARIABLES_JUMP) or Δp from thrust; couple each upstream face point to its downstream partner (donor map by axial projection, SU2 `Set_MPI_ActDisk`, `GetDonorGlobalIndex`). Mass conservation across the disk is only approximate (two independent faces), which is why the source-term disk is preferred; implement only if users need SU2 parity.
- **SU2 reference:** `CEulerSolver::BC_ActDisk`, `BC_ActDisk_Inlet`, `BC_ActDisk_Outlet` (line ~8322–8760), `Set_MPI_ActDisk`, `ACTDISK_JUMP`, `ACTDISK_DOUBLE_SURFACE`.
- **Chex integration points:** per-component BCs, cross-rank donor map (communication ledger), Jacobian coupling off-diagonal (lag it).

<a id="BND-033"></a>

### ✅ BND-033 · Fixed-CL mode
- **Status:** ✅ 2026-12-01: Upstream: `[euler.target_cl]` (chex #148) trims alpha to a target CL with a secant slope, update interval, response check and step cap; the trim is kept in checkpoints. ADJ-011 (adjoint correction, exact dCL/dalpha from `xsensit`) is still open.
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [OUT-023](06-outputs-postprocessing-workflows.md#OUT-023). Master-backlog rating **P0 / S**. Use exact dCL/dalpha from `adjoint.xsensit`.
- **What to implement:** Drive α (or β/Mach for other targets) to hit a target CL during the steady solve. Controller: every `update_interval` cycles (or when the residual has dropped by a factor since the last update), α ← α + (CL_target − CL)/(dCL/dα), with dCL/dα from (a) user estimate (SU2 `DCL_DALPHA`, default 2π/rad-ish), (b) secant from the last two updates, or (c) **exact, from Chex's free-stream sensitivity machinery** (`adjoint.xsensit` / a linearised tangent solve, i.e. dCL/dα = ∂CL/∂α + ψᵀ∂R/∂α) — a capability SU2 lacks (SU2 finite-differences α at the end, `ITER_DCL_DALPHA`). Updating α rotates the free-stream velocity and hence far-field ghosts and loads axes (`lift_axis` / drag direction follow automatically). Stop criterion: |CL − CL_target| < tol and flow residual converged. Report final α and dCD/dCL, dCM/dCL. On a multigrid run update α only at fine-level cycle boundaries (free stream captured by value in kernels — re-upload). For the adjoint of a fixed-CL solve, the objective must be corrected: J_fixedCL = J − (dJ/dCL)·CL (SU2 `DCD_DCL_VALUE`, `EVAL_DOF_DCX`); coordinate with the adjoint agent. Tests: NACA0012 M=0.8, CL=0.3 reached; result matches a fixed-α run at the final α to solver tolerance; checkpoint/restart preserves α.
- **SU2 reference:** `CEulerSolver::SetFarfield_AoA` (line ~4768), `CEulerSolver::FixedCL_Convergence` (~4815), `SetCoefficient_Gradients`, `CFluidIteration::MonitorFixed_CL` (~649); config `FIXED_CL_MODE`, `TARGET_CL`, `DCL_DALPHA`, `UPDATE_AOA_ITER_LIMIT`, `ITER_DCL_DALPHA`.
- **Chex integration points:** `Chex_EulerConfig` (`[euler.fixed_cl]`), `free_stream_velocity_from_mach`, `Chex_EulerSolveSession.cpp` / `Chex_EulerMultigrid.cpp` / `Chex_EulerNewton.cpp` (between-iteration hook, re-capture free stream), `src/solvers/adjoint/Chex_FreeStreamSensitivity.cpp` (dCL/dα), `Chex_FlowCheckpoint` (store α), strand coupled solver must update its own free stream too (`[strand_flow]` has a separate free-stream block — unify). Adaptation: carry α across adaptation cycles (warm start).

<a id="BND-034"></a>

### BND-034 · Fixed-CL objective corrections and derivative outputs
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Fixed-CL mode
- **Depends on (IDs):** [BND-033](#BND-033)
- **Duplicate of:** [ADJ-011](04-adjoint-design-adaptation.md#ADJ-011) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** After a fixed-CL solve, output dCD/dCL, dCMx,y,z/dCL (from xsensit: dJ/dα ÷ dCL/dα) and support the corrected objective J − (dJ/dCL)CL for design at constant lift (SU2 `DCD_DCL_VALUE`, `DCMX_DCL_VALUE`…). Mostly bookkeeping on top of xsensit.
- **SU2 reference:** `EVAL_DOF_DCX`, `DCD_DCL_VALUE`, `CEulerSolver::Evaluate_ObjFunc`.
- **Chex integration points:** `src/solvers/adjoint/Chex_EulerFunctional.cpp`, `Chex_FreeStreamSensitivity.cpp`.

<a id="BND-035"></a>

### BND-035 · Trim mode (fixed CL and CM)
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Fixed-CL mode; Transpiration boundary condition for small-amplitude motion and deformation
- **Depends on (IDs):** [BND-018](#BND-018), [BND-033](#BND-033)
- **What to implement:** Two-variable Newton on (α, δ_tail) to hit (CL_target, CM_target), with δ a control-surface deflection realised by transpiration (no remesh) or by re-meshing the component rotated (Chex re-meshes cheaply — tail rotation via `geometry.rotate` per component). Jacobian from xsensit (α) and finite difference / adjoint (δ). Beyond SU2 (which has fixed-CL only), but natural for Cart3D-class aero-database workflows.
- **SU2 reference:** `FIXED_CL_MODE` (CL only); `MARKER_MONITORING` moment outputs.
- **Chex integration points:** solve-session controller, geometry transform per component, adjoint.

<a id="BND-036"></a>

### BND-036 · Mach / alpha / beta sweep (polar) driver with warm starts
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **Duplicate of:** [OUT-055](06-outputs-postprocessing-workflows.md#OUT-055) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** One process, one mesh, a list of conditions: `[euler.sweep] mach = [...]`, `alpha = [...]`, `beta = [...]` (tensor or zipped), or `cl = [...]` with fixed-CL. Each condition warm-starts from the nearest converged neighbour (Chex's cut-cell mesh is independent of α/β, so there is no remeshing — a big advantage over body-fitted wind-axis domains), writes one loads row per condition to a polar CSV and optionally per-condition solution files. Optional adapt-per-condition using `chex_adapt` (Cart3D's aero-database style), or a shared adapted mesh built on the union of indicators. GPU: multiple conditions could be batched as extra state columns (cf. harmonic-balance instances) for small meshes. Tests: sweep reproduces individual runs; restarts mid-sweep.
- **SU2 reference:** `SU2_PY/compute_polar.py` (scripted), `SU2_PY/SU2/run/*`.
- **Chex integration points:** `app/chex_euler.cpp`, `src/driver/Chex_Application.cpp`, `Chex_EulerSolveSession.cpp` (reset/reuse), `[euler.loads]` CSV writer, checkpoint naming.

<a id="BND-037"></a>

### 🟡 BND-037 · Free-stream specification by temperature, altitude and Reynolds number
- **Status:** 🟡 2026-12-01: Duplicate of PHY-002 (partly done upstream; see there).
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [PHY-002](01-physics-and-solver-types.md#PHY-002) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Accept `temperature` (with density or pressure), `altitude` (ISA 1976 standard atmosphere), and later `reynolds`/`reynolds_length` (once viscous returns) in `[euler.free_stream]`, plus an explicit `nondimensionalisation = "dimensional" | "freestream_unit_sound_speed" | "freestream_vel_eq_mach"` helper so dimensional constants (e.g. `limiter_k`) are scaled consistently. Today `gas_constant` is used only for output temperature.
- **SU2 reference:** `FREESTREAM_OPTION`, `FREESTREAM_TEMPERATURE`, `FREESTREAM_PRESSURE`, `REF_DIMENSIONALIZATION`; `CEulerSolver::SetNondimensionalization` (line ~806).
- **Chex integration points:** `Chex_EulerConfig.cpp`, `Chex_GasModel_K.H`, docs.

<a id="BND-038"></a>

### BND-038 · Body-force and gravity source terms
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [PHY-056](01-physics-and-solver-types.md#PHY-056) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Constant body force f (per unit mass or volume): S = [0, ρf, ρu·f]. Needs a well-balanced treatment for hydrostatic equilibrium if gravity matters (otherwise spurious flow) — a pressure-reconstruction correction around the hydrostatic profile. Shares the generic source pass with actuator disks and rotating frames.
- **SU2 reference:** `BODY_FORCE`, `BODY_FORCE_VECTOR`, `CSourceBodyForce`, `CSourceGravity` (`SU2_CFD/include/numerics/flow/flow_sources.hpp`), `CEulerSolver::Source_Residual`.
- **Chex integration points:** residual source pass, compact Jacobian (∂S/∂U), adjoint operator.

<a id="BND-039"></a>

### BND-039 · Axisymmetric formulation
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-055](01-physics-and-solver-types.md#PHY-055). Master-backlog rating **P2 / M**.
- **What to implement:** 2D build with `geometry.axisymmetric = true` (axis = x, radial = y ≥ 0): solve the 2D equations weighted by r with the geometric source term (pressure p/r term in radial momentum), i.e. integrate fluxes with face measure × r_face and volumes as ∫r dA. Chex's exact cut-cell geometry and its region moments (`Chex_RegionMoments`) give exact ∫r dA and face ∫r dl — superior to SU2's point-value source. Axis boundary: the y=0 box side becomes a symmetry/axis condition (zero area weight). Use cases: nozzles, inlets, bodies of revolution, sonic-boom bodies. Tests: free-stream preservation (requires discrete consistency between source and r-weighted face areas — the geometric conservation analogue), supersonic cone (Taylor–Maccoll), MMS.
- **SU2 reference:** `AXISYMMETRIC`, `CSourceAxisymmetric_Flow`, `CSourceGeneralAxisymmetric_Flow` (flow_sources.hpp), `CEulerSolver::Source_Residual` axisymmetric branch.
- **Chex integration points:** `src/mesh/Chex_RegionMoments.cpp`, `MeshGeometry` (r-weighted measures), `Chex_EulerFaceFlux.cpp`, coarsening (sum r-weighted measures exactly), reconstruction, limiters (unchanged), adjoint/functional (force integration with 2πr), output.

<a id="BND-040"></a>

### BND-040 · Vorticity confinement
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Body-force and gravity source terms
- **Depends on (IDs):** [PHY-056](01-physics-and-solver-types.md#PHY-056)
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-059](01-physics-and-solver-types.md#PHY-059). Master-backlog rating **P3 / S**.
- **What to implement:** Steinhoff confinement source ε ρ (N × ω), N = ∇|ω|/|∇|ω||, to preserve tip vortices / rotor wakes on coarse Cartesian off-body meshes. Uses existing least-squares gradients. Relevant to Chex because coarse off-body octree cells dissipate wakes; but output-based adaptation is the principled alternative.
- **SU2 reference:** `VORTICITY_CONFINEMENT`, `CONFINEMENT_PARAM`, `CSourceVorticityConfinement`.
- **Chex integration points:** source pass; gradient fields (`widened_gradients`).

<a id="BND-041"></a>

### BND-041 · Steady rotating reference frame
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Moving-wall (wall-velocity) slip condition; Grid-velocity (ALE) flux infrastructure and geometric conservation
- **Depends on (IDs):** [BND-043](#BND-043), [BND-017](#BND-017)
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-058](01-physics-and-solver-types.md#PHY-058). Master-backlog rating **P2 / M**.
- **What to implement:** Absolute-velocity formulation in a frame rotating at Ω about x₀: fluxes use relative normal velocity (u − w)·n with w = Ω×(x − x₀) evaluated at face quadrature points (a static mesh "moving" with known grid velocity), plus the source S = [0, −ρΩ×u, 0] (SU2 `CSourceRotatingFrame_Flow`) and the static-mesh GCL correction (SU2 `SetRotatingFrame_GCL`: Σ_faces (w·A) must vanish per cell; on cut cells compute exact ∫_f w·n dA analytically since w is linear in x — exact with face centroids). Far field: free stream specified in the absolute frame (zero for hover); walls: rotating (w on blade) vs stationary (shroud). Applications: propeller/rotor in hover/axial flight, fans, spinning projectiles (Magnus), turbomachinery single row. Tests: solid-body-rotation free-stream preservation, rotating cylinder, hovering rotor (Caradonna–Tung) vs data.
- **SU2 reference:** `GRID_MOVEMENT=ROTATING_FRAME`, `ROTATION_RATE`, `MOTION_ORIGIN`, `MARKER_SHROUD`; `CGeometry::SetRotationalVelocity` (line ~3948), `CSourceRotatingFrame_Flow`, `CEulerSolver::SetRotatingFrame_GCL`, `Source_Residual`.
- **Chex integration points:** grid-velocity infrastructure item (w evaluated analytically per face — no storage needed: w(x) = V + Ω×(x−x₀)), source pass, `Chex_EulerFaceEval_K.H` (all face kinds), numerical fluxes (`Chex_NumericalFlux_K.H` need a relative-velocity variant: upwinding on (u−w)·n), compact Jacobian/adjoint (w is state-independent — straightforward), multigrid (exact for linear w on coarse faces since coarse face moments are sums), strand solver (same treatment). Adjoint: Ω as design/sensitivity parameter later.

<a id="BND-042"></a>

### BND-042 · Steady translating frame
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Grid-velocity (ALE) flux infrastructure and geometric conservation
- **Depends on (IDs):** [BND-043](#BND-043)
- **What to implement:** Uniform grid velocity w = −V_flight with zero free stream (SU2 `STEADY_TRANSLATION`, `MACH_MOTION` for coefficient normalisation). Mostly useful as a verification of ALE fluxes and as the base of free-flight/6-DOF frames. Reference dynamic pressure from `mach_motion`.
- **SU2 reference:** `STEADY_TRANSLATION`, `TRANSLATION_RATE`, `MACH_MOTION`, `CGeometry::SetTranslationalVelocity` (~4017).
- **Chex integration points:** grid-velocity item; loads normalisation.

<a id="BND-043"></a>

### BND-043 · Grid-velocity (ALE) flux infrastructure and geometric conservation
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** A face-level grid-velocity abstraction used by every flux and ghost: w·n per face quadrature point either analytic (rigid motion of the whole mesh/frame: w = V(t) + Ω(t)×(x − x₀(t))) or stored per face (for strands moving relative to the octree, or deforming strands). Numerical fluxes take the relative normal velocity (HLLC/Van Leer/LLF variants with grid speed), BC ghosts take w (characteristic far field Qn = V∞·n − w·n, wall (u − w)·n = 0). Discrete GCL: for each region Σ_f (w·A)_f = dV/dt (zero for rigid frames — check exactly in tests); for moving strands use swept-volume face velocities so that GCL holds by construction (SU2 adds the U^n·GCL residual in `SetResidual_DualTime`). Tests: free-stream preservation on a rigidly moving/rotating mesh to round-off; GCL residual zero.
- **SU2 reference:** `CGeometry::SetGridVelocity` (~4095), grid velocity in `CUpwRoe_Flow`/`CUpwHLLC_Flow` (`SetGridVel`), `CFVMFlowSolverBase::SetResidual_DualTime` (dynamic-grid branch), `BC_Far_Field` grid-velocity correction.
- **Chex integration points:** `src/solvers/physics/Chex_NumericalFlux_K.H`, `Chex_EulerFlux_K.H`, `Chex_EulerFaceEval_K.H`, SIMD kernels (`Chex_EulerSIMD.H` — add a grid-speed column or analytic evaluation), `Chex_StrandKernels_K.H`, Jacobians (Van Leer split Jacobian with grid speed), adjoint operator.

<a id="BND-044"></a>

### ✅ BND-044 · Time-accurate solver infrastructure (physical time, time levels, unsteady restart)
- **Status:** ✅ 2026-12-01: Upstream (chex #149): physical time and steps, two time levels, the older level checkpointed beside the newest (`<stem>-previous`) and read back on restart, periodic outputs counted in steps.
- **Priority:** P0
- **Difficulty:** M
- **Depends on:** none
- **Master-backlog rating:** P1 / M. Re-rated P0->P1: steady external aero comes first.
- **What to implement:** The Euler solver is steady-only. Add: a physical-time loop (`[euler.unsteady] time_step, final_time | steps, scheme`), storage of U^n, U^{n−1} (and V^n, V^{n−1} for moving meshes) as `RegionField`s, time-level rotation, per-step output cadence (solution files every k steps, loads every step), unsteady checkpoint/restart that stores the needed time levels and physical time, unsteady history (time, step, inner iterations, inner residual drop, loads). Make every between-iteration hook (BC controllers, fixed-CL) aware of physical vs pseudo time. Verification: isentropic vortex advection (needs periodic or exact boundaries — the `exact` BC with a time-dependent analytic problem works without periodicity), shock-tube, temporal order of accuracy.
- **SU2 reference:** `TIME_DOMAIN`, `TIME_MARCHING`, `TIME_STEP`, `MAX_TIME`, `TIME_ITER`, `INNER_ITER`, `RESTART_ITER`; `CSinglezoneDriver::Preprocess/Update/Monitor`, `CFluidIteration::Solve`, `CVariable::Set_Solution_time_n/n1`.
- **Chex integration points:** `src/solvers/time/*` (new `Chex_EulerUnsteady.{H,cpp}`), `Chex_EulerFields.H`, `src/io/Chex_FlowCheckpoint.cpp` (multiple states, physical time in fingerprint), `app/chex_euler.cpp`, `src/driver/Chex_Application.cpp`, `Chex_AnalyticState_K.H` (time argument for `exact` problems). GPU: extra fields only; memory +2 states.

<a id="BND-045"></a>

### ✅ BND-045 · Dual time stepping (BDF1/BDF2) with FAS and Newton inner iterations
- **Status:** ✅ 2026-12-01: Duplicate of NUM-023: done upstream as `[euler.unsteady]` (chex #149); Newton inner iterations still open.
- **Priority:** P0
- **Difficulty:** M
- **Depends on:** Time-accurate solver infrastructure (physical time, time levels, unsteady restart)
- **Depends on (IDs):** [BND-044](#BND-044)
- **Duplicate of:** [NUM-023](02-numerical-methods.md#NUM-023) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Implicit physical time stepping by solving R*(U) = V(3U − 4U^n + U^{n−1})/(2Δt) + R(U) = 0 each step (BDF2; BDF1 for start-up) with Chex's existing steady machinery as the inner solver: FAS multigrid (add the time source on the fine level only and carry it via the FAS defect; Jameson 1991 / Cart3D's unsteady approach — note the pseudo-time step must be limited so local Δτ ≤ ~(2/3)Δt for stability, Melson–Sanetrik–Atkins correction), the pseudo-time RK smoother (add V/Δt·(3/2) to the implicit diagonal), and the Newton–Krylov solver (time term adds (3V/2Δt)I to the Jacobian — improves conditioning). Inner convergence: fixed count or residual drop. Moving-mesh variant uses V^{n+1}, V^n, V^{n−1} and the GCL term. Optional BDF2 with variable Δt and ESDIRK (higher order, later). Cut-cell advantage: implicit dual time is unconditionally stable on tiny cut cells, so no small-cell problem. Tests: vortex advection 2nd-order temporal convergence; pitching airfoil (needs motion) vs AGARD CT cases; restart bitwise continuation.
- **SU2 reference:** `CFVMFlowSolverBase::SetResidual_DualTime` (CFVMFlowSolverBase.inl ~1645), `TIME_MARCHING=DUAL_TIME_STEPPING-1ST/2ND_ORDER`, `CIntegration` (`SetDualTime_Solver`), `CMultiGridIntegration` (dual-time source restriction).
- **Chex integration points:** `src/solvers/multigrid/Chex_EulerMultigrid.cpp` (time source on fine level, FAS), `src/solvers/time/Chex_EulerPseudoTime.cpp`, `Chex_RungeKutta.cpp`, `Chex_EulerImplicitStep.cpp`, `Chex_EulerNewton.cpp`, `Chex_EulerCompactJacobian.cpp` (diagonal shift), strand solver and `CoupledEulerSolver` (lockstep FAS gets the time term on both meshes; receivers interpolated at t^{n+1}). Unsteady adjoint is out of scope (adjoint agent).

<a id="BND-046"></a>

### BND-046 · Explicit global time stepping
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Time-accurate solver infrastructure (physical time, time levels, unsteady restart)
- **Depends on (IDs):** [BND-044](#BND-044)
- **Duplicate of:** [NUM-024](02-numerical-methods.md#NUM-024) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Time-accurate SSP-RK2/RK3 (and classical RK4) with a global Δt from the CFL condition (`unsteady_courant`), for short, wave-dominated problems (shock tubes, blast, acoustics) and as a reference for dual time. Requires the small-cut-cell treatment below to be practical; until then, use a CFL based on a *capped* small-cell volume plus flux redistribution or just restrict to `average_kappa`-merged slivers.
- **SU2 reference:** `TIME_MARCHING=TIME_STEPPING`, `UNST_CFL_NUMBER`, `CEulerSolver::ExplicitRK_Iteration`, `ClassicalRK4_Iteration`, `SetTime_Step` (global minimum for time-accurate).
- **Chex integration points:** `src/solvers/time/Chex_RungeKutta.cpp` (global Δt; SSP coefficients), reductions for min Δt.

<a id="BND-047"></a>

### BND-047 · Small-cut-cell stability for explicit time-accurate integration (state redistribution)
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** Explicit global time stepping
- **Duplicate of:** [NUM-024](02-numerical-methods.md#NUM-024) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** (Cut-cell specific; no SU2 analogue.) Explicit time-accurate integration on exact cut cells is limited by the smallest cut volume. Implement state redistribution (SRD, Berger & Giuliani 2021; Giuliani et al. 2022 weighted SRD) — after each RK stage, merge each small cell (volume fraction < ½) with a neighbourhood forming a "merging neighbourhood", compute neighbourhood averages and linear reconstructions, and redistribute so the scheme is conservative, stable at the full-cell CFL, and preserves linear data — or the older flux redistribution / h-box methods. SRD is post-processing on the state, so it composes with Chex's existing residual and is GPU-friendly (fixed neighbourhoods precomputed per mesh). Also the right foundation for moving cut boundaries (freshly cleared cells). Tests: 2D/3D vortex past embedded cylinder at full CFL, accuracy order with cut cells, conservation to round-off.
- **SU2 reference:** none.
- **Chex integration points:** new `src/solvers/time/Chex_StateRedistribution.{H,cpp}`; neighbourhood construction uses region adjacency (`RaggedTable`) and region moments; MPI: neighbourhoods may cross ranks (ghost tail suffices if depth ≤ halo); GPU kernels.

<a id="BND-048"></a>

### BND-048 · Time-averaged statistics and unsteady load histories
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Time-accurate solver infrastructure (physical time, time levels, unsteady restart)
- **Depends on (IDs):** [BND-044](#BND-044)
- **Duplicate of:** [OUT-045](06-outputs-postprocessing-workflows.md#OUT-045) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Running time averages of the solution (mean and RMS of p, ρ, u) and windowed averages of loads with SQUARE/HANN/HANN_SQUARE/BUMP windows (higher-order accurate time averages of periodic signals, as SU2 uses for unsteady objectives); per-step loads/history CSV. `Chex_WindowedMean.H` already exists in adaptation code — reuse.
- **SU2 reference:** `WINDOW_START_ITER`, `WINDOW_FUNCTION`, `SU2_CFD/src/output/tools/CWindowingTools.cpp`, `CFlowOutput` time-averaged fields.
- **Chex integration points:** `Chex_EulerPostprocess.cpp`, `src/solvers/adaptation/Chex_WindowedMean.H`, output writers (I/O agent for file formats).

<a id="BND-049"></a>

### BND-049 · Rigid-body motion in a body-fixed non-inertial frame (pitching, plunging, rotation, translation)
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** Grid-velocity (ALE) flux infrastructure and geometric conservation; Dual time stepping (BDF1/BDF2) with FAS and Newton inner iterations
- **Depends on (IDs):** [NUM-023](02-numerical-methods.md#NUM-023), [BND-043](#BND-043)
- **What to implement:** For a *single* rigid body (or a rigid assembly), keep the cut-cell mesh fixed to the body and let the whole domain move rigidly: the mesh, cut cells, multigrid hierarchy and adjoint-ready geometry never change. Prescribed motions as in SU2: pitching θ(t) = θ₀ + A sin(ωt + φ) about x₀, plunging h(t) = H sin(ωt), constant rotation Ω, translation V(t); grid velocity w = ḣ + Ω(t)×(x − x₀) evaluated analytically per face (rigid ⇒ GCL trivially satisfied, dV/dt = 0). Two equivalent formulations: (a) inertial components with a rotating mesh (SU2 RIGID_MOTION) — the mesh coordinates rotate, which for Chex means rotating geometry quantities (normals) each step — avoid; (b) **body-axis components**: velocity expressed in body axes, extra source −ρΩ×u in momentum, free-stream vector rotated each step by the inverse body rotation (far field sees time-varying V∞(t)), and grid velocity in body axes. (b) keeps all mesh quantities constant — recommended. The domain must be large enough for the far field to rotate with the body (domain box is body-fixed). Loads reported in both body and wind axes. Tests: pitching NACA0012 AGARD CT1/CT5 (cl, cm hysteresis loops), plunging airfoil vs Theodorsen at low amplitude, freestream preservation under arbitrary motion to round-off.
- **SU2 reference:** `GRID_MOVEMENT=RIGID_MOTION`, `PITCHING_OMEGA/AMPL/PHASE`, `PLUNGING_OMEGA/AMPL`, `ROTATION_RATE`, `TRANSLATION_RATE`, `MOTION_ORIGIN`; `Common/src/grid_movement/CVolumetricMovement.cpp` `Rigid_Rotation`, `Rigid_Pitching`, `Rigid_Plunging`, `Rigid_Translation`; `CSinglezoneDriver::DynamicMeshUpdate`.
- **Chex integration points:** grid-velocity item, rotating-frame source pass, `Chex_EulerConfig` (`[euler.motion]`), free-stream update per physical step (shared with fixed-CL code path), loads axes (`[euler.loads]`), strand mesh moves with the body for free (strands are body-fixed too), adjoint unaffected for steady rotating frames.

<a id="BND-050"></a>

### BND-050 · Gust modelling (field-velocity method)
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Grid-velocity (ALE) flux infrastructure and geometric conservation; Dual time stepping (BDF1/BDF2) with FAS and Newton inner iterations
- **Depends on (IDs):** [NUM-023](02-numerical-methods.md#NUM-023), [BND-043](#BND-043)
- **Consolidated:** this is the canonical item for an overlap; also covered by [PHY-060](01-physics-and-solver-types.md#PHY-060). Master-backlog rating **P2 / M**.
- **What to implement:** Impose a convecting gust by adding −u_gust(x, t) to the grid velocity (field velocity method; NASA TM-2012-217771) with types TOP_HAT, SINE, ONE_M_COSINE, EOG, VORTEX (Lamb-Oseen/algebraic), parameters wavelength, amplitude, periods, start time/location, direction; gust convects with V∞. Because the grid velocity is not divergence-free in general, include the GCL-like correction term (the "split velocity method" of Wales/Huntley is more accurate for large gust gradients — implement as an option: add the gust as a known disturbance field with source terms). In Chex, w is evaluated analytically per face quadrature point, so no stored grid-velocity arrays and multigrid levels get exact values. Applications: gust loads on wings, encounter of wake vortices. Tests: gust convects through an empty domain unchanged (field velocity preserves freestream+gust exactly), 2D airfoil 1-cos gust vs Küssner function.
- **SU2 reference:** `CFluidIteration::SetWind_GustField` (line ~465), `InitializeVortexDistribution`; config `WIND_GUST`, `GUST_TYPE`, `GUST_DIR`, `GUST_WAVELENGTH`, `GUST_PERIODS`, `GUST_AMPL`, `GUST_BEGIN_TIME`, `GUST_BEGIN_LOC`.
- **Chex integration points:** analytic grid-velocity evaluator (add gust term), face kernels, GCL source (∇·w term for non-solenoidal gust), `Chex_EulerConfig` (`[euler.gust]`).

<a id="BND-051"></a>

### BND-051 · Harmonic balance for time-periodic flows
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** Rigid-body motion in a body-fixed non-inertial frame (pitching, plunging, rotation, translation)
- **Depends on (IDs):** [BND-049](#BND-049)
- **Consolidated:** this is the canonical item for an overlap; also covered by [NUM-026](02-numerical-methods.md#NUM-026). Master-backlog rating **P3 / XL**.
- **What to implement:** Solve N = 2K+1 coupled steady problems (time instances) with the spectral time-derivative source S_i = Σ_j D_ij V U_j (D the Fourier spectral differentiation matrix for period T or a user frequency set `omega_hb` for non-harmonic sets via pseudo-inverse), each instance with its own phase of the rigid motion/BCs. Reuses all steady machinery (multigrid, Newton, adjoint-ready!) and fixed meshes in the body-fixed frame. Data layout on GPU: instances as an extra leading dimension of the state field (N × components) so face kernels process all instances in one sweep; source coupling is local per region. Stabilise with the HB preconditioner (SU2 `HB_PRECONDITION`) or implicit treatment of the spectral source in the block diagonal (time-spectral Jacobian block D_ii V). Applications: pitching/plunging airfoils, flutter (with transpiration), rotor in forward flight (body-fixed per blade with overset — later), turbomachinery blade rows. Steady adjoint of HB gives periodic-unsteady sensitivities (big win, cross-ref adjoint agent). Tests: pitching airfoil HB(K=1,2,3) vs time-accurate converged periodic solution.
- **SU2 reference:** `SU2_CFD/src/drivers/CDriver.cpp` `CHBDriver::SetHarmonicBalance` (~3184), `CHBDriver::StabilizeHarmonicBalance` (~3308), `ComputeHB_Operator`; `CEulerSolver::Source_Residual` HB branch; config `TIME_INSTANCES`, `HB_PERIOD`, `OMEGA_HB`, `HB_PRECONDITION`.
- **Chex integration points:** `Chex_EulerFields.H` (instance-stacked fields), every kernel's component loop (or a loop over instances wrapping existing kernels: simpler, less fused), multigrid (sources restricted), Newton (block structure), loads per instance and Fourier coefficients output, adjoint operator.

<a id="BND-052"></a>

### BND-052 · Two-degree-of-freedom aeroelastic typical section
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Rigid-body motion in a body-fixed non-inertial frame (pitching, plunging, rotation, translation)
- **Depends on (IDs):** [BND-049](#BND-049)
- **What to implement:** Couple the pitch/plunge structural ODE (mass ratio μ, ω_h, ω_α, x_α, r_α², flutter speed index V*) to the aerodynamic CL/CM each physical step (Newmark or BDF2 on the structure; loosely or strongly coupled via sub-iterations within dual time), feeding the computed motion into the non-inertial-frame grid velocity. Validates flutter boundaries (Isogai wing section) and is the stepping stone to 6-DOF.
- **SU2 reference:** `CFluidIteration::SetDualTime_Aeroelastic` (~674), `CSurfaceMovement::AeroelasticDeform` (~3331), `CSurfaceMovement::AeroelasticDeform` integrator; config `PLUNGE_NATURAL_FREQUENCY`, `PITCH_NATURAL_FREQUENCY`, `AIRFOIL_MASS_RATIO`, `CG_LOCATION`, `RADIUS_GYRATION_SQUARED`, `FLUTTER_SPEED_INDEX`, `AEROELASTIC_ITER`.
- **Chex integration points:** new `src/solvers/time/Chex_RigidBodyDynamics.{H,cpp}`, unsteady driver, loads.

<a id="BND-053"></a>

### BND-053 · Six-degree-of-freedom rigid-body dynamics
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** Two-degree-of-freedom aeroelastic typical section; Moving strand grids with dynamic overset connectivity
- **Depends on (IDs):** [BND-055](#BND-055), [BND-052](#BND-052)
- **What to implement:** (Beyond SU2; Cart3D/OVERFLOW capability.) Integrate Newton–Euler equations with quaternions for each free body (mass, inertia tensor, CG, applied forces: aero + gravity + ejector/thruster schedules + constraints such as rail/stroke), coupled to aero loads per physical step with predictor–corrector sub-iterations. For a single free body use the body-fixed non-inertial frame (no re-cut); for multiple bodies with relative motion (store separation) use moving strand grids over a fixed octree (overset) or re-cutting. Tests: free-fall/ballistic trajectory without aero, store separation benchmark (Eglin wing–pylon–store).
- **SU2 reference:** none (SU2 has no 6-DOF); `ROTATING_FRAME` free-flight comment in config template.
- **Chex integration points:** rigid-body module, motion → grid-velocity and strand transforms, overset connectivity per step.

<a id="BND-054"></a>

### BND-054 · Distributed and GPU overset connectivity
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** none
- **Duplicate of:** [MSH-001](05-meshing-parallel-io-infrastructure.md#MSH-001) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Today `build_overset_connectivity` runs once, on one rank, on the complete octree on the host; strand solves are replicated on every rank. For any moving-body overset this must run every physical step in a small fraction of the step cost. Implement: (1) distributed donor search — strand receivers bucketed by Hilbert key and routed to the octree owner rank of the containing leaf (Chex's `DistributionMap` already maps points to ranks via the SFC — a natural fit); octree receivers searched against a BVH of strand cells replicated or partitioned by body; (2) implicit hole cutting by resolution comparison done locally per rank; (3) GPU kernels for point-in-leaf (key arithmetic) and point-in-prism searches; (4) incremental update exploiting temporal coherence (start the search from last step's donor); (5) partitioned strand meshes (columns distributed by root Hilbert key). Tests: connectivity identical to the serial result; scaling.
- **SU2 reference:** none (SU2 has no overset); interpolation search patterns in `Common/src/interface_interpolation/CNearestNeighbor.cpp`, `CIsoparametric.cpp` (ADT-based donor search, `CADTPointsOnlyClass`, `CADTElemClass` in `Common/src/adt/`).
- **Chex integration points:** `src/mesh/Chex_OversetConnectivity.{H,cpp}`, `src/solvers/strand/Chex_OversetTransfer.{H,cpp}`, `src/parallel/Chex_DistributionMap.cpp`, `Chex_CommunicationLedger.cpp`, `src/geometry/Chex_BVH.*`, strand solver distribution (`StrandEulerSolver` currently aborts `device()` on more than one rank).

<a id="BND-055"></a>

### BND-055 · Moving strand grids with dynamic overset connectivity
- **Priority:** P1
- **Difficulty:** XL
- **Depends on:** Distributed and GPU overset connectivity; Grid-velocity (ALE) flux infrastructure and geometric conservation; Dual time stepping (BDF1/BDF2) with FAS and Newton inner iterations
- **Depends on (IDs):** [NUM-023](02-numerical-methods.md#NUM-023), [BND-043](#BND-043), [MSH-001](05-meshing-parallel-io-infrastructure.md#MSH-001)
- **What to implement:** Chex's strategic path to multi-body relative motion (rotors, stores, flaps, landing gear doors), mirroring the strand/Cartesian approach of Katz, Wissink (Helios) et al. Each body's strand mesh moves rigidly (or, for deforming bodies, re-grown/deformed) with a prescribed or 6-DOF motion; the off-body octree is fixed (and may adapt in time). Per physical step: transform strand nodes (or keep strands in body coordinates and transform queries — cheaper), compute strand face grid velocities from swept volumes (GCL-exact), recompute connectivity, handle *newly un-blanked* cells (holes that become solving/fringe: initialise from donor interpolation at t^n and t^{n−1} for BDF2), interpolate receivers at t^{n+1} within each inner iteration (lockstep FAS or Newton already couple implicitly — keep that), and require the octree to be refined along the path of the strand IGBPs (time-dependent refinement: pre-refine the swept envelope of the body over the motion, or adapt periodically with conservative solution transfer `Chex_SolutionTransfer`). Bodies whose motion causes strands to approach the octree's cut wall of *another* body work via the existing multi-body implicit hole cutting. Important caveat: under the strands the octree still holds cut cells of the body at its *initial* position — for moving bodies the octree must be built **without** the moving body cut (body only in the strands, octree regions inside the body become holes by connectivity), i.e. a "no-cut" octree option for moving components. Tests: translating cylinder/airfoil in quiescent air ≡ fixed airfoil in uniform flow (Galilean invariance), pitching airfoil via moving strands vs non-inertial-frame result, two-body relative motion (store drop), conservation/error of the overset transfer over long times.
- **SU2 reference:** none for overset; analogue of moving zones via `CSlidingMesh`/`CSlidingInterface` and `CMultizoneDriver::DynamicMeshUpdate`.
- **Chex integration points:** `src/mesh/strand/*` (rigid transform of `StrandMesh`, swept-volume face velocities), `src/mesh/Chex_StrandSurface.cpp`, mesher option to exclude moving components from the octree cut (`MesherConfig` component flags), `Chex_OversetConnectivity`, `src/solvers/strand/Chex_CoupledEuler.cpp` (time loop, receivers at new time), `Chex_StrandEuler.cpp` (ALE fluxes, GCL), `Chex_OversetTransfer.H` (donor weights recomputed per step), solution-adaptation in time (octree), checkpoint of motion state.

<a id="BND-056"></a>

### BND-056 · Moving embedded boundaries by per-step re-cutting
- **Priority:** P2
- **Difficulty:** XL
- **Depends on:** Small-cut-cell stability for explicit time-accurate integration (state redistribution); Dual time stepping (BDF1/BDF2) with FAS and Newton inner iterations; Grid-velocity (ALE) flux infrastructure and geometric conservation
- **Depends on (IDs):** [NUM-024](02-numerical-methods.md#NUM-024), [NUM-023](02-numerical-methods.md#NUM-023), [BND-043](#BND-043)
- **Duplicate of:** [MSH-010](05-meshing-parallel-io-infrastructure.md#MSH-010) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Pure cut-cell moving bodies (Cart3D moving-body work: Murman, Aftosmis & Berger AIAA 2003-1119; also Schneiders et al., SRD-based moving boundaries): each physical step re-cut the octree against the transformed surface (Chex's exact cutter is fast and deterministic; only leaves near the body need re-cutting — implement incremental re-cut of the band swept by the surface, keeping uncut leaves and their numbering). Then: (1) conservative remap from old to new regions in the swept band (exact polytope intersection of old and new cut regions — Chex's exact geometry makes this feasible and exactly conservative); (2) freshly cleared cells (fluid that was solid) get values from neighbours / the remap of the wall-adjacent cell; covered cells (fluid becoming solid) donate their mass to neighbours; (3) the space-time GCL: volume change of each cut cell equals the swept wall volume (wall face flux uses w·n with the exact swept volume); (4) small-cell stability via SRD or implicit dual time; (5) multigrid hierarchy rebuilt each step (coarsening is cheap relative to cutting?) or only locally updated; (6) MPI re-balancing occasionally. Honest assessment: highest fidelity for arbitrary motion with no interpolation error, but very large effort; the overset route covers most use cases earlier. Tests: piston/expanding domain GCL test (uniform state preserved under moving cut walls), oscillating cylinder vs reference, translating body Galilean test.
- **SU2 reference:** none (SU2 deforms body-fitted meshes: `CVolumetricMovement::SetVolume_Deformation`, `CLinearElasticity`, `CRadialBasisFunctionInterpolation`).
- **Chex integration points:** `src/mesh/Chex_CutCellBuilder.cpp`, `Chex_KeyedClip.cpp`, `Chex_Mesher.cpp` (incremental band re-cut), `src/solvers/adaptation/Chex_SolutionTransfer.cpp` (extend to exact conservative remap; it already handles fluid "resolved below an old cut's discard bound"), `Chex_Coarsen.cpp`, `Chex_MeshHierarchy.cpp`, halo patterns, all solver setup that caches geometry (execution plans, SIMD blocks, row plans).

<a id="BND-057"></a>

### BND-057 · Time-dependent mesh adaptation for unsteady flows
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** Dual time stepping (BDF1/BDF2) with FAS and Newton inner iterations
- **Depends on (IDs):** [NUM-023](02-numerical-methods.md#NUM-023)
- **What to implement:** Periodic re-adaptation during an unsteady run (feature- or truncation-error-based, since unsteady adjoint is costly): every k steps refine ahead of moving features (shocks, vortices, gust front, moving strand IGBPs) and coarsen behind, transferring U^n and U^{n−1} conservatively (`Chex_SolutionTransfer`), with buffer layers sized by k·CFL. Coordinate with the adaptation agent; listed here because moving bodies and gusts depend on it.
- **SU2 reference:** none in mainline.
- **Chex integration points:** `src/solvers/adaptation/Chex_MeshAdaptation.cpp`, `Chex_TruncationErrorEstimate.cpp`, `Chex_SolutionTransfer.cpp` (multiple time levels), unsteady driver.

<a id="BND-058"></a>

### BND-058 · Prescribed motion from file or callback
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Rigid-body motion in a body-fixed non-inertial frame (pitching, plunging, rotation, translation)
- **Depends on (IDs):** [BND-049](#BND-049)
- **What to implement:** Motion given as a time table (t, position, quaternion/Euler angles) with spline interpolation (velocities by differentiation), or as expressions in t via the expression parser, or set per step from the Python API. Covers measured flight manoeuvres and wind-tunnel forced-oscillation schedules.
- **SU2 reference:** `SURFACE_MOVEMENT=EXTERNAL/EXTERNAL_ROTATION`; python `CDriver::SetMarkerRotationRate`, `SetMarkerTranslationRate` (`python_wrapper_structure.cpp`).
- **Chex integration points:** motion module, `Chex_Expression`.

<a id="BND-059"></a>

### BND-059 · Sliding-mesh interfaces (assessment)
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Moving strand grids with dynamic overset connectivity
- **Depends on (IDs):** [BND-055](#BND-055)
- **What to implement:** SU2's sliding mesh conservatively (supermesh-based) transfers states between non-conforming zones rotating relative to each other. In Chex the equivalent configuration is a rotating near-body region (e.g. a cylindrical rotor-disk strand/“ring” mesh, or a second rotating octree) overset on the stationary octree. Recommend implementing only a *conservative* overset variant if needed: since Chex already has an exact conservative join between strands and the octree, a rotating strand ring with a conservative join recomputed per step would be the Chex-native analogue (exact cut of the octree against the rotating envelope each step). Keep as a research item.
- **SU2 reference:** `Common/src/interface_interpolation/CSlidingMesh.cpp`, `SU2_CFD/src/interfaces/cfd/CSlidingInterface.cpp`, `CFVMFlowSolverBase::BC_Fluid_Interface`, `MARKER_FLUID_INTERFACE`, `KIND_INTERPOLATION`.
- **Chex integration points:** `src/mesh/Chex_ConservativeStrandJoin.cpp` (per-step rebuild), connectivity.

<a id="BND-060"></a>

### BND-060 · Turbomachinery performance output
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Per-patch boundary parameters and patch-integrated reductions
- **Depends on (IDs):** [BND-002](#BND-002)
- **What to implement:** Per inlet/outlet patch pair: mass/area/mixed-out averages (mixed-out average by Newton on conserved flux integrals), total-to-total/total-to-static efficiency, pressure ratio, loss coefficients, flow angles, Euler work (needs rotating frame). Cheap once reductions exist; useful for ducts/fans even outside turbomachinery.
- **SU2 reference:** `CEulerSolver::TurboAverageProcess` (~9259), `MixedOut_Average` (~9679), `GatherInOutAverageValues`, `ComputeTurboBladePerformance`; `SU2_CFD/src/output/CTurboOutput.cpp`; config `TURBO_PERF_KIND`, `AVERAGE_PROCESS_KIND`, `PERFORMANCE_AVERAGE_PROCESS_KIND`, `MIXEDOUT_COEFF`.
- **Chex integration points:** `Chex_EulerPostprocess.cpp`.

<a id="BND-061"></a>

### BND-061 · Mixing-plane interface
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Steady rotating reference frame; Giles non-reflecting boundary conditions; Generic multizone coupling framework
- **Depends on (IDs):** [BND-011](#BND-011), [BND-062](#BND-062), [BND-041](#BND-041)
- **What to implement:** Circumferentially averaged (span-binned) exchange between a rotating and a stationary zone: outlet of zone A imposes averaged Pt, Tt, flow angles as inlet of zone B, and B's averaged p as A's back pressure, with Giles NRBC on both sides. For Chex this means two Chex meshes (octrees, or octree + strand) as zones with an interface on box sides normal to the axial direction. Honest assessment: Chex's Cartesian box with cut blades is a poor fit for turbomachinery passages (thin periodic sector domains, hub/shroud of revolution); only pursue if a turbomachinery user base materialises.
- **SU2 reference:** `Common/src/interface_interpolation/CMixingPlane.cpp`, `SU2_CFD/src/interfaces/cfd/CMixingPlaneInterface.cpp`, `CTurboIteration`, `MARKER_MIXINGPLANE_INTERFACE`, `MARKER_TURBOMACHINERY`, `NUM_SPANWISE_SECTIONS`, `MIXINGPLANE_INTERFACE_KIND`.
- **Chex integration points:** multizone framework, span binning utility.

<a id="BND-062"></a>

### BND-062 · Generic multizone coupling framework
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** none
- **What to implement:** Generalise `CoupledEulerSolver` (strand ↔ octree) into a zone/interface abstraction: zones (Cartesian Euler, strand Euler, heat, later structure), interfaces (overset receivers, conservative join faces, conjugate-heat faces, load/displacement transfer), and outer drivers (block Gauss–Seidel, block Jacobi, Chex's lockstep-FAS and composite Newton — which are more advanced than SU2's). Each interface declares donor/target data and a transfer operator (interpolation with optional conservative correction). Outer convergence on interface residuals; per-zone configuration tables. Enables multi-octree runs (e.g. rotating + stationary), CHT, FSI. Keep the existing strand coupled solver as the first client so nothing regresses.
- **SU2 reference:** `SU2_CFD/src/drivers/CMultizoneDriver.cpp` (`RunGaussSeidel`, `RunJacobi`, `TransferData`, `OuterConvergence`, `DynamicMeshUpdate`), `SU2_CFD/src/interfaces/CInterface.cpp`, `Common/src/interface_interpolation/CInterpolatorFactory.cpp`, `CMultizoneOutput`.
- **Chex integration points:** `src/solvers/strand/Chex_CoupledEuler.{H,cpp}`, `Chex_CoupledNewton.cpp`, `Chex_OversetTransfer.H`, `app/chex_strand_euler.cpp` → a general `chex_multizone` app, config schema for zones.

<a id="BND-063"></a>

### BND-063 · Conjugate heat transfer coupling
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Generic multizone coupling framework; (viscous Navier–Stokes walls — other agent)
- **Depends on (IDs):** [BND-062](#BND-062)
- **Duplicate of:** [PHY-063](01-physics-and-solver-types.md#PHY-063) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Couple the existing cut-cell heat solver (solid zone; Chex can mesh the *inside* of a component with `geometry.fluid_seed`) with a viscous flow zone across wall faces: Dirichlet–Neumann or Robin exchange of T_w and q_w, interpolated between the solid-side and fluid-side cut wall faces (both derived from the same input triangles — exact geometric matching via shared facets is a Chex advantage). Steady and transient (heat solver already has implicit Euler steps). Blocked until viscous terms return.
- **SU2 reference:** `CNSSolver::BC_ConjugateHeat_Interface`, `BC_HeatTransfer_Wall`, `SU2_CFD/src/interfaces/cht/CConjugateHeatInterface.cpp`, `MARKER_CHT_INTERFACE`, `CHT_COUPLING_METHOD`.
- **Chex integration points:** `src/solvers/heat/Chex_HeatSolver.cpp` (Robin BC on embedded walls; today only fixed T or adiabatic, one value for all walls — per-component heat BCs are a small precursor item), multizone framework.

<a id="BND-064"></a>

### BND-064 · Per-component thermal boundary conditions for the heat solver
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [PHY-061](01-physics-and-solver-types.md#PHY-061) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** `heat.embedded` applies one condition to every wall. Allow per-component fixed temperature, fixed heat flux, and convective (Robin: −k∂T/∂n = h(T − T∞)) conditions, plus per-side values (exists). Precursor for CHT and useful standalone.
- **SU2 reference:** `MARKER_ISOTHERMAL`, `MARKER_HEATFLUX`, `MARKER_HEATTRANSFER` (CHeatSolver BC_* functions).
- **Chex integration points:** `src/solvers/heat/Chex_HeatSolver.cpp`, `docs/user/configuration/heat.md`.

<a id="BND-065"></a>

### BND-065 · Python API for coupling and scripting
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Time-accurate solver infrastructure (physical time, time levels, unsteady restart)
- **Depends on (IDs):** [BND-044](#BND-044)
- **Duplicate of:** [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** pybind11 module exposing a driver object: construct from TOML (plus overrides), `run_steady()`, `step()` / `preprocess/run/postprocess` per physical step, getters for wall-face centroids/normals/areas per component and the surface triangulation, surface pressure and force per input triangle (area-weighted aggregation of cut wall faces back to source triangles — exact correspondence available because facets carry triangles), setters for BC parameters per patch, free-stream (α, M), motion state (rigid transforms, rotation rates), and for small deformations (transpiration modes). Zero-copy NumPy views on host mirrors. This is the vehicle for FSI (with an external structural solver), preCICE, optimisation loops, and sweeps.
- **SU2 reference:** `SU2_CFD/include/drivers/CDriverBase.hpp` (marker getters/setters, `GetMarkerVertexNormals`, flow loads, `SetMarkerCustomInletFlowVar*`), `SU2_CFD/src/python_wrapper_structure.cpp`, `SU2_PY/pySU2`, `SU2_PY/fsi_computation.py`, `SU2_PY/FSI_tools`.
- **Chex integration points:** new `python/` module, `src/driver/Chex_Application.cpp` refactored into a library-callable driver, Kokkos initialisation/finalisation ownership, MPI communicator passed in (`ParallelContext`).

<a id="BND-066"></a>

### BND-066 · Fluid–structure interaction coupling (preCICE / load–displacement transfer)
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Python API for coupling and scripting; Transpiration boundary condition for small-amplitude motion and deformation; Moving embedded boundaries by per-step re-cutting
- **Depends on (IDs):** [BND-018](#BND-018), [MSH-010](05-meshing-parallel-io-infrastructure.md#MSH-010), [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070)
- **Duplicate of:** [OUT-074](06-outputs-postprocessing-workflows.md#OUT-074) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Two levels. (1) Small deformations: modal/structural displacements from an external solver mapped to transpiration on the fixed mesh — cheap and adjoint-compatible (static aeroelastic trim, flutter). (2) Large deformations: deform the input triangulation and re-mesh (steady static aeroelasticity: re-mesh each coupling iteration — Chex meshing is fast) or re-cut per step (unsteady). Load transfer: pressure on cut wall faces → nodal forces on the input triangulation (conservative, exact via facet→triangle ownership); displacement transfer: triangulation nodes are the structural interface directly (or RBF from structural nodes). A preCICE adapter over the Python or C++ API.
- **SU2 reference:** `SU2_CFD/src/interfaces/fsi/CFlowTractionInterface.cpp`, `CDisplacementsInterface.cpp`, `MARKER_FLUID_LOAD`, `MARKER_DEFORM_MESH`, `Common/src/interface_interpolation/CRadialBasisFunction.cpp`; preCICE SU2 adapter (external).
- **Chex integration points:** Python API, surface triangulation I/O, mesher re-run within a process (`Chex_MeshAcquisition.cpp`), solution transfer across re-meshes (`Chex_SolutionTransfer`).

<a id="BND-067"></a>

### BND-067 · Interface interpolation library (nearest, isoparametric, RBF, conservative)
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Generic multizone coupling framework
- **Depends on (IDs):** [BND-062](#BND-062)
- **Consolidated:** this is the canonical item for an overlap; also covered by [MSH-027](05-meshing-parallel-io-infrastructure.md#MSH-027). Master-backlog rating **P3 / M**.
- **What to implement:** Reusable surface/volume interpolators for zone interfaces and external coupling: nearest neighbour, isoparametric (projection into donor triangles), RBF (Wendland C2 etc. with polynomial term, pruned), and a conservative (transpose) variant for loads. Chex's overset barycentric scheme already covers volume transfers; this is for surface data (loads, displacements, temperatures, inlet profiles).
- **SU2 reference:** `Common/src/interface_interpolation/{CNearestNeighbor,CIsoparametric,CRadialBasisFunction,CMirror}.cpp`, `CONSERVATIVE_INTERPOLATION`, `KIND_RADIAL_BASIS_FUNCTION`.
- **Chex integration points:** new `src/solvers/coupling/`, BVH reuse (`src/geometry/Chex_BVH.*`).

<a id="BND-068"></a>

### BND-068 · Coupled-wall option exposure and strand-side BC parity
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Per-component BC assignment on embedded surfaces
- **Depends on (IDs):** [BND-001](#BND-001)
- **What to implement:** (1) `coupled_walls` is not readable from TOML (documented gap) — expose it or derive it per component in the new per-component BC table. (2) Ensure every new domain/surface BC is available in the strand solver (standalone envelope far field, domain-clipped symmetry planes) and in the coupled solver's octree side; refuse unsupported combinations clearly (e.g. strands grown from an inlet component). (3) Unify the strand `[strand_flow]` free-stream block with `[euler.free_stream]` so fixed-CL/sweeps/motion update both.
- **SU2 reference:** n/a (consistency item).
- **Chex integration points:** `Chex_EulerConfig.H` (`coupled_walls`), `src/mesh/strand/Chex_StrandConfig.H`, `src/solvers/strand/Chex_StrandEuler.cpp`, `docs/user/configuration/strand-flow.md`.

<a id="BND-069"></a>

### ✅ BND-069 · Near-field signature extraction for sonic boom
- **Status:** ✅ 2026-12-01: Duplicate of OUT-046: done upstream (chex #154).
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [OUT-046](06-outputs-postprocessing-workflows.md#OUT-046) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Off-body pressure signatures dp/p∞ along azimuthal lines on a cylinder at distance h (multiple φ), output as Cart3D/SU2-style near-field files and SU2's equivalent-area distribution A_e(x) for low-boom design. Chex already has `line_pressure` sensors; add a cylinder-of-lines generator, Mach-cone-aligned refinement hints for the mesher (Cart3D's rotated/stretched off-body practice), and the equivalent-area integral. Mostly I/O — coordinate with the I/O agent; listed because SU2 treats it as a BC (`MARKER_NEARFIELD`).
- **SU2 reference:** `MARKER_NEARFIELD`, `EQUIV_AREA`, `EA_INT_LIMIT`, `FIX_AZIMUTHAL_LINE`; `CEulerSolver`/`CFlowOutput` near-field code; `SU2_PY` boom tools.
- **Chex integration points:** `[[euler.sensor]]` in `Chex_EulerPostprocess.cpp`, mesher refinement regions.

<a id="BND-070"></a>

### BND-070 · User-extensible boundary-condition hook
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Expression-defined and time-dependent boundary data
- **Depends on (IDs):** [BND-019](#BND-019)
- **What to implement:** A documented C++ extension point: register a named ghost-state functor (`KOKKOS_INLINE_FUNCTION Ghost operator()(inner, normal, x, t, params)`) compiled into a user plugin target, selectable by `kind = "custom:<name>"`, with a default finite-difference Jacobian for the frozen preconditioner. Mirrors SU2's `BC_Custom`; makes research BCs cheap without touching the core switch statements (which `docs/dev/euler-spatial/boundary-conditions.md` currently requires editing in five places).
- **SU2 reference:** `CFVMFlowSolverBase::BC_Custom`, `MARKER_CUSTOM`, `MARKER_PYTHON_CUSTOM`.
- **Chex integration points:** `Chex_EulerFaceEval_K.H` (dispatch), CMake plugin target, `Chex_EulerCompactJacobian.cpp`.
