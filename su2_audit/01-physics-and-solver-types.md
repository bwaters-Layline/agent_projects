# SU2 vs Chex audit: physics models and solver types

> Part of the [SU2 → Chex gap audit](README.md). Area code **PHY**. Item IDs are stable references used by the master backlog.


Scope: the physical models and solver types of SU2 (`SU2_CFD/{include,src}/{solvers,numerics,numerics_simd,variables,fluid}`, `Common/include/option_structure.hpp`, `config_template.cfg`, `TestCases/`) compared with Chex (`chex/src/solvers/**`, `chex/docs/**`, as of the tree at audit time, plus the removed viscous code reachable at git `7e344bc5~1`). Paths below are relative to `SU2/` or `chex/` respectively.

## 1. Core differences

### What Chex has today (verified)

- **One flow model: the compressible Euler equations of a calorically perfect gas.** `GasModel` (`src/solvers/physics/Chex_GasModel_K.H`) holds `gamma` and `gas_constant` only and "carries no transport properties: the solver is inviscid". The state is `[rho, rho u, (rho w), rho E]` (`ConservedLayout<Dim>`), and nothing is non-dimensionalised by the code (a case sets consistent free-stream values; examples use `rho = 1`, `p = 1/gamma`).
- **No viscous terms, no turbulence, no physical-time integration.** `docs/theory/euler-equations.md`: "There is no time-accurate integration." Every embedded wall is a slip wall (`docs/dev/euler-spatial/walls.md`), wall flux `riemann` (mirror state through the two-state flux), `pressure` or `average`. Five two-state fluxes: HLLC, LLF, Van Leer, Van Leer–Hänel, Colella–Glaz–Ferguson; orders 1–4 by least-squares/moment reconstruction.
- **A laminar Navier–Stokes capability existed and was removed** in commit `7e344bc5` ("refactor: remove the viscous solver components", PR #99). At `7e344bc5~1` it comprised `src/solvers/viscous/{Chex_ViscousFlux_K.H, Chex_WallClosure_K.H, Chex_NearWallModel.H, Chex_NearWallQuadratic.{H,cpp}, Chex_WallSurface.{H,cpp}}`, `src/solvers/euler/Chex_ViscousFaceEval_K.H`, docs `docs/dev/euler-spatial/{viscous.md,wall-closure.md}`, tests (`Chex_ViscousOperatorTest`, `Chex_ViscousWallTest`, `Chex_NearWallQuadraticTest`, `Chex_NavierStokesMultigridTest`) and a Blasius flat-plate benchmark (`cases/verification_validation/flat_plate/`). Its design is worth reusing: Sutherland viscosity, constant Prandtl, primitive-variable LSQ gradient, normal derivative from a difference quotient between the two cell states *recentred onto the face-normal line* (with an "expanded" correction giving 3rd order at order 4), a `WallClosure` compile-time concept (`ResolvedLaminarWall`) as the seam for a future turbulent wall model, and Berger–Aftosmis (AIAA 2012-1301) near-wall quadratic models (`fitted`, `imposed`, `chord`). It covered interior and no-slip wall faces only (no viscous flux at domain faces), had no turbulence, and the NS multigrid test had been dropped from CTest; it was removed as "out of date".
- **Heat solver** (`src/solvers/heat/Chex_HeatSolver.{H,cpp}`, `chex_heat`): constant-diffusivity Laplace/heat equation *in the fluid region*, two-point flux with projected distance (an M-matrix but not linearly exact on cut/2:1 faces), Dirichlet or adiabatic BCs (one for all embedded walls), steady or implicit Euler transient, CG/BiCGStab/BoomerAMG/agglomeration GMG. No solid region, no coupling to the flow, no sources, no Robin/heat-flux BC.
- **Discrete adjoint** of the Euler residual (hand-linearised matrix-free reverse face pass for order ≤ 2, plus an assembled Jacobian by coloured finite differences that "handles every scheme the residual does"), frozen limiters, force/moment/pressure functionals, free-stream sensitivities, adjoint-weighted-residual mesh adaptation.
- **Strand near-body meshes + overset/conservative join** (`src/mesh/strand`, `src/solvers/strand`), sized for viscous flow already (`strand.y_plus`, `reynolds`, `regime = laminar|turbulent`, tanh stretching, flat-plate δ estimates) but the strand solver is Euler-only, serial per rank (whole strand mesh replicated), no adjoint. `strand.wall_distance.*` is read but has no effect.
- **Anisotropic (directional) octree refinement** exists (`mesh.anisotropic`, `src/mesh/Chex_DirectionalMesher.cpp`), which matters for boundary layers on grid-aligned walls.
- **Exact surface BVH on device** (`src/geometry/Chex_BVH*.H`): the natural engine for exact wall distance.
- Precision: double, float, or float gradients (`CHEX_PRECISION`, `CHEX_GRADIENT_PRECISION`). Any new physics (turbulence sources, wall models) must be checked in float builds — SA and wall-function Newton iterations are precision-sensitive.

### What SU2 has (physics/solver types)

SU2 is a multi-physics unstructured vertex-based (edge-based, median-dual) FV code. Solver types (`MAIN_SOLVER` in `Common/include/option_structure.hpp`): `EULER`, `NAVIER_STOKES`, `RANS`, `INC_EULER/INC_NAVIER_STOKES/INC_RANS`, `NEMO_EULER/NEMO_NAVIER_STOKES`, `FEM_EULER/FEM_NAVIER_STOKES/FEM_RANS/FEM_LES` (DG), `HEAT_EQUATION`, `ELASTICITY` (FEA), `POISSON_EQUATION`, `TEMPLATE_SOLVER`, `MULTIPHYSICS` (multizone: CHT, FSI), continuous adjoints `ADJ_*` and discrete adjoints `DISC_ADJ_*` (CoDiPack AD of the whole code). Turbulence: SA (baseline/noft2, `NEGATIVE`, `EDWARDS`, `WITHFT2`, `QCR2000`, `COMPRESSIBILITY`, `ROTATION`, `BCM`, roughness via modified wall distance) and SST (`V2003m` default, `V1994m`, `SUSTAINING`, `VORTICITY`, `KATO-LAUNDER`, `UQ`, `COMPRESSIBILITY-WILCOX/SARKAR`, `DIMENSIONLESS_LIMIT`, rough-wall BCs `WILCOX1998/2006`, `LIMITER_KNOPP/AUPOIX`); LM γ-Reθ transition with 7 correlations and `LM2015` cross-flow; hybrid RANS/LES `SA_DES/SA_DDES/SA_ZDES/SA_EDDES` with Roe low-dissipation blending and a stochastic backscatter model; SGS models (Smagorinsky/WALE/Vreman, FEM-DG); wall functions (`STANDARD_WALL_FUNCTION` = Nichols–Nelson for compressible & incompressible FV; LES equilibrium/log-law wall models in `Common/include/wall_model.hpp` for DG). Fluid models: standard air, ideal gas, van der Waals, Peng–Robinson, CoolProp, data-driven (MLP/LUT), constant density, incompressible ideal gas (+polynomial Cp), fluid mixture, flamelet, Cantera, Mutation++/SU2TCLib (NEMO); viscosity: constant, Sutherland, polynomial, CoolProp, flamelet, Cantera; Wilke/Davidson mixing; conductivity: constant, constant Pr, polynomial, CoolProp, Cantera; turbulent Pr. Scalars: species transport (passive/reacting, Cantera combustion), FGM flamelet with LUT/MLP and preferential diffusion. Heat solver usable in solid zones for CHT. P1 radiation. NEMO: 2-temperature, ARGON/N2/AIR-5/AIR-7, catalytic walls, Smoluchowski–Maxwell slip. Sources: axisymmetric, body force, gravity, Boussinesq, rotating frame, vorticity confinement, wind gust, streamwise periodic, radiation. FEA: linear/nonlinear elasticity (Neo-Hookean, Knowles, ideal DE), Newmark, FSI with mesh deformation.

### Comparison table

| Feature | SU2 | Chex | Notes for Chex |
|---|---|---|---|
| Compressible Euler | Yes (`CEulerSolver`) | Yes, cut-cell, orders 1–4, GPU | Chex stronger in exact-geometry, high order, GPU |
| Laminar NS | Yes (`CNSSolver`, `CAvgGrad_Flow`, SIMD `numerics_simd/flow/diffusion`) | **Removed** (exists in git at `7e344bc5~1`) | Highest-value missing physics |
| Transport properties (Sutherland, Pr) | Yes (`fluid/CSutherland`, `CConstantPrandtl`, polynomial, CoolProp) | Removed with viscous | Trivial to restore as device functors |
| Non-dimensionalisation / Re input | Yes (`SetNondimensionalization`, `REF_DIMENSIONALIZATION`) | None (user supplies consistent numbers) | Needed for Re-based viscous input |
| No-slip adiabatic / isothermal / heat-flux walls | Yes (`BC_Isothermal_Wall`, `BC_HeatFlux_Wall`, `BC_HeatTransfer_Wall`) | Slip only | Cut-cell wall stress is the hard part |
| Skin friction, heat flux, y+ outputs | Yes (`Friction_Forces`) | No | Needs viscous |
| Wall distance | Yes (ADT, `CGeometry::ComputeWallDistance`) | No (strand config placeholders) | BVH makes it easy & exact |
| SA family (neg, noft2, Edwards, comp, rot, QCR, BCM, rough) | Yes (`CTurbSASolver`, `turb_sources.hpp`) | No | P0/P1 for aerospace |
| SST family (2003m/1994m, V, KL, sust, comp, UQ, DLL, rough) | Yes (`CTurbSSTSolver`) | No | P1 |
| QCR2000 | Yes (`CNumerics::AddQCR`) | No | Cheap once RANS exists |
| LM transition | Yes (`CTransLMSolver`, `trans_correlations.hpp`) | No | P2 |
| Wall functions | Nichols–Nelson WF (FV), LES wall models (DG) | No (old `WallClosure` seam removed) | **Critical for Cartesian RANS** |
| DES / DDES / IDDES / ZDES / EDDES | SA-based DES family + low-dissipation Roe + SBS | No (no unsteady) | Needs dual time |
| LES SGS | Smagorinsky/WALE/Vreman (FEM-DG) | No | Low priority |
| Physical time (dual time) | Yes (BDF1/2) | No (pseudo-time only; heat has backward Euler) | Prerequisite of DES/unsteady |
| Low-Mach preconditioning | Turkel/Roe-LM, incompressible solvers | No (HYPRE ILU recommended for "stiff low-Mach") | P2 |
| Incompressible (density-based AC / pressure-based SIMPLE) | Yes (`CIncEulerSolver`, `CIncNSSolver`, `pressure_based.hpp`) | No | P3 for an aerospace code |
| Real-gas EOS (vdW, PR, CoolProp, MLP/LUT) | Yes (`fluid/`) | No | P2–P3; GPU implications |
| Thermally perfect gas Cp(T) | Inc only (`CIncIdealGasPolynomial`); NEMO via species | No | P2 (hypersonic/propulsion) |
| Species transport, mixtures | Yes (`CSpeciesSolver`, `CFluidScalar`) | No | P2–P3 |
| Finite-rate combustion, flamelet | Yes (Cantera, `CSpeciesFlameletSolver`, `CFluidFlamelet`) | No | P3 |
| NEMO (2T, AIR-5/7, catalytic, slip) | Yes (`CNEMOEulerSolver`, `CNEMONSSolver`, `CSU2TCLib`, Mutation++) | No | P2 hypersonics; XL |
| Heat conduction | FV heat solver (fluid or solid), weakly coupled heat eq | Yes (fluid region only, constant α) | Extend for CHT |
| CHT | Yes (multizone, `CConjugateHeatInterface`) | No | Needs solid-region meshing |
| P1 radiation | Yes (`CRadP1Solver`) | No | P3 |
| Axisymmetric | Yes (`CSourceAxisymmetric_Flow` etc.) | No (has 2D builds) | Cheap, valuable in 2D |
| Rotating frame / body force / gravity / vorticity confinement / gust | Yes (`flow_sources.hpp`) | No | P2–P3 |
| Actuator disk | Yes (BC, BEM) | No | Volume source fits Cartesian well |
| FEA, FSI | Yes (`CFEASolver`, `elasticity/`, `interfaces/fsi`) | No | Cut-cell => no mesh deformation: re-cut instead |
| FEM-DG | Yes (`CFEM_DG_*`) | No (high-order FV instead) | Not recommended |
| Continuous adjoint | Yes (`CAdj*`) | No (discrete adjoint) | Not recommended |
| Discrete adjoint of all physics | AD (CoDiPack) for everything | Hand-linearised Euler + FD-coloured assembly | Adjoint consistency for turbulence is the big cost |
| MMS / verification solutions | `Common/include/toolboxes/MMS/*` incl. NS two half-circles/spheres | Euler MMS (`tests/support`), supersonic vortex | Two-half-circles/spheres MMS are natural cut-cell NS tests |

### Prose: what is different, and why it matters for a Cartesian cut-cell code

1. **Discretisation family.** SU2 is vertex-centred on body-fitted unstructured grids; its viscous flux (`CAvgGrad_Base::CorrectGradient`) is the "edge-normal corrected average gradient", and near-wall resolution comes from the mesh (y+ ≈ 1 prism layers). Chex is cell-centred on isotropic (optionally directional) octree leaves with exact cut cells. Chex cannot cheaply produce y+ ≈ 1 resolution with isotropic leaves: a Re = 10⁷ wing needs Δy ≈ 10⁻⁶ c, i.e. ~20 octree levels at the wall, with cell counts growing as (area/Δ²). That is the classical reason Cart3D-family codes do one of: (a) **wall-modelled RANS on the cut cells** (Berger & Aftosmis' ODE equilibrium wall model, AIAA 2012-1301 / 2017-0528 / AIAA J 2018; Capizzano's IBM wall functions; Tamaki & Imamura), (b) **a body-fitted near-body mesh overset on Cartesian off-body** (Helios/SAMCart, NASA strand approach of Wissink, Katz, Sitaraman) — Chex already has (b)'s infrastructure via strands, or (c) anisotropic Cartesian refinement, which only helps where walls are grid-aligned. The roadmap below therefore pushes on two tracks in parallel: **viscous + SA on strands** (resolved RANS, the accuracy track) and **wall-modelled viscous + SA on cut cells** (the robustness/automation track, and also needed under strands wherever strands are clipped, since the octree still carries the wall there).
2. **Cut-cell viscous specifics.** Viscous fluxes need face gradients; on cut faces and at 2:1 interfaces the centroid-to-centroid line is not normal to the face, so a correction (SU2's edge-normal correction is the model; the old Chex recentred normal-line quotient is better suited to Cartesian faces) is essential for consistency. Wall stress on a cut cell requires a wall-normal derivative over the distance from the centroid to the wall, which on sliver cells can be ~10⁻⁶ of the leaf size: stiffness (explicit viscous time step ∝ d²/ν) and ill-conditioning. Remedies: cell merging/linking, implicit (line/Newton) treatment, evaluating wall gradient at an *image point* a fixed distance off the wall (IBM style, independent of cut-cell size), or the near-wall quadratic reconstruction. Under-resolved cut cells also produce noisy skin friction because adjacent cut cells have wildly different centroid-to-wall distances; wall models are less sensitive to this because they sample at a controlled height.
3. **Turbulence architecture.** SU2 solves turbulence *segregated* (separate `CTurbSolver` with its own Jacobian, loosely coupled per iteration, flow frozen during the turbulence solve; turbulence solved only on the finest MG level). Chex's solvers are a coupled block system (Newton–Krylov with block-Jacobi/ILU/HYPRE, FAS agglomeration MG). For Newton robustness and a consistent adjoint, a **coupled** (Dim+3 or Dim+4 component) state is preferable, with SA-neg for positivity; SU2's segregated design is a fallback for a first cut.
4. **Adjoint consistency.** SU2 gets every physics model's discrete adjoint for free from CoDiPack. Chex's adjoint is hand-linearised for the matrix-free path and FD-coloured for the assembled path. The assembled FD path already gives a consistent adjoint for any new term whose stencil radius is declared (`adjoint.stencil_radius`); the matrix-free path needs hand linearisation, or Chex should adopt templated point kernels (scalar type as template parameter, like SU2's newer `CScalarFlux_SA<Double,...>` templates and `numerics_simd`) so a forward-mode dual-number type (e.g. Kokkos-compatible Sacado or a small in-house `Dual<N>`) produces exact Jacobians on GPU. Frozen-turbulence adjoints are known to give wrong sensitivities and bad adaptation indicators for RANS; avoid.
5. **GPU.** All SU2 physics are CPU (OpenMP+MPI, some SIMD). Chex's Kokkos design means every physics kernel (transport properties, viscous flux, turbulence source, wall model Newton iteration) must be a branch-light `KOKKOS_INLINE_FUNCTION` point kernel with no virtual dispatch: SU2's runtime-polymorphic `CFluidModel`/`CViscosityModel` hierarchy should become compile-time variants (`std::variant`-free tagged structs or templates), and table/MLP models must live in device memory.
6. **Multiphysics breadth.** Most of SU2's breadth (incompressible, combustion, NEMO, FEA, DG, radiation) is outside a Cart3D-style aerospace code's core. The highest-value of these for Chex are thermally perfect / equilibrium gas, NEMO for hypersonics, CHT for thermal loads, and static aeroelasticity via re-cutting (a unique strength of cut-cell: no mesh deformation).

## 2. Roadmap items

Items are grouped: (A) foundations, (B) laminar Navier–Stokes, (C) wall treatment and wall models, (D) RANS turbulence, (E) transition and scale-resolving, (F) gas and fluid models, (G) source terms and frame models, (H) heat, CHT, radiation, (I) reacting / nonequilibrium, (J) incompressible / low Mach, (K) structures and FSI, (L) other SU2 solver types, (M) verification and validation.

**Group A — Foundations**

<a id="PHY-001"></a>

### PHY-001 · Device-side physics model layer (templated point kernels)
- **Priority:** P0
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** A small, compile-time-dispatched model layer under `src/solvers/physics/` that every new physics term plugs into: `ThermoModel` (EOS: `pressure(rho,e)`, `temperature`, `sound_speed`, `dp/drho|e`, `dp/de|rho`, `cp`, `e(rho,T)`), `ViscosityModel`, `ConductivityModel`, `TurbulenceModel` (source, eddy viscosity, diffusion coefficients, BC values), and `WallModel`. Each is a trivially-copyable struct captured by value in Kokkos lambdas, selected by a tag enum and a `switch`/template instantiation at the residual-plan level (no virtuals, no `std::function`), so the kernels are GPU-legal and SIMD-friendly. Kernels are templated on the scalar type (`template <class S>`) so a forward-mode dual-number type can be pushed through them to get exact Jacobians/adjoint products (see "Automatic differentiation of point kernels"). Extend `ConservedLayout`/`PrimitiveLayout`/`LimitedLayout` with a runtime/compile-time `nScalars` tail for turbulence/species variables. Add a `TransportLayout` (mu, k, mu_t) or compute on the fly. Tests: unit tests per model against SU2 values; float-build checks.
- **SU2 reference:** `SU2_CFD/include/fluid/CFluidModel.hpp` (interface: `SetTDState_rhoe`, `SetTDState_PT`, `GetdPdrho_e`, `GetdPde_rho`, `SetLaminarViscosityModel`), `CViscosityModel.hpp`, `CConductivityModel.hpp`; `SU2_CFD/include/numerics/scalar/scalar_edge_flux.hpp` and `numerics/turbulent/turb_sa_edge_flux.hpp` (templated `CScalarFlux_SA<Double,...>` — the AD-friendly template pattern); `SU2_CFD/include/numerics_simd/flow/variables.hpp` (compact primitive structs).
- **Chex integration points:** `src/solvers/physics/Chex_GasModel_K.H` (generalise `GasModel`), `Chex_EulerFlux_K.H`, `Chex_NumericalFlux_K.H`, `src/solvers/euler/Chex_EulerFields.H`, `Chex_EulerConfig.{H,cpp}`, `Chex_EulerConfigTables.H`; layout static-asserts in `EulerResidual::flow_field_groups()`. Caveat: the SIMD host kernels (`Chex_EulerSIMD.H`) rely on SoA columns per component; a variable component count must keep that layout. Keep the inviscid fast paths (`evaluate_regular_faces`, fused register path) intact for Euler runs.

<a id="PHY-002"></a>

### 🟡 PHY-002 · Non-dimensionalisation and reference-state system
- **Status:** 🟡 2026-12-01: Upstream: the free stream can be given as Mach, alpha and beta (chex #140). Still open: temperature/altitude/Reynolds inputs and a dimensional reference state for viscous runs.
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-037](03-boundary-conditions-unsteady-motion.md#BND-037). Master-backlog rating **P0 / S**.
- **What to implement:** Accept free-stream input as (Mach, Reynolds per reference length, T∞, α, β) or dimensional (p∞, T∞, U∞), compute ρ∞, μ∞ (from Sutherland at T∞), and a consistent non-dimensional system (e.g. SU2's `FREESTREAM_VEL_EQ_MACH` / `FREESTREAM_PRESS_EQ_ONE`, or Chex's current a∞ = 1 convention) so that μ_ref = ρ∞ U∞ L / Re. Print a reference-value table at start-up; write reference values into checkpoints and outputs so coefficients (Cf, Ch, y+) are dimensionally right. Validate against SU2's printed non-dimensional table for the same case. Removes the current "nothing is non-dimensionalised; the case must be consistent" trap that also affected `limiter_k`.
- **SU2 reference:** `SU2_CFD/src/solvers/CEulerSolver.cpp` (`SetNondimensionalization`), `config_template.cfg` (`REF_DIMENSIONALIZATION`, `REYNOLDS_NUMBER`, `REYNOLDS_LENGTH`, `FREESTREAM_OPTION`, `INIT_OPTION`).
- **Chex integration points:** `src/solvers/euler/Chex_EulerConfig.cpp` (`free_stream_velocity_from_mach`, `free_stream()`), `docs/user/configuration/euler.md`, `src/io/Chex_FlowCheckpoint.cpp`, `src/solvers/adjoint/Chex_EulerFunctional.cpp` (reference dynamic pressure), strand sizing (`src/mesh/strand/Chex_StrandConfig.cpp` already reads `reynolds`, unify).

<a id="PHY-003"></a>

### PHY-003 · Automatic differentiation of point kernels (forward-mode dual numbers on device)
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** Device-side physics model layer (templated point kernels)
- **Depends on (IDs):** [PHY-001](#PHY-001)
- **Consolidated:** this is the canonical item for an overlap; also covered by [ADJ-041](04-adjoint-design-adaptation.md#ADJ-041). Master-backlog rating **P1 / M**. Replaces float FD face blocks; makes every new model adjoint-ready.
- **What to implement:** A `Dual<N>` (or Kokkos/Sacado `SFad`) scalar usable in device code, and Jacobian assembly by seeding the face states (left/right primitives + gradients) of each flux/source kernel. Use it for (a) the compact/exact block Jacobians in the Newton and implicit-stage preconditioners, (b) the matrix-free adjoint's transpose products (reverse via local Jacobian blocks transposed), (c) unit-testing hand-derived Jacobians. This replaces hand-linearising every new viscous/turbulence/wall-model term — the single biggest maintenance cost of adding physics to a hand-linearised adjoint. Validate with Taylor tests against the existing FD-coloured assembled Jacobian (`adjoint.verify`).
- **SU2 reference:** SU2 uses CoDiPack for everything (`Common/include/code_config.hpp`, `Common/include/basic_types/ad_structure.hpp`); the local-Jacobian-by-AD idea is in `SU2_CFD/include/numerics_simd/CNumericsSIMD.hpp` / `flow/diffusion/viscous_fluxes.hpp` (SIMD Jacobians written by hand alongside the fluxes, showing what must be produced).
- **Chex integration points:** `src/solvers/physics/Chex_EulerJacobian_K.H`, `src/solvers/euler/Chex_EulerCompactJacobian.cpp`, `src/solvers/adjoint/Chex_EulerAdjointOperator.cpp` (currently rejects order > 2, wall quadrature etc.), `src/solvers/time/Chex_EulerImplicitStep.cpp`. GPU caveat: register pressure grows with N; seed per face side in chunks.

<a id="PHY-004"></a>

### PHY-004 · Exact wall distance field
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [MSH-004](05-meshing-parallel-io-infrastructure.md#MSH-004). Master-backlog rating **P0 / M**. BVH makes it exact; prerequisite for NS/RANS.
- **What to implement:** Compute d(x) = min distance from each region centroid (and optionally face centroids/quadrature points) to the wall patches flagged viscous, using the existing device `SurfaceBVH` closest-point query on the input triangulation (exact, not the cut facets). Also store the closest-point id/normal for wall models and for roughness/rotation corrections. Provide per-coarse-level distances (min over agglomerate or recomputed at the agglomerate centroid). For strands, the distance along the strand is known analytically but use the same BVH query for consistency at overset fringes. Option to restrict to a patch list (`wall_distance.patches` already exists in strand config and does nothing). Output the field. Tests: sphere/cube analytic distance, MPI invariance, float build.
- **SU2 reference:** `Common/include/geometry/CGeometry.hpp` (`ComputeWallDistance`, `SetWallDistance(CADTElemClass*,...)`), `Common/include/adt/CADTElemClass.hpp`, roughness handled by adding to distance in `SU2_CFD/src/solvers/CTurbSASolver.cpp` (≈ line 434).
- **Chex integration points:** `src/geometry/Chex_BVH.{H,cpp}`, `Chex_BVH_K.H`; new `RegionField<Real>` in the flow fields; `src/solvers/multigrid/Chex_MeshHierarchy.cpp` for coarse levels; `src/mesh/strand/Chex_StrandConfig.cpp` (`wall_distance.*` currently a no-op); `src/solvers/adaptation/Chex_SolutionTransfer.cpp` (recompute after each adaptation, never transfer).

**Group B — Laminar Navier–Stokes**

<a id="PHY-005"></a>

### PHY-005 · Transport property models (viscosity, conductivity)
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** Device-side physics model layer (templated point kernels)
- **Depends on (IDs):** [PHY-001](#PHY-001)
- **What to implement:** Device functors for laminar viscosity: constant, Sutherland (μ_ref, T_ref, S = 110.4 K; SU2 defaults 1.716e-5, 273.15), power law, polynomial in T (up to quartic, SU2 `MU_POLYCOEFFS`); thermal conductivity: constant Prandtl (Pr = 0.72), constant conductivity, polynomial; turbulent conductivity: constant turbulent Prandtl (Pr_t = 0.9). Each provides value and dμ/dT for Jacobians. Config: `[euler.transport]` (or `[viscous]`) with `viscosity = "sutherland"`, `prandtl`, `prandtl_turbulent`. This restores the removed `[euler.sutherland]` and `prandtl` keys with a cleaner schema.
- **SU2 reference:** `SU2_CFD/include/fluid/CSutherland.hpp`, `CConstantViscosity.hpp`, `CPolynomialViscosity.hpp`, `CConstantPrandtl.hpp`, `CConstantPrandtlRANS.hpp`, `CConstantConductivity.hpp`, `CPolynomialConductivity(RANS).hpp`; `config_template.cfg` `VISCOSITY_MODEL`, `CONDUCTIVITY_MODEL`, `TURBULENT_CONDUCTIVITY_MODEL`.
- **Chex integration points:** `src/solvers/physics/Chex_GasModel_K.H`; config in `src/solvers/euler/Chex_EulerConfig.cpp`; old implementation at git `7e344bc5~1:src/solvers/viscous/Chex_ViscousFlux_K.H`.

<a id="PHY-006"></a>

### PHY-006 · Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Priority:** P0
- **Difficulty:** L
- **Depends on:** Transport property models (viscosity, conductivity); Non-dimensionalisation and reference-state system
- **Depends on (IDs):** [PHY-005](#PHY-005), [PHY-002](#PHY-002)
- **What to implement:** Compressible NS stress τ = μ(∇u + ∇uᵀ − ⅔(∇·u)I), heat flux q = −k∇T, energy flux τ·u − q, evaluated at every face quadrature point. Face gradient = average of the two cells' primitive-variable gradients (u, v, w, T) plus a normal correction using the two cell values: SU2's form `∇φ_f = avg − (avg·t − (φ_j−φ_i)/|d|) t` along the centroid line, or (better for Cartesian/cut faces) the old Chex "recentred normal-line difference quotient" with the expanded high-order correction. Use the unlimited primitive gradient (separate from the limited convective reconstruction). Fast path for uniform Cartesian faces (two-point normal derivative + transverse averages is exact for linears) in the SIMD/fused kernels; general path for explicit faces. Positivity of the two-point coefficient on skewed cut faces must be checked (the heat solver's projected-distance trick is the safe fallback). Order targets: 2nd order at orders 1–2, 2nd at order 3, 3rd at order 4 (as the removed code achieved). Tests: affine-velocity exactness, MMS (Chex's own manufactured NS solution on cut geometry plus SU2's `MMS_NS_TWO_HALF_CIRCLES`/`SPHERES`), Couette/Poiseuille, Blasius.
- **SU2 reference:** `SU2_CFD/include/numerics/flow/flow_diffusion.hpp` (`CAvgGrad_Base::CorrectGradient`, `GetViscousProjFlux`, `SetTauJacobian`, `SetHeatFluxVector`, `CAvgGrad_Flow`, `CGeneralAvgGrad_Flow` for non-ideal EOS), `SU2_CFD/include/numerics/CNumerics.hpp` (`ComputeStressTensor`), `SU2_CFD/include/numerics_simd/flow/diffusion/viscous_fluxes.hpp` and `common.hpp` (vectorised version with corrected gradients and approximate Jacobians — closest analogue to Chex's SIMD kernels).
- **Chex integration points:** new `src/solvers/viscous/` (or `physics/Chex_ViscousFlux_K.H`) + `src/solvers/euler/Chex_EulerFaceEval_K.H`, `Chex_EulerFaceFlux.cpp` (`evaluate_faces`), `Chex_EulerResidualKernels.H`, `Chex_EulerSIMD.H`, `Chex_EulerExecutionPlan.cpp`; gradients from `src/solvers/reconstruction/Chex_LeastSquaresReconstruction.H` / `Chex_MomentReconstruction.H`; face rules `Chex_FaceQuadrature.cpp`. Revive from `7e344bc5~1:src/solvers/euler/Chex_ViscousFaceEval_K.H`. GPU: an extra gradient field (Dim+1 × Dim) and an extra ghost fill per evaluation; fuse with convective gradient fit where the stencil is shared. Adjoint: viscous stencil = neighbours-of-neighbours through the gradient, declare in `stencil_radius`.

<a id="PHY-007"></a>

### PHY-007 · No-slip wall boundary conditions on cut cells (adiabatic, isothermal, heat flux)
- **Priority:** P0
- **Difficulty:** L
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Depends on (IDs):** [PHY-006](#PHY-006)
- **What to implement:** Per-patch wall kinds: `no_slip_adiabatic`, `no_slip_isothermal(T_w)`, `no_slip_heat_flux(q_w)`, `heat_transfer(h, T_∞)` (Robin), and `slip` (current). Wall flux = pressure term + viscous traction: tangential velocity normal derivative from the no-slip condition over the centroid-to-wall distance (u_w − u*)/d with tangential gradient from the LSQ fit, temperature derivative from T_w or zero; μ at T_w. Reinstate the `WallClosure` compile-time concept (`evaluate<Dim,Viscous>(outer, outer_state, gas, geometry, conditions, flux)`) as the seam that wall models plug into. Add wall rows to the viscous (primitive) LSQ fit (u = u_w, T = T_w Dirichlet rows, or ∂T/∂n = 0 Neumann rows) which the inviscid fit does not have. Handle sliver cut cells (d → 0) by evaluating the normal derivative at a sampled point at fixed height (see the image-point item) or through the near-wall quadratic. Support moving-wall velocity (needed for rotating parts) as data. Outputs: wall shear vector, Cf, heat flux, Ch/Stanton. Tests: Couette between concentric cylinders (exact solution on curved cut walls), isothermal heated plate, the SU2 `MMS_NS_UNIT_QUAD_WALL_BC`.
- **SU2 reference:** `SU2_CFD/src/solvers/CNSSolver.cpp` (`BC_HeatFlux_Wall_Generic`, `BC_Isothermal_Wall_Generic`, `BC_HeatTransfer_Wall`), `SU2_CFD/include/solvers/CFVMFlowSolverBase.inl` (`Friction_Forces`), `config_template.cfg` (`MARKER_HEATFLUX`, `MARKER_ISOTHERMAL`, `MARKER_HEATTRANSFER`).
- **Chex integration points:** `src/solvers/euler/Chex_EulerFaceEval_K.H` (`EulerFaceEvaluator::wall`), `Chex_EulerConfigTables.H` (`EulerBoundaryKind`, `WallFlux`), patch mapping (`MeshGeometry::face_patch`), removed code `7e344bc5~1:src/solvers/viscous/Chex_WallClosure_K.H`. Adjoint: wall stress depends on the cell gradient → wider stencil; force functionals (`Chex_EulerFunctional`) remain linear in wall-face flux, which is a nice property to keep (the old code relied on it).

<a id="PHY-008"></a>

### PHY-008 · Image-point / IBM-style wall gradient for small cut cells
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** No-slip wall boundary conditions on cut cells (adiabatic, isothermal, heat flux)
- **Depends on (IDs):** [PHY-007](#PHY-007)
- **What to implement:** For each wall face, define a probe point x_p = x_w + h n at a height h tied to the *leaf* size (e.g. h = 1–1.5 Δx of the leaf, not the cut-cell centroid distance), interpolate the flow state there with the LSQ reconstruction of the containing region (point location through the octree key arithmetic, often the owner or its face neighbour), and compute wall stress/heat flux from (u_p − u_w)/h (or from a wall model at x_p). This removes the dependence of Cf on the arbitrary centroid-to-wall distance of each cut cell (the source of noisy skin friction on cut-cell grids) and is exactly the sampling geometry wall models need. Store probe-point donor region and interpolation weights once per mesh (device ragged table). Compare against the near-wall quadratic and plain centroid differencing on Blasius and the cylinder.
- **SU2 reference:** No direct analogue (SU2 is body-fitted); SU2 wall functions use the first interior node `GetNormal_Neighbor()` in `CNSSolver::SetTau_Wall_WF`. Literature: Berger & Aftosmis AIAA 2012-1301; Capizzano AIAA J 2011 "Turbulent wall model for immersed boundary methods"; Tamaki, Harada, Imamura AIAA J 2017.
- **Chex integration points:** new precomputed table in `src/solvers/euler/Chex_EulerSolver.cpp` initialisation (alongside `WallGroup`); point location via `src/base/Chex_CellKey_K.H` and `src/mesh/Chex_RegionDirectory.cpp`; MPI: probe donors may be ghost regions (one ghost layer may not suffice for h ≈ 1.5Δx — check halo depth in `src/parallel/Chex_HaloPattern.cpp`). Adjoint: linear in donor values, easily differentiated.

<a id="PHY-009"></a>

### PHY-009 · Near-wall quadratic reconstruction (revive Berger–Aftosmis 2012 model)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** No-slip wall boundary conditions on cut cells (adiabatic, isothermal, heat flux)
- **Depends on (IDs):** [PHY-007](#PHY-007)
- **What to implement:** Restore `NearWallQuadratic` (`fitted`, `imposed`, `chord`) from git: U(y) = Ay + By(y − y₁) along the wall normal with B fitted through a second cell or imposed from the wall momentum balance 2B = μ_w⁻¹(I − nn)∇p, tangential sliding of samples onto the normal line, and the 2/√3 diffusive spectral-radius scaling. Keep as an option alongside the image-point method; extend to order ≥ 3 (the old code was order < 3 only) and to temperature. Benchmark against Blasius Cf and the cylinder separation angle.
- **SU2 reference:** none (Chex-specific).
- **Chex integration points:** `7e344bc5~1:src/solvers/viscous/Chex_NearWallModel.H`, `Chex_NearWallQuadratic.{H,cpp}`, `tests/solvers/Chex_NearWallQuadraticTest.cpp`, `cases/verification_validation/flat_plate/` scripts; `docs/dev/euler-spatial/wall-closure.md` at that commit.

<a id="PHY-010"></a>

### PHY-010 · Small-cell stability for viscous terms (stiffness of cut slivers)
- **Priority:** P0
- **Difficulty:** M
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Depends on (IDs):** [PHY-006](#PHY-006)
- **What to implement:** The explicit viscous time step scales as V²/(ν A²) and collapses on slivers; Chex's explicit RK smoother and agglomeration MG will stall. Options to implement and compare: (1) local time stepping with the viscous spectral radius Σ A_f ν_f/d_f (+ the Cart3D/SU2 "viscous Courant" `C_ν` factor) — mandatory baseline; (2) point-implicit treatment of the cut-cell diagonal (Chex already has implicit stage preconditioning, `src/solvers/time/Chex_EulerPrecondition.cpp`) with the exact viscous diagonal block; (3) small-cell merging/linking: aggregate cut regions with volume fraction < κ into a neighbour for both convective and viscous fluxes (Chex already has the `average_kappa` / `average_ring` reconstruction drops, which do not fix the time-step problem); (4) the face-based "flux redistribution" (Colella et al.). Default recommendation: (1)+(2), with merging for κ < 10⁻³. Tests: convergence rate independence from the smallest volume fraction on the rotated-cube and sphere cases.
- **SU2 reference:** `SU2_CFD/src/solvers/CEulerSolver.cpp` / `CFVMFlowSolverBase.inl` `SetTime_Step` (viscous spectral radius `Max_Lambda_Visc`, `K_v = 0.25`), `CNSSolver`; no small-cell treatment (body-fitted).
- **Chex integration points:** `src/solvers/time/Chex_EulerPseudoTime.cpp` (`spectral_radius`), `Chex_EulerPrecondition.cpp`, `Chex_EulerImplicitStep.cpp`, `Chex_RungeKutta.cpp`; merging would touch `src/mesh/Chex_CutCellBuilder.cpp` or be a solver-side agglomeration like `src/mesh/Chex_Coarsen.cpp`. Adjoint must use the same merged operator.

<a id="PHY-011"></a>

### PHY-011 · Viscous fluxes at domain (box) boundaries
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Depends on (IDs):** [PHY-006](#PHY-006)
- **What to implement:** The removed implementation applied no viscous flux at far-field, outflow, symmetry, exact and extrapolate faces. Add: symmetry (zero shear, zero normal heat flux — reflect gradients), far field and outflow (viscous flux from interior gradient or zero normal gradient), exact (MMS: gradient of the exact solution), inflow profiles. Needed for MMS order on box-bounded domains and for channel/duct cases.
- **SU2 reference:** `SU2_CFD/src/solvers/CEulerSolver.cpp` (`BC_Far_Field`, `BC_Sym_Plane` viscous parts in `CFVMFlowSolverBase.inl::BC_Sym_Plane`, `BC_Outlet` viscous contribution via `visc_numerics`).
- **Chex integration points:** `src/solvers/physics/Chex_EulerFlux_K.H` (`characteristic_ghost`, `outflow_ghost`), domain pass in `src/solvers/euler/Chex_EulerFaceFlux.cpp`.

<a id="PHY-012"></a>

### PHY-012 · Viscous Jacobians for Newton, implicit stages and preconditioners
- **Priority:** P0
- **Difficulty:** M
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Depends on (IDs):** [PHY-006](#PHY-006)
- **What to implement:** Add the thin-shear-layer (TSL) approximate viscous Jacobian ∂F_v/∂U_{i,j} ≈ ±(μ A/d)·M(U) to the compact first-order operator used by block-Jacobi/ILU/HYPRE preconditioners and implicit stage smoothing; exact Jacobian-vector products are already matrix-free (finite-difference of the residual) in Newton. Include the wall-face diagonal contribution (no-slip). For the strand line-implicit operator, add the viscous tri-diagonal blocks along strands (where they dominate). Tests: Newton convergence to machine zero on laminar flat plate and cylinder; compare iteration counts against inviscid.
- **SU2 reference:** `SU2_CFD/include/numerics/flow/flow_diffusion.hpp` (`SetTauJacobian`, `SetHeatFluxJacobian`, `CAvgGrad_Base` with `implicit`), `numerics_simd/flow/diffusion/viscous_fluxes.hpp` (`ViscousFluxJacobian`-style approximations).
- **Chex integration points:** `src/solvers/physics/Chex_EulerJacobian_K.H`, `src/solvers/euler/Chex_EulerCompactJacobian.cpp`, `src/solvers/linalg/Chex_BlockMatrix.cpp`, `src/solvers/time/Chex_EulerNewton.cpp`, `src/solvers/strand/Chex_StrandEulerDevice.cpp` (line operator).

<a id="PHY-013"></a>

### PHY-013 · Viscous FAS multigrid on agglomerated levels
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces; Small-cell stability for viscous terms (stiffness of cut slivers)
- **Depends on (IDs):** [PHY-010](#PHY-010), [PHY-006](#PHY-006)
- **What to implement:** Coarse-level viscous operator on agglomerates: first-order convective + a two-point viscous flux with projected distance between agglomerate centroids (as the heat GMG does) or Galerkin-like coarse diffusion; coarse wall faces with the wall distance of the agglomerate. Agglomeration MG is known to degrade for high-aspect viscous cells (implicit-line agglomeration in SU2, `MG_Implicit_Lines`); in Chex the Cartesian cells are isotropic but strands are not — semi-coarsening along strands already exists (four layers at a time). Re-enable and fix the dropped `Chex_NavierStokesMultigridTest`.
- **SU2 reference:** `SU2_CFD/src/integration/CMultiGridIntegration.cpp`, `Common/src/geometry/CMultiGridGeometry.cpp` (implicit lines agglomeration), `CMGOptions` in `option_structure.hpp`.
- **Chex integration points:** `src/solvers/multigrid/Chex_EulerMultigrid.cpp`, `Chex_MeshHierarchy.cpp`, `Chex_LevelTransfer.H`, `src/solvers/heat/Chex_Multigrid.cpp` (two-point coarse diffusion precedent), `7e344bc5~1:tests/solvers/Chex_NavierStokesMultigridTest.cpp`.

<a id="PHY-014"></a>

### PHY-014 · Viscous surface outputs (Cf, Ch, y+, wall shear, separation lines)
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** No-slip wall boundary conditions on cut cells (adiabatic, isothermal, heat flux)
- **Depends on (IDs):** [PHY-007](#PHY-007)
- **What to implement:** Per-wall-face and integrated: skin-friction vector and Cf, wall heat flux and Stanton/Ch, y+ of the first cell (and of the probe point), friction and pressure force/moment split (CD_p, CD_f), total heat load per patch, buffet/separation sensor (SU2 `Buffet_Monitoring`). Surface output in the VTP/VTKHDF writers and loads CSV; history columns. Functionals for adjoint: viscous drag, total heat flux, max heat flux (KS aggregated).
- **SU2 reference:** `SU2_CFD/include/solvers/CFVMFlowSolverBase.inl` (`Friction_Forces`), `SU2_CFD/src/solvers/CNSSolver.cpp` (`Buffet_Monitoring`, `Evaluate_ObjFunc`), `SU2_CFD/src/output/CFlowCompOutput.cpp` (`SKIN_FRICTION`, `HEAT_FLUX`, `Y_PLUS` fields).
- **Chex integration points:** `src/solvers/euler/Chex_EulerPostprocess.cpp`, `src/driver/Chex_EulerPlotFields.H`, `src/solvers/adjoint/Chex_EulerFunctional.{H,cpp}` (`FunctionalKind`), `src/io/Chex_VTKHDF.cpp`; removed `7e344bc5~1:src/solvers/viscous/Chex_WallSurface.{H,cpp}` (`sample_wall_surface` — replace its "viscous minus inviscid evaluation" trick with direct face accumulation).

<a id="PHY-015"></a>

### PHY-015 · Discrete adjoint of the laminar NS residual
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces; Automatic differentiation of point kernels (forward-mode dual numbers on device)
- **Depends on (IDs):** [PHY-003](#PHY-003), [PHY-006](#PHY-006)
- **Duplicate of:** [ADJ-049](04-adjoint-design-adaptation.md#ADJ-049) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Extend `EulerAdjointOperator` (matrix-free reverse face pass) to viscous faces: transpose of the primitive-gradient fit (shared with the convective path), the viscous face kernel's local Jacobian w.r.t. both cells' primitives and gradients, the wall-closure Jacobian, and transport-property derivatives (dμ/dT). Until then, the assembled FD-coloured path gives a consistent adjoint (with a larger colouring radius). Add viscous functionals (skin-friction drag, heat flux). Validate by Taylor test and against FD of the functional; then adjoint-driven adaptation on laminar NACA0012 (M 0.5, Re 5000) and the cylinder.
- **SU2 reference:** `SU2_CFD/src/solvers/CDiscAdjSolver.cpp` (AD-based; useful for what has to be registered: flow state, grid, free-stream, transport parameters), `TestCases/disc_adj_rans`, `TestCases/cont_adj_navierstokes` (continuous counterpart, for cross-checking sensitivities).
- **Chex integration points:** `src/solvers/adjoint/Chex_EulerAdjointOperator.cpp` (`supported()` reason list), `Chex_EulerAdjoint.cpp`, `src/solvers/adaptation/Chex_AdjointErrorEstimate.cpp`, `Chex_StreamedEmbeddedResidual*.{H,cpp}` (embedded-mesh residual must include viscous terms), `Chex_CutCellSensitivity.cpp` (shape sensitivities of wall stress).

<a id="PHY-016"></a>

### PHY-016 · Viscous (laminar NS) strand solver
- **Priority:** P0
- **Difficulty:** L
- **Depends on:** Transport property models (viscosity, conductivity); Non-dimensionalisation and reference-state system
- **Depends on (IDs):** [PHY-005](#PHY-005), [PHY-002](#PHY-002)
- **What to implement:** Viscous fluxes on strand prisms: full NS with LSQ/Green–Gauss gradients in the unstructured surface directions and a high-accuracy normal (strand-direction) derivative (the structured strand direction allows a compact 2nd-order difference); a thin-layer option (strand-normal derivatives only) as a cheaper first step à la Katz/Wissink strand solvers. No-slip walls at layer 0 with y+ ≈ 1 resolution (strands are already sized via `strand.y_plus`). Viscous blocks in the line-implicit operator along strands (essential; the line solver is the right tool for high-aspect cells). Multi-strand (fan) cells at convex edges need careful gradient treatment. Tests: Blasius on a flat plate, laminar cylinder Re = 40 (separation length), laminar NACA0012 (Re 5000, M 0.5), comparing to SU2 `TestCases/navierstokes/{flatplate,cylinder,naca0012}`.
- **SU2 reference:** `SU2_CFD/include/numerics/flow/flow_diffusion.hpp`, `numerics_simd/flow/diffusion/viscous_fluxes.hpp`; Katz, Wissink, Sitaraman, Sankaran "Application of strand meshes to complex aerodynamic flow fields" (JCP 2011).
- **Chex integration points:** `src/solvers/strand/Chex_StrandEulerDevice.{H,cpp}`, `Chex_StrandLineStructure.{H,cpp}`, `Chex_StrandEuler.{H,cpp}`, `src/solvers/physics/Chex_StrandKernels_K.H`, `docs/dev/strand/euler-discretization.md`; `strand_flow` config. Note `docs/theory/strand-meshes.md` "The strand solver is inviscid" must change.

<a id="PHY-017"></a>

### PHY-017 · Viscous overset coupling (strand ↔ Cartesian)
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** Viscous (laminar NS) strand solver; Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Depends on (IDs):** [PHY-006](#PHY-006), [PHY-016](#PHY-016)
- **What to implement:** Fringe depth adequate for the viscous stencil (gradient of a gradient → two layers of receivers each side), interpolation of turbulence variables (non-negative, e.g. interpolate ν̃ with clipping or in log space), hole-cutting preference for the strand mesh near walls (finer wall-normal resolution must win even if the octree cell is "finer" in volume), and the octree's own wall treatment wherever strands are clipped (a wall-model or laminar cut-cell wall must exist there). Conservative join: viscous flux across the join faces. Composite Newton: viscous coupling terms in the strand preconditioner.
- **SU2 reference:** none for overset (SU2 has sliding/mixing-plane interfaces only: `SU2_CFD/include/interfaces/cfd/CSlidingInterface.hpp`, `CConservativeVarsInterface.hpp`).
- **Chex integration points:** `src/mesh/Chex_OversetConnectivity.cpp`, `src/solvers/strand/Chex_OversetTransfer.H`, `Chex_CoupledEuler.cpp`, `Chex_CoupledNewton.cpp`, `src/mesh/Chex_ConservativeStrandJoin.cpp`.

**Group C — Wall treatment and wall models**

<a id="PHY-018"></a>

### PHY-018 · Algebraic wall function for cut-cell RANS (Spalding / Reichardt, Nichols–Nelson compressible)
- **Priority:** P0
- **Difficulty:** M
- **Depends on:** No-slip wall boundary conditions on cut cells (adiabatic, isothermal, heat flux); Image-point / IBM-style wall gradient for small cut cells; Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-007](#PHY-007), [PHY-008](#PHY-008), [PHY-024](#PHY-024)
- **What to implement:** At each wall face, sample (u_t, T, ρ) at the probe/first-cell point at height y, solve the compressible law of the wall for u_τ: Nichols & Nelson (AIAA J 2004) form with Crocco–Busemann temperature (Γ, β, Q, recovery factor Pr^{1/3}) and White–Christoph compressible log law including the Spalding blending (valid for y+ from 1 to ~300, so no switching), by a fixed-iteration Newton on device (bounded iterations, relaxation as SU2 `WALLMODEL_RELFAC`, κ = 0.41, B = 5.5). Impose wall shear τ_w = ρ_w u_τ² along the sampled tangential direction and modelled heat flux; set the eddy viscosity / turbulence variables in the wall cell from the log-layer solution (SA: ν̃ = κ u_τ y; SST: k = u_τ²/√β*, ω = u_τ/(√β* κ y)). Implement through the `WallClosure` seam so the cut-cell residual is unchanged. Count non-converged and y+ < 5 faces (as SU2 does). Tests: zero-pressure-gradient flat plate (TMR 2DZP, Re_L = 5×10⁶) on coarse cut-cell grids (Cf vs Coles), NACA0012 α = 0, 10, 15 (TMR), RAE2822 case 6, compared to SU2 `TestCases/wallfunctions/flatplate` and resolved SU2 runs.
- **SU2 reference:** `SU2_CFD/src/solvers/CNSSolver.cpp` (`SetTau_Wall_WF`, Nichols–Nelson), `SU2_CFD/src/solvers/CIncNSSolver.cpp` (`SetTau_Wall_WF`), `SU2_CFD/src/solvers/CTurbSASolver.cpp` (`SetTurbVars_WF`), `CTurbSSTSolver.cpp` (`SetTurbVars_WF`), `config_template.cfg` (`MARKER_WALL_FUNCTIONS`, `WALLMODEL_KAPPA/B/MINYPLUS/MAXITER/RELFAC`), `TestCases/wallfunctions/flatplate`.
- **Chex integration points:** new `src/solvers/viscous/Chex_WallModel_K.H` implementing the `WallClosure` concept; `src/solvers/euler/Chex_EulerFaceEval_K.H`; wall-face scratch arrays (u_τ per face, warm-started between iterations) in the residual; adjoint: differentiate the converged implicit relation (implicit-function theorem, one scalar derivative per face) rather than the Newton iterations; GPU: fixed iteration count to avoid divergence-dependent warp divergence.

<a id="PHY-019"></a>

### PHY-019 · ODE equilibrium wall model (Berger–Aftosmis style) for cut cells
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** Algebraic wall function for cut-cell RANS (Spalding / Reichardt, Nichols–Nelson compressible)
- **Depends on (IDs):** [PHY-018](#PHY-018)
- **What to implement:** At each wall face, solve the 1D equilibrium boundary-layer ODEs d/dy[(μ + μ_t) du/dy] = 0 (optionally + dp/dx term) and d/dy[(k + k_t) dT/dy + u(μ+μ_t) du/dy] = 0 on a small embedded 1D grid (≈ 30–50 stretched points) from the wall to the matching point, with μ_t from a mixing-length with van Driest damping or from the SA ν̃ profile; tridiagonal solve per face on device. Gives correct compressible heat transfer and better behaviour in mild pressure gradients than an algebraic law. Option to include the pressure-gradient term (non-equilibrium-lite). This is the approach used for Cart3D RANS (Berger & Aftosmis, AIAA 2017-0528 / AIAA J 2018 "An ODE-based wall model for turbulent flow simulations") — the most directly relevant prior art for Chex.
- **SU2 reference:** `Common/include/wall_model.hpp`, `Common/src/wall_model.cpp` (`CWallModel1DEQ` — exactly a 1D equilibrium ODE wall model, used by the DG LES solver; `CWallModelLogLaw`), `SU2_CFD/src/solvers/CFEM_DG_NSSolver.cpp` (how it is called).
- **Chex integration points:** as the algebraic wall function; per-face 1D grids as a device ragged table; batched tridiagonal solves (one thread per face) on GPU.

<a id="PHY-020"></a>

### PHY-020 · Wall functions on strands (coarse first layer)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Algebraic wall function for cut-cell RANS (Spalding / Reichardt, Nichols–Nelson compressible); Viscous (laminar NS) strand solver
- **Depends on (IDs):** [PHY-018](#PHY-018), [PHY-016](#PHY-016)
- **What to implement:** Allow strand meshes with y+ ≈ 30–100 first layers and the same wall closure at layer 0 — cuts the strand cell count and the line-implicit stiffness for preliminary-design runs. Reuse the wall-model kernel; the probe point is the first strand cell centroid. Strand sizing already accepts `y_plus`.
- **SU2 reference:** as above.
- **Chex integration points:** `src/solvers/strand/Chex_StrandEulerDevice.cpp`, `src/mesh/strand/Chex_StrandConfig.cpp`.

<a id="PHY-021"></a>

### PHY-021 · Non-equilibrium / pressure-gradient-sensitive wall models
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** ODE equilibrium wall model (Berger–Aftosmis style) for cut cells
- **Depends on (IDs):** [PHY-019](#PHY-019)
- **What to implement:** Add convective and pressure-gradient terms (thin boundary-layer equations on the per-face 1D grid, Park & Moin-type) or an integral (Pohlhausen-type) model, to improve separated-flow predictions with wall models. Research-grade; evaluate on NASA hump and the 2D bump (TMR) after the equilibrium model is in.
- **SU2 reference:** `config_template.cfg` `NONEQUILIBRIUM_WALL_MODEL` enum (declared in `WALL_FUNCTIONS`; check implementation status in `Common/src/wall_model.cpp` — not implemented for FV).
- **Chex integration points:** same as the ODE wall model.

<a id="PHY-022"></a>

### PHY-022 · Moving and rotating no-slip walls
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** No-slip wall boundary conditions on cut cells (adiabatic, isothermal, heat flux)
- **Depends on (IDs):** [PHY-007](#PHY-007)
- **What to implement:** Per-patch prescribed wall velocity (translation + rotation about an axis: u_w = Ω × (x − x₀) + V), included in the wall closure (the removed code had the terms written out but inactive), the viscous work term, and the mirrored-state inviscid wall flux. Prerequisite for rotating-frame and wheel/ground cases (automotive DrivAer showcase exists in `cases/showcases`).
- **SU2 reference:** `config_template.cfg` `SURFACE_ROTATION_RATE`, `SURFACE_TRANSLATION_RATE`, `MARKER_MOVING`; `CNSSolver::AddDynamicGridResidualContribution`, `TestCases/moving_wall`.
- **Chex integration points:** `WallConditions<Dim>` (wall velocity) in the revived `WallClosure`; patch config in `Chex_EulerConfig.cpp`.

**Group D — RANS turbulence**

<a id="PHY-023"></a>

### PHY-023 · Turbulence–flow coupling architecture (coupled vs segregated)
- **Priority:** P0
- **Difficulty:** M
- **Depends on:** Device-side physics model layer (templated point kernels)
- **Depends on (IDs):** [PHY-001](#PHY-001)
- **What to implement:** Decide and implement how turbulence variables enter the solver. Recommended: **coupled** — extend the conserved state to [ρ, ρu, ρE, ρν̃] (SA) or [.., ρk, ρω] (SST), one residual, one block Jacobian (5×5→6×6/7×7 in 3D), so Newton–Krylov, FAS and the adjoint stay unified; the turbulence convection uses the same reconstructed velocities (first-order upwind for turbulence scalars as SU2 defaults `MUSCL_TURB = NO`), source terms evaluated per region with their (positive-definite-split) Jacobians. Alternative: segregated like SU2 (separate scalar solver, loosely coupled, flow frozen per sweep) as a fallback for robustness studies. Positivity: SA-neg makes negative ν̃ legal; SST needs clipping/limits (`DIMENSIONLESS_LIMIT`). Turbulence-variable limiting and relaxation (`CFL_REDUCTION_TURB`), under-relaxation of ν̃ updates (SU2 caps relative update). State/restart/transfer/checkpoint formats must carry the extra components.
- **SU2 reference:** `SU2_CFD/include/solvers/CTurbSolver.hpp`, `CScalarSolver.{hpp,inl}` (generic scalar FV solver: upwind convection, `ComputeUnderRelaxationFactor`, implicit iteration), `SU2_CFD/include/numerics/scalar/scalar_edge_flux.hpp` (`CUpwScalarFlux`, `CAvgGradScalarBase`), `SU2_CFD/src/integration/CSingleGridIntegration.cpp` (turbulence on fine grid only), `config_template.cfg` (`CONV_NUM_METHOD_TURB`, `MUSCL_TURB`, `TIME_DISCRE_TURB`, `CFL_REDUCTION_TURB`).
- **Chex integration points:** `src/solvers/physics/Chex_GasModel_K.H` layouts, `src/solvers/euler/Chex_EulerFields.{H,cpp}`, `Chex_EulerSolver.{H,cpp}` (field groups, limiter plans), `src/solvers/time/*`, `src/solvers/multigrid/Chex_EulerMultigrid.cpp`, `src/io/Chex_FlowCheckpoint.cpp` (component count/version), `src/solvers/adaptation/Chex_SolutionTransfer.cpp` (transfer ν̃ conservatively as ρν̃, clip ≥ 0). GPU: larger blocks raise register use in the SIMD/fused kernels — benchmark with `chex_euler_throughput_benchmark`.

<a id="PHY-024"></a>

### PHY-024 · Spalart–Allmaras turbulence model (baseline, coupled)
- **Priority:** P0
- **Difficulty:** L
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces; Exact wall distance field; Turbulence–flow coupling architecture (coupled vs segregated); Transport property models (viscosity, conductivity)
- **Depends on (IDs):** [PHY-023](#PHY-023), [PHY-006](#PHY-006), [PHY-005](#PHY-005), [PHY-004](#PHY-004)
- **What to implement:** SA-noft2 (TMR "SA-noft2", the most-used baseline) with: production c_b1 S̃ ν̃ (S̃ with the TMR-recommended limiter S̃ ≥ 0.3 Ω / Allmaras 2012 modification), destruction c_w1 f_w (ν̃/d)², diffusion (1/σ)[∇·((ν+ν̃)∇ν̃) + c_b2|∇ν̃|²] written in conservative form with the c_b2 term split as SU2 does; eddy viscosity μ_t = ρν̃ f_v1; Boussinesq stress with μ + μ_t and k + c_p μ_t/Pr_t; boundary conditions ν̃ = 0 at no-slip walls, free stream ν̃/ν = 3 (TMR) or 3–5, outflow extrapolation; Jacobians of source terms (positive part implicit). Turbulent viscosity in the wall-model path. Outputs: ν̃, μ_t/μ, y+. Verification: TMR SA MMS, 2D zero-pressure-gradient flat plate (grid family), 2D bump-in-channel, NACA0012 at α = 0/10/15 (TMR grids for strands, SU2 `TestCases/rans/naca0012`, `TestCases/vandv/rans/{flatplate,bump_in_channel}`), ONERA M6 RANS (`TestCases/rans/oneram6`).
- **SU2 reference:** `SU2_CFD/include/numerics/turbulent/turb_sources.hpp` (`CSAVariables`, `CSourceBase_TurbSA`, `CSourcePieceWise_TurbSA` building blocks `Omega::Bsl`, `ModVort`, `r::Bsl`, `SourceTerms::Bsl`, `BaselineSA`), `turb_sa_edge_flux.hpp` (`CScalarFlux_SA`), `SU2_CFD/src/solvers/CTurbSASolver.cpp` (`Postprocessing` computes μ_t; BCs `BC_HeatFlux_Wall`, `BC_Far_Field`, `BC_Inlet`), `SU2_CFD/src/variables/CTurbSAVariable.cpp`, `config_template.cfg` (`KIND_TURB_MODEL= SA`, `FREESTREAM_NU_FACTOR`), `TestCases/turbulence_models/sa`.
- **Chex integration points:** new `src/solvers/physics/Chex_TurbulenceSA_K.H`; source pass (per region, like a volume source) in `src/solvers/euler/Chex_EulerSolver.cpp`; diffusion in the viscous face kernel; strand solver equivalent (`Chex_StrandEulerDevice.cpp`). Cut-cell caveat: the destruction term (ν̃/d)² with d from the exact BVH is fine; the source integral on a sliver is small-volume-weighted, but the diffusion flux to the wall face uses d_wall of the centroid → same small-cell stiffness as laminar walls. Adjoint: SA source is nonsmooth (min/max/limiters) — use smooth approximations or accept piecewise derivatives; avoid frozen turbulence.

<a id="PHY-025"></a>

### PHY-025 · SA-neg (negative SA)
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** Allmaras, Johnson & Spalart (ICCFD7-1902, 2012) negative-ν̃ branch: for ν̃ < 0, production c_b1(1 − c_t3)Ω ν̃, destruction −c_w1(ν̃/d)², diffusion coefficient with f_n = (c_n1 + χ³)/(c_n1 − χ³), μ_t = 0. Makes negative excursions (common on coarse cut-cell grids, at overset fringes and with wall models) harmless and keeps Newton–Krylov robust. Should be the default model in Chex (SU2 requires `NEGATIVE` together with `WITHFT2` per TMR "SA-neg"; Chex can allow SA-neg-noft2 under an `experimental` flag as SU2 does).
- **SU2 reference:** `SU2_CFD/include/numerics/turbulent/turb_sources.hpp` (`SourceTerms::Neg`, `NegativeSA`, `ModVort::Neg`), `option_structure.hpp` (`ParseSAOptions` consistency rules), TMR page https://turbmodels.larc.nasa.gov/spalart.html.
- **Chex integration points:** same kernel file as SA; config enum `sa_options = ["negative", "ft2", ...]` mirroring SU2's validation of TMR-standard combinations.

<a id="PHY-026"></a>

### PHY-026 · SA ft2 trip term
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** f_t2 = c_t3 exp(−c_t4 χ²) in production/destruction (standard SA with laminar-suppression term). Needed for TMR "SA" (standard) and SA-neg as defined by TMR. Config flag `ft2`.
- **SU2 reference:** `turb_sources.hpp` (`ft2::Nonzero`, `ft2::Zero`), `SA_OPTIONS::FT2`.
- **Chex integration points:** SA kernel.

<a id="PHY-027"></a>

### PHY-027 · SA Edwards modification
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** Edwards & Chandra (1996) SA-noft2-Edwards: modified S̃ using strain-rate-based S and modified r = tanh(ν̃/(S̃κ²d²))/tanh(1). Improves near-wall convergence on some grids.
- **SU2 reference:** `turb_sources.hpp` (`Omega::Edw`, `ModVort::Edw`, `r::Edw`, `EdwardsSA`).
- **Chex integration points:** SA kernel.

<a id="PHY-028"></a>

### PHY-028 · SA compressibility correction (SA-comp)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** Spalart (2000) mixing-layer compressibility term −C5 ν̃² |∇u|²/a² in the ν̃ equation. Relevant for supersonic jets/shear layers and high-Mach external flows.
- **SU2 reference:** `turb_sources.hpp` (`CCompressibilityCorrection`), `SA_OPTIONS::COMP`.
- **Chex integration points:** SA kernel (needs the velocity gradient, already present).

<a id="PHY-029"></a>

### PHY-029 · SA rotation/curvature correction (SA-R and SA-RC)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** SA-R (Dacles-Mariani et al. 1995): S̃ based on Ω + C_rot min(0, |S| − |Ω|), as in SU2's `ROTATION`. Additionally SA-RC (Shur, Strelets, Travin, Spalart 2000) rotation/curvature multiplier f_r1 with r*, r̃ (requires the material derivative of the strain tensor — steady approximation possible); not in SU2 but standard for vortex-dominated aerospace flows (wingtip vortices, rotor wakes), where Cartesian off-body grids are typically used. Config `sa_options = ["rotation"]` and `["rotation_curvature"]`.
- **SU2 reference:** `turb_sources.hpp` (`SA_OPTIONS::ROT` handling in `CSourcePieceWise_TurbSA`), `option_structure.hpp`.
- **Chex integration points:** SA kernel; SA-RC needs ∂S_ij/∂t + u·∇S_ij (an extra gradient of strain — cost on GPU, maybe compute only in a vortex-sensor region).

<a id="PHY-030"></a>

### PHY-030 · Quadratic constitutive relation (QCR2000, QCR2013, QCR2020)
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** Non-linear Reynolds stress τ_ij^QCR = τ_ij − C_cr1 (O_ik τ_jk + O_jk τ_ik) with normalised rotation tensor O_ik = 2W_ik/√(∂u_m/∂x_n ∂u_m/∂x_n), applied to the turbulent stress only (C_cr1 = 0.3). QCR2013 adds −C_cr2 μ_t √(2S*S*) δ_ij; QCR2020 is a refinement. Model-agnostic (SA or SST). Important for corner-flow separation (DPW wing–body junction) and vortex flows, both typical for Cart3D-style configurations.
- **SU2 reference:** `SU2_CFD/include/numerics/CNumerics.hpp` (`AddQCR`, lines ≈ 520–570), `SA_OPTIONS::QCR2000`.
- **Chex integration points:** viscous face kernel (stress assembly); Jacobian approximation can ignore QCR (as SU2 does).

<a id="PHY-031"></a>

### PHY-031 · SA roughness extension (Boeing / Aupoix–Spalart)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled); Exact wall distance field
- **Depends on (IDs):** [PHY-024](#PHY-024), [PHY-004](#PHY-004)
- **What to implement:** Equivalent sand-grain roughness k_s per wall patch: d_new = d + 0.03 k_s, modified χ = ν̃/ν + c_R1 k_s/d_new (Aupoix & Spalart 2003), and the rough-wall BC ∂ν̃/∂n = ν̃/d at the wall. Config per patch `roughness = k_s` (SU2 `WALL_ROUGHNESS`). Also usable in wall functions (rough log law shift ΔB(k_s+)).
- **SU2 reference:** `SU2_CFD/src/solvers/CTurbSASolver.cpp` (lines ≈ 262–283, 434: modified distance and χ), `config_template.cfg` `WALL_ROUGHNESS`.
- **Chex integration points:** wall-distance field stores closest-patch id → k_s lookup; SA kernel; wall model.

<a id="PHY-032"></a>

### PHY-032 · SA-BCM transition (Bas–Cakmakcioglu)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** Algebraic intermittency γ_BC = 1 − exp(−√(Term1) − √(Term2)) multiplying the SA production, with Re_v, Re_θc from free-stream turbulence intensity (Tu). Zero extra transport equations — a cheap transition capability for natural-laminar-flow airfoils. Config `sa_options = ["bcm"]`, `free_stream.turbulence_intensity`.
- **SU2 reference:** `turb_sources.hpp` (`SA_OPTIONS::BC` in `CSourcePieceWise_TurbSA`), `TestCases/transition/E387_Airfoil` (SA-BCM configs), `TestCases/transition/Schubauer_Klebanoff`.
- **Chex integration points:** SA kernel; free-stream config.

<a id="PHY-033"></a>

### PHY-033 · Menter SST k–ω (2003m, 1994m)
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces; Exact wall distance field; Turbulence–flow coupling architecture (coupled vs segregated)
- **Depends on (IDs):** [PHY-023](#PHY-023), [PHY-006](#PHY-006), [PHY-004](#PHY-004)
- **What to implement:** Two-equation SST (Menter 2003 with the "m" modifications SU2 defaults to: vorticity-free production P = μ_t S² limited by 10β*ρkω (2003) / 20 (1994), F1/F2 blending using exact wall distance, CD_kω cross-diffusion, SST limiter μ_t = ρ a1 k / max(a1 ω, S F2)). Wall BC ω_w = 60ν/(β1 y1²) (needs first-cell distance — on cut cells use the image-point height, a known Cartesian difficulty: ω_w depends on y1², so cut-cell y1 variability produces noisy results; the wall-function ω is the practical cut-cell choice). Free-stream k, ω from Tu and μ_t/μ ratio. Positivity of k, ω (clipping or log-ω formulation). Tests: TMR SST verification cases (flat plate, bump, NACA0012), SU2 `TestCases/rans/{flatplate,naca0012,rae2822}` with `KIND_TURB_MODEL= SST`.
- **SU2 reference:** `SU2_CFD/include/numerics/turbulent/turb_sources.hpp` (`CSourcePieceWise_TurbSST`), `turb_sst_edge_flux.hpp` (`CScalarFlux_SST`), `SU2_CFD/src/solvers/CTurbSSTSolver.cpp` (blending functions in `Postprocessing`, `BC_HeatFlux_Wall`, `SetTurbVars_WF`), `SU2_CFD/src/variables/CTurbSSTVariable.cpp` (`SetBlendingFunc`), `option_structure.hpp` (`ParseSSTOptions`).
- **Chex integration points:** new `src/solvers/physics/Chex_TurbulenceSST_K.H`; otherwise as SA. GPU: F1 needs ∇k·∇ω per region (gradients already fitted). Adjoint: F1/F2 tanh blends are smooth; the limiter max() is not.

<a id="PHY-034"></a>

### PHY-034 · SST variants: vorticity / Kato–Launder production, sustaining terms, compressibility, DLL
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Menter SST k–ω (2003m, 1994m)
- **Depends on (IDs):** [PHY-033](#PHY-033)
- **What to implement:** Production modifiers: `vorticity` (P = μ_t Ω²), `kato_launder` (P = μ_t SΩ) — both reduce stagnation-point turbulence over-production, important at leading edges; `sustaining` (SST-sust: free-stream decay prevention, Spalart–Rumsey sustaining terms); compressibility corrections Wilcox (F(M_t) dilatational dissipation) and Sarkar; `dimensionless_limit` lower clipping. Config as a list mirroring SU2's `SST_OPTIONS` with the same mutual-exclusion validation.
- **SU2 reference:** `option_structure.hpp` (`SST_OPTIONS`, `ParseSSTOptions`), `turb_sources.hpp` (`CSourcePieceWise_TurbSST`), `CTurbSSTSolver.cpp`.
- **Chex integration points:** SST kernel; `Chex_EulerConfigTables.H`-style option tables.

<a id="PHY-035"></a>

### PHY-035 · SST rough-wall boundary conditions
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Menter SST k–ω (2003m, 1994m)
- **Depends on (IDs):** [PHY-033](#PHY-033)
- **What to implement:** ω_w from k_s+ (Wilcox 1998: S_R = (50/k_s+)² / Wilcox 2006 variant), and the Knopp and Aupoix eddy-viscosity-limiter rough-wall models (k_w ≠ 0). Per-patch k_s.
- **SU2 reference:** `option_structure.hpp` (`ROUGHSST_MODEL`), `CTurbSSTSolver.cpp` (`BC_HeatFlux_Wall` rough branch), `config_template.cfg` `KIND_ROUGHSST_MODEL`.
- **Chex integration points:** SST wall BC.

<a id="PHY-036"></a>

### PHY-036 · SST uncertainty quantification (eigenspace perturbation)
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Menter SST k–ω (2003m, 1994m)
- **Depends on (IDs):** [PHY-033](#PHY-033)
- **What to implement:** Emory/Iaccarino eigenspace perturbation of the Reynolds stress anisotropy (perturb eigenvalues toward 1C/2C/3C limiting states, optional eigenvector permutation, magnitude δ_B) to bound RANS model-form uncertainty. Run as several perturbed solves. Useful for design margins, not core.
- **SU2 reference:** `SU2_CFD/include/numerics/CNumerics.hpp` (`ComputePerturbedRSM`, `EigenDecomposition`-related helpers), `SST_OPTIONS::UQ`, `config_template.cfg` (`UQ_COMPONENT`, `UQ_DELTA_B`, `UQ_PERMUTE`, `UQ_URLX`), `TestCases/rans_uq`.
- **Chex integration points:** viscous stress assembly; driver for perturbation sweeps.

<a id="PHY-037"></a>

### PHY-037 · Turbulent heat flux and transport closures
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** Effective conductivity k_eff = c_p(μ/Pr + μ_t/Pr_t), effective viscosity μ + μ_t in all viscous kernels; optional variable Pr_t. For SST, the turbulent kinetic energy contribution −⅔ρk δ_ij in the stress and k in total energy (SU2 includes ρk in the stress when SST is active — decide consistently).
- **SU2 reference:** `SU2_CFD/include/fluid/CConstantPrandtlRANS.hpp`, `CNumerics::ComputeStressTensor(..., turb_ke, ...)`.
- **Chex integration points:** viscous face kernel, transport model layer.

<a id="PHY-038"></a>

### PHY-038 · Turbulence free-stream, inflow and fixed-value controls
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** Free-stream ν̃ factor (TMR: ν̃∞ = 3ν∞), turbulence intensity and eddy-viscosity ratio for SST, per-patch inflow turbulence values, and SU2's `TURB_FIXED_VALUES` (hold turbulence at free-stream values upstream of a plane to stop free-stream decay — useful on large Cartesian far-field domains, which Chex always has). Initial condition options (uniform free stream; 'laminar start' then switch on turbulence).
- **SU2 reference:** `config_template.cfg` (`FREESTREAM_NU_FACTOR`, `FREESTREAM_TURBULENCEINTENSITY`, `FREESTREAM_TURB2LAMVISCRATIO`, `TURB_FIXED_VALUES`, `TURB_FIXED_VALUES_DOMAIN`), `CTurbSolver.cpp` (`Impose_Fixed_Values`).
- **Chex integration points:** `src/solvers/euler/Chex_EulerConfig.cpp`, `src/driver/Chex_FlowInitialization.cpp`.

<a id="PHY-039"></a>

### PHY-039 · Turbulence on multigrid coarse levels
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled); Viscous FAS multigrid on agglomerated levels
- **Depends on (IDs):** [PHY-024](#PHY-024), [PHY-013](#PHY-013)
- **What to implement:** Choose between (a) SU2's approach: turbulence solved on the fine level only, μ_t restricted (volume-weighted) and frozen on coarse levels; (b) full FAS on the coupled system with first-order turbulence on coarse levels and positivity-preserving prolongation (Chex already scales corrections to keep ρ and p above half — extend to ν̃ with SA-neg allowing negative). Coarse wall distances from the hierarchy. Evaluate on flat plate and NACA0012 RANS.
- **SU2 reference:** `SU2_CFD/src/integration/CMultiGridIntegration.cpp`, `CSingleGridIntegration.cpp` (`SetRestricted_EddyVisc`, `SetRestricted_Solution` for turbulence).
- **Chex integration points:** `src/solvers/multigrid/Chex_EulerMultigrid.cpp`, `Chex_FasCorrection_K.H`, `Chex_LevelTransfer.H`.

<a id="PHY-040"></a>

### PHY-040 · Discrete adjoint of RANS (no frozen turbulence)
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled); Discrete adjoint of the laminar NS residual; Automatic differentiation of point kernels (forward-mode dual numbers on device)
- **Depends on (IDs):** [PHY-003](#PHY-003), [PHY-024](#PHY-024), [ADJ-049](04-adjoint-design-adaptation.md#ADJ-049)
- **Duplicate of:** [ADJ-050](04-adjoint-design-adaptation.md#ADJ-050) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Fully linearised RANS adjoint (flow + ν̃ + wall model + wall-distance-dependent terms held fixed in state but differentiated for shape sensitivity), matrix-free via AD local Jacobians, with the coupled block system. Handle non-smooth terms (SA min/max limiters, wall-function iteration via implicit-function theorem). Error estimation for adaptation must include turbulence residual weighted by the ν̃ adjoint. Validate: Taylor test, sensitivity vs FD of drag on RAE2822/NACA0012, compare with SU2 `TestCases/disc_adj_rans` sensitivities on equivalent geometry. Shape sensitivity of the wall distance (d(d)/dX) — SU2 includes it via AD; Chex's `CutCellSensitivity` needs a wall-distance term.
- **SU2 reference:** `SU2_CFD/src/solvers/CDiscAdjSolver.cpp`, `SU2_CFD/src/iteration/CDiscAdjFluidIteration.cpp`, `TestCases/disc_adj_rans`, `TestCases/cont_adj_rans` (frozen-viscosity comparison).
- **Chex integration points:** `src/solvers/adjoint/*`, `src/solvers/adaptation/Chex_AdjointErrorEstimate.cpp`, `Chex_StreamedEmbeddedResidual*`, `src/solvers/multigrid/Chex_AdjointMultigrid.cpp`.

<a id="PHY-041"></a>

### PHY-041 · RANS on strands (SA/SST with line-implicit solve)
- **Priority:** P0
- **Difficulty:** M
- **Depends on:** Viscous (laminar NS) strand solver; Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024), [PHY-016](#PHY-016)
- **What to implement:** Port the turbulence model kernels to the strand device operator: source per strand cell, strand-normal diffusion in the line-implicit blocks, wall distance along strands (exact BVH distance for consistency), SA-neg default. This is the resolved-RANS accuracy path for Chex (near-body strands at y+ ≈ 1, Cartesian off-body), equivalent to the Helios strand/Cartesian RANS approach. Distributed strand solve (currently replicated per rank) will become a bottleneck at RANS strand resolutions — flag as a dependency on the strand-parallel work (other auditors' scope).
- **SU2 reference:** `SU2_CFD/src/solvers/CTurbSASolver.cpp`, `turb_sources.hpp`.
- **Chex integration points:** `src/solvers/strand/Chex_StrandEulerDevice.{H,cpp}`, `Chex_StrandLineStructure.cpp`, `src/solvers/physics/Chex_StrandKernels_K.H`, overset transfer of ν̃.

<a id="PHY-042"></a>

### PHY-042 · Turbulence output fields
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024)
- **What to implement:** Volume outputs: ν̃ (or k, ω), μ_t, μ_t/μ, wall distance, vorticity, Q-criterion, λ2, strain magnitude, DDES shielding f_d, SST F1/F2, production/destruction terms (debugging), turbulence residual in history. Surface: y+, Cf, u_τ, wall-model convergence flag.
- **SU2 reference:** `SU2_CFD/src/output/CFlowOutput.cpp` (`SetVolumeOutputFieldsScalarSolution`, `LoadVolumeDataScalar`: `EDDY_VISCOSITY`, `NU_TILDE`, `WALL_DISTANCE`, `Q_CRITERION`, `DES_LENGTHSCALE`).
- **Chex integration points:** `src/driver/Chex_EulerPlotFields.H`, `src/solvers/euler/Chex_EulerPostprocess.cpp`, `src/io/Chex_VTKHDF.cpp`.

**Group E — Transition and scale-resolving models**

<a id="PHY-043"></a>

### PHY-043 · Langtry–Menter γ–Re_θ transition model (LM)
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** Menter SST k–ω (2003m, 1994m); Spalart–Allmaras turbulence model (baseline, coupled)
- **Depends on (IDs):** [PHY-024](#PHY-024), [PHY-033](#PHY-033)
- **What to implement:** Two additional transport equations (intermittency γ and transition-onset momentum-thickness Reynolds number Re_θt) coupled to SST (and SA, as SU2 allows), with effective intermittency γ_eff = max(γ, γ_sep) modifying the k production/destruction. Correlation options: Menter–Langtry (default for SST), Malan (default for SA), Suluksna, Krause, Krause-hypersonic, Medida, Medida–Baeder; `LM2015` cross-flow extension (Langtry 2015 C_F term, needs helicity/stationary cross-flow Reynolds number); roughness-induced (HROUGHNESS). Free-stream Tu and decay control. Requires local (non-integral) quantities only — compatible with cut cells, but the transition location is very sensitive to near-wall resolution, so it is realistic only on strands (resolved BL). Tests: T3A flat plate, Schubauer–Klebanoff, E387 airfoil.
- **SU2 reference:** `SU2_CFD/src/solvers/CTransLMSolver.cpp`, `SU2_CFD/include/numerics/turbulent/transition/{trans_sources.hpp (CSourcePieceWise_TransLM), trans_edge_flux.hpp (CScalarFlux_TransLM), trans_correlations.hpp (TransLMCorrelations)}`, `option_structure.hpp` (`LM_OPTIONS`, `TURB_TRANS_CORRELATION`), `TestCases/transition/{T3A_FlatPlate,Schubauer_Klebanoff,E387_Airfoil}`.
- **Chex integration points:** turbulence layer, strand solver; adds 2 components to the coupled state (Dim+6 in 3D with SST).

<a id="PHY-044"></a>

### ✅ PHY-044 · Physical-time (dual-time) integration — prerequisite for unsteady physics
- **Status:** ✅ 2026-12-01: Duplicate of NUM-023: done upstream as `[euler.unsteady]` (chex #149).
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **Duplicate of:** [NUM-023](02-numerical-methods.md#NUM-023) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** BDF1/BDF2 dual-time stepping wrapped around the existing pseudo-time/Newton/FAS solvers (unsteady residual R* = R + V(3Uⁿ⁺¹ − 4Uⁿ + Uⁿ⁻¹)/(2Δt)), physical-time-step-aware local pseudo-time, time-averaged outputs, windowed averaging for unsteady functionals. Listed here because DES/DDES/LES/gusts/unsteady CHT depend on it; numerics agents may own the full design. Note for cut cells on static meshes the geometric conservation law is trivial; with moving bodies (re-cut per step) it is not (fresh/dead cells).
- **SU2 reference:** `SU2_CFD/src/solvers/CFVMFlowSolverBase.inl` (`SetResidual_DualTime`), `SU2_CFD/src/iteration/CFluidIteration.cpp`, `config_template.cfg` (`TIME_MARCHING= DUAL_TIME_STEPPING-2ND_ORDER`, `TIME_STEP`, `INNER_ITER`, `WINDOW_FUNCTION`).
- **Chex integration points:** `src/solvers/time/Chex_EulerSolveSession.cpp`, `Chex_EulerPseudoTime.cpp`, `Chex_EulerNewton.cpp`, `src/solvers/multigrid/Chex_EulerMultigrid.cpp`, checkpoint (two previous levels).

<a id="PHY-045"></a>

### PHY-045 · Hybrid RANS/LES: SA-DES, SA-DDES, SA-IDDES/EDDES/ZDES
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled); Physical-time (dual-time) integration — prerequisite for unsteady physics
- **Depends on (IDs):** [NUM-023](02-numerical-methods.md#NUM-023), [PHY-024](#PHY-024)
- **What to implement:** Replace d in the SA destruction term by d̃ = min(d, C_DES Δ) (DES97), DDES shielding d̃ = d − f_d max(0, d − C_DES Δ) with f_d = 1 − tanh((8 r_d)³); filter widths: Δ_max (DDES), vorticity-aligned Δ_ω (ZDES-like, Mockett/Deck), shear-layer-adapted Δ_SLA with F_KH (EDDES, Shur et al. 2015); IDDES (not in SU2) optionally. Cartesian octree: Δ for a cut cell should use the *leaf* box (Δ_max = max leaf edge), not the cut volume, to avoid grid-induced separation and spurious LES switching in slivers; anisotropic (directional) leaves need Δ_ω/Δ_SLA. Output f_d, DES length scale. Tests: SU2 `TestCases/ddes/flatplate` (shielding check), backward-facing step or cylinder in subcritical regime. Cartesian grids are well suited to the LES region (isotropic cells, low dispersion if a low-dissipation flux is used).
- **SU2 reference:** `SU2_CFD/src/solvers/CTurbSASolver.cpp` (`SetDES_LengthScale`), `option_structure.hpp` (`ENUM_HYBRIDRANSLES`), `config_template.cfg` (`HYBRID_RANSLES`, `DES_CONST`, `LES_FILTER_WIDTH`, `ENFORCE_LES`), `TestCases/ddes`.
- **Chex integration points:** SA kernel (length-scale input), leaf-size lookup from `CellKey` in the residual; dual time.

<a id="PHY-046"></a>

### PHY-046 · Low-dissipation flux blending for scale-resolving simulations
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Hybrid RANS/LES: SA-DES, SA-DDES, SA-IDDES/EDDES/ZDES
- **Depends on (IDs):** [PHY-045](#PHY-045)
- **What to implement:** Blend the upwind dissipation of the numerical flux with a central flux in LES regions: Travin–Shur (NTS) blending σ based on vorticity/strain and Δ, or DDES-f_d-based blending (SU2 `FD`), each optionally with the Ducros shock sensor. Requires a Roe- or HLLC-type flux with an explicit dissipation term (Chex HLLC/LLF qualify). Also kinetic-energy-preserving central fluxes as a longer-term option.
- **SU2 reference:** `SU2_CFD/src/solvers/CNSSolver.cpp` (`SetRoe_Dissipation`), `SU2_CFD/include/numerics/flow/convection/roe.hpp` (`CUpwRoeBase_Flow` with `roeDissipation`), `option_structure.hpp` (`ENUM_ROELOWDISS`), `config_template.cfg` (`ROE_LOW_DISSIPATION`).
- **Chex integration points:** `src/solvers/physics/Chex_NumericalFlux_K.H`, `Chex_EulerFaceEval_K.H` (per-face blending factor field).

<a id="PHY-047"></a>

### PHY-047 · Stochastic backscatter model
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Hybrid RANS/LES: SA-DES, SA-DDES, SA-IDDES/EDDES/ZDES
- **Depends on (IDs):** [PHY-045](#PHY-045)
- **What to implement:** Langevin-equation stochastic forcing in the momentum equations (and optionally ν̃) to accelerate RANS-to-LES transition in grey areas, with smoothing iterations, box restriction and diagnostics. Research option only.
- **SU2 reference:** `config_template.cfg` (`STOCHASTIC_BACKSCATTER`, `SBS_*` options), `TestCases/backscatter`, `SU2_CFD/src/solvers/CTurbSASolver.cpp` (Langevin equations, ≈ lines 58 and 241).
- **Chex integration points:** source pass; RNG on device (Kokkos Random).

<a id="PHY-048"></a>

### PHY-048 · LES subgrid-scale models (Smagorinsky, WALE, Vreman) and wall-modelled LES
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Physical-time (dual-time) integration — prerequisite for unsteady physics; Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Depends on (IDs):** [NUM-023](02-numerical-methods.md#NUM-023), [PHY-006](#PHY-006)
- **What to implement:** Eddy-viscosity SGS models from the resolved velocity gradient with filter width from the leaf size; WALE/Vreman preferred (vanish at walls/laminar regions). Combine with the ODE/log-law wall model for WMLES — a natural fit for Cartesian cut-cell grids (isotropic cells, automatic meshing), and the direction NASA LAVA Cartesian WMLES has taken. In SU2 these SGS models live only in the FEM-DG solver.
- **SU2 reference:** `SU2_CFD/include/sgs_model.hpp`, `sgs_model.inl` (`CSmagorinskyModel`, `CWALEModel`, `CVremanModel`), `option_structure.hpp` (`TURB_SGS_MODEL`), `Common/include/wall_model.hpp` (`CWallModel1DEQ`, `CWallModelLogLaw`).
- **Chex integration points:** viscous face kernel (μ + μ_sgs), wall-model seam.

**Group F — Gas and fluid models**

<a id="PHY-049"></a>

### PHY-049 · Generalised equation-of-state interface and non-ideal fluxes
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** Device-side physics model layer (templated point kernels)
- **Depends on (IDs):** [PHY-001](#PHY-001)
- **What to implement:** Make every flux, ghost state, positivity check, limiter variable and Jacobian go through EOS calls (p(ρ,e), T(ρ,e), c(ρ,e), ∂p/∂ρ|_e, ∂p/∂e|_ρ) instead of hard-coded (γ − 1). Generalise HLLC/Roe to arbitrary EOS (SU2 `CUpwGeneralHLLC_Flow`, `CUpwGeneralRoe_Flow`), characteristic BCs (Riemann invariants for real gas need numerical integration or linearisation), viscous flux with general T and cp (SU2 `CGeneralAvgGrad_Flow`). Keep a calorically-perfect fast path specialised at compile time so Euler performance is unchanged. Tests: perfect gas through the general path must reproduce current results bitwise (or to round-off).
- **SU2 reference:** `SU2_CFD/include/fluid/CFluidModel.hpp`, `CIdealGas.hpp`; `SU2_CFD/include/numerics/flow/convection/hllc.hpp` (`CUpwGeneralHLLC_Flow`), `roe.hpp`, `flow_diffusion.hpp` (`CGeneralAvgGrad_Flow`), `flow_sources.hpp` (`CSourceGeneralAxisymmetric_Flow`).
- **Chex integration points:** `src/solvers/physics/Chex_GasModel_K.H`, `Chex_EulerFlux_K.H`, `Chex_NumericalFlux_K.H`, `Chex_EulerJacobian_K.H`, `Chex_Limiter_K.H` (positivity `positive_density_pressure` arithmetic-order invariant), `src/solvers/euler/Chex_EulerSIMD.H`.

<a id="PHY-050"></a>

### PHY-050 · Thermally perfect gas (cp(T) polynomials / NASA 7-coefficient)
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Generalised equation-of-state interface and non-ideal fluxes
- **Depends on (IDs):** [PHY-049](#PHY-049)
- **What to implement:** Ideal gas with temperature-dependent cp (NASA polynomials or SU2-style quartic `CP_POLYCOEFFS`), e(T) integrated analytically, T(e) by Newton (2–3 iterations, warm-started from the cell T), γ(T) varying — needed for hot jets, scramjet inlets, re-entry at moderate enthalpy (vibrational excitation without dissociation). Single-species air and a multi-species frozen mixture variant.
- **SU2 reference:** `SU2_CFD/include/fluid/CIncIdealGasPolynomial.hpp` (incompressible only in SU2), `CFluidScalar.hpp` (mixture cp), NEMO thermodynamics in `CSU2TCLib.cpp` (vibrational energy per species).
- **Chex integration points:** EOS layer; temperature as an auxiliary field cached per region for the Newton warm start.

<a id="PHY-051"></a>

### PHY-051 · Equilibrium air (tabulated / curve fits)
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Generalised equation-of-state interface and non-ideal fluxes
- **Depends on (IDs):** [PHY-049](#PHY-049)
- **What to implement:** Equilibrium-chemistry air EOS (Tannehill–Mugge/Srinivasan curve fits for p(ρ,e), T(ρ,e), a(ρ,e), or a precomputed (log ρ, log e) table generated with Mutation++/Cantera, bilinear/bicubic on device) with equilibrium transport properties. Gives most of the aerodynamic effect of high-enthalpy flows (shock standoff, Cp) at a fraction of NEMO's cost; not in SU2 core (SU2 reaches equilibrium only via Mutation++ in NEMO). A pragmatic hypersonic first step for a Cart3D-style code.
- **SU2 reference:** `SU2_CFD/src/fluid/CMutationTCLib.cpp` (Mutation++ wrapper — can generate tables), `SU2_CFD/src/fluid/CDataDrivenFluid.cpp` (LUT/MLP lookup mechanics usable for any table).
- **Chex integration points:** EOS layer; device table storage (Kokkos View, texture-friendly layout).

<a id="PHY-052"></a>

### PHY-052 · Cubic real-gas EOS: van der Waals and Peng–Robinson
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Generalised equation-of-state interface and non-ideal fluxes
- **Depends on (IDs):** [PHY-049](#PHY-049)
- **What to implement:** PR and vdW with critical constants and acentric factor, departure functions for e, h, s, c; consistent T(ρ,e) inversion. Mostly relevant to turbomachinery/ORC (NICFD), less for external aero; include for completeness and as a test of the EOS abstraction.
- **SU2 reference:** `SU2_CFD/src/fluid/CPengRobinson.cpp`, `CVanDerWaalsGas.cpp`, `config_template.cfg` (`FLUID_MODEL= PR_GAS|VW_GAS`, `CRITICAL_*`, `ACENTRIC_FACTOR`), `TestCases/nicf/edge`.
- **Chex integration points:** EOS layer.

<a id="PHY-053"></a>

### PHY-053 · CoolProp / external property libraries
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Generalised equation-of-state interface and non-ideal fluxes
- **Depends on (IDs):** [PHY-049](#PHY-049)
- **What to implement:** CoolProp calls are host-only C++ and not Kokkos-device safe; implement as an *offline table generator* (build a (ρ,e) LUT on the host from CoolProp at startup, then evaluate the table on device) rather than calling CoolProp in kernels as SU2 does. Same for transport properties (CoolProp viscosity/conductivity).
- **SU2 reference:** `SU2_CFD/src/fluid/CCoolProp.cpp`, `SU2_CFD/include/fluid/CCoolPropViscosity.hpp`, `CCoolPropConductivity.hpp`, `TestCases/nicf/coolprop`.
- **Chex integration points:** EOS layer; optional TPL in `tpls/` and CMake option.

<a id="PHY-054"></a>

### PHY-054 · Data-driven fluid model (MLP / LUT entropy-based EOS)
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Generalised equation-of-state interface and non-ideal fluxes
- **Depends on (IDs):** [PHY-049](#PHY-049)
- **What to implement:** Entropy-based thermodynamics s(ρ,e) represented by a multilayer perceptron (or LUT); all state quantities from s and its first/second derivatives (T = 1/s_e, p = −ρ² T s_ρ, c² from Hessian), physics-informed (PINN) variant. On GPU: small dense MLP inference per cell is cheap and well-suited to Kokkos (batched matvec in registers/shared memory); needs a Kokkos port of MLPCpp evaluation including derivatives. Also the generic machinery for flamelet LUT/MLP lookups.
- **SU2 reference:** `SU2_CFD/src/fluid/CDataDrivenFluid.cpp`, `config_template.cfg` (`INTERPOLATION_METHOD`, `FILENAMES_INTERPOLATOR`, `DATADRIVEN_NEWTON_RELAXATION`, `USE_PINN`), `subprojects/MLPCpp` (MLPCpp library used by `CDataDrivenFluid.hpp`), `TestCases/nicf/datadriven`.
- **Chex integration points:** EOS layer; new device MLP evaluator in `src/solvers/physics/`.

**Group G — Source terms and frame models**

<a id="PHY-055"></a>

### PHY-055 · Axisymmetric formulation (2D builds)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none (inviscid part); Laminar viscous flux on Cartesian, 2:1 and cut faces (viscous part)
- **Depends on (IDs):** [PHY-006](#PHY-006)
- **Duplicate of:** [BND-039](03-boundary-conditions-unsteady-motion.md#BND-039) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** In 2D builds, treat y as radius: volume and face measures weighted by r (or source-term form: S = −(1/y)[ρv, ρuv, ρv², (ρE+p)v] + p/y in radial momentum), plus axisymmetric viscous source terms (hoop stress 2μv/y², etc.) and axis (y = 0) symmetry boundary. On cut cells, the exact r-weighted volume/centroid (first moments) is available from the mesher's moments (`RegionMoments`), making the conservative r-weighted form clean. Valuable for nozzles, inlets, bodies of revolution, re-entry capsules at zero incidence. Tests: SU2 `TestCases/axisymmetric_rans` nozzle, supersonic cone (Taylor–Maccoll exact solution).
- **SU2 reference:** `SU2_CFD/include/numerics/flow/flow_sources.hpp` (`CSourceAxisymmetric_Flow`, `CSourceGeneralAxisymmetric_Flow`, `CSourceIncAxisymmetric_Flow`), `CFVMFlowSolverBase.inl` (`ComputeAxisymmetricAuxGradients`), `species_sources.hpp` (`CSourceAxisymmetric_Species`), `TestCases/axisymmetric_rans`, `TestCases/flamelet/05_*_axi`.
- **Chex integration points:** `src/mesh/Chex_RegionMoments.cpp` (r-weighted moments), source pass in `src/solvers/euler/Chex_EulerSolver.cpp`, adjoint (source linearisation), MMS in `tests/support`.

<a id="PHY-056"></a>

### PHY-056 · Volume source-term framework (body force, gravity, user sources)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-038](03-boundary-conditions-unsteady-motion.md#BND-038), [OUT-073](06-outputs-postprocessing-workflows.md#OUT-073). Master-backlog rating **P2 / S**.
- **What to implement:** A generic per-region source pass S(U, x, ∇U) with Jacobian, used by MMS (exists as test-only "ManufacturedSmooth" requiring a source), body force (constant vector), gravity (ρg in momentum, ρg·u in energy), user-defined expression sources via the existing TOML expression parser (`src/parser/Chex_Expression.cpp`) compiled to device bytecode or restricted to closed forms. Shared by turbulence sources, axisymmetry, actuator disks, rotating frame.
- **SU2 reference:** `SU2_CFD/include/numerics/flow/flow_sources.hpp` (`CSourceBase_Flow`, `CSourceBodyForce`, `CSourceGravity`), `config_template.cfg` (`BODY_FORCE`, `BODY_FORCE_VECTOR`, `GRAVITY_FORCE`), `TestCases/user_defined_functions`.
- **Chex integration points:** `src/solvers/euler/Chex_EulerSolver.cpp` (new source group alongside face groups), `Chex_EulerCompactJacobian.cpp`, `src/solvers/adjoint/Chex_EulerAdjointOperator.cpp`.

<a id="PHY-057"></a>

### PHY-057 · Actuator disk as a volume source (with BEM loading)
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Volume source-term framework (body force, gravity, user sources)
- **Depends on (IDs):** [PHY-056](#PHY-056)
- **Duplicate of:** [BND-028](03-boundary-conditions-unsteady-motion.md#BND-028) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Propeller/rotor/fan modelled as a momentum/energy source distributed over the regions intersecting a disk (or a thin cylinder), with prescribed thrust/torque radial distributions (Goldstein/ Hartmann), or blade-element-momentum (BEM) loading from local inflow with airfoil polar tables (SU2's `actuatordisk_bem`). On a Cartesian octree a volume-source disk avoids meshing a disk boundary (SU2 uses an internal boundary-condition pair, which needs a body-fitted disk surface). Refinement box around the disk from the mesher. Tests: SU2 `TestCases/rans/actuatordisk_bem`, `actuatordisk_variable_load` (compare thrust and slipstream).
- **SU2 reference:** `SU2_CFD/src/solvers/CEulerSolver.cpp` (`BC_ActDisk`, `SetActDisk_BEM_VLAD`, `ReadActDisk_InputFile`), `config_template.cfg` (`ACTDISK_TYPE`, `MARKER_ACTDISK`, `ACTDISK_JUMP`, BEM options), `TestCases/rans/{actuatordisk_bem,actuatordisk_variable_load,propeller}`.
- **Chex integration points:** source framework; region-in-disk volume fractions computed once (exact via cut geometry or sampling); mesher refinement regions in `src/base/Chex_Config.cpp`.

<a id="PHY-058"></a>

### PHY-058 · Steady rotating reference frame
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Volume source-term framework (body force, gravity, user sources); Moving and rotating no-slip walls
- **Depends on (IDs):** [PHY-056](#PHY-056), [PHY-022](#PHY-022)
- **Duplicate of:** [BND-041](03-boundary-conditions-unsteady-motion.md#BND-041) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Absolute-velocity formulation in a frame rotating at Ω: convective flux with relative velocity (u − Ω×r) in the face normal speed, source −ρΩ×u in momentum; far-field/inflow BCs consistent with the rotating frame; walls stationary in the rotating frame. Enables steady propeller/rotor-in-hover and turbofan-fan cases on a fixed Cartesian mesh (whole domain rotating, which suits isolated rotors). Tests: SU2 `TestCases/rotating` (e.g. Caradonna–Tung rotor), `TestCases/rans/propeller`.
- **SU2 reference:** `SU2_CFD/include/numerics/flow/flow_sources.hpp` (`CSourceRotatingFrame_Flow`, `CSourceIncRotatingFrame_Flow`), `config_template.cfg` (`GRID_MOVEMENT= ROTATING_FRAME`, `ROTATION_RATE`, `MOTION_ORIGIN`), `TestCases/rotating`.
- **Chex integration points:** face-normal grid speed term in `src/solvers/physics/Chex_NumericalFlux_K.H` (all five fluxes need a grid-velocity argument), source pass, BCs in `Chex_EulerFlux_K.H`.

<a id="PHY-059"></a>

### PHY-059 · Vorticity confinement
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Volume source-term framework (body force, gravity, user sources)
- **Depends on (IDs):** [PHY-056](#PHY-056)
- **Duplicate of:** [BND-040](03-boundary-conditions-unsteady-motion.md#BND-040) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Steinhoff vorticity confinement source ε ρ (N × ω) with N = ∇|ω|/|∇|ω||, scaled by local cell size, to counter numerical vortex diffusion on coarse off-body Cartesian grids (rotor wakes, tip vortices). Energy source consistent with the momentum term. Optional, user-tuned ε.
- **SU2 reference:** `SU2_CFD/include/numerics/flow/flow_sources.hpp` (`CSourceVorticityConfinement`), `config_template.cfg` (`VORTICITY_CONFINEMENT`, `CONFINEMENT_PARAM`).
- **Chex integration points:** source framework (needs ∇ of vorticity magnitude — an extra gradient fit).

<a id="PHY-060"></a>

### PHY-060 · Wind gust source / gust encounter
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Physical-time (dual-time) integration — prerequisite for unsteady physics; Volume source-term framework (body force, gravity, user sources)
- **Depends on (IDs):** [NUM-023](02-numerical-methods.md#NUM-023), [PHY-056](#PHY-056)
- **Duplicate of:** [BND-050](03-boundary-conditions-unsteady-motion.md#BND-050) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Prescribed gust (1-cos, sharp-edged, vortex) introduced through field-velocity method (grid velocity term) so the gust convects without numerical diffusion on the Cartesian far field. For dynamic loads; low priority until unsteady is mature.
- **SU2 reference:** `SU2_CFD/include/numerics/flow/flow_sources.hpp` (`CSourceWindGust`), `config_template.cfg` (`WIND_GUST`, `GUST_TYPE`, `GUST_DIR`, `GUST_WAVELENGTH`, `GUST_AMPL`), `TestCases/gust`.
- **Chex integration points:** grid-velocity argument in fluxes (shared with rotating frame).

**Group H — Heat transfer, CHT and radiation**

<a id="PHY-061"></a>

### PHY-061 · Heat solver upgrades: variable conductivity, sources, Robin and flux BCs, per-patch conditions
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-064](03-boundary-conditions-unsteady-motion.md#BND-064). Master-backlog rating **P2 / S**.
- **What to implement:** Per-component (patch) embedded wall conditions (currently one condition for all components), prescribed heat flux and convective (Robin, h and T∞) conditions, volumetric heat source (constant / ellipsoidal as SU2 `HEAT_SOURCE`), temperature-dependent conductivity k(T) (nonlinear → Picard/Newton), and a linearly exact face gradient on cut/2:1 faces (non-orthogonal correction using the LSQ gradient as the flow viscous flux will) with the two-point term kept implicit for M-matrix safety. Integrated outputs: heat flux per patch. Tests: analytic sphere conduction with flux BC, MMS with variable k.
- **SU2 reference:** `SU2_CFD/src/solvers/CHeatSolver.cpp` (`BC_HeatFlux_Wall`, `BC_Isothermal_Wall`, `Heat_Fluxes`, `Source_Residual`), `SU2_CFD/include/numerics/heat_edge_flux.hpp` (`CScalarFlux_Heat` with corrected gradient), `config_template.cfg` (`HEAT_SOURCE*`, `MARKER_HEATTRANSFER`).
- **Chex integration points:** `src/solvers/heat/Chex_HeatSolver.{H,cpp}`, `Chex_Multigrid.cpp`, `docs/user/configuration/heat.md`, `app/chex_heat.cpp`.

<a id="PHY-062"></a>

### PHY-062 · Solid-region (body interior) meshing for conduction
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** none
- **What to implement:** Mesh the *inside* of geometry components as a second region set: the cut-cell builder already computes the fluid part of each cut leaf exactly; the complementary (solid) polytope is equally available. Add a region classification `solid(component)` with its own index space, faces shared with the fluid at the wetted surface (the cut facets become two-sided interface faces with matching area/centroid by construction — an exact conformal CHT interface, a genuine cut-cell advantage over SU2's non-matching multizone interpolation). Multi-material bodies (component-wise materials). Outputs for solid regions.
- **SU2 reference:** SU2 uses separate zones with separate meshes (`TestCases/coupled_cht`, `TestCases/solid_heat_conduction`); interface interpolation in `SU2_CFD/include/interfaces/cht/CConjugateHeatInterface.hpp`, `Common/src/interface_interpolation/*`.
- **Chex integration points:** `src/mesh/Chex_CutCellBuilder.cpp`, `Chex_ExactClassification.cpp`, `Chex_KeyedClip.cpp`, `Chex_MeshRecords.cpp`, `Chex_VolumeMesh.H`, `docs/dev/mesh/data-model.md` (region semantics), `Chex_Verify.cpp` (volume closure: fluid + solid = leaf), coarsening (`Chex_Coarsen.cpp` must not agglomerate across materials).

<a id="PHY-063"></a>

### PHY-063 · Conjugate heat transfer (fluid–solid coupling)
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** Solid-region (body interior) meshing for conduction; No-slip wall boundary conditions on cut cells (adiabatic, isothermal, heat flux); Heat solver upgrades: variable conductivity, sources, Robin and flux BCs, per-patch conditions
- **Depends on (IDs):** [PHY-061](#PHY-061), [PHY-007](#PHY-007), [PHY-062](#PHY-062)
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-063](03-boundary-conditions-unsteady-motion.md#BND-063). Master-backlog rating **P2 / L**.
- **What to implement:** Couple the flow (NS/RANS, or wall-model heat flux) and the solid conduction solver at the interface: (a) loosely coupled Dirichlet–Neumann/Robin iteration (SU2 `CHT_COUPLING_METHOD`: `DIRECT_TEMPERATURE_ROBIN_HEATFLUX`, `AVERAGED_TEMPERATURE_NEUMANN_HEATFLUX`, etc., relaxation `RELAXATION_FACTOR_CHT`), with time-scale separation (steady fluid + transient solid for heating trajectories); (b) monolithic: the solid temperature as an extra block in the Newton system (feasible since the interface is conformal). Unsteady CHT with different physical time steps. Adjoint CHT (thermal design). Tests: SU2 `TestCases/coupled_cht/comp_2d` (heated cylinders), flat-plate with conducting wall (Luikov analytical).
- **SU2 reference:** `SU2_CFD/src/solvers/CHeatSolver.cpp` (`BC_ConjugateHeat_Interface`), `SU2_CFD/src/solvers/CNSSolver.cpp` (`BC_ConjugateHeat_Interface`), `SU2_CFD/include/interfaces/cht/CConjugateHeatInterface.hpp`, `SU2_CFD/src/drivers/CMultizoneDriver.cpp`, `config_template.cfg` (`MARKER_CHT_INTERFACE`, `CHT_COUPLING_METHOD`), `TestCases/coupled_cht/*`, `TestCases/disc_adj_heat`.
- **Chex integration points:** new coupled driver (`src/driver`, `app/`), `src/solvers/heat/*`, flow wall closure (T_w from solid), adjoint of the coupled system.

<a id="PHY-064"></a>

### PHY-064 · Weakly coupled scalar heat equation in the fluid (passive temperature)
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Generic scalar transport solver (passive scalars, species)
- **Depends on (IDs):** [PHY-066](#PHY-066)
- **What to implement:** Advection–diffusion of temperature on a frozen velocity field (SU2 `WEAKLY_COUPLED_HEAT_EQUATION`), for incompressible-like thermal problems. Minor; mostly a by-product of the scalar transport infrastructure.
- **SU2 reference:** `config_template.cfg` (`WEAKLY_COUPLED_HEAT_EQUATION`, `CONV_NUM_METHOD_HEAT`, `MUSCL_HEAT`), `CHeatSolver::Upwind_Residual`.
- **Chex integration points:** scalar transport solver.

<a id="PHY-065"></a>

### PHY-065 · P1 radiation model
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces; Heat solver upgrades: variable conductivity, sources, Robin and flux BCs, per-patch conditions
- **Depends on (IDs):** [PHY-061](#PHY-061), [PHY-006](#PHY-006)
- **What to implement:** Elliptic equation for incident radiation G: ∇·(Γ∇G) − a G + 4aσT⁴ = 0, Γ = 1/(3(a+σ_s)); Marshak BC at walls with emissivity; source −∇·q_r = a(4σT⁴ − G) in the energy equation; implicit coupling via ∂S/∂T. It is a diffusion equation on the same mesh, so the heat-solver machinery (two-point + correction, GMG/AMG) applies directly. Relevant to combustors and high-temperature (re-entry radiative heating requires spectral models beyond P1).
- **SU2 reference:** `SU2_CFD/src/solvers/CRadP1Solver.cpp` (`BC_Marshak`, `Source_Residual`), `SU2_CFD/include/numerics/radiation.hpp` (`CSourceP1`, `CAvgGradCorrected_P1`), `flow_sources.hpp` (`CSourceRadiation`), `config_template.cfg` (`RADIATION_MODEL`, `ABSORPTION_COEFF`, `SCATTERING_COEFF`, `MARKER_EMISSIVITY`), `TestCases/radiation/{p1model,p1adjoint}`.
- **Chex integration points:** reuse `src/solvers/heat/*` operators; energy source in the flow source pass.

**Group I — Reacting and nonequilibrium flows**

<a id="PHY-066"></a>

### PHY-066 · Generic scalar transport solver (passive scalars, species)
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Turbulence–flow coupling architecture (coupled vs segregated); Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Depends on (IDs):** [PHY-023](#PHY-023), [PHY-006](#PHY-006)
- **What to implement:** N transported scalars ρY_k (passive or active) with upwind convection using the flow's mass flux, diffusion with constant diffusivity / constant Schmidt (laminar + turbulent Sc_t) / unity or constant Lewis, inlet values per patch, wall zero-flux or fixed values, clipping, under-relaxation. Shares infrastructure with turbulence (same `nScalars` tail of the state). Uses: contaminant/plume tracking, jet mixing, simple fuel–air mixing, multi-species frozen mixtures. Tests: SU2 `TestCases/species_transport/passive_transport_validation`, `venturi_primitive_3species`.
- **SU2 reference:** `SU2_CFD/include/solvers/CSpeciesSolver.hpp`, `SU2_CFD/src/solvers/CSpeciesSolver.cpp`, `SU2_CFD/include/numerics/species/species_edge_flux.hpp` (`CScalarFlux_Species`), `species_sources.hpp`, `SU2_CFD/include/fluid/{CConstantDiffusivity,CConstantSchmidt,CConstantLewisDiffusivity}.hpp`, `config_template.cfg` (`KIND_SCALAR_MODEL`, `DIFFUSIVITY_MODEL`, `SCHMIDT_NUMBER_*`, `MARKER_INLET_SPECIES`, `SPECIES_CLIPPING`).
- **Chex integration points:** state layout tail; face kernels; `Chex_SolutionTransfer.cpp` (mass-fraction-bounded transfer).

<a id="PHY-067"></a>

### PHY-067 · Multi-species mixture thermodynamics and transport (frozen)
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Generic scalar transport solver (passive scalars, species); Thermally perfect gas (cp(T) polynomials / NASA 7-coefficient)
- **Depends on (IDs):** [PHY-050](#PHY-050), [PHY-066](#PHY-066)
- **What to implement:** Mixture molar mass, cp, h from species properties; mixing rules for viscosity (Wilke, Davidson) and conductivity; enthalpy diffusion term Σ h_k J_k in the energy equation. Compressible version (SU2's `FLUID_MIXTURE` is incompressible-oriented).
- **SU2 reference:** `SU2_CFD/src/fluid/CFluidScalar.cpp`, `option_structure.hpp` (`MIXINGVISCOSITYMODEL`), `CIncNSSolver::ComputeEnthalpyDiffusionTerms`.
- **Chex integration points:** EOS/transport layer.

<a id="PHY-068"></a>

### PHY-068 · Finite-rate chemistry (Cantera-based reacting flow)
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Multi-species mixture thermodynamics and transport (frozen)
- **Depends on (IDs):** [PHY-067](#PHY-067)
- **What to implement:** Arrhenius kinetics source terms ω̇_k with stiff implicit treatment (point-implicit chemistry Jacobian), mechanism input via Cantera (host) → device rate evaluation by code-generating the mechanism into Kokkos functors (Cantera is not device-callable). Mixture-averaged transport. Mainly for propulsion; low priority for external aero.
- **SU2 reference:** `SU2_CFD/src/fluid/CFluidCantera.cpp`, `species_sources.hpp` (`CSourceCombustion_Species`), `config_template.cfg` (`CANTERA_*`, `DIFFUSIVITY_MODEL= CANTERA`), `TestCases/species_transport/multizone`.
- **Chex integration points:** scalar solver, source pass; chemistry Jacobian blocks in the preconditioner.

<a id="PHY-069"></a>

### PHY-069 · Flamelet-generated manifold (FGM) combustion
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Generic scalar transport solver (passive scalars, species); Data-driven fluid model (MLP / LUT entropy-based EOS)
- **Depends on (IDs):** [PHY-066](#PHY-066), [PHY-054](#PHY-054)
- **What to implement:** Transport of controlling variables (progress variable, total enthalpy, mixture fraction) and passive species, with thermochemistry (T, ρ, μ, k, D, source) looked up from a 2D/3D LUT or MLP; preferential-diffusion β terms; ignition (spark, flame front) initialisation; enthalpy BCs from flow markers. Mostly incompressible low-Mach in SU2 — needs the low-Mach capability first in Chex.
- **SU2 reference:** `SU2_CFD/src/solvers/CSpeciesFlameletSolver.cpp`, `SU2_CFD/src/fluid/CFluidFlamelet.cpp`, `SU2_CFD/include/numerics/species/flamelet_edge_flux.hpp`, `option_structure.hpp` (`FLAMELET_*`), `config_template.cfg` (flamelet section ≈ lines 1010–1060), `TestCases/flamelet/*`.
- **Chex integration points:** scalar solver + table/MLP evaluator.

<a id="PHY-070"></a>

### PHY-070 · Thermochemical nonequilibrium (NEMO: multi-species, two-temperature)
- **Priority:** P2
- **Difficulty:** XL
- **Depends on:** Generalised equation-of-state interface and non-ideal fluxes; Generic scalar transport solver (passive scalars, species); Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Depends on (IDs):** [PHY-049](#PHY-049), [PHY-066](#PHY-066), [PHY-006](#PHY-006)
- **What to implement:** State [ρ_1..ρ_ns, ρu, ρE, ρe_ve] (species continuity + vibrational–electronic energy); Park two-temperature model; species thermodynamics (rigid-rotor/harmonic-oscillator, electronic levels); finite-rate dissociation/exchange reactions with Park rates and controlling temperature T_a = T^q T_ve^(1−q); Landau–Teller V–T relaxation with Millikan–White (+Park high-T correction) times; transport (Wilke/Blottner/Eucken or Gupta–Yos collision integrals); multi-component diffusion (SCEBD), vibrational heat flux. Mixtures ARGON, N2, AIR-5, AIR-7 (SU2TCLib) or Mutation++ (host-only → table/generated code for device). Numerical fluxes suited to strong shocks: AUSM+-up/AUSMPW+, MSW (see the flux item). Positivity of partial densities is mandatory (positivity-preserving reconstruction — Chex already has positivity fallback and `conservative_positivity_factor`). Cut-cell advantage: automatic meshing of complex re-entry/hypersonic shapes; the hard part is the stiffness + shock-capturing robustness on slivers. Tests: SU2 `TestCases/nonequilibrium/{thermalbath,invwedge,visc_wedge,visc_cylinder,viscwedge_mpp}`, RAM-C II, cylinder in hypersonic N2.
- **SU2 reference:** `SU2_CFD/src/solvers/CNEMOEulerSolver.cpp`, `CNEMONSSolver.cpp`, `SU2_CFD/src/variables/CNEMOEulerVariable.cpp`, `SU2_CFD/src/fluid/{CNEMOGas,CSU2TCLib,CMutationTCLib}.cpp`, `SU2_CFD/include/numerics/NEMO/{CNEMONumerics.hpp,NEMO_sources.hpp (CSource_NEMO),NEMO_diffusion.hpp,convection/{ausm_slau,msw,roe,lax}.hpp}`, `config_template.cfg` (`GAS_MODEL`, `GAS_COMPOSITION`, `FROZEN_MIXTURE`, `IONIZATION`, `VT_RESIDUAL_LIMITING`, `TRANSPORT_COEFF_MODEL`).
- **Chex integration points:** essentially a new equation set alongside the Euler residual (`src/solvers/euler/*` patterns reused with a templated layout), sources, wall BCs, adjoint (via AD kernels).

<a id="PHY-071"></a>

### PHY-071 · Catalytic and slip walls for nonequilibrium flow
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Thermochemical nonequilibrium (NEMO: multi-species, two-temperature)
- **Depends on (IDs):** [PHY-070](#PHY-070)
- **What to implement:** Non-catalytic, fully catalytic (super-catalytic with prescribed composition) and finite catalytic efficiency (γ) wall BCs on species; isothermal/radiative-equilibrium wall temperature (εσT_w⁴ = q_w) — radiative-equilibrium walls are standard for hypersonic vehicle design and cheap; Smoluchowski temperature jump and Maxwell velocity slip for rarefied-transitional regimes.
- **SU2 reference:** `SU2_CFD/src/solvers/CNEMONSSolver.cpp` (`BC_IsothermalCatalytic_Wall`, `BC_HeatFluxCatalytic_Wall`, `BC_Smoluchowski_Maxwell`), `config_template.cfg` (`CATALYTIC_WALL`, `SUPERCATALYTIC_WALL`, `CATALYTIC_EFFICIENCY`).
- **Chex integration points:** wall closure (species and T_ve rows).

<a id="PHY-072"></a>

### PHY-072 · Additional robust shock fluxes: AUSM+-up, SLAU, AUSMPW+, MSW, Roe with entropy fix
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Generalised equation-of-state interface and non-ideal fluxes
- **Depends on (IDs):** [PHY-049](#PHY-049)
- **Duplicate of:** [NUM-001](02-numerical-methods.md#NUM-001) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Low-diffusion, carbuncle-resistant flux families valid for all speeds and general EOS: AUSM+-up (Liou 2006, all-speed scaling), SLAU/SLAU2 (Shima–Kitamura), AUSMPW+ and Modified Steger–Warming (hypersonic NEMO workhorses), Roe with Harten/Hartree entropy fix and L²Roe/LMRoe low-Mach variants. Partly numerics scope, but they are physics enablers for hypersonics (heat-flux prediction is very flux-sensitive) and low Mach.
- **SU2 reference:** `SU2_CFD/include/numerics/flow/convection/{ausm_slau.hpp (CUpwAUSMPLUSUP_Flow, CUpwAUSMPLUSUP2_Flow, CUpwSLAU_Flow, CUpwSLAU2_Flow, CUpwAUSM_Flow), fvs.hpp (CUpwMSW_Flow), roe.hpp (CUpwRoe_Flow, CUpwL2Roe_Flow, CUpwLMRoe_Flow)}`, `SU2_CFD/include/numerics/NEMO/convection/*`.
- **Chex integration points:** `src/solvers/physics/Chex_NumericalFlux_K.H`, `NumericalFluxKind` in `Chex_EulerConfigTables.H`, compact Jacobians, adjoint matrix-free path (`supported()`).

**Group J — Incompressible and low-Mach flow**

<a id="PHY-073"></a>

### PHY-073 · Low-Mach preconditioning for the compressible solver
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **Duplicate of:** [NUM-006](02-numerical-methods.md#NUM-006) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Weiss–Smith / Turkel preconditioning of the pseudo-time derivative (P⁻¹∂W/∂τ) with a cut-off Mach (SU2 `MIN/MAX_ROE_TURKEL_PREC`), matched preconditioned dissipation in the numerical flux (Roe–Turkel, or HLLC with low-Mach fix / AUSM+-up), and preconditioned spectral radius for local time step and MG. Enables high-lift (low free-stream Mach, large low-speed regions), automotive (DrivAer showcase in `cases/showcases`), urban wind (Oklahoma City showcase) — all currently run as compressible at low Mach with accuracy and convergence loss. More valuable to Chex than a separate incompressible solver.
- **SU2 reference:** `SU2_CFD/include/numerics/flow/convection/roe.hpp` (`CUpwTurkel_Flow`, `CUpwL2Roe_Flow`, `CUpwLMRoe_Flow`, `CUpwGeneralRoe_Flow`), `config_template.cfg` (`ROE_KAPPA`, `MIN_ROE_TURKEL_PREC`, `MAX_ROE_TURKEL_PREC`), `ausm_slau.hpp` (all-speed AUSM+-up).
- **Chex integration points:** `src/solvers/physics/Chex_NumericalFlux_K.H`, `src/solvers/time/Chex_EulerPseudoTime.cpp`, `Chex_EulerPrecondition.cpp`, `src/solvers/multigrid/*`, adjoint (preconditioning changes only the iteration, not the steady residual, if applied to the time derivative only — keep it that way to preserve adjoint consistency).

<a id="PHY-074"></a>

### PHY-074 · Incompressible solver (density-based artificial compressibility, variable density)
- **Priority:** P3
- **Difficulty:** XL
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces; Low-Mach preconditioning for the compressible solver
- **Depends on (IDs):** [PHY-006](#PHY-006), [NUM-006](02-numerical-methods.md#NUM-006)
- **What to implement:** SU2's INC solver is density-based with a Weiss–Smith-type preconditioner in primitive variables (p, u, T) and supports constant density, incompressible ideal gas (variable density with energy equation), Boussinesq buoyancy, polynomial cp/μ/k, inlet (velocity/pressure/mass flow) and outlet (pressure/mass flow) with damping, streamwise periodicity. A pressure-based SIMPLE/SIMPLEC variant also exists. For Chex this is a separate equation set; the preconditioned compressible solver covers most aerospace low-speed needs, so implement only if marine/automotive/building-flow use becomes primary (note `cases/showcases/Naval`).
- **SU2 reference:** `SU2_CFD/src/solvers/CIncEulerSolver.cpp`, `CIncNSSolver.cpp`, `SU2_CFD/src/variables/CIncEulerVariable.cpp`, `SU2_CFD/include/numerics/flow/convection/{fds.hpp (CUpwFDSInc_Flow), centered.hpp (CCentJSTInc_Flow), pressure_based.hpp}`, `SU2_CFD/src/solvers/CPoissonSolver.cpp` (pressure-based), `SU2_CFD/include/fluid/{CConstantDensity,CIncIdealGas,CIncIdealGasPolynomial}.hpp`, `config_template.cfg` (`INC_*`, `KIND_INCOMP_SYSTEM`), `TestCases/incomp_*`, `TestCases/mms/fvm_incomp_*`.
- **Chex integration points:** a parallel residual class under `src/solvers/` reusing reconstruction, faces, MG, Newton; walls via the same closure seam.

<a id="PHY-075"></a>

### PHY-075 · Buoyancy (Boussinesq / variable-density gravity)
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Volume source-term framework (body force, gravity, user sources)
- **Depends on (IDs):** [PHY-056](#PHY-056)
- **What to implement:** Gravity source with hydrostatic-pressure subtraction (ρ − ρ_ref)g to avoid round-off in large domains, Boussinesq form for the incompressible path. Urban/environmental flows.
- **SU2 reference:** `flow_sources.hpp` (`CSourceBoussinesq`, `CSourceGravity`), `config_template.cfg` (`THERMAL_EXPANSION_COEFF`, `GRAVITY_FORCE`).
- **Chex integration points:** source framework.

<a id="PHY-076"></a>

### PHY-076 · Streamwise periodic flow
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Volume source-term framework (body force, gravity, user sources)
- **Depends on (IDs):** [PHY-056](#PHY-056)
- **Duplicate of:** [BND-015](03-boundary-conditions-unsteady-motion.md#BND-015) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Periodic domain-box pairs with a pressure-drop or mass-flow-driven body force and optional periodic temperature with heat-flux outlet sink. Chex's box domain makes periodic pairs topologically simple (octree periodic neighbours), but the mesher/halo would need periodic face pairing — check with the mesh auditors. Useful for channel-flow verification (turbulent channel) and heat-exchanger cells.
- **SU2 reference:** `flow_sources.hpp` (`CSourceIncStreamwise_Periodic`, `CSourceIncStreamwisePeriodic_Outlet`), `CIncNSSolver::GetStreamwise_Periodic_Properties`, `config_template.cfg` (`KIND_STREAMWISE_PERIODIC`, `STREAMWISE_PERIODIC_*`).
- **Chex integration points:** `src/mesh/*` (periodic face pairing), source pass.

**Group K — Structures and fluid–structure interaction**

<a id="PHY-077"></a>

### PHY-077 · Static aeroelasticity by re-cutting (modal / beam structural model)
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** Viscous surface outputs (Cf, Ch, y+, wall shear, separation lines)
- **Depends on (IDs):** [PHY-014](#PHY-014)
- **What to implement:** Loosely coupled static FSI: flow loads on the surface triangulation → structural model (modal superposition from an external FE model's mode shapes and generalised stiffness, or a 1D beam / linear plate model) → surface displacement → deform the *input surface triangulation* (RBF or modal shape) → re-run the cut-cell mesher (or re-cut only intersected leaves) → transfer solution (`Chex_SolutionTransfer`) → repeat with Aitken relaxation. The cut-cell approach needs no volume mesh deformation (SU2 needs `CMeshSolver` elasticity-based deformation), so this is a natural Chex strength. Surface load transfer is conservative (forces integrated on cut wall faces map to input triangles via the facet→triangle provenance the mesher keeps). Tests: SU2 `TestCases/fea_fsi/stat_fsi`, `TestCases/aeroelastic` (pitch–plunge), and an elastic wing (AGARD 445.6 static) vs. literature.
- **SU2 reference:** `SU2_CFD/include/interfaces/fsi/{CFlowTractionInterface.hpp,CDisplacementsInterface.hpp}`, `SU2_CFD/src/drivers/CMultizoneDriver.cpp`, `SU2_CFD/src/solvers/CMeshSolver.cpp` (what Chex avoids), `config_template.cfg` (`AEROELASTIC_*`, `RAMP_FSI_ITER`, `DYNAMIC_LOAD_TRANSFER`), `Common/include/toolboxes/CQuasiNewtonInvLeastSquares.hpp` (IQN-ILS coupling acceleration).
- **Chex integration points:** new coupled driver; `src/geometry/Chex_Geometry.cpp` (surface transform), `src/mesh/Chex_Mesher.cpp` (rebuild), `src/solvers/adaptation/Chex_SolutionTransfer.cpp`; facet provenance for load mapping (`docs/dev/mesh/vertex-identity.md`).

<a id="PHY-078"></a>

### PHY-078 · External structural-solver coupling (preCICE) instead of an in-house FEA
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Static aeroelasticity by re-cutting (modal / beam structural model)
- **Depends on (IDs):** [PHY-077](#PHY-077)
- **Duplicate of:** [OUT-074](06-outputs-postprocessing-workflows.md#OUT-074) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** An adapter (preCICE or a file/socket interface) exporting surface tractions and importing displacements/temperatures so Chex can couple to CalculiX/FEniCS/commercial FE for nonlinear structures and thermo-structural analysis, rather than reimplementing SU2's FEA. Same adapter serves CHT with an external solid solver.
- **SU2 reference:** SU2 implements FEA in-house (see next item); SU2 also exposes a Python wrapper used for external coupling (`SU2_PY/pysu2`, `TestCases/py_wrapper`).
- **Chex integration points:** driver layer, surface output/input in `src/io`.

<a id="PHY-079"></a>

### PHY-079 · In-house finite-element structural solver (linear/nonlinear elasticity)
- **Priority:** P3
- **Difficulty:** XL
- **Depends on:** Solid-region (body interior) meshing for conduction
- **Depends on (IDs):** [PHY-062](#PHY-062)
- **What to implement:** SU2's `CFEASolver`: Galerkin FE with linear elasticity and large-deformation hyperelastic models (Neo-Hookean, Knowles, ideal dielectric elastomer), nearly-incompressible mixed formulation, Newmark/generalised-α dynamics, thermal expansion, dead/follower loads, topology optimisation (density-based) and discrete adjoint. For Chex this would require an unstructured element mesh of the structure (the cut-cell solid regions are polyhedral and not suited to standard FE) — hence low priority; recommend the preCICE route.
- **SU2 reference:** `SU2_CFD/src/solvers/{CFEASolver.cpp,CFEASolverBase.cpp,CDiscAdjFEASolver.cpp}`, `SU2_CFD/include/numerics/elasticity/{CFEAElasticity.hpp,CFEALinearElasticity.hpp,CFEANonlinearElasticity.hpp,nonlinear_models.hpp}`, `option_structure.hpp` (`STRUCT_MODEL`, `STRUCT_DEFORMATION`, `STRUCT_COMPRESS`, `STRUCT_TIME_INT`), `TestCases/fea_fsi`, `TestCases/fea_topology`, `TestCases/disc_adj_fea`.
- **Chex integration points:** would be a new subsystem; not recommended before external coupling exists.

<a id="PHY-080"></a>

### PHY-080 · Dynamic FSI / moving bodies (re-cut per time step)
- **Priority:** P3
- **Difficulty:** XL
- **Depends on:** Physical-time (dual-time) integration — prerequisite for unsteady physics; Static aeroelasticity by re-cutting (modal / beam structural model)
- **Depends on (IDs):** [NUM-023](02-numerical-methods.md#NUM-023), [PHY-077](#PHY-077)
- **Duplicate of:** [MSH-010](05-meshing-parallel-io-infrastructure.md#MSH-010) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Time-accurate moving-body cut-cell solver: per-step re-cutting of leaves near the moving surface, conservative treatment of freshly-cleared and dead cells (cell merging or flux-based geometric conservation), wall velocity in the wall closure, and strand meshes that move rigidly/elastically with the body (overset connectivity recomputed each step — currently "connectivity is computed once"). Enables flutter, store separation, rotors. Physics-wise depends on moving no-slip walls.
- **SU2 reference:** `TestCases/fea_fsi/dyn_fsi`, `TestCases/unsteady`, `SU2_CFD/src/iteration/CFluidIteration.cpp` (grid movement), `CNSSolver::AddDynamicGridResidualContribution`.
- **Chex integration points:** mesher incremental re-cut, `src/mesh/Chex_OversetConnectivity.cpp`, time integration, solution transfer.

**Group L — Other SU2 solver types**

<a id="PHY-081"></a>

### PHY-081 · FEM discontinuous-Galerkin solver (not recommended)
- **Priority:** P3
- **Difficulty:** XL
- **Depends on:** none
- **What to implement:** SU2's `CFEM_DG_EulerSolver`/`CFEM_DG_NSSolver` (high-order DG with ADER/explicit time stepping, LES with SGS and wall models). Chex already reaches orders 3–4 via k-exact FV reconstruction on cut cells, and DG on arbitrary cut polytopes needs cut-cell quadrature and stabilisation (small-cell problem is worse for DG). Recommendation: do not implement; instead borrow SU2-DG's wall-model and SGS components (covered above) and its MMS cases.
- **SU2 reference:** `SU2_CFD/src/solvers/CFEM_DG_EulerSolver.cpp`, `CFEM_DG_NSSolver.cpp`, `Common/include/fem/*`, `TestCases/mms/dg_*`, `TestCases/hom_*`.
- **Chex integration points:** none (decision record in `docs/dev/adr/`).

<a id="PHY-082"></a>

### PHY-082 · Continuous adjoint solvers (not recommended)
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** none
- **What to implement:** SU2's `CAdjEulerSolver`/`CAdjNSSolver`/`CAdjTurbSolver` (continuous adjoint, frozen viscosity options). Chex's discrete adjoint is the right choice for output-based adaptation (exact dual consistency with the discretisation). Record a decision not to implement; optionally use SU2's continuous-adjoint test cases as independent sensitivity cross-checks.
- **SU2 reference:** `SU2_CFD/src/solvers/{CAdjEulerSolver,CAdjNSSolver,CAdjTurbSolver}.cpp`, `SU2_CFD/src/numerics/continuous_adjoint/*`, `TestCases/cont_adj_*`.
- **Chex integration points:** `docs/dev/adr/` decision record only.

<a id="PHY-083"></a>

### PHY-083 · Poisson / gradient (Sobolev) smoothing solvers
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [ADJ-022](04-adjoint-design-adaptation.md#ADJ-022) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** A screened-Poisson (Sobolev) smoothing of surface/volume sensitivities, (I − ε²Δ)g̃ = g, for smoother optimisation design updates; SU2 also has a generic Poisson solver used by the pressure-based incompressible scheme. Chex's heat solver already solves this operator class on the volume; a surface (triangulation) version is a small addition. Mostly optimisation-agent scope.
- **SU2 reference:** `SU2_CFD/src/solvers/{CGradientSmoothingSolver.cpp,CPoissonSolver.cpp}`, `SU2_CFD/src/numerics/CGradSmoothing.cpp`, `TestCases/grad_smooth`.
- **Chex integration points:** `src/solvers/heat/*` (reuse), `src/solvers/adjoint/Chex_CutCellSensitivity.cpp`.

<a id="PHY-084"></a>

### PHY-084 · Template solver / plug-in physics pattern
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Device-side physics model layer (templated point kernels)
- **Depends on (IDs):** [PHY-001](#PHY-001)
- **What to implement:** A documented minimal "how to add an equation set" skeleton (state layout, face kernel, source kernel, BCs, Jacobian, outputs, tests) mirroring SU2's `CTemplateSolver`, adapted to Chex's Kokkos patterns — reduces the cost of every item above. Belongs in `docs/dev/euler-spatial/extending.md`.
- **SU2 reference:** `SU2_CFD/src/solvers/CTemplateSolver.cpp`, `SU2_CFD/include/numerics/template.hpp`, `SU2_CFD/src/numerics/template.cpp`.
- **Chex integration points:** `docs/dev/euler-spatial/extending.md` (currently says viscous "not currently supported"), `docs/dev/euler-solver/extending.md`.

**Group M — Verification and validation**

<a id="PHY-085"></a>

### PHY-085 · Navier–Stokes manufactured-solution suite on cut geometry
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** Laminar viscous flux on Cartesian, 2:1 and cut faces
- **Depends on (IDs):** [PHY-006](#PHY-006)
- **What to implement:** Extend `tests/support` manufactured solutions with NS source terms (symbolically generated, e.g. SymPy, checked into the repo) for: (a) periodic/box-bounded smooth fields (SU2 `MMS_NS_UNIT_QUAD`), (b) the same with no-slip/isothermal wall BCs (`MMS_NS_UNIT_QUAD_WALL_BC`), (c) the SU2 two-half-circles/two-half-spheres solutions whose walls are curved — directly exercising cut-cell wall closures — and (d) a Chex-specific solution vanishing on an arbitrary embedded sphere/cylinder (no-slip consistent). Run orders 1–4 in 2D and 3D, float and double, MPI; record convergence CSV via `chex_mms_suite` and the `mms` CTest label. Also TMR SA/SST MMS for turbulence.
- **SU2 reference:** `Common/include/toolboxes/MMS/{CMMSNSUnitQuadSolution,CMMSNSUnitQuadSolutionWallBC,CMMSNSTwoHalfCirclesSolution,CMMSNSTwoHalfSpheresSolution,CNSUnitQuadSolution,CTGVSolution}.hpp`, `Common/src/toolboxes/MMS/CreateMMSSourceTerms/*.mw` (Maple source generation), `TestCases/mms/fvm_navierstokes`; TMR MMS: https://turbmodels.larc.nasa.gov/turbulence_verification.html (Eça et al.).
- **Chex integration points:** `tests/support/` (manufactured solutions), `tests/solvers/Chex_MMSTest.cpp`, `Chex_MMSParallelTest.cpp`, `scripts/run_mms.py`, `docs/dev/testing/verification-and-benchmarks.md`, `docs/theory/verification.md`.

<a id="PHY-086"></a>

### PHY-086 · Laminar validation cases (Blasius, cylinder, laminar airfoil, Couette/Poiseuille)
- **Priority:** P0
- **Difficulty:** S
- **Depends on:** No-slip wall boundary conditions on cut cells (adiabatic, isothermal, heat flux)
- **Depends on (IDs):** [PHY-007](#PHY-007)
- **What to implement:** Restore the removed `cases/verification_validation/flat_plate/` (Blasius profile, Cf, wall-row ablation, quadrature sweep scripts at `7e344bc5~1`), add: cylinder Re = 20/40 (Cd, recirculation length, separation angle), laminar NACA0012 M = 0.5 Re = 5000 α = 0 (Cd_p, Cd_f vs SU2/literature), plane Poiseuille and circular Couette (exact) with walls at arbitrary angles to the grid (rotated) to expose cut-cell anisotropy errors. Golden A/B gates for the viscous residual (the removed `14e86d64` gate cases).
- **SU2 reference:** `TestCases/navierstokes/{flatplate,cylinder,naca0012,poiseuille}`, `TestCases/vandv` structure.
- **Chex integration points:** `cases/verification_validation/`, `cases/CMakeLists.txt`, `tests/golden/`.

<a id="PHY-087"></a>

### PHY-087 · RANS verification and validation ladder (NASA TMR, SU2 V&V)
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** Spalart–Allmaras turbulence model (baseline, coupled); Algebraic wall function for cut-cell RANS (Spalding / Reichardt, Nichols–Nelson compressible); RANS on strands (SA/SST with line-implicit solve)
- **Depends on (IDs):** [PHY-018](#PHY-018), [PHY-024](#PHY-024), [PHY-041](#PHY-041)
- **What to implement:** A ladder run for both RANS tracks (cut-cell + wall model; strands + resolved): TMR 2D zero-pressure-gradient flat plate, 2D bump-in-channel, NACA0012 α = 0/10/15 (Cl, Cd, Cp, Cf vs CFL3D/FUN3D), 2D NASA wall-mounted hump (separation, tests wall-model limits), RAE2822 case 6/9, ONERA M6 (RANS), 30P30N multi-element (SU2 `vandv/rans/30p30n`), shock–boundary-layer interaction (`vandv/rans/swbli`), DSMA661 (`vandv/rans/dsma661`), and the NASA CRM (DPW) as the capstone. Track y+ ranges, grid families (octree levels), and wall-model sampling-height sensitivity. Publish results to `docs/` with plots.
- **SU2 reference:** `TestCases/vandv/rans/{flatplate,bump_in_channel,30p30n,swbli,dsma661}`, `TestCases/rans/{flatplate,naca0012,rae2822,oneram6,s809}`, `TestCases/turbulence_models/sa`, `TestCases/vandv.py`.
- **Chex integration points:** `cases/verification_validation/`, `cases/showcases/Aviation/OneraM6`, `benchmarks/`.

<a id="PHY-088"></a>

### PHY-088 · Heat-transfer and hypersonic validation
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Turbulent heat flux and transport closures; Viscous surface outputs (Cf, Ch, y+, wall shear, separation lines)
- **Depends on (IDs):** [PHY-014](#PHY-014), [PHY-037](#PHY-037)
- **What to implement:** Stagnation-point heating (Fay–Riddell comparison) on a sphere/cylinder at Mach 6–10 (perfect gas first), hypersonic compression ramp (laminar, Holden), heated flat plate (Reynolds analogy, Stanton number), and later NEMO cases. Wall heat flux is the most mesh-sensitive quantity on cut cells — use these to qualify the image-point and wall-model approaches.
- **SU2 reference:** `TestCases/nonequilibrium/{visc_cylinder,visc_wedge}`, `TestCases/navierstokes/flatplate` (isothermal variants), `TestCases/coupled_cht`.
- **Chex integration points:** `cases/verification_validation/`, `cases/verification_validation/supersonic_wedge/`.
