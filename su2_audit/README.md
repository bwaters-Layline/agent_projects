# SU2 → Chex gap audit and long-term roadmap

**Date:** 2026-11-29
**Compared:** SU2 v8.6.0 "Harrier" (`pr_su2/SU2`, commit `6c0e5c5`, a develop-era tree with some features newer than the release) and Chex 0.1.0 (`pr_su2/chex`, commit `5af7fa63`).
**Purpose:** to set out the core differences between the two codes and give an exhaustive, prioritised backlog of what Chex should implement, borrowing from SU2 where SU2 has something worth borrowing. Both repositories were read only.

This is a planning document, so it lives outside `chex/docs/`. Chex's [writing rules](../../chex/docs/dev/writing-docs.md) keep roadmap prose out of the built docs.

**Reconciled with upstream on 2026-12-01** (Chex `main` at `d056d91b`). Since the audited commit, Chex has gained:

- `[[euler.surface_bc]]` powered components: state, stagnation, back-pressure, velocity with mass-flow steering, and mass-flow conditions, with per-component flow integrals;
- `[euler.target_cl]` fixed-CL trimming;
- `[euler.unsteady]` BDF1/2 dual time stepping;
- the `equivalent_area` near-field sensor;
- free-stream input as Mach, α and β;
- `[[geometry.family]]` component families.

The affected items are ticked ✅ or 🟡 in the [progress log](#progress-log) and the master backlog, with notes on what remains. The prose in sections 1–4 still describes Chex as audited, so where it says Chex has no time accuracy, no fixed-CL mode, or slip walls only, the progress log is current.

## How to read this

This README holds the executive summary, the core differences, the strategy, a phased plan, quick wins and the **master backlog**, which ranks every distinct item. The detail is in six area files. The P0–P3 counts below use each area's own ratings, before overlaps are merged.

| Area | File | Items | P0 | P1 | P2 | P3 |
|---|---|---|---|---|---|---|
| **PHY** Physics & solver types | [01-physics-and-solver-types.md](01-physics-and-solver-types.md) | 88 | 18 | 16 | 27 | 27 |
| **NUM** Numerical methods | [02-numerical-methods.md](02-numerical-methods.md) | 53 | 0 | 8 | 22 | 23 |
| **BND** BCs, operating modes, unsteady & motion | [03-boundary-conditions-unsteady-motion.md](03-boundary-conditions-unsteady-motion.md) | 70 | 6 | 17 | 22 | 25 |
| **ADJ** Adjoint, design & adaptation | [04-adjoint-design-adaptation.md](04-adjoint-design-adaptation.md) | 64 | 6 | 21 | 23 | 14 |
| **MSH** Meshing, parallel, I/O & infrastructure | [05-meshing-parallel-io-infrastructure.md](05-meshing-parallel-io-infrastructure.md) | 71 | 0 | 10 | 30 | 31 |
| **OUT** Outputs, post-processing & workflows | [06-outputs-postprocessing-workflows.md](06-outputs-postprocessing-workflows.md) | 76 | 0 | 30 | 32 | 14 |

`backlog.json` is the same backlog in machine-readable form: id, title, priority, size, canonical id and dependency ids. It is there for importing into an issue tracker.

Each area file has (1) a **Core differences** section, with prose and feature tables comparing SU2 and Chex and a "where Chex leads" list, and (2) **Roadmap items**. Each item is written as:

- **Priority:** **P0** critical (blocks the next generation of capability) · **P1** high · **P2** medium · **P3** low or nice-to-have
- **Difficulty / Size:** **S** days · **M** 1–3 weeks · **L** 1–3 months · **XL** 3+ months (one experienced developer)
- **Depends on:** prerequisite items, also resolved to IDs
- **What to implement:** the concrete descriptor: equations and algorithms, data structures, config keys, kernels, outputs and tests
- **SU2 reference:** files and classes worth reading in `SU2/`
- **Chex integration points:** files touched, plus cut-cell, GPU (Kokkos), MPI and adjoint caveats

**IDs.** Items are named `AREA-NNN`, for example [PHY-006](01-physics-and-solver-types.md#PHY-006). The audit raised **422** items. **44** groups of them described the same work from different angles; each group is merged into one *canonical* item. That leaves **368 distinct items** in the master backlog. Duplicates stay in their area files and are marked *Duplicate of*, because each area's view (for example the BC view versus the physics view of an actuator disk) adds detail. Where areas disagreed on rating, the master backlog uses a consolidated rating.

---

## Progress log

Items ticked off so far: ✅ done, 🟡 partly done. Each is marked in the master backlog and in its area file, with a status line under its heading. Tick one off with `python mark_done.py ID "status" [--partial]`.

| Date | Item | Status |
|---|---|---|
| 2026-12-01 | ✅ [MSH-064](05-meshing-parallel-io-infrastructure.md#MSH-064) | Docs fixed and `scripts/check_docs_freshness.py` added in [chex PR #183](https://github.com/ankithadas/chex/pull/183). CI wiring of the check left out (shallow checkout; 145/153 pages currently stale). |
| 2026-12-01 | ✅ [BND-008](03-boundary-conditions-unsteady-motion.md#BND-008) | `supersonic_outlet` alias and the end-of-run `extrapolate`-side check in [chex PR #184](https://github.com/ankithadas/chex/pull/184). |
| 2026-12-01 | ✅ [OUT-014](06-outputs-postprocessing-workflows.md#OUT-014) | Per-component centres, references and names landed upstream as `[[geometry.family]]` (chex #147, after this audit); the remaining family hinge axis and `reference_span` are in [chex PR #185](https://github.com/ankithadas/chex/pull/185). |
| 2026-12-01 | ✅ [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) | Upstream: `[[euler.surface_bc]]` (chex #150, #152) applies state, stagnation, back_pressure, velocity and mass_flow conditions to named geometry components. |
| 2026-12-01 | ✅ [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002) | Upstream: `[[euler.surface_bc]]` (chex #150, #152) takes per-component parameters; `EulerSurfaceFlows` integrates mass, momentum and energy per component, and `component_<id>_mass_flow` joins the loads columns. |
| 2026-12-01 | ✅ [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005) | Upstream: `stagnation` (Cart3D `PowerStagBC`) in `[[euler.surface_bc]]` (chex #150, #152): p_t, T_t, inflow along the component normal. |
| 2026-12-01 | ✅ [BND-006](03-boundary-conditions-unsteady-motion.md#BND-006) | Upstream: `mass_flow` (Cart3D `PowerMFRBC`) in `[[euler.surface_bc]]` (chex #150, #152). |
| 2026-12-01 | ✅ [BND-009](03-boundary-conditions-unsteady-motion.md#BND-009) | Components: `back_pressure` and steered `velocity` in `[[euler.surface_bc]]` (upstream #150, #152). Domain sides: per-side `[euler.boundary.back_pressure]` in [chex PR #190](https://github.com/ankithadas/chex/pull/190), through the residual, compact Jacobian, adjoint and multigrid. A mass-flow target on a domain side is not included. |
| 2026-12-01 | ✅ [BND-023](03-boundary-conditions-unsteady-motion.md#BND-023) | Upstream: a fan face is `back_pressure` or a steered `velocity` condition (Cart3D `InletPressRatioBC` / `InletVelocityBC` + `TargetMFR`) in `[[euler.surface_bc]]` (chex #150, #152), with the post-shock lockout. |
| 2026-12-01 | ✅ [BND-024](03-boundary-conditions-unsteady-motion.md#BND-024) | Upstream: a nozzle plenum is `stagnation` (`PowerStagBC`) in `[[euler.surface_bc]]` (chex #150, #152). |
| 2026-12-01 | ✅ [BND-007](03-boundary-conditions-unsteady-motion.md#BND-007) | Components: `state` (`SurfBC`) in `[[euler.surface_bc]]` (upstream #150, #152). Domain sides: `state` / `supersonic_inlet` with `[euler.boundary.state.<side>]` in [chex PR #191](https://github.com/ankithadas/chex/pull/191), two-state flux as far field, through the compact Jacobian, adjoint and multigrid. |
| 2026-12-01 | ✅ [BND-026](03-boundary-conditions-unsteady-motion.md#BND-026) | Engine/inlet/nozzle performance outputs per powered component and engine family (mass-flow ratio, area/mass-averaged p, p_t, T_t, recovery, ram drag, gross/net thrust, power) in `[euler.propulsion]` CSV and end-of-run printout: [chex PR #189](https://github.com/ankithadas/chex/pull/189). Distortion indices and capture-area ratios remain (BND-027). |
| 2026-12-01 | ✅ [OUT-050](06-outputs-postprocessing-workflows.md#OUT-050) | Duplicate of BND-026: done in [chex PR #189](https://github.com/ankithadas/chex/pull/189). |
| 2026-12-01 | ✅ [BND-033](03-boundary-conditions-unsteady-motion.md#BND-033) | Upstream: `[euler.target_cl]` (chex #148) trims alpha to a target CL with a secant slope, update interval, response check and step cap; the trim is kept in checkpoints. ADJ-011 (adjoint correction, exact dCL/dalpha from `xsensit`) is still open. |
| 2026-12-01 | ✅ [OUT-023](06-outputs-postprocessing-workflows.md#OUT-023) | Duplicate of BND-033: done upstream as `[euler.target_cl]` (chex #148). |
| 2026-12-01 | ✅ [NUM-023](02-numerical-methods.md#NUM-023) | Upstream: `[euler.unsteady]` (chex #149): BDF1/BDF2 dual time with FAS or pseudo-time subiterations, the term in the operator on every level, round-off-aware step convergence, step history CSV. Still open: Newton-Krylov subiterations and variable steps. |
| 2026-12-01 | ✅ [BND-045](03-boundary-conditions-unsteady-motion.md#BND-045) | Duplicate of NUM-023: done upstream as `[euler.unsteady]` (chex #149); Newton inner iterations still open. |
| 2026-12-01 | ✅ [PHY-044](01-physics-and-solver-types.md#PHY-044) | Duplicate of NUM-023: done upstream as `[euler.unsteady]` (chex #149). |
| 2026-12-01 | ✅ [BND-044](03-boundary-conditions-unsteady-motion.md#BND-044) | Upstream (chex #149): physical time and steps, two time levels, the older level checkpointed beside the newest (`<stem>-previous`) and read back on restart, periodic outputs counted in steps. |
| 2026-12-01 | ✅ [OUT-046](06-outputs-postprocessing-workflows.md#OUT-046) | Upstream: the `equivalent_area` sensor (chex #154): Cart3D's eaSensor A_e(x) and dp/p signature on a line, with its adjoint and target files. Still open as a separate item: sonic-boom propagation export (OUT-047). |
| 2026-12-01 | ✅ [BND-069](03-boundary-conditions-unsteady-motion.md#BND-069) | Duplicate of OUT-046: done upstream (chex #154). |
| 2026-12-01 | ✅ [ADJ-027](04-adjoint-design-adaptation.md#ADJ-027) | `sensor_sample = "linear"` (unlimited least-squares reconstruction at the sample point, adjoint through fixed stencil weights) on point, line and equivalent-area sensors: [chex PR #193](https://github.com/ankithadas/chex/pull/193). Not done: cylinder (azimuthal) sensors and the O(samples x regions) owner search. |
| 2026-12-01 | 🟡 [PHY-002](01-physics-and-solver-types.md#PHY-002) | Upstream: the free stream can be given as Mach, alpha and beta (chex #140). Still open: temperature/altitude/Reynolds inputs and a dimensional reference state for viscous runs. |
| 2026-12-01 | 🟡 [BND-037](03-boundary-conditions-unsteady-motion.md#BND-037) | Duplicate of PHY-002 (partly done upstream; see there). |
| 2026-12-01 | ✅ [ADJ-031](04-adjoint-design-adaptation.md#ADJ-031) | Upstream: `mass_flow` functional. Added in [chex PR #195](https://github.com/ankithadas/chex/pull/195): `total_pressure`, `total_pressure_recovery`, `flow_uniformity`, `momentum_distortion`, `pressure_drop` on powered components, with adjoint. Not done: domain-side variants; the functional uses the configured, not the steered, velocity. |

---

## 1. Executive summary

**The two codes are built for different jobs.** SU2 is a broad, CPU-based multiphysics platform that runs on a mesh it is given: vertex-centred, edge-based, second order, with automatic differentiation of everything. Chex is a narrow, deep Cart3D-style system: an exact cut-cell octree **mesher** with Kokkos GPU solvers, high-order inviscid finite volumes, a hand-derived GPU adjoint and output-based adaptation. Almost every gap is **breadth**. In almost every area Chex already has, its implementation is as good as or better than SU2's.

**Where Chex is ahead (protect these):**

- **Meshing:** SU2 generates no meshes. Chex's exact cut cells, component intersection, surface repair, distributed SFC refinement, exact agglomeration with telescoping, and rank-invariant meshes have no SU2 counterpart.
- **Spatial accuracy:** k-exact moment reconstruction to 4th order with cut-cell moments and a quadratic-exact face rule. SU2's finite volumes are 2nd order.
- **Cut-cell limiting:** May–Berger LP/QP vector limiters with positivity rows, and linearity-preserving neighbour sampling.
- **Solver engineering:**
  - optimised multistage smoothers
  - principled FAS with p-multigrid
  - NGMRES/Anderson acceleration
  - Newton–Krylov with an exact JVP, Eisenstat–Walker forcing and Armijo line search
  - implicitly preconditioned RK stages
- **GPU and determinism:** the whole solver, adjoint and halo exchange run on Kokkos CUDA, bitwise reproducible across thread counts. SU2 offloads only linear algebra to the GPU.
- **Adjoint on GPU:** a matrix-free reverse face pass, and a dual multigrid built as the exact transpose of the primal (Giles). SU2's CoDiPack tape cannot run on a GPU.
- **Output-based adaptation:** adjoint-weighted residual on an embedded mesh, a corrected functional with an error bar, Cart3D `aero.csh` strategy, several outputs at once, and a streamed residual. **SU2 master has no mesh adaptation at all**; its metric-based pyAMG lived on a side branch.
- **Overset:** strand near-body meshes with implicit hole cutting and a conservative join. SU2 has no overset, only sliding meshes.
- **Engineering UX:** TOML config with expressions and units, `--set`, typo rejection, a resolved-config record, documented exit codes, and atomic, asynchronous, any-rank-count restarts. In-repo docs with theory, developer pages and ADRs.
- **Loads:** loads are integrated from the residual's own wall flux, so the adjoint differentiates exactly what is reported. Hinge moments, box-restricted loads, line loads and running statistics have no SU2 equivalent.

**Where SU2 is ahead (the backlog):**

1. **Physics.** Chex is steady, inviscid and calorically perfect. SU2 has laminar NS, the full SA and SST families, LM transition, wall functions, DES/DDES, incompressible flow, real-gas, NEMO, species and flamelet, CHT, radiation and FEA/FSI. Chex removed its laminar NS in commit `7e344bc5`; the design is recoverable from `7e344bc5~1` (`src/solvers/viscous/*`, the `WallClosure` seam, Berger–Aftosmis near-wall quadratic, Blasius case).
2. **Time accuracy and motion.** Chex has no physical-time integration at all. SU2 has dual time (BDF1/2), RK4, harmonic balance, ALE/GCL, rigid motion, rotating frames, gusts, sliding meshes and aeroelastic coupling.
3. **Boundary conditions.** Every embedded surface in Chex is a slip wall. A geometry component cannot be an inlet, exhaust, fan face or actuator disk. There is no total-pressure inlet, no per-patch outlet pressure, no periodicity, no fixed-CL and no sweep driver.
4. **Design workflow.** Chex has an excellent adjoint, but it **cannot run a shape optimisation**:
   - shape sensitivities are one direction per run, on a replicated mesh, and abort on limited second order;
   - there is no surface sensitivity map, no design-variable layer (FFD, Hicks–Henne, CST, global), no geometric constraints, no objective library beyond forces, and no optimisation driver.
5. **Output system and API.** SU2's named-field registry drives screen and history output, Cauchy convergence, custom expressions, probes, `MARKER_ANALYZE`, time averaging and the Python API (`pysu2`). Chex's history columns are hard-coded, and it has no Python or C++ embedding API, no post-process-only program, no polar driver and no forces breakdown.
6. **Mesh plumbing and productisation.** SU2 has CGNS and Tecplot I/O, wall distance, restart onto a non-matching mesh, periodic connectivity, quality metrics, named-field restarts, install/packaging (Docker, conda, binaries), and a tolerance-based regression suite running on hosted CI (x86/ARM, TSan, forks).
7. **Numerics breadth.** SU2 has the Roe/AUSM/SLAU/JST families, low-Mach treatment, per-scheme analytic Jacobians (Newton in Chex is limited to Van Leer), native ILU and LU-SGS, per-cell CFL adaptation and under-relaxation, BiCGStab and FGCRO-DR recycling.

**Do not copy (assessed and recommended against):** SU2's FEM-DG solver ([PHY-081](01-physics-and-solver-types.md#PHY-081)), continuous adjoints ([PHY-082](01-physics-and-solver-types.md#PHY-082)), an in-house FEA solver ([PHY-079](01-physics-and-solver-types.md#PHY-079); couple to an external solver instead), a general unstructured solver path ([MSH-023](05-meshing-parallel-io-infrastructure.md#MSH-023); only on product demand), sliding meshes ([BND-059](03-boundary-conditions-unsteady-motion.md#BND-059); overset is Chex's route), double-surface actuator disks as the primary disk model ([BND-032](03-boundary-conditions-unsteady-motion.md#BND-032)), and turbomachinery in general (P3; it fits a Cartesian box poorly).

---

## 2. Core differences at a glance

| Dimension | SU2 | Chex | Verdict |
|---|---|---|---|
| Mesh paradigm | Consumes external unstructured meshes (SU2/CGNS); vertex-centred median dual | Generates exact cut-cell octree from watertight triangulations; cell-centred regions in leaves | Chex leads on generation; SU2 on generality |
| Near-wall viscous mesh | Body-fitted prism layers (y+≈1) | Strands (Euler only today) + overset; anisotropic leaves where walls are grid-aligned | Chex must use wall models on cut cells **and** RANS on strands |
| Governing equations | Euler, NS, RANS, Inc-*, NEMO, species, flamelet, heat, FEA, radiation, DG | Euler (calorically perfect), heat (fluid region only) | SU2 far ahead |
| Spatial order | 2 (MUSCL) | 1–4 (LSQ and moment reconstruction) | Chex leads |
| Convective schemes | ~20 (JST, Roe family, AUSM family, SLAU, HLLC, MSW…) | 5 (HLLC, LLF, Van Leer, Van Leer–Hänel, CGF) | SU2 broader; Chex bitwise free-stream preserving |
| Limiters | Venkat, Venkat–Wang, BJ, van Albada, Nishikawa R3–5 | BJ, minmod, van Leer, van Albada, sine, Venkat, May–Berger LP/QP vector limiting | Chex leads on cut cells |
| Time integration | RK, implicit Euler, dual-time BDF1/2, harmonic balance | Pseudo-time only (RK, implicit stages, Newton) | SU2 ahead (Chex has no time accuracy) |
| Linear algebra | FGMRES, FGCRO-DR, BiCGStab, CG; ILU(k), LU-SGS, linelet, PaStiX; GPU ILU | Robust FGMRES; block Jacobi, HYPRE ILU/AMG (MPI only), adjoint-only native ILU0, linear MG | Mixed: Chex better-engineered, SU2 broader |
| Multigrid | Point agglomeration, heuristic damping | Exact sibling agglomeration, telescoping, p-MG, FMG | Chex leads |
| GPU | Linear solver only | Entire mesher-adjacent pipeline, solver, adjoint, halo | Chex leads decisively |
| Adjoint | CoDiPack AD of everything (CPU) | Hand-derived Euler, GPU matrix-free, dual MG | Chex better for Euler; SU2 covers all physics |
| Design chain | FFD/HH/CST → deformation → mesh adjoint → projection → SLSQP | None beyond one-direction verification sensitivities | SU2 far ahead |
| Mesh adaptation | None on master | Adjoint-weighted, corrected functional, Cart3D strategy | Chex leads decisively |
| BCs | ~30 marker kinds on any surface | 6 box-side kinds + slip walls on components | SU2 far ahead |
| Moving bodies | ALE, rigid, deforming, sliding, HB | Static only (overset connectivity computed once, one rank) | SU2 ahead; Chex's overset is the strategic route |
| Output system | Named field registry, custom outputs, probes, analyze markers | Fixed columns; adjoint-consistent loads, hinge/box/line loads | SU2 broader; Chex more consistent |
| Scripting / API | SU2_PY framework, `pysu2` | Standalone CLIs, TOML `--set`, stdlib Python tools | SU2 ahead |
| Config | ~1000 flat options | TOML, expressions, units, includes, validation | Chex leads |
| I/O & restart | Many formats, named fields, interpolating restart | VTU/VTKHDF/HDF5, async, atomic, any rank count, version-locked | Chex faster/safer; SU2 more flexible |
| Testing / CI | Hundreds of tolerance-based regression cases, hosted CI, TSan, ARM | Deep invariant/MMS tests; exact A/B golden; self-hosted, CUDA build-only | SU2 ahead on breadth and CI reach |
| Packaging | Docker, conda, binaries | Source only, no install targets | SU2 ahead |

The detailed tables are in each area file, section 1.

---

## 3. Strategy: six tracks

The backlog splits naturally into tracks that can run in parallel once shared foundations are in place.

### Track A: viscous and RANS (the largest capability gap)

Isotropic Cartesian cells cannot reach y+ ≈ 1 economically: a Re = 10⁷ wing would need about 20 octree levels at the wall. So, following the Cart3D, Helios and SAMCart experience, take **two RANS routes in parallel**:

1. **Resolved RANS on strands** (the accuracy route): viscous and SA/SST on strand columns with a line-implicit solve, coupled to the octree by overset.
2. **Wall-modelled RANS on cut cells** (the automation route): an algebraic wall function, then a Berger–Aftosmis ODE equilibrium model sampled at an image point. This is also needed wherever strands are clipped.

**Foundations:**
- [PHY-001](01-physics-and-solver-types.md#PHY-001)
- [PHY-002](01-physics-and-solver-types.md#PHY-002)
- [PHY-005](01-physics-and-solver-types.md#PHY-005)
- [PHY-004](01-physics-and-solver-types.md#PHY-004)
- [PHY-003](01-physics-and-solver-types.md#PHY-003), so that every new model gets exact Jacobians and adjoint blocks on the GPU

**Laminar NS:**
- [PHY-006](01-physics-and-solver-types.md#PHY-006) and [PHY-007](01-physics-and-solver-types.md#PHY-007) (revive the `7e344bc5~1` design)
- [PHY-010](01-physics-and-solver-types.md#PHY-010)
- [PHY-012](01-physics-and-solver-types.md#PHY-012)
- [PHY-014](01-physics-and-solver-types.md#PHY-014)
- [PHY-085](01-physics-and-solver-types.md#PHY-085)
- [PHY-086](01-physics-and-solver-types.md#PHY-086)

**RANS:**
- [PHY-023](01-physics-and-solver-types.md#PHY-023) (coupled block system preferred over SU2's segregated solve)
- [PHY-024](01-physics-and-solver-types.md#PHY-024) with [PHY-025](01-physics-and-solver-types.md#PHY-025)
- [PHY-018](01-physics-and-solver-types.md#PHY-018), then [PHY-019](01-physics-and-solver-types.md#PHY-019)
- [PHY-016](01-physics-and-solver-types.md#PHY-016), then [PHY-041](01-physics-and-solver-types.md#PHY-041)
- [PHY-087](01-physics-and-solver-types.md#PHY-087)

**Adjoint:**
- [ADJ-049](04-adjoint-design-adaptation.md#ADJ-049)
- [ADJ-050](04-adjoint-design-adaptation.md#ADJ-050), with no frozen turbulence and including the wall-distance dependence on geometry

### Track B: shape design (turns the adjoint into a product)

The cut-cell route needs no volume-mesh deformation and no mesh adjoint, which is a structural advantage over SU2. The chain is: parameters → surface triangulation → (intersect) → re-cut → flow → adjoint → reverse cut-geometry pass → dJ/dX for every vertex → design-variable projection.

**Verification and sensitivity infrastructure:**
- [ADJ-001](04-adjoint-design-adaptation.md#ADJ-001) (verification first)
- [ADJ-003](04-adjoint-design-adaptation.md#ADJ-003)
- [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002)
- [ADJ-004](04-adjoint-design-adaptation.md#ADJ-004)
- [ADJ-006](04-adjoint-design-adaptation.md#ADJ-006)
- [ADJ-007](04-adjoint-design-adaptation.md#ADJ-007) (needed for transonic design)

**Parameterisation and constraints:**
- [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014)
- [ADJ-015](04-adjoint-design-adaptation.md#ADJ-015)
- [ADJ-016](04-adjoint-design-adaptation.md#ADJ-016)
- [ADJ-018](04-adjoint-design-adaptation.md#ADJ-018)
- [ADJ-024](04-adjoint-design-adaptation.md#ADJ-024) (SU2_GEO equivalents, with analytic gradients)

**Optimisation driver:**
- [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033)
- [MSH-026](05-meshing-parallel-io-infrastructure.md#MSH-026) for warm starts
- [ADJ-037](04-adjoint-design-adaptation.md#ADJ-037) (freeze the leaf set within a line search)
- [ADJ-036](04-adjoint-design-adaptation.md#ADJ-036)
- [ADJ-040](04-adjoint-design-adaptation.md#ADJ-040)

### Track C: operating envelope, BCs and propulsion

**The enabling change:** [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) and [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002), so a geometry component can carry a condition other than slip.

**Inlets, outlets and engines:**
- [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005)
- [BND-006](03-boundary-conditions-unsteady-motion.md#BND-006)
- [BND-009](03-boundary-conditions-unsteady-motion.md#BND-009)
- [BND-023](03-boundary-conditions-unsteady-motion.md#BND-023)
- [BND-024](03-boundary-conditions-unsteady-motion.md#BND-024)

**Propulsors:**
- [BND-028](03-boundary-conditions-unsteady-motion.md#BND-028) (a volume source suits watertight cut cells better than SU2's double-surface disk), plus [BND-029](03-boundary-conditions-unsteady-motion.md#BND-029)

**Operating modes:**
- [BND-033](03-boundary-conditions-unsteady-motion.md#BND-033), driven by the exact dCL/dα from `adjoint.xsensit`
- [ADJ-011](04-adjoint-design-adaptation.md#ADJ-011)
- [OUT-055](06-outputs-postprocessing-workflows.md#OUT-055) (the cut-cell mesh does not depend on α, so warm-started sweeps are cheap)
- [BND-003](03-boundary-conditions-unsteady-motion.md#BND-003)

### Track D: time accuracy and moving bodies

**Time accuracy:** [BND-044](03-boundary-conditions-unsteady-motion.md#BND-044), then [NUM-023](02-numerical-methods.md#NUM-023), using the existing FAS and Newton solvers as the inner solve. Implicit dual time stays stable on sliver cells. Explicit time-accurate RK needs state redistribution: [NUM-024](02-numerical-methods.md#NUM-024).

**Moving bodies**, in order of increasing cost:

1. [BND-043](03-boundary-conditions-unsteady-motion.md#BND-043) and [BND-049](03-boundary-conditions-unsteady-motion.md#BND-049) for single bodies, with no re-cut.
2. [MSH-001](05-meshing-parallel-io-infrastructure.md#MSH-001) and [MSH-002](05-meshing-parallel-io-infrastructure.md#MSH-002), then [BND-055](03-boundary-conditions-unsteady-motion.md#BND-055) (the strategic differentiator: SU2 has no overset).
3. [MSH-010](05-meshing-parallel-io-infrastructure.md#MSH-010) as a research item.

**Later:** [BND-050](03-boundary-conditions-unsteady-motion.md#BND-050), [BND-053](03-boundary-conditions-unsteady-motion.md#BND-053), [BND-052](03-boundary-conditions-unsteady-motion.md#BND-052), [BND-041](03-boundary-conditions-unsteady-motion.md#BND-041) and [BND-051](03-boundary-conditions-unsteady-motion.md#BND-051).

### Track E: outputs, workflows and API

**Field registry and monitoring:**
- [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001), the root of most other output items
- [OUT-004](06-outputs-postprocessing-workflows.md#OUT-004), [OUT-005](06-outputs-postprocessing-workflows.md#OUT-005), [OUT-002](06-outputs-postprocessing-workflows.md#OUT-002), [OUT-008](06-outputs-postprocessing-workflows.md#OUT-008)
- [OUT-010](06-outputs-postprocessing-workflows.md#OUT-010)

**Forces and loads:**
- [OUT-013](06-outputs-postprocessing-workflows.md#OUT-013)
- [OUT-014](06-outputs-postprocessing-workflows.md#OUT-014)
- [OUT-018](06-outputs-postprocessing-workflows.md#OUT-018)
- [OUT-019](06-outputs-postprocessing-workflows.md#OUT-019)
- [OUT-028](06-outputs-postprocessing-workflows.md#OUT-028)

**Custom outputs and probes:**
- [OUT-034](06-outputs-postprocessing-workflows.md#OUT-034), which reuses `Chex_Expression`
- [OUT-033](06-outputs-postprocessing-workflows.md#OUT-033)
- [OUT-035](06-outputs-postprocessing-workflows.md#OUT-035)
- [OUT-037](06-outputs-postprocessing-workflows.md#OUT-037) (the "virtual sensors" item: cheap and easy)

**Workflow tools:**
- [OUT-054](06-outputs-postprocessing-workflows.md#OUT-054)
- [OUT-059](06-outputs-postprocessing-workflows.md#OUT-059)

**API:** [OUT-069](06-outputs-postprocessing-workflows.md#OUT-069), then [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070), which is what coupling and ML hooks build on.

### Track F: infrastructure and productisation

**Restart and portability:**
- [MSH-043](05-meshing-parallel-io-infrastructure.md#MSH-043) (needed before RANS or unsteady restarts)
- [MSH-026](05-meshing-parallel-io-infrastructure.md#MSH-026)

**Build, test and CI:**
- [MSH-054](05-meshing-parallel-io-infrastructure.md#MSH-054)
- [MSH-055](05-meshing-parallel-io-infrastructure.md#MSH-055)
- [MSH-047](05-meshing-parallel-io-infrastructure.md#MSH-047)
- [MSH-048](05-meshing-parallel-io-infrastructure.md#MSH-048)
- [MSH-064](05-meshing-parallel-io-infrastructure.md#MSH-064)

**Interoperability and packaging:**
- [MSH-016](05-meshing-parallel-io-infrastructure.md#MSH-016)
- [MSH-049](05-meshing-parallel-io-infrastructure.md#MSH-049)
- [MSH-066](05-meshing-parallel-io-infrastructure.md#MSH-066)

**Numerics robustness** (supports every track):
- [NUM-010](02-numerical-methods.md#NUM-010), so Newton is no longer limited to Van Leer
- [NUM-028](02-numerical-methods.md#NUM-028)
- [NUM-037](02-numerical-methods.md#NUM-037)
- [NUM-038](02-numerical-methods.md#NUM-038)
- [NUM-001](02-numerical-methods.md#NUM-001)
- [NUM-012](02-numerical-methods.md#NUM-012)

### Critical path

```mermaid
flowchart LR
  subgraph F[Foundations]
    PL["PHY-001 physics layer"]
    AD["PHY-003 kernel AD"]
    WD["PHY-004 wall distance"]
    ND["PHY-002 non-dim"]
    CK["MSH-043 named checkpoints"]
    RG["OUT-001 output registry"]
  end
  subgraph A[Track A: viscous/RANS]
    NS["PHY-006 laminar NS"]
    NW["PHY-007 no-slip walls"]
    SA["PHY-024 SA"]
    WF["PHY-018 wall function"]
    SN["PHY-016 viscous strands"]
    SR["PHY-041 RANS strands"]
  end
  subgraph B[Track B: design]
    GP["ADJ-003 dR/dX"]
    RV["ADJ-002 all-vertex dJ/dX"]
    DV["ADJ-014 design vars"]
    OPT["ADJ-033 optimiser"]
  end
  subgraph D[Track D: unsteady]
    TA["BND-044 time infra"]
    DT["NUM-023 dual time"]
    DO["MSH-001 distributed overset"]
    MS["BND-055 moving strands"]
  end
  PL --> AD
  PL --> NS
  ND --> NS
  NS --> NW --> WF
  WD --> SA
  NS --> SA --> WF
  SA --> SR
  SN --> SR
  CK --> SA
  GP --> RV --> OPT
  DV --> OPT
  TA --> DT --> MS
  DO --> MS
  CK --> TA
  RG --> OPT
```

---

## 4. Phased plan

These phases are a suggestion. Tracks A–F run in parallel once Phase 1 is done.

**Phase 0: hygiene and quick wins (about 1–2 months, many S items).** These are cheap and useful straight away, and several are prerequisites.

- **Docs, build and CI:**
  - [MSH-064](05-meshing-parallel-io-infrastructure.md#MSH-064)
  - [MSH-048](05-meshing-parallel-io-infrastructure.md#MSH-048)
  - [MSH-047](05-meshing-parallel-io-infrastructure.md#MSH-047)
  - [MSH-055](05-meshing-parallel-io-infrastructure.md#MSH-055)
  - [ADJ-043](04-adjoint-design-adaptation.md#ADJ-043)
- **Verification and run control:**
  - [ADJ-001](04-adjoint-design-adaptation.md#ADJ-001)
  - [OUT-010](06-outputs-postprocessing-workflows.md#OUT-010)
- **Loads output:**
  - [OUT-013](06-outputs-postprocessing-workflows.md#OUT-013)
  - [OUT-014](06-outputs-postprocessing-workflows.md#OUT-014)
  - [OUT-028](06-outputs-postprocessing-workflows.md#OUT-028)
- **Numerics and operating modes:**
  - [NUM-001](02-numerical-methods.md#NUM-001)
  - [NUM-012](02-numerical-methods.md#NUM-012)
  - [BND-003](03-boundary-conditions-unsteady-motion.md#BND-003)
  - [BND-033](03-boundary-conditions-unsteady-motion.md#BND-033)
  - [PHY-002](01-physics-and-solver-types.md#PHY-002)

**Phase 1: shared foundations (about 3–4 months).**

- **Physics layer:**
  - [PHY-001](01-physics-and-solver-types.md#PHY-001)
  - [PHY-003](01-physics-and-solver-types.md#PHY-003)
  - [PHY-005](01-physics-and-solver-types.md#PHY-005)
  - [PHY-004](01-physics-and-solver-types.md#PHY-004)
- **Restart, output and regression:**
  - [MSH-043](05-meshing-parallel-io-infrastructure.md#MSH-043)
  - [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001), with [OUT-008](06-outputs-postprocessing-workflows.md#OUT-008) and [OUT-002](06-outputs-postprocessing-workflows.md#OUT-002)
  - [MSH-054](05-meshing-parallel-io-infrastructure.md#MSH-054)
- **Boundary-condition plumbing:**
  - [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001)
  - [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002)
- **Solver robustness:**
  - [NUM-010](02-numerical-methods.md#NUM-010)
  - [NUM-028](02-numerical-methods.md#NUM-028)
  - [NUM-037](02-numerical-methods.md#NUM-037)

**Phase 2: laminar NS, design MVP and internal-flow BCs (about 4–6 months).**

- **Laminar NS:** the laminar NS items of Track A, through [PHY-086](01-physics-and-solver-types.md#PHY-086).
- **Design MVP:** Track B through [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033), with global, mode-file and FFD design variables.
- **Internal flow:** Track C inlets, outlets and the actuator disk.
- **Sweeps:** [OUT-055](06-outputs-postprocessing-workflows.md#OUT-055).

**Phase 3: RANS and scale (about 6–9 months).**

- **RANS:** SA with SA-neg, a wall function, then an ODE wall model; viscous and RANS strands; the RANS V&V ladder.
- **Scale:** [MSH-002](05-meshing-parallel-io-infrastructure.md#MSH-002) and [MSH-001](05-meshing-parallel-io-infrastructure.md#MSH-001).
- **API and adjoint:** [OUT-069](06-outputs-postprocessing-workflows.md#OUT-069), [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070) and the viscous adjoint.

**Phase 4: unsteady and motion (about 6+ months).**

- **Time integration:** dual time and the time-accurate infrastructure.
- **Motion:** body-fixed rigid motion, moving strands, and time-averaged outputs.
- **Turbulence and adjoint:** SST and QCR, and the RANS adjoint.

**Phase 5 and later: breadth.**

- **Turbulence:** transition and DES.
- **Gas models:** thermally perfect gas, equilibrium air, NEMO for hypersonics.
- **Multiphysics:** CHT, static aeroelasticity by re-cutting, preCICE coupling.
- **Numerics and frequency domain:** low-Mach preconditioning, harmonic balance.
- **Interoperability:** CGNS import of near-body grids into overset.
- **Everything else** at P2 and P3.

---

## 5. Priority × size matrix (distinct items)

| Priority \ Size | S (days) | M (1–3 wk) | L (1–3 mo) | XL (3+ mo) | Total |
|---|---|---|---|---|---|
| **P0** | 11 | 11 | 6 | 0 | 28 |
| **P1** | 42 | 34 | 10 | 2 | 88 |
| **P2** | 72 | 44 | 15 | 5 | 136 |
| **P3** | 62 | 27 | 17 | 10 | 116 |
| **Total** | 187 | 116 | 48 | 17 | 368 |

## 6. Quick wins: P0 and P1 items of size S

These deliver the most per unit of effort. Some depend on a foundation item, shown in the last column.

| ID | Item | Area | Pri | Depends on |
|---|---|---|---|---|
| [ADJ-001](04-adjoint-design-adaptation.md#ADJ-001) | Finite-difference remesh gradient check driver | ADJ | P0 | — |
| [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002) | ✅ Per-patch boundary parameters and patch-integrated reductions | BND | P0 | [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |
| [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005) | ✅ Subsonic total-pressure / total-temperature inlet | BND | P0 | [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002), [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |
| [BND-033](03-boundary-conditions-unsteady-motion.md#BND-033) | ✅ Fixed-CL mode | BND | P0 | — |
| [PHY-002](01-physics-and-solver-types.md#PHY-002) | 🟡 Non-dimensionalisation and reference-state system | PHY | P0 | — |
| [PHY-005](01-physics-and-solver-types.md#PHY-005) | Transport property models (viscosity, conductivity) | PHY | P0 | [PHY-001](01-physics-and-solver-types.md#PHY-001) |
| [PHY-014](01-physics-and-solver-types.md#PHY-014) | Viscous surface outputs (Cf, Ch, y+, wall shear, separation lines) | PHY | P0 | [PHY-007](01-physics-and-solver-types.md#PHY-007) |
| [PHY-025](01-physics-and-solver-types.md#PHY-025) | SA-neg (negative SA) | PHY | P0 | [PHY-024](01-physics-and-solver-types.md#PHY-024) |
| [PHY-037](01-physics-and-solver-types.md#PHY-037) | Turbulent heat flux and transport closures | PHY | P0 | [PHY-024](01-physics-and-solver-types.md#PHY-024) |
| [PHY-085](01-physics-and-solver-types.md#PHY-085) | Navier–Stokes manufactured-solution suite on cut geometry | PHY | P0 | [PHY-006](01-physics-and-solver-types.md#PHY-006) |
| [PHY-086](01-physics-and-solver-types.md#PHY-086) | Laminar validation cases (Blasius, cylinder, laminar airfoil, Couette/Poiseuille) | PHY | P0 | [PHY-007](01-physics-and-solver-types.md#PHY-007) |
| [ADJ-005](04-adjoint-design-adaptation.md#ADJ-005) | Batched multi-direction forward shape tangents | ADJ | P1 | — |
| [ADJ-006](04-adjoint-design-adaptation.md#ADJ-006) | Surface sensitivity output | ADJ | P1 | [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002) |
| [ADJ-015](04-adjoint-design-adaptation.md#ADJ-015) | Global rigid and scaling design variables per component | ADJ | P1 | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) |
| [ADJ-018](04-adjoint-design-adaptation.md#ADJ-018) | Mode-file and user displacement-basis design variables | ADJ | P1 | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) |
| [ADJ-037](04-adjoint-design-adaptation.md#ADJ-037) | Gradient-noise control for remeshed designs | ADJ | P1 | [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033) |
| [ADJ-040](04-adjoint-design-adaptation.md#ADJ-040) | Design tutorial and benchmark cases | ADJ | P1 | [ADJ-016](04-adjoint-design-adaptation.md#ADJ-016), [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033), [ADJ-017](04-adjoint-design-adaptation.md#ADJ-017) |
| [ADJ-043](04-adjoint-design-adaptation.md#ADJ-043) | Adjoint consistency CI gate | ADJ | P1 | — |
| [ADJ-057](04-adjoint-design-adaptation.md#ADJ-057) | Error-estimate effectivity verification suite | ADJ | P1 | — |
| [ADJ-061](04-adjoint-design-adaptation.md#ADJ-061) | Gradient and design-history outputs | ADJ | P1 | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) |
| [ADJ-063](04-adjoint-design-adaptation.md#ADJ-063) | Design workflow documentation | ADJ | P1 | [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033) |
| [BND-003](03-boundary-conditions-unsteady-motion.md#BND-003) | Characteristic far field as a named, default-able condition | BND | P1 | — |
| [BND-006](03-boundary-conditions-unsteady-motion.md#BND-006) | ✅ Mass-flow inlet | BND | P1 | [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005) |
| [BND-009](03-boundary-conditions-unsteady-motion.md#BND-009) | ✅ Per-patch static-pressure outlet and target-mass-flow outlet | BND | P1 | [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002) |
| [BND-017](03-boundary-conditions-unsteady-motion.md#BND-017) | Moving-wall (wall-velocity) slip condition | BND | P1 | [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |
| [BND-024](03-boundary-conditions-unsteady-motion.md#BND-024) | ✅ Engine exhaust (nozzle plenum) boundary condition | BND | P1 | [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005) |
| [BND-029](03-boundary-conditions-unsteady-motion.md#BND-029) | Actuator disk with radial load distribution from file | BND | P1 | [BND-028](03-boundary-conditions-unsteady-motion.md#BND-028) |
| [MSH-047](05-meshing-parallel-io-infrastructure.md#MSH-047) | CMake install, export targets and package config | MSH | P1 | — |
| [MSH-048](05-meshing-parallel-io-infrastructure.md#MSH-048) | Version and build provenance | MSH | P1 | — |
| [MSH-055](05-meshing-parallel-io-infrastructure.md#MSH-055) | GPU execution in CI | MSH | P1 | — |
| [MSH-064](05-meshing-parallel-io-infrastructure.md#MSH-064) | ✅ Fix stale I/O developer documentation | MSH | P1 | — |
| [NUM-001](02-numerical-methods.md#NUM-001) | Roe flux with entropy fix and dissipation scaling | NUM | P1 | — |
| [NUM-012](02-numerical-methods.md#NUM-012) | Venkatakrishnan–Wang limiter with a dimensionless epsilon | NUM | P1 | — |
| [OUT-002](06-outputs-postprocessing-workflows.md#OUT-002) | Per-equation residual norms in history | OUT | P1 | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |
| [OUT-003](06-outputs-postprocessing-workflows.md#OUT-003) | Solver diagnostics in history | OUT | P1 | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |
| [OUT-004](06-outputs-postprocessing-workflows.md#OUT-004) | Configurable screen output | OUT | P1 | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |
| [OUT-005](06-outputs-postprocessing-workflows.md#OUT-005) | Configurable history file | OUT | P1 | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |
| [OUT-007](06-outputs-postprocessing-workflows.md#OUT-007) | Machine-readable output manifest | OUT | P1 | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |
| [OUT-008](06-outputs-postprocessing-workflows.md#OUT-008) | Cauchy convergence on coefficients | OUT | P1 | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |
| [OUT-010](06-outputs-postprocessing-workflows.md#OUT-010) | Graceful stop by signal or stop file in all programs | OUT | P1 | — |
| [OUT-013](06-outputs-postprocessing-workflows.md#OUT-013) | Forces breakdown report | OUT | P1 | — |
| [OUT-014](06-outputs-postprocessing-workflows.md#OUT-014) | ✅ Per-component moment centres and reference values | OUT | P1 | — |
| [OUT-015](06-outputs-postprocessing-workflows.md#OUT-015) | Axis systems and derived aerodynamic coefficients | OUT | P1 | — |
| [OUT-022](06-outputs-postprocessing-workflows.md#OUT-022) | Cheap monitor outputs in chex_adapt | OUT | P1 | — |
| [OUT-026](06-outputs-postprocessing-workflows.md#OUT-026) | Spurious entropy diagnostics | OUT | P1 | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |
| [OUT-028](06-outputs-postprocessing-workflows.md#OUT-028) | Wall surface CSV for the Cartesian solver | OUT | P1 | [OUT-027](06-outputs-postprocessing-workflows.md#OUT-027) |
| [OUT-030](06-outputs-postprocessing-workflows.md#OUT-030) | Derived volume output fields | OUT | P1 | — |
| [OUT-033](06-outputs-postprocessing-workflows.md#OUT-033) | History-level custom expressions | OUT | P1 | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |
| [OUT-037](06-outputs-postprocessing-workflows.md#OUT-037) | General probes (any expression) | OUT | P1 | [OUT-034](06-outputs-postprocessing-workflows.md#OUT-034) |
| [PHY-011](01-physics-and-solver-types.md#PHY-011) | Viscous fluxes at domain (box) boundaries | PHY | P1 | [PHY-006](01-physics-and-solver-types.md#PHY-006) |
| [PHY-030](01-physics-and-solver-types.md#PHY-030) | Quadratic constitutive relation (QCR2000, QCR2013, QCR2020) | PHY | P1 | [PHY-024](01-physics-and-solver-types.md#PHY-024) |
| [PHY-038](01-physics-and-solver-types.md#PHY-038) | Turbulence free-stream, inflow and fixed-value controls | PHY | P1 | [PHY-024](01-physics-and-solver-types.md#PHY-024) |
| [PHY-042](01-physics-and-solver-types.md#PHY-042) | Turbulence output fields | PHY | P1 | [PHY-024](01-physics-and-solver-types.md#PHY-024) |

---

## 7. Master backlog

Every distinct item, sorted by priority, then size, then area. **Pri** and **Size** are the consolidated ratings; a duplicate's own rating can differ and is shown in its area file. *Also covered by* lists the duplicates folded into each canonical item. The full descriptors, SU2 references and Chex integration points are in the area files, reached through the ID links.

### P0: critical

| ID | Item | Area | Pri | Size | Depends on | Also covered by |
|---|---|---|---|---|---|---|
| [ADJ-001](04-adjoint-design-adaptation.md#ADJ-001) | Finite-difference remesh gradient check driver | ADJ | P0 | S | — | [OUT-057](06-outputs-postprocessing-workflows.md#OUT-057) |
| [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002) | ✅ Per-patch boundary parameters and patch-integrated reductions | BND | P0 | S | [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |  |
| [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005) | ✅ Subsonic total-pressure / total-temperature inlet | BND | P0 | S | [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002), [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |  |
| [BND-033](03-boundary-conditions-unsteady-motion.md#BND-033) | ✅ Fixed-CL mode | BND | P0 | S | — | [OUT-023](06-outputs-postprocessing-workflows.md#OUT-023) |
| [PHY-002](01-physics-and-solver-types.md#PHY-002) | 🟡 Non-dimensionalisation and reference-state system | PHY | P0 | S | — | [BND-037](03-boundary-conditions-unsteady-motion.md#BND-037) |
| [PHY-005](01-physics-and-solver-types.md#PHY-005) | Transport property models (viscosity, conductivity) | PHY | P0 | S | [PHY-001](01-physics-and-solver-types.md#PHY-001) |  |
| [PHY-014](01-physics-and-solver-types.md#PHY-014) | Viscous surface outputs (Cf, Ch, y+, wall shear, separation lines) | PHY | P0 | S | [PHY-007](01-physics-and-solver-types.md#PHY-007) |  |
| [PHY-025](01-physics-and-solver-types.md#PHY-025) | SA-neg (negative SA) | PHY | P0 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-037](01-physics-and-solver-types.md#PHY-037) | Turbulent heat flux and transport closures | PHY | P0 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-085](01-physics-and-solver-types.md#PHY-085) | Navier–Stokes manufactured-solution suite on cut geometry | PHY | P0 | S | [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |
| [PHY-086](01-physics-and-solver-types.md#PHY-086) | Laminar validation cases (Blasius, cylinder, laminar airfoil, Couette/Poiseuille) | PHY | P0 | S | [PHY-007](01-physics-and-solver-types.md#PHY-007) |  |
| [ADJ-003](04-adjoint-design-adaptation.md#ADJ-003) | Analytic geometric partial of the residual | ADJ | P0 | M | — |  |
| [ADJ-004](04-adjoint-design-adaptation.md#ADJ-004) | Distributed cut-cell sensitivity | ADJ | P0 | M | [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002) |  |
| [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) | Design-variable abstraction and parameterisation Jacobian | ADJ | P0 | M | — |  |
| [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) | ✅ Per-component BC assignment on embedded surfaces | BND | P0 | M | — |  |
| [PHY-001](01-physics-and-solver-types.md#PHY-001) | Device-side physics model layer (templated point kernels) | PHY | P0 | M | — |  |
| [PHY-004](01-physics-and-solver-types.md#PHY-004) | Exact wall distance field | PHY | P0 | M | — | [MSH-004](05-meshing-parallel-io-infrastructure.md#MSH-004) |
| [PHY-010](01-physics-and-solver-types.md#PHY-010) | Small-cell stability for viscous terms (stiffness of cut slivers) | PHY | P0 | M | [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |
| [PHY-012](01-physics-and-solver-types.md#PHY-012) | Viscous Jacobians for Newton, implicit stages and preconditioners | PHY | P0 | M | [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |
| [PHY-018](01-physics-and-solver-types.md#PHY-018) | Algebraic wall function for cut-cell RANS (Spalding / Reichardt, Nichols–Nelson compressible) | PHY | P0 | M | [PHY-007](01-physics-and-solver-types.md#PHY-007), [PHY-008](01-physics-and-solver-types.md#PHY-008), [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-023](01-physics-and-solver-types.md#PHY-023) | Turbulence–flow coupling architecture (coupled vs segregated) | PHY | P0 | M | [PHY-001](01-physics-and-solver-types.md#PHY-001) |  |
| [PHY-041](01-physics-and-solver-types.md#PHY-041) | RANS on strands (SA/SST with line-implicit solve) | PHY | P0 | M | [PHY-024](01-physics-and-solver-types.md#PHY-024), [PHY-016](01-physics-and-solver-types.md#PHY-016) |  |
| [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002) | Reverse-mode cut-cell geometry linearisation (all-vertex surface sensitivity) | ADJ | P0 | L | [ADJ-003](04-adjoint-design-adaptation.md#ADJ-003) |  |
| [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033) | Optimisation driver with design cache | ADJ | P0 | L | [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002), [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014), [ADJ-004](04-adjoint-design-adaptation.md#ADJ-004) |  |
| [PHY-006](01-physics-and-solver-types.md#PHY-006) | Laminar viscous flux on Cartesian, 2:1 and cut faces | PHY | P0 | L | [PHY-005](01-physics-and-solver-types.md#PHY-005), [PHY-002](01-physics-and-solver-types.md#PHY-002) |  |
| [PHY-007](01-physics-and-solver-types.md#PHY-007) | No-slip wall boundary conditions on cut cells (adiabatic, isothermal, heat flux) | PHY | P0 | L | [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |
| [PHY-016](01-physics-and-solver-types.md#PHY-016) | Viscous (laminar NS) strand solver | PHY | P0 | L | [PHY-005](01-physics-and-solver-types.md#PHY-005), [PHY-002](01-physics-and-solver-types.md#PHY-002) |  |
| [PHY-024](01-physics-and-solver-types.md#PHY-024) | Spalart–Allmaras turbulence model (baseline, coupled) | PHY | P0 | L | [PHY-023](01-physics-and-solver-types.md#PHY-023), [PHY-006](01-physics-and-solver-types.md#PHY-006), [PHY-005](01-physics-and-solver-types.md#PHY-005), [PHY-004](01-physics-and-solver-types.md#PHY-004) |  |

### P1: high

| ID | Item | Area | Pri | Size | Depends on | Also covered by |
|---|---|---|---|---|---|---|
| [ADJ-005](04-adjoint-design-adaptation.md#ADJ-005) | Batched multi-direction forward shape tangents | ADJ | P1 | S | — |  |
| [ADJ-006](04-adjoint-design-adaptation.md#ADJ-006) | Surface sensitivity output | ADJ | P1 | S | [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002) |  |
| [ADJ-015](04-adjoint-design-adaptation.md#ADJ-015) | Global rigid and scaling design variables per component | ADJ | P1 | S | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) |  |
| [ADJ-018](04-adjoint-design-adaptation.md#ADJ-018) | Mode-file and user displacement-basis design variables | ADJ | P1 | S | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) |  |
| [ADJ-037](04-adjoint-design-adaptation.md#ADJ-037) | Gradient-noise control for remeshed designs | ADJ | P1 | S | [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033) |  |
| [ADJ-040](04-adjoint-design-adaptation.md#ADJ-040) | Design tutorial and benchmark cases | ADJ | P1 | S | [ADJ-016](04-adjoint-design-adaptation.md#ADJ-016), [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033), [ADJ-017](04-adjoint-design-adaptation.md#ADJ-017) |  |
| [ADJ-043](04-adjoint-design-adaptation.md#ADJ-043) | Adjoint consistency CI gate | ADJ | P1 | S | — |  |
| [ADJ-057](04-adjoint-design-adaptation.md#ADJ-057) | Error-estimate effectivity verification suite | ADJ | P1 | S | — |  |
| [ADJ-061](04-adjoint-design-adaptation.md#ADJ-061) | Gradient and design-history outputs | ADJ | P1 | S | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) |  |
| [ADJ-063](04-adjoint-design-adaptation.md#ADJ-063) | Design workflow documentation | ADJ | P1 | S | [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033) |  |
| [BND-003](03-boundary-conditions-unsteady-motion.md#BND-003) | Characteristic far field as a named, default-able condition | BND | P1 | S | — |  |
| [BND-006](03-boundary-conditions-unsteady-motion.md#BND-006) | ✅ Mass-flow inlet | BND | P1 | S | [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005) |  |
| [BND-009](03-boundary-conditions-unsteady-motion.md#BND-009) | ✅ Per-patch static-pressure outlet and target-mass-flow outlet | BND | P1 | S | [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002) |  |
| [BND-017](03-boundary-conditions-unsteady-motion.md#BND-017) | Moving-wall (wall-velocity) slip condition | BND | P1 | S | [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |  |
| [BND-024](03-boundary-conditions-unsteady-motion.md#BND-024) | ✅ Engine exhaust (nozzle plenum) boundary condition | BND | P1 | S | [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005) |  |
| [BND-029](03-boundary-conditions-unsteady-motion.md#BND-029) | Actuator disk with radial load distribution from file | BND | P1 | S | [BND-028](03-boundary-conditions-unsteady-motion.md#BND-028) |  |
| [MSH-047](05-meshing-parallel-io-infrastructure.md#MSH-047) | CMake install, export targets and package config | MSH | P1 | S | — |  |
| [MSH-048](05-meshing-parallel-io-infrastructure.md#MSH-048) | Version and build provenance | MSH | P1 | S | — |  |
| [MSH-055](05-meshing-parallel-io-infrastructure.md#MSH-055) | GPU execution in CI | MSH | P1 | S | — |  |
| [MSH-064](05-meshing-parallel-io-infrastructure.md#MSH-064) | ✅ Fix stale I/O developer documentation | MSH | P1 | S | — |  |
| [NUM-001](02-numerical-methods.md#NUM-001) | Roe flux with entropy fix and dissipation scaling | NUM | P1 | S | — | [PHY-072](01-physics-and-solver-types.md#PHY-072) |
| [NUM-012](02-numerical-methods.md#NUM-012) | Venkatakrishnan–Wang limiter with a dimensionless epsilon | NUM | P1 | S | — |  |
| [OUT-002](06-outputs-postprocessing-workflows.md#OUT-002) | Per-equation residual norms in history | OUT | P1 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) | [NUM-050](02-numerical-methods.md#NUM-050) |
| [OUT-003](06-outputs-postprocessing-workflows.md#OUT-003) | Solver diagnostics in history | OUT | P1 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-004](06-outputs-postprocessing-workflows.md#OUT-004) | Configurable screen output | OUT | P1 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-005](06-outputs-postprocessing-workflows.md#OUT-005) | Configurable history file | OUT | P1 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-007](06-outputs-postprocessing-workflows.md#OUT-007) | Machine-readable output manifest | OUT | P1 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-008](06-outputs-postprocessing-workflows.md#OUT-008) | Cauchy convergence on coefficients | OUT | P1 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) | [NUM-049](02-numerical-methods.md#NUM-049) |
| [OUT-010](06-outputs-postprocessing-workflows.md#OUT-010) | Graceful stop by signal or stop file in all programs | OUT | P1 | S | — | [MSH-070](05-meshing-parallel-io-infrastructure.md#MSH-070), [OUT-011](06-outputs-postprocessing-workflows.md#OUT-011) |
| [OUT-013](06-outputs-postprocessing-workflows.md#OUT-013) | Forces breakdown report | OUT | P1 | S | — |  |
| [OUT-014](06-outputs-postprocessing-workflows.md#OUT-014) | ✅ Per-component moment centres and reference values | OUT | P1 | S | — |  |
| [OUT-015](06-outputs-postprocessing-workflows.md#OUT-015) | Axis systems and derived aerodynamic coefficients | OUT | P1 | S | — |  |
| [OUT-022](06-outputs-postprocessing-workflows.md#OUT-022) | Cheap monitor outputs in chex_adapt | OUT | P1 | S | — |  |
| [OUT-026](06-outputs-postprocessing-workflows.md#OUT-026) | Spurious entropy diagnostics | OUT | P1 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-028](06-outputs-postprocessing-workflows.md#OUT-028) | Wall surface CSV for the Cartesian solver | OUT | P1 | S | [OUT-027](06-outputs-postprocessing-workflows.md#OUT-027) | [MSH-019](05-meshing-parallel-io-infrastructure.md#MSH-019) |
| [OUT-030](06-outputs-postprocessing-workflows.md#OUT-030) | Derived volume output fields | OUT | P1 | S | — |  |
| [OUT-033](06-outputs-postprocessing-workflows.md#OUT-033) | History-level custom expressions | OUT | P1 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-037](06-outputs-postprocessing-workflows.md#OUT-037) | General probes (any expression) | OUT | P1 | S | [OUT-034](06-outputs-postprocessing-workflows.md#OUT-034) |  |
| [PHY-011](01-physics-and-solver-types.md#PHY-011) | Viscous fluxes at domain (box) boundaries | PHY | P1 | S | [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |
| [PHY-030](01-physics-and-solver-types.md#PHY-030) | Quadratic constitutive relation (QCR2000, QCR2013, QCR2020) | PHY | P1 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-038](01-physics-and-solver-types.md#PHY-038) | Turbulence free-stream, inflow and fixed-value controls | PHY | P1 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-042](01-physics-and-solver-types.md#PHY-042) | Turbulence output fields | PHY | P1 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [ADJ-007](04-adjoint-design-adaptation.md#ADJ-007) | Limiter-consistent shape sensitivities at second order | ADJ | P1 | M | [ADJ-003](04-adjoint-design-adaptation.md#ADJ-003) |  |
| [ADJ-011](04-adjoint-design-adaptation.md#ADJ-011) | Fixed-lift mode and its adjoint correction | ADJ | P1 | M | — | [BND-034](03-boundary-conditions-unsteady-motion.md#BND-034) |
| [ADJ-024](04-adjoint-design-adaptation.md#ADJ-024) | Exact geometric functionals with analytic gradients | ADJ | P1 | M | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) |  |
| [ADJ-036](04-adjoint-design-adaptation.md#ADJ-036) | Mesh adaptation in the design loop | ADJ | P1 | M | [MSH-026](05-meshing-parallel-io-infrastructure.md#MSH-026), [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033) |  |
| [ADJ-042](04-adjoint-design-adaptation.md#ADJ-042) | Adjoint coverage for all residual features | ADJ | P1 | M | [PHY-003](01-physics-and-solver-types.md#PHY-003) |  |
| [BND-023](03-boundary-conditions-unsteady-motion.md#BND-023) | ✅ Engine fan-face (inflow) boundary condition | BND | P1 | M | [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002), [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |  |
| [BND-028](03-boundary-conditions-unsteady-motion.md#BND-028) | Actuator disk as a volumetric source term | BND | P1 | M | — | [PHY-057](01-physics-and-solver-types.md#PHY-057) |
| [BND-043](03-boundary-conditions-unsteady-motion.md#BND-043) | Grid-velocity (ALE) flux infrastructure and geometric conservation | BND | P1 | M | — |  |
| [BND-044](03-boundary-conditions-unsteady-motion.md#BND-044) | ✅ Time-accurate solver infrastructure (physical time, time levels, unsteady restart) | BND | P1 | M | — |  |
| [BND-049](03-boundary-conditions-unsteady-motion.md#BND-049) | Rigid-body motion in a body-fixed non-inertial frame (pitching, plunging, rotation, translation) | BND | P1 | M | [NUM-023](02-numerical-methods.md#NUM-023), [BND-043](03-boundary-conditions-unsteady-motion.md#BND-043) |  |
| [MSH-026](05-meshing-parallel-io-infrastructure.md#MSH-026) | Restart onto a non-nested mesh (general solution transfer) | MSH | P1 | M | — | [OUT-060](06-outputs-postprocessing-workflows.md#OUT-060), [ADJ-035](04-adjoint-design-adaptation.md#ADJ-035) |
| [MSH-043](05-meshing-parallel-io-infrastructure.md#MSH-043) | Named-field extensible checkpoint state | MSH | P1 | M | — |  |
| [MSH-054](05-meshing-parallel-io-infrastructure.md#MSH-054) | Tolerance-based stored-reference regression suite | MSH | P1 | M | — |  |
| [NUM-010](02-numerical-methods.md#NUM-010) | Analytic first-order Jacobians for HLLC, Roe and AUSM fluxes | NUM | P1 | M | [NUM-001](02-numerical-methods.md#NUM-001) |  |
| [NUM-028](02-numerical-methods.md#NUM-028) | Per-cell CFL adaptation and local under-relaxation for implicit solves | NUM | P1 | M | — |  |
| [NUM-037](02-numerical-methods.md#NUM-037) | Native block ILU(k) preconditioner for flow Newton and implicit stages | NUM | P1 | M | — |  |
| [NUM-038](02-numerical-methods.md#NUM-038) | Multicolour block symmetric Gauss–Seidel (LU-SGS) preconditioner and smoother | NUM | P1 | M | — |  |
| [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) | History field registry | OUT | P1 | M | — |  |
| [OUT-018](06-outputs-postprocessing-workflows.md#OUT-018) | Exact sectional loads and span loading | OUT | P1 | M | — |  |
| [OUT-019](06-outputs-postprocessing-workflows.md#OUT-019) | In-solver exact surface Cp sections | OUT | P1 | M | — |  |
| [OUT-021](06-outputs-postprocessing-workflows.md#OUT-021) | Unified loads for strand and overset runs | OUT | P1 | M | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-034](06-outputs-postprocessing-workflows.md#OUT-034) | Device expression evaluator | OUT | P1 | M | — |  |
| [OUT-035](06-outputs-postprocessing-workflows.md#OUT-035) | Surface integrals and averages of expressions | OUT | P1 | M | [OUT-034](06-outputs-postprocessing-workflows.md#OUT-034), [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-054](06-outputs-postprocessing-workflows.md#OUT-054) | Case runner and run management tool | OUT | P1 | M | [OUT-007](06-outputs-postprocessing-workflows.md#OUT-007) |  |
| [OUT-055](06-outputs-postprocessing-workflows.md#OUT-055) | Polar and Mach sweep driver | OUT | P1 | M | [OUT-061](06-outputs-postprocessing-workflows.md#OUT-061), [OUT-054](06-outputs-postprocessing-workflows.md#OUT-054) | [BND-036](03-boundary-conditions-unsteady-motion.md#BND-036) |
| [OUT-059](06-outputs-postprocessing-workflows.md#OUT-059) | Post-process-only program from a checkpoint | OUT | P1 | M | — |  |
| [OUT-064](06-outputs-postprocessing-workflows.md#OUT-064) | Cut-plane tool fixes and exact in-solver slices | OUT | P1 | M | — |  |
| [PHY-003](01-physics-and-solver-types.md#PHY-003) | Automatic differentiation of point kernels (forward-mode dual numbers on device) | PHY | P1 | M | [PHY-001](01-physics-and-solver-types.md#PHY-001) | [ADJ-041](04-adjoint-design-adaptation.md#ADJ-041) |
| [PHY-008](01-physics-and-solver-types.md#PHY-008) | Image-point / IBM-style wall gradient for small cut cells | PHY | P1 | M | [PHY-007](01-physics-and-solver-types.md#PHY-007) |  |
| [PHY-013](01-physics-and-solver-types.md#PHY-013) | Viscous FAS multigrid on agglomerated levels | PHY | P1 | M | [PHY-010](01-physics-and-solver-types.md#PHY-010), [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |
| [PHY-017](01-physics-and-solver-types.md#PHY-017) | Viscous overset coupling (strand ↔ Cartesian) | PHY | P1 | M | [PHY-006](01-physics-and-solver-types.md#PHY-006), [PHY-016](01-physics-and-solver-types.md#PHY-016) |  |
| [PHY-039](01-physics-and-solver-types.md#PHY-039) | Turbulence on multigrid coarse levels | PHY | P1 | M | [PHY-024](01-physics-and-solver-types.md#PHY-024), [PHY-013](01-physics-and-solver-types.md#PHY-013) |  |
| [PHY-049](01-physics-and-solver-types.md#PHY-049) | Generalised equation-of-state interface and non-ideal fluxes | PHY | P1 | M | [PHY-001](01-physics-and-solver-types.md#PHY-001) |  |
| [PHY-087](01-physics-and-solver-types.md#PHY-087) | RANS verification and validation ladder (NASA TMR, SU2 V&V) | PHY | P1 | M | [PHY-018](01-physics-and-solver-types.md#PHY-018), [PHY-024](01-physics-and-solver-types.md#PHY-024), [PHY-041](01-physics-and-solver-types.md#PHY-041) |  |
| [ADJ-016](04-adjoint-design-adaptation.md#ADJ-016) | Free-form deformation boxes on the triangulation | ADJ | P1 | L | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) |  |
| [ADJ-019](04-adjoint-design-adaptation.md#ADJ-019) | Linearised component intersection | ADJ | P1 | L | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014), [ADJ-015](04-adjoint-design-adaptation.md#ADJ-015) |  |
| [ADJ-049](04-adjoint-design-adaptation.md#ADJ-049) | Viscous adjoint (laminar Navier–Stokes) | ADJ | P1 | L | [PHY-003](01-physics-and-solver-types.md#PHY-003) | [PHY-015](01-physics-and-solver-types.md#PHY-015) |
| [MSH-001](05-meshing-parallel-io-infrastructure.md#MSH-001) | Distributed overset connectivity | MSH | P1 | L | [MSH-002](05-meshing-parallel-io-infrastructure.md#MSH-002) | [BND-054](03-boundary-conditions-unsteady-motion.md#BND-054) |
| [MSH-002](05-meshing-parallel-io-infrastructure.md#MSH-002) | Distributed strand mesh | MSH | P1 | L | — |  |
| [NUM-023](02-numerical-methods.md#NUM-023) | ✅ Dual time stepping (BDF1 and BDF2) for time-accurate flow | NUM | P1 | L | — | [BND-045](03-boundary-conditions-unsteady-motion.md#BND-045), [PHY-044](01-physics-and-solver-types.md#PHY-044) |
| [OUT-069](06-outputs-postprocessing-workflows.md#OUT-069) | In-process C++ driver API | OUT | P1 | L | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070) | Python bindings | OUT | P1 | L | [OUT-069](06-outputs-postprocessing-workflows.md#OUT-069) | [MSH-051](05-meshing-parallel-io-infrastructure.md#MSH-051), [ADJ-034](04-adjoint-design-adaptation.md#ADJ-034), [BND-065](03-boundary-conditions-unsteady-motion.md#BND-065) |
| [PHY-019](01-physics-and-solver-types.md#PHY-019) | ODE equilibrium wall model (Berger–Aftosmis style) for cut cells | PHY | P1 | L | [PHY-018](01-physics-and-solver-types.md#PHY-018) |  |
| [PHY-033](01-physics-and-solver-types.md#PHY-033) | Menter SST k–ω (2003m, 1994m) | PHY | P1 | L | [PHY-023](01-physics-and-solver-types.md#PHY-023), [PHY-006](01-physics-and-solver-types.md#PHY-006), [PHY-004](01-physics-and-solver-types.md#PHY-004) |  |
| [ADJ-050](04-adjoint-design-adaptation.md#ADJ-050) | Fully linearised turbulence-model adjoint (no frozen turbulence) | ADJ | P1 | XL | [ADJ-049](04-adjoint-design-adaptation.md#ADJ-049) | [PHY-040](01-physics-and-solver-types.md#PHY-040) |
| [BND-055](03-boundary-conditions-unsteady-motion.md#BND-055) | Moving strand grids with dynamic overset connectivity | BND | P1 | XL | [NUM-023](02-numerical-methods.md#NUM-023), [BND-043](03-boundary-conditions-unsteady-motion.md#BND-043), [MSH-001](05-meshing-parallel-io-infrastructure.md#MSH-001) |  |

### P2: medium

| ID | Item | Area | Pri | Size | Depends on | Also covered by |
|---|---|---|---|---|---|---|
| [ADJ-008](04-adjoint-design-adaptation.md#ADJ-008) | Sensitivities for sensors, bounded selectors and ratio functionals | ADJ | P2 | S | [ADJ-003](04-adjoint-design-adaptation.md#ADJ-003) |  |
| [ADJ-017](04-adjoint-design-adaptation.md#ADJ-017) | Analytic 2D airfoil design variables | ADJ | P2 | S | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014) |  |
| [ADJ-025](04-adjoint-design-adaptation.md#ADJ-025) | Point-thickness and clearance constraints | ADJ | P2 | S | [ADJ-024](04-adjoint-design-adaptation.md#ADJ-024) |  |
| [ADJ-028](04-adjoint-design-adaptation.md#ADJ-028) | Composite objectives with sensor and state terms | ADJ | P2 | S | — |  |
| [ADJ-032](04-adjoint-design-adaptation.md#ADJ-032) | Heat-equation functionals and adjoint | ADJ | P2 | S | — |  |
| [ADJ-048](04-adjoint-design-adaptation.md#ADJ-048) | Adjoint restart files | ADJ | P2 | S | — |  |
| [ADJ-062](04-adjoint-design-adaptation.md#ADJ-062) | Adjoint field visualisation outputs | ADJ | P2 | S | — |  |
| [ADJ-064](04-adjoint-design-adaptation.md#ADJ-064) | Freestream and shape sensitivity in chex_adapt | ADJ | P2 | S | [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002) |  |
| [BND-007](03-boundary-conditions-unsteady-motion.md#BND-007) | ✅ Supersonic inlet with per-patch primitive state | BND | P2 | S | [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |  |
| [BND-019](03-boundary-conditions-unsteady-motion.md#BND-019) | Expression-defined and time-dependent boundary data | BND | P2 | S | [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002) |  |
| [BND-021](03-boundary-conditions-unsteady-motion.md#BND-021) | BC and frame ramping | BND | P2 | S | [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002) |  |
| [BND-025](03-boundary-conditions-unsteady-motion.md#BND-025) | Exhaust-to-inlet mass-flow coupling | BND | P2 | S | [BND-024](03-boundary-conditions-unsteady-motion.md#BND-024), [BND-023](03-boundary-conditions-unsteady-motion.md#BND-023) |  |
| [BND-026](03-boundary-conditions-unsteady-motion.md#BND-026) | ✅ Propulsion performance outputs | BND | P2 | S | [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002) | [OUT-050](06-outputs-postprocessing-workflows.md#OUT-050) |
| [BND-031](03-boundary-conditions-unsteady-motion.md#BND-031) | Thrust / power / drag-minus-thrust disk targets | BND | P2 | S | [BND-028](03-boundary-conditions-unsteady-motion.md#BND-028), [BND-026](03-boundary-conditions-unsteady-motion.md#BND-026) |  |
| [MSH-006](05-meshing-parallel-io-infrastructure.md#MSH-006) | Cut-cell mesh quality report | MSH | P2 | S | — |  |
| [MSH-034](05-meshing-parallel-io-infrastructure.md#MSH-034) | Configuration deprecation aliases and migration tool | MSH | P2 | S | — |  |
| [MSH-035](05-meshing-parallel-io-infrastructure.md#MSH-035) | Machine-readable config schema and generated reference docs | MSH | P2 | S | — |  |
| [MSH-036](05-meshing-parallel-io-infrastructure.md#MSH-036) | Structured --dump-config output and config embedded in outputs | MSH | P2 | S | [MSH-048](05-meshing-parallel-io-infrastructure.md#MSH-048) |  |
| [MSH-045](05-meshing-parallel-io-infrastructure.md#MSH-045) | Retire or bound the legacy single-file checkpoint | MSH | P2 | S | — |  |
| [MSH-049](05-meshing-parallel-io-infrastructure.md#MSH-049) | Docker images for users | MSH | P2 | S | [MSH-047](05-meshing-parallel-io-infrastructure.md#MSH-047) |  |
| [MSH-052](05-meshing-parallel-io-infrastructure.md#MSH-052) | External-dependency build switches (use system Kokkos, fmt, toml++) | MSH | P2 | S | — |  |
| [MSH-053](05-meshing-parallel-io-infrastructure.md#MSH-053) | Release process | MSH | P2 | S | [MSH-048](05-meshing-parallel-io-infrastructure.md#MSH-048) |  |
| [MSH-056](05-meshing-parallel-io-infrastructure.md#MSH-056) | ThreadSanitizer job | MSH | P2 | S | — |  |
| [MSH-057](05-meshing-parallel-io-infrastructure.md#MSH-057) | Windows, macOS and aarch64 CI | MSH | P2 | S | — |  |
| [MSH-058](05-meshing-parallel-io-infrastructure.md#MSH-058) | CI for external contributors (forks) | MSH | P2 | S | — |  |
| [MSH-059](05-meshing-parallel-io-infrastructure.md#MSH-059) | clang-format, clang-tidy, pre-commit and CodeQL | MSH | P2 | S | — |  |
| [MSH-065](05-meshing-parallel-io-infrastructure.md#MSH-065) | Hosted documentation site | MSH | P2 | S | — |  |
| [NUM-002](02-numerical-methods.md#NUM-002) | HLLE and HLLE+ fluxes and a hybrid HLLC/HLLE carbuncle cure | NUM | P2 | S | — |  |
| [NUM-004](02-numerical-methods.md#NUM-004) | SLAU and SLAU2 fluxes | NUM | P2 | S | [NUM-003](02-numerical-methods.md#NUM-003) |  |
| [NUM-005](02-numerical-methods.md#NUM-005) | Low-Mach Roe variants (L2Roe, LMRoe) and the Rieper low-Mach velocity correction | NUM | P2 | S | [NUM-001](02-numerical-methods.md#NUM-001) |  |
| [NUM-013](02-numerical-methods.md#NUM-013) | Nishikawa R3/R4/R5 limiters | NUM | P2 | S | [NUM-012](02-numerical-methods.md#NUM-012) |  |
| [NUM-016](02-numerical-methods.md#NUM-016) | Continuous order ramp (first-to-second-order blend) | NUM | P2 | S | — |  |
| [NUM-017](02-numerical-methods.md#NUM-017) | Hysteresis on non-physical reconstruction fallbacks | NUM | P2 | S | — |  |
| [NUM-029](02-numerical-methods.md#NUM-029) | Linear-convergence-aware and oscillation-aware CFL controller | NUM | P2 | S | — |  |
| [NUM-030](02-numerical-methods.md#NUM-030) | Newton–Krylov operator relaxation (blended first/second-order JVP) | NUM | P2 | S | [NUM-016](02-numerical-methods.md#NUM-016) |  |
| [NUM-032](02-numerical-methods.md#NUM-032) | BiCGStab and CG in the shared linear-algebra layer | NUM | P2 | S | — |  |
| [NUM-034](02-numerical-methods.md#NUM-034) | Nested inner-solver preconditioning | NUM | P2 | S | [NUM-037](02-numerical-methods.md#NUM-037) |  |
| [NUM-044](02-numerical-methods.md#NUM-044) | Implicit smoothing of prolongated corrections | NUM | P2 | S | — |  |
| [NUM-052](02-numerical-methods.md#NUM-052) | Internal reference scaling for numerical constants | NUM | P2 | S | — |  |
| [NUM-053](02-numerical-methods.md#NUM-053) | Kokkos-portable colouring utilities for Gauss–Seidel-type kernels | NUM | P2 | S | — |  |
| [OUT-006](06-outputs-postprocessing-workflows.md#OUT-006) | List available output fields | OUT | P2 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-009](06-outputs-postprocessing-workflows.md#OUT-009) | Multi-criteria stop, NaN guard and minimum cycles | OUT | P2 | S | [OUT-008](06-outputs-postprocessing-workflows.md#OUT-008) |  |
| [OUT-017](06-outputs-postprocessing-workflows.md#OUT-017) | Dimensional loads and units | OUT | P2 | S | [OUT-013](06-outputs-postprocessing-workflows.md#OUT-013) |  |
| [OUT-020](06-outputs-postprocessing-workflows.md#OUT-020) | Component groups | OUT | P2 | S | [OUT-014](06-outputs-postprocessing-workflows.md#OUT-014) |  |
| [OUT-024](06-outputs-postprocessing-workflows.md#OUT-024) | Control-volume momentum balance check | OUT | P2 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-027](06-outputs-postprocessing-workflows.md#OUT-027) | Reconstructed wall-state surface fields | OUT | P2 | S | — |  |
| [OUT-029](06-outputs-postprocessing-workflows.md#OUT-029) | Periodic surface and post-processing output | OUT | P2 | S | — |  |
| [OUT-031](06-outputs-postprocessing-workflows.md#OUT-031) | Volume output field selection | OUT | P2 | S | [OUT-030](06-outputs-postprocessing-workflows.md#OUT-030) | [MSH-039](05-meshing-parallel-io-infrastructure.md#MSH-039) |
| [OUT-036](06-outputs-postprocessing-workflows.md#OUT-036) | Volume integrals and extrema of expressions | OUT | P2 | S | [OUT-034](06-outputs-postprocessing-workflows.md#OUT-034), [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-039](06-outputs-postprocessing-workflows.md#OUT-039) | Probe sets from file | OUT | P2 | S | [OUT-037](06-outputs-postprocessing-workflows.md#OUT-037) |  |
| [OUT-043](06-outputs-postprocessing-workflows.md#OUT-043) | Windowed statistics | OUT | P2 | S | — |  |
| [OUT-044](06-outputs-postprocessing-workflows.md#OUT-044) | Iterative-convergence uncertainty | OUT | P2 | S | [OUT-043](06-outputs-postprocessing-workflows.md#OUT-043) |  |
| [OUT-052](06-outputs-postprocessing-workflows.md#OUT-052) | Heat-solver outputs | OUT | P2 | S | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001) |  |
| [OUT-056](06-outputs-postprocessing-workflows.md#OUT-056) | Derivative-enhanced polars | OUT | P2 | S | [OUT-055](06-outputs-postprocessing-workflows.md#OUT-055) |  |
| [OUT-058](06-outputs-postprocessing-workflows.md#OUT-058) | Parameter studies and sampling plans | OUT | P2 | S | [OUT-054](06-outputs-postprocessing-workflows.md#OUT-054) |  |
| [OUT-061](06-outputs-postprocessing-workflows.md#OUT-061) | Checkpoint metadata for continuation | OUT | P2 | S | — |  |
| [OUT-062](06-outputs-postprocessing-workflows.md#OUT-062) | History plotting and live monitor | OUT | P2 | S | [OUT-007](06-outputs-postprocessing-workflows.md#OUT-007) |  |
| [OUT-063](06-outputs-postprocessing-workflows.md#OUT-063) | Surface tool: multi-rank and VTKHDF input | OUT | P2 | S | — |  |
| [OUT-065](06-outputs-postprocessing-workflows.md#OUT-065) | Grid-convergence study tool | OUT | P2 | S | [OUT-054](06-outputs-postprocessing-workflows.md#OUT-054) |  |
| [OUT-068](06-outputs-postprocessing-workflows.md#OUT-068) | Python config utilities | OUT | P2 | S | — | [MSH-038](05-meshing-parallel-io-infrastructure.md#MSH-038) |
| [PHY-009](01-physics-and-solver-types.md#PHY-009) | Near-wall quadratic reconstruction (revive Berger–Aftosmis 2012 model) | PHY | P2 | S | [PHY-007](01-physics-and-solver-types.md#PHY-007) |  |
| [PHY-020](01-physics-and-solver-types.md#PHY-020) | Wall functions on strands (coarse first layer) | PHY | P2 | S | [PHY-018](01-physics-and-solver-types.md#PHY-018), [PHY-016](01-physics-and-solver-types.md#PHY-016) |  |
| [PHY-022](01-physics-and-solver-types.md#PHY-022) | Moving and rotating no-slip walls | PHY | P2 | S | [PHY-007](01-physics-and-solver-types.md#PHY-007) |  |
| [PHY-026](01-physics-and-solver-types.md#PHY-026) | SA ft2 trip term | PHY | P2 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-028](01-physics-and-solver-types.md#PHY-028) | SA compressibility correction (SA-comp) | PHY | P2 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-029](01-physics-and-solver-types.md#PHY-029) | SA rotation/curvature correction (SA-R and SA-RC) | PHY | P2 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-031](01-physics-and-solver-types.md#PHY-031) | SA roughness extension (Boeing / Aupoix–Spalart) | PHY | P2 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024), [PHY-004](01-physics-and-solver-types.md#PHY-004) |  |
| [PHY-032](01-physics-and-solver-types.md#PHY-032) | SA-BCM transition (Bas–Cakmakcioglu) | PHY | P2 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-034](01-physics-and-solver-types.md#PHY-034) | SST variants: vorticity / Kato–Launder production, sustaining terms, compressibility, DLL | PHY | P2 | S | [PHY-033](01-physics-and-solver-types.md#PHY-033) |  |
| [PHY-056](01-physics-and-solver-types.md#PHY-056) | Volume source-term framework (body force, gravity, user sources) | PHY | P2 | S | — | [BND-038](03-boundary-conditions-unsteady-motion.md#BND-038), [OUT-073](06-outputs-postprocessing-workflows.md#OUT-073) |
| [PHY-061](01-physics-and-solver-types.md#PHY-061) | Heat solver upgrades: variable conductivity, sources, Robin and flux BCs, per-patch conditions | PHY | P2 | S | — | [BND-064](03-boundary-conditions-unsteady-motion.md#BND-064) |
| [PHY-088](01-physics-and-solver-types.md#PHY-088) | Heat-transfer and hypersonic validation | PHY | P2 | S | [PHY-014](01-physics-and-solver-types.md#PHY-014), [PHY-037](01-physics-and-solver-types.md#PHY-037) |  |
| [ADJ-009](04-adjoint-design-adaptation.md#ADJ-009) | Robust handling of cut-topology events in linearisation | ADJ | P2 | M | [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002) |  |
| [ADJ-012](04-adjoint-design-adaptation.md#ADJ-012) | Tangent-linear (direct differentiation) mode | ADJ | P2 | M | [ADJ-003](04-adjoint-design-adaptation.md#ADJ-003) |  |
| [ADJ-021](04-adjoint-design-adaptation.md#ADJ-021) | Deformed-surface validity checks and intersection prevention | ADJ | P2 | M | [ADJ-016](04-adjoint-design-adaptation.md#ADJ-016) |  |
| [ADJ-022](04-adjoint-design-adaptation.md#ADJ-022) | Surface gradient (Sobolev) smoothing | ADJ | P2 | M | [ADJ-006](04-adjoint-design-adaptation.md#ADJ-006) | [PHY-083](01-physics-and-solver-types.md#PHY-083) |
| [ADJ-026](04-adjoint-design-adaptation.md#ADJ-026) | Inverse-design surface pressure objective | ADJ | P2 | M | — |  |
| [ADJ-038](04-adjoint-design-adaptation.md#ADJ-038) | Multipoint design | ADJ | P2 | M | [ADJ-033](04-adjoint-design-adaptation.md#ADJ-033) |  |
| [ADJ-046](04-adjoint-design-adaptation.md#ADJ-046) | Device-resident distributed adjoint preconditioning | ADJ | P2 | M | — |  |
| [ADJ-047](04-adjoint-design-adaptation.md#ADJ-047) | Adjoint robustness for transonic flows | ADJ | P2 | M | [ADJ-007](04-adjoint-design-adaptation.md#ADJ-007) |  |
| [ADJ-055](04-adjoint-design-adaptation.md#ADJ-055) | Mesh coarsening in adaptation | ADJ | P2 | M | — |  |
| [BND-010](03-boundary-conditions-unsteady-motion.md#BND-010) | Riemann boundary-condition family | BND | P2 | M | [BND-009](03-boundary-conditions-unsteady-motion.md#BND-009), [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005) |  |
| [BND-016](03-boundary-conditions-unsteady-motion.md#BND-016) | Domain-side sub-patches and arbitrary-plane boundary patches | BND | P2 | M | [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |  |
| [BND-018](03-boundary-conditions-unsteady-motion.md#BND-018) | Transpiration boundary condition for small-amplitude motion and deformation | BND | P2 | M | [NUM-023](02-numerical-methods.md#NUM-023), [BND-017](03-boundary-conditions-unsteady-motion.md#BND-017) |  |
| [BND-020](03-boundary-conditions-unsteady-motion.md#BND-020) | Inlet profiles from file | BND | P2 | M | [BND-005](03-boundary-conditions-unsteady-motion.md#BND-005), [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |  |
| [BND-030](03-boundary-conditions-unsteady-motion.md#BND-030) | Blade-element-momentum (BEM) coupled actuator disk | BND | P2 | M | [BND-029](03-boundary-conditions-unsteady-motion.md#BND-029) |  |
| [BND-039](03-boundary-conditions-unsteady-motion.md#BND-039) | Axisymmetric formulation | BND | P2 | M | — | [PHY-055](01-physics-and-solver-types.md#PHY-055) |
| [BND-041](03-boundary-conditions-unsteady-motion.md#BND-041) | Steady rotating reference frame | BND | P2 | M | [BND-043](03-boundary-conditions-unsteady-motion.md#BND-043), [BND-017](03-boundary-conditions-unsteady-motion.md#BND-017) | [PHY-058](01-physics-and-solver-types.md#PHY-058) |
| [BND-050](03-boundary-conditions-unsteady-motion.md#BND-050) | Gust modelling (field-velocity method) | BND | P2 | M | [NUM-023](02-numerical-methods.md#NUM-023), [BND-043](03-boundary-conditions-unsteady-motion.md#BND-043) | [PHY-060](01-physics-and-solver-types.md#PHY-060) |
| [BND-052](03-boundary-conditions-unsteady-motion.md#BND-052) | Two-degree-of-freedom aeroelastic typical section | BND | P2 | M | [BND-049](03-boundary-conditions-unsteady-motion.md#BND-049) |  |
| [MSH-007](05-meshing-parallel-io-infrastructure.md#MSH-007) | Proximity / gap refinement | MSH | P2 | M | — |  |
| [MSH-016](05-meshing-parallel-io-infrastructure.md#MSH-016) | CGNS export of cut-cell meshes and solutions | MSH | P2 | M | — |  |
| [MSH-021](05-meshing-parallel-io-infrastructure.md#MSH-021) | CGNS (and SU2-format) volume-mesh reader | MSH | P2 | M | — |  |
| [MSH-028](05-meshing-parallel-io-infrastructure.md#MSH-028) | Measured-cost load-balancing weights | MSH | P2 | M | — |  |
| [MSH-030](05-meshing-parallel-io-infrastructure.md#MSH-030) | AMD HIP and Intel SYCL backends | MSH | P2 | M | [MSH-055](05-meshing-parallel-io-infrastructure.md#MSH-055) |  |
| [MSH-033](05-meshing-parallel-io-infrastructure.md#MSH-033) | Single-shared-file parallel output (MPI-IO / parallel HDF5) | MSH | P2 | M | — |  |
| [MSH-044](05-meshing-parallel-io-infrastructure.md#MSH-044) | Backward-compatible readers for previous schema versions | MSH | P2 | M | [MSH-043](05-meshing-parallel-io-infrastructure.md#MSH-043) |  |
| [MSH-050](05-meshing-parallel-io-infrastructure.md#MSH-050) | Spack package and conda-forge recipe | MSH | P2 | M | [MSH-047](05-meshing-parallel-io-infrastructure.md#MSH-047), [MSH-048](05-meshing-parallel-io-infrastructure.md#MSH-048) |  |
| [MSH-066](05-meshing-parallel-io-infrastructure.md#MSH-066) | Tutorial gallery matching SU2 QuickStart and V&V cases | MSH | P2 | M | — | [OUT-076](06-outputs-postprocessing-workflows.md#OUT-076) |
| [NUM-003](02-numerical-methods.md#NUM-003) | AUSM+-up and AUSM+-up2 all-speed fluxes | NUM | P2 | M | — |  |
| [NUM-021](02-numerical-methods.md#NUM-021) | Symmetry and slip-wall mirror rows in the gradient fit | NUM | P2 | M | — |  |
| [NUM-033](02-numerical-methods.md#NUM-033) | Krylov subspace recycling (FGCRO-DR) across Newton steps and adjoint solves | NUM | P2 | M | — | [ADJ-044](04-adjoint-design-adaptation.md#ADJ-044) |
| [NUM-039](02-numerical-methods.md#NUM-039) | Device-side ILU factorisation and multi-seed RCM ordering | NUM | P2 | M | [NUM-037](02-numerical-methods.md#NUM-037) |  |
| [NUM-040](02-numerical-methods.md#NUM-040) | Mixed-precision preconditioner and matrix storage | NUM | P2 | M | [NUM-037](02-numerical-methods.md#NUM-037) | [MSH-071](05-meshing-parallel-io-infrastructure.md#MSH-071) |
| [NUM-051](02-numerical-methods.md#NUM-051) | SIMD packet kernels for HLLC and the new fluxes | NUM | P2 | M | — |  |
| [OUT-016](06-outputs-postprocessing-workflows.md#OUT-016) | Momentum and viscous force split framework | OUT | P2 | M | — |  |
| [OUT-038](06-outputs-postprocessing-workflows.md#OUT-038) | High-order probe interpolation | OUT | P2 | M | [OUT-037](06-outputs-postprocessing-workflows.md#OUT-037) |  |
| [OUT-041](06-outputs-postprocessing-workflows.md#OUT-041) | Analysis planes and flow-quality metrics | OUT | P2 | M | [OUT-035](06-outputs-postprocessing-workflows.md#OUT-035) |  |
| [OUT-045](06-outputs-postprocessing-workflows.md#OUT-045) | Time-averaged outputs for unsteady runs | OUT | P2 | M | [OUT-001](06-outputs-postprocessing-workflows.md#OUT-001), [OUT-043](06-outputs-postprocessing-workflows.md#OUT-043) | [BND-048](03-boundary-conditions-unsteady-motion.md#BND-048) |
| [OUT-046](06-outputs-postprocessing-workflows.md#OUT-046) | ✅ Near-field signature and equivalent area | OUT | P2 | M | [OUT-037](06-outputs-postprocessing-workflows.md#OUT-037), [OUT-038](06-outputs-postprocessing-workflows.md#OUT-038) | [BND-069](03-boundary-conditions-unsteady-motion.md#BND-069), [ADJ-027](04-adjoint-design-adaptation.md#ADJ-027) |
| [OUT-071](06-outputs-postprocessing-workflows.md#OUT-071) | Zero-copy array access (host and device) | OUT | P2 | M | [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070) |  |
| [OUT-072](06-outputs-postprocessing-workflows.md#OUT-072) | Per-cycle Python callbacks | OUT | P2 | M | [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070) |  |
| [PHY-046](01-physics-and-solver-types.md#PHY-046) | Low-dissipation flux blending for scale-resolving simulations | PHY | P2 | M | [PHY-045](01-physics-and-solver-types.md#PHY-045) |  |
| [PHY-050](01-physics-and-solver-types.md#PHY-050) | Thermally perfect gas (cp(T) polynomials / NASA 7-coefficient) | PHY | P2 | M | [PHY-049](01-physics-and-solver-types.md#PHY-049) |  |
| [PHY-051](01-physics-and-solver-types.md#PHY-051) | Equilibrium air (tabulated / curve fits) | PHY | P2 | M | [PHY-049](01-physics-and-solver-types.md#PHY-049) |  |
| [PHY-066](01-physics-and-solver-types.md#PHY-066) | Generic scalar transport solver (passive scalars, species) | PHY | P2 | M | [PHY-023](01-physics-and-solver-types.md#PHY-023), [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |
| [ADJ-054](04-adjoint-design-adaptation.md#ADJ-054) | Anisotropic output-based adaptation | ADJ | P2 | L | — |  |
| [BND-053](03-boundary-conditions-unsteady-motion.md#BND-053) | Six-degree-of-freedom rigid-body dynamics | BND | P2 | L | [BND-055](03-boundary-conditions-unsteady-motion.md#BND-055), [BND-052](03-boundary-conditions-unsteady-motion.md#BND-052) |  |
| [BND-057](03-boundary-conditions-unsteady-motion.md#BND-057) | Time-dependent mesh adaptation for unsteady flows | BND | P2 | L | [NUM-023](02-numerical-methods.md#NUM-023) |  |
| [BND-062](03-boundary-conditions-unsteady-motion.md#BND-062) | Generic multizone coupling framework | BND | P2 | L | — |  |
| [MSH-003](05-meshing-parallel-io-infrastructure.md#MSH-003) | Distributed anisotropic (directional) refinement | MSH | P2 | L | — |  |
| [MSH-005](05-meshing-parallel-io-infrastructure.md#MSH-005) | Periodic connectivity for the octree | MSH | P2 | L | — | [BND-013](03-boundary-conditions-unsteady-motion.md#BND-013) |
| [MSH-022](05-meshing-parallel-io-infrastructure.md#MSH-022) | Unstructured near-body FV block | MSH | P2 | L | [MSH-021](05-meshing-parallel-io-infrastructure.md#MSH-021) |  |
| [NUM-006](02-numerical-methods.md#NUM-006) | Low-Mach preconditioning (Roe–Turkel and Weiss–Smith time-derivative preconditioning) | NUM | P2 | L | [NUM-001](02-numerical-methods.md#NUM-001) | [PHY-073](01-physics-and-solver-types.md#PHY-073) |
| [NUM-024](02-numerical-methods.md#NUM-024) | Explicit time-accurate Runge–Kutta with small-cut-cell stabilisation | NUM | P2 | L | — | [BND-046](03-boundary-conditions-unsteady-motion.md#BND-046), [BND-047](03-boundary-conditions-unsteady-motion.md#BND-047) |
| [OUT-025](06-outputs-postprocessing-workflows.md#OUT-025) | Far-field drag decomposition | OUT | P2 | L | [OUT-024](06-outputs-postprocessing-workflows.md#OUT-024), [OUT-030](06-outputs-postprocessing-workflows.md#OUT-030) |  |
| [PHY-043](01-physics-and-solver-types.md#PHY-043) | Langtry–Menter γ–Re_θ transition model (LM) | PHY | P2 | L | [PHY-024](01-physics-and-solver-types.md#PHY-024), [PHY-033](01-physics-and-solver-types.md#PHY-033) |  |
| [PHY-045](01-physics-and-solver-types.md#PHY-045) | Hybrid RANS/LES: SA-DES, SA-DDES, SA-IDDES/EDDES/ZDES | PHY | P2 | L | [NUM-023](02-numerical-methods.md#NUM-023), [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-062](01-physics-and-solver-types.md#PHY-062) | Solid-region (body interior) meshing for conduction | PHY | P2 | L | — |  |
| [PHY-063](01-physics-and-solver-types.md#PHY-063) | Conjugate heat transfer (fluid–solid coupling) | PHY | P2 | L | [PHY-061](01-physics-and-solver-types.md#PHY-061), [PHY-007](01-physics-and-solver-types.md#PHY-007), [PHY-062](01-physics-and-solver-types.md#PHY-062) | [BND-063](03-boundary-conditions-unsteady-motion.md#BND-063) |
| [PHY-077](01-physics-and-solver-types.md#PHY-077) | Static aeroelasticity by re-cutting (modal / beam structural model) | PHY | P2 | L | [PHY-014](01-physics-and-solver-types.md#PHY-014) |  |
| [ADJ-020](04-adjoint-design-adaptation.md#ADJ-020) | CAD-based parameterisation interface | ADJ | P2 | XL | [ADJ-014](04-adjoint-design-adaptation.md#ADJ-014), [ADJ-018](04-adjoint-design-adaptation.md#ADJ-018) |  |
| [ADJ-051](04-adjoint-design-adaptation.md#ADJ-051) | Strand and overset adjoint | ADJ | P2 | XL | [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002) |  |
| [MSH-010](05-meshing-parallel-io-infrastructure.md#MSH-010) | Moving-geometry re-cut on a fixed or adapting octree | MSH | P2 | XL | [MSH-001](05-meshing-parallel-io-infrastructure.md#MSH-001) | [BND-056](03-boundary-conditions-unsteady-motion.md#BND-056), [PHY-080](01-physics-and-solver-types.md#PHY-080) |
| [MSH-020](05-meshing-parallel-io-infrastructure.md#MSH-020) | Import of external body-fitted near-body grids (CGNS/SU2) for overset | MSH | P2 | XL | [MSH-001](05-meshing-parallel-io-infrastructure.md#MSH-001), [MSH-022](05-meshing-parallel-io-infrastructure.md#MSH-022) |  |
| [PHY-070](01-physics-and-solver-types.md#PHY-070) | Thermochemical nonequilibrium (NEMO: multi-species, two-temperature) | PHY | P2 | XL | [PHY-049](01-physics-and-solver-types.md#PHY-049), [PHY-066](01-physics-and-solver-types.md#PHY-066), [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |

### P3: low or nice-to-have

| ID | Item | Area | Pri | Size | Depends on | Also covered by |
|---|---|---|---|---|---|---|
| [ADJ-010](04-adjoint-design-adaptation.md#ADJ-010) | Analytic free-stream sensitivities | ADJ | P3 | S | — |  |
| [ADJ-013](04-adjoint-design-adaptation.md#ADJ-013) | Iteration-error correction of functionals | ADJ | P3 | S | — |  |
| [ADJ-023](04-adjoint-design-adaptation.md#ADJ-023) | Sharp-edge sensitivity treatment | ADJ | P3 | S | [ADJ-006](04-adjoint-design-adaptation.md#ADJ-006) |  |
| [ADJ-030](04-adjoint-design-adaptation.md#ADJ-030) | Constraint aggregation functionals | ADJ | P3 | S | [ADJ-026](04-adjoint-design-adaptation.md#ADJ-026) |  |
| [ADJ-045](04-adjoint-design-adaptation.md#ADJ-045) | Quasi-Newton acceleration of the dual fixed-point iteration | ADJ | P3 | S | — |  |
| [ADJ-056](04-adjoint-design-adaptation.md#ADJ-056) | Feature-based metric criterion for comparison | ADJ | P3 | S | — |  |
| [ADJ-059](04-adjoint-design-adaptation.md#ADJ-059) | Device-resident marking | ADJ | P3 | S | — |  |
| [ADJ-060](04-adjoint-design-adaptation.md#ADJ-060) | Heat-solver adaptation | ADJ | P3 | S | [ADJ-032](04-adjoint-design-adaptation.md#ADJ-032) |  |
| [BND-004](03-boundary-conditions-unsteady-motion.md#BND-004) | 2D far-field point-vortex correction | BND | P3 | S | [BND-003](03-boundary-conditions-unsteady-motion.md#BND-003) |  |
| [BND-008](03-boundary-conditions-unsteady-motion.md#BND-008) | ✅ Supersonic outlet alias and outlet validation | BND | P3 | S | — |  |
| [BND-012](03-boundary-conditions-unsteady-motion.md#BND-012) | Radial-equilibrium outlet | BND | P3 | S | [BND-011](03-boundary-conditions-unsteady-motion.md#BND-011) |  |
| [BND-022](03-boundary-conditions-unsteady-motion.md#BND-022) | Region-based initial conditions | BND | P3 | S | — |  |
| [BND-027](03-boundary-conditions-unsteady-motion.md#BND-027) | Fan-face distortion metrics | BND | P3 | S | [BND-026](03-boundary-conditions-unsteady-motion.md#BND-026) | [OUT-042](06-outputs-postprocessing-workflows.md#OUT-042) |
| [BND-040](03-boundary-conditions-unsteady-motion.md#BND-040) | Vorticity confinement | BND | P3 | S | [PHY-056](01-physics-and-solver-types.md#PHY-056) | [PHY-059](01-physics-and-solver-types.md#PHY-059) |
| [BND-042](03-boundary-conditions-unsteady-motion.md#BND-042) | Steady translating frame | BND | P3 | S | [BND-043](03-boundary-conditions-unsteady-motion.md#BND-043) |  |
| [BND-058](03-boundary-conditions-unsteady-motion.md#BND-058) | Prescribed motion from file or callback | BND | P3 | S | [BND-049](03-boundary-conditions-unsteady-motion.md#BND-049) |  |
| [BND-060](03-boundary-conditions-unsteady-motion.md#BND-060) | Turbomachinery performance output | BND | P3 | S | [BND-002](03-boundary-conditions-unsteady-motion.md#BND-002) |  |
| [BND-068](03-boundary-conditions-unsteady-motion.md#BND-068) | Coupled-wall option exposure and strand-side BC parity | BND | P3 | S | [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |  |
| [BND-070](03-boundary-conditions-unsteady-motion.md#BND-070) | User-extensible boundary-condition hook | BND | P3 | S | [BND-019](03-boundary-conditions-unsteady-motion.md#BND-019) |  |
| [MSH-008](05-meshing-parallel-io-infrastructure.md#MSH-008) | Refinement regions beyond boxes; sizing-field input | MSH | P3 | S | — |  |
| [MSH-009](05-meshing-parallel-io-infrastructure.md#MSH-009) | Error-prioritised and symmetry-preserving budget clamping | MSH | P3 | S | — |  |
| [MSH-013](05-meshing-parallel-io-infrastructure.md#MSH-013) | Human-readable patch and component names | MSH | P3 | S | — |  |
| [MSH-015](05-meshing-parallel-io-infrastructure.md#MSH-015) | Native readers for more surface formats and compressed inputs | MSH | P3 | S | — |  |
| [MSH-018](05-meshing-parallel-io-infrastructure.md#MSH-018) | Tecplot volume and surface output | MSH | P3 | S | — |  |
| [MSH-029](05-meshing-parallel-io-infrastructure.md#MSH-029) | Partition quality report | MSH | P3 | S | — |  |
| [MSH-031](05-meshing-parallel-io-infrastructure.md#MSH-031) | Kokkos-Tools / NVTX profiling regions | MSH | P3 | S | — |  |
| [MSH-032](05-meshing-parallel-io-infrastructure.md#MSH-032) | Hybrid MPI+threads placement guidance and checks | MSH | P3 | S | — |  |
| [MSH-037](05-meshing-parallel-io-infrastructure.md#MSH-037) | Dry-run / estimate mode | MSH | P3 | S | — |  |
| [MSH-040](05-meshing-parallel-io-infrastructure.md#MSH-040) | Multiblock / collection files (.vtm, .pvd) | MSH | P3 | S | — |  |
| [MSH-041](05-meshing-parallel-io-infrastructure.md#MSH-041) | Multi-rank strand and coarse-level outputs | MSH | P3 | S | [MSH-002](05-meshing-parallel-io-infrastructure.md#MSH-002) |  |
| [MSH-046](05-meshing-parallel-io-infrastructure.md#MSH-046) | Restart portability across precision | MSH | P3 | S | [MSH-043](05-meshing-parallel-io-infrastructure.md#MSH-043) |  |
| [MSH-060](05-meshing-parallel-io-infrastructure.md#MSH-060) | Code coverage reporting | MSH | P3 | S | — |  |
| [MSH-063](05-meshing-parallel-io-infrastructure.md#MSH-063) | Large-rank-count MPI test tier | MSH | P3 | S | — |  |
| [MSH-067](05-meshing-parallel-io-infrastructure.md#MSH-067) | "Coming from SU2 / Cart3D" guide | MSH | P3 | S | — |  |
| [MSH-068](05-meshing-parallel-io-infrastructure.md#MSH-068) | Atomic and rotating history CSVs | MSH | P3 | S | — |  |
| [MSH-069](05-meshing-parallel-io-infrastructure.md#MSH-069) | Mesh-only digest and summary in machine-readable form | MSH | P3 | S | — |  |
| [NUM-007](02-numerical-methods.md#NUM-007) | Steger–Warming and modified Steger–Warming flux-vector splitting | NUM | P3 | S | — |  |
| [NUM-011](02-numerical-methods.md#NUM-011) | Diagonal-dominance controls for the compact Jacobian | NUM | P3 | S | [NUM-010](02-numerical-methods.md#NUM-010) |  |
| [NUM-014](02-numerical-methods.md#NUM-014) | Edge-based van Albada limiter (no point limiter pass) | NUM | P3 | S | — |  |
| [NUM-015](02-numerical-methods.md#NUM-015) | U-MUSCL kappa reconstruction on regular faces | NUM | P3 | S | — |  |
| [NUM-018](02-numerical-methods.md#NUM-018) | Statistical outlier mitigation | NUM | P3 | S | [NUM-017](02-numerical-methods.md#NUM-017) |  |
| [NUM-019](02-numerical-methods.md#NUM-019) | Least-squares weighting options | NUM | P3 | S | — |  |
| [NUM-020](02-numerical-methods.md#NUM-020) | Green–Gauss gradient option (with cut-cell correction) | NUM | P3 | S | — |  |
| [NUM-022](02-numerical-methods.md#NUM-022) | Geometric limiter modifiers (sharp-edge and wall-distance factors) | NUM | P3 | S | — |  |
| [NUM-031](02-numerical-methods.md#NUM-031) | Approximate-Newton startup with the assembled preconditioner | NUM | P3 | S | [NUM-037](02-numerical-methods.md#NUM-037) |  |
| [NUM-035](02-numerical-methods.md#NUM-035) | Stationary smoother mode for linear solves | NUM | P3 | S | [NUM-038](02-numerical-methods.md#NUM-038) |  |
| [NUM-045](02-numerical-methods.md#NUM-045) | Multigrid smoothing early exit and per-level Courant scaling | NUM | P3 | S | — |  |
| [NUM-046](02-numerical-methods.md#NUM-046) | Full-multigrid promotion on convergence or stagnation | NUM | P3 | S | — |  |
| [NUM-048](02-numerical-methods.md#NUM-048) | Adaptive restriction and prolongation damping (fallback only) | NUM | P3 | S | — |  |
| [OUT-012](06-outputs-postprocessing-workflows.md#OUT-012) | End-of-run convergence summary | OUT | P3 | S | [OUT-008](06-outputs-postprocessing-workflows.md#OUT-008) |  |
| [OUT-032](06-outputs-postprocessing-workflows.md#OUT-032) | Residual and diagnostic fields in periodic volume files | OUT | P3 | S | [OUT-031](06-outputs-postprocessing-workflows.md#OUT-031) |  |
| [OUT-040](06-outputs-postprocessing-workflows.md#OUT-040) | Custom-output macros | OUT | P3 | S | [OUT-033](06-outputs-postprocessing-workflows.md#OUT-033) |  |
| [OUT-049](06-outputs-postprocessing-workflows.md#OUT-049) | Spectral analysis tool for probe histories | OUT | P3 | S | — |  |
| [OUT-051](06-outputs-postprocessing-workflows.md#OUT-051) | Rotor and propeller performance outputs | OUT | P3 | S | [OUT-014](06-outputs-postprocessing-workflows.md#OUT-014) |  |
| [OUT-053](06-outputs-postprocessing-workflows.md#OUT-053) | Buffet and separation sensors | OUT | P3 | S | — |  |
| [OUT-066](06-outputs-postprocessing-workflows.md#OUT-066) | Experimental-data comparison tool | OUT | P3 | S | [OUT-019](06-outputs-postprocessing-workflows.md#OUT-019) |  |
| [OUT-067](06-outputs-postprocessing-workflows.md#OUT-067) | HPC job templates | OUT | P3 | S | [OUT-054](06-outputs-postprocessing-workflows.md#OUT-054) |  |
| [PHY-027](01-physics-and-solver-types.md#PHY-027) | SA Edwards modification | PHY | P3 | S | [PHY-024](01-physics-and-solver-types.md#PHY-024) |  |
| [PHY-035](01-physics-and-solver-types.md#PHY-035) | SST rough-wall boundary conditions | PHY | P3 | S | [PHY-033](01-physics-and-solver-types.md#PHY-033) |  |
| [PHY-064](01-physics-and-solver-types.md#PHY-064) | Weakly coupled scalar heat equation in the fluid (passive temperature) | PHY | P3 | S | [PHY-066](01-physics-and-solver-types.md#PHY-066) |  |
| [PHY-075](01-physics-and-solver-types.md#PHY-075) | Buoyancy (Boussinesq / variable-density gravity) | PHY | P3 | S | [PHY-056](01-physics-and-solver-types.md#PHY-056) |  |
| [PHY-084](01-physics-and-solver-types.md#PHY-084) | Template solver / plug-in physics pattern | PHY | P3 | S | [PHY-001](01-physics-and-solver-types.md#PHY-001) |  |
| [ADJ-029](04-adjoint-design-adaptation.md#ADJ-029) | Custom objective expressions | ADJ | P3 | M | [ADJ-028](04-adjoint-design-adaptation.md#ADJ-028) |  |
| [ADJ-031](04-adjoint-design-adaptation.md#ADJ-031) | ✅ Internal-flow surface objectives | ADJ | P3 | M | — |  |
| [ADJ-039](04-adjoint-design-adaptation.md#ADJ-039) | Error-aware optimisation using corrected functionals | ADJ | P3 | M | [ADJ-036](04-adjoint-design-adaptation.md#ADJ-036) |  |
| [BND-015](03-boundary-conditions-unsteady-motion.md#BND-015) | Streamwise-periodic driven flow | BND | P3 | M | [PHY-056](01-physics-and-solver-types.md#PHY-056), [MSH-005](05-meshing-parallel-io-infrastructure.md#MSH-005) | [PHY-076](01-physics-and-solver-types.md#PHY-076) |
| [BND-035](03-boundary-conditions-unsteady-motion.md#BND-035) | Trim mode (fixed CL and CM) | BND | P3 | M | [BND-018](03-boundary-conditions-unsteady-motion.md#BND-018), [BND-033](03-boundary-conditions-unsteady-motion.md#BND-033) |  |
| [BND-067](03-boundary-conditions-unsteady-motion.md#BND-067) | Interface interpolation library (nearest, isoparametric, RBF, conservative) | BND | P3 | M | [BND-062](03-boundary-conditions-unsteady-motion.md#BND-062) | [MSH-027](05-meshing-parallel-io-infrastructure.md#MSH-027) |
| [MSH-012](05-meshing-parallel-io-infrastructure.md#MSH-012) | Wider cell keys (deeper trees on large domains) | MSH | P3 | M | — |  |
| [MSH-017](05-meshing-parallel-io-infrastructure.md#MSH-017) | OpenFOAM polyMesh export | MSH | P3 | M | — |  |
| [MSH-024](05-meshing-parallel-io-infrastructure.md#MSH-024) | Graph partitioner option for imported meshes | MSH | P3 | M | [MSH-021](05-meshing-parallel-io-infrastructure.md#MSH-021) |  |
| [MSH-061](05-meshing-parallel-io-infrastructure.md#MSH-061) | Fuzzing of file readers and the config parser | MSH | P3 | M | — |  |
| [MSH-062](05-meshing-parallel-io-infrastructure.md#MSH-062) | Performance regression tracking | MSH | P3 | M | [MSH-054](05-meshing-parallel-io-infrastructure.md#MSH-054) |  |
| [NUM-008](02-numerical-methods.md#NUM-008) | JST centred scheme family (scalar, matrix, KE) as a reference scheme | NUM | P3 | M | — |  |
| [NUM-009](02-numerical-methods.md#NUM-009) | Kinetic-energy- and entropy-preserving split fluxes | NUM | P3 | M | — |  |
| [NUM-027](02-numerical-methods.md#NUM-027) | Higher-order implicit time integration (ESDIRK, BDF variable step) | NUM | P3 | M | [NUM-023](02-numerical-methods.md#NUM-023) |  |
| [NUM-036](02-numerical-methods.md#NUM-036) | Communication-avoiding and pipelined GMRES | NUM | P3 | M | — |  |
| [NUM-041](02-numerical-methods.md#NUM-041) | Quantised (int8) off-diagonal block storage | NUM | P3 | M | [NUM-040](02-numerical-methods.md#NUM-040) |  |
| [NUM-043](02-numerical-methods.md#NUM-043) | Sparse direct solve for small problems and the coarsest multigrid level | NUM | P3 | M | — |  |
| [OUT-047](06-outputs-postprocessing-workflows.md#OUT-047) | Sonic-boom propagation export | OUT | P3 | M | [OUT-046](06-outputs-postprocessing-workflows.md#OUT-046) |  |
| [OUT-075](06-outputs-postprocessing-workflows.md#OUT-075) | ML data hooks and training-data export | OUT | P3 | M | [OUT-054](06-outputs-postprocessing-workflows.md#OUT-054), [OUT-031](06-outputs-postprocessing-workflows.md#OUT-031), [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070) |  |
| [PHY-036](01-physics-and-solver-types.md#PHY-036) | SST uncertainty quantification (eigenspace perturbation) | PHY | P3 | M | [PHY-033](01-physics-and-solver-types.md#PHY-033) |  |
| [PHY-047](01-physics-and-solver-types.md#PHY-047) | Stochastic backscatter model | PHY | P3 | M | [PHY-045](01-physics-and-solver-types.md#PHY-045) |  |
| [PHY-048](01-physics-and-solver-types.md#PHY-048) | LES subgrid-scale models (Smagorinsky, WALE, Vreman) and wall-modelled LES | PHY | P3 | M | [NUM-023](02-numerical-methods.md#NUM-023), [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |
| [PHY-052](01-physics-and-solver-types.md#PHY-052) | Cubic real-gas EOS: van der Waals and Peng–Robinson | PHY | P3 | M | [PHY-049](01-physics-and-solver-types.md#PHY-049) |  |
| [PHY-053](01-physics-and-solver-types.md#PHY-053) | CoolProp / external property libraries | PHY | P3 | M | [PHY-049](01-physics-and-solver-types.md#PHY-049) |  |
| [PHY-065](01-physics-and-solver-types.md#PHY-065) | P1 radiation model | PHY | P3 | M | [PHY-061](01-physics-and-solver-types.md#PHY-061), [PHY-006](01-physics-and-solver-types.md#PHY-006) |  |
| [PHY-067](01-physics-and-solver-types.md#PHY-067) | Multi-species mixture thermodynamics and transport (frozen) | PHY | P3 | M | [PHY-050](01-physics-and-solver-types.md#PHY-050), [PHY-066](01-physics-and-solver-types.md#PHY-066) |  |
| [PHY-071](01-physics-and-solver-types.md#PHY-071) | Catalytic and slip walls for nonequilibrium flow | PHY | P3 | M | [PHY-070](01-physics-and-solver-types.md#PHY-070) |  |
| [ADJ-053](04-adjoint-design-adaptation.md#ADJ-053) | Multiphysics coupled adjoint (conjugate heat transfer) | ADJ | P3 | L | [ADJ-032](04-adjoint-design-adaptation.md#ADJ-032) |  |
| [ADJ-058](04-adjoint-design-adaptation.md#ADJ-058) | Sensitivity error estimate | ADJ | P3 | L | [ADJ-002](04-adjoint-design-adaptation.md#ADJ-002), [ADJ-036](04-adjoint-design-adaptation.md#ADJ-036) |  |
| [BND-011](03-boundary-conditions-unsteady-motion.md#BND-011) | Giles non-reflecting boundary conditions | BND | P3 | L | [BND-016](03-boundary-conditions-unsteady-motion.md#BND-016), [BND-010](03-boundary-conditions-unsteady-motion.md#BND-010) |  |
| [BND-032](03-boundary-conditions-unsteady-motion.md#BND-032) | Double-surface actuator-disk jump boundary on a thin disk component | BND | P3 | L | [BND-001](03-boundary-conditions-unsteady-motion.md#BND-001) |  |
| [BND-059](03-boundary-conditions-unsteady-motion.md#BND-059) | Sliding-mesh interfaces (assessment) | BND | P3 | L | [BND-055](03-boundary-conditions-unsteady-motion.md#BND-055) |  |
| [BND-061](03-boundary-conditions-unsteady-motion.md#BND-061) | Mixing-plane interface | BND | P3 | L | [BND-011](03-boundary-conditions-unsteady-motion.md#BND-011), [BND-062](03-boundary-conditions-unsteady-motion.md#BND-062), [BND-041](03-boundary-conditions-unsteady-motion.md#BND-041) |  |
| [MSH-014](05-meshing-parallel-io-infrastructure.md#MSH-014) | CAD geometry input | MSH | P3 | L | — |  |
| [MSH-025](05-meshing-parallel-io-infrastructure.md#MSH-025) | Agglomeration multigrid for unstructured blocks | MSH | P3 | L | [MSH-022](05-meshing-parallel-io-infrastructure.md#MSH-022) |  |
| [MSH-042](05-meshing-parallel-io-infrastructure.md#MSH-042) | In-situ visualisation and staging (Catalyst 2 / ADIOS2) | MSH | P3 | L | — |  |
| [NUM-042](02-numerical-methods.md#NUM-042) | Line-implicit (linelet) preconditioning on the octree | NUM | P3 | L | [NUM-037](02-numerical-methods.md#NUM-037) |  |
| [NUM-047](02-numerical-methods.md#NUM-047) | Directional (semi-) and line agglomeration for anisotropic leaves | NUM | P3 | L | — |  |
| [OUT-074](06-outputs-postprocessing-workflows.md#OUT-074) | External coupling interface | OUT | P3 | L | [OUT-069](06-outputs-postprocessing-workflows.md#OUT-069) | [BND-066](03-boundary-conditions-unsteady-motion.md#BND-066), [PHY-078](01-physics-and-solver-types.md#PHY-078) |
| [PHY-021](01-physics-and-solver-types.md#PHY-021) | Non-equilibrium / pressure-gradient-sensitive wall models | PHY | P3 | L | [PHY-019](01-physics-and-solver-types.md#PHY-019) |  |
| [PHY-054](01-physics-and-solver-types.md#PHY-054) | Data-driven fluid model (MLP / LUT entropy-based EOS) | PHY | P3 | L | [PHY-049](01-physics-and-solver-types.md#PHY-049) |  |
| [PHY-068](01-physics-and-solver-types.md#PHY-068) | Finite-rate chemistry (Cantera-based reacting flow) | PHY | P3 | L | [PHY-067](01-physics-and-solver-types.md#PHY-067) |  |
| [PHY-069](01-physics-and-solver-types.md#PHY-069) | Flamelet-generated manifold (FGM) combustion | PHY | P3 | L | [PHY-066](01-physics-and-solver-types.md#PHY-066), [PHY-054](01-physics-and-solver-types.md#PHY-054) |  |
| [PHY-082](01-physics-and-solver-types.md#PHY-082) | Continuous adjoint solvers (not recommended) | PHY | P3 | L | — |  |
| [ADJ-052](04-adjoint-design-adaptation.md#ADJ-052) | Unsteady adjoint with checkpointing | ADJ | P3 | XL | — |  |
| [BND-014](03-boundary-conditions-unsteady-motion.md#BND-014) | Rotational periodic boundaries | BND | P3 | XL | [BND-055](03-boundary-conditions-unsteady-motion.md#BND-055), [MSH-005](05-meshing-parallel-io-infrastructure.md#MSH-005) |  |
| [BND-051](03-boundary-conditions-unsteady-motion.md#BND-051) | Harmonic balance for time-periodic flows | BND | P3 | XL | [BND-049](03-boundary-conditions-unsteady-motion.md#BND-049) | [NUM-026](02-numerical-methods.md#NUM-026) |
| [MSH-011](05-meshing-parallel-io-infrastructure.md#MSH-011) | Device-side exact clipping | MSH | P3 | XL | — |  |
| [MSH-023](05-meshing-parallel-io-infrastructure.md#MSH-023) | General unstructured mesh path (full solver on imported meshes) | MSH | P3 | XL | [MSH-025](05-meshing-parallel-io-infrastructure.md#MSH-025), [MSH-022](05-meshing-parallel-io-infrastructure.md#MSH-022) |  |
| [NUM-025](02-numerical-methods.md#NUM-025) | Time-accurate local time stepping by refinement level (subcycling) | NUM | P3 | XL | [NUM-024](02-numerical-methods.md#NUM-024) |  |
| [OUT-048](06-outputs-postprocessing-workflows.md#OUT-048) | FW-H acoustic analogy | OUT | P3 | XL | [OUT-028](06-outputs-postprocessing-workflows.md#OUT-028), [OUT-037](06-outputs-postprocessing-workflows.md#OUT-037) |  |
| [PHY-074](01-physics-and-solver-types.md#PHY-074) | Incompressible solver (density-based artificial compressibility, variable density) | PHY | P3 | XL | [PHY-006](01-physics-and-solver-types.md#PHY-006), [NUM-006](02-numerical-methods.md#NUM-006) |  |
| [PHY-079](01-physics-and-solver-types.md#PHY-079) | In-house finite-element structural solver (linear/nonlinear elasticity) | PHY | P3 | XL | [PHY-062](01-physics-and-solver-types.md#PHY-062) |  |
| [PHY-081](01-physics-and-solver-types.md#PHY-081) | FEM discontinuous-Galerkin solver (not recommended) | PHY | P3 | XL | — |  |

---

## 8. Overlaps between areas (merged items)

| Canonical | Also covered by | Rating | Note |
|---|---|---|---|
| [ADJ-001](04-adjoint-design-adaptation.md#ADJ-001) Finite-difference remesh gradient check driver | [OUT-057](06-outputs-postprocessing-workflows.md#OUT-057) Finite-difference verification script | P0/S |  |
| [BND-033](03-boundary-conditions-unsteady-motion.md#BND-033) Fixed-CL mode | [OUT-023](06-outputs-postprocessing-workflows.md#OUT-023) Target-lift (fixed-CL) mode | P0/S | Use exact dCL/dalpha from `adjoint.xsensit`. |
| [PHY-002](01-physics-and-solver-types.md#PHY-002) Non-dimensionalisation and reference-state system | [BND-037](03-boundary-conditions-unsteady-motion.md#BND-037) Free-stream specification by temperature, altitude and Reynolds number | P0/S |  |
| [PHY-004](01-physics-and-solver-types.md#PHY-004) Exact wall distance field | [MSH-004](05-meshing-parallel-io-infrastructure.md#MSH-004) Wall distance field for cut-cell and strand meshes | P0/M | BVH makes it exact; prerequisite for NS/RANS. |
| [ADJ-011](04-adjoint-design-adaptation.md#ADJ-011) Fixed-lift mode and its adjoint correction | [BND-034](03-boundary-conditions-unsteady-motion.md#BND-034) Fixed-CL objective corrections and derivative outputs | P1/M |  |
| [ADJ-049](04-adjoint-design-adaptation.md#ADJ-049) Viscous adjoint (laminar Navier–Stokes) | [PHY-015](01-physics-and-solver-types.md#PHY-015) Discrete adjoint of the laminar NS residual | P1/L |  |
| [ADJ-050](04-adjoint-design-adaptation.md#ADJ-050) Fully linearised turbulence-model adjoint (no frozen turbulence) | [PHY-040](01-physics-and-solver-types.md#PHY-040) Discrete adjoint of RANS (no frozen turbulence) | P1/XL | No frozen turbulence. |
| [BND-028](03-boundary-conditions-unsteady-motion.md#BND-028) Actuator disk as a volumetric source term | [PHY-057](01-physics-and-solver-types.md#PHY-057) Actuator disk as a volume source (with BEM loading) | P1/M | Exact disk/cell overlap volumes are cheap in Chex. |
| [MSH-001](05-meshing-parallel-io-infrastructure.md#MSH-001) Distributed overset connectivity | [BND-054](03-boundary-conditions-unsteady-motion.md#BND-054) Distributed and GPU overset connectivity | P1/L |  |
| [MSH-026](05-meshing-parallel-io-infrastructure.md#MSH-026) Restart onto a non-nested mesh (general solution transfer) | [OUT-060](06-outputs-postprocessing-workflows.md#OUT-060) Start from a solution on a different mesh; [ADJ-035](04-adjoint-design-adaptation.md#ADJ-035) Warm start across non-nested design meshes | P1/M |  |
| [NUM-001](02-numerical-methods.md#NUM-001) Roe flux with entropy fix and dissipation scaling | [PHY-072](01-physics-and-solver-types.md#PHY-072) Additional robust shock fluxes: AUSM+-up, SLAU, AUSMPW+, MSW, Roe with entropy fix | P1/S | PHY item bundles Roe/AUSM/SLAU; see also the NUM AUSM and SLAU items. |
| [NUM-023](02-numerical-methods.md#NUM-023) Dual time stepping (BDF1 and BDF2) for time-accurate flow | [BND-045](03-boundary-conditions-unsteady-motion.md#BND-045) Dual time stepping (BDF1/BDF2) with FAS and Newton inner iterations; [PHY-044](01-physics-and-solver-types.md#PHY-044) Physical-time (dual-time) integration — prerequisite for unsteady physics | P1/L | Implicit dual time first: unconditionally stable on slivers. |
| [OUT-002](06-outputs-postprocessing-workflows.md#OUT-002) Per-equation residual norms in history | [NUM-050](02-numerical-methods.md#NUM-050) Per-equation RMS and maximum residual with location | P1/S |  |
| [OUT-008](06-outputs-postprocessing-workflows.md#OUT-008) Cauchy convergence on coefficients | [NUM-049](02-numerical-methods.md#NUM-049) Cauchy convergence criteria on functionals | P1/S |  |
| [OUT-010](06-outputs-postprocessing-workflows.md#OUT-010) Graceful stop by signal or stop file in all programs | [MSH-070](05-meshing-parallel-io-infrastructure.md#MSH-070) Graceful signal handling and wall-clock-limit checkpoint; [OUT-011](06-outputs-postprocessing-workflows.md#OUT-011) Wall-clock budget with checkpoint | P1/S |  |
| [OUT-028](06-outputs-postprocessing-workflows.md#OUT-028) Wall surface CSV for the Cartesian solver | [MSH-019](05-meshing-parallel-io-infrastructure.md#MSH-019) Surface solution as Cart3D .triq and CSV | P1/S |  |
| [OUT-055](06-outputs-postprocessing-workflows.md#OUT-055) Polar and Mach sweep driver | [BND-036](03-boundary-conditions-unsteady-motion.md#BND-036) Mach / alpha / beta sweep (polar) driver with warm starts | P1/M | Cut-cell mesh is alpha-independent: warm-started sweeps are cheap. |
| [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070) Python bindings | [MSH-051](05-meshing-parallel-io-infrastructure.md#MSH-051) Python bindings for mesher and solver; [ADJ-034](04-adjoint-design-adaptation.md#ADJ-034) Python API bindings; [BND-065](03-boundary-conditions-unsteady-motion.md#BND-065) Python API for coupling and scripting | P1/L |  |
| [PHY-003](01-physics-and-solver-types.md#PHY-003) Automatic differentiation of point kernels (forward-mode dual numbers on device) | [ADJ-041](04-adjoint-design-adaptation.md#ADJ-041) Kernel-local forward AD for face and point Jacobians | P1/M | Replaces float FD face blocks; makes every new model adjoint-ready. |
| [ADJ-022](04-adjoint-design-adaptation.md#ADJ-022) Surface gradient (Sobolev) smoothing | [PHY-083](01-physics-and-solver-types.md#PHY-083) Poisson / gradient (Sobolev) smoothing solvers | P2/M |  |
| [BND-026](03-boundary-conditions-unsteady-motion.md#BND-026) Propulsion performance outputs | [OUT-050](06-outputs-postprocessing-workflows.md#OUT-050) Engine and actuator-disk performance outputs | P2/S |  |
| [BND-039](03-boundary-conditions-unsteady-motion.md#BND-039) Axisymmetric formulation | [PHY-055](01-physics-and-solver-types.md#PHY-055) Axisymmetric formulation (2D builds) | P2/M |  |
| [BND-041](03-boundary-conditions-unsteady-motion.md#BND-041) Steady rotating reference frame | [PHY-058](01-physics-and-solver-types.md#PHY-058) Steady rotating reference frame | P2/M |  |
| [BND-050](03-boundary-conditions-unsteady-motion.md#BND-050) Gust modelling (field-velocity method) | [PHY-060](01-physics-and-solver-types.md#PHY-060) Wind gust source / gust encounter | P2/M |  |
| [MSH-005](05-meshing-parallel-io-infrastructure.md#MSH-005) Periodic connectivity for the octree | [BND-013](03-boundary-conditions-unsteady-motion.md#BND-013) Translational periodic boundaries | P2/L |  |
| [MSH-010](05-meshing-parallel-io-infrastructure.md#MSH-010) Moving-geometry re-cut on a fixed or adapting octree | [BND-056](03-boundary-conditions-unsteady-motion.md#BND-056) Moving embedded boundaries by per-step re-cutting; [PHY-080](01-physics-and-solver-types.md#PHY-080) Dynamic FSI / moving bodies (re-cut per time step) | P2/XL | Research-grade; do frames and moving strands first. |
| [MSH-066](05-meshing-parallel-io-infrastructure.md#MSH-066) Tutorial gallery matching SU2 QuickStart and V&V cases | [OUT-076](06-outputs-postprocessing-workflows.md#OUT-076) Workflow tutorials | P2/M |  |
| [NUM-006](02-numerical-methods.md#NUM-006) Low-Mach preconditioning (Roe–Turkel and Weiss–Smith time-derivative preconditioning) | [PHY-073](01-physics-and-solver-types.md#PHY-073) Low-Mach preconditioning for the compressible solver | P2/L |  |
| [NUM-024](02-numerical-methods.md#NUM-024) Explicit time-accurate Runge–Kutta with small-cut-cell stabilisation | [BND-046](03-boundary-conditions-unsteady-motion.md#BND-046) Explicit global time stepping; [BND-047](03-boundary-conditions-unsteady-motion.md#BND-047) Small-cut-cell stability for explicit time-accurate integration (state redistribution) | P2/L | Needs state redistribution (SRD) for slivers. |
| [NUM-033](02-numerical-methods.md#NUM-033) Krylov subspace recycling (FGCRO-DR) across Newton steps and adjoint solves | [ADJ-044](04-adjoint-design-adaptation.md#ADJ-044) Multiple right-hand-side and recycled Krylov adjoint solves | P2/M |  |
| [NUM-040](02-numerical-methods.md#NUM-040) Mixed-precision preconditioner and matrix storage | [MSH-071](05-meshing-parallel-io-infrastructure.md#MSH-071) Mixed-precision storage option for large linear-algebra blocks (infrastructure only) | P2/M |  |
| [OUT-031](06-outputs-postprocessing-workflows.md#OUT-031) Volume output field selection | [MSH-039](05-meshing-parallel-io-infrastructure.md#MSH-039) Volume output field selection | P2/S |  |
| [OUT-045](06-outputs-postprocessing-workflows.md#OUT-045) Time-averaged outputs for unsteady runs | [BND-048](03-boundary-conditions-unsteady-motion.md#BND-048) Time-averaged statistics and unsteady load histories | P2/M |  |
| [OUT-046](06-outputs-postprocessing-workflows.md#OUT-046) Near-field signature and equivalent area | [BND-069](03-boundary-conditions-unsteady-motion.md#BND-069) Near-field signature extraction for sonic boom; [ADJ-027](04-adjoint-design-adaptation.md#ADJ-027) Reconstructed off-body pressure sensors and near-field signatures | P2/M |  |
| [OUT-068](06-outputs-postprocessing-workflows.md#OUT-068) Python config utilities | [MSH-038](05-meshing-parallel-io-infrastructure.md#MSH-038) Python config and run helpers | P2/S |  |
| [PHY-056](01-physics-and-solver-types.md#PHY-056) Volume source-term framework (body force, gravity, user sources) | [BND-038](03-boundary-conditions-unsteady-motion.md#BND-038) Body-force and gravity source terms; [OUT-073](06-outputs-postprocessing-workflows.md#OUT-073) User-defined source terms and field overrides | P2/S |  |
| [PHY-061](01-physics-and-solver-types.md#PHY-061) Heat solver upgrades: variable conductivity, sources, Robin and flux BCs, per-patch conditions | [BND-064](03-boundary-conditions-unsteady-motion.md#BND-064) Per-component thermal boundary conditions for the heat solver | P2/S |  |
| [PHY-063](01-physics-and-solver-types.md#PHY-063) Conjugate heat transfer (fluid–solid coupling) | [BND-063](03-boundary-conditions-unsteady-motion.md#BND-063) Conjugate heat transfer coupling | P2/L |  |
| [BND-015](03-boundary-conditions-unsteady-motion.md#BND-015) Streamwise-periodic driven flow | [PHY-076](01-physics-and-solver-types.md#PHY-076) Streamwise periodic flow | P3/M |  |
| [BND-027](03-boundary-conditions-unsteady-motion.md#BND-027) Fan-face distortion metrics | [OUT-042](06-outputs-postprocessing-workflows.md#OUT-042) Engine-face distortion descriptors | P3/S |  |
| [BND-040](03-boundary-conditions-unsteady-motion.md#BND-040) Vorticity confinement | [PHY-059](01-physics-and-solver-types.md#PHY-059) Vorticity confinement | P3/S |  |
| [BND-051](03-boundary-conditions-unsteady-motion.md#BND-051) Harmonic balance for time-periodic flows | [NUM-026](02-numerical-methods.md#NUM-026) Harmonic balance for time-periodic flows | P3/XL |  |
| [BND-067](03-boundary-conditions-unsteady-motion.md#BND-067) Interface interpolation library (nearest, isoparametric, RBF, conservative) | [MSH-027](05-meshing-parallel-io-infrastructure.md#MSH-027) Surface-to-surface interpolation for coupling (FSI, CHT, external codes) | P3/M |  |
| [OUT-074](06-outputs-postprocessing-workflows.md#OUT-074) External coupling interface | [BND-066](03-boundary-conditions-unsteady-motion.md#BND-066) Fluid–structure interaction coupling (preCICE / load–displacement transfer); [PHY-078](01-physics-and-solver-types.md#PHY-078) External structural-solver coupling (preCICE) instead of an in-house FEA | P3/L | preCICE adapter on top of the Python/C++ API. |

---

## 9. Caveats and things to check

- **The SU2 tree is not a stock release.** It contains develop-era features: FGCRO-DR, int8-quantised LU-SGS, GPU ILU built by coloured sweeps, multigrid early exit, adaptive multigrid damping, MG implicit lines and outlier mitigation. The audit cites them as they appear in this tree.
- **SU2 master has no mesh adaptation and no in-code FW-H.** `aeroacoustics.py` is only spectral post-processing. These items are therefore Chex-native designs, not ports.
- **Chex documentation drift.** `docs/dev/parallel-io/file-formats.md` and `docs/dev/build-and-ci.md` still describe multi-rank HDF5/VTKHDF output as refused and a CUDA HDF5 transpose bug as open; the code has moved on ([MSH-064](05-meshing-parallel-io-infrastructure.md#MSH-064)).
- **Known Chex tool bugs are logged:** `chex_cutplane.py` fails on interleaved cut and uncut cells and on non-convex sections, and `chex_surface.py` cannot read multi-rank `.pvtp` ([OUT-064](06-outputs-postprocessing-workflows.md#OUT-064), [OUT-063](06-outputs-postprocessing-workflows.md#OUT-063)).
- **Claims to check before starting an item:**
  - whether the HDF5 checkpoint holds enough to rebuild exact wall polygons without re-cutting (affects [OUT-059](06-outputs-postprocessing-workflows.md#OUT-059));
  - whether cut wall polygons keep their source-triangle index (affects coupling and surface sensitivity);
  - whether `chex_adapt`'s transfer already handles MPI redistribution;
  - whether the free stream can be changed at run time on the device (affects fixed-CL);
  - whether `chex_euler` writes adjoint checkpoints.
- **Literature citations are partly unchecked.** A few in the physics file (Berger–Aftosmis wall-model papers, SA-RC, Capizzano) were given from memory and should be checked against the sources. Every SU2 file and class path was checked in the tree.
- **Sizes are for one experienced developer and include tests and docs.** Items that touch the residual also carry hidden work: the compact-Jacobian branch, the SIMD packet, order 3–4 moment kernels, the streamed embedded residual, the adjoint operator, and strand-solver parity. [ADJ-042](04-adjoint-design-adaptation.md#ADJ-042) and [ADJ-043](04-adjoint-design-adaptation.md#ADJ-043) exist to keep that work honest.
