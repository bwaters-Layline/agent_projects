# SU2 vs Chex audit: outputs, monitoring, post-processing, workflows, scripting and API

> Part of the [SU2 → Chex gap audit](README.md). Area code **OUT**. Item IDs are stable references used by the master backlog.


Scope: history and screen output, convergence monitoring, force and moment coefficients, surface and volume output content, sectional loads, probes, custom outputs, averaging, polar and verification scripts, run management, restart and interpolation as user workflows, Python embedding and coupling, ML hooks, and the specialised outputs (near field, FW-H, engines, turbomachinery).

Out of scope, covered by other agents: file-format writers, restart file internals, build and CI, adjoint objective and design machinery, boundary conditions. Where a roadmap item here depends on one of those, the dependency is named.

Sources read. Chex: `README.md`, `docs/user/{postprocessing,programs,inputs-and-outputs,adaptation-workflow}.md`, `docs/user/configuration/{euler-output,output,adjoint,adapt,euler,euler-solvers,strand-flow,heat,file-format}.md`, `src/solvers/euler/Chex_EulerPostprocess.{H,cpp}`, `src/parser/Chex_Expression.H`, `app/*.cpp`, `tools/`, `scripts/`, `cases/`, `tests/python/`. SU2: `SU2_CFD/src/output/{COutput,CFlowOutput,CFlowCompOutput,CAdjFlowOutput,CTurboOutput}.cpp`, `SU2_CFD/include/output/tools/CWindowingTools.hpp`, `SU2_CFD/include/solvers/CFVMFlowSolverBase.inl`, `SU2_CFD/src/solvers/CEulerSolver.cpp`, `SU2_CFD/include/drivers/CDriverBase.hpp`, `SU2_CFD/src/python_wrapper_structure.cpp`, `SU2_PY/*`, `SU2_SOL/`, `TestCases/py_wrapper/`, `TestCases/user_defined_functions/`, `config_template.cfg`, `Docs/Aeroacoustics.md`.

---

## 1. Core differences

### 1.1 Overall picture

**SU2** builds its output around one registry. Every solver registers named history fields with `AddHistoryOutput(name, screen_name, format, group, description, HistoryFieldType)`, and every volume or surface field with `AddVolumeOutput`. The user picks fields or whole groups with `SCREEN_OUTPUT`, `HISTORY_OUTPUT` and `VOLUME_OUTPUT`, sets write frequencies per loop level (`*_WRT_FREQ_INNER/OUTER/TIME`, `OUTPUT_WRT_FREQ`), and lists the available fields with `SU2_CFD -d`. Everything else plugs into this registry:
- convergence tests: `CONV_FIELD` with residual thresholds, or a Cauchy test on coefficients;
- time averages (`TAVG_*`) and forward-mode derivatives (`D_*`);
- custom outputs (`CUSTOM_OUTPUTS`: Function, AreaAvg/Int, MassFlowAvg/Int, Probe, Macro, parsed by the `mel` expression library);
- the Python wrapper (`GetOutputValue(name)`);
- the Python framework (`historyMap.py`).

On top of that SU2 has a large Python layer:
- `SU2_PY` scripts: `compute_polar.py`, `finite_differences.py`, `parallel_computation.py`, `shape_optimization.py`, `fsi_computation.py`, `aeroacoustics.py`;
- an `SU2` package with config and state objects, run wrappers and multiprocessing evaluation;
- a SWIG `pysu2` module that embeds the solver: run iterations, read and write coordinates, solution, primitives and marker data through zero-copy matrix views, set custom boundary values and user-defined source terms.

**Chex** has a smaller, fixed but carefully engineered post-processing set inside `chex_euler` (`EulerPostprocess` in `src/solvers/euler/Chex_EulerPostprocess.cpp`, 271 lines):
- a history CSV (`cycle,residual,<loads>,<sensors>`);
- a loads CSV per geometry component (CD, CL, CY, Cx/Cy/Cz, CMx/CMy/CMz, optional hinge moment, optional box restriction);
- sectional line loads in slabs;
- running mean and standard deviation statistics;
- point and line pressure sensors.

All of these are integrated from the same discrete wall fluxes the residual uses. The final row is re-evaluated with the limiter live and replaces the solver's last row. Rows are flushed as they are written and keep numbering through restarts.

Configuration is TOML with `--set` overrides, `--dump-config` and `--help-config`, typo detection, and `[constants]` expressions. That makes scripted sweeps easy even without a Python framework.

`chex_adapt` adds per-cycle history, functionals, error estimates, corrected functionals with error bars, timings and peak memory, an `avg_window` mean for limit cycles, a stop file, and best-cycle checkpoints.

The adjoint gives free-stream sensitivities (`xsensit`: dJ/dM, dJ/dalpha, dJ/dbeta) and shape linearization.

Python tooling is standard-library CLI tools only: `chex_surface.py` (convert, Cp cut, diff), `chex_cutplane.py`, `chex_auto_inputs.py`, and case-specific study and plot scripts. Chex has no Python API, no embedding, and no in-situ coupling.

Structural constraints that shape the roadmap:
- Chex is **steady inviscid Euler only**. There is no time-accurate solver, no viscous terms and no flow-through BCs on bodies. So friction forces, heat-flux outputs (outside `chex_heat`), buffet sensors, time averaging, FW-H and engine performance all depend on physics owned by other agents.
- Chex runs on GPU through Kokkos. Every in-solver output must be a `Kokkos::parallel_reduce` over owned faces or regions, followed by an MPI reduction. SU2's OpenMP-plus-host model does not transfer directly.
- Chex cells are exact cut polyhedra on an octree. Axis-aligned planes coincide with cell faces, which makes exact flux-based plane integrals (mass flow, momentum, far-field drag) unusually cheap and exact. SU2 has no equivalent.

### 1.2 Output field system and monitoring

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Named output registry | Yes: `AddHistoryOutput` / `AddHistoryOutputPerSurface`, with groups, formats and field types (`COutput.hpp`) | No. Columns are hard-coded in `EulerPostprocess` | The root difference; most other gaps follow from it |
| User selection of screen fields | `SCREEN_OUTPUT=(...)` | No. `report_interval` prints a fixed line per solver | |
| User selection of history fields and groups | `HISTORY_OUTPUT=(ITER, RMS_RES, AERO_COEFF, ...)` | No. Fixed `cycle,residual,loads,sensors`, with loads on whenever the free stream moves | |
| Per-equation residuals (RMS, max) | `RMS_DENSITY`, `MAX_ENERGY`, `BGS_*`, `REL_*` | One scalar residual norm (integrated or volume-weighted) | Per-variable residuals exist only as volume fields at the final state |
| Linear-solver, CFL and timing fields | `LINSOL_ITER/RESIDUAL`, `MIN/MAX/AVG_CFL`, `WALL_TIME`, `NONPHYSICAL_POINTS` | Printed in solver trace lines (GMRES counts, rejected corrections); `chex_adapt` history has phase timings and peak bytes | Not in `chex_euler` history |
| Listing available fields | `SU2_CFD -d` (`PrintHistoryFields`, `PrintVolumeFields`) | `--help-config` lists settings but not output columns | |
| Write frequencies | Per loop level for screen and history; per-file `OUTPUT_WRT_FREQ` | History every cycle; volume `output.interval`; checkpoint `interval`; surface written only at the end | |
| Output precision | `OUTPUT_PRECISION`, `VOLUME_OUTPUT_PRECISION` | Fixed 17 significant digits in CSV; `single_precision` for VTK | Chex's fixed 17 digits is fine for verification |
| Cauchy convergence on coefficients | `CONV_FIELD=DRAG`, `CONV_CAUCHY_ELEMS`, `CONV_CAUCHY_EPS`, `CONV_STARTITER` | No. Residual relative or absolute tolerance only | |
| Multi-field convergence | All listed `CONV_FIELD`s must converge | No | |
| NaN detection and stop | `ConvergenceMonitoring` errors on NaN | Positivity checks, retries and unphysical stop with exit status 2 | Chex is arguably stricter, with explicit exit statuses |
| Graceful stop | SIGTERM handler (`signalHandler`), which saves and stops | `chex_adapt` stop file only | |
| Exit status semantics | Mostly 0 or error | Documented 0, 1, 2, 3 per program, including "ran out of cycles" = 2 | **Chex leads** |
| Run summary | `PrintConvergenceSummary`, `WRT_PERFORMANCE` | Profiler table (`CHEX_PROFILE`) and memory ledger | Comparable |
| Resolved-config record | Config echo on screen | `<program>.resolved.toml` written with `--output-dir`; `--dump-config` | **Chex leads** (reproducibility) |

### 1.3 Forces, moments and loads

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Pressure forces | `Pressure_Forces` (vertex-based, dual-area normals) | Exact cut-face wall flux, the same discrete flux as the residual (adjoint-consistent) | **Chex leads** in discrete consistency |
| Friction forces | `Friction_Forces` | N/A (inviscid) | Depends on NS |
| Momentum forces through flow-through surfaces | `Momentum_Forces` (inlets, outlets, engine and actuator-disk markers) | None | Depends on flow-through body BCs |
| Per-surface coefficients | `*_ON_SURFACE` per `MARKER_MONITORING` | Per geometry component (`component_<id>_*`) plus `all_` | Parity |
| Per-marker moment origin | `REF_ORIGIN_MOMENT_X/Y/Z` lists, matched to `MARKER_MONITORING` (`FindMonitoringIndex`) | One `moment_center` for all components | Gap |
| Hinge moment about an arbitrary axis | No (only x, y, z moments) | `moment_direction`, giving a `hinge` column | **Chex leads** |
| Box-restricted integration | No | `lower`/`upper` box on loads and functionals | **Chex leads** |
| L/D | `EFFICIENCY` | Only as an adjoint functional (`lift_over_drag`) | Small gap |
| Forces breakdown file | `WRT_FORCES_BREAKDOWN` (`WriteForcesBreakdown`): free stream, references, per-surface inviscid, viscous and momentum split | No | Gap |
| Sectional or span loads | `GEO_PLOT_STATIONS` in geometry tooling; no maintained in-solver span-load output | `[euler.line_loads]`: slabs along an axis with CD, CL, CM per slab (faces assigned by centroid, not clipped) | **Chex leads**, but slabs are not exact sections |
| Running statistics of loads | No for steady (only `TAVG` for unsteady) | `[euler.statistics]` mean and sample standard deviation from `start_cycle` | **Chex leads** for steady limit cycles |
| Fixed-CL mode | `FIXED_CL_MODE`, `TARGET_CL`, `DCL_DALPHA`, `UPDATE_AOA_ITER_LIMIT` (`CEulerSolver::SetFarfield_AoA`, `SetFixedCLScreenOutput`) | No | Gap. Chex's adjoint dCL/dalpha could drive it better |
| Free-stream sensitivities | Discrete adjoint `SENS_AOA`, `SENS_MACH`, `SENS_PRESS`, `SENS_TEMP` | `adjoint.xsensit`: dJ/dM, dJ/dalpha, dJ/dbeta per functional, plus CSV | Parity (both have it) |
| Dimensional output | `REF_DIMENSIONALIZATION`, SI/US units | Nondimensional only | Gap |
| Strand and overset loads | N/A | Printed CD/CL and `wall_csv` only; not in the `EulerPostprocess` framework | Internal gap |

### 1.4 Surface and volume content, probes, custom outputs

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Surface solution | `SURFACE_CSV` and `SURFACE_PARAVIEW` with coordinates, Cp, Cf, heat flux, y+, sensitivities | `wall_vtp`: pressure and Cp from the wall flux; density and velocity are owner-cell averages | Chex has no surface CSV for the Cartesian solver (strand has `wall_csv`) |
| Periodic surface files | Yes (`OUTPUT_WRT_FREQ`) | Final only | Gap |
| Derived volume fields | Mach, Cp, temperature, entropy, vorticity, Q-criterion, residuals, limiters, grid velocity, user groups | Primitives, residuals, adjoint, limiters, mesh fields. Docs: "no Cp field; compute in the viewer" | Gap |
| Custom history expressions | `CUSTOM_OUTPUTS` `Function{}` over other history fields | No, although `Chex_Expression` already compiles expressions with variables to postfix | Easy win |
| Surface integrals and averages of expressions | `AreaAvg`, `AreaInt`, `MassFlowAvg`, `MassFlowInt` over markers | No | |
| Probes | `Probe{expr}[x,y,z]`: nearest node (ADT when there are more than 10 probes), any expression | `[[euler.sensor]]` point and line **pressure only**: owner-region cell average with deterministic rank-independent tie-break; the line sensor is integrated and its samples are written | Chex leads on line signatures and adjoint-able sensors; SU2 leads on generality |
| Probe accuracy | Nearest node value | Cell average (piecewise constant) | Both first order; Chex could use its reconstruction |
| MARKER_ANALYZE | Mass flow; area- or mass-averaged p, T, p0, T0, Mach, density, enthalpy, normal velocity; uniformity; secondary strength; momentum distortion; pressure drop | No | Needs flow-through planes; Cartesian faces make planes cheap |
| Equivalent area (sonic boom) | `EQUIV_AREA` on `MARKER_NEARFIELD` (`SetNearfieldInverseDesign`) | Line sensors give the off-body p signature; no Ae(x) | Chex is close; adjoint on line sensor already exists (**leads** on adjoint-adaptive off-body signatures) |
| Volume expression integrals | No | No | Opportunity, e.g. spurious entropy |

### 1.5 Averaging, unsteady, specialised outputs

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Windowed time averages | `CWindowingTools`: SQUARE, HANN, HANN_SQUARE, BUMP; `TAVG_*`; windowed Cauchy (`MonitorTimeConvergence`) | No unsteady solver. `euler.statistics` (unweighted) and `adapt.avg_window` (unweighted, last N) | Windows are useful even for steady limit cycles |
| Time-averaged volume fields | `SetTimeAveragedFields` (means and RMS fluctuations) | N/A | Depends on unsteady |
| Aeroacoustics | `aeroacoustics.py` (Welch PSD, SPL, OASPL from probe histories); no FW-H in source despite the name | None | Depends on unsteady |
| Engine and actuator disk performance | `GetPower_Properties`: net or gross thrust, ram drag, power, pressure ratios, CT | None | Depends on BCs |
| Rotor performance | `THRUST`, `TORQUE`, `FIGURE_OF_MERIT` | None | Depends on rotating frame |
| Turbomachinery | `CTurboOutput`: blade and stage performance, spanwise sections | None | Out of Chex's domain for now |
| Heat outputs | `TOTAL_HEATFLUX`, `MAXIMUM_HEATFLUX` per surface | `chex_heat` prints net conductive flux and min, max, mean temperature; exits 0 even when not converged | Gap |
| Buffet sensor | `CNSSolver::Buffet_Monitoring` | N/A | Depends on NS |

### 1.6 Workflows, scripting and API

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Config override from the CLI | No (edit the file; the Python `Config` object does it) | `--set key=value` with TOML parsing; `--output-dir` | **Chex leads** for scripting |
| Polar or Mach sweeps | `compute_polar.py` and `polarSweepLib.py` (alpha, beta or Mach ramp, `polarCtrl.in`) | None (manual `--set` loops) | Gap; Chex could reuse the mesh through a checkpoint |
| Finite-difference verification | `finite_differences.py` (design variables) | None generic; adjoint tests in C++ | Gap |
| Run management | `parallel_computation.py` (partition, run, merge); `SU2.run.interface` (CFD, DEF, DOT, SOL); `mp_eval.py` | `tests/python/chex_run.py` is only a subprocess helper | Gap |
| Design of experiments | `SU2/util/lhc_unif.py` | None | Gap |
| Solution re-postprocessing | `SU2_SOL`: rebuilds output files from a restart | None. A checkpoint can only be restarted (re-solved) | Gap |
| Interpolating a solution onto a new mesh | No general tool | Inside `chex_adapt` only (the transfer phase); `leaves_in` re-solves an adapted mesh | Chex has the machinery but no user entry point |
| Restart continuity | `RESTART_ITER`, `WRT_RESTART_OVERWRITE`, meta file (AoA, dCL/dalpha) | Any rank count, async, crash-safe, fingerprint-checked, history numbering continues | **Chex leads** on robustness; lacks metadata (free stream, loads) |
| Python embedding | `pysu2` (SWIG): `Run`, `Preprocess`, `Output`, `GetOutputValue`, `Coordinates()`, `Solution()`, `Primitives()`, `MarkerSolution()`, `SetMarkerCustomDisplacement`, `UserDefinedSource()`, `SetFarFieldAoA` | None | Large gap |
| Coupling (FSI, CHT, preCICE) | `fsi_computation.py`, py_wrapper FSI and CHT test cases, external preCICE adapter | Strand and Cartesian overset coupling only (internal) | Gap |
| ML and data hooks | NumPy views through pysu2; MLPCpp (physics, other agent) | None | Gap |
| Grid-convergence study tooling | None | `chex_onera_m6_study.py` (apparent order), `chex_adaptation_plots.py`, MMS scripts; adapt `functional_error` bars | **Chex leads** |
| Adjoint error estimates in output | No | Corrected functional, error bound and `functional_error` per cycle | **Chex leads** |
| Surface tools | Few (`merge_solution.py`) | `chex_surface.py`: convert, retag, deform, Cp cut, diff; `chex_auto_inputs.py` | **Chex leads**. Caveats: cannot read multi-rank `.pvtp`; `chex_cutplane.py` fails on interleaved cut and uncut cells and on non-convex sections |

### 1.7 Where Chex leads (keep and build on)

1. **Consistent loads.** Every load, sensor and functional is integrated from the residual's own wall flux, so the adjoint differentiates exactly what is reported.
2. **Loads options SU2 lacks.** Hinge moments, box-restricted loads, line loads, running statistics and line-pressure signatures with adjoints.
3. **Adaptation output.** Per-cycle error estimates and corrected functionals with error bars, timing and memory per phase, a stop file, and a best-cycle checkpoint.
4. **Configuration UX.** `--set`, `--dump-config`, `--help-config`, typo suggestions, expressions with units, resolved-config record, and documented exit statuses.
5. **Restart robustness.** Any rank count, asynchronous, crash-safe, fingerprinted.
6. **Asynchronous output.** Periodic volume output overlaps the GPU solve.
7. **Python tooling.** Dependency-free tools with tests.

---

## 2. Roadmap items

Items are grouped by theme. Priority reflects value to Chex's current user base: steady inviscid external aero, adaptation, GPU and MPI.

### A. Output field system and monitoring

<a id="OUT-001"></a>

### OUT-001 · History field registry
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** Replace the hard-coded columns in `EulerPostprocess` with a registry of named scalar fields.
  - **Data structure:** `struct OutputField { std::string name; std::string group; std::string description; FieldKind kind /* Residual, Coefficient, Sensor, Diagnostic, Custom */; Format fmt; double value; bool per_cycle; }`, plus an `OutputRegistry` holding fields in order and a name-to-index map.
  - **Producers:** solvers and post-processors register fields once at setup (loads per component, residual norms, sensors, solver diagnostics) and set values each recorded cycle. Every producer computes on device and reduces over MPI before `set()`.
  - **Consumers:** the history CSV, screen, statistics, convergence tests, custom expressions, the future Python API (`get_output(name)`) and the manifest all read the registry.
  - **Compatibility:** keep the current column names (`all_CD`, `component_3_CMz`, `<sensor>_sample_0007`) as field names, so existing files and tests stay byte-identical by default. Groups: `RESIDUAL`, `LOADS`, `LOADS_COMPONENT`, `SENSORS`, `SOLVER`, `TIMING`, `CUSTOM`.
  - **Tests:** a golden-header test that the default history header is unchanged; a unit test of registration order, lookup and rejection of duplicate names.
- **SU2 reference:** `SU2_CFD/include/output/COutput.hpp` (`HistoryOutputField`, `AddHistoryOutput`, `AddHistoryOutputPerSurface`, `SetHistoryOutputValue`, `historyOutput_Map`, `historyOutputPerSurface_Map`); `SU2_CFD/src/output/COutput.cpp` (`PreprocessHistoryOutput`, `CheckHistoryOutput`).
- **Chex integration points:** `src/solvers/euler/Chex_EulerPostprocess.{H,cpp}` (refactor `record`/`finish`), a new `src/io/Chex_OutputRegistry.{H,cpp}` (or under `src/base`), `app/chex_euler.cpp`, `app/chex_adapt.cpp`, `app/chex_strand_euler.cpp`, and the solve session (`src/solvers/time/Chex_EulerSolveSession.cpp`) for diagnostics. Host-side only: values arrive already reduced. Keep the root-only file write and the "replace last row" logic of `write_row`.

<a id="OUT-002"></a>

### OUT-002 · Per-equation residual norms in history
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **Consolidated:** this is the canonical item for an overlap; also covered by [NUM-050](02-numerical-methods.md#NUM-050). Master-backlog rating **P1 / S**.
- **What to implement:** Add per-conserved-variable residual norms to the history at every recorded cycle.
  - **Fields:** `rms_density`, `rms_momentum_x/y/z`, `rms_energy` (log10 optional, as SU2 prints), `max_<var>`, and the global location of the max (`max_<var>_x/y/z`, or the region id).
  - **Norms:** both of Chex's existing norms: `integrated` (L2 of the flux balance) and `volume` (volume-weighted RMS). Provide both kinds per variable, named `res_int_<var>` and `res_vol_<var>`.
  - **Computation:** one `Kokkos::parallel_reduce` with a custom reducer over owned regions (sums of squares per variable plus a max-loc per variable), then `MPI_Allreduce` (SUM) and `MPI_MAXLOC`-style reductions with deterministic tie-breaking by global region key.
  - **Relative norms:** `rel_<var>`, the residual divided by the first cycle's value, matching SU2 `REL_*`.
  - **Tests:** the sum of squared per-variable integrated norms equals the existing scalar norm squared; max location is invariant over rank counts (reuse the `Chex_EulerRestartRanksTest` pattern).
- **SU2 reference:** `SU2_CFD/src/output/CFlowCompOutput.cpp` (`RMS_DENSITY`, `MAX_DENSITY`, `REL_*` via `COutput::SetCommonHistoryFields` and `PostprocessHistoryFields`); `CSolver::SetResidual_RMS`, `AddRes_Max` (location tracking).
- **Chex integration points:** the residual-norm code in `src/solvers/time/Chex_EulerSolveSession.cpp` / `Chex_EulerPseudoTime.cpp` / multigrid. Must not add a host sync per stage, only per recorded cycle. Under multigrid, report fine-level norms only.

<a id="OUT-003"></a>

### OUT-003 · Solver diagnostics in history
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:** Register diagnostic fields, each a scalar per cycle:
  - `cfl` (current Courant number, including during an implicit ramp), `cfl_min/max/avg` if local CFL varies;
  - `linear_iterations` and `linear_residual` (stage GMRES, Newton GMRES, hypre);
  - `newton_step_length` (line search);
  - `rejected_corrections` (multigrid unphysical-correction guard), `positivity_retries`;
  - `limiter_active_fraction` (share of regions with limiter < 1), `lp_regions`;
  - `wall_time` (cumulative) and `cycle_time`;
  - `device_memory_bytes`.

  These are currently scattered in trace lines (`trace`, `report_interval`). Putting them in the history gives post-hoc diagnosis of stalled runs. Tests: fields present and finite in the NACA0012 explicit case; `rejected_corrections` matches the printed count.
- **SU2 reference:** `COutput::SetCommonHistoryFields` (`WALL_TIME`, `TIME_ITER`); `CFlowOutput` (`LINSOL_ITER`, `LINSOL_RESIDUAL`, `MIN_CFL`, `MAX_CFL`, `AVG_CFL`, `NONPHYSICAL_POINTS`, `MIN_DELTA_TIME`).
- **Chex integration points:** `src/solvers/time/*` (Newton, implicit step, pseudo-time), `src/solvers/multigrid/*`, `src/base/memory/Chex_MemoryLedger.cpp`. Counts already exist; they need to be surfaced through the session.

<a id="OUT-004"></a>

### OUT-004 · Configurable screen output
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:** Add an `[output.screen]` table:
  - `fields = ["cycle", "res_int_density", "all_CL", "all_CD", "cfl", "wall_time"]` (names or groups);
  - `interval` (replaces and unifies `euler.pseudo_time.report_interval`, `euler.multigrid.report_interval` and the Newton `trace=1` line; keep the old keys as aliases);
  - `format` (`table` with a header every N lines, or `compact`).

  Print a fixed-width table from rank 0 with per-field format (scientific or fixed, width) from the registry. The default reproduces today's line, so logs and tests that parse it are unchanged. Tests: the CLI output contains the requested columns; aliases still work.
- **SU2 reference:** `COutput::SetScreenHeader`, `SetScreenOutput`, `WriteScreenHeader`, `WriteScreenOutput`; `config_template.cfg` `SCREEN_OUTPUT`, `SCREEN_WRT_FREQ_INNER`.
- **Chex integration points:** the report printing in `src/solvers/time/*` and multigrid; `app/chex_euler.cpp`; `Chex_EulerConfig.cpp` for keys; `docs/user/configuration/euler-output.md`.

<a id="OUT-005"></a>

### OUT-005 · Configurable history file
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:**
  - **Field selection:** `euler.output.history_fields = [...]` (names or groups; default = today's set).
  - **Interval:** `euler.output.history_interval` (default 1; the final row is always written).
  - **Append on restart:** `euler.output.history_append = true`. On restart from a checkpoint, truncate rows with `cycle > checkpoint cycle` and append, instead of overwriting the file. Validate that the header matches; otherwise rename the old file to `.bak`.
  - **Format:** `history_format = "csv" | "tecplot"`, as SU2's `TABULAR_FORMAT`.

  Tests: restart twice and check the history is continuous with no duplicate cycles; check interval decimation.
- **SU2 reference:** `COutput::SetHistoryFileHeader`, `SetHistoryFileOutput`, `PrepareHistoryFile`, `WriteHistoryFileOutput`; `HISTORY_WRT_FREQ_*`, `RESTART_ITER`, `TABULAR_FORMAT`.
- **Chex integration points:** the `output()` and `write_row()` helpers in `Chex_EulerPostprocess.cpp`; `src/io/Chex_FlowCheckpoint.cpp` (cycle number at restart).

<a id="OUT-006"></a>

### OUT-006 · List available output fields
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:** `chex_euler case.toml --list-outputs` reads the case, resolves components (which needs the geometry tags, so read the geometry but not the mesh where possible), registers fields without solving, and prints name, group, kind and description for history and volume fields. This mirrors SU2's `-d`. Integrate it with `--help-config` docs. Test: listing includes `component_<id>_CL` for a tagged geometry.
- **SU2 reference:** `COutput::PrintHistoryFields`, `PrintVolumeFields`; `SU2_CFD -d` (`SU2_CFD.cpp` dry run).
- **Chex integration points:** `src/parser/Chex_CommandLine.cpp`, `src/driver/Chex_Application.cpp`, `app/chex_euler.cpp`.

<a id="OUT-007"></a>

### OUT-007 · Machine-readable output manifest
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:** Next to each CSV (history, loads, sensors, line loads, statistics, xsensit), write `<file>.meta.json` with:
  - Chex version and git hash, program, input-file path and hash, resolved-config path;
  - the free stream (Mach, alpha, beta, rho, p, gamma) and reference quantities (area, length, moment centre, lift axis);
  - per-column name, group, description and units ("coefficient", "pressure", "nondimensional"), and component ids mapped to names if the geometry carries names;
  - rank count and backend (CUDA, HIP, OpenMP).

  Scripts (polar driver, plotters, the Python API) then never parse column names heuristically. This is the equivalent of SU2's `historyMap.py`, generated from the code. Test: a JSON schema validation in `tests/python`.
- **SU2 reference:** `SU2_PY/SU2/io/historyMap.py`, `SU2_PY/updateHistoryMap.py`, `CFlowOutput::WriteMetaData`.
- **Chex integration points:** `Chex_EulerPostprocess.cpp`, `src/base/Chex_OutputFile.H`, `src/driver/Chex_ProgramInputs.cpp` (resolved config). Rank 0 only.

<a id="OUT-008"></a>

### OUT-008 · Cauchy convergence on coefficients
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **Consolidated:** this is the canonical item for an overlap; also covered by [NUM-049](02-numerical-methods.md#NUM-049). Master-backlog rating **P1 / S**.
- **What to implement:** Add `[euler.convergence]` with:
  - `fields = ["all_CL", "all_CD"]` (any registry field);
  - `cauchy_elements = 100`, `cauchy_epsilon = 1e-6`, `start_cycle = 10`.

  **Criterion (SU2 form):** c_n = |J_n − J_{n−1}| / max(|J_n|, 0.1); stop when the mean of the last N values of c is below eps and n ≥ N, for every listed field.

  **Optional alternative:** a windowed relative change of the mean, |mean(last N) − mean(previous N)| / max(|mean|, floor), which is more robust for limit cycles.

  **Interplay:** the Cauchy stop combines with the existing residual tolerances. Add `mode = "any" | "all"` (stop when the residual **or** the Cauchy test is met, or only when both are). Register `cauchy_<field>` history fields.

  **Exit status:** a run stopped by Cauchy exits 0. Document it alongside the existing 2 = "ran out of cycles".

  Must work for pseudo-time, multigrid and Newton (Newton steps are few; apply only if `start_cycle` is reached). Tests: a synthetic sequence unit test; the NACA0012 case stops earlier with the same CL to 1e-5.
- **SU2 reference:** `COutput::ConvergenceMonitoring` (`cauchySerie`, `newFunc`, `oldFunc`, the `fmax(fabs(monitor), 0.1)` scaling); `CONV_FIELD`, `CONV_CAUCHY_ELEMS`, `CONV_CAUCHY_EPS`, `CONV_STARTITER`.
- **Chex integration points:** `src/solvers/time/Chex_EulerSolveSession.cpp` (the stop decision must be collective: compute on rank 0 from registry values and broadcast, or compute identically from allreduced values); `app/chex_euler.cpp` exit status; `chex_adapt` per-mesh flow solves (a useful early stop per cycle).

<a id="OUT-009"></a>

### OUT-009 · Multi-criteria stop, NaN guard and minimum cycles
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Cauchy convergence on coefficients
- **Depends on (IDs):** [OUT-008](#OUT-008)
- **What to implement:**
  - **Generalised criteria list:** each entry has `{field, kind = "residual_drop" | "residual_absolute" | "cauchy" | "less_than" | "greater_than", value}`, combined with all or any.
  - **`min_cycles`:** never stop before this cycle.
  - **NaN/Inf guard** on every monitored field. Stop with a message naming the field, write a diagnostic checkpoint `<checkpoint>.diverged` if checkpointing is on, and exit 2.
  - **Divergence guard:** stop if the residual grows above `divergence_factor ×` the minimum seen.

  Tests: inject a NaN through a debug option and check the exit code and message.
- **SU2 reference:** `COutput::ConvergenceMonitoring` (NaN error, `GetStartConv_Iter`), `CheckFullMG_Startup`.
- **Chex integration points:** the solve session, `src/base/diagnostics/Chex_Abort.H`, `docs/user/troubleshooting.md` exit-status table.

<a id="OUT-010"></a>

### OUT-010 · Graceful stop by signal or stop file in all programs
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [MSH-070](05-meshing-parallel-io-infrastructure.md#MSH-070), [OUT-011](#OUT-011). Master-backlog rating **P1 / S**.
- **What to implement:** Extend `adapt.stop_file` to `chex_euler`, `chex_strand_euler` and `chex_heat` as `run.stop_file` (default `STOP` next to the output dir). The root checks it every K cycles; the result is MPI-broadcast. Also install SIGTERM and SIGUSR1 handlers (setting an atomic flag only) so batch schedulers' pre-kill signals end the solve cleanly.

  On stop, write the final outputs (loads row, surface, volume, checkpoint) and exit with a distinct status (for example 4, "stopped on request"). Record `stopped_by` in the manifest.

  Caveat: with asynchronous writers, wait for in-flight writes before exit. Tests: a Python test that touches STOP after N cycles and checks that the outputs and checkpoint exist and the restart continues.
- **SU2 reference:** `SU2_CFD/src/output/COutput.cpp` `signalHandler` and the `STOP` flag in `ConvergenceMonitoring` (`convergenceInterrupted`).
- **Chex integration points:** `app/chex_adapt.cpp` (`stop_requested` around line 1823, reuse), `src/driver/Chex_ProgramInputs.cpp`, the solve session loop, the async writers in `src/io`.

<a id="OUT-011"></a>

### OUT-011 · Wall-clock budget with checkpoint
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Graceful stop by signal or stop file in all programs
- **Duplicate of:** [OUT-010](#OUT-010) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** `run.max_wall_time = "11.5 h"` (Chex expressions support units, so add `h`, `min` and `s` constants). Estimate the time per cycle as a moving average plus the time of the last checkpoint write. Stop when `elapsed + cycle + checkpoint_estimate > budget`, then write the checkpoint and outputs. Particularly useful for `chex_adapt` (stop between cycles if the next cycle would not fit, using the per-phase timings already recorded). Test: a tiny budget produces a checkpoint and exit status 4.
- **SU2 reference:** none direct (SU2 relies on SIGTERM).
- **Chex integration points:** the solve session, `app/chex_adapt.cpp` loop, `src/parser/Chex_Expression.cpp` built-in units.

<a id="OUT-012"></a>

### OUT-012 · End-of-run convergence summary
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** Cauchy convergence on coefficients
- **Depends on (IDs):** [OUT-008](#OUT-008)
- **What to implement:** At the end of `chex_euler`, print a table:
  - each monitored criterion with its final value, its threshold and whether it was met;
  - final loads per component with their statistics standard deviation (if `[euler.statistics]` is on);
  - residual orders dropped;
  - the stop reason.

  This is the same information as the manifest, for humans.
- **SU2 reference:** `COutput::PrintConvergenceSummary`, `CTablePrinter` (`Common/include/toolboxes/printing_toolbox.hpp`).
- **Chex integration points:** `app/chex_euler.cpp` (`run_euler`).

### B. Forces, moments and loads

<a id="OUT-013"></a>

### OUT-013 · Forces breakdown report
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** `[euler.loads] breakdown = "forces_breakdown.txt"` (plus a `.json` twin), written at the end:
  - the free stream (M, alpha, beta, rho, p, q, gamma) and the reference values;
  - the moment centre(s) and lift axis;
  - the total and per-component CL, CD, CY, CFx/y/z, CMx/y/z, hinge, L/D and centre of pressure;
  - each component's share of the total in percent;
  - the split into pressure (now), and later viscous and momentum (columns present but zero or omitted for Euler);
  - the force computed with and without the free-stream pressure subtracted (closed versus open bodies: for an open component the p_inf subtraction matters);
  - the wetted area per component, its projected areas on x, y and z, and the wall face counts.

  Tests: component sums equal `all_` to round-off; golden file for the sphere tutorial.
- **SU2 reference:** `CFlowOutput::WriteForcesBreakdown` (`SU2_CFD/src/output/CFlowOutput.cpp`); `WRT_FORCES_BREAKDOWN`, `BREAKDOWN_FILENAME`.
- **Chex integration points:** `Chex_EulerPostprocess::finish`; the wall-face flux integration functions shared with `src/solvers/adjoint/Chex_EulerFunctional.cpp`. Wetted and projected areas come from a `parallel_reduce` over wall faces (area times |n_i|).

<a id="OUT-014"></a>

### ✅ OUT-014 · Per-component moment centres and reference values
- **Status:** ✅ 2026-12-01: Per-component centres, references and names landed upstream as `[[geometry.family]]` (chex #147, after this audit); the remaining family hinge axis and `reference_span` are in [chex PR #185](https://github.com/ankithadas/chex/pull/185).
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Allow `[[euler.loads.component]]` entries `{id = 3, name = "flap", moment_center = [...], moment_direction = [...], reference_area, reference_length}`, overriding the global values for that component's columns. Also allow component **names** in column prefixes (`flap_CL` instead of `component_3_CL`) when a name is given.

  Also add `reference_span` and `reference_chord` for separate roll, yaw and pitch normalisation: CMx and CMz use span, CMy uses chord, as usual in aircraft aero.

  Validation: ids must exist in the mesh (collective check through `surface_components`). Tests: a hinge moment on a component about its own axis equals a moment computed by hand from the loads CSV force and moment transfer formula M' = M + (r_old − r_new) × F.
- **SU2 reference:** `REF_ORIGIN_MOMENT_X/Y/Z` lists matched to `MARKER_MONITORING`; `FindMonitoringIndex` in `SU2_CFD/include/solvers/CFVMFlowSolverBase.inl`.
- **Chex integration points:** `EulerPostConfig::read` and `FunctionalConfig::read` (`src/solvers/adjoint/Chex_EulerFunctional.cpp`), loads columns in `Chex_EulerPostprocess.cpp`, docs `euler-output.md`. The device integration can accumulate per-component force and first-moment sums (∫p n dA and ∫p (x × n) dA about the origin), then transfer moments on host per component. That makes every centre free without extra kernels.

<a id="OUT-015"></a>

### OUT-015 · Axis systems and derived aerodynamic coefficients
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Add optional coefficient sets:
  - `axes = ["body", "wind", "stability"]`. Body: Cx, Cy, Cz and the moments (today). Wind: CD, CY, CL (today) plus wind-axis moments C_l, C_m, C_n, rotated by alpha and beta. Stability: rotated by alpha only.
  - Body-axis normal and axial force CN and CA (the usual missile convention).
  - `L_over_D` (SU2 `EFFICIENCY`).
  - Centre of pressure x_cp = x_ref − CMy·L_ref/CN (and the spanwise y_cp from the rolling moment).

  Define sign conventions explicitly in the docs, consistent with the existing beta convention. Tests: rotation consistency (‖F‖ is invariant across axes) and a 2D airfoil x_cp at about 0.25c for thin-airfoil subsonic.
- **SU2 reference:** `CFVMFlowSolverBase.inl` `ComputeAeroCoeffsFromForceMoment` (wind-axis rotation by CosAlpha, SinAlpha, CosBeta, SinBeta); `CFlowOutput::AddAerodynamicCoefficients` (`EFFICIENCY`).
- **Chex integration points:** `Chex_EulerPostprocess.cpp` column generation (host-side post-rotation of reduced sums); `Chex_EulerFunctional.cpp` if these become adjoint functionals (adjoint agent).

<a id="OUT-016"></a>

### OUT-016 · Momentum and viscous force split framework
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** flow-through body BCs (BC agent) and/or Navier–Stokes (physics agent)
- **What to implement:** Generalise the wall integration into contributions keyed by `{component, kind}`:
  - `pressure`: ∫(p − p∞) n dA, from the wall flux;
  - `viscous`: −∫τ·n dA, once NS exists;
  - `momentum`: −∫[ρ u (u·n) + (p − p∞) n] dA over flow-through component faces (engine inlet and exhaust, actuator disk faces, and optionally domain-box sides for a far-field momentum balance).

  Columns `<prefix>_CD_p`, `_CD_v`, `_CD_m`, and so on, plus the totals. The breakdown report shows the split. For Chex the momentum term must come from the **numerical flux** on those faces (as for walls), keeping discrete conservation. Tests: for a flow-through nacelle (when available), the net force from momentum plus pressure equals the control-volume balance.
- **SU2 reference:** `CFVMFlowSolverBase.inl` `Pressure_Forces`, `Momentum_Forces` (with `IsMomentumBoundary`), `Friction_Forces`; `WriteForcesBreakdown` (Inv/Visc/Mnt columns).
- **Chex integration points:** `Chex_EulerPostprocess.cpp`, the face flux fields (`FaceField<Real>& flux`), boundary-patch kinds (`BoundaryPatch::Kind`). The component id must be carried on flow-through patches too.

<a id="OUT-017"></a>

### OUT-017 · Dimensional loads and units
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Forces breakdown report
- **Depends on (IDs):** [OUT-013](#OUT-013)
- **What to implement:** `[euler.loads] dimensional = { density = 1.225, speed_of_sound = 340.3, length_scale = 1.0 }`, or alternatively `{ dynamic_pressure = ..., force_unit = "N" }`. Convert nondimensional force and moment to physical units: F = C q∞ A_ref, with q∞ from the dimensional free stream, and length scaled by `length_scale` (for meshes built in other units). Output extra columns `Fx_N`, `My_Nm` and so on, and a units block in the breakdown and manifest. Tests: round-trip conversion.
- **SU2 reference:** `REF_DIMENSIONALIZATION`, `SYSTEM_MEASUREMENTS`; `CSolver::SetReferenceValues` / `AeroCoeffForceRef` in `CFVMFlowSolverBase.inl`.
- **Chex integration points:** `Chex_EulerPostprocess.cpp`, `Chex_EulerConfig.cpp`, docs.

<a id="OUT-018"></a>

### OUT-018 · Exact sectional loads and span loading
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** Upgrade `[euler.line_loads]`:
  1. **Clip wall polygons at slab boundaries.** Today a face goes wholly into the slab of its centroid. Pressure is constant per wall face in the flux integral (or varies with the quadrature rule), so clipping the exact wall polygon by the two planes gives exact slab integrals. For a multi-point wall quadrature, clip and re-integrate with the same rule.
  2. **Arbitrary slab axis direction** (`direction = [0, cos(dihedral), sin(dihedral)]`) and **non-uniform stations** (`stations = [...]`).
  3. **Local normalisation:** `local_chord` from the section geometry (the extent of the clipped wall polygons along the free stream within the slab), with local c_l = dL/(q∞ c dy) and c_l·c/c_ref (span loading), plus local c_m about the local quarter chord.
  4. **Columns:** `eta, y, chord, cl, cd, cm, cl_c_over_cref, Cx, Cy, Cz`.
  5. **Integrated derived values:** the span efficiency estimate e from a Fourier fit of the span load, and the root bending moment from the line load.
  6. **Per-component line loads,** so wing and fuselage are separate.
  7. **Optional periodic writing** (`interval`) for watching convergence of the span load.

  Tests: the sum of slabs equals the total to round-off for any slab placement (currently only when all faces are covered); an elliptic-loading check on a 3D wing case is not exact in Euler, so compare against a high-resolution reference.
- **SU2 reference:** SU2 has no maintained in-solver equivalent. Related: `GEO_PLOT_STATIONS`, `GEO_LOCATION_STATIONS` (`Common/src/CConfig.cpp` `Plot_Section_Forces`) and the SU2_GEO section tools (`CGeometry::ComputeAirfoil_Section`).
- **Chex integration points:** `Chex_EulerPostprocess.cpp` (line loads), the exact wall polygons from the kept cut topology (`src/io/Chex_VTKTopology.H`, the wall face polygons used for `wall_vtp`), and a polygon-plane clipping utility in `src/geometry`. Wall polygons live on host when exact topology is kept. Either do this at `finish` only (host, rank-local, then reduce), or precompute per-face slab-fraction weights once (device-resident) so periodic output stays cheap. MPI: reduce per-slab arrays.

<a id="OUT-019"></a>

### OUT-019 · In-solver exact surface Cp sections
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** `[[euler.section]]` entries `{name, origin, normal, components = [...], output = "sections/eta044.csv"}` written at the end (and at `interval`):
  - Intersect the exact wall polygons with the plane, giving segments carrying the face's flux pressure, Cp, and the owner-cell states (or the reconstructed wall state, see below).
  - Chain the segments into ordered polylines per component (upper and lower surface ordering by connectivity, not by triangle order as `chex_surface.py cp-cut` does).
  - Write x/c normalised by the section's local chord (leading edge = min x, trailing edge = max x along the free stream), with columns `x, y, z, x_over_c, Cp, pressure, Mach`.
  - Integrate the section to get the section cl, cd and cm, consistent with the exact line loads.

  This replaces the error-prone workflow of converting `.pvtp` to `.vtp` to `.triq` to cp-cut. Multi-rank: gather the segments to rank 0 (small) before chaining. Tests: a NACA0012 2D section equals the 2D wall output; ONERA M6 stations reproduce `chex_onera_m6_cp_compare.py` results without its STL resampling.
- **SU2 reference:** SU2 surface CSV (`SURFACE_CSV`) with users slicing externally; `SU2_GEO` `GEO_PLOT_STATIONS`.
- **Chex integration points:** `Chex_EulerPostprocess.cpp` or a new `Chex_EulerSections.cpp`; the wall polygon source used by `euler_surface_fields` (`docs/dev/euler-spatial/postprocessing.md`); `tools/chex_surface.py` (keep the tool but point docs to the in-solver path); `cases/verification_validation/onera_m6/chex_onera_m6_cp_compare.py`.

<a id="OUT-020"></a>

### OUT-020 · Component groups
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Per-component moment centres and reference values
- **Depends on (IDs):** [OUT-014](#OUT-014)
- **What to implement:** `[[euler.loads.group]] name = "wing", components = [1, 2, 5]` gives load columns for the union. Integrate by summing per-component reduced sums on host, so no new kernels are needed. Also add `exclude_components` for "all walls except the sting". Tests: a group equals the sum of its members.
- **SU2 reference:** SU2 sums all `MARKER_MONITORING` markers into the totals; there is no general grouping, so this is a small Chex improvement.
- **Chex integration points:** `Chex_EulerPostprocess.cpp`, `EulerPostConfig::read`.

<a id="OUT-021"></a>

### OUT-021 · Unified loads for strand and overset runs
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:** Route the strand wall integration (today `output.wall_csv` plus printed CD/CL) through the same post-processing framework, giving:
  - a loads CSV per component over strand walls, Cartesian cut walls, or both (with overlap: only solving faces count, which strand already marks);
  - the history and sensors;
  - statistics, line loads and sections.

  Pressure sensors must sample from whichever mesh solves at the point (overset donor search already exists). Standardise column names with `chex_euler`. Tests: a NACA0012 strand-overset case's loads CSV equals the printed CD/CL; a standalone strand history matches the current `history_csv`.
- **SU2 reference:** `CMultizoneOutput` (combining zone histories); `COutput::SetMultizoneHistoryOutput`.
- **Chex integration points:** `app/chex_strand_euler.cpp`, `src/solvers/strand/*`, `Chex_EulerPostprocess.*` (generalise from `ActiveVolumeMesh` to a wall-face provider interface).

<a id="OUT-022"></a>

### OUT-022 · Cheap monitor outputs in chex_adapt
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Today `chex_adapt` rejects `[euler.loads]`, `[[euler.sensor]]` and the history keys. Monitoring another output means adding an adjoint functional with `role = "error"`, which costs an adjoint solve.

  Add `role = "monitor"` in `[[adjoint.functionals]]`: evaluated and reported per cycle, with no adjoint. Also accept `[euler.loads]` in adapt and write `<history stem>-loads.csv` with one row per cycle (all components, all columns, final flow state of each mesh). Per-cycle sections and line loads are optional (`adapt.output.sections = true`).

  Tests: monitor functionals appear in `history-functionals.csv` with empty error columns and do not affect stopping.
- **SU2 reference:** none (SU2 has no adaptation loop); the analogue is `MARKER_MONITORING` versus `OBJECTIVE_FUNCTION`.
- **Chex integration points:** `app/chex_adapt.cpp`, `src/driver/Chex_ProgramInputs.cpp` (role parsing), `docs/user/configuration/adapt.md`, `Chex_EulerFunctional.cpp`.

<a id="OUT-023"></a>

### ✅ OUT-023 · Target-lift (fixed-CL) mode
- **Status:** ✅ 2026-12-01: Duplicate of BND-033: done upstream as `[euler.target_cl]` (chex #148).
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Cauchy convergence on coefficients
- **Depends on (IDs):** [OUT-008](#OUT-008)
- **Duplicate of:** [BND-033](03-boundary-conditions-unsteady-motion.md#BND-033) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** `[euler.target_lift] cl = 0.5, component = -1, update_interval = 50, relaxation = 1.0, tolerance = 1e-4, max_updates = 20, derivative = "finite_difference" | "adjoint" | "fixed", dcl_dalpha = 0.1`.

  **Algorithm:** every `update_interval` cycles (once the residual has dropped `start_orders`), set alpha_{k+1} = alpha_k + relaxation·(CL* − CL)/(dCL/dα). dCL/dα comes from:
  - a running secant estimate;
  - a user value;
  - or, in Chex's distinctive option, an adjoint `xsensit` evaluation on the current state (one adjoint solve per update, so use it sparingly).

  **On update:** rotate the free-stream velocity (and the far-field and exact BC states), keep the conserved state, and optionally rotate the interior momentum to the new alpha to reduce the transient (SU2 does this).

  **Outputs:** history fields `alpha`, `delta_cl`, `cl_driver_updates`; the final alpha goes in the manifest and checkpoint metadata. A final `dCD/dCL` (SU2 reports this) can come from adjoint xsensit as (dCD/dα)/(dCL/dα).

  **Interplay with adaptation:** in `chex_adapt`, retrim on each mesh, starting from the previous mesh's alpha.

  Caveats: changing alpha mid-run perturbs the multigrid and limiter freezing state, so unfreeze on update. Tests: the NACA0012 transonic case reaches CL* to the tolerance, and alpha matches a manual bisection.
- **SU2 reference:** `CEulerSolver::SetFarfield_AoA` (`SU2_CFD/src/solvers/CEulerSolver.cpp`), `CFlowOutput::SetFixedCLScreenOutput`, history fields `CL_DRIVER_COMMAND`, `DELTA_CL`, `PREV_AOA`, `CHANGE_IN_AOA`; config `FIXED_CL_MODE`, `TARGET_CL`, `DCL_DALPHA`, `UPDATE_AOA_ITER_LIMIT`, `ITER_DCL_DALPHA`, `EVAL_DOF_DCX`; `WriteMetaData` (`DCD_DCL_VALUE`).
- **Chex integration points:** `src/solvers/time/Chex_EulerSolveSession.cpp` (an outer driver around the solve), free-stream handling in `Chex_EulerConfig.cpp` and the BC state on device (`[euler.free_stream]` velocity used by freestream and exact BCs must be updatable at run time, so check for constants baked into kernels), `src/solvers/adjoint/Chex_FreeStreamSensitivity.cpp`, `app/chex_adapt.cpp`.

<a id="OUT-024"></a>

### OUT-024 · Control-volume momentum balance check
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:** Integrate the **numerical flux** over the domain-box sides (and symmetry planes) for mass, momentum and energy. For a steady converged solution, wall force = −(momentum flux through the outer boundary), and net mass flux = 0.

  Register `domain_mass_imbalance`, `farfield_CD`, `farfield_CL` (the momentum-flux-based force normalised like the loads), and the difference from the wall loads. This is an excellent convergence and consistency diagnostic for a finite-volume code: it equals the residual sum, so it measures non-convergence in force units.

  Cartesian advantage: the box sides are exact cell faces. Tests: the difference goes to zero as the residual goes to zero on the sphere case.
- **SU2 reference:** none direct (closest: `MARKER_ANALYZE` mass flow, `Momentum_Forces` on flow-through markers).
- **Chex integration points:** `Chex_EulerPostprocess.cpp`, domain-side face patches (`BoundaryPatch::Kind` for box sides). One `parallel_reduce` over owned boundary faces plus an MPI SUM.

<a id="OUT-025"></a>

### OUT-025 · Far-field drag decomposition
- **Priority:** P2 (medium)
- **Difficulty:** L (1–3 months)
- **Depends on:** Control-volume momentum balance check, Derived volume output fields
- **Depends on (IDs):** [OUT-024](#OUT-024), [OUT-030](#OUT-030)
- **What to implement:** A wake and far-field drag breakdown following Destarac and van der Vooren:
  - entropy drag D_s = ∫ ΔU_s ρ(u·n) dS, with the first-order term ΔU_s ≈ −U∞ Δs/(γ M∞² R) (higher-order expansions available);
  - wave drag: the entropy drag from a volume integral over shock regions identified by a shock sensor (the normal Mach number from ∇p·u > 0 and M_n ≈ 1), as in Destarac's volume formulation ∫ ∇·(f_s) dV;
  - spurious drag: the entropy drag from the remaining volume (numerical dissipation);
  - induced drag from a Maskell-type crossflow integral over a Trefftz plane, an axis-aligned exact face plane downstream (the vortex term with ξ = vorticity and stream function ψ, solved by a 2D Poisson solve on the plane or approximated).

  Output a table: near-field CD, far-field CD = CD_wave + CD_induced, CD_spurious, and the residual difference.

  Particularly valuable for Chex: spurious drag measures cut-cell discretisation error, which ties into adaptation. Tests: subsonic ellipsoid (CD = 0 exact, so the spurious part should equal the near-field CD), NACA0012 transonic wave drag versus literature, an elliptic-wing induced drag.
- **SU2 reference:** none (SU2 lacks far-field drag). Literature: Destarac, "Far-field/near-field drag balance and applications", Prog. Aerosp. Sci. 2003; van der Vooren and Destarac 2004.
- **Chex integration points:** new `src/solvers/euler/Chex_DragDecomposition.cpp`, volume `parallel_reduce` over regions with a shock-sensor mask, a plane integral over axis-aligned face sets (needs a face-plane selector over the octree: faces whose coordinate equals the plane coordinate within tolerance; on non-aligned planes, use cut-cell slices). GPU: straightforward reductions; the Trefftz Poisson solve is host-side 2D.

<a id="OUT-026"></a>

### OUT-026 · Spurious entropy diagnostics
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:**
  - **Volume field:** `entropy_error = (p/p∞)(ρ∞/ρ)^γ − 1`.
  - **History fields:** the L2 and L1 norms of entropy error (volume-weighted), its max, and the integral restricted to a box (default the whole domain) or excluding shock regions (`mask = "smooth"`, from a pressure-gradient sensor).
  - **Total-pressure loss field:** `1 − p0/p0∞`.

  For inviscid subsonic verification this is the standard accuracy metric, and it is cheap. Also useful as an adaptation indicator (another agent), but the output itself is in scope. Tests: on the sphere and ellipsoid the entropy-error norm decreases with refinement at the expected order (feed into the MMS and order-of-accuracy scripts).
- **SU2 reference:** SU2 volume `ENTROPY` field (`CFlowCompOutput::SetVolumeOutputFields` `"ENTROPY"` when `MARKER`/`EXTRA_OUTPUT` is set); no history norm.
- **Chex integration points:** `src/driver/Chex_EulerPlotFields.H` (volume fields), `Chex_EulerPostprocess.cpp` (norms), `cases/verification_validation/order_of_accuracy`.

<a id="OUT-027"></a>

### OUT-027 · Reconstructed wall-state surface fields
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** `wall_vtp` currently gives density and velocity as owner-cell averages, while pressure comes from the flux. Add:
  - the reconstructed (limited) primitive state evaluated at the wall face centroid (or quadrature points) from the region's polynomial: `wall_density`, `wall_velocity_*`, `wall_mach`, `wall_entropy_error`, `wall_total_pressure_ratio`, the tangential velocity magnitude;
  - per-face `area` and `normal_*`, so loads can be recomputed exactly from the surface file.

  Keep the cell averages under their current names for compatibility. Tests: wall_mach on the supersonic vortex inner wall approaches the exact value as h²; area-weighted pressure from the file reproduces the loads.
- **SU2 reference:** `CFlowOutput::LoadSurfaceData`, the surface `PRIMITIVE` and `COEFFICIENT` groups (`SetVolumeOutputFields` with surface-only fields).
- **Chex integration points:** `euler_surface_fields` (`docs/dev/euler-spatial/postprocessing.md`, `src/solvers/euler/Chex_EulerFields.cpp`), reconstruction kernels in `src/solvers/reconstruction`. Runs once at the end, on device, then copied to host for the writer.

### C. Surface and volume output content

<a id="OUT-028"></a>

### OUT-028 · Wall surface CSV for the Cartesian solver
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** Reconstructed wall-state surface fields
- **Depends on (IDs):** [OUT-027](#OUT-027)
- **Consolidated:** this is the canonical item for an overlap; also covered by [MSH-019](05-meshing-parallel-io-infrastructure.md#MSH-019). Master-backlog rating **P1 / S**.
- **What to implement:** `euler.output.wall_csv`: one row per wall face (or polygon piece) with `component, x, y, z, nx, ny, nz, area, pressure, Cp, [wall state fields]`, gathered to rank 0 in a single file sorted by (component, global face key), so it is rank-count independent.

  This matches the strand `wall_csv` columns (`mesh_kind = cartesian`), so scripts treat both alike. It is directly readable by NumPy and pandas, and avoids `.pvtp` merging. Size guard: `max_rows`, otherwise refuse with a message suggesting `wall_vtp`. Tests: rank invariance (1 versus 4 ranks give identical sorted files); the sum of p·n·area equals the loads.
- **SU2 reference:** `SURFACE_CSV` output (`SU2_CFD/src/output/filewriter/CSurfaceDataSorter`, `CSU2FileWriter`/`CCSVFileWriter`); surface file `surface_flow.csv`.
- **Chex integration points:** `Chex_EulerPostprocess::finish` or the wall VTP code path, `app/chex_euler.cpp`. MPI gather with a size check. Writer details may be shared with the file-format agent.

<a id="OUT-029"></a>

### OUT-029 · Periodic surface and post-processing output
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Add `euler.output.wall_interval` (and `sections_interval` and `line_loads_interval`), numbered like the volume files (`wall-100.vtp`), reusing the async writer and staging. Optionally add `overwrite = true` to keep only the latest (SU2's `WRT_SURFACE_OVERWRITE`). Tests: files appear at the right cycles; restart numbering continues.
- **SU2 reference:** `OUTPUT_WRT_FREQ`, `WRT_SURFACE_OVERWRITE`, `COutput::SetResultFiles`, `WriteVolumeOutput`.
- **Chex integration points:** `app/chex_euler.cpp` periodic-output logic (the existing `output.interval` and asynchronous machinery in `src/io/Chex_VTK.cpp` and `Chex_VTKHDF.cpp`).

<a id="OUT-030"></a>

### OUT-030 · Derived volume output fields
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Add these volume fields (cell averages, computed on device at output time): `mach`, `Cp`, `total_pressure_ratio` (p0/p0∞), `total_enthalpy_error` (H/H∞ − 1, conserved for steady Euler and so a good error indicator), `entropy_error`, `vorticity_magnitude` and components (from the reconstruction gradient), `Q_criterion`, `velocity_divergence`, `sound_speed`, `shock_sensor` (the normal Mach number M·∇p/|∇p|, useful for wave-drag extraction and visualisation), and `local_cfl` / `local_dt`.

  Gradients come from the existing least-squares reconstruction (first order at cut cells, which is acceptable for visualisation). Selection by group (see the volume-field item). Tests: Mach equals |u|/c at cell averages; vorticity is zero for uniform flow.
- **SU2 reference:** `CFlowCompOutput::SetVolumeOutputFields` / `LoadVolumeData` (`MACH`, `PRESSURE_COEFF`, `ENTROPY`, `VORTICITY`, `Q_CRITERION`), `CFlowOutput::SetVolumeOutputFieldsScalarMisc`.
- **Chex integration points:** `src/driver/Chex_EulerPlotFields.H`, `app/chex_euler.cpp`, gradient kernels in `src/solvers/reconstruction`. Add them to periodic files as well (no residual evaluation needed).

<a id="OUT-031"></a>

### OUT-031 · Volume output field selection
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Derived volume output fields
- **Depends on (IDs):** [OUT-030](#OUT-030)
- **Consolidated:** this is the canonical item for an overlap; also covered by [MSH-039](05-meshing-parallel-io-infrastructure.md#MSH-039). Master-backlog rating **P2 / S**.
- **What to implement:** `euler.output.volume_fields = ["primitive", "mach", "Cp", "residual", "mesh"]`, with group names (`primitive`, `conservative`, `residual`, `adjoint`, `limiter`, `derived`, `mesh`, `diagnostic`) and individual names. The default is today's set. This reduces file size for large runs (the mesh fields alone are many). Also add a `periodic_fields` list separate from the final-file list. Tests: the requested fields are present and others absent.
- **SU2 reference:** `VOLUME_OUTPUT` (`COutput::PreprocessVolumeOutput`, `requestedVolumeFields`).
- **Chex integration points:** `src/io/Chex_VTK.cpp`, `src/io/Chex_VTKHDF.cpp` (field lists), `src/driver/Chex_EulerPlotFields.H`.

<a id="OUT-032"></a>

### OUT-032 · Residual and diagnostic fields in periodic volume files
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** Volume output field selection
- **Depends on (IDs):** [OUT-031](#OUT-031)
- **What to implement:** Optionally evaluate and include the residual (and limiter factors) in periodic volume files (`periodic_fields = ["residual"]`). This costs one extra residual evaluation per output (cheap compared to the I/O) and helps diagnose stalls by showing where the residual sits mid-run. The limiter is already computed each stage, so only staging is needed. Test: field present and matching the final-file evaluation at the last cycle.
- **SU2 reference:** SU2 writes `RESIDUAL` and `LIMITER` groups at every volume output.
- **Chex integration points:** `app/chex_euler.cpp` periodic output staging.

### D. Custom outputs, probes and analysis surfaces

<a id="OUT-033"></a>

### OUT-033 · History-level custom expressions
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:** `[[output.custom]] name = "LD", expression = "all_CL / all_CD"`. Variables are any registry field names; the free-stream constants are also available (`mach`, `alpha`, `beta`, `gamma`, `q_inf`, `p_inf`). Compile with `Expression::compile(text, constants, variable_names)`. The parser already supports variables, comparisons, `if`, min, max and so on.

  Evaluate on host after all other fields are set, in dependency order: custom outputs may use earlier custom outputs, and cycles are rejected. The results are full registry fields, so they can be monitored for convergence, averaged in statistics and printed.

  Field names contain characters such as `_` and digits only. If names with `-` or `.` are introduced later, add a quoting syntax. Tests: an LD custom equals CL/CD; an unknown name gives an error with a caret column (`ExpressionFailure`).
- **SU2 reference:** `COutput::SetCustomOutputs`, `COutput::ComputeSimpleCustomOutputs` (`OperationType::FUNCTION`); `TestCases/user_defined_functions/lam_flatplate.cfg`; the `mel` expression library (`Common/include/toolboxes/...` / `externals`).
- **Chex integration points:** `src/parser/Chex_Expression.{H,cpp}` (unchanged API), the registry, `Chex_EulerPostprocess.cpp`, `src/parser/Chex_ConfigTable.cpp` (array-of-tables). Note that `Expression::compile` aborts on error. Use `try_compile` to report with the config line.

<a id="OUT-034"></a>

### OUT-034 · Device expression evaluator
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** A `DeviceExpression` that copies the compiled postfix `Node` array of an `Expression` into a `Kokkos::View<const Expression::Node*>`, with a `KOKKOS_INLINE_FUNCTION double eval(const double* vars) const` running the postfix loop with a fixed stack (`MaxStackDepth` = 64 already bounds it).

  The ops map to `Kokkos::sqrt`, `Kokkos::pow`, and so on. Keep the `If` semantics (no short-circuit), so there is no divergence beyond select. Variables are primitive and derived per-cell or per-face quantities, bound by index (`rho, u, v, w, p, T, mach, Cp, s, p0, x, y, z, nx, ny, nz, area, volume`).

  Precision: evaluate in `Real` (float builds) or double. Tests: device equals host evaluation on random inputs for every op; a throughput microbenchmark.

  This item enables surface integrals, volume integrals, general probes, user-defined volume fields, and future user-defined source terms and boundary profiles (BC agent).
- **SU2 reference:** `CustomOutput::Eval` with `mel::Eval` (`SU2_CFD/include/output/COutput.hpp`, `Common/include/toolboxes/...mel`); `CFlowOutput::ConvertVariableSymbolsToIndices`.
- **Chex integration points:** `src/parser/Chex_Expression.{H,cpp}` (expose nodes, already public `nodes()`), a new `src/parser/Chex_DeviceExpression.H`. SIMD layout (`Chex_EulerSIMD.H`) is not needed for outputs.

<a id="OUT-035"></a>

### OUT-035 · Surface integrals and averages of expressions
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Device expression evaluator, History field registry
- **Depends on (IDs):** [OUT-034](#OUT-034), [OUT-001](#OUT-001)
- **What to implement:** `[[output.custom]] name = "p_avg_inlet", operation = "area_average" | "area_integral" | "massflow_average" | "massflow_integral", expression = "p", surfaces = ["component:3", "side:xhi", "box"]`, with an optional `lower`/`upper` box filter.

  **Formulas:**
  - area integral I = Σ f·A;
  - area average I/ΣA;
  - mass-flow integral Σ f·ṁ_f with ṁ_f = the face mass flux from the **numerical flux** (more consistent than SU2's ρu·n at nodes);
  - mass-flow average Σ f·ṁ_f / Σ ṁ_f.

  **Evaluation state at the face:** the reconstructed face state (default), the owner cell average (`state = "cell"`), or the flux-consistent pressure for walls.

  **Surface selectors:** geometry components (walls), domain-box sides, symmetry planes, and analysis planes (next items).

  Computation is one `parallel_reduce` over a precomputed face list per output, then one batched `MPI_Allreduce` for all custom outputs. Tests: `area_integral` of 1 over a component equals the wetted area; the mass-flow integral through all box sides is about 0 at convergence.
- **SU2 reference:** `CFlowOutput::SetCustomOutputs` (`AREA_AVG`, `AREA_INT`, `MASSFLOW_AVG`, `MASSFLOW_INT`, the weight = ρ u·n or |n|, the `Allreduce` of `integral[2]`).
- **Chex integration points:** `Chex_EulerPostprocess.cpp`, face flux arrays, patch kinds, the device evaluator. Precompute face index Views per output at setup.

<a id="OUT-036"></a>

### OUT-036 · Volume integrals and extrema of expressions
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Device expression evaluator, History field registry
- **Depends on (IDs):** [OUT-034](#OUT-034), [OUT-001](#OUT-001)
- **What to implement:** `operation = "volume_integral" | "volume_average" | "max" | "min"` over the regions in a region selector: the whole domain, a box, a sphere (`center`, `radius`), or an expression mask (`mask = "x > 2"`). Uses cell averages times the cut-cell volume (exact fluid volume). For max and min, also report the location (an `_x/_y/_z` field) with a deterministic tie-break. Examples:
  - `entropy L2 = sqrt(volume_average((p/p_inf*(rho_inf/rho)^gamma-1)^2))`;
  - the total-enthalpy error norm;
  - the max Mach in the domain (supersonic-pocket monitoring for transonic cases).

  Tests: `volume_integral(1)` equals the fluid volume, and equals the domain volume minus the body volume within cut-cell accuracy.
- **SU2 reference:** none in `CUSTOM_OUTPUTS` (SU2 only has surface, probe and function operations); a gap SU2 also has.
- **Chex integration points:** `Chex_EulerPostprocess.cpp`, region volumes (`measure_fraction`, region volume arrays).

<a id="OUT-037"></a>

### OUT-037 · General probes (any expression)
- **Priority:** P1 (high)
- **Difficulty:** S (days)
- **Depends on:** Device expression evaluator
- **Depends on (IDs):** [OUT-034](#OUT-034)
- **What to implement:** Extend `[[euler.sensor]]` with `kind = "point"` / `"line"` and `expression = "mach"` (default `p`, or `Cp` when `sensor_cp`), keeping `point_pressure` and `line_pressure` as aliases and adjoint-capable kinds. A line sensor gets `reduce = "integral" | "mean" | "none"` (none = samples only).

  Locate sample regions once at setup (the existing deterministic leaf and region lookup) and evaluate all probes with one kernel over the probe list, then one batched `MPI_Allreduce`. Use MAX over (owner flag, value) pairs, or SUM with zeros on non-owners: SU2's `MPI_MIN` over a max sentinel works but is fragile.

  Also add `plane` and `grid` probe arrays (an n×m sample grid on a rectangle) written to `sensors_csv` or to a separate `probes_<name>.csv` per cycle in long format. Tests: a mach probe in the free stream equals M∞; the probe value is rank-count invariant.
- **SU2 reference:** `CFlowOutput::SetCustomOutputs` (`OperationType::PROBE`, ADT nearest node `CADTPointsOnlyClass`, the batched `Allreduce`); `TestCases/user_defined_functions/test_11_probes.cfg`.
- **Chex integration points:** `EulerPostConfig::read`, the sensor sampling code in `Chex_EulerPostprocess.cpp` and `src/solvers/adjoint/Chex_EulerFunctional.cpp` (shared lookup), the device evaluator.

<a id="OUT-038"></a>

### OUT-038 · High-order probe interpolation
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** General probes (any expression)
- **Depends on (IDs):** [OUT-037](#OUT-037)
- **What to implement:** `interpolation = "cell" | "reconstruction"`. With `reconstruction`, evaluate the region's (limited or unlimited) reconstruction polynomial (linear or quadratic; Chex has order up to 4) at the sample point, then apply the expression. Optionally use `reconstruction_unlimited` for smooth regions.

  For points in cut cells, the polynomial is defined over the fluid region; reject samples inside the body. This gives second- to third-order accurate probes and line signatures (important for sonic-boom signatures), compared with SU2's first-order nearest node.

  Adjoint consistency: for adjoint-capable pressure sensors the functional linearisation must include the reconstruction dependence. Coordinate with the adjoint agent: either keep adjoint sensors as `cell`, or extend the linearisation. Tests: order of accuracy on the supersonic vortex (exact solution) for point probes.
- **SU2 reference:** none (SU2 is nearest node).
- **Chex integration points:** `src/solvers/reconstruction/*` (polynomial evaluation at a point), `Chex_EulerPostprocess.cpp`, `Chex_EulerFunctional.cpp`.

<a id="OUT-039"></a>

### OUT-039 · Probe sets from file
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** General probes (any expression)
- **Depends on (IDs):** [OUT-037](#OUT-037)
- **What to implement:** `[[euler.sensor_set]] name = "mics", file = "probes.csv"` (columns `name,x,y,z`), `expression = "p"`, `output = "mics.csv"`. Thousands of points are located in one batched device search (point-in-leaf by octree key descent, which is O(log N) per point and needs no ADT). Output is in wide format (one column per probe) or long format. Tests: 10⁴ random probes are located correctly against a brute-force search on a small mesh.
- **SU2 reference:** `CFlowOutput::SetCustomOutputs` ADT path (`ADT_THRESHOLD = 10`), the `probe_performance_11` regression test.
- **Chex integration points:** the octree leaf lookup in `src/mesh/*` (CellKey descent), `Chex_EulerPostprocess.cpp`.

<a id="OUT-040"></a>

### OUT-040 · Custom-output macros
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** History-level custom expressions
- **Depends on (IDs):** [OUT-033](#OUT-033)
- **What to implement:** `[output.macros] vmag = "sqrt(u^2+v^2+w^2)"`, textually or structurally substituted into later custom expressions (SU2 `Macro{}` with `$name`). Better: compile macros as named sub-expressions inlined at compile time (the expression compiler can accept a macro table alongside constants). Test: a macro used twice gives identical results to the inline form.
- **SU2 reference:** `COutput::SetCustomOutputs` (`OperationType::MACRO`, `$` substitution).
- **Chex integration points:** `src/parser/Chex_Expression.cpp` (a macro table in `compile`), `src/parser/Chex_ConfigTable.cpp`.

<a id="OUT-041"></a>

### OUT-041 · Analysis planes and flow-quality metrics
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Surface integrals and averages of expressions
- **Depends on (IDs):** [OUT-035](#OUT-035)
- **What to implement:** `[[output.analysis_plane]] name = "station5", axis = 0, coordinate = 3.2, lower = [...], upper = [...]` (an axis-aligned rectangle), or `shape = "disc", center, radius`.

  **Face set:** the set of mesh faces lying on the plane (exact for axis-aligned planes snapped to the nearest face coordinate at the finest level in the window). Report the actual coordinate used. Non-aligned planes use cut-cell sections (lower accuracy).

  **Outputs, SU2's MARKER_ANALYZE set:**
  - mass flow ṁ from the numerical flux;
  - area- and mass-averaged p, T, ρ, Mach, h, p0 and T0, with `average = "area" | "massflow"`;
  - uniformity, the RMS of normal velocity deviation over the mean: sqrt(Σ(u_n − ū_n)² A / ΣA) / ū_n;
  - secondary flow strength, the RMS of the tangential velocity over the mean normal velocity;
  - momentum distortion, the mass-weighted ∫ρu_n² dA / (ṁ ū_n);
  - their ratio (secondary over uniformity);
  - the pressure drop between two planes (`reference_plane = "station1"`).

  Use cases: wind-tunnel test-section quality, wake surveys, inlet-duct studies on internal flows Chex can mesh (box with immersed body). Tests: uniform flow gives uniformity = 0 and ṁ = ρ∞U∞A exactly.
- **SU2 reference:** `CFlowOutput::AddAnalyzeSurfaceOutput`, `CFlowOutput::SetAnalyzeSurface` (`SURFACE_MASSFLOW`, `SURFACE_UNIFORMITY`, `SURFACE_SECONDARY`, `SURFACE_MOM_DISTORTION`, `SURFACE_SECOND_OVER_UNIFORM`, `SURFACE_TOTAL_PRESSURE`, `SURFACE_PRESSURE_DROP`); `MARKER_ANALYZE`, `MARKER_ANALYZE_AVERAGE`.
- **Chex integration points:** a face-plane selector over the octree mesh (new utility in `src/mesh`), `Chex_EulerPostprocess.cpp`, face flux arrays. Interior faces have two owners: pick the face flux oriented along +axis. MPI: each face is owned once (use the owned-face convention).

<a id="OUT-042"></a>

### OUT-042 · Engine-face distortion descriptors
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Analysis planes and flow-quality metrics, engine inflow BC (BC agent)
- **Depends on (IDs):** [OUT-041](#OUT-041)
- **Duplicate of:** [BND-027](03-boundary-conditions-unsteady-motion.md#BND-027) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** On a disc analysis plane, sample p0 on a rake grid (SAE ARP1420: N rings × M arms, ring radii from equal areas). Compute:
  - DC(60) = (p0_avg − min over all 60° sectors of p0_avg_sector) / q_avg;
  - the circumferential and radial distortion intensities IDC and IDR per ARP1420;
  - the total pressure recovery p0_avg / p0∞.

  Outputs are registry fields and a rake CSV. Tests: a synthetic analytic p0 field reproduces textbook DC60.
- **SU2 reference:** SU2 computes engine-face distortion inside `CEulerSolver::GetPower_Properties` / engine inflow (`Engine_Inflow` outputs, DC60 and IDC/IDR in the older `COutputLegacy`); `MARKER_ENGINE_INFLOW`.
- **Chex integration points:** Analysis-plane utility, probe evaluation with reconstruction, `Chex_EulerPostprocess.cpp`.

### E. Averaging and statistics

<a id="OUT-043"></a>

### OUT-043 · Windowed statistics
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Add `window = "square" | "hann" | "hann_square" | "bump"` to `[euler.statistics]` and to `adapt.avg_window`. The weights w(τ), with τ = (n − n0)/(N−1), are:
  - Hann: 1 − cos(2πτ);
  - Hann-squared: (2/3)(1 − cos 2πτ)²;
  - Bump: exp(−1/(τ − τ²)) normalised;

  each normalised to unit mean. The weighted mean is Σ w f / Σ w. For a limit cycle, Hann or bump windows converge much faster than the square window (spectral leakage suppression, exponential for bump).

  Because the window depends on the end cycle, either store the samples (memory: cycles × columns, fine) or compute at `finish`. Also report `windowed_mean` alongside the current mean in the statistics CSV, plus the effective number of periods. Tests: on a synthetic sinusoid plus offset, the Hann and bump mean errors are much smaller than the square error for non-integer periods.
- **SU2 reference:** `SU2_CFD/include/output/tools/CWindowingTools.hpp`, `SU2_CFD/src/output/tools/CWindowingTools.cpp` (`CWindowingTools::GetWndWeight`, `HannWindow`, `HannSquaredWindow`, `BumpWindow`, `CWindowedAverage::addValue`); `WINDOW_FUNCTION`, `WINDOW_START_ITER`.
- **Chex integration points:** the statistics code in `Chex_EulerPostprocess.cpp` (store samples), `app/chex_adapt.cpp` (`avg_window`).

<a id="OUT-044"></a>

### OUT-044 · Iterative-convergence uncertainty
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Windowed statistics
- **Depends on (IDs):** [OUT-043](#OUT-043)
- **What to implement:** For each statistics column, report the standard error of the mean, corrected for autocorrelation: SE = s·sqrt(τ_int/n), with the integrated autocorrelation time τ_int = 1 + 2Σρ_k, truncated at the first negative ρ_k or by Sokal's window. Also report the drift (the slope of a linear fit over the window) and flag `settled = |drift·window| < k·SE`. Combined with the adaptation `functional_error` bars, this gives users a full error budget (iterative plus discretisation). Tests: an AR(1) synthetic series reproduces the analytic τ_int.
- **SU2 reference:** none (SU2 uses only Cauchy).
- **Chex integration points:** `Chex_EulerPostprocess.cpp` statistics; `app/chex_adapt.cpp` (report alongside `functional_average`).

<a id="OUT-045"></a>

### OUT-045 · Time-averaged outputs for unsteady runs
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** unsteady/dual-time solver (physics or solver agent), History field registry, Windowed statistics
- **Depends on (IDs):** [OUT-001](#OUT-001), [OUT-043](#OUT-043)
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-048](03-boundary-conditions-unsteady-motion.md#BND-048). Master-backlog rating **P2 / M**.
- **What to implement:** Once a time-accurate solver exists:
  - `tavg_<field>` registry fields with windowed running averages from `window_start` (physical time or step);
  - `time` and `time_step` columns;
  - volume running mean and RMS fields (`mean_p`, `mean_u...`, `rms_p`, Reynolds stresses `uu`, `uv`, ... for future LES/DES), using Welford updates on device (one extra View per field, no history storage);
  - windowed Cauchy convergence on `tavg` fields (`conv_window_fields`, `conv_window_cauchy_eps`);
  - restart: running sums are stored in the checkpoint (coordinate with the restart agent).

  Tests: a sinusoidally forced case reproduces the analytic mean.
- **SU2 reference:** `COutput::PostprocessHistoryData` (`TAVG_` via `CWindowedAverage`), `COutput::MonitorTimeConvergence`, `CFlowOutput::SetTimeAveragedFields` / `LoadTimeAveragedData`; `WINDOW_CAUCHY_CRIT`, `CONV_WINDOW_FIELD`.
- **Chex integration points:** the future unsteady driver, `Chex_EulerPostprocess.cpp`, volume writers, `src/io/Chex_FlowCheckpoint.cpp`.

### F. Specialised physics outputs

<a id="OUT-046"></a>

### ✅ OUT-046 · Near-field signature and equivalent area
- **Status:** ✅ 2026-12-01: Upstream: the `equivalent_area` sensor (chex #154): Cart3D's eaSensor A_e(x) and dp/p signature on a line, with its adjoint and target files. Still open as a separate item: sonic-boom propagation export (OUT-047).
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** General probes (any expression), High-order probe interpolation
- **Depends on (IDs):** [OUT-037](#OUT-037), [OUT-038](#OUT-038)
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-069](03-boundary-conditions-unsteady-motion.md#BND-069), [ADJ-027](04-adjoint-design-adaptation.md#ADJ-027). Master-backlog rating **P2 / M**.
- **What to implement:** `[[euler.nearfield]] name = "boom", radius = h (or the line start and end), azimuths = [0, 15, 30, ...], x_range = [x0, x1], samples = 1000`. Lines are placed at distance h below or around the body, along the free-stream direction (Mach-angle sheared if requested: x shifted by h·sqrt(M²−1) so signatures align).

  **Outputs per azimuth:**
  - dp/p∞(x);
  - the equivalent area A_e(x) = (4·sqrt(2β r) / (γ M²)) ∫_{x0}^{x} (Δp/p∞)(ξ)·sqrt(x − ξ) dξ, with β = sqrt(M²−1), by trapezoidal Abel-type integration with the singular-kernel-aware quadrature;
  - the Whitham F-function F(ξ) = sqrt(2β r)/(γ M²)·Δp/p∞, shifted to ξ = x − β r.

  Write a CSV per azimuth plus `equivalent_area_<az>` max and integrated metrics into the history.

  Line-pressure sensors are already adjoint-capable (Cart3D heritage), so an adjoint-adapted near-field signature is a strength. Expose it in a tutorial. Tests: the analytic near-field of a slender body of revolution (Whitham theory) for the F-function, and A_e reproducing the body's area distribution at small h (Lomax).
- **SU2 reference:** `CFlowOutput::SetNearfieldInverseDesign` (`SU2_CFD/src/output/CFlowOutput.cpp`, azimuthal stations, `EquivArea`), history `EQUIVALENT_AREA`, `NEARFIELD_PRESSURE`; config `EQUIV_AREA`, `EA_INT_LIMIT`, `EA_SCALE_FACTOR`, `MARKER_NEARFIELD`.
- **Chex integration points:** `Chex_EulerPostprocess.cpp` (line sensors), `src/solvers/adjoint/Chex_EulerFunctional.cpp` (existing `line_pressure` adjoint), docs tutorial. No mesh marker is needed, an advantage over SU2, which requires a near-field boundary in the mesh.

<a id="OUT-047"></a>

### OUT-047 · Sonic-boom propagation export
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Near-field signature and equivalent area
- **Depends on (IDs):** [OUT-046](#OUT-046)
- **What to implement:** Write near-field signatures in sBOOM input format (and PCBoom and the NASA "sboom" JSON) with flight conditions (altitude, Mach, alpha, azimuth). Also provide a `chex_boom.py` tool that wraps sBOOM (an external binary, path configured) or embeds a simple augmented-Burgers propagation (Cleveland's method: nonlinear steepening, thermoviscous absorption, molecular relaxation, ray-tube area for a standard atmosphere). It outputs the ground signature, PLdB (Stevens Mark VII) and A-weighted SEL. Tests: an N-wave analytic propagation matches the age-variable solution.
- **SU2 reference:** none in SU2 (historically in SU2 forks / `SU2_PY` boom scripts).
- **Chex integration points:** new `tools/chex_boom.py`, the near-field CSVs and manifest.

<a id="OUT-048"></a>

### OUT-048 · FW-H acoustic analogy
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** XL (3+ months)
- **Depends on:** unsteady solver (another agent), General probes (any expression), Wall surface CSV for the Cartesian solver
- **Depends on (IDs):** [OUT-028](#OUT-028), [OUT-037](#OUT-037)
- **What to implement:** A permeable or impermeable-surface Ffowcs Williams–Hawkings solver (Farassat Formulation 1A for a stationary or translating data surface).
  1. **In-solver sampling:** a data surface (a box of exact Cartesian face sets, or the body wall) writes ρ, u and p per face per time step in compact binary (HDF5 chunked), with face centroids, normals and areas once.
  2. **Post-processor `chex_fwh`** (C++/Kokkos or Python with NumPy): thickness and loading noise at observers with retarded-time interpolation (source-time dominant algorithm), giving p′(t) per observer.
  3. **Spectral post-processing:** Welch PSD, SPL, OASPL (the aeroacoustics-spectrum tool).

  Cartesian faces make permeable surfaces trivial to define exactly. Tests: a monopole and dipole in uniform flow against analytic solutions; a stationary data surface's frequency response.
- **SU2 reference:** SU2 has no FW-H in source. `SU2_PY/aeroacoustics.py` and `Docs/Aeroacoustics.md` only do spectral analysis of probe histories; historically FW-H existed in SU2 forks (`FWHSolver`).
- **Chex integration points:** a future unsteady solver, `src/io` (HDF5 time series; coordinate with the file-format agent), new `app/chex_fwh.cpp` or `tools/`.

<a id="OUT-049"></a>

### OUT-049 · Spectral analysis tool for probe histories
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** unsteady solver; usable now for limit-cycle diagnostics
- **What to implement:** `tools/chex_spectrum.py`: reads any history or sensors CSV and resolves columns by name using the manifest. It detects a uniform sample interval (time column, or cycles for pseudo-time limit cycles). Output: Welch PSD (Hann window, overlap and detrend options), dominant frequencies, SPL and OASPL relative to p_ref with dimensional conversion through the manifest's units, and a CSV of spectra.

  Immediately useful now for identifying limit-cycle periods in steady runs (choosing `avg_window` and statistics windows). Optional NumPy (fall back to a pure-Python DFT for small series, keeping Chex's stdlib-only promise). Tests: a synthetic sinusoid's peak frequency and amplitude.
- **SU2 reference:** `SU2_PY/aeroacoustics.py` (`welch_psd`, `acoustic_metrics`, `sampling_rate`, `write_spectrum`), `Docs/Aeroacoustics.md`.
- **Chex integration points:** `tools/`, `tests/python/`, the manifest.

<a id="OUT-050"></a>

### ✅ OUT-050 · Engine and actuator-disk performance outputs
- **Status:** ✅ 2026-12-01: Duplicate of BND-026: done in [chex PR #189](https://github.com/ankithadas/chex/pull/189).
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** engine inflow/exhaust and actuator-disk BCs (BC agent), Momentum and viscous force split framework
- **Depends on (IDs):** [OUT-016](#OUT-016)
- **Duplicate of:** [BND-026](03-boundary-conditions-unsteady-motion.md#BND-026) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** For each engine (an inflow and exhaust pair) or actuator disk (an upstream and downstream face pair), report:
  - the mass flow (numerical flux);
  - the area- and mass-averaged p, T, p0, T0 and Mach at each face;
  - the ram drag D_ram = ṁ U∞;
  - the gross thrust F_g = ∫[(p − p∞) + ρu_n²] dA at the exhaust;
  - the net thrust F_n = F_g − D_ram;
  - for disks: thrust ΔF = ∫Δp dA, power P = ∫ Δp0 u_n dA (or Δ(ρ u_n H)), CT = T/(ρ n² D⁴) or the coefficient form, and the propulsive efficiency η = T U∞/P;
  - the pressure and temperature ratios.

  These go into registry fields and the breakdown file ("installed versus uninstalled thrust"). Tests: a uniform-loading disk against momentum theory (Δp = T/A, induced velocity).
- **SU2 reference:** `CEulerSolver::GetPower_Properties` (`NetThrust`, `GrossThrust`, `RamDrag`, `Power`, `MassFlow`, pressure ratios), `CEulerSolver::SetActDisk_BCThrust`, `SetActDisk_BEM_VLAD`, `ReadActDisk_InputFile`; `SU2_PY/OptimalPropeller.py` (generates the ActuatorDisk.dat loading).
- **Chex integration points:** the future BC patches in `src/solvers/euler`, `Chex_EulerPostprocess.cpp`, Analysis-plane utilities.

<a id="OUT-051"></a>

### OUT-051 · Rotor and propeller performance outputs
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** rotating-frame or actuator-line physics (another agent), Per-component moment centres and reference values
- **Depends on (IDs):** [OUT-014](#OUT-014)
- **What to implement:** For components flagged `rotor = { axis = [...], center = [...], rpm, radius }`:
  - thrust along the axis, T = F·a;
  - torque Q = M_center·a;
  - power P = Qω;
  - CT = T/(ρ n² D⁴), CQ = Q/(ρ n² D⁵), CP = 2π CQ;
  - the advance ratio J = V/(nD);
  - efficiency η = J·CT/CP (propeller) or figure of merit FM = CT^{3/2}/(sqrt(2) CP) (hover).

  These are cheap host-side transforms of the per-component force and moment sums. Tests: analytic transformations of synthetic forces.
- **SU2 reference:** `CFlowOutput::AddRotatingFrameCoefficients` / `SetRotatingFrameCoefficients` (`THRUST`, `TORQUE`, `FIGURE_OF_MERIT`).
- **Chex integration points:** `Chex_EulerPostprocess.cpp`.

<a id="OUT-052"></a>

### OUT-052 · Heat-solver outputs
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:** For `chex_heat`:
  - per-component and per-box-side conductive heat flow Q = −∫k∇T·n dA (from the discrete flux used in the residual), plus its max flux and area-averaged wall temperature;
  - a heat history CSV per linear-solver or MG cycle (residual, convergence factor);
  - a surface file or CSV with q_n and T per wall face;
  - a global energy balance (Σ Q over all boundaries + sources ≈ 0);
  - **exit status 2 when not converged** (today it is 0 even when not converged, which is inconsistent with `chex_euler`).

  Tests: 1D slab conduction gives the exact Q; the balance closes to the solver tolerance.
- **SU2 reference:** `CHeatSolver::Heat_Fluxes`, `Set_Heatflux_Areas` (`SU2_CFD/src/solvers/CHeatSolver.cpp`); `CHeatOutput.cpp` (`TOTAL_HEATFLUX`, `MAXIMUM_HEATFLUX`, `AVG_TEMPERATURE`).
- **Chex integration points:** `app/chex_heat.cpp`, the heat solver (`src/solvers/...heat`), `docs/user/configuration/heat.md`, `docs/user/troubleshooting.md`.

<a id="OUT-053"></a>

### OUT-053 · Buffet and separation sensors
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** Navier–Stokes solver (physics agent)
- **What to implement:** The Kenway–Martins separation sensor S = (1/S_ref)∫ H(−u·u∞; k, λ) dA, with a smooth Heaviside on the skin-friction direction (`sharpness`, `offset`), as a history field and surface field. Optional for Euler as a "reverse flow at the wall" indicator, which is meaningless for inviscid flow, so gate it on NS.
- **SU2 reference:** `CNSSolver::Buffet_Monitoring` (`SU2_CFD/src/solvers/CNSSolver.cpp`), `BUFFET` history field, `BUFFET_K`, `BUFFET_LAMBDA`.
- **Chex integration points:** the future NS wall shear on cut faces.

### G. Scripts and workflows

<a id="OUT-054"></a>

### OUT-054 · Case runner and run management tool
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Machine-readable output manifest
- **Depends on (IDs):** [OUT-007](#OUT-007)
- **What to implement:** A standard-library tool `tools/chex_run.py` (promoted from `tests/python/chex_run.py`), with these subcommands:
  - `run CASE.toml [--np N] [--launcher "mpirun -np {np}" | srun] [--set ...] [--output-dir DIR] [--kokkos-...] [--log run.log]`: builds the command, captures stdout and stderr to a log while echoing, records the exit status and wall time in `DIR/run.json`, and maps exit codes to meanings (0 ok, 2 not converged, 3 defective, 4 stopped);
  - `matrix CASE.toml --param euler.free_stream.alpha=0:2:10 --param euler.free_stream.mach=[0.7,0.8]`: a Cartesian product of `--set` overrides, each in its own output dir, run sequentially, with `--jobs` concurrency on a node, or emitting a SLURM array script;
  - `collect DIR... -o table.csv`: reads each run's manifest, final loads row and statistics into one table;
  - `resume`: reruns failed or incomplete entries from their checkpoints.

  Python 3.8+, no dependencies. Tests: a matrix run on the tiny sphere tutorial produces the collected table; the exit-code mapping.
- **SU2 reference:** `SU2_PY/parallel_computation.py`, `SU2_PY/SU2/run/interface.py` (`CFD`, `DEF`, `DOT`, `SOL` wrappers with MPI command templates `SU2_MPI_COMMAND`), `SU2_PY/SU2/io/state.py` (`State` bookkeeping), `SU2_PY/SU2/util/mp_eval.py`.
- **Chex integration points:** `tools/`, `tests/python/chex_run.py`, `docs/user/programs.md` and a new workflow page. It relies on `--set`, `--output-dir` and the resolved-config output already present.

<a id="OUT-055"></a>

### OUT-055 · Polar and Mach sweep driver
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Case runner and run management tool, Checkpoint metadata for continuation
- **Depends on (IDs):** [OUT-061](#OUT-061), [OUT-054](#OUT-054)
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-036](03-boundary-conditions-unsteady-motion.md#BND-036). Master-backlog rating **P1 / M**. Cut-cell mesh is alpha-independent: warm-started sweeps are cheap.
- **What to implement:** `tools/chex_polar.py CASE.toml --alpha -2:0.5:8 [--mach 0.8] [--beta 0] [--np N] -o polar.csv`, with sweep types alpha, beta, Mach and a Mach ramp at fixed CL (with the target-lift mode).

  **Mesh reuse and warm start:** the first point runs normally and writes a checkpoint. Each next point restarts with `euler.checkpoint.input = previous.chk` and `--set euler.free_stream.alpha=...`. The checkpoint restores the mesh and state while the BCs come from the input, which Chex already supports, so no re-cutting or re-meshing is needed.

  **Point ordering:** the sweep starts from the middle (α≈0) and goes outward in both directions for robustness.

  **Retries:** on failure (exit 2 or divergence), retry from the nearest converged neighbour with a lower CFL (`--set` override list `--fallback`).

  **Adapted meshes:** optionally `--adapt-first` runs `chex_adapt` at the design point and reuses `leaves_out` via `adapt.leaves_in` for all points, or `--adapt-each` per point.

  **Output:** one row per point with all loads columns, statistics standard deviations, convergence flags, and (if `--xsensit`) dCL/dα, dCD/dα and dCM/dα from the adjoint.

  **Plots:** CL–α, drag polar, CM–α, using matplotlib only if available.

  Tests: a 3-point sweep on the NACA0012 explicit case; restart-chain correctness (the point's result is independent of warm versus cold start within tolerance).
- **SU2 reference:** `SU2_PY/compute_polar.py`, `SU2_PY/SU2/util/polarSweepLib.py` (`setPolaraType`: alpha list, beta, Mach ramp; `polarCtrl.in`).
- **Chex integration points:** `tools/`, `src/io/Chex_FlowCheckpoint.cpp` (verify that restarting with a different free stream is allowed and documented: "Boundary conditions, free stream ... come from the input file"), `adapt.leaves_in`/`leaves_out`. Add a tutorial page in `docs/user/tutorials`.

<a id="OUT-056"></a>

### OUT-056 · Derivative-enhanced polars
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Polar and Mach sweep driver
- **Depends on (IDs):** [OUT-055](#OUT-055)
- **What to implement:** With `--xsensit`, store dJ/dα and dJ/dM at each point and build a cubic Hermite interpolant of CL(α), CD(α) and CM(α) (and bilinear-Hermite over (M, α) for 2D sweeps). Report the interpolated polar on a fine grid, flag points where the finite difference of neighbours disagrees with the adjoint derivative (a convergence or nonlinearity indicator), and estimate CL_max and the drag-divergence Mach from the interpolant. This needs half the points of a plain polar for the same accuracy; no equivalent exists in SU2's tooling. Tests: on an analytic CL(α) synthetic dataset, the Hermite interpolation error is below the linear error.
- **SU2 reference:** none (SU2 `compute_polar.py` is value-only).
- **Chex integration points:** `tools/chex_polar.py`, the `adjoint.xsensit` CSV.

<a id="OUT-057"></a>

### OUT-057 · Finite-difference verification script
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Case runner and run management tool
- **Depends on (IDs):** [OUT-054](#OUT-054)
- **Duplicate of:** [ADJ-001](04-adjoint-design-adaptation.md#ADJ-001) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** `tools/chex_fd_check.py CASE.toml --param euler.free_stream.alpha --step 1e-3 --scheme central|forward|complex-step-not-available`. It:
  1. runs the base case with `adjoint.xsensit = true`;
  2. runs ± perturbations (warm-started from the base checkpoint and converged tighter: tolerance 1e-13 or `--set` Newton);
  3. compares the FD derivative of every functional and load column with the xsensit total;
  4. reports relative errors and a step-size study (Richardson: steps h, h/2, h/4 showing the truncation versus round-off V-curve).

  Shape linearization (`[linearization]`) is handled through a surface-perturbation mode: displace geometry via `chex_surface.py convert --deform` with ε·bump and compare with the linearization CSV dotted with the bump. Tests: on the 2D supersonic vortex pressure functional, agreement to 1e-5.
- **SU2 reference:** `SU2_PY/finite_differences.py` (`SU2.eval.gradients.findiff`), `SU2_PY/direct_differentiation.py`.
- **Chex integration points:** `tools/`, `tools/chex_surface.py` (`--deform`), `adjoint.output.xsensit_csv`, `linearization.output`. Overlaps with the adjoint agent's verification needs; the script is in this scope.

<a id="OUT-058"></a>

### OUT-058 · Parameter studies and sampling plans
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Case runner and run management tool
- **Depends on (IDs):** [OUT-054](#OUT-054)
- **What to implement:** Add `--doe lhs|sobol|grid --samples N --param name=lo:hi ...` to `chex_run.py matrix`. Latin hypercube with maximin (stdlib `random` with a seed) and a scrambled Sobol sequence (a small pure-Python implementation). Output a design table and a collected results table (inputs plus outputs), ready for surrogate fitting (ML hooks). Tests: LHS stratification property; reproducibility with the seed.
- **SU2 reference:** `SU2_PY/SU2/util/lhc_unif.py`.
- **Chex integration points:** `tools/chex_run.py`.

<a id="OUT-059"></a>

### OUT-059 · Post-process-only program from a checkpoint
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:** A `chex_post CASE.toml --checkpoint flow.chk` program (or `chex_euler --postprocess-only`). It:
  1. loads the checkpoint mesh and state on any rank count;
  2. evaluates the residual once (to get wall fluxes and the residual field);
  3. writes every requested output with the **current** input's settings: loads with new reference values or moment centres, line loads, sections, sensors and probes, custom outputs, surface and volume files with new field selections, the forces breakdown;
  4. without iterating the solver.

  This lets users change reference quantities, add probes, or re-slice after an expensive run, which is SU2_SOL's role. Also add `--adjoint` to run only the adjoint and xsensit on a converged checkpoint. Safety: refuse settings that change the discrete problem (gamma, order, flux) unless `--allow-different-scheme`, because the wall flux would then not be the converged one. Report the residual norm, so the user sees whether the state is converged under the current scheme. Tests: post-only loads equal the original run's final row bit-for-bit (same scheme, same ranks), and to round-off across rank counts.
- **SU2 reference:** `SU2_SOL/src/SU2_SOL.cpp` (`CBaselineOutput`), `SU2_PY/SU2/run/interface.py` `SOL`, `SU2_PY/merge_solution.py`.
- **Chex integration points:** new `app/chex_post.cpp` (or a mode in `app/chex_euler.cpp`), `src/io/Chex_FlowCheckpoint.cpp`, `src/driver/Chex_MeshAcquisition.cpp`, `Chex_EulerPostprocess`. Needs the exact topology for surface and volume files, which is not stored in the checkpoint, so re-derive it from the mesh file (check that the HDF5 mesh holds enough to rebuild wall polygons; otherwise re-cut the geometry, which needs the geometry file present).

<a id="OUT-060"></a>

### OUT-060 · Start from a solution on a different mesh
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **Duplicate of:** [MSH-026](05-meshing-parallel-io-infrastructure.md#MSH-026) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** `[euler.initial_from] checkpoint = "coarse.chk"`, a different mesh than the one being built: a finer `max_level`, a different refinement box, a `leaves_in` mesh, or a slightly different geometry.

  **Transfer:** a conservative octree transfer reusing `chex_adapt`'s transfer phase. Fine from coarse is prolongation with the coarse region's gradient (limited); coarse from fine is a volume-weighted average.

  **Cut cells:** match by containing leaf and fluid region. When a target region's centroid lies in no source fluid region (geometry changed), fall back to nearest-region sampling or the free stream, and count and report such cells.

  The cycle number restarts at 0 (it is a new mesh). History appends are disabled. Record the source checkpoint in the manifest.

  Use cases: mesh-convergence studies (each mesh starts from the previous one), polar warm starts after re-adaptation, and moving from a coarse exploratory run to a production mesh. Tests: a transfer of a uniform state is exact; a linear field is exact under linear prolongation away from walls; the run converges in fewer cycles than from the free stream on NACA0012.
- **SU2 reference:** SU2 has no general mesh-to-mesh interpolation in the main code (restarts require the same mesh). This is a capability Chex can offer that SU2 lacks.
- **Chex integration points:** `app/chex_adapt.cpp` transfer code (extract it into a library function, for example `src/solvers/adaptation/Chex_SolutionTransfer.{H,cpp}`), `src/driver/Chex_FlowInitialization.cpp`, `src/io/Chex_FlowCheckpoint.cpp`. Under MPI, source and target partitions differ, so the transfer needs a parallel key-based redistribution. The adapt code presumably handles this already; verify.

<a id="OUT-061"></a>

### OUT-061 · Checkpoint metadata for continuation
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Store in the checkpoint header (the small `flow.chk` file):
  - the free stream (Mach, alpha, beta, rho, p) used;
  - the reference values;
  - the target-lift state (alpha and dCL/dα);
  - the last loads row and residual;
  - the input-file hash and Chex version.

  On restart, print a clear notice when the free stream differs ("restarting at alpha=3.0 from a state converged at alpha=2.5"), which is legitimate for polars but otherwise a common user error. `--strict-restart` makes a mismatch an error. Also let `chex_polar.py` and the target-lift mode continue from the stored alpha (`euler.free_stream.alpha = "from_checkpoint"`). Tests: round-trip of the metadata; the warning is printed. Coordinate the format change with the restart and file-format agent.
- **SU2 reference:** `CFlowOutput::WriteMetaData` (`ITER`, `AOA`, `SIDESLIP_ANGLE`, `DCD_DCL_VALUE`, `DCMZ_DCL_VALUE`); `CConfig` reading `RESTART_ITER` from metadata.
- **Chex integration points:** `src/io/Chex_FlowCheckpoint.{H,cpp}`, `src/io/Chex_FlowCheckpointConfig.H`, `src/driver/Chex_FlowInitialization.cpp`.

<a id="OUT-062"></a>

### OUT-062 · History plotting and live monitor
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Machine-readable output manifest
- **Depends on (IDs):** [OUT-007](#OUT-007)
- **What to implement:** `tools/chex_plot.py history.csv [--fields res_int_density all_CL] [--log] [--follow] [-o conv.png]`, with these modes:
  - plot convergence (residuals log-scale, loads linear) from any Chex CSV (history, loads, sensors, adapt history, iterations);
  - `--follow` re-reads the CSV every few seconds (rows are flushed already);
  - `--compare run1/ run2/` overlays runs;
  - `--adapt` plots adaptation error versus regions (reuse `cases/verification_validation/adjoint_adaptation/chex_adaptation_plots.py`).

  Matplotlib is optional: without it, print a terminal sparkline and summary table, keeping the stdlib-only promise. Tests: header parsing and field selection, with the plotting mocked like `Chex_AdaptationPlotsTest.py`.
- **SU2 reference:** `SU2_PY/SU2/util/plot.py` (`write_plot`, tecplot and CSV history plotting).
- **Chex integration points:** `tools/`, the adaptation plots module (move it to `tools/`).

<a id="OUT-063"></a>

### OUT-063 · Surface tool: multi-rank and VTKHDF input
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **What to implement:** Teach `chex_surface.py` to read a `.pvtp` manifest (concatenating the pieces, as `chex_cutplane.py` already does for `.pvtu`) and the binary appended or compressed encodings Chex writes. It should also read the Cartesian `wall_csv` (once it exists) and the strand `wall_csv`. This removes the "merge in ParaView first" step. Optionally read a VTKHDF surface if h5py is installed. Tests: a 2-rank sphere surface gives the same `.triq` as a 1-rank one after sorting.
- **SU2 reference:** `SU2_PY/merge_solution.py` (merging partitioned outputs).
- **Chex integration points:** `tools/chex_surface.py`, `tests/python/Chex_SurfaceToolsTest.py`.

<a id="OUT-064"></a>

### OUT-064 · Cut-plane tool fixes and exact in-solver slices
- **Priority:** P1 (high)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** none
- **What to implement:**
  1. **Bug fix (days).** `chex_cutplane.py` stops on interleaved cut and uncut cells because the face-stream start is `f_begin = max(0, faceoffsets[i-1])`, which is wrong when the previous cell is not a polyhedron. Track a running polyhedron face-stream cursor instead. Add a test with an interleaved multi-cell VTU.
  2. **Non-convex sections.** Slice each cut polyhedron by clipping each of its faces against the plane and chaining the resulting segments into loops (holes allowed), which is robust for non-convex fluid regions. Alternatively triangulate the faces and use marching triangles.
  3. **In-solver slice output.** `[[euler.slice]] origin, normal, fields, output = "slice_y0.vtp", interval`. Slice the exact topology the writer already holds, so no `.vtu` round trip is needed, and get exact cut-cell sections for free. For axis-aligned planes, use face sets (the plane snapped to faces) for perfectly exact sections.

  Tests: the sphere example from the docs (currently documented as failing) works.
- **SU2 reference:** SU2 does not slice in-solver (users use ParaView); see `SU2_PY` mesh helpers only.
- **Chex integration points:** `tools/chex_cutplane.py`, `tests/python/Chex_CutplaneToolsTest.py`, `src/io/Chex_VTK.cpp` / `Chex_VTKTopology.H` (polyhedron topology), `docs/user/postprocessing.md` (remove the "this release stops" caveats).

<a id="OUT-065"></a>

### OUT-065 · Grid-convergence study tool
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Case runner and run management tool
- **Depends on (IDs):** [OUT-054](#OUT-054)
- **What to implement:** Generalise `chex_onera_m6_study.py`'s `apparent_order` and analysis into `tools/chex_gci.py`. Inputs are a set of runs (or an adapt history) with N (regions) and J; the tool computes the observed order p from three meshes, the Richardson extrapolation J_∞, and the Roache GCI with safety factor 1.25 (or 3 for two meshes). It handles the non-uniform refinement ratio r = (N1/N2)^{1/d} of octree meshes, and plots J against N^{−p/d}. For adapted sequences, compare the Richardson estimate with the adjoint-corrected functional and error bars. Tests: synthetic J = J∞ + C h^p recovers p and J∞.
- **SU2 reference:** none (Chex leads; SU2 has no such tool).
- **Chex integration points:** `tools/`, `cases/verification_validation/onera_m6/chex_onera_m6_study.py`, adapt history CSVs.

<a id="OUT-066"></a>

### OUT-066 · Experimental-data comparison tool
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** In-solver exact surface Cp sections
- **Depends on (IDs):** [OUT-019](#OUT-019)
- **What to implement:** `tools/chex_compare.py sections/*.csv --experiment exp.csv --stations ...`. It overlays section Cp against experimental data (generalising `chex_onera_m6_cp_compare.py`), computes RMS differences per station, and writes a summary table and figures. Include a small built-in library of standard datasets (ONERA M6 Schmitt–Charpin, already referenced; RAE 2822 inviscid comparisons). Tests: a known dataset loads and the metrics are computed.
- **SU2 reference:** SU2 tutorials ship experimental data with the cases (`TestCases/tutorials`); there is no generic tool.
- **Chex integration points:** `tools/`, `cases/verification_validation/onera_m6/*`.

<a id="OUT-067"></a>

### OUT-067 · HPC job templates
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** S (days)
- **Depends on:** Case runner and run management tool
- **Depends on (IDs):** [OUT-054](#OUT-054)
- **What to implement:** `chex_run.py jobscript --scheduler slurm|pbs --nodes N --gpus-per-node G --time 12:00:00 CASE.toml`. It writes a batch script with the right Kokkos device binding (`--kokkos-map-device-id-by=mpi_rank`), `CUDA_VISIBLE_DEVICES` handling, a pre-kill signal (`#SBATCH --signal=B:TERM@300`, paired with the graceful-stop item), automatic resubmission from the checkpoint for multi-day runs, and the output dir. Documented examples for common GPU clusters.
- **SU2 reference:** none (SU2 leaves this to users).
- **Chex integration points:** `tools/chex_run.py`, `docs/user/install.md` (running on threads and GPUs).

<a id="OUT-068"></a>

### OUT-068 · Python config utilities
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [MSH-038](05-meshing-parallel-io-infrastructure.md#MSH-038). Master-backlog rating **P2 / S**.
- **What to implement:** A small `chex` Python package (stdlib only; `tomllib` on 3.11+, with a vendored minimal TOML reader as a fallback) providing:
  - `Case.load(path)`;
  - `case.set("euler.free_stream.alpha", 2.0)`;
  - `case.validate()`, which runs `chex_config --dump-config` and parses its output (or a new `--dump-config=json`);
  - `case.write(path)`;
  - helpers to read history, loads and sensors CSVs into lists of dicts with manifest metadata.

  It is the foundation for the polar, run and FD scripts. Add `--dump-config=json` to `chex_config` and `--help-config=json` for machine-readable key schemas (type, default, description), enabling editor autocompletion and validation. Tests: round-trip load, set, write and validate.
- **SU2 reference:** `SU2_PY/SU2/io/config.py` (`Config`), `SU2_PY/SU2/io/config_options.py`, `SU2_PY/parse_config.py`.
- **Chex integration points:** `app/chex_config.cpp`, `src/parser/Chex_ConfigTable.cpp`, a new `tools/chexpy/` (or `python/chex/`).

### H. API, embedding and coupling

<a id="OUT-069"></a>

### OUT-069 · In-process C++ driver API
- **Priority:** P1 (high)
- **Difficulty:** L (1–3 months)
- **Depends on:** History field registry
- **Depends on (IDs):** [OUT-001](#OUT-001)
- **What to implement:** Factor the program `main`s into a reusable library session object, for example `chex::FlowSession`, with:
  - **Lifecycle:** `FlowSession(ConfigTable, MPI_Comm)`, `build_mesh()`, `initialize()`, `step(n_cycles)` → status, `solve()` (to the convergence criteria), `solve_adjoint(functional)`, `write_outputs()`, `checkpoint(path)`, `finalize()`.
  - **Queries:** `output_names()`, `output(name)` (registry), `wall_faces()` (centroids, normals, areas, component ids; owned faces), `wall_pressure()`, `region_centroids()`, `region_volumes()`, `state()` (a View of conserved variables, owned regions), `residual()`.
  - **Setters:** `set_free_stream(mach, alpha, beta)`, `set_state(View)`, `set_source_term(View)` (user-defined volume source, added to the residual), `set_boundary_state(patch, View)` (a hook for the BC agent's custom BCs).
  - **Callbacks:** `on_cycle(callback)` for user hooks.

  Ownership: MPI communicator injection (a sub-communicator for coupling). Kokkos initialisation must be the host application's responsibility, or guarded with `Kokkos::is_initialized()`.

  The existing apps become thin wrappers, which also reduces duplication across `chex_euler`, `chex_adapt` and `chex_strand_euler` (5,400 lines of app code). Tests: a C++ test that drives a session cycle by cycle and matches `chex_euler` output exactly.
- **SU2 reference:** `SU2_CFD/include/drivers/CDriverBase.hpp` (`Run`, `Finalize`, `GetOutputValue`, `GetMarkerIndices`, `Coordinates`, `Solution`, `Primitives`, `UserDefinedSource`, `SetMarkerCustomDisplacement`); `CSinglezoneDriver` (`Preprocess`, `Run`, `Postprocess`, `Update`, `Monitor`, `Output`); `SU2_CFD/src/python_wrapper_structure.cpp`.
- **Chex integration points:** `src/driver/Chex_Application.{H,cpp}`, `Chex_MeshAcquisition`, `Chex_FlowInitialization`, `src/solvers/time/Chex_EulerSolveSession.{H,cpp}` (already a session-like object, so start there), and all of `app/*.cpp`. GPU: expose device Views but give host mirrors on request. MPI: all calls are collective unless documented.

<a id="OUT-070"></a>

### OUT-070 · Python bindings
- **Priority:** P1 (high)
- **Difficulty:** L (1–3 months)
- **Depends on:** In-process C++ driver API
- **Depends on (IDs):** [OUT-069](#OUT-069)
- **Consolidated:** this is the canonical item for an overlap; also covered by [MSH-051](05-meshing-parallel-io-infrastructure.md#MSH-051), [ADJ-034](04-adjoint-design-adaptation.md#ADJ-034), [BND-065](03-boundary-conditions-unsteady-motion.md#BND-065). Master-backlog rating **P1 / L**.
- **What to implement:** A `chex` Python extension (nanobind preferred over SWIG for C++20, smaller binaries and NumPy and DLPack support), built optionally (`CHEX_ENABLE_PYTHON`), exposing `FlowSession` with Pythonic names:
  - `s = chex.FlowSession("case.toml", comm=MPI.COMM_WORLD, overrides={...})`;
  - `s.step(10)`, `s.solve()`, `s.outputs["all_CL"]`, `s.wall.centroids` (NumPy (n, 3)), `s.wall.pressure`;
  - `s.state` (a host NumPy copy, or a zero-copy view; see the next item);
  - `s.set_free_stream(alpha=...)`, `s.checkpoint(...)`.

  mpi4py interop: accept an mpi4py communicator and convert it with `MPI_Comm_f2c` / `PyMPIComm_Get`. Kokkos initialisation from Python with `chex.initialize(kokkos_args)`, then `finalize` at exit. Packaging: a `pip install` via scikit-build-core, and wheels for CPU-OpenMP builds; GPU builds from source.

  Example scripts mirror `TestCases/py_wrapper`:
  - an alpha sweep in-process (no re-meshing);
  - a custom monitor stopping on user logic;
  - reading wall loads to compute a user metric;
  - imposing a user source term (actuator-disk-like momentum source).

  Tests: pytest under `tests/python` that runs serially and with `mpirun -n 2`.
- **SU2 reference:** `SU2_PY/pySU2/pySU2.i`, `SU2_PY/pySU2/pySU2ad.i`, `SU2_CFD/src/python_wrapper_structure.cpp`, `TestCases/py_wrapper/*` (`custom_source_buoyancy`, `custom_inlet`, `flatPlate_rigidMotion`, `translating_NACA0012`, `rotating_cylinder`).
- **Chex integration points:** a new `python/` directory with CMake (`CMakeLists.txt`, `CMakePresets.json`). The build agent owns CI packaging; this item owns the API design.

<a id="OUT-071"></a>

### OUT-071 · Zero-copy array access (host and device)
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Python bindings
- **Depends on (IDs):** [OUT-070](#OUT-070)
- **What to implement:** Expose Kokkos Views as DLPack capsules (`__dlpack__`, `__dlpack_device__`):
  - host Views give NumPy zero-copy;
  - CUDA and HIP Views give CuPy and PyTorch zero-copy on device, enabling GPU-resident ML inference on solver fields without host transfer.

  Handle the layout (Kokkos LayoutLeft versus LayoutRight; the SIMD layout of `Chex_EulerSIMD.H` may not be a plain strided array, so provide a packed staging View when necessary and document which arrays are true views). Writes through views must be followed by `s.sync()` (halo exchange). Tests: NumPy and CuPy round-trips, with a halo update after a write.
- **SU2 reference:** `CPyWrapperMatrixView`, `CPyWrapperMarkerMatrixView`, `CPyWrapper3DMatrixView` (`Common/include/containers/CPyWrapperMatrixView.hpp`) and `numpy.i` typemaps.
- **Chex integration points:** the Python bindings, `src/solvers/euler/Chex_EulerFields.H` (field storage layout), `src/parallel` (halo exchange).

<a id="OUT-072"></a>

### OUT-072 · Per-cycle Python callbacks
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Python bindings
- **Depends on (IDs):** [OUT-070](#OUT-070)
- **What to implement:** `s.on_cycle(fn, every=10)`, where `fn(session, cycle)` can read outputs and fields, set the free stream, request a stop, or return custom outputs (`{"my_metric": value}`, which are registered into the history and screen). Also a CLI path: `chex_euler case.toml --python-hook hook.py`, embedding the interpreter (optional build), so users customise monitoring without writing a driver.

  GIL and MPI: the callback runs on every rank, and the user is responsible for collective consistency. Provide `session.allreduce` helpers. Overhead guard: skip if `every` does not divide the cycle. Tests: a hook stops at the CL threshold, and a custom output appears in the history.
- **SU2 reference:** the py_wrapper pattern (users write the time loop and call `driver.Run()`, `driver.Output()`, `driver.Monitor()`); there is no callback mechanism inside SU2_CFD.
- **Chex integration points:** the Python bindings, the solve session loop, the registry.

<a id="OUT-073"></a>

### OUT-073 · User-defined source terms and field overrides
- **Priority:** P2 (medium)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** In-process C++ driver API, Device expression evaluator
- **Depends on (IDs):** [OUT-034](#OUT-034), [OUT-069](#OUT-069)
- **Duplicate of:** [PHY-056](01-physics-and-solver-types.md#PHY-056) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** A per-region volume source S(x, U) added to the residual:
  - from the API (a NumPy or device array set by the user each cycle);
  - or from config: `[[euler.source]] region = {box or sphere}, momentum = ["expr_x", "expr_y", "expr_z"], energy = "expr"`, evaluated with the device evaluator (variables: x, y, z, rho, u, v, w, p, volume).

  Use cases: actuator-disk or actuator-line momentum sources (a simpler path than an actuator-disk BC on cut cells), body forces, and coupling (momentum sources from a propeller code). Outputs: the integrated source force (the thrust delivered) as registry fields. Caveats:
  - the source enters the adjoint (the adjoint agent should know; a frozen source is simplest);
  - Newton Jacobian: treat the source as explicit (lagged) unless the user provides a derivative;
  - multigrid: restrict the source as a forcing term.

  Tests: Chex has no periodic BC, so use a constant body force in a closed box, which must give a hydrostatic pressure gradient.
- **SU2 reference:** `CDriverBase::UserDefinedSource` (`TestCases/py_wrapper/custom_source_buoyancy`), `CFVMFlowSolverBase` user-defined source handling; actuator disk in `CEulerSolver::SetActDisk_BEM_VLAD`.
- **Chex integration points:** the residual assembly (`src/solvers/euler/Chex_EulerResidualKernels.H`), multigrid forcing (`src/solvers/multigrid`), Newton (`src/solvers/time/Chex_EulerNewton.cpp`). Coordinate with the BC and physics agents.

<a id="OUT-074"></a>

### OUT-074 · External coupling interface
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** XL (3+ months)
- **Depends on:** In-process C++ driver API, moving or deforming geometry support (geometry/mesh agent)
- **Depends on (IDs):** [OUT-069](#OUT-069)
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-066](03-boundary-conditions-unsteady-motion.md#BND-066), [PHY-078](01-physics-and-solver-types.md#PHY-078). Master-backlog rating **P3 / L**. preCICE adapter on top of the Python/C++ API.
- **What to implement:** A preCICE adapter (`chex-precice`) for surface coupling:
  - **Write:** wall forces per face or per vertex of the input triangulation. Map face pressure to the input surface triangles (the cut wall polygons know their source triangle ids), which gives exact load conservation on the original geometry; preCICE then maps to the structural mesh.
  - **Read:** surface displacements on the input triangulation vertices. Chex re-cuts the geometry (re-meshing is cheap for Cartesian; steady static aeroelastic coupling needs only one re-cut per coupling iteration) and transfers the solution with the different-mesh initialisation item.

  For static aeroelasticity (the most valuable case for steady Euler), provide an in-house loop in Python: `chex_static_aeroelastic.py` with a modal structural model (mode shapes on the surface triangulation, generalised forces f_i = Σ F·φ_i, solved for generalised coordinates q = K⁻¹f with relaxation), iterated to convergence.

  Tests: a flexible plate with a known stiffness against a reference solution.
- **SU2 reference:** `SU2_PY/fsi_computation.py`, `SU2_PY/FSI_tools/`, `SU2_PY/SU2_Nastran/` (modal structural solver), `TestCases/py_wrapper/dyn_fsi`, `deforming_bump_in_channel`; `CDriverBase::SetMarkerCustomDisplacement`, `GetMarkerFlowLoad`.
- **Chex integration points:** the driver API, geometry loading (`src/geometry`), the solution transfer from the different-mesh item, and the source-triangle id provenance of wall faces (check that the cut wall polygons keep the source triangle index; if not, add it). GPU: none special.

<a id="OUT-075"></a>

### OUT-075 · ML data hooks and training-data export
- **Priority:** P3 (low/nice-to-have)
- **Difficulty:** M (1–3 weeks)
- **Depends on:** Case runner and run management tool, Volume output field selection; optionally Python bindings
- **Depends on (IDs):** [OUT-054](#OUT-054), [OUT-031](#OUT-031), [OUT-070](#OUT-070)
- **What to implement:**
  1. **Training-data export:** `euler.output.dataset = "data.h5"` writes per-region feature arrays (centroid, volume, level, wall distance, primitives, gradients, residual, adjoint, limiter, error indicators) and wall-face arrays in a flat, ML-friendly HDF5 or NPZ layout (no VTK topology) with the manifest attached. A `chex_run.py matrix --dataset` collects many runs plus their parameters into one dataset for surrogate models of loads (CL, CD over M, α) and fields.
  2. **In-situ inference** via Python callbacks with DLPack: for example a learned initial condition (`s.set_state`) or a learned adaptation indicator.
  3. **Surrogate-in-the-loop polars:** `chex_polar.py --surrogate gp` picks the next α by uncertainty (active learning), using the derivative-enhanced data.

  Tests: dataset schema and determinism across rank counts (sorted by global key).
- **SU2 reference:** pysu2 NumPy views (`CPyWrapperMatrixView`), the MLPCpp data-driven fluid model (`Common/include/fluid/CDataDrivenFluid.hpp`, physics, another agent), `SU2_PY/SU2/util/lhc_unif.py`.
- **Chex integration points:** `src/io/Chex_HDF5.cpp` (shared HDF5 utilities), `tools/`, the Python bindings.

### I. Documentation and tutorials

<a id="OUT-076"></a>

### OUT-076 · Workflow tutorials
- **Priority:** P2 (medium)
- **Difficulty:** S (days)
- **Depends on:** Polar and Mach sweep driver, Case runner and run management tool, Python bindings (for the last one)
- **Depends on (IDs):** [OUT-054](#OUT-054), [OUT-055](#OUT-055), [OUT-070](#OUT-070)
- **Duplicate of:** [MSH-066](05-meshing-parallel-io-infrastructure.md#MSH-066) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Add `docs/user/tutorials` pages, each with a case in `cases/tutorials/`, a CTest acceptance test (as `Chex_PostprocessAcceptanceTest.py` does), and the expected output figures:
  - "Polar sweep with warm starts" (NACA0012);
  - "Loads, sections and span loading" (ONERA M6, exact sections versus experiment);
  - "Monitoring and convergence criteria" (Cauchy, statistics, windowed averages, stop file);
  - "Custom outputs and probes" (expressions, surface integrals, probe sets);
  - "Near-field signature" (a slender body, line sensors, equivalent area);
  - "Restarting and re-postprocessing" (`chex_post`, different-mesh initialisation);
  - "Driving Chex from Python".

  Mirror SU2's tutorial structure (a case per tutorial with a config, expected results and a short narrative), which is a large part of SU2's usability.
- **SU2 reference:** `TestCases/tutorials/` (one directory per tutorial with configs), the SU2 website tutorials, `TestCases/py_wrapper/`, `TestCases/user_defined_functions/`.
- **Chex integration points:** `docs/user/tutorials/index.md`, `cases/tutorials/`, `tests/python/`, `tools/build_docs.py`.

---

### Summary of item counts

- A. Output system and monitoring: 12
- B. Forces and loads: 16
- C. Surface and volume content: 5
- D. Custom outputs, probes and analysis: 9
- E. Averaging: 3
- F. Specialised physics outputs: 8
- G. Scripts and workflows: 15
- H. API and coupling: 7
- I. Docs: 1

**Total: 76 items.**

Suggested first wave (P1, S or M, no external dependencies):
1. History field registry, then per-equation residuals, solver diagnostics, screen and history configuration, the manifest, Cauchy convergence and graceful stop.
2. Forces breakdown, per-component moment centres, axis systems, monitor outputs in `chex_adapt`, spurious-entropy diagnostics, derived volume fields, wall CSV.
3. History custom expressions, then the device expression evaluator, surface integrals and general probes.
4. Exact sectional loads and in-solver sections, plus the cut-plane fixes.
5. Case runner, then the polar driver; `chex_post`; different-mesh initialisation.
6. The C++ session API, then the Python bindings (long-lead, start design early).
