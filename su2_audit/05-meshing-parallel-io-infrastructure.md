# SU2 vs Chex audit: meshing, geometry, I/O, parallelism and infrastructure

> Part of the [SU2 → Chex gap audit](README.md). Area code **MSH**. Item IDs are stable references used by the master backlog.


Scope: meshing and geometry handling, mesh import/export, partitioning and parallelism (MPI/OpenMP/GPU), wall distance, interpolation between meshes, configuration, output formats and file I/O, restart, build system, testing/regression, CI, documentation, packaging. Physics models, numerical schemes, adjoint/design, boundary-condition treatments and post-processed quantities are out of scope; other audits cover them.

Versions read: SU2 8.6.0 "Harrier" (`SU2/`), Chex 0.1.0 (`chex/`, docs `last_verified` 2026-10/11). Both repositories were read only. Every Chex claim below was checked against `chex/src` and `chex/docs`; where the docs and the code disagree, this says so.

---

## 1. Core differences

### 1.1 The overall picture

The two codes start from opposite ends of the mesh problem.

**SU2 does not generate meshes.** It consumes them. Its geometry layer (`Common/src/geometry/CPhysicalGeometry.cpp`, about 10k lines) reads an arbitrary unstructured mixed-element mesh: tetrahedra, prisms, pyramids and hexahedra, in SU2 ASCII or binary format or in CGNS. Each rank reads a linear slice (`CLinearPartitioner`). ParMETIS then partitions the dual graph (`SetColorGrid_Parallel`), and SU2 redistributes points and elements, builds the median-dual control volumes (`SetControlVolume`, `CEdge`, `CVertex`), matches periodic pairs and builds point-to-point and periodic comms. Its only built-in "meshers" are the `CRectangularMeshReaderFVM` and `CBoxMeshReaderFVM` test generators. Mesh motion and deformation (`Common/src/grid_movement`), multi-zone interfaces (`Common/src/interface_interpolation`, `SU2_CFD/src/interfaces`) and a broad set of output writers (`SU2_CFD/src/output/filewriter`) sit around this core. The infrastructure is broad and mature: Meson build, CI on public GitHub runners with TSan, ASan and aarch64 jobs, CodeQL, a large tolerance-based regression suite, a Python driver API (`pySU2`), Docker images, conda-forge packages and release binaries.

**Chex is a mesh generator first.** It is an exact Cartesian cut-cell octree mesher in the Cart3D style, built on Kokkos and MPI, with solvers attached. Refinement is distributed from the first level on a Peano–Hilbert curve. Corner classification is ray-cast with exact-predicate fallback, and each leaf is cut exactly against the input triangles, so creases survive and the total volume is exact. Coarsening agglomerates sibling sets exactly, ownership cuts snap so that multigrid transfers stay local, and coarse levels telescope onto fewer ranks. Near-body strand meshes are grown with overset connectivity to the octree. Adaptation can be driven by the adjoint, and solution transfer between nested meshes is exact. The infrastructure is deep but narrow:

- TOML configuration with expressions, includes, `--set`, typo rejection, `--help-config` and `--dump-config`
- VTU, VTP, VTKHDF and native HDF5, all parallel, compressed and atomic
- fast parallel HDF5 checkpoints that restart on any rank count
- determinism and rank-count-invariance tests, a memory ledger, a profiler, and a Sphinx documentation set with theory, developer and user pages and ADRs

It accepts **only closed triangulated surfaces** (STL, Cart3D `.tri`/`.triq`, `CHEX_SURFACE`, and `CHEX_POLYLINE` in 2D), and it **cannot import a volume mesh** other than its own HDF5 file.

### 1.2 Verdict on "Chex is more advanced at meshing"

**Mostly true, with a caveat about scope.** Chex leads on everything to do with *generating* meshes, *coarsening* them and *distributing* them on GPUs. SU2 has no mesh generator to compare against. Its agglomeration multigrid (`CMultiGridGeometry`) is heuristic and point-based, while Chex's is exact. Its partitioning needs ParMETIS and a separate redistribution phase, while Chex's SFC partition is built into the mesher. SU2 leads on mesh *generality* and *plumbing*:

- arbitrary external meshes, including body-fitted viscous boundary-layer grids
- periodic connectivity
- wall distance
- mesh-quality metrics
- general non-matching interface interpolation
- restart interpolation onto a different mesh
- mesh deformation
- multi-zone
- CGNS and Tecplot I/O

Some Chex meshing pieces are still serial or replicated and limit scale. Overset connectivity runs on one rank, the strand mesh is replicated, and the anisotropic (directional) octree is built replicated on every rank. These are the meshing items on the roadmap.

### 1.3 Comparison tables

#### Mesh generation and geometry

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Volume mesh generation | None, apart from `CRectangularMeshReaderFVM` and `CBoxMeshReaderFVM` test boxes | Full octree cut-cell mesher (`src/mesh/Chex_Mesher.cpp`) | **Chex leads by a category.** |
| Geometry input | Volume mesh only (SU2, CGNS) | STL (ASCII/binary), Cart3D `.tri`/`.triq` (ASCII/Fortran binary, either endianness), `CHEX_SURFACE`, `CHEX_POLYLINE`; format sniffed from content | The Python `chex_surface.py` converts OBJ/OFF/PLOT3D/VTP. Neither reads CAD. |
| Surface validation and repair | n/a | Watertight, outward, disjoint and degenerate checks with `.diagnostic.vtk`; `tools/geometry` `chex-surface` repairs, closes, remeshes and denoises | **Chex leads.** |
| Component union (overlapping parts) | n/a | `chex_intersect`: exact pierce points, constrained Delaunay, winding-number painting | **Chex leads** (Cart3D `intersect` equivalent). |
| Exactness of embedded boundary | n/a (body-fitted) | Exact clipping of input triangles; filtered predicates on the device with exact host fallback; deterministic welding | **Chex leads.** |
| Refinement criteria | n/a | Min level, curvature (normal spread), primitive density, component levels, boxes, topology and sharp-feature sweeps, cell and memory budgets, strand IGBP points, adjoint adaptation | Missing: proximity/gap refinement, non-box refinement shapes, sizing-field input, error-prioritised budget clamping. |
| Anisotropic refinement | n/a | Directional keys with per-axis 2:1 balance (`Chex_DirectionalMesher.cpp`) | **Replicated on every rank**: a scale limit. |
| Body-fitted near-body layers | Any external BL mesh | Strand meshes (CLOVIS tips, multi-strands, elastic smoothing) with overset | Chex's strand mesh is **replicated**; it cannot import a body-fitted grid. |
| Overset connectivity | Not in SU2 (no overset) | `build_overset_connectivity`: implicit hole cutting, fringe and orphans, **one rank** | Chex leads in kind; must be distributed. |
| Periodicity | Translational and rotational (`CGeometry::MatchPeriodic`, `PreprocessPeriodicComms`) | **None**; `Chex_EulerConfigTables.H` says so explicitly | SU2 leads. |
| Mesh motion and deformation | Rigid, deforming, elasticity, RBF, FFD (`Common/src/grid_movement`) | Fixed-topology linearisation of surface motion for sensitivities only (`Chex_CutLinearization.cpp`) | SU2 leads; for cut cells the equivalent is a re-cut. |
| Mesh quality metrics | Orthogonality, aspect ratio, volume ratio (`ComputeMeshQualityStatistics`) | `volume_fraction_statistics`, `aspect_ratio` and `measure_fraction` fields, LSQ diagnostics, surface quality report | A cut-cell quality report (non-orthogonality, skewness, neighbour volume ratio) is missing. |
| Mesh verification | `CGeometry::TestGeometry` (closure) | `verify_mesh` and `verify_distributed_mesh` face closure with tolerance; `record_digest` rank invariance | **Chex leads.** |
| Multigrid coarsening | Point agglomeration with geometric checks (`CMultiGridGeometry`, `CMultiGridQueue`) | Exact sibling agglomeration with snapped SFC cuts (local transfers) and a telescope onto rank subsets | **Chex leads.** |
| Wall distance | ADT of all viscous wall elements, replicated on every rank (`ComputeViscousWallADT`, `SetWallDistance`) | **None** for the octree (strands have a normalised distance) | Needed before NS/RANS returns. |
| Cell ordering | RCM (`SetRCM_Ordering`) | Hilbert curve order (`parallel.reorder`) | Equivalent or better in Chex. |

#### Mesh import and export

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Native mesh format | SU2 ASCII and binary (read and write: `CSU2ASCIIMeshReaderFVM`, `CSU2BinaryMeshReaderFVM`, `CSU2MeshFileWriter`, `CSU2MeshBinaryFileWriter`) | HDF5 schema v13, written in per-rank parts and read on any rank count (`Chex_HDF5.cpp`) | Both fine for their own data model. |
| CGNS | Read (`CCGNSMeshReaderFVM`, parallel linear read) and write (`CCGNSFileWriter`) | None | SU2 leads. |
| External unstructured volume mesh | Yes (the only input) | No | See §1.4. |
| Volume visualisation | VTU (`CParaviewXMLFileWriter`, MPI-IO single file), legacy VTK, VTM multiblock, Tecplot ASCII and SZPLT, CGNS, CSV | VTU/PVTU (polyhedra), VTKHDF (polyhedra, VTKHDF 2.5), compact and single-precision variants, cached topology, background thread | Chex is faster, smaller and asynchronous; SU2 has more formats. |
| Surface output | VTU, Tecplot, CSV, CGNS, STL | VTP/PVTP wall; Tecplot only through `chex_surface.py` | Chex has no native surface CSV, `.triq` or Tecplot output. |
| Exported topology fidelity | Standard elements | Exact polyhedra drawn from cut facets | **Chex leads.** |

#### Parallelism

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| MPI partitioning | ParMETIS k-way on the dual graph with point and edge weights (`SetColorGrid_Parallel`); linear fallback | Weighted Hilbert/Morton SFC, rebalanced during refinement; cut weight; snapped for multigrid | Chex's choice is right for an octree. A graph partitioner only matters for an unstructured path. |
| Repartitioning | Static | Dynamic during refinement; telescope repartitions coarse levels | **Chex leads.** |
| Halo comms | P2P persistent (`PreprocessP2PComms`, `InitiateComms`/`CompleteComms`) | `GhostPlan`, persistent pinned staging, GPU-aware MPI detection (`MPIX_Query_cuda_support`) | **Chex leads on GPU.** |
| Threads | Hybrid MPI+OpenMP with edge/element colouring (`graph_toolbox.hpp` `colorSparsePattern`, `SetNaturalEdgeColoring`); `SU2_OMP_*` macros | Kokkos OpenMP; count → scan → fill ragged tables; deterministic gathers (no colouring needed) | Chex is deterministic at any thread count; SU2 relies on colouring. |
| GPU | CUDA for sparse linear algebra only (`CSysMatrixGPU.cu`: Jacobi, coloured ILU, quantised block SpMV) | Kokkos CUDA for the mesher's device parts, Euler and adjoint solvers and halo exchange; exact clipping uses host OpenMP | **Chex leads by a wide margin.** HIP/SYCL are untested in Chex. |
| SIMD | `simd::Array` (`vectorization.hpp`) | Host SIMD packet kernels (`<experimental/simd>`), bitwise equal to the scalar path | Comparable. |
| Precision | `enable-mixedprec` (single-precision linear algebra), `enable-singleprec`, quantised blocks | `CHEX_PRECISION=FLOAT`, `CHEX_GRADIENT_PRECISION`, double-double kernels | Different emphases. Mixed-precision linear algebra belongs to the numerics audit. |
| Determinism | Not guaranteed (colouring, reductions) | Thread- and rank-invariant meshes and limiters, tested | **Chex leads.** |
| Profiling | Optional Tracy (`tracy_enable`) | Built-in `ChexProfiler` (nested inclusive/exclusive times, rank min/avg/max), memory ledger | Chex leads, but has no NVTX or Kokkos-Tools regions. |

#### Configuration, output, restart

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Config language | Flat `KEY= value` `.cfg`, around 1000 options (`CConfig.cpp`), `config_template.cfg` | TOML tables, `[constants]` expressions with units, recursive `include`, `--set`, file/line/column errors, typo suggestions, `--help-config`, `--dump-config`, `chex_config` validator | **Chex leads clearly.** |
| Config migration | `SU2_PY/updateHistoryMap.py`, deprecated-option messages | Unknown keys rejected, with no alias or deprecation layer | SU2 leads on backward compatibility. |
| Scripting API | `SU2_PY/SU2/io/config.py`, `pySU2` SWIG driver | None | SU2 leads. |
| Output selection | `OUTPUT_FILES`, `VOLUME_OUTPUT` field groups, `OUTPUT_WRT_FREQ` per file, overwrite or append | Per-file keys, `output.interval`, fixed field sets | SU2 is more flexible. |
| Restart format | Binary or ASCII, field-named header, sorted by global point, MPI-IO (`CSU2BinaryFileWriter`) | HDF5 mesh parts written once plus alternating state parts, atomic rename, any rank count; legacy single-file binary | Chex is faster (benchmarked) and safer. SU2 carries field names. |
| Restart onto a different mesh | `CSolver::InterpolateRestartData` (recursive nearest neighbour with ADT) | Only nested meshes (`SolutionTransfer`) | SU2 leads. |
| Restart compatibility | Field-name matching (e.g. RANS from Euler) | Version-locked (`CHEXFLOW` v3, HDF5 v13, state v5); conserved Euler state only (`Dim+2`) | Needs work before RANS and unsteady solvers land. |
| Atomic files | No | `.tmp` + rename everywhere; main file written last | **Chex leads.** |

#### Build, test, CI, docs, packaging

| Feature | SU2 | Chex | Notes |
|---|---|---|---|
| Build system | Meson + `meson.py` wrapper, `preconfigure.py`, vendored externals (CGNS, METIS/ParMETIS, CoDi, Catch2, TecIO) | CMake ≥ 3.25 presets, submodules (Kokkos, fmt, toml++, HYPRE, predicates); runs on Windows/MSVC | Both are good. Chex has **no `install()` or export targets**. |
| Unit tests | Catch2 (`UnitTests/`) | Custom `Chex_Test.H` harness, fatal-path tests, MPI tests, MMS suites | Chex has deeper coverage of invariants. |
| Regression | `TestCases/{serial,parallel,hybrid}_regression*.py`, `TestCase.py`: hundreds of cases, iteration values to a tolerance, per-architecture references (aarch64) | `tests/golden/run.py` exact-text A/B between two builds plus a few stored references; Python acceptance tests | **SU2 leads** on stored, cross-platform references. |
| Sanitisers | ASan and TSan jobs (`regression.yml`) | ASan and UBSan preset in CI; no TSan | Chex needs TSan for OpenMP. |
| CI coverage | GitHub-hosted, forks run, x86_64 and arm64, CodeQL, code style, release management | Self-hosted Linux only (no forks), GCC 11/13, Clang 17, CUDA build-only (no GPU), docs with warnings as errors | Gaps: GPU execution, Windows, ARM, macOS, forks. |
| Static analysis and formatting | `.clang-format`, `.clang-tidy`, `.pre-commit-config.yaml`, CPPLINT, CodeQL | `.editorconfig`, tab and whitespace checks, `sort_includes.py`, warnings as errors | SU2 leads on tooling. |
| Documentation | External website and tutorials repo; in-repo `Docs/` is minimal; Doxygen | In-repo Sphinx: theory, developer and user pages, ADRs, `code_paths`/`last_verified` front matter, Doxygen, docs CI | **Chex leads** in depth. SU2 leads in hosting and tutorial breadth. |
| Packaging | Release binaries, Docker (`docker/build`, `docker/test`), conda-forge, `pySU2` | Source only; version 0.1.0 is never printed | SU2 leads. |

### 1.4 Should Chex accept external body-fitted or unstructured meshes?

**What it would mean.** Chex's data model is octree-specific by design (`CONTEXT.md`, `docs/dev/mesh/data-model.md`):

- leaves named by `CellKey`
- regions inside leaves
- *implicit* faces encoded by one code byte
- distribution through `HilbertKey` cut points
- coarsening by sibling sets
- the uniform-block fast path in the residual

None of this applies to a general unstructured grid. There are three options, from least to most intrusive:

1. **External near-body grids in overset (recommended first; P2, XL).** Treat an imported body-fitted grid the way strands are treated today: a separate mesh object (`NearBodyMesh`) with its own cell-centred face list. It is overset onto the octree, the octree is refined at its outer boundary (the same mechanism as strand IGBP refinement points, `MesherConfig::refinement_points`), and hole cutting and donor search reuse `build_overset_connectivity` generalised from strand columns to arbitrary cells. This is what the OVERFLOW, Cart3D/OVERFLOW and CREATE-AV Helios workflows do. It brings viscous boundary layers from Pointwise or other meshers without touching the octree core. It needs:
   - a CGNS (and optionally SU2-format) reader
   - an unstructured FV residual for that block only
   - a distributed donor search

   Strands already prove the coupling path, because `Chex_CoupledEuler` exists.
2. **A general unstructured finite-volume path (P3, XL).** Add a second mesh type, `UnstructuredMesh<Dim>`, with explicit faces only and the same `IndexSpace`, `EntityField` and `GhostPlan` machinery, plus a face-explicit Euler residual variant. Partitioning would need a graph partitioner (ParMETIS, PT-Scotch or KaHIP), or an SFC on cell centroids as a cheap first step. Multigrid would need SU2-style agglomeration. This roughly doubles the code base, and it competes with SU2 on SU2's home ground. Do it only if a product need appears.
3. **Export only (P2, M).** Write Chex cut-cell meshes in CGNS (NGON_n/NFACE_n) and OpenFOAM `polyMesh` so that other solvers, including SU2 forks with polyhedral support or OpenFOAM, can consume them. This is cheap and raises Chex's visibility as a mesher. SU2's own `.su2` format cannot hold arbitrary polyhedra, so a direct SU2 export of cut cells is not possible without decomposing them.

The recommendation is 3 now, 1 next, and 2 only on demand. Strands remain the native near-body path. External grids give users their existing body-fitted meshes.

### 1.5 Where Chex clearly leads (keep and protect)

- Exact cut-cell generation, deterministic welding and rank-invariant meshes (`record_digest`)
- Distributed refinement with dynamic SFC rebalancing; snapped cuts that keep multigrid transfers local; telescoping
- Kokkos GPU execution of mesher and solvers; GPU-aware halo exchange with pinned fallback
- Component intersection and surface repair tooling
- TOML configuration with expressions, includes, overrides and typo rejection
- Atomic, compressed, asynchronous, benchmarked I/O (`docs/user/io-performance.md`); restarts that work on any rank count
- A docs-as-code culture: theory, developer and user pages, ADRs and staleness metadata

---

## 2. Roadmap items

Priorities are relative to this scope. Items are grouped by area, but each item stands alone.

### A. Meshing and geometry

<a id="MSH-001"></a>

### MSH-001 · Distributed overset connectivity
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** Distributed strand mesh
- **Depends on (IDs):** [MSH-002](#MSH-002)
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-054](03-boundary-conditions-unsteady-motion.md#BND-054). Master-backlog rating **P1 / L**.
- **What to implement:** `build_overset_connectivity` currently runs on one rank with the complete octree and the replicated strand mesh. Replace this with a distributed algorithm:
  - **Bounding-box exchange:** each rank publishes the axis-aligned boxes of its owned strand columns and octree regions (an all-gather of a few boxes per rank, or an SFC lookup, since octree ownership is already a `DistributionMap`).
  - **Donor search:** each receiver point is routed to the owner rank of the octree leaf containing it, and `OctreePointLocator` runs there. A strand donor search uses a per-rank BVH over owned strand cells plus a rendezvous by SFC key of the query point.
  - **Hole cutting and fringe marking:** these run as iterative halo-exchanged sweeps, with `fringe_layers` rounds of ghost fill.
  - **Donor/receiver lists:** these become send/receive plans in the `GhostPlan` style, so `Chex_OversetTransfer` performs one persistent exchange per stage.

  Keep the serial path as an oracle and test rank invariance of statuses and donors (same digest at 1, 2, 4 and 9 ranks) on the sphere, ONERA M6 and two-body cases. Report orphan counts per rank.
- **SU2 reference:** No overset in SU2. The closest analogues are the distributed donor search in `Common/src/interface_interpolation/CInterpolator.cpp` (`CInterpolator::Determine_ArraySize`, `Collect_VertexInfo`, which gathers donor surface data to all ranks — a pattern to avoid) and `CADTElemClass` for point-in-element search (`Common/src/adt/CADTElemClass.cpp`).
- **Chex integration points:** `src/mesh/Chex_OversetConnectivity.{H,cpp}`, `src/solvers/strand/Chex_OversetTransfer.{H,cpp}`, `src/mesh/strand/Chex_StrandSearch.{H,cpp}`, `src/parallel/Chex_HaloPattern.*`, `src/io/Chex_StrandHDF5.cpp` (multi-rank overset groups). Caveat: the regular-fringe-front and wall-hidden-region rules need neighbour information across ranks, so each needs a ghost layer of statuses.

<a id="MSH-002"></a>

### MSH-002 · Distributed strand mesh
- **Priority:** P1
- **Difficulty:** L
- **Depends on:** none
- **What to implement:** The strand mesh (`StrandMesh`) is replicated on every rank. Partition the columns by an SFC over envelope-facet centroids. Use the same Hilbert machinery as the octree: a `DistributionMap` over a lattice covering the surface bounding box. Columns keep their layers together, since line-implicit solves run along strands. Generation (CLOVIS tips, multi-strand insertion, elastic smoothing) needs ghost columns for the smoothing stencil, and the level loop needs envelope-vertex ghost fills. Provide `StrandIndexSpace` with an owned prefix and ghost tail, and `scatter_strand_mesh` for HDF5 restart. Tests: rank-invariant column digests, and smoothing convergence identical to serial within round-off (or bitwise with deterministic ordering).
- **SU2 reference:** `CPhysicalGeometry::DistributeColoring`, `DistributeVolumeConnectivity` and `DistributePoints` (`Common/src/geometry/CPhysicalGeometry.cpp`) show a redistribution of element connectivity after partitioning.
- **Chex integration points:** `src/mesh/strand/*`, `src/solvers/strand/Chex_StrandEuler*.cpp`, `Chex_StrandLineStructure.cpp`, `src/io/Chex_StrandHDF5.cpp` ("with strands, `hdf5` still needs one rank"), `strand_vtkhdf` output (refused on several ranks today).

<a id="MSH-003"></a>

### MSH-003 · Distributed anisotropic (directional) refinement
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** none
- **What to implement:** `construct_directional_leaves` is a replicated host construction: every rank builds the whole leaf set. Port it to the distributed pattern of `construct_distributed_leaves`:
  - distributed marking
  - per-axis split masks computed on the owner
  - `emit_distributed_refinement` generalised to partial-axis splits
  - per-axis face balance (`directional_face_candidates`) with `LeafKeyAnswerer` probes
  - device marking kernels in place of the host scan of all primitives that overlap the dilated leaf (use `SurfaceBVH` traversal and accumulate normal component ranges per axis)

  Also lift the 14-bit limit on finest level and base cells if keys allow it. Tests: anisotropic digest equal to the replicated version at 1–9 ranks (`chex_mpi_anisotropic_*`), plus memory scaling.
- **SU2 reference:** none (SU2 has no mesher).
- **Chex integration points:** `src/mesh/Chex_DirectionalMesher.{H,cpp}`, `src/mesh/Chex_Mesher.cpp`, `src/base/Chex_CellKey_K.H`; the covered-wall refinement rejection could then be lifted.

<a id="MSH-004"></a>

### MSH-004 · Wall distance field for cut-cell and strand meshes
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **Duplicate of:** [PHY-004](01-physics-and-solver-types.md#PHY-004) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** A `WallDistance<Dim>` service computes, for each region centroid (and optionally face quadrature points and strand-cell centroids), the exact Euclidean distance to the nearest *wall* primitive of the input surface, filtered by component (`[wall_distance] components = [...]`, defaulting to all wall components). Use a device nearest-point query on the existing `SurfaceBVH`: a branch-and-bound traversal with a running minimum, exact point–triangle distance (Ericson's closest-point routine), and Kokkos parallel over regions. Every rank already holds the whole geometry (read on rank 0 and broadcast), so the query is local: no all-gather of wall elements, which is where SU2's design does not scale. For split leaves, measure from the region centroid; also store the nearest-point foot and the triangle id, which later serve wall functions and roughness. Ghost-fill the result. For overset, take the minimum over all bodies. Optionally provide an Eikonal/PDE wall distance (a fast-marching or screened-Poisson approximation) for cases with millions of wall triangles. Outputs: VTU field `wall_distance`; strand `wall_distance.output` already exists. Tests:
  - analytic sphere and plate distances to machine precision
  - rank and thread invariance
  - timing against region count
- **SU2 reference:** `CGeometry::ComputeWallDistance` (`Common/src/geometry/CGeometry.cpp`), `CPhysicalGeometry::ComputeViscousWallADT` and `SetWallDistance` (`Common/src/geometry/CPhysicalGeometry.cpp`), `CADTElemClass::DetermineNearestElement` (`Common/src/adt/CADTElemClass.cpp`), FEM variant in `Common/src/fem/fem_wall_distance.cpp`.
- **Chex integration points:** `src/geometry/Chex_BVH*.H` (add a nearest-primitive query), new `src/mesh/Chex_WallDistance.{H,cpp}` or under `src/geometry`, `src/mesh/strand/Chex_SurfaceDistance.cpp` (unify), VTK plot fields. Needed before Navier-Stokes/RANS returns; the physics audit covers the models themselves.

<a id="MSH-005"></a>

### MSH-005 · Periodic connectivity for the octree
- **Priority:** P2
- **Difficulty:** M (translational), L (rotational)
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-013](03-boundary-conditions-unsteady-motion.md#BND-013). Master-backlog rating **P2 / L**.
- **What to implement:**
  - **Translational:** mark pairs of domain-box sides as periodic (`[[mesh.periodic]] axis = 0`). Neighbour queries wrap lattice coordinates modulo the base grid, so leaf face-neighbour candidate keys (`face_neighbour_candidate_keys`), 2:1 balance probes, ghost-layer probes and face pairing all see wrapped neighbours. Faces across the periodic boundary are ordinary interior faces with a stored translation vector, used by reconstruction stencils, LSQ gradients and overset donor locators. The geometry must be periodic, or not touch the periodic sides. Cut cells at the periodic boundary need the geometry replicated by the shift during clipping (clip against the surface plus its shifted copy, within the buffer band).
  - **Rotational:** requires a cylindrical lattice, which an octree does not have. Defer it, or support it only through overset.

  Tests: a channel or periodic vortex advection, a closed-mesh verification across periodic faces, and rank invariance. The periodic boundary-condition treatment belongs to the BC audit; this item is connectivity.
- **SU2 reference:** `CGeometry::MatchPeriodic`, `PreprocessPeriodicComms`, `PostPeriodicSends`/`PostPeriodicRecvs` (`Common/src/geometry/CGeometry.cpp`), `CPhysicalGeometry::FindUniqueNode_PeriodicBound`; config `MARKER_PERIODIC`.
- **Chex integration points:** `src/base/Chex_CellKey_K.H` (wrap helpers), `src/mesh/Chex_Mesher.cpp` (balance and ghost probes), `src/mesh/Chex_Reconstruction.cpp` (face pairing), `src/mesh/Chex_MeshRecords.cpp` (canonical face order with a shift tag), `src/parallel/Chex_HaloPattern.cpp`, `src/mesh/Chex_Coarsen.cpp` (sibling sets never straddle a periodic boundary, so this is easy), boundary patches (`docs/dev/mesh/boundary-patches.md`).

<a id="MSH-006"></a>

### MSH-006 · Cut-cell mesh quality report
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Add `verify.quality_report = true`, which computes and prints histograms (min, percentiles, max) and writes VTU fields for:
  - (a) volume fraction (exists)
  - (b) face non-orthogonality: the angle between the face normal and the owner–neighbour centroid vector
  - (c) centroid offset or skewness: the distance from the face centroid to the line joining cell centroids, scaled by face size
  - (d) neighbour volume ratio
  - (e) LSQ normal-matrix condition number (`ls_rank` exists)
  - (f) count of regions per leaf above 1 (split cells)
  - (g) tiny-face and tiny-cell counts below thresholds

  Report per component and per refinement level. Output a CSV `mesh_quality.csv`. Tests: known values on a sphere at fixed level; rank invariance of histograms.
- **SU2 reference:** `CPhysicalGeometry::ComputeMeshQualityStatistics` (`Common/src/geometry/CPhysicalGeometry.cpp`); config `WRT_MESH_QUALITY` / volume output group `MESH_QUALITY`.
- **Chex integration points:** `app/chex_mesh.cpp` (summary block), `src/mesh/Chex_Verify.cpp`, `src/io/Chex_VTK.cpp` (`PlotField`), `src/mesh/Chex_VolumeMesh.H` (geometry accessors).

<a id="MSH-007"></a>

### MSH-007 · Proximity / gap refinement
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** A criterion that refines leaves where two surface patches with opposing normals lie within `k` cell widths, such as thin trailing edges, flap gaps and narrow channels. This is where split leaves and poorly resolved gaps arise today. For each leaf touched by the surface, query the BVH for primitives in the dilated box and test whether any pair has normals with a negative dot product below a threshold and separation under `refinement.gap_cells * h`. Optionally use the wall-distance foot points instead. Config: `refinement.gap_cells`, `refinement.gap_max_level`. Tests: a thin plate and a slotted wing to verify the gap is resolved with at least N cells, and that split-leaf counts drop.
- **SU2 reference:** none (meshing).
- **Chex integration points:** `src/mesh/Chex_Mesher.cpp` marking kernel, `src/geometry/Chex_BVH_K.H` (pairwise query), `src/base/Chex_Config.{H,cpp}` (`MesherConfig`), `docs/theory/mesh-refinement.md`.

<a id="MSH-008"></a>

### MSH-008 · Refinement regions beyond boxes; sizing-field input
- **Priority:** P3
- **Difficulty:** S–M
- **Depends on:** none
- **What to implement:** Add `[[refinement.region]]` shapes: `box`, `sphere`, `cylinder`/`frustum` (wakes, jets, rotor disks), `half_space`, and an oriented box with rotation. Each has a `level` and an optional per-axis anisotropic level. Also accept a sizing-field file (a point cloud with target `h`, or a coarse VTU of target levels), interpolated by nearest point and converted to a level target per leaf. Tests: the level set of the shape matches its analytic coverage; budget clamping interacts correctly.
- **SU2 reference:** none. Cart3D's `cubes` uses `preSpec.c3d.cntl` boxes; this extends it.
- **Chex integration points:** `src/base/Chex_Config.*` (`[[refinement.box]]` parser), `src/mesh/Chex_Mesher.cpp` and `Chex_DirectionalMesher.cpp` marking, `tools/chex_auto_inputs.py`.

<a id="MSH-009"></a>

### MSH-009 · Error-prioritised and symmetry-preserving budget clamping
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** `clamp_distributed_marks` keeps a pseudo-random subset when `target_cells` or `max_memory` binds. Replace it with a priority key: criterion strength (curvature spread excess, density excess, distance to the component of interest), with a deterministic hash only as a tie-breaker. Add an optional symmetry mode that ranks mirrored keys together (`refinement.budget_symmetry_axis`). The global order statistic (`global_key_select`) already exists; pass (priority, hash) pairs. Tests: deterministic at any rank count; symmetric marks on a symmetric body.
- **SU2 reference:** none.
- **Chex integration points:** `src/mesh/Chex_Mesher.cpp` (`refinement_budget_order`, `clamp_distributed_marks`).

<a id="MSH-010"></a>

### MSH-010 · Moving-geometry re-cut on a fixed or adapting octree
- **Priority:** P2
- **Difficulty:** XL
- **Depends on:** Distributed overset connectivity (for moving strands), Named-field extensible checkpoint
- **Depends on (IDs):** [MSH-001](#MSH-001)
- **Consolidated:** this is the canonical item for an overlap; also covered by [BND-056](03-boundary-conditions-unsteady-motion.md#BND-056), [PHY-080](01-physics-and-solver-types.md#PHY-080). Master-backlog rating **P2 / XL**. Research-grade; do frames and moving strands first.
- **What to implement:** Cut-cell analogue of SU2 grid movement: a rigid-body (and later prescribed-deformation) surface motion per time step, `[[geometry.motion]] component, translate(t), rotate(t)`, using expressions in time. Each step:
  - transform the component surface and refit the BVH (refit, not rebuild)
  - re-cut only leaves whose dilated box intersects the swept volume (`LeafSetMesher` already re-cuts an explicit leaf set while reusing the surface tree)
  - refine and coarsen along the motion path from a moving refinement band
  - produce "freshly cleared" and "newly covered" region maps for the solver's conservative state update

  `Chex_CutLinearization.cpp` already handles fixed-topology motion analytically and is the starting point for face-velocity terms (GCL). For strand bodies, move the strand mesh rigidly and recompute overset connectivity each step. Tests:
  - volume conservation across a re-cut
  - rank invariance
  - an oscillating aerofoil regression against SU2's `TestCases/unsteady` pitching aerofoil

  The unsteady solver and GCL numerics belong to other audits; this item is the mesh side.
- **SU2 reference:** `Common/src/grid_movement/CGridMovement.cpp`, `CVolumetricMovement.cpp`, `CSurfaceMovement.cpp`; `CGeometry::SetGridVelocity`, `SetRotationalVelocity`, `SetTranslationalVelocity` (`Common/src/geometry/CGeometry.cpp`); config `GRID_MOVEMENT`, `SURFACE_MOVEMENT`, `MOTION_ORIGIN`, `PITCHING_*`, `PLUNGING_*`.
- **Chex integration points:** `src/geometry/Chex_Geometry.cpp` (`transform`), `src/geometry/Chex_BVH.cpp` (refit), `src/mesh/Chex_Mesher.H` (`LeafSetMesher`), `src/mesh/Chex_CutLinearization.cpp`, `src/solvers/adaptation/Chex_SolutionTransfer.cpp` (for the state map).

<a id="MSH-011"></a>

### MSH-011 · Device-side exact clipping
- **Priority:** P3
- **Difficulty:** XL
- **Depends on:** none
- **What to implement:** Exact per-leaf cutting (`build_cut_polytope`) and welding run on host OpenMP even in CUDA builds. Port the polytope clipping to Kokkos device code: a fixed-capacity polygon buffer per leaf with an overflow flag that falls back to the host (as filtered predicates already do), and the predicate filter on the device with uncertified cases deferred to the host. Welding stays sequential per chunk for determinism, or becomes a deterministic parallel union-find with key sorting. Goal: an end-to-end mesher on the GPU with the same `record_digest`. Tests: digest equality between host and device paths on the bunny, sphere and deep fixtures.
- **SU2 reference:** none.
- **Chex integration points:** `src/mesh/Chex_CutCellBuilder.cpp`, `Chex_KeyedClip.cpp`, `Chex_Reconstruction.cpp`, `Chex_ExactClassification.cpp`, `src/geometry/Chex_TriangleIntersection_K.H`.

<a id="MSH-012"></a>

### MSH-012 · Wider cell keys (deeper trees on large domains)
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** The 19-bit-per-axis Morton coordinate limits `finest_level ≤ 18` and `base_cells < 2^(19-finest)`. Far-field domains of 50–100 chords with sub-millimetre wall spacing, or urban and terrain cases, approach this. Offer a compile-time `CHEX_KEY_BITS=128` option: two 64-bit words per key, with the Hilbert transform on 128 bits and radix sort on two passes. Existing HDF5 and checkpoint schemas store a position word and a level word; bump the versions to store wide keys. Tests: the deep fixtures (`tests/fixtures/deep-*.leaves`) extended to level 24+.
- **SU2 reference:** none.
- **Chex integration points:** `src/base/Chex_CellKey_K.H`, `src/mesh/Chex_Hilbert_K.H`, `src/base/Chex_ParallelSort_K.H`, `src/parallel/Chex_DistributionMap.*`, `src/mesh/Chex_PackedCell*.{H,cpp}`, the I/O schemas.

<a id="MSH-013"></a>

### MSH-013 · Human-readable patch and component names
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Patches are named by axis and side, or by integer component id. Allow `[[geometry.component]] id = 2, name = "flap"`, and read names from ASCII STL `solid` names and from `.tri` companion `Config.xml` (Cart3D) where present. Carry names into loads CSV headers, VTP field metadata, the HDF5 `/metadata/component_names` dataset, and refinement and wall-distance selectors (accept a name wherever an id is accepted). Tests: a name round-trip through HDF5 and the checkpoint.
- **SU2 reference:** marker tags (`MARKER_*` string lists in `Common/src/CConfig.cpp`; `CPhysicalGeometry::DistributeMarkerTags`).
- **Chex integration points:** `src/geometry/Chex_Geometry.cpp`, `src/base/Chex_Config.*`, `src/solvers/adjoint/Chex_EulerFunctional.cpp` (column names), `src/io/Chex_HDF5.cpp`.

<a id="MSH-014"></a>

### MSH-014 · CAD geometry input
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** none
- **What to implement:** An optional `CHEX_ENABLE_OCCT` (OpenCASCADE) or EGADS integration in `tools/geometry` that reads STEP/IGES, tessellates watertight per face with curvature-based sizing tied to the planned `max_level`, tags components by CAD body or face group, and writes `.tri`. Keep it outside the core library. Tests: a STEP sphere/box union equals `chex_intersect` of the tessellations.
- **SU2 reference:** none (SU2 also does not read CAD).
- **Chex integration points:** `tools/geometry/src/Formats.cpp`, `docs/user/preprocessing.md`.

<a id="MSH-015"></a>

### MSH-015 · Native readers for more surface formats and compressed inputs
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Add native C++ readers for OBJ, OFF and PLY, which today go only through Python `chex_surface.py convert`. Add transparent gzip input (`.stl.gz`, `.tri.gz`) through zlib, which is already a dependency. Keep content sniffing as now. Tests: round-trip equality with the converter output.
- **SU2 reference:** none.
- **Chex integration points:** `src/geometry/Chex_Geometry.cpp` (`parse`), `tools/chex_surface.py`.

### B. Mesh import and export

<a id="MSH-016"></a>

### MSH-016 · CGNS export of cut-cell meshes and solutions
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Write the volume mesh as CGNS unstructured `NGON_n` and `NFACE_n` elements (polyhedra in 3D, polygons in 2D), built from the same exact facet stream `prepare_vtk` uses. Add `ZoneBC` with one `BC_t` per patch: domain sides plus components, named per the patch-name item. Write `FlowSolution_t` cell-centred fields (`GridLocation=CellCenter`). Use parallel CGNS (`cgp_*` with HDF5 MPI-IO) when available, and per-rank zones otherwise. Config: `output.cgns`, `euler.output.solution_cgns`. Tests: read back with the CGNS Python bindings (`pyCGNS`, or h5py on the CGNS/HDF5 layout); check volume sums against `measure`; check opening in ParaView's CGNS reader.
- **SU2 reference:** `SU2_CFD/src/output/filewriter/CCGNSFileWriter.cpp`, `Common/src/geometry/meshreader/CCGNSMeshReaderFVM.cpp` and `CCGNSElementType.cpp` (element mapping); vendored `externals/cgns`; meson option `enable-cgns`.
- **Chex integration points:** new `src/io/Chex_CGNS.{H,cpp}`, `src/io/Chex_VTKTopology.H` (reuse the topology builder), `CMakeLists.txt` (`CHEX_ENABLE_CGNS`, find or vendor CGNS), `app/chex_mesh.cpp`, `app/chex_euler.cpp`.

<a id="MSH-017"></a>

### MSH-017 · OpenFOAM polyMesh export
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Export `points`, `faces`, `owner`, `neighbour` and `boundary` (plus `cellZones` per refinement level) in OpenFOAM ASCII or binary format. Chex's owner/neighbour face model maps directly onto it. Faces must be sorted internal-first in upper-triangular order, then boundary faces grouped by patch. Implicit faces must be materialised as polygons, including the hanging-node subdivision a 2:1 face needs (the coarse side's face is split into the fine faces, which OpenFOAM's polyhedral cells accept). Run `checkMesh` in a test if OpenFOAM is available; otherwise do a Python parser check of closure. Provides a route to compare against OpenFOAM and raises Chex's profile as a mesher.
- **SU2 reference:** none. `CSU2MeshFileWriter` is the analogue for SU2's own format.
- **Chex integration points:** new `src/io/Chex_OpenFOAM.{H,cpp}`; faces and facets from `VolumeMesh` (`require_exact_topology`).

<a id="MSH-018"></a>

### MSH-018 · Tecplot volume and surface output
- **Priority:** P3
- **Difficulty:** S (ASCII), M (SZPLT through TecIO)
- **Depends on:** none
- **What to implement:** Write `FEPOLYHEDRON`/`FEPOLYGON` zones in Tecplot ASCII (`.dat`) natively, one zone per rank or per component for surfaces. Optionally link TecIO (`CHEX_ENABLE_TECIO`) for binary `.szplt`, with MPI TecIO for parallel. Today only `chex_surface.py` converts wall VTP to Tecplot ASCII.
- **SU2 reference:** `SU2_CFD/src/output/filewriter/CTecplotFileWriter.cpp`, `CTecplotBinaryFileWriter.cpp`; `externals/tecio`; meson option `enable-tecio`.
- **Chex integration points:** `src/io/` (new writer reusing `VtkSnapshot`), `src/driver/Chex_EulerPlotFields.H`.

<a id="MSH-019"></a>

### MSH-019 · Surface solution as Cart3D .triq and CSV
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [OUT-028](06-outputs-postprocessing-workflows.md#OUT-028) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Write the wall solution as a Cart3D `.triq` (input triangle vertices with per-vertex area-weighted averages of wall face values) and as CSV of wall faces (x, y, z, nx, ny, nz, area, component, p, Cp, ...). This allows comparison with Cart3D tools and spreadsheets. Config: `euler.output.wall_triq`, `euler.output.wall_csv`. Tests: integrated force from the CSV equals the loads CSV.
- **SU2 reference:** `SU2_CFD/src/output/filewriter/CCSVFileWriter.cpp` (`SURFACE_CSV`), `CSTLFileWriter.cpp`.
- **Chex integration points:** `src/io/Chex_VTK.cpp` (`write_eb_surface_vtp` data path), `app/chex_euler.cpp`.

<a id="MSH-020"></a>

### MSH-020 · Import of external body-fitted near-body grids (CGNS/SU2) for overset
- **Priority:** P2
- **Difficulty:** XL
- **Depends on:** Distributed overset connectivity, Unstructured near-body FV block, CGNS reader
- **Depends on (IDs):** [MSH-001](#MSH-001), [MSH-022](#MSH-022)
- **What to implement:** A `NearBodyMesh<Dim>` type read from CGNS (unstructured or structured zones) or SU2 native format. Hold cells, explicit faces and boundary patches, with walls flagged by BC name or family. Distribute it by an SFC on cell centroids (or by graph partitioning, see that item). The octree is refined to match spacing at the near-body outer boundary: outer-layer cell centroids become `MesherConfig::refinement_points`, exactly as strand IGBPs are today. Hole cutting uses the input wall surface (the same exact classification) plus implicit hole cutting by cell size. Donor search is distributed through BVHs over owned cells. Interpolation is trilinear or least-squares from the donor stencil. Coupling goes through the same pattern as `Chex_CoupledEuler`. Wall loads integrate on the near-body mesh only, with octree walls hidden (the `wall_hidden_regions` logic exists). Tests: NACA0012 C-grid in an octree, against a pure octree and a pure SU2 solution; ONERA M6 near-body O-grid.
- **SU2 reference:** `Common/src/geometry/meshreader/CCGNSMeshReaderFVM.cpp`, `CSU2ASCIIMeshReaderFVM.cpp`, `CSU2BinaryMeshReaderFVM.cpp`, `CMeshReaderBase.cpp`; `CPhysicalGeometry::Read_Mesh`, `LoadLinearlyPartitionedPoints`, `LoadLinearlyPartitionedVolumeElements`, `LoadUnpartitionedSurfaceElements`; `Common/include/geometry/primal_grid/*` (element types).
- **Chex integration points:** new `src/mesh/nearbody/`, `src/mesh/Chex_OversetConnectivity.*` (generalise `OversetEntity::kind`), `src/solvers/strand/Chex_OversetTransfer.*`, `src/io/Chex_HDF5.cpp` (store near-body groups), `app/chex_strand_euler.cpp` (or a new `chex_overset`).

<a id="MSH-021"></a>

### MSH-021 · CGNS (and SU2-format) volume-mesh reader
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** A parallel reader that gives each rank a contiguous slice of cells (linear partition, as in SU2), reads coordinates on demand by global id via a rendezvous, and maps the element types tetra, pyramid, prism, hexa, NGON/NFACE, tri, quad and the 2D equivalents. It reads BC patches with names. The output is a neutral `ImportedMesh` (cells → nodes, boundary faces → patch) on which near-body or unstructured code builds faces. Also support SU2 ASCII and binary, whose format is simple, so Chex can reuse SU2 test meshes from `TestCases`. Tests: read `QuickStart/mesh_NACA0012_inv.su2` and a CGNS ONERA M6; check total volume, boundary area per patch, and face-closure verification.
- **SU2 reference:** `Common/src/geometry/meshreader/CCGNSMeshReaderBase.cpp`, `CCGNSMeshReaderFVM.cpp`, `CSU2ASCIIMeshReaderBase.cpp`, `CSU2BinaryMeshReaderBase.cpp`; `Common/include/toolboxes/CLinearPartitioner.hpp`.
- **Chex integration points:** new `src/io/Chex_CGNSRead.{H,cpp}` and `src/io/Chex_SU2Mesh.{H,cpp}`, `CMakeLists.txt` (CGNS dependency).

<a id="MSH-022"></a>

### MSH-022 · Unstructured near-body FV block
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** CGNS (and SU2-format) volume-mesh reader
- **Depends on (IDs):** [MSH-021](#MSH-021)
- **What to implement:** A cell-centred, explicit-face finite-volume mesh object with `IndexSpace` and `GhostPlan` from Chex's foundations. Faces are built from cells (sorted node tuples hashed into a `RaggedTable`), with LSQ gradient stencils and a halo built by `derive_halo_pattern`-style probing on global cell ids. The Euler residual reuses Chex's point kernels (fluxes, limiters) over an explicit face loop. This is the minimum that lets an imported near-body grid solve. Multigrid on this block can start with single-grid smoothing inside the overset multigrid. Tests: freestream preservation, and an MMS order of accuracy on an imported hex/prism mesh.
- **SU2 reference:** `Common/src/geometry/dual_grid/CEdge.cpp`, `CPoint.cpp`, `CVertex.cpp`; `CPhysicalGeometry::SetControlVolume`, `SetBoundControlVolume`, `SetEdges`, `SetFaces` (vertex-based dual; Chex would stay cell-centred).
- **Chex integration points:** `src/base/Chex_IndexSpace.H`, `Chex_EntityField.H`, `Chex_RaggedTable.H`, `src/solvers/physics/*`, `src/solvers/reconstruction/*`. Caveat: the existing `EulerResidual` relies on implicit faces and uniform blocks; do not force the unstructured path into it.

<a id="MSH-023"></a>

### MSH-023 · General unstructured mesh path (full solver on imported meshes)
- **Priority:** P3
- **Difficulty:** XL
- **Depends on:** Unstructured near-body FV block, Graph partitioner option, Agglomeration multigrid for unstructured blocks
- **Depends on (IDs):** [MSH-025](#MSH-025), [MSH-022](#MSH-022)
- **What to implement:** Promote the near-body block to a first-class solver mesh: `chex_euler --mesh imported.cgns`, with every BC patch, output writer, checkpoint, adjoint and adaptation hook made mesh-type generic through a small `SolverMesh` concept. This is the cost of competing with SU2 on its home ground. Do it only if users need to run Chex solvers on third-party meshes without an octree.
- **SU2 reference:** the entire `CPhysicalGeometry` pipeline.
- **Chex integration points:** wide: `src/solvers/euler/*`, `src/solvers/time/*`, `src/driver/Chex_MeshAcquisition.*`.

<a id="MSH-024"></a>

### MSH-024 · Graph partitioner option for imported meshes
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** CGNS (and SU2-format) volume-mesh reader
- **Depends on (IDs):** [MSH-021](#MSH-021)
- **What to implement:** For imported unstructured blocks, partition the cell dual graph with ParMETIS (or PT-Scotch or KaHIP to avoid ParMETIS licensing), with vertex weights `wp + we * degree` as in SU2. Use an SFC on centroids as a dependency-free default. Never use this for the octree, where SFC with snapping is better and multigrid-aware. Config: `parallel.partitioner = "sfc" | "parmetis" | "ptscotch"`, `parallel.partition_tolerance`. Tests: edge-cut and imbalance report; rank-invariant results.
- **SU2 reference:** `CPhysicalGeometry::SetColorGrid_Parallel`, `PrepareAdjacency`, `DistributeColoring`; config `PARMETIS_TOLERANCE`, `PARMETIS_POINT_WEIGHT`, `PARMETIS_EDGE_WEIGHT`; `externals/parmetis`, `externals/metis`.
- **Chex integration points:** `src/parallel/` (new `Chex_GraphPartition.*`), `CMakeLists.txt`.

<a id="MSH-025"></a>

### MSH-025 · Agglomeration multigrid for unstructured blocks
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** Unstructured near-body FV block
- **Depends on (IDs):** [MSH-022](#MSH-022)
- **What to implement:** Greedy face-weighted agglomeration that seeds at boundaries (walls first), with aspect-ratio and volume-ratio geometric checks, building coarse explicit faces as sums of fine faces. This mirrors Chex's "exact sums" principle, so coarse geometry is exact. Integrate with `MeshHierarchy` and the telescope. Directional (line) agglomeration for high-aspect-ratio boundary layers.
- **SU2 reference:** `Common/src/geometry/CMultiGridGeometry.cpp` (constructor agglomeration loop, `SetBoundAgglomeration`, `GeometricalCheck`, `SetSuitableNeighbors`), `CMultiGridQueue.cpp`.
- **Chex integration points:** `src/solvers/multigrid/Chex_MeshHierarchy.*`, `src/mesh/Chex_Coarsen.cpp` (concepts only).

### C. Interpolation between meshes

<a id="MSH-026"></a>

### MSH-026 · Restart onto a non-nested mesh (general solution transfer)
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [OUT-060](06-outputs-postprocessing-workflows.md#OUT-060), [ADJ-035](04-adjoint-design-adaptation.md#ADJ-035). Master-backlog rating **P1 / M**.
- **What to implement:** `SolutionTransfer` handles only meshes that *refine* the old one. Add a general transfer for any octree to any octree, for different `max_level`, a different domain, or a moved or changed geometry. Steps:
  - Route each new region's centroid to the old mesh's owner by SFC key on the *old* lattice. The old `DistributionMap` is reconstructible from the checkpoint metadata.
  - Locate the region with `OctreePointLocator` and use the exact `RegionContainment` for split leaves.
  - Interpolate with a limited linear reconstruction from the old cell's LSQ gradient.
  - For points outside the old fluid (newly uncovered), fill from the nearest fluid region by a recursive neighbour diffusion, as SU2 does.

  An optional conservative mode intersects new leaf boxes with old leaves. This is exact and cheap when both meshes share the base lattice, since overlap is then a key-containment test; use the cut volumes for cut leaves. Config: `euler.checkpoint.interpolate = true` (refuse silently mismatched meshes otherwise). Tests:
  - linear fields reproduced exactly
  - conservative mode preserves integrals
  - rank invariance
  - restart of a converged NACA0012 on a level+1 non-nested mesh converges faster than freestream
- **SU2 reference:** `CSolver::InterpolateRestartData` (`SU2_CFD/src/solvers/CSolver.cpp`, recursive nearest neighbour with ADT on local target points); `CADTPointsOnlyClass` (`Common/src/adt/CADTPointsOnlyClass.cpp`).
- **Chex integration points:** `src/solvers/adaptation/Chex_SolutionTransfer.{H,cpp}`, `Chex_RegionContainment.H`, `src/mesh/Chex_OversetConnectivity.H` (`OctreePointLocator`), `src/io/Chex_FlowCheckpoint.cpp`, `src/driver/Chex_FlowInitialization.cpp`.

<a id="MSH-027"></a>

### MSH-027 · Surface-to-surface interpolation for coupling (FSI, CHT, external codes)
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Python bindings (useful, not required)
- **Depends on (IDs):** [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070)
- **Duplicate of:** [BND-067](03-boundary-conditions-unsteady-motion.md#BND-067) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** An interpolation library between Chex's wall facets (exact cut-face fragments) and an external surface mesh: nearest neighbour, isoparametric projection (closest point on the donor element plus barycentric weights), and RBF with Wendland C2 and polynomial augmentation. Provide a conservative load transfer (consistent displacement + conservative force, i.e. transpose of the displacement operator). Use the device BVH for searches. Expose it through the Python API for preCICE-style coupling.
- **SU2 reference:** `Common/src/interface_interpolation/CNearestNeighbor.cpp`, `CIsoparametric.cpp`, `CRadialBasisFunction.cpp`, `CMirror.cpp`, `CInterpolatorFactory.cpp`; `SU2_CFD/src/interfaces/fsi/*`; config `KIND_INTERPOLATION`, `KIND_RADIAL_BASIS_FUNCTION`, `RADIAL_BASIS_FUNCTION_PARAMETER`, `RADIAL_BASIS_FUNCTION_POLYNOMIAL_TERM`.
- **Chex integration points:** new `src/geometry/Chex_SurfaceInterpolation.*`; wall facets from `VolumeMesh`.

### D. Partitioning and parallelism

<a id="MSH-028"></a>

### MSH-028 · Measured-cost load-balancing weights
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** The SFC partition uses static weights: 1 for an uncut leaf, `parallel.cut_weight` (default 2) for a cut one. Add per-category weights measured from the profiler on the actual hardware. Categories: uncut implicit-face region, cut region, split leaf, wall face, overset receiver, strand column. Fit the weights by least squares from per-rank timings of the first N cycles, then optionally repartition once (`parallel.rebalance_after_cycles = 50`) using `redistribute_mesh`, which already exists for the telescope, and solution transfer by key. Report predicted against measured imbalance. Also add multi-constraint awareness (memory against compute) by capping per-rank memory from the memory ledger. Tests: rank-invariant answer after a rebalance; reduced max/mean time on the bunny.
- **SU2 reference:** `PARMETIS_POINT_WEIGHT` and `PARMETIS_EDGE_WEIGHT` in `CPhysicalGeometry::SetColorGrid_Parallel` (static analogue).
- **Chex integration points:** `src/parallel/Chex_DistributionMap.*`, `src/mesh/Chex_MeshRecords.*` (`redistribute_mesh`), `src/base/diagnostics/Chex_Profiler*`, `src/solvers/time/*` session.

<a id="MSH-029"></a>

### MSH-029 · Partition quality report
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Extend `ParallelBuildReport` with per-rank neighbour count, halo regions and faces (ghost/owned ratio), bytes per ghost fill, the number of disconnected pieces per rank's share (SFC pieces can be disconnected across levels), and the surface-to-volume ratio of each partition. Print min, average and max, and write a CSV.
- **SU2 reference:** ParMETIS edge-cut print in `SetColorGrid_Parallel`.
- **Chex integration points:** `src/parallel/Chex_ParallelReport.*`, `src/parallel/Chex_CommunicationLedger.*`.

<a id="MSH-030"></a>

### MSH-030 · AMD HIP and Intel SYCL backends
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** GPU execution in CI
- **Depends on (IDs):** [MSH-055](#MSH-055)
- **What to implement:** Kokkos supports HIP and SYCL, but Chex presets, flags and GPU-aware MPI detection are CUDA-specific (`MPIX_Query_cuda_support`, `nvcc_wrapper`, `Kokkos_ENABLE_CUDA_CONSTEXPR`). Add `hip-release` and `sycl-release` presets. Add ROCm-aware MPI detection (`MPIX_Query_rocm_support`; Open MPI exposes it), and fall back to pinned staging otherwise. Audit `CHEX_USE_GPU` and `CHEX_DEVICE_COMPILE` predicates for CUDA assumptions such as warp size 32, `__CUDA_ARCH__`, and CUDA-only intrinsics in `Chex_DoubleDouble_K.H`. Tests: the full CTest on an MI250/MI300 node. Frontier, LUMI and El Capitan-class systems are AMD.
- **SU2 reference:** `SU2/meson_options.txt` `enable-cuda`, `cuda-arch`; `Common/include/linear_algebra/GPUComms.cuh` (CUDA only; SU2 is narrower).
- **Chex integration points:** `CMakePresets.json`, `CMakeLists.txt`, `src/base/Chex_Gpu.H`, `src/parallel/Chex_Parallel.cpp`, `docs/dev/build-and-ci.md`, `docs/dev/foundations/kokkos-conventions.md`.

<a id="MSH-031"></a>

### MSH-031 · Kokkos-Tools / NVTX profiling regions
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Make `CHEX_PROFILE` scopes also call `Kokkos::Profiling::pushRegion`/`popRegion`, so Nsight Systems, rocprof, Kokkos-Tools (space-time-stack, memory high-water) and Caliper see Chex's phase names. Name every `parallel_for` label consistently. Add a `CHEX_PROFILE_KOKKOS=1` environment switch to avoid overhead. Optionally add a Tracy backend as SU2 does.
- **SU2 reference:** meson option `tracy_enable`, `subprojects/tracy.wrap`, `SU2_ZONE_SCOPED` macros.
- **Chex integration points:** `src/base/diagnostics/Chex_Profiler.H`.

<a id="MSH-032"></a>

### MSH-032 · Hybrid MPI+threads placement guidance and checks
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** At start-up, print (rank 0, and per-node summary) the MPI thread level, OMP thread count, binding (`OMP_PROC_BIND`, `OMP_PLACES`), Kokkos device id per rank, and ranks per node. Warn when several ranks share a GPU without MPS or oversubscribe cores. Add `--kokkos-map-device-id-by=mpi_rank` guidance to the docs. SU2 exposes `-t/--threads` and `--thread_multiple` on its CLI.
- **SU2 reference:** `SU2_CFD/src/SU2_CFD.cpp` (CLI11 `-t`, `--thread_multiple`), `Common/include/parallelization/omp_structure.hpp`.
- **Chex integration points:** `src/driver/Chex_Application.cpp`, `docs/user/install.md` ("Running on threads and GPUs").

<a id="MSH-033"></a>

### MSH-033 · Single-shared-file parallel output (MPI-IO / parallel HDF5)
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Today every rank writes its own `.vtu`, `.vtkhdf` part or HDF5 part, which means N files per output and per checkpoint. At 10k+ ranks this stresses Lustre and GPFS metadata servers and user quotas. Add an option `output.parallel_layout = "parts" | "shared"`:
  - **shared VTKHDF:** a parallel HDF5 (`H5Pset_fapl_mpio`) collective write of one partitioned grid
  - **shared HDF5 mesh and checkpoint:** hyperslab writes at `exscan` offsets
  - optionally, a single VTU with MPI-IO appended binary, as SU2 does (only if VTK's appended-data bug noted in `Chex_VTK.cpp` is avoided)

  Keep "parts" as the default for small runs. Also add an aggregator mode (`output.writers_per_node`) that funnels a node's data to one writer. Tests: bitwise-identical read-back between layouts; restart from the shared layout on a different rank count.
- **SU2 reference:** `SU2_CFD/src/output/filewriter/CParallelFileWriter.cpp` (`OpenMPIFile`, `WriteMPIBinaryData`), `CParaviewXMLFileWriter.cpp`, `CSU2BinaryFileWriter.cpp`.
- **Chex integration points:** `src/io/Chex_HDF5.cpp`, `Chex_HDF5Util.H`, `Chex_VTKHDF.cpp`, `src/io/Chex_FlowCheckpoint.cpp`, `CMakeLists.txt` (detect parallel HDF5; build docs say "a serial HDF5 is enough").

### E. Configuration system

<a id="MSH-034"></a>

### MSH-034 · Configuration deprecation aliases and migration tool
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Because `reject_unread()` stops on unknown keys, renaming a setting breaks every old input file. Add a registry `ConfigTable::rename("old.path", "new.path", since="0.3")` that reads the old key with a warning naming the new one, and `ConfigTable::removed("path", message)` for hard removals. Write a script `scripts/migrate_inputs.py` that rewrites TOML files with the rename table (`format_inputs.py` already parses them). Tests: an old key accepted with a warning; old and new both present is an error.
- **SU2 reference:** `SU2_PY/updateHistoryMap.py`; deprecated-option handling in `Common/src/CConfig.cpp` (`SetConfig_Parsing`, which errors with "option ... deprecated, use ...").
- **Chex integration points:** `src/parser/Chex_ConfigTable.{H,cpp}`, `scripts/format_inputs.py`, the input-file CTest tier (`chex_config` over every shipped `.toml`).

<a id="MSH-035"></a>

### MSH-035 · Machine-readable config schema and generated reference docs
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** `ConfigTable::describing()` already enumerates every setting with type and default. Add `--help-config=json`, which emits JSON Schema (types, defaults, enums from `choice` lists, units, the doc string if one is attached to the accessor call). Use it to:
  - (a) generate `docs/user/configuration/*.md` key tables in the Sphinx build, failing the docs CI if the hand-written tables disagree with the generated ones
  - (b) ship a schema for editor auto-completion (Taplo / Even Better TOML)
  - (c) let Python tools validate inputs without running a binary

  Add an optional `doc` argument to accessors.
- **SU2 reference:** `config_template.cfg` (hand-maintained; Chex can do better by generating), `SU2_PY/SU2/io/config_options.py`.
- **Chex integration points:** `src/parser/Chex_ConfigTable.*`, `app/chex_config.cpp`, `tools/build_docs.py`, `.github/workflows/docs.yml`.

<a id="MSH-036"></a>

### MSH-036 · Structured --dump-config output and config embedded in outputs
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Version and build provenance
- **Depends on (IDs):** [MSH-048](#MSH-048)
- **What to implement:** `--dump-config=toml|json` writes the fully resolved configuration, with expressions evaluated, includes merged and overrides applied. Store this resolved TOML as an attribute in every HDF5 mesh, checkpoint and VTKHDF file (`/metadata/config`), and as a `<!-- -->` comment or `FieldData` string in VTU. Any result file can then be reproduced. Tests: re-running with the dumped file reproduces the golden output.
- **SU2 reference:** SU2 echoes the parsed config to screen at start-up (`CConfig::SetOutput`); restart metadata (`Read_SU2_Restart_Metadata`).
- **Chex integration points:** `src/parser/Chex_ConfigTable.cpp` (`dump`), `src/io/*` writers.

<a id="MSH-037"></a>

### MSH-037 · Dry-run / estimate mode
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** `chex_mesh --dry-run` and `chex_euler --dry-run` run configuration, geometry read and validation, and refinement up to key generation only (no cutting). They report predicted leaf and region counts per level, predicted peak memory (from `MesherMemoryModel` and the solver ledger) per rank and per GPU, and the partition imbalance, then exit. This helps size HPC jobs before queueing them.
- **SU2 reference:** `SU2_CFD -d/--dryrun` (`SU2_CFD/src/SU2_CFD.cpp`, `CDummyDriver`), `Common/src/geometry/CDummyGeometry.cpp`.
- **Chex integration points:** `src/driver/Chex_Application.cpp`, `src/mesh/Chex_Mesher.H` (`construct_leaf_keys` exists), `src/mesh/Chex_MesherMemoryModel.H`.

<a id="MSH-038"></a>

### MSH-038 · Python config and run helpers
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Machine-readable config schema and generated reference docs
- **Depends on (IDs):** [MSH-035](#MSH-035)
- **Duplicate of:** [OUT-068](06-outputs-postprocessing-workflows.md#OUT-068) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** A small `chex` Python package (pure Python) that loads TOML inputs, applies overrides, validates against the schema, launches programs (`mpirun` wrappers that handle `--set`), and parses history and loads CSVs into pandas or numpy. `tests/python/chex_run.py` is a seed. This enables polar sweeps, mesh-convergence studies and parameter scans in a few lines.
- **SU2 reference:** `SU2_PY/SU2/io/config.py`, `SU2_PY/SU2/run/*`, `SU2_PY/compute_polar.py`, `SU2_PY/parallel_computation.py`.
- **Chex integration points:** new `python/chex/`, `tests/python/chex_run.py`, `tools/`.

### F. Output formats and file I/O

<a id="MSH-039"></a>

### MSH-039 · Volume output field selection
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [OUT-031](06-outputs-postprocessing-workflows.md#OUT-031) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** VTU, VTKHDF and VTP outputs write fixed field sets: about 15 mesh fields plus the flow fields. Add `output.fields = ["density", "pressure", "mach", ...]` and named groups (`"mesh"`, `"primitive"`, `"conservative"`, `"residual"`, `"limiter"`, `"adjoint"`, `"quality"`). The default is the current set. This cuts file size and write time for time series: mesh diagnostics like `leaf_id`, `level_x/y/z` and `verification_flags` are rarely wanted in every periodic file. Keep the `.pvtu` array order rule (VTK pairs arrays by position) by generating it from the same selected list (`for_each_cell_array`). Tests: the selection round-trips, and the manifest order matches the pieces.
- **SU2 reference:** config `VOLUME_OUTPUT`, `SURFACE_OUTPUT` (field or group names), `COutput::PreprocessVolumeOutput`, `COutput::PrintVolumeFields` (`SU2_CFD/src/output/COutput.cpp`).
- **Chex integration points:** `src/io/Chex_VTK.cpp` (`for_each_cell_array`), `src/io/Chex_VTKHDF.cpp`, `src/driver/Chex_EulerPlotFields.H`.

<a id="MSH-040"></a>

### MSH-040 · Multiblock / collection files (.vtm, .pvd)
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Write `.pvd` collections for periodic solution series, with real cycle and time values (unsteady later), so ParaView animates physical time rather than file order. Write a `.vtm` multiblock that groups the octree volume, the strand volume, the walls per component and overset status into one openable file. VTKHDF also supports `PartitionedDataSetCollection`/`MultiBlockDataSet` with an `Assembly`, which can replace the `.vtm` in HDF5 builds.
- **SU2 reference:** `SU2_CFD/src/output/filewriter/CParaviewVTMFileWriter.cpp` (zones and markers as blocks); config `OUTPUT_FILES = PARAVIEW_MULTIBLOCK`.
- **Chex integration points:** `src/io/Chex_VTK.cpp`, `src/io/Chex_VTKHDF.cpp`, `app/chex_strand_euler.cpp`.

<a id="MSH-041"></a>

### MSH-041 · Multi-rank strand and coarse-level outputs
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Distributed strand mesh (for strands)
- **Depends on (IDs):** [MSH-002](#MSH-002)
- **What to implement:** `strand_vtkhdf`, `coarse_vtu` and `coarse_eb_vtp` are refused on more than one rank. Write per-rank pieces with manifests, as for the volume VTU. For coarse levels, write each level's rank-local mesh, including telescoped levels from their subset ranks.
- **SU2 reference:** SU2 writes multigrid levels only through `VisualizeControlVolume` (debug), so this is not a strong reference.
- **Chex integration points:** `src/io/Chex_VTK.cpp` (`write_coarse_meshes`), `app/chex_mesh.cpp` (`build_mesh` refusals), `src/mesh/strand/Chex_StrandOutput.cpp`.

<a id="MSH-042"></a>

### MSH-042 · In-situ visualisation and staging (Catalyst 2 / ADIOS2)
- **Priority:** P3
- **Difficulty:** L
- **Depends on:** none
- **What to implement:** An optional `CHEX_ENABLE_CATALYST` that passes the `VtkSnapshot` arrays as Conduit Mesh Blueprint (polyhedral topology) to ParaView Catalyst 2 every N cycles. Users can then run slice, contour and image pipelines in situ, with no volume files at scale. Optionally add ADIOS2 BP5 output for staging and asynchronous I/O on large machines. The asynchronous background-writer infrastructure already exists (`Chex_BackgroundTask.H`).
- **SU2 reference:** none in SU2 core. SU2 has `pySU2` hooks that people use for in-situ coupling.
- **Chex integration points:** `src/io/Chex_VTK.H` (`VtkSnapshot`), `src/base/Chex_BackgroundTask.H`, `app/chex_euler.cpp`.

### G. Restart

<a id="MSH-043"></a>

### MSH-043 · Named-field extensible checkpoint state
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** Checkpoints store exactly `Dim+2` conserved components, and readers accept exactly one version (`CHEXFLOW` v3, state v5). Before RANS, unsteady (time levels n−1, n−2), species or adjoint restarts land, generalise the state files to a list of named datasets (`/state/density`, `/state/momentum`, `/state/energy`, `/state/nu_tilde`, `/state/time_n-1/...`, `/adjoint/<functional>/...`). Each dataset carries attributes: component count, units, and the solver that wrote it. Readers match by name. Missing optional fields are initialised by the solver with a message, as when RANS restarts from Euler. Unknown fields are ignored with a warning. Store the physical time, iteration, CFL and multigrid state too. Tests: Euler → future-RANS restart path; adjoint warm start; round-trip on 1/2/4 ranks.
- **SU2 reference:** `CSolver::Read_SU2_Restart_Binary`, `Read_SU2_Restart_ASCII`, `Read_SU2_Restart_Metadata`, `BasicLoadRestart` (`SU2_CFD/src/solvers/CSolver.cpp`); `CSU2BinaryFileWriter.cpp` (field-name header); config `RESTART_ITER`, `WRT_RESTART_COMPACT`, `READ_BINARY_RESTART`.
- **Chex integration points:** `src/io/Chex_FlowCheckpoint.{H,cpp}`, `src/io/Chex_HDF5.cpp` (state files), `src/io/Chex_FlowCheckpointConfig.H`, `src/driver/Chex_FlowInitialization.cpp`.

<a id="MSH-044"></a>

### MSH-044 · Backward-compatible readers for previous schema versions
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** Named-field extensible checkpoint state
- **Depends on (IDs):** [MSH-043](#MSH-043)
- **What to implement:** HDF5 mesh v13, flow checkpoint v3 and state v5 are read *only* at their own version, with "a file from an earlier schema needs the binary that wrote it". Once users have archives, this hurts. Adopt a policy: read the current and previous major version, through upgrade functions (`upgrade_v12_to_v13`) on the in-memory records. Add a `chex_convert` program for older files. Test version refusal and upgrades (the docs note version refusals are untested).
- **SU2 reference:** SU2 restart readers handle ASCII and binary, with and without metadata (`Read_SU2_Restart_Metadata`).
- **Chex integration points:** `src/io/Chex_HDF5.cpp`, `src/io/Chex_FlowCheckpoint.cpp`, `src/mesh/Chex_MeshRecords.H`, `tests/io/*`.

<a id="MSH-045"></a>

### MSH-045 · Retire or bound the legacy single-file checkpoint
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Without HDF5, the legacy checkpoint gathers the whole mesh on *every* rank: about 2 GB of extra memory per million regions on each rank, measured in `io-performance.md`. Either make HDF5 a required dependency for multi-rank restarts, or rewrite the legacy writer so rank 0 gathers alone, streaming chunk by chunk with `MPI_Gatherv` per block and rank 0 writing sequentially. The reader should scatter by SFC blocks rather than broadcasting all bytes. Tests: memory high-water at 8 ranks bounded by the per-rank share plus a fixed buffer.
- **SU2 reference:** `CSU2BinaryFileWriter.cpp`: every rank writes its slice with MPI-IO at computed offsets; no rank holds the whole state.
- **Chex integration points:** `src/io/Chex_FlowCheckpoint.cpp` (`gather_sorted_records`, `collective_root_action`).

<a id="MSH-046"></a>

### MSH-046 · Restart portability across precision
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** Named-field extensible checkpoint state
- **Depends on (IDs):** [MSH-043](#MSH-043)
- **What to implement:** The legacy checkpoint refuses FLOAT↔DOUBLE. HDF5 converts mesh datasets; make sure state datasets convert too, and add a test (a `float-debug` build reads a double checkpoint). Dimension mismatch stays an error.
- **SU2 reference:** n/a (SU2 restart is always double).
- **Chex integration points:** `src/io/Chex_HDF5.cpp` (state read), `tests/io/Chex_FlowCheckpointTest.cpp`.

### H. Build system and packaging

<a id="MSH-047"></a>

### MSH-047 · CMake install, export targets and package config
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** No `install()` or `export()` exists in any CMakeLists. Add:
  - `install(TARGETS chex chex_parser chex_host chex_intersection chex_strand chex_vtkhdf <programs> EXPORT ChexTargets)`
  - header install that preserves the `<subsystem/Chex_Foo.H>` layout
  - `ChexConfig.cmake` and `ChexConfigVersion.cmake` via `CMakePackageConfigHelpers`, re-finding Kokkos, MPI and HDF5
  - installed `share/chex/` assets (examples, Python tools) and `bin/` programs

  Do this before any packaging. It also lets other codes link the mesher as a library (`find_package(Chex)`). Tests: a CI job that installs and builds a tiny consumer project.
- **SU2 reference:** `meson.build` `install:` directives, `SU2/meson.py` `install` and `--prefix`.
- **Chex integration points:** `CMakeLists.txt`, `src/CMakeLists.txt`, `app/CMakeLists.txt`, `tools/geometry/CMakeLists.txt`.

<a id="MSH-048"></a>

### MSH-048 · Version and build provenance
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** `project(Chex VERSION 0.1.0)` is never surfaced. Generate `Chex_Version.H` at configure time containing the version, `git describe --dirty`, the commit date, the compiler and flags, `CHEX_SPACEDIM`, `CHEX_PRECISION`, the Kokkos backends and architecture, MPI vendor and version, and the HDF5 version. Print a banner from `Chex_Application` (rank 0). Add `--version` to every program. Write the same as attributes in HDF5, VTKHDF and checkpoint files, and as a header comment in CSVs. Tests: `--version` exits 0; the attributes are present.
- **SU2 reference:** SU2 prints a version banner ("SU2 v8.6.0 Harrier") from `CConfig`/driver; `SU2_PY/change_version_number.py`; `.github/workflows/change-version.yml`.
- **Chex integration points:** `CMakeLists.txt` (`configure_file`), `src/driver/Chex_Application.cpp`, `src/parser/Chex_CommandLine.cpp`, `src/io/*`.

<a id="MSH-049"></a>

### MSH-049 · Docker images for users
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** CMake install, export targets and package config
- **Depends on (IDs):** [MSH-047](#MSH-047)
- **What to implement:** The CI images (`.github/ci/Dockerfile.ubuntu` and `Dockerfile.cuda`) are for building. Publish runtime images, `chex:<version>-openmp-mpi` and `chex:<version>-cuda`, with installed binaries and Python tools, through GitHub Container Registry on tag. Add an Apptainer/Singularity definition for HPC sites.
- **SU2 reference:** `docker/build/Dockerfile`, `docker/build/compileSU2.sh`, `docker/test/Dockerfile`, `docker/test/runTests.sh`.
- **Chex integration points:** `.github/ci/`, new `.github/workflows/release.yml`.

<a id="MSH-050"></a>

### MSH-050 · Spack package and conda-forge recipe
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** CMake install, export targets and package config, Version and build provenance
- **Depends on (IDs):** [MSH-047](#MSH-047), [MSH-048](#MSH-048)
- **What to implement:** A Spack `package.py` with variants `+mpi +openmp +cuda cuda_arch=... +hdf5 +hypre dim=2|3 precision=double|float`, depending on the Spack `kokkos` package or vendoring it. HPC centres expect Spack. A conda-forge feedstock covers the CPU OpenMP+MPI build for workstation users. The Kokkos submodule build must be switchable to an external Kokkos (`find_package(Kokkos)` first). Check how `tpls/` submodules interact with packagers; distributions dislike vendored libraries.
- **SU2 reference:** SU2 is packaged on conda-forge (`su2` feedstock) and ships release binaries (`.github/workflows/release-management.yml`).
- **Chex integration points:** `CMakeLists.txt` (external Kokkos, fmt and toml++ options), `tpls/`.

<a id="MSH-051"></a>

### MSH-051 · Python bindings for mesher and solver
- **Priority:** P2
- **Difficulty:** L
- **Depends on:** CMake install, export targets and package config
- **Depends on (IDs):** [MSH-047](#MSH-047)
- **Duplicate of:** [OUT-070](06-outputs-postprocessing-workflows.md#OUT-070) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** nanobind (or pybind11) bindings that expose:
  - (a) `Geometry` construction from numpy vertices and triangles
  - (b) `MeshGenerator.build(config_dict)`, returning a mesh handle with numpy views of region centroids, measures, face lists, patch ids and levels (zero-copy from host mirrors)
  - (c) the HDF5 and VTK writers
  - (d) a solver session with `step()`, field get/set and wall-data access, for coupling and custom drivers

  Distribute it as a pip wheel (CPU build) via scikit-build-core and cibuildwheel. The mesher-as-library use case alone (generate cut-cell meshes from Python for ML datasets or optimisation loops) is valuable.
- **SU2 reference:** `SU2_PY/pySU2/pySU2.i`, `pySU2ad.i` (SWIG), meson option `enable-pywrapper`; `TestCases/py_wrapper/`.
- **Chex integration points:** new `python/` and `bindings/`, `src/driver/*` (session API), `src/mesh/Chex_Mesher.H`.

<a id="MSH-052"></a>

### MSH-052 · External-dependency build switches (use system Kokkos, fmt, toml++)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Options `CHEX_USE_EXTERNAL_KOKKOS`, `_FMT` and `_TOMLPP` (default OFF) that call `find_package` instead of `add_subdirectory(tpls/...)`. Validate the Kokkos backend against Chex options: for example, refuse a Kokkos built without OpenMP when `CHEX_ENABLE_OPENMP=ON`. This is needed for Spack, for site-installed Kokkos on supercomputers, and to share Kokkos with other libraries in coupled applications.
- **SU2 reference:** SU2's meson `dependency()` with vendored fallbacks (`meson.build`, `externals/`).
- **Chex integration points:** `CMakeLists.txt`.

<a id="MSH-053"></a>

### MSH-053 · Release process
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** Version and build provenance
- **Depends on (IDs):** [MSH-048](#MSH-048)
- **What to implement:** Semantic versioning, `CHANGELOG.md` through release-drafter labels, tagged releases with source tarballs that include submodules (`git archive` does not include them; use `git-archive-all` or a CI step), and binary artefacts for Linux x86_64 OpenMP+MPI. State a backward-compatibility policy for config keys and file schemas, tied to the deprecation and reader items.
- **SU2 reference:** `.github/release.yml`, `.github/release-drafter.yml`, `.github/workflows/release-management.yml`, `.github/workflows/change-version.yml`.
- **Chex integration points:** `.github/workflows/`, `docs/`.

### I. Testing and regression infrastructure

<a id="MSH-054"></a>

### MSH-054 · Tolerance-based stored-reference regression suite
- **Priority:** P1
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** The golden harness (`tests/golden/run.py`) compares exact text between two builds. That is ideal for refactors, but it cannot catch a regression that both builds share, and stored references work only for build-independent reports. Add a SU2-style suite:
  - each case lists a config, `--set` overrides that shorten it, and the monitored quantities: residual norms at iteration N, CL/CD, region counts, `record_digest`, wall-distance stats
  - stored reference values with a relative tolerance
  - optional per-architecture or per-compiler reference overrides (x86_64, aarch64, CUDA)
  - a `--update-references` mode that writes a diff for review

  Run a short tier on every PR and the full tier nightly. Mesh outputs (counts, digest) should be exact even across compilers; that is a strong property to assert. Solver values get tolerances. Cover all `cases/verification_validation/*` and the showcase meshes (mesh only).
- **SU2 reference:** `TestCases/TestCase.py` (`TestCase.run_test`, `run_filediff`, `test_vals`, `test_vals_aarch64`, `tol`, `tol_file_percent`), `TestCases/serial_regression.py`, `parallel_regression.py`, `hybrid_regression.py`, `*_AD.py`.
- **Chex integration points:** `tests/golden/` (extend `cases.json` with tolerances and a `references` mode) or a new `tests/regression/`; `.github/workflows/*.yml` (nightly schedule).

<a id="MSH-055"></a>

### MSH-055 · GPU execution in CI
- **Priority:** P1
- **Difficulty:** S (hardware permitting)
- **Depends on:** none
- **What to implement:** The CUDA runners have no supported GPU, so nothing in CI runs a device kernel, even though CUDA is a headline backend. Attach at least one runner with a GPU (any Turing or newer card). Run the `-pr` tier plus the MPI GPU-aware halo tests on 2 ranks sharing or splitting GPUs, and the CUDA+HDF5 path. The docs recorded a historical `LayoutLeft` transpose hazard there; it has been fixed in code, but no CI covers it. If hardware is impossible, schedule a nightly job on a cloud GPU.
- **SU2 reference:** SU2 also lacks GPU CI, so this is a gap in both.
- **Chex integration points:** `.github/workflows/cuda.yml`, `.github/ci/setup-runners.sh`, `CMakePresets.json` (`cuda-release` test preset; currently none).

<a id="MSH-056"></a>

### MSH-056 · ThreadSanitizer job
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** A `tsan` preset: Clang with `-fsanitize=thread`, Kokkos OpenMP built with TSan-compatible flags, and libomp built with TSan (LLVM's `-DLIBOMP_TSAN_SUPPORT=ON`) or Archer to avoid OpenMP false positives. Run the unit and integration tiers with 4 threads. Pay special attention to host-side OpenMP geometry code (`chex_strand`, `chex_intersection`, clipping) and the background writer thread (`Chex_BackgroundTask.H`), which is a classic race site.
- **SU2 reference:** `.github/workflows/regression.yml` (`BaseOMP-tsan`, `ReverseOMP-tsan` jobs); `TestCase.enabled_with_tsan`.
- **Chex integration points:** `CMakePresets.json`, `CMakeLists.txt` (`CHEX_ENABLE_SANITIZERS` → a value list), `.github/workflows/clang.yml`.

<a id="MSH-057"></a>

### MSH-057 · Windows, macOS and aarch64 CI
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Windows/MSVC is documented and supported, but "not built in CI", so it will rot. Add a GitHub-hosted `windows-latest` job (vcpkg zlib, `serial-debug`, `-LE slow`). Add `macos-14` (Apple Clang, arm64), which exercises `<experimental/simd>` absence and a different libc++. Add `ubuntu-24.04-arm` for aarch64. SU2 keeps separate aarch64 reference values because floating-point results differ, and Chex's exact mesher should give identical mesh digests there, which is worth asserting.
- **SU2 reference:** `.github/workflows/regression-arm64.yml`; `TestCase.test_vals_aarch64`.
- **Chex integration points:** `.github/workflows/`, `docs/dev/build-and-ci.md`.

<a id="MSH-058"></a>

### MSH-058 · CI for external contributors (forks)
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Self-hosted runners never run fork PRs. Add a GitHub-hosted subset (serial-debug 2D and 3D, `-LE slow`, style and docs) that runs on `pull_request` from forks with no secrets. The self-hosted matrix stays behind a maintainer label or `pull_request_target` with approval. This is a prerequisite for open-source contributions.
- **SU2 reference:** SU2's `regression.yml` runs on `ubuntu-latest` for forks.
- **Chex integration points:** `.github/workflows/gcc.yml`, `.github/workflows/check_changes.yml`.

<a id="MSH-059"></a>

### MSH-059 · clang-format, clang-tidy, pre-commit and CodeQL
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Chex enforces only tabs, trailing whitespace, include order and warnings-as-errors. Add:
  - `.clang-format` matching the current style; format once in a dedicated commit and add it to `.git-blame-ignore-revs`
  - `.clang-tidy` with `bugprone-*`, `performance-*` and selected `modernize-*`, running on changed files in CI
  - `.pre-commit-config.yaml` (clang-format, ruff for Python, the style scripts, `sort_includes.py`)
  - a CodeQL workflow for C++ and Python
  - Dependabot for Actions and Python requirements
- **SU2 reference:** `.clang-format`, `.clang-tidy`, `.pre-commit-config.yaml`, `CPPLINT.cfg`, `.github/workflows/codeql.yml`, `.github/workflows/code-style.yml`, `.github/dependabot.yml`.
- **Chex integration points:** repository root, `.github/workflows/style.yml`, `scripts/check.sh`, `scripts/check.ps1`.

<a id="MSH-060"></a>

### MSH-060 · Code coverage reporting
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** A `coverage` preset (`--coverage` with GCC, or `-fprofile-instr-generate -fcoverage-mapping` with Clang). Run the PR tier, then generate gcovr or llvm-cov HTML and Cobertura output, uploaded as an artefact or to Codecov. Track coverage of `src/mesh`, `src/io` and `src/parallel` especially. Fatal-path tests count, since they run in subprocesses; make sure profile files from those processes are merged.
- **SU2 reference:** none in-repo. SU2 relies on its regression breadth.
- **Chex integration points:** `CMakePresets.json`, `.github/workflows/`.

<a id="MSH-061"></a>

### MSH-061 · Fuzzing of file readers and the config parser
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** none
- **What to implement:** libFuzzer harnesses for `Geometry::parse` (STL ASCII and binary, `.tri` ASCII and Fortran binary, `CHEX_SURFACE`, `CHEX_POLYLINE`), `read_flow_checkpoint` byte parsing (`ByteReader`), `ConfigTable` and `Expression`, and the HDF5 readers on a corpus of mutated small files. Requirement: no crash or UB, always `chex::Abort` with a message. Note that `Abort` terminates, so harnesses need an `Abort` hook that longjmps or throws in fuzz builds. Run for a few minutes nightly.
- **SU2 reference:** none.
- **Chex integration points:** `src/geometry/Chex_Geometry.cpp`, `src/io/Chex_FlowCheckpoint.cpp`, `src/parser/*`, `src/base/diagnostics/Chex_Error.H` (hook), new `tests/fuzz/`.

<a id="MSH-062"></a>

### MSH-062 · Performance regression tracking
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** Tolerance-based stored-reference regression suite
- **Depends on (IDs):** [MSH-054](#MSH-054)
- **What to implement:** Benchmarks exist (`benchmarks/`, I/O report generator, throughput benchmarks) but do not gate anything. Add a nightly job on a quiet dedicated runner that runs a fixed benchmark set (mesh build of bunny level 6, Euler residual throughput, an I/O write, a checkpoint) and stores results as JSON, using `github-action-benchmark` or a simple history in a `gh-pages` branch. Alert on more than 10% regression. Reuse the quiet-host gate logic from `benchmarks/chex_io_benchmark.py`.
- **SU2 reference:** none.
- **Chex integration points:** `benchmarks/`, `.github/workflows/`.

<a id="MSH-063"></a>

### MSH-063 · Large-rank-count MPI test tier
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** MPI tests run at 1, 2, 4 and 9 ranks. Collective deadlocks (the docs record "a rank with no leaves at a level once deadlocked") and telescope edge cases appear at larger and odd counts. Add a weekly tier at 16, 31 and 64 ranks (oversubscribed is fine) that runs the mesh digest, restart and multigrid telescope tests, with ranks that own nothing.
- **SU2 reference:** `TestCases/parallel_regression.py` (fixed rank counts).
- **Chex integration points:** `tests/CMakeLists.txt` (labels), `tests/checks/chex_rank_invariance.py`.

### J. Documentation and tutorials

<a id="MSH-064"></a>

### ✅ MSH-064 · Fix stale I/O developer documentation
- **Status:** ✅ 2026-12-01: Docs fixed and `scripts/check_docs_freshness.py` added in [chex PR #183](https://github.com/ankithadas/chex/pull/183). CI wiring of the check left out (shallow checkout; 145/153 pages currently stale).
- **Priority:** P1
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** `docs/dev/parallel-io/file-formats.md` (last verified 2026-11-21) still claims several things the code no longer does:
  - that VTKHDF and HDF5 are refused or written whole-mesh-only on several ranks; the code writes per-rank parts (`write_hdf5_parts`, `read_hdf5_parts`, VTKHDF virtual datasets)
  - that a CUDA build writes rank-2 datasets transposed; `Chex_HDF5.cpp` now stages through a `LayoutRight` host copy
  - "HDF5 I/O is single-rank" in `build-and-ci.md`

  `checkpoint-and-restart.md` describes the legacy gather path as the main path. Update both and their `last_verified` dates. Add a CI check that flags pages whose `code_paths` changed after `last_verified` (the metadata exists for exactly this).
- **SU2 reference:** n/a.
- **Chex integration points:** `docs/dev/parallel-io/file-formats.md`, `checkpoint-and-restart.md`, `docs/dev/build-and-ci.md`, `.github/workflows/docs.yml`, `docs/dev/writing-docs.md`.

<a id="MSH-065"></a>

### MSH-065 · Hosted documentation site
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** Publish the Sphinx and Doxygen build (`docs.yml` already builds with warnings as errors) to GitHub Pages or Read the Docs on every push to `main`, with versioned docs per release (sphinx-multiversion). Add a search page and an API index.
- **SU2 reference:** su2code.github.io (separate repository), `doxyfile`.
- **Chex integration points:** `.github/workflows/docs.yml`, `docs/conf.py`.

<a id="MSH-066"></a>

### MSH-066 · Tutorial gallery matching SU2 QuickStart and V&V cases
- **Priority:** P2
- **Difficulty:** M
- **Depends on:** none
- **Consolidated:** this is the canonical item for an overlap; also covered by [OUT-076](06-outputs-postprocessing-workflows.md#OUT-076). Master-backlog rating **P2 / M**.
- **What to implement:** Users judge codes by the first hour. Build a tutorial gallery, each entry with a downloadable input, expected run time, expected output plots and the reference values the regression suite checks:
  - (1) QuickStart: inviscid NACA0012 at M = 0.8, α = 1.25°, mirroring `SU2/QuickStart/inv_NACA0012.cfg`, with a side-by-side Cp against SU2
  - (2) ONERA M6 inviscid
  - (3) an overlapping multi-component aircraft through `chex_intersect`
  - (4) adjoint-driven adaptation
  - (5) strand + octree overset
  - (6) running on GPU and on MPI
  - (7) restart and a time series in ParaView

  Use sphinx-gallery, or plain pages with images regenerated by CI.
- **SU2 reference:** `QuickStart/inv_NACA0012.cfg`, `QuickStart/mesh_NACA0012_inv.su2`; SU2 tutorials (external `su2code.github.io/tutorials`).
- **Chex integration points:** `cases/tutorials/`, `docs/user/tutorials/`, `docs/user/quickstart.md`.

<a id="MSH-067"></a>

### MSH-067 · "Coming from SU2 / Cart3D" guide
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** A user page that maps concepts and settings:
  - SU2 `MARKER_*` → Chex components and patches
  - `MESH_FILENAME` → `geometry.file` with an explanation of the surface-only input
  - `CFL_NUMBER`, `MGLEVEL`, `RESTART_SOL`, `OUTPUT_FILES` → Chex keys
  - Cart3D `cubes` `-maxR`, `-a`, `-b` and `preSpec` → `[refinement]`
  - `flowCart` and `aero.csh` → `chex_euler` and `chex_adapt`
  - file-format equivalents

  It lowers switching cost for the most likely users.
- **SU2 reference:** `config_template.cfg`.
- **Chex integration points:** `docs/user/`.

### K. Miscellaneous small items

<a id="MSH-068"></a>

### MSH-068 · Atomic and rotating history CSVs
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** CSV histories are appended row by row and are not atomic. On restart, define behaviour explicitly: truncate rows after the restart cycle (the current behaviour is unstated in the docs), or start a new file `history-<cycle>.csv`. Flush on a timer rather than every row on parallel filesystems. Optionally add `euler.output.history_format = "csv" | "tecplot"`.
- **SU2 reference:** `COutput::SetHistoryFileOutput`, `PrepareHistoryFile` (`SU2_CFD/src/output/COutput.cpp`); config `WRT_ZONE_HIST`, `HISTORY_WRT_FREQ_INNER`.
- **Chex integration points:** `app/chex_euler.cpp`, the history writer in `src/solvers/time/`.

<a id="MSH-069"></a>

### MSH-069 · Mesh-only digest and summary in machine-readable form
- **Priority:** P3
- **Difficulty:** S
- **Depends on:** none
- **What to implement:** `chex_mesh` prints the entity census, volume-fraction statistics, timings and memory as text, and writes `record_digest` JSON only under `CHEX_DUMP_RECORDS`. Add `output.summary_json` with all of it (counts per level and per component, cut and split counts, verification closure, timings, peak memory, partition report). This feeds the regression suite, performance tracking and user scripts without scraping text.
- **SU2 reference:** SU2 writes no such file; this is a Chex-native improvement.
- **Chex integration points:** `app/chex_mesh.cpp` (`build_mesh` reporting), `src/mesh/Chex_MeshRecords.cpp`.

<a id="MSH-070"></a>

### MSH-070 · Graceful signal handling and wall-clock-limit checkpoint
- **Priority:** P2
- **Difficulty:** S
- **Depends on:** none
- **Duplicate of:** [OUT-010](06-outputs-postprocessing-workflows.md#OUT-010) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** On HPC systems jobs are killed at the wall-clock limit. Catch `SIGTERM` and `SIGUSR1` (Slurm `--signal=USR1@300`) and set a flag. At the next cycle boundary, all ranks agree through an allreduce, write a checkpoint and exit cleanly with a distinct status. Also add `euler.checkpoint.wall_time_limit = "11h 50min"` for systems without signals. The background writer must be drained before exit (the `.tmp` + rename logic already exists).
- **SU2 reference:** none. SU2 relies on `OUTPUT_WRT_FREQ`.
- **Chex integration points:** `src/driver/Chex_Application.cpp`, `src/solvers/time/` session loop, `src/base/Chex_BackgroundTask.H`.

<a id="MSH-071"></a>

### MSH-071 · Mixed-precision storage option for large linear-algebra blocks (infrastructure only)
- **Priority:** P3
- **Difficulty:** M
- **Depends on:** none
- **Duplicate of:** [NUM-040](02-numerical-methods.md#NUM-040) (canonical item; rated there). Kept here for this area's perspective.
- **What to implement:** Infrastructure side only; the numerics audit owns the solver logic. A build option `CHEX_MATRIX_PRECISION=FLOAT|DOUBLE`, analogous to the existing `CHEX_GRADIENT_PRECISION`, for block Jacobian and preconditioner storage. Add a CI preset that exercises it. Precision tolerances already scale through `tests/support/Chex_Precision.H`.
- **SU2 reference:** meson option `enable-mixedprec` (`su2mixedfloat`), quantised diagonal blocks in `Common/src/linear_algebra/CSysMatrixGPU.cu` (`QuantizeDiagonalBlocksKernel`).
- **Chex integration points:** `CMakeLists.txt`, `src/base/Chex_ConfigDefs.H`, `src/solvers/linalg/*`.

---

### Summary of priorities

- **P1 (10):**
  - Distributed overset connectivity
  - Distributed strand mesh
  - Wall distance field
  - Restart onto a non-nested mesh
  - Named-field extensible checkpoint state
  - CMake install/export
  - Version and build provenance
  - Tolerance-based stored-reference regression suite
  - GPU execution in CI
  - Fix stale I/O developer documentation
- **P2:** periodic connectivity, quality report, gap refinement, distributed anisotropic refinement, moving-geometry re-cut, CGNS export, CGNS/SU2 reader, near-body import and FV block, measured-cost balancing, HIP/SYCL, shared-file parallel I/O, config migration, schema, dump-config, field selection, backward-compatible readers, legacy-checkpoint fix, Docker, Spack/conda, Python bindings, external dependencies, release process, TSan, Windows/macOS/ARM CI, fork CI, linting, hosted docs, tutorials, signal-triggered checkpointing.
- **P3:** the rest.
