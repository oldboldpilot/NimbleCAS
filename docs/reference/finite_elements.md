# `nimblecas.finite_elements` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/finite_elements/finite_elements.cppm`

Finite elements on triangles and tetrahedra, of degree 1 and 2. The module has meshes and their refinement,
elliptic, parabolic and wave equations, Stokes flow, linear elasticity, error estimation and adaptive refinement.
Everything is in double precision. What is returned solves the discrete equations to a small residual. How far it is
from the solution of the differential equation depends on the mesh. The one-dimensional elements over the rationals
are in `nimblecas.pdenum`.

| Group | Name | What it is |
|---|---|---|
| Meshes | `FePoint` | A point, as an array of three coordinates. The last is 0 in the plane |
| Meshes | `SimplexMesh` | `dimension`, 2 for triangles or 3 for tetrahedra; `vertices`; and `cells`. The first `dimension + 1` entries of a cell are its vertices, in any orientation |
| Meshes | `kMaxMeshCells` | The most cells of a mesh: 4 000 000 |
| Meshes | `rectangle_mesh` | (0, width) x (0, height) in 2 nx ny triangles |
| Meshes | `box_mesh` | (0, lengths) in 6 nx ny nz tetrahedra (Kuhn) |
| Meshes | `disk_mesh` | A disk around the origin in 6 n^2 triangles on n rings. The boundary is a polygon with vertices on the circle |
| Meshes | `select_cells` | The cells whose centroid is kept, such as an L from a square. `domain_error` when none is left |
| Meshes | `MeshSummary` | `measure`, the area or volume; `diameter`, the longest edge; `shape`, the smallest ratio of inscribed radius times dimension to longest edge, where 0 is flat; `boundary_facets` |
| Meshes | `check_mesh` | The `MeshSummary` of a mesh. `domain_error` for a vertex that does not exist, a flat cell, or a facet shared by more than two cells |
| Meshes | `RefinedMesh` | `mesh`, in which the old vertices come first; and `prolongation`, the piecewise linear functions of the old mesh at the new vertices |
| Meshes | `refine_mesh` | Every cell into 4 triangles, or 8 tetrahedra (Bey). However often it is repeated, one tetrahedron leads to at most three shapes |
| Meshes | `bisect_cells` | Bisects the marked cells across their longest edge, and neighbours until no vertex hangs (Rivara). `marked` holds indices of cells |
| Spaces and functions | `FeScalar` | A function from a point to a number |
| Spaces and functions | `FeVector` | A function from a point to a point |
| Spaces and functions | `FeSpace` | Continuous piecewise polynomials of degree 1 or 2, by their values at the nodes: the vertices, then for degree 2 the midpoints of the edges. Holds `mesh`, `degree`, `nodes`, `cell_nodes`, `boundary` (of `FeSpace::Facet`, each with `vertices` and `cell`) and `boundary_nodes`, which increase |
| Spaces and functions | `make_space` | The space of a mesh for a degree |
| Spaces and functions | `evaluate_fe` | The value of a discrete function at a point. `domain_error` outside the mesh. Searches all cells |
| Spaces and functions | `FePointValues` | Struct: `weight`, the quadrature weight times the measure; `place`, the point; `values`, the basis function values; `slopes`, the basis function gradients |
| Spaces and functions | `cell_points` | Quadrature points and weights in a cell, with basis values and slopes. `points` is the number of points (1 to 20). `domain_error` if the cell does not exist or `points` is out of range |
| Spaces and functions | `facet_points` | Quadrature points and weights on a boundary facet, with basis values and slopes. `facet` indexes into `space.boundary`. `domain_error` if the facet does not exist or `points` is out of range |
| Spaces and functions | `FeError` | `l2`, the L^2 norm of u minus the exact solution; `gradient`, the L^2 norm of the difference of the gradients |
| Spaces and functions | `fe_error` | The `FeError` of a discrete function against an exact function and its gradient |
| Elliptic problems | `EllipticProblem` | The data of -div(a grad u) + b . grad u + c u = f: `diffusion` (a, positive), `velocity` (b), `reaction` (c), `source` (f), `dirichlet` (u where it is given), `robin` (r), `flux` (h), and `streamline`, for streamline upwinding (SUPG) |
| Elliptic problems | `FeSystem` | The equations matrix u = load for the values at the nodes: `matrix`, as `SparseRows`, and `load` |
| Elliptic problems | `assemble_elliptic` | The `FeSystem` of an elliptic problem, without the Dirichlet values |
| Elliptic problems | `assemble_mass` | The integrals of `density` times two basis functions. An empty density is 1 |
| Elliptic problems | `solve_elliptic` | The discrete solution at the nodes. By conjugate gradients with algebraic multigrid when there is no velocity, else by GMRES with an incomplete factorization. For small systems, and when those fail, by `solve_sparse` |
| Time dependent problems | `ParabolicProblem` | `at`, the `EllipticProblem` at each time t; `rate`, R(u); and `rate_slope`, R' |
| Time dependent problems | `TimeStepping` | `start`, `end`, `steps` and `theta`. With `theta` 1/2 the scheme is Crank-Nicolson, of second order; with 1 it is backward Euler, of first order but damping |
| Time dependent problems | `solve_parabolic` | The solution at the nodes at the end of `time`, from `initial` |
| Time dependent problems | `WaveState` | `displacement` and `velocity`, at the nodes |
| Time dependent problems | `solve_wave` | The displacement and velocity at the end of `time`, by Newmark's method with constant average acceleration |
| Systems | `StokesProblem` | `viscosity`, mu; `force`, f; and `boundary`, g on the whole boundary |
| Systems | `StokesFlow` | `velocity_space`, of degree 2; `velocity`, at its nodes; `pressure`, at the vertices, with mean 0 |
| Systems | `solve_stokes` | The Stokes flow of a mesh, by Taylor-Hood elements and a direct solver |
| Systems | `ElasticityProblem` | `lame_lambda`, `lame_mu`, `force`, `dirichlet` and `traction` |
| Systems | `solve_elasticity` | The displacement at the nodes, as a point for each node |
| Error estimation and adaptivity | `estimate_error` | The residual estimate of each cell: h_K \|f + div(a grad u) - b . grad u - c u\| over the cell, with a taken linear on each cell, and h_F^(1/2) \|jump of a du/dn\| over its facets, halved for a facet shared by two cells |
| Error estimation and adaptivity | `mark_cells` | The fewest cells that hold the fraction `theta` of the sum of squares of the indicators (Doerfler) |
| Error estimation and adaptivity | `AdaptiveOptions` | `degree`, 1; `theta`, 0.5; `tolerance`, 1e-3, of the estimate; and `max_nodes`, 20 000, after which the adaptive solution stops |
| Error estimation and adaptivity | `AdaptiveSolution` | `space`; `u`; `history`, the nodes and estimate of each round; and `converged`, true when the estimate is at most the tolerance |
| Error estimation and adaptivity | `solve_adaptively` | Solves, estimates, marks and bisects until the estimate is at most the tolerance or there are more than `max_nodes` nodes |

## Limits

- A cell has to hold more than 1e-12 times the power `dimension` of its longest edge, wherever this is needed.
- Two cells meet in a whole face, edge or vertex, or not at all. `check_mesh` tests the faces only.
- `make_space` takes degree 1 or 2.
- `EllipticProblem::diffusion` is positive.
- `solve_elliptic` iterates to a residual of 1e-10 times the right side. Small systems, and those where the iteration
  fails, go to `solve_sparse`, with its bound on the residual.
- A pure Neumann problem without reaction has no unique solution.
- `solve_parabolic` refuses streamline upwinding.
- `TimeStepping::theta` is in [1/2, 1]. `solve_wave` takes no velocity term, has values on the boundary, and does
  not use `theta`.
- `solve_stokes` takes a few thousand cells, because its solver is direct. The total flux of `boundary` must vanish,
  which is checked to 1 % only. In space the mesh may leave the pressure undetermined when all vertices of a cell are
  on the boundary; that is an error.
- `solve_elasticity` takes `lame_mu` positive and 3 lambda + 2 mu > 0; in the plane, 2 lambda + 2 mu > 0.
- `solve_elasticity` returns `domain_error` when the fixed nodes leave a rotation: fewer than two of them, or, in
  space, all on one line. Elements of degree 1 lock when lambda is much larger than mu.
- `mark_cells` takes 0 < theta <= 1.
- `estimate_error` bounds the error of the gradient up to a constant that depends on the shape of the cells.
- `solve_adaptively` stops once there are more than `max_nodes` nodes.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | A malformed mesh or option; data that are not finite where they are needed; a problem without a unique solution. Examples: `select_cells`, when no cell is left; `check_mesh`, for a vertex that does not exist, a flat cell, or a facet shared by more than two cells; `evaluate_fe`, outside the mesh; `solve_elliptic`, for a pure Neumann problem without reaction; `solve_elasticity`, when the fixed nodes leave a rotation |
| `division_by_zero` | A singular discrete system. Example: `solve_stokes`, when the mesh does not determine the pressure |
| `not_converged` | A discrete system that could not be solved to a small residual |

## Example

The tests use the helper `near`, which checks that two values agree to a stated absolute tolerance, and `t.expect`,
which records a check. Both are defined at the top of `tests/finite_elements_tests.cpp`. The calls below are copied
from the tests:

```cpp
const auto square = check_mesh(rectangle_mesh(2, 1, 4, 3).value()).value();
t.expect(square.boundary_facets == 14, "boundary edges");
near(t, square.measure, 2, 1e-14, "area");
```

The test passes when the 2 by 1 rectangle, cut into 4 by 3 cells, has 14 boundary edges and an area of 2.

## Verification

`tests/finite_elements_tests.cpp` checks known answers. Its header says that the solutions are chosen first, the
manufactured ones, and that the observed orders of convergence are compared with the theory. It also says that the
polynomials the elements hold exactly are tested. The suites are `meshes`, `elliptic problems`, `upwinding`,
`evolution`, `Stokes flow`, `elasticity` and `adaptivity`.

They cover meshes with known areas, volumes and boundary counts. They check the orders of convergence of the
elliptic, parabolic, wave, Stokes and elasticity solvers, with the helper `order`. They check the torsion of the
unit square at its centre, against the value 0.0736713532 that a comment in the test attributes to Timoshenko. They
also check the logistic equation, Fisher's front, a boundary layer with and without streamline upwinding, the
adaptive estimate, and multigrid on refined meshes.
