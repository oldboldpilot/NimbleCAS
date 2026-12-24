// Finite elements on triangles and tetrahedra, of degree 1 and 2: meshes and their refinement, elliptic, parabolic
// and wave equations, Stokes flow, linear elasticity, error estimation and adaptive refinement.
// @author Olumuyiwa Oluwasanmi
//
// Numerical, in double precision. What is returned solves the discrete equations to a small residual; how far it
// is from the solution of the differential equation depends on the mesh. For smooth solutions the error in L^2 is
// of order h^(p + 1) with degree p, and in the gradient h^p; the tests observe these orders. Integrals over cells
// use Gauss rules of p + 2 points in each direction, exact for polynomials of degree 2 p + 3.
//
// The one-dimensional elements over the rationals are in nimblecas.pdenum.
//
// Errors:
//   domain_error      a malformed mesh or option, data that are not finite where they are needed, or a problem
//                     without a unique solution
//   division_by_zero  a singular discrete system
//   not_converged     a discrete system that could not be solved to a small residual

export module nimblecas.finite_elements;

import std;
import nimblecas.core;
import nimblecas.stationary;

export namespace nimblecas {

// --- Meshes ----------------------------------------------------------------------------

using FePoint = std::array<double, 3>;  // the last coordinate is 0 in the plane

// Triangles (dimension 2) or tetrahedra (3). The first dimension + 1 entries of a cell are its vertices, in any
// orientation. Two cells meet in a whole face, edge or vertex, or not at all; check_mesh tests the faces only.
// Everywhere a cell has to hold more than 1e-12 times the power `dimension` of its longest edge.
struct SimplexMesh {
    std::size_t dimension = 2;
    std::vector<FePoint> vertices;
    std::vector<std::array<std::size_t, 4>> cells;
};
// No function makes or takes more cells.
inline constexpr std::size_t kMaxMeshCells = 4'000'000;

// (0, width) x (0, height) in 2 nx ny triangles; (0, lengths) in 6 nx ny nz tetrahedra (Kuhn).
[[nodiscard]] auto rectangle_mesh(double width, double height, std::size_t nx, std::size_t ny) -> Result<SimplexMesh>;
[[nodiscard]] auto box_mesh(const FePoint& lengths, const std::array<std::size_t, 3>& counts) -> Result<SimplexMesh>;
// A disk around the origin in 6 n^2 triangles on n rings. The boundary is a polygon with vertices on the circle.
[[nodiscard]] auto disk_mesh(double radius, std::size_t rings) -> Result<SimplexMesh>;
// The cells whose centroid is kept, such as an L from a square. domain_error when none is left.
[[nodiscard]] auto select_cells(const SimplexMesh& mesh, const std::function<bool(const FePoint&)>& keep) -> Result<SimplexMesh>;

struct MeshSummary {
    double measure = 0.0;     // area or volume
    double diameter = 0.0;    // the longest edge
    double shape = 0.0;       // the smallest ratio of inscribed radius times dimension to longest edge: 0 is flat
    std::size_t boundary_facets = 0;
};
// domain_error for a vertex that does not exist, a flat cell, or a facet shared by more than two cells.
[[nodiscard]] auto check_mesh(const SimplexMesh& mesh) -> Result<MeshSummary>;

struct RefinedMesh {
    SimplexMesh mesh;           // the old vertices come first
    Prolongation prolongation;  // the piecewise linear functions of the old mesh at the new vertices
};
// Every cell into 4 triangles, or 8 tetrahedra (Bey). However often it is repeated, one tetrahedron leads to at most three shapes.
[[nodiscard]] auto refine_mesh(const SimplexMesh& mesh) -> Result<RefinedMesh>;
// Bisects the marked cells across their longest edge, and neighbours until no vertex hangs (Rivara). `marked`
// holds indices of cells.
[[nodiscard]] auto bisect_cells(const SimplexMesh& mesh, std::span<const std::size_t> marked) -> Result<RefinedMesh>;

// --- Spaces and functions -------------------------------------------------------------------

// Continuous piecewise polynomials of degree 1 or 2 by their values at the nodes: the vertices, then for degree 2
// the midpoints of the edges.
struct FeSpace {
    SimplexMesh mesh;
    std::size_t degree = 1;
    std::vector<FePoint> nodes;
    std::vector<std::vector<std::size_t>> cell_nodes;
    struct Facet {
        std::array<std::size_t, 3> vertices{};  // the first `dimension` of them
        std::size_t cell = 0;
    };
    std::vector<Facet> boundary;
    std::vector<std::size_t> boundary_nodes;  // increasing
};
[[nodiscard]] auto make_space(const SimplexMesh& mesh, std::size_t degree) -> Result<FeSpace>;
// The value of a discrete function; domain_error outside the mesh. Searches all cells.
[[nodiscard]] auto evaluate_fe(const FeSpace& space, std::span<const double> u, const FePoint& x) -> Result<double>;

// A point of a Gauss rule on a cell or a facet, for assembling other equations: its weight with the area or volume, its place,
// and the basis functions that belong to space.cell_nodes[cell] with their gradients there.
struct FePointValues {
    double weight = 0.0;
    FePoint place{};
    std::vector<double> values;
    std::vector<FePoint> slopes;
};
// `points` in each direction, 1 to 20, exact for polynomials of degree 2 points - 1. domain_error for a cell or facet that does
// not exist.
[[nodiscard]] auto cell_points(const FeSpace& space, std::size_t cell, std::size_t points) -> Result<std::vector<FePointValues>>;
[[nodiscard]] auto facet_points(const FeSpace& space, std::size_t facet, std::size_t points) -> Result<std::vector<FePointValues>>;  // of space.boundary

using FeScalar = std::function<double(const FePoint&)>;
using FeVector = std::function<FePoint(const FePoint&)>;
struct FeError {
    double l2 = 0.0;        // of u - exact
    double gradient = 0.0;  // the L^2 norm of the difference of the gradients
};
// By quadrature on each cell, so its own error is of higher order for smooth functions.
[[nodiscard]] auto fe_error(const FeSpace& space, std::span<const double> u, const FeScalar& exact, const FeVector& gradient) -> Result<FeError>;

// --- Elliptic problems -----------------------------------------------------------------------------

// -div(a grad u) + b . grad u + c u = f. On the boundary u = g where `dirichlet` has a value, and
// a du/dn + r u = h elsewhere: a facet belongs there unless all its nodes have a value. Empty functions are
// 0, but a = 1; without `dirichlet` there are no values.
struct EllipticProblem {
    FeScalar diffusion;  // positive
    FeVector velocity;
    FeScalar reaction;
    FeScalar source;
    std::function<std::optional<double>(const FePoint&)> dirichlet;
    FeScalar robin;  // r
    FeScalar flux;   // h
    // Streamline upwinding (SUPG), against the oscillations when convection dominates on a cell.
    bool streamline = false;
};
// The equations matrix u = load for the values u at the nodes.
struct FeSystem {
    SparseRows matrix;
    std::vector<double> load;
};
// Without the Dirichlet values.
[[nodiscard]] auto assemble_elliptic(const FeSpace& space, const EllipticProblem& problem) -> Result<FeSystem>;
// The integrals of density times two basis functions; an empty density is 1.
[[nodiscard]] auto assemble_mass(const FeSpace& space, const FeScalar& density = {}) -> Result<SparseRows>;
// By conjugate gradients with algebraic multigrid when there is no velocity, else GMRES with an incomplete
// factorization, down to a residual of 1e-10 times the right side. Small systems, and those where the iteration fails,
// go to solve_sparse, with its bound on the residual.
// domain_error for a pure Neumann problem without reaction, which has no unique solution.
[[nodiscard]] auto solve_elliptic(const FeSpace& space, const EllipticProblem& problem) -> Result<std::vector<double>>;

// --- Time dependent problems -------------------------------------------------------------------------

// u_t = -(elliptic operator) u + f + R(u), the coefficients and boundary values given for each time. R is taken by
// its values at the nodes, with Newton's method in each step; empty is 0. Streamline upwinding is refused here.
struct ParabolicProblem {
    std::function<EllipticProblem(double t)> at;
    std::function<double(double u)> rate;
    std::function<double(double u)> rate_slope;  // R'
};
struct TimeStepping {
    double start = 0.0;
    double end = 1.0;
    std::size_t steps = 100;
    double theta = 0.5;  // 1/2: Crank-Nicolson, second order. 1: backward Euler, first order but damping. In [1/2, 1]
};
// The values at the nodes at the end of the time.
[[nodiscard]] auto solve_parabolic(const FeSpace& space, const ParabolicProblem& problem, const FeScalar& initial, const TimeStepping& time)
    -> Result<std::vector<double>>;

// At the nodes, at the end of the time.
struct WaveState {
    std::vector<double> displacement;
    std::vector<double> velocity;
};
// u_tt = -(elliptic operator) u + f without velocity and with values on the boundary, by Newmark's method with
// constant average acceleration: second order, and without sources it conserves the energy. theta is not used.
[[nodiscard]] auto solve_wave(const FeSpace& space, const std::function<EllipticProblem(double t)>& at, const FeScalar& displacement,
                              const FeScalar& velocity, const TimeStepping& time) -> Result<WaveState>;

// --- Systems ---------------------------------------------------------------------------------------------

// -mu Delta u + grad p = f, div u = 0, u = g on the whole boundary, where the total flux of g has to vanish. That is
// checked to 1 % only, since interpolated values do not balance exactly.
struct StokesProblem {
    double viscosity = 1.0;
    FeVector force;
    FeVector boundary;
};
struct StokesFlow {
    FeSpace velocity_space;           // degree 2
    std::vector<FePoint> velocity;    // at its nodes
    std::vector<double> pressure;     // at the vertices, with mean 0
};
// Taylor-Hood elements and the direct solver, which limits the size: a few thousand cells. division_by_zero when the
// mesh does not determine the pressure, which can happen in space when all vertices of a cell are on the boundary.
[[nodiscard]] auto solve_stokes(const SimplexMesh& mesh, const StokesProblem& problem) -> Result<StokesFlow>;

// -div s = f with the stress s = 2 mu e + lambda tr(e) I and the strain e = (grad u + grad u^T) / 2: plane strain in
// two dimensions. u = g where `dirichlet` has a value, and s n = traction elsewhere.
struct ElasticityProblem {
    double lame_lambda = 1.0;
    double lame_mu = 1.0;  // positive, and 3 lambda + 2 mu > 0 (in the plane 2 lambda + 2 mu > 0)
    FeVector force;
    std::function<std::optional<FePoint>(const FePoint&)> dirichlet;
    FeVector traction;
};
// domain_error when the fixed nodes leave a rotation: fewer than two, or in space all on one line.
// Elements of degree 1 lock when lambda is much larger than mu.
[[nodiscard]] auto solve_elasticity(const FeSpace& space, const ElasticityProblem& problem) -> Result<std::vector<FePoint>>;

// --- Error estimation and adaptivity ---------------------------------------------------------------------------

// The residual estimator for each cell K: h_K |f + div(a grad u) - b . grad u - c u| over K and h_F^(1/2) |jump of
// a du/dn| over its facets, half of it for a shared one, with a taken linear on each cell. The root of the
// sum of squares bounds the error of the gradient up to a constant that depends on the shape of the cells.
[[nodiscard]] auto estimate_error(const FeSpace& space, const EllipticProblem& problem, std::span<const double> u) -> Result<std::vector<double>>;
// The fewest cells that hold the fraction 0 < theta <= 1 of the sum of squares (Doerfler).
[[nodiscard]] auto mark_cells(std::span<const double> indicators, double theta) -> Result<std::vector<std::size_t>>;

struct AdaptiveOptions {
    std::size_t degree = 1;
    double theta = 0.5;
    double tolerance = 1e-3;         // of the estimate
    std::size_t max_nodes = 20'000;  // stop once there are more
};
struct AdaptiveSolution {
    FeSpace space;
    std::vector<double> u;
    std::vector<std::pair<std::size_t, double>> history;  // nodes and estimate of each round
    bool converged = false;                               // the estimate is at most the tolerance
};
// Solves, estimates, marks and bisects until the estimate is at most the tolerance or there are too many nodes.
[[nodiscard]] auto solve_adaptively(SimplexMesh mesh, const EllipticProblem& problem, const AdaptiveOptions& options = {}) -> Result<AdaptiveSolution>;

}  // namespace nimblecas

// Shared by the implementation units, not exported.
namespace nimblecas::fe_detail {

struct CellShape {
    double measure = 0.0;
    std::array<FePoint, 4> slopes{};  // the gradients of the barycentric coordinates
};
auto cell_shape(const SimplexMesh& mesh, const std::array<std::size_t, 4>& cell) -> CellShape;
// Indices, coordinates and cells that are not flat.
auto good_mesh(const SimplexMesh& mesh) -> bool;
auto minus(const FePoint& a, const FePoint& b) -> FePoint;
auto dot(const FePoint& a, const FePoint& b) -> double;
auto cross(const FePoint& a, const FePoint& b) -> FePoint;
auto centroid(const SimplexMesh& mesh, const std::array<std::size_t, 4>& cell) -> FePoint;
// The vertices of the facet of a cell that lies opposite its vertex i, and the measure of a facet.
auto facet_vertices(std::size_t dimension, const std::array<std::size_t, 4>& cell, std::size_t i) -> std::array<std::size_t, 3>;
auto facet_measure(const SimplexMesh& mesh, const std::array<std::size_t, 3>& facet) -> double;
// For each facet, by its sorted vertices, the cells that have it with the local index of the opposite vertex.
using FacetMap = std::map<std::array<std::size_t, 3>, std::vector<std::pair<std::size_t, std::size_t>>>;
auto facets_of(const SimplexMesh& mesh) -> FacetMap;

}  // namespace nimblecas::fe_detail
