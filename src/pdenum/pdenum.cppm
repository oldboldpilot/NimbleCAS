// NimbleCAS numerical methods for PDEs: finite differences, finite elements,
// finite volumes, and the method of lines.
// @author Olumuyiwa Oluwasanmi
//
// This module is the NUMERICAL/DISCRETIZATION counterpart to nimblecas.pde (which is the
// EXACT power-series-in-time evolution PDE solver). Here we DISCRETIZE a differential
// operator on a grid/mesh and solve the resulting linear system. The design keeps a hard,
// documented honesty boundary:
//
//   * The SPATIAL discretizations — finite-difference stencils, finite-element stiffness/mass
//     matrices, finite-volume face fluxes — and the linear SOLVES built from them are EXACT
//     over the field Q whenever the grid nodes and the data (source f, coefficients, boundary
//     values) are rational, and for FEM whenever the source is a POLYNOMIAL (the element
//     integrals ∫ f φ are then exact rationals). Every entry flows through Rational's
//     overflow-checked arithmetic, and the linear systems are solved by the exact rational
//     cores (nimblecas.bandsolve Thomas for tridiagonal systems, nimblecas.matrix Gauss-Jordan
//     for the dense/sparse-ish 2-D system). There is NO floating point and NO tolerance in any
//     of the spatial-discretization or solve paths.
//
//   * What is EXACT is the solution of the DISCRETE system, NOT the true PDE solution. The
//     discretization error (the difference between the discrete solution and the exact PDE
//     solution) is a separate, documented matter. For some special data — e.g. a quadratic
//     exact solution under the 3-point second-difference stencil, or a linear exact solution
//     under the 5-point Laplacian — the discrete nodal values COINCIDE with the exact solution
//     at the nodes, and the tests exploit that; but that is a property of the data, not a
//     claim that discretization == PDE in general.
//
//   * TIME stepping is NUMERICAL. The Crank-Nicolson stepper operates in double precision and
//     is explicitly marked so. Likewise, any statement about convergence order, stability, or a
//     CFL condition is a NUMERICAL-ANALYSIS statement, not an exact algebraic one, and is not
//     asserted by this module. The method-of-lines builders return the semi-discrete operator L
//     EXACTLY over Q (so it can be fed to the exact ODE machinery); only the wall-clock time
//     integration is floating point.
//
//   * Non-rational data or nonlinear PDEs are out of scope: they would be numerical or are
//     reported as not_implemented / domain_error on the railway. Nothing throws (Rule 32).

module;
#include <cassert>  // assert macro (unavailable via `import std`); active when !NDEBUG

export module nimblecas.pdenum;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Discretization options.
// ---------------------------------------------------------------------------

// The finite-difference stencil orientation for a first derivative.
enum class DiffScheme : std::uint8_t { central, forward, backward };

// The kind of boundary condition imposed at a domain endpoint.
enum class BCKind : std::uint8_t { dirichlet, neumann };

// A boundary condition: a Dirichlet value u = value, or a Neumann value u' = value (the
// outward-flux convention is documented per solver). The stored Rational keeps the whole
// boundary datum exact.
struct BoundaryCondition {
    BCKind kind{BCKind::dirichlet};
    Rational value;

    [[nodiscard]] static auto dirichlet(Rational v) -> BoundaryCondition {
        return BoundaryCondition{BCKind::dirichlet, v};
    }
    [[nodiscard]] static auto neumann(Rational v) -> BoundaryCondition {
        return BoundaryCondition{BCKind::neumann, v};
    }
};

// A rational scalar field of one variable, sampled exactly on the railway.
using RationalField1D = std::function<Result<Rational>(const Rational& x)>;
// A rational scalar field of two variables, sampled exactly on the railway.
using RationalField2D = std::function<Result<Rational>(const Rational& x, const Rational& y)>;

// ---------------------------------------------------------------------------
// Grid1D — a uniform rational grid a = x_0 < x_1 < ... < x_N = b on [a, b].
// ---------------------------------------------------------------------------
// n_intervals is N (the number of cells); there are N+1 nodes. The spacing h = (b - a)/N is
// exact over Q. make() requires N >= 1 and b > a (a strictly ordered, non-degenerate grid).
// Grids with more nodes than this are refused with domain_error, and dense matrices with more rows.
inline constexpr std::size_t kMaxGridNodes = 1'000'000;
inline constexpr std::size_t kMaxDenseRows = 2'000;

struct Grid1D {
    Rational a;
    Rational b;
    std::size_t n_intervals{};

    [[nodiscard]] static auto make(Rational a, Rational b, std::size_t n_intervals)
        -> Result<Grid1D> {
        if (n_intervals == 0 || n_intervals > kMaxGridNodes) {
            return make_error<Grid1D>(MathError::domain_error);
        }
        return b.subtract(a).and_then([&](const Rational& diff) {
            // Require b > a; den > 0 always, so the sign is the numerator's.
            return diff.numerator() > 0 ? Result<Grid1D>{Grid1D{a, b, n_intervals}} : make_error<Grid1D>(MathError::domain_error);
        });
    }

    [[nodiscard]] auto num_nodes() const noexcept -> std::size_t { return n_intervals + 1; }

    [[nodiscard]] auto spacing() const -> Result<Rational> {
        assert(n_intervals <= static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()));
        return b.subtract(a) / Rational::from_int(static_cast<std::int64_t>(n_intervals));
    }

    [[nodiscard]] auto node(std::size_t i) const -> Result<Rational> {
        if (i > n_intervals) {
            return make_error<Rational>(MathError::domain_error);
        }
        assert(i <= static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()));
        return a + Rational::from_int(static_cast<std::int64_t>(i)) * spacing();
    }
};

// ---------------------------------------------------------------------------
// Grid2D — a uniform rational grid on the rectangle [ax, bx] x [ay, by].
// ---------------------------------------------------------------------------
// nx, ny are the interval counts in x and y; there are (nx+1)(ny+1) nodes.
struct Grid2D {
    Rational ax;
    Rational bx;
    Rational ay;
    Rational by;
    std::size_t nx{};
    std::size_t ny{};

    [[nodiscard]] static auto make(Rational ax, Rational bx, Rational ay, Rational by,
                                   std::size_t nx, std::size_t ny) -> Result<Grid2D> {
        if (nx == 0 || ny == 0 || nx > kMaxGridNodes || ny > kMaxGridNodes) {
            return make_error<Grid2D>(MathError::domain_error);
        }
        return zip_results(bx.subtract(ax), by.subtract(ay)).and_then(unpacked([&](const Rational& dx, const Rational& dy) {
            return dx.numerator() > 0 && dy.numerator() > 0 ? Result<Grid2D>{Grid2D{ax, bx, ay, by, nx, ny}}
                                                            : make_error<Grid2D>(MathError::domain_error);
        }));
    }

    [[nodiscard]] auto hx() const -> Result<Rational> {
        assert(nx <= static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()));
        return bx.subtract(ax) / Rational::from_int(static_cast<std::int64_t>(nx));
    }
    [[nodiscard]] auto hy() const -> Result<Rational> {
        assert(ny <= static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()));
        return by.subtract(ay) / Rational::from_int(static_cast<std::int64_t>(ny));
    }
    [[nodiscard]] auto node_x(std::size_t i) const -> Result<Rational> {
        if (i > nx) {
            return make_error<Rational>(MathError::domain_error);
        }
        assert(i <= static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()));
        return ax + Rational::from_int(static_cast<std::int64_t>(i)) * hx();
    }
    [[nodiscard]] auto node_y(std::size_t j) const -> Result<Rational> {
        if (j > ny) {
            return make_error<Rational>(MathError::domain_error);
        }
        assert(j <= static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()));
        return ay + Rational::from_int(static_cast<std::int64_t>(j)) * hy();
    }
};

// ---------------------------------------------------------------------------
// Mesh1D — a (possibly non-uniform) 1-D mesh of strictly increasing rational nodes.
// ---------------------------------------------------------------------------
// Used by the finite-element assembly, where element lengths may vary. nodes.size() >= 2.
struct Mesh1D {
    std::vector<Rational> nodes;  // strictly increasing, size >= 2

    [[nodiscard]] static auto from_nodes(std::vector<Rational> nodes) -> Result<Mesh1D> {
        if (nodes.size() < 2) {
            return make_error<Mesh1D>(MathError::domain_error);
        }
        const auto above = [](const Rational& before, const Rational& after) {
            return after.subtract(before).and_then([&](const Rational& d) {
                return d.numerator() > 0 ? Result<Rational>{after} : make_error<Rational>(MathError::domain_error);
            });
        };
        return try_fold(nodes | std::views::drop(1), nodes.front(), above).transform([&](const Rational&) { return Mesh1D{std::move(nodes)}; });
    }

    [[nodiscard]] static auto uniform(const Rational& a, const Rational& b, std::size_t n)
        -> Result<Mesh1D> {
        return Grid1D::make(a, b, n)
            .and_then([](const Grid1D& g) {
                return try_transform(std::views::iota(0UZ, g.num_nodes()), [&](std::size_t i) { return g.node(i); });
            })
            .transform([](std::vector<Rational> pts) { return Mesh1D{std::move(pts)}; });
    }

    [[nodiscard]] auto num_nodes() const noexcept -> std::size_t { return nodes.size(); }
    [[nodiscard]] auto num_elements() const noexcept -> std::size_t { return nodes.size() - 1; }
    [[nodiscard]] auto element_length(std::size_t e) const -> Result<Rational> {
        if (e + 1 >= nodes.size()) {
            return make_error<Rational>(MathError::domain_error);
        }
        return nodes[e + 1].subtract(nodes[e]);
    }
};

// ===========================================================================
// Public API — free functions (declarations; defined out-of-line below).
// ===========================================================================

// --- Finite difference (FDM) ------------------------------------------------

// The n x n first-derivative differentiation matrix on a uniform grid of spacing h. The
// interior rows use the requested scheme; a boundary row that would need a ghost point falls
// back to the one-sided (forward at the first row / backward at the last row) stencil so the
// matrix stays square without ghosts. central is 2nd-order interior, forward/backward 1st.
// Requires n >= 2 and h != 0, else domain_error.
[[nodiscard]] auto fdm_d1_matrix(std::size_t n, const Rational& h, DiffScheme scheme)
    -> Result<Matrix>;

// The n x n central second-derivative differentiation matrix tridiag(1, -2, 1)/h^2 on a
// uniform grid of spacing h (interior operator; homogeneous-Dirichlet boundaries are implied
// by truncation at the first/last row). Requires n >= 1 and h != 0, else domain_error.
[[nodiscard]] auto fdm_d2_matrix(std::size_t n, const Rational& h) -> Result<Matrix>;

// Solve the 1-D boundary-value problem -u''(x) = f(x) on [a, b] by the standard 3-point
// stencil on the uniform grid, EXACTLY over Q. f_nodal holds f sampled at EVERY grid node
// (num_nodes() entries; values at Dirichlet nodes are ignored). Dirichlet and Neumann
// conditions are supported at each end (the Neumann value is u'(a) at the left / u'(b) at the
// right, imposed by the 2nd-order ghost-node relation, which keeps the system tridiagonal).
// The tridiagonal system is solved by the exact Thomas algorithm (nimblecas.bandsolve). The
// full nodal solution (num_nodes() entries, boundary nodes included) is returned. A wrong
// f_nodal length is domain_error; a singular system (e.g. pure Neumann/Neumann, whose solution
// is only defined up to a constant) surfaces as domain_error from the solver.
[[nodiscard]] auto solve_poisson_1d(const Grid1D& grid, std::span<const Rational> f_nodal,
                                    const BoundaryCondition& left, const BoundaryCondition& right)
    -> Result<std::vector<Rational>>;

// The 5-point Laplacian operator matrix for -Δu on the interior of an (nx x ny)-interval
// rectangular grid with spacings hx, hy (homogeneous-Dirichlet coupling only; size
// (nx-1)(ny-1) square, lexicographic x-fastest ordering). Requires nx, ny >= 2 and hx, hy != 0.
[[nodiscard]] auto poisson_2d_laplacian(std::size_t nx, std::size_t ny, const Rational& hx,
                                        const Rational& hy) -> Result<Matrix>;

// Solve -Δu = f on the rectangle with Dirichlet data `boundary`, EXACTLY over Q, via the
// 5-point stencil and the exact rational dense solver (nimblecas.matrix). f and boundary are
// sampled exactly at rational points. Returns the interior nodal values as a (ny-1) x (nx-1)
// matrix (row j, column i => node (i+1, j+1)). Requires nx, ny >= 2 (a non-empty interior),
// else domain_error; any sampler error propagates.
[[nodiscard]] auto solve_poisson_2d(const Grid2D& grid, const RationalField2D& f,
                                    const RationalField2D& boundary) -> Result<Matrix>;

// --- Finite element (FEM) ---------------------------------------------------

// The global P1 (linear Lagrange) stiffness matrix K, K_ij = ∫ φ_i' φ_j', assembled element by
// element as (1/h_e)[[1,-1],[-1,1]]. On a uniform mesh the interior is tridiag(-1, 2, -1)/h
// exactly. Size num_nodes() x num_nodes(); no boundary conditions applied.
[[nodiscard]] auto fem_p1_stiffness(const Mesh1D& mesh) -> Result<Matrix>;

// The global P1 mass matrix M, M_ij = ∫ φ_i φ_j, assembled as (h_e/6)[[2,1],[1,2]]. Size
// num_nodes() x num_nodes(); no boundary conditions applied.
[[nodiscard]] auto fem_p1_mass(const Mesh1D& mesh) -> Result<Matrix>;

// The global P1 load vector b_i = ∫ f φ_i for a POLYNOMIAL source f (RationalPoly). Because
// f φ_i is a polynomial on each element, the element integrals are EXACT rationals (computed by
// exact antiderivative + evaluation). Size num_nodes().
[[nodiscard]] auto fem_p1_load(const Mesh1D& mesh, const RationalPoly& f)
    -> Result<std::vector<Rational>>;

// Solve the Galerkin P1 finite-element problem for -(a u')' + c u = f with constant rational a
// and c and polynomial source f, EXACTLY over Q. The global system (a K + c M) u = b is formed,
// Neumann data enters weakly as the natural boundary term (left: b_0 -= a*value; right:
// b_{N} += a*value; value = u' at that end), Dirichlet data is imposed by symmetric row/column
// elimination, and the reduced system is solved exactly (nimblecas.matrix). Returns the full
// nodal solution. A singular reduced system (e.g. pure homogeneous Neumann with c = 0) is
// domain_error.
[[nodiscard]] auto fem_p1_solve(const Mesh1D& mesh, const Rational& a_coeff,
                                const Rational& c_coeff, const RationalPoly& f,
                                const BoundaryCondition& left, const BoundaryCondition& right)
    -> Result<std::vector<Rational>>;

// The 3 x 3 P2 (quadratic Lagrange) element stiffness matrix (1/(3h))[[7,-8,1],[-8,16,-8],
// [1,-8,7]] for an element of length h (node order: left, mid, right). Exact over Q. h != 0.
[[nodiscard]] auto fem_p2_element_stiffness(const Rational& h) -> Result<Matrix>;

// The 3 x 3 P2 element mass matrix (h/30)[[4,2,-1],[2,16,2],[-1,2,4]] for an element of length
// h. Exact over Q.
[[nodiscard]] auto fem_p2_element_mass(const Rational& h) -> Result<Matrix>;

// --- Finite volume (FVM) ----------------------------------------------------

// Solve the 1-D steady diffusion / conservation law -(k u')' = f by a cell-centered finite
// volume method on the uniform grid, EXACTLY over Q. There are N = n_intervals cells; f_cells
// holds the cell-averaged source per cell (N entries). Constant diffusivity k != 0. Dirichlet
// values u_left, u_right are imposed at the domain endpoints x = a, x = b via half-cell
// face-flux reconstruction. The resulting rational tridiagonal system is solved by the exact
// Thomas algorithm. Returns the N cell-center values u_i (at x = a + (i + 1/2) h). A wrong
// f_cells length or k == 0 is domain_error.
[[nodiscard]] auto fvm_solve_diffusion_1d(const Grid1D& grid, const Rational& k,
                                          std::span<const Rational> f_cells,
                                          const Rational& u_left, const Rational& u_right)
    -> Result<std::vector<Rational>>;

// --- Method of lines (MoL) --------------------------------------------------

// The semi-discrete heat operator L for u_t = alpha u_xx: L = alpha/h^2 tridiag(1, -2, 1),
// an n x n matrix over the interior (homogeneous-Dirichlet) nodes. EXACT over Q — this is the
// operator du/dt = L u that the exact ODE machinery can integrate. Requires n >= 1, h != 0.
[[nodiscard]] auto mol_heat_operator(std::size_t n, const Rational& h, const Rational& alpha)
    -> Result<Matrix>;

// The semi-discrete advection operator L for u_t = -c u_x: L = -c D1 with the chosen FDM scheme
// (upwind = backward for c > 0). EXACT over Q. Requires n >= 2, h != 0.
[[nodiscard]] auto mol_advection_operator(std::size_t n, const Rational& h, const Rational& c,
                                          DiffScheme scheme) -> Result<Matrix>;

// Advance one Crank-Nicolson time step of du/dt = L u: (I - dt/2 L) u^{n+1} = (I + dt/2 L) u^n.
//
// NUMERICAL (this is the one deliberately floating-point routine in the module): L is converted
// to double, and the step solves a double-precision dense linear system. Crank-Nicolson is
// unconditionally stable for the diffusion operator (a NUMERICAL-ANALYSIS fact, not asserted
// here). Requires L square with L.rows() == u.size(); else domain_error. A singular (I - dt/2 L)
// is domain_error.
[[nodiscard]] auto crank_nicolson_step(const Matrix& l, std::span<const double> u, double dt)
    -> Result<std::vector<double>>;

}  // namespace nimblecas
