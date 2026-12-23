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
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bandsolve;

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
struct Grid1D {
    Rational a;
    Rational b;
    std::size_t n_intervals{};

    [[nodiscard]] static auto make(Rational a, Rational b, std::size_t n_intervals)
        -> Result<Grid1D> {
        if (n_intervals == 0) {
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
        if (nx == 0 || ny == 0) {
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
        const auto increasing = [](const auto& pair) {
            const auto& [before, after] = pair;
            return after.subtract(before).and_then([](const Rational& d) {
                return d.numerator() > 0 ? Result<void>{} : make_error<void>(MathError::domain_error);
            });
        };
        return try_for_each(nodes | std::views::adjacent<2>, increasing).transform([&] { return Mesh1D{std::move(nodes)}; });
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

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {
namespace {

// acc + a*b, exactly, propagating any Rational-op error. The recurring shape in RHS assembly.

// The product of a small fixed list of rationals, exactly.

// A rows x cols grid of zero rationals (Rational{} default is 0/1).
[[nodiscard]] auto zero_grid(std::size_t rows, std::size_t cols)
    -> std::vector<std::vector<Rational>> {
    return std::vector<std::vector<Rational>>(rows, std::vector<Rational>(cols));
}

// g[r][c] += v, exactly.
[[nodiscard]] auto add_into(std::vector<std::vector<Rational>>& g, std::size_t r, std::size_t c,
                            const Rational& v) -> Result<void> {
    Rational& entry = g[r][c];
    return entry.add(v).transform(assign_to(entry));
}

// The solution of the square system with the rows g and the right-hand side rhs, exact; singular => domain_error.
[[nodiscard]] auto solve_rows(std::vector<std::vector<Rational>> g, std::span<const Rational> rhs) -> Result<Matrix>;

// A dense Matrix copied into a mutable row grid (for in-place BC elimination).
[[nodiscard]] auto to_grid(const Matrix& m) -> std::vector<std::vector<Rational>> {
    auto g = zero_grid(m.rows(), m.cols());
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            g[i][j] = m.at(i, j);
        }
    }
    return g;
}

// A column matrix (k x 1) from a rational vector.
[[nodiscard]] auto column(std::span<const Rational> v) -> Result<Matrix> {
    std::vector<std::vector<Rational>> rows;
    rows.reserve(v.size());
    for (const auto& e : v) {
        rows.push_back({e});
    }
    return Matrix::from_rows(std::move(rows));
}

auto solve_rows(std::vector<std::vector<Rational>> g, std::span<const Rational> rhs) -> Result<Matrix> {
    return zip_results(Matrix::from_rows(std::move(g)), column(rhs))
        .and_then(unpacked([](const Matrix& a, const Matrix& b) { return a.solve(b); }));
}

// p(x) by Horner over Q, exactly.
[[nodiscard]] auto poly_eval(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    return try_fold(p.coefficients() | std::views::reverse, Rational{},
                    [&](const Rational& acc, const Rational& c) { return acc.multiply(x) + c; });
}

// The antiderivative of p with zero constant term (a[i+1] = c[i]/(i+1)).
[[nodiscard]] auto poly_integral(const RationalPoly& p) -> Result<RationalPoly> {
    const auto co = p.coefficients();
    if (co.empty()) {
        return RationalPoly{};
    }
    std::vector<Rational> c(co.size() + 1);  // c[0] = 0
    return try_for_each(std::views::iota(0UZ, co.size()), [&](std::size_t i) {
        assert(i < static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()));
        return co[i].divide(Rational::from_int(static_cast<std::int64_t>(i) + 1)).transform(assign_to(c[i + 1]));
    }).transform([&] { return RationalPoly::from_coeffs(std::move(c)); });
}

// The exact definite integral ∫_lo^hi p(x) dx.
[[nodiscard]] auto poly_definite(const RationalPoly& p, const Rational& lo, const Rational& hi)
    -> Result<Rational> {
    return poly_integral(p).and_then([&](const RationalPoly& anti) { return poly_eval(anti, hi) - poly_eval(anti, lo); });
}

// Rational -> double (numerator/denominator). Used only in the NUMERICAL Crank-Nicolson path.
[[nodiscard]] auto to_double(const Rational& r) noexcept -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

// Solve a dense double system A x = b (row-major a, size n) by Gaussian elimination with partial
// pivoting. NUMERICAL. A (near-)zero pivot yields domain_error (treated as singular).
[[nodiscard]] auto solve_dense_double(std::vector<double> a, std::size_t n, std::vector<double> b)
    -> Result<std::vector<double>> {
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t piv = col;
        double best = std::abs(a[col * n + col]);
        for (std::size_t r = col + 1; r < n; ++r) {
            const double v = std::abs(a[r * n + col]);
            if (v > best) {
                best = v;
                piv = r;
            }
        }
        if (best == 0.0) {
            return make_error<std::vector<double>>(MathError::domain_error);  // singular
        }
        if (piv != col) {
            for (std::size_t j = 0; j < n; ++j) {
                std::swap(a[col * n + j], a[piv * n + j]);
            }
            std::swap(b[col], b[piv]);
        }
        const double d = a[col * n + col];
        for (std::size_t r = col + 1; r < n; ++r) {
            const double f = a[r * n + col] / d;
            if (f != 0.0) {
                for (std::size_t j = col; j < n; ++j) {
                    a[r * n + j] -= f * a[col * n + j];
                }
                b[r] -= f * b[col];
            }
        }
    }
    std::vector<double> x(n);
    for (std::size_t i = n; i-- > 0;) {
        double s = b[i];
        for (std::size_t j = i + 1; j < n; ++j) {
            s -= a[i * n + j] * x[j];
        }
        x[i] = s / a[i * n + i];
    }
    return x;
}

}  // namespace

// --- Finite difference ------------------------------------------------------

auto fdm_d1_matrix(std::size_t n, const Rational& h, DiffScheme scheme) -> Result<Matrix> {
    if (n < 2 || h.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const auto assemble = [&](const Rational& invh, const Rational& ninvh, const Rational& invh2, const Rational& ninvh2) {
        auto g = zero_grid(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            const bool has_left = i > 0;
            const bool has_right = i + 1 < n;
            // Decide the stencil for this row: the requested scheme in the interior, one-sided at a
            // boundary row that lacks the needed neighbour.
            if (scheme == DiffScheme::central && has_left && has_right) {
                g[i][i - 1] = ninvh2;
                g[i][i + 1] = invh2;
            } else if (!has_left || (scheme == DiffScheme::forward && has_right)) {
                g[i][i] = ninvh;
                g[i][i + 1] = invh;
            } else {  // backward
                g[i][i - 1] = ninvh;
                g[i][i] = invh;
            }
        }
        return Matrix::from_rows(std::move(g));
    };
    const auto one = Rational::from_int(1);
    const auto invh = one.divide(h);                                // 1/h
    const auto invh2 = one / h.multiply(Rational::from_int(2));  // 1/(2h)
    return zip_results(invh, -invh, invh2, -invh2).and_then(unpacked(assemble));
}

auto fdm_d2_matrix(std::size_t n, const Rational& h) -> Result<Matrix> {
    if (n == 0 || h.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const auto off = Rational::from_int(1) / h.multiply(h);  // 1/h^2
    return zip_results(off, Rational::from_int(-2) * off).and_then(unpacked([n](const Rational& beside, const Rational& diag) {
        auto g = zero_grid(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            g[i][i] = diag;
            if (i > 0) {
                g[i][i - 1] = beside;
            }
            if (i + 1 < n) {
                g[i][i + 1] = beside;
            }
        }
        return Matrix::from_rows(std::move(g));
    }));
}

auto solve_poisson_1d(const Grid1D& grid, std::span<const Rational> f_nodal,
                      const BoundaryCondition& left, const BoundaryCondition& right)
    -> Result<std::vector<Rational>> {
    const std::size_t N = grid.n_intervals;
    const std::size_t nn = grid.num_nodes();
    if (f_nodal.size() != nn) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }

    // The full nodal solution; Dirichlet nodes are known immediately.
    std::vector<Rational> u(nn);
    if (left.kind == BCKind::dirichlet) {
        u[0] = left.value;
    }
    if (right.kind == BCKind::dirichlet) {
        u[N] = right.value;
    }

    // The unknown node range [lo, hi]: a Dirichlet end removes its node, a Neumann end keeps it.
    const std::size_t lo = (left.kind == BCKind::dirichlet) ? 1u : 0u;
    const std::size_t hi = (right.kind == BCKind::dirichlet) ? (N - 1) : N;
    const Rational two = Rational::from_int(2);

    // The right-hand side of the equation of node k, before known neighbours are moved to it. The
    // left-hand side is 2 u_k minus the neighbours, one of which counts twice at a Neumann end.
    const auto source = [&](std::size_t k, const Rational& h, const Rational& h2) -> Result<Rational> {
        const auto load = h2.multiply(f_nodal[k]);
        if (k == 0 && left.kind == BCKind::neumann) {
            // Ghost u_{-1} = u_1 - 2 h g gives 2 u_0 - 2 u_1 = h^2 f_0 - 2 h g.
            return load - two.multiply(h) * left.value;
        }
        if (k == N && right.kind == BCKind::neumann) {
            // Ghost u_{N+1} = u_{N-1} + 2 h g gives -2 u_{N-1} + 2 u_N = h^2 f_N + 2 h g.
            return load + two.multiply(h) * right.value;
        }
        return load;  // interior node: -u_{k-1} + 2 u_k - u_{k+1} = h^2 f_k
    };

    const auto solve = [&](const Rational& h, const Rational& h2) -> Result<std::vector<Rational>> {
        if (lo > hi) {  // no interior unknowns (e.g. N == 1 with Dirichlet at both ends)
            return u;
        }
        // Assemble the tridiagonal system over the unknown nodes; every equation couples only to its
        // neighbours, so the operator stays tridiagonal even with the ghost-node Neumann rows.
        const std::size_t m = hi - lo + 1;
        std::vector<Rational> sub(m - 1);
        std::vector<Rational> diag(m, two);
        std::vector<Rational> super(m - 1);
        std::vector<Rational> rhs(m);
        return try_for_each(std::views::iota(0UZ, m), [&](std::size_t j) {
            const std::size_t k = lo + j;  // global node index
            const bool at_left = k == 0;   // only for a Neumann end
            const bool at_right = k == N;
            // A neighbour that is an unknown couples into the matrix; a known one (Dirichlet) moves to
            // the right-hand side as s - c u_known.
            const Rational lc = Rational::from_int(at_right ? -2 : -1);
            const Rational rc = Rational::from_int(at_left ? -2 : -1);
            return source(k, h, h2)
                .and_then([&](const Rational& s) -> Result<Rational> {
                    if (at_left) {
                        return s;
                    }
                    if (k > lo) {
                        sub[j - 1] = lc;
                        return s;
                    }
                    return s + lc.negate() * u[k - 1];
                })
                .and_then([&](const Rational& s) -> Result<Rational> {
                    if (at_right) {
                        return s;
                    }
                    if (k < hi) {
                        super[j] = rc;
                        return s;
                    }
                    return s + rc.negate() * u[k + 1];
                })
                .transform(assign_to(rhs[j]));
        }).and_then([&] {
            return solve_tridiagonal(sub, diag, super, rhs);
        }).transform([&](const std::vector<Rational>& solution) {
            std::ranges::copy(solution, u.begin() + static_cast<std::ptrdiff_t>(lo));
            return std::move(u);
        });
    };
    return grid.spacing().and_then([&](const Rational& h) {
        return h.multiply(h).and_then([&](const Rational& h2) { return solve(h, h2); });
    });
}

namespace {

// The coefficients of the 5-point stencil: 1/hx^2 and 1/hy^2, their negatives, and 2/hx^2 + 2/hy^2.
struct FivePoint {
    Rational ix;
    Rational iy;
    Rational nix;
    Rational niy;
    Rational center;
};

[[nodiscard]] auto five_point(const Rational& hx, const Rational& hy) -> Result<FivePoint> {
    const auto one = Rational::from_int(1);
    const auto two = Rational::from_int(2);
    return zip_results(hx.multiply(hx), hy.multiply(hy))
        .and_then(unpacked([&](const Rational& hx2, const Rational& hy2) { return zip_results(one.divide(hx2), one.divide(hy2)); }))
        .and_then(unpacked([&](const Rational& ix, const Rational& iy) {
            return zip_results(ix.negate(), iy.negate(), two.multiply(ix) + two.multiply(iy))
                .transform(unpacked([&](const Rational& nix, const Rational& niy, const Rational& center) {
                    return FivePoint{ix, iy, nix, niy, center};
                }));
        }));
}

}  // namespace

auto poisson_2d_laplacian(std::size_t nx, std::size_t ny, const Rational& hx, const Rational& hy)
    -> Result<Matrix> {
    if (nx < 2 || ny < 2 || hx.is_zero() || hy.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return five_point(hx, hy).and_then([&](const FivePoint& stencil) {
        const std::size_t mx = nx - 1;
        const std::size_t my = ny - 1;
        const std::size_t total = mx * my;
        auto g = zero_grid(total, total);
        for (std::size_t jj = 0; jj < my; ++jj) {
            for (std::size_t ii = 0; ii < mx; ++ii) {
                const std::size_t p = jj * mx + ii;
                g[p][p] = stencil.center;
                if (ii > 0) {
                    g[p][p - 1] = stencil.nix;
                }
                if (ii + 1 < mx) {
                    g[p][p + 1] = stencil.nix;
                }
                if (jj > 0) {
                    g[p][p - mx] = stencil.niy;
                }
                if (jj + 1 < my) {
                    g[p][p + mx] = stencil.niy;
                }
            }
        }
        return Matrix::from_rows(std::move(g));
    });
}

auto solve_poisson_2d(const Grid2D& grid, const RationalField2D& f,
                      const RationalField2D& boundary) -> Result<Matrix> {
    if (grid.nx < 2 || grid.ny < 2) {
        return make_error<Matrix>(MathError::domain_error);  // empty interior
    }
    if (!f || !boundary) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const std::size_t mx = grid.nx - 1;
    const std::size_t my = grid.ny - 1;
    const std::size_t total = mx * my;
    auto g = zero_grid(total, total);
    std::vector<Rational> rhs(total);

    // Fills the row of the interior node (ii, jj) at (x, y) and returns its right-hand side. For
    // each neighbour: an interior neighbour couples into the matrix (coeff -1/h^2); a boundary
    // neighbour moves its Dirichlet value to the RHS as s += (1/h^2)*g_bdry.
    const auto equation = [&](const FivePoint& c, std::size_t ii, std::size_t jj, const Rational& x, const Rational& y) {
        const std::size_t p = jj * mx + ii;
        auto& row = g[p];
        row[p] = c.center;
        const auto with_boundary = [&](const Rational& s, const Rational& weight, const Rational& bx, const Rational& by) {
            return s + weight * boundary(bx, by);
        };
        return f(x, y)
            .and_then([&](const Rational& s) -> Result<Rational> {  // x-left
                if (ii > 0) {
                    row[p - 1] = c.nix;
                    return s;
                }
                return grid.node_x(0).and_then([&](const Rational& x0) { return with_boundary(s, c.ix, x0, y); });
            })
            .and_then([&](const Rational& s) -> Result<Rational> {  // x-right
                if (ii + 1 < mx) {
                    row[p + 1] = c.nix;
                    return s;
                }
                return grid.node_x(grid.nx).and_then([&](const Rational& xn) { return with_boundary(s, c.ix, xn, y); });
            })
            .and_then([&](const Rational& s) -> Result<Rational> {  // y-down
                if (jj > 0) {
                    row[p - mx] = c.niy;
                    return s;
                }
                return grid.node_y(0).and_then([&](const Rational& y0) { return with_boundary(s, c.iy, x, y0); });
            })
            .and_then([&](const Rational& s) -> Result<Rational> {  // y-up
                if (jj + 1 < my) {
                    row[p + mx] = c.niy;
                    return s;
                }
                return grid.node_y(grid.ny).and_then([&](const Rational& yn) { return with_boundary(s, c.iy, x, yn); });
            })
            .transform(assign_to(rhs[p]));
    };
    return zip_results(grid.hx(), grid.hy())
        .and_then(unpacked(five_point))
        .and_then([&](const FivePoint& c) {
            return try_for_each(std::views::iota(0UZ, my), [&](std::size_t jj) {
                return grid.node_y(jj + 1).and_then([&](const Rational& y) {
                    return try_for_each(std::views::iota(0UZ, mx), [&](std::size_t ii) {
                        return grid.node_x(ii + 1).and_then([&](const Rational& x) { return equation(c, ii, jj, x, y); });
                    });
                });
            });
        })
        .and_then([&] { return solve_rows(std::move(g), rhs); })
        .and_then([&](const Matrix& solution) {
            // Reshape the (total x 1) solution into (my x mx).
            std::vector<std::vector<Rational>> out(my, std::vector<Rational>(mx));
            for (std::size_t jj = 0; jj < my; ++jj) {
                for (std::size_t ii = 0; ii < mx; ++ii) {
                    out[jj][ii] = solution.at(jj * mx + ii, 0);
                }
            }
            return Matrix::from_rows(std::move(out));
        });
}

namespace {

// The global matrix of a mesh from the element matrices [[d, o], [o, d]]: element(h_e, scatter)
// computes d and o and returns scatter(d, o).
template <typename Element>
[[nodiscard]] auto assemble_p1(const Mesh1D& mesh, const Element& element) -> Result<Matrix> {
    const std::size_t nn = mesh.num_nodes();
    auto g = zero_grid(nn, nn);
    return try_for_each(std::views::iota(0UZ, mesh.num_elements()), [&](std::size_t e) {
        const std::size_t next = e + 1;
        const auto scatter = [&](const Rational& diagonal, const Rational& off) {
            return add_into(g, e, e, diagonal)
                .and_then([&] { return add_into(g, e, next, off); })
                .and_then([&] { return add_into(g, next, e, off); })
                .and_then([&] { return add_into(g, next, next, diagonal); });
        };
        return mesh.element_length(e).and_then([&](const Rational& he) { return element(he, scatter); });
    }).and_then([&] { return Matrix::from_rows(std::move(g)); });
}

}  // namespace

// --- Finite element ---------------------------------------------------------

auto fem_p1_stiffness(const Mesh1D& mesh) -> Result<Matrix> {
    // Element stiffness (1/h_e)[[1,-1],[-1,1]].
    return assemble_p1(mesh, [](const Rational& he, const auto& scatter) {
        return Rational::from_int(1).divide(he).and_then([&](const Rational& ke) {
            return ke.negate().and_then([&](const Rational& nke) { return scatter(ke, nke); });
        });
    });
}

auto fem_p1_mass(const Mesh1D& mesh) -> Result<Matrix> {
    // Element mass (h_e/6)[[2,1],[1,2]].
    return assemble_p1(mesh, [](const Rational& he, const auto& scatter) {
        return he.divide(Rational::from_int(3)).and_then([&](const Rational& third) {
            return he.divide(Rational::from_int(6)).and_then([&](const Rational& sixth) { return scatter(third, sixth); });
        });
    });
}

auto fem_p1_load(const Mesh1D& mesh, const RationalPoly& f) -> Result<std::vector<Rational>> {
    std::vector<Rational> b(mesh.num_nodes());
    return try_for_each(std::views::iota(0UZ, mesh.num_elements()), [&](std::size_t e) {
        const std::size_t next = e + 1;
        const Rational& x0 = mesh.nodes[e];
        const Rational& x1 = mesh.nodes[next];
        const auto he = x1.subtract(x0);
        const auto invh = Rational::from_int(1) / he;  // 1/h_e
        // phi0 = (x1 - x)/h_e = x1/h_e - (1/h_e) x and phi1 = (x - x0)/h_e = -x0/h_e + (1/h_e) x.
        return zip_results(invh, -invh, x1 / he, -(x0 / he))
            .and_then(unpacked([&](const Rational& rise, const Rational& fall, const Rational& x1h, const Rational& nx0h) {
                return zip_results(f.multiply(RationalPoly::from_coeffs({x1h, fall})), f.multiply(RationalPoly::from_coeffs({nx0h, rise})));
            }))
            .and_then(unpacked([&](const RationalPoly& f0, const RationalPoly& f1) {
                return zip_results(poly_definite(f0, x0, x1), poly_definite(f1, x0, x1));
            }))
            .and_then(unpacked([&](const Rational& i0, const Rational& i1) {
                return b[e].add(i0).transform(assign_to(b[e])).and_then([&] { return b[next].add(i1).transform(assign_to(b[next])); });
            }));
    }).transform([&] { return std::move(b); });
}

namespace {

// Solves the assembled system (rows ag, right-hand side b) after imposing the boundary data.
[[nodiscard]] auto solve_with_boundary(std::vector<std::vector<Rational>> ag, std::vector<Rational> b, const Rational& a_coeff,
                                       const BoundaryCondition& left, const BoundaryCondition& right)
    -> Result<std::vector<Rational>> {
    const std::size_t nn = b.size();
    // Collect the Dirichlet constraints.
    struct Dbc {
        std::size_t idx;
        Rational val;
    };
    std::vector<Dbc> dir;
    if (left.kind == BCKind::dirichlet) {
        dir.push_back({0, left.value});
    }
    if (right.kind == BCKind::dirichlet) {
        dir.push_back({nn - 1, right.value});
    }
    // Neumann natural boundary terms: left b_0 -= a*g_left; right b_{N} += a*g_right.
    const auto natural_left = [&]() -> Result<void> {
        return left.kind == BCKind::neumann ? (b.front() - a_coeff.multiply(left.value)).transform(assign_to(b.front())) : Result<void>{};
    };
    const auto natural_right = [&]() -> Result<void> {
        return right.kind == BCKind::neumann ? (b.back() + a_coeff.multiply(right.value)).transform(assign_to(b.back())) : Result<void>{};
    };
    // Symmetric elimination: first move the Dirichlet columns to the RHS (using the ORIGINAL A),
    // then zero their rows/columns and pin the diagonal to 1 with b = value.
    const auto move_column = [&](const Dbc& d) {
        return try_for_each(std::views::iota(0UZ, nn), [&](std::size_t i) {
            return (b[i] - ag[i][d.idx].multiply(d.val)).transform(assign_to(b[i]));
        });
    };
    return natural_left()
        .and_then(natural_right)
        .and_then([&] { return try_for_each(dir, move_column); })
        .and_then([&] {
            for (const auto& d : dir) {
                for (std::size_t i = 0; i < nn; ++i) {
                    ag[d.idx][i] = Rational{};
                    ag[i][d.idx] = Rational{};
                }
                ag[d.idx][d.idx] = Rational::from_int(1);
                b[d.idx] = d.val;
            }
            return solve_rows(std::move(ag), b);
        })
        .transform([nn](const Matrix& solution) {
            std::vector<Rational> u(nn);
            for (std::size_t i = 0; i < nn; ++i) {
                u[i] = solution.at(i, 0);
            }
            return u;
        });
}

}  // namespace

auto fem_p1_solve(const Mesh1D& mesh, const Rational& a_coeff, const Rational& c_coeff,
                  const RationalPoly& f, const BoundaryCondition& left,
                  const BoundaryCondition& right) -> Result<std::vector<Rational>> {
    const auto scaled = [](const Result<Matrix>& m, const Rational& factor) {
        return m.and_then([&](const Matrix& matrix) { return matrix.scale(factor); });
    };
    // A = a K + c M
    return zip_results(scaled(fem_p1_stiffness(mesh), a_coeff) + scaled(fem_p1_mass(mesh), c_coeff), fem_p1_load(mesh, f))
        .and_then(unpacked([&](const Matrix& amat, std::vector<Rational> load) {
            return solve_with_boundary(to_grid(amat), std::move(load), a_coeff, left, right);
        }));
}

namespace {

// Build a 3 x 3 element matrix (scale) * [[integer pattern]].
[[nodiscard]] auto p2_element(const Rational& scale,
                              const std::array<std::array<std::int64_t, 3>, 3>& pat)
    -> Result<Matrix> {
    return try_transform(pat, [&](const auto& row) {
        return try_transform(row, [&](std::int64_t entry) { return scale.multiply(Rational::from_int(entry)); });
    }).and_then([](std::vector<std::vector<Rational>> g) { return Matrix::from_rows(std::move(g)); });
}

}  // namespace

auto fem_p2_element_stiffness(const Rational& h) -> Result<Matrix> {
    if (h.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const auto scale = Rational::from_int(1) / h.multiply(Rational::from_int(3));  // 1/(3h)
    return scale.and_then([](const Rational& s) { return p2_element(s, {{{7, -8, 1}, {-8, 16, -8}, {1, -8, 7}}}); });
}

auto fem_p2_element_mass(const Rational& h) -> Result<Matrix> {
    if (h.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return h.divide(Rational::from_int(30)).and_then([](const Rational& scale) {  // h/30
        return p2_element(scale, {{{4, 2, -1}, {2, 16, 2}, {-1, 2, 4}}});
    });
}

// --- Finite volume ----------------------------------------------------------

auto fvm_solve_diffusion_1d(const Grid1D& grid, const Rational& k, std::span<const Rational> f_cells,
                            const Rational& u_left, const Rational& u_right)
    -> Result<std::vector<Rational>> {
    const std::size_t N = grid.n_intervals;
    if (k.is_zero()) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    if (f_cells.size() != N) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    const auto two = Rational::from_int(2);
    std::vector<Rational> sub(N == 0 ? 0 : N - 1, Rational::from_int(-1));
    std::vector<Rational> diag(N);
    std::vector<Rational> super(N == 0 ? 0 : N - 1, Rational::from_int(-1));
    std::vector<Rational> rhs(N);

    // Base interior balance (k/dx) tridiag(-1, 2, -1) u = f dx, scaled by dx/k to a pure
    // tridiag with rhs (dx^2/k) f. A boundary cell adds +1 to its diagonal (half-cell face)
    // and 2*u_boundary to its RHS.
    const auto cell = [&](const Rational& dx2_over_k, std::size_t i) {
        const bool first = i == 0;
        const bool last = i == N - 1;
        diag[i] = Rational::from_int(2 + (first ? 1 : 0) + (last ? 1 : 0));
        return dx2_over_k.multiply(f_cells[i])
            .and_then([&](const Rational& s) { return first ? s + two.multiply(u_left) : Result<Rational>{s}; })
            .and_then([&](const Rational& s) { return last ? s + two.multiply(u_right) : Result<Rational>{s}; })
            .transform(assign_to(rhs[i]));
    };
    return grid.spacing()
        .and_then([&](const Rational& dx) { return dx.multiply(dx) / k; })  // dx^2 / k (scales the cell source term)
        .and_then([&](const Rational& dx2_over_k) {
            return try_for_each(std::views::iota(0UZ, N), [&](std::size_t i) { return cell(dx2_over_k, i); });
        })
        .and_then([&] { return solve_tridiagonal(sub, diag, super, rhs); });
}

// --- Method of lines --------------------------------------------------------

auto mol_heat_operator(std::size_t n, const Rational& h, const Rational& alpha) -> Result<Matrix> {
    return fdm_d2_matrix(n, h).and_then([&](const Matrix& d2) { return d2.scale(alpha); });  // L = alpha * tridiag(1,-2,1)/h^2
}

auto mol_advection_operator(std::size_t n, const Rational& h, const Rational& c, DiffScheme scheme)
    -> Result<Matrix> {
    return zip_results(fdm_d1_matrix(n, h, scheme), c.negate())  // L = -c D1
        .and_then(unpacked([](const Matrix& d1, const Rational& nc) { return d1.scale(nc); }));
}

auto crank_nicolson_step(const Matrix& l, std::span<const double> u, double dt)
    -> Result<std::vector<double>> {
    if (!l.is_square() || l.rows() != u.size()) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::size_t n = l.rows();
    const double half = dt * 0.5;
    // A = I - (dt/2) L ; B = I + (dt/2) L (both in double — this is the NUMERICAL step).
    std::vector<double> amat(n * n);
    std::vector<double> bmat(n * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const double lij = to_double(l.at(i, j));
            const double id = (i == j) ? 1.0 : 0.0;
            amat[i * n + j] = id - half * lij;
            bmat[i * n + j] = id + half * lij;
        }
    }
    // rhs = B u.
    std::vector<double> rhs(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        double acc = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            acc += bmat[i * n + j] * u[j];
        }
        rhs[i] = acc;
    }
    return solve_dense_double(std::move(amat), n, std::move(rhs));
}

}  // namespace nimblecas
