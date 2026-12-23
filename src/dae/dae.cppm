// NimbleCAS exact linear differential-algebraic equations (DAE): index-1 semi-explicit
// plus arbitrary-index regular pencils via shuffle-algorithm index reduction.
// @author Olumuyiwa Oluwasanmi
//
// A semi-explicit linear DAE couples a differential block to an algebraic constraint:
//
//     x'(t) = A x(t) + B y(t) + p(t)     (differential part; x has nd components)
//     0     = C x(t) + D y(t) + q(t)     (algebraic part;    y has na components)
//
// where A (nd x nd), B (nd x na), C (na x nd), D (na x na) are EXACT rational matrices and
// the forcings p, q are vectors of truncated power series over Q. Such a system is index 1
// exactly when the constraint Jacobian D is INVERTIBLE: then the algebraic variables are
// determined pointwise by the differential ones,
//
//     y = -D^{-1} (C x + q),
//
// and substituting this into the differential block collapses the DAE to a plain linear ODE
// in x alone,
//
//     x' = (A - B D^{-1} C) x + (p - B D^{-1} q).
//
// We form the reduced coefficient matrix M = A - B D^{-1} C and the reduced forcing vector
// r = p - B D^{-1} q (a matrix-times-series-vector product, exact over Q), solve the linear
// ODE system x' = M x + r with x(0) = x0 EXACTLY via the power-series engine
// nimblecas.ode::solve_first_order_system (the graded Picard/Taylor recursion), and then
// recover y = -D^{-1}(C x + q) coefficient by coefficient.
//
// HONESTY. Everything here is EXACT over Q, returned as truncated power series to the
// requested `order` (terms x^0 .. x^{order-1}); there is no floating point and no rounding.
// The reduction is valid precisely for the LINEAR INDEX-1 case, i.e. D invertible. A
// SINGULAR D means the constraint does not pin down y and the problem has higher index
// (index >= 2), which requires index reduction (repeated differentiation of the constraint)
// that this module does NOT perform — such a system is rejected here with
// MathError::domain_error as the honest boundary of the method. The caller supplies only the
// differential initial data x0; the algebraic initial value is NOT free but DETERMINED by
// consistency, y(0) = -D^{-1}(C x0 + q(0)), and is produced as the x^0 coefficient of the
// returned y. Rule 32 railway: every rational/series/matrix error is propagated; dimension
// mismatches, a non-invertible D, and order 0 surface as MathError::domain_error.

export module nimblecas.dae;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.powerseries;
import nimblecas.ode;

export namespace nimblecas {

// The exact solution of a linear index-1 DAE as truncated power series over Q: x holds the
// nd differential components and y the na algebraic components, each a PowerSeries of the
// requested order. y is the consistent algebraic trajectory -D^{-1}(C x + q).
struct DaeSolution {
    std::vector<PowerSeries> x;  // differential variables, nd components
    std::vector<PowerSeries> y;  // algebraic variables, na components
};

// Solve the semi-explicit linear index-1 DAE
//     x' = A x + B y + p,     0 = C x + D y + q,     x(0) = x0
// exactly as truncated power series with `order` coefficients (terms x^0 .. x^{order-1}).
//
// Shapes (else MathError::domain_error): A is nd x nd, B is nd x na, C is na x nd, D is
// na x na; p has length nd, q has length na, x0 has length nd; order >= 1. D must be
// INVERTIBLE — a singular D is a higher-index (not index-1) problem and is rejected with
// domain_error (see the module honesty note). The forcing series p, q may carry any order;
// each component is retruncated to `order` (zero-padded or truncated) before use.
//
// Method: reduce to M = A - B D^{-1} C and r = p - B D^{-1} q, solve x' = M x + r with
// x(0) = x0 via nimblecas.ode::solve_first_order_system, then set y = -D^{-1}(C x + q).
// Every error from the rational, matrix, power-series, or ODE layers is propagated.
[[nodiscard]] auto solve_linear_index1_dae(const Matrix& A, const Matrix& B, const Matrix& C,
                                           const Matrix& D, const std::vector<PowerSeries>& p,
                                           const std::vector<PowerSeries>& q,
                                           const std::vector<Rational>& x0, std::size_t order)
    -> Result<DaeSolution>;

// ===========================================================================
// Higher-index LINEAR CONSTANT-COEFFICIENT DAEs via index reduction.
// ===========================================================================
//
// General linear constant-coefficient DAE (a matrix pencil driven by a forcing series):
//
//     E x'(t) = A x(t) + f(t),     x(0) = x0,
//
// with E, A EXACT rational n x n matrices (E MAY BE SINGULAR) and f a vector of truncated
// power series over Q. When E is invertible this is already an ODE (index 0); when it is
// singular the constraints hidden in the zero rows of E must be DIFFERENTIATED to expose the
// dynamics. We reduce the index by the classical SHUFFLE ALGORITHM (Gantmacher): at each step
// split off the left null space W of E (the rows w with w E = 0), giving the algebraic
// constraints (W A) x + (W f) = 0; differentiate them, (W A) x' = -(W f)', and replace the
// zero rows of the pencil with W A while carrying the surviving differential rows of E along.
// Each pass raises the rank of E; the number of passes needed until E becomes invertible is
// the DIFFERENTIATION INDEX of the DAE (index 0 = already an ODE). Once E is invertible the
// system is a plain linear ODE x' = E^{-1} A x + E^{-1} f, solved EXACTLY over Q by the
// power-series engine nimblecas.ode::solve_first_order_system, exactly as the index-1 path
// reduces onto ode.
//
// HIDDEN CONSTRAINTS / CONSISTENCY. Every constraint (W A) x + (W f) = 0 accumulated during
// reduction must hold along the true trajectory, hence at t = 0 it constrains x0. The union of
// these rows defines the affine CONSISTENCY MANIFOLD of admissible initial vectors. We expose
// whether a given x0 lies on it, and can orthogonally PROJECT x0 onto it (exactly over Q).
//
// HONESTY. This is scoped to LINEAR CONSTANT-COEFFICIENT DAEs with a REGULAR pencil (that is,
// det(sE - A) is not identically zero). NONLINEAR or VARIABLE-COEFFICIENT higher-index DAEs
// are OUT OF SCOPE and are not attempted here (a caller reaching for them should treat this as
// not_implemented). A genuinely SINGULAR / non-regular pencil (the shuffle never terminates:
// E stays singular after n passes) is rejected with MathError::domain_error rather than
// returning a wrong answer. The DIFFERENTIATION INDEX used is the number of constraint
// differentiations to reach an ODE. Index reduction differentiates f, and the forcing is
// truncated to `order` BEFORE reduction, so for a genuinely non-terminating forcing the top
// ~index coefficients of the solution are lost under differentiation — and this is NOT
// recovered by supplying f at a higher input order (it is retruncated to `order` first).
// The exact case is therefore POLYNOMIAL / TERMINATING forcing (as nimblecas.ode supports)
// whose terms all lie within `order`: that is exact to `order`. Everything is EXACT over Q.

// How to treat an initial vector that does not lie on the DAE's hidden constraint manifold.
enum class ConsistencyPolicy : std::uint8_t {
    require,     // reject an inconsistent initial vector with MathError::domain_error
    project,     // orthogonally project it (over Q) onto the manifold, then solve
    underlying,  // solve the underlying ODE from the given vector as-is (may leave the manifold)
};

// Exact solution of a general linear constant-coefficient DAE obtained by index reduction.
// x holds the n state components as truncated power series to the requested order; index is
// the computed differentiation index (0 = the pencil is already an ODE, 1 = index-1, ...);
// consistent reports whether the ORIGINALLY supplied initial vector satisfied every hidden
// constraint at t = 0 (before any projection under ConsistencyPolicy::project).
struct LinearDaeSolution {
    std::vector<PowerSeries> x;  // n state components
    std::size_t index{0};        // differentiation index
    bool consistent{true};       // did the supplied x0 lie on the constraint manifold?
};

// Split solution of a possibly higher-index SEMI-EXPLICIT linear DAE (same block layout as
// solve_linear_index1_dae, but D need NOT be invertible): x are the nd differential and y the
// na algebraic components, plus the computed index and the consistency of the supplied guess.
struct SemiExplicitDaeSolution {
    std::vector<PowerSeries> x;  // differential components, nd
    std::vector<PowerSeries> y;  // algebraic components, na
    std::size_t index{0};
    bool consistent{true};
};

// The differentiation index of the regular matrix pencil (E, A): the number of times the
// algebraic constraints must be differentiated to expose an explicit ODE for x'. E and A must
// be square and equal-sized (else domain_error). Index 0 means E is already invertible. A
// non-regular pencil (det(sE - A) identically zero — the shuffle fails to terminate) yields
// domain_error. Forcing-independent.
[[nodiscard]] auto linear_dae_index(const Matrix& E, const Matrix& A) -> Result<std::size_t>;

// Whether x0 is a consistent initial value for E x' = A x + f, i.e. it satisfies every hidden
// algebraic constraint accumulated during index reduction, evaluated at t = 0. Shapes: E, A
// are n x n, f and x0 have length n, order >= 1 (else domain_error); non-regular pencil is
// domain_error.
[[nodiscard]] auto linear_dae_is_consistent(const Matrix& E, const Matrix& A,
                                            const std::vector<PowerSeries>& f,
                                            const std::vector<Rational>& x0, std::size_t order)
    -> Result<bool>;

// Orthogonally project x0 (exactly over Q) onto the affine constraint manifold of
// E x' = A x + f at t = 0, returning the nearest consistent initial vector; an already
// consistent x0 is returned unchanged. Shapes / non-regular pencil errors as above.
[[nodiscard]] auto project_to_consistent(const Matrix& E, const Matrix& A,
                                          const std::vector<PowerSeries>& f,
                                          const std::vector<Rational>& x0, std::size_t order)
    -> Result<std::vector<Rational>>;

// Solve the general linear constant-coefficient DAE E x' = A x + f(t), x(0) = x0, exactly as
// truncated power series with `order` coefficients (terms x^0 .. x^{order-1}), by index
// reduction (the shuffle algorithm) onto nimblecas.ode. Shapes (else domain_error): E, A are
// n x n; f and x0 have length n; order >= 1. E may be singular. `policy` selects how an
// inconsistent x0 is handled (require / project / underlying). Returns the state trajectory,
// the computed differentiation index, and whether the supplied x0 was consistent. A
// non-regular pencil is rejected with domain_error; every rational/series/matrix/ode error is
// propagated.
[[nodiscard]] auto solve_linear_dae(const Matrix& E, const Matrix& A,
                                    const std::vector<PowerSeries>& f,
                                    const std::vector<Rational>& x0, std::size_t order,
                                    ConsistencyPolicy policy = ConsistencyPolicy::require)
    -> Result<LinearDaeSolution>;

// Solve a possibly HIGHER-INDEX semi-explicit linear DAE
//     x' = A x + B y + p,     0 = C x + D y + q,     [x; y](0) = [x0; y0]
// (the block layout of solve_linear_index1_dae, but with NO requirement that D be invertible).
// It is embedded as the general DAE E z' = M z + f with z = [x; y], E = diag(I_nd, 0_na),
// M = [[A, B], [C, D]], f = [p; q], solved by solve_linear_dae, then split back into x and y.
// Because higher index constrains the initial data, the FULL guess [x0; y0] is supplied and,
// under the default ConsistencyPolicy::project, projected onto the constraint manifold (so a
// merely approximate y0 guess is corrected exactly). Shapes as in solve_linear_index1_dae with
// y0 of length na; order >= 1. Non-regular pencil / shape errors are domain_error.
[[nodiscard]] auto solve_semiexplicit_dae(const Matrix& A, const Matrix& B, const Matrix& C,
                                          const Matrix& D, const std::vector<PowerSeries>& p,
                                          const std::vector<PowerSeries>& q,
                                          const std::vector<Rational>& x0,
                                          const std::vector<Rational>& y0, std::size_t order,
                                          ConsistencyPolicy policy = ConsistencyPolicy::project)
    -> Result<SemiExplicitDaeSolution>;

// ===========================================================================
// Variable-coefficient & Nonlinear DAEs (exact over Q via Hensel/Taylor lifting)
// ===========================================================================

using SeriesMatrix = std::vector<std::vector<PowerSeries>>;
using DaeOperator = std::function<Result<std::vector<PowerSeries>>(
    const std::vector<PowerSeries>&, const std::vector<PowerSeries>&)>;
using DaeConstraintOperator =
    std::function<Result<std::vector<PowerSeries>>(const std::vector<PowerSeries>&)>;

// Solve a variable-coefficient semi-explicit index-1 DAE:
//     x'(t) = A(t) x(t) + B(t) y(t) + p(t),     0 = C(t) x(t) + D(t) y(t) + q(t),     x(0) = x0
// where A, B, C, D are matrices of PowerSeries over Q and D(0) is invertible.
// Exact over Q to `order` coefficients (t^0 .. t^{order-1}).
[[nodiscard]] auto solve_variable_coeff_index1_dae(
    const SeriesMatrix& A, const SeriesMatrix& B, const SeriesMatrix& C, const SeriesMatrix& D,
    const std::vector<PowerSeries>& p, const std::vector<PowerSeries>& q,
    const std::vector<Rational>& x0, std::size_t order) -> Result<DaeSolution>;

// Solve a nonlinear semi-explicit index-1 DAE:
//     x'(t) = f(x(t), y(t)),     0 = g(x(t), y(t)),     x(0) = x0, y(0) = y0
// via exact Hensel lifting over Q. Requires consistent (x0, y0) with g(x0, y0) == 0 and
// invertible algebraic Jacobian dg_dy0 = (dg/dy)(x0, y0).
[[nodiscard]] auto solve_nonlinear_index1_dae(const DaeOperator& f, const DaeOperator& g,
                                              const Matrix& dg_dy0,
                                              const std::vector<Rational>& x0,
                                              const std::vector<Rational>& y0, std::size_t order)
    -> Result<DaeSolution>;

// Solve a nonlinear Hessenberg index-2 DAE:
//     x'(t) = f(x(t), y(t)),     0 = h(x(t)),     x(0) = x0, y(0) = y0
// via exact Hensel lifting over Q. Requires consistent (x0, y0) with h(x0) == 0 and
// d/dt h(x)(0) == 0, and invertible index-2 decoupling matrix
// dh_dx0_df_dy0 = (dh/dx)(x0) * (df/dy)(x0, y0).
[[nodiscard]] auto solve_nonlinear_index2_dae(const DaeOperator& f,
                                              const DaeConstraintOperator& h,
                                              const Matrix& dh_dx0_df_dy0,
                                              const std::vector<Rational>& x0,
                                              const std::vector<Rational>& y0, std::size_t order)
    -> Result<DaeSolution>;

}  // namespace nimblecas

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {
namespace {

using SeriesVec = std::vector<PowerSeries>;

// Retruncate a power series to exactly `order` coefficients: zero-pads a shorter forcing
// (e.g. a low-degree polynomial) or truncates a longer one to the working ring Q[[x]]/(x^order).
[[nodiscard]] auto retruncate(const PowerSeries& s, std::size_t order) -> Result<PowerSeries> {
    const auto c = s.coefficients();
    return PowerSeries::from_coeffs(std::vector<Rational>(c.begin(), c.end()), order);
}

// Retruncate every component of a series vector to `order`.
[[nodiscard]] auto retruncate_vec(const SeriesVec& v, std::size_t order) -> Result<SeriesVec> {
    return try_transform(v, [order](const PowerSeries& s) { return retruncate(s, order); });
}

// Exact rational-matrix times series-vector: given m (rows x cols) and v (cols components,
// each of order `order`), return the rows-component vector whose i-th entry is
// sum_j m(i,j) * v[j], accumulated in the truncated series ring. Fails with domain_error on
// a shape mismatch and propagates any rational/series error.
[[nodiscard]] auto mat_series_vec(const Matrix& m, const SeriesVec& v, std::size_t order)
    -> Result<SeriesVec> {
    if (m.cols() != v.size()) {
        return make_error<SeriesVec>(MathError::domain_error);
    }
    return try_transform(std::views::iota(0UZ, m.rows()), [&](std::size_t i) {
        return PowerSeries::zero(order).and_then([&](PowerSeries seed) {
            return try_fold(std::views::iota(0UZ, m.cols()), std::move(seed),
                            [&](const PowerSeries& row, std::size_t j) { return row + v[j].scale(m.at(i, j)); });
        });
    });
}

// Componentwise sum of two equal-length series vectors.
[[nodiscard]] auto vec_add(const SeriesVec& a, const SeriesVec& b) -> Result<SeriesVec> {
    if (a.size() != b.size()) {
        return make_error<SeriesVec>(MathError::domain_error);
    }
    return try_transform(std::views::iota(0UZ, a.size()), [&](std::size_t i) { return a[i].add(b[i]); });
}

// Componentwise difference of two equal-length series vectors (a - b).
[[nodiscard]] auto vec_subtract(const SeriesVec& a, const SeriesVec& b) -> Result<SeriesVec> {
    if (a.size() != b.size()) {
        return make_error<SeriesVec>(MathError::domain_error);
    }
    return try_transform(std::views::iota(0UZ, a.size()), [&](std::size_t i) { return a[i].subtract(b[i]); });
}

// ---------------------------------------------------------------------------
// Exact-over-Q linear-algebra helpers for index reduction (the shuffle algorithm).
// ---------------------------------------------------------------------------

using RatRows = std::vector<std::vector<Rational>>;

// Copy a Matrix into row-of-rationals form for elimination scratch work.
[[nodiscard]] auto mat_to_rows(const Matrix& m) -> RatRows {
    RatRows rows;
    rows.reserve(m.rows());
    for (std::size_t i = 0; i < m.rows(); ++i) {
        std::vector<Rational> row;
        row.reserve(m.cols());
        for (std::size_t j = 0; j < m.cols(); ++j) {
            row.push_back(m.at(i, j));
        }
        rows.push_back(std::move(row));
    }
    return rows;
}

// Rank of a set of rational rows (all of common width): built through Matrix::rank over Q.
[[nodiscard]] auto ratrows_rank(RatRows rows) -> std::int64_t {
    if (rows.empty()) {
        return 0;
    }
    // Ragged rows never happen on our uniform rows; be conservative.
    return Matrix::from_rows(std::move(rows)).transform([](const Matrix& m) { return m.rank(); }).value_or(0);
}

// The sum of the products a_j b_j, exactly.
[[nodiscard]] auto dot(std::span<const Rational> a, std::span<const Rational> b, const Rational& start) -> Result<Rational> {
    return try_fold(std::views::zip(a, b), start, [](const Rational& sum, const auto& pair) {
        const auto& [x, y] = pair;
        return sum + x.multiply(y);
    });
}

// Reduced row echelon form of `a` (a.size() rows, `cols` columns) in place over Q, with
// partial pivoting on nonzero pivots. Returns the list of pivot columns in row order (so pivot
// i sits in row i). Overflow in the exact rational arithmetic is propagated.
[[nodiscard]] auto rref(RatRows& a, std::size_t cols) -> Result<std::vector<std::size_t>> {
    std::vector<std::size_t> pivots;
    // Scales the pivot row to a pivot of 1 and clears the rest of its column.
    const auto reduce = [&](std::size_t prow, std::size_t col) {
        const Rational pivot = a[prow][col];
        const auto clear = [&](std::vector<Rational>& row) -> Result<void> {
            const Rational factor = row[col];
            if (factor.is_zero()) {
                return {};
            }
            return try_for_each(std::views::iota(0UZ, cols), [&](std::size_t j) {
                return (row[j] - a[prow][j].multiply(factor)).transform(assign_to(row[j]));
            });
        };
        return try_for_each(std::views::iota(0UZ, cols), [&](std::size_t j) { return a[prow][j].divide(pivot).transform(assign_to(a[prow][j])); })
            .and_then([&] {
                return try_for_each(std::views::iota(0UZ, a.size()), [&](std::size_t r) { return r == prow ? Result<void>{} : clear(a[r]); });
            });
    };
    return try_for_each(std::views::iota(0UZ, cols), [&](std::size_t col) -> Result<void> {
        const std::size_t prow = pivots.size();
        const auto found = std::ranges::find_if(a | std::views::drop(prow), [&](const auto& row) { return !row[col].is_zero(); });
        if (found == a.end()) {
            return {};  // free column
        }
        std::swap(a[prow], *found);
        return reduce(prow, col).transform([&] { pivots.push_back(col); });
    }).transform([&] { return std::move(pivots); });
}

// Right null space of M (m x n): a basis of { v in Q^n : M v = 0 }, returned as rows (each a
// length-n vector). Computed from the RREF: every non-pivot (free) column yields one basis
// vector by setting that free coordinate to 1 and back-substituting the pivots.
[[nodiscard]] auto right_null_space_rows(const Matrix& m) -> Result<RatRows> {
    const std::size_t n = m.cols();
    RatRows a = mat_to_rows(m);
    return rref(a, n).and_then([&](const std::vector<std::size_t>& pivots) {
        std::vector<bool> is_pivot(n, false);
        for (const auto c : pivots) {
            is_pivot[c] = true;
        }
        auto free_columns = std::views::iota(0UZ, n) | std::views::filter([&](std::size_t c) { return !is_pivot[c]; });
        return try_transform(free_columns, [&](std::size_t fc) {
            std::vector<Rational> v(n, Rational::from_int(0));
            v[fc] = Rational::from_int(1);
            return try_for_each(std::views::iota(0UZ, pivots.size()), [&](std::size_t i) {
                return a[i][fc].negate().transform(assign_to(v[pivots[i]]));  // pivot var = -(free-column entry)
            }).transform([&] { return std::move(v); });
        });
    });
}

// Left null space of a square E (n x n): rows w (length n) with w E = 0, i.e. the right null
// space of E^T. Empty exactly when E is invertible.
[[nodiscard]] auto left_null_space_rows(const Matrix& e) -> Result<RatRows> {
    return e.transpose().and_then(right_null_space_rows);
}

// Given the null-space rows W (d x n, independent) select r = n - d unit rows e_i that
// complete W to a nonsingular n x n matrix [rows...; W]. Returns the chosen coordinate indices.
[[nodiscard]] auto complete_with_units(const RatRows& w, std::size_t n) -> std::vector<std::size_t> {
    RatRows basis = w;  // start from the null-space rows
    std::vector<std::size_t> chosen;
    const std::size_t need = n - w.size();
    for (std::size_t i = 0; i < n && chosen.size() < need; ++i) {
        std::vector<Rational> unit(n, Rational::from_int(0));
        unit[i] = Rational::from_int(1);
        basis.push_back(std::move(unit));
        if (static_cast<std::size_t>(ratrows_rank(basis)) == basis.size()) {
            chosen.push_back(i);  // independent: keep it
        } else {
            basis.pop_back();  // dependent: drop it
        }
    }
    return chosen;
}

// Negate every component of a series vector.
[[nodiscard]] auto neg_vec(const SeriesVec& v) -> Result<SeriesVec> {
    return try_transform(v, [](const PowerSeries& s) { return s.scale(Rational::from_int(-1)); });
}

// Differentiate every component of a series vector (d/dt in the truncated ring).
[[nodiscard]] auto deriv_vec(const SeriesVec& v) -> Result<SeriesVec> {
    return try_transform(v, [](const PowerSeries& s) { return s.derivative(); });
}

// The reduced (index-1 / ODE) form produced by the shuffle algorithm, plus the accumulated
// hidden constraints Gc x + gc = 0 that consistent initial data must satisfy.
struct Reduction {
    Matrix e;       // reduced pencil E*, guaranteed INVERTIBLE
    Matrix a;       // reduced pencil A*
    SeriesVec f;    // reduced forcing f* (order-`order` series)
    std::size_t index{0};
    RatRows gc_mat;   // stacked constraint matrix rows (k x n)
    SeriesVec gc_frc;  // stacked constraint forcings (k), order-`order` series
    std::size_t n{0};
};

// Run the shuffle algorithm on E x' = A x + f (f already retruncated to `order`), reducing to
// an invertible pencil and counting the differentiation index. Fails with domain_error if the
// pencil is non-regular (still singular after n passes) and propagates every exact error.
// One pass of the shuffle algorithm: the constraints w E = 0 of the pencil are collected,
// differentiated and put in the place of the rows of E that they make dependent.
[[nodiscard]] auto shuffled(Reduction red, const RatRows& w, std::size_t order) -> Result<Reduction> {
    const std::size_t n = red.n;
    const auto next_pencil = [&](const Matrix& a2, const SeriesVec& wf) {
        const RatRows a2_rows = mat_to_rows(a2);
        // Accumulate the (undifferentiated) hidden constraints on the trajectory.
        red.gc_mat.insert(red.gc_mat.end(), a2_rows.begin(), a2_rows.end());
        red.gc_frc.insert(red.gc_frc.end(), wf.begin(), wf.end());
        // Differential rows to keep: r unit selections completing W to full rank.
        const std::vector<std::size_t> keep = complete_with_units(w, n);
        const RatRows e_rows = mat_to_rows(red.e);
        const RatRows a_rows = mat_to_rows(red.a);
        // New pencil: E_new = [E rows kept ; A2],  A_new = [A rows kept ; 0].
        RatRows e_new;
        RatRows a_new;
        e_new.reserve(n);
        a_new.reserve(n);
        SeriesVec f_new;
        f_new.reserve(n);
        for (const std::size_t i : keep) {
            e_new.push_back(e_rows[i]);
            a_new.push_back(a_rows[i]);
            f_new.push_back(red.f[i]);
        }
        for (const auto& row : a2_rows) {
            e_new.push_back(row);
            a_new.push_back(std::vector<Rational>(n, Rational::from_int(0)));  // no x-term
        }
        // Differentiated constraint forcing: -(W f)'.
        return deriv_vec(wf).and_then(neg_vec).and_then([&](SeriesVec tail) {
            std::ranges::move(tail, std::back_inserter(f_new));
            return zip_results(Matrix::from_rows(std::move(e_new)), Matrix::from_rows(std::move(a_new)));
        }).transform(unpacked([&](Matrix e_next, Matrix a_next) {
            red.e = std::move(e_next);
            red.a = std::move(a_next);
            red.f = std::move(f_new);
            ++red.index;
            return std::move(red);
        }));
    };
    // Algebraic constraint block A2 x + (W f) = 0 with A2 = W A; W is d x n (d >= 1 here).
    return Matrix::from_rows(w)
        .and_then([&](const Matrix& wmat) { return zip_results(wmat.multiply(red.a), mat_series_vec(wmat, red.f, order)); })
        .and_then(unpacked(next_pencil));
}

[[nodiscard]] auto shuffle_reduce(Matrix e, Matrix a, SeriesVec f, std::size_t order)
    -> Result<Reduction> {
    const std::size_t n = e.rows();
    struct Pass {
        Reduction red;
        bool invertible;
    };
    Reduction start{std::move(e), std::move(a), std::move(f), 0, {}, {}, n};
    return try_while(Pass{std::move(start), false}, [](const Pass& p) { return !p.invertible; }, [&](Pass p) {
        return left_null_space_rows(p.red.e).and_then([&](const RatRows& w) -> Result<Pass> {
            if (w.empty()) {
                return Pass{std::move(p.red), true};  // E invertible: reduction complete
            }
            if (p.red.index == n) {
                return make_error<Pass>(MathError::domain_error);  // non-regular pencil
            }
            return shuffled(std::move(p.red), w, order).transform([](Reduction next) { return Pass{std::move(next), false}; });
        });
    }).transform([](Pass p) { return std::move(p.red); });
}

// Consistency residual of x0 against the accumulated constraints: entry k is
// sum_j gc_mat[k][j] x0[j] + gc_frc[k](0). x0 is consistent iff every entry is zero.
[[nodiscard]] auto constraint_residual(const RatRows& gc_mat, const SeriesVec& gc_frc,
                                       const std::vector<Rational>& x0)
    -> Result<std::vector<Rational>> {
    return try_transform(std::views::iota(0UZ, gc_mat.size()), [&](std::size_t k) {
        return dot(gc_mat[k], x0, gc_frc[k].coefficient(0));  // forcing value at t = 0
    });
}

[[nodiscard]] auto all_zero(const std::vector<Rational>& v) -> bool {
    return std::ranges::all_of(v, [](const Rational& r) { return r.is_zero(); });
}

// Orthogonally project x0 (exactly over Q) onto { x : Gc x = h } with h = -gc(0), where Gc is
// the accumulated constraint matrix. Reduces Gc to a maximal independent row set Gr (so
// Gr Gr^T is invertible) and returns x0 - Gr^T (Gr Gr^T)^{-1} (Gr x0 - hr).
[[nodiscard]] auto project_onto_manifold(const RatRows& gc_mat, const SeriesVec& gc_frc,
                                         const std::vector<Rational>& x0, std::size_t n)
    -> Result<std::vector<Rational>> {
    if (gc_mat.empty()) {
        return x0;  // no constraints: every x0 is consistent
    }
    // Select a maximal set of independent constraint rows.
    RatRows basis;
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < gc_mat.size(); ++i) {
        basis.push_back(gc_mat[i]);
        if (static_cast<std::size_t>(ratrows_rank(basis)) == basis.size()) {
            keep.push_back(i);
        } else {
            basis.pop_back();
        }
    }
    if (keep.empty()) {
        return x0;  // all constraints trivial (zero rows)
    }
    // Gr x0 - hr, as a k x 1 matrix; `basis` holds the rows of Gr, and h = -gc(0) on the kept rows.
    const auto residual = [&](const std::vector<Rational>& hr) {
        return try_transform(std::views::iota(0UZ, keep.size()), [&](std::size_t i) {
            return (dot(basis[i], x0, Rational{}) - hr[i]).transform([](const Rational& r) { return std::vector<Rational>{r}; });
        }).and_then([](RatRows rows) { return Matrix::from_rows(std::move(rows)); });
    };
    const auto corrected = [&](const Matrix& corr) {
        return try_transform(std::views::iota(0UZ, n), [&](std::size_t j) { return x0[j].subtract(corr.at(j, 0)); });
    };
    return zip_results(try_transform(keep, [&](std::size_t i) { return gc_frc[i].coefficient(0).negate(); }),
                       Matrix::from_rows(basis))  // k x n, full row rank
        .and_then(unpacked([&](const std::vector<Rational>& hr, const Matrix& gr) {
            return gr.transpose().and_then([&](const Matrix& grt) {
                return gr.multiply(grt)  // k x k, invertible (Gr full row rank)
                    .and_then([&](const Matrix& ggt) {
                        // (Gr Gr^T) lambda = residual, k x 1
                        return residual(hr).and_then([&](const Matrix& res) { return ggt.solve(res); });
                    })
                    .and_then([&](const Matrix& lambda) { return grt.multiply(lambda); });  // Gr^T lambda, n x 1
            });
        }))
        .and_then(corrected);
}

// x' = M x + r, x(0) = x0, exactly as truncated series. The vector field is autonomous in the
// series ring: r is a fixed series vector.
[[nodiscard]] auto solve_affine_system(Matrix m, SeriesVec r, const std::vector<Rational>& x0, std::size_t order)
    -> Result<SeriesVec> {
    const SystemOperator field = [m = std::move(m), r = std::move(r), order](const SeriesVec& u) {
        return mat_series_vec(m, u, order).and_then([&](const SeriesVec& mx) { return vec_add(mx, r); });
    };
    return solve_first_order_system(field, x0, order);
}

// Validate the general-DAE shapes and retruncate the forcing to `order`. On success returns
// the working forcing vector.
[[nodiscard]] auto prepare_general_dae(const Matrix& e, const Matrix& a, const SeriesVec& f,
                                       const std::vector<Rational>& x0, std::size_t order)
    -> Result<SeriesVec> {
    if (order == 0 || !e.is_square() || !a.is_square() || e.rows() != a.rows()) {
        return make_error<SeriesVec>(MathError::domain_error);
    }
    const std::size_t n = e.rows();
    if (n == 0 || f.size() != n || x0.size() != n) {
        return make_error<SeriesVec>(MathError::domain_error);
    }
    return retruncate_vec(f, order);
}

}  // namespace

auto solve_linear_index1_dae(const Matrix& A, const Matrix& B, const Matrix& C, const Matrix& D,
                             const SeriesVec& p, const SeriesVec& q, const std::vector<Rational>& x0,
                             std::size_t order) -> Result<DaeSolution> {
    if (order == 0) {
        return make_error<DaeSolution>(MathError::domain_error);
    }
    // Shape validation: A (nd x nd), D (na x na) fix the two block sizes; the off-diagonal
    // blocks and the forcing/initial vectors must be consistent with them.
    if (!A.is_square() || !D.is_square()) {
        return make_error<DaeSolution>(MathError::domain_error);
    }
    const std::size_t nd = A.rows();
    const std::size_t na = D.rows();
    if (B.rows() != nd || B.cols() != na || C.rows() != na || C.cols() != nd) {
        return make_error<DaeSolution>(MathError::domain_error);
    }
    if (p.size() != nd || q.size() != na || x0.size() != nd) {
        return make_error<DaeSolution>(MathError::domain_error);
    }

    // The algebraic variables y = -D^{-1}(C x + q) = (-D^{-1}) (C x + q).
    const auto algebraic = [&](const Matrix& Dinv, const SeriesVec& qr, const SeriesVec& x) {
        return mat_series_vec(C, x, order)
            .and_then([&](const SeriesVec& Cx) { return vec_add(Cx, qr); })
            .and_then([&](const SeriesVec& Cxq) {
                return Dinv.scale(Rational::from_int(-1)).and_then([&](const Matrix& negDinv) { return mat_series_vec(negDinv, Cxq, order); });
            });
    };
    // Index-1 pivot: D must be invertible. A singular D (higher index) fails here as
    // domain_error — this module does not perform index reduction.
    return D.inverse().and_then([&](const Matrix& Dinv) {
        return B.multiply(Dinv).and_then([&](const Matrix& BDinv) {
            // Reduced coefficient matrix M = A - B D^{-1} C, and the forcings in the working ring
            // Q[[x]]/(x^order).
            return zip_results(A - BDinv.multiply(C), retruncate_vec(p, order), retruncate_vec(q, order))
                .and_then(unpacked([&](Matrix M, const SeriesVec& pr, const SeriesVec& qr) {
                    // Reduced forcing r = p - B D^{-1} q.
                    return mat_series_vec(BDinv, qr, order)
                        .and_then([&](const SeriesVec& BDinvq) { return vec_subtract(pr, BDinvq); })
                        .and_then([&](SeriesVec r) { return solve_affine_system(std::move(M), std::move(r), x0, order); })
                        .and_then([&](SeriesVec x) {
                            return algebraic(Dinv, qr, x).transform([&](SeriesVec y) { return DaeSolution{std::move(x), std::move(y)}; });
                        });
                }));
        });
    });
}

// ===========================================================================
// Higher-index linear constant-coefficient DAE implementation.
// ===========================================================================

auto linear_dae_index(const Matrix& E, const Matrix& A) -> Result<std::size_t> {
    if (!E.is_square() || !A.is_square() || E.rows() != A.rows()) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    const std::size_t n = E.rows();
    if (n == 0) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    // The index is forcing-independent; reduce with a zero forcing (order 1 suffices).
    return PowerSeries::zero(1)
        .and_then([&](const PowerSeries& zero) { return shuffle_reduce(E, A, SeriesVec(n, zero), 1); })
        .transform([](const Reduction& red) { return red.index; });
}

auto linear_dae_is_consistent(const Matrix& E, const Matrix& A, const SeriesVec& f,
                              const std::vector<Rational>& x0, std::size_t order) -> Result<bool> {
    return prepare_general_dae(E, A, f, x0, order)
        .and_then([&](SeriesVec fr) { return shuffle_reduce(E, A, std::move(fr), order); })
        .and_then([&](const Reduction& red) { return constraint_residual(red.gc_mat, red.gc_frc, x0); })
        .transform(all_zero);
}

auto project_to_consistent(const Matrix& E, const Matrix& A, const SeriesVec& f,
                           const std::vector<Rational>& x0, std::size_t order)
    -> Result<std::vector<Rational>> {
    return prepare_general_dae(E, A, f, x0, order)
        .and_then([&](SeriesVec fr) { return shuffle_reduce(E, A, std::move(fr), order); })
        .and_then([&](const Reduction& red) { return project_onto_manifold(red.gc_mat, red.gc_frc, x0, red.n); });
}

auto solve_linear_dae(const Matrix& E, const Matrix& A, const SeriesVec& f,
                      const std::vector<Rational>& x0, std::size_t order, ConsistencyPolicy policy)
    -> Result<LinearDaeSolution> {
    // The initial vector to use for an inconsistent x0, according to policy.
    const auto resolved = [&](const Reduction& red) -> Result<std::vector<Rational>> {
        switch (policy) {
            case ConsistencyPolicy::require: return make_error<std::vector<Rational>>(MathError::domain_error);
            case ConsistencyPolicy::project: return project_onto_manifold(red.gc_mat, red.gc_frc, x0, red.n);
            case ConsistencyPolicy::underlying: break;  // solve the underlying ODE from x0 as given
        }
        return x0;
    };
    // The invertible-pencil DAE as the ODE x' = E*^{-1} A* x + E*^{-1} f*.
    const auto solve_reduced = [&](const Reduction& red, const std::vector<Rational>& start) {
        return red.e.inverse().and_then([&](const Matrix& einv) {
            return zip_results(einv.multiply(red.a), mat_series_vec(einv, red.f, order));
        }).and_then(unpacked([&](Matrix m, SeriesVec r) { return solve_affine_system(std::move(m), std::move(r), start, order); }));
    };
    return prepare_general_dae(E, A, f, x0, order)
        // Index reduction: shuffle to an invertible pencil, collecting hidden constraints.
        .and_then([&](SeriesVec fr) { return shuffle_reduce(E, A, std::move(fr), order); })
        .and_then([&](const Reduction& red) {
            // Consistency of the supplied x0 against the accumulated constraints at t = 0.
            return constraint_residual(red.gc_mat, red.gc_frc, x0).transform(all_zero).and_then([&](bool consistent) {
                return (consistent ? Result<std::vector<Rational>>{x0} : resolved(red))
                    .and_then([&](const std::vector<Rational>& start) { return solve_reduced(red, start); })
                    .transform([&](SeriesVec x) { return LinearDaeSolution{std::move(x), red.index, consistent}; });
            });
        });
}

auto solve_semiexplicit_dae(const Matrix& A, const Matrix& B, const Matrix& C, const Matrix& D,
                            const SeriesVec& p, const SeriesVec& q, const std::vector<Rational>& x0,
                            const std::vector<Rational>& y0, std::size_t order,
                            ConsistencyPolicy policy) -> Result<SemiExplicitDaeSolution> {
    if (order == 0 || !A.is_square() || !D.is_square()) {
        return make_error<SemiExplicitDaeSolution>(MathError::domain_error);
    }
    const std::size_t nd = A.rows();
    const std::size_t na = D.rows();
    if (B.rows() != nd || B.cols() != na || C.rows() != na || C.cols() != nd) {
        return make_error<SemiExplicitDaeSolution>(MathError::domain_error);
    }
    if (p.size() != nd || q.size() != na || x0.size() != nd || y0.size() != na) {
        return make_error<SemiExplicitDaeSolution>(MathError::domain_error);
    }
    const std::size_t n = nd + na;
    const Rational zero = Rational::from_int(0);
    const Rational one = Rational::from_int(1);

    // E = diag(I_nd, 0_na).
    RatRows e_rows(n, std::vector<Rational>(n, zero));
    for (std::size_t i = 0; i < nd; ++i) {
        e_rows[i][i] = one;
    }
    // M = [[A, B], [C, D]].
    RatRows m_rows(n, std::vector<Rational>(n, zero));
    for (std::size_t i = 0; i < nd; ++i) {
        for (std::size_t j = 0; j < nd; ++j) {
            m_rows[i][j] = A.at(i, j);
        }
        for (std::size_t j = 0; j < na; ++j) {
            m_rows[i][nd + j] = B.at(i, j);
        }
    }
    for (std::size_t i = 0; i < na; ++i) {
        for (std::size_t j = 0; j < nd; ++j) {
            m_rows[nd + i][j] = C.at(i, j);
        }
        for (std::size_t j = 0; j < na; ++j) {
            m_rows[nd + i][nd + j] = D.at(i, j);
        }
    }
    // f = [p; q], z0 = [x0; y0].
    SeriesVec f;
    f.reserve(n);
    for (const auto& s : p) {
        f.push_back(s);
    }
    for (const auto& s : q) {
        f.push_back(s);
    }
    std::vector<Rational> z0;
    z0.reserve(n);
    z0.insert(z0.end(), x0.begin(), x0.end());
    z0.insert(z0.end(), y0.begin(), y0.end());

    return zip_results(Matrix::from_rows(std::move(e_rows)), Matrix::from_rows(std::move(m_rows)))
        .and_then(unpacked([&](const Matrix& E, const Matrix& M) { return solve_linear_dae(E, M, f, z0, order, policy); }))
        .transform([nd](LinearDaeSolution sol) {
            // Split z back into x (first nd) and y (last na).
            const auto middle = sol.x.begin() + static_cast<std::ptrdiff_t>(nd);
            SemiExplicitDaeSolution out;
            out.index = sol.index;
            out.consistent = sol.consistent;
            out.y.assign(std::move_iterator(middle), std::move_iterator(sol.x.end()));
            sol.x.erase(middle, sol.x.end());
            out.x = std::move(sol.x);
            return out;
        });
}

namespace {

auto validate_series_matrix(const SeriesMatrix& m, std::size_t rows, std::size_t cols,
                            std::size_t order) -> Result<SeriesMatrix> {
    if (m.size() != rows) {
        return make_error<SeriesMatrix>(MathError::domain_error);
    }
    return try_transform(m, [&](const SeriesVec& row) {
        return row.size() == cols ? retruncate_vec(row, order) : make_error<SeriesVec>(MathError::domain_error);
    });
}

auto eval_series_vec_at(const SeriesVec& v, std::size_t k) -> std::vector<Rational> {
    std::vector<Rational> out;
    out.reserve(v.size());
    for (const auto& s : v) {
        out.push_back(s.coefficient(k));
    }
    return out;
}

auto mat_vec_mul_rat(const Matrix& m, const std::vector<Rational>& v) -> Result<std::vector<Rational>> {
    if (m.cols() != v.size()) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    return try_transform(std::views::iota(0UZ, m.rows()), [&](std::size_t i) {
        return try_fold(std::views::iota(0UZ, m.cols()), Rational::from_int(0),
                        [&](const Rational& acc, std::size_t j) { return acc + m.at(i, j).multiply(v[j]); });
    });
}

// The coefficients of a vector of series, by the power of t: c[k][i] belongs to t^k of component i.
using Coefficients = std::vector<std::vector<Rational>>;

auto zero_coefficients(std::size_t order, std::size_t n) -> Coefficients {
    return Coefficients(order, std::vector<Rational>(n, Rational::from_int(0)));
}

auto build_series_vec(const Coefficients& coeffs, std::size_t n, std::size_t order) -> Result<SeriesVec> {
    return try_transform(std::views::iota(0UZ, n), [&](std::size_t i) {
        std::vector<Rational> c;
        c.reserve(order);
        for (std::size_t k = 0; k < order; ++k) {
            c.push_back(coeffs[k][i]);
        }
        return PowerSeries::from_coeffs(std::move(c), order);
    });
}

auto as_domain_error(MathError) -> MathError { return MathError::domain_error; }

// The solution with the first `order` coefficients of x and y.
auto solution_of(const Coefficients& x, std::size_t nd, const Coefficients& y, std::size_t na, std::size_t order) -> Result<DaeSolution> {
    return zip_results(build_series_vec(x, nd, order), build_series_vec(y, na, order))
        .transform(unpacked([](SeriesVec xs, SeriesVec ys) { return DaeSolution{std::move(xs), std::move(ys)}; }))
        .transform_error(as_domain_error);
}

// v if it has n components, which an operator given by the caller must return.
auto with_size(SeriesVec v, std::size_t n) -> Result<SeriesVec> {
    return v.size() == n ? Result<SeriesVec>{std::move(v)} : make_error<SeriesVec>(MathError::domain_error);
}

// next[i] = (coefficient k of v[i]) * factor
auto store_scaled(const SeriesVec& v, std::size_t k, const Rational& factor, std::vector<Rational>& next) -> Result<void> {
    return try_for_each(std::views::iota(0UZ, next.size()), [&](std::size_t i) {
        return v[i].coefficient(k).multiply(factor).transform(assign_to(next[i]));
    });
}

// The march over the powers of t for a variable-coefficient index-1 DAE. The matrices and
// forcings have the working order.
class VariableMarch {
public:
    VariableMarch(std::array<SeriesMatrix, 4> matrices, SeriesVec p, SeriesVec q, Matrix d0_inverse,
                  const std::vector<Rational>& x0, std::size_t order)
        : m_(std::move(matrices)), p_(std::move(p)), q_(std::move(q)), d0_inverse_(std::move(d0_inverse)), order_(order),
          x_(zero_coefficients(order, x0.size())), y_(zero_coefficients(order, q_.size())) {
        x_[0] = x0;
    }

    auto run() -> Result<DaeSolution> {
        return solve_y(0)
            .and_then([&] {
                return try_for_each(std::views::iota(0UZ, order_ - 1), [&](std::size_t k) {
                    return solve_x(k).and_then([&] { return solve_y(k + 1); });
                });
            })
            .and_then([&] { return solution_of(x_, p_.size(), y_, q_.size(), order_); });
    }

private:
    // acc + the sum over j of (coefficient m of row[j]) v[j]
    static auto add_row(const Rational& acc, const SeriesVec& row, std::size_t m, const std::vector<Rational>& v) -> Result<Rational> {
        return try_fold(std::views::iota(0UZ, v.size()), acc,
                        [&](const Rational& sum, std::size_t j) { return sum + row[j].coefficient(m).multiply(v[j]); });
    }

    // D(0) y_k = -(q_k + the terms with C, and with the higher coefficients of D)
    auto solve_y(std::size_t k) -> Result<void> {
        const auto& [A, B, C, D] = m_;
        return try_transform(std::views::iota(0UZ, q_.size()), [&](std::size_t i) {
            return -try_fold(std::views::iota(0UZ, k + 1), q_[i].coefficient(k),
                             [&](const Rational& acc, std::size_t m) { return add_row(acc, C[i], m, x_[k - m]); })
                        .and_then([&](const Rational& start) {
                            return try_fold(std::views::iota(1UZ, k + 1), start,
                                            [&](const Rational& acc, std::size_t m) { return add_row(acc, D[i], m, y_[k - m]); });
                        });
        })
            .and_then([&](const std::vector<Rational>& rhs) { return mat_vec_mul_rat(d0_inverse_, rhs); })
            .transform(assign_to(y_[k]));
    }

    // (k + 1) x_(k+1) = p_k + the terms with A and B
    auto solve_x(std::size_t k) -> Result<void> {
        const auto& [A, B, C, D] = m_;
        const auto rate = [&](std::size_t i) {
            return try_fold(std::views::iota(0UZ, k + 1), p_[i].coefficient(k), [&](const Rational& acc, std::size_t m) {
                return add_row(acc, A[i], m, x_[k - m]).and_then([&](const Rational& sum) { return add_row(sum, B[i], m, y_[k - m]); });
            });
        };
        return Rational::make(1, static_cast<std::int64_t>(k + 1)).and_then([&](const Rational& inv_kp1) {
            return try_for_each(std::views::iota(0UZ, p_.size()), [&](std::size_t i) {
                return (rate(i) * inv_kp1).transform(assign_to(x_[k + 1][i]));
            });
        });
    }

    std::array<SeriesMatrix, 4> m_;  // A, B, C, D
    SeriesVec p_;
    SeriesVec q_;
    Matrix d0_inverse_;
    std::size_t order_;
    Coefficients x_;
    Coefficients y_;
};

}  // namespace

auto solve_variable_coeff_index1_dae(const SeriesMatrix& A, const SeriesMatrix& B,
                                     const SeriesMatrix& C, const SeriesMatrix& D,
                                     const std::vector<PowerSeries>& p,
                                     const std::vector<PowerSeries>& q,
                                     const std::vector<Rational>& x0, std::size_t order)
    -> Result<DaeSolution> {
    if (order == 0) {
        return make_error<DaeSolution>(MathError::domain_error);
    }
    const std::size_t nd = x0.size();
    const std::size_t na = q.size();
    if (p.size() != nd) {
        return make_error<DaeSolution>(MathError::domain_error);
    }
    // D(0) must be invertible for index 1.
    const auto inverse_at_zero = [na](const SeriesMatrix& Dr) {
        RatRows d0_rows(na, std::vector<Rational>(na, Rational::from_int(0)));
        for (std::size_t i = 0; i < na; ++i) {
            for (std::size_t j = 0; j < na; ++j) {
                d0_rows[i][j] = Dr[i][j].coefficient(0);
            }
        }
        return Matrix::from_rows(std::move(d0_rows)).and_then([](const Matrix& d0) {
            return d0.inverse().transform_error(as_domain_error);
        });
    };
    return zip_results(validate_series_matrix(A, nd, nd, order), validate_series_matrix(B, nd, na, order),
                       validate_series_matrix(C, na, nd, order), validate_series_matrix(D, na, na, order),
                       retruncate_vec(p, order), retruncate_vec(q, order))
        .transform_error(as_domain_error)
        .and_then(unpacked([&](SeriesMatrix Ar, SeriesMatrix Br, SeriesMatrix Cr, SeriesMatrix Dr, SeriesVec pr, SeriesVec qr) {
            return inverse_at_zero(Dr).and_then([&](Matrix d0_inverse) {
                return VariableMarch({std::move(Ar), std::move(Br), std::move(Cr), std::move(Dr)}, std::move(pr), std::move(qr),
                                     std::move(d0_inverse), x0, order)
                    .run();
            });
        }));
}

auto solve_nonlinear_index1_dae(const DaeOperator& f, const DaeOperator& g, const Matrix& dg_dy0,
                                const std::vector<Rational>& x0, const std::vector<Rational>& y0,
                                std::size_t order) -> Result<DaeSolution> {
    if (order == 0 || !f || !g) {
        return make_error<DaeSolution>(MathError::domain_error);
    }
    const std::size_t nd = x0.size();
    const std::size_t na = y0.size();
    if (dg_dy0.rows() != na || dg_dy0.cols() != na) {
        return make_error<DaeSolution>(MathError::domain_error);
    }
    Coefficients x_coeffs = zero_coefficients(order, nd);
    Coefficients y_coeffs = zero_coefficients(order, na);
    x_coeffs[0] = x0;
    y_coeffs[0] = y0;
    const auto series_of = [order](const Coefficients& c, std::size_t n) {
        return build_series_vec(c, n, order).transform_error(as_domain_error);
    };

    // g(x0, y0)(0) == 0.
    const auto consistent = [&] {
        return zip_results(series_of(x_coeffs, nd), series_of(y_coeffs, na))
            .and_then(unpacked([&](const SeriesVec& x, const SeriesVec& y) { return g(x, y); }))
            .and_then([&](const SeriesVec& g0) {
                return g0.size() == na && all_zero(eval_series_vec_at(g0, 0)) ? Result<void>{} : make_error<void>(MathError::domain_error);
            });
    };
    // Hensel lift y_{k+1} from coeff_{k+1}(g(x_{<=k+1}, y_{<=k})) + D * y_{k+1} = 0.
    const auto lift = [&](const Matrix& d_inv, const SeriesVec& y, std::size_t k) {
        return series_of(x_coeffs, nd)
            .and_then([&](const SeriesVec& x_next) { return g(x_next, y); })
            .and_then([&](SeriesVec gv) { return with_size(std::move(gv), na); })
            .and_then([&](const SeriesVec& gv) {
                return try_transform(gv, [&](const PowerSeries& s) { return s.coefficient(k + 1).negate(); });
            })
            .and_then([&](const std::vector<Rational>& neg_r) { return mat_vec_mul_rat(d_inv, neg_r); })
            .transform(assign_to(y_coeffs[k + 1]));
    };
    const auto step = [&](const Matrix& d_inv, std::size_t k) {
        return zip_results(series_of(x_coeffs, nd), series_of(y_coeffs, na)).and_then(unpacked([&](const SeriesVec& x, const SeriesVec& y) {
            return f(x, y)
                .and_then([&](SeriesVec fv) { return with_size(std::move(fv), nd); })
                .and_then([&](const SeriesVec& fv) {
                    return Rational::make(1, static_cast<std::int64_t>(k + 1)).and_then([&](const Rational& inv_kp1) {
                        return store_scaled(fv, k, inv_kp1, x_coeffs[k + 1]);
                    });
                })
                .and_then([&] { return lift(d_inv, y, k); });
        }));
    };
    return dg_dy0.inverse().transform_error(as_domain_error).and_then([&](const Matrix& d_inv) {
        return consistent()
            .and_then([&] { return try_for_each(std::views::iota(0UZ, order - 1), [&](std::size_t k) { return step(d_inv, k); }); })
            .and_then([&] { return solution_of(x_coeffs, nd, y_coeffs, na, order); });
    });
}

auto solve_nonlinear_index2_dae(const DaeOperator& f, const DaeConstraintOperator& h,
                                const Matrix& dh_dx0_df_dy0, const std::vector<Rational>& x0,
                                const std::vector<Rational>& y0, std::size_t order)
    -> Result<DaeSolution> {
    if (order == 0 || !f || !h) {
        return make_error<DaeSolution>(MathError::domain_error);
    }
    const std::size_t nd = x0.size();
    const std::size_t na = y0.size();
    if (dh_dx0_df_dy0.rows() != na || dh_dx0_df_dy0.cols() != na) {
        return make_error<DaeSolution>(MathError::domain_error);
    }

    // Internal series order needs one extra term (order + 1) to read coeff_{k+2}(h(x)) when
    // solving for y_{order-1} if order >= 2, though y_{order-1} only enters x_{order} if needed.
    const std::size_t work_order = order + 1;
    Coefficients x_coeffs = zero_coefficients(work_order, nd);
    Coefficients y_coeffs = zero_coefficients(work_order, na);
    x_coeffs[0] = x0;
    y_coeffs[0] = y0;

    // f and h at the present coefficients; whatever goes wrong there is a domain_error.
    const auto rates = [&](const SeriesVec& y) {
        return build_series_vec(x_coeffs, nd, work_order)
            .and_then([&](const SeriesVec& x) { return f(x, y); })
            .and_then([&](SeriesVec fv) { return with_size(std::move(fv), nd); })
            .transform_error(as_domain_error);
    };
    const auto constraints = [&] {
        return build_series_vec(x_coeffs, nd, work_order)
            .and_then([&](const SeriesVec& x) { return h(x); })
            .and_then([&](SeriesVec hv) { return with_size(std::move(hv), na); })
            .transform_error(as_domain_error);
    };
    const auto algebraic = [&] { return build_series_vec(y_coeffs, na, work_order).transform_error(as_domain_error); };

    // h(x0) == 0 and first-derivative consistency coeff_1(h(x0 + f(x0, y0)*t)) == 0.
    const auto consistent = [&] {
        return algebraic()
            .and_then(rates)
            .and_then([&](const SeriesVec& fv0) {
                x_coeffs[1] = eval_series_vec_at(fv0, 0);
                return constraints();
            })
            .and_then([](const SeriesVec& hv0) {
                return all_zero(eval_series_vec_at(hv0, 0)) && all_zero(eval_series_vec_at(hv0, 1)) ? Result<void>{}
                                                                                                   : make_error<void>(MathError::domain_error);
            });
    };
    // x_n = (1/n) * coeff_{n-1}(f(x, y)) from the coefficients of x below n.
    const auto advance = [&](const SeriesVec& y, std::size_t n) {
        return rates(y).and_then([&](const SeriesVec& fv) {
            return Rational::make(1, static_cast<std::int64_t>(n)).and_then([&](const Rational& inverse) {
                return store_scaled(fv, n - 1, inverse, x_coeffs[n]);
            });
        });
    };
    const auto step = [&](const Matrix& c_inv, std::size_t k) {
        return algebraic()
            .and_then([&](const SeriesVec& y) {
                // x_{k+1} from y_{<=k}, then a provisional x_{k+2} without y_{k+1}.
                return advance(y, k + 1).and_then([&] { return advance(y, k + 2); });
            })
            .and_then(constraints)
            .and_then([&](const SeriesVec& hv) {
                // 0 = coeff_{k+2}(h(x_prov)) + (1/(k+2)) * (H_x * F_y) * y_{k+1}
                const Rational neg_kp2 = Rational::from_int(-static_cast<std::int64_t>(k + 2));
                return try_transform(hv, [&](const PowerSeries& s) { return s.coefficient(k + 2).multiply(neg_kp2); });
            })
            .and_then([&](const std::vector<Rational>& rhs) { return mat_vec_mul_rat(c_inv, rhs); })
            .transform([&](std::vector<Rational> y_next) {
                y_coeffs[k + 1] = std::move(y_next);
                // Clear provisional x_{k+2} so the next iteration computes it with y_{k+1} included.
                std::ranges::fill(x_coeffs[k + 2], Rational::from_int(0));
            });
    };
    return dh_dx0_df_dy0.inverse().transform_error(as_domain_error).and_then([&](const Matrix& c_inv) {
        return consistent()
            .and_then([&] { return try_for_each(std::views::iota(0UZ, order - 1), [&](std::size_t k) { return step(c_inv, k); }); })
            .and_then([&] { return solution_of(x_coeffs, nd, y_coeffs, na, order); });
    });
}

}  // namespace nimblecas
