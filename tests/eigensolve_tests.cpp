// Tests for nimblecas.eigensolve. Known answers are closed forms, or computed with numpy 2.2,
// scipy 1.16 and mpmath 1.3, as named at each use.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.eigensolve;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto near(TestContext& t, ComplexDouble got, ComplexDouble expected, double tolerance, std::string_view what) -> void {
    t.expect(std::abs(got - expected) <= tolerance,
             std::format("{}: got {}+{}i, expected {}+{}i", what, got.real(), got.imag(), expected.real(),
                         expected.imag()));
}

// tridiag(-1, 2, -1): eigenvalues 2 - 2 cos(k pi / (n + 1)).
auto laplacian(std::size_t n, double diagonal = 2.0, double off = -1.0) -> DenseMatrix {
    DenseMatrix a(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        a(i, i) = diagonal;
        if (i + 1 < n) {
            a(i, i + 1) = off;
            a(i + 1, i) = off;
        }
    }
    return a;
}
auto laplacian_value(std::size_t n, std::size_t k) -> double {
    return 2.0 - 2.0 * std::cos(static_cast<double>(k) * pi / static_cast<double>(n + 1));
}

// The same Laplacian on a 2-dimensional grid: every eigenvalue with j != k is double.
auto laplacian_2d(std::size_t side) -> DenseMatrix {
    const std::size_t n = side * side;
    DenseMatrix a(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        a(i, i) = 4.0;
        if (i % side + 1 < side) {
            a(i, i + 1) = -1.0;
            a(i + 1, i) = -1.0;
        }
        if (i + side < n) {
            a(i, i + side) = -1.0;
            a(i + side, i) = -1.0;
        }
    }
    return a;
}

auto grcar(std::size_t n) -> DenseMatrix {
    DenseMatrix a(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i == 0 ? 0 : i - 1; j < std::min(n, i + 4); ++j) {
            a(i, j) = j + 1 == i ? -1.0 : 1.0;
        }
    }
    return a;
}

auto values_are(TestContext& t, const Result<EigenSpectrum>& r, const std::vector<double>& expected,
                double tolerance, std::string_view what) -> void {
    if (!r || r->pairs.size() != expected.size()) {
        t.expect(false, std::format("{}: {}", what, r ? "wrong count" : to_string_view(r.error())));
        return;
    }
    for (const auto [pair, value] : std::views::zip(r->pairs, expected)) {
        near(t, pair.value, value, tolerance, what);
        t.expect(pair.residual <= 1e-7 * std::max(1.0, std::abs(value)), std::format("{}: residual", what));
        if (pair.enclosure) {
            t.expect(pair.enclosure->lower <= value + 1e-13 && value - 1e-13 <= pair.enclosure->upper,
                     std::format("{}: enclosure misses", what));
        }
    }
}

auto dense_methods(TestContext& t) -> void {
    const auto a = laplacian(9);
    std::vector<double> expected;
    for (std::size_t k = 1; k <= 9; ++k) {
        expected.push_back(laplacian_value(9, k));
    }
    values_are(t, jacobi_eigen(a), expected, 1e-13, "Jacobi");
    const std::vector<double> d(9, 2.0);
    const std::vector<double> e(8, -1.0);
    values_are(t, divide_and_conquer(d, e), expected, 1e-13, "divide and conquer, small");
    values_are(t, tridiagonal_eigenpairs(d, e, 0, 9), expected, 1e-13, "bisection and inverse iteration");
    const std::vector<double> big_d(150, 2.0);
    const std::vector<double> big_e(149, -1.0);
    std::vector<double> big;
    for (std::size_t k = 1; k <= 150; ++k) {
        big.push_back(laplacian_value(150, k));
    }
    values_are(t, divide_and_conquer(big_d, big_e), big, 1e-12, "divide and conquer, 150");
    const auto count = sturm_count(d, e, 1.9);
    t.expect(count && *count == 4, "Sturm count below 1.9");

    // The Clement matrix of order 7 has eigenvalues -6, -4, ..., 6 (Gregory and Karney).
    std::vector<double> off;
    for (int k = 1; k < 7; ++k) {
        off.push_back(std::sqrt(static_cast<double>(k * (7 - k))));
    }
    const std::vector<double> zero(7, 0.0);
    values_are(t, divide_and_conquer(zero, off), {-6, -4, -2, 0, 2, 4, 6}, 1e-13, "Clement");
    values_are(t, tridiagonal_eigenpairs(zero, off, 4, 3), {2, 4, 6}, 1e-13, "Clement, the top three");

    // The even Mathieu functions of period pi at q = 5 (scipy.special.mathieu_a of 0, 2, 4).
    std::vector<double> md;
    std::vector<double> me(29, 5.0);
    for (int k = 0; k < 30; ++k) {
        md.push_back(4.0 * k * k);
    }
    me.front() *= std::numbers::sqrt2;
    const auto mathieu = bisection_eigenvalues(md, me, 0, 3);
    t.expect(mathieu.has_value(), "Mathieu");
    if (mathieu) {
        near(t, (*mathieu)[0], -5.800046020851508, 1e-11, "a0");
        near(t, (*mathieu)[1], 7.449109739529178, 1e-11, "a2");
        near(t, (*mathieu)[2], 17.096581684366047, 1e-11, "a4");
    }

    // numpy.linalg.eigvals of the Grcar matrix of order 8.
    const auto g = general_eigen(grcar(8));
    t.expect(g.has_value(), "Grcar");
    if (g) {
        near(t, g->pairs[0].value.real(), 0.2546828837357022, 1e-12, "Grcar, largest");
        near(t, std::abs(g->pairs[0].value.imag()), 2.0669945603770046, 1e-12, "Grcar, largest");
        near(t, g->pairs[2].value.real(), 1.4713207856435406, 1e-12, "Grcar, third");
    }
    // Singular values of [[3, 0], [4, 5]] are sqrt(45) and sqrt(5).
    DenseMatrix m(2, 2);
    m(0, 0) = 3.0;
    m(1, 0) = 4.0;
    m(1, 1) = 5.0;
    const auto svd = jacobi_svd(m);
    t.expect(svd.has_value(), "svd");
    if (svd) {
        near(t, svd->values[0], std::sqrt(45.0), 1e-13, "sigma 1");
        near(t, svd->values[1], std::sqrt(5.0), 1e-13, "sigma 2");
    }
}

// [[1, 1], [0, 1]] has the singular values (sqrt 5 +- 1) / 2, at any scale and beside anything.
auto graded_singular_values(TestContext& t) -> void {
    const double golden = 0.5 * (std::sqrt(5.0) + 1.0);
    const auto values = [&t](const DenseMatrix& m, const std::vector<double>& expected, std::string_view what) {
        const auto svd = jacobi_svd(m);
        t.expect(svd && svd->values.size() == expected.size(), what);
        if (svd) {
            for (const auto [got, want] : std::views::zip(svd->values, expected)) {
                t.expect(std::abs(got / want - 1.0) < 1e-14, std::format("{}: {} instead of {}", what, got, want));
            }
        }
    };
    for (const double s : {1e-20, 1e-30, 1e-40, 1e-160, 1e-280}) {
        DenseMatrix beside(3, 3);
        beside(0, 0) = 1.0;
        beside(1, 1) = beside(1, 2) = beside(2, 2) = s;
        values(beside, {1.0, golden * s, s / golden}, std::format("beside 1, scale {}", s));
        DenseMatrix alone(2, 2);
        alone(0, 0) = alone(0, 1) = alone(1, 1) = s;
        values(alone, {golden * s, s / golden}, std::format("alone, scale {}", s));
        DenseMatrix column(2, 2);  // the determinant is s and the norm is 1
        column(0, 0) = 1.0;
        column(0, 1) = column(1, 1) = s;
        values(column, {1.0, s}, std::format("a small column, scale {}", s));
    }
}
// diag(1, 2) has one eigenvalue below 1.5 and none below 1.
auto sturm_at_an_eigenvalue(TestContext& t) -> void {
    const std::vector<double> d{1.0, 2.0};
    const std::vector<double> none{0.0};
    t.expect(sturm_count(d, none, 1.0) == 0U && sturm_count(d, none, 2.0) == 1U && sturm_count(d, none, 1.5) == 1U,
             "x itself is not below x");
    const std::vector<double> zero{0.0, 0.0};
    const std::vector<double> one{1.0};  // eigenvalues -1 and 1
    t.expect(sturm_count(zero, one, -1.0) == 0U && sturm_count(zero, one, 0.0) == 1U && sturm_count(zero, one, 1.0) == 1U,
             "coupled rows");
}
// z^p - 2^-p has p roots in the unit circle. The argument turns p times at a constant rate, so p = 128
// turns once between any two of 128 equal steps.
auto fast_windings(TestContext& t) -> void {
    for (const int p : {1, 64, 127, 128, 129, 200, 256, 384, 1024, 2000}) {
        const MatrixFunction power = [p](ComplexDouble z) {
            DenseMatrix m(1, 1);
            m(0, 0) = std::pow(z, p) - std::exp2(-p);
            return m;
        };
        const auto count = winding_count(power, 0.0, 1.0);
        t.expect(count && *count == static_cast<std::size_t>(p),
                 std::format("z^{}: {} roots", p, count ? *count : 0));
        if (p == 128) {
            const auto inside = contour_eigen(power, 0.0, 1.0);
            t.expect(!inside || inside->pairs.size() == 128, "the contour method does not report an empty circle");
        }
    }
}

auto krylov_methods(TestContext& t) -> void {
    const std::size_t n = 120;
    const auto p = dense_problem(laplacian(n));
    const std::vector<double> small{laplacian_value(n, 1), laplacian_value(n, 2), laplacian_value(n, 3)};
    const std::vector<double> large{laplacian_value(n, n), laplacian_value(n, n - 1), laplacian_value(n, n - 2)};
    values_are(t, krylov_schur(*p, 3, {Which::largest_real}), large, 1e-9, "Krylov-Schur, largest");
    values_are(t, krylov_schur(*p, 3, {Which::nearest, 0.0}), small, 1e-9, "shift and invert");
    values_are(t, lanczos(*p, 3, {Which::largest_real}), large, 1e-9, "Lanczos, thick restart");
    values_are(t, lanczos(*p, 3, {Which::nearest, 0.0}, {}, Reorthogonalization::selective), small, 1e-9,
               "Lanczos, selective");
    values_are(t, jacobi_davidson(*p, 3, {Which::largest_real}), large, 1e-9, "Jacobi-Davidson");
    values_are(t, lobpcg(*dense_problem(laplacian(40)), 3, {Which::smallest_real}, {.max_iterations = 4000}),
               {laplacian_value(40, 1), laplacian_value(40, 2), laplacian_value(40, 3)}, 1e-9, "LOBPCG");
    values_are(t, subspace_iteration(*p, 3, {Which::nearest, 0.0}), small, 1e-9, "subspace iteration");

    // Double eigenvalues: 4 - 2 cos(j h) - 2 cos(k h) for the 2-dimensional Laplacian.
    const std::size_t side = 8;
    std::vector<double> exact;
    for (std::size_t j = 1; j <= side; ++j) {
        for (std::size_t k = 1; k <= side; ++k) {
            exact.push_back(laplacian_value(side, j) + laplacian_value(side, k));
        }
    }
    std::ranges::sort(exact);
    const std::vector<double> six(exact.begin(), exact.begin() + 6);
    const auto grid = dense_problem(laplacian_2d(side));
    values_are(t, krylov_schur(*grid, 6, {Which::smallest_real}), six, 1e-9, "double, Krylov-Schur");
    values_are(t, jacobi_davidson(*grid, 6, {Which::smallest_real}), six, 1e-9, "double, Jacobi-Davidson");
    values_are(t, lobpcg(*grid, 6, {Which::smallest_real}, {.max_iterations = 4000}), six, 1e-9,
               "double, LOBPCG");
    // All 64, including the eightfold 4, proved complete by the inertia.
    const auto a = laplacian_2d(side);
    const auto sliced = spectrum_slice(*grid, [&](double s) { return inertia_below(a, s); }, -0.1, 8.1);
    values_are(t, sliced, exact, 1e-8, "spectrum slicing");
    t.expect(sliced && sliced->complete, "slicing is complete");

    // An identity: one eigenvalue of multiplicity n.
    values_are(t, krylov_schur(*dense_problem(DenseMatrix::identity(30)), 4), {1, 1, 1, 1}, 1e-12, "identity");

    // Finite elements: stiffness tridiag(-1,2,-1) and mass tridiag(1,4,1)/6.
    const std::size_t m = 30;
    const auto fem = dense_problem(laplacian(m), laplacian(m, 4.0 / 6.0, 1.0 / 6.0));
    std::vector<double> generalized;
    for (std::size_t k = 1; k <= 3; ++k) {
        const double c = std::cos(static_cast<double>(k) * pi / static_cast<double>(m + 1));
        generalized.push_back(6.0 * (2.0 - 2.0 * c) / (4.0 + 2.0 * c));
    }
    values_are(t, krylov_schur(*fem, 3, {Which::nearest, 0.0}), generalized, 1e-10, "generalized");
    values_are(t, lanczos(*fem, 3, {Which::smallest_real}), generalized, 1e-10, "generalized, no shift");
    values_are(t, jacobi_davidson(*fem, 3, {Which::smallest_real}), generalized, 1e-10, "generalized, JD");

    // Non-symmetric.
    const auto g = dense_problem(grcar(40));
    const auto reference = general_eigen(grcar(40));
    const auto found = krylov_schur(*g, 4);
    t.expect(found && reference, "non-symmetric Krylov-Schur");
    if (found && reference) {
        for (std::size_t i = 0; i < 4; ++i) {
            near(t, std::abs(found->pairs[i].value), std::abs(reference->pairs[i].value), 1e-5, "Grcar 40, sensitive eigenvalues");
        }
    }
}

// H diag(d) H with the reflection H = I - 2 v v^T / v^T v, so the spectrum is d.
auto reflected(const std::vector<double>& d) -> DenseMatrix {
    const std::size_t n = d.size();
    std::vector<double> v;
    double length = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        v.push_back(std::sin(1.0 + static_cast<double>(i)));
        length += v.back() * v.back();
    }
    const auto h = [&](std::size_t i, std::size_t j) { return (i == j ? 1.0 : 0.0) - 2.0 * v[i] * v[j] / length; };
    DenseMatrix a(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t k = 0; k < n; ++k) {
                a(i, j) += h(i, k) * d[k] * h(k, j);
            }
        }
    }
    return a;
}

// Shapes on which the fuzzer found defects: high multiplicity, and clusters of width 1e-9.
auto hard_spectra(TestContext& t) -> void {
    std::vector<double> d;
    for (std::size_t i = 0; i < 25; ++i) {
        d.push_back(static_cast<double>(i % 4));
    }
    const auto many = dense_problem(reflected(d));
    values_are(t, jacobi_davidson(*many, 5, {Which::smallest_real}), {0, 0, 0, 0, 0}, 1e-9, "JD, multiplicity 7");
    values_are(t, krylov_schur(*many, 5, {Which::smallest_real}), {0, 0, 0, 0, 0}, 1e-9, "KS, multiplicity 7");

    const std::vector<double> tiny{1e-10, 2e-10, 3e-10, 1.0, 1.0 + 1e-9, 2.0, 2.0 + 1e-9, 2.0 - 1e-9};
    const auto a = reflected(tiny);
    const auto svd = golub_kahan_svd(as_operator(a), as_operator(a), 8, 8, 8);
    t.expect(svd.has_value(), "clustered and tiny singular values");
    if (svd) {
        near(t, (*svd)[0].value, 2.0 + 1e-9, 1e-9, "largest");
        near(t, (*svd)[7].value, 1e-10, 1e-9, "smallest");
    }
    // Every eigenvalue of size 1e-9 with a shift of 20: rounding, not the matrix, sets the residual.
    const auto small = dense_problem(reflected({-1e-9, 1e-9}));
    values_are(t, lanczos(*small, 1, {Which::nearest, -20.0}), {-1e-9}, 1e-13, "a shift far from a tiny matrix");
}

auto vector_methods(TestContext& t) -> void {
    const auto p = dense_problem(laplacian(10));
    const auto top = power_iteration(*p, {.max_iterations = 5000});
    t.expect(top.has_value(), "power");
    if (top) {
        near(t, top->value, laplacian_value(10, 10), 1e-8, "power");
    }
    const auto at = inverse_iteration(*p, 1.0);
    t.expect(at.has_value(), "inverse");
    if (at) {
        near(t, at->value, laplacian_value(10, 4), 1e-9, "inverse iteration nearest 1");
    }
    const ComplexVector start(10, 1.0);
    const auto rq = rayleigh_quotient_iteration(*p, start);
    t.expect(rq && rq->residual < 1e-9 && rq->enclosure, "Rayleigh quotient");
    // Eigenvalues 1 and -1 have the same modulus: the power method cannot settle.
    DenseMatrix swap(2, 2);
    swap(0, 0) = 1.0;
    swap(1, 1) = -1.0;
    const auto stuck = power_iteration(*dense_problem(swap), {.max_iterations = 100});
    t.expect(!stuck && stuck == std::unexpected(MathError::not_converged), "equal moduli");

    // Entries near the largest double: |A x| is infinite for some x, and no residual may pass for small beside it.
    for (const std::uint64_t seed : std::views::iota(1, 40)) {
        const double size = 1e308 + 2e306 * static_cast<double>(seed);
        const EigenProblem huge{.size = 2,
                                .apply = [size](std::span<const ComplexDouble> x) { return ComplexVector(2, size * (x.front() + x.back())); },
                                .solve = [](ComplexDouble, std::span<const ComplexDouble> r) {
                                    return Result<ComplexVector>{ComplexVector(r.begin(), r.end())};
                                },
                                .hermitian = true};
        const auto pair = rayleigh_quotient_iteration(huge, ComplexVector{1.0, 0.0}, {.max_iterations = 5, .seed = seed});
        t.expect(!pair.has_value(), "no pair where |A x| overflows");
    }

    // Operators without a matrix.
    EigenProblem free{.size = 50, .apply = real_map([](std::span<const double> x) {
                          std::vector<double> y(x.size());
                          for (std::size_t i = 0; i < x.size(); ++i) {
                              y[i] = static_cast<double>(i + 1) * x[i];
                          }
                          return y;
                      }),
                      .hermitian = true};
    values_are(t, lanczos(free, 2, {Which::largest_real}), {50, 49}, 1e-9, "matrix-free");

    const auto svd = golub_kahan_svd(as_operator(laplacian(20)), as_operator(laplacian(20)), 20, 20, 3);
    t.expect(svd.has_value(), "Golub-Kahan");
    if (svd) {
        near(t, (*svd)[0].value, laplacian_value(20, 20), 1e-9, "sigma 1");
        near(t, (*svd)[2].value, laplacian_value(20, 18), 1e-9, "sigma 3");
    }
}

auto refusals(TestContext& t) -> void {
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    DenseMatrix bad(3, 3);
    bad(1, 1) = nan;
    t.expect(!jacobi_eigen(bad) && !general_eigen(bad) && !dense_problem(bad), "NaN");
    t.expect(!jacobi_eigen(DenseMatrix{}), "empty");
    t.expect(!jacobi_eigen(grcar(5)), "not Hermitian");
    // A non-symmetric operator declared symmetric.
    EigenProblem lie{.size = 20, .apply = as_operator(grcar(20)), .hermitian = true};
    const auto r = lanczos(lie, 2);
    t.expect(!r && r == std::unexpected(MathError::domain_error), "false symmetry is detected");
    EigenProblem broken{.size = 5, .apply = [](std::span<const ComplexDouble>) { return ComplexVector(5, 1.0 / 0.0); }};
    t.expect(!krylov_schur(broken, 1), "a non-finite operator");
    const auto one = dense_problem(laplacian(1));
    values_are(t, krylov_schur(*one, 1), {2.0}, 1e-14, "size 1");
    t.expect(!krylov_schur(*one, 2), "more eigenvalues than rows");
    // A shift on an eigenvalue has no inertia.
    const auto at = inertia_below(DenseMatrix::identity(4), 1.0);
    t.expect(!at && at == std::unexpected(MathError::undefined_value), "inertia at an eigenvalue");
}

auto polynomial_and_nonlinear(TestContext& t) -> void {
    // Diagonal: z^2 - 3 z + 2 = 0 and z^2 + 4 = 0.
    DenseMatrix c(2, 2);
    DenseMatrix k(2, 2);
    c(0, 0) = -3.0;
    k(0, 0) = 2.0;
    k(1, 1) = 4.0;
    // z^2 - 8 z = z (z - 8): the root 0 exactly, where the terms of the backward error vanish.
    DenseMatrix minus_eight(1, 1);
    minus_eight(0, 0) = -8.0;
    const auto with_zero = quadratic_eigen(DenseMatrix::identity(1), minus_eight, DenseMatrix(1, 1));
    t.expect(with_zero && with_zero->pairs.size() == 2 &&
                 std::ranges::count(with_zero->pairs, ComplexDouble{}, &EigenPair::value) == 1,
             "a root 0");
    const auto q = quadratic_eigen(DenseMatrix::identity(2), c, k);
    t.expect(q && q->pairs.size() == 4 && q->infinite == 0, "quadratic");
    if (q) {
        for (const ComplexDouble expected : {ComplexDouble{1.0}, ComplexDouble{2.0}, ComplexDouble{0.0, 2.0}, ComplexDouble{0.0, -2.0}}) {
            t.expect(std::ranges::any_of(q->pairs, [&](const EigenPair& p) {
                         return std::abs(p.value - expected) < 1e-12;
                     }),
                     "a quadratic root");
        }
    }
    // A singular leading coefficient gives an infinite eigenvalue.
    DenseMatrix mass(2, 2);
    mass(0, 0) = 1.0;
    const std::array pencil{laplacian(2), mass};
    const auto inf = polynomial_eigen(pencil);
    t.expect(inf && inf->pairs.size() == 1 && inf->infinite == 1, "one infinite eigenvalue");

    // lambda = exp(-lambda): the Lambert function W_k(1) (mpmath.lambertw).
    const MatrixFunction delay = [](ComplexDouble z) {
        DenseMatrix m(1, 1);
        m(0, 0) = z - std::exp(-z);
        return m;
    };
    const MatrixFunction slope = [](ComplexDouble z) {
        DenseMatrix m(1, 1);
        m(0, 0) = 1.0 + std::exp(-z);
        return m;
    };
    const auto newton = nonlinear_newton(delay, slope, 1.0);
    t.expect(newton.has_value(), "Newton");
    if (newton) {
        near(t, newton->value, 0.567143290409784, 1e-12, "W0(1)");
    }
    const auto count = winding_count(delay, 0.0, 6.0);
    t.expect(count && *count == 3, "three roots within 6");
    const auto contour = contour_eigen(delay, 0.0, 6.0);
    t.expect(contour && contour->pairs.size() == 3, "contour integral");
    if (contour) {
        for (const ComplexDouble expected : {ComplexDouble{0.567143290409784}, ComplexDouble{-1.53391331979357, 4.3751851530619},
                                       ComplexDouble{-1.53391331979357, -4.3751851530619}}) {
            t.expect(std::ranges::any_of(contour->pairs, [&](const EigenPair& p) {
                         return std::abs(p.value - expected) < 1e-9;
                     }),
                     "a branch of W");
        }
    }
    // A linear problem through the contour method, with a double eigenvalue.
    const MatrixFunction linear = [](ComplexDouble z) {
        DenseMatrix m = laplacian_2d(3);
        for (std::size_t i = 0; i < 9; ++i) {
            m(i, i) -= z;
        }
        return m;
    };
    const auto inside = contour_eigen(linear, 2.5, 0.5);
    t.expect(inside && inside->pairs.size() == 2, "the double eigenvalue 4 - sqrt 2");
}

auto pseudospectra(TestContext& t) -> void {
    const auto a = grcar(8);
    // scipy.linalg.svdvals of z I - A.
    const auto s = smallest_singular_value(a, {1.0, 1.0});
    t.expect(s.has_value(), "sigma min");
    if (s) {
        near(t, *s, 0.23496835825370851, 1e-12, "sigma min at 1 + i");
    }
    // Brute force over lines and rays with scipy (brentq and minimize_scalar).
    const auto abscissa = pseudospectral_abscissa(a, 0.1);
    t.expect(abscissa.has_value(), "abscissa");
    if (abscissa) {
        near(t, *abscissa, 1.6581955059133533, 1e-8, "abscissa");
    }
    const auto radius = pseudospectral_radius(a, 0.1);
    t.expect(radius.has_value(), "radius");
    if (radius) {
        near(t, *radius, 2.2730633189823433, 1e-8, "radius");
    }
    // For a normal matrix the pseudospectrum is the eps-neighbourhood of the spectrum.
    const auto normal = pseudospectral_abscissa(laplacian(6), 0.25);
    t.expect(normal && std::abs(*normal - laplacian_value(6, 6) - 0.25) < 1e-10, "normal matrix");
    const auto grid = pseudospectrum(laplacian(3), {-1.0, -1.0}, {5.0, 1.0}, 4, 3);
    t.expect(grid && grid->sigma.size() == 12 && std::abs(grid->sigma[4] - std::abs(-1.0 - laplacian_value(3, 1))) < 1e-12,
             "grid");
}

// The amplification of (1, 1; 1, 1 + d) is about 4 / d for b = (1, 2), whose solution is
// (1 - 1/d, 1/d).
auto conditioned_solutions(TestContext& t) -> void {
    DenseMatrix a(2, 2);
    std::ranges::fill(a.row(0), ComplexDouble{1.0});
    a(1, 0) = 1.0;
    a(1, 1) = 1.0 + 0x1p-20;
    const auto s = solve_conditioned(a, ComplexVector{1.0, 2.0});
    t.expect(s && std::abs(s->x[1] - 0x1p20) < 1e-3 && std::abs(s->x[0] - (1.0 - 0x1p20)) < 1e-3, "solution");
    t.expect(s && s->amplification > 0x1p20 && s->amplification < 0x1p24, "amplification");
    // The rows are in arithmetic progression, so the matrix is singular; its elimination leaves a
    // pivot of size 1e-16 in place of 0.
    DenseMatrix singular(3, 3);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            singular(i, j) = 0.1 * static_cast<double>(3 * i + j + 1);
        }
    }
    const auto r = solve_conditioned(singular, ComplexVector{1.0, 1.0, 0.0});
    t.expect(r ? r->amplification > 1e14 : r == std::unexpected(MathError::division_by_zero), "a singular matrix");
    const auto one = solve_conditioned(DenseMatrix::identity(4), ComplexVector(4, 2.0));
    t.expect(one && one->amplification >= 1.0 && one->amplification <= 4.0, "the identity");
    t.expect(!solve_conditioned(singular, ComplexVector{1.0}), "sizes");
}

// [0 2; 1 i] x = [2 4i 0; 1 0 1] has x = [1 - i, 2, 1; 1, 2i, 0]. A row exchange is needed.
auto many_right_sides(TestContext& t) -> void {
    const ComplexDouble i{0, 1};
    const DenseMatrix a(2, 2, {0, 2, 1, i});
    t.expect(solve_linear(a, DenseMatrix(2, 3, {2, 4.0 * i, 0, 1, 0, 1})) == Result<DenseMatrix>{DenseMatrix(2, 3, {1.0 - i, 2, 1, 1, 2.0 * i, 0})}, "three right sides");
    t.expect(solve_linear(a, DenseMatrix(2, 0)) == Result<DenseMatrix>{DenseMatrix(2, 0)}, "none");
    t.expect_error(solve_linear(a, DenseMatrix(3, 1)), MathError::domain_error, "three rows for two equations");
    t.expect_error(solve_linear(DenseMatrix(2, 2, {1, 2, 2, 4}), DenseMatrix::identity(2)), MathError::division_by_zero, "singular");
}

// The limit is on the smaller side of a singular value decomposition, and on the basis of a Krylov method.
auto large(TestContext& t) -> void {
    DenseMatrix tall(5000, 2);
    for (std::size_t i = 0; i < tall.rows(); ++i) {
        tall(i, 0) = 1.0;
        tall(i, 1) = i % 2 == 0 ? 1.0 : -1.0;
    }
    t.with(jacobi_svd(tall), "5000 rows", [&](const Svd& f) {
        t.expect(std::ranges::all_of(f.values, [](double v) { return std::abs(v - std::sqrt(5000.0)) < 1e-10; }), "two orthogonal columns of length sqrt(5000)");
    });
    t.expect_error(jacobi_eigen(DenseMatrix::identity(2001)), MathError::domain_error, "2001 rows");
    t.expect_error(solve_linear(DenseMatrix::identity(4001), ComplexVector(4001)), MathError::domain_error, "4001 rows");
    const EigenProblem identity{.size = 10'000, .apply = [](std::span<const ComplexDouble> x) { return ComplexVector(x.begin(), x.end()); }, .hermitian = true};
    t.expect_error(krylov_schur(identity, 3000), MathError::not_implemented, "a basis of 6010 vectors");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.eigensolve")
        .test("dense methods", dense_methods)
        .test("graded singular values", graded_singular_values)
        .test("Sturm count at an eigenvalue", sturm_at_an_eigenvalue)
        .test("fast windings", fast_windings)
        .test("Krylov methods", krylov_methods)
        .test("hard spectra", hard_spectra)
        .test("one vector at a time", vector_methods)
        .test("refusals", refusals)
        .test("polynomial and nonlinear", polynomial_and_nonlinear)
        .test("pseudospectra", pseudospectra)
        .test("conditioned solutions", conditioned_solutions)
        .test("many_right_sides", many_right_sides)
        .test("large", large)
        .run();
}
