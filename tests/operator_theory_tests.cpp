// Tests for nimblecas.operator_theory. Reference values: hand derivations given at each check, and mpmath
// with 30 digits for the exponential and the determinants of integral operators.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.matrix_functions;
import nimblecas.tensor_algebra;
import nimblecas.evalnum;
import nimblecas.operator_theory;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double pi = std::numbers::pi;
using C = std::complex<double>;

auto near(TestContext& t, const Result<double>& got, double want, double absolute, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= absolute; }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}
auto q(std::int64_t a, std::int64_t b = 1) -> Rational { return Rational::make(a, b).value_or(Rational::from_int(-987654321)); }
auto matrix(std::vector<std::vector<Rational>> rows) -> Matrix { return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0)); }
auto real(std::size_t n, std::vector<double> v) -> ZMatrix { return ZMatrix::from_real(n, n, v).transform([&](const auto& value) -> ZMatrix { return value; }).value_or(ZMatrix{}); }
auto poly(std::vector<std::int64_t> c) -> RationalPoly {
    std::vector<Rational> r;
    std::ranges::transform(c, std::back_inserter(r), [](std::int64_t v) { return q(v); });
    return RationalPoly::from_coeffs(std::move(r));
}
auto distance(const ZMatrix& a, const ZMatrix& b) -> double { return a.minus(b).norm1(); }

auto generation(TestContext& t) -> void {
    const Matrix a = matrix({{q(-3), q(1)}, {q(-4), q(-1)}});
    t.expect(logarithmic_norm(a, OperatorNorm::infinity) == q(3), "rows: max(-3 + 1, -1 + 4)");
    t.expect(logarithmic_norm(a, OperatorNorm::one) == q(1), "columns: max(-3 + 4, -1 + 1)");
    t.expect(logarithmic_norm(a, OperatorNorm::two) == std::unexpected(MathError::not_implemented), "irrational");
    // A + A^T = [[-6, -3], [-3, -2]]: determinant 3 > 0, so dissipative in the 2-norm and in neither other.
    t.expect(is_quasi_contraction_generator(a, q(0), OperatorNorm::two) == true, "2-norm");
    t.expect(is_quasi_contraction_generator(a, q(0), OperatorNorm::one) == false, "1-norm");
    t.expect(is_quasi_contraction_generator(a, q(1), OperatorNorm::one) == true, "shifted by its logarithmic norm");
    // R(1, A) of a Jordan block with -1 and 4: [[1/2, 1], [0, 1/2]], so |R| = 3/2 > 1.
    const Matrix jordan = matrix({{q(-1), q(4)}, {q(0), q(-1)}});
    t.expect(hille_yosida_constant(jordan, q(0), q(1), 1, OperatorNorm::infinity) == q(3, 2), "Hille-Yosida refutes M = 1");
    t.expect(hille_yosida_constant(jordan, q(1), q(1), 1, OperatorNorm::infinity) == std::unexpected(MathError::domain_error), "lambda = omega");
    // -lambda / (lambda + 1) for A = -1; A itself for A^2 = 0.
    t.expect(yosida_approximation(matrix({{q(-1)}}), q(9)) == matrix({{q(-9, 10)}}), "Yosida, scalar");
    const Matrix nilpotent = matrix({{q(0), q(5)}, {q(0), q(0)}});
    t.expect(yosida_approximation(nilpotent, q(2)) == nilpotent, "Yosida, nilpotent");
    t.expect(exponential_formula(matrix({{q(-1)}}), q(1), 2) == matrix({{q(4, 9)}}), "(1 + 1/2)^-2");
    t.expect(resolvent_gap(matrix({{q(-1)}}), matrix({{q(-2)}}), q(1), OperatorNorm::one) == q(1, 6), "1/2 - 1/3");
}
auto symbols(TestContext& t) -> void {
    const auto of = [](std::vector<std::int64_t> c) { return symbol_of_operator(poly(std::move(c))); };
    const auto on_line = [](const OperatorSymbol& s) { return classify_symbol(s, SymbolDomain::reals); };
    t.with(of({0, 0, 1}).and_then([&](const auto& value) { return on_line(value); }), "of gives a value", [&](const auto& heat) {
        t.expect(heat.contraction && !heat.group && heat.analytic && heat.cosine && heat.self_adjoint && !heat.compact_resolvent, "u''");
    });
    t.with(of({0, 1}).and_then([&](const auto& value) { return on_line(value); }), "of gives a value", [&](const auto& shift) {
        t.expect(shift.contraction && shift.group && !shift.analytic && !shift.cosine && shift.skew_adjoint, "u'");
    });
    t.with(of({0, 3, 1}).and_then([&](const auto& value) { return on_line(value); }), "of gives a value", [&](const auto& drift) {
        t.expect(drift.contraction && drift.analytic && drift.cosine && !drift.self_adjoint, "u'' + 3 u'");
    });
    t.with(of({0, 0, 1, 1}).and_then([&](const auto& value) { return on_line(value); }), "of gives a value", [&](const auto& airy) {
        t.expect(airy.contraction && !airy.analytic && !airy.group, "u''' + u'' is not analytic");
    });
    t.expect_that(of({0, 0, -1}).and_then([&](const auto& value) { return on_line(value); }), [&](const auto& got) {
        return !got.generates;
    }, "the backward heat equation");
    // Swift and Hohenberg, linear part -u'''' - u'': -k^4 + k^2 reaches 1/4 on the line and 0 on the integers.
    t.with(of({0, 0, -1, 0, -1}), "of gives a value", [&](const auto& pattern) {
        t.expect_that(on_line(pattern), [&](const auto& value) { return value.generates && !value.contraction; }, "-k^4 + k^2 on the line");
        t.with(classify_symbol(pattern, SymbolDomain::integers), "classify_symbol gives a value", [&](const auto& circle) {
            t.expect(circle.contraction && circle.compact_resolvent, "-k^4 + k^2 on the integers");
        });
    });
    // Diagonal operators: -n^3 is bounded above on the naturals only.
    const OperatorSymbol cubic{.re = poly({0, 0, 0, -1}), .im = {}};
    t.expect_that(classify_symbol(cubic, SymbolDomain::naturals), [&](const auto& value) { return value.contraction; }, "-n^3 on the naturals");
    t.expect_that(classify_symbol(cubic, SymbolDomain::integers), [&](const auto& value) { return !value.generates; }, "-n^3 on the integers");
    // -(k - 1)(k - 2) is positive only between 1 and 2.
    const OperatorSymbol gap{.re = poly({-2, 3, -1}), .im = {}};
    t.expect_that(classify_symbol(gap, SymbolDomain::integers), [&](const auto& value) { return value.contraction; }, "no integer in (1, 2)");
    t.expect_that(classify_symbol(gap, SymbolDomain::reals), [&](const auto& value) { return !value.contraction; }, "3/2");
}
auto catalogue(TestContext& t) -> void {
    using enum StandardOperator;
    for (const auto which : {laplacian_dirichlet, laplacian_neumann, laplacian_mixed, laplacian_periodic, laplacian_line,
                             laplacian_half_line_dirichlet, laplacian_half_line_neumann, oscillator, derivative_line, derivative_periodic,
                             derivative_interval, derivative_half_line, absorbing_half_line}) {
        t.expect(verify_standard_operator(which) == Proof::yes, std::format("entry {}", static_cast<int>(which)));
    }
    t.expect(verify_standard_operator(backward_heat) == Proof::undecided, "an entry without formulas");
    // The resolvent kernel against the sum over the eigenfunctions, L = 2, mu = 1.5.
    t.with(standard_operator(laplacian_dirichlet), "standard_operator gives a value", [&](const auto& facts) {
        const std::unordered_map<std::string, double> at{{"x", 0.4}, {"y", 1.1}, {"L", 2.0}, {"mu", 1.5}};
        double sum = 0.0;
        for (int n = 1; n <= 20000; ++n) {
            const double k = n * pi / 2;
            sum += std::sin(k * 0.4) * std::sin(k * 1.1) / (2.25 + k * k);
        }
        t.with(facts.resolvent_kernel, "resolvent_kernel gives a value", [&](const auto& value) {
            near(t, eval_double(value.first, at), sum, 1e-8, "Dirichlet resolvent");
        });
    });
    t.expect_that(standard_operator(derivative_interval), [&](const auto& value) { return !value.growth_bound; }, "nilpotent");
}
auto fredholm(TestContext& t) -> void {
    const auto wide = fredholm_data(matrix({{q(1), q(2), q(3)}, {q(2), q(4), q(6)}}));
    t.expect(wide.kernel == 2 && wide.cokernel == 1 && wide.index == 1, "rank 1, 2 x 3");
    const auto index = [](std::vector<std::int64_t> c, std::int64_t low) { return toeplitz_fredholm(poly(std::move(c)), low); };
    t.expect_that(index({0, 1}, 0), [&](const auto& value) { return value.index == -1 && value.cokernel == 1; }, "the shift");
    t.expect_that(index({1}, -1), [&](const auto& value) { return value.index == 1 && value.kernel == 1; }, "the backward shift");
    t.expect_that(index({-1, 2}, 0), [&](const auto& value) { return value.index == -1; }, "2z - 1 has its zero inside");
    t.expect_that(index({2, -1}, 0), [&](const auto& value) { return value.index == 0 && value.fredholm; }, "2 - z has it outside");
    for (const auto& symbol : {index({1, 1}, 0), index({}, 0)}) {
        t.expect_that(symbol, [](const auto& value) { return !value.fredholm; }, "1 + z vanishes on the circle; 0");
    }
    t.with(fredholm_determinant([](double x, double y) { return x * y; }, 0, 1, 2, 8), "fredholm_determinant gives a value", [&](const auto& value) {
        near(t, value.value, 1.0 / 3, 1e-14, "rank 1: 1 - z/3");
    });
    const auto sine = [](double x, double y) { return x == y ? 1.0 : std::sin(pi * (x - y)) / (pi * (x - y)); };
    t.with(fredholm_determinant(sine, 0, 1, 1, 20), "fredholm_determinant gives a value", [&](const auto& value) {
        near(t, value.value, 0.170217421379185230732653, 1e-14, "the gap probability of random matrices");
    });
    t.with(fredholm_determinant([](double x, double y) { return std::exp(x * y); }, 0, 1, 0.5, 20), "fredholm_determinant gives a value", [&](const auto& value) {
        near(t, value.value, 0.305785659057381370077366,
             1e-14, "exp(xy)");
    });
    // min(x, y) on [0, 1] inverts -u'' with u(0) = u'(1) = 0: 4/pi^2.
    t.with(integral_operator_eigenvalues([](double x, double y) { return std::min(x, y); }, 0, 1, 100), "integral_operator_eigenvalues gives a value", [&](const auto& values) {
        near(t, values.front().real(), 4 / pi / pi, 1e-4, "Brownian motion");
    });
}
auto products(TestContext& t) -> void {
    const ZMatrix a = real(2, {-1, 2, 0, 0});
    const ZMatrix b = real(2, {0, 0, 0.5, -3});
    const ZMatrix want = real(2, {0.479964203970573610267845293573, 0.370358230791240554791819261434, 0.0925895576978101386979548153585,
                                  0.109605973179333055476026032139});
    const auto lie = [&](std::int64_t n) { return lie_trotter_product(a, b, 1, n); };
    const auto strang = [&](std::int64_t n) { return strang_product(a, b, 1, n); };
    t.with(zip_results(lie(100), lie(200)), "lie gives a value", [&](const auto& made) {
        const auto& [first, second] = made;
        near(t, distance(first.value, want) / distance(second.value, want), 2, 0.02, "order 1");
    });
    t.with(zip_results(strang(100), strang(200)), "strang gives a value", [&](const auto& made) {
        const auto& [first, second] = made;
        near(t, distance(first.value, want) / distance(second.value, want), 4, 0.01, "order 2");
    });
    t.expect_that(zip_results(lie(100), strang(100)), [&](const auto& made) {
        const auto& [first, second] = made;
        return distance(first.value, want) <= first.error_bound && distance(second.value, want) <= second.error_bound;
    }, "the bounds");
    // Crank and Nicolson's family satisfies Chernoff's conditions for A + B.
    const ZMatrix sum = a.plus(b);
    const OperatorFamily cayley = [&](double h) {
        const ZMatrix one = ZMatrix::identity(2);
        return dense_solve(one.minus(sum.scaled(h / 2)), one.plus(sum.scaled(h / 2)));
    };
    t.with(chernoff_product(cayley, 1, 1000), "chernoff_product gives a value", [&](const auto& value) {
        near(t, distance(value, want), 0, 1e-5, "Chernoff");
    });
    near(t, chernoff_defect(cayley, sum, 1e-4), 0, 2e-3, "consistent");
    near(t, semigroup_perturbation_bound(real(1, {-2}), real(1, {0.5}), 1), 0.5 * std::exp(-1.5), 1e-15, "perturbation");
}
auto calculus(TestContext& t) -> void {
    // [[4, 1], [0, 9]]: the divided difference (3 - 2)/(9 - 4).
    t.with(fractional_power(real(2, {4, 1, 0, 9}), 0.5), "fractional_power gives a value", [&](const auto& value) {
        near(t, distance(value, real(2, {2, 0.2, 0, 3})), 0, 1e-14, "square root");
    });
    t.expect(fractional_power(real(1, {-1}), 0.5) == std::unexpected(MathError::domain_error), "on the cut");
    t.with(subordinate_semigroup(real(1, {4}), 0.5, 1), "subordinate_semigroup gives a value", [&](const auto& value) {
        near(t, value(0, 0).real(), std::exp(-2.0), 1e-15, "Bochner");
    });
    t.with(cosine_family(real(1, {-4}), 0.7), "cosine_family gives a value", [&](const auto& wave) {
        near(t, wave.cosine(0, 0).real(), std::cos(1.4), 1e-14, "cos 2t");
        near(t, wave.sine(0, 0).real(), std::sin(1.4) / 2, 1e-14, "sin(2t)/2");
    });
    t.with(cosine_family(real(2, {0, 1, 0, 0}), 3), "cosine_family gives a value", [&](const auto& jordan) {
        near(t, distance(jordan.cosine, real(2, {1, 4.5, 0, 1})) + distance(jordan.sine, real(2, {3, 4.5, 0, 3})), 0, 1e-13, "t^2/2 and t^3/6");
    });
    const ZMatrix a = real(2, {1, 1, 0, 5});
    t.with(riesz_projection(a, 0, 3, 64), "riesz_projection gives a value", [&](const auto& split) {
        t.expect(split.eigenvalues == 1, "one eigenvalue inside");
        near(t, distance(split.value, real(2, {1, -0.25, 0, 0})), 0, 1e-13, "(5 - A)/4");
    });
    t.expect(riesz_projection(a, 0, 5, 64).error_or(MathError::overflow) == MathError::domain_error, "an eigenvalue on the circle");
    t.with(dunford_integral(a, [](C z) { return std::exp(z); }, 3, 4, 64), "dunford_integral gives a value", [&](const auto& e) {
        t.with(expm_pade13(a), "expm_pade13 gives a value", [&](const auto& value) {
            near(t, distance(e.value, value.value), 0, 1e-11, "exp by Cauchy's integral");
        });
    });
}
auto range(TestContext& t) -> void {
    // The range of the 2 x 2 nilpotent block is the disc of radius 1/2.
    t.with(numerical_radius(real(2, {0, 1, 0, 0}), 16), "numerical_radius gives a value", [&](const auto& radius) {
        near(t, radius.lower, 0.5, 1e-14, "a disc");
        t.expect(radius.upper >= 0.5 && radius.upper < 0.51, "from outside");
    });
    near(t, sector_angle(real(2, {-1, -1, 1, -1})), pi / 4, 1e-14, "1 +- i");
    t.expect(sector_angle(real(2, {0, 1, -1, 0})) == std::unexpected(MathError::domain_error), "skew");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.operator_theory")
        .test("generation", generation)
        .test("symbols", symbols)
        .test("catalogue", catalogue)
        .test("fredholm", fredholm)
        .test("products", products)
        .test("calculus", calculus)
        .test("numerical range", range)
        .run();
}
