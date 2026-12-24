// Tests for nimblecas.wide_tridiagonal: matrices whose eigenvalues are known in closed form, and the
// characteristic values of Mathieu's equation from DLMF 28.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.wide_tridiagonal;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto constant(std::size_t n, double below, double diagonal, double above) -> WideTridiagonal {
    return {std::vector<WideReal>(n, WideReal{below}), std::vector<WideReal>(n, WideReal{diagonal}), std::vector<WideReal>(n, WideReal{above})};
}
auto agree(const WideReal& a, const WideReal& b, int bits) -> bool { return a.defined() && b.defined() && ((a - b).is_zero() || (a - b).exponent() < std::max(a.exponent(), b.exponent()) - bits); }

auto closed_forms(TestContext& t) -> void {
    // The matrix (1, 0, 4) of size 7 has the eigenvalues 4 cos(k pi / 8), and the vector 2^-i sin(i k pi / 8).
    const auto matrix = constant(7, 1.0, 0.0, 4.0);
    for (const int k : std::views::iota(1, 8)) {
        const auto pair = tridiagonal_eigenpair(matrix, static_cast<std::size_t>(7 - k));
        const WideReal angle = WideReal{static_cast<double>(k)}.scaled(-3);
        const WideReal expected = wide_sincos_pi(angle).cos.scaled(2);
        t.expect(pair && (agree(pair->value, expected, 470) || (expected.is_zero() && pair->value.exponent() < -470)), std::format("eigenvalue {}", k));
        bool parallel = pair.has_value();
        for (const auto& [i, v] : pair.value_or(WideEigenpair{}).vector | std::views::enumerate) {
            const WideReal first = pair->vector.front() / wide_sincos_pi(angle).sin;
            const WideReal sine = (wide_sincos_pi(angle * WideReal{i + 1.0}).sin * first).scaled(-i);
            parallel = parallel && (sine.is_zero() ? v.exponent() < -400 : agree(v, sine, 440));
        }
        t.expect(parallel, std::format("eigenvector {}", k));
    }
    // Products of the other sign: the eigenvalues of (2, 1; -1, -1) are (1 +- sqrt 5) / 2.
    const WideTridiagonal other{{WideReal{}, WideReal{-1.0}}, {WideReal{2.0}, WideReal{-1.0}}, {WideReal{1.0}, WideReal{}}};
    // (0, i; i, 0) has the eigenvalues +-i with the vectors (1, +-1).
    const WideComplex i{WideReal{}, WideReal{1.0}};
    const WideComplexTridiagonal turned{{WideComplex{}, i}, {WideComplex{}, WideComplex{}}, {i, WideComplex{}}};
    t.expect_that(tridiagonal_refined(turned, WideComplex{std::complex<double>{0.01, 0.9}}), [&](const WideComplexEigenpair& e) { return (e.value - i).exponent() < -470 && (e.vector.front() - e.vector.back()).exponent() < -460; }, "a complex matrix");
    const auto golden = tridiagonal_refined(other, WideReal{1.6});
    t.expect(golden && agree(golden->value, (WideReal{1.0} + wide_sqrt(WideReal{5.0})).scaled(-1), 470), "a matrix that is not symmetrizable");
}

auto infinite(TestContext& t) -> void {
    // a_0(1) and a_4(1) of Mathieu's equation, by mpmath with 50 digits from the determinant of size 60.
    const auto make = [](std::size_t n) {
        auto m = constant(n, 1.0, 0.0, 1.0);
        for (auto [i, d] : m.diagonal | std::views::enumerate) {
            d = WideReal{4.0 * static_cast<double>(i * i)};
        }
        *std::ranges::next(m.below.begin()) = WideReal{2.0};
        return m;
    };
    const auto value = [&](std::size_t index) {
        return tridiagonal_limit(make, [index](const WideTridiagonal& m) { return tridiagonal_eigenpair(m, index); }, 8).transform([](const WideEigenpair& p) { return p.value; });
    };
    t.expect(value(0) && agree(*value(0), WideReal::parse("-0.45513860410741354823263318752888586691651984219667"), 150), "a_0(1)");
    t.expect(value(2) && agree(*value(2), WideReal::parse("16.033832340359513961153102922473872183513118295405"), 150), "a_4(1)");
    // Without decay of the vector there is no limit.
    const auto flat = tridiagonal_limit([](std::size_t n) { return constant(n, 1.0, 0.0, 1.0); }, [](const WideTridiagonal& m) { return tridiagonal_eigenpair(m, 0); }, 8);
    t.expect(flat.error_or(MathError::overflow) == MathError::not_implemented, "no bound state");
}

auto counting(TestContext& t) -> void {
    const auto matrix = constant(7, 1.0, 0.0, 4.0);
    t.expect(tridiagonal_count_below(matrix, WideReal{-4.0}) == 0uz && tridiagonal_count_below(matrix, WideReal{0.5}) == 4uz && tridiagonal_count_below(matrix, WideReal{4.0}) == 7uz, "counts");
    // Rows that are not coupled: 1, 2 and 3.
    const WideTridiagonal split{{WideReal{}, WideReal{}, WideReal{5.0}}, {WideReal{3.0}, WideReal{1.0}, WideReal{2.0}}, {WideReal{7.0}, WideReal{}, WideReal{}}};
    const auto value = [&](std::size_t index) { return tridiagonal_eigenpair(split, index).value_or(WideEigenpair{}).value; };
    t.expect(value(0) == WideReal{1.0} && value(2) == WideReal{3.0}, "a triangular matrix");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto matrix = constant(3, 1.0, 0.0, 1.0);
    const WideReal undefined = WideReal{1.0} / WideReal{0.0};
    t.expect(tridiagonal_count_below({}, WideReal{0.0}) == domain && tridiagonal_count_below(matrix, undefined) == domain, "count");
    t.expect(tridiagonal_count_below(constant(3, 1.0, 0.0, -1.0), WideReal{0.0}) == domain, "products below 0");
    t.expect(tridiagonal_eigenpair(matrix, 3).error_or(MathError::overflow) == MathError::domain_error, "index");
    t.expect(tridiagonal_eigenpair(constant(3, 1.0, 0.0, -1.0), 0).error_or(MathError::overflow) == MathError::domain_error, "a matrix with complex eigenvalues");
    auto uneven = matrix;
    uneven.below.pop_back();
    t.expect(tridiagonal_refined(uneven, WideReal{0.0}).error_or(MathError::overflow) == MathError::domain_error, "lengths");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.wide_tridiagonal")
        .test("closed forms", closed_forms)
        .test("infinite matrices", infinite)
        .test("counts", counting)
        .test("refusals", refusals)
        .run();
}
