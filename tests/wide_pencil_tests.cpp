// Tests for nimblecas.wide_pencil with the matrices of Mathieu's equation. The table is from another program in mpmath, which
// follows the eigenvalue from q = 0 in 1500 steps.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.wide_tridiagonal;
import nimblecas.wide_pencil;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using Complex = std::complex<double>;

namespace {

// a_n(q) for `cosine`, b_n(q) for the sines (DLMF 28.4).
auto mathieu(bool cosine, int n) {
    return [cosine, n](std::size_t rows) {
        const bool odd = n % 2 != 0;
        const double first = odd ? 1.0 : cosine ? 0.0 : 2.0;
        WidePencil m{{}, std::vector<WideReal>(rows), std::vector<WideReal>(rows, WideReal{1.0}), static_cast<std::size_t>((n - static_cast<int>(first)) / 2)};
        for (const std::size_t i : std::views::iota(0uz, rows)) {
            const double k = first + 2.0 * static_cast<double>(i);
            m.fixed.emplace_back(k * k);
        }
        if (odd) {
            m.slope.front() = WideReal{cosine ? 1.0 : -1.0};
        } else if (cosine) {
            m.coupling.front() = wide_sqrt(WideReal{2.0});
        }
        return m;
    };
}
auto eigenvalue(bool cosine, int n, Complex q) -> Result<Complex> {
    return pencil_eigenpair(mathieu(cosine, n), WideComplex{q}, 40).and_then([](const WideComplexEigenpair& v) { return v.value.rounded(); });
}

struct Known {
    bool cosine;
    int n;
    Complex q;
    Complex value;
};
constexpr std::array kKnown = std::to_array<Known>({
    {true, 0, {1, 1}, {-0.17772172976989999266, -0.92482859467620669646}},
    {true, 0, {0, 1.4}, {1.4728028442723381901, 0}},
    {true, 0, {0, 2}, {2.1625583248894686805, -1.867493216171703122}},  // beyond a double point on the line
    {true, 2, {0, 2}, {2.1625583248894686805, 1.867493216171703122}},
    {true, 2, {5, 3}, {8.4687790678667607889, 1.6520520635224990439}},
    {false, 2, {5, 3}, {2.5442962049853598883, -2.1743693553451166698}},
    {true, 1, {-3, 4}, {-2.2767805096016790126, 5.989747261195206188}},
    {false, 1, {-3, 4}, {4.9804559519758929731, 1.6954014061441288436}},
    {true, 3, {2.5, -6}, {6.5822961024367123158, 3.6671069779237823317}},
    {false, 5, {40, 30}, {29.538031201437179841, -19.318962510347761266}},
    {true, 4, {-7, -2}, {18.193185598082789005, 1.6239169766371577624}},
    {false, 2, {0, -12}, {13.432416256142625895, 9.4310520495930942383}},
    {true, 10, {0, 60}, {87.945489180880378074, 21.205927042151691054}},
});

auto table(TestContext& t) -> void {
    std::ranges::for_each(kKnown, [&](const Known& k) {
        t.expect_that(eigenvalue(k.cosine, k.n, k.q), [&](Complex v) { return std::abs(v - k.value) <= 4e-16 * std::abs(k.value); }, std::format("{}_{}({}, {})", k.cosine ? "a" : "b", k.n, k.q.real(), k.q.imag()));
    });
}

// Blanch and Clemm: a_0 = a_2 = 2.08869890 at q = 1.46876861 i.
auto double_point(TestContext& t) -> void {
    const Complex below{0.0, 1.468768};
    const Complex above{0.0, 1.468769};
    t.expect_that(zip_results(eigenvalue(true, 0, below), eigenvalue(true, 2, below)), [](const auto& v) {
        const auto& [a, b] = v;
        return a.imag() == 0.0 && b.imag() == 0.0 && a.real() < 2.08869890 && b.real() > 2.08869890 && b.real() - a.real() < 0.01;
    }, "real before it");
    t.expect_that(zip_results(eigenvalue(true, 0, above), eigenvalue(true, 2, above)), [](const auto& v) {
        const auto& [a, b] = v;
        return std::abs(a - std::conj(b)) < 1e-13 && a.imag() < 0.0 && a.imag() > -0.01 && std::abs(a.real() - 2.08869890) < 1e-5;
    }, "conjugate beyond it");
    t.expect_error(eigenvalue(true, 0, {0.0, 1.4687686137851}), MathError::not_implemented, "at the point");
    // Beside the line through a_4 = a_6 at 16.47 i the two go on different sides: they are not the same number behind it.
    for (const double off : {6e-8, 1e-9, -1e-9, -6e-8}) {
        const Complex q{off, 29.0};
        t.expect_that(zip_results(eigenvalue(true, 4, q), eigenvalue(true, 6, q)), [&](const auto& v) {
            const auto& [a, b] = v;
            return std::abs(a - std::conj(b)) < 1e-5 && (off > 0.0) == (a.imag() < 0.0);
        }, std::format("beside a cut at {}", off));
    }
}

auto vectors(TestContext& t) -> void {
    const WideComplex q{Complex{3.0, -7.0}};
    t.expect_that(pencil_eigenpair(mathieu(true, 3), q, 10), [&](const WideComplexEigenpair& e) {
        WideComplex squares;
        std::ranges::for_each(e.vector, [&](const WideComplex& v) { squares += v * v; });
        const WideComplex one = squares - WideComplex{1.0};
        return e.vector.size() > 10 && one.exponent() < -480 && e.vector.back().exponent() < -420;
    }, "the norm, and more rows than at the start");
    t.expect_that(pencil_eigenpair(mathieu(false, 4), WideComplex{}, 12), [](const WideComplexEigenpair& e) { return e.value == WideComplex{16.0} && e.vector.at(1) == WideComplex{1.0}; }, "p = 0");
}

auto refusals(TestContext& t) -> void {
    const auto refused = [&](const std::function<WidePencil(std::size_t)>& make, const WideComplex& p, std::size_t rows, MathError e, std::string_view what) { t.expect_error(pencil_eigenpair(make, p, rows), e, what); };
    refused(mathieu(true, 0), WideComplex{WideReal{std::nan("")}}, 10, MathError::domain_error, "an undefined parameter");
    refused(mathieu(true, 40), WideComplex{1.0}, 10, MathError::domain_error, "a row that is not there");
    refused(mathieu(true, 0), WideComplex{1.0}, 2000, MathError::not_implemented, "too many rows");
    refused([](std::size_t rows) { return WidePencil{std::vector<WideReal>(rows), {}, {}}; }, WideComplex{1.0}, 10, MathError::domain_error, "different lengths");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.wide_pencil").test("table", table).test("double_point", double_point).test("vectors", vectors).test("refusals", refusals).run(); }
