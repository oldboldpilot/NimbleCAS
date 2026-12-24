// Tests for nimblecas.painleve. The table is from a separate program in mpmath: extrapolation along a
// detour in the upper half plane.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.painleve;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

// Relative to the modulus.
auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 4e-16) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
[[maybe_unused]] auto near(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 4e-16) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}

auto near_path(TestContext& t, const Result<PainlevePath>& got, double value, double derivative, double tolerance = 4e-16) -> void {
    const PainlevePoint p = got.transform([](const PainlevePath& v) { return v.end; }).value_or(PainlevePoint{});
    near(t, Result<double>{p.value}, value, "w", tolerance);
    near(t, Result<double>{p.derivative}, derivative, "w'", tolerance);
}
auto near_poles(TestContext& t, const Result<PainlevePath>& got, const std::vector<double>& want) -> void {
    const auto poles = got.transform([](const PainlevePath& v) { return v.poles; }).value_or(std::vector<double>{std::nan("")});
    t.expect(poles.size() == want.size() && std::ranges::all_of(std::views::zip(poles, want), [](const auto& p) { return std::abs(std::get<0>(p) - std::get<1>(p)) <= 4e-16 * std::abs(std::get<1>(p)); }),
             std::format("the poles {}", poles));
}
auto paths(TestContext& t) -> void {
    near_path(t, painleve({1, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, 1.5), 23.75185285901437472, 231.6516661056089833);
    near_path(t, painleve({1, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, 3.0), -0.1143078816549363257, -1.9775615522148265);
    near_path(t, painleve({2, 0.5, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 2.5), -0.5141453485905183946, 0.709103505678473917);
    near_path(t, painleve({3, 1.0, 1.0, 1.0, -1.0}, {1.0, 2.0, 0.0}, 1.5), 4.658795244547265302, 20.2234294698747726);
    near_path(t, painleve({4, 1.0, -2.0, 0.0, 0.0}, {0.0, 1.0, 0.5}, -1.5), -3.809578559701306599, 23.7141517812628347);
    near_path(t, painleve({5, 1.0, 1.0, 1.0, -1.0}, {1.0, 2.0, 0.0}, 2.5), 0.4701795670862665893, -0.8192732342710859531);
    near_path(t, painleve({6, 0.5, -1.0, 0.25, 0.125}, {2.0, -1.0, 1.0}, 3.0), -0.1216791008943548986, 0.7083298540346235771);
}
auto poles(TestContext& t) -> void {
    // From the zeros of w / w', by its values on a circle around the pole.
    near_poles(t, painleve({1, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, 3.0), {1.705162203598218422});
    near_poles(t, painleve({2, 0.5, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 2.5), {1.204965968635085749});
    near_poles(t, painleve({1, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, 1.5), {});
    // Double poles whose two halves the errors of the approximant separate were not found: w decays as a check.
    const auto far = painleve({1, 0.0, 0.0, 0.0, 0.0}, {-0.4434559218710987, 1.4800406207065593, 0.279997335505521}, -2.6632602148755575);
    t.expect(far.transform([](const PainlevePath& v) { return v.poles.size(); }) == 1uz, "one pole");
}
// DLMF 32.8 and 32.10.
auto closed_forms(TestContext& t) -> void {
    near_path(t, painleve({2, -1.0, 0.0, 0.0, 0.0}, {1.0, 1.0, -1.0}, 2.0), 0.5, -0.25);
    const auto through = painleve({2, -1.0, 0.0, 0.0, 0.0}, {-1.0, -1.0, -1.0}, 1.0);
    near_path(t, through, 1.0, -1.0);
    t.expect(through.transform([](const PainlevePath& v) { return v.poles.size() == 1 && std::abs(v.poles.front()) < 1e-16; }) == true, "the pole of 1 / z at 0");
    near_path(t, painleve({3, 0.0, -1.0, 0.0, 2.0}, {1.0, 2.0, 2.0}, 3.0), 6.0, 2.0);                 // kappa z with mu = 1, kappa = 2
    near_path(t, painleve({4, 0.0, -2.0, 0.0, 0.0}, {-1.0, 2.0, -2.0}, 1.5), -3.0, -2.0, 1e-15);       // -2 z, zero at 0
    near_path(t, painleve({5, 0.5, -1.0, -2.0, -1.0}, {1.0, 0.5, -0.25}, 3.0), 0.25, -0.0625);         // kappa / (z + kappa) with kappa = 1, mu = -1
    near_path(t, painleve({6, 0.0, 0.0, 2.0, 0.0}, {2.0, 4.0, 4.0}, 3.0), 9.0, 6.0);                   // z^2
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto fails = [&](const PainleveEquation& e, const PainlevePoint& p, double z, std::string_view what) {
        t.expect(painleve(e, p, z).transform([](const PainlevePath&) { return 0; }) == domain, what);
    };
    fails({0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1.0, "number 0");
    fails({7, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1.0, "number 7");
    fails({1, 1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1.0, "alpha of I");
    fails({4, 1.0, 0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}, 1.0, "gamma of IV");
    fails({3, 1.0, 1.0, 1.0, 1.0}, {-1.0, 1.0, 0.0}, 1.0, "z = 0 on the way");
    fails({6, 1.0, 1.0, 1.0, 1.0}, {0.5, 2.0, 0.0}, 1.5, "z = 1 on the way");
    fails({4, 1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1.0, "w = 0");
    fails({5, 1.0, 1.0, 1.0, 1.0}, {1.0, 1.0, 0.0}, 2.0, "w = 1");
    fails({6, 1.0, 1.0, 1.0, 1.0}, {0.5, 0.5, 0.0}, 0.75, "w = z");
    fails({1, 0.0, 0.0, 0.0, 0.0}, {0.0, std::nan(""), 0.0}, 1.0, "not a number");
}

// The Taylor integrator of mpmath with 32 digits, along the straight lines.
struct ComplexPath {
    ComplexPainleveEquation equation;
    ComplexPainlevePoint start;
    std::complex<double> z;
    std::complex<double> value;
    std::complex<double> derivative;
};
auto complex_paths(TestContext& t) -> void {
    constexpr std::array paths = std::to_array<ComplexPath>({
        {{1, 0, 0, 0, 0}, {0, 0.25, {0, -0.5}}, {1.5, 1}, {-0.79510047311334494045, 2.4151266170521325453}, {-7.1673938864393784993, 2.4506751040048850306}},
        {{1, 0, 0, 0, 0}, {0, 1, 0}, {-1, 2}, {1.2231345020820913509, -0.13621393681213845352}, {-0.15030832592658297009, -0.43349784640980051288}},
        {{2, {0.5, 0.25}, 0, 0, 0}, {0, {0, 0.5}, 1}, {1, -1.5}, {0.59635974843985336242, -0.81547489181632520114}, {-0.82651387053145575534, 0.43426232148489103072}},
        {{3, 1, {0, -0.5}, 0.25, -1}, {1, {1, 0.5}, 0}, {0, 2}, {0.88716985575875678583, 0.52946718018377047461}, {0.47668509998983361479, -0.53591558196175843435}},
        {{4, {0, 1}, -2, 0, 0}, {0, 1, {0, 0.5}}, {1, 1}, {0.050133262770680405085, -0.071878026218169667882}, {-1.8605911838429080264, -0.051269516851021614302}},
        {{5, 0.5, -1, {0, 1}, 0.25}, {1, 2, 0.5}, {1.5, 1}, {1.2073519663769855396, 0.43416103706088442183}, {-0.33348424203630756433, 0.88588763621524805058}},
        {{6, 0.5, -0.25, {0, 1}, 0.125}, {2, 3, {0, -0.5}}, {3, 1.5}, {3.2075910389808045053, 0.0024922613611355331354}, {0.1111721610339099975, -0.087582590164351941502}},
    });
    const auto near = [](std::complex<double> a, std::complex<double> b) { return std::abs(a - b) <= 4e-16 * std::abs(b); };
    std::ranges::for_each(paths, [&](const ComplexPath& p) {
        t.expect_that(complex_painleve(p.equation, p.start, p.z), [&](const ComplexPainlevePoint& v) { return v.z == p.z && near(v.value, p.value) && near(v.derivative, p.derivative); }, std::format("equation {} to {} + {} i", p.equation.number, p.z.real(), p.z.imag()));
    });
    // -1 / z solves II for alpha = 1: on both sides of its pole, and beside it.
    const ComplexPainlevePoint start{1, -1, 1};
    t.expect_that(complex_painleve({2, 1, 0, 0, 0}, start, {0, 1}), [&](const ComplexPainlevePoint& v) { return near(v.value, {0, 1}) && near(v.derivative, -1.0); }, "-1/z at i");
    t.expect_that(complex_painleve({2, 1, 0, 0, 0}, start, {-1, 1e-3}), [&](const ComplexPainlevePoint& v) { return near(v.value, -1.0 / std::complex<double>{-1, 1e-3}); }, "-1/z past 0");
    t.expect_that(complex_painleve({2, 1, 0, 0, 0}, start, -2.0), [&](const ComplexPainlevePoint& v) { return near(v.value, 0.5) && near(v.derivative, 0.25); }, "-1/z through 0");
    const auto fails = [&](const ComplexPainleveEquation& e, const ComplexPainlevePoint& p, std::complex<double> z, std::string_view what) { t.expect_error(complex_painleve(e, p, z), MathError::domain_error, what); };
    fails({7, 0, 0, 0, 0}, {0, 1, 0}, 1, "another equation");
    fails({1, {0, 1}, 0, 0, 0}, {0, 1, 0}, 1, "a parameter that I has not");
    fails({3, 1, 1, 1, 1}, {{1, 1}, 1, 0}, {-2, -2}, "0 on the line");
    fails({6, 1, 1, 1, 1}, {{0, 1}, 3, 0}, {2, -1}, "1 on the line");
    fails({5, 1, 1, 1, 1}, {1, 1, 0}, 2, "w = 1 at the start");
    fails({2, 0, 0, 0, 0}, {0, {0, std::nan("")}, 0}, 1, "not a number");
    t.expect_error(complex_painleve({2, 1, 0, 0, 0}, start, 0.0), MathError::not_implemented, "at a pole");
    t.expect_error(complex_painleve({2, 1, 0, 0, 0}, start, {0, 1e-300}), MathError::overflow, "beside a pole");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.painleve")
        .test("paths", paths)
        .test("poles", poles)
        .test("closed forms", closed_forms)
        .test("complex paths", complex_paths)
        .test("refusals", refusals)
        .run();
}
