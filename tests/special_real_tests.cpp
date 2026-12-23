// Tests for the nimblecas.special completions of backlog BL-002a.
// @author Olumuyiwa Oluwasanmi
//
// Expected values are independent: computed with mpmath 1.3.0 at 40 or more digits (closed
// forms, hypergeometric representations, quadrature of the defining integrals, or bisection on
// the CDF for quantiles) and rounded; none is copied from this implementation. Tolerances are
// relative.

import std;
import nimblecas.core;
import nimblecas.special;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

struct Case {
    std::string_view name;
    Result<double> got;
    double expected;
    double tol;
};

struct Worst {
    double error = 0.0;
    std::string_view name = "-";
};

auto check(TestContext& t, std::string_view group, std::span<const Case> cases) -> void {
    Worst worst;
    for (const Case& c : cases) {
        t.expect(c.got.has_value(),
                 std::format("{} succeeds (error {})", c.name,
                             c.got ? 0 : static_cast<int>(c.got.error())));
        if (!c.got) {
            continue;
        }
        const double rel = c.expected == 0.0 ? std::abs(*c.got)
                                             : std::abs(*c.got / c.expected - 1.0);
        t.expect(rel <= c.tol, std::format("{}: got {:.17g}, expected {:.17g}, rel {:.2e}", c.name,
                                           *c.got, c.expected, rel));
        if (rel > worst.error) {
            worst = {rel, c.name};
        }
    }
    std::println("  max rel error {:<32} {:.2e}  at {}", group, worst.error, worst.name);
}

auto check_table(TestContext& t, std::string_view group, std::initializer_list<Case> cases) -> void {
    check(t, group, std::span<const Case>{cases.begin(), cases.size()});
}

auto close(TestContext& t, double got, double expected, double tol, std::string_view msg) -> void {
    const double scale = expected == 0.0 ? 1.0 : std::abs(expected);
    t.expect(std::abs(got - expected) <= tol * scale,
             std::format("{}: got {:.17g}, expected {:.17g}", msg, got, expected));
}

template <typename T>
auto expect_error(TestContext& t, const Result<T>& r, MathError e, std::string_view msg) -> void {
    t.expect(!r.has_value() && r.error() == e, std::format("{} is refused as expected", msg));
}

constexpr auto kDomain = MathError::domain_error;
constexpr auto kRefused = MathError::not_implemented;
constexpr auto kOverflow = MathError::overflow;

struct HankelCase {
    int n;
    double x;
    double j;
    double y;
};

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.special (BL-002a)")
        .test("legendre_q",
              [](TestContext& t) {
                  check_table(t, "legendre_q", {
                      {"legendre_q(0, 0.3)", legendre_q(0, 0.3), 0.30951960420311170327, 1e-12},
                      {"legendre_q(1, -0.7)", legendre_q(1, -0.7), -0.39288963061416286337, 1e-12},
                      {"legendre_q(2, 0.5)", legendre_q(2, 0.5), -0.81866326804175685571, 1e-12},
                      {"legendre_q(5, 0.9)", legendre_q(5, 0.9), -0.79943978340914905178, 1e-12},
                      {"legendre_q(10, -0.2)", legendre_q(10, -0.2), 0.33376564881540031812, 1e-12},
                      {"legendre_q(30, 0.999)", legendre_q(30, 0.999), -0.50319721732527379697, 1e-12},
                      {"legendre_q(100, 0.4)", legendre_q(100, 0.4), -0.064578337404909575446, 1e-12},
                      {"legendre_q(0, 1.5)", legendre_q(0, 1.5), 0.8047189562170501873, 1e-12},
                      {"legendre_q(1, 3.0)", legendre_q(1, 3.0), 0.039720770839917964126, 1e-12},
                      {"legendre_q(2, 1.001)", legendre_q(2, 1.001), 2.3106089718455473555, 1e-12},
                      {"legendre_q(5, 1.1)", legendre_q(5, 1.1), 0.065641420663917018307, 1e-12},
                      {"legendre_q(5, 10.0)", legendre_q(5, 10.0), 1.1732753875638956273e-8, 1e-12},
                      {"legendre_q(20, 2.0)", legendre_q(20, 2.0), 3.9349643970593549474e-13, 1e-12},
                      {"legendre_q(50, 1.0001)", legendre_q(50, 1.0001), 0.64582674836812041985, 1e-12},
                      {"legendre_q(3, 1000.0)", legendre_q(3, 1000.0), 5.7142920634981241037e-14, 1e-12},
                      {"legendre_q(200, 1.2)", legendre_q(200, 1.2), 6.9628455489446982827e-56, 1e-12},
                  });
                  // Recurrence (n+1) Q_{n+1} = (2n+1) x Q_n - n Q_{n-1} on both branches.
                  for (double x : {0.35, 1.75}) {
                      const double lhs = 8.0 * *legendre_q(8, x);
                      const double rhs = 15.0 * x * *legendre_q(7, x) - 7.0 * *legendre_q(6, x);
                      close(t, lhs, rhs, 1e-11, "Q recurrence");
                  }
                  close(t, *legendre_q(4, -0.3), -*legendre_q(4, 0.3), 1e-13, "Q_4 parity (odd)");
                  expect_error(t, legendre_q(-1, 0.5), kDomain, "Q l < 0");
                  expect_error(t, legendre_q(2, 1.0), kDomain, "Q at the pole 1");
                  expect_error(t, legendre_q(2, -1.0), kDomain, "Q at the pole -1");
                  expect_error(t, legendre_q(2, -2.0), kDomain, "Q left of -1");
                  expect_error(t, legendre_q(5000, 3.0), kRefused, "Q underflow");
              })
        .test("assoc_legendre_q",
              [](TestContext& t) {
                  check_table(t, "assoc_legendre_q", {
                      {"assoc_legendre_q(0, 1, 0.5)", assoc_legendre_q(0, 1, 0.5), -1.154700538379251529, 1e-12},
                      {"assoc_legendre_q(0, 3, -0.4)", assoc_legendre_q(0, 3, -0.4), -3.8447913993960565018, 1e-12},
                      {"assoc_legendre_q(1, 1, 0.3)", assoc_legendre_q(1, 1, 0.3), -0.60974833507298094926, 1e-12},
                      {"assoc_legendre_q(2, 1, -0.6)", assoc_legendre_q(2, 1, -0.6), 0.15186805999367889654, 1e-12},
                      {"assoc_legendre_q(3, 2, 0.8)", assoc_legendre_q(3, 2, 0.8), 9.9015606426017914443, 1e-12},
                      {"assoc_legendre_q(2, 5, 0.7)", assoc_legendre_q(2, 5, 0.7), -1144.7733835744555349, 1e-12},
                      {"assoc_legendre_q(2, 5, -0.7)", assoc_legendre_q(2, 5, -0.7), -1144.7733835744555349, 1e-12},
                      {"assoc_legendre_q(10, 4, 0.2)", assoc_legendre_q(10, 4, 0.2), -4147.1783499240303985, 1e-12},
                      {"assoc_legendre_q(10, 10, -0.95)", assoc_legendre_q(10, 10, -0.95), -2.2332623091965045478e+13, 1e-12},
                      {"assoc_legendre_q(4, 0, 0.6)", assoc_legendre_q(4, 0, 0.6), 0.14719595033154239303, 1e-12},
                      {"assoc_legendre_q(20, 3, 0.99)", assoc_legendre_q(20, 3, 0.99), -7786.0448517294685604, 1e-12},
                  });
                  // DLMF 14.10.1 at mu = 2.
                  const double x = 0.45;
                  const double s = std::sqrt(1.0 - x * x);
                  const double sum = *assoc_legendre_q(5, 4, x) +
                                     6.0 * x / s * *assoc_legendre_q(5, 3, x) +
                                     3.0 * 8.0 * *assoc_legendre_q(5, 2, x);
                  close(t, sum / *assoc_legendre_q(5, 4, x), 0.0, 1e-11, "Q^m recurrence");
                  expect_error(t, assoc_legendre_q(2, -1, 0.5), kDomain, "m < 0");
                  expect_error(t, assoc_legendre_q(-2, 1, 0.5), kDomain, "l < 0");
                  expect_error(t, assoc_legendre_q(2, 1, 1.0), kDomain, "x = 1");
                  expect_error(t, assoc_legendre_q(2, 1, 2.0), kDomain, "x > 1");
                  expect_error(t, assoc_legendre_q(1, 400, 0.99), kOverflow, "Q^400 overflows");
              })
        .test("sph_bessel_i_k",
              [](TestContext& t) {
                  check_table(t, "sph_bessel_i", {
                      {"sph_bessel_i(0, 0.5)", sph_bessel_i(0, 0.5), 1.0421906109874947232, 1e-12},
                      {"sph_bessel_i(1, 0.001)", sph_bessel_i(1, 0.001), 3.3333336666666786408e-4, 1e-12},
                      {"sph_bessel_i(2, 1.0)", sph_bessel_i(2, 1.0), 0.071562870129474492096, 1e-12},
                      {"sph_bessel_i(5, 10.0)", sph_bessel_i(5, 10.0), 236.83958270651141214, 1e-12},
                      {"sph_bessel_i(30, 2.0)", sph_bessel_i(30, 2.0), 6.2192144396872104103e-34, 1e-12},
                      {"sph_bessel_i(3, 100.0)", sph_bessel_i(3, 100.0), 1.2654109836313821413e+41, 1e-12},
                      {"sph_bessel_i(100, 50.0)", sph_bessel_i(100, 50.0), 2.3418937401088286619e-17, 1e-12},
                      {"sph_bessel_i(0, 700.0)", sph_bessel_i(0, 700.0), 7.244514676678603639e+300, 1e-12},
                      {"sph_bessel_i(3, -2.5)", sph_bessel_i(3, -2.5), -0.20843886982513895857, 1e-12},
                  });
                  check_table(t, "sph_bessel_k", {
                      {"sph_bessel_k(0, 0.5)", sph_bessel_k(0, 0.5), 1.9054722647301799369, 1e-12},
                      {"sph_bessel_k(1, 0.001)", sph_bessel_k(1, 0.001), 1570795.5419201356348, 1e-12},
                      {"sph_bessel_k(2, 1.0)", sph_bessel_k(2, 1.0), 4.0450457242682260127, 1e-12},
                      {"sph_bessel_k(5, 10.0)", sph_bessel_k(5, 10.0), 2.9052984510365130514e-5, 1e-12},
                      {"sph_bessel_k(30, 2.0)", sph_bessel_k(30, 2.0), 2.0658168239270729307e+31, 1e-12},
                      {"sph_bessel_k(3, 100.0)", sph_bessel_k(3, 100.0), 6.2029434539863323651e-46, 1e-12},
                      {"sph_bessel_k(100, 50.0)", sph_bessel_k(100, 50.0), 5.9753113439759410473e+12, 1e-12},
                      {"sph_bessel_k(0, 700.0)", sph_bessel_k(0, 700.0), 2.2125062426176642628e-307, 1e-12},
                      {"sph_bessel_k(60, 700.0)", sph_bessel_k(60, 700.0), 3.0112194885890959128e-306, 1e-12},
                  });
                  // i_n k_{n+1} + i_{n+1} k_n = pi/(2 x^2)
                  for (double x : {0.2, 3.0, 40.0}) {
                      const double w = *sph_bessel_i(3, x) * *sph_bessel_k(4, x) +
                                       *sph_bessel_i(4, x) * *sph_bessel_k(3, x);
                      close(t, w, std::numbers::pi / (2.0 * x * x), 1e-12, "i/k Wronskian");
                  }
                  close(t, *sph_bessel_i(0, 0.0), 1.0, 0.0, "i_0(0)");
                  close(t, *sph_bessel_i(2, 0.0), 0.0, 0.0, "i_2(0)");
                  expect_error(t, sph_bessel_i(-1, 1.0), kDomain, "i n < 0");
                  expect_error(t, sph_bessel_i(0, 800.0), kOverflow, "i_0(800)");
                  expect_error(t, sph_bessel_k(-1, 1.0), kDomain, "k n < 0");
                  expect_error(t, sph_bessel_k(0, 0.0), kDomain, "k at 0");
                  expect_error(t, sph_bessel_k(0, 720.0), kRefused, "k underflow");
                  expect_error(t, sph_bessel_k(200, 1e-3), kOverflow, "k overflow");
              })
        .test("sph_hankel",
              [](TestContext& t) {
                  const std::vector<HankelCase> cases{
                      {0, 0.5, 0.95885107720840600055, -1.7551651237807454322},
                      {1, 0.001, 0.00033333330000000119742, -1000000.4999998749584},
                      {2, 1.0, 0.062035052011373861102, -3.6050175661599689548},
                      {5, 10.0, -0.055534511621452180909, 0.093833541678691808081},
                      {30, 2.0, 5.836617887522487293e-34, -1.4073938710385494822e+31},
                      {3, 100.0, 0.0089139973696122128944, -0.0045387989509391743468},
                      {40, 39.5, 0.019257999019840599898, -0.05783499267068602033},
                      {10, 3.14159, 5.4855022793974938929e-6, -2897.5037777935401356},
                      {0, 10.0, -0.05440211108893698134, 0.083907152907645245226},
                      {7, 1000.5, 0.0000691850273059785628, 0.00099711690723684170376},
                  };
                  double worst = 0.0;
                  for (const HankelCase& c : cases) {
                      const auto h1 = sph_hankel_1(c.n, c.x);
                      const auto h2 = sph_hankel_2(c.n, c.x);
                      t.expect(h1.has_value() && h2.has_value(), "hankel succeeds");
                      if (h1 && h2) {
                          const double ej = std::abs(h1->real() / c.j - 1.0);
                          const double ey = std::abs(h1->imag() / c.y - 1.0);
                          worst = std::max({worst, ej, ey});
                          t.expect(ej <= 1e-12 && ey <= 1e-12,
                                   std::format("h_{}({}) rel {:.2e} {:.2e}", c.n, c.x, ej, ey));
                          t.expect(*h2 == std::conj(*h1), "h2 == conj(h1)");
                      }
                  }
                  std::println("  max rel error {:<32} {:.2e}", "sph_hankel", worst);
                  expect_error(t, sph_hankel_1(-1, 1.0), kDomain, "h n < 0");
                  expect_error(t, sph_hankel_1(0, 0.0), kDomain, "h1 at 0");
                  expect_error(t, sph_hankel_2(0, -1.0), kDomain, "h2 negative");
                  expect_error(t, sph_hankel_1(200, 1e-3), kRefused, "h underflowing j");
              })
        .test("bessel_integrals",
              [](TestContext& t) {
                  check_table(t, "bessel_j_integral", {
                      {"bessel_j_integral(0.0, 0.5)", bessel_j_integral(0.0, 0.5), 0.48968050664604505505, 1e-12},
                      {"bessel_j_integral(0.0, 5.0)", bessel_j_integral(0.0, 5.0), 0.71531191778476780233, 1e-12},
                      {"bessel_j_integral(0.0, 19.5)", bessel_j_integral(0.0, 19.5), 0.97007435495147446205, 1e-12},
                      {"bessel_j_integral(0.0, 25.0)", bessel_j_integral(0.0, 25.0), 0.87101492116545875169, 1e-12},
                      {"bessel_j_integral(0.0, 200.0)", bessel_j_integral(0.0, 200.0), 0.94577400053858583541, 1e-12},
                      {"bessel_j_integral(1.0, 3.0)", bessel_j_integral(1.0, 3.0), 1.2600519549019334376, 1e-12},
                      {"bessel_j_integral(1.0, 50.0)", bessel_j_integral(1.0, 50.0), 0.944187672330748185, 1e-12},
                      {"bessel_j_integral(2.5, 8.0)", bessel_j_integral(2.5, 8.0), 0.8721564313115140924, 1e-12},
                      {"bessel_j_integral(2.5, 100.0)", bessel_j_integral(2.5, 100.0), 1.0698182248793026022, 1e-12},
                      {"bessel_j_integral(-0.5, 2.0)", bessel_j_integral(-0.5, 2.0), 1.5066047509357823312, 1e-12},
                      {"bessel_j_integral(-0.5, 40.0)", bessel_j_integral(-0.5, 40.0), 1.0950064287277301364, 1e-12},
                      {"bessel_j_integral(-0.9, 0.1)", bessel_j_integral(-0.9, 0.1), 1.5562139287352301568, 1e-12},
                      {"bessel_j_integral(-0.9, 30.0)", bessel_j_integral(-0.9, 30.0), 0.89604036306949684652, 1e-12},
                      {"bessel_j_integral(7.0, 21.0)", bessel_j_integral(7.0, 21.0), 0.8481141534632717352, 1e-12},
                      {"bessel_j_integral(40.0, 25.0)", bessel_j_integral(40.0, 25.0), 1.2664137761782793157e-6, 1e-12},
                      {"bessel_j_integral(30.0, 5.0)", bessel_j_integral(30.0, 5.0), 4.3619308274096423271e-22, 1e-12},
                      {"bessel_j_integral(0.5, 1000.0)", bessel_j_integral(0.5, 1000.0), 0.985800009676972079, 1e-12},
                  });
                  check_table(t, "bessel_y0_integral", {
                      {"bessel_y0_integral(0.001)", bessel_y0_integral(0.001), -0.0051080372173991648334, 1e-12},
                      {"bessel_y0_integral(0.5)", bessel_y0_integral(0.5), -0.56179545591464028187, 1e-12},
                      {"bessel_y0_integral(2.0)", bessel_y0_integral(2.0), -0.28219285008510084123, 1e-12},
                      {"bessel_y0_integral(5.0)", bessel_y0_integral(5.0), 0.19971938762233639153, 1e-12},
                      {"bessel_y0_integral(20.0)", bessel_y0_integral(20.0), -0.16821597677215029611, 1e-12},
                      {"bessel_y0_integral(34.9)", bessel_y0_integral(34.9), 0.12089423960233906218, 1e-12},
                      {"bessel_y0_integral(35.5)", bessel_y0_integral(35.5), 0.13252780671296831381, 1e-12},
                      {"bessel_y0_integral(60.0)", bessel_y0_integral(60.0), 0.091055492573704713501, 1e-12},
                      {"bessel_y0_integral(200.0)", bessel_y0_integral(200.0), 0.015572750655002341797, 1e-12},
                      {"bessel_y0_integral(1000.0)", bessel_y0_integral(1000.0), -0.024789022412073621058, 1e-12},
                  });
                  check_table(t, "bessel_i0_integral", {
                      {"bessel_i0_integral(0.001)", bessel_i0_integral(0.001), 0.0010000000833333364792, 1e-12},
                      {"bessel_i0_integral(0.5)", bessel_i0_integral(0.5), 0.5105148087974030376, 1e-12},
                      {"bessel_i0_integral(5.0)", bessel_i0_integral(5.0), 31.848667776169884897, 1e-12},
                      {"bessel_i0_integral(30.0)", bessel_i0_integral(30.0), 7.9553885818472357663e+11, 1e-12},
                      {"bessel_i0_integral(100.0)", bessel_i0_integral(100.0), 1.0792170668473460923e+42, 1e-12},
                      {"bessel_i0_integral(700.0)", bessel_i0_integral(700.0), 1.5306886564123440071e+302, 1e-12},
                  });
                  check_table(t, "bessel_k0_integral", {
                      {"bessel_k0_integral(0.001)", bessel_k0_integral(0.001), 0.0080236874910589209064, 1e-12},
                      {"bessel_k0_integral(0.5)", bessel_k0_integral(0.5), 0.92710252093114907345, 1e-12},
                      {"bessel_k0_integral(1.99)", bessel_k0_integral(1.99), 1.4725297715459248869, 1e-12},
                      {"bessel_k0_integral(2.01)", bessel_k0_integral(2.01), 1.4748077102772602262, 1e-12},
                      {"bessel_k0_integral(5.0)", bessel_k0_integral(5.0), 1.5673873907283660493, 1e-12},
                      {"bessel_k0_integral(12.0)", bessel_k0_integral(12.0), 1.5707942066465767196, 1e-12},
                      {"bessel_k0_integral(30.0)", bessel_k0_integral(30.0), 1.5707963267948756308, 1e-12},
                      {"bessel_k0_integral(60.0)", bessel_k0_integral(60.0), 1.5707963267948966192, 1e-12},
                  });
                  check_table(t, "bessel_j0_complement_integral", {
                      {"bessel_j0_complement_integral(0.001)", bessel_j0_complement_integral(0.001), 1.2499999609375007754e-7, 1e-12},
                      {"bessel_j0_complement_integral(0.5)", bessel_j0_complement_integral(0.5), 0.031006986350915309375, 1e-12},
                      {"bessel_j0_complement_integral(5.0)", bessel_j0_complement_integral(5.0), 1.5403472199872329833, 1e-12},
                      {"bessel_j0_complement_integral(20.0)", bessel_j0_complement_integral(20.0), 2.8773106078408096405, 1e-12},
                      {"bessel_j0_complement_integral(34.9)", bessel_j0_complement_integral(34.9), 3.4347406810993487224, 1e-12},
                      {"bessel_j0_complement_integral(35.5)", bessel_j0_complement_integral(35.5), 3.4540200279191029959, 1e-12},
                      {"bessel_j0_complement_integral(60.0)", bessel_j0_complement_integral(60.0), 3.9775865604860316491, 1e-12},
                      {"bessel_j0_complement_integral(200.0)", bessel_j0_complement_integral(200.0), 5.1826565747214035343, 1e-12},
                      {"bessel_j0_complement_integral(1000.0)", bessel_j0_complement_integral(1000.0), 6.7918190846037061861, 1e-12},
                  });
                  // int J_{nu-1} - int J_{nu+1} = 2 J_nu (from 2 J_nu' = J_{nu-1} - J_{nu+1})
                  close(t, *bessel_j_integral(0.0, 30.0) - *bessel_j_integral(2.0, 30.0),
                        2.0 * *bessel_j(1.0, 30.0), 1e-11, "J integral recurrence");
                  close(t, *bessel_k0_integral(200.0), std::numbers::pi / 2.0, 1e-15, "K0 total");
                  close(t, *bessel_j_integral(3.0, 0.0), 0.0, 0.0, "empty J integral");
                  close(t, *bessel_y0_integral(0.0), 0.0, 0.0, "empty Y0 integral");
                  close(t, *bessel_i0_integral(0.0), 0.0, 0.0, "empty I0 integral");
                  close(t, *bessel_k0_integral(0.0), 0.0, 0.0, "empty K0 integral");
                  close(t, *bessel_j0_complement_integral(0.0), 0.0, 0.0, "empty J0c integral");
                  expect_error(t, bessel_j_integral(-1.0, 1.0), kDomain, "nu = -1");
                  expect_error(t, bessel_j_integral(0.0, -1.0), kDomain, "J x < 0");
                  expect_error(t, bessel_j_integral(0.0, 2e5), kRefused, "J x huge");
                  expect_error(t, bessel_y0_integral(-1.0), kDomain, "Y0 x < 0");
                  expect_error(t, bessel_i0_integral(-1.0), kDomain, "I0 x < 0");
                  expect_error(t, bessel_i0_integral(750.0), kOverflow, "I0 overflow");
                  expect_error(t, bessel_k0_integral(-1.0), kDomain, "K0 x < 0");
                  expect_error(t, bessel_j0_complement_integral(-1.0), kDomain, "J0c x < 0");
              })
        .test("anger_weber",
              [](TestContext& t) {
                  check_table(t, "anger_j", {
                      {"anger_j(0.5, 1.0)", anger_j(0.5, 1.0), 0.8551653096792622202, 1e-12},
                      {"anger_j(2.3, 7.5)", anger_j(2.3, 7.5), -0.25905185455408933907, 1e-12},
                      {"anger_j(-1.7, 3.0)", anger_j(-1.7, 3.0), 0.42292210077175065696, 1e-12},
                      {"anger_j(0.0, 20.0)", anger_j(0.0, 20.0), 0.16702466434058315473, 1e-12},
                      {"anger_j(3.0, 0.5)", anger_j(3.0, 0.5), 0.0025637299945872440754, 1e-12},
                      {"anger_j(4.0, 2.0)", anger_j(4.0, 2.0), 0.033995719807568434146, 1e-12},
                      {"anger_j(10.5, 30.0)", anger_j(10.5, 30.0), -0.055641401791228458034, 1e-12},
                      {"anger_j(1.5, -4.0)", anger_j(1.5, -4.0), 0.47929793499179344047, 1e-12},
                      {"anger_j(2.0, 34.0)", anger_j(2.0, 34.0), 0.038243025202787677432, 1e-12},
                      {"anger_j(25.0, 10.0)", anger_j(25.0, 10.0), 7.2146349904696591552e-9, 1e-12},
                      {"anger_j(0.3, 100.0)", anger_j(0.3, 100.0), -0.014658421519298640092, 1e-11},
                      {"anger_j(5.5, 303.0)", anger_j(5.5, 303.0), -0.0062547792786081029484, 1e-11},
                      {"anger_j(80.5, 20.0)", anger_j(80.5, 20.0), 0.003167200150713485197, 1e-11},
                  });
                  check_table(t, "weber_e", {
                      {"weber_e(0.5, 1.0)", weber_e(0.5, 1.0), 0.099507542640043165373, 1e-12},
                      {"weber_e(2.3, 7.5)", weber_e(2.3, 7.5), 0.0090828890488104628153, 1e-12},
                      {"weber_e(-1.7, 3.0)", weber_e(-1.7, 3.0), 0.23779653438359476317, 1e-12},
                      {"weber_e(0.0, 20.0)", weber_e(0.0, 20.0), -0.094393698081323450897, 1e-12},
                      {"weber_e(3.0, 0.5)", weber_e(3.0, 0.5), 0.22244147278988322059, 1e-12},
                      {"weber_e(4.0, 2.0)", weber_e(4.0, 2.0), 0.11428770150302985621, 1e-12},
                      {"weber_e(10.5, 30.0)", weber_e(10.5, 30.0), -0.15269547725272919323, 1e-12},
                      {"weber_e(1.5, -4.0)", weber_e(1.5, -4.0), -0.1286030629042376576, 1e-12},
                      {"weber_e(2.0, 34.0)", weber_e(2.0, 34.0), 0.11272650123927373297, 1e-12},
                      {"weber_e(25.0, 10.0)", weber_e(25.0, 10.0), 0.030378388726214315138, 1e-12},
                      {"weber_e(0.3, 100.0)", weber_e(0.3, 100.0), 0.072848954846521515561, 1e-11},
                      {"weber_e(5.5, 303.0)", weber_e(5.5, 303.0), 0.044472560532851940113, 1e-11},
                      {"weber_e(80.5, 20.0)", weber_e(80.5, 20.0), 0.0052617961740790887112, 1e-11},
                  });
                  close(t, *anger_j(3.0, 7.0), *bessel_j(3.0, 7.0), 1e-12, "Anger at integer order");
                  close(t, *weber_e(0.0, 0.0), 0.0, 0.0, "E_0(0)");
                  close(t, *weber_e(0.0, 2.0), -*struve_h(0.0, 2.0), 1e-11, "E_0 = -H_0");
                  expect_error(t, anger_j(std::numeric_limits<double>::infinity(), 1.0), kDomain,
                               "nu inf");
                  expect_error(t, weber_e(1.0, std::numeric_limits<double>::quiet_NaN()), kDomain,
                               "x NaN");
                  expect_error(t, anger_j(1.0, 5000.0), kRefused, "Anger x large");
                  expect_error(t, anger_j(100.0, 1.0), kRefused, "tiny value by quadrature");
              })
        .test("whittaker",
              [](TestContext& t) {
                  check_table(t, "whittaker_m", {
                      {"whittaker_m(0.5, 0.25, 0.3)", whittaker_m(0.5, 0.25, 0.3), 0.36773870389230276805, 1e-12},
                      {"whittaker_m(1.0, 0.5, 2.0)", whittaker_m(1.0, 0.5, 2.0), 0.73575888234288464319, 1e-12},
                      {"whittaker_m(-2.0, 1.5, 10.0)", whittaker_m(-2.0, 1.5, 10.0), 14841.315910257660342, 1e-12},
                      {"whittaker_m(3.7, 0.2, 5.0)", whittaker_m(3.7, 0.2, 5.0), 0.42172217832794223478, 1e-12},
                      {"whittaker_m(0.0, 0.0, 1.0)", whittaker_m(0.0, 0.0, 1.0), 1.0634833707413235193, 1e-12},
                      {"whittaker_m(2.0, -0.3, 50.0)", whittaker_m(2.0, -0.3, 50.0), 22856174.272674777947, 1e-12},
                      {"whittaker_m(10.0, 1.0, 8.0)", whittaker_m(10.0, 1.0, 8.0), 0.072487923020145095429, 1e-12},
                      {"whittaker_m(-5.0, 2.0, 700.0)", whittaker_m(-5.0, 2.0, 700.0), 2.2215802784923765964e+164, 1e-12},
                  });
                  check_table(t, "whittaker_w", {
                      {"whittaker_w(0.5, 0.25, 0.3)", whittaker_w(0.5, 0.25, 0.3), 0.52688346360632689446, 1e-12},
                      {"whittaker_w(1.0, 0.5, 2.0)", whittaker_w(1.0, 0.5, 2.0), 0.73575888234288464319, 1e-12},
                      {"whittaker_w(-2.0, 1.5, 10.0)", whittaker_w(-2.0, 1.5, 10.0), 4.9037212833456126792e-5, 1e-12},
                      {"whittaker_w(0.0, 0.0, 1.0)", whittaker_w(0.0, 0.0, 1.0), 0.52154761081954045866, 1e-12},
                      {"whittaker_w(0.0, 1.0, 0.01)", whittaker_w(0.0, 1.0, 0.01), 11.282957478614238191, 1e-12},
                      {"whittaker_w(2.3, 0.7, 5.0)", whittaker_w(2.3, 0.7, 5.0), 1.5248325076518464442, 1e-12},
                      {"whittaker_w(3.0, 0.5, 4.5)", whittaker_w(3.0, 0.5, 4.5), -0.35572238289629213664, 1e-12},
                      {"whittaker_w(-7.0, 0.0, 40.0)", whittaker_w(-7.0, 0.0, 40.0), 3.8164288635430508865e-21, 1e-12},
                      {"whittaker_w(1.2, -2.0, 100.0)", whittaker_w(1.2, -2.0, 100.0), 5.0182031167696738552e-20, 1e-12},
                      {"whittaker_w(5.5, 0.3, 30.0)", whittaker_w(5.5, 0.3, 30.0), 15.013565464932221887, 1e-12},
                      {"whittaker_w(0.25, 0.0, 0.5)", whittaker_w(0.25, 0.0, 0.5), 0.61232082090935902389, 1e-12},
                  });
                  // M_{0,0}(z) and W_{kappa,mu} with W_{kappa, kappa-1/2} = e^{-z/2} z^kappa
                  close(t, *whittaker_w(2.0, 1.5, 3.0), std::exp(-1.5) * 9.0, 1e-13, "W closed");
                  close(t, *whittaker_w(1.0, -0.5, 3.0), *whittaker_w(1.0, 0.5, 3.0), 1e-15,
                        "W even in mu");
                  expect_error(t, whittaker_m(1.0, -0.5, 1.0), kDomain, "M pole 1+2mu = 0");
                  expect_error(t, whittaker_m(1.0, -2.0, 1.0), kDomain, "M pole 1+2mu = -3");
                  expect_error(t, whittaker_m(1.0, 1.0, 0.0), kDomain, "M z = 0");
                  expect_error(t, whittaker_w(1.0, 1.0, -1.0), kDomain, "W z < 0");
                  expect_error(t, whittaker_w(1.0, 1.0, 1e-12), kRefused, "W tiny z");
                  expect_error(t, whittaker_m(1.0, 1.0, 2000.0), kRefused, "M huge z");
              })
        .test("parabolic_cylinder_v_d",
              [](TestContext& t) {
                  check_table(t, "parabolic_cylinder_d", {
                      {"parabolic_cylinder_d(0.5, 0.0)", parabolic_cylinder_d(0.5, 0.0), 0.58136831701911858184, 1e-12},
                      {"parabolic_cylinder_d(0.5, 1.0)", parabolic_cylinder_d(0.5, 1.0), 0.84220324406983957449, 1e-12},
                      {"parabolic_cylinder_d(-1.5, 2.0)", parabolic_cylinder_d(-1.5, 2.0), 0.095952316280494325758, 1e-12},
                      {"parabolic_cylinder_d(2.0, 3.0)", parabolic_cylinder_d(2.0, 3.0), 0.84319379649491469427, 1e-12},
                      {"parabolic_cylinder_d(3.0, -2.5)", parabolic_cylinder_d(3.0, -2.5), -1.703092520602669808, 1e-12},
                      {"parabolic_cylinder_d(-0.5, 6.0)", parabolic_cylinder_d(-0.5, 6.0), 4.9885775352668095796e-5, 1e-12},
                      {"parabolic_cylinder_d(1.7, 10.0)", parabolic_cylinder_d(1.7, 10.0), 6.9190853109542547128e-10, 1e-12},
                      {"parabolic_cylinder_d(-3.2, 0.5)", parabolic_cylinder_d(-3.2, 0.5), 0.24204327456718985412, 1e-12},
                      {"parabolic_cylinder_d(0.3, -3.0)", parabolic_cylinder_d(0.3, -3.0), -1.6061900907201359018, 1e-12},
                      {"parabolic_cylinder_d(-2.5, -6.0)", parabolic_cylinder_d(-2.5, -6.0), 226911.13407061173808, 1e-12},
                      {"parabolic_cylinder_d(7.5, 2.0)", parabolic_cylinder_d(7.5, 2.0), 64.934875924789992935, 1e-12},
                      {"parabolic_cylinder_d(5.0, 12.0)", parabolic_cylinder_d(5.0, 12.0), 5.3750766449800282149e-11, 1e-12},
                      {"parabolic_cylinder_d(-4.0, 20.0)", parabolic_cylinder_d(-4.0, 20.0), 2.268402850616114402e-49, 1e-12},
                      {"parabolic_cylinder_d(2.5, 7.0)", parabolic_cylinder_d(2.5, 7.0), 5.9658346140768727315e-4, 1e-12},
                      {"parabolic_cylinder_d(12.3, 9.0)", parabolic_cylinder_d(12.3, 9.0), 320.48576479943661939, 1e-12},
                  });
                  check_table(t, "parabolic_cylinder_v", {
                      {"parabolic_cylinder_v(0.0, 0.0)", parabolic_cylinder_v(0.0, 0.0), 0.68621262755932615719, 1e-12},
                      {"parabolic_cylinder_v(0.0, 1.0)", parabolic_cylinder_v(0.0, 1.0), 1.032688898882799922, 1e-12},
                      {"parabolic_cylinder_v(0.5, 2.0)", parabolic_cylinder_v(0.5, 2.0), 2.1688751028384550932, 1e-12},
                      {"parabolic_cylinder_v(1.3, 0.5)", parabolic_cylinder_v(1.3, 0.5), 0.42672318364767137286, 1e-12},
                      {"parabolic_cylinder_v(-0.5, 3.0)", parabolic_cylinder_v(-0.5, 3.0), 2.9763196457120359666, 1e-12},
                      {"parabolic_cylinder_v(-1.5, 1.0)", parabolic_cylinder_v(-1.5, 1.0), -0.28196558495048789533, 1e-12},
                      {"parabolic_cylinder_v(-2.5, 4.0)", parabolic_cylinder_v(-2.5, 4.0), 1.2185543451876015847, 1e-12},
                      {"parabolic_cylinder_v(3.0, 6.0)", parabolic_cylinder_v(3.0, 6.0), 599764.35328485603227, 1e-12},
                      {"parabolic_cylinder_v(-4.2, 2.0)", parabolic_cylinder_v(-4.2, 2.0), -0.16205769621772769415, 1e-12},
                      {"parabolic_cylinder_v(2.0, 20.0)", parabolic_cylinder_v(2.0, 20.0), 1.9201731695185552601e+45, 1e-12},
                      {"parabolic_cylinder_v(0.7, -1.0)", parabolic_cylinder_v(0.7, -1.0), 0.8365135377188975361, 1e-12},
                      {"parabolic_cylinder_v(-3.7, 8.0)", parabolic_cylinder_v(-3.7, 8.0), 1379.5518000316398212, 1e-12},
                      {"parabolic_cylinder_v(0.2, 40.0)", parabolic_cylinder_v(0.2, 40.0), 1.3777417360139034426e+173, 1e-12},
                  });
                  // D_{nu+1} = x D_nu - nu D_{nu-1}
                  close(t, *parabolic_cylinder_d(2.4, 1.3),
                        1.3 * *parabolic_cylinder_d(1.4, 1.3) -
                            1.4 * *parabolic_cylinder_d(0.4, 1.3),
                        1e-11, "D recurrence");
                  close(t, *parabolic_cylinder_d(0.0, 3.0), std::exp(-2.25), 1e-14, "D_0");
                  expect_error(t, parabolic_cylinder_d(std::numeric_limits<double>::infinity(), 1.0),
                               kDomain, "D nu inf");
                  expect_error(t, parabolic_cylinder_d(0.5, 60.0), kRefused, "D large x");
                  expect_error(t, parabolic_cylinder_v(1.0, std::numeric_limits<double>::quiet_NaN()),
                               kDomain, "V x NaN");
                  expect_error(t, parabolic_cylinder_v(1.0, 60.0), kRefused, "V large x");
                  expect_error(t, parabolic_cylinder_v(2.0, -12.0), kRefused, "V cancelling side");
              })
        .test("lerch_phi",
              [](TestContext& t) {
                  check_table(t, "lerch_phi", {
                      {"lerch_phi(0.5, 2.0, 1.0)", lerch_phi(0.5, 2.0, 1.0), 1.1644810529300250118, 1e-12},
                      {"lerch_phi(-0.3, 1.5, 0.7)", lerch_phi(-0.3, 1.5, 0.7), 1.5892652374430768421, 1e-12},
                      {"lerch_phi(0.95, 2.5, 1.0)", lerch_phi(0.95, 2.5, 1.0), 1.2979236027235144372, 1e-12},
                      {"lerch_phi(0.99999, 1.5, 0.5)", lerch_phi(0.99999, 1.5, 0.5), 4.7653578129653107771, 1e-12},
                      {"lerch_phi(-0.75, 0.5, 2.0)", lerch_phi(-0.75, 0.5, 2.0), 0.44305869071396770659, 1e-12},
                      {"lerch_phi(-1.0, 1.0, 1.0)", lerch_phi(-1.0, 1.0, 1.0), 0.69314718055994530942, 1e-12},
                      {"lerch_phi(-1.0, 2.0, 0.25)", lerch_phi(-1.0, 2.0, 0.25), 15.496737567986906497, 1e-12},
                      {"lerch_phi(1.0, 2.0, 0.3)", lerch_phi(1.0, 2.0, 0.3), 12.245364546107731301, 1e-12},
                      {"lerch_phi(1.0, 3.5, 4.0)", lerch_phi(1.0, 3.5, 4.0), 0.016962176365418733118, 1e-12},
                      {"lerch_phi(1.0, 30.0, 0.5)", lerch_phi(1.0, 30.0, 0.5), 1.0737418240000052151e+9, 1e-12},
                      {"lerch_phi(0.8, -2.0, 1.0)", lerch_phi(0.8, -2.0, 1.0), 225.00000000000015543, 1e-12},
                      {"lerch_phi(0.95, 4.0, 0.1)", lerch_phi(0.95, 4.0, 0.1), 10000.709818305205637, 1e-12},
                      {"lerch_phi(-0.999, 3.0, 1.5)", lerch_phi(-0.999, 3.0, 1.5), 0.24846734668324476504, 1e-12},
                      {"lerch_phi(0.999, 2.0, 3.0)", lerch_phi(0.999, 2.0, 3.0), 0.3896902573671373068, 1e-12},
                      {"lerch_phi(0.2, -1.5, 2.0)", lerch_phi(0.2, -1.5, 2.0), 4.3084407932861217021, 1e-12},
                      {"lerch_phi(0.95, 20.0, 2.0)", lerch_phi(0.95, 20.0, 2.0), 9.5394760378774887008e-7, 1e-12},
                      {"lerch_phi(0.3, 0.0, 1.0)", lerch_phi(0.3, 0.0, 1.0), 1.4285714285714285488, 1e-12},
                  });
                  // Phi(z, s, a) = a^-s + z Phi(z, s, a+1)
                  for (double z : {-0.8, 0.4, 0.97}) {
                      close(t, *lerch_phi(z, 1.7, 0.6),
                            std::pow(0.6, -1.7) + z * *lerch_phi(z, 1.7, 1.6), 1e-12, "Lerch shift");
                  }
                  expect_error(t, lerch_phi(1.5, 2.0, 1.0), kDomain, "|z| > 1");
                  expect_error(t, lerch_phi(1.0, 1.0, 1.0), kDomain, "z = 1, s = 1");
                  expect_error(t, lerch_phi(-1.0, 0.0, 1.0), kDomain, "z = -1, s = 0");
                  expect_error(t, lerch_phi(0.5, 1.0, 0.0), kDomain, "a = 0");
                  expect_error(t, lerch_phi(0.5, 200.0, 1.0), kRefused, "s huge");
                  expect_error(t, lerch_phi(0.99999999, -2.0, 1.0), MathError::not_converged,
                               "budget exhausted");
              })
        .test("hypergeom_pfq",
              [](TestContext& t) {
                  check_table(t, "hypergeom_pfq", {
                      {"pFq(; ; 2.5)", hypergeom_pfq(std::array<double, 0>{}, std::array<double, 0>{}, 2.5), 12.182493960703473438, 1e-12},
                      {"pFq(; 1.5; -20.0)", hypergeom_pfq(std::array<double, 0>{}, std::array<double, 1>{1.5}, -20.0), 0.051678659315078221337, 1e-12},
                      {"pFq(1; 2; 30.0)", hypergeom_pfq(std::array<double, 1>{1.0}, std::array<double, 1>{2.0}, 30.0), 356215819384.1154049, 1e-12},
                      {"pFq(0.5; 1.5; -25.0)", hypergeom_pfq(std::array<double, 1>{0.5}, std::array<double, 1>{1.5}, -25.0), 0.17724538509027909508, 1e-12},
                      {"pFq(1,2; 3.5; 0.5)", hypergeom_pfq(std::array<double, 2>{1.0, 2.0}, std::array<double, 1>{3.5}, 0.5), 1.4380550980765507115, 1e-12},
                      {"pFq(1,2; 3.5; 0.99)", hypergeom_pfq(std::array<double, 2>{1.0, 2.0}, std::array<double, 1>{3.5}, 0.99), 3.995991993897478346, 1e-12},
                      {"pFq(1,2; 3.5; -0.99)", hypergeom_pfq(std::array<double, 2>{1.0, 2.0}, std::array<double, 1>{3.5}, -0.99), 0.65379085717606605435, 1e-12},
                      {"pFq(1,1,1; 2,2; 1.0)", hypergeom_pfq(std::array<double, 3>{1.0, 1.0, 1.0}, std::array<double, 2>{2.0, 2.0}, 1.0), 1.6449340668482264365, 1e-12},
                      {"pFq(0.5,0.5; 1.5; 1.0)", hypergeom_pfq(std::array<double, 2>{0.5, 0.5}, std::array<double, 1>{1.5}, 1.0), 1.5707963267948966192, 1e-12},
                      {"pFq(1,2; 3.5; -1.0)", hypergeom_pfq(std::array<double, 2>{1.0, 2.0}, std::array<double, 1>{3.5}, -1.0), 0.65162139789654229909, 1e-12},
                      {"pFq(1,1; 2; -1.0)", hypergeom_pfq(std::array<double, 2>{1.0, 1.0}, std::array<double, 1>{2.0}, -1.0), 0.69314718055994530942, 1e-12},
                      {"pFq(0.5,1,1.5; 2,2.5; -1.0)", hypergeom_pfq(std::array<double, 3>{0.5, 1.0, 1.5}, std::array<double, 2>{2.0, 2.5}, -1.0), 0.8867614481779142221, 1e-12},
                      {"pFq(-5,2; 3; 7.0)", hypergeom_pfq(std::array<double, 2>{-5.0, 2.0}, std::array<double, 1>{3.0}, 7.0), -1949.6666666666666667, 1e-12},
                      {"pFq(-3,1; -4; 2.0)", hypergeom_pfq(std::array<double, 2>{-3.0, 1.0}, std::array<double, 1>{-4.0}, 2.0), 6.5, 1e-12},
                      {"pFq(1.5,2.5; 3,4,5; 10.0)", hypergeom_pfq(std::array<double, 2>{1.5, 2.5}, std::array<double, 3>{3.0, 4.0, 5.0}, 10.0), 1.9219940237919523395, 1e-12},
                      {"pFq(2,3; 0.5,1.5,2.5,3.5; -50.0)", hypergeom_pfq(std::array<double, 2>{2.0, 3.0}, std::array<double, 4>{0.5, 1.5, 2.5, 3.5}, -50.0), 0.18982206931240815525, 1e-12},
                  });
                  const std::array<double, 2> a{1.0, 2.0};
                  const std::array<double, 1> b{3.5};
                  close(t, *hypergeom_pfq(a, b, 0.4), *hypergeom_2f1(1.0, 2.0, 3.5, 0.4), 1e-13,
                        "2F1 agreement");
                  close(t, *hypergeom_pfq(a, b, 0.0), 1.0, 0.0, "x = 0");
                  expect_error(t, hypergeom_pfq(a, b, 1.5), kDomain, "outside the disc");
                  const std::array<double, 2> heavy{2.0, 2.0};
                  expect_error(t, hypergeom_pfq(heavy, b, 1.0), kDomain, "x = 1 divergent");
                  const std::array<double, 2> heavier{3.0, 2.0};
                  expect_error(t, hypergeom_pfq(heavier, b, -1.0), kDomain, "x = -1 divergent");
                  const std::array<double, 3> three{1.0, 1.0, 1.0};
                  expect_error(t, hypergeom_pfq(three, b, 0.5), kDomain, "p > q + 1");
                  const std::array<double, 1> pole{-2.0};
                  expect_error(t, hypergeom_pfq(a, pole, 0.5), kDomain, "pole in b");
                  const std::array<double, 1> late{-5.0};
                  expect_error(t, hypergeom_pfq(late, pole, 0.5), kDomain, "pole before termination");
                  const std::array<double, 0> none{};
                  expect_error(t, hypergeom_pfq(none, none, -200.0), kRefused, "exp(-200) cancels");
                  expect_error(t, hypergeom_pfq(none, none, 800.0), kOverflow, "exp(800)");
                  const std::array<double, 2> slow{1.0, 1.0};
                  const std::array<double, 1> two{2.0};
                  expect_error(t, hypergeom_pfq(slow, two, 0.99999999), MathError::not_converged,
                               "near the circle");
              })
        .test("fermi_dirac_bose_einstein",
              [](TestContext& t) {
                  check_table(t, "fermi_dirac", {
                      {"fermi_dirac(0.5, -10.0)", fermi_dirac(0.5, -10.0), 4.5399201052641327548e-5, 1e-12},
                      {"fermi_dirac(0.5, -0.5)", fermi_dirac(0.5, -0.5), 0.50753710355463783614, 1e-12},
                      {"fermi_dirac(0.5, 0.0)", fermi_dirac(0.5, 0.0), 0.76514702462540794537, 1e-12},
                      {"fermi_dirac(0.5, 1.0)", fermi_dirac(0.5, 1.0), 1.5756407761513002308, 1e-12},
                      {"fermi_dirac(1.5, 10.0)", fermi_dirac(1.5, 10.0), 101.0051008433260002, 1e-12},
                      {"fermi_dirac(-0.5, 5.0)", fermi_dirac(-0.5, 5.0), 2.4729876224829440227, 1e-12},
                      {"fermi_dirac(-0.5, 39.0)", fermi_dirac(-0.5, 39.0), 7.044814944813160774, 1e-12},
                      {"fermi_dirac(-0.5, 41.0)", fermi_dirac(-0.5, 41.0), 7.2233798743481898718, 1e-12},
                      {"fermi_dirac(2.0, 50.0)", fermi_dirac(2.0, 50.0), 20915.580036675744655, 1e-12},
                      {"fermi_dirac(0.5, 200.0)", fermi_dirac(0.5, 200.0), 2127.7577869328637439, 1e-12},
                      {"fermi_dirac(3.5, 1000.0)", fermi_dirac(3.5, 1000.0), 6.041635010117532096e+11, 1e-12},
                      {"fermi_dirac(-0.9, 2.0)", fermi_dirac(-0.9, 2.0), 0.98904165966078023496, 1e-12},
                      {"fermi_dirac(20.0, 3.0)", fermi_dirac(20.0, 3.0), 20.085345296028242734, 1e-12},
                      {"fermi_dirac(0.0, 7.0)", fermi_dirac(0.0, 7.0), 7.0009114664537742447, 1e-12},
                      {"fermi_dirac(30.0, 60.0)", fermi_dirac(30.0, 60.0), 2.519817173604089752e+21, 1e-12},
                  });
                  check_table(t, "bose_einstein", {
                      {"bose_einstein(0.5, -20.0)", bose_einstein(0.5, -20.0), 2.0611536239405778811e-9, 1e-12},
                      {"bose_einstein(0.5, -1.0)", bose_einstein(0.5, -1.0), 0.4284407345998380098, 1e-12},
                      {"bose_einstein(0.5, -0.05)", bose_einstein(0.5, -0.05), 1.8924682899715682004, 1e-12},
                      {"bose_einstein(1.5, -1e-06)", bose_einstein(1.5, -1e-06), 1.3414846472381101183, 1e-12},
                      {"bose_einstein(-0.5, -0.01)", bose_einstein(-0.5, -0.01), 16.266261586817617194, 1e-12},
                      {"bose_einstein(-0.5, -2.0)", bose_einstein(-0.5, -2.0), 0.14990840697761236178, 1e-12},
                      {"bose_einstein(2.0, 0.0)", bose_einstein(2.0, 0.0), 1.2020569031595942854, 1e-12},
                      {"bose_einstein(0.5, 0.0)", bose_einstein(0.5, 0.0), 2.6123753486854883433, 1e-12},
                      {"bose_einstein(25.0, -0.05)", bose_einstein(25.0, -0.05), 0.95122943798418102182, 1e-12},
                      {"bose_einstein(0.0, -1e-10)", bose_einstein(0.0, -1e-10), 23.025850929990456804, 1e-12},
                  });
                  close(t, *fermi_dirac(0.0, 2.5), std::log1p(std::exp(2.5)), 1e-13, "F_0");
                  close(t, *bose_einstein(0.0, -0.7), -std::log(-std::expm1(-0.7)), 1e-13, "G_0");
                  expect_error(t, fermi_dirac(-1.0, 0.0), kDomain, "F j = -1");
                  expect_error(t, fermi_dirac(0.5, std::numeric_limits<double>::infinity()), kDomain,
                               "F x inf");
                  expect_error(t, fermi_dirac(-0.999, 1.0), kRefused, "F j near -1");
                  expect_error(t, fermi_dirac(0.5, -800.0), kRefused, "F underflow");
                  expect_error(t, bose_einstein(0.5, 0.1), kDomain, "G x > 0");
                  expect_error(t, bose_einstein(-1.0, -1.0), kDomain, "G j = -1");
                  expect_error(t, bose_einstein(0.0, 0.0), kDomain, "G at 0 with j = 0");
                  expect_error(t, bose_einstein(1e-6, 0.0), kRefused, "G next to the zeta pole");
              })
        .test("einstein_sievert_abramowitz",
              [](TestContext& t) {
                  check_table(t, "einstein", {
                      {"einstein(1, 1e-08)", einstein(1, 1e-08), 0.99999999999999999167, 1e-12},
                      {"einstein(2, 1e-08)", einstein(2, 1e-08), 0.99999999500000000833, 1e-12},
                      {"einstein(3, 1e-08)", einstein(3, 1e-08), -18.420680748952365447, 1e-12},
                      {"einstein(4, 1e-08)", einstein(4, 1e-08), 19.420680743952365455, 1e-12},
                      {"einstein(1, 0.1)", einstein(1, 0.1), 0.99916708316804726948, 1e-12},
                      {"einstein(2, 0.1)", einstein(2, 0.1), 0.95083319447750495972, 1e-12},
                      {"einstein(3, 0.1)", einstein(3, 0.1), -2.3521684610440907561, 1e-12},
                      {"einstein(4, 0.1)", einstein(4, 0.1), 3.3030016555215957159, 1e-12},
                      {"einstein(1, 0.69)", einstein(1, 0.69), 0.9612519125709719605, 1e-12},
                      {"einstein(2, 0.69)", einstein(2, 0.69), 0.69436370562521183194, 1e-12},
                      {"einstein(3, 0.69)", einstein(3, 0.69), -0.69630429714405670574, 1e-12},
                      {"einstein(4, 0.69)", einstein(4, 0.69), 1.3906680027692685377, 1e-12},
                      {"einstein(1, 1.0)", einstein(1, 1.0), 0.92067359420779231895, 1e-12},
                      {"einstein(2, 1.0)", einstein(2, 1.0), 0.58197670686932642439, 1e-12},
                      {"einstein(3, 1.0)", einstein(3, 1.0), -0.45867514538708189102, 1e-12},
                      {"einstein(4, 1.0)", einstein(4, 1.0), 1.0406518522564083154, 1e-12},
                      {"einstein(1, 5.0)", einstein(1, 5.0), 0.17074182200480141406, 1e-12},
                      {"einstein(2, 5.0)", einstein(2, 5.0), 0.03391827453152115548, 1e-12},
                      {"einstein(3, 5.0)", einstein(3, 5.0), -0.0067607494494885578259, 1e-12},
                      {"einstein(4, 5.0)", einstein(4, 5.0), 0.040679023981009713306, 1e-12},
                      {"einstein(1, 50.0)", einstein(1, 50.0), 4.8218746199097944575e-19, 1e-12},
                      {"einstein(2, 50.0)", einstein(2, 50.0), 9.6437492398195889151e-21, 1e-12},
                      {"einstein(3, 50.0)", einstein(3, 50.0), -1.928749847963917783e-22, 1e-12},
                      {"einstein(4, 50.0)", einstein(4, 50.0), 9.8366242246159806934e-21, 1e-12},
                      {"einstein(1, 500.0)", einstein(1, 500.0), 1.7811441016853213829e-212, 1e-12},
                      {"einstein(2, 500.0)", einstein(2, 500.0), 3.5622882033706427658e-215, 1e-12},
                      {"einstein(3, 500.0)", einstein(3, 500.0), 0.0, 1e-12},
                      {"einstein(4, 500.0)", einstein(4, 500.0), 3.5694127797773840513e-215, 1e-12},
                  });
                  check_table(t, "sievert", {
                      {"sievert(0.5, 1.0)", sievert(0.5, 1.0), 0.17608395540249799702, 1e-12},
                      {"sievert(1.0, 0.1)", sievert(1.0, 0.1), 0.88483694239717465181, 1e-12},
                      {"sievert(1.5, 5.0)", sievert(1.5, 5.0), 0.0034089360665305699256, 1e-12},
                      {"sievert(1.5707963267948966, 1.0)", sievert(1.5707963267948966, 1.0), 0.32828647817111835301, 1e-12},
                      {"sievert(1.5707963267948966, 1e-06)", sievert(1.5707963267948966, 1e-06), 1.5707813953528229953, 1e-12},
                      {"sievert(1.5707, 0.001)", sievert(1.5707, 0.001), 1.5627726390597942558, 1e-12},
                      {"sievert(0.3, 100.0)", sievert(0.3, 100.0), 4.6240325733847442948e-45, 1e-12},
                      {"sievert(1.2, 600.0)", sievert(1.2, 600.0), 1.3547019544845348611e-262, 1e-12},
                      {"sievert(1.55, 30.0)", sievert(1.55, 30.0), 2.0988417482836910507e-14, 1e-12},
                  });
                  check_table(t, "abramowitz_f", {
                      {"abramowitz_f(0, 0.0)", abramowitz_f(0, 0.0), 0.88622692545275801365, 1e-12},
                      {"abramowitz_f(3, 0.0)", abramowitz_f(3, 0.0), 0.5, 1e-12},
                      {"abramowitz_f(0, 1e-06)", abramowitz_f(0, 1e-06), 0.8862129757648111773, 1e-12},
                      {"abramowitz_f(0, 0.5)", abramowitz_f(0, 0.5), 0.29871735283675888392, 1e-12},
                      {"abramowitz_f(1, 1.0)", abramowitz_f(1, 1.0), 0.14656338138597777543, 1e-12},
                      {"abramowitz_f(2, 5.0)", abramowitz_f(2, 5.0), 0.0094058737143575370625, 1e-12},
                      {"abramowitz_f(5, 0.1)", abramowitz_f(5, 0.1), 0.93596114326063508541, 1e-12},
                      {"abramowitz_f(10, 30.0)", abramowitz_f(10, 30.0), 3.8616698204910270457e-4, 1e-12},
                      {"abramowitz_f(1, 1000.0)", abramowitz_f(1, 1000.0), 6.82514703163206946e-82, 1e-12},
                      {"abramowitz_f(50, 2.0)", abramowitz_f(50, 2.0), 1.0333400344404892268e+24, 1e-12},
                      {"abramowitz_f(300, 1.0)", abramowitz_f(300, 1.0), 2.1476758934955732761e+261, 1e-12},
                      {"abramowitz_f(0, 5000.0)", abramowitz_f(0, 5000.0), 1.0393606789605006618e-240, 1e-12},
                  });
                  close(t, *einstein(4, 2.0), *einstein(2, 2.0) - *einstein(3, 2.0), 1e-15, "E4");
                  // 2 f_3 = 2 f_1 + x f_0 (A&S 27.5.3 with n = 3)
                  close(t, 2.0 * *abramowitz_f(3, 1.5),
                        2.0 * *abramowitz_f(1, 1.5) + 1.5 * *abramowitz_f(0, 1.5), 1e-12,
                        "Abramowitz recurrence");
                  close(t, *sievert(0.7, 0.0), 0.7, 0.0, "x = 0");
                  close(t, *sievert(0.0, 3.0), 0.0, 0.0, "theta = 0");
                  expect_error(t, einstein(0, 1.0), kDomain, "index 0");
                  expect_error(t, einstein(5, 1.0), kDomain, "index 5");
                  expect_error(t, einstein(1, 0.0), kDomain, "x = 0");
                  expect_error(t, einstein(2, 800.0), kRefused, "underflow");
                  expect_error(t, sievert(-0.1, 1.0), kDomain, "theta < 0");
                  expect_error(t, sievert(1.6, 1.0), kDomain, "theta > pi/2");
                  expect_error(t, sievert(1.0, -1.0), kDomain, "x < 0");
                  expect_error(t, sievert(1.0, 800.0), kRefused, "underflow");
                  expect_error(t, abramowitz_f(-1, 1.0), kDomain, "m < 0");
                  expect_error(t, abramowitz_f(0, -1.0), kDomain, "x < 0");
                  expect_error(t, abramowitz_f(500, 1.0), kRefused, "m too large");
              })
        .test("jacobi_elliptic_ratio",
              [](TestContext& t) {
                  check_table(t, "jacobi", {
                      {"ns(0.7,0.3)", jacobi_elliptic_ratio(JacobiRatio::ns, 0.7, 0.3), 1.5815158092501310657, 1e-12},
                      {"ns(-1.3,0.8)", jacobi_elliptic_ratio(JacobiRatio::ns, -1.3, 0.8), -1.1274355644868762474, 1e-12},
                      {"nc(0.7,0.3)", jacobi_elliptic_ratio(JacobiRatio::nc, 0.7, 0.3), 1.2907893695094951454, 1e-12},
                      {"nc(-1.3,0.8)", jacobi_elliptic_ratio(JacobiRatio::nc, -1.3, 0.8), 2.1653006151469267099, 1e-12},
                      {"nd(0.7,0.3)", jacobi_elliptic_ratio(JacobiRatio::nd, 0.7, 0.3), 1.0659689377713189359, 1e-12},
                      {"nd(-1.3,0.8)", jacobi_elliptic_ratio(JacobiRatio::nd, -1.3, 0.8), 1.6425936140169690848, 1e-12},
                      {"sc(0.7,0.3)", jacobi_elliptic_ratio(JacobiRatio::sc, 0.7, 0.3), 0.81617228355214317202, 1e-12},
                      {"sc(-1.3,0.8)", jacobi_elliptic_ratio(JacobiRatio::sc, -1.3, 0.8), -1.9205537623184775651, 1e-12},
                      {"sd(0.7,0.3)", jacobi_elliptic_ratio(JacobiRatio::sd, 0.7, 0.3), 0.67401725075182367823, 1e-12},
                      {"sd(-1.3,0.8)", jacobi_elliptic_ratio(JacobiRatio::sd, -1.3, 0.8), -1.4569290394565067502, 1e-12},
                      {"cd(0.7,0.3)", jacobi_elliptic_ratio(JacobiRatio::cd, 0.7, 0.3), 0.82582717440289361384, 1e-12},
                      {"cd(-1.3,0.8)", jacobi_elliptic_ratio(JacobiRatio::cd, -1.3, 0.8), 0.75859841470811696765, 1e-12},
                      {"cs(0.7,0.3)", jacobi_elliptic_ratio(JacobiRatio::cs, 0.7, 0.3), 1.2252315107391324966, 1e-12},
                      {"cs(-1.3,0.8)", jacobi_elliptic_ratio(JacobiRatio::cs, -1.3, 0.8), -0.52068315900347813086, 1e-12},
                      {"ds(0.7,0.3)", jacobi_elliptic_ratio(JacobiRatio::ds, 0.7, 0.3), 1.4836415520293629743, 1e-12},
                      {"ds(-1.3,0.8)", jacobi_elliptic_ratio(JacobiRatio::ds, -1.3, 0.8), -0.68637522687655419555, 1e-12},
                      {"dc(0.7,0.3)", jacobi_elliptic_ratio(JacobiRatio::dc, 0.7, 0.3), 1.2109071134926510144, 1e-12},
                      {"dc(-1.3,0.8)", jacobi_elliptic_ratio(JacobiRatio::dc, -1.3, 0.8), 1.3182205243399647809, 1e-12},
                      {"ns(2.5,0.99)", jacobi_elliptic_ratio(JacobiRatio::ns, 2.5, 0.99), 1.0113127380296510512, 1e-12},
                      {"nd(2.5,0.99)", jacobi_elliptic_ratio(JacobiRatio::nd, 2.5, 0.99), 5.5880067783291335394, 1e-12},
                      {"dc(2.5,0.99)", jacobi_elliptic_ratio(JacobiRatio::dc, 2.5, 0.99), 1.1997890280537362869, 1e-12},
                      {"sc(2.5,0.99)", jacobi_elliptic_ratio(JacobiRatio::sc, 2.5, 0.99), 6.6294321916596206225, 1e-12},
                      {"ns(5.0,0.999999)", jacobi_elliptic_ratio(JacobiRatio::ns, 5.0, 0.999999), 1.000090554358342263, 1e-12},
                      {"nd(5.0,0.999999)", jacobi_elliptic_ratio(JacobiRatio::nd, 5.0, 0.999999), 74.107844388531162949, 1e-12},
                      {"dc(5.0,0.999999)", jacobi_elliptic_ratio(JacobiRatio::dc, 5.0, 0.999999), 1.00275684759723462, 1e-12},
                      {"sc(5.0,0.999999)", jacobi_elliptic_ratio(JacobiRatio::sc, 5.0, 0.999999), 74.30541974166386331, 1e-12},
                      {"ns(10.0,0.5)", jacobi_elliptic_ratio(JacobiRatio::ns, 10.0, 0.5), 1.1643985073209732398, 1e-12},
                      {"nd(10.0,0.5)", jacobi_elliptic_ratio(JacobiRatio::nd, 10.0, 0.5), 1.2586629220507751578, 1e-12},
                      {"dc(10.0,0.5)", jacobi_elliptic_ratio(JacobiRatio::dc, 10.0, 0.5), -1.5508673511707319557, 1e-12},
                      {"sc(10.0,0.5)", jacobi_elliptic_ratio(JacobiRatio::sc, 10.0, 0.5), -1.6764185282484338091, 1e-12},
                      {"ns(1.0,1e-10)", jacobi_elliptic_ratio(JacobiRatio::ns, 1.0, 1e-10), 1.1883951057885246063, 1e-12},
                      {"nd(1.0,1e-10)", jacobi_elliptic_ratio(JacobiRatio::nd, 1.0, 1e-10), 1.0000000000354036709, 1e-12},
                      {"dc(1.0,1e-10)", jacobi_elliptic_ratio(JacobiRatio::dc, 1.0, 1e-10), 1.8508157175761009152, 1e-12},
                      {"sc(1.0,1e-10)", jacobi_elliptic_ratio(JacobiRatio::sc, 1.0, 1e-10), 1.5574077246081994531, 1e-12},
                      {"ns(0.001,0.6)", jacobi_elliptic_ratio(JacobiRatio::ns, 0.001, 0.6), 1000.0002666666564236, 1e-12},
                      {"nd(0.001,0.6)", jacobi_elliptic_ratio(JacobiRatio::nd, 0.001, 0.6), 1.000000299999975, 1e-12},
                      {"dc(0.001,0.6)", jacobi_elliptic_ratio(JacobiRatio::dc, 0.001, 0.6), 1.0000002000000733334, 1e-12},
                      {"sc(0.001,0.6)", jacobi_elliptic_ratio(JacobiRatio::sc, 0.001, 0.6), 0.0010000002333333896875, 1e-12},
                      {"ns(3.0,0.9999999999)", jacobi_elliptic_ratio(JacobiRatio::ns, 3.0, 0.9999999999), 1.0049698232893122495, 1e-12},
                      {"nd(3.0,0.9999999999)", jacobi_elliptic_ratio(JacobiRatio::nd, 3.0, 0.9999999999), 10.067661969767208367, 1e-12},
                      {"dc(3.0,0.9999999999)", jacobi_elliptic_ratio(JacobiRatio::dc, 3.0, 0.9999999999), 1.0000000050178913303, 1e-12},
                      {"sc(3.0,0.9999999999)", jacobi_elliptic_ratio(JacobiRatio::sc, 3.0, 0.9999999999), 10.017874952039577953, 1e-12},
                      {"ns(20.0,0.999999999999)", jacobi_elliptic_ratio(JacobiRatio::ns, 20.0, 0.999999999999), 1.0000000018386160524, 1e-12},
                      {"nd(20.0,0.999999999999)", jacobi_elliptic_ratio(JacobiRatio::nd, 20.0, 0.999999999999), 16488.472966141019123, 1e-12},
                      {"dc(20.0,0.999999999999)", jacobi_elliptic_ratio(JacobiRatio::dc, 20.0, 0.999999999999), -1.0001359595852522301, 1e-12},
                      {"sc(20.0,0.999999999999)", jacobi_elliptic_ratio(JacobiRatio::sc, 20.0, 0.999999999999), -16490.714701766845498, 1e-12},
                      {"sc(2.0,0.0)", jacobi_elliptic_ratio(JacobiRatio::sc, 2.0, 0.0), -2.1850398632615189916, 1e-12},
                      {"nc(2.0,1.0)", jacobi_elliptic_ratio(JacobiRatio::nc, 2.0, 1.0), 3.7621956910836314596, 1e-12},
                      {"cs(0.5,1.0)", jacobi_elliptic_ratio(JacobiRatio::cs, 0.5, 1.0), 1.9190347513349437195, 1e-12},
                      {"dc(3.0,0.0)", jacobi_elliptic_ratio(JacobiRatio::dc, 3.0, 0.0), -1.0101086659079937513, 1e-12},
                  });
                  const double sc = *jacobi_elliptic_ratio(JacobiRatio::sc, 0.9, 0.4);
                  const double nc = *jacobi_elliptic_ratio(JacobiRatio::nc, 0.9, 0.4);
                  close(t, nc * nc - sc * sc, 1.0, 1e-13, "nc^2 - sc^2 = 1");
                  expect_error(t, jacobi_elliptic_ratio(JacobiRatio::ns, 0.0, 0.5), kDomain,
                               "ns pole");
                  expect_error(t, jacobi_elliptic_ratio(JacobiRatio::cs, 0.0, 0.0), kDomain,
                               "cs pole");
                  expect_error(t, jacobi_elliptic_ratio(JacobiRatio::nc, 1.0, 1.5), kDomain,
                               "m > 1");
                  expect_error(t, jacobi_elliptic_ratio(JacobiRatio::nc, 1.0, -0.1), kDomain,
                               "m < 0");
                  const double quarter = *elliptic_k(0.5);
                  expect_error(t, jacobi_elliptic_ratio(JacobiRatio::nc, quarter, 0.5), kRefused,
                               "nc next to its pole at K");
              })
        .test("quantiles",
              [](TestContext& t) {
                  check_table(t, "gammainc_p_inverse", {
                      {"gammainc_p_inverse(0.5, 0.3)", gammainc_p_inverse(0.5, 0.3), 0.074235930916272719042, 1e-12},
                      {"gammainc_p_inverse(1.0, 0.5)", gammainc_p_inverse(1.0, 0.5), 0.69314718055994530942, 1e-12},
                      {"gammainc_p_inverse(2.5, 1e-10)", gammainc_p_inverse(2.5, 1e-10), 1.6167785731248467303e-4, 1e-12},
                      {"gammainc_p_inverse(2.5, 0.999)", gammainc_p_inverse(2.5, 0.999), 10.257502826216438192, 1e-12},
                      {"gammainc_p_inverse(10.0, 0.05)", gammainc_p_inverse(10.0, 0.05), 5.4254056970912926375, 1e-12},
                      {"gammainc_p_inverse(100.0, 0.5)", gammainc_p_inverse(100.0, 0.5), 99.666864919315488744, 1e-12},
                      {"gammainc_p_inverse(1000.0, 0.975)", gammainc_p_inverse(1000.0, 0.975), 1062.9211512248877479, 1e-12},
                      {"gammainc_p_inverse(0.01, 0.5)", gammainc_p_inverse(0.01, 0.5), 4.4655350189103551214e-31, 1e-12},
                      {"gammainc_p_inverse(0.1, 0.99999)", gammainc_p_inverse(0.1, 0.99999), 7.3594818139831044355, 1e-12},
                      {"gammainc_p_inverse(5.0, 1e-100)", gammainc_p_inverse(5.0, 1e-100), 2.6051710846973519028e-20, 1e-12},
                      {"gammainc_p_inverse(30.0, 0.9999999999)", gammainc_p_inverse(30.0, 0.9999999999), 78.889527406845566237, 1e-12},
                      {"gammainc_p_inverse(100000.0, 0.3)", gammainc_p_inverse(100000.0, 0.3), 99833.928639285127865, 1e-12},
                      {"gammainc_p_inverse(0.3, 1e-05)", gammainc_p_inverse(0.3, 1e-05), 1.5022224816458281184e-17, 1e-12},
                  });
                  check_table(t, "betainc_inverse", {
                      {"betainc_inverse(0.5, 0.5, 0.3)", betainc_inverse(0.5, 0.5, 0.3), 0.20610737385376342131, 1e-12},
                      {"betainc_inverse(2.0, 3.0, 0.5)", betainc_inverse(2.0, 3.0, 0.5), 0.38572756813238954828, 1e-12},
                      {"betainc_inverse(2.0, 3.0, 1e-12)", betainc_inverse(2.0, 3.0, 1e-12), 4.082484015750327146e-7, 1e-12},
                      {"betainc_inverse(2.0, 3.0, 0.999999)", betainc_inverse(2.0, 3.0, 0.999999), 0.99369042632979450599, 1e-12},
                      {"betainc_inverse(10.0, 20.0, 0.05)", betainc_inverse(10.0, 20.0, 0.05), 0.20049569764949940154, 1e-12},
                      {"betainc_inverse(0.5, 50.0, 0.9)", betainc_inverse(0.5, 50.0, 0.9), 0.026824398355519031345, 1e-12},
                      {"betainc_inverse(50.0, 0.5, 0.1)", betainc_inverse(50.0, 0.5, 0.1), 0.97317560164448097298, 1e-12},
                      {"betainc_inverse(200.0, 300.0, 0.975)", betainc_inverse(200.0, 300.0, 0.975), 0.44325729803373690429, 1e-12},
                      {"betainc_inverse(0.1, 0.2, 0.5)", betainc_inverse(0.1, 0.2, 0.5), 0.041652495555596219193, 1e-12},
                      {"betainc_inverse(1.0, 1.0, 0.25)", betainc_inverse(1.0, 1.0, 0.25), 0.25, 1e-12},
                      {"betainc_inverse(5000.0, 7000.0, 0.01)", betainc_inverse(5000.0, 7000.0, 0.01), 0.40621829589708622224, 1e-12},
                      {"betainc_inverse(3.0, 500.0, 0.999)", betainc_inverse(3.0, 500.0, 0.999), 0.022163726008857864709, 1e-12},
                  });
                  check_table(t, "chi2_quantile", {
                      {"chi2_quantile(1.0, 0.95)", chi2_quantile(1.0, 0.95), 3.8414588206941244691, 1e-12},
                      {"chi2_quantile(2.0, 0.05)", chi2_quantile(2.0, 0.05), 0.1025865887751010727, 1e-12},
                      {"chi2_quantile(10.0, 0.5)", chi2_quantile(10.0, 0.5), 9.3418177655919674406, 1e-12},
                      {"chi2_quantile(0.5, 0.001)", chi2_quantile(0.5, 0.001), 1.3499395786230750714e-12, 1e-12},
                      {"chi2_quantile(100.0, 0.999)", chi2_quantile(100.0, 0.999), 149.44925277903870637, 1e-12},
                      {"chi2_quantile(4.0, 1e-08)", chi2_quantile(4.0, 1e-08), 2.8285604667225767624e-4, 1e-12},
                  });
                  check_table(t, "student_t_quantile", {
                      {"student_t_quantile(1.0, 0.975)", student_t_quantile(1.0, 0.975), 12.706204736174693314, 1e-12},
                      {"student_t_quantile(5.0, 0.975)", student_t_quantile(5.0, 0.975), 2.5705818356363147828, 1e-12},
                      {"student_t_quantile(5.0, 0.001)", student_t_quantile(5.0, 0.001), -5.8934295313560101001, 1e-12},
                      {"student_t_quantile(30.0, 0.6)", student_t_quantile(30.0, 0.6), 0.25560536495191271444, 1e-12},
                      {"student_t_quantile(1000.0, 0.99)", student_t_quantile(1000.0, 0.99), 2.3300826747555126472, 1e-12},
                      {"student_t_quantile(0.5, 0.9)", student_t_quantile(0.5, 0.9), 10.270324410234510724, 1e-12},
                      {"student_t_quantile(2.0, 0.5000001)", student_t_quantile(2.0, 0.5000001), 2.828427123257487509e-7, 1e-12},
                      {"student_t_quantile(10.0, 1e-12)", student_t_quantile(10.0, 1e-12), -40.532096178662596601, 1e-12},
                      {"student_t_quantile(100000.0, 0.975)", student_t_quantile(100000.0, 0.975), 1.9599877075346092587, 1e-12},
                  });
                  check_table(t, "f_dist_quantile", {
                      {"f_dist_quantile(1.0, 1.0, 0.5)", f_dist_quantile(1.0, 1.0, 0.5), 1.0, 1e-12},
                      {"f_dist_quantile(5.0, 10.0, 0.95)", f_dist_quantile(5.0, 10.0, 0.95), 3.3258345304130109171, 1e-12},
                      {"f_dist_quantile(10.0, 3.0, 0.01)", f_dist_quantile(10.0, 3.0, 0.01), 0.15261787212104899555, 1e-12},
                      {"f_dist_quantile(100.0, 200.0, 0.999)", f_dist_quantile(100.0, 200.0, 0.999), 1.6824303241613791773, 1e-12},
                      {"f_dist_quantile(2.0, 2.0, 1e-09)", f_dist_quantile(2.0, 2.0, 1e-09), 1.0000000010000000633e-9, 1e-12},
                      {"f_dist_quantile(30.0, 1.0, 0.99)", f_dist_quantile(30.0, 1.0, 0.99), 6260.648579383718168, 1e-12},
                      {"f_dist_quantile(4.0, 100000.0, 0.9)", f_dist_quantile(4.0, 100000.0, 0.9), 1.9449162868144003838, 1e-12},
                  });
                  close(t, *gammainc_p_inverse(1.0, 0.75), std::log(4.0), 1e-14, "exponential");
                  close(t, *student_t_quantile(1.0, 0.75), 1.0, 1e-14, "Cauchy quartile");
                  close(t, *student_t_quantile(7.0, 0.5), 0.0, 0.0, "t median");
                  close(t, *betainc_inverse(3.0, 7.0, 0.2) + *betainc_inverse(7.0, 3.0, 0.8), 1.0,
                        1e-13, "beta reflection");
                  close(t, *gammainc_p_inverse(2.0, 0.0), 0.0, 0.0, "gamma p = 0");
                  close(t, *betainc_inverse(2.0, 2.0, 0.0), 0.0, 0.0, "beta p = 0");
                  close(t, *betainc_inverse(2.0, 2.0, 1.0), 1.0, 0.0, "beta p = 1");
                  close(t, *chi2_quantile(3.0, 0.0), 0.0, 0.0, "chi2 p = 0");
                  close(t, *f_dist_quantile(3.0, 4.0, 0.0), 0.0, 0.0, "F p = 0");
                  expect_error(t, gammainc_p_inverse(2.0, 1.0), kDomain, "gamma p = 1");
                  expect_error(t, gammainc_p_inverse(0.0, 0.5), kDomain, "gamma a = 0");
                  expect_error(t, gammainc_p_inverse(2.0, 1.5), kDomain, "gamma p > 1");
                  expect_error(t, gammainc_p_inverse(1e9, 0.5), kRefused, "gamma a huge");
                  expect_error(t, gammainc_p_inverse(0.01, 1e-10), kRefused, "quantile underflows");
                  expect_error(t, betainc_inverse(-1.0, 1.0, 0.5), kDomain, "beta a < 0");
                  expect_error(t, betainc_inverse(1.0, 1.0, -0.5), kDomain, "beta p < 0");
                  expect_error(t, betainc_inverse(1e8, 1.0, 0.5), kRefused, "beta a huge");
                  expect_error(t, chi2_quantile(-1.0, 0.5), kDomain, "chi2 k < 0");
                  expect_error(t, chi2_quantile(2.0, 1.0), kDomain, "chi2 p = 1");
                  expect_error(t, student_t_quantile(3.0, 0.0), kDomain, "t p = 0");
                  expect_error(t, student_t_quantile(3.0, 1.0), kDomain, "t p = 1");
                  expect_error(t, student_t_quantile(0.0, 0.5), kDomain, "t nu = 0");
                  expect_error(t, f_dist_quantile(1.0, 1.0, 1.0), kDomain, "F p = 1");
                  expect_error(t, f_dist_quantile(0.0, 1.0, 0.5), kDomain, "F d1 = 0");
              })
        .run();
}
