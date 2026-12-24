// Tests for nimblecas.elliptic_integrals. Reference values: the tables of Carlson (1995) for the
// symmetric integrals, and mpmath 1.3 at 40 digits: its elliptic functions, and quadrature of the
// definitions for R_{-a}, D and the integrals of Bulirsch (around the pole for a principal value).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.elliptic_integrals;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= 4e-16 * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
auto near(TestContext& t, const Result<double>& got, double want, std::string_view what) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= (what == "carlson_r" ? 1e-13 : 4e-16) * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}

auto symmetric(TestContext& t) -> void {
    near(t, complex_carlson_rf(1.0, 2.0, 0.0), {1.311028777146059905, 0.0}, "complex_carlson_rf");
    near(t, complex_carlson_rf(Complex{0.0, 1.0}, Complex{0.0, -1.0}, 0.0), {1.854074677301371918, 0.0}, "complex_carlson_rf");
    near(t, complex_carlson_rf(Complex{-1.0, 1.0}, Complex{0.0, 1.0}, 0.0), {0.7961258658423391329, -1.213856669836495986}, "complex_carlson_rf");
    near(t, complex_carlson_rc(0.0, 0.25), {3.141592653589793238, 0.0}, "complex_carlson_rc");
    near(t, complex_carlson_rc(0.0, Complex{0.0, 1.0}), {1.110720734539591562, -1.110720734539591562}, "complex_carlson_rc");
    near(t, complex_carlson_rc(0.25, -2.0), {0.2310490601866484365, 0.0}, "complex_carlson_rc");
    near(t, complex_carlson_rd(0.0, 2.0, 1.0), {1.797210352103388311, 0.0}, "complex_carlson_rd");
    near(t, complex_carlson_rd(Complex{0.0, 1.0}, Complex{0.0, -1.0}, 2.0), {0.6593385415421976892, 0.0}, "complex_carlson_rd");
    near(t, complex_carlson_rd(-2.0 - Complex{0.0, 1.0}, Complex{0.0, -1.0}, Complex{-1.0, 1.0}), {1.82490273937038053, -1.221847578482703585}, "complex_carlson_rd");
    near(t, complex_carlson_rj(2.0, 3.0, 4.0, Complex{-1.0, 1.0} + 2.0), {0.2852673409996972776, -0.1253196003628864425}, "complex_carlson_rj");
    near(t, complex_carlson_rj(2.0, 3.0, 4.0, -0.5), {0.247238197030515649, 0.0}, "complex_carlson_rj");
    near(t, complex_carlson_rj(2.0, 3.0, 4.0, -5.0), {-0.1271123004296391101, 0.0}, "complex_carlson_rj");
    near(t, complex_carlson_rj(2.0, 3.0, 4.0, 3.0), {0.197293107754645004, 0.0}, "complex_carlson_rj");
    near(t, complex_carlson_rg(0.0, 16.0, 16.0), {3.141592653589793238, 0.0}, "complex_carlson_rg");
    near(t, complex_carlson_rg(Complex{-1.0, 1.0}, Complex{0.0, 1.0}, 0.0), {0.4466059167701837266, 0.7076835235751539007}, "complex_carlson_rg");
}
auto real_symmetric(TestContext& t) -> void {
    near(t, carlson_rg(2.0, 3.0, 4.0), 1.72550302806922776, "carlson_rg");
    near(t, carlson_rg(0.0, 0.0796, 4.0), 1.028475809028804002, "carlson_rg");
    near(t, carlson_rg(0.0, 0.0, 9.0), 1.5, "carlson_rg");
    near(t, carlson_r(1.25, std::array{0.5, 1.0, 0.75}, std::array{0.5, 2.0, 8.0}), 0.2862357484101054799, "carlson_r");
    near(t, carlson_r(0.5, std::array{-0.5, 2.0}, std::array{3.0, 0.125}), 7.59805881102355031, "carlson_r");
}
auto legendre(TestContext& t) -> void {
    near(t, elliptic_d(0.5), 1.006861592507392832, "elliptic_d");
    near(t, elliptic_d(0.0), 0.7853981633974483096, "elliptic_d");
    near(t, elliptic_d(-1e6), 0.0009999961029765319575, "elliptic_d");
    near(t, elliptic_d(1.0 - 0x1p-40), 14.24923797232828914, "elliptic_d");
    near(t, elliptic_d_inc(0.75, 0.5), 0.1360622511242835969, "elliptic_d_inc");
    near(t, elliptic_d_inc(-10.0, 0.5), -6.103472418280301397, "elliptic_d_inc");
    near(t, elliptic_d_inc(1e-5, -3.0), 3.333333332966667485e-16, "elliptic_d_inc");
    near(t, elliptic_d_inc(0.5, 4.0), 0.06889951441260888032, "elliptic_d_inc");
}
auto legendre_complex(TestContext& t) -> void {
    near(t, complex_elliptic_k(Complex{0.0, 1.0}), {1.421272281045036017, 0.2953802842147768428}, "complex_elliptic_k");
    near(t, complex_elliptic_k(4.0), {0.8428751774062980214, -1.078257823749821618}, "complex_elliptic_k");
    near(t, complex_elliptic_e(Complex{-3.0, 5.0}), {2.649942271873704333, -1.006550533317453078}, "complex_elliptic_e");
    near(t, complex_elliptic_e(4.0), {0.4062988864599602466, 1.343854231387097432}, "complex_elliptic_e");
    near(t, complex_elliptic_e(1.0), {1.0, 0.0}, "complex_elliptic_e");
    near(t, complex_elliptic_pi(Complex{0.5, 0.5}, Complex{-2.0, 1.0}), {1.195918251548969118, 0.5576134678613241582}, "complex_elliptic_pi");
    near(t, complex_elliptic_pi(3.0, 0.5), {-0.1929882084901393292, 0.0}, "complex_elliptic_pi");
    // By quadrature of the defining integrals along the path.
    near(t, complex_elliptic_pi(Complex{2.0, 1.0}, 0.5), {0.420978022430699928, 1.462149465259566695}, "Pi, Re n > 1");
    near(t, complex_elliptic_pi(Complex{3.0, -2.0}, Complex{4.0, 1.0}), {1.546541641685453816, -0.6161434720321482033}, "Pi, Re m > 1");
    t.expect(complex_elliptic_pi(2.0, 0.0) == Complex{}, "the principal value for m = 0");
    near(t, complex_elliptic_d(0.5), 1.006861592507392893, "complex_elliptic_d");
    near(t, complex_elliptic_d(Complex{2.0, 1.0}), {0.4624050500012716342, 0.6328781124463993939}, "complex_elliptic_d");
    near(t, complex_elliptic_d(3.0), {0.175284481701696375, -0.7281460475820670618}, "complex_elliptic_d on the cut, from below");
    near(t, complex_elliptic_d_inc(Complex{0.5, 0.75}, Complex{-1.0, 0.5}), {-0.1938154331431120646, 0.1203005810136023645}, "complex_elliptic_d_inc");
    near(t, complex_elliptic_pi_inc(Complex{0.5, 0.75}, Complex{2.0, 1.0}, Complex{-1.0, 0.5}), {0.2882775916770791695, 0.5471186134742635301}, "complex_elliptic_pi_inc");
    near(t, complex_elliptic_pi_inc(Complex{-1.25, 1.5}, Complex{-1.0, 2.0}, Complex{0.5, -1.0}), {-1.009532110424796111, 0.09758991311213364477}, "complex_elliptic_pi_inc");
    near(t, complex_elliptic_pi_inc(Complex{0.75, -0.5}, 0.5, 0.25), {0.7061280440081736608, -0.6548452780638694051}, "complex_elliptic_pi_inc");
    near(t, complex_elliptic_pi_inc(1.25, 2.0, 0.5), 0.1665849739306631933, "complex_elliptic_pi_inc, principal value");
    near(t, complex_elliptic_f(Complex{0.75, 1.5}, Complex{0.25, -2.0}), {-0.1998775574576710282, 1.221366239387242813}, "complex_elliptic_f");
    near(t, complex_elliptic_f(Complex{5.0, -0.5}, Complex{0.25, -2.0}), {3.682059685195776585, -1.677051073454249763}, "complex_elliptic_f");
    near(t, complex_elliptic_e_inc(Complex{0.75, 1.5}, Complex{0.25, -2.0}), {2.02313548041585141, 0.1467434004963707201}, "complex_elliptic_e_inc");
    near(t, complex_elliptic_e_inc(Complex{5.0, -0.5}, Complex{0.25, -2.0}), {5.845500490040840847, 1.775497424291669635}, "complex_elliptic_e_inc");
}
// By quadrature of 22.15.12 to 22.15.23.
auto inverse_functions(TestContext& t) -> void {
    near(t, inverse_jacobi(JacobiInverse::sn, 0.5, 0.25), 0.5294286270519058177, "arcsn");
    near(t, inverse_jacobi(JacobiInverse::cn, 0.5, 0.25), 1.089550670051885402, "arccn");
    near(t, inverse_jacobi(JacobiInverse::dn, 0.9375, 0.25), 0.7876781594040547649, "arcdn");
    near(t, inverse_jacobi(JacobiInverse::cd, 0.5, 0.25), 1.156321727760690217, "arccd");
    near(t, inverse_jacobi(JacobiInverse::sd, 0.75, 0.25), 0.7970472253705041676, "arcsd");
    near(t, inverse_jacobi(JacobiInverse::nd, 1.125, 0.25), 1.214034387269042039, "arcnd");
    near(t, inverse_jacobi(JacobiInverse::dc, 1.5, 0.25), 0.940663976099642809, "arcdc");
    near(t, inverse_jacobi(JacobiInverse::nc, 1.5, 0.25), 0.8641186851032779114, "arcnc");
    near(t, inverse_jacobi(JacobiInverse::sc, 1.5, 0.25), 1.018412015574369296, "arcsc");
    near(t, inverse_jacobi(JacobiInverse::ns, 1.5, 0.25), 0.7450863787129532257, "arcns");
    near(t, inverse_jacobi(JacobiInverse::ds, 1.5, 0.25), 0.6974963126847653491, "arcds");
    near(t, inverse_jacobi(JacobiInverse::cs, 1.5, 0.25), 0.5961996847607106336, "arccs");
    // 2 K - arccn(1/2) and 2 K - arccs(3/2)
    near(t, inverse_jacobi(JacobiInverse::cn, -0.5, 0.25), 2.281950039573306684, "arccn beyond K");
    near(t, inverse_jacobi(JacobiInverse::cs, -1.5, 0.25), 2.775301024864481452, "arccs beyond K");
    near(t, complex_inverse_jacobi(JacobiInverse::sn, {0.5, 1.5}, {-1.0, 0.5}), {0.5933709503128454747, 1.019112728338715735}, "arcsn");
    near(t, complex_inverse_jacobi(JacobiInverse::cn, {0.5, 1.5}, {-1.0, 0.5}), {1.284028772725221085, -0.6900204425551773115}, "arccn");
    const auto k = complex_elliptic_k(0.5).transform([](Complex v) { return v.real(); });
    t.expect(inverse_jacobi(JacobiInverse::sn, 1.0, 0.5) == k && inverse_jacobi(JacobiInverse::cs, 0.0, 0.5) == k && inverse_jacobi(JacobiInverse::dc, -1e300, 0.5) == k && inverse_jacobi(JacobiInverse::cn, 1.0, 0.5) == 0.0, "K and 0");
    near(t, inverse_jacobi(JacobiInverse::sn, 0.5, 0.0), std::asin(0.5), "m = 0");
    near(t, inverse_jacobi(JacobiInverse::sn, 0.5, 1.0), std::atanh(0.5), "m = 1");
    const auto domain = std::unexpected(MathError::domain_error);
    t.expect(inverse_jacobi(JacobiInverse::sn, 1.5, 0.5) == domain && inverse_jacobi(JacobiInverse::nc, 0.5, 0.5) == domain && inverse_jacobi(JacobiInverse::dn, 0.5, 0.5) == domain && inverse_jacobi(JacobiInverse::dn, -0.875, 0.5) == domain, "no real inverse");
    t.expect(inverse_jacobi(JacobiInverse::sn, 1.0, 1.0) == domain && inverse_jacobi(JacobiInverse::cn, -0.5, 1.0) == domain && inverse_jacobi(JacobiInverse::dn, 1.0, 0.0) == domain && inverse_jacobi(JacobiInverse::cd, 0.5, 1.0) == domain, "infinite, and not defined");
    t.expect(complex_inverse_jacobi(JacobiInverse::sn, 2.0, 0.5) == std::unexpected(MathError::not_implemented) && complex_inverse_jacobi(static_cast<JacobiInverse>(40), 0.5, 0.5) == domain, "on a cut, and no function");
}
auto bulirsch(TestContext& t) -> void {
    near(t, bulirsch_cel(0.1, 4.1, 1.2, 1.1), 1.546444269401795692, "bulirsch_cel");
    near(t, bulirsch_cel(-0.5, 1.0, 1.0, 1.0), 2.156515647499643235, "bulirsch_cel");
    near(t, bulirsch_cel(0.25, -4.0, 1.5, 0.5), 0.02590083480061686265, "bulirsch_cel");
    near(t, bulirsch_el1(-2.0, 0.5), -1.305291898428457826, "bulirsch_el1");
    near(t, bulirsch_el2(2.0, 3.0, 0.5, -1.5), 0.01390252069849737181, "bulirsch_el2");
    near(t, bulirsch_el3(2.0, 0.5, 0.75), 1.440173576628641525, "bulirsch_el3");
    near(t, bulirsch_el3(1e-3, 1e3, -5.0), 0.0008813750523336838656, "bulirsch_el3");
}
// Pi for a large negative n is pi / (2 sqrt(-n)) + O(1 / n), from two parts of the size of K, which cancel but for that.
auto cancellation(TestContext& t) -> void {
    for (const double root : {1e20, 1e30, 1e50, 1e100}) {
        const double n = -root * root;
        const double limit = std::numbers::pi / 2.0 / root;
        near(t, complex_elliptic_pi(n, 0.3), limit, "complex_elliptic_pi");
        near(t, complex_elliptic_pi(n, Complex{0.3, -2.0}), limit, "complex_elliptic_pi");
        near(t, complex_elliptic_pi_inc(1.0, n, 0.3), limit, "complex_elliptic_pi_inc");
        near(t, complex_elliptic_pi_inc(4.0, n, 0.3), 3.0 * limit, "complex_elliptic_pi_inc");
        near(t, bulirsch_cel(0.7, -n, 1.0, 0.0), limit, "bulirsch_cel");
        near(t, bulirsch_el3(2.0, 0.7, -n), limit, "bulirsch_el3");
    }
    near(t, complex_elliptic_pi(Complex{0.0, 1e300}, 0.5), std::polar(std::numbers::pi / 2e150, std::numbers::pi / 4.0), "complex_elliptic_pi");
    // kc = 1: the principal value of the integral of 1 / cos(2 t) is 0 up to pi / 2, and artanh(1 / x) up to arctan x.
    t.expect(bulirsch_cel(1.0, -1.0, 1.0, 1.0) == 0.0 && bulirsch_cel(-1.0, -3.0, 2.0, 2.0) == 0.0, "a principal value of 0");
    near(t, bulirsch_el3(1e200, 1.0, -1.0), 1e-200, "bulirsch_el3");
    near(t, bulirsch_el3(-2.0, -1.0, -4.0), -0.12770640594149767, "bulirsch_el3");
    near(t, bulirsch_el3(0.25, 1.0, -4.0), 0.27465307216702745, "bulirsch_el3");
    near(t, bulirsch_el3(2.0, 1.0, 4.0), 0.66290883183401623, "bulirsch_el3");
    near(t, bulirsch_cel(1.0, 4.0, 3.0, -1.0), std::numbers::pi * 5.0 / 12.0, "bulirsch_cel");
    near(t, bulirsch_cel(1.0, -4.0, 3.0, -1.0), std::numbers::pi * 0.4, "bulirsch_cel");
}
auto refusals(TestContext& t) -> void {
    const double inf = std::numeric_limits<double>::infinity();
    const auto domain = std::unexpected(MathError::domain_error);
    const auto open = std::unexpected(MathError::not_implemented);
    t.expect(complex_carlson_rf(0.0, 0.0, 1.0) == domain && complex_carlson_rf(-1.0, 2.0, 1.0) == domain &&
                 complex_carlson_rf(inf, 2.0, 1.0) == domain,
             "R_F: two zeros, the cut, infinity");
    t.expect(complex_carlson_rc(1.0, 0.0) == domain && complex_carlson_rc(Complex{1.0, 1.0}, -1.0) == domain, "R_C");
    t.expect(complex_carlson_rd(1.0, 2.0, 0.0) == domain && complex_carlson_rj(1.0, 2.0, 3.0, 0.0) == domain, "a pole");
    near(t, complex_carlson_rj(Complex{-1.0, 1.0}, 2.0, 3.0, 1.0), {0.4747254195185629949, -0.4008899943587270427}, "R_J by its definition");
    near(t, complex_carlson_rj(Complex{-1.0, 1.0}, Complex{-2.0, -0.5}, Complex{0.5, 2.0}, Complex{-1.5, -0.25}), {0.03049767582467288125, 2.583171619775697219}, "R_J by its definition");
    near(t, complex_carlson_rj(Complex{-2.0, -0.05}, 1.0, 2.0, -1.0), {0.8889393419195674897, 0.3650244517392892508}, "R_J, a singular point next to the detour");
    t.expect(complex_carlson_rj(Complex{-0.5, 1.5}, 2.0, 1.0, 1.0) == complex_carlson_rd(Complex{-0.5, 1.5}, 2.0, 1.0) && complex_elliptic_pi_inc(Complex{0.0, 1.0}, 0.0, Complex{-1.0, 1.0}) == complex_elliptic_f(Complex{0.0, 1.0}, Complex{-1.0, 1.0}), "p equal to an argument");
    near(t, complex_carlson_rj(0.0, Complex{-1.0, -2.0}, Complex{-3.0, 0.5}, -2.0), {0.06674297178185320619, 0.3977827057671466736}, "R_J, principal value");
    t.expect(carlson_rg(-1.0, 2.0, 3.0) == domain, "R_G");
    t.expect(carlson_r(1.0, std::array{1.0}, std::array{1.0}) == domain && carlson_r(1.0, std::array{2.0}, std::array{-1.0}) == domain &&
                 carlson_r(1.0, std::span<const double>{}, std::span<const double>{}) == domain,
             "R_{-a}: a' = 0, z < 0, no arguments");
    t.expect(carlson_r(1e-3, std::array{2.0}, std::array{1.0}) == open, "R_{-a} for a small a");
    t.expect(elliptic_d(1.0) == domain && elliptic_d_inc(2.0, 1.5) == domain && elliptic_d_inc(1.0, 4.0) == domain, "D");
    t.expect(complex_elliptic_k(1.0) == domain && complex_elliptic_pi(1.0, 0.5) == domain && complex_elliptic_d(1.0) == domain,
             "K, D and Pi");
    t.expect(complex_elliptic_pi_inc(std::numbers::pi / 2.0, 2.0, Complex{0.5, 0.5}) == open && complex_elliptic_pi_inc(4.0, 1.0, 0.5) == domain && complex_elliptic_pi_inc(0.0, 2.0, 0.5) == Complex{}, "the incomplete Pi");
    t.expect(complex_elliptic_f(1.0, 4.0) == open && complex_elliptic_f(Complex{0.0, 400.0}, 0.5) == open, "F");
    t.expect(bulirsch_cel(0.0, 1.0, 1.0, 1.0) == domain && bulirsch_cel(1.0, 0.0, 1.0, 1.0) == domain && bulirsch_el3(2.0, 0.5, -0.25) == domain,
             "Bulirsch");
    t.expect(bulirsch_el1(0.0, 0.5) == 0.0 && bulirsch_el2(0.0, 0.5, 1.0, 2.0) == 0.0 && bulirsch_el3(0.0, 0.5, 2.0) == 0.0, "an empty interval");
    t.expect(carlson_rg(1e300, 1e300, 1e300).value_or(0.0) / 1e150 == 1.0 && complex_carlson_rd(1e-300, 1e-300, 1e-300) == std::unexpected(MathError::overflow),
             "the ends of the range");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.elliptic_integrals")
        .test("symmetric integrals", symmetric)
        .test("R_G and R_{-a}", real_symmetric)
        .test("D", legendre)
        .test("complex Legendre integrals", legendre_complex)
        .test("inverse functions of Jacobi", inverse_functions)
        .test("Bulirsch", bulirsch)
        .test("cancellation", cancellation)
        .test("refusals", refusals)
        .run();
}
