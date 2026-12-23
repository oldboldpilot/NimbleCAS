// Regression tests for the functions repaired under backlog BL-007 (special_classical.cpp).
// @author Olumuyiwa Oluwasanmi
//
// Every reference value is mpmath 1.3.0 at 40 digits. The arguments are the regions where the
// first implementations returned wrong values: negative orders, |phi| > pi/2, large arguments,
// and the neighbourhoods of zeros and poles.

import std;
import nimblecas.core;
import nimblecas.special;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

struct Reference {
    Result<double> got;
    double expected;
    std::string_view name;
};

auto reference_values(TestContext& t) -> void {
    const std::vector<Reference> table{
        // integer, near-integer and negative orders; poles; high orders
        {bessel_y(0.0, 1.0), 0.08825696421567695798, "bessel_y(0.0, 1.0)"},
        {bessel_y(1.0, 0.5), -1.471472392670243069, "bessel_y(1.0, 0.5)"},
        {bessel_y(3.0000001, 0.5), -42.05950394640390783, "bessel_y(3.0000001, 0.5)"},
        {bessel_k(0.0, 1.0), 0.4210244382407083333, "bessel_k(0.0, 1.0)"},
        {bessel_k(1.0, 1.5), 0.2773878004568438161, "bessel_k(1.0, 1.5)"},
        {bessel_y(-6.5, 0.5), 6.469285934610584519e-8, "bessel_y(-6.5, 0.5)"},
        {bessel_j(-11.0, 2.0), -2.304284758367251422e-8, "bessel_j(-11.0, 2.0)"},
        {bessel_i(-6.0, 0.01), 2.170146639397031067e-17, "bessel_i(-6.0, 0.01)"},
        {bessel_i(18.5, 1e-06), 9.729356803507489357e-134, "bessel_i(18.5, 1e-06)"},
        {digamma(-11.0000001), 1.000000250343606976e7, "digamma(-11.0000001)"},
        {polygamma(10, 11.0), -2.138796686322259331e-5, "polygamma(10, 11.0)"},
        {polygamma(40, 3.5), -4.025963223635952191e25, "polygamma(40, 3.5)"},
        {hurwitz_zeta(30.0, 600.0), 9.586757983261549315e-83, "hurwitz_zeta(30.0, 600.0)"},
        {hurwitz_zeta(1.5, 0.25), 10.21305536046660074, "hurwitz_zeta(1.5, 0.25)"},
        {hypergeom_2f1(1.0, 3.0, -3.99999999999, 1e-05), 0.9999925001010475653, "hypergeom_2f1(1.0, 3.0, -3.99999999999, 1e-05)"},
        {hypergeom_2f1(0.5, 0.5, 2.0, 1.0), 1.273239544735162686, "hypergeom_2f1(0.5, 0.5, 2.0, 1.0)"},
        {hypergeom_1f1(1.0, -3.99999999999, 1e-05), 0.9999975000083337021, "hypergeom_1f1(1.0, -3.99999999999, 1e-05)"},
        {hypergeom_u(3.872738659494088, 1.0, 23.3934760428152), 2.879824284046677025e-6, "hypergeom_u(3.872738659494088, 1.0, 23.3934760428152)"},
        {legendre_p_gen(11.999999999994062, -0.4992750460961772), 0.2343547098443119431, "legendre_p_gen(near 12)"},
        {hypergeom_u(2.0, 3.0, 0.5), 4.0, "hypergeom_u(2.0, 3.0, 0.5)"},
        {jacobi_theta(2, -1.8, 0.9), -2.080628605191185672e-7, "jacobi_theta(2, -1.8, 0.9)"},
        {jacobi_theta(1, 0.001, 0.95), 1.232318110147177494e-21, "jacobi_theta(1, 0.001, 0.95)"},
        {jacobi_theta(4, 7.0, 0.5), 0.7445254915823845655, "jacobi_theta(4, 7.0, 0.5)"},
        {parabolic_cylinder_u(4.195970391344691, 7.953162219414992), 6.597719598415905329e-12, "parabolic_cylinder_u(4.195970391344691, 7.953162219414992)"},
        // struve_h
        {struve_h(-1.633, 6.7), 0.2195366041838637222, "struve_h(-1.633, 6.7)"},
        {struve_h(-3.3, 0.25), 42.51646364377320168, "struve_h(-3.3, 0.25)"},
        {struve_h(-2.5, 4.0), 0.4408849745573411655, "struve_h(-2.5, 4.0)"},
        {struve_h(2.5, 18.0), 7.858902587447342704, "struve_h(2.5, 18.0)"},
        {struve_h(7.955, 12.0), 13.36487863563909555, "struve_h(7.955, 12.0)"},
        {struve_h(0.0, 29.0), 0.03140773440237148553, "struve_h(0.0, 29.0)"},
        {struve_h(1.5, 70.0), 3.264487712059188913, "struve_h(1.5, 70.0)"},
        {struve_h(0.25, 150.0), -0.04182781164432332338, "struve_h(0.25, 150.0)"},
        {struve_h(1.0, -3.0), 1.020109569186450361, "struve_h(1.0, -3.0)"},
        {struve_h(2.0, -3.0), -0.7423866696774831856, "struve_h(2.0, -3.0)"},
        // struve_l
        {struve_l(-1.566, 0.185), -0.25095859707817971, "struve_l(-1.566, 0.185)"},
        {struve_l(-3.5, 2.0), 0.1069054882846333672, "struve_l(-3.5, 2.0)"},
        {struve_l(-7.2, 20.0), 1.169905349239776897e7, "struve_l(-7.2, 20.0)"},
        {struve_l(0.5, 30.0), 7.783660688403007311e11, "struve_l(0.5, 30.0)"},
        {struve_l(2.0, -3.0), -1.747657327736278274, "struve_l(2.0, -3.0)"},
        // kelvin_ber
        {kelvin_ber(12.5), -432.5574962623391352, "kelvin_ber(12.5)"},
        {kelvin_ber(29.45), -6.66298310279492983e5, "kelvin_ber(29.45)"},
        {kelvin_ber(-60.0), -5.087796085784348224e16, "kelvin_ber(-60.0)"},
        // kelvin_bei
        {kelvin_bei(13.6), 337.0392857587802551, "kelvin_bei(13.6)"},
        {kelvin_bei(0.01), 2.499999999956597326e-5, "kelvin_bei(0.01)"},
        {kelvin_bei(100.0), 1.906911409362379763e29, "kelvin_bei(100.0)"},
        // kelvin_ker
        {kelvin_ker(11.0), -4.779193360644514878e-5, "kelvin_ker(11.0)"},
        {kelvin_ker(24.0), 8.784980020779837662e-10, "kelvin_ker(24.0)"},
        {kelvin_ker(100.0), -9.898417996730774015e-33, "kelvin_ker(100.0)"},
        // kelvin_kei
        {kelvin_kei(9.0), -3.191529161912743508e-4, "kelvin_kei(9.0)"},
        {kelvin_kei(33.0), 1.576938653318965283e-11, "kelvin_kei(33.0)"},
        {kelvin_kei(0.01), -0.7852551357321915288, "kelvin_kei(0.01)"},
        // elliptic_f
        {elliptic_f(4.62, -3.86), 3.012165306077151684, "elliptic_f(4.62, -3.86)"},
        {elliptic_f(-6.0, 0.97), -12.33657191800312277, "elliptic_f(-6.0, 0.97)"},
        {elliptic_f(1.5, 0.5), 1.754036916866746321, "elliptic_f(1.5, 0.5)"},
        {elliptic_f(100.0, 0.999999), 530.2614636564874697, "elliptic_f(100.0, 0.999999)"},
        // elliptic_e_inc
        {elliptic_e_inc(4.68, -3.2), 7.332932717518358524, "elliptic_e_inc(4.68, -3.2)"},
        {elliptic_e_inc(-6.0, 0.97), -3.880257501429075182, "elliptic_e_inc(-6.0, 0.97)"},
        {elliptic_e_inc(7.0, 1.0), 4.65698659871878909, "elliptic_e_inc(7.0, 1.0)"},
        {elliptic_e_inc(0.5, 1.0), 0.4794255386042030003, "elliptic_e_inc(0.5, 1.0)"},
        // elliptic_pi_inc
        {elliptic_pi_inc(0.5, 4.0, 0.3), 5.929422727922128752, "elliptic_pi_inc(0.5, 4.0, 0.3)"},
        {elliptic_pi_inc(-2.0, -7.0, -1.5), -3.553785817318597512, "elliptic_pi_inc(-2.0, -7.0, -1.5)"},
        // riemann_zeta
        {riemann_zeta(-1e-09), -0.4999999990810614678, "riemann_zeta(-1e-09)"},
        {riemann_zeta(-2.000001), 3.044842418090506004e-8, "riemann_zeta(-2.000001)"},
        {riemann_zeta(-23.99999999), 2.164506412962430363e-4, "riemann_zeta(-23.99999999)"},
        {riemann_zeta(1.0000001), 1.000000057137700042e7, "riemann_zeta(1.0000001)"},
        {riemann_zeta(-200.5), -2.320000663352899125e215, "riemann_zeta(-200.5)"},
        // dirichlet_eta
        {dirichlet_eta(-9.9), 3.421894349075639822, "dirichlet_eta(-9.9)"},
        {dirichlet_eta(-8.000001), 4.249563003406910232e-6, "dirichlet_eta(-8.000001)"},
        {dirichlet_eta(-3e-12), 0.4999999999993226259, "dirichlet_eta(-3e-12)"},
        {dirichlet_eta(1.0), 0.6931471805599453094, "dirichlet_eta(1.0)"},
        {dirichlet_eta(-100.5), 4.585954800835859132e108, "dirichlet_eta(-100.5)"},
        // dirichlet_beta
        {dirichlet_beta(-4.97), 0.3619449915037300448, "dirichlet_beta(-4.97)"},
        {dirichlet_beta(-2.9999999), -1.530958877156413501e-7, "dirichlet_beta(-2.9999999)"},
        {dirichlet_beta(-100.5), 8.221372656254346305e138, "dirichlet_beta(-100.5)"},
        {dirichlet_beta(0.5), 0.6676914571896091767, "dirichlet_beta(0.5)"},
        // debye
        {debye(4, 33.9), 7.537389172240411153e-5, "debye(4, 33.9)"},
        {debye(1, 0.001), 0.9997500277777775, "debye(1, 0.001)"},
        {debye(6, 500.0), 2.787884082105540232e-13, "debye(6, 500.0)"},
        {debye(40, 25.0), 8.03150624691130837e-10, "debye(40, 25.0)"},
        // polylog
        {polylog(3, 0.99999997), 1.202056853811579944, "polylog(3, 0.99999997)"},
        {polylog(5, -0.99), -0.9626471656573472292, "polylog(5, -0.99)"},
        {polylog(-4, 0.5), 150.0, "polylog(-4, 0.5)"},
        {polylog(30, 0.9), 0.9000000007543748489, "polylog(30, 0.9)"},
        {polylog(-3, 2.0), 26.0, "polylog(-3, 2.0)"},
    };
    for (const auto& [got, expected, name] : table) {
        if (!got) {
            t.expect(false, std::format("{} succeeds", name));
            continue;
        }
        const double error = std::abs(*got - expected) / std::abs(expected);
        t.expect(error <= 2e-13,
                 std::format("{}: got {:.17g}, expected {:.17g}", name, *got, expected));
    }
}

// The CDF near its median, where the tail form rounds to 1/2: density at 0 times t.
auto student_t_median(TestContext& t) -> void {
    const auto c = student_t_cdf(1.0, 1e-8);
    t.expect(c.has_value() && std::abs(*c - 0.5 - 1e-8 / std::numbers::pi) <= 1e-16,
             "Cauchy CDF(1e-8) == 1/2 + 1e-8/pi");
}

auto exact_values(TestContext& t) -> void {
    const auto exact = [&](const Result<double>& r, double v, std::string_view name) {
        t.expect(r.has_value() && *r == v, name);
    };
    exact(riemann_zeta(-4.0), 0.0, "zeta(-4) == 0");
    exact(dirichlet_eta(-4.0), 0.0, "eta(-4) == 0");
    exact(dirichlet_beta(-3.0), 0.0, "beta(-3) == 0");
    exact(polylog(-2, -1.0), 0.0, "Li_{-2}(-1) == 0");
    exact(struve_h(-1.0, 0.0), 2.0 / std::numbers::pi, "H_{-1}(0) == 2/pi");
    exact(kelvin_ber(0.0), 1.0, "ber(0) == 1");
    exact(kelvin_bei(0.0), 0.0, "bei(0) == 0");
    exact(legendre_p_gen(5.0, 0.0), 0.0, "P_5(0) == 0");
    exact(gegenbauer_poly(2, -1.0, 0.3), 1.0, "C_2^{(-1)}(x) == 1");
    exact(elliptic_f(0.0, 0.5), 0.0, "F(0|m) == 0");
}

// W_k(z) on every branch: w e^w = z and the branch identity W + ln W = ln z + 2 pi i k.
auto lambert_branches(TestContext& t) -> void {
    using C = std::complex<double>;
    const double tau = 2.0 * std::numbers::pi;
    // Both returned another branch before (mpmath values).
    const auto near = [&](const Result<C>& w, C v, std::string_view name) {
        t.expect(w.has_value() && std::abs(*w - v) <= 1e-14 * std::abs(v), name);
    };
    near(lambert_w(0, {0.3, -0.003}), C{0.23675862464203318, -0.00191431779769858137}, "W_0(0.3-0.003i)");
    near(lambert_w(0, {0.0055, -0.363}), C{0.104444589042070111, -0.309910411935215557}, "W_0(0.0055-0.363i)");
    near(lambert_w(-1, {-0.2, 0.0}), C{-2.54264135777352633, 0.0}, "W_{-1}(-0.2)");
    for (double k = -4.0; k <= 4.0; k += 1.0) {
        for (double exponent = -6.0; exponent <= 6.0; exponent += 0.5) {
            for (double angle = -3.0; angle <= 3.0; angle += 0.25) {
                const C z = std::polar(std::pow(10.0, exponent), angle);
                const auto w = lambert_w(static_cast<std::int64_t>(k), z);
                if (!w) {
                    t.expect(false, std::format("W_{}({}, {}) succeeds", k, z.real(), z.imag()));
                    continue;
                }
                const double residual = std::abs(*w * std::exp(*w) - z) /
                                        (std::abs(z) * (1.0 + std::abs(*w)));
                const double offset =
                    std::abs(*w + std::log(*w) - std::log(z) - C{0.0, tau * k});
                if (residual > 1e-14 || offset > 1e-6) {
                    t.expect(false, std::format("W_{}({}, {}): residual {}, branch offset {}", k,
                                                z.real(), z.imag(), residual, offset));
                }
            }
        }
    }
}

auto jacobi_near_one(TestContext& t) -> void {
    const auto j = jacobi_elliptic(17.0, 1.0 - 0x1p-46);
    t.expect(j.has_value(), "sn, cn, dn (17 | 1 - 2^-46) succeeds");
    if (j) {
        t.expect(std::abs(j->cn / 3.98909388465072109e-8 - 1.0) <= 1e-13, std::format("cn {:.17g}", j->cn));
        t.expect(std::abs(j->dn / 1.25706569904908944e-7 - 1.0) <= 1e-13, std::format("dn {:.17g}", j->dn));
    }
}

auto refusals(TestContext& t) -> void {
    const auto refused = [&](const Result<double>& r, MathError e, std::string_view name) {
        t.expect(!r.has_value() && r.error() == e, name);
    };
    const double inf = std::numeric_limits<double>::infinity();
    refused(struve_h(0.5, -1.0), MathError::domain_error, "H_{1/2}(-1) is complex");
    refused(struve_h(-2.3, 0.0), MathError::domain_error, "H_{-2.3} has a pole at 0");
    refused(struve_h(inf, 1.0), MathError::domain_error, "infinite order");
    refused(struve_l(0.0, 2000.0), MathError::overflow, "L_0(2000) overflows");
    refused(kelvin_ker(0.0), MathError::domain_error, "ker has a pole at 0");
    refused(kelvin_ber(inf), MathError::domain_error, "ber(inf)");
    refused(elliptic_f(2.0, 1.0), MathError::domain_error, "F(2|1) diverges");
    refused(elliptic_pi_inc(1.5, 2.0, 0.3), MathError::domain_error, "Pi across its pole");
    refused(carlson_rj(1.0, 2.0, 3.0, -1.0), MathError::not_implemented, "R_J as a principal value");
    refused(riemann_zeta(1.0), MathError::domain_error, "zeta(1) is a pole");
    refused(riemann_zeta(-501.5), MathError::overflow, "zeta(-501.5) overflows");
    refused(dirichlet_beta(-189.5), MathError::overflow, "beta(-189.5) overflows");
    refused(polylog(1, 1.0), MathError::domain_error, "Li_1(1) is a pole");
    refused(polylog(3, 1.5), MathError::domain_error, "Li_3 is complex on its cut");
    refused(debye(0, 1.0), MathError::domain_error, "debye order 0");
}

// The shrunk cases of the first fuzz run (Rule 76). References: mpmath, 60 digits.
auto fuzz_regressions(TestContext& t) -> void {
    t.expect(pochhammer(-30.0, 2147483647) == 0.0 && pochhammer(-200.0, 201) == 0.0 &&
                 pochhammer(-3.0, 3) == -6.0,
             "a Pochhammer symbol with a zero factor, before which the product may overflow");
    const auto near = [&](Result<double> r, double expected, std::string_view what) {
        t.expect(r && std::abs(*r - expected) <= 1e-14 * std::abs(expected), what);
    };
    const auto w = faddeeva_w({0.0, 2e-13});
    t.expect(w && std::abs(*w - 1.0) < 1e-12, "w next to a quadrature node");
    near(fresnel_c(5e233), 0.5, "C at a huge argument");
    near(fresnel_s(-5e233), -0.5, "S at a huge argument");
    near(agm(9e307, 9e307), 9e307, "agm near the largest double");
    near(agm(1e-200, 1e-200), 1e-200, "agm of tiny values");
    const auto j = jacobi_elliptic(5e-324, 0.5);
    t.expect(j && j->sn == 5e-324 && j->cn == 1.0 && j->dn == 1.0, "sn of the smallest double");
    // P_2^{(-1,-1)}(x) = (x^2 - 1)/4, where the recurrence divides zero by zero.
    near(jacobi_poly(2, -1.0, -1.0, 3.0), 2.0, "Jacobi at negative integer parameters");
    near(jacobi_poly(2, -2.0, 0.0, 1.0), 0.0, "a zero of a Jacobi polynomial");
    // By the explicit sum with 400 digits.
    near(jacobi_poly(60, -1.2, -0.3, 0.123), 0.053828494704423864, "Jacobi, alpha + beta = -1.5");
    near(jacobi_poly(80, -0.6, -0.6, 0.123), -0.053422974785783707, "Jacobi, ultraspherical");
    near(jacobi_poly(200, -0.9, -0.3, 0.9), -0.020936846602409045, "Jacobi, degree 200");
    near(jacobi_poly(40, -2.7, -0.8, 0.4), -0.0054839456014252734, "Jacobi, alpha + beta = -3.5");
    near(jacobi_poly(1, -2.0, -2.0, 0.0), 0.0, "Jacobi, an exact zero");
    near(jacobi_poly(1, -2.0, -2.0, 1e-20), -1e-20, "Jacobi, next to a zero");
    constexpr int kHuge = std::numeric_limits<int>::max();
    const auto refused = [&](const auto& r, std::string_view what) {
        t.expect(!r && r == std::unexpected(MathError::not_implemented), what);
    };
    refused(assoc_legendre_p(kHuge, 28, 0.1), "Legendre of a huge degree");
    refused(spherical_harmonic(kHuge, 21, 1.0, 1.0), "spherical harmonic of a huge degree");
    refused(sph_bessel_j(kHuge, 6.0), "spherical Bessel of a huge order");
    refused(chebyshev_v(kHuge, 0.5), "Chebyshev V of a huge degree");
    refused(gen_laguerre_poly(kHuge, 1.0, 0.5), "Laguerre of a huge degree");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.special (BL-007)")
        .test("reference_values", reference_values)
        .test("student_t_median", student_t_median)
        .test("exact_values", exact_values)
        .test("lambert_branches", lambert_branches)
        .test("jacobi_near_one", jacobi_near_one)
        .test("refusals", refusals)
        .test("fuzz_regressions", fuzz_regressions)
        .run();
}
