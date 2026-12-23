// Fuzz tests for nimblecas.special (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.special;

using namespace nimblecas;

namespace nimblecas::fuzz {

template <>
struct Arbitrary<JacobiRatio> {
    static auto make() -> Domain<JacobiRatio> {
        using enum JacobiRatio;
        return one_of(std::vector{ns, nc, nd, sc, sd, cd, cs, ds, dc});
    }
};
template <>
struct Arbitrary<WeierstrassInvariants> {
    static auto make() -> Domain<WeierstrassInvariants> {
        return mapped(complex_of(any_real(), any_real()), [](std::complex<double> g) {
            return WeierstrassInvariants{.g2 = g.real(), .g3 = g.imag()};
        });
    }
};
template <>
struct Arbitrary<SpheroidalIndex> {
    static auto make() -> Domain<SpheroidalIndex> {
        return mapped(integers(-20, 440), [](std::int64_t k) {
            return SpheroidalIndex{.m = static_cast<int>(k % 21), .n = static_cast<int>(k / 21)};
        });
    }
};

}  // namespace nimblecas::fuzz

namespace {

using fuzz::agree;
using fuzz::agree_complex;
using Complex = std::complex<double>;

// Row-major matrices of up to 5 x 5.
struct Matrix {
    std::vector<double> data;
    std::size_t rows;
    std::size_t cols;

    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{}, {}, {}", fuzz::show(data), rows, cols);
    }
};

auto matrices() -> fuzz::Domain<Matrix> {
    const auto element = fuzz::any_real();
    return {.draw = [element](fuzz::Source& s) {
        const std::size_t rows = 1 + s.below(5);
        const std::size_t cols = 1 + s.below(5);
        std::vector<double> data(rows * cols);
        // Mostly finite matrices: one NaN among 25 elements would hide everything else.
        const bool finite = s.chance(0.8);
        std::ranges::generate(data, [&] {
            const double v = element.draw(s);
            return finite && !std::isfinite(v) ? 1.0 : v;
        });
        return Matrix{std::move(data), rows, cols};
    }};
}

template <class F>
auto on_matrix(F& f) {
    return [&f](const Matrix& m) { return f(m.data, m.rows, m.cols); };
}

auto small_int(int lo, int hi) -> fuzz::Domain<int> {
    return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<int>(v); });
}

// Mostly `domain`, which reaches values, and sometimes anything the type can hold.
template <class T>
auto or_any(fuzz::Domain<T> domain) -> fuzz::Domain<T> {
    return fuzz::mixed(std::move(domain), fuzz::Arbitrary<T>::make(), 0.15);
}

auto spheroidal_indices() -> fuzz::Domain<SpheroidalIndex> {
    return {.draw = [](fuzz::Source& s) {
        const auto m = static_cast<int>(s.below(6));
        return SpheroidalIndex{.m = m, .n = m + static_cast<int>(s.below(8))};
    }};
}

// --- Laws: identities between independent computations -----------------------

// w is continuous up to the real axis, where it is Dawson's integral; |w'| < 2 there.
auto faddeeva_at_the_axis(double x, double y) -> fuzz::Verdict {
    return agree_complex(faddeeva_w({x, y}), faddeeva_w({x, 0.0}), 2.0 * y + 1e-13, 1.0);
}
// DLMF 7.5.8: C(x) + i S(x) = (1 + i)/2 erf((1 - i) x sqrt(pi)/2).
auto fresnel_is_erf(double x) -> fuzz::Verdict {
    const double t = 0.5 * std::sqrt(std::numbers::pi) * x;
    const auto c = fresnel_c(x);
    const auto s = fresnel_s(x);
    const auto e = complex_erf({t, -t});
    if (!c || !s || !e) {
        return fuzz::skip();
    }
    return agree_complex(Complex{*c, *s}, Complex{0.5, 0.5} * *e, 1e-12, 1.0);
}
auto agm_is_homogeneous(double a, double b, double c) -> fuzz::Verdict {
    const auto m = agm(a, b);
    return m ? agree(agm(c * a, c * b), Result<double>{c * *m}, 1e-14) : fuzz::skip();
}
auto jacobi_elliptic_squares(double u, double m) -> fuzz::Verdict {
    const auto j = jacobi_elliptic(u, m);
    if (!j) {
        return fuzz::skip();
    }
    if (auto v = agree(j->sn * j->sn + j->cn * j->cn, 1.0, 1e-13)) {
        return v;
    }
    return agree(j->dn * j->dn + m * j->sn * j->sn, 1.0, 1e-13);
}
// The addition theorem at equal directions, DLMF 14.30.9.
auto spherical_harmonics_sum(int l, double theta, double phi) -> fuzz::Verdict {
    double total = 0.0;
    for (int m = -l; m <= l; ++m) {
        const auto y = spherical_harmonic(l, m, theta, phi);
        if (!y) {
            return "refused an ordinary degree";
        }
        total += std::norm(*y);
    }
    return agree(total, (2.0 * l + 1.0) / (4.0 * std::numbers::pi), 1e-11);
}
// DLMF 18.6.1 and Table 18.6.1.
auto jacobi_poly_reflects(int n, double a, double b, double x) -> fuzz::Verdict {
    const auto p = jacobi_poly(n, a, b, x);
    const auto q = jacobi_poly(n, b, a, -x);
    if (!p || !q) {
        return fuzz::skip();
    }
    return agree(*p, n % 2 == 0 ? *q : -*q, 1e-9, std::max({1.0, std::abs(*p), std::abs(*q)}));
}
// Both parameters above -1: orthogonal polynomials, with a value at every degree.
auto jacobi_poly_is_defined(int n, double a, double b, double x) -> fuzz::Verdict {
    const auto p = jacobi_poly(n, a, b, x);
    return p && std::isfinite(*p) ? jacobi_poly_reflects(n, a, b, x) : fuzz::Verdict{"refused"};
}
auto jacobi_poly_at_one(int n, double a, double b) -> fuzz::Verdict {
    double expected = 1.0;
    for (int k = 1; k <= n; ++k) {
        expected *= (a + k) / k;
    }
    return agree(jacobi_poly(n, a, b, 1.0), expected, 1e-10, std::max(1.0, std::abs(expected)));
}
// DLMF 18.5.3 and 18.5.4 in the current convention.
auto chebyshev_v_is_trigonometric(int n, double t) -> fuzz::Verdict {
    const auto v = chebyshev_v(n, std::cos(t));
    return v ? agree(*v * std::cos(0.5 * t), std::cos((n + 0.5) * t), 1e-10, 1.0) : fuzz::skip();
}
auto chebyshev_w_is_trigonometric(int n, double t) -> fuzz::Verdict {
    const auto w = chebyshev_w(n, std::cos(t));
    return w ? agree(*w * std::sin(0.5 * t), std::sin((n + 0.5) * t), 1e-10, 1.0) : fuzz::skip();
}
// Wronskians, DLMF 10.5.2 and 10.28.2. The scale is the size of the products that cancel.
auto bessel_jy_wronskian(double nu, double x) -> fuzz::Verdict {
    const auto j0 = bessel_j(nu, x);
    const auto j1 = bessel_j(nu + 1.0, x);
    const auto y0 = bessel_y(nu, x);
    const auto y1 = bessel_y(nu + 1.0, x);
    if (!j0 || !j1 || !y0 || !y1 || !std::isnormal(*j1)) {
        return fuzz::skip();
    }
    return agree(*j1 * *y0 - *j0 * *y1, 2.0 / (std::numbers::pi * x), 1e-10,
                 std::abs(*j1 * *y0) + std::abs(*j0 * *y1));
}
auto bessel_ik_wronskian(double nu, double x) -> fuzz::Verdict {
    const auto i0 = bessel_i(nu, x);
    const auto i1 = bessel_i(nu + 1.0, x);
    const auto k0 = bessel_k(nu, x);
    const auto k1 = bessel_k(nu + 1.0, x);
    if (!i0 || !i1 || !k0 || !k1 || !std::isnormal(*i1) || !std::isnormal(*k0)) {
        return fuzz::skip();
    }
    return agree(*i0 * *k1 + *i1 * *k0, 1.0 / x, 1e-10);
}
// Lambert W is the inverse of w exp(w); the condition number of the check is 1 + w.
auto lambert_inverts(double x) -> fuzz::Verdict {
    const auto w = lambert_w0(x);
    return w ? agree(*w * std::exp(*w), x, 1e-14 * (4.0 + std::abs(*w))) : fuzz::skip();
}
auto gammainc_sums_to_one(double a, double x) -> fuzz::Verdict {
    const auto p = gammainc_p(a, x);
    const auto q = gammainc_q(a, x);
    return p && q ? agree(*p + *q, 1.0, 1e-13) : fuzz::skip();
}
// DLMF 8.8.6: Q(a + 1, x) - Q(a, x) = x^a e^-x / Gamma(a + 1), at z deviations from the mean.
auto gammainc_recurrence(double a, double z) -> fuzz::Verdict {
    const double x = a + z * std::sqrt(a);
    if (!(x > 0.0)) {
        return fuzz::skip();
    }
    const auto low = gammainc_tails(a, x);
    const auto high = gammainc_tails(a + 1.0, x);
    if (!low || !high) {
        return std::string{"no value"};
    }
    const double term = std::exp(a * std::log(x) - x - std::lgamma(a + 1.0));
    const double rounding = 1e-15 * a * std::log(a + 3.0) * term;
    return agree(high->upper, low->upper + term, 1e-14 * (1.0 + std::sqrt(a)) + rounding, 1.0);
}
// DLMF 8.17.20: I_x(a, b) - I_x(a + 1, b) = x^a y^b / (a B(a, b)).
auto betainc_recurrence(double a, double b, double z) -> fuzz::Verdict {
    const double s = a + b;
    const double r = b / a * std::exp(z * std::sqrt(s / (a * b)));
    const auto low = betainc_ratio_tails(a, b, r, std::log(r));
    const auto high = betainc_ratio_tails(a + 1.0, b, r, std::log(r));
    const auto scale = log_beta_function(a, b);
    if (!low || !high || !scale) {
        return std::string{"no value"};
    }
    const double term = std::exp(-a * std::log1p(r) - b * std::log1p(1.0 / r) - *scale) / a;
    const double rounding = 1e-15 * (1.0 + a * std::log1p(r) + b * std::log1p(1.0 / r)) * term;
    return agree(low->lower, high->lower + term, 1e-13 + 3e-14 * std::sqrt(std::min(a, b)) + rounding,
                 1.0);
}
// DLMF 5.12.1 with B(a, b + 1) = B(a, b) b / (a + b).
auto log_beta_recurrence(double a, double b) -> fuzz::Verdict {
    const auto here = log_beta_function(a, b);
    const auto next = log_beta_function(a, b + 1.0);
    if (!here || !next) {
        return std::string{"no value"};
    }
    return agree(*next, *here - std::log1p(a / b), 1e-14, 1.0 + std::abs(*here));
}
// B(a, b) from Stirling's formula with its corrections and the deviances from a and b to the means.
auto corrections_make_beta(double a, double b) -> fuzz::Verdict {
    const auto direct = log_beta_function(a, b);
    if (!direct) {
        return std::string{"no value"};
    }
    const double n = a + b;
    // With m = n / 2: a log(a / n) + b log(b / n) = the two deviances - n log 2.
    const double d = 0.5 * (a - b);
    const double entropy = deviance_term(a, 0.5 * n, d) + deviance_term(b, 0.5 * n, -d) -
                           n * std::numbers::ln2;
    const double value = entropy + log_gamma_correction(a) + log_gamma_correction(b) -
                         log_gamma_correction(n) +
                         0.5 * (std::log(2.0 * std::numbers::pi) + std::log(n) - std::log(a) - std::log(b));
    return agree(value, *direct, 1e-14, 40.0 + n);
}
// DLMF 19.7.1, Legendre's relation.
auto legendre_relation(double m) -> fuzz::Verdict {
    const auto k = elliptic_k(m);
    const auto e = elliptic_e(m);
    const auto kc = elliptic_k(1.0 - m);
    const auto ec = elliptic_e(1.0 - m);
    if (!k || !e || !kc || !ec) {
        return fuzz::skip();
    }
    return agree(*e * *kc + *ec * *k - *k * *kc, 0.5 * std::numbers::pi, 1e-12, *k * *kc);
}

}  // namespace

auto main() -> int {
    using fuzz::reals;
    using fuzz::magnitudes;
    return fuzz::Suite("fuzz: nimblecas.special")
        .function("lambert_w", lambert_w)
        .function("lambert_w0", lambert_w0)
        .function("lambert_wm1", lambert_wm1)
        .function<std::complex<double>>("wright_omega #1", [](std::complex<double> a) { return wright_omega(a); })
        .function<double>("wright_omega #2", [](double a) { return wright_omega(a); })
        .function("e1", e1)
        .function("ei", ei)
        .function("en", en)
        .function("li", li)
        .function("si", si)
        .function("ci", ci)
        .function("shi", shi)
        .function("chi", chi)
        .function("digamma", digamma)
        .function("polygamma", polygamma)
        .function("beta", beta)
        .function("gammainc_p", gammainc_p)
        .function("gammainc_q", gammainc_q)
        .function("betainc", betainc)
        .function("pochhammer", pochhammer)
        .function("barnes_g", barnes_g)
        .function("erfi", erfi)
        .function("erfcx", erfcx)
        .function("dawson", dawson)
        .function("fresnel_c", fresnel_c)
        .function("fresnel_s", fresnel_s)
        .function("faddeeva_w", faddeeva_w)
        .function("voigt_profile", voigt_profile)
        .function("assoc_legendre_p", assoc_legendre_p)
        .function("legendre_p_gen", legendre_p_gen)
        .function("spherical_harmonic", spherical_harmonic)
        .function("bessel_j", bessel_j)
        .function("bessel_y", bessel_y)
        .function("bessel_i", bessel_i)
        .function("bessel_k", bessel_k)
        .function("hankel_1", hankel_1)
        .function("hankel_2", hankel_2)
        .function("sph_bessel_j", sph_bessel_j)
        .function("sph_bessel_y", sph_bessel_y)
        .function("airy_ai", airy_ai)
        .function("airy_bi", airy_bi)
        .function("airy_ai_prime", airy_ai_prime)
        .function("airy_bi_prime", airy_bi_prime)
        .function("kelvin_ber", kelvin_ber)
        .function("kelvin_bei", kelvin_bei)
        .function("kelvin_ker", kelvin_ker)
        .function("kelvin_kei", kelvin_kei)
        .function("struve_h", struve_h)
        .function("struve_l", struve_l)
        .function("hypergeom_1f1", hypergeom_1f1)
        .function("hypergeom_u", hypergeom_u)
        .function("hypergeom_2f1", hypergeom_2f1)
        .function("agm", agm)
        .function("carlson_rc", carlson_rc)
        .function("carlson_rf", carlson_rf)
        .function("carlson_rd", carlson_rd)
        .function("carlson_rj", carlson_rj)
        .function("elliptic_k", elliptic_k)
        .function("elliptic_e", elliptic_e)
        .function("elliptic_f", elliptic_f)
        .function("elliptic_e_inc", elliptic_e_inc)
        .function("elliptic_pi", elliptic_pi)
        .function("elliptic_pi_inc", elliptic_pi_inc)
        .function("jacobi_theta", jacobi_theta,
                  or_any(small_int(1, 4)), or_any(reals(-10.0, 10.0)), or_any(reals(-1.0, 1.0)))
        .function("jacobi_elliptic", jacobi_elliptic)
        .function("parabolic_cylinder_u", parabolic_cylinder_u)
        .function("jacobi_poly", jacobi_poly)
        .function("gegenbauer_poly", gegenbauer_poly)
        .function("gen_laguerre_poly", gen_laguerre_poly)
        .function("chebyshev_v", chebyshev_v)
        .function("chebyshev_w", chebyshev_w)
        .function("dirichlet_eta", dirichlet_eta)
        .function("dirichlet_beta", dirichlet_beta)
        .function("riemann_zeta", riemann_zeta)
        .function("hurwitz_zeta", hurwitz_zeta)
        .function("dilog", dilog)
        .function("polylog", polylog)
        .function("clausen_2", clausen_2)
        .function("normal_cdf", normal_cdf)
        .function("normal_quantile", normal_quantile)
        .function("chi2_cdf", chi2_cdf)
        .function("student_t_cdf", student_t_cdf)
        .function("f_dist_cdf", f_dist_cdf)
        .function("debye", debye)
        .function("vector_norm_p", vector_norm_p)
        .function("complex_vector_norm_p", complex_vector_norm_p)
        .function("matrix_frobenius_norm", on_matrix(matrix_frobenius_norm), matrices())
        .function("matrix_norm_1", on_matrix(matrix_norm_1), matrices())
        .function("matrix_norm_inf", on_matrix(matrix_norm_inf), matrices())
        .function("legendre_q", legendre_q)
        .function("assoc_legendre_q", assoc_legendre_q)
        .function("sph_bessel_i", sph_bessel_i)
        .function("sph_bessel_k", sph_bessel_k)
        .function("sph_hankel_1", sph_hankel_1)
        .function("sph_hankel_2", sph_hankel_2)
        .function("bessel_j_integral", bessel_j_integral)
        .function("bessel_y0_integral", bessel_y0_integral)
        .function("bessel_i0_integral", bessel_i0_integral)
        .function("bessel_k0_integral", bessel_k0_integral)
        .function("bessel_j0_complement_integral", bessel_j0_complement_integral)
        .function("anger_j", anger_j)
        .function("weber_e", weber_e)
        .function("whittaker_m", whittaker_m)
        .function("whittaker_w", whittaker_w)
        .function("parabolic_cylinder_v", parabolic_cylinder_v)
        .function("parabolic_cylinder_d", parabolic_cylinder_d)
        .function("lerch_phi", lerch_phi)
        .function("hypergeom_pfq", hypergeom_pfq)
        .function("fermi_dirac", fermi_dirac)
        .function("bose_einstein", bose_einstein)
        .function("einstein", einstein)
        .function("sievert", sievert)
        .function("abramowitz_f", abramowitz_f)
        .function("jacobi_elliptic_ratio", jacobi_elliptic_ratio)
        .function("gammainc_p_inverse", gammainc_p_inverse)
        .function("betainc_inverse", betainc_inverse)
        .function("chi2_quantile", chi2_quantile)
        .function("student_t_quantile", student_t_quantile)
        .function("f_dist_quantile", f_dist_quantile)
        .function("coulomb_wave", coulomb_wave)
        .function("weierstrass_p", weierstrass_p)
        .function("weierstrass_p_prime", weierstrass_p_prime)
        .function("weierstrass_zeta", weierstrass_zeta)
        .function("weierstrass_sigma", weierstrass_sigma)
        .function("mathieu_a", mathieu_a)
        .function("mathieu_b", mathieu_b)
        .function("mathieu_ce", mathieu_ce)
        .function("mathieu_se", mathieu_se)
        .function("mathieu_mc1", mathieu_mc1)
        .function("mathieu_ms1", mathieu_ms1)
        .function("prolate_cv", prolate_cv)
        .function("oblate_cv", oblate_cv)
        .function("prolate_angular", prolate_angular,
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(-1.0, 1.0)))
        .function("oblate_angular", oblate_angular,
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(-1.0, 1.0)))
        .function("prolate_radial1", prolate_radial1,
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(1.0, 8.0)))
        .function("prolate_radial2", prolate_radial2,
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(1.0, 8.0)))
        .function("oblate_radial1", oblate_radial1,
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(0.0, 8.0)))
        .function("oblate_radial2", oblate_radial2,
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(0.0, 8.0)))
        .function("complex_gamma", complex_gamma)
        .function("complex_log_gamma", complex_log_gamma)
        .function("complex_digamma", complex_digamma)
        .function("complex_zeta", complex_zeta)
        .function("complex_polylog", complex_polylog)
        .function("complex_erf", complex_erf)
        .function("complex_erfc", complex_erfc)
        .function("complex_bessel_j", complex_bessel_j)
        .function("complex_bessel_y", complex_bessel_y)
        .function("complex_bessel_i", complex_bessel_i)
        .function("complex_bessel_k", complex_bessel_k)
        .function("complex_hankel_1", complex_hankel_1)
        .function("complex_hankel_2", complex_hankel_2)
        .function("complex_airy_ai", complex_airy_ai)
        .function("complex_airy_bi", complex_airy_bi)
        .function("complex_hypergeom_1f1", complex_hypergeom_1f1)
        .function("complex_hypergeom_2f1", complex_hypergeom_2f1)
        .function("complex_acot", complex_acot)
        .function("complex_asec", complex_asec)
        .function("complex_acsc", complex_acsc)
        .function("complex_acoth", complex_acoth)
        .function("complex_asech", complex_asech)
        .function("complex_acsch", complex_acsch)
        // Laws.
        .law("faddeeva_at_the_axis", faddeeva_at_the_axis, reals(-6.9, 6.9), magnitudes(-14.0, -9.0))
        .law("fresnel_is_erf", fresnel_is_erf, reals(-20.0, 20.0))
        .law("agm_is_homogeneous", agm_is_homogeneous, magnitudes(-3.0, 3.0), magnitudes(-3.0, 3.0),
             magnitudes(-290.0, 290.0))
        .law("jacobi_elliptic_squares", jacobi_elliptic_squares, reals(-10.0, 10.0), reals(0.0, 1.0))
        .law("spherical_harmonics_sum", spherical_harmonics_sum, small_int(0, 200),
             reals(0.0, std::numbers::pi), reals(-10.0, 10.0))
        .law("jacobi_poly_reflects", jacobi_poly_reflects, small_int(0, 15), reals(-8.0, 8.0),
             reals(-8.0, 8.0), reals(-1.0, 1.0))
        .law("jacobi_poly_is_defined", jacobi_poly_is_defined, small_int(0, 300), reals(-0.99, 3.0),
             reals(-0.99, 3.0), reals(-1.0, 1.0))
        .law("jacobi_poly_at_one", jacobi_poly_at_one, small_int(0, 15), reals(-8.0, 8.0),
             reals(-8.0, 8.0))
        .law("chebyshev_v_is_trigonometric", chebyshev_v_is_trigonometric, small_int(0, 60),
             reals(0.0, std::numbers::pi))
        .law("chebyshev_w_is_trigonometric", chebyshev_w_is_trigonometric, small_int(0, 60),
             reals(0.0, std::numbers::pi))
        .law("bessel_jy_wronskian", bessel_jy_wronskian, reals(0.0, 30.0), magnitudes(-2.0, 2.0))
        .law("bessel_ik_wronskian", bessel_ik_wronskian, reals(0.0, 30.0), magnitudes(-2.0, 2.0))
        .law("lambert_inverts", lambert_inverts, magnitudes(-10.0, 10.0))
        .law("gammainc_sums_to_one", gammainc_sums_to_one, magnitudes(-3.0, 3.0),
             magnitudes(-3.0, 3.0))
        .function("gammainc_tails", [](double a, double x) {
            return gammainc_tails(a, x).transform([](const TailPair& t) { return t.upper; });
        }, fuzz::any_real(), fuzz::any_real())
        .function("betainc_tails", [](double a, double b, double x) {
            return betainc_tails(a, b, x, 1.0 - x).transform([](const TailPair& t) { return t.upper; });
        }, fuzz::any_real(), fuzz::any_real(), reals(-0.1, 1.1))
        .function("betainc_ratio_tails", [](double a, double b, double r) {
            return betainc_ratio_tails(a, b, r, std::log(r)).transform(
                [](const TailPair& t) { return t.lower; });
        }, fuzz::any_real(), fuzz::any_real(), fuzz::any_real())
        .function("log_beta_function", log_beta_function)
        .law("gammainc_recurrence", gammainc_recurrence, magnitudes(-2.0, 9.0), reals(-6.0, 6.0))
        .law("betainc_recurrence", betainc_recurrence, magnitudes(-2.0, 9.0), magnitudes(-2.0, 9.0),
             reals(-6.0, 6.0))
        .law("log_beta_recurrence", log_beta_recurrence, magnitudes(-3.0, 12.0),
             magnitudes(-3.0, 12.0))
        .function("log_gamma_correction", [](double a) -> Result<double> {
            const double v = log_gamma_correction(a);
            if (std::isnan(v)) {
                return make_error<double>(MathError::domain_error);
            }
            return v;
        },
                  fuzz::any_real())
        .function("deviance_term", [](double y, double mu) { return deviance_term(y, mu, y - mu); },
                  magnitudes(-300.0, 300.0), magnitudes(-300.0, 300.0))
        .law("corrections_make_beta", corrections_make_beta, magnitudes(-3.0, 12.0),
             magnitudes(-3.0, 12.0))
        .law("legendre_relation", legendre_relation, reals(0.0, 1.0))
        .run();
}
