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
auto on_matrix(F f) {
    return [f](const Matrix& m) { return f(m.data, m.rows, m.cols); };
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
        .function("lambert_w", static_cast<auto (*)(std::int64_t, std::complex<double>) -> Result<std::complex<double>>>(&lambert_w))
        .function("lambert_w0", static_cast<auto (*)(double) -> Result<double>>(&lambert_w0))
        .function("lambert_wm1", static_cast<auto (*)(double) -> Result<double>>(&lambert_wm1))
        .function("wright_omega #1", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&wright_omega))
        .function("wright_omega #2", static_cast<auto (*)(double) -> Result<double>>(&wright_omega))
        .function("e1", static_cast<auto (*)(double) -> Result<double>>(&e1))
        .function("ei", static_cast<auto (*)(double) -> Result<double>>(&ei))
        .function("en", static_cast<auto (*)(int, double) -> Result<double>>(&en))
        .function("li", static_cast<auto (*)(double) -> Result<double>>(&li))
        .function("si", static_cast<auto (*)(double) -> Result<double>>(&si))
        .function("ci", static_cast<auto (*)(double) -> Result<double>>(&ci))
        .function("shi", static_cast<auto (*)(double) -> Result<double>>(&shi))
        .function("chi", static_cast<auto (*)(double) -> Result<double>>(&chi))
        .function("digamma", static_cast<auto (*)(double) -> Result<double>>(&digamma))
        .function("polygamma", static_cast<auto (*)(int, double) -> Result<double>>(&polygamma))
        .function("beta", static_cast<auto (*)(double, double) -> Result<double>>(&beta))
        .function("gammainc_p", static_cast<auto (*)(double, double) -> Result<double>>(&gammainc_p))
        .function("gammainc_q", static_cast<auto (*)(double, double) -> Result<double>>(&gammainc_q))
        .function("betainc", static_cast<auto (*)(double, double, double) -> Result<double>>(&betainc))
        .function("pochhammer", static_cast<auto (*)(double, int) -> Result<double>>(&pochhammer))
        .function("barnes_g", static_cast<auto (*)(double) -> Result<double>>(&barnes_g))
        .function("erfi", static_cast<auto (*)(double) -> Result<double>>(&erfi))
        .function("erfcx", static_cast<auto (*)(double) -> Result<double>>(&erfcx))
        .function("dawson", static_cast<auto (*)(double) -> Result<double>>(&dawson))
        .function("fresnel_c", static_cast<auto (*)(double) -> Result<double>>(&fresnel_c))
        .function("fresnel_s", static_cast<auto (*)(double) -> Result<double>>(&fresnel_s))
        .function("faddeeva_w", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&faddeeva_w))
        .function("voigt_profile", static_cast<auto (*)(double, double, double) -> Result<double>>(&voigt_profile))
        .function("assoc_legendre_p", static_cast<auto (*)(int, int, double) -> Result<double>>(&assoc_legendre_p))
        .function("legendre_p_gen", static_cast<auto (*)(double, double) -> Result<double>>(&legendre_p_gen))
        .function("spherical_harmonic", static_cast<auto (*)(int, int, double, double) -> Result<std::complex<double>>>(&spherical_harmonic))
        .function("bessel_j", static_cast<auto (*)(double, double) -> Result<double>>(&bessel_j))
        .function("bessel_y", static_cast<auto (*)(double, double) -> Result<double>>(&bessel_y))
        .function("bessel_i", static_cast<auto (*)(double, double) -> Result<double>>(&bessel_i))
        .function("bessel_k", static_cast<auto (*)(double, double) -> Result<double>>(&bessel_k))
        .function("hankel_1", static_cast<auto (*)(double, double) -> Result<std::complex<double>>>(&hankel_1))
        .function("hankel_2", static_cast<auto (*)(double, double) -> Result<std::complex<double>>>(&hankel_2))
        .function("sph_bessel_j", static_cast<auto (*)(int, double) -> Result<double>>(&sph_bessel_j))
        .function("sph_bessel_y", static_cast<auto (*)(int, double) -> Result<double>>(&sph_bessel_y))
        .function("airy_ai", static_cast<auto (*)(double) -> Result<double>>(&airy_ai))
        .function("airy_bi", static_cast<auto (*)(double) -> Result<double>>(&airy_bi))
        .function("airy_ai_prime", static_cast<auto (*)(double) -> Result<double>>(&airy_ai_prime))
        .function("airy_bi_prime", static_cast<auto (*)(double) -> Result<double>>(&airy_bi_prime))
        .function("kelvin_ber", static_cast<auto (*)(double) -> Result<double>>(&kelvin_ber))
        .function("kelvin_bei", static_cast<auto (*)(double) -> Result<double>>(&kelvin_bei))
        .function("kelvin_ker", static_cast<auto (*)(double) -> Result<double>>(&kelvin_ker))
        .function("kelvin_kei", static_cast<auto (*)(double) -> Result<double>>(&kelvin_kei))
        .function("struve_h", static_cast<auto (*)(double, double) -> Result<double>>(&struve_h))
        .function("struve_l", static_cast<auto (*)(double, double) -> Result<double>>(&struve_l))
        .function("hypergeom_1f1", static_cast<auto (*)(double, double, double) -> Result<double>>(&hypergeom_1f1))
        .function("hypergeom_u", static_cast<auto (*)(double, double, double) -> Result<double>>(&hypergeom_u))
        .function("hypergeom_2f1", static_cast<auto (*)(double, double, double, double) -> Result<double>>(&hypergeom_2f1))
        .function("agm", static_cast<auto (*)(double, double) -> Result<double>>(&agm))
        .function("carlson_rc", static_cast<auto (*)(double, double) -> Result<double>>(&carlson_rc))
        .function("carlson_rf", static_cast<auto (*)(double, double, double) -> Result<double>>(&carlson_rf))
        .function("carlson_rd", static_cast<auto (*)(double, double, double) -> Result<double>>(&carlson_rd))
        .function("carlson_rj", static_cast<auto (*)(double, double, double, double) -> Result<double>>(&carlson_rj))
        .function("elliptic_k", static_cast<auto (*)(double) -> Result<double>>(&elliptic_k))
        .function("elliptic_e", static_cast<auto (*)(double) -> Result<double>>(&elliptic_e))
        .function("elliptic_f", static_cast<auto (*)(double, double) -> Result<double>>(&elliptic_f))
        .function("elliptic_e_inc", static_cast<auto (*)(double, double) -> Result<double>>(&elliptic_e_inc))
        .function("elliptic_pi", static_cast<auto (*)(double, double) -> Result<double>>(&elliptic_pi))
        .function("elliptic_pi_inc", static_cast<auto (*)(double, double, double) -> Result<double>>(&elliptic_pi_inc))
        .function("jacobi_theta", static_cast<auto (*)(int, double, double) -> Result<double>>(&jacobi_theta),
                  or_any(small_int(1, 4)), or_any(reals(-10.0, 10.0)), or_any(reals(-1.0, 1.0)))
        .function("jacobi_elliptic", static_cast<auto (*)(double, double) -> Result<JacobiElliptic>>(&jacobi_elliptic))
        .function("parabolic_cylinder_u", static_cast<auto (*)(double, double) -> Result<double>>(&parabolic_cylinder_u))
        .function("jacobi_poly", static_cast<auto (*)(int, double, double, double) -> Result<double>>(&jacobi_poly))
        .function("gegenbauer_poly", static_cast<auto (*)(int, double, double) -> Result<double>>(&gegenbauer_poly))
        .function("gen_laguerre_poly", static_cast<auto (*)(int, double, double) -> Result<double>>(&gen_laguerre_poly))
        .function("chebyshev_v", static_cast<auto (*)(int, double) -> Result<double>>(&chebyshev_v))
        .function("chebyshev_w", static_cast<auto (*)(int, double) -> Result<double>>(&chebyshev_w))
        .function("dirichlet_eta", static_cast<auto (*)(double) -> Result<double>>(&dirichlet_eta))
        .function("dirichlet_beta", static_cast<auto (*)(double) -> Result<double>>(&dirichlet_beta))
        .function("riemann_zeta", static_cast<auto (*)(double) -> Result<double>>(&riemann_zeta))
        .function("hurwitz_zeta", static_cast<auto (*)(double, double) -> Result<double>>(&hurwitz_zeta))
        .function("dilog", static_cast<auto (*)(double) -> Result<double>>(&dilog))
        .function("polylog", static_cast<auto (*)(int, double) -> Result<double>>(&polylog))
        .function("clausen_2", static_cast<auto (*)(double) -> Result<double>>(&clausen_2))
        .function("normal_cdf", static_cast<auto (*)(double) -> Result<double>>(&normal_cdf))
        .function("normal_quantile", static_cast<auto (*)(double) -> Result<double>>(&normal_quantile))
        .function("chi2_cdf", static_cast<auto (*)(double, double) -> Result<double>>(&chi2_cdf))
        .function("student_t_cdf", static_cast<auto (*)(double, double) -> Result<double>>(&student_t_cdf))
        .function("f_dist_cdf", static_cast<auto (*)(double, double, double) -> Result<double>>(&f_dist_cdf))
        .function("debye", static_cast<auto (*)(int, double) -> Result<double>>(&debye))
        .function("vector_norm_p", static_cast<auto (*)(std::span<const double>, double) -> Result<double>>(&vector_norm_p))
        .function("complex_vector_norm_p", static_cast<auto (*)(std::span<const std::complex<double>>, double) -> Result<double>>(&complex_vector_norm_p))
        .function("matrix_frobenius_norm", on_matrix(&matrix_frobenius_norm), matrices())
        .function("matrix_norm_1", on_matrix(&matrix_norm_1), matrices())
        .function("matrix_norm_inf", on_matrix(&matrix_norm_inf), matrices())
        .function("legendre_q", static_cast<auto (*)(int, double) -> Result<double>>(&legendre_q))
        .function("assoc_legendre_q", static_cast<auto (*)(int, int, double) -> Result<double>>(&assoc_legendre_q))
        .function("sph_bessel_i", static_cast<auto (*)(int, double) -> Result<double>>(&sph_bessel_i))
        .function("sph_bessel_k", static_cast<auto (*)(int, double) -> Result<double>>(&sph_bessel_k))
        .function("sph_hankel_1", static_cast<auto (*)(int, double) -> Result<std::complex<double>>>(&sph_hankel_1))
        .function("sph_hankel_2", static_cast<auto (*)(int, double) -> Result<std::complex<double>>>(&sph_hankel_2))
        .function("bessel_j_integral", static_cast<auto (*)(double, double) -> Result<double>>(&bessel_j_integral))
        .function("bessel_y0_integral", static_cast<auto (*)(double) -> Result<double>>(&bessel_y0_integral))
        .function("bessel_i0_integral", static_cast<auto (*)(double) -> Result<double>>(&bessel_i0_integral))
        .function("bessel_k0_integral", static_cast<auto (*)(double) -> Result<double>>(&bessel_k0_integral))
        .function("bessel_j0_complement_integral", static_cast<auto (*)(double) -> Result<double>>(&bessel_j0_complement_integral))
        .function("anger_j", static_cast<auto (*)(double, double) -> Result<double>>(&anger_j))
        .function("weber_e", static_cast<auto (*)(double, double) -> Result<double>>(&weber_e))
        .function("whittaker_m", static_cast<auto (*)(double, double, double) -> Result<double>>(&whittaker_m))
        .function("whittaker_w", static_cast<auto (*)(double, double, double) -> Result<double>>(&whittaker_w))
        .function("parabolic_cylinder_v", static_cast<auto (*)(double, double) -> Result<double>>(&parabolic_cylinder_v))
        .function("parabolic_cylinder_d", static_cast<auto (*)(double, double) -> Result<double>>(&parabolic_cylinder_d))
        .function("lerch_phi", static_cast<auto (*)(double, double, double) -> Result<double>>(&lerch_phi))
        .function("hypergeom_pfq", static_cast<auto (*)(std::span<const double>, std::span<const double>, double) -> Result<double>>(&hypergeom_pfq))
        .function("fermi_dirac", static_cast<auto (*)(double, double) -> Result<double>>(&fermi_dirac))
        .function("bose_einstein", static_cast<auto (*)(double, double) -> Result<double>>(&bose_einstein))
        .function("einstein", static_cast<auto (*)(int, double) -> Result<double>>(&einstein))
        .function("sievert", static_cast<auto (*)(double, double) -> Result<double>>(&sievert))
        .function("abramowitz_f", static_cast<auto (*)(int, double) -> Result<double>>(&abramowitz_f))
        .function("jacobi_elliptic_ratio", static_cast<auto (*)(JacobiRatio, double, double) -> Result<double>>(&jacobi_elliptic_ratio))
        .function("gammainc_p_inverse", static_cast<auto (*)(double, double) -> Result<double>>(&gammainc_p_inverse))
        .function("betainc_inverse", static_cast<auto (*)(double, double, double) -> Result<double>>(&betainc_inverse))
        .function("chi2_quantile", static_cast<auto (*)(double, double) -> Result<double>>(&chi2_quantile))
        .function("student_t_quantile", static_cast<auto (*)(double, double) -> Result<double>>(&student_t_quantile))
        .function("f_dist_quantile", static_cast<auto (*)(double, double, double) -> Result<double>>(&f_dist_quantile))
        .function("coulomb_wave", static_cast<auto (*)(int, double, double) -> Result<CoulombWave>>(&coulomb_wave))
        .function("weierstrass_p", static_cast<auto (*)(double, WeierstrassInvariants) -> Result<double>>(&weierstrass_p))
        .function("weierstrass_p_prime", static_cast<auto (*)(double, WeierstrassInvariants) -> Result<double>>(&weierstrass_p_prime))
        .function("weierstrass_zeta", static_cast<auto (*)(double, WeierstrassInvariants) -> Result<double>>(&weierstrass_zeta))
        .function("weierstrass_sigma", static_cast<auto (*)(double, WeierstrassInvariants) -> Result<double>>(&weierstrass_sigma))
        .function("mathieu_a", static_cast<auto (*)(int, double) -> Result<double>>(&mathieu_a))
        .function("mathieu_b", static_cast<auto (*)(int, double) -> Result<double>>(&mathieu_b))
        .function("mathieu_ce", static_cast<auto (*)(int, double, double) -> Result<double>>(&mathieu_ce))
        .function("mathieu_se", static_cast<auto (*)(int, double, double) -> Result<double>>(&mathieu_se))
        .function("mathieu_mc1", static_cast<auto (*)(int, double, double) -> Result<double>>(&mathieu_mc1))
        .function("mathieu_ms1", static_cast<auto (*)(int, double, double) -> Result<double>>(&mathieu_ms1))
        .function("prolate_cv", static_cast<auto (*)(SpheroidalIndex, double) -> Result<double>>(&prolate_cv))
        .function("oblate_cv", static_cast<auto (*)(SpheroidalIndex, double) -> Result<double>>(&oblate_cv))
        .function("prolate_angular", static_cast<auto (*)(SpheroidalIndex, double, double) -> Result<double>>(&prolate_angular),
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(-1.0, 1.0)))
        .function("oblate_angular", static_cast<auto (*)(SpheroidalIndex, double, double) -> Result<double>>(&oblate_angular),
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(-1.0, 1.0)))
        .function("prolate_radial1", static_cast<auto (*)(SpheroidalIndex, double, double) -> Result<double>>(&prolate_radial1),
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(1.0, 8.0)))
        .function("prolate_radial2", static_cast<auto (*)(SpheroidalIndex, double, double) -> Result<double>>(&prolate_radial2),
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(1.0, 8.0)))
        .function("oblate_radial1", static_cast<auto (*)(SpheroidalIndex, double, double) -> Result<double>>(&oblate_radial1),
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(0.0, 8.0)))
        .function("oblate_radial2", static_cast<auto (*)(SpheroidalIndex, double, double) -> Result<double>>(&oblate_radial2),
                  spheroidal_indices(), or_any(reals(0.0, 20.0)), or_any(reals(0.0, 8.0)))
        .function("complex_gamma", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_gamma))
        .function("complex_log_gamma", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_log_gamma))
        .function("complex_digamma", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_digamma))
        .function("complex_zeta", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_zeta))
        .function("complex_polylog", static_cast<auto (*)(int, std::complex<double>) -> Result<std::complex<double>>>(&complex_polylog))
        .function("complex_erf", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_erf))
        .function("complex_erfc", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_erfc))
        .function("complex_bessel_j", static_cast<auto (*)(double, std::complex<double>) -> Result<std::complex<double>>>(&complex_bessel_j))
        .function("complex_bessel_y", static_cast<auto (*)(double, std::complex<double>) -> Result<std::complex<double>>>(&complex_bessel_y))
        .function("complex_bessel_i", static_cast<auto (*)(double, std::complex<double>) -> Result<std::complex<double>>>(&complex_bessel_i))
        .function("complex_bessel_k", static_cast<auto (*)(double, std::complex<double>) -> Result<std::complex<double>>>(&complex_bessel_k))
        .function("complex_hankel_1", static_cast<auto (*)(double, std::complex<double>) -> Result<std::complex<double>>>(&complex_hankel_1))
        .function("complex_hankel_2", static_cast<auto (*)(double, std::complex<double>) -> Result<std::complex<double>>>(&complex_hankel_2))
        .function("complex_airy_ai", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_airy_ai))
        .function("complex_airy_bi", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_airy_bi))
        .function("complex_hypergeom_1f1", static_cast<auto (*)(double, double, std::complex<double>) -> Result<std::complex<double>>>(&complex_hypergeom_1f1))
        .function("complex_hypergeom_2f1", static_cast<auto (*)(double, double, double, std::complex<double>) -> Result<std::complex<double>>>(&complex_hypergeom_2f1))
        .function("complex_acot", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_acot))
        .function("complex_asec", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_asec))
        .function("complex_acsc", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_acsc))
        .function("complex_acoth", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_acoth))
        .function("complex_asech", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_asech))
        .function("complex_acsch", static_cast<auto (*)(std::complex<double>) -> Result<std::complex<double>>>(&complex_acsch))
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
        .law("legendre_relation", legendre_relation, reals(0.0, 1.0))
        .run();
}
