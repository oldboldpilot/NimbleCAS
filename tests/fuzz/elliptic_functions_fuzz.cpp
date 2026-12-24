// Fuzz tests for nimblecas.elliptic_functions (Code Policy Rule 76).
// The laws are the addition theorems, the elliptic integrals that these functions invert, quadrature and
// the homogeneity of the lattice; the implementation uses theta functions.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.quadrature;
import nimblecas.elliptic_integrals;
import nimblecas.elliptic_functions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

constexpr double kPi = std::numbers::pi;
const Complex kNone{std::nan(""), 0.0};

auto close(Complex a, Complex b, double tolerance, double floor = 0.0) -> bool {
    return std::abs(a - b) <= tolerance * std::max({std::abs(a), std::abs(b), floor});
}
auto verdict(bool holds, std::string_view what) -> fuzz::Verdict { return holds ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto jacobi(Complex u, Complex m) -> ComplexJacobi { return complex_jacobi_elliptic(u, m).value_or(ComplexJacobi{kNone, kNone, kNone}); }

// 22.8.1 - 22.8.3, with the denominators cleared.
auto addition(Complex u, Complex v, Complex m) -> fuzz::Verdict {
    const auto a = jacobi(u, m);
    const auto b = jacobi(v, m);
    const auto s = jacobi(u + v, m);
    const Complex bottom = 1.0 - m * a.sn * a.sn * b.sn * b.sn;
    const double size = (1.0 + std::norm(a.sn) + std::norm(a.cn) + std::norm(a.dn)) * (1.0 + std::norm(b.sn) + std::norm(b.cn) + std::norm(b.dn)) *
                        (1.0 + std::abs(m)) * (1.0 + std::norm(s.sn) + std::norm(s.cn) + std::norm(s.dn));
    if (!std::isfinite(size)) {
        return "no value";
    }
    return verdict(close(s.sn * bottom, a.sn * b.cn * b.dn + b.sn * a.cn * a.dn, 1e-13, size) &&
                       close(s.cn * bottom, a.cn * b.cn - a.sn * a.dn * b.sn * b.dn, 1e-13, size) &&
                       close(s.dn * bottom, a.dn * b.dn - m * a.sn * a.cn * b.sn * b.cn, 1e-13, size),
                   "an addition theorem");
}
// The reciprocal parameter 22.17: sn(u, m) = sn(k u, 1 / m) / k, cn(u, m) = dn(k u, 1 / m).
auto transformed(Complex u, Complex m) -> fuzz::Verdict {
    if (std::abs(m) < 0.01) {
        return fuzz::skip();
    }
    const Complex k = std::sqrt(m);
    const auto a = jacobi(u, m);
    const auto b = jacobi(k * u, 1.0 / m);
    // Jacobi's imaginary transformation 22.6.1: sn(iu, m) = i sc(u, 1 - m).
    const auto c = jacobi(Complex{0.0, 1.0} * u, 1.0 - m);
    const double size = (1.0 + std::abs(u)) * (1.0 + std::norm(a.sn) + std::norm(a.cn) + std::norm(a.dn)) * (1.0 + std::abs(m)) * (2.0 + 1.0 / std::abs(m)) * 10.0;
    const double other = size * (1.0 + std::norm(c.cn) + std::norm(c.sn));
    return verdict(close(a.sn * k, b.sn, 1e-14, size) && close(a.cn, b.dn, 1e-14, size) && close(c.sn * a.cn, Complex{0.0, 1.0} * a.sn, 1e-14, other),
                   "a change of the parameter");
}
auto ratios(Complex u, Complex m, std::int64_t which) -> fuzz::Verdict {
    const auto v = jacobi(u, m);
    const std::array tops{Complex{1.0}, Complex{1.0}, Complex{1.0}, v.sn, v.sn, v.cn, v.cn, v.dn, v.dn};
    const std::array bottoms{v.sn, v.cn, v.dn, v.cn, v.dn, v.dn, v.sn, v.sn, v.cn};
    const auto i = static_cast<std::size_t>(which);
    const auto got = complex_jacobi_ratio(static_cast<JacobiRatio>(which), u, m);
    return verdict(bottoms[i] == Complex{} ? !got : close(got.value_or(kNone), tops[i] / bottoms[i], 1e-14), "a quotient");
}
// The real functions of nimblecas.special come from a descending transformation.
auto real_line(double u, double m) -> fuzz::Verdict {
    const auto other = jacobi_elliptic(u, m);
    const auto v = jacobi(u, m);
    return verdict(other && close(v.sn, other->sn, 1e-12, 1.0) && close(v.cn, other->cn, 1e-12, 1.0) && close(v.dn, other->dn, 1e-12, 1.0), "the real functions");
}
auto amplitude(double phi, double m) -> fuzz::Verdict {
    // am inverts F, which is increasing.
    const auto f = elliptic_f(phi, m);
    if (!f) {
        return fuzz::skip();
    }
    // dn = d am / du is at most max(1, k').
    return verdict(close(jacobi_amplitude(*f, m).value_or(kNone.real()), phi, 1e-13, 1.0 + std::abs(*f) * std::sqrt(1.0 + std::abs(m))), "am(F(phi)) = phi");
}
auto epsilon(double phi, double m) -> fuzz::Verdict {
    const auto f = elliptic_f(phi, m);
    const auto e = elliptic_e_inc(phi, m);
    if (!f || !e) {
        return fuzz::skip();
    }
    const double size = (1.0 + std::abs(*f)) * (1.0 + std::abs(m));
    return verdict(close(jacobi_epsilon(*f, m).value_or(kNone), *e, 1e-13, size), "epsilon(F(phi)) = E(phi)");
}
// 22.16.22 and 22.16.28: addition theorems for epsilon and zeta, and E / K between them.
auto zeta(Complex u, Complex v, Complex m) -> fuzz::Verdict {
    const auto a = jacobi(u, m);
    const auto b = jacobi(v, m);
    const auto s = jacobi(u + v, m);
    const Complex product = m * a.sn * b.sn * s.sn;
    const auto e = [&](Complex w) { return jacobi_epsilon(w, m).value_or(kNone); };
    const auto z = [&](Complex w) { return jacobi_zeta(w, m).value_or(kNone); };
    const double size = 1.0 + std::norm(a.sn) + std::norm(b.sn) + std::norm(s.sn) + std::norm(a.dn) + std::norm(b.dn) + std::norm(s.dn);
    const double all = size * size * (1.0 + std::abs(m)) + std::abs(e(u)) + std::abs(e(v)) + std::abs(z(u)) + std::abs(z(v));
    if (!close(e(u + v), e(u) + e(v) - product, 1e-13, all) || !close(z(u + v), z(u) + z(v) - product, 1e-13, all)) {
        return "an addition theorem";
    }
    if (m == Complex{1.0}) {
        return verdict(close(e(u), std::tanh(u), 1e-13, all) && close(z(u), std::tanh(u), 1e-13, all), "K is infinite");
    }
    const auto k = complex_elliptic_k(m);
    const auto complete = complex_elliptic_e(m);
    return verdict(k && complete && close(e(u) - z(u), *complete / *k * u, 1e-13, all), "E / K");
}

// A lattice with tau in the upper half plane, from a half period, |tau| and an angle.
auto lattice(Complex omega, Complex tau) -> WeierstrassLattice { return {omega, omega * tau}; }

auto roots(Complex omega, Complex tau) -> fuzz::Verdict {
    const auto l = lattice(omega, tau);
    const auto r = lattice_roots(l);
    const auto g = lattice_invariants(l);
    if (!r || !g) {
        return "no value";
    }
    const double size = std::abs(r->e1) + std::abs(r->e2) + std::abs(r->e3);
    // omega tau is rounded, and the invariants change by |tau| / Im tau times that.
    const double loss = 1e-13 * (1.0 + std::norm(tau) / (tau.imag() * tau.imag()));
    const auto p = [&](Complex z) { return complex_weierstrass_p(z, l).value_or(kNone); };
    const double steep = size + 1.0 / std::norm(omega);
    if (!close(r->e1 + r->e2 + r->e3, 0.0, 1e-14, size) || !close(-4.0 * (r->e1 * r->e2 + r->e2 * r->e3 + r->e3 * r->e1), g->g2, 1e-13, size * size) ||
        !close(4.0 * r->e1 * r->e2 * r->e3, g->g3, 1e-13, size * size * size)) {
        return "the symmetric functions of the roots";
    }
    return verdict(close(p(l.omega1), r->e1, loss, steep) && close(p(l.omega3), r->e3, loss, steep) && close(p(l.omega1 + l.omega3), r->e2, loss, steep),
                   "the values at the half periods");
}
auto back(Complex g2, Complex g3) -> fuzz::Verdict {
    const auto l = lattice_from_invariants({g2, g3});
    if (!l) {
        return verdict(std::abs(g2 * g2 * g2 - 27.0 * g3 * g3) <= 1e-12 * std::norm(g3), "no lattice");
    }
    const auto g = lattice_invariants(*l);
    const Complex tau = l->omega3 / l->omega1;
    if (!(std::abs(tau.real()) <= 0.5 + 1e-14) || !(std::abs(tau) >= 1.0 - 1e-14) || !(tau.imag() > 0.0)) {
        return "not reduced";
    }
    const double size = std::pow(std::abs(l->omega1), -4) * 100.0 * std::abs(tau);
    return verdict(g && close(g->g2, g2, 1e-14, size) && close(g->g3, g3, 1e-14, size * std::pow(std::abs(l->omega1), -2)), "the invariants of the lattice");
}
// p'^2 = 4 p^3 - g2 p - g3, and the addition theorems 23.10.1 - 23.10.3.
auto weierstrass(Complex x, Complex y, Complex omega, Complex tau) -> fuzz::Verdict {
    const auto l = lattice(omega, tau);
    const Complex u = 2.0 * omega * (x.real() + x.imag() * tau);
    const Complex v = 2.0 * omega * (y.real() + y.imag() * tau);
    const auto p = [&](Complex z) { return complex_weierstrass_p(z, l).value_or(kNone); };
    const auto d = [&](Complex z) { return complex_weierstrass_p_prime(z, l).value_or(kNone); };
    const auto z = [&](Complex w) { return complex_weierstrass_zeta(w, l).value_or(kNone); };
    const auto s = [&](Complex w) { return complex_weierstrass_sigma(w, l).value_or(kNone); };
    const auto g = lattice_invariants(l).value_or(ComplexInvariants{kNone, kNone});
    if (x == Complex{}) {
        return verdict(!complex_weierstrass_p(u, l) && !complex_weierstrass_p_prime(u, l) && !complex_weierstrass_zeta(u, l) && s(u) == Complex{}, "at 0");
    }
    if (!complex_weierstrass_p(u, l)) {
        return verdict(x == Complex{std::round(x.real()), std::round(x.imag())}, "no value away from the poles");
    }
    const double unit = 1.0 / std::abs(omega);
    const double cube = std::pow(std::abs(p(u)), 3) + std::abs(g.g2 * p(u)) + std::abs(g.g3);
    if (!close(d(u) * d(u), 4.0 * p(u) * p(u) * p(u) - g.g2 * p(u) - g.g3, 1e-13, 10.0 * cube)) {
        return "the differential equation";
    }
    // Away from the poles, where the rounding of u + v counts.
    const double largest = unit * (3.0 + std::abs(tau));
    for (const Complex w : {u, v, u + v, u - v}) {
        if (!(std::abs(p(w)) < 1e3 * largest * largest)) {
            return fuzz::skip();
        }
    }
    const Complex top = d(u) - d(v);
    const Complex bottom = p(u) - p(v);
    const double scale = std::pow(largest, 4) * 1e4 * (1.0 + std::norm(bottom) / std::pow(largest, 4));
    if (!close((p(u + v) + p(u) + p(v)) * bottom * bottom, top * top / 4.0, 1e-12, scale * largest * largest) ||
        !close((z(u + v) - z(u) - z(v)) * bottom, top / 2.0, 1e-12, scale / largest)) {
        return "an addition theorem";
    }
    const Complex product = s(u + v) * s(u - v);
    const Complex want = -s(u) * s(u) * s(v) * s(v) * bottom;
    return verdict(!std::isfinite(std::norm(want)) || close(product, want, 1e-11, std::norm(s(u) * s(v)) * largest * largest), "sigma");
}
// 23.10.17 - 23.10.22.
auto homogeneous(Complex x, Complex omega, Complex tau, double power) -> fuzz::Verdict {
    // u = 2 a omega_1 + 2 b omega_3; a pole for whole a and b.
    const double b_of_u = x.imag() / tau.imag();
    const double a_of_u = x.real() - b_of_u * tau.real();
    const bool pole = std::abs(a_of_u - std::round(a_of_u)) < 1e-12 && std::abs(b_of_u - std::round(b_of_u)) < 1e-12;
    const double c = std::exp2(std::round(power));
    const auto a = lattice(omega, tau);
    const WeierstrassLattice b{a.omega1 * c, a.omega3 * c};
    const Complex u = 2.0 * omega * x;
    const auto same = [pole](const Result<Complex>& p, const Result<Complex>& q, double factor) { return zip_results(p, q).transform([&](const auto& v) { return close(std::get<0>(v) * factor, std::get<1>(v), 1e-15); }).value_or(pole && p == q); };
    return verdict(same(complex_weierstrass_p(u, a), complex_weierstrass_p(u * c, b), 1.0 / (c * c)) &&
                       same(complex_weierstrass_p_prime(u, a), complex_weierstrass_p_prime(u * c, b), 1.0 / (c * c * c)) &&
                       same(complex_weierstrass_zeta(u, a), complex_weierstrass_zeta(u * c, b), 1.0 / c) &&
                       same(complex_weierstrass_sigma(u, a), complex_weierstrass_sigma(u * c, b), c),
                   "homogeneity");
}
// The second derivative of log sigma is -p: central differences tie the three functions.
auto differentiated(Complex x, Complex omega, Complex tau) -> fuzz::Verdict {
    const auto l = lattice(omega, tau);
    const Complex u = 2.0 * omega * (0.3 + 0.2 * x.real() + (0.3 + 0.2 * x.imag()) * tau);
    const Complex h = omega * 1e-3 * std::min(1.0, tau.imag());
    const auto z = [&](Complex w) { return complex_weierstrass_zeta(w, l).value_or(kNone); };
    const auto p = [&](Complex w) { return complex_weierstrass_p(w, l).value_or(kNone); };
    const auto s = [&](Complex w) { return complex_weierstrass_sigma(w, l).value_or(kNone); };
    const double unit = std::pow(1.0 / (std::abs(omega) * std::min(1.0, tau.imag())), 2) * (1.0 + std::norm(tau));
    return verdict(close((z(u - h) - z(u + h)) / (2.0 * h), p(u), 1e-3, unit) &&
                       close((s(u + h) / s(u) - s(u - h) / s(u)) / (2.0 * h), z(u), 1e-2, std::sqrt(unit) * (1.0 + std::norm(z(u)) / unit)),
                   "a derivative");
}

}  // namespace

auto main() -> int {
    const auto u = fuzz::complex_of(fuzz::reals(-2.5, 2.5), fuzz::reals(-1.5, 1.5));
    const auto m = fuzz::mixed(fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::reals(-3.0, 3.0)), fuzz::one_of(std::vector{Complex{0.0}, Complex{1.0}, Complex{0.5}, Complex{-1.0}, Complex{2.0}, Complex{1.0 - 1e-12}, Complex{1e-12}}), 0.2);
    const auto unit = fuzz::reals(0.0, 1.0);
    const auto omega = fuzz::complex_of(fuzz::reals(0.3, 2.0), fuzz::reals(-2.0, 2.0));
    const auto tau = fuzz::complex_of(fuzz::reals(-1.5, 1.5), fuzz::mapped(fuzz::reals(-1.2, 1.0), [](double v) { return std::exp(v); }));
    const auto cell = fuzz::complex_of(fuzz::reals(-1.4, 1.4), fuzz::reals(-1.4, 1.4));
    const auto g = fuzz::complex_of(fuzz::reals(-20.0, 20.0), fuzz::reals(-20.0, 20.0));
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    return fuzz::Suite("fuzz: nimblecas.elliptic_functions", 300)
        .function("complex_jacobi_elliptic", addition, u, u, m)
        .function("complex_jacobi_elliptic", transformed, u, m)
        .function("complex_jacobi_elliptic", real_line, fuzz::reals(-8.0, 8.0), unit)
        .function("complex_jacobi_elliptic", complex_jacobi_elliptic, fuzz::mixed(u, any, 0.3), fuzz::mixed(m, any, 0.3))
        .function("complex_jacobi_ratio", ratios, u, m, fuzz::integers(0, 8))
        .function("jacobi_amplitude", amplitude, fuzz::reals(-9.0, 9.0), fuzz::reals(-5.0, 0.999))
        .function("jacobi_epsilon", epsilon, fuzz::reals(-9.0, 9.0), fuzz::reals(-5.0, 0.999))
        .function("jacobi_epsilon", zeta, u, u, m)
        .function("jacobi_zeta", zeta, u, u, m)
        .function("lattice_invariants", roots, omega, tau)
        .function("lattice_roots", roots, omega, tau)
        .function("lattice_from_invariants", back, g, g)
        .function("complex_weierstrass_p", weierstrass, cell, cell, omega, tau)
        .function("complex_weierstrass_p_prime", homogeneous, u, omega, tau, fuzz::reals(-20.0, 20.0))
        .function("complex_weierstrass_zeta", differentiated, fuzz::complex_of(unit, unit), omega, tau)
        .function("complex_weierstrass_sigma", weierstrass, cell, cell, omega, tau)
        .run();
}
