// Fuzz tests for nimblecas.elliptic_integrals (Code Policy Rule 76).
// The laws are the definitions, by adaptive quadrature, and identities that the implementation does
// not use: Legendre's relation, homogeneity, and the special cases of R_{-a}.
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

auto close(Complex a, Complex b, double tolerance, double floor = 0.0) -> bool {
    return std::abs(a - b) <= tolerance * std::max({std::abs(a), std::abs(b), floor});
}
auto fails(Complex a, Complex b, std::string_view what) -> fuzz::Verdict {
    return std::format("{}: {} against {}", what, fuzz::show(a), fuzz::show(b));
}
auto got(const Result<Complex>& r) -> Complex { return r.value_or(Complex{std::nan("")}); }
auto got(const Result<double>& r) -> double { return r.value_or(std::nan("")); }
constexpr double kPi = std::numbers::pi;

// Any order of the arguments, the reflection, and homogeneity by a power of 4.
auto symmetric(Complex x, Complex y, Complex z, Complex p, std::int64_t power) -> fuzz::Verdict {
    const double scale = std::ldexp(1.0, static_cast<int>(2 * power));
    const double root = std::ldexp(1.0, static_cast<int>(power));
    const auto rf = complex_carlson_rf(x, y, z);
    if (!rf) {
        return fuzz::skip();
    }
    if (!close(got(complex_carlson_rf(z, x, y)), *rf, 1e-15) || !close(got(complex_carlson_rf(scale * x, scale * y, scale * z)) * root, *rf, 1e-15) ||
        !close(got(complex_carlson_rf(std::conj(x), std::conj(y), std::conj(z))), std::conj(*rf), 1e-15)) {
        return "R_F";
    }
    const Complex rg = got(complex_carlson_rg(x, y, z));
    if (!close(got(complex_carlson_rg(y, z, x)), rg, 1e-15) || !close(got(complex_carlson_rg(scale * x, scale * y, scale * z)), rg * root, 1e-15)) {
        return "R_G";
    }
    if (y == Complex{} || z == Complex{} || x == Complex{}) {
        return fuzz::pass();
    }
    // 19.21.9 and 19.21.10: x R_D(y, z, x) + .. = 3 R_F and x (y + z) R_D(y, z, x) + .. = 6 R_G.
    const Complex a = got(complex_carlson_rd(y, z, x));
    const Complex b = got(complex_carlson_rd(z, x, y));
    const Complex c = got(complex_carlson_rd(x, y, z));
    const double size = std::abs(x * a) + std::abs(y * b) + std::abs(z * c);
    if (!close(x * a + y * b + z * c, 3.0 * *rf, 1e-14, size)) {
        return "19.21.9";
    }
    const double large = std::abs(x * (y + z) * a) + std::abs(y * (x + z) * b) + std::abs(z * (x + y) * c);
    if (!close(x * (y + z) * a + y * (x + z) * b + z * (x + y) * c, 6.0 * rg, 1e-14, large)) {
        return "19.21.10";
    }
    if (!close(got(complex_carlson_rc(x, y)), got(complex_carlson_rf(x, y, y)), 1e-15)) {
        return "R_C";
    }
    const Complex rj = got(complex_carlson_rj({std::abs(x.real()), x.imag()}, y.real() < 0.0 ? -y : y, 1.0, std::abs(p) + 0.1));
    return fuzz::sound(rj) ? fuzz::pass() : fuzz::Verdict{"R_J refused"};
}
// The integrals over t with s = t / (1 + t), as real functions of positive arguments.
auto real_quadrature(double x, double y, double z, double p) -> fuzz::Verdict {
    const auto integral = [&](const std::function<double(double)>& f) {
        return integrate_adaptive([&](double u) { return f(std::exp(u)) * std::exp(u); }, -80.0, 80.0,
                                  {.absolute = 0.0, .relative = 1e-11, .breakpoints = {-10.0, -5.0, 0.0, 5.0, 10.0}})
            .transform([](const auto& r) { return r.value; });
    };
    const auto s = [&](double t) { return std::sqrt((t + x) * (t + y) * (t + z)); };
    const auto j = integral([&](double t) { return 1.5 / (s(t) * (t + p)); });
    const auto g = integral([&](double t) { return 0.25 * t / s(t) * (x / (t + x) + y / (t + y) + z / (t + z)); });
    if (!j || !g) {
        return fuzz::skip();
    }
    const double rj = complex_carlson_rj(x, y, z, p).value_or(Complex{}).real();
    if (!close(rj, *j, 1e-9) || !close(rj, got(carlson_rj(x, y, z, p)), 1e-13)) {
        return fails(rj, *j, "R_J");
    }
    if (!close(got(carlson_rg(x, y, z)), *g, 1e-9)) {
        return fails(got(carlson_rg(x, y, z)), *g, "R_G");
    }
    // 19.16.12 - 19.16.13 and 19.16.15: R_F, R_D and R_J as cases of R_{-a}.
    const double f = got(carlson_r(0.5, std::array{0.5, 0.5, 0.5}, std::array{x, y, z}));
    const double d = got(carlson_r(1.5, std::array{0.5, 0.5, 1.5}, std::array{x, y, z}));
    const double e = got(carlson_r(1.5, std::array{0.5, 0.5, 0.5, 1.0}, std::array{x, y, z, p}));
    const double h = got(carlson_r(-0.5 + 1.0, std::array{0.5, 1.5}, std::array{x, y}));
    return close(f, got(carlson_rf(x, y, z)), 1e-13) && close(d, got(carlson_rd(x, y, z)), 1e-13) && close(e, rj, 1e-13) &&
                   close(h, got(carlson_r(0.5, std::array{0.5, 0.25, 1.25}, std::array{x, y, y})), 1e-13)
               ? fuzz::pass()
               : fuzz::Verdict{"R_{-a}"};
}
// Principal values: the function of p is the limit from both sides of the residue, 19.20.14 in the
// other direction: R_J(x, y, z, p) + R_J(x, y, z, q) with (p - x)(q - x) = (y - x)(z - x), 19.21.12.
auto principal(double x, double y, double z, double q) -> fuzz::Verdict {
    // With x the least argument, q - x < 0 gives p - x < 0; both are negative when -q is large.
    const double low = std::min({x, y, z});
    const double high = std::max({x, y, z});
    const double middle = x + y + z - low - high;
    const double p1 = -q;
    const double p2 = low + (middle - low) * (high - low) / (p1 - low);
    if (std::abs(p2) < 1e-3 || middle - low < 1e-3 || high - middle < 1e-3) {
        return fuzz::skip();
    }
    const Complex a = got(complex_carlson_rj(low, middle, high, p1));
    const Complex b = got(complex_carlson_rj(low, middle, high, p2));
    // xi = y z / x, eta = p q / x (19.21.13).
    const double xi = middle * high / low;
    const double eta = p1 * p2 / low;
    const Complex right = 3.0 * got(complex_carlson_rf(low, middle, high)) - 3.0 * got(complex_carlson_rc(xi, eta));
    const double size = std::abs((p1 - low) * a) + std::abs((p2 - low) * b) + std::abs(right);
    return close((p1 - low) * a + (p2 - low) * b, right, 1e-10, size) ? fuzz::pass() : fails((p1 - low) * a + (p2 - low) * b, right, "19.21.12");
}
// Legendre's relation E K' + E' K - K K' = pi / 2, which continues across the plane of m.
auto legendre(Complex m, Complex n) -> fuzz::Verdict {
    if (m == Complex{} || m == Complex{1.0} || (m.imag() == 0.0 && (m.real() < 0.0 || m.real() > 1.0))) {
        return fuzz::skip();
    }
    const Complex other = 1.0 - m;
    const Complex k = got(complex_elliptic_k(m));
    const Complex e = got(complex_elliptic_e(m));
    const Complex kc = got(complex_elliptic_k(other));
    const Complex ec = got(complex_elliptic_e(other));
    const double size = std::abs(e * kc) + std::abs(ec * k) + std::abs(k * kc);
    if (!close(e * kc + ec * k - k * kc, kPi / 2.0, 1e-14, size * (1.0 + 1e-2 / std::min(std::abs(m), std::abs(other))))) {
        return "Legendre's relation";
    }
    // The complete integrals as incomplete ones, and Pi(0 | m), Pi(m | m) = E / (1 - m).
    if (!close(got(complex_elliptic_f(kPi, m)), 2.0 * k, 1e-14) || !close(got(complex_elliptic_e_inc(-kPi, m)), -2.0 * e, 1e-14)) {
        return "a whole period";
    }
    const auto same = complex_elliptic_pi(m, m);
    if (same && !close(*same * other, e, 1e-13, 1e-3)) {
        return "Pi(m | m)";
    }
    // 19.7.9: Pi(n | m) + Pi(m / n | m) = K + pi / 2 sqrt(n / ((1 - n)(n - m))), up to the branch.
    const auto first = complex_elliptic_pi(n, m);
    const auto second = complex_elliptic_pi(m / n, m);
    // A principal value has no such term.
    const auto principal_value = [](Complex v) { return v.imag() == 0.0 && v.real() > 1.0; };
    if (!first || !second || n == m || principal_value(n) || principal_value(m / n)) {
        return fuzz::pass();
    }
    const Complex rest = *first + *second - k;
    const Complex square = kPi * kPi / 4.0 * n / ((1.0 - n) * (n - m));
    const double scale = std::norm(*first) + std::norm(*second) + std::norm(k);
    return close(rest * rest, square, 1e-12, scale * (1.0 + 1.0 / std::abs(n - m) + 1.0 / std::abs(1.0 - n)))
               ? fuzz::pass()
               : fails(rest * rest, square, "19.7.9");
}
// The integrals from 0 to phi along a segment.
auto incomplete(double re, double im, Complex m) -> fuzz::Verdict {
    const Complex phi{re, im};
    const auto f = complex_elliptic_f(phi, m);
    const auto e = complex_elliptic_e_inc(phi, m);
    if (!f || !e) {
        return fuzz::skip();
    }
    // A segment that keeps away from the branch points.
    Complex last = 1.0;
    for (int i = 0; i <= 200; ++i) {
        const Complex s = std::sin(phi * (i / 200.0));
        const Complex d = 1.0 - m * s * s;
        if (std::abs(d) < 0.05 || d.real() < 0.0) {
            return fuzz::skip();
        }
        last = d;
    }
    const auto along = [&](bool second, bool imaginary) {
        return integrate_adaptive(
                   [&](double t) {
                       const Complex s = std::sin(phi * t);
                       const Complex root = std::sqrt(1.0 - m * s * s);
                       const Complex v = phi * (second ? root : 1.0 / root);
                       return imaginary ? v.imag() : v.real();
                   },
                   0.0, 1.0, {.absolute = 1e-11, .relative = 1e-11})
            .transform([](const auto& r) { return r.value; });
    };
    const Complex fq{got(along(false, false)), got(along(false, true))};
    const Complex eq{got(along(true, false)), got(along(true, true))};
    if (!close(*f, fq, 1e-9, 1.0) || !close(*e, eq, 1e-9, 1.0)) {
        return fails(*f, fq, "F or E along a segment");
    }
    if (im != 0.0 || m.imag() != 0.0) {
        return fuzz::pass();
    }
    // D = (F - E) / m on the real line, where nimblecas.special has F and E.
    const auto d = elliptic_d_inc(re, m.real());
    return close(m.real() * got(d), f->real() - e->real(), 1e-14, std::abs(*f) + std::abs(*e)) &&
                   (!elliptic_f(re, m.real()) || close(f->real(), got(elliptic_f(re, m.real())), 1e-13)) && close(got(complex_elliptic_f(re, m)).real(), f->real(), 0.0) &&
                   (m.real() >= 1.0 || close(m.real() * got(elliptic_d(m.real())), got(elliptic_k(m.real())) - got(elliptic_e(m.real())), 1e-14, got(elliptic_k(m.real()))))
               ? fuzz::pass()
               : fuzz::Verdict{"D"};
}
// R_J(x, y, z, z) = R_D(x, y, z) in the whole cut plane, and the reflection.
auto third_from_second(Complex x, Complex y, Complex z) -> fuzz::Verdict {
    return zip_results(complex_carlson_rj(x, y, z, z), complex_carlson_rd(x, y, z), complex_carlson_rj(std::conj(x), std::conj(y), std::conj(z), std::conj(z)))
        .transform([](const auto& v) {
            const auto& [j, d, reflected] = v;
            return !close(j, d, 1e-14) ? fails(j, d, "R_J(x, y, z, z)") : close(reflected, std::conj(j), 1e-15) ? fuzz::pass() : fuzz::Verdict{"the reflection"};
        })
        .value_or(fuzz::skip());
}
// The reflection of the principal value, whose path passes the pole on one side only, and homogeneity.
auto reflected_principal(Complex x, Complex y, Complex z, double q) -> fuzz::Verdict {
    return zip_results(complex_carlson_rj(x, y, z, -q), complex_carlson_rj(std::conj(x), std::conj(y), std::conj(z), -q), complex_carlson_rj(4.0 * x, 4.0 * y, 4.0 * z, -4.0 * q))
        .transform([](const auto& v) {
            const auto& [j, reflected, scaled] = v;
            return !close(reflected, std::conj(j), 1e-14) ? fails(reflected, std::conj(j), "the reflection") : close(8.0 * scaled, j, 1e-14) ? fuzz::pass() : fuzz::Verdict{"homogeneity"};
        })
        .value_or(fuzz::skip());
}
// The derivatives of D and Pi in phi are their integrands: Simpson's rule for a small step.
auto rates(Complex phi, Complex n, Complex m) -> fuzz::Verdict {
    const double h = 0x1p-10;
    const auto integrand = [&](double t, bool third) {
        const Complex s = std::sin(phi + t);
        const Complex root = std::sqrt(1.0 - m * s * s);
        return third ? 1.0 / ((1.0 - n * s * s) * root) : s * s / root;
    };
    // Away from the cuts and from the singular points.
    const Complex s = std::sin(phi);
    for (const Complex v : {1.0 - m * s * s, 1.0 - n * s * s, std::cos(phi)}) {
        if (std::abs(v) < 0.3 || (v.real() < 0.0 && std::abs(v.imag()) < 0.1)) {
            return fuzz::skip();
        }
    }
    const auto change = [&](bool third) {
        const auto f = [&](double t) { return third ? complex_elliptic_pi_inc(phi + t, n, m) : complex_elliptic_d_inc(phi + t, m); };
        return zip_results(f(h), f(-h)).transform([](const auto& v) { return std::get<0>(v) - std::get<1>(v); });
    };
    const auto simpson = [&](bool third) { return (integrand(h, third) + 4.0 * integrand(0.0, third) + integrand(-h, third)) * (h / 3.0); };
    const double size = 1.0 + std::norm(s) * 10.0;
    return zip_results(change(false), change(true))
        .transform([&](const auto& v) {
            const auto& [d, pi] = v;
            const double error = 1e-9 * h * size * size;
            return std::abs(d - simpson(false)) > error * (1.0 + std::abs(simpson(false)) / h) ? fails(d, simpson(false), "the derivative of D")
                   : std::abs(pi - simpson(true)) > error * (1.0 + std::abs(simpson(true)) / h) ? fails(pi, simpson(true), "the derivative of Pi")
                                                                                                 : fuzz::pass();
        })
        .value_or(fuzz::skip());
}
// Singular points very near to the way of integration: the values on a cut are those from below, and beside the pole
// the value is the principal value and half of the residue.
auto beside(Complex n, double pole, double above, double below, std::int64_t power) -> fuzz::Verdict {
    const double tiny = std::pow(10.0, static_cast<double>(-power));
    const auto near_cut = zip_results(complex_elliptic_pi(n, above), complex_elliptic_pi(n, Complex{above, -tiny})).transform([](const auto& v) { return close(std::get<0>(v), std::get<1>(v), 1e-13); });
    const double half = kPi / 2.0 * std::sqrt(pole / ((pole - 1.0) * (pole - below)));
    const auto near_pole = zip_results(complex_elliptic_pi(pole, below), complex_elliptic_pi(Complex{pole, tiny}, below), complex_elliptic_pi(Complex{pole, -tiny}, below)).transform([&](const auto& v) {
        const auto& [principal_value, upper, lower] = v;
        return close(upper, principal_value + Complex{0.0, half}, 1e-13) && close(lower, principal_value - Complex{0.0, half}, 1e-13);
    });
    return !near_cut.value_or(false) ? fuzz::Verdict{"beside the cut"} : near_pole.value_or(false) ? fuzz::pass() : fuzz::Verdict{"beside the pole"};
}
// m D = K - E and m D(phi) = F - E, Pi(phi, 0) = F, and a whole period of Pi.
auto second_kinds(Complex phi, Complex n, Complex m) -> fuzz::Verdict {
    const auto same = [](const Result<Complex>& a, const Result<Complex>& b, const Result<Complex>& c, Complex factor) {
        return zip_results(a, b, c).transform([&](const auto& v) { return close(factor * std::get<0>(v), std::get<1>(v) - std::get<2>(v), 1e-14, std::abs(std::get<1>(v)) + std::abs(std::get<2>(v))); }).value_or(true);
    };
    const bool complete = same(complex_elliptic_d(m), complex_elliptic_k(m), complex_elliptic_e(m), m);
    const bool partial = same(complex_elliptic_d_inc(phi, m), complex_elliptic_f(phi, m), complex_elliptic_e_inc(phi, m), m);
    const bool first = complex_elliptic_pi_inc(phi, 0.0, m) == complex_elliptic_f(phi, m);
    const bool period = zip_results(complex_elliptic_pi_inc(kPi, n, m), complex_elliptic_pi(n, m)).transform([](const auto& v) { return close(std::get<0>(v), 2.0 * std::get<1>(v), 1e-13, 1.0); }).value_or(true);
    return !complete || !partial ? fuzz::Verdict{"m D"} : !first ? fuzz::Verdict{"Pi(phi, 0)"} : period ? fuzz::pass() : fuzz::Verdict{"a period of Pi"};
}
// pq(u) = x, with the functions from theta series.
auto round_trip(std::int64_t index, Complex x, Complex m) -> fuzz::Verdict {
    const auto which = static_cast<JacobiInverse>(index);
    return complex_inverse_jacobi(which, x, m)
        .and_then([&](Complex u) { return complex_jacobi_elliptic(u, m).transform([u](const ComplexJacobi& f) { return std::pair{u, f}; }); })
        .transform([&](const auto& v) {
            const auto& [u, f] = v;
            // The numerator and the denominator, in the order of JacobiInverse.
            const Complex top = std::array<Complex, 12>{f.sn, f.cn, f.dn, 1.0, 1.0, 1.0, f.sn, f.sn, f.cn, f.cn, f.dn, f.dn}.at(static_cast<std::size_t>(index));
            const Complex bottom = std::array<Complex, 12>{1.0, 1.0, 1.0, f.sn, f.cn, f.dn, f.cn, f.dn, f.dn, f.sn, f.sn, f.cn}.at(static_cast<std::size_t>(index));
            const double size = (1.0 + std::abs(x)) * (1.0 + std::abs(m)) * (1.0 + std::abs(u)) * (1.0 + std::norm(f.sn) + std::norm(f.cn) + std::norm(f.dn));
            return close(top, x * bottom, 1e-14, size) ? fuzz::pass() : fails(top, x * bottom, "the round trip");
        })
        .value_or(fuzz::skip());
}
// The range of 22.15, and the agreement with the complex function.
auto real_range(std::int64_t index, double x, double m) -> fuzz::Verdict {
    const auto which = static_cast<JacobiInverse>(index);
    const bool twice = which == JacobiInverse::cn || which == JacobiInverse::cd || which == JacobiInverse::nc || which == JacobiInverse::dc || which == JacobiInverse::cs;
    const bool positive = twice || which == JacobiInverse::dn || which == JacobiInverse::nd;
    return zip_results(inverse_jacobi(which, x, m), complex_inverse_jacobi(which, x, m), complex_elliptic_k(m))
        .transform([&](const auto& v) {
            const auto& [u, w, k] = v;
            const double edge = k.real() * (1.0 + 1e-15);
            const bool inside = u >= (positive ? 0.0 : -edge) && u <= (twice ? 2.0 * edge : edge);
            return !inside ? fuzz::Verdict{"the range"} : w == Complex{u} ? fuzz::pass() : fails(w, u, "the complex function");
        })
        .value_or(fuzz::skip());
}
auto bulirsch(double x, double kc, double p, double a, double b) -> fuzz::Verdict {
    const auto g = [&](double t) { return 1.0 / std::sqrt(std::pow(std::cos(t), 2) + kc * kc * std::pow(std::sin(t), 2)); };
    const auto weight = [&](double t) { return a * std::pow(std::cos(t), 2) + b * std::pow(std::sin(t), 2); };
    const auto third = [&](double t) { return std::pow(std::cos(t), 2) + p * std::pow(std::sin(t), 2); };
    const auto integral = [&](const std::function<double(double)>& f, double end) {
        return got(integrate_adaptive(f, 0.0, end, {.absolute = 1e-13, .relative = 1e-11}).transform([](const auto& r) { return r.value; }));
    };
    const double end = std::atan(x);
    const double floor = 0.01;
    if (!close(got(bulirsch_el1(x, kc)), integral(g, end), 1e-9, floor)) {
        return "el1";
    }
    if (!close(got(bulirsch_el2(x, kc, a, b)), integral([&](double t) { return g(t) * weight(t); }, end), 1e-9, floor)) {
        return "el2";
    }
    if (!close(got(bulirsch_el3(x, kc, p)), integral([&](double t) { return g(t) / third(t); }, end), 1e-9, floor)) {
        return "el3";
    }
    if (!close(got(bulirsch_cel(kc, p, a, b)), integral([&](double t) { return g(t) * weight(t) / third(t); }, kPi / 2.0), 1e-9, floor)) {
        return "cel";
    }
    // el3 for a negative p before and after its pole joins cel at x = infinity (Carlson, 19.2.17).
    return close(got(bulirsch_el3(1e200, kc, -p)), got(bulirsch_cel(kc, -p, 1.0, 1.0)), 1e-12, 1e-2 * (1.0 + 1.0 / p)) ? fuzz::pass() : fuzz::Verdict{"el3 at infinity"};
}

}  // namespace

auto main() -> int {
    const auto part = fuzz::mixed(fuzz::reals(-3.0, 3.0), fuzz::magnitudes(-5.0, 5.0, true), 0.3);
    const auto plane = fuzz::complex_of(part, part);
    const auto near_unit = fuzz::complex_of(fuzz::reals(-2.0, 2.0), fuzz::reals(-2.0, 2.0));
    const auto near_axis = fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::reals(-0.3, 0.3));
    const auto positive = fuzz::magnitudes(-2.0, 2.0);
    const auto any = fuzz::any_real();
    const auto any_plane = fuzz::complex_of(any, any);
    return fuzz::Suite("fuzz: nimblecas.elliptic_integrals", 150)
        .law("complex_carlson_rf complex_carlson_rd complex_carlson_rg complex_carlson_rc", symmetric, plane, plane, plane, plane, fuzz::integers(-300, 100))
        .law("complex_carlson_rj carlson_rg carlson_r", real_quadrature, positive, positive, positive, positive)
        .law("complex_carlson_rj complex_carlson_rc: principal values", principal, positive, positive, positive, positive)
        .law("complex_elliptic_k complex_elliptic_e complex_elliptic_pi", legendre, near_unit, near_unit)
        .law("complex_elliptic_f complex_elliptic_e_inc elliptic_d_inc elliptic_d", incomplete, fuzz::reals(-4.0, 4.0),
             fuzz::mixed(fuzz::reals(-1.5, 1.5), fuzz::reals(0.0, 0.0), 0.3), fuzz::complex_of(fuzz::reals(-3.0, 1.5), fuzz::mixed(fuzz::reals(-2.0, 2.0), fuzz::reals(0.0, 0.0), 0.5)))
        .function("complex_carlson_rj", third_from_second, near_unit, near_unit, near_unit)
        .function("complex_carlson_rj", reflected_principal, near_axis, near_axis, near_unit, fuzz::reals(0.1, 3.0))
        .function("complex_elliptic_pi", beside, fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::reals(0.1, 3.0)), fuzz::reals(1.05, 6.0), fuzz::reals(1.05, 4.0), fuzz::reals(-3.0, 0.95), fuzz::integers(20, 200))
        .function("complex_elliptic_pi_inc", rates, fuzz::complex_of(fuzz::reals(-1.5, 1.5), fuzz::reals(-1.5, 1.5)), near_unit, near_unit)
        .function("complex_elliptic_d_inc", rates, fuzz::complex_of(fuzz::reals(-1.5, 1.5), fuzz::reals(-1.5, 1.5)), near_unit, near_unit)
        .function("complex_elliptic_d", second_kinds, near_unit, near_unit, near_unit)
        .function("complex_elliptic_pi_inc", complex_elliptic_pi_inc, any_plane, any_plane, any_plane)
        .function("complex_inverse_jacobi", round_trip, fuzz::integers(0, 11), near_unit, near_unit)
        .function("inverse_jacobi", real_range, fuzz::integers(0, 11), fuzz::reals(-3.0, 3.0), fuzz::reals(0.0, 1.0))
        .function("inverse_jacobi", [](std::int64_t which, double x, double m) { return inverse_jacobi(static_cast<JacobiInverse>(which), x, m); }, fuzz::integers(-2, 14), any, any)
        .function("complex_inverse_jacobi", [](std::int64_t which, Complex x, Complex m) { return complex_inverse_jacobi(static_cast<JacobiInverse>(which), x, m); }, fuzz::integers(-2, 14), any_plane, any_plane)
        .law("bulirsch_cel bulirsch_el1 bulirsch_el2 bulirsch_el3", bulirsch, fuzz::magnitudes(-2.0, 2.0, true), fuzz::magnitudes(-1.0, 1.0, true),
             fuzz::magnitudes(-1.0, 1.0), fuzz::reals(-3.0, 3.0), fuzz::reals(-3.0, 3.0))
        .function("complex_carlson_rf", complex_carlson_rf, any_plane, any_plane, any_plane)
        .function("complex_carlson_rc", complex_carlson_rc, any_plane, any_plane)
        .function("complex_carlson_rd", complex_carlson_rd, any_plane, any_plane, any_plane)
        .function("complex_carlson_rj", complex_carlson_rj, any_plane, any_plane, any_plane, any_plane)
        .function("complex_carlson_rg", complex_carlson_rg, any_plane, any_plane, any_plane)
        .function("carlson_rg", carlson_rg)
        .function("carlson_r", carlson_r, fuzz::reals(-1.0, 6.0), fuzz::vectors_of(fuzz::reals(-3.0, 9.0), 0, 4), fuzz::vectors_of(positive, 0, 4))
        .function("elliptic_d", elliptic_d)
        .function("elliptic_d_inc", elliptic_d_inc)
        .function("complex_elliptic_k", complex_elliptic_k, any_plane)
        .function("complex_elliptic_e", complex_elliptic_e, any_plane)
        .function("complex_elliptic_pi", complex_elliptic_pi, any_plane, any_plane)
        .function("complex_elliptic_f", complex_elliptic_f, any_plane, any_plane)
        .function("complex_elliptic_e_inc", complex_elliptic_e_inc, any_plane, any_plane)
        .function("bulirsch_cel", bulirsch_cel)
        .function("bulirsch_el1", bulirsch_el1)
        .function("bulirsch_el2", bulirsch_el2)
        .function("bulirsch_el3", bulirsch_el3)
        .run();
}
