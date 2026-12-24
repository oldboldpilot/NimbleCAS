// Fuzz tests for nimblecas.spheroidal_functions (Code Policy Rule 76).
// The laws are the differential equation by differences, the parity and the Wronskians.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.special;
import nimblecas.spheroidal_functions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

[[maybe_unused]] constexpr Complex kI{0.0, 1.0};
[[maybe_unused]] constexpr double kPi = std::numbers::pi;
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }
// The terms add up to 0, relative to the largest; without a value of one of them there is nothing to compare.
auto cancels(std::initializer_list<Complex> terms, double tolerance, std::string_view what) -> fuzz::Verdict {
    const Complex sum = std::ranges::fold_left(terms, Complex{}, std::plus{});
    const double scale = std::ranges::fold_left(terms, 0.0, [](double m, Complex v) { return std::max(m, std::abs(v)); });
    if (!std::isfinite(std::abs(sum)) || scale > 1e290 || scale < 1e-280) {
        return fuzz::skip();
    }
    return std::abs(sum) <= tolerance * scale ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} for terms of {}", what, std::abs(sum), scale)};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
[[maybe_unused]] auto reciprocal_gamma(Complex z) -> Complex { return value(ball_reciprocal_gamma(WideComplex{z}).rounded()); }
// z^a with the values from above on the cut.
[[maybe_unused]] auto power(Complex z, Complex a) -> Complex { return value(ball_pow(WideComplex{z}, WideComplex{a}).rounded()); }

// First and second derivative by central differences of order 8 and 9 points, with an error of about
// 1e-14 (step rate)^-2 + (step rate)^8 of the size of f, for a function that changes with the given rate.
template <class F>
auto differences(F f, Complex x, Complex step) -> std::array<Complex, 3> {
    constexpr std::array first{4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0};
    constexpr std::array second{8.0 / 5.0, -1.0 / 5.0, 8.0 / 315.0, -1.0 / 560.0};
    const Complex here = f(x);
    std::array<Complex, 3> out{here, 0.0, -205.0 / 72.0 * here};
    auto& [value, slope, curve] = out;
    for (const auto& [k, a, b] : std::views::zip(std::array{1.0, 2.0, 3.0, 4.0}, first, second)) {
        const Complex up = f(x + k * step);
        const Complex down = f(x - k * step);
        slope += a * (up - down);
        curve += b * (up + down);
    }
    slope /= step;
    curve /= step * step;
    return out;
}
auto real(const Result<double>& r) -> double { return r.value_or(std::nan("")); }
auto near(Complex a, Complex b, double tolerance, std::string_view what) -> fuzz::Verdict {
    if (!std::isfinite(std::abs(a)) || !std::isfinite(std::abs(b)) || !std::isfinite(tolerance)) {
        return fuzz::skip();
    }
    return std::abs(a - b) <= tolerance ? fuzz::pass() : fuzz::Verdict{std::format("{}: ({}, {}) and ({}, {})", what, a.real(), a.imag(), b.real(), b.imag())};
}
auto rate_at(double lambda, double gamma2, int m, double x) -> double {
    const double s = 1.0 - x * x;
    return (2.0 + m) / s + std::sqrt((std::abs(lambda) + std::abs(gamma2)) / s);
}
auto eigenvalue(std::int64_t order, std::int64_t above, double gamma2) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const int n = m + static_cast<int>(above);
    const double v = real(spheroidal_lambda(n, m, gamma2));
    const double next = real(spheroidal_lambda(n + 1, m, gamma2));
    if (std::isnan(v + next)) {
        return fuzz::skip();
    }
    // The eigenvalues grow with n (30.3(i)), and nimblecas.special has lambda + gamma^2.
    const double c = std::sqrt(std::abs(gamma2));
    const auto other = gamma2 >= 0.0 ? prolate_cv({m, n}, c) : oblate_cv({m, n}, c);
    const auto same = other ? near(*other, v + gamma2, 1e-9 * (1.0 + std::abs(v) + std::abs(gamma2)), "the characteristic value") : fuzz::skip();
    return both(v < next ? fuzz::pass() : fuzz::Verdict{"the order"}, same);
}
// 30.2.1 and the parity, for Ps and Qs, and 30.5.4 at two points.
auto angular(std::int64_t order, std::int64_t above, double gamma2, double x) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const int n = m + static_cast<int>(above);
    const double lambda = real(spheroidal_lambda(n, m, gamma2));
    const auto ps = [&](Complex t) { return Complex{real(spheroidal_ps(n, m, gamma2, t.real()))}; };
    const auto qs = [&](Complex t) { return Complex{real(spheroidal_qs(n, m, gamma2, t.real()))}; };
    const auto checked = [&](double y) {
        const double rate = rate_at(lambda, gamma2, m, y);
        const auto p = differences(ps, y, 0.03 / rate);
        const auto q = differences(qs, y, 0.03 / rate);
        return std::tuple{rate, p, q};
    };
    const auto equation = [&](double y, double rate, const std::array<Complex, 3>& w) {
        const auto& [value, slope, curve] = w;
        const double s = 1.0 - y * y;
        const Complex rest = s * curve - 2.0 * y * slope + (lambda + gamma2 * s - m * m / s) * value;
        return near(rest, 0.0, 1e-10 * s * rate * rate * (std::abs(value) + std::abs(slope) / rate), "the equation");
    };
    const auto [rate, p, q] = checked(x);
    const auto [rate_0, p_0, q_0] = checked(0.25);
    const auto wronskian = [](double y, const std::array<Complex, 3>& a, const std::array<Complex, 3>& b) { return (1.0 - y * y) * (a.front() * b.at(1) - a.at(1) * b.front()); };
    const auto size = [](double r, const std::array<Complex, 3>& a, const std::array<Complex, 3>& b) { return r * (std::abs(a.front()) + std::abs(a.at(1)) / r) * (std::abs(b.front()) + std::abs(b.at(1)) / r); };
    const double sign = above % 2 == 0 ? 1.0 : -1.0;
    const auto parity = both(near(ps(-x), sign * p.front(), 0.0, "the parity of Ps"), near(qs(-x), -sign * q.front(), 1e-15 * std::abs(q.front()), "the parity of Qs"));
    return both(parity, both(both(equation(x, rate, p), equation(x, rate, q)), near(wronskian(x, p, q), wronskian(0.25, p_0, q_0), 1e-10 * (size(rate, p, q) + size(rate_0, p_0, q_0)), "the Wronskian")));
}
// 30.11.6 and 30.11.7, the Wronskian 30.11.9 and the reflection z -> -z.
auto radial_of(std::int64_t order, std::int64_t above, Complex gamma, Complex z) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const int n = m + static_cast<int>(above);
    if (std::abs(z.imag()) < 0.1 && std::abs(z.real()) < 1.1) {
        z += Complex{0.0, 0.5};
    }
    const auto s = [&](int kind) { return [&, kind](Complex t) { return value(spheroidal_radial(kind, n, m, gamma, t)); }; };
    const Complex one = s(1)(z);
    const Complex two = s(2)(z);
    const Complex three = s(3)(z);
    const Complex four = s(4)(z);
    const double size = std::abs(one) + std::abs(two);
    const auto sums = both(near(three, one + kI * two, 1e-15 * size, "S^(3)"), near(four, one - kI * two, 1e-15 * size, "S^(4)"));
    const double sign = n % 2 == 0 ? 1.0 : -1.0;
    const auto reflected = both(near(s(1)(-z), sign * one, 2e-15 * std::abs(one), "S^(1)(-z)"), near(s(3)(-z), sign * four, 2e-15 * std::abs(four), "S^(3)(-z)"));
    const double distance = std::min(std::abs(z - 1.0), std::abs(z + 1.0));
    const double rate = (3.0 + n) / distance + std::abs(gamma);
    const auto a = differences(s(1), z, 0.05 / rate);
    const auto b = differences(s(2), z, 0.05 / rate);
    const Complex wronskian = a.front() * b.at(1) - a.at(1) * b.front();
    const auto w = near(wronskian, 1.0 / (gamma * (z * z - 1.0)), 1e-10 * rate * (std::abs(a.front()) + std::abs(a.at(1)) / rate) * (std::abs(b.front()) + std::abs(b.at(1)) / rate), "the Wronskian");
    return both(sums, both(reflected, std::abs(z.imag()) < 0.3 && std::abs(z.real()) < 1.3 ? fuzz::skip() : w));
}

auto radial(std::int64_t order, std::int64_t above, double c, bool oblate, Complex z) -> fuzz::Verdict { return radial_of(order, above, oblate ? Complex{0.0, -c} : Complex{c}, z); }

// For complex gamma^2: 30.2.1 and the Wronskian of Ps and Qs, the conjugates, and the values beside the real axis.
auto complex_angular_law(std::int64_t order, std::int64_t above, Complex gamma2, double x) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const int n = m + static_cast<int>(above);
    const Complex lambda = value(complex_spheroidal_lambda(n, m, gamma2));
    const auto ps = [&](Complex t) { return value(spheroidal_ps_of_complex_gamma(n, m, gamma2, t.real())); };
    const auto qs = [&](Complex t) { return value(spheroidal_qs_of_complex_gamma(n, m, gamma2, t.real())); };
    struct Local {
        double rate;
        std::array<Complex, 3> p;
        std::array<Complex, 3> q;
    };
    const auto at = [&](double y) {
        const double rate = rate_at(std::abs(lambda), std::abs(gamma2), m, y);
        return Local{rate, differences(ps, y, 0.03 / rate), differences(qs, y, 0.03 / rate)};
    };
    const auto equation = [&](double y, double rate, const std::array<Complex, 3>& w) {
        const auto& [here, slope, curve] = w;
        const double s = 1.0 - y * y;
        const Complex rest = s * curve - 2.0 * y * slope + (lambda + gamma2 * s - m * m / s) * here;
        return near(rest, 0.0, 1e-10 * s * rate * rate * (std::abs(here) + std::abs(slope) / rate), "the equation for complex gamma");
    };
    const Local a = at(x);
    const Local b = at(0.25);
    const auto wronskian = [](double y, const Local& l) { return (1.0 - y * y) * (l.p.front() * l.q.at(1) - l.p.at(1) * l.q.front()); };
    const auto size = [](const Local& l) { return l.rate * (std::abs(l.p.front()) + std::abs(l.p.at(1)) / l.rate) * (std::abs(l.q.front()) + std::abs(l.q.at(1)) / l.rate); };
    const auto conjugate = both(near(std::conj(value(spheroidal_ps_of_complex_gamma(n, m, std::conj(gamma2), x))), ps(x), 0.0, "the conjugate of Ps"), near(std::conj(value(complex_spheroidal_lambda(n, m, std::conj(gamma2)))), lambda, 0.0, "the conjugate of lambda"));
    return both(conjugate, both(both(equation(x, a.rate, a.p), equation(x, a.rate, a.q)), near(wronskian(x, a), wronskian(0.25, b), 1e-10 * (size(a) + size(b)), "the Wronskian for complex gamma")));
}
auto beside_the_axis(std::int64_t order, std::int64_t above, double gamma2, double x, Complex z) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const int n = m + static_cast<int>(above);
    const Complex g{gamma2, 1e-9};
    const auto same = [](const Result<Complex>& a, const auto& b, std::string_view what) {
        const Complex other = b.transform([](auto v) { return Complex{v}; }).value_or(Complex{std::nan("")});
        return near(value(a), other, 1e-6 * (1.0 + std::abs(other)), what);
    };
    const auto values = both(same(complex_spheroidal_lambda(n, m, g), spheroidal_lambda(n, m, gamma2), "lambda beside the axis"), same(spheroidal_ps_of_complex_gamma(n, m, g, x), spheroidal_ps(n, m, gamma2, x), "Ps beside the axis"));
    return both(both(values, same(spheroidal_qs_of_complex_gamma(n, m, g, x), spheroidal_qs(n, m, gamma2, x), "Qs beside the axis")), same(complex_spheroidal_ps(n, m, g, z), complex_spheroidal_ps(n, m, gamma2, z), "Ps(z) beside the axis"));
}

// The values on the cut (30.6.4, 30.6.5) from the real functions, Qs real on (1, inf), and the parity.
auto off_the_cut(std::int64_t order, std::int64_t above, double gamma2, double x, Complex z) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const int n = m + static_cast<int>(above);
    const Complex i{0.0, 1.0};
    const Complex turn = std::array<Complex, 4>{1.0, -i, -1.0, i}.at(static_cast<std::size_t>(order % 4));
    const Complex edge{x, 1e-300};
    const auto cut = zip_results(spheroidal_ps(n, m, gamma2, x), spheroidal_qs(n, m, gamma2, x), complex_spheroidal_ps(n, m, gamma2, edge), complex_spheroidal_qs(n, m, gamma2, edge)).transform([&](const auto& v) {
        const auto& [p, q, cp, cq] = v;
        return both(cancels({cp, -turn * p}, 1e-14, "Ps on the cut"), cancels({cq, -turn * q, turn * i * (std::numbers::pi / 2.0) * p}, 1e-14, "Qs on the cut"));
    }).value_or(fuzz::skip());
    const auto beyond = complex_spheroidal_qs(n, m, gamma2, {1.0 + std::abs(z.real()) + 1.0 / 64.0, 1e-300}).transform([](Complex v) {
        return std::abs(v.imag()) <= 1e-15 * std::abs(v) ? fuzz::pass() : fuzz::Verdict{"Qs is real beyond 1"};
    }).value_or(fuzz::skip());
    const double sign = n % 2 == 0 ? 1.0 : -1.0;
    const auto parity = zip_results(complex_spheroidal_ps(n, m, gamma2, z), complex_spheroidal_ps(n, m, gamma2, -z), complex_spheroidal_qs(n, m, gamma2, z), complex_spheroidal_qs(n, m, gamma2, -z)).transform([&](const auto& v) {
        const auto& [p, p2, q, q2] = v;
        return both(cancels({p, -sign * p2}, 1e-14, "Ps(-z)"), cancels({q, sign * q2}, 1e-14, "Qs(-z)"));
    }).value_or(fuzz::skip());
    return both(cut, both(beyond, parity));
}
// S^(1) is a multiple of Ps (30.11.8), and S^(2) is one of Qs (30.11.9): the ratio is the same at two points.
auto ratio_of(std::int64_t order, std::int64_t above, Complex gamma, Complex z) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const int n = m + static_cast<int>(above);
    // Exact: gamma is a multiple of 1/64.
    const Complex gamma2 = gamma * gamma;
    const Complex other = z * 1.25;
    const auto ratio = [&](int kind, const auto& f) {
        return zip_results(f(n, m, gamma2, z), f(n, m, gamma2, other), spheroidal_radial(kind, n, m, gamma, z), spheroidal_radial(kind, n, m, gamma, other)).transform([&](const auto& v) {
            const auto& [a, b, s, t] = v;
            return cancels({a * t, -b * s}, 1e-14, kind == 1 ? "Ps and S1" : "Qs and S2");
        }).value_or(fuzz::skip());
    };
    return both(ratio(1, complex_spheroidal_ps), ratio(2, complex_spheroidal_qs));
}
auto radial_ratio(std::int64_t order, std::int64_t above, double c, bool oblate, Complex z) -> fuzz::Verdict { return ratio_of(order, above, oblate ? Complex{0.0, c} : Complex{c}, z); }

// Flammer's functions are multiples of Ps, which is a sum and not a solution from 0 on.
auto flammer_multiple(std::int64_t order, std::int64_t above, double c, bool oblate, double x, double y) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const int n = m + static_cast<int>(above);
    const auto kind = oblate ? Spheroid::oblate : Spheroid::prolate;
    const double gamma2 = oblate ? -c * c : c * c;
    const auto s = [&](double at) { return Complex{real(flammer_angular(kind, n, m, c, at))}; };
    const auto p = [&](double at) { return Complex{real(spheroidal_ps(n, m, gamma2, at))}; };
    const double lambda = real(spheroidal_lambda(n, m, gamma2)) + gamma2;
    const auto multiple = cancels({s(x) * p(y), -(s(y) * p(x))}, 1e-14, "S and Ps");
    const auto value = near(real(flammer_lambda(kind, n, m, c)), lambda, 1e-14 * (1.0 + std::abs(lambda) + std::abs(gamma2)), "lambda");
    return both(multiple, value);
}
// The Wronskian of the radial functions is 1 / (c (xi^2 -+ 1)).
auto flammer_wronskian(std::int64_t order, std::int64_t above, double c, bool oblate, double xi) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const int n = m + static_cast<int>(above);
    const auto kind = oblate ? Spheroid::oblate : Spheroid::prolate;
    const double at = oblate ? xi : 1.05 + xi;
    const double p = oblate ? at * at + 1.0 : at * at - 1.0;
    const double lambda = real(flammer_lambda(kind, n, m, c));
    const double rate = (2.0 + m) * (1.0 + at) / p + std::sqrt((std::abs(lambda) + c * c * at * at) / p);
    const auto r = [&](int k) { return [&, k](Complex v) { return Complex{real(flammer_radial(kind, k, n, m, c, v.real()))}; }; };
    const auto one = differences(r(1), at, 0.03 / rate);
    const auto two = differences(r(2), at, 0.03 / rate);
    return cancels({std::get<0>(one) * std::get<1>(two), -(std::get<1>(one) * std::get<0>(two)), Complex{-1.0 / (c * p)}}, 1e-9, "the Wronskian");
}
auto shape(bool oblate) -> Spheroid { return oblate ? Spheroid::oblate : Spheroid::prolate; }

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto m = fuzz::integers(0, 7);
    const auto above = fuzz::integers(0, 12);
    const auto gamma2 = fuzz::mixed(grid(1600), grid(64), 0.4);
    const auto x = fuzz::mapped(fuzz::integers(-120, 120), [](std::int64_t n) { return static_cast<double>(n) / 128.0; });
    const auto c = fuzz::mapped(fuzz::integers(1, 640), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto large = fuzz::mixed(c, fuzz::mapped(fuzz::integers(1, 100), [](std::int64_t n) { return static_cast<double>(n); }), 0.4);
    const auto z = fuzz::complex_of(grid(260), grid(130));
    const auto any_gamma2 = fuzz::complex_of(grid(1600), grid(1600));
    const auto any_gamma = fuzz::complex_of(c, grid(320));
    const auto oblate = fuzz::mapped(fuzz::integers(0, 1), [](std::int64_t n) { return n == 1; });
    const auto degree = fuzz::mixed(fuzz::integers(-1, 20), fuzz::integers(-1, 320), 0.2);
    const auto wild = fuzz::mixed(grid(640), fuzz::any_real(), 0.3);
    const auto near_unit = fuzz::mixed(x, fuzz::any_real(), 0.2);
    const auto axis = fuzz::mapped(fuzz::vectors_of(fuzz::mixed(c, fuzz::any_real(), 0.2), 2, 2), [](const std::vector<double>& v) { return v.back() > 5.0 ? Complex{v.front()} : Complex{0.0, v.front()}; });
    return fuzz::Suite("fuzz: nimblecas.spheroidal_functions", 15)
        .function("spheroidal_lambda", eigenvalue, m, above, gamma2)
        .law("flammer_angular", flammer_multiple, m, above, large, oblate, x, x)
        .law("flammer_lambda", flammer_multiple, m, above, large, oblate, x, x)
        .law("flammer_radial", flammer_wronskian, m, above, large, oblate, fuzz::reals(0.2, 4.0))
        .function("flammer_angular_anywhere", [](bool o, int n, int k, double p, double at) { return flammer_angular(shape(o), n, k, p, at); }, oblate, degree, m, fuzz::mixed(large, fuzz::any_real(), 0.2), near_unit)
        .function("flammer_radial_anywhere", [](bool o, int kind, int n, int k, double p, double at) { return flammer_radial(shape(o), kind, n, k, p, at); }, oblate, fuzz::integers(0, 3), degree, m, fuzz::mixed(large, fuzz::any_real(), 0.2), fuzz::mixed(fuzz::reals(0.0, 9.0), fuzz::any_real(), 0.2))
        .function("spheroidal_ps", angular, m, above, gamma2, x)
        .function("spheroidal_qs", angular, m, above, gamma2, x)
        .function("spheroidal_radial", radial, m, above, c, oblate, z)
        .function("complex_spheroidal_qs", off_the_cut, m, above, gamma2, x, z)
        .function("complex_spheroidal_ps", radial_ratio, m, above, c, oblate, z)
        .law("complex_spheroidal_lambda", complex_angular_law, m, above, any_gamma2, x)
        .law("spheroidal_ps_of_complex_gamma", complex_angular_law, m, above, any_gamma2, x)
        .law("spheroidal_qs_of_complex_gamma", beside_the_axis, m, above, gamma2, x, z)
        .law("spheroidal_radial_of_complex_gamma", radial_of, m, above, any_gamma, z)
        .law("complex_spheroidal_qs_of_complex_gamma", ratio_of, m, above, any_gamma, z)
        .function("spheroidal_qs_of_complex_gamma", spheroidal_qs_of_complex_gamma, degree, m, fuzz::mixed(any_gamma2, any, 0.2), near_unit)
        .function("complex_spheroidal_ps", complex_spheroidal_ps, degree, degree, wild, fuzz::mixed(z, any, 0.2))
        .function("complex_spheroidal_qs", complex_spheroidal_qs, degree, degree, wild, fuzz::mixed(z, any, 0.2))
        .function("spheroidal_lambda", spheroidal_lambda, degree, degree, wild)
        .function("spheroidal_ps", spheroidal_ps, degree, degree, wild, near_unit)
        .function("spheroidal_qs", spheroidal_qs, degree, degree, wild, near_unit)
        .function("spheroidal_radial", spheroidal_radial, fuzz::integers(0, 5), degree, degree, axis, fuzz::mixed(z, any, 0.2))
        .run();
}
