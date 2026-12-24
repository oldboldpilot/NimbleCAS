// Implementation of nimblecas.lame_other_solutions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.lame_other_solutions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.wide_tridiagonal;
import nimblecas.lame_equation;
import nimblecas.lame_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

constexpr int kMostOrder = 300;
constexpr int kMostSteps = 200;

auto wide(double v) -> WideReal { return WideReal{v}; }
auto usable(double k2) -> bool { return k2 > 0.0 && k2 < 1.0; }
auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

// a b' - a' b
auto wronskian(const LameJet& a, const LameJet& b) -> WideBall { return a.value * b.derivative - a.derivative * b.value; }
// --- The second solution ------------------------------------------------------------

// 1 / sn^2(t) = sum c_j t^(2j - 2), from its equation S'' = 6 S^2 - 4 (1 + k^2) S + 2 k^2, which leaves c_3 free.
auto reciprocal_square(const WideReal& k2, std::size_t count) -> std::vector<WideReal> {
    const WideReal one{1.0};
    std::vector<WideReal> c{one};
    for (const std::size_t j : std::views::iota(1uz, count)) {
        const double n = 2.0 * static_cast<double>(j);
        if (j == 3) {
            c.push_back((wide(2.0) - (k2 + k2 * k2) * wide(3.0) + (k2 * k2 * k2).scaled(1)) / wide(189.0));
            continue;
        }
        WideReal sum;
        std::ranges::for_each(std::views::zip(c | std::views::drop(1), c | std::views::drop(1) | std::views::reverse), [&](const auto& p) { sum += std::get<0>(p) * std::get<1>(p); });
        const WideReal right = sum * wide(6.0) - ((one + k2) * c.back()).scaled(2) + (j == 2 ? k2.scaled(1) : WideReal{});
        c.push_back(right / wide((n - 2.0) * (n - 3.0) - 12.0));
    }
    return c;
}

// The solution R(t) = t^(nu + 1) (1 + b_1 t^2 + ..) at z = i K' + t, where the equation is R'' = (nu(nu+1) / sn^2(t) - h) R. The series
// converges up to the next poles, at 2 K and 2 K'.
struct Recessive {
    double nu;
    std::vector<WideReal> b;
};
auto recessive(const LameEquation& e, double nu) -> Recessive {
    constexpr std::size_t kTerms = 170;  // 0.4^(2 170) = 2^-449
    const std::vector<WideReal> c = reciprocal_square(e.k2, kTerms + 1);
    const WideReal product = wide(nu) * wide(nu + 1.0);
    Recessive r{nu, {WideReal{1.0}}};
    for (const std::size_t j : std::views::iota(1uz, kTerms)) {
        WideReal sum;
        std::ranges::for_each(std::views::zip(c | std::views::drop(1), r.b | std::views::reverse), [&](const auto& p) { sum += std::get<0>(p) * std::get<1>(p); });
        const double power = nu + 1.0 + 2.0 * static_cast<double>(j);
        r.b.push_back((product * sum - e.h * r.b.back()) / (wide(power) * wide(power - 1.0) - product));
    }
    return r;
}
auto value_at(const Recessive& r, const WideComplex& t) -> LameJet {
    WideComplex power = wide_power(t, static_cast<std::int64_t>(r.nu));
    const WideComplex square = t * t;
    WideComplex value;
    WideComplex slope;
    std::int64_t largest = -(std::int64_t{1} << 60);
    double exponent = r.nu + 1.0;
    for (const WideReal& b : r.b) {
        const WideComplex term = power * WideComplex{b};
        slope += term * WideComplex{exponent};
        value += term;
        largest = std::max(largest, term.exponent() + std::ilogb(exponent));
        power *= square;
        exponent += 2.0;
    }
    return {WideBall{value * t, largest + t.exponent() - 430}, WideBall{slope, largest - 430}};
}

// F = R / (E R' - E' R).
auto second_value(const WideLamePolynomial& p, double nu, const WideComplex& z) -> Result<WideBall> {
    const QuarterPeriods periods = wide_quarter_periods(p.equation.k2);
    const WideReal& smaller = periods.real < periods.imaginary ? periods.real : periods.imaginary;
    const WideReal reach = smaller * wide(0.8);
    const WideComplex pole{WideReal{}, periods.imaginary};
    const Recessive r = recessive(p.equation, nu);
    // To the right of i K', where both solutions are compared.
    const WideComplex meeting = pole + WideComplex{reach};
    const LameJet there = value_at(r, WideComplex{reach});
    const WideComplex corner{reach};
    return lame_along(p.equation, p.at_zero, {WideComplex{}, corner, meeting}, kMostSteps).and_then([&](const LameJet& e) -> Result<WideBall> {
        const WideBall scale = wronskian(e, there);
        const WideComplex t = z - pole;
        if (!(wide_abs(t) > reach)) {
            return value_at(r, t).value / scale;
        }
        // The function is meromorphic: any way will do. The middle between two columns of poles and the real axis are far from them.
        const WideReal odd = lame_middle(periods, z.re);
        return lame_along(p.equation, there, {meeting, WideComplex{periods.real, periods.imaginary}, WideComplex{periods.real}, WideComplex{odd}, WideComplex{odd, z.im}, z}, kMostSteps).transform([&](const LameJet& v) { return v.value / scale; });
    });
}
auto order_of(LamePolynomial kind, int n) -> double {
    switch (kind) {
        case LamePolynomial::u: return 2.0 * n;
        case LamePolynomial::s:
        case LamePolynomial::c:
        case LamePolynomial::d: return 2.0 * n + 1.0;
        case LamePolynomial::scd: return 2.0 * n + 3.0;
        default: return 2.0 * n + 2.0;
    }
}

// --- Algebraic functions --------------------------------------------------------------

// With u = z - i K' the equation is w'' = (nu(nu+1) p(u) + B) w for Weierstrass' p with e_1 - e_3 = 1, and
// w = p'(u/2)^(-nu) y(p(u/2)) with a polynomial y of the degree n = nu - 1/2 for n + 1 numbers B (Halphen; Poole, Linear Differential
// Equations, 37). The recurrence of the coefficients of y in powers of p - e_2 has products of one sign.
auto algebraic_matrix(int n, const WideReal& k2) -> WideTridiagonal {
    const WideReal third = WideReal::ratio(1, 3);
    const WideReal e1 = (wide(2.0) - k2) * third;
    const WideReal e2 = (k2.scaled(1) - wide(1.0)) * third;
    const WideReal e3 = -(wide(1.0) + k2) * third;
    const WideReal beta = (e2 - e1) * (e2 - e3);
    const WideReal alpha = e2 * wide(3.0);
    const double top = n;
    WideTridiagonal t;
    for (int j = 0; j <= n; ++j) {
        const double i = j - 1.0;
        t.below.push_back(wide((i - top) * (i - 2.0 * top - 1.0)));
        t.diagonal.push_back(alpha * wide(j * (j - 1.0) - 2.0 * top * j) + e2 * wide((2.0 * top + 1.0) * top));
        t.above.push_back(beta * wide((j + 1.0) * (j - top)));
    }
    return t;
}
auto algebraic_equation(int n, int m, double k2) -> Result<LameEquation> {
    if (!usable(k2) || m < 0 || m > n) {
        return make_error<LameEquation>(MathError::domain_error);
    }
    if (n > kMostOrder) {
        return make_error<LameEquation>(MathError::not_implemented);
    }
    const WideReal square = wide(k2);
    const WideReal nu = wide(n + 0.5);
    const WideReal product = nu * (nu + wide(1.0));
    // h falls with B.
    return tridiagonal_eigenpair(algebraic_matrix(n, square), static_cast<std::size_t>(n - m)).transform([&](const WideEigenpair& pair) {
        return LameEquation{product * (wide(1.0) + square) * WideReal::ratio(1, 3) - pair.value, product * square, square};
    });
}
auto algebraic(int n, int m, double k2, Complex z, bool even) -> Result<Complex> {
    if (!finite(z)) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (std::abs(z.real()) > 1e15) {
        return make_error<Complex>(MathError::not_implemented);
    }
    return algebraic_equation(n, m, k2).and_then([&](const LameEquation& e) -> Result<WideBall> {
        const QuarterPeriods periods = wide_quarter_periods(e.k2);
        const WideReal period = periods.real.scaled(3);
        const WideReal x = wide(z.real()) - (wide(z.real()) / period).nearest_integer() * period;
        const WideReal aside = x - (x / periods.real.scaled(1)).nearest_integer() * periods.real.scaled(1);
        if (aside.is_zero() && !(wide(z.imag()).abs() < periods.imaginary)) {
            return make_error<WideBall>(MathError::domain_error);
        }
        const LameJet start = even ? LameJet{WideBall{1.0}, WideBall{0.0}} : LameJet{WideBall{0.0}, WideBall{-1.0}};
        const WideReal y = wide(z.imag());
        const WideReal middle = y.scaled(1).abs() < periods.imaginary ? x : lame_middle(periods, x);
        return lame_along(e, start, {WideComplex{periods.real}, WideComplex{middle}, WideComplex{middle, y}, WideComplex{x, y}}, kMostSteps).transform([](const LameJet& v) { return v.value; });
    }).and_then([](const WideBall& v) { return v.rounded(); }).transform([&](Complex v) { return z.imag() == 0.0 ? Complex{v.real()} : v; });
}

// --- Lame-Wangerin functions ------------------------------------------------------------

// W = sn^lambda sum a_j C_j^(lambda)(cn), lambda = nu + 1, for j = m mod 2, m mod 2 + 2, ..: from the equation of
// sin^lambda(phi) C_j^(lambda)(cos phi) and the recurrences of the Gegenbauer polynomials (18.9).
struct Wangerin {
    WideReal lambda;
    WideReal h;
    int first;
    std::vector<WideReal> a;
};
auto wangerin(double nu, int m, double k2) -> Result<Wangerin> {
    if (!std::isfinite(nu) || nu < -0.5 || m < 0 || !usable(k2)) {
        return make_error<Wangerin>(MathError::domain_error);
    }
    const double bits = -2.0 * std::log2(std::sqrt(k2) / (1.0 + std::sqrt(1.0 - k2)));
    const double rows = 0.5 * m + 450.0 / bits + 20.0;
    if (nu > kMostOrder || m > kMostOrder || rows > static_cast<double>(kMostRows)) {
        return make_error<Wangerin>(MathError::not_implemented);
    }
    const WideReal lambda = wide(nu) + wide(1.0);
    const WideReal twice = lambda.scaled(1);
    const WideReal square = wide(k2);
    const int first = m % 2;
    const auto matrix = [&](std::size_t size) {
        WideTridiagonal t;
        for (const std::size_t i : std::views::iota(0uz, size)) {
            const WideReal j = wide(first + 2.0 * static_cast<double>(i));
            const WideReal one = wide(1.0);
            const WideReal degree = j + lambda;
            // Row j has the coefficients that come from a_(j-2), a_j and a_(j+2).
            t.below.push_back((square * (j - one) * j).scaled(-2));
            t.diagonal.push_back((one - square) * degree * degree + square * lambda * (lambda - one) + (square * ((j + one) * (j + twice) + j * (j + twice - one))).scaled(-2));
            t.above.push_back((square * (j + twice + one) * (j + twice)).scaled(-2));
        }
        return t;
    };
    return tridiagonal_limit(matrix, [&](const WideTridiagonal& t) { return tridiagonal_eigenpair(t, static_cast<std::size_t>(m / 2)); }, static_cast<std::size_t>(rows)).transform([&](WideEigenpair pair) {
        return Wangerin{lambda, pair.value, first, std::move(pair.vector)};
    });
}
// sum a_j C_j(c) for j = first, first + 2, ..
auto gegenbauer_sum(const Wangerin& w, const WideReal& c) -> WideBall {
    WideReal before;
    WideReal now{1.0};
    WideReal j;
    const auto step = [&] {
        const WideReal next = ((j + w.lambda).scaled(1) * c * now - (j + w.lambda.scaled(1) - wide(1.0)) * before) / (j + wide(1.0));
        before = std::exchange(now, next);
        j += wide(1.0);
    };
    if (w.first == 1) {
        step();
    }
    WideReal sum;
    std::int64_t largest = -(std::int64_t{1} << 60);
    for (const WideReal& a : w.a) {
        sum += a * now;
        // Near a zero of C_j the error is that of its neighbours.
        largest = std::max(largest, a.exponent() + std::max(now.exponent(), before.exponent()));
        step();
        step();
    }
    return WideBall{WideComplex{sum}, largest - 430};
}

}  // namespace

auto lame_polynomial_second(LamePolynomial kind, int n, int m, double k2, Complex z) -> Result<Complex> {
    if (!finite(z)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return wide_lame_polynomial(kind, n, m, k2).and_then([&](const WideLamePolynomial& p) { return second_value(p, order_of(kind, n), WideComplex{z}); }).and_then([](const WideBall& v) { return v.rounded(); });
}

auto lame_algebraic_eigenvalue(int n, int m, double k2) -> Result<double> {
    return algebraic_equation(n, m, k2).and_then([](const LameEquation& e) { return e.h.rounded(); });
}
auto lame_algebraic_ec(int n, int m, double k2, Complex z) -> Result<Complex> { return algebraic(n, m, k2, z, true); }
auto lame_algebraic_es(int n, int m, double k2, Complex z) -> Result<Complex> { return algebraic(n, m, k2, z, false); }

auto lame_wangerin_eigenvalue(double nu, int m, double k2) -> Result<double> {
    return wangerin(nu, m, k2).and_then([](const Wangerin& w) { return w.h.rounded(); });
}
auto lame_wangerin(double nu, int m, double k2, double x) -> Result<double> {
    if (!(x >= 0.0) || !std::isfinite(x) || !usable(k2) || wide(x) > wide_quarter_periods(wide(k2)).real.scaled(1)) {
        return make_error<double>(MathError::domain_error);
    }
    return wangerin(nu, m, k2).and_then([&](const Wangerin& w) -> Result<double> {
        if (x == 0.0) {
            return 0.0;
        }
        const WideComplex phase = wide_jacobi_phase(wide(x), wide(k2));
        const WideBall power = ball_pow(WideComplex{phase.re}, WideComplex{w.lambda});
        return (power * gegenbauer_sum(w, phase.im) / gegenbauer_sum(w, wide(1.0))).rounded_real();
    });
}

}  // namespace nimblecas
