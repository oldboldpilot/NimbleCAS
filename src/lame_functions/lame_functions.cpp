// Implementation of nimblecas.lame_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.lame_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.wide_tridiagonal;
import nimblecas.lame_equation;

namespace nimblecas {
namespace {

constexpr double kMostOrder = 300.0;

auto wide(double v) -> WideReal { return WideReal{v}; }

// A class of solutions: w is a series of cos(j phi) or sin(j phi) with j even or odd, phi = pi/2 - am(z).
struct Class {
    bool sine;
    bool odd;
    int index;  // from the smallest eigenvalue of the class
};
auto class_of(bool sine, int m) -> Class { return {sine, m % 2 != 0, sine && m % 2 == 0 ? m / 2 - 1 : m / 2}; }

// The recurrence of 29.6 for H = 2 h - nu(nu+1) k^2, with the constant term as A_0 / 2.
auto matrix(double nu, Class c, double k2, std::size_t rows) -> WideTridiagonal {
    WideTridiagonal t;
    const WideReal v{nu};
    const WideReal half = wide(k2).scaled(-1);
    const WideReal spread = wide(2.0) - wide(k2);
    const double first = c.odd ? 1.0 : c.sine ? 2.0 : 0.0;
    std::ranges::for_each(std::views::iota(0uz, rows), [&](std::size_t i) {
        const double j = first + 2.0 * static_cast<double>(i);
        t.below.push_back(half * (v - wide(j - 2.0)) * (v + wide(j - 1.0)));
        t.diagonal.push_back(spread * wide(j * j));
        t.above.push_back(half * (v - wide(j + 1.0)) * (v + wide(j + 2.0)));
    });
    if (c.odd) {
        const WideReal fold = half * v * (v + wide(1.0));
        t.diagonal.front() += c.sine ? -fold : fold;
    } else if (!c.sine) {
        t.above.front() = t.above.front().scaled(1);
    }
    return t;
}

// h in double precision from the angle of (w, w') at K, which grows with h: the products of the couplings in
// the matrix need not be positive, so that it does not count its eigenvalues itself.
auto approximate(double nu, Class c, double k2) -> double {
    const double kappa = nu * (nu + 1.0) * k2;
    // K by the arithmetic-geometric mean.
    double a = 1.0;
    double g = std::sqrt(1.0 - k2);
    for (int i = 0; i < 40; ++i) {
        const double mean = 0.5 * (a + g);
        g = std::sqrt(a * g);
        a = mean;
    }
    const double quarter = 0.5 * std::numbers::pi / a;
    const double zeros = c.index + 1.0;
    const double high_start = kappa + std::abs(kappa) + 4.0 + std::numbers::pi * std::numbers::pi * (zeros + 1.0) * (zeros + 1.0) / (quarter * quarter);
    const double low_start = std::min(0.0, kappa) - 1.0;
    const auto steps = static_cast<std::size_t>(300.0 + 24.0 * quarter * std::sqrt(high_start + std::abs(kappa)));
    const double h = quarter / static_cast<double>(steps);
    // sn^2 at the ends and the middle of every step.
    std::vector<double> squares;
    double phi = 0.0;
    const auto slope = [k2](double p) { return std::sqrt(1.0 - k2 * std::sin(p) * std::sin(p)); };
    for (std::size_t i = 0; i <= 2 * steps; ++i) {
        squares.push_back(std::sin(phi) * std::sin(phi));
        const double s = 0.5 * h;
        const double k_1 = slope(phi);
        const double k_2 = slope(phi + 0.5 * s * k_1);
        const double k_3 = slope(phi + 0.5 * s * k_2);
        const double k_4 = slope(phi + s * k_3);
        phi += s / 6.0 * (k_1 + 2.0 * k_2 + 2.0 * k_3 + k_4);
    }
    const bool zero_at_start = c.sine != c.odd;
    const auto end_angle = [&](double energy) {
        const auto turn = [&](double angle, double square) {
            const double cosine = std::cos(angle);
            const double sine = std::sin(angle);
            return cosine * cosine + (energy - kappa * square) * sine * sine;
        };
        double angle = zero_at_start ? 0.0 : 0.5 * std::numbers::pi;
        auto at = squares.begin();
        for (std::size_t i = 0; i < steps; ++i) {
            const double left = *at++;
            const double middle = *at++;
            const double right = *at;
            const double k_1 = turn(angle, left);
            const double k_2 = turn(angle + 0.5 * h * k_1, middle);
            const double k_3 = turn(angle + 0.5 * h * k_2, middle);
            const double k_4 = turn(angle + h * k_3, right);
            angle += h / 6.0 * (k_1 + 2.0 * k_2 + 2.0 * k_3 + k_4);
        }
        return angle;
    };
    const double target = (c.sine ? 1.0 : 0.5) * std::numbers::pi + c.index * std::numbers::pi;
    double low = low_start;
    double high = high_start;
    for (int i = 0; i < 40; ++i) {
        const double middle = 0.5 * (low + high);
        (end_angle(middle) < target ? low : high) = middle;
    }
    return 0.5 * (low + high);
}

struct Solution {
    WideReal h;
    std::vector<WideReal> c;
    Class kind;
};

auto solve(double nu, bool sine, int m, double k2) -> Result<Solution> {
    if (!std::isfinite(nu) || !(k2 > 0.0 && k2 < 1.0) || m < (sine ? 1 : 0)) {
        return make_error<Solution>(MathError::domain_error);
    }
    if (std::abs(nu) > kMostOrder || m > static_cast<int>(kMostOrder)) {
        return make_error<Solution>(MathError::not_implemented);
    }
    // The ratio of neighbours tends to (1 - k')^2 / k^2 (29.6.7).
    const double k1 = std::sqrt(1.0 - k2);
    const double bits = -2.0 * std::log2(std::sqrt(k2) / (1.0 + k1));
    const double rows = 0.5 * std::max<double>(std::abs(nu), m) + 450.0 / bits + 20.0;
    if (rows > static_cast<double>(kMostRows)) {
        return make_error<Solution>(MathError::not_implemented);
    }
    const Class c = class_of(sine, m);
    const double start = approximate(nu, c, k2);
    const WideReal kappa = wide(nu) * (wide(nu) + wide(1.0)) * wide(k2);
    const WideReal guess = wide(start).scaled(1) - kappa;
    return tridiagonal_limit([&](std::size_t n) { return matrix(nu, c, k2, n); }, [&](const WideTridiagonal& t) { return tridiagonal_refined(t, guess); }, static_cast<std::size_t>(rows))
        .and_then([&](WideEigenpair pair) -> Result<Solution> {
            const WideReal h = (pair.value + kappa).scaled(-1);
            // Eigenvalues of one class are more than about 1 apart.
            if (std::abs(h.to_double() - start) > 2e-5 * (1.0 + std::abs(start) + std::abs(kappa.to_double()))) {
                return make_error<Solution>(MathError::not_implemented);
            }
            if (!c.sine && !c.odd) {
                pair.vector.front() = pair.vector.front().scaled(-1);
            }
            WideReal norm = std::ranges::fold_left(pair.vector, WideReal{}, [](const WideReal& s, const WideReal& v) { return s + v * v; });
            if (!c.sine && !c.odd) {
                norm += pair.vector.front() * pair.vector.front();  // A_0^2 / 2 for A_0 / 2 in the vector
            }
            const double first = c.odd ? 1.0 : 2.0;
            WideReal sign;
            for (const auto& [i, v] : pair.vector | std::views::enumerate) {
                sign += c.sine ? v * wide(first + 2.0 * static_cast<double>(i)) : v;
            }
            const WideReal factor = wide(sign.negative() ? -1.0 : 1.0) / wide_sqrt(norm);
            std::ranges::for_each(pair.vector, [&](WideReal& v) { v *= factor; });
            return Solution{h, std::move(pair.vector), c};
        });
}

auto evaluated(const Solution& s, double k2, double z) -> Result<double> {
    if (!std::isfinite(z)) {
        return make_error<double>(MathError::domain_error);
    }
    if (std::abs(z) > 1e15) {
        return make_error<double>(MathError::not_implemented);
    }
    if (z == 0.0 && s.kind.sine != s.kind.odd) {
        return 0.0;  // odd
    }
    const WideComplex turn = wide_jacobi_phase(wide(z), wide(k2));
    const WideComplex step = turn * turn;
    WideComplex power = s.kind.odd ? turn : s.kind.sine ? step : WideComplex{1.0};
    WideReal sum;
    for (const WideReal& v : s.c) {
        sum += v * (s.kind.sine ? power.im : power.re);
        power *= step;
    }
    return WideBall{WideComplex{sum}, -380}.rounded_real();
}
auto eigenvalue(const Solution& s) -> Result<double> { return WideBall{WideComplex{s.h}, std::max<std::int64_t>(s.h.exponent(), 0) - 380}.rounded_real(); }

auto on_the_axis(const Solution& s, double k2, const WideReal& x) -> LameJet {
    const WideComplex turn = wide_jacobi_phase(x, wide(k2));  // e^(i phi) with d phi / dz = -dn
    const WideComplex step = turn * turn;
    WideComplex power = s.kind.odd ? turn : s.kind.sine ? step : WideComplex{1.0};
    double j = s.kind.odd ? 1.0 : s.kind.sine ? 2.0 : 0.0;
    WideReal value;
    WideReal slope;
    for (const WideReal& v : s.c) {
        value += v * (s.kind.sine ? power.im : power.re);
        slope += v * wide(j) * (s.kind.sine ? -power.re : power.im);
        power *= step;
        j += 2.0;
    }
    const WideReal dn = wide_sqrt(wide(1.0) - wide(k2) * turn.re * turn.re);
    constexpr std::int64_t kError = -370;
    // A value that is 0 by symmetry is exact.
    const auto ball = [](const WideReal& v) { return v.is_zero() ? WideBall{0.0} : WideBall{WideComplex{v}, kError}; };
    return {ball(value), ball(slope * dn)};
}

// The solution at x + i y, continued from the real axis on the same side of the cuts. The poles of sn^2 are 2 p K + (2 q + 1) i K'.
auto lifted(const Solution& s, double nu, double k2, std::complex<double> z, bool polynomial) -> Result<WideBall> {
    constexpr int kMostSteps = 40;
    const LameEquation equation{s.h, wide(nu) * (wide(nu) + wide(1.0)) * wide(k2), wide(k2)};
    const QuarterPeriods periods = wide_quarter_periods(equation.k2);
    // On the column of poles, whose cuts go outwards from +-i K'.
    const WideReal x = wide(z.real());
    const WideReal aside = x - (x / periods.real.scaled(1)).nearest_integer() * periods.real.scaled(1);
    if (!polynomial && aside.is_zero() && !(wide(z.imag()).abs() < periods.imaginary)) {
        return make_error<WideBall>(MathError::domain_error);
    }
    const WideReal y = wide(z.imag());
    const WideReal middle = y.scaled(1).abs() < periods.imaginary ? x : lame_middle(periods, x);
    return lame_along(equation, on_the_axis(s, k2, middle), {WideComplex{middle}, WideComplex{middle, y}, WideComplex{z}}, kMostSteps).transform([](const LameJet& v) { return v.value; });
}

auto complex_value(double nu, bool sine, int m, double k2, std::complex<double> z, bool polynomial) -> Result<std::complex<double>> {
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) {
        return make_error<std::complex<double>>(MathError::domain_error);
    }
    if (std::abs(z.real()) > 1e15) {
        return make_error<std::complex<double>>(MathError::not_implemented);
    }
    return solve(nu, sine, m, k2).and_then([&](const Solution& s) -> Result<std::complex<double>> {
        if (z.imag() == 0.0) {
            return evaluated(s, k2, z.real()).transform([](double v) { return std::complex<double>{v}; });
        }
        return lifted(s, nu, k2, z, polynomial).and_then([](const WideBall& v) { return v.rounded(); });
    });
}

struct Place {
    bool sine;
    int nu;
    int m;
};
// 29.12.1 to 29.12.8.
auto place(LamePolynomial kind, int n, int m) -> Result<Place> {
    if (m < 0 || m > n) {
        return make_error<Place>(MathError::domain_error);
    }
    if (n > static_cast<int>(kMostOrder)) {
        return make_error<Place>(MathError::not_implemented);
    }
    switch (kind) {
        case LamePolynomial::u: return Place{false, 2 * n, 2 * m};
        case LamePolynomial::s: return Place{false, 2 * n + 1, 2 * m + 1};
        case LamePolynomial::c: return Place{true, 2 * n + 1, 2 * m + 1};
        case LamePolynomial::d: return Place{false, 2 * n + 1, 2 * m};
        case LamePolynomial::sc: return Place{true, 2 * n + 2, 2 * m + 2};
        case LamePolynomial::sd: return Place{false, 2 * n + 2, 2 * m + 1};
        case LamePolynomial::cd: return Place{true, 2 * n + 2, 2 * m + 1};
        case LamePolynomial::scd: return Place{true, 2 * n + 3, 2 * m + 2};
    }
    return make_error<Place>(MathError::domain_error);
}

}  // namespace

auto lame_a(double nu, int m, double k2) -> Result<double> { return solve(nu, false, m, k2).and_then(eigenvalue); }
auto lame_b(double nu, int m, double k2) -> Result<double> { return solve(nu, true, m, k2).and_then(eigenvalue); }
auto lame_ec(double nu, int m, double k2, double z) -> Result<double> {
    return solve(nu, false, m, k2).and_then([&](const Solution& s) { return evaluated(s, k2, z); });
}
auto lame_es(double nu, int m, double k2, double z) -> Result<double> {
    return solve(nu, true, m, k2).and_then([&](const Solution& s) { return evaluated(s, k2, z); });
}
auto lame_polynomial(LamePolynomial kind, int n, int m, double k2, double z) -> Result<double> {
    return place(kind, n, m).and_then([&](const Place& p) { return p.sine ? lame_es(p.nu, p.m, k2, z) : lame_ec(p.nu, p.m, k2, z); });
}
auto lame_polynomial_eigenvalue(LamePolynomial kind, int n, int m, double k2) -> Result<double> {
    return place(kind, n, m).and_then([&](const Place& p) { return p.sine ? lame_b(p.nu, p.m, k2) : lame_a(p.nu, p.m, k2); });
}

auto wide_lame_polynomial(LamePolynomial kind, int n, int m, double k2) -> Result<WideLamePolynomial> {
    return place(kind, n, m).and_then([&](const Place& p) {
        return solve(p.nu, p.sine, p.m, k2).transform([&](const Solution& s) {
            const WideReal nu = wide(p.nu);
            return WideLamePolynomial{{s.h, nu * (nu + wide(1.0)) * wide(k2), wide(k2)}, on_the_axis(s, k2, WideReal{})};
        });
    });
}

auto complex_lame_ec(double nu, int m, double k2, std::complex<double> z) -> Result<std::complex<double>> { return complex_value(nu, false, m, k2, z, false); }
auto complex_lame_es(double nu, int m, double k2, std::complex<double> z) -> Result<std::complex<double>> { return complex_value(nu, true, m, k2, z, false); }
auto complex_lame_polynomial(LamePolynomial kind, int n, int m, double k2, std::complex<double> z) -> Result<std::complex<double>> {
    return place(kind, n, m).and_then([&](const Place& p) { return complex_value(p.nu, p.sine, p.m, k2, z, true); });
}

}  // namespace nimblecas
