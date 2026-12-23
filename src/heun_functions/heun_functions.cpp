// Implementation of nimblecas.heun_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.heun_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.wide_tridiagonal;
import nimblecas.wide_linear_ode;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

constexpr int kMostOrder = 300;

auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto number(double v) -> WideComplex { return WideComplex{v}; }

struct Parameters {
    WideComplex a;
    WideComplex q;
    WideComplex alpha;
    WideComplex beta;
    WideComplex gamma;
    WideComplex delta;
    WideComplex epsilon;
};
auto wide(const HeunParameters& p) -> Parameters {
    Parameters out{WideComplex{p.a}, WideComplex{p.q}, WideComplex{p.alpha}, WideComplex{p.beta}, WideComplex{p.gamma}, WideComplex{p.delta}, {}};
    out.epsilon = out.alpha + out.beta + number(1.0) - out.gamma - out.delta;
    return out;
}

// P_j, Q_j and R_j of 31.3.4.
auto coefficient_p(const Parameters& p, double j) -> WideComplex { return (number(j - 1.0) + p.alpha) * (number(j - 1.0) + p.beta); }
auto coefficient_q(const Parameters& p, double j) -> WideComplex { return number(j) * ((number(j - 1.0) + p.gamma) * (number(1.0) + p.a) + p.a * p.delta + p.epsilon); }
auto coefficient_r(const Parameters& p, double j) -> WideComplex { return p.a * number(j + 1.0) * (number(j) + p.gamma); }

// The series 31.3.1 and its derivative at z, for |z| at most half the radius of convergence.
auto series(const Parameters& p, const WideComplex& z) -> BallJet {
    constexpr int kMostTerms = 20'000;
    // t_j = c_j z^j.
    WideComplex before;
    WideComplex term{1.0};
    WideComplex sum{1.0};
    WideComplex slope;
    std::int64_t largest = 1;
    int small = 0;
    for (int j = 0; j < kMostTerms && small < 8; ++j) {
        const WideComplex next = ((coefficient_q(p, j) + p.q) * term - coefficient_p(p, j) * before * z) * z / coefficient_r(p, j);
        before = std::exchange(term, next);
        sum += term;
        const WideComplex part = term * number(j + 1.0);
        slope += part;
        largest = std::max(largest, part.exponent());
        small = part.exponent() < largest - 520 ? small + 1 : 0;
    }
    if (small < 8) {
        return {WideBall{MathError::not_implemented}, WideBall{MathError::not_implemented}};
    }
    return {WideBall{sum, largest - 470}, WideBall{slope, largest - 470} / WideBall{z}};
}

auto local(const HeunParameters& given, Complex z) -> Result<BallJet> {
    const bool pole = given.gamma.imag() == 0.0 && given.gamma.real() <= 0.0 && given.gamma.real() == std::round(given.gamma.real());
    if (!finite(given.a) || !finite(given.q) || !finite(given.alpha) || !finite(given.beta) || !finite(given.gamma) || !finite(given.delta) || !finite(z) || given.a == Complex{} || pole) {
        return make_error<BallJet>(MathError::domain_error);
    }
    const Parameters p = wide(given);
    if (z == Complex{}) {
        return BallJet{WideBall{1.0}, WideBall{p.q} / (WideBall{p.a} * WideBall{p.gamma})};
    }
    const WideComplex target{z};
    const double radius = std::min(1.0, std::abs(given.a));
    const double length = std::abs(z);
    const double start_radius = 0.375 * radius;
    if (length <= start_radius) {
        return series(p, target);
    }
    // The products of two doubles are exact.
    const auto on_the_line = [&](const WideComplex& s) {
        const WideComplex turned = s * WideComplex{target.re, -target.im};
        return turned.im.is_zero() && !turned.re.negative() && !(target.norm() < turned.re);
    };
    if (on_the_line(p.a) || on_the_line(WideComplex{1.0})) {
        return make_error<BallJet>(MathError::domain_error);
    }
    // A double times the exact direction stays on the line.
    const WideComplex start = target * number(start_radius / length);
    const WideComplex one{1.0};
    const WideComplex gamma_part = p.gamma + p.delta + p.epsilon;
    const WideLinearOde ode{
        {WideComplex{}, p.a, -(one + p.a), one},
        {p.gamma * p.a, -(p.gamma * (one + p.a) + p.delta * p.a + p.epsilon), gamma_part},
        {-p.q, p.alpha * p.beta},
        {WideComplex{}, one, p.a},
    };
    // What is left are points too near to the line for the steps.
    return ode_continued(ode, start, series(p, start), target, 1e200).or_else([](MathError e) { return make_error<BallJet>(e == MathError::domain_error ? MathError::not_implemented : e); });
}

// sum c_j z^j with c_0 = 1 for the coefficients of a minimal solution with |c_(j+1) / c_j| -> 1 / a.
auto power_sum(const std::vector<WideReal>& c, Complex z, double a) -> Result<Complex> {
    const WideComplex x{z};
    WideComplex power{1.0};
    WideComplex sum;
    std::int64_t largest = 0;
    std::int64_t last = 0;
    for (const WideReal& v : c) {
        const WideComplex term = power * WideComplex{v};
        sum += term;
        last = term.exponent();
        largest = std::max(largest, last);
        power *= x;
    }
    // The terms left out are at most a geometric series.
    const double rest = a > 0.0 ? -std::log2(1.0 - std::abs(z) / a) + 8.0 : -1e6;
    const std::int64_t cut = last + static_cast<std::int64_t>(std::min(rest, 1e6));
    return (WideBall{sum, std::max(largest - 430, cut)} / WideBall{WideComplex{c.front()}, c.front().exponent() - 430}).rounded();
}

auto real_parameters(const HeunRealParameters& p, double alpha) -> Parameters { return wide(HeunParameters{p.a, 0.0, alpha, p.beta, p.gamma, p.delta}); }
auto finite(const HeunRealParameters& p) -> bool { return std::isfinite(p.a) && std::isfinite(p.alpha) && std::isfinite(p.beta) && std::isfinite(p.gamma) && std::isfinite(p.delta); }

// Q_j on the diagonal, -P_j below and -R_j above: the eigenvalues are -q.
auto matrix(const Parameters& p, std::size_t rows) -> WideTridiagonal {
    WideTridiagonal t;
    std::ranges::for_each(std::views::iota(0uz, rows), [&](std::size_t i) {
        const auto j = static_cast<double>(i);
        t.below.push_back(-coefficient_p(p, j).re);
        t.diagonal.push_back(coefficient_q(p, j).re);
        t.above.push_back(-coefficient_r(p, j).re);
    });
    return t;
}

auto analytic(int m, const HeunRealParameters& p) -> Result<WideEigenpair> {
    if (!finite(p) || m < 0 || !(p.a > 1.0 && p.alpha > 0.0 && p.beta > 0.0 && p.gamma > 0.0 && p.delta > 0.0)) {
        return make_error<WideEigenpair>(MathError::domain_error);
    }
    if (m > kMostOrder) {
        return make_error<WideEigenpair>(MathError::not_implemented);
    }
    const Parameters w = real_parameters(p, p.alpha);
    const double rows = m + 460.0 / std::log2(p.a) + 20.0;
    if (rows > static_cast<double>(kMostRows)) {
        return make_error<WideEigenpair>(MathError::not_implemented);
    }
    return tridiagonal_limit([&](std::size_t n) { return matrix(w, n); }, [m](const WideTridiagonal& t) { return tridiagonal_eigenpair(t, static_cast<std::size_t>(m)); }, static_cast<std::size_t>(rows));
}

// The accessory parameter of Hp_(n,m), from the equation with the middle singular point moved to 0 and the
// others to 1 and a negative a, whose matrix is symmetrizable.
auto polynomial_eigenvalue(int n, int m, const HeunRealParameters& p) -> Result<WideReal> {
    if (!finite(p) || m < 0 || m > n || p.a == 0.0 || p.a == 1.0 || p.beta <= 0.0) {
        return make_error<WideReal>(MathError::domain_error);
    }
    if (n > kMostOrder) {
        return make_error<WideReal>(MathError::not_implemented);
    }
    if (n == 0) {
        return WideReal{};
    }
    const Parameters w = real_parameters(p, -static_cast<double>(n));
    const WideComplex one{1.0};
    Parameters moved = w;
    if (p.a > 1.0) {
        moved.a = one - w.a;  // 31.3.6
        moved.gamma = w.delta;
        moved.delta = w.gamma;
    } else if (p.a > 0.0) {
        moved.a = w.a / (w.a - one);  // 31.3.8
        moved.gamma = w.epsilon;
        moved.epsilon = w.gamma;
    }
    if (moved.gamma.re.negative() || moved.gamma.re.is_zero()) {
        return make_error<WideReal>(MathError::domain_error);
    }
    // q grows with -q' for a > 1 and with q' otherwise, where q' = -(eigenvalue of the matrix).
    const bool reversed = p.a < 1.0;
    const auto index = static_cast<std::size_t>(reversed ? n - m : m);
    return tridiagonal_eigenpair(matrix(moved, static_cast<std::size_t>(n) + 1), index).transform([&](const WideEigenpair& pair) {
        const WideReal inner = -pair.value;
        const WideReal product = w.alpha.re * w.beta.re;
        return p.a > 1.0 ? product - inner : p.a > 0.0 ? product * w.a.re - (w.a.re - WideReal{1.0}) * inner : inner;
    });
}

}  // namespace

auto heun_l(const HeunParameters& p, Complex z) -> Result<Complex> {
    return local(p, z).and_then([](const BallJet& j) { return j.value.rounded(); });
}
auto heun_l_derivative(const HeunParameters& p, Complex z) -> Result<Complex> {
    return local(p, z).and_then([](const BallJet& j) { return j.derivative.rounded(); });
}

auto heun_f_eigenvalue(int m, const HeunRealParameters& p) -> Result<double> {
    return analytic(m, p).and_then([](const WideEigenpair& pair) { return WideBall{WideComplex{-pair.value}, std::max<std::int64_t>(pair.value.exponent(), 0) - 380}.rounded_real(); });
}
auto heun_f(int m, const HeunRealParameters& p, Complex z) -> Result<Complex> {
    return analytic(m, p).and_then([&](const WideEigenpair& pair) -> Result<Complex> {
        return finite(z) && std::abs(z) < p.a ? power_sum(pair.vector, z, p.a) : make_error<Complex>(MathError::domain_error);
    });
}

auto heun_p_eigenvalue(int n, int m, const HeunRealParameters& p) -> Result<double> {
    return polynomial_eigenvalue(n, m, p).and_then([](const WideReal& q) { return q.is_zero() ? Result<double>{0.0} : WideBall{WideComplex{q}, std::max<std::int64_t>(q.exponent(), 0) - 380}.rounded_real(); });
}
auto heun_p(int n, int m, const HeunRealParameters& p, Complex z) -> Result<Complex> {
    if (!finite(z) || (p.gamma <= 0.0 && p.gamma == std::round(p.gamma))) {
        return make_error<Complex>(MathError::domain_error);
    }
    return polynomial_eigenvalue(n, m, p).and_then([&](const WideReal& q) -> Result<Complex> {
        const Parameters w = real_parameters(p, -static_cast<double>(n));
        std::vector<WideReal> c{WideReal{1.0}};
        WideReal before;
        WideReal largest{1.0};
        WideReal next;
        for (const int j : std::views::iota(0, n + 1)) {
            next = ((coefficient_q(w, j).re + q) * c.back() - coefficient_p(w, j).re * before) / coefficient_r(w, j).re;
            before = c.back();
            largest = largest < next.abs() && j < n ? next.abs() : largest;
            if (j < n) {
                c.push_back(next);
            }
        }
        // The coefficient n + 1 is 0 for an exact eigenvalue: what is left measures the loss.
        if (!next.is_zero() && next.exponent() > largest.exponent() - 150) {
            return make_error<Complex>(MathError::not_implemented);
        }
        const std::int64_t loss = next.is_zero() ? 0 : std::max<std::int64_t>(next.exponent() - largest.exponent() + 430, 0);
        const WideComplex x{z};
        WideComplex power{1.0};
        WideComplex sum;
        std::int64_t size = 0;
        for (const WideReal& v : c) {
            const WideComplex term = power * WideComplex{v};
            sum += term;
            size = std::max(size, std::max(term.exponent(), power.exponent() + largest.exponent() - 60));
            power *= x;
        }
        return WideBall{sum, size - 400 + loss}.rounded();
    });
}

}  // namespace nimblecas
