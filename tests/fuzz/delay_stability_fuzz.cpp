// Fuzz tests for nimblecas.delay_stability (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.eigensolve;
import nimblecas.fuzz;
import nimblecas.delay_stability;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Complex = std::complex<double>;

auto one(double a) -> DenseMatrix {
    DenseMatrix m(1, 1);
    m(0, 0) = a;
    return m;
}
auto scalar(double a, double b, double tau) -> LinearDelaySystem { return {.instant = one(a), .late = {{tau, one(b)}}}; }

// Hayes: y' = a y + b y(t - tau) is stable exactly when a tau < 1 and a tau < -b tau < w / sin(w), w = the root of
// w / tan(w) = a tau in (0, pi).
auto hayes(double a, double b, double tau) -> Verdict {
    const double p = a * tau;
    const double q = -b * tau;
    bool stable = false;
    double margin = std::min(std::abs(p - 1.0), std::abs(q - p));
    if (p < 1.0) {
        double low = 1e-9;
        double high = std::numbers::pi - 1e-9;
        for (int k = 0; k < 80; ++k) {
            const double w = 0.5 * (low + high);
            (w / std::tan(w) > p ? low : high) = w;
        }
        const double top = low / std::sin(low);
        stable = q > p && q < top;
        margin = std::min(margin, std::abs(q - top));
    }
    const auto found = delay_stability(scalar(a, b, tau));
    if (!found) {
        return "refused";
    }
    if (margin < 1e-6) {
        return fuzz::skip();
    }
    return found->stable == stable ? fuzz::pass() : Verdict{std::format("Hayes says {}, abscissa {}", stable, found->abscissa)};
}

// The equation for exp(c t) y has the roots moved by c.
auto moved(double a, double b, double c, double tau, double d) -> Verdict {
    const LinearDelaySystem s{.instant = one(a), .late = {{tau, one(b)}, {0.4 * tau, one(d)}}};
    const LinearDelaySystem m{.instant = one(a + c), .late = {{tau, one(b * std::exp(c * tau))}, {0.4 * tau, one(d * std::exp(0.4 * c * tau))}}};
    const auto first = delay_roots(s, -1.0);
    const auto second = delay_roots(m, c - 1.0);
    if (!first || !second) {
        return "refused";
    }
    for (const DelayRoot& r : *first) {
        const bool there = std::ranges::any_of(*second, [&](const DelayRoot& o) { return std::abs(o.value - r.value - c) < 1e-7 * (1.0 + std::abs(r.value)) && o.multiplicity == r.multiplicity; });
        if (!there && r.value.real() > -1.0 + 1e-9) {
            return std::format("{} + {}i is missing", r.value.real(), r.value.imag());
        }
    }
    return fuzz::pass();
}

// A triangular system in other coordinates has the roots of its diagonal equations, neutral ones too.
auto triangular(double a, double b, double c, double d, double turn) -> Verdict {
    const double p = std::cos(turn);
    const double q = std::sin(turn);
    // R (x, y; 0, z) R^T for the rotation R by `turn`.
    const auto rotated = [&](double x, double y, double z) {
        DenseMatrix m(2, 2);
        m(0, 0) = p * p * x - p * q * y + q * q * z;
        m(0, 1) = p * q * x + p * p * y - p * q * z;
        m(1, 0) = p * q * x - q * q * y - p * q * z;
        m(1, 1) = q * q * x + p * q * y + p * p * z;
        return m;
    };
    const auto all = delay_roots({.instant = rotated(a, 1.0, b), .late = {{1.0, rotated(c, d, -c)}}, .late_slopes = {{0.7, rotated(0.2, 0.1, -0.3)}}}, -0.4);
    const auto first = delay_roots({.instant = one(a), .late = {{1.0, one(c)}}, .late_slopes = {{0.7, one(0.2)}}}, -0.4);
    const auto second = delay_roots({.instant = one(b), .late = {{1.0, one(-c)}}, .late_slopes = {{0.7, one(-0.3)}}}, -0.4);
    if (!first || !second) {
        return "a single equation is refused";
    }
    if (!all) {
        // Only different roots that nearly coincide may be refused.
        const bool close = std::ranges::any_of(*first, [&](const DelayRoot& r) { return std::ranges::any_of(*second, [&](const DelayRoot& o) { return std::abs(o.value - r.value) < 1e-3 * (1.0 + std::abs(r.value)); }); });
        return close && all == std::unexpected(MathError::not_converged) ? fuzz::skip() : Verdict{"refused"};
    }
    if (!first || !second) { return "first or second gives an error"; }
    for (const auto& part : {*first, *second}) {
        for (const DelayRoot& r : part) {
            if (r.value.real() > -0.4 + 1e-5 && !std::ranges::any_of(*all, [&](const DelayRoot& o) { return std::abs(o.value - r.value) < 1e-5 * (1.0 + std::abs(r.value)); })) {
                return std::format("{} + {}i is missing", r.value.real(), r.value.imag());
            }
        }
    }
    const auto total = [](const std::vector<DelayRoot>& v) {
        std::size_t n = 0;
        for (const DelayRoot& r : v) {
            n += r.value.real() > -0.4 + 1e-5 ? r.multiplicity : 0;
        }
        return n;
    };
    const bool edge = std::ranges::any_of(*all, [](const DelayRoot& r) { return std::abs(r.value.real() + 0.4) < 2e-5; });
    return edge || total(*all) == total(*first) + total(*second) ? fuzz::pass() : Verdict{"the number of roots"};
}
// The matrix against the function of one variable.
auto matrix_value(double a, double b, double tau, double x, double y) -> Verdict {
    const Complex z{x, y};
    const auto m = delay_characteristic({.instant = one(a), .late = {{tau, one(b)}}, .late_slopes = {{tau, one(0.5)}}}, z);
    const Complex want = z - a - (b + 0.5 * z) * std::exp(-z * tau);
    return m.transform([&](const auto& value) -> fuzz::Verdict { return m && std::abs(value(0, 0) - want) <= 1e-12 * (1.0 + std::abs(z) + std::abs(want) + std::exp(-x * tau) * (std::abs(b) + std::abs(z))) ? fuzz::pass() : Verdict{"not the function"}; }).value_or(fuzz::Verdict{"m gives an error"});
}

}  // namespace

auto main() -> int {
    const auto coefficient = fuzz::reals(-2.0, 2.0);
    return fuzz::Suite("delay_stability", 20)
        .function("delay_stability", hayes, coefficient, fuzz::reals(-3.0, 3.0), fuzz::reals(0.3, 1.5))
        .function("delay_roots", moved, coefficient, coefficient, fuzz::reals(-0.5, 0.5), fuzz::reals(0.3, 1.2), fuzz::reals(-1.0, 1.0))
        .law("delay_roots of a triangular system", triangular, coefficient, coefficient, fuzz::reals(-1.0, 1.0), fuzz::reals(-1.0, 1.0), fuzz::reals(0.0, 1.5))
        .function("delay_characteristic", matrix_value, coefficient, coefficient, fuzz::reals(0.1, 3.0), coefficient, fuzz::reals(-9.0, 9.0))
        .run();
}
