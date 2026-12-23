// Mittag-Leffler function for real arguments.
// @author Olumuyiwa Oluwasanmi
//
// Two methods. The power series, summed in double-double, serves positive x and moderate
// negative x. Elsewhere the inverse Laplace representation
//     E_{a,b}(x) = 1/(2 pi i) int e^s s^(a-b) / (s^a - x) ds
// is integrated by the trapezoidal rule on a parabola s = mu (1 + iu)^2, adding the residues of
// the poles the parabola leaves on its right.

module nimblecas.fractional;

import std;
import nimblecas.core;
import nimblecas.doubledouble;
import :gamma;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kTolerance = 1e-10;

struct Estimate {
    double value{};
    double error{};
};

auto acceptable(const Estimate& e) -> bool {
    return std::isfinite(e.value) && std::abs(e.value) >= 1e-290 &&
           e.error <= kTolerance * std::abs(e.value);
}

// alpha k + beta without rounding the product.
auto gamma_argument(MittagLefflerOrder order, double k) -> DoubleDouble {
    return two_prod(order.alpha, k).add(DoubleDouble::from_double(order.beta));
}

auto series(MittagLefflerOrder order, double x, double radius) -> std::optional<Estimate> {
    constexpr int kMaxTerms = 6000;
    const DoubleDouble log_x = dd::log(DoubleDouble::from_double(std::abs(x)));
    // Past this argument the terms only decrease.
    const double peak = std::max(2.0, radius + 2.0);
    DoubleDouble sum{};
    double absolute = 0.0;
    double previous = 0.0;
    for (int k = 0; k < kMaxTerms; ++k) {
        const DoubleDouble z = gamma_argument(order, k);
        const dd::Signed g = dd::reciprocal_gamma(z);
        double magnitude = 0.0;
        if (g.sign != 0) {
            const DoubleDouble exponent =
                log_x.multiply(DoubleDouble::from_double(k)).add(g.log_abs);
            if (exponent.hi > 690.0) {
                return std::nullopt;
            }
            DoubleDouble term = dd::exp(exponent);
            magnitude = term.hi;
            if ((g.sign < 0) != (x < 0.0 && k % 2 != 0)) {
                term = term.negate();
            }
            sum = sum.add(term);
            absolute += magnitude;
        }
        if (z.hi > peak && previous > 0.0 && magnitude < previous) {
            const double tail = magnitude / (1.0 - std::min(magnitude / previous, 0.999));
            if (tail <= 1e-30 * absolute) {
                const double value = sum.hi;
                return Estimate{value,
                                1e-27 * absolute + tail + kEpsilon * std::abs(value)};
            }
        }
        previous = magnitude;
    }
    return std::nullopt;
}

struct Pole {
    Complex s;
    double reach;  // the parabola of parameter mu passes left of the pole if reach > mu
};

struct Contour {
    Estimate estimate;
    bool overflow{};
};

// The poles of s^a = x on the principal sheet.
auto poles(double alpha, double x, double radius) -> std::vector<Pole> {
    std::vector<Pole> out;
    const double argument = x < 0.0 ? std::numbers::pi : 0.0;
    const int span = static_cast<int>(alpha / 2.0) + 1;
    for (int j = -span - 1; j <= span; ++j) {
        const double angle = (argument + 2.0 * std::numbers::pi * j) / alpha;
        if (std::abs(angle) < std::numbers::pi - 1e-12) {
            const double half = std::cos(angle / 2.0);
            out.push_back({std::polar(radius, angle), radius * half * half});
        }
    }
    return out;
}

// One parabola, with `extracted` leading terms of the expansion in 1/x taken out of the
// integrand and added exactly; this removes the cancellation at large |x|.
auto contour(MittagLefflerOrder order, double x, std::span<const Pole> singularities, double mu,
             int extracted) -> std::optional<Contour> {
    const double alpha = order.alpha;
    const double beta = order.beta;
    double distance = 1.0;  // to the branch point, in the u plane
    for (const Pole& p : singularities) {
        distance = std::min(distance, std::abs(std::sqrt(p.reach / mu) - 1.0));
    }
    if (distance < 0.1) {
        return std::nullopt;
    }

    struct Node {
        Complex term;
        double weight;  // modulus, enlarged by the rounding error of the exponentials
    };
    const auto node = [&](double u) -> Node {
        const Complex s = mu * Complex{1.0 - u * u, 2.0 * u};
        const Complex log_s = std::log(s);
        const Complex power = std::exp(alpha * log_s);
        Complex f = std::exp(s + (alpha - beta) * log_s) / (power - x);
        for (int i = 0; i < extracted; ++i) {
            f *= power / x;
        }
        const Complex term = f * Complex{1.0, u};
        return {term, std::abs(term) * (2.0 + std::abs(s) +
                                        (std::abs(alpha - beta) + alpha) * std::abs(log_s))};
    };

    double h = distance / 8.0;
    Complex sum = node(0.0).term * 0.5;
    double weight = node(0.0).weight * 0.5;
    double end = 0.0;
    bool finished = false;
    int small = 0;
    for (int k = 1; k < 20000; ++k) {
        end = k * h;
        const Node n = node(end);
        sum += n.term;
        weight += n.weight;
        small = std::abs(n.term) <= 1e-19 * std::abs(sum) || n.weight <= 1e-19 * weight
                    ? small + 1
                    : 0;
        if (small > 8 && mu * (end * end - 1.0) > 40.0) {
            finished = true;
            break;
        }
    }
    if (!finished) {
        return std::nullopt;
    }
    const double scale = 2.0 * mu / std::numbers::pi;
    double integral = sum.real() * h * scale;
    double change = std::abs(integral);
    for (int halving = 0; halving < 3; ++halving) {
        const double midpoint = h / 2.0;
        const int count = static_cast<int>(std::ceil(end / h));
        for (int k = 0; k < count; ++k) {
            const Node n = node(midpoint + k * h);
            sum += n.term;
            weight += n.weight;
        }
        h = midpoint;
        const double refined = sum.real() * h * scale;
        change = std::abs(refined - integral);
        integral = refined;
        if (change <= 1e-13 * std::abs(integral)) {
            break;
        }
    }

    Contour out;
    double value = integral;
    double error = change + 2.0 * kEpsilon * weight * h * scale;

    double factor = 1.0;
    for (int k = 0; k < extracted; ++k) {
        factor /= x;
        const DoubleDouble argument =
            DoubleDouble::from_double(beta).subtract(two_prod(alpha, k + 1.0));
        const dd::Signed g = dd::reciprocal_gamma(argument);
        if (g.sign == 0) {
            continue;
        }
        if (g.log_abs.hi > 690.0) {
            return std::nullopt;
        }
        const double term = -factor * g.sign * dd::exp(g.log_abs).hi;
        value += term;
        error += 4.0 * kEpsilon * std::abs(term);
    }

    const double sensitivity = 1.0 + std::abs(std::log(std::abs(x))) / alpha;
    for (const Pole& p : singularities) {
        if (p.reach <= mu) {
            continue;
        }
        const Complex log_s = std::log(p.s);
        const Complex exponent = p.s + (1.0 - beta) * log_s - std::log(alpha);
        if (exponent.real() > 709.7) {
            out.overflow = true;
            return out;
        }
        const Complex residue = std::exp(exponent);
        value += residue.real();
        error += 4.0 * kEpsilon * std::abs(residue) *
                 (1.0 + (std::abs(p.s) + std::abs(1.0 - beta) + std::abs(exponent)) * sensitivity);
    }
    out.estimate = {value, error};
    return out;
}

// Integrates on several parabolas; the answer must be confirmed by a second one.
auto by_contour(MittagLefflerOrder order, double x, double radius) -> Result<Estimate> {
    const std::vector<Pole> singularities = poles(order.alpha, x, radius);
    std::vector<Estimate> results;
    bool overflow = false;
    const auto attempt = [&](double mu) {
        for (const int extracted : {0, 2}) {
            if (extracted != 0 && std::abs(x) < 4.0) {
                continue;
            }
            const auto c = contour(order, x, singularities, mu, extracted);
            if (!c) {
                continue;
            }
            overflow = overflow || c->overflow;
            if (!c->overflow && std::isfinite(c->estimate.value) &&
                std::isfinite(c->estimate.error)) {
                results.push_back(c->estimate);
            }
        }
    };
    for (const double mu : {1.0, 3.0, 7.0, 0.3, 15.0}) {
        attempt(mu);
    }
    if (order.beta > 4.0) {
        attempt(order.beta);
        attempt(order.beta * 1.6);
    }
    if (overflow) {
        return make_error<Estimate>(MathError::overflow);
    }
    if (results.size() < 2) {
        return make_error<Estimate>(MathError::not_converged);
    }
    std::ranges::sort(results, {}, &Estimate::error);
    Estimate best = results.front();
    best.error = std::max(best.error, std::abs(best.value - std::next(results.begin())->value));
    return best;
}

}  // namespace

auto mittag_leffler_estimate(MittagLefflerOrder order, double x) -> Result<MittagLefflerValue> {
    using Value = MittagLefflerValue;
    const auto [alpha, beta] = order;
    if (!(alpha > 0.0) || !std::isfinite(alpha) || !std::isfinite(beta) || !std::isfinite(x)) {
        return make_error<Value>(MathError::domain_error);
    }
    if (std::abs(beta) > 150.0) {
        return make_error<Value>(MathError::not_implemented);
    }
    if (x == 0.0) {
        const dd::Signed g = dd::reciprocal_gamma(DoubleDouble::from_double(beta));
        if (g.sign == 0) {
            return Value{0.0, 0.0};
        }
        const double value = g.sign * dd::exp(g.log_abs).hi;
        return Value{value, kEpsilon * std::abs(value)};
    }
    // E_{1,-m}(x) = x^(m+1) e^x for m = -1, 0, 1, ...: the series cancels for negative x.
    if (alpha == 1.0 && beta <= 1.0 && beta == std::floor(beta)) {
        const double value = std::pow(x, 1.0 - beta) * std::exp(x);
        if (!std::isfinite(value)) {
            return make_error<Value>(x > 0.0 ? MathError::overflow : MathError::not_converged);
        }
        if (std::abs(value) < 1e-290) {
            return make_error<Value>(MathError::not_converged);
        }
        return Value{value, 4.0 * kEpsilon * std::abs(value)};
    }
    // |x|^(1/alpha): the size of the largest term of the series is about e to this power.
    const double radius = std::pow(std::abs(x), 1.0 / alpha);
    if (radius <= (x > 0.0 ? 1000.0 : 45.0)) {
        if (const auto s = series(order, x, radius); s && acceptable(*s)) {
            return Value{s->value, s->error};
        }
    }
    if (!std::isfinite(radius)) {
        return make_error<Value>(x > 0.0 ? MathError::overflow : MathError::not_converged);
    }
    if (alpha > 64.0) {
        return make_error<Value>(MathError::not_converged);
    }
    const auto c = by_contour(order, x, radius);
    if (!c) {
        return make_error<Value>(c.error());
    }
    if (!acceptable(*c)) {
        return make_error<Value>(MathError::not_converged);
    }
    return Value{c->value, c->error};
}

auto mittag_leffler(MittagLefflerOrder order, double x) -> Result<double> {
    return mittag_leffler_estimate(order, x).transform(
        [](const MittagLefflerValue& v) { return v.value; });
}

}  // namespace nimblecas
