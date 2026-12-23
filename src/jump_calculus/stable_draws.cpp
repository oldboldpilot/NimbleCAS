// Exact simulation of stable and tempered stable increments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.jump_calculus;

import std;
import nimblecas.core;
import nimblecas.rng;

namespace nimblecas {

namespace {

constexpr double kPi = std::numbers::pi;

auto exponential_draw(Rng& rng) -> double {
    double e = 0.0;
    while (e == 0.0) {
        e = -std::log1p(-rng.next_unit());
    }
    return e;
}

}  // namespace

auto draw_stable(double alpha, double beta, Rng& rng) -> Result<double> {
    if (!(alpha > 0.0 && alpha <= 2.0 && std::abs(beta) <= 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const double u = kPi * (rng.next_unit() - 0.5);
    const double e = exponential_draw(rng);
    double x = 0.0;
    if (alpha == 1.0) {
        const double lean = 0.5 * kPi + beta * u;
        x = beta == 0.0 ? std::tan(u) : (lean * std::tan(u) - beta * std::log(0.5 * kPi * e * std::cos(u) / lean)) * 2.0 / kPi;
    } else {
        const double skew = beta * std::tan(0.5 * kPi * alpha);
        const double angle = alpha * u + std::atan(skew);
        // The logarithm of the size, because its factors may overflow where the product does not.
        const double size = std::log1p(skew * skew) / (2.0 * alpha) - std::log(std::cos(u)) / alpha +
                            (1.0 - alpha) / alpha * (std::log(std::cos(u - angle)) - std::log(e));
        x = std::sin(angle) * std::exp(size);
    }
    return std::isfinite(x) ? Result<double>{x} : make_error<double>(MathError::overflow);
}

auto draw_tempered_stable(const TemperedStable& law, double t, Rng& rng) -> Result<double> {
    const auto& [c, alpha, decay] = law;
    if (!(c > 0.0 && alpha > 0.0 && alpha < 1.0 && decay >= 0.0 && t >= 0.0 && std::isfinite(c * t) && std::isfinite(decay))) {
        return make_error<double>(MathError::domain_error);
    }
    // The stable increment X has E exp(-q X) = exp(-k q^alpha), and is accepted with probability exp(-decay X), so with
    // exp(-k decay^alpha) in all. In m equal steps that is at least 1 / e for each.
    const double k = c * t * std::tgamma(1.0 - alpha) / alpha;
    const double steps = std::max(1.0, std::ceil(k * std::pow(decay, alpha)));
    if (!(steps <= 3e5)) {
        return make_error<double>(MathError::not_implemented);
    }
    double total = 0.0;
    if (k == 0.0) {
        return total;
    }
    // For beta = 1, E exp(-q S) = exp(-q^alpha / cos(pi alpha / 2)).
    const double scale = std::exp((std::log(k / steps) + std::log(std::cos(0.5 * kPi * alpha))) / alpha);
    for (double i = 0.0; i < steps; i += 1.0) {
        while (true) {
            const auto draw = draw_stable(alpha, 1.0, rng);
            const double x = draw ? scale * *draw : std::numeric_limits<double>::infinity();
            if (decay == 0.0 && !std::isfinite(x)) {
                return make_error<double>(MathError::overflow);
            }
            if (rng.next_unit() < std::exp(-decay * x)) {
                total += x;
                break;
            }
        }
    }
    return std::isfinite(total) ? Result<double>{total} : make_error<double>(MathError::overflow);
}

}  // namespace nimblecas
