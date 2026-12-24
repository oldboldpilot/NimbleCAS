// NimbleCAS propagators of a free scalar field.
// @author Olumuyiwa Oluwasanmi

module nimblecas.field_propagators;

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.railway;
import nimblecas.special;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto is_finite(Z z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto good_temperature(double t) -> bool { return t >= 0.0 && std::isfinite(t); }
auto bose(double energy, double temperature) -> double { return temperature == 0.0 ? 0.0 : 1.0 / std::expm1(energy / temperature); }
auto without_source(Propagator p) -> bool { return p == Propagator::greater || p == Propagator::lesser || p == Propagator::keldysh; }

// All of them from W = <phi phi_0>; <phi_0 phi> is its conjugate.
auto combined(Propagator which, double t, Z w) -> Z {
    const Z greater = Z{0.0, 1.0} * w;
    const Z lesser = Z{0.0, 1.0} * std::conj(w);
    const double commutator = -2.0 * w.imag();
    switch (which) {
        case Propagator::retarded: return t > 0.0 ? commutator : 0.0;
        case Propagator::advanced: return t < 0.0 ? -commutator : 0.0;
        case Propagator::feynman: return t >= 0.0 ? greater : lesser;
        case Propagator::dyson: return t >= 0.0 ? lesser : greater;
        case Propagator::greater: return greater;
        case Propagator::lesser: return lesser;
        case Propagator::keldysh: return {0.0, 2.0 * w.real()};
    }
    return {};
}
// The factor of delta(|t| - r) / (8 pi r).
auto shell_of(Propagator which, double t) -> double {
    const double sign = t > 0.0 ? 1.0 : -1.0;
    switch (which) {
        case Propagator::retarded: return t > 0.0 ? 2.0 : 0.0;
        case Propagator::advanced: return t < 0.0 ? 2.0 : 0.0;
        case Propagator::feynman: return 1.0;
        case Propagator::dyson: return -1.0;
        case Propagator::greater: return sign;
        case Propagator::lesser: return -sign;
        case Propagator::keldysh: return 0.0;
    }
    return 0.0;
}

// W in the vacuum: the kernel of -Delta + m^2 in one more dimension at the length sqrt(r^2 - (t - i 0)^2).
auto vacuum(int d, double mass, double t, double r) -> Result<Z> {
    const double square = (r - t) * (r + t);
    const double length = std::sqrt(std::abs(square));
    if (square > 0.0) {
        return helmholtz_free(d + 1, mass * mass, length);
    }
    // At i length for t > 0: the kernel for incoming waves, times exp(-i pi (d - 1) / 2).
    return helmholtz_free(d + 1, -mass * mass, length).transform([&](Z g) {
        const Z turned = (d == 1 ? Z{1.0} : d == 2 ? Z{0.0, -1.0} : Z{-1.0}) * std::conj(g);
        return t > 0.0 ? turned : std::conj(turned);
    });
}
// The same kernel at the length sqrt(r^2 - (t - i tau)^2) for tau > 0.
auto at_image(int d, double mass, double t, double r, double tau) -> Result<Z> {
    const Z s = std::sqrt(Z{(r - t) * (r + t) + tau * tau, 2.0 * tau * t});
    if (d == 2) {
        return std::exp(-mass * s) / (4.0 * kPi * s);
    }
    // Beyond that nothing is left of the functions of Bessel.
    if (mass * s.real() > 700.0) {
        return Z{};
    }
    return complex_bessel_k(d == 1 ? 0.0 : 1.0, mass * s).transform([&](Z k) { return d == 1 ? k / (2.0 * kPi) : mass * k / (4.0 * kPi * kPi * s); });
}
// T / (8 pi r) (coth(pi T (r - t)) + coth(pi T (r + t))), written without a difference.
auto massless(double temperature, double t, double r) -> double {
    const double late = std::abs(t);
    const double a = 2.0 * kPi * temperature * std::abs(r - late);
    const double b = 2.0 * kPi * temperature * (r + late);
    const double both = r < late ? 4.0 * kPi * temperature * r : a + b;
    const double rate = r == 0.0 ? 4.0 * kPi * temperature : -std::expm1(-both) / r;
    return temperature / (4.0 * kPi) * rate / (std::expm1(-a) * std::expm1(-b)) * (r < late ? -std::exp(-a) : 1.0);
}

struct Images {
    Z sum;
    int n = 1;
    int small = 0;
};
auto thermal(int d, double mass, double t, double r, double temperature) -> Result<Z> {
    if (d == 3 && mass == 0.0) {
        return Z{massless(temperature, t, r)};
    }
    return vacuum(d, mass, t, r)
        .and_then([&](Z first) {
            return try_while(Images{.sum = first}, [](const Images& s) { return s.small < 3; }, [&](Images s) {
                // The images at n / T and -n / T are conjugates of each other.
                return require(s.n <= 4000, MathError::not_converged).and_then([&] { return at_image(d, mass, t, r, s.n / temperature); }).transform([&](Z g) {
                    s.sum += 2.0 * g.real();
                    s.small = std::abs(g) <= 1e-18 * std::abs(s.sum) ? s.small + 1 : 0;
                    ++s.n;
                    return s;
                });
            });
        })
        .transform([](const Images& s) { return s.sum; });
}

}  // namespace

auto mode_propagator(Propagator which, double energy, double t, double temperature) -> Result<Z> {
    return require(energy > 0.0 && std::isfinite(energy) && std::isfinite(t) && std::isfinite(energy * t) && good_temperature(temperature)).and_then([&] {
        const double n = bose(energy, temperature);
        const Z w{(1.0 + 2.0 * n) * std::cos(energy * t) / (2.0 * energy), -std::sin(energy * t) / (2.0 * energy)};
        return require(is_finite(w), MathError::overflow).transform([&] { return combined(which, t, w); });
    });
}

auto propagator_lines(Propagator which, double energy, double w, double temperature) -> Result<PropagatorLines> {
    return require(energy > 0.0 && std::isfinite(energy) && std::isfinite(w) && good_temperature(temperature) && (without_source(which) || std::abs(w) != energy)).and_then([&] {
        const double n = bose(energy, temperature);
        const double unit = kPi / (2.0 * energy);
        const double principal = 1.0 / ((energy - w) * (energy + w));
        const auto with = [&](double p, double above, double below) { return PropagatorLines{.principal = p, .at_energy = {0.0, unit * above}, .at_minus_energy = {0.0, unit * below}}; };
        const PropagatorLines lines = [&]() -> PropagatorLines {
            switch (which) {
                case Propagator::retarded: return with(principal, 1.0, -1.0);
                case Propagator::advanced: return with(principal, -1.0, 1.0);
                case Propagator::feynman: return with(principal, 1.0 + 2.0 * n, 1.0 + 2.0 * n);
                case Propagator::dyson: return with(-principal, 1.0 + 2.0 * n, 1.0 + 2.0 * n);
                case Propagator::greater: return with(0.0, 2.0 + 2.0 * n, 2.0 * n);
                case Propagator::lesser: return with(0.0, 2.0 * n, 2.0 + 2.0 * n);
                case Propagator::keldysh: return with(0.0, 2.0 + 4.0 * n, 2.0 + 4.0 * n);
            }
            return {};
        }();
        return require(std::isfinite(lines.principal) && is_finite(lines.at_energy) && is_finite(lines.at_minus_energy), MathError::overflow).transform([&] { return lines; });
    });
}

auto field_propagator(Propagator which, int d, double mass, double t, double r, double temperature) -> Result<ConeValue> {
    const bool causal = which == Propagator::retarded || which == Propagator::advanced;
    return require(d >= 1 && d <= 3 && mass >= 0.0 && std::isfinite(mass * mass) && std::isfinite(t) && r >= 0.0 && std::isfinite(r) && std::abs(t) != r && good_temperature(temperature))
        .and_then([&] { return require(causal || mass > 0.0 || d == 3 || (d == 2 && temperature == 0.0)); })
        .and_then([&]() -> Result<Z> {
            if (causal && std::abs(t) < r) {
                return Z{};
            }
            if (causal && d == 1 && mass == 0.0) {
                return Z{(which == Propagator::retarded) == (t > 0.0) ? 0.5 : 0.0};
            }
            // The commutator does not depend on the state.
            return (temperature == 0.0 || causal ? vacuum(d, mass, t, r) : thermal(d, mass, t, r, temperature)).transform([&](Z w) { return combined(which, t, w); });
        })
        .and_then([&](Z value) {
            const double shell = d == 3 && r > 0.0 ? shell_of(which, t) / (8.0 * kPi * r) : 0.0;
            return require(is_finite(value) && std::isfinite(shell), MathError::overflow).transform([&] { return ConeValue{.shell = shell, .value = value}; });
        });
}

}  // namespace nimblecas::green
