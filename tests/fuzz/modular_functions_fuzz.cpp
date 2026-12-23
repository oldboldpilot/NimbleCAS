// Fuzz tests for nimblecas.modular_functions (Code Policy Rule 76).
// The laws are the behaviour under the modular group (DLMF 23.15, 23.18), the products 23.17, and the
// modulus K' / K from the elliptic integrals.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.elliptic_integrals;
import nimblecas.elliptic_functions;
import nimblecas.modular_functions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

constexpr double kPi = std::numbers::pi;
const Complex kI{0.0, 1.0};
const Complex kNone{std::nan(""), 0.0};

auto close(Complex a, Complex b, double tolerance) -> bool { return std::abs(a - b) <= tolerance * std::max(std::abs(a), std::abs(b)); }
auto verdict(bool holds, std::string_view what) -> fuzz::Verdict { return holds ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto lambda(Complex t) -> Complex { return modular_lambda(t).value_or(kNone); }
auto invariant(Complex t) -> Complex { return klein_invariant(t).value_or(kNone); }
auto eta(Complex t) -> Complex { return dedekind_eta(t).value_or(kNone); }

auto lambda_laws(Complex t) -> fuzz::Verdict {
    const Complex v = lambda(t);
    // t is rounded in -1 / t and t + 1, and the logarithm of lambda has the slope i pi theta_4^4.
    const double loss = 1e-14 * (1.0 + std::abs(t)) * (1.0 + 1.0 / t.imag()) * (1.0 + 1.0 / t.imag());
    if (!(std::abs(lambda(-1.0 / t) - (1.0 - v)) <= loss * (1.0 + std::abs(v)) * 10.0)) {
        return "lambda(-1 / tau) = 1 - lambda";
    }
    // v - 1 cancels near the cusp 0; 1 - lambda(tau) = lambda(-1 / tau) does not.
    if (!close(-lambda(t + 1.0) * lambda(-1.0 / t), v, loss * (1.0 + std::abs(v)) * 10.0)) {
        return "lambda(tau + 1) = lambda / (lambda - 1)";
    }
    // 23.17.4 in the form of a product: lambda = 16 q prod ((1 + q^(2n)) / (1 + q^(2n - 1)))^8.
    const Complex q = std::exp(kI * kPi * t);
    Complex product = 16.0 * q;
    Complex power = q;
    for (int n = 0; n < 400; ++n) {
        const Complex next = power * q;
        const Complex factor = (1.0 + next) / (1.0 + power);
        product *= std::pow(factor, 8);
        power = next * q;
    }
    return verdict(close(product, v, 1e-10 / std::min(1.0, t.imag())), "the infinite product");
}
// In the fundamental domain of lambda the parameter gives tau back.
auto nome(double m, double turn) -> fuzz::Verdict {
    const Complex at = m * std::polar(1.0, turn);
    const auto k = complex_elliptic_k(at);
    const auto other = complex_elliptic_k(1.0 - at);
    if (!k || !other) {
        return fuzz::skip();
    }
    const Complex tau = kI * *other / *k;
    return verdict(close(lambda(tau), at, 1e-13 * (1.0 + std::abs(tau))), "lambda(i K' / K) = m");
}
auto invariant_laws(Complex t) -> fuzz::Verdict {
    const Complex v = invariant(t);
    if (std::abs(v) > 1e250 || !std::isfinite(std::abs(v))) {
        return fuzz::skip();
    }
    const Complex l = lambda(t);
    const Complex rest = lambda(-1.0 / t);  // 1 - l
    const Complex form = 4.0 / 27.0 * std::pow(1.0 - l + l * l, 3) / (l * l * rest * rest);
    const double size = std::pow(1.0 + std::abs(l), 6) / std::norm(l * rest);
    if (!(std::abs(form - v) <= 1e-13 * size * (1.0 + std::abs(t)) * (1.0 + 1.0 / t.imag()))) {
        return "J in terms of lambda";
    }
    // J - 1 and J from the invariants of the lattice (1, tau).
    const auto g = lattice_invariants({1.0, t}).value_or(ComplexInvariants{kNone, kNone});
    const Complex cube = std::pow(g.g2, 3);
    const Complex square = 27.0 * g.g3 * g.g3;
    if (!(std::abs(v * (cube - square) - cube) <= 1e-13 * (1.0 + std::abs(v)) * (std::abs(cube) + std::abs(square)))) {
        return "J in terms of g2 and g3";
    }
    const double slope = 1e-13 * (1.0 + std::abs(t)) * (1.0 + 1.0 / t.imag()) * (1.0 + 1.0 / t.imag()) * (1.0 + std::abs(v));
    return verdict(std::abs(invariant(-1.0 / t) - v) <= slope && std::abs(invariant(t + 1.0) - v) <= slope, "the modular group");
}
auto eta_laws(Complex t) -> fuzz::Verdict {
    const Complex v = eta(t);
    const double loss = 1e-14 * (1.0 + std::abs(t)) * (1.0 + 1.0 / t.imag()) * (1.0 + 1.0 / t.imag());
    if (!close(eta(t + 1.0), std::polar(1.0, kPi / 12.0) * v, loss) || !close(eta(-1.0 / t), std::sqrt(-kI * t) * v, loss)) {
        return "the modular group";
    }
    // 23.17.8.
    const Complex q = std::exp(2.0 * kI * kPi * t);
    Complex product = std::exp(kI * kPi * t / 12.0);
    Complex power = q;
    for (int n = 0; n < 1000; ++n) {
        product *= 1.0 - power;
        power *= q;
    }
    if (!close(product, v, 1e-10 / std::min(1.0, t.imag()))) {
        return "the infinite product";
    }
    // Weber: eta(tau)^3 = eta(tau / 2) eta(2 tau) eta((tau + 1) / 2) exp(-i pi / 24).
    return verdict(close(v * v * v, eta(t / 2.0) * eta(2.0 * t) * eta((t + 1.0) / 2.0) * std::polar(1.0, -kPi / 24.0), 10.0 * loss), "Weber's product");
}

}  // namespace

auto main() -> int {
    const auto tau = fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::mapped(fuzz::reals(-3.0, 2.0), [](double v) { return std::exp(v); }));
    const auto any = fuzz::mixed(tau, fuzz::complex_of(fuzz::any_real(), fuzz::any_real()), 0.5);
    return fuzz::Suite("fuzz: nimblecas.modular_functions", 400)
        .function("modular_lambda", lambda_laws, tau)
        .function("modular_lambda", nome, fuzz::reals(0.001, 0.95), fuzz::reals(-3.1, 3.1))
        .function("modular_lambda", modular_lambda, any)
        .function("klein_invariant", invariant_laws, tau)
        .function("klein_invariant", klein_invariant, any)
        .function("dedekind_eta", eta_laws, tau)
        .function("dedekind_eta", dedekind_eta, any)
        .run();
}
