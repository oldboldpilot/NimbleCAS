// Implementation of nimblecas.coulomb_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.coulomb_functions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

constexpr int kMostEll = 1000;
constexpr int kMostTerms = 20'000;

auto check(int ell, double a, double b) -> std::optional<MathError> {
    if (ell < 0 || !std::isfinite(a) || !std::isfinite(b)) {
        return MathError::domain_error;
    }
    return ell > kMostEll ? std::optional{MathError::not_implemented} : std::nullopt;
}

// 33.2.7, 33.2.8.
auto h_plus(int ell, double eta, double rho) -> WideBall {
    const WideReal order{ell + 1.0};
    const WideComplex a{order, WideReal{eta}};
    const WideComplex twice{WideReal{}, WideReal{-2.0} * WideReal{rho}};
    const WideComplex gamma = wide_gamma(a);
    // exp(i (rho - eta log(2 rho) - l pi / 2)) without the phase shift, which is that of Gamma(a).
    const WideReal angle = WideReal{rho} - WideReal{eta} * wide_log(WideReal{2.0} * WideReal{rho}) - WideReal{static_cast<double>(ell)} * wide_pi().scaled(-1);
    const auto turn = wide_sincos(angle);
    const WideBall phase{WideComplex{turn.cos, turn.sin} * gamma * WideComplex{WideReal{1.0} / wide_abs(gamma)}, std::max<std::int64_t>(angle.exponent(), 0) - 470};
    return phase * ball_pow(twice, a) * ball_tricomi_u(a, WideComplex{order.scaled(1)}, twice);
}

// f, h and A(epsilon, l) of 33.14, from the power series 33.19.
struct Threshold {
    WideBall f;
    WideBall h;
    WideReal a;
};

// A sum with the size of its largest term.
struct Sum {
    WideReal value;
    std::int64_t largest = -(std::int64_t{1} << 60);
    auto add(const WideReal& v) -> void {
        value += v;
        largest = std::max(largest, v.exponent());
    }
    [[nodiscard]] auto ball() const -> WideBall { return WideBall{WideComplex{value}, largest - 480}; }
};

// The product of 1 + epsilon k^2 for k = 1, .., l without k = left_out.
auto product_a(double epsilon, int ell, int left_out) -> WideReal {
    WideReal out{1.0};
    for (const int k : std::views::iota(1, ell + 1)) {
        if (k != left_out) {
            out *= WideReal{1.0} + WideReal{epsilon} * WideReal{static_cast<double>(k) * k};
        }
    }
    return out;
}

// 2 ln|2 r / kappa| + Re psi(l + 1 + kappa) + Re psi(kappa - l), times A: psi(kappa - l) is reduced to
// psi(kappa + l + 1), so that its poles cancel the zeros of A.
auto logarithm(double epsilon, int ell, double r, const WideReal& a) -> WideBall {
    const WideReal two_r = WideReal{2.0} * WideReal{std::abs(r)};
    if (epsilon == 0.0) {
        return WideBall{WideComplex{wide_log(two_r).scaled(1)}, wide_log(two_r).exponent() - 480};
    }
    // |kappa|; for epsilon < 0 kappa is real and has the sign of r, but 33.14.7 needs Gamma(l + 1 - kappa) only,
    // and with S = 0 for r < 0 the real part of psi is that at |kappa|.
    const WideReal size = WideReal{1.0} / wide_sqrt(WideReal{std::abs(epsilon)});
    const WideComplex kappa = epsilon < 0.0 ? WideComplex{size} : WideComplex{WideReal{}, size};
    const WideReal psi = wide_digamma(kappa + WideComplex{ell + 1.0}).re;
    const WideReal logs = (wide_log(two_r) - wide_log(size) + psi).scaled(1);
    const std::int64_t width = std::max({wide_log(two_r).exponent(), wide_log(size).exponent(), psi.exponent(), std::int64_t{1}});
    WideReal value = logs * a;
    if (epsilon < 0.0) {
        // sum_(j = -l)^l A / (kappa + j).
        WideReal rest = a;
        for (const int k : std::views::iota(1, ell + 1)) {
            rest += product_a(epsilon, ell, k).scaled(1);
        }
        value -= rest / size;
    }
    return WideBall{WideComplex{value}, std::max(width + a.exponent(), value.exponent()) - 460};
}

auto threshold(double epsilon, int ell, double r, bool second) -> Threshold {
    const WideReal e{epsilon};
    const WideReal x{r};
    const auto real = [](double v) { return WideReal{v}; };
    const WideReal a = product_a(epsilon, ell, 0);
    if (r == 0.0) {
        return {WideBall{0.0}, WideBall{MathError::domain_error}, a};
    }
    // alpha_k r^(k+l+1) and delta_k r^(k+l+1): the powers are taken into the coefficients.
    const WideReal factorial = wide_gamma(WideComplex{2.0 * ell + 2.0}).re;  // (2l + 1)!
    const WideReal start = wide_power(WideComplex{x.scaled(1)}, ell + 1).re / factorial;
    Sum f;
    Sum delta_sum;
    Sum gamma_sum;
    WideReal alpha = start;
    WideReal alpha_before;
    WideReal delta;
    WideReal delta_before;
    WideReal psi_sum;
    WideReal beta_next;
    if (second) {
        // gamma_k and beta_k up to k = 2l + 2 (33.19.4, 33.19.7).
        WideReal gamma{1.0};
        WideReal gamma_before;
        WideReal beta;
        WideReal beta_before;
        WideReal weight = factorial / real(2.0 * ell + 1.0) * wide_power(WideComplex{x.scaled(1)}, -ell).re;  // (2l - k)! / k! (2r)^(k-l)
        for (const int k : std::views::iota(0, 2 * ell + 1)) {
            gamma_sum.add(weight * gamma);
            if (k < 2 * ell) {
                weight = weight * x.scaled(1) / real((2.0 * ell - k) * (k + 1.0));
            }
            const double n = k + 1.0;
            const WideReal factor = (e * real((n - 1.0) * (n - 2.0 * ell - 2.0))).scaled(-2);
            const WideReal next_gamma = gamma - factor * gamma_before;
            const WideReal next_beta = beta - factor * beta_before - (e * real(n - 1.0) * gamma_before).scaled(-1);
            gamma_before = std::exchange(gamma, next_gamma);
            beta_before = std::exchange(beta, next_beta);
        }
        const double last = 2.0 * ell + 2.0;
        beta_next = beta - (e * real(last - 1.0) * gamma_before).scaled(-1);
        psi_sum = wide_digamma(WideComplex{2.0 * ell + 2.0}).re - wide_euler_gamma();
        delta = (beta - (psi_sum * a).scaled(1)) * alpha;
    }
    f.add(alpha);
    delta_sum.add(delta);
    int small = 0;
    for (int k = 1; k < kMostTerms && small < 3; ++k) {
        const WideReal under = real(k * (k + 2.0 * ell + 1.0));
        const WideReal next_alpha = -(x * alpha.scaled(1) + e * x * x * alpha_before) / under;
        if (second) {
            WideReal next_delta = -(x * delta.scaled(1) + e * x * x * delta_before + (real(2.0 * k + 2.0 * ell + 1.0) * a * next_alpha).scaled(1)) / under;
            if (k == 1) {
                next_delta = (beta_next - ((psi_sum + real(1.0) + real(1.0) / real(2.0 * ell + 2.0)) * a).scaled(1)) * next_alpha;
            }
            delta_before = std::exchange(delta, next_delta);
        }
        alpha_before = std::exchange(alpha, next_alpha);
        f.add(alpha);
        delta_sum.add(delta);
        small = alpha.exponent() < f.largest - 520 && (!second || delta.exponent() < delta_sum.largest - 520) ? small + 1 : 0;
    }
    if (small < 3) {
        return {WideBall{MathError::not_implemented}, WideBall{MathError::not_implemented}, a};
    }
    Threshold out{f.ball(), {}, a};
    if (second) {
        out.h = (gamma_sum.ball().scaled(1) - delta_sum.ball() - logarithm(epsilon, ell, r, a) * out.f) / ball_pi().scaled(1);
    }
    return out;
}

// B(epsilon, l) of 33.14.10.
auto factor_b(double epsilon, const WideReal& a) -> WideReal {
    if (epsilon <= 0.0) {
        return a;
    }
    const WideReal exponent = wide_pi().scaled(1) / wide_sqrt(WideReal{epsilon});
    // 1 - exp(-t) = 2 exp(-t/2) sinh(t/2).
    return a * wide_exp(exponent.scaled(-1)) / wide_sinh(exponent.scaled(-1)).scaled(1);
}

auto normalized(double epsilon, int ell, double r, bool second) -> Result<double> {
    if (const auto e = check(ell, epsilon, r)) {
        return make_error<double>(*e);
    }
    if (second && r == 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    const Threshold t = threshold(epsilon, ell, r, second);
    const WideReal b = factor_b(epsilon, t.a);
    if (b.negative() || (second && b.is_zero())) {
        return make_error<double>(MathError::domain_error);
    }
    const WideReal root = second ? WideReal{1.0} / wide_sqrt(b.scaled(1)) : wide_sqrt(b.scaled(-1));
    return ((second ? t.h : t.f) * WideBall{WideComplex{root}, root.exponent() - 470}).rounded_real();
}

}  // namespace

auto coulomb_h_plus(int ell, double eta, double rho) -> Result<std::complex<double>> {
    if (const auto e = check(ell, eta, rho)) {
        return make_error<std::complex<double>>(*e);
    }
    return rho > 0.0 ? h_plus(ell, eta, rho).rounded() : make_error<std::complex<double>>(MathError::domain_error);
}
auto coulomb_h_minus(int ell, double eta, double rho) -> Result<std::complex<double>> {
    return coulomb_h_plus(ell, eta, rho).transform([](std::complex<double> v) { return std::conj(v); });
}
auto coulomb_f(double epsilon, int ell, double r) -> Result<double> {
    if (const auto e = check(ell, epsilon, r)) {
        return make_error<double>(*e);
    }
    return threshold(epsilon, ell, r, false).f.rounded_real();
}
auto coulomb_h(double epsilon, int ell, double r) -> Result<double> {
    if (const auto e = check(ell, epsilon, r)) {
        return make_error<double>(*e);
    }
    return r == 0.0 ? make_error<double>(MathError::domain_error) : threshold(epsilon, ell, r, true).h.rounded_real();
}
auto coulomb_s(double epsilon, int ell, double r) -> Result<double> { return normalized(epsilon, ell, r, false); }
auto coulomb_c(double epsilon, int ell, double r) -> Result<double> { return normalized(epsilon, ell, r, true); }

// --- Complex degree, parameter and variable (33.13) --------------------------------

namespace {

using Value = std::complex<double>;

auto exponential(const WideComplex& x) -> WideBall {
    const WideBall v = ball_exp(x);
    return v.widened(v.exponent() + std::max<std::int64_t>(x.exponent(), 0) - 480);
}

struct ComplexWave {
    WideComplex ell;
    WideComplex eta;
    WideComplex rho;
    WideBall phase;  // e^(i sigma)
    WideBall lower;  // Gamma(l + 1 - i eta)
};

// e^(i sigma) is the root of Gamma(l + 1 + i eta) / Gamma(l + 1 - i eta) that belongs to the continuous logarithms of Gamma.
auto complex_wave(Value ell, Value eta, Value rho) -> Result<ComplexWave> {
    const auto finite = [](Value v) { return std::isfinite(v.real()) && std::isfinite(v.imag()); };
    if (!finite(ell) || !finite(eta) || !finite(rho)) {
        return make_error<ComplexWave>(MathError::domain_error);
    }
    if (std::abs(ell) > kMostEll || std::abs(eta) > kMostEll || std::abs(rho) > 1e5) {
        return make_error<ComplexWave>(MathError::not_implemented);
    }
    const Value turned{-eta.imag(), eta.real()};
    return zip_results(complex_log_gamma(ell + 1.0 + turned), complex_log_gamma(ell + 1.0 - turned)).and_then([&](const auto& logs) -> Result<ComplexWave> {
        const WideComplex one{1.0};
        const WideComplex a = WideComplex{ell} + one + WideComplex{turned};
        const WideComplex b = WideComplex{ell} + one - WideComplex{turned};
        const WideComplex root = wide_sqrt(wide_gamma(a) * wide_reciprocal_gamma(b));
        const WideBall lower = ball_gamma(b);
        if (!root.defined() || root.is_zero() || lower.failure()) {
            return make_error<ComplexWave>(MathError::domain_error);
        }
        const double angle = 0.5 * (std::get<0>(logs).imag() - std::get<1>(logs).imag());
        const Value near = root.scaled(-root.exponent()).rounded().value_or(Value{});
        const bool same = near.real() * std::cos(angle) + near.imag() * std::sin(angle) > 0.0;
        const WideBall phase{same ? root : -root, root.exponent() - 440};
        return ComplexWave{WideComplex{ell}, WideComplex{eta}, WideComplex{rho}, phase, lower};
    });
}

// 33.2.7 for the upper sign, and for the lower one with -i for i.
auto outgoing(const ComplexWave& w, bool upper) -> WideBall {
    const WideReal sign{upper ? 1.0 : -1.0};
    const auto times_i = [&sign](const WideComplex& v) { return WideComplex{-v.im * sign, v.re * sign}; };
    const WideComplex one{1.0};
    const WideComplex z = -times_i(w.rho).scaled(1);
    const WideComplex exponent = (w.eta - times_i(w.ell)) * WideComplex{wide_pi().scaled(-1)} + times_i(w.rho);
    const WideComplex a = w.ell + one + times_i(w.eta);
    const WideBall phase = upper ? w.phase : WideBall{1.0} / w.phase;
    return phase * exponential(exponent) * ball_pow(z, w.ell + one) * ball_tricomi_u(a, (w.ell + one).scaled(1), z);
}

// 33.2.4 with 33.13.1.
auto regular(const ComplexWave& w) -> WideBall {
    const WideComplex one{1.0};
    const WideComplex turned{-w.eta.im, w.eta.re};
    const WideComplex z = WideComplex{w.rho.im, -w.rho.re}.scaled(1);  // -2 i rho
    const WideComplex exponent = w.ell * WideComplex{wide_log(WideReal{2.0})} - w.eta * WideComplex{wide_pi().scaled(-1)} + WideComplex{-w.rho.im, w.rho.re};
    return w.phase * w.lower * exponential(exponent) * ball_pow(w.rho, w.ell + one) * ball_olver_m(w.ell + one + turned, (w.ell + one).scaled(1), z);
}

auto with_wave(Value ell, Value eta, Value rho, bool singular, const auto& f) -> Result<Value> {
    if (singular && rho == Value{}) {
        return make_error<Value>(MathError::domain_error);
    }
    return complex_wave(ell, eta, rho).and_then([&](const ComplexWave& w) { return f(w).rounded(); });
}

}  // namespace

auto complex_coulomb_f(Value ell, Value eta, Value rho) -> Result<Value> { return with_wave(ell, eta, rho, false, regular); }
auto complex_coulomb_g(Value ell, Value eta, Value rho) -> Result<Value> {
    return with_wave(ell, eta, rho, true, [](const ComplexWave& w) { return (outgoing(w, true) + outgoing(w, false)).scaled(-1); });
}
auto complex_coulomb_h_plus(Value ell, Value eta, Value rho) -> Result<Value> {
    return with_wave(ell, eta, rho, true, [](const ComplexWave& w) { return outgoing(w, true); });
}
auto complex_coulomb_h_minus(Value ell, Value eta, Value rho) -> Result<Value> {
    return with_wave(ell, eta, rho, true, [](const ComplexWave& w) { return outgoing(w, false); });
}

}  // namespace nimblecas
