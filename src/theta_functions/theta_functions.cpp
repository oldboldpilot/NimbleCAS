// Implementation of nimblecas.theta_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.theta_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
using Jet = std::vector<WideComplex>;  // Taylor coefficients in h
constexpr double kLargest = 1e15;
constexpr int kMostDerivatives = 12;
constexpr std::int64_t kStop = WideReal::kBits + 16;

auto imaginary(const WideReal& v) -> WideComplex { return {WideReal{}, v}; }
auto number(double v) -> WideComplex { return WideComplex{v}; }

auto product(const Jet& a, const Jet& b) -> Jet {
    Jet out(a.size());
    for (std::size_t n = 0; n < out.size(); ++n) {
        for (std::size_t k = 0; k <= n; ++k) {
            const auto rest = n - k;
            out[n] += a[k] * b[rest];
        }
    }
    return out;
}

// c_k rate^k / k!: the jet of front exp(rate h).
auto exponential(const WideComplex& front, const WideComplex& rate, std::size_t size) -> Jet {
    Jet out;
    WideComplex term = front;
    for (std::size_t k = 1; k <= size; ++k) {
        out.push_back(term);
        term *= rate / number(static_cast<double>(k));
    }
    return out;
}

auto is_odd(const WideReal& n) -> bool { return wide_sincos_pi(n).cos.negative(); }

// The series for tau in the fundamental domain. A term is
//     (sign) exp(i pi tau v^2 + 2 i v z),   v = n (theta_3, 4) or n + 1/2 (theta_1, 2),
// and the largest is at v = -Im z / (pi Im tau).
auto series(int j, const WideComplex& z, const WideComplex& tau, std::size_t size) -> Jet {
    const bool alternating = j == 1 || j == 4;
    const WideReal offset{j <= 2 ? 0.5 : 0.0};
    const WideReal centre = (-(z.im / (wide_pi() * tau.im)) - offset).nearest_integer();
    const WideReal start = centre + offset;
    const WideComplex turn = imaginary(wide_pi()) * tau;
    const WideComplex slope = imaginary(2.0) * z;
    Jet sum(size);
    const auto add = [&](const WideComplex& term, const WideReal& v) {
        const WideComplex rate = imaginary(v.scaled(1));
        WideComplex coefficient = term;
        double k = 0.0;
        for (WideComplex& c : sum) {
            c += coefficient;
            k += 1.0;
            coefficient *= rate / number(k);
        }
    };
    const WideComplex first = wide_exp(turn * WideComplex{start * start} + slope * WideComplex{start});
    const WideComplex peak = alternating && is_odd(centre) ? -first : first;
    add(peak, start);
    // Up and down from the largest term; the ratio of neighbours gets a factor q^2 each time.
    const WideComplex square = wide_exp(turn.scaled(1));
    for (const double direction : {1.0, -1.0}) {
        const WideComplex step{direction};
        WideComplex ratio = wide_exp(turn * (WideComplex{start.scaled(1)} * step + number(1.0)) + slope * step);
        WideComplex term = peak;
        WideReal v = start;
        for (int k = 0; k < 4000; ++k) {
            term *= alternating ? -ratio : ratio;
            v += WideReal{direction};
            add(term, v);
            ratio *= square;
            // The factors 2v of the derivatives grow slowly: a few more bits hold them.
            if (!term.defined() || term.is_zero() || term.exponent() < peak.exponent() - kStop - 6 * static_cast<std::int64_t>(size)) {
                break;
            }
        }
    }
    if (j == 1) {
        // sum (-1)^n exp(..) = i theta_1.
        for (WideComplex& c : sum) {
            c *= imaginary(-1.0);
        }
    }
    return sum;
}

auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

// The checks of the interface; nothing when all is well.
auto refusal(int j, Complex z, Complex tau, int derivative) -> std::optional<MathError> {
    if (j < 1 || j > 4 || derivative < 0 || !finite(z) || !finite(tau) || !(tau.imag() > 0.0)) {
        return MathError::domain_error;
    }
    if (derivative > kMostDerivatives || std::abs(z) > kLargest || std::abs(tau) > kLargest || tau.imag() < 1.0 / kLargest) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

auto derivative_value(int j, const WideComplex& z, const WideComplex& tau, int derivative) -> Result<Complex> {
    WideComplex v = wide_theta(j, z, tau, derivative).back();
    for (int k = 2; k <= derivative; ++k) {
        v *= number(k);
    }
    return rounded_or_overflow(v);
}

}  // namespace

auto rounded_or_overflow(const WideComplex& v) -> Result<Complex> {
    return v.defined() ? v.rounded() : make_error<Complex>(MathError::overflow);
}

auto wide_theta(int j, const WideComplex& z, const WideComplex& tau, int order) -> std::vector<WideComplex> {
    if (j < 1 || j > 4 || order < 0 || order > 100 || !(tau.im > WideReal{})) {
        return {};
    }
    const auto size = static_cast<std::size_t>(order) + 1;
    const int index = j;
    WideComplex t = tau;
    WideComplex argument = z;
    // f(z + h) = factor(h) g(argument + scale h | t), where factor is a jet.
    Jet factor(size);
    factor.front() = 1.0;
    WideComplex scale{1.0};
    for (int round = 0; round < 400; ++round) {
        const WideReal n = t.re.nearest_integer();
        if (!n.is_zero()) {
            // 20.7.26 - 20.7.29: theta_1 and theta_2 get exp(i pi / 4) for each step, 3 and 4 change places.
            t.re -= n;
            if (j <= 2) {
                const WideSinCos turn = wide_sincos_pi(n.scaled(-2));
                for (WideComplex& c : factor) {
                    c *= WideComplex{turn.cos, turn.sin};
                }
            } else if (is_odd(n)) {
                j = 7 - j;
            }
        }
        // 20.2(ii): argument = a + m pi t + k pi with a in the central cell. Without this the factor of the
        // inversion and the series after it are huge and tiny where their product is moderate.
        const WideComplex period = WideComplex{wide_pi()} * t;
        const WideReal m = (argument.im / period.im).nearest_integer();
        argument -= WideComplex{m} * period;
        const WideReal k = (argument.re / wide_pi()).nearest_integer();
        argument.re -= k * wide_pi();
        const bool negative = ((j == 1 || j == 4) && is_odd(m)) != (j <= 2 && is_odd(k));
        const WideComplex twice = imaginary(-m.scaled(1));
        const WideComplex growth = wide_exp(twice * argument - imaginary(m * m) * period);
        factor = product(factor, exponential(negative ? -growth : growth, twice * scale, size));
        if (!(t.norm() < WideReal{1.0})) {
            break;
        }
        // 20.7.30 - 20.7.33 with t' = -1 / t: theta_j(z | t) = (-i t)^(-1/2) exp(i t' z^2 / pi) theta_j'(z t' | t'),
        // with a factor -i for theta_1, and 2 and 4 changing places.
        const WideComplex next = number(-1.0) / t;
        const WideComplex rate = imaginary(1.0) * next / WideComplex{wide_pi()};
        WideComplex front = wide_exp(rate * argument * argument) / wide_sqrt(imaginary(-1.0) * t);
        if (j == 1) {
            front *= imaginary(-1.0);
        }
        // exp(rate ((a + s h)^2 - a^2)) by its recurrence: k c_k = 2 rate a s c_(k-1) + 2 rate s^2 c_(k-2).
        const WideComplex linear = (rate * argument * scale).scaled(1);
        const WideComplex quadratic = (rate * scale * scale).scaled(1);
        Jet gauss;
        WideComplex before;
        WideComplex last = front;
        for (std::size_t k = 1; k <= size; ++k) {
            gauss.push_back(last);
            before = std::exchange(last, (linear * last + quadratic * before) / number(static_cast<double>(k)));
        }
        factor = product(factor, gauss);
        argument *= next;
        scale *= next;
        t = next;
        j = j == 2 ? 4 : j == 4 ? 2 : j;
    }
    Jet inner = series(j, argument, t, size);
    WideComplex power{1.0};
    for (WideComplex& c : inner) {
        c *= power;
        power *= scale;
    }
    Jet value = product(factor, inner);
    if (z.is_zero()) {
        // Parity, which rounding would hide: theta_1 is odd, the others are even.
        for (auto [k, c] : std::views::enumerate(value)) {
            if ((k % 2 != 0) != (index == 1)) {
                c = {};
            }
        }
    }
    return value;
}

auto complex_theta(int j, Complex z, Complex tau, int derivative) -> Result<Complex> {
    if (const auto error = refusal(j, z, tau, derivative)) {
        return make_error<Complex>(*error);
    }
    return derivative_value(j, z, tau, derivative);
}

auto complex_theta_nome(int j, Complex z, Complex q, int derivative) -> Result<Complex> {
    if (!finite(q) || !(WideComplex{q}.norm() < WideReal{1.0})) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (q == Complex{}) {
        const auto error = refusal(j, z, {0.0, 1.0}, derivative);
        return error ? make_error<Complex>(*error) : Result<Complex>{j >= 3 && derivative == 0 ? 1.0 : 0.0};
    }
    const WideComplex tau = wide_log(WideComplex{q}) / imaginary(wide_pi());
    if (const auto error = refusal(j, z, {tau.re.to_double(), tau.im.to_double()}, derivative)) {
        return make_error<Complex>(*error);
    }
    return derivative_value(j, z, tau, derivative);
}

auto neville_theta(NevilleKind kind, Complex z, Complex tau) -> Result<Complex> {
    if (const auto error = refusal(1, z, tau, 0)) {
        return make_error<Complex>(*error);
    }
    const WideComplex t{tau};
    const WideComplex root = wide_theta(3, {}, t, 0).front();
    const WideComplex square = root * root;
    const WideComplex u = WideComplex{z} / square;
    if (kind == NevilleKind::s) {
        return rounded_or_overflow(square * wide_theta(1, u, t, 0).front() / wide_theta(1, {}, t, 1).back());
    }
    const int j = kind == NevilleKind::c ? 2 : kind == NevilleKind::d ? 3 : 4;
    return rounded_or_overflow(wide_theta(j, u, t, 0).front() / wide_theta(j, {}, t, 0).front());
}

}  // namespace nimblecas
