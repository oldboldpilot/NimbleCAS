// Implementation of nimblecas.hypergeometric_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hypergeometric_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
constexpr std::int64_t kBits = WideReal::kBits;
constexpr std::int64_t kRound = kBits - 6;  // of one operation
constexpr std::int64_t kElementary = 470;   // of one elementary function or Gamma
constexpr std::int64_t kNeeded = 56;
constexpr int kMostTerms = 20'000;
// A sum with terms of more than 2^kHuge has no certain bits left, or is far outside the range of double.
constexpr std::int64_t kHuge = 20'000;

auto number(double v) -> WideComplex { return WideComplex{v}; }
auto one() -> WideComplex { return number(1.0); }
auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto is_integer(const WideComplex& z) -> bool { return z.im.is_zero() && (z.re - z.re.nearest_integer()).is_zero(); }
// n for z = -n, n = 0, 1, ..
auto end_of(const WideComplex& z) -> std::optional<std::int64_t> {
    if (!is_integer(z) || WideReal{} < z.re || z.re.exponent() > 40) {
        return std::nullopt;
    }
    return static_cast<std::int64_t>(-z.re.to_double());
}
auto inside(const WideComplex& z, double radius) -> bool { return z.norm() < WideReal{radius} * WideReal{radius}; }
auto modulus(const WideComplex& v) -> double { return wide_abs(v).to_double(); }
auto positive(std::int64_t v) -> std::int64_t { return std::max<std::int64_t>(v, 0); }

}  // namespace

// --- Numbers with an error ----------------------------------------------------------

auto WideBall::bits() const -> std::int64_t {
    if (failure_ || !value_.defined()) {
        return 0;
    }
    return error_ == kExact ? kBits : value_.is_zero() ? 0 : value_.exponent() - error_;
}
auto WideBall::widened(std::int64_t error) const -> WideBall {
    WideBall out = *this;
    out.error_ = std::max(error_, error) + (error_ == kExact || error == kExact ? 0 : 1);
    return out;
}
auto WideBall::scaled(std::int64_t n) const -> WideBall {
    WideBall out = *this;
    out.value_ = value_.scaled(n);
    out.error_ = error_ == kExact ? kExact : error_ + n;
    return out;
}
auto WideBall::operator-() const -> WideBall {
    WideBall out = *this;
    out.value_ = -value_;
    return out;
}

namespace {

// Why a part with this exponent is not certain enough, if so. Below the range of double the size is enough.
auto doubt(const WideBall& b, std::int64_t exponent) -> std::optional<MathError> {
    if (b.failure()) {
        return b.failure();
    }
    if (!b.value().defined()) {
        return MathError::overflow;
    }
    // Less than its own tiny error: a sum whose terms cancel, 0.
    const bool vanishes = (exponent < -1100 && b.error() < -1100) || (exponent <= b.error() && b.error() < -400);
    return vanishes || b.error() == WideBall::kExact || exponent - b.error() >= kNeeded ? std::nullopt : std::optional{MathError::not_implemented};
}
auto moved(std::int64_t error, std::int64_t by) -> std::int64_t { return error == WideBall::kExact ? WideBall::kExact : error + by; }

}  // namespace

auto WideBall::rounded() const -> Result<Complex> {
    const auto e = doubt(*this, value_.exponent());
    return e ? make_error<Complex>(*e) : value_.exponent() <= error_ ? Result<Complex>{Complex{}} : value_.rounded();
}
auto WideBall::rounded_real() const -> Result<double> {
    const auto e = doubt(*this, value_.re.exponent());
    return e ? make_error<double>(*e) : value_.re.exponent() <= error_ ? Result<double>{0.0} : value_.re.rounded();
}

auto operator+(const WideBall& a, const WideBall& b) -> WideBall {
    if (a.failure_ || b.failure_) {
        return a.failure_ ? a : b;
    }
    return WideBall{a.value_ + b.value_, std::max({a.error_, b.error_, std::max(a.exponent(), b.exponent()) - kRound}) + 1};
}
auto operator-(const WideBall& a, const WideBall& b) -> WideBall { return a + (-b); }
auto operator*(const WideBall& a, const WideBall& b) -> WideBall {
    if (a.failure_ || b.failure_) {
        return a.failure_ ? a : b;
    }
    const auto exact_zero = [](const WideBall& v) { return v.value_.is_zero() && v.error_ == WideBall::kExact; };
    if (exact_zero(a) || exact_zero(b)) {
        return a.value_.defined() && b.value_.defined() ? WideBall{} : WideBall{MathError::overflow};
    }
    return WideBall{a.value_ * b.value_, std::max({moved(a.error_, std::max(b.exponent(), b.error_)), moved(b.error_, std::max(a.exponent(), a.error_)),
                                                   a.exponent() + b.exponent() - kRound}) + 2};
}
auto operator/(const WideBall& a, const WideBall& b) -> WideBall {
    if (a.failure_ || b.failure_) {
        return a.failure_ ? a : b;
    }
    if (b.bits() < 4 || b.value_.is_zero()) {
        return WideBall{b.error_ == WideBall::kExact ? MathError::domain_error : MathError::not_implemented};
    }
    const WideComplex v = one() / b.value_;
    return a * WideBall{v, std::max(moved(b.error_, 2 * v.exponent() + 2), v.exponent() - kRound)};
}

auto ball_pi() -> WideBall { return WideBall{WideComplex{wide_pi()}, 2 - kRound}; }
auto ball_exp(const WideComplex& z) -> WideBall {
    if (z.exponent() > 40) {
        // Beyond every range, unless the real part is small.
        return z.re.exponent() < 30 ? WideBall{MathError::not_implemented}
               : z.re.negative()    ? WideBall{WideComplex{}, -(std::int64_t{1} << 30)}
                                    : WideBall{MathError::overflow};
    }
    const WideComplex v = wide_exp(z);
    return v.defined() ? WideBall{v, v.exponent() - kElementary + positive(z.exponent())} : WideBall{MathError::overflow};
}
auto ball_log(const WideComplex& z) -> WideBall {
    if (z.is_zero()) {
        return WideBall{MathError::domain_error};
    }
    const WideComplex v = wide_log(z);
    return WideBall{v, positive(v.exponent()) - kElementary};
}
auto ball_pow(const WideComplex& z, const WideComplex& a) -> WideBall {
    if (a.is_zero()) {
        return WideBall{1.0};
    }
    if (z.is_zero()) {
        return WideReal{} < a.re ? WideBall{} : WideBall{MathError::domain_error};
    }
    if (is_integer(a) && a.re.exponent() < 12) {
        const WideComplex v = wide_power(z, static_cast<std::int64_t>(a.re.to_double()));
        return WideBall{v, v.exponent() - kRound + 14};
    }
    const WideComplex exponent = a * wide_log(z);
    const WideBall v = ball_exp(exponent);
    return v.failure() ? v : v.widened(v.exponent() + positive(std::max(exponent.exponent(), a.exponent())) - kElementary);
}
auto ball_sin_pi(const WideComplex& z) -> WideBall {
    const WideComplex v = wide_sin_pi(z);
    return v.is_zero() ? WideBall{} : WideBall{v, v.exponent() - kElementary + positive(z.exponent())};
}
auto ball_reciprocal_gamma(const WideComplex& z) -> WideBall {
    const WideComplex v = wide_reciprocal_gamma(z);
    // Twice the size of z for z log z in the exponent of Stirling's formula.
    return v.is_zero() ? WideBall{} : v.defined() ? WideBall{v, v.exponent() - kElementary + 2 * positive(z.exponent())} : WideBall{MathError::overflow};
}
auto ball_gamma(const WideComplex& z) -> WideBall { return WideBall{1.0} / ball_reciprocal_gamma(z); }
auto ball_digamma(const WideComplex& z) -> WideBall {
    const WideComplex v = wide_digamma(z);
    return v.defined() ? WideBall{v, positive(v.exponent()) - kElementary} : WideBall{MathError::domain_error};
}
auto ball_real(const WideBall& z) -> WideBall { return z.failure() ? z : WideBall{WideComplex{z.value().re}, z.error()}; }
auto ball_imag(const WideBall& z) -> WideBall { return z.failure() ? z : WideBall{WideComplex{z.value().im}, z.error()}; }

// --- Series ------------------------------------------------------------------------------

namespace {

// sum_n prod (a)_n / prod (b)_n z^n / n!.
struct Terms {
    std::vector<WideComplex> a;
    std::vector<WideComplex> b;
    WideComplex z;
};
// The n after which every factor x + n grows.
auto turning(std::span<const WideComplex> v) -> double {
    return std::ranges::fold_left(v, 0.0, [](double m, const WideComplex& x) { return std::max(m, -x.re.to_double()); });
}

// The sum from the term `first` at n = start. No b + n is 0 from there on, or the series ends before it.
auto series(const Terms& t, const WideBall& first, std::int64_t start = 0) -> WideBall {
    if (first.failure() || (first.value().is_zero() && first.error() == WideBall::kExact)) {
        return first;
    }
    const double late = std::max(turning(t.a), turning(t.b));
    const double size = modulus(t.z);
    const bool entire = t.a.size() <= t.b.size();
    // A bound for all ratios of the terms after n, up to the factors that have passed their turning points.
    const auto falls_from = [&](double at) {
        const auto factor = [&](double p, const WideComplex& x) { return p * (std::abs(x.re.to_double() + at) + std::abs(x.im.to_double())); };
        const auto below = [&](double p, const WideComplex& x) { return p * std::abs(x.re.to_double() + at); };
        return std::ranges::fold_left(t.a, size, factor) < (entire ? 0.8 : 0.97) * std::ranges::fold_left(t.b, at + 1.0, below);
    };
    const bool ends = std::ranges::any_of(t.a, [](const WideComplex& x) { return end_of(x).value_or(kMostTerms) < kMostTerms; });
    if (!ends && (late > kMostTerms || !falls_from(kMostTerms))) {
        return WideBall{MathError::not_implemented};
    }
    WideComplex term = first.value();
    WideComplex sum;
    std::int64_t largest = WideBall::kExact;
    int count = 0;
    for (std::int64_t n = start;; ++n) {
        sum += term;
        largest = std::max(largest, term.exponent());
        if (!term.defined()) {
            return WideBall{MathError::overflow};
        }
        if (term.is_zero()) {
            break;
        }
        if (++count > kMostTerms || (!ends && largest > first.exponent() + kHuge)) {
            return WideBall{MathError::not_implemented};
        }
        const auto at = static_cast<double>(n);
        const WideComplex shift{at};
        if (term.exponent() < largest - kBits - 10 && at > late + 2.0 && falls_from(at)) {
            break;
        }
        WideComplex top = term * t.z;
        for (const WideComplex& x : t.a) {
            top *= x + shift;
        }
        if (top.is_zero()) {
            break;
        }
        WideComplex bottom = shift + one();
        for (const WideComplex& x : t.b) {
            bottom *= x + shift;
        }
        term = top / bottom;
    }
    const auto steps = static_cast<std::int64_t>(std::bit_width(static_cast<unsigned>(count))) + 2;
    // The error of the first term is a factor of the sum.
    return WideBall{sum, std::max(largest - kRound + 2 * steps, moved(first.error(), sum.exponent() - first.exponent() + 1))};
}

// The series with 1 / Gamma(c + n) for one more lower parameter c: for c = -m it begins at n = m + 1.
auto regularized(Terms t, const WideComplex& c) -> WideBall {
    const std::vector<WideComplex> others = t.b;
    t.b.push_back(c);
    const auto pole = end_of(c);
    if (!pole) {
        return series(t, ball_reciprocal_gamma(c));
    }
    if (*pole > kMostTerms) {
        return WideBall{MathError::not_implemented};
    }
    WideComplex term = one();
    for (std::int64_t k = 0; k <= *pole; ++k) {
        const WideComplex shift{static_cast<double>(k)};
        for (const WideComplex& x : t.a) {
            term *= x + shift;
        }
        WideComplex bottom = shift + one();
        for (const WideComplex& x : others) {
            bottom *= x + shift;
        }
        term = term * t.z / bottom;
    }
    return series(t, term.is_zero() ? WideBall{} : WideBall{term, term.exponent() - kRound + 20}, *pole + 1);
}

// U(a, b, z) by the series 13.7.3 with the bounds 13.7.4 - 13.7.9; nothing when they do not apply.
auto u_asymptotic(const WideComplex& a, const WideComplex& b, const WideComplex& z) -> std::optional<WideBall> {
    const WideComplex other = a - b + one();
    const bool ends = end_of(a).has_value() || end_of(other).has_value();
    const double size = modulus(z);
    const double sigma = modulus(b - a.scaled(1)) / size;
    if (!ends && !(sigma <= 0.25)) {
        return std::nullopt;
    }
    const WideComplex step = -(one() / z);
    WideComplex term = one();
    WideComplex sum;
    std::int64_t largest = 0;
    std::int64_t cut = WideBall::kExact;
    int n = 0;
    for (;; ++n) {
        const WideComplex shift{static_cast<double>(n)};
        const WideComplex next = term * (a + shift) * (other + shift) * step / (shift + one());
        if (n > kMostTerms || !next.defined()) {
            return std::nullopt;
        }
        if (!ends && n > 2 && term.norm() < next.norm()) {
            cut = term.exponent();
            break;
        }
        sum += term;
        largest = std::max(largest, term.exponent());
        if (next.is_zero()) {
            break;
        }
        if (!ends && next.exponent() < -kBits) {
            cut = next.exponent();
            break;
        }
        term = next;
    }
    std::int64_t error = largest - kRound + 20;
    if (cut != WideBall::kExact) {
        const auto count = static_cast<double>(n);
        const double nu = 1.0 / std::sqrt(0.5 + 0.5 * std::sqrt(1.0 - 4.0 * sigma * sigma));
        const double rho = 0.5 * modulus((a * a - a * b).scaled(1) + b) + sigma * (1.0 + sigma / 4.0) / ((1.0 - sigma) * (1.0 - sigma));
        const double chi = 1.3 * std::sqrt(count + 1.0) + sigma * nu * nu * count;
        const double bound = 2.0 + std::log2(chi) + count * std::log2(nu) + 2.0 / (1.0 - sigma) * rho * 6.0 / size * 1.45;
        if (!(bound < 200.0)) {
            return std::nullopt;
        }
        error = std::max(error, cut + static_cast<std::int64_t>(bound) + 2);
    }
    const WideBall v = WideBall{sum, error} * ball_pow(z, -a);
    return v;
}

// 13.2.9: U(a, n + 1, z) for n >= 0, where neither a nor a - n is 0, -1, ..
auto u_logarithmic(const WideComplex& a, std::int64_t n, const WideComplex& z) -> WideBall {
    const double late = std::max(0.0, -a.re.to_double()) + modulus(a) + 2.0 * modulus(z) + 4.0;
    if (n > kMostTerms || !(late < kMostTerms)) {
        return WideBall{MathError::not_implemented};
    }
    const WideComplex order{static_cast<double>(n)};
    // sum_(k=1..n) (k-1)! (1-a+k)_(n-k) / (n-k)! z^-k, from k = n downwards.
    WideComplex term = one();
    for (std::int64_t k = 1; k < n; ++k) {
        term = term * number(static_cast<double>(k)) / z;
    }
    term = term / z;
    WideBall poles;
    std::int64_t size = WideBall::kExact;
    WideComplex partial;
    for (std::int64_t k = n; k >= 1; --k) {
        partial += term;
        size = std::max(size, term.exponent());
        if (k > 1) {
            const WideComplex at{static_cast<double>(k)};
            term = term * z * (at - a) / ((at - one()) * (order - at + one()));
        }
    }
    if (n > 0) {
        poles = WideBall{partial, size - kRound + 24} * ball_reciprocal_gamma(a);
    }
    // sum_k (a)_k / ((n+1)_k k!) z^k (log z + psi(a+k) - psi(1+k) - psi(n+k+1)).
    WideComplex factor = one();
    WideComplex sum;
    WideComplex harmonic;
    for (std::int64_t k = 1; k <= n; ++k) {
        harmonic += one() / number(static_cast<double>(k));
    }
    WideComplex bracket = wide_log(z) + wide_digamma(a) + WideComplex{wide_euler_gamma().scaled(1)} - harmonic;
    std::int64_t largest = WideBall::kExact;
    for (int k = 0; k < kMostTerms; ++k) {
        const WideComplex shift{static_cast<double>(k)};
        const WideComplex next = shift + one();
        sum += factor * bracket;
        largest = std::max(largest, factor.exponent() + std::max<std::int64_t>(bracket.exponent(), 4));
        if (!factor.defined()) {
            return WideBall{MathError::overflow};
        }
        // From there on the terms fall by a factor of 2 at least.
        if (static_cast<double>(k) > late && factor.exponent() < largest - kBits) {
            const WideBall logarithmic = WideBall{sum, largest - kElementary + 10} * ball_reciprocal_gamma(order + one()) * ball_reciprocal_gamma(a - order);
            return poles + (n % 2 == 0 ? -logarithmic : logarithmic);
        }
        bracket += one() / (a + shift) - one() / next - one() / (order + next);
        factor = factor * (a + shift) * z / (next * (order + next));
    }
    return WideBall{MathError::not_implemented};
}

auto confluent_series(const WideComplex& a, const WideComplex& b, const WideComplex& z) -> WideBall {
    // Kummer's transformation 13.2.39 avoids alternating terms, or gives a sum that ends.
    if (!end_of(a) && (z.re.negative() || end_of(b - a))) {
        return ball_exp(z) * regularized({{b - a}, {}, -z}, b);
    }
    return regularized({{a}, {}, z}, b);
}

}  // namespace

auto ball_olver_m(const WideComplex& a, const WideComplex& b, const WideComplex& z) -> WideBall {
    if (inside(z, 300.0) || end_of(a) || end_of(b - a)) {
        return confluent_series(a, b, z);
    }
    // 13.2.41 with the sign s for which exp(s pi i) z is the principal value of -z.
    const auto first = u_asymptotic(a, b, z);
    const auto second = u_asymptotic(b - a, b, -z);
    if (first && second && std::min(first->bits(), second->bits()) > 90) {
        const bool plus = z.im.is_zero() ? !z.re.negative() : z.im.negative();
        const WideComplex turn{WideReal{}, plus ? wide_pi() : -wide_pi()};
        return ball_exp(-(turn * a)) * ball_reciprocal_gamma(b - a) * *first +
               ball_exp(turn * (b - a)) * ball_reciprocal_gamma(a) * ball_exp(z) * *second;
    }
    return inside(z, 4000.0) ? confluent_series(a, b, z) : WideBall{MathError::not_implemented};
}

auto ball_tricomi_u(const WideComplex& a, const WideComplex& b, const WideComplex& z) -> WideBall {
    if (z.is_zero()) {
        if (const auto n = end_of(a)) {
            // (-1)^n (b)_n.
            WideComplex product = one();
            for (std::int64_t k = 0; k < *n; ++k) {
                if (k > kMostTerms) {
                    return WideBall{MathError::not_implemented};
                }
                product *= -(b + number(static_cast<double>(k)));
            }
            return product.is_zero() ? WideBall{} : WideBall{product, product.exponent() - kRound + 20};
        }
        return b.re < WideReal{1.0} ? ball_gamma(one() - b) * ball_reciprocal_gamma(a - b + one()) : WideBall{MathError::domain_error};
    }
    const auto asymptotic = u_asymptotic(a, b, z);
    if (asymptotic && (asymptotic->failure() || asymptotic->bits() > 300 || end_of(a) || end_of(a - b + one()))) {
        return *asymptotic;
    }
    if (!inside(z, 2000.0)) {
        return asymptotic.value_or(WideBall{MathError::not_implemented});
    }
    const auto formula = [&]() -> WideBall {
        // 13.2.42.
        const WideBall plain = ball_reciprocal_gamma(a - b + one()) * confluent_series(a, b, z);
        const WideBall other = ball_reciprocal_gamma(a) * ball_pow(z, one() - b) * confluent_series(a - b + one(), number(2.0) - b, z);
        return ball_pi() / ball_sin_pi(b) * (plain - other);
    };
    const auto integral = [&]() -> WideBall {
        const std::int64_t n = static_cast<std::int64_t>(b.re.to_double()) - 1;
        return n >= 0 ? u_logarithmic(a, n, z) : ball_pow(z, one() - b) * u_logarithmic(a - b + one(), -n, z);
    };
    if (is_integer(b) && b.re.exponent() > 40) {
        return WideBall{MathError::not_implemented};
    }
    const WideBall v = is_integer(b) ? integral() : formula();
    return asymptotic && asymptotic->bits() > v.bits() ? *asymptotic : v;
}

// --- Gauss ----------------------------------------------------------------------------------

namespace {

auto gauss_series(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& z) -> WideBall {
    return regularized({{a, b}, {}, z}, c);
}

// 15.8.4, about z = 1.
auto gauss_near_one(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& rest) -> WideBall {
    const auto formula = [&](const WideComplex& d) {
        const WideComplex lower = c + d;
        const WideComplex s = lower - a - b;
        const WideBall first = ball_reciprocal_gamma(lower - a) * ball_reciprocal_gamma(lower - b) * gauss_series(a, b, one() - s, rest);
        const WideBall second = ball_pow(rest, s) * ball_reciprocal_gamma(a) * ball_reciprocal_gamma(b) * gauss_series(lower - a, lower - b, one() + s, rest);
        return ball_pi() / ball_sin_pi(s) * (first - second);
    };
    return is_integer(c - a - b) ? ball_limit(formula) : formula({});
}

// 15.8.2, for large z.
auto gauss_far(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& z) -> WideBall {
    const WideComplex inverse = one() / z;
    const auto formula = [&](const WideComplex& d) {
        const WideComplex e = b + d;
        const WideBall first = ball_pow(-z, -a) * ball_reciprocal_gamma(e) * ball_reciprocal_gamma(c - a) * gauss_series(a, a - c + one(), a - e + one(), inverse);
        const WideBall second = ball_pow(-z, -e) * ball_reciprocal_gamma(a) * ball_reciprocal_gamma(c - e) * gauss_series(e, e - c + one(), e - a + one(), inverse);
        return ball_pi() / ball_sin_pi(e - a) * (first - second);
    };
    return is_integer(b - a) ? ball_limit(formula) : formula({});
}

// The Taylor series about `at` of a solution of the differential equation 15.10.1 with the terms u_0 and u_1
// of h^n: its value and h times its slope at `at` + h.
struct Local {
    WideBall value;
    WideBall change;
};
auto gauss_local(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& at, const WideComplex& h, WideComplex u, WideComplex v) -> Local {
    // p0 (n+2)(n+1) u_(n+2) + (n+1)(n p1 + q0) h u_(n+1) - (n (n-1) + n (a+b+1) + ab) h^2 u_n = 0.
    const WideComplex product = a * b;
    const WideComplex sum = a + b + one();
    const WideComplex p0 = at * (one() - at);
    const WideComplex p1 = one() - at.scaled(1);
    const WideComplex q0 = c - sum * at;
    const WideComplex square = h * h;
    WideComplex value;
    WideComplex change;
    std::int64_t largest = 0;
    for (int n = 0; n < 4000; ++n) {
        const WideComplex m{static_cast<double>(n)};
        const WideComplex moment = v * (m + one());
        value += u;
        change += moment;
        largest = std::max({largest, u.exponent(), moment.exponent()});
        if (n > 20 && std::max(u.exponent(), moment.exponent()) < largest - kBits) {
            // The errors of the early terms grow with later ones, by less than the 40 bits given here.
            return {WideBall{value, largest - kRound + 40}, WideBall{change, largest - kRound + 40}};
        }
        const WideComplex next = (u * (m * (m - one()) + m * sum + product) * square - moment * (m * p1 + q0) * h) / (p0 * (m + number(2.0)) * (m + one()));
        u = std::exchange(v, next);
    }
    return {WideBall{MathError::not_implemented}, WideBall{MathError::not_implemented}};
}

// Steps along the ray to z: for z near exp(+-i pi / 3), where every transformation has an argument of modulus 1.
auto gauss_steps(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& z) -> WideBall {
    WideComplex at = z * WideComplex{WideReal{0.6} / wide_abs(z)};
    WideBall value = gauss_series(a, b, c, at);
    WideBall slope = WideBall{a * b} * gauss_series(a + one(), b + one(), c + one(), at);
    for (int step = 0; step < 60; ++step) {
        const WideComplex left = z - at;
        const double room = 0.5 * std::min(modulus(at), modulus(one() - at));
        const double length = modulus(left);
        const bool last = length <= room;
        const WideComplex h = last ? left : left * WideComplex{WideReal{room / length}};
        const Local even = gauss_local(a, b, c, at, h, one(), {});
        const Local odd = gauss_local(a, b, c, at, h, {}, one());
        const WideBall change = slope * WideBall{h};
        slope = (value * even.change + change * odd.change) / WideBall{h};
        value = value * even.value + change * odd.value;
        if (last) {
            return value;
        }
        at += h;
    }
    return WideBall{MathError::not_implemented};
}

}  // namespace

auto ball_olver_f(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& z) -> WideBall {
    const WideComplex rest = one() - z;
    if (inside(z, 0.75) || end_of(a) || end_of(b)) {
        return gauss_series(a, b, c, z);
    }
    if (rest.is_zero()) {
        // 15.4.20.
        const WideComplex s = c - a - b;
        return WideReal{} < s.re ? ball_gamma(s) * ball_reciprocal_gamma(c - a) * ball_reciprocal_gamma(c - b) : WideBall{MathError::domain_error};
    }
    if (end_of(c - a) || end_of(c - b)) {
        // Euler's transformation 15.8.1 makes the series end.
        return ball_pow(rest, c - a - b) * gauss_series(c - a, c - b, c, z);
    }
    if (inside(rest, 0.5)) {
        return gauss_near_one(a, b, c, rest);
    }
    if (!inside(z, 1.5)) {
        return gauss_far(a, b, c, z);
    }
    const WideComplex turned = -(z / rest);
    if (inside(turned, 0.75)) {
        return ball_pow(rest, -a) * gauss_series(a, c - b, c, turned);
    }
    return gauss_steps(a, b, c, z);
}

auto ball_pfq(std::span<const WideComplex> a, std::span<const WideComplex> b, const WideComplex& z) -> WideBall {
    std::optional<std::int64_t> end;
    for (const WideComplex& x : a) {
        if (const auto n = end_of(x)) {
            end = std::min(*n, end.value_or(*n));
        }
    }
    for (const WideComplex& x : b) {
        if (const auto n = end_of(x); n && !(end && *end <= *n)) {
            return WideBall{MathError::domain_error};
        }
    }
    if (!end && a.size() > b.size() + 1) {
        return WideBall{MathError::domain_error};
    }
    if (!end && a.size() == b.size() + 1 && !inside(z, 0.9501)) {
        return WideBall{MathError::not_implemented};
    }
    return series({{a.begin(), a.end()}, {b.begin(), b.end()}, z}, WideBall{1.0});
}

auto ball_regularized_pfq(std::span<const WideComplex> a, std::span<const WideComplex> b, const WideComplex& c, const WideComplex& z) -> WideBall {
    const bool ends = std::ranges::any_of(a, [](const WideComplex& x) { return end_of(x).has_value(); });
    if (std::ranges::any_of(b, [](const WideComplex& x) { return end_of(x).has_value(); }) || (!ends && a.size() > b.size() + 2)) {
        return WideBall{MathError::domain_error};
    }
    if (!ends && a.size() == b.size() + 2 && !inside(z, 0.9501)) {
        return WideBall{MathError::not_implemented};
    }
    return regularized({{a.begin(), a.end()}, {b.begin(), b.end()}, z}, c);
}

auto ball_asymptotic(std::span<const WideComplex> a, const WideComplex& x) -> WideBall {
    WideComplex term = one();
    WideComplex sum;
    std::int64_t largest = 0;
    for (int n = 0; n < kMostTerms; ++n) {
        const WideComplex shift{static_cast<double>(n)};
        WideComplex next = term * x / (shift + one());
        for (const WideComplex& v : a) {
            next *= v + shift;
        }
        if (!next.defined()) {
            break;
        }
        sum += term;
        largest = std::max(largest, term.exponent());
        if (next.is_zero()) {
            return WideBall{sum, largest - kRound + 20};
        }
        // The ratio of the terms falls at first when a parameter has a negative real part.
        const bool settled = std::ranges::all_of(a, [&](const WideComplex& v) { return WideReal{} < (v + shift).re; });
        if (settled && (next.exponent() < -300 || term.norm() < next.norm())) {
            return WideBall{sum, std::max(largest - kRound + 20, std::min(next.exponent(), term.exponent()) + 40)};
        }
        term = next;
    }
    return WideBall{MathError::not_implemented};
}

// --- In double precision ------------------------------------------------------------------

namespace {

auto invalid() -> Result<Complex> { return make_error<Complex>(MathError::domain_error); }

}  // namespace

auto olver_m(Complex a, Complex b, Complex z) -> Result<Complex> {
    return finite(a) && finite(b) && finite(z) ? ball_olver_m(WideComplex{a}, WideComplex{b}, WideComplex{z}).rounded() : invalid();
}
auto tricomi_u(Complex a, Complex b, Complex z) -> Result<Complex> {
    return finite(a) && finite(b) && finite(z) ? ball_tricomi_u(WideComplex{a}, WideComplex{b}, WideComplex{z}).rounded() : invalid();
}
auto olver_f(Complex a, Complex b, Complex c, Complex z) -> Result<Complex> {
    return finite(a) && finite(b) && finite(c) && finite(z) ? ball_olver_f(WideComplex{a}, WideComplex{b}, WideComplex{c}, WideComplex{z}).rounded() : invalid();
}
auto complex_hypergeom_pfq(std::span<const Complex> a, std::span<const Complex> b, Complex z) -> Result<Complex> {
    if (!std::ranges::all_of(a, finite) || !std::ranges::all_of(b, finite) || !finite(z)) {
        return invalid();
    }
    const auto wide = [](std::span<const Complex> v) {
        return v | std::views::transform([](Complex x) { return WideComplex{x}; }) | std::ranges::to<std::vector>();
    };
    return ball_pfq(wide(a), wide(b), WideComplex{z}).rounded();
}

}  // namespace nimblecas
