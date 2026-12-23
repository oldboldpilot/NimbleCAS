// Implementation of nimblecas.zeta_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.zeta_functions;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bernoulli_polynomials;
import nimblecas.diophantine;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
using diophantine::DirichletCharacter;

constexpr std::int64_t kRound = 500;  // a product or sum of 512 bits is right to 2^-kRound
constexpr double kMostOrder = 1000.0;
constexpr double kMostShift = 1000.0;
constexpr double kMostHead = 3000.0;  // terms of the series of Lerch's function
constexpr double kQuarter = std::numbers::pi / 4.0;
constexpr double kMostTerms = 40'000.0;
constexpr double kMostInverted = 300.0;
constexpr int kLargeOrder = 18;  // Re s from which Li_s is summed directly on |z| <= 1

auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto refused(MathError e) -> Result<Complex> { return make_error<Complex>(e); }
auto real(double v) -> WideComplex { return WideComplex{WideReal{v}}; }
auto wide(Complex z) -> WideComplex { return {WideReal{z.real()}, WideReal{z.imag()}}; }
auto is_whole(Complex s) -> bool { return s.imag() == 0.0 && s.real() == std::round(s.real()); }

// B_(2k) / (2k)! for k = 1, 2, ..: the coefficients of (t / 2) coth(t / 2), from t / 2 cosh(t / 2) = sinh(t / 2) times it.
auto euler_maclaurin_coefficients() -> const std::vector<WideReal>& {
    static const std::vector<WideReal> table = [] {
        constexpr int count = 160;
        // sum over j <= k of c_j / (4^(k-j) (2(k-j)+1)!) = 1 / (4^k (2k)!)
        std::vector<WideReal> cosine{WideReal{1.0}};
        std::vector<WideReal> sine{WideReal{1.0}};
        for (int k = 1; k <= count; ++k) {
            cosine.push_back(cosine.back() / WideReal{4.0 * (2.0 * k - 1.0) * (2.0 * k)});
            sine.push_back(sine.back() / WideReal{4.0 * (2.0 * k) * (2.0 * k + 1.0)});
        }
        std::vector<WideReal> c;
        for (const auto& [k, even] : cosine | std::views::enumerate) {
            WideReal rest = even;
            for (const auto& [known, odd] : std::views::zip(c, sine | std::views::take(k + 1) | std::views::reverse)) {
                rest -= known * odd;
            }
            c.push_back(rest);
        }
        c.erase(c.begin());
        return c;
    }();
    return table;
}

// w^(-s) as a ball. The rounding of w is part of the error.
auto inverse_power(const WideComplex& w, const WideComplex& s) -> WideBall {
    const WideBall v = ball_pow(w, -s);
    return v.failure() ? v : v.widened(v.exponent() + std::max<std::int64_t>(s.exponent(), 0) - kRound + 2);
}

// A sum of many balls: adding them one by one would double the bound of the error each time.
class Sum {
public:
    auto add(const WideBall& term) -> void {
        failure_ = failure_ ? failure_ : term.failure();
        value_ += term.value();
        worst_ = std::max({worst_, term.error(), term.exponent() - kRound, value_.exponent() - kRound});
        ++count_;
    }
    [[nodiscard]] auto sum() const -> const WideComplex& { return value_; }
    [[nodiscard]] auto ball() const -> WideBall {
        return failure_ ? WideBall{*failure_} : WideBall{value_, worst_ == WideBall::kExact ? worst_ : worst_ + static_cast<std::int64_t>(std::bit_width(count_))};
    }

private:
    WideComplex value_;
    std::int64_t worst_ = WideBall::kExact;
    std::uint64_t count_ = 0;
    std::optional<MathError> failure_;
};

// sum over n >= 0 of (n + a)^(-s) by Euler and Maclaurin's formula. With `pole` false the term (N + a)^(1-s) / (s - 1)
// is taken as ((N + a)^(1-s) - 1) / (s - 1), and -log(N + a) at s = 1: the sum without its pole.
auto hurwitz(const WideComplex& s, const WideComplex& a, bool pole = true) -> WideBall {
    const WideComplex one = real(1.0);
    const Complex order{s.re.to_double(), s.im.to_double()};
    const double height = std::abs(a.im.to_double());
    const double reach = std::ceil(std::max(0.0, std::abs(order) + 60.0 + 4.0 * height - a.re.to_double()));
    Sum head;
    for (double n = 0.0; n < reach; n += 1.0) {
        head.add(inverse_power(a + real(n), s));
    }
    WideBall sum = head.ball();
    if (sum.failure()) {
        return sum;
    }
    const WideComplex w = a + real(reach);
    const WideBall first = inverse_power(w, s);
    const WideComplex below = s - one;
    if (pole) {
        sum = sum + first * WideBall{w} / WideBall{below};
    } else if (below.is_zero()) {
        sum = sum - ball_log(w);
    } else {
        sum = sum + (first * WideBall{w} - WideBall{1.0}) / WideBall{below};
    }
    sum = sum + first.scaled(-1);
    // c_k (s)_(2k-1) w^(-s-2k+1)
    const WideComplex inverse_square = one / (w * w);
    WideComplex rising = s / w;
    std::int64_t left_out = WideBall::kExact;
    Sum tail;
    for (const auto& [index, c] : euler_maclaurin_coefficients() | std::views::enumerate) {
        const WideComplex factor = rising * WideComplex{c};
        if (factor.is_zero()) {
            // s is 0, -1, ..: the sum ends.
            left_out = WideBall::kExact;
            break;
        }
        const double k = 2.0 * static_cast<double>(index) + 1.0;
        const std::int64_t size = first.exponent() + factor.exponent();
        // The remainder is less than the next term times |s + 2k| / (Re s + 2k), and that times the largest
        // |x + w|^.. / w^.. on the path, where |arg w| < 1/4.
        const double turn = std::abs(std::atan2(height, w.re.to_double())) * std::abs(order.imag()) * 1.5 + 0.06 * (std::abs(order.real()) + k);
        left_out = size + 12 + static_cast<std::int64_t>(turn);
        if (order.real() + k > 1.0 && left_out < std::max(sum.exponent(), sum.error()) - 400) {
            break;
        }
        const WideBall term = first * WideBall{factor};
        tail.add(term.widened(term.exponent() - kRound + 10));
        rising = rising * (s + real(k)) * (s + real(k + 1.0)) * inverse_square;
    }
    sum = sum + tail.ball();
    return sum.failure() || left_out == WideBall::kExact ? sum : sum.widened(std::max(sum.error(), left_out) + 1);
}

// Li_s(z) by its series. The rest after n terms is less than |term| / (1 - |z|) and than |term| n / (Re s - 1).
auto polylog_series(const WideComplex& s, const WideComplex& z) -> WideBall {
    const double ratio = wide_abs(z).to_double();
    const double order = s.re.to_double();
    Sum all;
    WideComplex power = z;
    for (double n = 1.0; n < 4000.0; n += 1.0) {
        const WideBall term = WideBall{power}.widened(power.exponent() - kRound + 12) * inverse_power(real(n), s);
        all.add(term);
        const WideBall sum = all.ball();
        if (sum.failure()) {
            return sum;
        }
        // The ratio of the terms, which grows towards |z| for Re s > 0 and falls to it for Re s < 0.
        const double next = order > 0.0 ? ratio : ratio * std::pow(1.0 + 1.0 / n, -order);
        const double rest = std::min(next < 1.0 ? 1.0 / (1.0 - next) : std::numeric_limits<double>::infinity(), order > 1.0 && ratio <= 1.0 ? n / (order - 1.0) + 1.0 : std::numeric_limits<double>::infinity());
        if (std::isfinite(rest)) {
            const std::int64_t bound = term.exponent() + static_cast<std::int64_t>(std::log2(rest)) + 2;
            if (term.value().is_zero() || bound < sum.exponent() - 200) {
                return sum.widened(std::max(sum.error(), bound) + 1);
            }
        }
        power = power * z;
    }
    return WideBall{MathError::not_implemented};
}
// 25.12.13 with w = 1 - s: Gamma(w) (2 pi)^(-w) (i^w zeta(w, 1/2 + u) + i^(-w) zeta(w, 1/2 - u)), u = log(-z) / (2 pi i).
auto polylog_reflected(const WideComplex& s, const WideComplex& z) -> WideBall {
    const WideComplex two_pi{wide_pi().scaled(1)};
    const WideComplex i{WideReal{}, WideReal{1.0}};
    const WideComplex w = real(1.0) - s;
    const WideComplex half{WideReal{0.5}};
    const WideComplex log = wide_log(-z);
    const WideComplex u = log / (two_pi * i);
    // u has the error 2^-505, and 1/2 +- u can be as small as 2^-54.
    const auto zeta = [&](const WideComplex& a) {
        const WideBall v = hurwitz(w, a);
        return v.failure() ? v : v.widened(std::max(v.error(), v.exponent() - kRound) + 80 + std::max<std::int64_t>(w.exponent(), 0));
    };
    return ball_gamma(w) * inverse_power(two_pi, w) * (ball_pow(i, w) * zeta(half + u) + ball_pow(i, -w) * zeta(half - u));
}

// Li_n(z) = -(-1)^n Li_n(1 / z) - (2 pi i)^n / n! B_n(1/2 + log(-z) / (2 pi i)) for |z| > 1.
auto polylog_inverted(std::int64_t n, const WideComplex& z) -> WideBall {
    const auto b = bernoulli_polynomial(n);
    if (!b) {
        return WideBall{b.error()};
    }
    const WideComplex circle{WideReal{}, wide_pi().scaled(1)};
    const WideComplex x = WideComplex{WideReal{0.5}} + wide_log(-z) / circle;
    // Every term is multiplied by (2 pi i)^n / n! before the sum, so that the factor cannot be out of range.
    WideBall factor{1.0};
    for (std::int64_t k = 1; k <= n; ++k) {
        factor = factor * WideBall{circle / real(static_cast<double>(k)), -kRound + 4};
    }
    Sum sum;
    WideComplex power{1.0};
    for (const BigRational& c : b->coefficients()) {
        const WideComplex term = power * WideComplex{WideReal::parse(c.numerator().to_string()) / WideReal::parse(c.denominator().to_string())};
        sum.add(WideBall{term, term.is_zero() ? WideBall::kExact : term.exponent() - kRound + 12});
        power = power * x;
    }
    const WideBall inverse = polylog_series(real(static_cast<double>(n)), real(1.0) / z);
    return -(factor * sum.ball()) + (n % 2 == 0 ? -inverse : inverse);
}

auto exponent_of(const DirichletCharacter& chi, std::uint64_t a) -> std::optional<std::uint64_t> {
    const std::uint64_t index = a % chi.modulus;
    return *std::ranges::next(chi.exponents.begin(), static_cast<std::ptrdiff_t>(index));
}
auto valid(const DirichletCharacter& chi) -> bool {
    return chi.modulus > 0 && chi.modulus <= 5000 && chi.root_order > 0 && chi.root_order <= 5000 && chi.exponents.size() == chi.modulus &&
           std::ranges::all_of(chi.exponents, [&](const auto& e) { return !e || *e < chi.root_order; });
}
// chi(a) = 0 unless gcd(a, f) = 1, and chi(a b) = chi(a) chi(b).
auto multiplicative(const DirichletCharacter& chi) -> bool {
    const auto residues = std::views::iota(std::uint64_t{0}, chi.modulus);
    return std::ranges::all_of(residues, [&](std::uint64_t a) {
        const auto e = exponent_of(chi, a);
        if (e.has_value() != (std::gcd(a, chi.modulus) == 1)) {
            return false;
        }
        return !e || std::ranges::all_of(residues, [&](std::uint64_t b) {
            const auto other = exponent_of(chi, b);
            return !other || exponent_of(chi, a * b) == std::optional{(*e + *other) % chi.root_order};
        });
    });
}
// Whether L(-n, chi) = 0 for n >= 0.
auto vanishes(std::int64_t n, const DirichletCharacter& chi) -> bool {
    const bool odd = exponent_of(chi, chi.modulus - 1).value_or(0) != 0;
    if (n > 0) {
        return (n % 2 != 0) == odd;
    }
    // L(0, chi) = sum of chi(a) (1/2 - a / f).
    std::vector<BigInt> sums(static_cast<std::size_t>(chi.root_order));
    for (std::uint64_t a = 1; a <= chi.modulus; ++a) {
        if (const auto e = exponent_of(chi, a)) {
            BigInt& sum = *std::ranges::next(sums.begin(), static_cast<std::ptrdiff_t>(*e));
            sum = sum + BigInt::from_i64(static_cast<std::int64_t>(chi.modulus) - 2 * static_cast<std::int64_t>(a));
        }
    }
    return diophantine::cyclotomic_reduce(chi.root_order, sums).transform([](const diophantine::CyclotomicInteger& z) { return std::ranges::all_of(z.coefficients, &BigInt::is_zero); }).value_or(false);
}

}  // namespace

auto complex_hurwitz_zeta(std::complex<double> s, std::complex<double> a) -> Result<std::complex<double>> {
    if (!finite(s) || !finite(a) || s == Complex{1.0} || (is_whole(a) && a.real() <= 0.0)) {
        return refused(MathError::domain_error);
    }
    if (std::abs(s) > kMostOrder || a.real() < -kMostShift || std::abs(a.imag()) > kMostShift) {
        return refused(MathError::not_implemented);
    }
    // -B_(n+1)(a) / (n + 1) at s = -n, which is 0 for a rational a only at 1/2 and 1.
    const bool even = is_whole(s) && s.real() <= 0.0 && std::fmod(s.real(), 2.0) == 0.0;
    if (even && (a == Complex{0.5} || (a == Complex{1.0} && s.real() < 0.0))) {
        return Complex{};
    }
    return hurwitz(wide(s), wide(a)).rounded();
}

auto polylog_of_order(std::complex<double> s, std::complex<double> z) -> Result<std::complex<double>> {
    if (!finite(s) || !finite(z) || (z == Complex{1.0} && s.real() <= 1.0)) {
        return refused(MathError::domain_error);
    }
    if (std::abs(s) > kMostOrder) {
        return refused(MathError::not_implemented);
    }
    if (z == Complex{}) {
        return Complex{};
    }
    // Above the cut the limit from below is meant.
    const WideComplex argument = wide(z);
    const WideComplex order = wide(s);
    // The value is real for real arguments beside the cut.
    const auto rounded = [&](const WideBall& v) { return s.imag() == 0.0 && z.imag() == 0.0 && z.real() <= 1.0 ? ball_real(v).rounded() : v.rounded(); };
    if (std::abs(z) <= 0.5 || (std::abs(z) <= 1.0 && s.real() >= kLargeOrder)) {
        return rounded(polylog_series(order, argument));
    }
    if (z == Complex{1.0}) {
        return rounded(hurwitz(order, real(1.0)));
    }
    if (is_whole(s) && s.real() >= kLargeOrder) {
        return s.real() > kMostInverted ? refused(MathError::not_implemented) : rounded(polylog_inverted(static_cast<std::int64_t>(s.real()), argument));
    }
    // The gamma function has a pole at s = 1, 2, .., and the bracket a zero; at s = 0 both zeta functions have a pole.
    const bool limit = is_whole(s) && s.real() >= 0.0;
    return rounded(limit ? ball_limit([&](const WideComplex& d) { return polylog_reflected(order + d, argument); }) : polylog_reflected(order, argument));
}
auto periodic_zeta(double x, std::complex<double> s) -> Result<std::complex<double>> {
    if (!std::isfinite(x) || !finite(s) || (x == std::round(x) && s.real() <= 1.0)) {
        return refused(MathError::domain_error);
    }
    if (std::abs(s) > kMostOrder) {
        return refused(MathError::not_implemented);
    }
    const double fraction = x - std::floor(x);
    const WideReal exact = fraction == 1.0 || x < 0.0 ? WideReal{x} - WideReal{std::floor(x)} : WideReal{fraction};
    if (exact.is_zero()) {
        return hurwitz(wide(s), real(1.0)).rounded();
    }
    const WideSinCos turn = wide_sincos_pi(exact.scaled(1));
    const WideComplex z{turn.cos, turn.sin};
    const WideComplex order = wide(s);
    if (s.real() >= kLargeOrder) {
        return polylog_series(order, z).rounded();
    }
    // 25.13.2, where 1/2 +- u of the polylogarithm are x and 1 - x.
    const auto reflected = [&](const WideComplex& t) {
        const WideComplex w = real(1.0) - t;
        const WideComplex i{WideReal{}, WideReal{1.0}};
        return ball_gamma(w) * inverse_power(WideComplex{wide_pi().scaled(1)}, w) * (ball_pow(i, w) * hurwitz(w, WideComplex{exact}) + ball_pow(i, -w) * hurwitz(w, real(1.0) - WideComplex{exact}));
    };
    return is_whole(s) && s.real() >= 0.0 ? ball_limit([&](const WideComplex& d) { return reflected(order + d); }).rounded() : reflected(order).rounded();
}

auto dirichlet_l(std::complex<double> s, const DirichletCharacter& chi) -> Result<std::complex<double>> {
    if (!finite(s) || !valid(chi)) {
        return refused(MathError::domain_error);
    }
    const bool principal = std::ranges::all_of(chi.exponents, [](const auto& e) { return e.value_or(0) == 0; });
    if (principal && s == Complex{1.0}) {
        return refused(MathError::domain_error);
    }
    const auto f = static_cast<double>(chi.modulus);
    if (std::abs(s) > kMostOrder || f * (std::abs(s) + 60.0) > kMostTerms) {
        return refused(MathError::not_implemented);
    }
    if (!multiplicative(chi)) {
        return refused(MathError::domain_error);
    }
    if (is_whole(s) && s.real() <= 0.0 && vanishes(static_cast<std::int64_t>(-s.real()), chi)) {
        return Complex{};
    }
    const WideComplex order = wide(s);
    WideBall sum;
    for (const auto& [index, exponent] : chi.exponents | std::views::enumerate) {
        if (!exponent) {
            continue;
        }
        // chi(0) is the value at a = f, which is not 0 for f = 1.
        const double a = index == 0 ? f : static_cast<double>(index);
        const WideSinCos turn = wide_sincos_pi(WideReal{2.0 * static_cast<double>(*exponent)} / WideReal{static_cast<double>(chi.root_order)});
        const WideBall root{WideComplex{turn.cos, turn.sin}, -kRound};
        const WideBall zeta = hurwitz(order, WideComplex{WideReal{a} / WideReal{f}}, principal);
        if (zeta.failure()) {
            return refused(*zeta.failure());
        }
        // The rounding of a / f.
        sum = sum + root * zeta.widened(std::max(zeta.error(), zeta.exponent() - kRound) + 14 + std::max<std::int64_t>(order.exponent(), 0));
    }
    return (inverse_power(real(f), order) * sum).rounded();
}

// --- Lerch's transcendent -------------------------------------------------------

namespace {

// sum over n < count of z^n (a + n)^(-s), and z^count.
struct Head {
    WideBall sum;
    WideBall power;
};
auto head_of(const WideComplex& z, const WideComplex& s, const WideComplex& a, double count) -> Head {
    Sum all;
    WideComplex power = real(1.0);
    for (double n = 0.0; n < count; n += 1.0) {
        all.add(WideBall{power, power.exponent() - 490} * inverse_power(a + real(n), s));
        power = power * z;
    }
    return {all.ball(), WideBall{power, power.exponent() - 490}};
}

// The series for |z| <= 1/2.
auto lerch_series(const WideComplex& z, const WideComplex& s, const WideComplex& a) -> WideBall {
    Sum all;
    WideComplex power = real(1.0);
    const double shift = std::abs(Complex{a.re.to_double(), a.im.to_double()});
    const double order = std::max(-s.re.to_double(), 0.0);
    for (double n = 0.0; n < kMostHead; n += 1.0) {
        const WideBall term = WideBall{power, power.exponent() - 490} * inverse_power(a + real(n), s);
        all.add(term);
        // The ratio of the next terms is at most |z| (1 + 1 / (n - |a|))^order.
        const double from = n - shift;
        if (term.failure() || power.is_zero() || (from > 1.0 && std::pow(1.0 + 1.0 / from, order) < 1.5 && term.exponent() < all.sum().exponent() - 200)) {
            const WideBall sum = all.ball();
            return sum.failure() || power.is_zero() ? sum : sum.widened(std::max(sum.error(), term.exponent() + 3));
        }
        power = power * z;
    }
    return WideBall{MathError::not_implemented};
}

// The direction of a ray that has the poles x = log z + 2 pi i k on the same side as the positive axis has them, as far from
// them as possible. For a pole on the axis, z > 1, the ray is above it: that is the limit from below in z.
auto direction(Complex log) -> double {
    double low = -std::numbers::pi / 2.0;
    double high = std::numbers::pi / 2.0;
    for (const double k : {-1.0, 0.0, 1.0}) {
        const Complex pole = log + Complex{0.0, 2.0 * std::numbers::pi * k};
        if (pole.real() > 0.0) {
            const double angle = std::arg(pole);
            if (angle > 0.0) {
                high = std::min(high, angle);
            } else {
                low = std::max(low, angle);
            }
        }
    }
    return std::clamp((low + high) / 2.0, -kQuarter, kQuarter);
}

// 25.14.5 for Re a > 0, integrated by parts k times so that Re s + k >= 4:
//     Phi = 1 / Gamma(s + k) int x^(s+k-1) e^(-ax) P(u) dx with u = 1 / (1 - z e^(-x)),
// where P_0 = u and P_(j+1) = a P_j + u (u - 1) P_j'. The trapezoidal rule in log x converges exponentially, as the
// integrand is analytic in a sector around the ray. The result has `bits` bits.
auto lerch_integral(const WideComplex& z, const WideComplex& s, const WideComplex& a, std::int64_t bits) -> WideBall {
    const WideComplex log = wide_log(z);
    const double angle = direction({log.re.to_double(), log.im.to_double()});
    const WideSinCos turn = wide_sincos(WideReal{angle});
    const WideComplex ray{turn.cos, turn.sin};
    const double parts = std::max(0.0, std::ceil(4.0 - s.re.to_double()));
    const WideComplex order = s + real(parts);
    std::vector<WideComplex> p{WideComplex{}, real(1.0)};
    for (double j = 0.0; j < parts; j += 1.0) {
        std::vector<WideComplex> next(p.size() + 1);
        for (const auto& [degree, c] : p | std::views::enumerate) {
            const WideComplex slope = c * real(static_cast<double>(degree));
            auto at = next.begin() + degree;
            *at += a * c - slope;
            *std::next(at) += slope;
        }
        p = std::move(next);
    }
    // The integrand times x.
    const auto term = [&](const WideReal& t) {
        const WideComplex x = ray * wide_exp(WideComplex{t});
        const WideComplex u = real(1.0) / (real(1.0) - wide_exp(log - x));
        WideComplex value;
        for (const WideComplex& c : p | std::views::reverse) {
            value = value * u + c;
        }
        return value * wide_exp(order * WideComplex{t, WideReal{angle}} - a * x);
    };
    Sum all;
    std::int64_t largest = WideBall::kExact;
    // Outwards from t = first in steps, until the terms are negligible. The integral is smaller than its terms by
    // Gamma(s + k) / |Gamma(Re s + k)|, about e^(-pi |Im s| / 2).
    const std::int64_t depth = bits + 40 + static_cast<std::int64_t>(2.3 * std::abs(s.im.to_double()));
    if (depth > 420) {
        return WideBall{MathError::not_implemented};
    }
    const auto along = [&](double first, double step) {
        int small = 0;
        for (double t = first; small < 6 && std::abs(t) < 200.0; t += step) {
            const WideComplex v = term(WideReal{t});
            all.add(WideBall{v, v.exponent() - 440});
            largest = std::max(largest, v.exponent());
            small = v.is_zero() || v.exponent() < largest - depth ? small + 1 : 0;
        }
        return small == 6;
    };
    double step = 0.125;
    bool ends = along(0.0, step) && along(-step, -step);
    WideComplex before = all.sum() * real(step);
    for (int level = 0; level < 6 && ends; ++level) {
        ends = along(0.5 * step, step) && along(-0.5 * step, -step);
        step *= 0.5;
        const WideComplex now = all.sum() * real(step);
        const WideComplex change = now - before;
        // The error falls to about its square with each halving.
        if (change.is_zero() || change.exponent() < now.exponent() - bits) {
            const WideBall value = all.ball() * WideBall{step};
            return value.widened(std::max(value.error(), change.is_zero() ? WideBall::kExact : change.exponent())) * ball_reciprocal_gamma(order);
        }
        before = now;
    }
    return WideBall{MathError::not_implemented};
}

}  // namespace

auto complex_lerch_phi(Complex z, Complex s, Complex a) -> Result<Complex> {
    if (!finite(z) || !finite(s) || !finite(a) || (a.imag() == 0.0 && a.real() <= 0.0 && a.real() == std::round(a.real()))) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (z == Complex{1.0}) {
        return s.real() > 1.0 ? complex_hurwitz_zeta(s, a) : make_error<Complex>(MathError::domain_error);
    }
    const double wanted = std::ceil(std::max(0.0, 2.0 + 2.0 * std::abs(a.imag()) - a.real()));
    if (std::abs(s) > 200.0 || std::abs(a.imag()) > 1000.0 || !(wanted < kMostHead)) {
        return make_error<Complex>(MathError::not_implemented);
    }
    const WideComplex argument{z};
    const WideComplex order{s};
    const WideComplex shift{a};
    if (std::abs(z) <= 0.5) {
        return lerch_series(argument, order, shift).rounded();
    }
    // 25.14.4, to have Re a large against |Im a|.
    const Head head = head_of(argument, order, shift, wanted);
    // The head and the rest cancel for large |z|, where Phi is about 1 / z.
    const std::int64_t cancelled = static_cast<std::int64_t>(std::ceil(wanted * std::max(0.0, std::log2(std::abs(z)))));
    const WideBall rest = lerch_integral(argument, order, shift + real(wanted), 90 + cancelled);
    const WideBall value = wanted == 0.0 ? rest : head.sum + head.power * rest;
    const bool real = z.imag() == 0.0 && z.real() < 1.0 && s.imag() == 0.0 && a.imag() == 0.0 && a.real() > 0.0;
    return (real ? ball_real(value) : value).rounded();
}

}  // namespace nimblecas
