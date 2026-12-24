// Implementation of nimblecas.big_elementary: the functions in terms of balls, and the repetition with more bits.
// @author Olumuyiwa Oluwasanmi

module nimblecas.big_elementary;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.big_ball;

namespace nimblecas {
namespace {

using balls::Arithmetic;
using balls::Ball;
using balls::Rounded;
using F = ElementaryFunction;
using Double = std::complex<double>;

constexpr std::int64_t kDoubleBits = 53;
constexpr std::int64_t kLowestDouble = -1074;
constexpr std::int64_t kMostPrecision = 16'000;
constexpr std::int64_t kMostExactPower = 1024;       // powers with whole exponents up to it are multiplied out
constexpr std::int64_t kMostExactBits = 65'536;     // if they have no more bits than this
constexpr std::int64_t kMostExponentBits = 40'000;  // of the exponent in a power
// Beyond this exponent e^x makes every double infinite or 0, and with the second one tanh and its kin differ from their limits
// by less than any rounding to 16000 bits shows.
constexpr std::int64_t kFarGrowth = 1500;
constexpr std::int64_t kFarForLimits = 1 << 20;
constexpr std::int64_t kNoLowest = -(std::int64_t{1} << 61);

struct Pair {
    Ball re;
    Ball im;
};

// The functions at an exact point x + i y. `a` has the bits of the attempt, and polynomials in x and y are exact.
class Evaluation {
public:
    // With `for_doubles` a power beyond every double is bounded, instead of an overflow of the exponent.
    Evaluation(Ball x, Ball y, std::int64_t bits, bool for_doubles = false) : x_(std::move(x)), y_(std::move(y)), a_(bits), for_doubles_(for_doubles) {}

    [[nodiscard]] auto operator()(F f) const -> Pair {
        switch (f) {
            case F::exp: return exponential();
            case F::expm1: return exponential_less_one();
            case F::log: return {log_modulus(), a_.atan2(y_, x_)};
            case F::log1p: return shifted_log();
            case F::sqrt: return square_root();
            case F::cbrt: return cube_root();
            case F::sin: return sine(false);
            case F::cos: return cosine(false);
            case F::tan: return tangent(false);
            case F::cot: return cotangent(false);
            case F::sec: return secant(false);
            case F::csc: return cosecant(false);
            // sinh(z) = -i sin(iz) and so on: x and y change places.
            case F::sinh: return sine(true);
            case F::cosh: return cosine(true);
            case F::tanh: return tangent(true);
            case F::coth: return cotangent(true);
            case F::sech: return secant(true);
            case F::csch: return cosecant(true);
            case F::asin: return arcsine(direct());
            case F::acsc: return arcsine(reciprocal());
            case F::asinh: return area_sine(direct(true));
            case F::acsch: return area_sine(reciprocal(true));
            case F::acos: return arccosine(direct());
            case F::asec: return arccosine(reciprocal());
            case F::acosh: return area_cosine(direct());
            case F::asech: return area_cosine(reciprocal());
            case F::atanh: return area_tangent(false);
            case F::acoth: return area_tangent(true);
            case F::atan: return arctangent(false);
            case F::acot: return arctangent(true);
            case F::sin_pi: return sine_of_multiple();
            case F::cos_pi: return cosine_of_multiple();
        }
        return {balls::fails(MathError::domain_error), balls::fails(MathError::domain_error)};
    }

    [[nodiscard]] auto modulus() const -> Ball { return a_.sqrt(norm()); }
    [[nodiscard]] auto argument() const -> Ball { return a_.atan2(y_, x_); }

    // z^w = exp(w log z).
    [[nodiscard]] auto power(const Ball& u, const Ball& v) const -> Pair {
        const Ball log = log_modulus();
        const Ball turn = a_.multiply(v, log);
        if (const auto eighths = ray(); eighths && turn.exact_zero()) {
            const Ball size = a_.exp(growth(a_.subtract(a_.multiply(u, log), a_.multiply(v, argument()))));
            const auto [s, c] = a_.sincos_pi(balls::scaled(kExact.multiply(u, balls::whole(*eighths)), -2));
            // A part that is 0 has the sign that it has beside the ray, on the side where the zero of z is.
            const bool axis = (x_.exact_zero() || y_.exact_zero()) && !u.exact_zero();
            const bool falls = side() != u.negative();
            return {a_.multiply(size, c.exact_zero() ? balls::with_sign(Ball{}, axis && s.negative() == falls) : c), a_.multiply(size, s.exact_zero() ? balls::with_sign(Ball{}, axis && c.negative() != falls) : s)};
        }
        const Ball angle = argument();
        const Ball size = a_.exp(growth(a_.subtract(a_.multiply(u, log), a_.multiply(v, angle))));
        const auto [s, c] = a_.sincos(a_.add(a_.multiply(u, angle), turn));
        return {a_.multiply(size, c), a_.multiply(size, s)};
    }

    // z^n without an error, for n >= 0.
    [[nodiscard]] auto whole_power(std::int64_t n) const -> Pair {
        if (n == 0) {
            return {balls::whole(1), Ball{}};
        }
        Pair power{x_, y_};
        for (const int bit : std::views::iota(0, static_cast<int>(std::bit_width(static_cast<std::uint64_t>(n))) - 1) | std::views::reverse) {
            power = product(power, power);
            power = (n >> bit & 1) != 0 ? product(power, {x_, y_}) : power;
        }
        return power;
    }

private:
    [[nodiscard]] auto growth(const Ball& v) const -> Ball { return for_doubles_ && v.has_sign() && v.top() > 13 ? balls::whole(v.negative() ? -kFarGrowth : kFarGrowth) : v; }
    [[nodiscard]] static auto product(const Pair& a, const Pair& b) -> Pair {
        return {kExact.subtract(kExact.multiply(a.re, b.re), kExact.multiply(a.im, b.im)), kExact.add(kExact.multiply(a.re, b.im), kExact.multiply(a.im, b.re))};
    }
    // The argument in units of pi / 4 if it is a whole number of them. For no other z is it a rational multiple of pi.
    [[nodiscard]] auto ray() const -> std::optional<std::int64_t> {
        const bool diagonal = kExact.subtract(balls::magnitude(x_), balls::magnitude(y_)).exact_zero();
        if (!diagonal && !x_.exact_zero() && !y_.exact_zero()) {
            return std::nullopt;
        }
        const std::int64_t size = y_.exact_zero() ? (x_.negative() ? 4 : 0) : x_.exact_zero() ? 2 : x_.negative() ? 3 : 1;
        return y_.negative() ? -size : size;
    }
    // Whether the argument is below that of the ray when the part of z that is 0 is given a size.
    [[nodiscard]] auto side() const -> bool { return (x_.negative() == y_.negative()) == x_.exact_zero(); }
    static constexpr Arithmetic kExact{std::int64_t{1} << 20};

    // x^2 + y^2, and that less 1: as (x - 1) (x + 1) + y^2 for the larger part x, so that what is left near |z| = 1 has all its
    // bits, however small it is.
    [[nodiscard]] auto norm() const -> Ball { return kExact.add(kExact.square(x_), kExact.square(y_)); }
    [[nodiscard]] auto norm_less_one() const -> Ball {
        const bool steep = kExact.subtract(balls::magnitude(y_), balls::magnitude(x_)).m.sign() > 0;
        return without_square(steep ? y_ : x_, steep ? x_ : y_, balls::whole(1));
    }
    // x^2 + y^2 - c^2
    [[nodiscard]] static auto without_square(const Ball& x, const Ball& y, const Ball& c) -> Ball { return kExact.add(kExact.multiply(kExact.subtract(x, c), kExact.add(x, c)), kExact.square(y)); }
    [[nodiscard]] auto half(Ball v) const -> Ball { return balls::scaled(std::move(v), -1); }

    [[nodiscard]] auto log_modulus() const -> Ball {
        const Ball t = norm_less_one();
        return half(t.top() < -1 ? a_.log1p(t) : a_.log(norm()));
    }

    [[nodiscard]] auto exponential() const -> Pair {
        const Ball size = a_.exp(x_);
        const auto [s, c] = a_.sincos(y_);
        return {a_.multiply(size, c), a_.multiply(size, s)};
    }
    [[nodiscard]] auto exponential_less_one() const -> Pair {
        // e^x cos y - 1 = (e^x - 1) cos y - 2 sin(y / 2)^2
        const Ball less = a_.expm1(x_);
        const auto [s, c] = a_.sincos(y_);
        const Ball sagitta = balls::scaled(a_.square(a_.sincos(half(y_)).sin), 1);
        const Ball re = sagitta.exact_zero() ? a_.multiply(less, c) : a_.subtract(a_.multiply(less, c), sagitta);
        return {re, a_.multiply(a_.exp(x_), s)};
    }
    [[nodiscard]] auto shifted_log() const -> Pair {
        // |1 + z|^2 - 1 = x (x + 2) + y^2
        const Ball t = kExact.add(kExact.multiply(x_, kExact.add(x_, balls::whole(2))), kExact.square(y_));
        const Ball shifted = kExact.add(balls::whole(1), x_);
        const Ball size = t.top() < -1 ? a_.log1p(t) : a_.log(kExact.add(balls::whole(1), t));
        return {t.exact_zero() ? with_zero_of(x_, size) : half(size), a_.atan2(y_, shifted)};
    }
    // 0 with the sign of v when v is 0.
    [[nodiscard]] static auto with_zero_of(const Ball& v, const Ball& zero) -> Ball { return v.exact_zero() ? v : zero; }

    [[nodiscard]] auto square_root() const -> Pair {
        if (x_.exact_zero() && y_.exact_zero()) {
            return {Ball{}, y_};
        }
        const Ball larger = a_.sqrt(half(a_.add(modulus(), balls::magnitude(x_))));
        const Ball smaller = a_.divide(half(balls::magnitude(y_)), larger);
        return x_.negative() ? Pair{smaller, balls::with_sign(larger, y_.negative())} : Pair{larger, balls::with_sign(smaller, y_.negative())};
    }
    [[nodiscard]] auto cube_root() const -> Pair {
        if (x_.exact_zero() && y_.exact_zero()) {
            return {Ball{}, y_};
        }
        const Ball three = balls::whole(3);
        const Ball size = a_.exp(a_.divide(log_modulus(), three));
        const auto [s, c] = a_.sincos(a_.divide(argument(), three));
        return {a_.multiply(size, c), a_.multiply(size, s)};
    }

    // The factors of sin and its kin: the circular functions of one part and the hyperbolic ones of the other, and squares.
    struct Parts {
        Ball s;
        Ball c;
        Ball sh;
        Ball ch;
    };
    [[nodiscard]] auto parts(bool hyperbolic) const -> Parts {
        const auto& [circular, other] = hyperbolic ? std::tie(y_, x_) : std::tie(x_, y_);
        const auto [s, c] = a_.sincos(circular);
        return {s, c, a_.sinh(other), a_.cosh(other)};
    }
    // sin(z) = s ch + i c sh, and sinh(z) = c sh + i s ch.
    [[nodiscard]] static auto placed(Ball first, Ball second, bool hyperbolic) -> Pair {
        return hyperbolic ? Pair{std::move(second), std::move(first)} : Pair{std::move(first), std::move(second)};
    }
    [[nodiscard]] auto sine(bool hyperbolic) const -> Pair {
        const Parts p = parts(hyperbolic);
        return placed(a_.multiply(p.s, p.ch), a_.multiply(p.c, p.sh), hyperbolic);
    }
    [[nodiscard]] auto cosine(bool hyperbolic) const -> Pair {
        const Parts p = parts(hyperbolic);
        const Ball product = a_.multiply(p.s, p.sh);
        return {a_.multiply(p.c, p.ch), hyperbolic ? product : -product};
    }
    [[nodiscard]] auto tangent(bool hyperbolic) const -> Pair {
        const Parts p = parts(hyperbolic);
        const Ball under = a_.add(a_.square(p.c), a_.square(p.sh));
        return placed(a_.divide(a_.multiply(p.s, p.c), under), a_.divide(a_.multiply(p.sh, p.ch), under), hyperbolic);
    }
    [[nodiscard]] auto cotangent(bool hyperbolic) const -> Pair {
        const Parts p = parts(hyperbolic);
        const Ball under = a_.add(a_.square(p.s), a_.square(p.sh));
        const Ball first = a_.divide(a_.multiply(p.s, p.c), under);
        const Ball second = a_.divide(a_.multiply(p.sh, p.ch), under);
        return hyperbolic ? Pair{second, -first} : Pair{first, -second};
    }
    [[nodiscard]] auto secant(bool hyperbolic) const -> Pair {
        const Parts p = parts(hyperbolic);
        const Ball under = a_.add(a_.square(p.c), a_.square(p.sh));
        const Ball second = a_.divide(a_.multiply(p.s, p.sh), under);
        return {a_.divide(a_.multiply(p.c, p.ch), under), hyperbolic ? -second : second};
    }
    [[nodiscard]] auto cosecant(bool hyperbolic) const -> Pair {
        const Parts p = parts(hyperbolic);
        const Ball under = a_.add(a_.square(p.s), a_.square(p.sh));
        const Ball first = a_.divide(a_.multiply(p.s, p.ch), under);
        const Ball second = a_.divide(a_.multiply(p.c, p.sh), under);
        return hyperbolic ? Pair{second, -first} : Pair{first, -second};
    }
    [[nodiscard]] auto sine_of_multiple() const -> Pair {
        const auto [s, c] = a_.sincos_pi(x_);
        const Ball y = a_.multiply(y_, a_.pi());
        return {a_.multiply(s, a_.cosh(y)), a_.multiply(c, a_.sinh(y))};
    }
    [[nodiscard]] auto cosine_of_multiple() const -> Pair {
        const auto [s, c] = a_.sincos_pi(x_);
        const Ball y = a_.multiply(y_, a_.pi());
        return {a_.multiply(c, a_.cosh(y)), -a_.multiply(s, a_.sinh(y))};
    }

    // u + i v = |Re w| + i |Im w| with 1 + u and 1 - u, whose relative errors are small near the branch point too, and the signs
    // of the parts of w. w is z, 1/z, or with exchanged parts for the hyperbolic functions.
    struct Corner {
        Ball u;
        Ball v;
        Ball above;
        Ball below;
        bool minus_u = false;
        bool minus_v = false;
    };
    [[nodiscard]] auto direct(bool exchanged = false) const -> Corner {
        const auto& [first, second] = exchanged ? std::tie(y_, x_) : std::tie(x_, y_);
        const Ball u = balls::magnitude(first);
        return {u, balls::magnitude(second), kExact.add(balls::whole(1), u), kExact.subtract(balls::whole(1), u), first.negative(), second.negative()};
    }
    [[nodiscard]] auto reciprocal(bool exchanged = false) const -> Corner {
        // 1/z = (x - i y) / (x^2 + y^2)
        const auto& [first, second] = exchanged ? std::tie(y_, x_) : std::tie(x_, y_);
        const Ball square = norm();
        const Ball u = balls::magnitude(first);
        return {a_.divide(u, square),
                a_.divide(balls::magnitude(second), square),
                a_.divide(kExact.add(square, u), square),
                a_.divide(kExact.add(kExact.multiply(u, kExact.subtract(u, balls::whole(1))), kExact.square(second)), square),
                first.negative() != exchanged,
                second.negative() == exchanged};
    }
    // The formulas of Hull, Fairgrieve and Tang with A = (|w + 1| + |w - 1|) / 2: the angle atan2(u, C) or atan2(C, u) with
    // C = sqrt((A - u) (A + u)), and the logarithm log(A + sqrt(A^2 - 1)).
    struct Inverse {
        Ball root;       // C
        Ball logarithm;
    };
    [[nodiscard]] auto inverse(const Corner& w) const -> Inverse {
        const Ball square = a_.square(w.v);
        const Ball far = a_.sqrt(a_.add(a_.square(w.above), square));
        const Ball near = a_.sqrt(a_.add(a_.square(w.below), square));
        // (hypot(v, b) - b) / 2
        const auto excess = [&](const Ball& hypotenuse, const Ball& b) {
            return half(b.negative() || b.exact_zero() ? a_.subtract(hypotenuse, b) : a_.divide(square, a_.add(hypotenuse, b)));
        };
        const Ball outer = excess(far, w.above);
        const Ball a = half(a_.add(far, near));
        const Ball a_less_one = a_.add(outer, excess(near, w.below));
        const Ball a_less_u = a_.add(outer, excess(near, -w.below));
        return {a_.sqrt(a_.multiply(a_less_u, a_.add(a, w.u))), a_.log1p(a_.add(a_less_one, a_.sqrt(a_.multiply(a_less_one, a_.add(a, balls::whole(1))))))};
    }
    [[nodiscard]] auto arcsine(const Corner& w) const -> Pair {
        const Inverse i = inverse(w);
        return {balls::with_sign(a_.atan2(w.u, i.root), w.minus_u), balls::with_sign(i.logarithm, w.minus_v)};
    }
    // asinh(z) = -i asin(iz): w has exchanged parts.
    [[nodiscard]] auto area_sine(const Corner& w) const -> Pair {
        const Pair p = arcsine(w);
        return {p.im, p.re};
    }
    [[nodiscard]] auto arccosine(const Corner& w) const -> Pair {
        const Inverse i = inverse(w);
        return {a_.atan2(i.root, balls::with_sign(w.u, w.minus_u)), balls::with_sign(i.logarithm, !w.minus_v)};
    }
    [[nodiscard]] auto area_cosine(const Corner& w) const -> Pair {
        const Inverse i = inverse(w);
        return {i.logarithm, balls::with_sign(a_.atan2(i.root, balls::with_sign(w.u, w.minus_u)), w.minus_v)};
    }

    // log(|1 + z|^2 / |1 - z|^2) / 4 for z = u + i v, which changes its sign with u and is the same for 1/z.
    [[nodiscard]] auto half_log_ratio(const Ball& u, const Ball& v) const -> Ball {
        const Ball size = balls::magnitude(u);
        const Ball away = kExact.add(kExact.square(kExact.subtract(balls::whole(1), size)), kExact.square(v));
        return balls::with_sign(balls::scaled(a_.log1p(a_.divide(balls::scaled(size, 2), away)), -2), u.negative());
    }
    // atan2(2 v, 1 - |z|^2) / 2, or for 1/z: atan2(2 v, |z|^2 - 1) / 2.
    [[nodiscard]] auto half_angle(const Ball& v, bool inverted) const -> Ball {
        const Ball less = norm_less_one();
        return half(a_.atan2(balls::scaled(v, 1), inverted ? less : -less));
    }
    [[nodiscard]] auto area_tangent(bool inverted) const -> Pair { return {half_log_ratio(x_, y_), half_angle(inverted ? -y_ : y_, inverted)}; }
    [[nodiscard]] auto arctangent(bool inverted) const -> Pair {
        const Ball im = half_log_ratio(y_, x_);
        return {half_angle(x_, inverted), inverted ? -im : im};
    }

    Ball x_;
    Ball y_;
    Arithmetic a_;
    bool for_doubles_ = false;
};

struct Decision {
    Rounded re;
    Rounded im;
    int rounds = 0;
};

// Repeats `attempt(bits)` until both parts can be rounded.
template <class Attempt>
auto decide(std::int64_t prec, std::int64_t lowest, Attempt attempt) -> Result<Decision> {
    const std::int64_t most = 8 * prec + 12'000;
    std::int64_t bits = prec + 40;
    for (int round = 1;; ++round) {
        const Pair v = attempt(bits);
        if (const auto failure = v.re.failure ? v.re.failure : v.im.failure) {
            return make_error<Decision>(*failure == MathError::division_by_zero ? MathError::domain_error : *failure);
        }
        const bool patient = bits < most;
        const auto re = balls::decided(v.re, prec, lowest, patient);
        const auto im = balls::decided(v.im, prec, lowest, patient);
        if (re && im) {
            return Decision{*re, *im, round};
        }
        if (!patient) {
            return make_error<Decision>(MathError::not_converged);
        }
        bits = std::min(2 * bits, most);
    }
}

auto ball_of(const BigFloat& v) -> Ball { return balls::from_bigfloat(v); }
auto big(const Rounded& v, std::int64_t prec) -> Result<BigFloat> { return BigFloat::from_parts(v.minus ? v.m.negate() : v.m, v.e, prec); }
auto big_complex(const Decision& d, std::int64_t prec) -> Result<BigComplex> {
    return zip_results(big(d.re, prec), big(d.im, prec)).transform([](const auto& v) { return BigComplex{std::get<0>(v), std::get<1>(v)}; });
}
auto allowed(std::int64_t prec) -> std::optional<MathError> {
    return prec < 2 ? std::optional{MathError::domain_error} : prec > kMostPrecision ? std::optional{MathError::not_implemented} : std::nullopt;
}

// The double n 2^e, which has been rounded to 53 bits and to a multiple of 2^-1074.
auto to_double(const Rounded& v) -> double {
    if (v.m.is_zero()) {
        return v.minus ? -0.0 : 0.0;
    }
    const std::int64_t zeros = v.m.trailing_zeros();
    const std::uint64_t n = v.m.shifted_right(static_cast<std::uint64_t>(zeros)).to_u64().value_or(0);
    const std::int64_t e = v.e + zeros;
    const double size = e + std::bit_width(n) > 1024 ? std::numeric_limits<double>::infinity() : std::ldexp(static_cast<double>(n), static_cast<int>(e));
    return v.minus ? -size : size;
}
auto rounded_value(const Decision& d) -> RoundedValue { return {{to_double(d.re), to_double(d.im)}, d.rounds}; }
auto finite(Double z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

// z^w for the cases that the logarithm does not decide.
auto simple_power(const Ball& x, const Ball& y, const Ball& u, const Ball& v) -> std::optional<Result<Decision>> {
    if (u.exact_zero() && v.exact_zero()) {
        return Decision{{BigInt::from_i64(1), 0, false}, {}, 0};
    }
    if (x.exact_zero() && y.exact_zero()) {
        return !u.exact_zero() && !u.negative() ? Result<Decision>{Decision{}} : make_error<Decision>(MathError::domain_error);
    }
    return std::nullopt;
}
// The exponent, if it is a whole number for which the power can be written down.
auto whole_exponent(const Ball& x, const Ball& y, const Ball& u, const Ball& v) -> std::optional<std::int64_t> {
    if (!v.exact_zero() || u.e < 0 || u.top() > 11) {
        return std::nullopt;
    }
    const std::int64_t n = u.m.shifted_left(static_cast<std::uint64_t>(u.e)).to_i64().value_or(0);
    const std::int64_t length = std::max(x.top(), y.top()) - std::min(x.m.is_zero() ? y.e : x.e, y.m.is_zero() ? x.e : y.e);
    return std::abs(n) <= kMostExactPower && length <= kMostExactBits / std::max<std::int64_t>(std::abs(n), 1) ? std::optional{n} : std::nullopt;
}
auto inverse(const Pair& z, std::int64_t bits) -> Pair {
    const Arithmetic exact{std::int64_t{1} << 20};
    const Arithmetic a{bits};
    const Ball norm = exact.add(exact.square(z.re), exact.square(z.im));
    return {a.divide(z.re, norm), -a.divide(z.im, norm)};
}
auto power_decision(const Ball& x, const Ball& y, const Ball& u, const Ball& v, std::int64_t prec, std::int64_t lowest) -> Result<Decision> {
    const bool for_doubles = lowest == kLowestDouble;
    if (const auto n = whole_exponent(x, y, u, v)) {
        const Pair power = Evaluation{x, y, 0}.whole_power(std::abs(*n));
        return decide(prec, lowest, [&](std::int64_t bits) { return *n < 0 ? inverse(power, bits) : power; });
    }
    // The product w log z has as many bits before the point as w.
    const std::int64_t extra = std::max<std::int64_t>({u.top(), v.top(), 0});
    if (extra > kMostExponentBits) {
        return make_error<Decision>(MathError::not_implemented);
    }
    if (const auto known = simple_power(x, y, u, v)) {
        return *known;
    }
    return decide(prec, lowest, [&](std::int64_t bits) { return Evaluation{x, y, bits + extra, for_doubles}.power(u, v); });
}

}  // namespace

auto to_string_view(ElementaryFunction f) -> std::string_view {
    constexpr std::array<std::string_view, kElementaryFunctions> names{"exp",  "expm1", "log",  "log1p", "sqrt", "cbrt", "sin",  "cos",  "tan",   "cot",   "sec",   "csc",   "sinh",  "cosh",  "tanh",   "coth",
                                                                       "sech", "csch",  "asin", "acos",  "atan", "acot", "asec", "acsc", "asinh", "acosh", "atanh", "acoth", "asech", "acsch", "sin_pi", "cos_pi"};
    const auto index = static_cast<std::size_t>(f);
    return index < names.size() ? names[index] : "unknown";
}

auto to_big_complex(std::complex<double> z, std::int64_t prec) -> Result<BigComplex> {
    return zip_results(BigFloat::from_double(z.real(), prec), BigFloat::from_double(z.imag(), prec)).transform([](const auto& v) { return BigComplex{std::get<0>(v), std::get<1>(v)}; });
}

auto big_elementary(ElementaryFunction f, const BigComplex& z, std::int64_t prec) -> Result<BigComplex> {
    if (const auto e = allowed(prec)) {
        return make_error<BigComplex>(*e);
    }
    // On the axis the functions with a limit reach it, although e^x is beyond every exponent.
    const auto limited = [](const Ball& v) { return v.top() > 21 ? balls::whole(v.negative() ? -kFarForLimits : kFarForLimits) : v; };
    const Ball x = ball_of(z.re);
    const Ball y = ball_of(z.im);
    const bool along_x = y.exact_zero() && (f == F::tanh || f == F::coth || (f == F::expm1 && x.negative()));
    const bool along_y = x.exact_zero() && (f == F::tan || f == F::cot);
    return decide(prec, kNoLowest, [&](std::int64_t bits) { return Evaluation{along_x ? limited(x) : x, along_y ? limited(y) : y, bits}(f); }).and_then([prec](const Decision& d) { return big_complex(d, prec); });
}

auto big_power(const BigComplex& z, const BigComplex& w, std::int64_t prec) -> Result<BigComplex> {
    if (const auto e = allowed(prec)) {
        return make_error<BigComplex>(*e);
    }
    return power_decision(ball_of(z.re), ball_of(z.im), ball_of(w.re), ball_of(w.im), prec, kNoLowest).and_then([prec](const Decision& d) { return big_complex(d, prec); });
}

auto big_modulus(const BigComplex& z, std::int64_t prec) -> Result<BigFloat> {
    if (const auto e = allowed(prec)) {
        return make_error<BigFloat>(*e);
    }
    return decide(prec, kNoLowest, [&](std::int64_t bits) { return Pair{Evaluation{ball_of(z.re), ball_of(z.im), bits}.modulus(), {}}; }).and_then([prec](const Decision& d) { return big(d.re, prec); });
}
auto big_argument(const BigComplex& z, std::int64_t prec) -> Result<BigFloat> {
    if (const auto e = allowed(prec)) {
        return make_error<BigFloat>(*e);
    }
    return decide(prec, kNoLowest, [&](std::int64_t bits) { return Pair{Evaluation{ball_of(z.re), ball_of(z.im), bits}.argument(), {}}; }).and_then([prec](const Decision& d) { return big(d.re, prec); });
}

namespace {
constexpr auto kMostGrowth = static_cast<double>(kFarGrowth);
auto grows_with_x(F f) -> bool { return f == F::exp || f == F::expm1 || (f >= F::sinh && f <= F::csch); }
auto grows_with_y(F f) -> bool { return (f >= F::sin && f <= F::csc) || f == F::sin_pi || f == F::cos_pi; }
}  // namespace
auto rounded_elementary(ElementaryFunction f, std::complex<double> z) -> Result<RoundedValue> {
    if (!finite(z)) {
        return make_error<RoundedValue>(MathError::domain_error);
    }
    const Ball x = balls::from_double(grows_with_x(f) ? std::clamp(z.real(), -kMostGrowth, kMostGrowth) : z.real());
    const Ball y = balls::from_double(grows_with_y(f) ? std::clamp(z.imag(), -kMostGrowth, kMostGrowth) : z.imag());
    return decide(kDoubleBits, kLowestDouble, [&](std::int64_t bits) { return Evaluation{x, y, bits}(f); }).transform(rounded_value);
}

auto rounded_modulus(std::complex<double> z) -> Result<RoundedValue> {
    if (!finite(z)) {
        return make_error<RoundedValue>(MathError::domain_error);
    }
    const Ball x = balls::from_double(z.real());
    const Ball y = balls::from_double(z.imag());
    return decide(kDoubleBits, kLowestDouble, [&](std::int64_t bits) { return Pair{Evaluation{x, y, bits}.modulus(), {}}; }).transform(rounded_value);
}

auto rounded_power(std::complex<double> z, std::complex<double> w) -> Result<RoundedValue> {
    if (!finite(z) || !finite(w)) {
        return make_error<RoundedValue>(MathError::domain_error);
    }
    return power_decision(balls::from_double(z.real()), balls::from_double(z.imag()), balls::from_double(w.real()), balls::from_double(w.imag()), kDoubleBits, kLowestDouble).transform(rounded_value);
}

namespace {
// The products of the parts are exact.
struct Products {
    Ball re;
    Ball im;
    Ball norm;
};
auto products(Double a, Double b, bool conjugated) -> Products {
    const Arithmetic exact{std::int64_t{1} << 20};
    const Ball x = balls::from_double(a.real());
    const Ball y = balls::from_double(a.imag());
    const Ball u = balls::from_double(b.real());
    const Ball v = balls::from_double(conjugated ? -b.imag() : b.imag());
    return {exact.subtract(exact.multiply(x, u), exact.multiply(y, v)), exact.add(exact.multiply(x, v), exact.multiply(y, u)), exact.add(exact.square(u), exact.square(v))};
}
}  // namespace

auto rounded_product(std::complex<double> a, std::complex<double> b) -> RoundedValue {
    const Products p = products(a, b, false);
    return decide(kDoubleBits, kLowestDouble, [&](std::int64_t) { return Pair{p.re, p.im}; }).transform(rounded_value).value_or(RoundedValue{{std::nan(""), std::nan("")}, 0});
}
auto rounded_quotient(std::complex<double> a, std::complex<double> b) -> Result<RoundedValue> {
    const Products p = products(a, b, true);
    return decide(kDoubleBits, kLowestDouble, [&](std::int64_t bits) {
        const Arithmetic arithmetic{bits};
        return Pair{arithmetic.divide(p.re, p.norm), arithmetic.divide(p.im, p.norm)};
    }).transform(rounded_value);
}

}  // namespace nimblecas
