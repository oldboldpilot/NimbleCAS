// Fuzz tests for nimblecas.bigdecimal (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is BigRational: every operation must give the exact value, and every rounding
// the integer that the mode's definition picks from the floor and the remainder.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigdecimal;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.fuzz_exact.bigrational;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto ten_to(std::int64_t k) -> BigRational { return *integer(10).pow(k); }

auto value(const BigDecimal& d) -> BigRational {
    return BigRational::from_bigint(d.unscaled()).multiply(ten_to(-d.scale()));
}

// q rounded to an integer, from the definition of each mode.
auto rounded(const BigRational& q, Rounding mode) -> BigInt {
    auto [floor, remainder] = *q.numerator().divmod(q.denominator());
    if (remainder.is_negative()) {
        floor = floor.subtract(BigInt::from_i64(1));
    }
    const auto ceiling = floor.add(BigInt::from_i64(1));
    const auto part = q.subtract(BigRational::from_bigint(floor));
    if (part.is_zero()) {
        return floor;
    }
    const bool negative = q.sign() < 0;
    const auto& toward = negative ? ceiling : floor;
    const auto& away = negative ? floor : ceiling;
    const auto half = *BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2));
    const bool above = half < part;
    const bool tie = part == half;
    const auto& nearest = above ? ceiling : floor;
    switch (mode) {
        case Rounding::down: return toward;
        case Rounding::up: return away;
        case Rounding::floor: return floor;
        case Rounding::ceiling: return ceiling;
        case Rounding::half_up: return tie ? away : nearest;
        case Rounding::half_down: return tie ? toward : nearest;
        case Rounding::half_even: break;
    }
    if (!tie) {
        return nearest;
    }
    return floor.divmod(BigInt::from_i64(2))->second.is_zero() ? floor : ceiling;
}

// d is the rounding of q to `scale` places.
auto is_rounding(const BigDecimal& d, const BigRational& q, std::int32_t scale, Rounding mode)
    -> bool {
    return d.scale() == scale && d.unscaled() == rounded(q.multiply(ten_to(scale)), mode);
}

auto arithmetic(const BigDecimal& a, const BigDecimal& b, std::int64_t e) -> fuzz::Verdict {
    const auto x = value(a);
    const auto y = value(b);
    const auto wider = std::max(a.scale(), b.scale());
    const auto sum = a.add(b);
    const auto difference = a.subtract(b);
    const auto product = a.multiply(b);
    const auto power = a.pow(e);
    if (!(value(sum) == x.add(y) && sum.scale() == wider) ||
        !(value(difference) == x.subtract(y) && difference.scale() == wider)) {
        return "sum or difference";
    }
    if (!product || !(value(*product) == x.multiply(y)) ||
        product->scale() != a.scale() + b.scale()) {
        return "product";
    }
    if (e < 0) {
        return holds(!power && power == std::unexpected(MathError::domain_error), "a negative power");
    }
    return holds(power && value(*power) == *x.pow(e) && power->scale() == a.scale() * e, "power");
}

auto rounding(const BigDecimal& a, const BigDecimal& b, std::int32_t scale, std::int64_t m)
    -> fuzz::Verdict {
    const auto mode = static_cast<Rounding>(m);
    const auto x = value(a);
    if (!is_rounding(a.quantize(scale, mode), x, scale, mode) ||
        !a.round(scale, mode).same_representation(a.quantize(scale, mode))) {
        return "quantize";
    }
    const auto quotient = a.divide(b, scale, mode);
    const auto exact = a.divide_exact(b);
    if (b.is_zero()) {
        return holds(!quotient && !exact && quotient == std::unexpected(MathError::division_by_zero) &&
                         exact == std::unexpected(MathError::division_by_zero),
                     "divided by zero");
    }
    const auto q = *x.divide(value(b));
    if (!quotient || !is_rounding(*quotient, q, scale, mode)) {
        return "divide";
    }
    // q terminates iff its denominator has no prime but 2 and 5.
    auto rest = q.denominator();
    for (const std::int64_t p : {2, 5}) {
        for (auto step = rest.divmod(BigInt::from_i64(p)); step->second.is_zero();
             step = rest.divmod(BigInt::from_i64(p))) {
            rest = step->first;
        }
    }
    const auto from = BigDecimal::from_bigrational_exact(q);
    if (rest != BigInt::from_i64(1)) {
        return holds(!exact && !from && exact == std::unexpected(MathError::inexact) &&
                         from == std::unexpected(MathError::inexact),
                     "an endless quotient was not refused");
    }
    return holds(exact && from && value(*exact) == q && value(*from) == q,
                 "a terminating quotient");
}

// Halfway cases, both signs and both parities, which random values almost never hit.
auto ties(std::int64_t n, std::int32_t scale, std::int64_t m) -> fuzz::Verdict {
    const auto mode = static_cast<Rounding>(m);
    const auto half = BigDecimal::from_i64(10 * n + 5, scale + 1);
    const auto x = value(half);
    const auto quotient = half.divide(BigDecimal::one(), scale, mode);
    return holds(is_rounding(half.quantize(scale, mode), x, scale, mode) && quotient &&
                     is_rounding(*quotient, x, scale, mode),
                 "a tie");
}

auto from_values(const BigRational& r, double d, std::int32_t scale, std::int64_t m)
    -> fuzz::Verdict {
    const auto mode = static_cast<Rounding>(m);
    if (!is_rounding(BigDecimal::from_bigrational(r, scale, mode), r, scale, mode)) {
        return "from_bigrational";
    }
    const auto found = BigDecimal::from_double(d, scale, mode);
    if (!std::isfinite(d)) {
        return holds(!found && found == std::unexpected(MathError::domain_error), "a non-finite double");
    }
    int exponent = 0;
    const double fraction = std::frexp(d, &exponent);
    const auto mantissa = static_cast<std::int64_t>(std::ldexp(fraction, 53));
    const auto exact = integer(mantissa).multiply(*integer(2).pow(exponent - 53));
    return holds(found && is_rounding(*found, exact, scale, mode), "from_double");
}

auto order(const BigDecimal& a, const BigDecimal& b, std::int32_t up) -> fuzz::Verdict {
    const auto x = value(a);
    const auto y = value(b);
    const auto same = a.quantize(a.scale() + std::max(up, 0), Rounding::down);
    const auto expected = x < y ? std::strong_ordering::less
                          : y < x ? std::strong_ordering::greater
                                  : std::strong_ordering::equal;
    return holds((a <=> b) == expected && (a == b) == (x == y) && a == same &&
                     a.same_representation(same) == (up <= 0) &&
                     a.same_representation(b) ==
                         (a.scale() == b.scale() && a.unscaled() == b.unscaled()),
                 "comparison");
}

auto parts(const BigDecimal& a, const BigInt& n, std::int64_t small, std::int32_t scale)
    -> fuzz::Verdict {
    const auto big = BigDecimal::from_bigint(n, scale);
    const auto narrow = BigDecimal::from_i64(small, scale);
    const auto x = value(a);
    return holds(big.unscaled() == n && big.scale() == scale && narrow.scale() == scale &&
                     narrow.unscaled() == BigInt::from_i64(small) &&
                     a.is_zero() == x.is_zero() && a.sign() == x.sign() &&
                     value(a.negate()) == integer(0).subtract(x) &&
                     value(a.abs()) == (x.sign() < 0 ? integer(0).subtract(x) : x) &&
                     a.to_bigrational() == x && BigDecimal::zero().is_zero() &&
                     value(BigDecimal::one()) == integer(1),
                 "a factory or accessor");
}

auto text(const BigDecimal& a) -> fuzz::Verdict {
    const auto s = a.to_string();
    const auto back = BigDecimal::from_string(s);
    if (!back || !(value(*back) == value(a))) {
        return std::format("'{}' does not read back", s);
    }
    // The places shown are the scale.
    const auto dot = s.find('.');
    const auto places = dot == std::string::npos ? std::size_t{0} : s.size() - dot - 1;
    return holds(places == static_cast<std::size_t>(std::max(a.scale(), 0)) &&
                     (a.scale() < 0 || back->same_representation(a)),
                 "scale lost in text");
}

// The grammar: sign, digits with at most one point and at least one digit, then optionally e,
// sign, digits.
auto parsing(const std::string& s) -> fuzz::Verdict {
    std::string_view rest{s};
    const auto digit = [](char c) { return c >= '0' && c <= '9'; };
    const auto sign = [&] {
        const bool negative = rest.starts_with('-');
        if (negative || rest.starts_with('+')) {
            rest.remove_prefix(1);
        }
        return negative;
    };
    const bool negative = sign();
    std::string digits;
    std::int64_t places = 0;
    bool dot = false;
    while (!rest.empty() && (digit(rest.front()) || (rest.front() == '.' && !dot))) {
        if (rest.front() == '.') {
            dot = true;
        } else {
            digits += rest.front();
            places += dot ? 1 : 0;
        }
        rest.remove_prefix(1);
    }
    bool good = !digits.empty();
    std::string exponent;
    bool negative_exponent = false;
    if (!rest.empty() && (rest.front() == 'e' || rest.front() == 'E')) {
        rest.remove_prefix(1);
        negative_exponent = sign();
        while (!rest.empty() && digit(rest.front())) {
            exponent += rest.front();
            rest.remove_prefix(1);
        }
        good = good && !exponent.empty();
    }
    good = good && rest.empty();
    const auto r = BigDecimal::from_string(s);
    if (!good) {
        return holds(!r && (r == std::unexpected(MathError::syntax_error) ||
                            r == std::unexpected(MathError::overflow)),
                     "accepted a malformed number");
    }
    auto e = exponent.empty() ? BigInt{} : *BigInt::from_string(exponent);
    if (negative_exponent) {
        e = e.negate();
    }
    const auto scale = BigInt::from_i64(places).subtract(e);
    const auto limit = BigInt::from_i64(1'000'000);
    if (limit < scale.abs() || limit < e.abs()) {
        return holds(!r && r == std::unexpected(MathError::overflow), "accepted a huge scale");
    }
    const auto n = *BigInt::from_string(digits);
    return holds(r && r->unscaled() == (negative ? n.negate() : n) &&
                     BigInt::from_i64(r->scale()) == scale,
                 "parsed to the wrong value");
}

// Scales and powers that could not be held are refused.
auto too_large(const BigDecimal& a, std::int32_t scale, std::int64_t e) -> fuzz::Verdict {
    const auto o = MathError::overflow;
    const auto far = BigDecimal::from_i64(3, scale);
    const auto power = a.pow(e);
    const bool trivial = a.unscaled().abs() <= BigInt::from_i64(1);
    const bool scale_fits = std::abs(a.scale() * static_cast<double>(e)) <= 1'000'000;
    if (trivial && scale_fits ? !power : power || power.error() != o) {
        return "a huge power";
    }
    const auto quotient = BigDecimal::one().divide(a.is_zero() ? far : a, scale, Rounding::down);
    const auto product = far.multiply(BigDecimal::one());
    return holds(!quotient && quotient.error() == o && !product && product.error() == o,
                 "a huge scale");
}

}  // namespace

auto main() -> int {
    const fuzz::Domain<BigDecimal> d{.draw = [](fuzz::Source& s) {
        const auto scale = static_cast<std::int32_t>(s.below(25)) - 8;
        if (s.chance(0.5)) {
            // Small, so that ties and terminating quotients happen.
            return BigDecimal::from_i64(static_cast<std::int64_t>(s.below(81)) - 40, scale / 3);
        }
        return BigDecimal::from_bigint(fuzz::big_integers(4).draw(s), scale);
    }};
    const auto scale = fuzz::mapped(fuzz::integers(-8, 20), [](std::int64_t v) {
        return static_cast<std::int32_t>(v);
    });
    const auto mode = fuzz::integers(0, 6);
    const auto text_domain = fuzz::mixed(
        fuzz::any_string(20),
        fuzz::one_of(std::vector<std::string>{
            "1e+-5", "1e-+5", "1e+", "1e", ".", "-", "+.5", "-.5e2", "5.", "1..2", "1e5.0",
            "1e1000001", "1e-1000001", "1e99999999999999999999", "0.0e-3", "--1", "+-1",
            "00012.3400E+05", " 1", "1 "}),
        0.4);
    const auto doubles = fuzz::mixed(
        fuzz::reals(-1e6, 1e6),
        fuzz::one_of(std::vector<double>{0.0, -0.0, 0.1, 0.125, -2.5, 1e300, 5e-324,
                                         std::numeric_limits<double>::infinity(),
                                         std::numeric_limits<double>::quiet_NaN()}),
        0.3);
    constexpr auto top = std::numeric_limits<std::int32_t>::max();
    return fuzz::Suite("fuzz: nimblecas.bigdecimal", 1000)
        .law("arithmetic", arithmetic, d, d, fuzz::integers(-2, 9))
        .law("rounding", rounding, d, d, scale, mode)
        .law("ties", ties, fuzz::integers(-20, 20), scale, mode)
        .law("from_values", from_values, fuzz::big_rationals(3), doubles, scale, mode)
        .law("order", order, d, d,
             fuzz::mapped(fuzz::integers(-1, 4),
                          [](std::int64_t v) { return static_cast<std::int32_t>(v); }))
        .law("parts", parts, d, fuzz::big_integers(4), fuzz::coefficients(), scale)
        .law("text", text, d)
        .law("parsing", parsing, text_domain)
        .law("too_large", too_large, d,
             fuzz::one_of(std::vector<std::int32_t>{2'000'000, top, top - 1}),
             fuzz::one_of(std::vector<std::int64_t>{
                 std::int64_t{1} << 40, std::numeric_limits<std::int64_t>::max()}))
        .run();
}
