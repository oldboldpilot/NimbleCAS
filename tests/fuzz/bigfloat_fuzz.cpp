// Fuzz tests for nimblecas.bigfloat (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A BigFloat is read back exactly through to_string with more places than it can have, and
// every operation is compared with the exact BigRational result rounded here to the same
// number of bits, ties to even.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigfloat;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.fuzz_exact.bigrational;

using namespace nimblecas;

namespace {

// Domains keep exponents within a few hundred, so this many places shows every value exactly.
constexpr std::size_t kPlaces = 1500;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto two_to(std::int64_t k) -> BigRational { return *integer(2).pow(k); }

auto absolute(const BigRational& q) -> BigRational {
    return q.sign() < 0 ? integer(0).subtract(q) : q;
}

auto decimal(std::string_view text) -> BigRational {
    std::string digits;
    std::int64_t places = 0;
    bool dot = false;
    for (const char c : text) {
        if (c == '.') {
            dot = true;
        } else {
            digits += c;
            places += dot ? 1 : 0;
        }
    }
    return BigRational::from_bigint(*BigInt::from_string(digits)).multiply(*integer(10).pow(-places));
}

auto value(const BigFloat& x) -> BigRational { return decimal(x.to_string(kPlaces)); }

// The exponent t with 2^t <= |q| < 2^(t+1), for q != 0.
auto leading_bit(const BigRational& q) -> std::int64_t {
    const auto a = absolute(q);
    auto t = static_cast<std::int64_t>(
        (static_cast<double>(a.numerator().to_string().size()) -
         static_cast<double>(a.denominator().to_string().size())) *
        3.321928);
    while (a < two_to(t)) {
        --t;
    }
    while (!(a < two_to(t + 1))) {
        ++t;
    }
    return t;
}

auto nearest_integer(const BigRational& q) -> BigInt {
    const auto [floor, rest] = *q.numerator().abs().divmod(q.denominator());
    const auto twice = rest.add(rest);
    const bool odd = !floor.divmod(BigInt::from_i64(2))->second.is_zero();
    const bool up = q.denominator() < twice || (twice == q.denominator() && odd);
    const auto n = up ? floor.add(BigInt::from_i64(1)) : floor;
    return q.sign() < 0 ? n.negate() : n;
}

auto round_to(const BigRational& q, std::int64_t prec) -> BigRational {
    if (q.is_zero()) {
        return q;
    }
    const auto unit = two_to(leading_bit(q) - prec + 1);
    return BigRational::from_bigint(nearest_integer(*q.divide(unit))).multiply(unit);
}

auto is(const Result<BigFloat>& r, const BigRational& truth, std::int64_t prec,
        std::string_view name) -> fuzz::Verdict {
    if (!r) {
        return fuzz::Verdict{std::format("{}: refused: {}", name, to_string_view(r.error()))};
    }
    return holds(value(*r) == round_to(truth, prec) && r->precision() == prec,
                 std::format("{}: not the correctly rounded value", name));
}

auto first_of(std::initializer_list<fuzz::Verdict> verdicts) -> fuzz::Verdict {
    for (const auto& v : verdicts) {
        if (v) {
            return v;
        }
    }
    return fuzz::pass();
}

auto arithmetic(const BigFloat& a, const BigFloat& b, std::int64_t prec) -> fuzz::Verdict {
    const auto x = value(a);
    const auto y = value(b);
    if (const auto bad = first_of({is(a.add(b, prec), x.add(y), prec, "add"),
                                   is(a.subtract(b, prec), x.subtract(y), prec, "subtract"),
                                   is(a.multiply(b, prec), x.multiply(y), prec, "multiply"),
                                   is(a.with_precision(prec), x, prec, "with_precision")})) {
        return bad;
    }
    const auto quotient = a.divide(b, prec);
    if (b.is_zero()) {
        return holds(!quotient && quotient == std::unexpected(MathError::division_by_zero),
                     "divided by zero");
    }
    return is(quotient, *x.divide(y), prec, "divide");
}

// s is the nearest prec-bit number to sqrt(v): v lies between the squares of the midpoints to
// s's neighbours.
auto root(const BigFloat& a, std::int64_t prec) -> fuzz::Verdict {
    const auto v = value(a);
    const auto r = a.sqrt(prec);
    if (v.sign() < 0) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "root of a negative number");
    }
    if (!r || v.is_zero()) {
        return holds(r && r->is_zero(), "root of zero, or refused");
    }
    const auto s = value(*r);
    if (s.sign() <= 0 || round_to(s, prec) != s) {
        return "not a positive number of that precision";
    }
    const auto t = leading_bit(s);
    const auto unit = two_to(t - prec + 1);
    const auto half = *unit.divide(integer(2));
    const auto below = s == two_to(t) ? *half.divide(integer(2)) : half;
    const auto low = s.subtract(below);
    const auto high = s.add(half);
    const bool even =
        s.divide(unit)->numerator().divmod(BigInt::from_i64(2))->second.is_zero();
    const auto low_square = low.multiply(low);
    const auto high_square = high.multiply(high);
    return holds(!(v < low_square) && !(high_square < v) &&
                     ((v != low_square && v != high_square) || even ||
                      (prec == 1 && v == low_square)),  // one bit: a tie goes up
                 "not the nearest root");
}

auto construction(std::int64_t i, const BigInt& n, double d, std::int64_t prec)
    -> fuzz::Verdict {
    if (const auto bad = first_of(
            {is(BigFloat::from_i64(i, prec), integer(i), prec, "from_i64"),
             is(BigFloat::from_bigint(n, prec), BigRational::from_bigint(n), prec,
                "from_bigint")})) {
        return bad;
    }
    const auto r = BigFloat::from_double(d, prec);
    if (!std::isfinite(d)) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "a non-finite double");
    }
    int exponent = 0;
    const double fraction = std::frexp(d, &exponent);
    const auto mantissa = static_cast<std::int64_t>(std::ldexp(fraction, 53));
    const auto exact = integer(mantissa).multiply(two_to(exponent - 53));
    if (std::abs(exponent) > 800) {
        return holds(r && r->to_double() == round_to(exact, prec).to_double(),
                     "from_double far out");
    }
    return is(r, exact, prec, "from_double");
}

auto no_precision(const BigFloat& a, std::int64_t prec) -> fuzz::Verdict {
    const auto d = MathError::domain_error;
    const auto refused = [&](const Result<BigFloat>& r) { return !r && r.error() == d; };
    const std::vector<BigFloat> one{a};
    return holds(refused(BigFloat::from_i64(1, prec)) &&
                     refused(BigFloat::from_bigint(BigInt{}, prec)) &&
                     refused(BigFloat::from_double(1.0, prec)) &&
                     refused(BigFloat::from_string("1", prec)) && refused(a.with_precision(prec)) &&
                     refused(a.add(a, prec)) && refused(a.subtract(a, prec)) &&
                     refused(a.multiply(a, prec)) && refused(a.divide(a, prec)) &&
                     refused(a.sqrt(prec)) && refused(bigfloat_sum(one, prec)) &&
                     refused(bigfloat_dot(one, one, prec)),
                 "accepted a precision below 1");
}

auto order(const BigFloat& a, const BigFloat& b) -> fuzz::Verdict {
    const auto x = value(a);
    const auto y = value(b);
    const auto expected = x < y ? std::strong_ordering::less
                          : y < x ? std::strong_ordering::greater
                                  : std::strong_ordering::equal;
    return holds((a <=> b) == expected && (a == b) == (x == y) && a.sign() == x.sign() &&
                     a.is_zero() == x.is_zero() && value(a.negate()) == integer(0).subtract(x) &&
                     a.negate().precision() == a.precision(),
                 "comparison or sign");
}

auto output(const BigFloat& a, std::int64_t places, std::int64_t shift) -> fuzz::Verdict {
    const auto x = value(a);
    const auto text = a.to_string(static_cast<std::size_t>(places));
    const auto scale = *integer(10).pow(places);
    const auto dot = text.find('.');
    const auto shown = dot == std::string::npos ? std::size_t{0} : text.size() - dot - 1;
    const auto rounded = BigRational::from_bigint(nearest_integer(x.multiply(scale)));
    if (shown != static_cast<std::size_t>(places) || decimal(text).multiply(scale) != rounded ||
        (rounded.is_zero() && text.starts_with('-'))) {
        return std::format("to_string gave {}", text);
    }
    // Shifted down to the subnormal range and below, where rounding twice would show.
    const auto unit = BigFloat::from_bigint(BigInt::from_i64(2).pow(1000), 4);
    auto small = a.divide(*unit, a.precision());
    small = small->divide(*BigFloat::from_bigint(
                              BigInt::from_i64(2).pow(static_cast<std::uint64_t>(shift)), 4),
                          a.precision());
    const auto tiny = x.multiply(two_to(-1000 - shift));
    return holds(a.to_double() == x.to_double() && small && small->to_double() == tiny.to_double(),
                 "to_double is not the nearest double");
}

auto reductions(const BigFloat& a, const BigFloat& b, const BigFloat& c, std::int64_t prec)
    -> fuzz::Verdict {
    const std::vector<BigFloat> u{a, b, c};
    const std::vector<BigFloat> v{c, a, b};
    // The contract: a left fold carried at prec + 8 bits, then rounded once.
    const auto work = prec + 8;
    auto sum = round_to(value(a), work);
    auto dot = BigRational{};
    auto other = v.begin();
    bool first = true;
    for (const BigFloat& x : u) {
        if (!std::exchange(first, false)) {
            sum = round_to(sum.add(value(x)), work);
        }
        dot = round_to(dot.add(round_to(value(x).multiply(value(*other++)), work)), work);
    }
    const std::vector<BigFloat> none;
    const auto mismatched = bigfloat_dot(u, none, prec);
    const auto empty = bigfloat_sum(none, prec);
    return first_of({is(bigfloat_sum(u, prec), sum, prec, "bigfloat_sum"),
                     is(bigfloat_dot(u, v, prec), dot, prec, "bigfloat_dot"),
                     holds(!mismatched && mismatched == std::unexpected(MathError::domain_error) && empty &&
                               empty->is_zero(),
                           "empty or mismatched")});
}

// A decimal literal reads as the rounding of its value; anything else is refused.
auto parsing(const std::string& text, std::int64_t prec) -> fuzz::Verdict {
    std::string_view rest{text};
    const auto digit = [](char c) { return c >= '0' && c <= '9'; };
    const auto sign = [&] {
        const bool negative = rest.starts_with('-');
        if (negative || rest.starts_with('+')) {
            rest.remove_prefix(1);
        }
        return negative;
    };
    const auto run = [&](std::string& into) {
        while (!rest.empty() && digit(rest.front())) {
            into += rest.front();
            rest.remove_prefix(1);
        }
    };
    const bool negative = sign();
    std::string digits;
    run(digits);
    const auto whole = digits.size();
    if (rest.starts_with('.')) {
        rest.remove_prefix(1);
        run(digits);
    }
    const auto places = static_cast<std::int64_t>(digits.size() - whole);
    bool good = !digits.empty();
    std::string exponent;
    bool down = false;
    if (rest.starts_with('e') || rest.starts_with('E')) {
        rest.remove_prefix(1);
        down = sign();
        run(exponent);
        good = good && !exponent.empty();
    }
    good = good && rest.empty();
    const auto r = BigFloat::from_string(text, prec);
    if (!good) {
        return holds(!r && (r == std::unexpected(MathError::syntax_error) ||
                            r == std::unexpected(MathError::overflow)),
                     "accepted a malformed number");
    }
    auto e = exponent.empty() ? BigInt{} : *BigInt::from_string(exponent);
    const auto p = (down ? e.negate() : e).subtract(BigInt::from_i64(places));
    const auto n = *BigInt::from_string(digits);
    if (!n.is_zero() && BigInt::from_i64(400) < p.abs()) {
        const bool refused = !r && r == std::unexpected(MathError::overflow);
        return holds(BigInt::from_i64(1 << 18) < p.abs() ? refused : r.has_value(),
                     "a large decimal exponent");
    }
    if (n.is_zero()) {
        return holds(r ? r->is_zero() : r == std::unexpected(MathError::overflow), "zero");
    }
    const auto magnitude = BigRational::from_bigint(n).multiply(
        *integer(10).pow(std::stoll(p.to_string())));
    return is(r, negative ? integer(0).subtract(magnitude) : magnitude, prec, "from_string");
}

// Values too far apart, or precisions too large, to be materialised are refused; comparison and
// the other operations still answer.
auto extremes(std::int64_t doublings, std::int64_t prec) -> fuzz::Verdict {
    auto big = *BigFloat::from_i64(2, 8);
    for (std::int64_t i = 0; i < doublings; ++i) {
        const auto next = big.multiply(big, 8);
        if (!next) {
            return holds(next == std::unexpected(MathError::overflow) && i >= 62, "squaring");
        }
        big = *next;
    }
    const auto one = *BigFloat::from_i64(1, 8);
    const auto tiny = one.divide(big, 8);
    const auto negative = big.negate();
    if (!tiny || !(one < big) || !(negative < one) || !(*tiny < one) || !(big == big) ||
        big.to_double() != std::numeric_limits<double>::infinity() || tiny->to_double() != 0.0) {
        return "comparison or conversion";
    }
    const auto o = MathError::overflow;
    const auto sum = big.add(one, 8);
    const auto huge_quotient = one.divide(*BigFloat::from_i64(3, 8), prec);
    const auto huge_root = BigFloat::from_i64(2, 8)->sqrt(prec);
    const auto product = big.multiply(*tiny, 8);
    return holds(!sum && sum.error() == o && !huge_quotient && huge_quotient.error() == o &&
                     !huge_root && huge_root.error() == o && product && *product == one,
                 "a value too large to form");
}

auto floats() -> fuzz::Domain<BigFloat> {
    return {.draw = [](fuzz::Source& s) {
        const auto prec = static_cast<std::int64_t>(1 + s.below(s.chance(0.5) ? 8 : 120));
        const auto n = s.chance(0.5) ? BigInt::from_i64(static_cast<std::int64_t>(s.below(65)) - 32)
                                     : fuzz::big_integers(4).draw(s);
        const auto base = *BigFloat::from_bigint(n, prec);
        const auto power = *BigFloat::from_bigint(BigInt::from_i64(2).pow(s.below(150)), 4);
        return s.chance(0.5) ? *base.multiply(power, prec) : *base.divide(power, prec);
    }};
}

// The parts of a number make it again, and m 2^e from any parts is what the exact number rounds to.
auto parts(const BigFloat& a, const BigInt& m, std::int64_t e, std::int64_t prec) -> fuzz::Verdict {
    if (value(a) != BigRational::from_bigint(a.mantissa()).multiply(two_to(a.exponent())) || (!a.is_zero() && a.mantissa().trailing_zeros() != 0)) {
        return "not the odd mantissa and its exponent";
    }
    if (BigFloat::from_parts(a.mantissa(), a.exponent(), a.precision()) != a) {
        return "the parts do not make the number";
    }
    const auto whole = BigFloat::from_bigint(m, prec);
    return holds(BigFloat::from_parts(m, e, prec).transform([](const BigFloat& v) { return value(v); }) == whole.transform([e](const BigFloat& v) { return value(v).multiply(two_to(e)); }), "m 2^e");
}

}  // namespace

auto main() -> int {
    const auto f = floats();
    const auto prec = fuzz::mixed(fuzz::integers(1, 6), fuzz::integers(1, 160), 0.6);
    const auto doubles = fuzz::mixed(
        fuzz::reals(-1e9, 1e9),
        fuzz::one_of(std::vector<double>{0.0, -0.0, 0.1, -2.5, 1e300, 5e-324,
                                         std::numeric_limits<double>::infinity(),
                                         std::numeric_limits<double>::quiet_NaN()}),
        0.3);
    const auto text = fuzz::mixed(
        fuzz::any_string(20),
        fuzz::one_of(std::vector<std::string>{
            "1e+-5", "1e", ".", "-", "+.5", "-.5e2", "5.", "1..2", "1e5.0", "1e390", "-7e-300",
            "1e1000000000000", "1e-1000000000000", "3e99999999999999999999", "0e99999999999",
            "0.1", "-12.625", "00012.3400E+05", " 1", "1 "}),
        0.5);
    return fuzz::Suite("fuzz: nimblecas.bigfloat", 500)
        .function("bigfloat_sum",
                  [](const std::vector<std::int64_t>& v, std::int64_t p) {
                      std::vector<BigFloat> xs;
                      for (const std::int64_t i : v) {
                          xs.push_back(*BigFloat::from_i64(i, 64));
                      }
                      return bigfloat_sum(xs, p);
                  },
                  fuzz::vectors_of(fuzz::coefficients(), 0, 5), prec)
        .function("bigfloat_dot",
                  [](const std::vector<std::int64_t>& v, std::int64_t p) {
                      std::vector<BigFloat> xs;
                      for (const std::int64_t i : v) {
                          xs.push_back(*BigFloat::from_i64(i, 64));
                      }
                      return bigfloat_dot(xs, xs, p);
                  },
                  fuzz::vectors_of(fuzz::coefficients(), 0, 5), prec)
        .law("arithmetic", arithmetic, f, f, prec)
        .law("root", root, f, prec)
        .law("construction", construction, fuzz::coefficients(), fuzz::big_integers(5), doubles,
             prec)
        .law("parts", parts, f, fuzz::big_integers(40), fuzz::integers(-300, 300), prec)
        .law("no_precision", no_precision, f,
             fuzz::one_of(std::vector<std::int64_t>{
                 0, -1, std::numeric_limits<std::int64_t>::min()}))
        .law("order", order, f, f)
        .law("output", output, f, fuzz::integers(0, 40), fuzz::integers(0, 90))
        .law("reductions", reductions, f, f, f, prec)
        .law("parsing", parsing, text, prec)
        .law("extremes", extremes, fuzz::integers(25, 70),
             fuzz::one_of(std::vector<std::int64_t>{
                 (std::int64_t{1} << 20) + 1, std::int64_t{1} << 40,
                 std::numeric_limits<std::int64_t>::max()}))
        .run();
}
