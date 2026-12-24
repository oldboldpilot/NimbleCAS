// Fuzz tests for nimblecas.bigrational (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is BigInt: a fraction is right when it cross-multiplies to the right value and is
// in lowest terms. to_double() is checked against the exact distance to the neighbouring doubles.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

// `r` is num/den (den != 0) in lowest terms with a positive denominator.
auto is_fraction(const BigRational& r, const BigInt& num, const BigInt& den) -> bool {
    return r.denominator().sign() > 0 &&
           BigInt::gcd(r.numerator(), r.denominator()) == integer(1) &&
           r.numerator().multiply(den) == num.multiply(r.denominator());
}

auto construction(const BigInt& n, const BigInt& d) -> fuzz::Verdict {
    const auto r = BigRational::make(n, d);
    if (d.is_zero()) {
        return holds(!r && r == std::unexpected(MathError::division_by_zero), "accepted a zero denominator");
    }
    return holds(r && is_fraction(*r, n, d) && r->is_zero() == n.is_zero() &&
                     r->sign() == n.sign() * d.sign() &&
                     r->is_integer() == n.mod(d)->is_zero(),
                 "not n/d in lowest terms");
}

auto from_integers(const BigInt& n, std::int64_t v) -> fuzz::Verdict {
    return holds(is_fraction(BigRational::from_bigint(n), n, integer(1)) &&
                     is_fraction(BigRational::from_int(v), integer(v), integer(1)),
                 "not n/1");
}

auto arithmetic(const BigRational& a, const BigRational& b) -> fuzz::Verdict {
    const auto& p = a.numerator();
    const auto& q = a.denominator();
    const auto& r = b.numerator();
    const auto& s = b.denominator();
    const auto qs = q.multiply(s);
    if (!is_fraction(a.add(b), p.multiply(s).add(r.multiply(q)), qs)) {
        return "add";
    }
    if (!is_fraction(a.subtract(b), p.multiply(s).subtract(r.multiply(q)), qs)) {
        return "subtract";
    }
    if (!is_fraction(a.multiply(b), p.multiply(r), qs)) {
        return "multiply";
    }
    if (!is_fraction(a.negate(), p.negate(), q)) {
        return "negate";
    }
    const auto quotient = a.divide(b);
    const auto inverse = b.reciprocal();
    if (b.is_zero()) {
        return holds(!quotient && !inverse && quotient == std::unexpected(MathError::division_by_zero),
                     "divided by zero");
    }
    if (!quotient || !inverse || !is_fraction(*quotient, p.multiply(s), q.multiply(r)) ||
        !is_fraction(*inverse, s, r)) {
        return "divide";
    }
    const auto expected = p.multiply(s) <=> r.multiply(q);
    return holds((a <=> b) == expected && (a == b) == (expected == 0), "ordered wrongly");
}

auto text(const BigRational& a) -> fuzz::Verdict {
    const auto written = a.to_string();
    const auto back = BigRational::from_string(written);
    const auto expected = a.is_integer()
                              ? a.numerator().to_string()
                              : a.numerator().to_string() + "/" + a.denominator().to_string();
    return holds(written == expected && back && *back == a, "does not survive text");
}

// Any text is either refused or read as the fraction it spells.
auto parsing(const std::string& s) -> fuzz::Verdict {
    const auto r = BigRational::from_string(s);
    const auto slash = s.find('/');
    const auto num = BigInt::from_string(std::string_view{s}.substr(0, slash));
    const auto den = slash == std::string::npos
                         ? Result<BigInt>{integer(1)}
                         : BigInt::from_string(std::string_view{s}.substr(slash + 1));
    if (!num || !den || den->is_zero()) {
        return holds(!r, "accepted a malformed fraction");
    }
    return holds(r && is_fraction(*r, *num, *den), "misread");
}

auto powers(const BigRational& a, std::int64_t e) -> fuzz::Verdict {
    const auto r = a.pow(e);
    if (e < 0 && a.is_zero()) {
        return holds(!r && r == std::unexpected(MathError::division_by_zero), "inverted zero");
    }
    BigRational product = BigRational::from_int(1);
    for (std::int64_t i = 0; i < std::abs(e); ++i) {
        product = product.multiply(a);
    }
    const auto expected = e < 0 ? product.reciprocal() : Result<BigRational>{product};
    return holds(r && expected && *r == *expected, "not the repeated product");
}

// Exponents too large to loop over: 0, 1 and -1 have a value, everything else must be refused.
auto huge_powers(const BigRational& a, std::int64_t e) -> fuzz::Verdict {
    const auto r = a.pow(e);
    const bool unit = a.is_integer() && (a.numerator().abs() == integer(1));
    if (a.is_zero()) {
        return holds(e < 0 ? !r : r && r->is_zero(), "power of zero");
    }
    if (unit) {
        const bool odd = (e % 2) != 0;
        return holds(r && *r == (odd ? a : BigRational::from_int(1)), "power of a unit");
    }
    return holds(!r && r == std::unexpected(MathError::overflow), "a power that cannot be held");
}

// The exact value of a finite double.
auto exact_value(double v) -> BigRational {
    int exponent = 0;
    const double mantissa = std::frexp(v, &exponent);
    const auto bits = static_cast<std::int64_t>(std::ldexp(mantissa, 53));
    exponent -= 53;
    const auto scale = integer(2).pow(static_cast<std::uint64_t>(std::abs(exponent)));
    return exponent >= 0 ? BigRational::from_bigint(integer(bits).multiply(scale))
                         : *BigRational::make(integer(bits), scale);
}

auto distance(const BigRational& a, const BigRational& b) -> BigRational {
    const auto d = a.subtract(b);
    return d.sign() < 0 ? d.negate() : d;
}

// to_double() is the nearest double: no neighbour is closer. Past the largest finite double the
// value rounds to infinity from the midpoint to 2^1024.
auto nearest_double(const BigRational& a, std::int64_t tens) -> fuzz::Verdict {
    const auto scale = BigRational::from_int(10).pow(tens);
    const auto x = a.multiply(*scale);
    const double d = x.to_double();
    const auto two = BigRational::from_int(2);
    const auto limit = two.pow(1024)->subtract(*two.pow(970));
    const auto magnitude = x.sign() < 0 ? x.negate() : x;
    if (std::isnan(d)) {
        return "not a number";
    }
    if (magnitude >= limit) {
        return holds(std::isinf(d) && (d > 0) == (x.sign() > 0), "should be infinite");
    }
    if (std::isinf(d)) {
        return "infinite for a finite value";
    }
    const auto error = distance(x, exact_value(d));
    for (const double toward : {-std::numeric_limits<double>::infinity(),
                                std::numeric_limits<double>::infinity()}) {
        const double next = std::nextafter(d, toward);
        if (std::isfinite(next) && distance(x, exact_value(next)) < error) {
            return std::format("{} is not the nearest double", d);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto a = Arbitrary<BigRational>::make();
    const auto n = fuzz::big_integers(60);
    const auto huge = fuzz::one_of(std::vector<std::int64_t>{
        std::numeric_limits<std::int64_t>::min(), std::numeric_limits<std::int64_t>::max(),
        (std::int64_t{1} << 40), -(std::int64_t{1} << 40) - 1});
    return fuzz::Suite("fuzz: nimblecas.bigrational", 1500)
        .law("construction", construction, n, n)
        .law("from_integers", from_integers, n, Arbitrary<std::int64_t>::make())
        .law("arithmetic", arithmetic, a, a)
        .law("text", text, a)
        .law("parsing", parsing,
             fuzz::mixed(fuzz::any_string(12),
                         fuzz::mapped(fuzz::vectors_of(fuzz::integers(-30, 30), 1, 3),
                                      [](const std::vector<std::int64_t>& v) {
                                          std::string s;
                                          for (const std::int64_t x : v) {
                                              s += (s.empty() ? "" : "/") + std::to_string(x);
                                          }
                                          return s;
                                      }),
                         0.5))
        .law("powers", powers, fuzz::big_rationals(12), fuzz::integers(-12, 12))
        .law("huge_powers", huge_powers, fuzz::big_rationals(3), huge)
        .law("nearest_double", nearest_double, a, fuzz::integers(-345, 345))
        .run();
}
