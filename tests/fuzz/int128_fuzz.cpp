// Fuzz tests for nimblecas.int128 (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is BigInt and BigRational arithmetic, so "overflow" can be held to mean that
// the true value does not fit.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.int128;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

const BigInt kLimit = BigInt::from_i64(2).pow(127);

auto fits(const BigInt& v) -> bool { return v < kLimit && !(v < kLimit.negate()); }

// -2^127 is outside what Rational128 holds in either part.
auto part_fits(const BigInt& v) -> bool { return v.abs() < kLimit; }

auto widen(Int128 v) -> BigInt {
    const auto word = BigInt::from_i64(2).pow(64);
    const auto bits = static_cast<unsigned __int128>(v);
    const auto out = BigInt::from_u64(static_cast<std::uint64_t>(bits >> 64U))
                         .multiply(word)
                         .add(BigInt::from_u64(static_cast<std::uint64_t>(bits)));
    return v < 0 ? out.subtract(word.multiply(word)) : out;
}

auto widen(const Rational128& r) -> BigRational {
    return *BigRational::make(widen(r.numerator()), widen(r.denominator()));
}

auto same(const Result<Int128>& r, const BigInt& truth) -> bool {
    return fits(truth) ? r && widen(*r) == truth : !r && r == std::unexpected(MathError::overflow);
}

auto integers(Int128 a, Int128 b) -> fuzz::Verdict {
    const auto x = widen(a);
    const auto y = widen(b);
    if (!same(checked_add(a, b), x.add(y)) || !same(checked_sub(a, b), x.subtract(y)) ||
        !same(checked_mul(a, b), x.multiply(y))) {
        return "checked arithmetic";
    }
    const auto text = int128_to_string(a);
    const auto back = int128_from_string(text);
    return holds(text == x.to_string() && back && *back == a, "text of a value");
}

auto parsing(const std::string& text) -> fuzz::Verdict {
    std::string_view digits{text};
    const bool negative = digits.starts_with('-');
    if (negative || digits.starts_with('+')) {
        digits.remove_prefix(1);
    }
    const bool good = !digits.empty() && std::ranges::all_of(digits, [](char c) {
        return c >= '0' && c <= '9';
    });
    const auto r = int128_from_string(text);
    if (!good) {
        return holds(!r && r == std::unexpected(MathError::syntax_error), "accepted a malformed number");
    }
    const auto value = *BigInt::from_string(digits);
    return holds(same(r, negative ? value.negate() : value), "parsed to the wrong value");
}

auto narrow(std::int64_t v) -> fuzz::Verdict {
    const auto truth = BigInt::from_i64(v);
    const auto r = Rational128::from_int(v);
    return holds(widen(int128_from_i64(v)) == truth && widen(r.numerator()) == truth &&
                     r.denominator() == 1 && r.is_integer() && r.is_zero() == (v == 0),
                 "widening");
}

auto construction(Int128 n, Int128 d) -> fuzz::Verdict {
    const auto r = Rational128::make(n, d);
    if (d == 0) {
        return holds(!r && r == std::unexpected(MathError::division_by_zero), "a zero denominator");
    }
    if (!part_fits(widen(n)) || !part_fits(widen(d))) {
        return holds(!r && r == std::unexpected(MathError::overflow), "accepted -2^127");
    }
    const auto truth = *BigRational::make(widen(n), widen(d));
    return holds(r && widen(r->numerator()) == truth.numerator() &&
                     widen(r->denominator()) == truth.denominator(),
                 "not the reduced fraction");
}

// `loose` allows the one documented false overflow: the sum before its final reduction.
auto is(const Result<Rational128>& r, const BigRational& truth, bool loose,
        std::string_view name) -> fuzz::Verdict {
    const bool representable =
        part_fits(truth.numerator()) && part_fits(truth.denominator());
    if (!r) {
        return holds(r == std::unexpected(MathError::overflow) && (!representable || loose),
                     std::format("{}: refused a value that fits", name));
    }
    return holds(representable && widen(r->numerator()) == truth.numerator() &&
                     widen(r->denominator()) == truth.denominator(),
                 std::format("{}: wrong value", name));
}

auto field(const Rational128& a, const Rational128& b) -> fuzz::Verdict {
    const auto x = widen(a);
    const auto y = widen(b);
    const auto zero = BigRational{};
    const auto g = BigInt::gcd(x.denominator(), y.denominator());
    const auto cross = [&](const BigInt& left, const BigInt& right) {
        const auto first = left.multiply(y.denominator().divmod(g)->first);
        const auto second = right.multiply(x.denominator().divmod(g)->first);
        return !part_fits(first) || !part_fits(second) || !part_fits(first.add(second));
    };
    for (const auto& verdict :
         {is(a.add(b), x.add(y), cross(x.numerator(), y.numerator()), "add"),
          is(a.subtract(b), x.subtract(y), cross(x.numerator(), y.numerator().negate()),
             "subtract"),
          is(a.multiply(b), x.multiply(y), false, "multiply"),
          is(a.negate(), zero.subtract(x), false, "negate")}) {
        if (verdict) {
            return verdict;
        }
    }
    const auto text = a.to_string();
    const auto expected = x.denominator() == BigInt::from_i64(1)
                              ? x.numerator().to_string()
                              : x.numerator().to_string() + "/" + x.denominator().to_string();
    if (text != expected || (a == b) != (x == y)) {
        return "text or equality";
    }
    const auto quotient = a.divide(b);
    if (b.is_zero()) {
        const auto inverse = b.reciprocal();
        return holds(!quotient && !inverse && quotient == std::unexpected(MathError::division_by_zero) &&
                         inverse == std::unexpected(MathError::division_by_zero),
                     "divided by zero");
    }
    for (const auto& verdict : {is(quotient, *x.divide(y), false, "divide"),
                                is(b.reciprocal(), *y.reciprocal(), false, "reciprocal")}) {
        if (verdict) {
            return verdict;
        }
    }
    return fuzz::pass();
}

auto int128s() -> fuzz::Domain<Int128> {
    return {.draw =
                [](fuzz::Source& s) -> Int128 {
                    const auto top = static_cast<Int128>(
                        (static_cast<unsigned __int128>(1) << 127U) - 1);
                    const auto edges = std::to_array<Int128>(
                        {0, 1, -1, top, -top, -top - 1, top - 1, Int128{1} << 64,
                         Int128{1} << 126});
                    if (s.chance(0.25)) {
                        return edges.at(s.below(edges.size()));
                    }
                    const unsigned __int128 bits =
                        (static_cast<unsigned __int128>(s.below(~std::uint64_t{0})) << 64U) |
                        s.below(~std::uint64_t{0});
                    // Any size from a few bits to all 128, with the sign kept.
                    return static_cast<Int128>(bits) >> s.below(127);
                },
            .simpler =
                [](const Int128& v) {
                    return v == 0 ? std::vector<Int128>{} : std::vector<Int128>{0, v / 2};
                }};
}

}  // namespace

auto main() -> int {
    const auto v = int128s();
    const fuzz::Domain<Rational128> r{.draw = [v](fuzz::Source& s) {
        // Small and shared denominators too, so that sums and products often fit.
        const Int128 shared = Int128{1} << s.below(120);
        const auto n = v.draw(s);
        const auto d = s.chance(0.3) ? shared : v.draw(s);
        return Rational128::make(n, d).value_or(Rational128::from_int(1));
    }};
    const auto text = fuzz::mixed(
        fuzz::any_string(45),
        fuzz::mapped(v, [](const Int128& x) { return int128_to_string(x); }), 0.4);
    const auto near_limit = fuzz::one_of(std::vector<std::string>{
        "170141183460469231731687303715884105727", "170141183460469231731687303715884105728",
        "-170141183460469231731687303715884105728", "-170141183460469231731687303715884105729",
        "+0001", "+", "-", "", "1 ", "--1", "+-1"});
    return fuzz::Suite("fuzz: nimblecas.int128", 3000)
        .function("int128_to_string", int128_to_string, v)
        .function("int128_from_string",
                  [](const std::string& s) { return int128_from_string(s); }, text)
        .function("int128_from_i64", int128_from_i64, fuzz::coefficients())
        .function("checked_add", checked_add, v, v)
        .function("checked_sub", checked_sub, v, v)
        .function("checked_mul", checked_mul, v, v)
        .law("integers", integers, v, v)
        .law("parsing", parsing, fuzz::mixed(text, near_limit, 0.3))
        .law("narrow", narrow, fuzz::coefficients())
        .law("construction", construction, v, v)
        .law("field", field, r, r)
        .run();
}
