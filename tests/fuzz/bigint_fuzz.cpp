// Fuzz tests for nimblecas.bigint (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// BigInt has no reference to compare with, so each operation is pinned by the ring axioms, by
// its inverse, and by arithmetic modulo a prime, which a wrong carry cannot satisfy by accident.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

// v modulo a 31-bit prime, from the decimal digits: independent of BigInt's division.
constexpr std::uint64_t kPrime = 2147483647;
auto residue(const BigInt& v) -> std::uint64_t {
    std::uint64_t r = 0;
    for (const char c : v.abs().to_string()) {
        r = (r * 10 + static_cast<std::uint64_t>(c - '0')) % kPrime;
    }
    return v.is_negative() && r != 0 ? kPrime - r : r;
}

auto ring_axioms(const BigInt& a, const BigInt& b, const BigInt& c) -> fuzz::Verdict {
    if (a.add(b) != b.add(a) || a.multiply(b) != b.multiply(a)) {
        return "not commutative";
    }
    if (a.multiply(b.add(c)) != a.multiply(b).add(a.multiply(c))) {
        return "not distributive";
    }
    return holds(a.subtract(b).add(b) == a && a.add(a.negate()).is_zero(), "not invertible");
}
auto agrees_modulo_a_prime(const BigInt& a, const BigInt& b) -> fuzz::Verdict {
    const std::uint64_t x = residue(a);
    const std::uint64_t y = residue(b);
    if (residue(a.add(b)) != (x + y) % kPrime) {
        return "sum";
    }
    if (residue(a.subtract(b)) != (x + kPrime - y) % kPrime) {
        return "difference";
    }
    return holds(residue(a.multiply(b)) == x * y % kPrime, "product");
}
auto division(const BigInt& a, const BigInt& b) -> fuzz::Verdict {
    const auto both = a.divmod(b);
    const auto q = a.divide(b);
    const auto r = a.mod(b);
    if (b.is_zero()) {
        return holds(!both && !q && !r && both == std::unexpected(MathError::division_by_zero) &&
                         q.error() == both.error() && r.error() == both.error(),
                     "division by zero is not refused");
    }
    if (!both || !q || !r) {
        return "refused a nonzero divisor";
    }
    if (*q != both->first || *r != both->second) {
        return "divide and mod differ from divmod";
    }
    return holds(q->multiply(b).add(*r) == a && r->abs() < b.abs() &&
                     (r->is_zero() || r->sign() == a.sign()),
                 "a != q b + r with |r| < |b| and the sign of a");
}
auto exact_division(const BigInt& a, const BigInt& b) -> fuzz::Verdict {
    const auto q = a.multiply(b).divide(b);
    return b.is_zero() ? fuzz::skip() : holds(q && *q == a, "(a b) / b != a");
}
auto text_round_trip(const BigInt& a) -> fuzz::Verdict {
    const auto back = BigInt::from_string(a.to_string());
    return holds(back && *back == a, "from_string(to_string(a)) != a");
}
auto limbs_round_trip(const BigInt& a) -> fuzz::Verdict {
    const auto limbs = a.limbs();
    BigInt value;
    for (const std::uint32_t limb : limbs | std::views::reverse) {
        value = value.multiply(BigInt::from_i64(std::int64_t{1} << 32)).add(BigInt::from_u64(limb));
    }
    auto padded = limbs;
    padded.resize(limbs.size() + 2);
    return holds(value == a.abs() && (limbs.empty() || limbs.back() != 0) && BigInt::from_limbs(limbs, a.is_negative()) == a &&
                     BigInt::from_limbs(padded, a.is_negative()) == a && BigInt::from_limbs({0}, true) == BigInt{},
                 "limbs and from_limbs disagree with the value");
}
auto machine_integers(std::int64_t s) -> fuzz::Verdict {
    const auto u = static_cast<std::uint64_t>(s);
    return holds(BigInt::from_i64(s).to_string() == std::to_string(s) &&
                     BigInt::from_u64(u).to_string() == std::to_string(u),
                 "a machine integer changed");
}
auto as_machine_integer(const BigInt& a) -> fuzz::Verdict {
    const bool in_u64 = !a.is_negative() && a.to_string().size() <= 20 && a < big(2).pow(64);
    const bool in_i64 = a >= big(std::numeric_limits<std::int64_t>::min()) && a <= big(std::numeric_limits<std::int64_t>::max());
    const auto u = a.to_u64();
    const auto i = a.to_i64();
    return holds(u.has_value() == in_u64 && (!u || BigInt::from_u64(*u) == a) && i.has_value() == in_i64 && (!i || big(*i) == a),
                 "to_u64 or to_i64");
}
auto order(const BigInt& a, const BigInt& b) -> fuzz::Verdict {
    const int s = a.subtract(b).sign();
    return holds((a < b) == (s < 0) && (a == b) == (s == 0) && a.is_zero() == (a.sign() == 0) &&
                     a.is_negative() == (a.sign() < 0) && a.abs().sign() == std::abs(a.sign()),
                 "order, sign and subtraction disagree");
}
auto powers(const BigInt& a, std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    const auto p = a.pow(static_cast<std::uint64_t>(m));
    const auto q = a.pow(static_cast<std::uint64_t>(n));
    return holds(p.multiply(q) == a.pow(static_cast<std::uint64_t>(m + n)), "a^m a^n != a^(m+n)");
}
auto greatest_common_divisor(const BigInt& a, const BigInt& b, const BigInt& c) -> fuzz::Verdict {
    const auto g = BigInt::gcd(a, b);
    if (g.is_zero()) {
        return holds(a.is_zero() && b.is_zero(), "gcd is 0");
    }
    if (g.is_negative() || !a.mod(g)->is_zero() || !b.mod(g)->is_zero()) {
        return "gcd does not divide";
    }
    // gcd(a c, b c) = |c| gcd(a, b): it is the greatest, not only a common divisor.
    return holds(BigInt::gcd(a.multiply(c), b.multiply(c)) == g.multiply(c.abs()), "not greatest");
}
// Against Euclid's algorithm one division at a time; the greatest quotients come from near multiples.
auto gcd_step_by_step(const BigInt& a, const BigInt& b, const BigInt& c, const BigInt& near) -> fuzz::Verdict {
    const std::array pairs{std::pair{a.multiply(c), b.multiply(c)}, std::pair{a.multiply(b).add(near), b}, std::pair{a, a.add(near)}};
    for (const auto& [u, v] : pairs) {
        BigInt x = u.abs();
        BigInt y = v.abs();
        while (!y.is_zero()) {
            x = std::exchange(y, x.mod(y).value_or(BigInt{}));
        }
        if (BigInt::gcd(u, v) != x || BigInt::gcd(v, u) != x) {
            return "not the result of Euclid's algorithm";
        }
    }
    return fuzz::pass();
}
// Numbers of at most two limbs are computed as machine words. Times 2^96 the same numbers are not,
// and the results have to correspond.
auto words_agree_with_limbs(const BigInt& a, const BigInt& b) -> fuzz::Verdict {
    const BigInt k = big(2).pow(96);
    const BigInt ak = a.multiply(k);
    const BigInt bk = b.multiply(k);
    const auto small = a.divmod(b);
    const auto large = ak.divmod(bk);
    const bool divided = small ? large && small->first == large->first && small->second.multiply(k) == large->second
                               : !large && b.is_zero();
    return holds(divided && a.add(b).multiply(k) == ak.add(bk) && a.subtract(b).multiply(k) == ak.subtract(bk) &&
                     a.multiply(b).multiply(k) == ak.multiply(b) && BigInt::gcd(a, b).multiply(k) == BigInt::gcd(ak, bk) &&
                     (a <=> b) == (ak <=> bk),
                 "a word and a wide number disagree");
}
// Shifts against products and quotients with a power of 2.
auto shifts(const BigInt& a, std::int64_t n) -> fuzz::Verdict {
    const auto by = static_cast<std::uint64_t>(n);
    const BigInt power = big(2).pow(by);
    const BigInt size = a.abs();
    const bool length = a.is_zero() ? a.bit_length() == 0 && a.trailing_zeros() == 0
                                    : size < big(2).pow(static_cast<std::uint64_t>(a.bit_length())) && size >= big(2).pow(static_cast<std::uint64_t>(a.bit_length() - 1)) &&
                                          a.shifted_right(static_cast<std::uint64_t>(a.trailing_zeros())).mod(big(2)) != BigInt{} &&
                                          a.shifted_right(static_cast<std::uint64_t>(a.trailing_zeros())).shifted_left(static_cast<std::uint64_t>(a.trailing_zeros())) == a;
    return holds(a.shifted_left(by) == a.multiply(power) && a.shifted_right(by) == a.divide(power) && length, "a shift or a length");
}
auto modular_power(const BigInt& a, std::int64_t e, const BigInt& m) -> fuzz::Verdict {
    const auto r = a.modpow(big(e), m);
    if (e < 0 || m.sign() <= 0) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "accepted a bad argument");
    }
    if (!r) {
        return "refused";
    }
    const auto plain = a.pow(static_cast<std::uint64_t>(e)).subtract(*r).mod(m);
    return holds(!r->is_negative() && *r < m && plain && plain->is_zero(), "a^e mod m");
}

// Long exponents and every width of modulus, against products with a division for every step.
auto long_modular_power(const BigInt& a, const BigInt& exponent, const BigInt& m, std::int64_t digits) -> fuzz::Verdict {
    const BigInt modulus = m.abs().mod(big(10).pow(static_cast<std::uint64_t>(digits))).value_or(BigInt{});
    if (modulus.is_zero()) {
        return fuzz::skip();
    }
    const BigInt base = a.abs();
    BigInt expected = big(1).mod(modulus).value_or(BigInt{});
    std::ranges::for_each(exponent.abs().to_string(), [&](char digit) {
        // Horner: x^(10 q + d) = (x^q)^10 x^d.
        const BigInt next = expected.pow(10).multiply(base.pow(static_cast<std::uint64_t>(digit - '0')));
        expected = next.mod(modulus).value_or(BigInt{});
    });
    return holds(base.modpow(exponent.abs(), modulus) == expected, "a long power mod m");
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto any = Arbitrary<BigInt>::make();
    const auto wide = fuzz::big_integers(400);
    const auto words = fuzz::big_integers(20);
    return fuzz::Suite("fuzz: nimblecas.bigint", 1500)
        .function("from_string", [](const std::string& s) { return BigInt::from_string(s); },
                  fuzz::any_string(12))
        .law("ring_axioms", ring_axioms, any, any, any)
        .law("agrees_modulo_a_prime", agrees_modulo_a_prime, wide, wide)
        .law("division", division, wide, any)
        .law("exact_division", exact_division, wide, wide)
        .law("text_round_trip", text_round_trip, wide)
        .law("shifts", shifts, wide, fuzz::integers(0, 300))
        .law("shifts of a word", shifts, words, fuzz::integers(0, 70))
        .law("limbs_round_trip", limbs_round_trip, wide)
        .law("machine_integers", machine_integers, Arbitrary<std::int64_t>::make())
        .law("as_machine_integer", as_machine_integer, words)
        .law("order", order, any, any)
        .law("powers", powers, any, fuzz::integers(0, 20), fuzz::integers(0, 20))
        .law("greatest_common_divisor", greatest_common_divisor, any, any, any)
        .law("gcd_step_by_step", gcd_step_by_step, fuzz::big_integers(150), fuzz::big_integers(150), any, words)
        .law("words_agree_with_limbs", words_agree_with_limbs, words, words)
        .law("modular_power", modular_power, any, fuzz::integers(-2, 30), any)
        .law("long_modular_power", long_modular_power, any, fuzz::big_integers(40), wide, fuzz::integers(1, 400))
        .run();
}
