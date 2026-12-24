// Fuzz tests for nimblecas.complex (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is the same arithmetic on pairs of BigRational, which cannot overflow.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.complex;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.fuzz_exact.rational;
import nimblecas.ratpoly.rational;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto widen(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}

struct Pair {
    BigRational re;
    BigRational im;
};

auto is_small(const Rational& r) -> bool {
    return r.numerator() > -1000 && r.numerator() < 1000 && r.denominator() < 1000;
}

auto is(const Result<Complex>& r, const Pair& expected, bool small) -> fuzz::Verdict {
    if (!r) {
        return !small && r == std::unexpected(MathError::overflow)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused: {}", to_string_view(r.error()))};
    }
    return holds(widen(r->real()) == expected.re && widen(r->imag()) == expected.im,
                 std::format("{} is wrong", r->to_string()));
}

auto arithmetic(const Rational& a, const Rational& b, const Rational& c, const Rational& d)
    -> fuzz::Verdict {
    const auto z = Complex::make(a, b);
    const auto w = Complex::make(c, d);
    const auto p = widen(a);
    const auto q = widen(b);
    const auto r = widen(c);
    const auto s = widen(d);
    const bool small = is_small(a) && is_small(b) && is_small(c) && is_small(d);
    const auto zero = BigRational{};
    for (const auto& verdict :
         {is(z.add(w), {p.add(r), q.add(s)}, small),
          is(z.subtract(w), {p.subtract(r), q.subtract(s)}, small),
          is(z.multiply(w),
             {p.multiply(r).subtract(q.multiply(s)), p.multiply(s).add(q.multiply(r))}, small),
          is(z.negate(), {zero.subtract(p), zero.subtract(q)}, small),
          is(z.conjugate(), {p, zero.subtract(q)}, small)}) {
        if (verdict && *verdict != fuzz::Suite::kSkipped) {
            return verdict;
        }
    }
    const auto norm = z.norm_squared();
    const auto squared = p.multiply(p).add(q.multiply(q));
    if (norm ? !(widen(*norm) == squared) : small || norm.error() != MathError::overflow) {
        return "norm_squared";
    }
    const auto quotient = z.divide(w);
    const auto inverse = w.reciprocal();
    if (w.is_zero()) {
        return holds(!quotient && !inverse && quotient == std::unexpected(MathError::division_by_zero) &&
                         inverse == std::unexpected(MathError::division_by_zero),
                     "divided by zero");
    }
    const auto bottom = r.multiply(r).add(s.multiply(s));
    const auto over = [&](const BigRational& x) { return *x.divide(bottom); };
    for (const auto& verdict :
         {is(quotient,
             {over(p.multiply(r).add(q.multiply(s))), over(q.multiply(r).subtract(p.multiply(s)))},
             small),
          is(inverse, {over(r), over(zero.subtract(s))}, small)}) {
        if (verdict && *verdict != fuzz::Suite::kSkipped) {
            return verdict;
        }
    }
    return fuzz::pass();
}

auto parts(const Rational& a, const Rational& b, std::int64_t v) -> fuzz::Verdict {
    const auto z = Complex::make(a, b);
    return holds(z.real() == a && z.imag() == b && z.is_real() == b.is_zero() &&
                     z.is_imaginary() == a.is_zero() &&
                     z.is_zero() == (a.is_zero() && b.is_zero()) &&
                     Complex::from_real(a) == Complex::make(a, Rational{}) &&
                     Complex::from_int(v) == Complex::make(Rational::from_int(v), Rational{}) &&
                     Complex::i() == Complex::make(Rational{}, Rational::from_int(1)) &&
                     (z == Complex::make(b, a)) == (a == b),
                 "a part");
}

auto text(const Rational& a, const Rational& b) -> fuzz::Verdict {
    const auto re = widen(a);
    const auto im = widen(b);
    const auto magnitude = im.sign() < 0 ? im.negate() : im;
    const bool unit = magnitude == BigRational::from_int(1);
    const auto term = (unit ? std::string{} : magnitude.to_string()) + "i";
    std::string expected;
    if (im.is_zero()) {
        expected = re.to_string();
    } else if (re.is_zero()) {
        expected = (im.sign() < 0 ? "-" : "") + term;
    } else {
        expected = re.to_string() + (im.sign() < 0 ? " - " : " + ") + term;
    }
    const auto found = Complex::make(a, b).to_string();
    return holds(found == expected, std::format("{} instead of {}", found, expected));
}

}  // namespace

auto main() -> int {
    const auto limit = std::numeric_limits<std::int64_t>::min();
    const auto r = fuzz::mixed(
        fuzz::rationals(),
        fuzz::one_of(std::vector<Rational>{Rational::from_int(limit), Rational::from_int(1),
                                           Rational::from_int(-1), Rational{}}),
        0.2);
    return fuzz::Suite("fuzz: nimblecas.complex", 2000)
        .law("arithmetic", arithmetic, r, r, r, r)
        .law("parts", parts, r, r, fuzz::coefficients())
        .law("text", text, r, r)
        .run();
}
