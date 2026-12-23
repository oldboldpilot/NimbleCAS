// Rational roots and Sturm real-root isolation -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.roots;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

namespace nimblecas {
namespace {

[[nodiscard]] auto big(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// Bits of |v|, to within a few: cheap against the arithmetic it guards.
[[nodiscard]] auto bits(const BigInt& v) -> std::size_t { return v.to_string().size() * 10 / 3; }

[[nodiscard]] auto within_budget(const BigRationalPoly& p) -> bool {
    if (p.degree() > kMaxRootDegree) {
        return false;
    }
    std::size_t total = 0;
    for (const BigRational& c : p.coefficients()) {
        total += bits(c.numerator()) + bits(c.denominator());
    }
    return total <= kMaxRootBits;
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    auto p = BigRationalPoly::constant(v).to_ratpoly();
    if (!p) {
        return make_error<Rational>(p.error());
    }
    return p->coefficient(0);
}

// floor(v): the denominator is positive, and the quotient truncates towards zero.
[[nodiscard]] auto floor_of(const BigRational& v) -> Result<BigInt> {
    auto qr = v.numerator().divmod(v.denominator());
    if (!qr) {
        return make_error<BigInt>(qr.error());
    }
    auto [q, r] = *std::move(qr);
    return r.is_negative() ? q.subtract(BigInt::from_u64(1)) : q;
}

// A positive multiple of q with integer coefficients and no common factor: it has the signs of q,
// and evaluating it needs no gcd at every step.
using Integers = std::vector<BigInt>;

[[nodiscard]] auto primitive(const BigRationalPoly& q) -> Result<Integers> {
    BigInt lcm = BigInt::from_u64(1);
    for (const BigRational& c : q.coefficients()) {
        auto next = lcm.multiply(c.denominator()).divide(BigInt::gcd(lcm, c.denominator()));
        if (!next) {
            return make_error<Integers>(next.error());
        }
        lcm = *std::move(next);
    }
    Integers out;
    BigInt common;
    for (const BigRational& c : q.coefficients()) {
        auto factor = lcm.divide(c.denominator());
        if (!factor) {
            return make_error<Integers>(factor.error());
        }
        out.push_back(c.numerator().multiply(*factor));
        common = BigInt::gcd(common, out.back());
    }
    for (BigInt& c : out) {
        auto reduced = c.divide(common);
        if (!reduced) {
            return make_error<Integers>(reduced.error());
        }
        c = *std::move(reduced);
    }
    return out;
}

// The sign of q(x): that of sum c_i n^i d^(deg-i) for x = n/d, d > 0.
[[nodiscard]] auto sign_at(const Integers& q, const BigRational& x) -> int {
    BigInt value;
    BigInt power = BigInt::from_u64(1);
    for (const BigInt& c : q | std::views::reverse) {
        value = value.multiply(x.numerator()).add(c.multiply(power));
        power = power.multiply(x.denominator());
    }
    return value.sign();
}

[[nodiscard]] auto primitives(const std::vector<BigRationalPoly>& seq)
    -> Result<std::vector<Integers>> {
    std::vector<Integers> out;
    for (const BigRationalPoly& q : seq) {
        auto p = primitive(q);
        if (!p) {
            return make_error<std::vector<Integers>>(p.error());
        }
        out.push_back(*std::move(p));
    }
    return out;
}

// Sign variations of the sequence at x, zeros ignored.
[[nodiscard]] auto variations(const std::vector<Integers>& seq, const BigRational& x)
    -> std::size_t {
    std::size_t changes = 0;
    int last = 0;
    for (const Integers& q : seq) {
        const int s = sign_at(q, x);
        if (s == 0) {
            continue;
        }
        if (last != 0 && s != last) {
            ++changes;
        }
        last = s;
    }
    return changes;
}

// Sturm: the number of distinct roots in (a, b].
[[nodiscard]] auto count_with(const std::vector<Integers>& seq, const BigRational& a,
                              const BigRational& b) -> std::size_t {
    return variations(seq, a) - variations(seq, b);
}

// Cauchy bound: every root lies in (-B, B) with B = 1 + max |a_i / a_n|.
[[nodiscard]] auto cauchy_bound(const BigRationalPoly& p) -> Result<BigRational> {
    const BigRational lead = p.leading_coefficient();
    BigRational m = big(0);
    for (std::int64_t i = 0; i < p.degree(); ++i) {
        auto r = p.coefficient(static_cast<std::size_t>(i)).divide(lead);
        if (!r) {
            return r;
        }
        const BigRational a = r->sign() < 0 ? r->negate() : *r;
        if (a > m) {
            m = a;
        }
    }
    return m.add(big(1));
}

[[nodiscard]] auto midpoint(const BigRational& a, const BigRational& b) -> Result<BigRational> {
    return a.add(b).divide(big(2));
}

}  // namespace

auto sturm_sequence(const BigRationalPoly& p) -> Result<std::vector<BigRationalPoly>> {
    if (p.degree() < 1) {
        return make_error<std::vector<BigRationalPoly>>(MathError::domain_error);
    }
    if (!within_budget(p)) {
        return make_error<std::vector<BigRationalPoly>>(MathError::not_implemented);
    }
    // Square-free part p / gcd(p, p'): same distinct roots, and a genuine Sturm chain.
    auto g = p.gcd(p.derivative());
    if (!g) {
        return make_error<std::vector<BigRationalPoly>>(g.error());
    }
    auto dm = p.divide(*g);
    if (!dm) {
        return make_error<std::vector<BigRationalPoly>>(dm.error());
    }
    std::vector<BigRationalPoly> seq{dm->quotient, dm->quotient.derivative()};
    while (!seq.back().is_zero() && seq.back().degree() > 0) {
        auto qr = std::prev(seq.end(), 2)->divide(seq.back());
        if (!qr) {
            return make_error<std::vector<BigRationalPoly>>(qr.error());
        }
        if (qr->remainder.is_zero()) {
            break;
        }
        seq.push_back(qr->remainder.negate());
    }
    if (seq.back().is_zero()) {
        seq.pop_back();
    }
    return seq;
}

auto count_real_roots(const BigRationalPoly& p, const BigRational& a, const BigRational& b)
    -> Result<std::size_t> {
    if (!(a < b)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    auto seq = sturm_sequence(p);
    if (!seq) {
        return make_error<std::size_t>(seq.error());
    }
    auto signs = primitives(*seq);
    if (!signs) {
        return make_error<std::size_t>(signs.error());
    }
    return count_with(*signs, a, b);
}

auto isolate_real_roots(const BigRationalPoly& p) -> Result<std::vector<RootInterval>> {
    using Out = std::vector<RootInterval>;
    auto seq = sturm_sequence(p);
    if (!seq) {
        return make_error<Out>(seq.error());
    }
    auto bound = cauchy_bound(p);
    if (!bound) {
        return make_error<Out>(bound.error());
    }
    auto signs = primitives(*seq);
    if (!signs) {
        return make_error<Out>(signs.error());
    }
    Out out;
    // Explicit work stack of half-open intervals, processed left to right.
    std::vector<RootInterval> stack{{bound->negate(), *bound}};
    while (!stack.empty()) {
        const RootInterval iv = stack.back();
        stack.pop_back();
        const std::size_t n = count_with(*signs, iv.lo, iv.hi);
        if (n == 0) {
            continue;
        }
        if (n == 1) {
            out.push_back(iv);
            continue;
        }
        auto mid = midpoint(iv.lo, iv.hi);
        if (!mid) {
            return make_error<Out>(mid.error());
        }
        stack.push_back({*mid, iv.hi});  // right half processed after the left half
        stack.push_back({iv.lo, *mid});
    }
    return out;
}

auto refine_root(const BigRationalPoly& p, const RootInterval& iv, const BigRational& width)
    -> Result<RootInterval> {
    if (width.sign() <= 0 || iv.hi < iv.lo) {
        return make_error<RootInterval>(MathError::domain_error);
    }
    auto seq = sturm_sequence(p);
    if (!seq) {
        return make_error<RootInterval>(seq.error());
    }
    auto signs = primitives(*seq);
    if (!signs) {
        return make_error<RootInterval>(signs.error());
    }
    const Integers& squarefree = signs->front();
    RootInterval cur = iv;
    if (cur.lo == cur.hi) {
        if (sign_at(squarefree, cur.lo) != 0) {
            return make_error<RootInterval>(MathError::domain_error);
        }
        return cur;  // already exact
    }
    if (count_with(*signs, cur.lo, cur.hi) != 1) {
        return make_error<RootInterval>(MathError::domain_error);  // not an isolating interval
    }
    const auto reach = BigRational::from_bigint(BigInt::from_u64(2).pow(kMaxRefineSteps));
    if (cur.hi.subtract(cur.lo) > width.multiply(reach)) {
        return make_error<RootInterval>(MathError::not_implemented);
    }
    // The one root is simple and inside (lo, hi], so the sign at hi decides each bisection.
    const int at_hi = sign_at(squarefree, cur.hi);
    if (at_hi == 0) {
        return RootInterval{cur.hi, cur.hi};
    }
    while (cur.hi.subtract(cur.lo) > width) {
        auto mid = midpoint(cur.lo, cur.hi);
        if (!mid) {
            return make_error<RootInterval>(mid.error());
        }
        const int at_mid = sign_at(squarefree, *mid);
        if (at_mid == 0) {
            return RootInterval{*mid, *mid};  // the root is exactly rational
        }
        (at_mid == at_hi ? cur.hi : cur.lo) = *mid;
    }
    return cur;
}

}  // namespace nimblecas

namespace nimblecas {

auto evaluate(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    const std::span<const Rational> coeffs = p.coefficients();
    Result<Rational> acc = Rational{};
    for (const Rational& c : coeffs | std::views::reverse) {
        acc = acc->multiply(x).and_then([&](const Rational& s) { return s.add(c); });
        if (!acc) {
            break;
        }
    }
    if (acc || acc.error() != MathError::overflow) {
        return acc;
    }
    // An intermediate value overflowed; the result may still fit.
    if (p.degree() > 4096) {
        return make_error<Rational>(MathError::not_implemented);
    }
    auto value = BigRationalPoly::from_ratpoly(p).evaluate(
        BigRationalPoly::from_ratpoly(RationalPoly::constant(x)).coefficient(0));
    if (!value) {
        return make_error<Rational>(value.error());
    }
    return narrow(*value);
}

auto rational_roots(const RationalPoly& p)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>> {
    using Roots = std::vector<std::pair<Rational, std::int64_t>>;
    if (p.is_zero()) {
        return make_error<Roots>(MathError::domain_error);  // every value is a root
    }
    if (p.degree() == 0) {
        return Roots{};  // nonzero constant: no roots
    }
    if (p.degree() > kMaxRootDegree) {
        return make_error<Roots>(MathError::not_implemented);
    }

    // The primitive-free integer form: multiplying by the lcm of the denominators. A rational
    // root in lowest terms has a denominator dividing its leading coefficient.
    BigInt lcm = BigInt::from_u64(1);
    for (const Rational& c : p.coefficients()) {
        const BigInt d = BigInt::from_i64(c.denominator());
        auto next = lcm.multiply(d).divide(BigInt::gcd(lcm, d));
        if (!next) {
            return make_error<Roots>(next.error());
        }
        lcm = *std::move(next);
    }
    const BigRationalPoly big_p = BigRationalPoly::from_ratpoly(p);
    const BigInt lead =
        big_p.leading_coefficient().multiply(BigRational::from_bigint(lcm)).numerator().abs();
    const BigRational scale = BigRational::from_bigint(lead);

    auto intervals = isolate_real_roots(big_p);
    if (!intervals) {
        return make_error<Roots>(intervals.error());
    }
    auto width = big(1).divide(scale.multiply(big(2)));
    if (!width) {
        return make_error<Roots>(width.error());
    }

    Roots roots;
    BigRationalPoly work = big_p;
    for (const RootInterval& iv : *intervals) {
        // Narrower than 1 / lead, the interval holds at most one multiple of 1 / lead.
        auto fine = refine_root(big_p, iv, *width);
        if (!fine) {
            return make_error<Roots>(fine.error());
        }
        auto k = floor_of(fine->hi.multiply(scale));
        if (!k) {
            return make_error<Roots>(k.error());
        }
        auto candidate = BigRational::make(*k, lead);
        if (!candidate) {
            return make_error<Roots>(candidate.error());
        }
        const BigRationalPoly factor =
            BigRationalPoly::from_coeffs({candidate->negate(), big(1)});  // x - r
        std::int64_t mult = 0;
        while (work.degree() > 0) {
            auto dm = work.divide(factor);
            if (!dm) {
                return make_error<Roots>(dm.error());
            }
            if (!dm->remainder.is_zero()) {
                break;
            }
            ++mult;
            work = std::move(dm->quotient);
        }
        if (mult == 0) {
            continue;  // an irrational root
        }
        auto r = narrow(*candidate);
        if (!r) {
            return make_error<Roots>(r.error());
        }
        roots.emplace_back(*r, mult);
    }
    return roots;
}

}  // namespace nimblecas
