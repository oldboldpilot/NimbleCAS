// Rational roots and Sturm real-root isolation -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.roots;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigfactor;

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

[[nodiscard]] auto from_integers(const Integers& q) -> BigRationalPoly {
    std::vector<BigRational> out;
    for (const BigInt& c : q) {
        out.push_back(BigRational::from_bigint(c));
    }
    return BigRationalPoly::from_coeffs(std::move(out));
}

// Divide out the common factor of the coefficients; signs are unchanged.
[[nodiscard]] auto without_content(Integers q) -> Result<Integers> {
    BigInt common;
    for (const BigInt& c : q) {
        common = BigInt::gcd(common, c);
    }
    for (BigInt& c : q) {
        auto reduced = c.divide(common);
        if (!reduced) {
            return make_error<Integers>(reduced.error());
        }
        c = *std::move(reduced);
    }
    return q;
}

// A positive multiple of -(a mod b), primitive; empty when b divides a. Integer arithmetic
// throughout: over the rationals the same chain spends its time reducing fractions.
[[nodiscard]] auto negated_remainder(Integers a, const Integers& b) -> Result<Integers> {
    const BigInt& lead = b.back();
    const BigInt scale = lead.abs();
    while (a.size() >= b.size()) {
        const BigInt top = lead.is_negative() ? a.back().negate() : a.back();
        for (BigInt& c : a) {
            c = c.multiply(scale);
        }
        for (auto&& [c, d] : std::views::zip(std::span{a}.last(b.size()), b)) {
            c = c.subtract(top.multiply(d));
        }
        while (!a.empty() && a.back().is_zero()) {
            a.pop_back();
        }
    }
    for (BigInt& c : a) {
        c = c.negate();
    }
    return a.empty() ? Result<Integers>{std::move(a)} : without_content(std::move(a));
}

// p, p' and the negated remainders, down to a constant or to gcd(p, p').
[[nodiscard]] auto chain_of(const BigRationalPoly& p) -> Result<std::vector<Integers>> {
    using Out = std::vector<Integers>;
    auto first = primitive(p);
    auto second = primitive(p.derivative());
    if (!first || !second) {
        return make_error<Out>(!first ? first.error() : second.error());
    }
    Out seq{*std::move(first), *std::move(second)};
    while (seq.back().size() > 1) {
        auto next = negated_remainder(*std::prev(seq.end(), 2), seq.back());
        if (!next) {
            return make_error<Out>(next.error());
        }
        if (next->empty()) {
            break;
        }
        seq.push_back(*std::move(next));
    }
    return seq;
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
    auto chain = chain_of(p);
    if (!chain) {
        return make_error<std::vector<BigRationalPoly>>(chain.error());
    }
    if (chain->back().size() > 1) {
        // A repeated root: the chain of the square-free part p / gcd(p, p') has the same
        // distinct roots and is a genuine Sturm chain.
        auto dm = p.divide(from_integers(chain->back()));
        if (!dm) {
            return make_error<std::vector<BigRationalPoly>>(dm.error());
        }
        chain = chain_of(dm->quotient);
        if (!chain) {
            return make_error<std::vector<BigRationalPoly>>(chain.error());
        }
    }
    std::vector<BigRationalPoly> seq;
    for (const Integers& q : *chain) {
        seq.push_back(from_integers(q));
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

    // The linear factors over Q are the rational roots. Modular factorization keeps its
    // numbers small, which a Sturm chain of high degree does not.
    auto factors = factor_over_Q(BigRationalPoly::from_ratpoly(p));
    if (!factors) {
        return make_error<Roots>(factors.error());
    }
    std::vector<std::pair<BigRational, std::int64_t>> found;
    for (const auto& [factor, multiplicity] : *factors) {
        if (factor.degree() != 1) {
            continue;
        }
        auto root = factor.coefficient(0).negate().divide(factor.coefficient(1));
        if (!root) {
            return make_error<Roots>(root.error());
        }
        found.emplace_back(*std::move(root), multiplicity);
    }
    std::ranges::sort(found, [](const auto& x, const auto& y) { return x.first < y.first; });
    Roots roots;
    for (const auto& [value, multiplicity] : found) {
        auto r = narrow(value);
        if (!r) {
            return make_error<Roots>(r.error());
        }
        roots.emplace_back(*r, multiplicity);
    }
    return roots;
}

}  // namespace nimblecas
