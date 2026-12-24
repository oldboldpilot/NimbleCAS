// Rational roots and Sturm real-root isolation -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.roots;

import std;
import nimblecas.core;
import nimblecas.railway;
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
    return BigRationalPoly::constant(v).to_ratpoly().and_then([&](const auto& p) -> Result<Rational> { return p.coefficient(0); });
}

// A positive multiple of q with integer coefficients and no common factor: it has the signs of q,
// and evaluating it needs no gcd at every step.
using Integers = std::vector<BigInt>;

[[nodiscard]] auto primitive(const BigRationalPoly& q) -> Result<Integers> {
    BigInt lcm = BigInt::from_u64(1);
    return try_for_each(q.coefficients(), [&](const BigRational& c) -> Result<void> {
        return lcm.multiply(c.denominator()).divide(BigInt::gcd(lcm, c.denominator())).transform(assign_to(lcm));
    }).and_then([&]() -> Result<Integers> {
        Integers out;
        BigInt common;
        return try_for_each(q.coefficients(), [&](const BigRational& c) -> Result<void> {
            return lcm.divide(c.denominator()).transform([&](const auto& factor) {
                out.push_back(c.numerator().multiply(factor));
                common = BigInt::gcd(common, out.back());
            });
        }).and_then([&]() -> Result<Integers> {
            return try_for_each(out, [&](BigInt& c) -> Result<void> {
                return c.divide(common).transform(assign_to(c));
            }).and_then([&]() -> Result<Integers> { return std::move(out); });
        });
    });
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
    return try_for_each(q, [&](BigInt& c) -> Result<void> {
        return c.divide(common).transform(assign_to(c));
    }).and_then([&]() -> Result<Integers> { return q; });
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
    return zip_results(primitive(p), primitive(p.derivative())).and_then(unpacked([&](auto first, auto second) -> Result<Out> {
        Out seq{std::move(first), std::move(second)};
        bool done = false;
        return try_repeat([&] { return !done && seq.back().size() > 1; }, [&]() -> Result<void> {
            return negated_remainder(*std::prev(seq.end(), 2), seq.back()).and_then([&](auto next) -> Result<void> {
                if (next.empty()) {
                    done = true;
                    return {};
                }
                seq.push_back(std::move(next));
                return {};
            });
        }).and_then([&]() -> Result<Out> { return std::move(seq); });
    }));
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
    return try_for_each(seq, [&](const BigRationalPoly& q) -> Result<void> {
        return primitive(q).transform([&](auto p) { out.push_back(std::move(p)); });
    }).and_then([&]() -> Result<std::vector<Integers>> { return std::move(out); });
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
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, p.degree())), [&](std::int64_t i) -> Result<void> {
        return p.coefficient(static_cast<std::size_t>(i)).divide(lead).transform([&](const auto& r) {
            const BigRational a = r.sign() < 0 ? r.negate() : r;
            if (a > m) {
                m = a;
            }
        });
    }).and_then([&]() -> Result<BigRational> { return m.add(big(1)); });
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
    // At a repeated root the chain of the square-free part p / gcd(p, p') has the same distinct roots and is a
    // genuine Sturm chain.
    const auto genuine = [&](std::vector<Integers> chain) {
        return chain.back().size() > 1 ? p.divide(from_integers(chain.back())).and_then([](const BigRatPolyDivMod& d) { return chain_of(d.quotient); }) : Result<std::vector<Integers>>{std::move(chain)};
    };
    return chain_of(p).and_then(genuine).transform([](const std::vector<Integers>& chain) { return chain | std::views::transform(from_integers) | std::ranges::to<std::vector>(); });
}

auto count_real_roots(const BigRationalPoly& p, const BigRational& a, const BigRational& b)
    -> Result<std::size_t> {
    if (!(a < b)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    return sturm_sequence(p).and_then([&](const auto& seq) { return primitives(seq); }).and_then([&](const auto& signs) -> Result<std::size_t> { return count_with(signs, a, b); });
}

auto isolate_real_roots(const BigRationalPoly& p) -> Result<std::vector<RootInterval>> {
    using Out = std::vector<RootInterval>;
    return sturm_sequence(p).and_then([&](const auto& seq) -> Result<Out> {
        return cauchy_bound(p).and_then([&](const auto& bound) -> Result<Out> {
            return primitives(seq).and_then([&](const auto& signs) -> Result<Out> {
                Out out;
                // Explicit work stack of half-open intervals, processed left to right.
                std::vector<RootInterval> stack{{bound.negate(), bound}};
                return try_repeat([&] { return !stack.empty(); }, [&]() -> Result<void> {
                    const RootInterval iv = stack.back();
                    stack.pop_back();
                    const std::size_t n = count_with(signs, iv.lo, iv.hi);
                    if (n == 0) {
                        return {};
                    }
                    if (n == 1) {
                        out.push_back(iv);
                        return {};
                    }
                    return midpoint(iv.lo, iv.hi).transform([&](const auto& mid) {
                        stack.push_back({mid, iv.hi});  // right half processed after the left half
                        stack.push_back({iv.lo, mid});
                    });
                }).and_then([&]() -> Result<Out> { return std::move(out); });
            });
        });
    });
}

auto refine_root(const BigRationalPoly& p, const RootInterval& iv, const BigRational& width)
    -> Result<RootInterval> {
    if (width.sign() <= 0 || iv.hi < iv.lo) {
        return make_error<RootInterval>(MathError::domain_error);
    }
    return sturm_sequence(p).and_then([&](const auto& seq) { return primitives(seq); }).and_then([&](const auto& signs) -> Result<RootInterval> {
        const Integers& squarefree = signs.front();
        RootInterval cur = iv;
        if (cur.lo == cur.hi) {
            if (sign_at(squarefree, cur.lo) != 0) {
                return make_error<RootInterval>(MathError::domain_error);
            }
            return std::move(cur);  // already exact
        }
        if (count_with(signs, cur.lo, cur.hi) != 1) {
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
        std::optional<Result<RootInterval>> decided;
        return try_repeat([&] { return !decided && cur.hi.subtract(cur.lo) > width; }, [&]() -> Result<void> {
            return midpoint(cur.lo, cur.hi).and_then([&](const auto& mid) -> Result<void> {
                const int at_mid = sign_at(squarefree, mid);
                if (at_mid == 0) {
                    decided = RootInterval{mid, mid};
                    return {};  // the root is exactly rational
                }
                (at_mid == at_hi ? cur.hi : cur.lo) = mid;
                return {};
            });
        }).and_then([&]() -> Result<RootInterval> {
            if (decided) {
                return *std::move(decided);
            }
            return std::move(cur);
        });
    });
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
    return BigRationalPoly::from_ratpoly(p).evaluate(
        BigRationalPoly::from_ratpoly(RationalPoly::constant(x)).coefficient(0)).and_then([&](const auto& value) -> Result<Rational> { return narrow(value); });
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
    return factor_over_Q(BigRationalPoly::from_ratpoly(p)).and_then([&](const auto& factors) -> Result<Roots> {
        std::vector<std::pair<BigRational, std::int64_t>> found;
        return try_for_each(factors, [&](const auto& entry) -> Result<void> {
            const auto& [factor, multiplicity] = entry;
            if (factor.degree() != 1) {
                return {};
            }
            return factor.coefficient(0).negate().divide(factor.coefficient(1)).transform([&](auto root) { found.emplace_back(std::move(root), multiplicity); });
        }).and_then([&]() -> Result<Roots> {
            std::ranges::sort(found, [](const auto& x, const auto& y) { return x.first < y.first; });
            Roots roots;
            return try_for_each(found, [&](const auto& entry) -> Result<void> {
                const auto& [value, multiplicity] = entry;
                return narrow(value).transform([&](const auto& r) { roots.emplace_back(r, multiplicity); });
            }).and_then([&]() -> Result<Roots> { return std::move(roots); });
        });
    });
}

}  // namespace nimblecas
