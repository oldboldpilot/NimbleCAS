// Implementation of nimblecas.probmethod.
// @author Olumuyiwa Oluwasanmi

module nimblecas.probmethod;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.bigint;
import nimblecas.bigcombinatorics;

namespace nimblecas {
namespace {

// Construct a Rational from a known-valid integer fraction (e-enclosure constants and
// the literal 1). The fractions used here can never fail Rational::make (non-zero
// denominators, no INT64_MIN operands), so the unreachable error branch falls back to
// 0/1 rather than throwing — keeping the no-exception invariant (Rule 32).
[[nodiscard]] auto rat_const(std::int64_t num, std::int64_t den) -> Rational {
    auto r = Rational::make(num, den);
    return r.has_value() ? *r : Rational{};
}

// Exact three-way comparison of two canonical Rationals (denominators > 0), by
// __int128 cross-multiplication: sign of (a.num · b.den) − (b.num · a.den). No int64
// product is formed, so nothing is truncated; the operands' numerator·denominator
// products are ≤ ~8.5e37 in magnitude, well within the __int128 range.
[[nodiscard]] auto rat_compare(const Rational& a, const Rational& b) -> int {
    const __int128 lhs = static_cast<__int128>(a.numerator()) * b.denominator();
    const __int128 rhs = static_cast<__int128>(b.numerator()) * a.denominator();
    if (lhs < rhs) {
        return -1;
    }
    if (lhs > rhs) {
        return 1;
    }
    return 0;
}

[[nodiscard]] auto one() -> Rational { return Rational::from_int(1); }
[[nodiscard]] auto zero() -> Rational { return Rational{}; }

// a < b, a ≤ b, a > b as exact rational predicates.
[[nodiscard]] auto lt(const Rational& a, const Rational& b) -> bool { return rat_compare(a, b) < 0; }
[[nodiscard]] auto le(const Rational& a, const Rational& b) -> bool { return rat_compare(a, b) <= 0; }
[[nodiscard]] auto gt(const Rational& a, const Rational& b) -> bool { return rat_compare(a, b) > 0; }

}  // namespace

// --- e enclosure ----------------------------------------------------------

auto e_lower_bound() -> Rational { return rat_const(2718281, 1000000); }  // 2.718281 < e
auto e_upper_bound() -> Rational { return rat_const(2718282, 1000000); }  // 2.718282 > e

// --- first moment ---------------------------------------------------------

auto first_moment_exists(const Rational& expected_value) -> Result<FirstMoment> {
    // E[X] of a non-negative counting variable must be ≥ 0.
    if (lt(expected_value, zero())) {
        return make_error<FirstMoment>(MathError::domain_error);
    }
    const bool exists = lt(expected_value, one());  // E[X] < 1  ⇒  P(X = 0) > 0
    return FirstMoment{
        .verdict = exists ? Existence::exists : Existence::not_certified,
        .expected_value = expected_value,
        // The averaging argument holds unconditionally: the mean is a weighted average
        // of the attained values, so some outcome is ≥ the mean and some is ≤ it.
        .attains_at_least_mean = true,
        .attains_at_most_mean = true,
    };
}

// --- union bound ----------------------------------------------------------

auto union_bound_exists(std::span<const Rational> probs) -> Result<UnionBound> {
    Rational total = zero();
    for (const Rational& p : probs) {
        // Each entry must be a genuine probability in [0, 1].
        if (lt(p, zero()) || gt(p, one())) {
            return make_error<UnionBound>(MathError::domain_error);
        }
        auto next = total.add(p);
        if (!next) {
            return make_error<UnionBound>(next.error());  // exact sum left int64
        }
        total = *next;
    }
    const bool exists = lt(total, one());  // Σ P(bad_i) < 1  ⇒  P(no bad event) > 0
    return UnionBound{
        .verdict = exists ? Existence::exists : Existence::not_certified,
        .total_probability = total,
    };
}

// --- second moment --------------------------------------------------------

auto second_moment_positive(const Rational& mean, const Rational& variance)
    -> Result<SecondMoment> {
    // Var(X) ≥ 0, and E[X] > 0 (the latter also guards the E[X] = 0 division).
    if (lt(variance, zero())) {
        return make_error<SecondMoment>(MathError::domain_error);
    }
    if (le(mean, zero())) {
        return make_error<SecondMoment>(MathError::domain_error);
    }
    auto mean_sq = mean.multiply(mean);          // E[X]^2
    if (!mean_sq) {
        return make_error<SecondMoment>(mean_sq.error());
    }
    auto bound = variance.divide(*mean_sq);       // Var / E[X]^2  (mean_sq > 0)
    if (!bound) {
        return make_error<SecondMoment>(bound.error());
    }
    const bool exists = lt(*bound, one());        // bound < 1  ⇔  Var < E[X]^2  ⇒  P(X>0)>0
    return SecondMoment{
        .verdict = exists ? Existence::exists : Existence::not_certified,
        .prob_zero_bound = *bound,
    };
}

// --- symmetric Lovász Local Lemma -----------------------------------------

auto lovasz_symmetric(const Rational& p, std::int64_t d) -> Result<LovaszSymmetric> {
    // p is a probability in [0, 1]; d is a non-negative dependency degree.
    if (lt(p, zero()) || gt(p, one())) {
        return make_error<LovaszSymmetric>(MathError::domain_error);
    }
    if (d < 0) {
        return make_error<LovaszSymmetric>(MathError::domain_error);
    }
    if (d == std::numeric_limits<std::int64_t>::max()) {
        return make_error<LovaszSymmetric>(MathError::overflow);  // d + 1 would overflow
    }
    // c = p · (d + 1), exact.
    auto constraint = p.multiply(Rational::from_int(d + 1));
    if (!constraint) {
        return make_error<LovaszSymmetric>(constraint.error());
    }
    const Rational c = *constraint;

    // Decide e·c ≤ 1 three ways against the rigorous enclosure e_lo < e < e_hi, using
    // the reciprocals so no product with c is formed:  c ≤ 1/e_hi ⇔ c·e_hi ≤ 1  and
    // c > 1/e_lo ⇔ c·e_lo > 1. Both reciprocals are exact rationals.
    const Rational recip_e_hi = rat_const(1000000, 2718282);  // 1/e_hi
    const Rational recip_e_lo = rat_const(1000000, 2718281);  // 1/e_lo

    LovaszVerdict verdict = LovaszVerdict::indeterminate;
    if (le(c, recip_e_hi)) {
        // c·e_hi ≤ 1 and e < e_hi  ⇒  e·c < 1: SOUND certificate.
        verdict = LovaszVerdict::exists;
    } else if (gt(c, recip_e_lo)) {
        // c·e_lo > 1 and e > e_lo  ⇒  e·c > 1: the LLL condition provably fails.
        verdict = LovaszVerdict::condition_fails;
    }
    // Otherwise 1/e_hi < c ≤ 1/e_lo: the enclosure cannot resolve e·c vs 1 → indeterminate.
    return LovaszSymmetric{.verdict = verdict, .constraint = c};
}

// --- asymmetric Lovász Local Lemma ----------------------------------------

auto lovasz_asymmetric(std::span<const Rational> probs,
                       const std::vector<std::vector<int>>& dependency,
                       std::span<const Rational> x_weights) -> Result<LovaszAsymmetric> {
    const std::size_t n = probs.size();
    if (x_weights.size() != n || dependency.size() != n) {
        return make_error<LovaszAsymmetric>(MathError::domain_error);
    }
    // Validate inputs: probabilities in [0,1], weights strictly inside (0,1), and every
    // declared neighbour a valid event index.
    for (std::size_t i = 0; i < n; ++i) {
        if (lt(probs[i], zero()) || gt(probs[i], one())) {
            return make_error<LovaszAsymmetric>(MathError::domain_error);
        }
        if (le(x_weights[i], zero()) || rat_compare(x_weights[i], one()) >= 0) {
            return make_error<LovaszAsymmetric>(MathError::domain_error);  // x_i ∉ (0,1)
        }
        for (const int j : dependency[i]) {
            // Neighbours must be valid AND distinct from i (the dependency graph has no
            // self-loops: A_i does not "depend on itself" in the LLL sense). A self-loop
            // would inject a spurious (1 − x_i) factor and silently shrink rhs_i, weakening
            // the certificate — reject it as malformed input rather than return a too-
            // conservative (still sound, but contract-violating) verdict.
            if (j < 0 || static_cast<std::size_t>(j) >= n || static_cast<std::size_t>(j) == i) {
                return make_error<LovaszAsymmetric>(MathError::domain_error);
            }
        }
    }

    std::vector<Rational> slack;
    slack.reserve(n);
    std::size_t first_violation = n;
    for (std::size_t i = 0; i < n; ++i) {
        // rhs_i = x_i · Π_{j ~ i} (1 − x_j), exact.
        Rational rhs = x_weights[i];
        for (const int j : dependency[i]) {
            auto factor = one().subtract(x_weights[static_cast<std::size_t>(j)]);  // 1 − x_j
            if (!factor) {
                return make_error<LovaszAsymmetric>(factor.error());
            }
            auto prod = rhs.multiply(*factor);
            if (!prod) {
                return make_error<LovaszAsymmetric>(prod.error());
            }
            rhs = *prod;
        }
        auto margin = rhs.subtract(probs[i]);  // slack_i = rhs_i − P(A_i)
        if (!margin) {
            return make_error<LovaszAsymmetric>(margin.error());
        }
        slack.push_back(*margin);
        if (first_violation == n && gt(probs[i], rhs)) {  // P(A_i) > rhs_i ⇒ violation
            first_violation = i;
        }
    }
    const bool exists = (first_violation == n);
    return LovaszAsymmetric{
        .verdict = exists ? Existence::exists : Existence::not_certified,
        .slack = std::move(slack),
        .first_violation = first_violation,
    };
}

// --- Ramsey lower bounds --------------------------------------------------

namespace {

// The exact threshold 2^{C(k,2) − 1} as a BigInt, for k ≥ 2. Returns the exponent's
// value through a BigInt::pow; C(k,2) = k(k-1)/2 is formed in __int128 so the exponent
// itself cannot overflow for any representable k.
[[nodiscard]] auto ramsey_threshold(std::int64_t k) -> Result<BigInt> {
    if (k < 2) {
        return make_error<BigInt>(MathError::domain_error);
    }
    const __int128 c_k_2 = static_cast<__int128>(k) * (k - 1) / 2;  // C(k, 2), exact
    const __int128 exponent = c_k_2 - 1;                            // ≥ 0 since k ≥ 2
    if (exponent > (1 << 26)) {
        return make_error<BigInt>(MathError::overflow);             // 8 MB for one number
    }
    return BigInt::from_u64(2).pow(static_cast<std::uint64_t>(exponent));
}

}  // namespace

auto ramsey_certifies(std::int64_t n, std::int64_t k) -> Result<bool> {
    if (k < 2 || n < 0) {
        return make_error<bool>(MathError::domain_error);
    }
    auto threshold = ramsey_threshold(k);
    if (!threshold) {
        return make_error<bool>(threshold.error());
    }
    auto choose = binomial(n, k);  // BigInt C(n, k); 0 when k > n
    if (!choose) {
        return make_error<bool>(choose.error());
    }
    return *choose < *threshold;  // C(n,k) < 2^{C(k,2)-1}
}

auto ramsey_lower_bound(std::int64_t k) -> Result<RamseyLowerBound> {
    if (k < 2) {
        return make_error<RamseyLowerBound>(MathError::domain_error);
    }
    if (k > 127) {
        // C(n,k) <= n^k is below the threshold for every n < 2^63: 63 k <= C(k,2) - 1.
        return make_error<RamseyLowerBound>(MathError::overflow);
    }
    return ramsey_threshold(k).and_then([k](BigInt threshold) {
        // C(n,k) is 0 for n < k and strictly increasing for n >= k, so it crosses the threshold once:
        // the last n below it by bisection, unless that is not below 2^63.
        struct Range {
            std::int64_t low;   // certified
            std::int64_t high;  // not known
        };
        return binomial(std::numeric_limits<std::int64_t>::max(), k)
            .and_then([&](const BigInt& choose) {
                return choose < threshold ? make_error<Range>(MathError::overflow)
                                          : Result<Range>{Range{.low = k - 1, .high = std::numeric_limits<std::int64_t>::max() - 1}};
            })
            .and_then([&](Range start) {
                return try_while(start, [](const Range& r) { return r.low < r.high; }, [&](Range r) {
                    const std::int64_t middle = r.high - (r.high - r.low) / 2;
                    return binomial(middle, k).transform([&](const BigInt& choose) {
                        return choose < threshold ? Range{.low = middle, .high = r.high} : Range{.low = r.low, .high = middle - 1};
                    });
                });
            })
            .transform([&](const Range& r) {
                return RamseyLowerBound{.k = k, .largest_n = r.low, .threshold = std::move(threshold)};
            });
    });
}
}  // namespace nimblecas
