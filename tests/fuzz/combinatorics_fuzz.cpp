// Fuzz tests for nimblecas.combinatorics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is the defining recurrence over BigInt and BigRational, so "overflow" can be
// held to mean exactly that the true value does not fit in int64.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.combinatorics;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.ratpoly.rational;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

auto fits(const BigInt& v) -> bool {
    return v <= big(std::numeric_limits<std::int64_t>::max()) &&
           big(std::numeric_limits<std::int64_t>::min()) <= v;
}

// The value when it fits, overflow when it does not.
auto exact(const Result<std::int64_t>& r, const BigInt& truth, std::string_view name)
    -> fuzz::Verdict {
    if (!fits(truth)) {
        return holds(!r && r == std::unexpected(MathError::overflow),
                     std::format("{}: an unrepresentable value was returned", name));
    }
    return holds(r && big(*r) == truth, std::format("{}: wrong, or refused a value that fits", name));
}

auto refused(const Result<std::int64_t>& r, MathError error) -> bool {
    return !r && r.error() == error;
}

auto product(std::int64_t top, std::int64_t terms) -> BigInt {
    BigInt out = big(1);
    for (std::int64_t i = 0; i < terms; ++i) {
        out = out.multiply(big(top - i));
    }
    return out;
}

auto pascal(std::int64_t n, std::int64_t k) -> BigInt {
    std::vector<BigInt> row{big(1)};
    for (std::int64_t i = 0; i < n; ++i) {
        std::vector<BigInt> next{big(1)};
        std::ranges::transform(row | std::views::drop(1), row, std::back_inserter(next),
                               [](const BigInt& a, const BigInt& b) { return a.add(b); });
        next.push_back(big(1));
        row = std::move(next);
    }
    return row.at(static_cast<std::size_t>(k));
}

// Row n of the triangle T(i, j) = T(i-1, j-1) + w(i, j) T(i-1, j).
auto triangle(std::int64_t n, bool first_kind) -> std::vector<BigInt> {
    std::vector<BigInt> row{big(1)};
    for (std::int64_t i = 1; i <= n; ++i) {
        std::vector<BigInt> next{big(0)};
        for (std::int64_t j = 1; j <= i; ++j) {
            const auto at = static_cast<std::size_t>(j);
            BigInt value = row.at(at - 1);
            if (j < i) {
                value = value.add(row.at(at).multiply(big(first_kind ? i - 1 : j)));
            }
            next.push_back(std::move(value));
        }
        row = std::move(next);
    }
    return row;
}

auto counting(std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    if (n < 0) {
        const auto d = MathError::domain_error;
        return holds(refused(factorial_int64(n), d) && refused(binomial_int64(n, k), d) &&
                         refused(permutations(n, k), d) && refused(catalan_int64(n), d) &&
                         refused(fibonacci_int64(n), d),
                     "a negative n was accepted");
    }
    const bool inside = k >= 0 && k <= n;
    BigInt a = big(0);
    BigInt b = big(1);
    for (std::int64_t i = 0; i < n; ++i) {
        a = std::exchange(b, a.add(b));
    }
    const auto central = pascal(2 * n, n).divmod(big(n + 1))->first;
    for (const auto& verdict :
         {exact(factorial_int64(n), product(n, n), "factorial_int64"),
          exact(binomial_int64(n, k), inside ? pascal(n, k) : big(0), "binomial_int64"),
          exact(permutations(n, k), inside ? product(n, k) : big(0), "permutations"),
          exact(catalan_int64(n), central, "catalan_int64"), exact(fibonacci_int64(n), a, "fibonacci_int64")}) {
        if (verdict) {
            return verdict;
        }
    }
    return fuzz::pass();
}

auto stirling(std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    if (n < 0 || k < 0) {
        const auto d = MathError::domain_error;
        return holds(refused(stirling_second_int64(n, k), d) && refused(stirling_first_int64(n, k), d),
                     "a negative argument was accepted");
    }
    const auto at = static_cast<std::size_t>(k);
    const auto second = triangle(n, false);
    const auto first = triangle(n, true);
    for (const auto& verdict :
         {exact(stirling_second_int64(n, k), k > n ? big(0) : second.at(at), "stirling_second_int64"),
          exact(stirling_first_int64(n, k), k > n ? big(0) : first.at(at), "stirling_first_int64")}) {
        if (verdict) {
            return verdict;
        }
    }
    return fuzz::pass();
}

// Arguments far past anything that can be iterated or tabulated still get an answer at once.
auto huge(std::int64_t n, std::int64_t j) -> fuzz::Verdict {
    const auto near = n - j;  // j in 0..1
    const auto pairs = big(n).multiply(big(n - 1)).divmod(big(2))->first;
    const auto top = j == 0 ? big(1) : pairs;
    for (const auto& verdict :
         {exact(stirling_second_int64(n, near), top, "stirling_second_int64(n, n-j)"),
          exact(stirling_first_int64(n, near), top, "stirling_first_int64(n, n-j)"),
          exact(stirling_second_int64(n, j), big(j), "stirling_second_int64(n, j)"),
          exact(binomial_int64(n, near), j == 0 ? big(1) : big(n), "binomial_int64"),
          exact(permutations(n, j), j == 0 ? big(1) : big(n), "permutations")}) {
        if (verdict) {
            return verdict;
        }
    }
    const auto o = MathError::overflow;
    const auto odd = bernoulli_int64(n | 1);
    const auto even = bernoulli_int64(n & ~std::int64_t{1});
    const auto h = generalized_harmonic(1, n);
    return holds(refused(factorial_int64(n), o) && refused(catalan_int64(n), o) && refused(fibonacci_int64(n), o) &&
                     refused(stirling_second_int64(n, n / 2), o) &&
                     refused(stirling_first_int64(n, n / 2), o) && refused(stirling_first_int64(n, 1), o) &&
                     refused(stirling_second_int64(n, 2), o) && odd && odd->is_zero() && !even &&
                     even.error() == o && !harmonic(n) && h && *h == Rational::from_int(1),
                 "a huge argument");
}

auto rational(const Result<Rational>& r, const BigRational& truth, bool must, std::string_view name)
    -> fuzz::Verdict {
    if (!r) {
        const bool representable = fits(truth.numerator()) && fits(truth.denominator());
        return holds(r == std::unexpected(MathError::overflow) && !(must && representable),
                     std::format("{}: refused", name));
    }
    return holds(big(r->numerator()) == truth.numerator() &&
                     big(r->denominator()) == truth.denominator(),
                 std::format("{}: wrong value", name));
}

auto harmonics(std::int64_t n, std::int64_t r) -> fuzz::Verdict {
    if (n < 0 || r < 1) {
        const auto bad = generalized_harmonic(n, r);
        return holds(!bad && bad == std::unexpected(MathError::domain_error) &&
                         (n >= 0 || (!harmonic(n) && !bernoulli_int64(n))),
                     "a bad argument was accepted");
    }
    BigRational sum;
    BigRational plain;
    for (std::int64_t k = 1; k <= n; ++k) {
        sum = sum.add(*BigRational::make(big(1), big(k).pow(static_cast<std::uint64_t>(r))));
        plain = plain.add(*BigRational::make(big(1), big(k)));
    }
    // B_m from sum_{k<=m} C(m+1, k) B_k = 0.
    std::vector<BigRational> b{BigRational::from_int(1)};
    for (std::int64_t m = 1; m <= n; ++m) {
        BigRational total;
        std::int64_t k = 0;
        BigInt c = big(1);  // C(m + 1, k)
        for (const BigRational& v : b) {
            total = total.add(BigRational::from_bigint(c).multiply(v));
            c = c.multiply(big(m + 1 - k)).divmod(big(k + 1))->first;
            ++k;
        }
        b.push_back(*total.negate().divide(BigRational::from_int(m + 1)));
    }
    // The contract allows bernoulli to overflow on an intermediate, but not below n = 20; the
    // harmonic sums are held to the reduced value wherever a term's power fits.
    for (const auto& verdict :
         {rational(harmonic(n), plain, n <= 40, "harmonic"),
          rational(generalized_harmonic(n, r), sum, r == 1 && n <= 40, "generalized_harmonic"),
          rational(bernoulli_int64(n), b.back(), n <= 20, "bernoulli_int64")}) {
        if (verdict) {
            return verdict;
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto n = fuzz::integers(-2, 100);
    const auto any = fuzz::coefficients();
    const auto large = fuzz::one_of(std::vector<std::int64_t>{
        200'000, std::int64_t{1} << 31, std::int64_t{1} << 40,
        std::numeric_limits<std::int64_t>::max()});
    return fuzz::Suite("fuzz: nimblecas.combinatorics", 800)
        .function("factorial_int64", factorial_int64, any)
        .function("binomial_int64", binomial_int64, n, any)
        .function("permutations", permutations, n, any)
        .function("catalan_int64", catalan_int64, any)
        .function("fibonacci_int64", fibonacci_int64, any)
        .function("stirling_second_int64", stirling_second_int64, n, n)
        .function("stirling_first_int64", stirling_first_int64, n, n)
        .function("bernoulli_int64", bernoulli_int64, any)
        .function("harmonic", harmonic, any)
        .function("generalized_harmonic", generalized_harmonic, n, any)
        .law("counting", counting, n, fuzz::integers(-2, 102))
        .law("stirling", stirling, fuzz::integers(-1, 110), fuzz::integers(-1, 112))
        .law("huge", huge, large, fuzz::integers(0, 1))
        .law("harmonics", harmonics, fuzz::integers(-2, 45), fuzz::integers(0, 4))
        .run();
}
