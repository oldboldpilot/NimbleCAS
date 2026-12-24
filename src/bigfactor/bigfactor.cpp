// Factorization over Q on BigRational -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>

module nimblecas.bigfactor;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

namespace nimblecas {
namespace {

// Subsets of the modular factors tried before giving up. Only polynomials that split far more
// modulo every prime than they do over Q (Swinnerton-Dyer's) come near it.
constexpr std::int64_t kRecombinationBudget = 1 << 16;

// Primes tried for the modular factorization; the one with the fewest factors is lifted.
constexpr int kPrimeTrials = 5;

// A dense univariate polynomial over the exact integers, coeffs[i] the coefficient of x^i,
// stored trimmed (back() != 0, or empty for the zero polynomial).
using IntPoly = std::vector<BigInt>;

// Exact BigInt quotient a / b for a divisor known to be non-zero (asserts otherwise). Used
// where the division is mathematically exact; BigInt::divide only fails on a zero divisor,
// which the callers rule out. Mirrors bigrational.cppm's divide_checked pattern.
[[nodiscard]] auto divide_checked(const BigInt& a, const BigInt& b) -> BigInt {
    auto q = a.divide(b);
    assert(q.has_value() && "divide_checked requires a non-zero divisor");
    return *q;
}

// Exact BigInt (quotient, remainder) for a non-zero divisor (asserts otherwise).
[[nodiscard]] auto divmod_checked(const BigInt& a, const BigInt& b)
    -> std::pair<BigInt, BigInt> {
    auto dm = a.divmod(b);
    assert(dm.has_value() && "divmod_checked requires a non-zero divisor");
    return *dm;
}

[[nodiscard]] auto trim_int(IntPoly p) -> IntPoly {
    while (!p.empty() && p.back().is_zero()) {
        p.pop_back();
    }
    return p;
}

[[nodiscard]] auto ipoly_degree(const IntPoly& p) -> std::int64_t {
    return p.empty() ? -1 : static_cast<std::int64_t>(p.size()) - 1;
}

// Content = gcd of the coefficients (>= 0; 0 for the zero polynomial). BigInt::gcd is
// sign-independent and non-negative.
[[nodiscard]] auto ipoly_content(const IntPoly& p) -> BigInt {
    BigInt g;  // canonical zero
    for (const BigInt& c : p) {
        g = BigInt::gcd(g, c);
    }
    return g;
}

// Primitive part = this / content, sign-normalised to a positive leading coefficient.
[[nodiscard]] auto ipoly_primitive_part(const IntPoly& p) -> IntPoly {
    if (p.empty()) {
        return IntPoly{};
    }
    const BigInt g = ipoly_content(p);  // > 0 for a non-zero polynomial
    IntPoly r(p.size());
    for (std::size_t i = 0; i < p.size(); ++i) {
        r[i] = divide_checked(p[i], g);  // exact: g divides every coefficient
    }
    if (r.back().sign() < 0) {  // normalise to a positive leading coefficient
        for (BigInt& c : r) {
            c = c.negate();
        }
    }
    return r;  // leading coefficient stays non-zero, so still trimmed
}

// Exact quotient a / b over Z[x], or nullopt when the division is not exact in Z[x]. b must
// be non-zero. Over the exact integers this never overflows; a non-integral step (the
// leading coefficient of the running remainder not divisible by lc(b)) or a non-zero final
// remainder means b does not divide a, reported as nullopt.
[[nodiscard]] auto ipoly_divide_exact(const IntPoly& a, const IntPoly& b)
    -> std::optional<IntPoly> {
    assert(!b.empty() && "ipoly_divide_exact requires a non-zero divisor");
    if (a.empty()) {
        return IntPoly{};  // 0 / b == 0 exactly
    }
    if (a.size() < b.size()) {
        return std::nullopt;  // deg a < deg b with a != 0 -> not exact
    }
    const BigInt& lc_b = b.back();
    IntPoly r = a;
    IntPoly q(a.size() - b.size() + 1);  // BigInt default is the canonical zero
    while (!r.empty() && r.size() >= b.size()) {
        const auto [quot, rem] = divmod_checked(r.back(), lc_b);
        if (!rem.is_zero()) {
            return std::nullopt;  // not divisible in Z -> b does not divide a
        }
        const std::size_t k = r.size() - b.size();
        q[k] = quot;
        auto to = r.begin() + static_cast<std::ptrdiff_t>(k);
        for (const BigInt& c : b) {  // r -= quot * x^k * b
            *to = to->subtract(quot.multiply(c));
            ++to;
        }
        r = trim_int(std::move(r));  // the leading term cancels, so the degree strictly drops
    }
    if (!r.empty()) {
        return std::nullopt;  // non-zero remainder -> not exact
    }
    return trim_int(std::move(q));
}

// Clear denominators: the integer polynomial LCM(denominators) * p. Exact and unbounded --
// the arbitrary-precision arithmetic cannot overflow.
[[nodiscard]] auto to_integer_polynomial(const BigRationalPoly& p) -> IntPoly {
    const std::span<const BigRational> coeffs = p.coefficients();
    BigInt lcm = BigInt::from_i64(1);
    for (const BigRational& c : coeffs) {
        const BigInt& d = c.denominator();     // canonical: d > 0
        const BigInt g = BigInt::gcd(lcm, d);  // both positive
        lcm = divide_checked(lcm, g).multiply(d);
    }
    IntPoly out(coeffs.size());
    for (std::size_t i = 0; i < coeffs.size(); ++i) {
        const BigInt factor = divide_checked(lcm, coeffs[i].denominator());  // exact
        out[i] = coeffs[i].numerator().multiply(factor);
    }
    return trim_int(std::move(out));
}

// Lift an integer polynomial into Q[x].
[[nodiscard]] auto ipoly_to_bigratpoly(const IntPoly& p) -> BigRationalPoly {
    std::vector<BigRational> c;
    c.reserve(p.size());
    for (const BigInt& v : p) {
        c.push_back(BigRational::from_bigint(v));
    }
    return BigRationalPoly::from_coeffs(std::move(c));
}

// --- Arithmetic modulo a prime p < 2^30 --------------------------------------
// Polynomials low degree first, trimmed; every product of two residues fits a uint64.
using Mod = std::vector<std::uint64_t>;

auto trim_mod(Mod& a) -> void {
    while (!a.empty() && a.back() == 0) {
        a.pop_back();
    }
}

[[nodiscard]] auto add_mod(Mod a, const Mod& b, std::uint64_t p) -> Mod {
    a.resize(std::max(a.size(), b.size()));
    std::ranges::transform(b, a, a.begin(),
                           [p](std::uint64_t y, std::uint64_t x) { return (x + y) % p; });
    trim_mod(a);
    return a;
}

[[nodiscard]] auto sub_mod(Mod a, const Mod& b, std::uint64_t p) -> Mod {
    a.resize(std::max(a.size(), b.size()));
    std::ranges::transform(b, a, a.begin(),
                           [p](std::uint64_t y, std::uint64_t x) { return (x + p - y) % p; });
    trim_mod(a);
    return a;
}

[[nodiscard]] auto mul_mod(const Mod& a, const Mod& b, std::uint64_t p) -> Mod {
    if (a.empty() || b.empty()) {
        return {};
    }
    Mod out(a.size() + b.size() - 1);
    auto row = out.begin();
    for (const std::uint64_t x : a) {
        std::ranges::transform(b, std::ranges::subrange(row, out.end()), row,
                               [&](std::uint64_t y, std::uint64_t acc) {
                                   return (acc + x * y) % p;
                               });
        ++row;
    }
    trim_mod(out);
    return out;
}

[[nodiscard]] auto power_mod(std::uint64_t base, std::uint64_t exp, std::uint64_t p)
    -> std::uint64_t {
    std::uint64_t out = 1;
    for (; exp > 0; exp >>= 1U) {
        if ((exp & 1U) != 0) {
            out = out * base % p;
        }
        base = base * base % p;
    }
    return out;
}

[[nodiscard]] auto inverse_residue(std::uint64_t a, std::uint64_t p) -> std::uint64_t {
    return power_mod(a, p - 2, p);
}

// (quotient, remainder) for a non-zero divisor.
[[nodiscard]] auto divmod_mod(Mod a, const Mod& b, std::uint64_t p) -> std::pair<Mod, Mod> {
    if (a.size() < b.size()) {
        return {Mod{}, std::move(a)};
    }
    Mod q(a.size() - b.size() + 1);
    const std::uint64_t lead = inverse_residue(b.back(), p);
    for (auto slot = q.rbegin(); slot != q.rend(); ++slot) {
        const std::uint64_t c = a.back() * lead % p;
        *slot = c;
        const auto tail = static_cast<std::ptrdiff_t>(b.size());
        std::ranges::transform(b, std::ranges::subrange(a.end() - tail, a.end()), a.end() - tail,
                               [&](std::uint64_t y, std::uint64_t x) {
                                   return (x + (p - c) * y) % p;
                               });
        a.pop_back();
    }
    trim_mod(a);
    trim_mod(q);
    return {std::move(q), std::move(a)};
}

[[nodiscard]] auto monic_mod(Mod a, std::uint64_t p) -> Mod {
    if (!a.empty()) {
        const std::uint64_t lead = inverse_residue(a.back(), p);
        for (std::uint64_t& c : a) {
            c = c * lead % p;
        }
    }
    return a;
}

[[nodiscard]] auto gcd_mod(Mod a, Mod b, std::uint64_t p) -> Mod {
    while (!b.empty()) {
        a = divmod_mod(std::move(a), b, p).second;
        std::swap(a, b);
    }
    return monic_mod(std::move(a), p);
}

// s with s a == 1 modulo m, for coprime a and m.
[[nodiscard]] auto inverse_mod(const Mod& a, const Mod& m, std::uint64_t p) -> Mod {
    Mod r0 = m;
    Mod r1 = divmod_mod(a, m, p).second;
    Mod s0;
    Mod s1{1};
    while (!r1.empty()) {
        auto [q, r] = divmod_mod(r0, r1, p);
        r0 = std::exchange(r1, std::move(r));
        Mod next = sub_mod(std::move(s0), mul_mod(q, s1, p), p);
        s0 = std::exchange(s1, std::move(next));
    }
    const std::uint64_t unit = inverse_residue(r0.front(), p);
    for (std::uint64_t& c : s0) {
        c = c * unit % p;
    }
    return divmod_mod(std::move(s0), m, p).second;
}

// a^exp modulo m.
[[nodiscard]] auto pow_poly(Mod a, std::uint64_t exp, const Mod& m, std::uint64_t p) -> Mod {
    Mod out{1};
    for (; exp > 0; exp >>= 1U) {
        if ((exp & 1U) != 0) {
            out = divmod_mod(mul_mod(out, a, p), m, p).second;
        }
        a = divmod_mod(mul_mod(a, a, p), m, p).second;
    }
    return out;
}

// The monic irreducible factors of a monic square-free f modulo an odd prime p: distinct
// degrees first, then Cantor-Zassenhaus splitting with a fixed seed.
[[nodiscard]] auto factor_mod(Mod f, std::uint64_t p) -> std::vector<Mod> {
    std::vector<Mod> out;
    std::mt19937_64 random(0x9E3779B9);
    const Mod x{0, 1};
    Mod frobenius = x;  // x^(p^d) modulo f
    for (std::size_t d = 1; 2 * d < f.size(); ++d) {
        frobenius = pow_poly(std::move(frobenius), p, f, p);
        Mod same = gcd_mod(sub_mod(frobenius, x, p), f, p);
        if (same.size() <= 1) {
            continue;
        }
        f = divmod_mod(std::move(f), same, p).first;
        frobenius = divmod_mod(std::move(frobenius), f, p).second;
        std::vector<Mod> open{std::move(same)};
        while (!open.empty()) {
            const Mod g = std::move(open.back());
            open.pop_back();
            if (g.size() == d + 1) {
                out.push_back(g);
                continue;
            }
            Mod h;
            do {
                Mod a(g.size() - 1);
                std::ranges::generate(a, [&] { return random() % p; });
                trim_mod(a);
                // a^((p^d - 1) / 2) = (a a^p ... a^(p^(d-1)))^((p - 1) / 2)
                Mod norm = a;
                Mod conjugate = a;
                for (std::size_t i = 1; i < d; ++i) {
                    conjugate = pow_poly(std::move(conjugate), p, g, p);
                    norm = divmod_mod(mul_mod(norm, conjugate, p), g, p).second;
                }
                h = gcd_mod(sub_mod(pow_poly(std::move(norm), (p - 1) / 2, g, p), Mod{1}, p), g, p);
            } while (h.size() <= 1 || h.size() >= g.size());
            open.push_back(divmod_mod(g, h, p).first);
            open.push_back(std::move(h));
        }
    }
    if (f.size() > 1) {
        out.push_back(std::move(f));  // what is left has one factor
    }
    return out;
}

[[nodiscard]] auto is_prime_word(std::uint64_t n) -> bool {
    for (std::uint64_t d = 3; d * d <= n; d += 2) {
        if (n % d == 0) {
            return false;
        }
    }
    return true;  // n is odd
}

// The residue of v in [0, m).
[[nodiscard]] auto residue(const BigInt& v, const BigInt& m) -> BigInt {
    const BigInt r = divmod_checked(v, m).second;
    return r.is_negative() ? r.add(m) : r;
}

[[nodiscard]] auto word_of(const BigInt& small) -> std::uint64_t { return small.to_u64().value_or(0); }

[[nodiscard]] auto reduce(const IntPoly& f, std::uint64_t p) -> Mod {
    const BigInt m = BigInt::from_u64(p);
    Mod out;
    for (const BigInt& c : f) {
        out.push_back(word_of(residue(c, m)));
    }
    trim_mod(out);
    return out;
}

// f modulo p made monic, if p keeps the degree of f and f stays square-free.
[[nodiscard]] auto good_image(const IntPoly& f, std::uint64_t p) -> std::optional<Mod> {
    const Mod image = reduce(f, p);
    if (image.size() != f.size()) {
        return std::nullopt;
    }
    Mod derivative;
    std::uint64_t k = 0;
    for (const std::uint64_t c : image | std::views::drop(1)) {
        derivative.push_back(++k % p * c % p);
    }
    trim_mod(derivative);
    if (derivative.empty() || gcd_mod(image, derivative, p).size() != 1) {
        return std::nullopt;
    }
    return monic_mod(image, p);
}

[[nodiscard]] auto product_over(const IntPoly& a, const IntPoly& b, const BigInt& m) -> IntPoly {
    IntPoly out(a.size() + b.size() - 1);
    auto row = out.begin();
    for (const BigInt& x : a) {
        auto to = row++;
        for (const BigInt& y : b) {
            *to = to->add(x.multiply(y));
            ++to;
        }
    }
    for (BigInt& c : out) {
        c = residue(c, m);
    }
    return out;
}

// Hensel lifting, one power of p at a time: monic g_i with f / lc(f) == prod g_i modulo p
// become the same modulo the first power of p above `bound`, which is returned.
[[nodiscard]] auto lift(const IntPoly& f, const std::vector<Mod>& factors, std::uint64_t p,
                        const BigInt& bound, std::vector<IntPoly>& lifted) -> BigInt {
    // cofactor[i] = (prod_{j != i} g_j)^-1 modulo g_i and p.
    std::vector<Mod> cofactor;
    for (std::size_t i = 0; i < factors.size(); ++i) {
        Mod others{1};
        for (std::size_t j = 0; j < factors.size(); ++j) {
            if (j != i) {
                others = mul_mod(others, factors.at(j), p);
            }
        }
        cofactor.push_back(inverse_mod(others, factors.at(i), p));
    }
    lifted.clear();
    for (const Mod& g : factors) {
        IntPoly wide;
        for (const std::uint64_t c : g) {
            wide.push_back(BigInt::from_u64(c));
        }
        lifted.push_back(std::move(wide));
    }
    const BigInt prime = BigInt::from_u64(p);
    BigInt modulus = prime;
    while (!(modulus > bound)) {
        const BigInt next = modulus.multiply(prime);
        // f / lc modulo p^(j+1): the inverse of lc by Newton's iteration.
        BigInt inverse =
            BigInt::from_u64(inverse_residue(word_of(residue(f.back(), prime)), p));
        for (BigInt at = prime; at < next; at = at.multiply(at)) {
            const BigInt error = BigInt::from_u64(2).subtract(f.back().multiply(inverse));
            inverse = residue(inverse.multiply(error), next);
        }
        IntPoly product{BigInt::from_u64(1)};
        for (const IntPoly& g : lifted) {
            product = product_over(product, g, next);
        }
        Mod error;
        auto have = product.begin();
        for (const BigInt& c : f) {
            const BigInt difference = residue(c.multiply(inverse).subtract(*have++), next);
            error.push_back(word_of(divide_checked(difference, modulus)));
        }
        trim_mod(error);
        auto s = cofactor.begin();
        auto g = factors.begin();
        for (IntPoly& up : lifted) {
            const Mod delta = divmod_mod(mul_mod(error, *s++, p), *g++, p).second;
            auto to = up.begin();
            for (const std::uint64_t c : delta) {
                *to = to->add(modulus.multiply(BigInt::from_u64(c)));
                ++to;
            }
        }
        modulus = next;
    }
    return modulus;
}

// Zassenhaus: the irreducible factors of a square-free primitive polynomial with a positive
// leading coefficient.
[[nodiscard]] auto factor_square_free(const IntPoly& input) -> Result<std::vector<IntPoly>> {
    using Factors = std::vector<IntPoly>;
    IntPoly f = input;
    if (ipoly_degree(f) <= 1) {
        return ipoly_degree(f) == 1 ? Factors{f} : Factors{};
    }

    std::uint64_t prime = 0;
    std::vector<Mod> modular;
    int tried = 0;
    for (std::uint64_t p = (std::uint64_t{1} << 30U) - 1; tried < kPrimeTrials && p > 1000; p -= 2) {
        if (!is_prime_word(p)) {
            continue;
        }
        const auto image = good_image(f, p);
        if (!image) {
            continue;
        }
        ++tried;
        auto found = factor_mod(*image, p);
        if (prime == 0 || found.size() < modular.size()) {
            prime = p;
            modular = std::move(found);
        }
        if (modular.size() == 1) {
            return Factors{f};  // irreducible modulo p, so over Q
        }
    }
    if (prime == 0) {
        return make_error<Factors>(MathError::not_implemented);
    }

    // Mignotte: a factor has coefficients below 2^n |f|_2, and its multiple with the leading
    // coefficient of f below |lc| times that.
    BigInt norm;
    for (const BigInt& c : f) {
        norm = norm.add(c.abs());
    }
    const BigInt bound =
        BigInt::from_u64(2).pow(f.size()).multiply(norm).multiply(f.back().abs());
    std::vector<IntPoly> lifted;
    const BigInt modulus = lift(f, modular, prime, bound, lifted);

    Factors out;
    std::int64_t budget = kRecombinationBudget;
    for (std::size_t size = 1; 2 * size <= lifted.size();) {
        std::vector<std::size_t> pick(size);
        std::ranges::iota(pick, std::size_t{0});
        bool split = false;
        while (true) {
            if (--budget < 0) {
                return make_error<Factors>(MathError::not_implemented);
            }
            IntPoly candidate{residue(f.back(), modulus)};
            for (const std::size_t i : pick) {
                candidate = product_over(candidate, lifted.at(i), modulus);
            }
            for (BigInt& c : candidate) {  // the representative nearest zero
                if (c.add(c) > modulus) {
                    c = c.subtract(modulus);
                }
            }
            const IntPoly g = ipoly_primitive_part(trim_int(std::move(candidate)));
            if (auto q = ipoly_divide_exact(f, g)) {
                out.push_back(g);
                f = *std::move(q);
                for (const std::size_t i : pick | std::views::reverse) {
                    lifted.erase(lifted.begin() + static_cast<std::ptrdiff_t>(i));
                }
                split = true;
                break;
            }
            // The next subset in lexicographic order.
            std::size_t k = size;
            while (k > 0 && pick.at(k - 1) == lifted.size() - size + k - 1) {
                --k;
            }
            if (k == 0) {
                break;
            }
            std::iota(pick.begin() + static_cast<std::ptrdiff_t>(k - 1), pick.end(),
                      pick.at(k - 1) + 1);
        }
        if (!split) {
            ++size;
        }
    }
    if (ipoly_degree(f) >= 1) {
        out.push_back(ipoly_primitive_part(f));
    }
    return out;
}

[[nodiscard]] auto derivative_of(const IntPoly& f) -> IntPoly {
    IntPoly out;
    std::int64_t k = 0;
    for (const BigInt& c : f | std::views::drop(1)) {
        out.push_back(c.multiply(BigInt::from_i64(++k)));
    }
    return trim_int(std::move(out));
}

// The primitive gcd of two integer polynomials, a non-zero, from its images modulo primes:
// Euclid over Q would let the coefficients grow without bound. Images of the lowest degree are
// combined by the Chinese remainder theorem until the combination divides both.
[[nodiscard]] auto integer_gcd(const IntPoly& a, const IntPoly& b) -> Result<IntPoly> {
    if (b.empty()) {
        return ipoly_primitive_part(a);
    }
    const BigInt lead = BigInt::gcd(a.back(), b.back());
    IntPoly combined;
    BigInt modulus = BigInt::from_i64(1);
    // Far more primes than the bit budget can need.
    int primes = 4000;
    for (std::uint64_t p = (std::uint64_t{1} << 30U) - 1; primes > 0; p -= 2) {
        if (!is_prime_word(p) || residue(lead, BigInt::from_u64(p)).is_zero()) {
            continue;
        }
        --primes;
        Mod image = gcd_mod(reduce(a, p), reduce(b, p), p);
        if (image.size() == 1) {
            return IntPoly{BigInt::from_i64(1)};
        }
        const std::uint64_t scale = word_of(residue(lead, BigInt::from_u64(p)));
        for (std::uint64_t& c : image) {
            c = c * scale % p;
        }
        if (combined.empty() || image.size() < combined.size()) {
            combined.clear();
            for (const std::uint64_t c : image) {
                combined.push_back(BigInt::from_u64(c));
            }
            modulus = BigInt::from_u64(p);
        } else if (image.size() > combined.size()) {
            continue;  // an unlucky prime
        } else {
            const std::uint64_t inverse =
                inverse_residue(word_of(residue(modulus, BigInt::from_u64(p))), p);
            auto with = image.begin();
            for (BigInt& c : combined) {
                const std::uint64_t have = word_of(residue(c, BigInt::from_u64(p)));
                const std::uint64_t step = (*with++ + p - have) % p * inverse % p;
                c = c.add(modulus.multiply(BigInt::from_u64(step)));
            }
            modulus = modulus.multiply(BigInt::from_u64(p));
        }
        IntPoly candidate = combined;
        for (BigInt& c : candidate) {
            if (c.add(c) > modulus) {
                c = c.subtract(modulus);
            }
        }
        const IntPoly g = ipoly_primitive_part(trim_int(std::move(candidate)));
        if (ipoly_divide_exact(a, g) && ipoly_divide_exact(b, g)) {
            return g;
        }
    }
    return make_error<IntPoly>(MathError::not_implemented);
}

// Yun: (square-free primitive factor, multiplicity) pairs whose product is the primitive f. It
// is skipped when a modular image already shows that f is square-free.
[[nodiscard]] auto square_free_parts(const IntPoly& f)
    -> Result<std::vector<std::pair<IntPoly, std::int64_t>>> {
    using Parts = std::vector<std::pair<IntPoly, std::int64_t>>;
    const IntPoly prim = ipoly_primitive_part(f);
    for (const std::uint64_t p : {std::uint64_t{1073741789}, std::uint64_t{1073741783}}) {
        if (good_image(prim, p)) {
            return Parts{{prim, 1}};
        }
    }
    const IntPoly slope = derivative_of(prim);
    return integer_gcd(prim, slope).and_then([&](const auto& common) -> Result<Parts> {
        // The divisors are primitive and divide over Q, hence over Z: the quotients exist.
        const auto quotient = [](const IntPoly& x, const IntPoly& y) {
            return ipoly_divide_exact(x, y).value_or(IntPoly{});
        };
        const auto minus_slope = [](IntPoly x, const IntPoly& y) {
            const IntPoly dy = derivative_of(y);
            x.resize(std::max(x.size(), dy.size()));
            std::ranges::transform(dy, x, x.begin(),
                                   [](const BigInt& v, const BigInt& u) { return u.subtract(v); });
            return trim_int(std::move(x));
        };
        IntPoly b = quotient(prim, common);
        IntPoly d = minus_slope(quotient(slope, common), b);
        Parts out;
        std::int64_t i = 1;
        return try_repeat([&] { return ipoly_degree(b) >= 1; }, [&]() -> Result<void> {
            return integer_gcd(b, d).transform([&](auto part) {
                b = quotient(b, part);
                d = minus_slope(quotient(d, part), b);
                if (ipoly_degree(part) >= 1) {
                    out.emplace_back(std::move(part), i);
                }
                ++i;
            });
        }).and_then([&]() -> Result<Parts> { return std::move(out); });
    });
}

}  // namespace

auto factor_over_Q(const BigRationalPoly& p)
    -> Result<std::vector<std::pair<BigRationalPoly, std::int64_t>>> {
    using Out = std::vector<std::pair<BigRationalPoly, std::int64_t>>;
    if (p.is_zero()) {
        return make_error<Out>(MathError::domain_error);  // every value is a root
    }

    if (p.degree() > kMaxFactorDegree) {
        return make_error<Out>(MathError::not_implemented);
    }
    std::size_t total = 0;
    for (const BigRational& c : p.coefficients()) {
        total += (c.numerator().to_string().size() + c.denominator().to_string().size()) * 10 / 3;
    }
    if (total > kMaxFactorBits) {
        return make_error<Out>(MathError::not_implemented);
    }
    const IntPoly ip = to_integer_polynomial(p);  // exact, unbounded (never overflows)
    if (ipoly_degree(ip) <= 0) {
        return Out{};  // nonzero constant: no non-unit factors
    }

    // Yun; product of factor^mult = prim(ip)
    return square_free_parts(ip).and_then([&](const auto& sqf) -> Result<Out> {

        Out out;
        return try_for_each(sqf, [&](const auto& entry) -> Result<void> {
            const auto& [sf, mult] = entry;
            return factor_square_free(sf).and_then([&](const auto& irr) -> Result<void> {
                for (const IntPoly& g : irr) {
                    BigRationalPoly rg = ipoly_to_bigratpoly(g);
                    // Distinct square-free factors are pairwise coprime, so an irreducible cannot
                    // recur across them; the merge is a defensive combine of equal factors.
                    const auto it = std::ranges::find_if(
                        out, [&](const auto& e) { return e.first.is_equal(rg); });
                    if (it != out.end()) {
                        it->second += mult;
                    } else {
                        out.emplace_back(std::move(rg), mult);
                    }
                }
                return {};
            });
        }).and_then([&]() -> Result<Out> { return std::move(out); });
    });
}

}  // namespace nimblecas
