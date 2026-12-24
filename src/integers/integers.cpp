// NimbleCAS elementary and computational number theory on BigInt.
// @author Olumuyiwa Oluwasanmi

module nimblecas.integers;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.numbertheory;

namespace nimblecas::integers {
namespace {

constexpr std::uint64_t kMaxSequence = 100000;
constexpr std::uint64_t kMaxList = 100000;
// The largest prime whose discrete logarithm is searched: its square root bounds the table.
constexpr std::uint64_t kMaxSubgroup = 1000000000000ULL;
constexpr int kProofDepth = 24;
constexpr int kProofWork = 8;

auto big(std::uint64_t v) -> BigInt { return BigInt::from_u64(v); }
auto one() -> BigInt { return big(1); }

auto limit() -> const BigInt& {
    static const BigInt bound = big(2).pow(2048);
    return bound;
}
auto too_large(const BigInt& n) -> bool { return n.abs() > limit(); }

auto proven_bound() -> const BigInt& {
    static const BigInt bound = big(3317044064679).multiply(big(1000000000000)).add(big(887385961981));
    return bound;
}

// Division for divisors that are not 0 by the course of the computation. It is total: a = q b + r
// holds for b = 0 too, with the quotient 0 and the remainder a.
auto quotient(const BigInt& a, const BigInt& b) -> BigInt { return a.divide(b).value_or(BigInt{}); }
auto remainder(const BigInt& a, const BigInt& b) -> BigInt { return a.mod(b).value_or(a); }
auto divides(const BigInt& d, const BigInt& n) -> bool { return remainder(n, d).is_zero(); }
// The remainder in [0, m), m > 0.
auto reduce(const BigInt& a, const BigInt& m) -> BigInt {
    BigInt r = remainder(a, m);
    return r.is_negative() ? r.add(m) : r;
}
auto is_even(const BigInt& n) -> bool { return divides(big(2), n); }
auto times(const BigInt& a, const BigInt& b, const BigInt& m) -> BigInt {
    return reduce(a.multiply(b), m);
}
// e >= 0, m > 0. Without them the answer is 0, which no caller takes for the power of a unit.
auto power(const BigInt& a, const BigInt& e, const BigInt& m) -> BigInt {
    return reduce(a, m).modpow(e, m).value_or(BigInt{});
}
// The y with k y = a (mod m), k a unit modulo m.
auto divide_mod(const BigInt& a, const BigInt& k, const BigInt& m) -> Result<BigInt> {
    if (m == one()) {
        return BigInt{};
    }
    return mod_inverse(reduce(k, m), m).transform([&](const BigInt& inverse) { return times(a, inverse, m); });
}
// x, x step, x step^2, ... modulo m.
auto progression(BigInt x, const BigInt& step, std::uint64_t count, const BigInt& m) -> std::vector<BigInt> {
    std::vector<BigInt> out;
    for (std::uint64_t i = 0; i < count; ++i) {
        out.push_back(x);
        x = times(x, step, m);
    }
    return out;
}

auto small(const BigInt& n) -> std::optional<std::uint64_t> { return n.to_u64(); }

// floor(n^(1/k)) for n >= 0, k >= 1, by Newton's iteration from above.
auto floor_root(const BigInt& n, std::uint32_t k) -> BigInt {
    if (n <= one() || k == 1) {
        return n;
    }
    // An upper bound: the first power of two whose k-th power exceeds n.
    std::uint64_t bits = 0;
    for (std::uint64_t step = 2048; step > 0; step /= 2) {
        if (big(2).pow(bits + step) <= n) {
            bits += step;
        }
    }
    if (k > bits) {
        return one();
    }
    BigInt x = big(2).pow(bits / k + 1);
    const BigInt degree = big(k);
    const BigInt rest = big(k - 1);
    while (true) {
        const BigInt next = quotient(rest.multiply(x).add(quotient(n, x.pow(k - 1))), degree);
        if (next >= x) {
            return x;
        }
        x = next;
    }
}

auto square_root_of_square(const BigInt& n) -> std::optional<BigInt> {
    if (n.is_negative()) {
        return std::nullopt;
    }
    BigInt r = floor_root(n, 2);
    return r.multiply(r) == n ? std::optional{std::move(r)} : std::nullopt;
}

// ---- primality -------------------------------------------------------------------------------

// n odd and > 2, a in [2, n - 2] or a multiple of n: true when a does not witness compositeness.
auto strong_probable_prime(const BigInt& n, const BigInt& base) -> bool {
    const BigInt a = reduce(base, n);
    if (a.is_zero()) {
        return true;
    }
    const BigInt minus_one = n.subtract(one());
    BigInt d = minus_one;
    std::uint64_t s = 0;
    while (is_even(d)) {
        d = quotient(d, big(2));
        ++s;
    }
    BigInt x = power(a, d, n);
    if (x == one() || x == minus_one) {
        return true;
    }
    for (std::uint64_t i = 1; i < s; ++i) {
        x = times(x, x, n);
        if (x == minus_one) {
            return true;
        }
    }
    return false;
}

constexpr std::array<std::uint64_t, 13> kBases{2,  3,  5,  7,  11, 13, 17,
                                               19, 23, 29, 31, 37, 41};

// Exact below proven_bound().
auto miller_rabin(const BigInt& n) -> bool {
    if (n < big(2)) {
        return false;
    }
    for (const std::uint64_t p : kBases) {
        if (divides(big(p), n)) {
            return n == big(p);
        }
    }
    return std::ranges::all_of(kBases, [&](std::uint64_t a) {
        return strong_probable_prime(n, big(a));
    });
}

// The strong Lucas test with Selfridge's parameters, n odd and > 41.
auto strong_lucas(const BigInt& n) -> bool {
    if (square_root_of_square(n)) {
        return false;
    }
    std::int64_t d = 5;
    while (true) {
        const auto j = jacobi_symbol(BigInt::from_i64(d), n);
        if (!j) {
            return false;
        }
        if (*j == -1) {
            break;
        }
        if (*j == 0 && n != big(static_cast<std::uint64_t>(std::abs(d)))) {
            return false;
        }
        d = d > 0 ? -(d + 2) : -(d - 2);
    }
    const BigInt D = reduce(BigInt::from_i64(d), n);
    const BigInt Q = reduce(BigInt::from_i64((1 - d) / 4), n);
    BigInt exponent = n.add(one());
    std::uint64_t s = 0;
    while (is_even(exponent)) {
        exponent = quotient(exponent, big(2));
        ++s;
    }
    std::vector<bool> bits;
    for (BigInt e = exponent; !e.is_zero(); e = quotient(e, big(2))) {
        bits.push_back(!is_even(e));
    }
    const auto halve = [&](const BigInt& v) {
        return quotient(is_even(v) ? v : v.add(n), big(2));
    };
    // U_1 = 1, V_1 = P = 1, and Q^1; then double and add along the bits of the exponent.
    BigInt u = one();
    BigInt v = one();
    BigInt q = Q;
    for (auto bit = std::next(bits.rbegin()); bit != bits.rend(); ++bit) {
        u = times(u, v, n);
        v = reduce(v.multiply(v).subtract(q.add(q)), n);
        q = times(q, q, n);
        if (*bit) {
            const BigInt next_u = halve(reduce(u.add(v), n));
            v = halve(reduce(times(D, u, n).add(v), n));
            u = next_u;
            q = times(q, Q, n);
        }
    }
    if (u.is_zero() || v.is_zero()) {
        return true;
    }
    for (std::uint64_t r = 1; r < s; ++r) {
        v = reduce(v.multiply(v).subtract(q.add(q)), n);
        q = times(q, q, n);
        if (v.is_zero()) {
            return true;
        }
    }
    return false;
}

auto baillie_psw(const BigInt& n) -> bool {
    if (n < proven_bound()) {
        return miller_rabin(n);
    }
    for (const std::uint64_t p : kBases) {
        if (divides(big(p), n)) {
            return false;
        }
    }
    return strong_probable_prime(n, big(2)) && strong_lucas(n);
}

// ---- factoring -------------------------------------------------------------------------------

auto sieve(std::uint64_t upto) -> std::vector<std::uint64_t> {
    std::vector<std::uint64_t> primes;
    if (upto < 2) {
        return primes;
    }
    std::vector<bool> composite(upto + 1);
    for (std::uint64_t i = 2; i <= upto; ++i) {
        if (composite[i]) {
            continue;
        }
        primes.push_back(i);
        for (std::uint64_t j = i * i; j <= upto; j += i) {
            composite[j] = true;
        }
    }
    return primes;
}

auto proper(const BigInt& g, const BigInt& n) -> bool { return g > one() && g < n; }

// Brent's cycle search on x -> x^2 + c, the differences multiplied in blocks before each gcd.
auto rho(const BigInt& n, std::uint64_t iterations) -> std::optional<BigInt> {
    if (is_even(n)) {
        return big(2);
    }
    constexpr std::uint64_t kBlock = 64;
    std::uint64_t used = 0;
    for (std::uint64_t c = 1; used < iterations; ++c) {
        const BigInt shift = big(c);
        const auto step = [&](const BigInt& v) { return reduce(v.multiply(v).add(shift), n); };
        BigInt y = big(2);
        BigInt x = y;
        BigInt saved = y;
        BigInt g = one();
        BigInt product = one();
        for (std::uint64_t r = 1; g == one() && used < iterations; r *= 2) {
            x = y;
            for (std::uint64_t i = 0; i < r; ++i) {
                y = step(y);
            }
            used += r;
            for (std::uint64_t k = 0; k < r && g == one() && used < iterations; k += kBlock) {
                saved = y;
                for (std::uint64_t i = 0; i < std::min(kBlock, r - k); ++i) {
                    y = step(y);
                    product = times(product, x.subtract(y).abs(), n);
                    ++used;
                }
                g = BigInt::gcd(product, n);
            }
        }
        if (g == n) {
            // The block held every factor at once: walk it again one step at a time.
            g = one();
            for (std::uint64_t i = 0; i < kBlock && g == one(); ++i) {
                saved = step(saved);
                g = BigInt::gcd(x.subtract(saved).abs(), n);
            }
        }
        if (proper(g, n)) {
            return g;
        }
    }
    return std::nullopt;
}

auto p_minus_1(const BigInt& n, std::uint64_t bound) -> std::optional<BigInt> {
    bound = std::min<std::uint64_t>(bound, 500000);
    const auto primes = sieve(20 * bound);
    BigInt a = big(3);  // 2 has the same small order modulo every factor of a Mersenne number
    std::size_t index = 0;
    for (const std::uint64_t p : primes) {
        if (p > bound) {
            break;
        }
        std::uint64_t q = p;
        while (q <= bound / p) {
            q *= p;
        }
        a = power(a, big(q), n);
        if (++index % 100 == 0 && BigInt::gcd(a.subtract(one()), n) != one()) {
            break;
        }
    }
    BigInt g = BigInt::gcd(a.subtract(one()), n);
    if (g != one()) {
        return proper(g, n) ? std::optional{g} : std::nullopt;
    }
    // Stage 2: one further prime up to 20 times the bound.
    std::map<std::uint64_t, BigInt> gaps;
    std::uint64_t previous = 0;
    BigInt x;
    BigInt product = one();
    std::size_t count = 0;
    for (const std::uint64_t p : primes) {
        if (p <= bound) {
            continue;
        }
        if (previous == 0) {
            x = power(a, big(p), n);
        } else {
            auto found = gaps.find(p - previous);
            if (found == gaps.end()) {
                found = gaps.emplace(p - previous, power(a, big(p - previous), n)).first;
            }
            x = times(x, found->second, n);
        }
        previous = p;
        product = times(product, x.subtract(one()), n);
        if (++count % 100 == 0) {
            g = BigInt::gcd(product, n);
            if (g != one()) {
                break;
            }
        }
    }
    g = BigInt::gcd(product, n);
    return proper(g, n) ? std::optional{g} : std::nullopt;
}

// A point of a Montgomery curve B y^2 = x^3 + A x^2 + x in projective x-coordinates.
struct Point {
    BigInt x;
    BigInt z;
};

auto ecm(const BigInt& n, std::uint64_t bound, std::uint64_t curves, std::uint64_t seed)
    -> std::optional<BigInt> {
    bound = std::min<std::uint64_t>(bound, 1000000);
    const auto primes = sieve(bound);
    std::mt19937_64 random(seed);
    for (std::uint64_t curve = 0; curve < curves; ++curve) {
        // Suyama's parametrization: the group order is divisible by 12.
        const BigInt sigma = big(6 + random() % 1000000007ULL);
        const BigInt u = reduce(sigma.multiply(sigma).subtract(big(5)), n);
        const BigInt v = times(big(4), sigma, n);
        const BigInt u3 = times(times(u, u, n), u, n);
        const BigInt v3 = times(times(v, v, n), v, n);
        const BigInt diff = reduce(v.subtract(u), n);
        const BigInt numerator = times(times(times(diff, diff, n), diff, n),
                                       reduce(big(3).multiply(u).add(v), n), n);
        const BigInt denominator = times(big(16), times(u3, v, n), n);
        const auto inverse = mod_inverse(denominator, n);
        if (!inverse) {
            const BigInt g = BigInt::gcd(denominator, n);
            if (proper(g, n)) {
                return g;
            }
            continue;
        }
        const BigInt a24 = times(numerator, *inverse, n);  // (A + 2) / 4
        const auto twice = [&](const Point& p) {
            const BigInt s = reduce(p.x.add(p.z), n);
            const BigInt d = reduce(p.x.subtract(p.z), n);
            const BigInt s2 = times(s, s, n);
            const BigInt d2 = times(d, d, n);
            const BigInt t = reduce(s2.subtract(d2), n);
            return Point{times(s2, d2, n), times(t, reduce(d2.add(times(a24, t, n)), n), n)};
        };
        const auto add = [&](const Point& p, const Point& q, const Point& base) {
            const BigInt s = times(reduce(p.x.subtract(p.z), n), reduce(q.x.add(q.z), n), n);
            const BigInt d = times(reduce(p.x.add(p.z), n), reduce(q.x.subtract(q.z), n), n);
            const BigInt sum = reduce(s.add(d), n);
            const BigInt difference = reduce(s.subtract(d), n);
            return Point{times(base.z, times(sum, sum, n), n),
                         times(base.x, times(difference, difference, n), n)};
        };
        Point q{u3, v3};
        for (const std::uint64_t p : primes) {
            std::uint64_t k = p;
            while (k <= bound / p) {
                k *= p;
            }
            Point low = q;
            Point high = twice(q);
            for (int bit = std::bit_width(k) - 2; bit >= 0; --bit) {
                if (((k >> bit) & 1U) != 0) {
                    low = add(high, low, q);
                    high = twice(high);
                } else {
                    high = add(high, low, q);
                    low = twice(low);
                }
            }
            q = low;
        }
        const BigInt g = BigInt::gcd(q.z, n);
        if (proper(g, n)) {
            return g;
        }
    }
    return std::nullopt;
}

// A k with n = root^k, k >= 2, the root having no prime factor below `floor`.
auto perfect_power(const BigInt& n, std::uint64_t floor)
    -> std::optional<std::pair<BigInt, std::uint32_t>> {
    const std::uint64_t smallest = std::max<std::uint64_t>(floor, 2);
    for (std::uint32_t k = 2; big(smallest).pow(k) <= n; ++k) {
        BigInt r = floor_root(n, k);
        if (r.pow(k) == n) {
            return std::pair{std::move(r), k};
        }
    }
    return std::nullopt;
}

struct Splitting {
    std::map<BigInt, std::uint32_t> primes;  // Baillie-PSW probable primes, or proved
    std::vector<BigInt> unfactored;
};

// n >= 1.
auto split(const BigInt& n, const Budget& budget) -> Splitting {
    Splitting out;
    const std::uint64_t trial = std::min<std::uint64_t>(budget.trial_limit, 10000000);
    BigInt rest = n;
    static const std::vector<std::uint64_t> standard = sieve(100000);
    const std::vector<std::uint64_t> wider = trial > 100000 ? sieve(trial)
                                                            : std::vector<std::uint64_t>{};
    const auto& divisors = trial > 100000 ? wider : standard;
    std::uint64_t reached = 1;
    for (const std::uint64_t p : divisors) {
        if (p > trial || rest == one()) {
            break;
        }
        if (const auto machine = small(rest)) {
            std::uint64_t m = *machine;
            if (p > m / p) {
                break;
            }
            if (m % p != 0) {
                reached = p;
                continue;
            }
        }
        const BigInt prime = big(p);
        while (divides(prime, rest)) {
            rest = quotient(rest, prime);
            ++out.primes[prime];
        }
        reached = p;
    }
    std::vector<std::pair<BigInt, std::uint32_t>> pending;
    if (rest > one()) {
        pending.emplace_back(rest, 1);
    }
    while (!pending.empty()) {
        const auto [m, multiplicity] = pending.back();
        pending.pop_back();
        if (m <= big(reached).multiply(big(reached)) || baillie_psw(m)) {
            out.primes[m] += multiplicity;
            continue;
        }
        if (const auto root = perfect_power(m, reached)) {
            pending.emplace_back(root->first, multiplicity * root->second);
            continue;
        }
        auto found = rho(m, budget.rho_iterations);
        if (!found) {
            found = p_minus_1(m, budget.p1_bound);
        }
        if (!found) {
            found = ecm(m, budget.ecm_bound, budget.ecm_curves, 1);
        }
        if (!found) {
            for (std::uint32_t i = 0; i < multiplicity; ++i) {
                out.unfactored.push_back(m);
            }
            continue;
        }
        pending.emplace_back(*found, multiplicity);
        pending.emplace_back(quotient(m, *found), multiplicity);
    }
    std::ranges::sort(out.unfactored);
    return out;
}

// Appends the Pocklington steps for the probable prime n; false when no proof was found.
// `work` counts the factorizations of n - 1 still allowed over the whole proof, and each of them
// runs on a lighter budget: a proof that needs more is reported as not found.
auto prove(const BigInt& n, const Budget& budget, int depth, int& work,
           std::vector<PocklingtonStep>& steps) -> bool {
    if (n < proven_bound()) {
        return miller_rabin(n);
    }
    if (std::ranges::any_of(steps, [&](const PocklingtonStep& s) { return s.n == n; })) {
        return true;
    }
    if (depth <= 0 || work <= 0) {
        return false;
    }
    --work;
    const BigInt minus_one = n.subtract(one());
    const Budget light{.trial_limit = budget.trial_limit,
                       .rho_iterations = std::min<std::uint64_t>(budget.rho_iterations, 20000),
                       .p1_bound = std::min<std::uint64_t>(budget.p1_bound, 20000),
                       .ecm_bound = std::min<std::uint64_t>(budget.ecm_bound, 500),
                       .ecm_curves = std::min<std::uint64_t>(budget.ecm_curves, 6)};
    const Splitting parts = split(minus_one, light);
    PocklingtonStep step{n, {}};
    std::vector<PocklingtonStep> below;
    BigInt covered = one();
    // Large primes first: they reach sqrt(n) with the fewest witnesses.
    for (auto it = parts.primes.rbegin(); it != parts.primes.rend(); ++it) {
        if (covered.multiply(covered) > n) {
            break;
        }
        const BigInt& q = it->first;
        if (!prove(q, budget, depth - 1, work, below)) {
            continue;
        }
        bool witnessed = false;
        for (std::uint64_t a = 2; a < 200 && !witnessed; ++a) {
            if (power(big(a), minus_one, n) != one()) {
                return false;  // n is composite
            }
            const BigInt y = power(big(a), quotient(minus_one, q), n);
            if (BigInt::gcd(y.subtract(one()), n) == one()) {
                step.witnesses.push_back({q, big(a)});
                witnessed = true;
            }
        }
        if (witnessed) {
            covered = covered.multiply(q.pow(it->second));
        }
    }
    if (covered.multiply(covered) <= n) {
        return false;
    }
    steps.push_back(std::move(step));
    std::ranges::move(below, std::back_inserter(steps));
    return true;
}

auto check_positive(const BigInt& n) -> Result<void> {
    if (n.sign() <= 0) {
        return make_error<void>(MathError::domain_error);
    }
    if (too_large(n)) {
        return make_error<void>(MathError::overflow);
    }
    return {};
}

// The complete factorization of n >= 1.
auto factored(const BigInt& n, const Budget& budget) -> Result<std::map<BigInt, std::uint32_t>> {
    return check_positive(n).and_then([&]() -> Result<std::map<BigInt, std::uint32_t>> {
        Splitting s = split(n, budget);
        if (!s.unfactored.empty()) {
            return make_error<std::map<BigInt, std::uint32_t>>(MathError::not_converged);
        }
        return std::move(s.primes);
    });
}

using Primes = std::map<BigInt, std::uint32_t>;

auto totient_of(const Primes& primes) -> BigInt {
    BigInt phi = one();
    for (const auto& [p, e] : primes) {
        phi = phi.multiply(p.pow(e - 1)).multiply(p.subtract(one()));
    }
    return phi;
}

// The order of the unit a modulo m, from a multiple of it and that multiple's factorization.
auto order_from(const BigInt& a, const BigInt& m, BigInt order, const Primes& primes) -> BigInt {
    for (const auto& [p, e] : primes) {
        for (std::uint32_t i = 0; i < e && divides(p, order); ++i) {
            const BigInt candidate = quotient(order, p);
            if (power(a, candidate, m) != reduce(one(), m)) {
                break;
            }
            order = candidate;
        }
    }
    return order;
}

struct UnitOrder {
    BigInt order;
    Primes primes;  // of the order
};

auto unit_order(const BigInt& a, const BigInt& m, const Budget& budget) -> Result<UnitOrder> {
    return factored(m, budget).and_then([&](const auto& modulus) -> Result<UnitOrder> {
        // The group exponent is a product over the prime powers, so their factorizations suffice.
        Primes multiple;
        return try_for_each(modulus, [&](const auto& entry) -> Result<void> {
            const auto& [p, e] = entry;
            return factored(p.subtract(one()), budget).transform([&](const auto& below) {
                Primes local = below;
                if (e > 1) {
                    local[p] += e - 1;
                }
                for (const auto& [q, f] : local) {
                    multiple[q] = std::max(multiple[q], f);
                }
            });
        }).and_then([&]() -> Result<UnitOrder> {
            BigInt exponent = one();
            for (const auto& [q, f] : multiple) {
                exponent = exponent.multiply(q.pow(f));
            }
            UnitOrder out{order_from(a, m, exponent, multiple), {}};
            for (const auto& [q, f] : multiple) {
                BigInt rest = out.order;
                while (divides(q, rest)) {
                    rest = quotient(rest, q);
                    ++out.primes[q];
                }
            }
            return std::move(out);
        });
    });
}

// x with x = a (mod m) and x = b (mod n) for coprime m and n.
auto combine(const BigInt& a, const BigInt& m, const BigInt& b, const BigInt& n) -> BigInt {
    const BigInt inverse = mod_inverse(reduce(m, n), n).value_or(BigInt{});
    const BigInt t = times(reduce(b.subtract(a), n), inverse, n);
    return reduce(a.add(m.multiply(t)), m.multiply(n));
}

// The x in [0, q) with g^x = h modulo m, g of prime order q.
auto baby_giant(const BigInt& g, const BigInt& h, const BigInt& m, std::uint64_t q)
    -> std::optional<std::uint64_t> {
    auto step = static_cast<std::uint64_t>(std::sqrt(static_cast<double>(q))) + 1;
    std::map<BigInt, std::uint64_t> table;
    BigInt x = reduce(one(), m);
    for (std::uint64_t j = 0; j < step; ++j) {
        table.try_emplace(x, j);
        x = times(x, g, m);
    }
    const BigInt giant = mod_inverse(x, m).value_or(BigInt{});
    BigInt y = h;
    for (std::uint64_t i = 0; i < step; ++i) {
        if (const auto found = table.find(y); found != table.end()) {
            return i * step + found->second;
        }
        y = times(y, giant, m);
    }
    return std::nullopt;
}

// The x in [0, q^e) with g^x = h modulo m, g of order q^e; one digit in base q at a time.
auto prime_power_log(const BigInt& g, const BigInt& h, const BigInt& m, const BigInt& q,
                     std::uint32_t e) -> Result<std::optional<BigInt>> {
    using Answer = Result<std::optional<BigInt>>;
    const auto machine = small(q);
    if (!machine || *machine > kMaxSubgroup) {
        return make_error<std::optional<BigInt>>(MathError::not_converged);
    }
    return mod_inverse(g, m).and_then([&](const auto& inverse) -> Result<std::optional<BigInt>> {
        const BigInt generator = power(g, q.pow(e - 1), m);
        BigInt x;
        BigInt place = one();
        for (std::uint32_t k = 0; k < e; ++k) {
            const BigInt target = power(times(h, power(inverse, x, m), m), q.pow(e - 1 - k), m);
            const auto digit = baby_giant(generator, target, m, *machine);
            if (!digit) {
                return Answer{std::nullopt};
            }
            x = x.add(place.multiply(big(*digit)));
            place = place.multiply(q);
        }
        return Answer{x};
    });
}

// The x in [0, order) with g^x = h, g and h units modulo m.
auto unit_log(const BigInt& g, const BigInt& h, const BigInt& m, const UnitOrder& order)
    -> Result<std::optional<BigInt>> {
    using Answer = Result<std::optional<BigInt>>;
    BigInt x;
    BigInt modulus = one();
    for (const auto& [q, e] : order.primes) {
        const BigInt part = q.pow(e);
        const BigInt cofactor = quotient(order.order, part);
        const auto local = prime_power_log(power(g, cofactor, m), power(h, cofactor, m), m, q, e);
        if (!local || !*local) {
            return local;
        }
        x = combine(x, modulus, **local, part);
        modulus = modulus.multiply(part);
    }
    return power(g, x, m) == reduce(h, m) ? Answer{x} : Answer{std::nullopt};
}

// prime_power_log where the logarithm exists by the choice of g.
auto required_log(const BigInt& g, const BigInt& h, const BigInt& m, const BigInt& q, std::uint32_t e) -> Result<BigInt> {
    return prime_power_log(g, h, m, q, e).and_then([](const std::optional<BigInt>& x) {
        return x ? Result<BigInt>{*x} : make_error<BigInt>(MathError::undefined_value);
    });
}

// ---- roots -----------------------------------------------------------------------------------

using Roots = Result<std::vector<BigInt>>;

// The k-th roots of the unit u in the cyclic units modulo p^f, p odd. Only the Sylow subgroups
// for primes of k need a logarithm; on the rest the k-th root is a power.
auto cyclic_roots(const BigInt& u, std::uint64_t k, const BigInt& p, std::uint32_t f,
                  const Budget& budget) -> Roots {
    const BigInt m = p.pow(f);
    const BigInt group = p.pow(f - 1).multiply(p.subtract(one()));
    const std::uint64_t d = *small(BigInt::gcd(big(k), group));
    if (power(u, quotient(group, big(d)), m) != one()) {
        return std::vector<BigInt>{};
    }
    if (d > kMaxList) {
        return make_error<std::vector<BigInt>>(MathError::overflow);
    }
    struct Sylow {
        BigInt q;
        std::uint32_t s;
        BigInt size;
    };
    struct Found {
        BigInt root;
        BigInt unity;  // a generator of the roots of unity of the parts so far
    };
    // The root in the Sylow subgroup of q, times what was found before.
    const auto with_part = [&](Found found, const Sylow& part, const BigInt& component) -> Result<Found> {
        const auto& [q, s, size] = part;
        BigInt generator = one();
        for (std::uint64_t z = 2;; ++z) {
            if (BigInt::gcd(big(z), p) != one() || power(big(z), quotient(group, q), m) == one()) {
                continue;
            }
            generator = power(big(z), quotient(group, size), m);
            break;
        }
        const BigInt common = BigInt::gcd(big(k), size);
        const BigInt period = quotient(size, common);
        // Solve k y = log (mod q^s).
        return required_log(generator, component, m, q, s)
            .and_then([&](const BigInt& log) { return divide_mod(quotient(log, common), quotient(big(k), common), period); })
            .transform([&](const BigInt& y) {
                return Found{times(found.root, power(generator, y, m), m), times(found.unity, power(generator, period, m), m)};
            });
    };
    return factored(big(d), budget).and_then([&](const Primes& primes) {
        std::vector<Sylow> parts;
        BigInt sylow = one();
        for (const auto& [q, unused] : primes) {
            std::uint32_t s = 0;
            for (BigInt rest = group; divides(q, rest); rest = quotient(rest, q)) {
                ++s;
            }
            parts.push_back({q, s, q.pow(s)});
            sylow = sylow.multiply(q.pow(s));
        }
        const BigInt rest = quotient(group, sylow);
        // u = u_sylow * u_rest by the idempotents of the two coprime orders.
        const BigInt to_rest = combine(BigInt{}, sylow, one(), rest);
        const BigInt to_sylow = combine(one(), sylow, BigInt{}, rest);
        const BigInt u_sylow = power(u, to_sylow, m);
        return divide_mod(one(), big(k), rest).and_then([&](const BigInt& inverse) {
            return try_fold(parts, Found{power(power(u, to_rest, m), inverse, m), one()}, [&](Found found, const Sylow& part) {
                const BigInt component = power(u_sylow, combine(one(), part.size, BigInt{}, quotient(sylow, part.size)), m);
                return with_part(std::move(found), part, component);
            });
        });
    }).transform([&](const Found& found) { return progression(found.root, found.unity, d, m); });
}

// The k-th roots of the odd u modulo 2^f: the units are {1, -1} times the powers of 5.
auto two_adic_roots(const BigInt& u, std::uint64_t k, std::uint32_t f) -> Roots {
    const BigInt m = big(2).pow(f);
    if (f <= 2) {
        std::vector<BigInt> out;
        for (BigInt x = one(); x < m; x = x.add(big(2))) {
            if (power(x, big(k), m) == reduce(u, m)) {
                out.push_back(x);
            }
        }
        return out;
    }
    const bool negative = reduce(u, big(4)) == big(3);
    if (negative && k % 2 == 0) {
        return std::vector<BigInt>{};
    }
    const BigInt order = big(2).pow(f - 2);
    return required_log(big(5), negative ? reduce(u.negate(), m) : reduce(u, m), m, big(2), f - 2).and_then([&](const BigInt& log) -> Roots {
        const BigInt common = BigInt::gcd(big(k), order);
        if (!divides(common, log)) {
            return std::vector<BigInt>{};
        }
        const std::uint64_t count = *small(common);
        if (count > kMaxList / 2) {
            return make_error<std::vector<BigInt>>(MathError::overflow);
        }
        const BigInt period = quotient(order, common);
        return divide_mod(quotient(log, common), quotient(big(k), common), period).transform([&](const BigInt& y) {
            std::vector<BigInt> out;
            for (const BigInt& x : progression(power(big(5), y, m), power(big(5), period, m), count, m)) {
                if (k % 2 == 0) {
                    out.push_back(x);
                    out.push_back(reduce(x.negate(), m));
                } else {
                    out.push_back(negative ? reduce(x.negate(), m) : x);
                }
            }
            return out;
        });
    });
}

auto prime_power_roots(const BigInt& a, std::uint64_t k, const BigInt& p, std::uint32_t e,
                       const Budget& budget) -> Roots {
    const BigInt m = p.pow(e);
    BigInt u = reduce(a, m);
    // The multiples base*y of a set of residues y modulo `period`, all of them modulo m.
    const auto spread = [&](const std::vector<BigInt>& ys, const BigInt& base,
                            const BigInt& period) -> Roots {
        const BigInt copies = quotient(m, base.multiply(period));
        const auto count = small(copies.multiply(big(ys.size())));
        if (!count || *count > kMaxList) {
            return make_error<std::vector<BigInt>>(MathError::overflow);
        }
        std::vector<BigInt> out;
        for (const BigInt& y : ys) {
            for (BigInt i; i < copies; i = i.add(one())) {
                out.push_back(reduce(base.multiply(y.add(i.multiply(period))), m));
            }
        }
        return out;
    };
    if (u.is_zero()) {
        const auto lift = static_cast<std::uint32_t>(
            std::min<std::uint64_t>(e, e / k + (e % k != 0 ? 1 : 0)));
        return spread({BigInt{}}, p.pow(lift), one());
    }
    std::uint32_t v = 0;
    while (divides(p, u)) {
        u = quotient(u, p);
        ++v;
    }
    if (v % k != 0) {
        return std::vector<BigInt>{};
    }
    // x = p^(v/k) y with y^k = u modulo p^(e - v), y a unit determined modulo p^(e - v).
    const std::uint32_t f = e - v;
    const auto units = p == big(2) ? two_adic_roots(u, k, f) : cyclic_roots(u, k, p, f, budget);
    if (!units) {
        return units;
    }
    return spread(*units, p.pow(static_cast<std::uint32_t>(v / k)), p.pow(f));
}

}  // namespace

auto primality(const BigInt& n, const Budget& budget) -> Result<Primality> {
    if (too_large(n)) {
        return make_error<Primality>(MathError::overflow);
    }
    if (!baillie_psw(n)) {
        return Primality::not_prime;
    }
    std::vector<PocklingtonStep> steps;
    int work = kProofWork;
    return prove(n, budget, kProofDepth, work, steps) ? Primality::prime : Primality::probable_prime;
}

auto passes_baillie_psw(const BigInt& n) -> Result<bool> {
    if (too_large(n)) {
        return make_error<bool>(MathError::overflow);
    }
    if (n < big(43)) {
        return miller_rabin(n);
    }
    for (const std::uint64_t p : kBases) {
        if (divides(big(p), n)) {
            return false;
        }
    }
    return strong_probable_prime(n, big(2)) && strong_lucas(n);
}

auto certify_prime(const BigInt& n, const Budget& budget)
    -> Result<std::optional<PrimalityCertificate>> {
    using Answer = Result<std::optional<PrimalityCertificate>>;
    if (too_large(n)) {
        return make_error<std::optional<PrimalityCertificate>>(MathError::overflow);
    }
    if (!baillie_psw(n)) {
        return Answer{std::nullopt};
    }
    PrimalityCertificate certificate;
    int work = kProofWork;
    if (!prove(n, budget, kProofDepth, work, certificate.steps)) {
        return make_error<std::optional<PrimalityCertificate>>(MathError::not_converged);
    }
    return Answer{std::move(certificate)};
}

auto verify_certificate(const BigInt& n, const PrimalityCertificate& certificate) -> Result<bool> {
    if (too_large(n) || certificate.steps.size() > 2000) {
        return make_error<bool>(MathError::overflow);
    }
    // Each step may rest only on primes proved by a later step or by Miller-Rabin.
    std::set<BigInt> proved;
    const auto known = [&](const BigInt& q) {
        return (q < proven_bound() && miller_rabin(q)) || proved.contains(q);
    };
    for (auto step = certificate.steps.rbegin(); step != certificate.steps.rend(); ++step) {
        const BigInt& m = step->n;
        if (m < big(3) || too_large(m)) {
            return false;
        }
        const BigInt minus_one = m.subtract(one());
        BigInt covered = one();
        BigInt rest = minus_one;
        for (const auto& [q, a] : step->witnesses) {
            if (q < big(2) || too_large(a) || !known(q) || power(a, minus_one, m) != one() ||
                BigInt::gcd(power(a, quotient(minus_one, q), m).subtract(one()), m) != one() ||
                !divides(q, minus_one)) {
                return false;
            }
            while (divides(q, rest)) {
                rest = quotient(rest, q);
                covered = covered.multiply(q);
            }
        }
        if (covered.multiply(covered) <= m) {
            return false;
        }
        proved.insert(m);
    }
    return known(n);
}

auto factor(const BigInt& n, const Budget& budget) -> Result<Factorization> {
    if (n.is_zero()) {
        return make_error<Factorization>(MathError::domain_error);
    }
    if (too_large(n)) {
        return make_error<Factorization>(MathError::overflow);
    }
    Splitting s = split(n.abs(), budget);
    Factorization out;
    out.unfactored = std::move(s.unfactored);
    for (const auto& [p, e] : s.primes) {
        std::vector<PocklingtonStep> steps;
        int work = kProofWork;
        out.primes.push_back({p, e, prove(p, budget, kProofDepth, work, steps)});
    }
    return out;
}

namespace {

template <class Method>
auto one_method(const BigInt& n, Method method) -> Result<std::optional<BigInt>> {
    if (n < big(4)) {
        return make_error<std::optional<BigInt>>(MathError::domain_error);
    }
    if (too_large(n)) {
        return make_error<std::optional<BigInt>>(MathError::overflow);
    }
    return method();
}

}  // namespace

auto pollard_rho(const BigInt& n, std::uint64_t iterations) -> Result<std::optional<BigInt>> {
    return one_method(n, [&] { return rho(n, std::min<std::uint64_t>(iterations, 10000000)); });
}

auto pollard_p_minus_1(const BigInt& n, std::uint64_t bound) -> Result<std::optional<BigInt>> {
    return one_method(n, [&] { return is_even(n) ? std::optional{big(2)} : p_minus_1(n, bound); });
}

auto elliptic_curve_factor(const BigInt& n, std::uint64_t bound, std::uint64_t curves,
                           std::uint64_t seed) -> Result<std::optional<BigInt>> {
    return one_method(n, [&]() -> std::optional<BigInt> {
        for (const std::uint64_t p : {2ULL, 3ULL}) {
            if (divides(big(p), n)) {
                return big(p);
            }
        }
        return ecm(n, bound, std::min<std::uint64_t>(curves, 10000), seed);
    });
}

auto integer_root(const BigInt& n, std::uint32_t k) -> Result<IntegerRoot> {
    if (k == 0 || (n.is_negative() && k % 2 == 0)) {
        return make_error<IntegerRoot>(MathError::domain_error);
    }
    if (too_large(n)) {
        return make_error<IntegerRoot>(MathError::overflow);
    }
    const BigInt magnitude = floor_root(n.abs(), k);
    const bool exact = magnitude.pow(magnitude <= one() ? 1 : k) == n.abs();
    return IntegerRoot{n.is_negative() ? magnitude.negate() : magnitude, exact};
}

auto moebius(const BigInt& n, const Budget& budget) -> Result<int> {
    return factored(n, budget).transform([](const Primes& primes) {
        const bool squared = std::ranges::any_of(primes, [](const auto& pe) {
            return pe.second > 1;
        });
        return squared ? 0 : (primes.size() % 2 == 0 ? 1 : -1);
    });
}

auto totient(const BigInt& n, const Budget& budget) -> Result<BigInt> {
    return factored(n, budget).transform(totient_of);
}

auto carmichael_lambda(const BigInt& n, const Budget& budget) -> Result<BigInt> {
    return factored(n, budget).transform([](const Primes& primes) {
        BigInt lambda = one();
        for (const auto& [p, e] : primes) {
            BigInt local = p.pow(e - 1).multiply(p.subtract(one()));
            if (p == big(2) && e > 2) {
                local = quotient(local, big(2));
            }
            lambda = quotient(lambda.multiply(local), BigInt::gcd(lambda, local));
        }
        return lambda;
    });
}

auto liouville(const BigInt& n, const Budget& budget) -> Result<int> {
    return factored(n, budget).transform([](const Primes& primes) {
        std::uint64_t total = 0;
        for (const auto& [p, e] : primes) {
            total += e;
        }
        return total % 2 == 0 ? 1 : -1;
    });
}

auto radical(const BigInt& n, const Budget& budget) -> Result<BigInt> {
    return factored(n, budget).transform([](const Primes& primes) {
        BigInt product = one();
        for (const auto& [p, e] : primes) {
            product = product.multiply(p);
        }
        return product;
    });
}

auto divisor_sigma(const BigInt& n, std::uint32_t k, const Budget& budget) -> Result<BigInt> {
    if (k > 64) {
        return make_error<BigInt>(MathError::overflow);
    }
    return factored(n, budget).transform([k](const Primes& primes) {
        BigInt sum = one();
        for (const auto& [p, e] : primes) {
            const BigInt step = p.pow(k);
            BigInt term = one();
            BigInt local = one();
            for (std::uint32_t i = 0; i < e; ++i) {
                term = term.multiply(step);
                local = local.add(term);
            }
            sum = sum.multiply(local);
        }
        return sum;
    });
}

auto all_divisors(const BigInt& n, const Budget& budget) -> Result<std::vector<BigInt>> {
    return factored(n, budget).and_then([&](const auto& primes) -> Result<std::vector<BigInt>> {
        std::uint64_t count = 1;
        for (const auto& [p, e] : primes) {
            count *= e + 1;
            if (count > kMaxList) {
                return make_error<std::vector<BigInt>>(MathError::overflow);
            }
        }
        std::vector<BigInt> out{one()};
        for (const auto& [p, e] : primes) {
            std::vector<BigInt> next;
            BigInt q = one();
            for (std::uint32_t i = 0; i <= e; ++i, q = q.multiply(p)) {
                for (const BigInt& d : out) {
                    next.push_back(d.multiply(q));
                }
            }
            out = std::move(next);
        }
        std::ranges::sort(out);
        return std::move(out);
    });
}

auto ramanujan_sum(const BigInt& q, const BigInt& n, const Budget& budget) -> Result<BigInt> {
    return check_positive(q).and_then([&]() -> Result<BigInt> {
        if (too_large(n)) {
            return make_error<BigInt>(MathError::overflow);
        }
        // Hoelder: c_q(n) = mu(q/g) phi(q) / phi(q/g) with g = gcd(q, n).
        const BigInt reduced = quotient(q, BigInt::gcd(q, n));
        const auto whole = totient(q, budget);
        const auto part = totient(reduced, budget);
        const auto mu = moebius(reduced, budget);
        if (!whole || !part || !mu) {
            return make_error<BigInt>(MathError::not_converged);
        }
        return BigInt::from_i64(*mu).multiply(quotient(*whole, *part));
    });
}

auto dirichlet_convolution(const std::vector<BigInt>& f, const std::vector<BigInt>& g)
    -> Result<std::vector<BigInt>> {
    const std::size_t n = std::min(f.size(), g.size());
    if (n > kMaxSequence) {
        return make_error<std::vector<BigInt>>(MathError::overflow);
    }
    std::vector<BigInt> out(n);
    for (std::size_t d = 1; d <= n; ++d) {
        const std::size_t i = d - 1;
        for (std::size_t m = d, k = 0; m <= n; m += d, ++k) {
            const std::size_t at = m - 1;
            out[at] = out[at].add(f[i].multiply(g[k]));
        }
    }
    return out;
}

auto dirichlet_inverse(const std::vector<BigInt>& f) -> Result<std::vector<BigInt>> {
    if (f.empty() || f[0].is_zero()) {
        return make_error<std::vector<BigInt>>(MathError::domain_error);
    }
    if (f.size() > kMaxSequence) {
        return make_error<std::vector<BigInt>>(MathError::overflow);
    }
    if (f[0].abs() != one()) {
        return make_error<std::vector<BigInt>>(MathError::inexact);
    }
    const std::size_t n = f.size();
    // sums[m] collects f(d) g(m/d) over d > 1; g(m) = -sums[m] / f(1), and 1 / f(1) = f(1).
    std::vector<BigInt> g(n);
    std::vector<BigInt> sums(n);
    for (std::size_t m = 1; m <= n; ++m) {
        const std::size_t at = m - 1;
        g[at] = f[0].multiply(m == 1 ? one() : sums[at].negate());
        for (std::size_t product = 2 * m, k = 1; product <= n; product += m, ++k) {
            const std::size_t target = product - 1;
            sums[target] = sums[target].add(f[k].multiply(g[at]));
        }
    }
    return g;
}

auto primes_up_to(std::uint64_t upto) -> Result<std::vector<std::uint64_t>> {
    if (upto > 10000000) {
        return make_error<std::vector<std::uint64_t>>(MathError::overflow);
    }
    return sieve(upto);
}

auto prime_count(std::uint64_t x) -> Result<std::uint64_t> {
    if (x > 100000000000ULL) {
        return make_error<std::uint64_t>(MathError::overflow);
    }
    if (x < 2) {
        return std::uint64_t{0};
    }
    auto r = static_cast<std::uint64_t>(std::sqrt(static_cast<double>(x)));
    while (r * r > x) {
        --r;
    }
    while ((r + 1) * (r + 1) <= x) {
        ++r;
    }
    // low[v] counts the survivors up to v, high[i] those up to x / i.
    std::vector<std::uint64_t> low(r + 1);
    std::vector<std::uint64_t> high(r + 1);
    for (std::uint64_t v = 1; v <= r; ++v) {
        low[v] = v - 1;
        high[v] = x / v - 1;
    }
    for (std::uint64_t p = 2; p <= r; ++p) {
        const std::uint64_t before = p - 1;
        if (low[p] == low[before]) {
            continue;  // composite
        }
        const std::uint64_t smaller = low[before];
        const std::uint64_t square = p * p;
        const std::uint64_t last = std::min(r, x / square);
        for (std::uint64_t i = 1; i <= last; ++i) {
            const std::uint64_t d = i * p;
            const std::uint64_t below = x / d;
            const std::uint64_t at = d <= r ? high[d] : low[below];
            high[i] -= at - smaller;
        }
        for (std::uint64_t v = r; v >= square; --v) {
            const std::uint64_t q = v / p;
            low[v] -= low[q] - smaller;
        }
    }
    return high[1];
}

auto nth_prime(std::uint64_t n) -> Result<std::uint64_t> {
    if (n == 0) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    if (n > 1000000000ULL) {
        return make_error<std::uint64_t>(MathError::overflow);
    }
    const double x = static_cast<double>(n);
    const double estimate = n < 6 ? 15.0 : x * (std::log(x) + std::log(std::log(x)) - 1.0);
    auto start = static_cast<std::uint64_t>(estimate);
    return prime_count(start).and_then([&](const auto& below) -> Result<std::uint64_t> {
        constexpr std::uint64_t kSegment = 1 << 18;
        static const std::vector<std::uint64_t> bases = sieve(1 << 18);
        const auto primes_in = [](std::uint64_t first, std::uint64_t last) {
            std::vector<bool> composite(last - first + 1);
            for (const std::uint64_t p : bases) {
                if (p > last / p) {
                    break;
                }
                for (std::uint64_t m = std::max(p * p, (first + p - 1) / p * p); m <= last; m += p) {
                    const std::uint64_t at = m - first;
                    composite[at] = true;
                }
            }
            std::vector<std::uint64_t> out;
            for (std::uint64_t at = 0; at < composite.size(); ++at) {
                if (!composite[at] && first + at >= 2) {
                    out.push_back(first + at);
                }
            }
            return out;
        };
        std::uint64_t count = below;  // the primes up to `start`
        if (count >= n) {
            while (true) {
                const std::uint64_t first = start >= kSegment ? start - kSegment + 1 : 0;
                const auto found = primes_in(first, start);
                if (count - found.size() < n) {
                    const std::uint64_t at = n - (count - found.size()) - 1;
                    return found[at];
                }
                count -= found.size();
                start = first - 1;
            }
        }
        while (true) {
            const auto found = primes_in(start + 1, start + kSegment);
            if (count + found.size() >= n) {
                const std::uint64_t at = n - count - 1;
                return found[at];
            }
            count += found.size();
            start += kSegment;
        }
    });
}

auto kronecker_symbol(const BigInt& a, const BigInt& n) -> Result<int> {
    if (too_large(a) || too_large(n)) {
        return make_error<int>(MathError::overflow);
    }
    if (n.is_zero()) {
        return a.abs() == one() ? 1 : 0;
    }
    int sign = n.is_negative() && a.is_negative() ? -1 : 1;
    BigInt odd = n.abs();
    std::uint64_t twos = 0;
    while (is_even(odd)) {
        odd = quotient(odd, big(2));
        ++twos;
    }
    if (twos > 0) {
        if (is_even(a)) {
            return 0;
        }
        const BigInt r = reduce(a, big(8));
        if (twos % 2 == 1 && (r == big(3) || r == big(5))) {
            sign = -sign;
        }
    }
    return jacobi_symbol(a, odd).and_then([&](const auto& j) -> Result<int> { return sign * j; });
}

auto multiplicative_order(const BigInt& a, const BigInt& m, const Budget& budget)
    -> Result<BigInt> {
    return check_positive(m).and_then([&]() -> Result<BigInt> {
        if (too_large(a)) {
            return make_error<BigInt>(MathError::overflow);
        }
        if (BigInt::gcd(a, m) != one()) {
            return make_error<BigInt>(MathError::domain_error);
        }
        return unit_order(a, m, budget).transform([](const UnitOrder& u) { return u.order; });
    });
}

auto is_primitive_root(const BigInt& g, const BigInt& m, const Budget& budget) -> Result<bool> {
    return check_positive(m).and_then([&]() -> Result<bool> {
        if (too_large(g)) {
            return make_error<bool>(MathError::overflow);
        }
        if (BigInt::gcd(g, m) != one()) {
            return false;
        }
        return totient(m, budget).and_then([&](const auto& phi) -> Result<bool> {
            return multiplicative_order(g, m, budget).transform([&](const BigInt& order) {
                return order == phi;
            });
        });
    });
}

auto primitive_root(const BigInt& m, const Budget& budget) -> Result<std::optional<BigInt>> {
    using Answer = Result<std::optional<BigInt>>;
    return factored(m, budget).and_then([&](const auto& primes) -> Result<std::optional<BigInt>> {
        if (m <= big(2)) {
            return Answer{m.subtract(one())};
        }
        const auto two = primes.find(big(2));
        const std::uint32_t twos = two == primes.end() ? 0 : two->second;
        const std::size_t odd = primes.size() - (twos > 0 ? 1 : 0);
        if (!(m == big(4) || (odd == 1 && twos <= 1))) {
            return Answer{std::nullopt};
        }
        const BigInt phi = totient_of(primes);
        return factored(phi, budget).and_then([&](const auto& divisors) -> Result<std::optional<BigInt>> {
            // The least primitive root is small; the bound only guards the loop.
            for (std::uint64_t g = 2; g < 1000000; ++g) {
                const BigInt candidate = big(g);
                if (BigInt::gcd(candidate, m) != one()) {
                    continue;
                }
                const bool generates = std::ranges::all_of(divisors, [&](const auto& pe) {
                    return power(candidate, quotient(phi, pe.first), m) != one();
                });
                if (generates) {
                    return Answer{candidate};
                }
            }
            return make_error<std::optional<BigInt>>(MathError::not_converged);
        });
    });
}

auto discrete_log(const BigInt& g, const BigInt& h, const BigInt& m, const Budget& budget)
    -> Result<std::optional<BigInt>> {
    using Answer = Result<std::optional<BigInt>>;
    return check_positive(m).and_then([&]() -> Result<std::optional<BigInt>> {
        if (too_large(g) || too_large(h)) {
            return make_error<std::optional<BigInt>>(MathError::overflow);
        }
        const BigInt base = reduce(g, m);
        const BigInt target = reduce(h, m);
        // Strip from m the primes it shares with g. From the exponent k0 on, g^x vanishes modulo the
        // stripped part, and only the coprime part remains to be solved.
        BigInt coprime = m;
        for (BigInt d = BigInt::gcd(coprime, base); d != one(); d = BigInt::gcd(coprime, base)) {
            coprime = quotient(coprime, d);
        }
        const BigInt stripped = quotient(m, coprime);
        BigInt value = reduce(one(), m);
        std::uint64_t k0 = 0;
        while (!divides(stripped, value) || (k0 == 0 && stripped != one())) {
            if (value == target) {
                return Answer{big(k0)};
            }
            value = times(value, base, m);
            ++k0;
        }
        if (!divides(stripped, target)) {
            return Answer{std::nullopt};
        }
        if (coprime == one()) {
            return value == target ? Answer{big(k0)} : Answer{std::nullopt};
        }
        return unit_order(reduce(base, coprime), coprime, budget).and_then([&](const auto& order) -> Result<std::optional<BigInt>> {
            const auto log = unit_log(reduce(base, coprime), reduce(target, coprime), coprime, order);
            if (!log || !*log) {
                return log;
            }
            const BigInt start = big(k0);
            return Answer{start.add(reduce((**log).subtract(start), order.order))};
        });
    });
}

auto roots_mod(const BigInt& a, std::uint64_t k, const BigInt& m, const Budget& budget)
    -> Result<std::vector<BigInt>> {
    if (k == 0 || m.sign() <= 0) {
        return make_error<std::vector<BigInt>>(MathError::domain_error);
    }
    if (k > kMaxSubgroup || too_large(a)) {
        return make_error<std::vector<BigInt>>(MathError::overflow);
    }
    return factored(m, budget).and_then([&](const auto& primes) -> Result<std::vector<BigInt>> {
        std::vector<BigInt> out{BigInt{}};
        BigInt modulus = one();
        bool overflow = false;
        return try_find_first(primes, [&](const auto& entry) -> Result<std::optional<std::vector<BigInt>>> {
            const auto& [p, e] = entry;
            const auto local = prime_power_roots(a, k, p, e, budget);
            if (!local) {
                // Another prime power may still have no root at all, which settles the question.
                if (local.error() != MathError::overflow) {
                    return local;
                }
                overflow = true;
                return {};
            }
            if (local->empty()) {
                return std::vector<BigInt>{};
            }
            if (out.size() * local->size() > kMaxList) {
                overflow = true;
            }
            if (overflow) {
                return {};
            }
            const BigInt part = p.pow(e);
            // One inverse serves every pair; there can be 10^5 of them.
            const BigInt inverse = mod_inverse(reduce(modulus, part), part).value_or(BigInt{});
            std::vector<BigInt> next;
            next.reserve(out.size() * local->size());
            for (const BigInt& x : out) {
                for (const BigInt& y : *local) {
                    const BigInt t = times(reduce(y.subtract(x), part), inverse, part);
                    next.push_back(x.add(modulus.multiply(t)));
                }
            }
            out = std::move(next);
            modulus = modulus.multiply(part);
            return {};
        }).and_then([&](auto decided) -> Result<std::vector<BigInt>> {
            if (decided) {
                return *std::move(decided);
            }
            if (overflow) {
                return make_error<std::vector<BigInt>>(MathError::overflow);
            }
            std::ranges::sort(out);
            return std::move(out);
        });
    });
}

auto square_roots_mod(const BigInt& a, const BigInt& m, const Budget& budget)
    -> Result<std::vector<BigInt>> {
    return roots_mod(a, 2, m, budget);
}

}  // namespace nimblecas::integers
