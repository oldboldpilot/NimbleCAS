// Fuzz tests for nimblecas.integers (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every function is compared on small arguments with the definition evaluated by brute force,
// and on large ones with what can be substituted back.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.integers;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;

using namespace nimblecas;
using namespace nimblecas::integers;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto whole_number(std::string_view text) -> BigInt { return BigInt::from_string(text).value_or(BigInt::from_i64(-987654321)); }

using i64 = std::int64_t;
using u64 = std::uint64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(i64 v) -> BigInt { return BigInt::from_i64(v); }
auto mod(i64 a, i64 m) -> i64 { return ((a % m) + m) % m; }
auto power_mod(i64 base, u64 e, i64 m) -> i64 {
    i64 r = mod(1, m);
    for (i64 b = mod(base, m); e > 0; e >>= 1U, b = b * b % m) {
        if ((e & 1U) != 0) {
            r = r * b % m;
        }
    }
    return r;
}
auto prime_by_trial(i64 n) -> bool {
    if (n < 2) {
        return false;
    }
    for (i64 d = 2; d * d <= n; ++d) {
        if (n % d == 0) {
            return false;
        }
    }
    return true;
}
auto units(i64 m) -> std::vector<i64> {
    std::vector<i64> out;
    for (i64 x = 0; x < m; ++x) {
        if (std::gcd(x, m) == 1) {
            out.push_back(x);
        }
    }
    return out;
}
auto order_by_trial(i64 a, i64 m) -> i64 {
    i64 x = mod(a, m);
    i64 k = 1;
    while (x != mod(1, m)) {
        x = x * mod(a, m) % m;
        ++k;
    }
    return k;
}

constexpr Budget kQuick{.trial_limit = 1000,
                        .rho_iterations = 100000,
                        .p1_bound = 2000,
                        .ecm_bound = 500,
                        .ecm_curves = 30};

auto primality_small(i64 n) -> fuzz::Verdict {
    const auto p = primality(big(n));
    const auto b = passes_baillie_psw(big(n));
    const bool want = prime_by_trial(n);
    return holds(p && b && *p == (want ? Primality::prime : Primality::not_prime) && *b == want,
                 "primality differs from trial division");
}
// A product of two numbers above 1 is composite, however large.
auto primality_products(const BigInt& a, const BigInt& b) -> fuzz::Verdict {
    if (a.abs() < big(2) || b.abs() < big(2)) {
        return fuzz::skip();
    }
    const BigInt n = a.abs() * b.abs();
    const auto p = primality(n, kQuick);
    const auto bpsw = passes_baillie_psw(n);
    return holds(p && bpsw && *p == Primality::not_prime && !*bpsw, "a product passed");
}
auto certificates(const BigInt& a) -> fuzz::Verdict {
    const auto c = certify_prime(a.abs(), kQuick);
    if (!c) {
        return c == std::unexpected(MathError::not_converged) ? fuzz::skip()
                                                     : fuzz::Verdict{"certify_prime failed"};
    }
    const auto bpsw = passes_baillie_psw(a.abs());
    if (!bpsw || c->has_value() != *bpsw) {
        return "certificate and Baillie-PSW disagree";
    }
    if (!*c) {
        return fuzz::skip();
    }
    const auto ok = verify_certificate(a.abs(), **c);
    const auto other = verify_certificate(a.abs() * big(3), **c);
    return holds(ok && *ok && other && !*other, "the certificate does not verify exactly n");
}
// A random number made prime by search, so that the proof is exercised above the bound.
auto certificates_of_primes(const BigInt& a) -> fuzz::Verdict {
    BigInt n = a.abs() * big(2) + whole_number("10000000000000000000000001");
    while (!passes_baillie_psw(n).value_or(false)) {
        n = n + big(2);
    }
    return certificates(n);
}
// A certificate whose numbers were replaced proves nothing about a composite.
auto forged(const BigInt& n, i64 prime, i64 base) -> fuzz::Verdict {
    const BigInt m = n.abs() * big(2) + whole_number("10000000000000000000000001");
    if (passes_baillie_psw(m).value_or(true)) {
        return fuzz::skip();
    }
    const PrimalityCertificate c{{{m, {{big(prime), big(base)}, {big(2), big(base)}}}}};
    const auto ok = verify_certificate(m, c);
    return holds(ok && !*ok, "a composite was certified");
}

auto factorization_is_sound(const BigInt& n, const Factorization& f) -> bool {
    BigInt product = big(1);
    for (const auto& [p, e, proved] : f.primes) {
        const auto is = primality(p, kQuick);
        if (!is || *is == Primality::not_prime || (proved && *is != Primality::prime)) {
            return false;
        }
        product = product * p.pow(e);
    }
    for (const BigInt& c : f.unfactored) {
        if (passes_baillie_psw(c).value_or(true)) {
            return false;
        }
        product = product * c;
    }
    return product == n.abs() && f.complete() == f.unfactored.empty();
}
auto factoring(const std::vector<i64>& parts, i64 sign) -> fuzz::Verdict {
    BigInt n = big(sign < 0 ? -1 : 1);
    for (const i64 p : parts) {
        n = n * big(p);
    }
    const auto f = factor(n, kQuick);
    if (n.is_zero()) {
        return holds(!f && f == std::unexpected(MathError::domain_error), "factored 0");
    }
    return holds(f && factorization_is_sound(n, *f) && f->complete(), "wrong factorization");
}
auto single_method(const Result<std::optional<BigInt>>& g, i64 n) -> fuzz::Verdict {
    if (n < 4) {
        return holds(!g && g == std::unexpected(MathError::domain_error), "accepted n < 4");
    }
    if (!g) {
        return "refused";
    }
    if (!*g) {
        return fuzz::skip();
    }
    return big(n).mod(**g).transform([&](const auto& value) -> fuzz::Verdict { return holds(**g > big(1) && **g < big(n) && value.is_zero(), "not a factor"); }).value_or(fuzz::Verdict{"mod gives an error"});
}
auto roots_of_integers(const BigInt& n, i64 degree) -> fuzz::Verdict {
    const auto k = static_cast<std::uint32_t>(degree);
    const auto r = integer_root(n, k);
    if (k == 0 || (n.is_negative() && k % 2 == 0)) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "accepted a bad argument");
    }
    if (!r) {
        return "refused";
    }
    const BigInt x = r->root.abs();
    return holds(x.pow(k) <= n.abs() && (x + big(1)).pow(k) > n.abs() &&
                     r->exact == (x.pow(k) == n.abs()) &&
                     (r->root.is_zero() || r->root.sign() == n.sign()),
                 "not the floor of the root");
}

auto arithmetic_functions(i64 n) -> fuzz::Verdict {
    const BigInt N = big(n);
    std::vector<i64> divisors;
    for (i64 d = 1; d <= n; ++d) {
        if (n % d == 0) {
            divisors.push_back(d);
        }
    }
    i64 primes = 0;
    i64 total = 0;
    i64 rad = 1;
    bool square = false;
    for (const i64 p : divisors) {
        if (prime_by_trial(p)) {
            ++primes;
            rad *= p;
            for (i64 m = n; m % p == 0; m /= p) {
                ++total;
            }
            square = square || n % (p * p) == 0;
        }
    }
    const auto u = units(n);
    i64 lambda = 1;
    for (const i64 a : u) {
        lambda = std::lcm(lambda, order_by_trial(a, n));
    }
    const auto all = all_divisors(N);
    return holds(
        moebius(N) == (square ? 0 : (primes % 2 == 0 ? 1 : -1)) &&
            liouville(N) == (total % 2 == 0 ? 1 : -1) && radical(N) == big(rad) &&
            totient(N) == big(static_cast<i64>(u.size())) && carmichael_lambda(N) == big(lambda) &&
            all && std::ranges::equal(*all, divisors, {}, {}, big) &&
            divisor_sigma(N, 0) == big(static_cast<i64>(divisors.size())) &&
            divisor_sigma(N, 1) == big(std::ranges::fold_left(divisors, i64{0}, std::plus{})),
        "an arithmetic function differs from its definition");
}
auto ramanujan(i64 q, i64 n) -> fuzz::Verdict {
    double sum = 0;
    for (const i64 a : units(q)) {
        sum += std::cos(2 * std::numbers::pi * static_cast<double>(mod(a * n, q)) /
                        static_cast<double>(q));
    }
    const auto c = ramanujan_sum(big(q), big(n));
    return holds(c && *c == big(std::llround(sum)), "not the sum over primitive roots of unity");
}
auto convolution(const std::vector<i64>& f, const std::vector<i64>& g) -> fuzz::Verdict {
    std::vector<BigInt> a;
    std::vector<BigInt> b;
    std::ranges::transform(f, std::back_inserter(a), big);
    std::ranges::transform(g, std::back_inserter(b), big);
    const auto c = dirichlet_convolution(a, b);
    if (!c || c->size() != std::min(f.size(), g.size())) {
        return "refused";
    }
    for (std::size_t n = 1; n <= c->size(); ++n) {
        i64 sum = 0;
        for (std::size_t d = 1; d <= n; ++d) {
            if (n % d == 0) {
                const std::size_t i = d - 1;
                const std::size_t j = n / d - 1;
                sum += f[i] * g[j];
            }
        }
        const std::size_t at = n - 1;
        if ((*c)[at] != big(sum)) {
            return "wrong term";
        }
    }
    return fuzz::pass();
}
auto inverse(std::vector<i64> f, i64 unit) -> fuzz::Verdict {
    if (f.empty()) {
        return fuzz::skip();
    }
    f[0] = unit % 2 == 0 ? 1 : -1;
    std::vector<BigInt> a;
    std::ranges::transform(f, std::back_inserter(a), big);
    const auto g = dirichlet_inverse(a);
    if (!g) {
        return "refused a unit leading term";
    }
    const auto e = dirichlet_convolution(a, *g);
    if (!e || e->front() != big(1)) {
        return "f * g is not the identity";
    }
    return holds(std::ranges::all_of(e->begin() + 1, e->end(),
                                     [](const BigInt& v) { return v.is_zero(); }),
                 "f * g is not the identity");
}

auto counting(i64 x) -> fuzz::Verdict {
    const auto upto = static_cast<u64>(x);
    const auto list = primes_up_to(upto);
    const auto count = prime_count(upto);
    if (!list || !count || *count != list->size()) {
        return "prime_count and the sieve disagree";
    }
    u64 brute = 0;
    for (i64 v = 2; v <= std::min<i64>(x, 3000); ++v) {
        brute += prime_by_trial(v) ? 1 : 0;
    }
    if (x <= 3000 && brute != *count) {
        return "the sieve is wrong";
    }
    if (list->empty()) {
        return fuzz::pass();
    }
    const auto last = nth_prime(*count);
    return holds(last && *last == list->back(), "nth_prime");
}
auto counting_far(i64 x) -> fuzz::Verdict {
    const auto n = static_cast<u64>(x);
    const auto p = nth_prime(n);
    if (!p) {
        return "refused";
    }
    const auto here = prime_count(*p);
    const auto before = prime_count(*p - 1);
    return holds(here && before && *here == n && *before == n - 1, "p_n is not the n-th prime");
}

// (a/n) from the definition: the product over the prime factors of n of the Legendre symbols.
auto kronecker(i64 a, i64 n) -> fuzz::Verdict {
    int want = 1;
    if (n == 0) {
        want = a == 1 || a == -1 ? 1 : 0;
    } else {
        i64 m = n;
        if (m < 0) {
            m = -m;
            want = a < 0 ? -1 : 1;
        }
        for (i64 p = 2; m > 1; ++p) {
            for (; m % p == 0; m /= p) {
                int symbol = 0;
                if (p == 2) {
                    const i64 r = mod(a, 8);
                    symbol = r % 2 == 0 ? 0 : (r == 1 || r == 7 ? 1 : -1);
                } else if (mod(a, p) != 0) {
                    symbol = -1;
                    for (i64 x = 1; x < p; ++x) {
                        if (x * x % p == mod(a, p)) {
                            symbol = 1;
                        }
                    }
                }
                want *= symbol;
            }
        }
    }
    return holds(kronecker_symbol(big(a), big(n)) == want, "not the product of Legendre symbols");
}

auto orders(i64 a, i64 m) -> fuzz::Verdict {
    const auto order = multiplicative_order(big(a), big(m));
    const auto generates = is_primitive_root(big(a), big(m));
    const auto phi = static_cast<i64>(units(m).size());
    if (std::gcd(mod(a, m), m) != 1) {
        return holds(!order && order == std::unexpected(MathError::domain_error) && generates &&
                         !*generates,
                     "a non-unit has no order");
    }
    const i64 want = order_by_trial(a, m);
    return holds(order && *order == big(want) && generates && *generates == (want == phi),
                 "order or primitive root test");
}
auto primitive_roots(i64 m) -> fuzz::Verdict {
    const auto g = primitive_root(big(m));
    const auto u = units(m);
    std::optional<BigInt> want;
    for (const i64 a : u) {
        if (order_by_trial(a, m) == static_cast<i64>(u.size())) {
            want = big(a);
            break;
        }
    }
    return holds(g && *g == want, "not the least primitive root");
}
auto logarithms(i64 g, i64 h, i64 m) -> fuzz::Verdict {
    const auto x = discrete_log(big(g), big(h), big(m));
    std::optional<BigInt> want;
    i64 value = mod(1, m);
    for (i64 k = 0; k <= 2 * m; ++k) {
        if (value == mod(h, m)) {
            want = big(k);
            break;
        }
        value = value * mod(g, m) % m;
    }
    return holds(x && *x == want, "not the least exponent");
}
auto large_logarithms(i64 g, i64 e, i64 m) -> fuzz::Verdict {
    const auto h = big(g).modpow(big(e), big(m));
    if (!h) { return "modpow gives an error"; }
    const auto x = discrete_log(big(g), *h, big(m), kQuick);
    if (!x) {
        return x == std::unexpected(MathError::not_converged) ? fuzz::skip()
                                                     : fuzz::Verdict{"refused"};
    }
    return holds(*x && **x <= big(e) && big(g).modpow(**x, big(m)) == *h, "wrong logarithm");
}
auto roots_by_trial(i64 a, i64 degree, i64 m) -> fuzz::Verdict {
    const auto k = static_cast<u64>(degree);
    const auto got = roots_mod(big(a), k, big(m));
    std::vector<BigInt> want;
    for (i64 x = 0; x < m; ++x) {
        if (power_mod(x, k, m) == mod(a, m)) {
            want.push_back(big(x));
        }
    }
    if (degree == 2 && square_roots_mod(big(a), big(m)) != got) {
        return "square_roots_mod differs";
    }
    return holds(got && *got == want, "not the set of all roots");
}
auto large_roots(i64 x, i64 degree, i64 m) -> fuzz::Verdict {
    const auto k = static_cast<u64>(degree);
    const BigInt M = big(m);
    const auto a = big(x).modpow(big(degree), M);
    if (!a) { return "modpow gives an error"; }
    const auto got = roots_mod(*a, k, M, kQuick);
    if (!got) {
        return got == std::unexpected(MathError::overflow) || got == std::unexpected(MathError::not_converged)
                   ? fuzz::skip()
                   : fuzz::Verdict{"refused"};
    }
    const BigInt root = big(mod(x, m));
    // Substituting every one of 10^5 roots back takes too long; a spread of them is checked.
    const std::size_t stride = got->size() / 500 + 1;
    for (std::size_t i = 0; i < got->size(); i += stride) {
        if ((*got)[i].modpow(big(degree), M) != *a) {
            return "a listed root is wrong";
        }
    }
    return holds(std::ranges::binary_search(*got, root) &&
                     std::ranges::is_sorted(*got) &&
                     std::ranges::adjacent_find(*got) == got->end(),
                 "a known root is missing, or the list is not a set");
}

}  // namespace

auto main() -> int {
    const auto tiny = fuzz::integers(-60, 60);
    const auto modulus = fuzz::integers(1, 400);
    const auto rich = fuzz::mixed(
        modulus, fuzz::one_of(std::vector<i64>{64, 128, 243, 256, 343, 625, 720, 1024, 2048, 2187}),
        0.25);
    const auto residue = fuzz::integers(-50, 800);
    const auto wide = fuzz::integers(2, 3000000000000LL);
    const auto moduli = fuzz::mixed(
        fuzz::integers(1, 3000000000LL),
        fuzz::one_of(std::vector<i64>{1099511627776LL, 847288609443LL, 282429536481LL,
                                      1000000007LL * 3, 6469693230LL, 2147483647LL}),
        0.2);
    const auto huge = fuzz::big_integers(40);
    const auto medium = fuzz::big_integers(18);
    const auto methods = fuzz::integers(-3, 4000000000LL);
    const int quick = fuzz::Suite("fuzz: nimblecas.integers", 300)
        .function("primality", primality_small, fuzz::integers(-100, 200000))
        .law("primality_of_products", primality_products, huge, huge)
        .function("passes_baillie_psw", primality_small, fuzz::integers(-100, 2000000))
        .function("certify_prime", certificates, medium)
        .function("verify_certificate", forged, huge, tiny, tiny)
        .function("factor", factoring,
                  fuzz::vectors_of(fuzz::mixed(tiny, fuzz::integers(2, 2000000), 0.5), 0, 5), tiny)
        .function("Factorization::complete", factoring,
                  fuzz::vectors_of(fuzz::integers(1, 100000), 0, 3), tiny)
        .function("pollard_rho",
                  [](i64 n) { return single_method(pollard_rho(big(n), 20000), n); }, methods)
        .function("pollard_p_minus_1",
                  [](i64 n) { return single_method(pollard_p_minus_1(big(n), 300), n); }, methods)
        .function("elliptic_curve_factor",
                  [](i64 n, i64 seed) {
                      return single_method(
                          elliptic_curve_factor(big(n), 200, 5, static_cast<u64>(seed)), n);
                  },
                  methods, tiny)
        .function("integer_root", roots_of_integers, huge, fuzz::integers(0, 40))
        .function("moebius", arithmetic_functions, modulus)
        .function("totient", arithmetic_functions, rich)
        .function("carmichael_lambda", arithmetic_functions, rich)
        .function("liouville", arithmetic_functions, modulus)
        .function("radical", arithmetic_functions, modulus)
        .function("divisor_sigma", arithmetic_functions, modulus)
        .function("all_divisors", arithmetic_functions, modulus)
        .function("ramanujan_sum", ramanujan, fuzz::integers(1, 200), residue)
        .function("dirichlet_convolution", convolution, fuzz::vectors_of(tiny, 0, 40),
                  fuzz::vectors_of(tiny, 0, 40))
        .function("dirichlet_inverse", inverse, fuzz::vectors_of(tiny, 1, 40), tiny)
        .function("kronecker_symbol", kronecker, tiny, tiny)
        .function("multiplicative_order", orders, residue, rich)
        .function("is_primitive_root", orders, residue, modulus)
        .function("primitive_root", primitive_roots, rich)
        .function("discrete_log", logarithms, residue, residue, rich)
        .law("large_logarithms", large_logarithms, wide, wide, moduli)
        .function("roots_mod", roots_by_trial, residue, fuzz::integers(1, 24), rich)
        .function("square_roots_mod",
                  [](i64 a, i64 m) { return roots_by_trial(a, 2, m); }, residue, rich)
        .law("large_roots", large_roots, wide, fuzz::integers(1, 12), moduli)
        .run();
    // Each of these cases sieves or proves; fewer of them keep the run short.
    const int slow = fuzz::Suite("fuzz: nimblecas.integers, sieving and proving", 40)
        .law("certificates_of_primes", certificates_of_primes, fuzz::big_integers(30))
        .function("primes_up_to", counting, fuzz::integers(0, 200000))
        .function("prime_count", counting, fuzz::integers(0, 3000))
        .function("nth_prime", counting_far, fuzz::integers(1, 400000))
        .run();
    return quick | slow;
}
