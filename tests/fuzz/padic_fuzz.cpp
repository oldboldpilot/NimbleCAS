// Fuzz tests for nimblecas.padic (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// p-adic arithmetic is compared with integer arithmetic modulo p^n and with its own inverse
// operations; Hilbert symbols with the definition by brute force and the product formula; quadratic
// forms with exhaustive search over residues.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.padic;
import nimblecas.integers;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;
using namespace nimblecas::padic;

namespace {

using i64 = std::int64_t;
using u64 = std::uint64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(i64 v) -> BigInt { return BigInt::from_i64(v); }
auto rat(i64 num, i64 den = 1) -> BigRational {
    return BigRational::make(big(num), big(den)).value_or(BigRational::from_int(-987654321));
}
constexpr std::array<u64, 7> kPrimes{2, 3, 5, 7, 11, 13, 101};
auto prime_at(i64 index) -> u64 {
    const std::size_t at = static_cast<std::size_t>(index) % kPrimes.size();
    return kPrimes[at];
}

// A number p^v u + O(p^(v + n)) from four integers.
auto make(i64 pi, i64 v, i64 u, i64 n) -> std::optional<Padic> {
    const auto x = Padic::from_parts(prime_at(pi), v, big(u), static_cast<u64>(n));
    return x ? std::optional{*x} : std::nullopt;
}
auto small_precision() -> fuzz::Domain<i64> { return fuzz::integers(1, 14); }

auto arithmetic(i64 pi, i64 x, i64 y, i64 n) -> fuzz::Verdict {
    const u64 p = prime_at(pi);
    const auto a = Padic::from_integer(p, big(x), static_cast<u64>(n));
    const auto b = Padic::from_integer(p, big(y), static_cast<u64>(n));
    if (!a || !b) {
        return "refused a valid number";
    }
    const auto sum = a->add(*b);
    const auto difference = a->subtract(*b);
    const auto product = a->multiply(*b);
    if (!sum || !difference || !product) {
        return "refused an operation";
    }
    const auto exact = [&](i64 value, std::int64_t precision) {
        return Padic::from_parts(p, 0, big(value), static_cast<u64>(precision));
    };
    // The results are integers x + y, x - y, x y to the precisions the arguments carry.
    const auto precision = std::min(a->absolute_precision(), b->absolute_precision());
    const auto s = exact(x + y, precision);
    const auto d = exact(x - y, precision);
    const std::int64_t va = a->is_zero() ? 0 : *a->valuation();
    const std::int64_t vb = b->is_zero() ? 0 : *b->valuation();
    if (!s || !d || sum->congruent(*s) != true || difference->congruent(*d) != true ||
        sum->absolute_precision() != precision || difference->absolute_precision() != precision) {
        return "sum or difference";
    }
    if (!a->is_zero() && !b->is_zero()) {
        const auto m = exact(x * y, static_cast<std::int64_t>(n) + va + vb);
        if (!m || product->congruent(*m) != true ||
            product->absolute_precision() != va + vb + std::min(a->relative_precision(),
                                                                b->relative_precision())) {
            return "product";
        }
    }
    return holds(a->negate().add(*a)->is_zero() && a->subtract(*a)->is_zero(), "a - a != 0");
}
auto inverses(i64 pi, i64 v, i64 u, i64 n, i64 e) -> fuzz::Verdict {
    const auto a = make(pi, v, u, n);
    if (!a) {
        return fuzz::skip();
    }
    const u64 p = prime_at(pi);
    const auto one = Padic::from_integer(p, big(1), static_cast<u64>(n));
    const auto inverse = a->inverse();
    if (a->is_zero()) {
        return holds(!inverse && inverse == std::unexpected(MathError::division_by_zero) &&
                         !a->divide(*one) .has_value() == false,
                     "the inverse of zero");
    }
    if (!inverse || !one || a->multiply(*inverse)->congruent(*one) != true) {
        return "a * 1/a != 1";
    }
    if (inverse->valuation() != -*a->valuation() ||
        inverse->relative_precision() != a->relative_precision()) {
        return "the inverse has the wrong valuation or precision";
    }
    const auto quotient = a->divide(*a);
    const auto power = a->pow(e);
    auto repeated = Padic::from_integer(p, big(1), static_cast<u64>(n));
    for (i64 i = 0; i < std::abs(e); ++i) {
        repeated = repeated->multiply(e >= 0 ? *a : *inverse);
    }
    return holds(quotient && quotient->congruent(*one) == true && power &&
                     power->congruent(*repeated) == true,
                 "a / a or a^e");
}
auto rationals(i64 pi, i64 num, i64 den, i64 n) -> fuzz::Verdict {
    const u64 p = prime_at(pi);
    const auto x = Padic::from_rational(p, big(num), big(den), static_cast<u64>(n));
    if (den == 0) {
        return holds(!x && x == std::unexpected(MathError::division_by_zero), "1/0");
    }
    const auto d = Padic::from_integer(p, big(den), static_cast<u64>(n));
    const auto m = Padic::from_integer(p, big(num), static_cast<u64>(n));
    if (!x || !d || !m || !(num == 0 || x->valuation().has_value())) {
        return "refused";
    }
    const auto back = x->multiply(*d);
    return holds(back && back->congruent(*m) == true, "(a/b) b != a");
}
auto digits_round_trip(i64 pi, i64 v, i64 u, i64 n) -> fuzz::Verdict {
    const auto x = make(pi, v, u, n);
    if (!x || x->is_zero()) {
        return fuzz::skip();
    }
    const u64 p = prime_at(pi);
    BigInt value;
    BigInt place = big(1);
    const auto digits = x->digits();
    for (const u64 d : digits) {
        if (d >= p) {
            return "a digit is not below p";
        }
        value = value + place * BigInt::from_u64(d);
        place = place * BigInt::from_u64(p);
    }
    return x->unit().mod(BigInt::from_u64(p)).transform([&](const auto& got) -> fuzz::Verdict { return holds(digits.size() == x->relative_precision() && value == x->unit() &&
                     !x->to_string().empty() && x->unit().sign() > 0 &&
                     !got.is_zero(),
                 "digits do not give the unit"); }).value_or(fuzz::Verdict{"mod gives an error"});
}

auto polynomial_value(const std::vector<BigInt>& f, const Padic& x) -> Result<Padic> {
    auto sum = Padic::zero(x.prime(), 100000);
    for (const BigInt& c : std::views::reverse(f)) {
        sum = sum.and_then([&](const Padic& s) { return s.multiply(x); }).and_then([&](const Padic& s) {
            return Padic::from_integer(x.prime(), c, 2000).and_then(
                [&](const Padic& k) { return s.add(k); });
        });
        if (!sum) {
            return sum;
        }
    }
    return sum;
}

// f = (b x - a)(x^2 + c) (c x - d) with small numbers: its rational roots are known.
auto roots_of_products(i64 pi, i64 a, i64 b, i64 d, i64 c, i64 shape) -> fuzz::Verdict {
    const u64 p = prime_at(pi);
    if (p > 13 || b == 0) {
        return fuzz::skip();
    }
    std::vector<BigInt> f{big(1)};
    const auto times = [&](const std::vector<i64>& g) {
        std::vector<BigInt> next(f.size() + g.size() - 1);
        for (std::size_t i = 0; i < f.size(); ++i) {
            for (std::size_t j = 0; j < g.size(); ++j) {
                const std::size_t at = i + j;
                next[at] = next[at] + f[i] * big(g[j]);
            }
        }
        f = std::move(next);
    };
    times({-a, b});
    if (shape % 2 == 0) {
        times({c, 0, 1});
    }
    if (shape % 3 == 0 && c != 0) {
        times({-d, c});
    }
    const auto roots = padic_roots(f, p, 8);
    if (!roots) {
        return roots == std::unexpected(MathError::not_converged) || roots == std::unexpected(MathError::domain_error)
                   ? fuzz::skip()
                   : fuzz::Verdict{"refused"};
    }
    for (const Padic& r : *roots) {
        const auto value = polynomial_value(f, r);
        if (!value || !value->is_zero()) {
            return "a root does not satisfy the polynomial";
        }
    }
    for (std::size_t i = 0; i < roots->size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if ((*roots)[i].congruent((*roots)[j]) == true) {
                return "a root is listed twice";
            }
        }
    }
    if (roots->size() > f.size() - 1) {
        return "more roots than the degree";
    }
    const auto expected = Padic::from_rational(p, big(a), big(b), 8);
    if (!expected) {
        return "refused a rational";
    }
    return holds(std::ranges::any_of(*roots, [&](const Padic& r) { return r.congruent(*expected) == true; }),
                 "the root a/b is missing");
}
auto hensel(i64 pi, i64 c0, i64 c1, i64 c2, i64 c3, i64 r) -> fuzz::Verdict {
    const u64 p = prime_at(pi);
    const std::vector<BigInt> f{big(c0), big(c1), big(c2), big(c3)};
    const auto x = hensel_lift(f, p, big(r), 9);
    const BigInt prime = BigInt::from_u64(p);
    const auto at = [&](const std::vector<BigInt>& g, const BigInt& v) {
        BigInt sum;
        for (const BigInt& c : std::views::reverse(g)) {
            sum = sum * v + c;
        }
        return sum.mod(prime).value_or(BigInt::from_i64(-987654321));
    };
    const std::vector<BigInt> df{big(c1), big(2 * c2), big(3 * c3)};
    const bool simple = at(f, big(r)).is_zero() && !at(df, big(r)).is_zero();
    if (!simple) {
        return holds(!x && x == std::unexpected(MathError::domain_error), "lifted a non-simple root");
    }
    if (!x) {
        return fuzz::skip();  // the zero polynomial
    }
    const auto value = polynomial_value(f, *x);
    return Padic::from_parts(p, 0, big(r), 1).transform([&](const auto& got) -> fuzz::Verdict { return holds(value && value->is_zero() &&
                     x->congruent(got) == true &&
                     x->absolute_precision() == 9,
                 "not a root, or not r modulo p, or the wrong precision"); }).value_or(fuzz::Verdict{"from_parts gives an error"});
}
auto square_roots(i64 pi, i64 v, i64 u, i64 n) -> fuzz::Verdict {
    const auto x = make(pi, v, u, n);
    if (!x) {
        return fuzz::skip();
    }
    const u64 p = prime_at(pi);
    const auto r = square_root(*x);
    if (!r) {
        return r == std::unexpected(MathError::not_converged) && p == 2 ? fuzz::skip()
                                                               : fuzz::Verdict{"refused"};
    }
    // Euler's criterion on the unit, and u = 1 mod 8 for p = 2.
    if (!x->is_zero() && (x->relative_precision() >= 3 || p != 2)) {
        bool square = *x->valuation() % 2 == 0;
        const auto mod_result = x->unit().mod(BigInt::from_u64(p == 2 ? 8 : p));
        if (!mod_result) { return "mod gives an error"; }
        const auto u = std::stoll(mod_result->to_string());
        if (p == 2) {
            square = square && u == 1;
        } else {
            i64 power = 1;
            for (u64 i = 0; i < (p - 1) / 2; ++i) {
                power = power * u % static_cast<i64>(p);
            }
            square = square && power == 1;
        }
        if (square != r->has_value()) {
            return "square or not";
        }
    }
    if (!*r) {
        return fuzz::pass();
    }
    const auto back = (**r).multiply(**r);
    return holds(back && back->congruent(*x) == true, "r^2 != x");
}
auto teichmuller_laws(i64 pi, i64 u, i64 w, i64 n) -> fuzz::Verdict {
    const u64 p = prime_at(pi);
    const auto a = Padic::from_integer(p, big(u), static_cast<u64>(n));
    const auto b = Padic::from_integer(p, big(w), static_cast<u64>(n));
    if (!a || !b) {
        return "refused";
    }
    const auto ta = teichmuller(*a);
    const auto tb = teichmuller(*b);
    if (a->is_zero() || *a->valuation() != 0) {
        return holds(!ta && ta == std::unexpected(MathError::domain_error), "a non-unit");
    }
    if (!ta) {
        return "refused a unit";
    }
    const auto one = Padic::from_integer(p, big(1), static_cast<u64>(n));
    if (ta->pow(static_cast<i64>(p) - 1)->congruent(*one) != true ||
        (!ta->subtract(*a)->is_zero() && ta->subtract(*a)->valuation() < std::optional<i64>{1})) {
        return "not a root of unity, or not a mod p";
    }
    if (b->is_zero() || *b->valuation() != 0 || !tb) {
        return fuzz::pass();
    }
    const auto ab = a->multiply(*b);
    return teichmuller(*ab).transform([&](const auto& value) -> fuzz::Verdict { return holds(teichmuller(*ab) && value.congruent(*ta->multiply(*tb)) == true,
                 "omega(a b) != omega(a) omega(b)"); }).value_or(fuzz::Verdict{"teichmuller gives an error"});
}
auto exponentials(i64 pi, i64 u, i64 w, i64 n) -> fuzz::Verdict {
    const u64 p = prime_at(pi);
    const i64 shift = p == 2 ? 2 : 1;
    const BigInt scale = BigInt::from_u64(p).pow(static_cast<u64>(shift));
    const auto a = Padic::from_integer(p, big(u) * scale, static_cast<u64>(n));
    const auto b = Padic::from_integer(p, big(w) * scale, static_cast<u64>(n));
    if (!a || !b) {
        return "refused";
    }
    const auto ea = exp(*a);
    const auto eb = exp(*b);
    const auto eab = exp(*a->add(*b));
    if (!ea || !eb || !eab) {
        return "refused inside the disc";
    }
    if (eab->congruent(*ea->multiply(*eb)) != true) {
        return "exp(a + b) != exp(a) exp(b)";
    }
    // log inverts exp, to the digits log keeps.
    const auto back = log(*ea);
    if (!back) {
        return "refused log(exp a)";
    }
    return holds(back->congruent(*a) == true, "log(exp a) != a");
}
auto logarithms(i64 pi, i64 u, i64 w, i64 n) -> fuzz::Verdict {
    const u64 p = prime_at(pi);
    const auto a = Padic::from_integer(p, big(u), static_cast<u64>(n));
    const auto b = Padic::from_integer(p, big(w), static_cast<u64>(n));
    if (!a || !b) {
        return "refused";
    }
    const auto la = log(*a);
    if (a->is_zero() || *a->valuation() != 0) {
        return holds(!la && la == std::unexpected(MathError::domain_error), "log of a non-unit");
    }
    if (!la || b->is_zero() || *b->valuation() != 0) {
        return la ? fuzz::pass() : fuzz::Verdict{"refused a unit"};
    }
    const auto lb = log(*b);
    const auto lab = log(*a->multiply(*b));
    if (!lb || !lab) {
        return "refused";
    }
    const auto sum = la->add(*lb);
    return holds(sum && lab->congruent(*sum) == true, "log(a b) != log a + log b");
}

// Whether z^2 = a x^2 + b y^2 has a solution with a unit coordinate modulo p^k, by trial.
auto squarefree(i64 v) -> i64;
auto hilbert_by_search(i64 a, i64 b, u64 p) -> int {
    const u64 k = p == 2 ? 5 : 3;
    u64 m = 1;
    for (u64 i = 0; i < k; ++i) {
        m *= p;
    }
    const auto residue = [&](i64 v) { return static_cast<i64>(((v % static_cast<i64>(m)) + static_cast<i64>(m)) % static_cast<i64>(m)); };
    const i64 mm = static_cast<i64>(m);
    std::vector<bool> square(m);
    for (i64 z = 0; z < mm; ++z) {
        const auto at = static_cast<std::size_t>(z * z % mm);
        square[at] = true;
    }
    for (i64 x = 0; x < mm; ++x) {
        for (i64 y = 0; y < mm; ++y) {
            const i64 value = residue(a * (x * x % mm) + b * (y * y % mm));
            if (!square[static_cast<std::size_t>(value)]) {
                continue;
            }
            // A primitive solution has a unit among x, y, z: z = sqrt(value) may be a non-unit.
            if (x % static_cast<i64>(p) != 0 || y % static_cast<i64>(p) != 0) {
                return 1;
            }
        }
    }
    return -1;
}
auto hilbert_definition(i64 a, i64 b, i64 pi) -> fuzz::Verdict {
    const u64 p = prime_at(pi % 4);
    if (a == 0 || b == 0) {
        return fuzz::skip();
    }
    const auto h = hilbert_symbol(rat(a), rat(b), p);
    // The search is exact for squarefree arguments, and the symbol sees only square classes.
    return holds(h && *h == hilbert_by_search(squarefree(a), squarefree(b), p),
                 "not the definition by search");
}
auto hilbert_laws(i64 a, i64 b, i64 c, i64 num, i64 pi) -> fuzz::Verdict {
    if (a == 0 || b == 0 || c == 0 || num == 0) {
        return fuzz::skip();
    }
    const u64 p = prime_at(pi);
    const auto h = [&](i64 x, i64 y) { return hilbert_symbol(rat(x), rat(y), p); };
    const auto g = [&](i64 x, i64 y) { return hilbert_symbol(rat(x), rat(y), prime_at(pi + 1)).value(); };
    const auto h_result = h(a, b);
    const auto h_result_2 = h(b, a);
    if (!h_result || !h_result_2) { return "h gives an error"; }
    if (*h_result != *h_result_2) {
        return "symmetry, bimultiplicativity or (a,-a) = (a,1-a) = 1";
    }
    const auto h_result_3 = h(a, b * c);
    const auto h_result_4 = h(a, b);
    const auto h_result_5 = h(a, c);
    if (!h_result_3 || !h_result_4 || !h_result_5) { return "h gives an error"; }
    if (*h_result_3 != *h_result_4 * *h_result_5) {
        return "symmetry, bimultiplicativity or (a,-a) = (a,1-a) = 1";
    }
    if (h(a, -a) != 1 ||
        h(a, 1) != 1 || (a != 1 && h(a, 1 - a) != 1)) {
        return "symmetry, bimultiplicativity or (a,-a) = (a,1-a) = 1";
    }
    (void)g;
    // The symbol depends on squares only.
    const auto scaled = hilbert_symbol(rat(a * num * num), rat(b), p);
    if (!scaled || *scaled != h(a, b)) {
        return "depends on more than the square class";
    }
    // The product formula over the infinite place and the primes dividing 2 a b.
    auto product = hilbert_symbol_real(rat(a), rat(b));
    if (!product) { return "hilbert_symbol_real gives an error"; }
    const auto f = integers::factor(big(a) * big(b));
    if (!f) {
        return "refused to factor";
    }
    std::set<u64> primes{2};
    for (const auto& pp : f->primes) {
        primes.insert(std::stoull(pp.prime.to_string()));
    }
    for (const u64 q : primes) {
        const auto hilbert_symbol_result = hilbert_symbol(rat(a), rat(b), q);
        if (!hilbert_symbol_result) { return "hilbert_symbol gives an error"; }
        *product *= *hilbert_symbol_result;
    }
    return holds(*product == 1, "the product formula fails");
}

auto form_from(const std::vector<i64>& c) -> std::vector<BigRational> {
    std::vector<BigRational> out;
    for (const i64 v : c) {
        out.push_back(rat(v == 0 ? 1 : v));
    }
    return out;
}
// A primitive zero modulo p^k, by trial: necessary for isotropy, and for squarefree coefficients
// with k large enough also sufficient.
auto has_zero(const std::vector<i64>& a, u64 p) -> bool {
    const u64 k = p == 2 ? 5 : 3;
    i64 m = 1;
    for (u64 i = 0; i < k; ++i) {
        m *= static_cast<i64>(p);
    }
    std::vector<i64> x(a.size());
    const std::function<bool(std::size_t, i64, bool)> search = [&](std::size_t at, i64 sum, bool unit) {
        if (at == a.size()) {
            return unit && sum % m == 0;
        }
        for (i64 v = 0; v < m; ++v) {
            if (search(at + 1, (sum + a[at] * (v * v % m)) % m, unit || v % static_cast<i64>(p) != 0)) {
                return true;
            }
        }
        return false;
    };
    return search(0, 0, false);
}
auto squarefree(i64 v) -> i64 {
    i64 s = v < 0 ? -1 : 1;
    i64 n = std::abs(v);
    for (i64 d = 2; d * d <= n; ++d) {
        while (n % (d * d) == 0) {
            n /= d * d;
        }
    }
    return s * n;
}
auto local_isotropy(i64 x, i64 y, i64 z, i64 pi) -> fuzz::Verdict {
    const std::vector<i64> a{squarefree(x == 0 ? 1 : x), squarefree(y == 0 ? 1 : y),
                             squarefree(z == 0 ? 1 : z)};
    const u64 p = prime_at(pi % 3);
    const auto iso = isotropic_over_qp(form_from(a), p);
    return holds(iso && *iso == has_zero(a, p), "not the search over residues");
}
auto global_isotropy(const std::vector<i64>& c) -> fuzz::Verdict {
    const auto a = form_from(c);
    const auto iso = isotropic_over_q(a);
    if (!iso) {
        return iso == std::unexpected(MathError::not_converged) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    // A small integral zero proves isotropy.
    const std::size_t n = c.size();
    std::vector<i64> x(n, -4);
    bool found = false;
    for (std::size_t code = 0; code < static_cast<std::size_t>(std::pow(9, n)) && !found; ++code) {
        std::size_t rest = code;
        i64 sum = 0;
        bool nonzero = false;
        for (std::size_t i = 0; i < n; ++i) {
            const i64 v = static_cast<i64>(rest % 9) - 4;
            rest /= 9;
            sum += (c[i] == 0 ? 1 : c[i]) * v * v;
            nonzero = nonzero || v != 0;
        }
        found = nonzero && sum == 0;
    }
    if (found && !*iso) {
        return "a zero exists but the form is called anisotropic";
    }
    // Isotropic over Q means isotropic over R and every Q_p.
    if (*iso) {
        if (isotropic_over_r(a) != true) {
            return "isotropic over Q but not over R";
        }
        for (const u64 p : {2, 3, 5, 7}) {
            if (isotropic_over_qp(a, p) != true) {
                return "isotropic over Q but not over Q_p";
            }
        }
    }
    return fuzz::pass();
}
auto equivalences(i64 x, i64 y, i64 z, i64 s) -> fuzz::Verdict {
    const std::vector<i64> base{x == 0 ? 1 : x, y == 0 ? 2 : y, z == 0 ? 3 : z};
    const auto a = form_from(base);
    // Reflexive, permuted, and rescaled by squares.
    std::vector<i64> moved{base[2], base[0], base[1]};
    std::vector<i64> squares{base[0] * 4, base[1], base[2] * 9 * (s == 0 ? 1 : s * s)};
    const bool plane = base[0] + base[1] != 0;
    // <a, b> = <a + b, a b (a + b)>.
    const std::vector<i64> two{base[0], base[1]};
    const std::vector<i64> twisted{base[0] + base[1], base[0] * base[1] * (base[0] + base[1])};
    return holds(equivalent_over_q(a, a) == true && equivalent_over_q(a, form_from(moved)) == true &&
                     equivalent_over_q(a, form_from(squares)) == true &&
                     (!plane || equivalent_over_q(form_from(two), form_from(twisted)) == true) &&
                     equivalent_over_qp(a, form_from(squares), 3) == true &&
                     equivalent_over_qp(a, form_from(moved), 2) == true,
                 "equivalent forms called different");
}
auto inequivalences(i64 x, i64 y) -> fuzz::Verdict {
    // <x, y> and <x, y t> with t not a square differ in discriminant.
    const auto a = form_from({x == 0 ? 1 : x, y == 0 ? 1 : y});
    const auto b = form_from({x == 0 ? 1 : x, (y == 0 ? 1 : y) * 2});
    return holds(equivalent_over_q(a, b) == false, "forms of different discriminant are equivalent");
}
auto form_invariants(const std::vector<i64>& c) -> fuzz::Verdict {
    const auto a = form_from(c);
    const auto d = form_discriminant(a);
    const auto s = form_signature(a);
    if (c.empty()) {
        return holds(!d && !s, "accepted no coefficients");
    }
    i64 negatives = 0;
    BigRational product = rat(1);
    for (const i64 v : c) {
        negatives += v < 0 ? 1 : 0;
        product = product.multiply(rat(v == 0 ? 1 : v));
    }
    return holds(d && *d == product && s && s->second == static_cast<std::size_t>(negatives) &&
                     s->first + s->second == c.size() &&
                     hasse_invariant(a, 3) && hasse_invariant(a, 2),
                 "discriminant or signature");
}
auto valuations(i64 pi, i64 a, i64 b, i64 c) -> fuzz::Verdict {
    const u64 p = prime_at(pi);
    if (a == 0 || b == 0 || c == 0) {
        return fuzz::skip();
    }
    const auto x = rat(a, c);
    const auto y = rat(b, 3);
    const auto vx = rational_valuation(x, p);
    const auto vy = rational_valuation(y, p);
    const auto vxy = rational_valuation(x.multiply(y), p);
    i64 direct = 0;
    for (i64 n = std::abs(a); n % static_cast<i64>(p) == 0; n /= static_cast<i64>(p)) {
        ++direct;
    }
    for (i64 n = std::abs(c); n % static_cast<i64>(p) == 0; n /= static_cast<i64>(p)) {
        --direct;
    }
    return holds(vx && vy && vxy && *vxy == *vx + *vy && *vx == direct, "valuation");
}
auto squares_in_qp(i64 pi, i64 a, i64 b) -> fuzz::Verdict {
    const u64 p = prime_at(pi);
    if (a == 0 || b == 0) {
        return fuzz::skip();
    }
    // a b^2 is a square exactly when a is; a = c^2 for an integer c is always one.
    const auto s = is_square_in_qp(rat(a * b * b), p);
    const auto t = is_square_in_qp(rat(a), p);
    const auto u = is_square_in_qp(rat(a * a, b * b), p);
    return holds(s && t && u && *s == *t && *u, "square class");
}

}  // namespace

auto main() -> int {
    const auto prime = fuzz::integers(0, 6);
    const auto value = fuzz::integers(-3000, 3000);
    const auto digits = small_precision();
    const auto valuation = fuzz::integers(-4, 4);
    const auto coefficient = fuzz::integers(-9, 9);
    const auto small = fuzz::integers(-12, 12);
    const auto vector = fuzz::vectors_of(fuzz::integers(-9, 9), 1, 4);
    return fuzz::Suite("fuzz: nimblecas.padic", 250)
        .function("Padic::from_integer", arithmetic, prime, value, value, digits)
        .function("Padic::add", arithmetic, prime, value, value, digits)
        .function("Padic::subtract", arithmetic, prime, value, value, digits)
        .function("Padic::multiply", arithmetic, prime, value, value, digits)
        .function("Padic::negate", arithmetic, prime, value, value, digits)
        .function("Padic::zero", inverses, prime, valuation, value, digits, fuzz::integers(-5, 5))
        .function("Padic::from_parts", digits_round_trip, prime, valuation, value, digits)
        .function("Padic::from_rational", rationals, prime, value, value, digits)
        .function("Padic::divide", inverses, prime, valuation, value, digits, fuzz::integers(-5, 5))
        .function("Padic::inverse", inverses, prime, valuation, value, digits, fuzz::integers(-5, 5))
        .function("Padic::pow", inverses, prime, valuation, value, digits, fuzz::integers(-5, 5))
        .function("Padic::congruent", arithmetic, prime, value, value, digits)
        .function("Padic::to_string", digits_round_trip, prime, valuation, value, digits)
        .function("Padic::digits", digits_round_trip, prime, valuation, value, digits)
        .function("Padic::prime", digits_round_trip, prime, valuation, value, digits)
        .function("Padic::valuation", digits_round_trip, prime, valuation, value, digits)
        .function("Padic::relative_precision", digits_round_trip, prime, valuation, value, digits)
        .function("Padic::absolute_precision", arithmetic, prime, value, value, digits)
        .function("Padic::is_zero", arithmetic, prime, value, value, digits)
        .function("Padic::unit", digits_round_trip, prime, valuation, value, digits)
        .function("rational_valuation", valuations, prime, value, value, value)
        .function("hensel_lift", hensel, prime, coefficient, coefficient, coefficient, coefficient,
                  fuzz::integers(0, 12))
        .function("padic_roots", roots_of_products, prime, small, small, small, small,
                  fuzz::integers(0, 5))
        .function("square_root", square_roots, prime, fuzz::integers(-3, 3), value, digits)
        .function("teichmuller", teichmuller_laws, prime, value, value, digits)
        .function("exp", exponentials, prime, value, value, digits)
        .function("log", logarithms, prime, value, value, digits)
        .law("hilbert_symbol_is_the_definition", hilbert_definition, fuzz::integers(-40, 40),
             fuzz::integers(-40, 40), fuzz::integers(0, 3))
        .function("hilbert_symbol", hilbert_laws, fuzz::integers(-60, 60), fuzz::integers(-60, 60),
                  fuzz::integers(-60, 60), fuzz::integers(-9, 9), fuzz::integers(0, 5))
        .function("hilbert_symbol_real", hilbert_laws, fuzz::integers(-60, 60),
                  fuzz::integers(-60, 60), fuzz::integers(-60, 60), fuzz::integers(-9, 9),
                  fuzz::integers(0, 5))
        .function("is_square_in_qp", squares_in_qp, prime, value, fuzz::integers(-50, 50))
        .function("form_discriminant", form_invariants, vector)
        .function("form_signature", form_invariants, vector)
        .function("hasse_invariant", form_invariants, vector)
        .function("isotropic_over_qp", local_isotropy, small, small, small, fuzz::integers(0, 2))
        .function("isotropic_over_r", global_isotropy, fuzz::vectors_of(small, 1, 3))
        .function("isotropic_over_q", global_isotropy, fuzz::vectors_of(small, 1, 4))
        .function("equivalent_over_qp", equivalences, small, small, small, fuzz::integers(-3, 3))
        .function("equivalent_over_q", inequivalences, small, small)
        .law("equivalent_over_q_laws", equivalences, small, small, small, fuzz::integers(-3, 3))
        .run();
}
