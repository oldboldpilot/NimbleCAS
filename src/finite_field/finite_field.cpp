// NimbleCAS finite fields GF(p^n) and polynomials over them.
// @author Olumuyiwa Oluwasanmi

module nimblecas.finite_field;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.integers;
import nimblecas.numbertheory;

namespace nimblecas::gf {
namespace {

using u64 = std::uint64_t;

constexpr u64 kMaxPrime = u64{1} << 32U;
constexpr std::size_t kMaxExtension = 128;
constexpr std::size_t kMaxPolyDegree = 512;
constexpr u64 kMaxSubgroup = u64{1} << 36U;
constexpr u64 kPrimitiveSearch = 100000;
constexpr u64 kSeed = 0x6e696d626c65ULL;
// Cyclotomic factors of p^n - 1 above 2^400 are not attempted: factoring them rarely succeeds
// and takes very long to fail.
constexpr std::uint64_t kMaxFactorBits = 400;

// ---- Coefficient arithmetic ---------------------------------------------------------------------
// The polynomial algorithms below are written once for F_p (residues) and for F_q (elements).

struct PrimeOps {
    using Value = u64;
    u64 p;

    [[nodiscard]] auto zero() const -> u64 { return 0; }
    [[nodiscard]] auto one() const -> u64 { return 1; }
    [[nodiscard]] auto is_zero(u64 a) const -> bool { return a == 0; }
    [[nodiscard]] auto add(u64 a, u64 b) const -> u64 { return (a + b) % p; }
    [[nodiscard]] auto sub(u64 a, u64 b) const -> u64 { return (a + p - b) % p; }
    [[nodiscard]] auto mul(u64 a, u64 b) const -> u64 { return (a * b) % p; }
    [[nodiscard]] auto pow(u64 a, u64 e) const -> u64 {
        u64 r = 1;
        for (; e > 0; e >>= 1U, a = mul(a, a)) {
            if ((e & 1U) != 0) {
                r = mul(r, a);
            }
        }
        return r;
    }
    // a != 0.
    [[nodiscard]] auto inv(u64 a) const -> u64 { return a == 1 ? 1 : pow(a, p - 2); }
    [[nodiscard]] auto characteristic() const -> u64 { return p; }
    [[nodiscard]] auto extension_degree() const -> std::size_t { return 1; }
};

template <class Ops>
using Poly = std::vector<typename Ops::Value>;

template <class Ops>
auto trim(const Ops& ops, Poly<Ops>& f) -> void {
    while (!f.empty() && ops.is_zero(f.back())) {
        f.pop_back();
    }
}

template <class Ops>
auto plus(const Ops& ops, Poly<Ops> f, const Poly<Ops>& g) -> Poly<Ops> {
    f.resize(std::max(f.size(), g.size()), ops.zero());
    for (auto&& [a, b] : std::views::zip(f, g)) {
        a = ops.add(a, b);
    }
    trim(ops, f);
    return f;
}

template <class Ops>
auto minus(const Ops& ops, Poly<Ops> f, const Poly<Ops>& g) -> Poly<Ops> {
    f.resize(std::max(f.size(), g.size()), ops.zero());
    for (auto&& [a, b] : std::views::zip(f, g)) {
        a = ops.sub(a, b);
    }
    trim(ops, f);
    return f;
}

template <class Ops>
auto times(const Ops& ops, const Poly<Ops>& f, const Poly<Ops>& g) -> Poly<Ops> {
    if (f.empty() || g.empty()) {
        return {};
    }
    Poly<Ops> r(f.size() + g.size() - 1, ops.zero());
    for (std::size_t i = 0; i < f.size(); ++i) {
        const auto window = std::span{r}.subspan(i, g.size());
        for (auto&& [out, b] : std::views::zip(window, g)) {
            out = ops.add(out, ops.mul(f[i], b));
        }
    }
    trim(ops, r);
    return r;
}

// f = q g + r with deg r < deg g; g is trimmed and not zero.
template <class Ops>
auto long_division(const Ops& ops, Poly<Ops> f, const Poly<Ops>& g)
    -> std::pair<Poly<Ops>, Poly<Ops>> {
    trim(ops, f);
    if (f.size() < g.size()) {
        return {Poly<Ops>{}, std::move(f)};
    }
    Poly<Ops> q(f.size() - g.size() + 1, ops.zero());
    const auto scale = ops.inv(g.back());
    while (f.size() >= g.size()) {
        const std::size_t shift = f.size() - g.size();
        const auto c = ops.mul(f.back(), scale);
        for (auto&& [a, b] : std::views::zip(std::span{f}.subspan(shift), g)) {
            a = ops.sub(a, ops.mul(c, b));
        }
        q[shift] = c;
        f.pop_back();
        trim(ops, f);
    }
    return {std::move(q), std::move(f)};
}

template <class Ops>
auto remainder(const Ops& ops, Poly<Ops> f, const Poly<Ops>& g) -> Poly<Ops> {
    return long_division(ops, std::move(f), g).second;
}

template <class Ops>
auto made_monic(const Ops& ops, Poly<Ops> f) -> Poly<Ops> {
    if (!f.empty()) {
        const auto scale = ops.inv(f.back());
        for (auto& a : f) {
            a = ops.mul(a, scale);
        }
    }
    return f;
}

template <class Ops>
auto common_divisor(const Ops& ops, Poly<Ops> f, Poly<Ops> g) -> Poly<Ops> {
    trim(ops, f);
    trim(ops, g);
    while (!g.empty()) {
        f = remainder(ops, std::move(f), g);
        std::swap(f, g);
    }
    return made_monic(ops, std::move(f));
}

template <class Ops>
auto times_mod(const Ops& ops, const Poly<Ops>& f, const Poly<Ops>& g, const Poly<Ops>& m)
    -> Poly<Ops> {
    return remainder(ops, times(ops, f, g), m);
}

template <class Ops>
auto power_small(const Ops& ops, Poly<Ops> f, u64 e, const Poly<Ops>& m) -> Poly<Ops> {
    Poly<Ops> r = remainder(ops, Poly<Ops>{ops.one()}, m);
    f = remainder(ops, std::move(f), m);
    for (; e > 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            r = times_mod(ops, r, f, m);
        }
        if (e > 1) {
            f = times_mod(ops, f, f, m);
        }
    }
    return r;
}

// f^q mod m, where q = p^k is the size of the coefficient field.
template <class Ops>
auto power_q(const Ops& ops, Poly<Ops> f, const Poly<Ops>& m) -> Poly<Ops> {
    for (std::size_t i = 0; i < ops.extension_degree(); ++i) {
        f = power_small(ops, std::move(f), ops.characteristic(), m);
    }
    return f;
}

template <class Ops>
auto variable(const Ops& ops) -> Poly<Ops> {
    return Poly<Ops>{ops.zero(), ops.one()};
}

// Ben-Or's test: f of degree m >= 1 is irreducible iff it shares no factor with x^(q^k) - x for
// k <= m/2. Reducible polynomials are mostly rejected at small k.
template <class Ops>
auto irreducible(const Ops& ops, const Poly<Ops>& f) -> bool {
    if (f.size() < 2) {
        return false;
    }
    auto h = variable(ops);
    for (std::size_t k = 1; 2 * k <= f.size() - 1; ++k) {
        h = power_q(ops, std::move(h), f);
        if (common_divisor(ops, minus(ops, h, variable(ops)), f).size() != 1) {
            return false;
        }
    }
    return true;
}

// Arithmetic of F_p[x]/(modulus): elements are residues of length n.
struct ExtensionOps {
    using Value = Element;
    PrimeOps base;
    const std::vector<u64>& modulus;

    [[nodiscard]] auto length() const -> std::size_t { return modulus.size() - 1; }
    [[nodiscard]] auto zero() const -> Element { return Element(length(), 0); }
    [[nodiscard]] auto one() const -> Element {
        Element r = zero();
        r.front() = 1;
        return r;
    }
    [[nodiscard]] auto is_zero(const Element& a) const -> bool {
        return std::ranges::all_of(a, [](u64 c) { return c == 0; });
    }
    [[nodiscard]] auto add(Element a, const Element& b) const -> Element {
        for (auto&& [x, y] : std::views::zip(a, b)) {
            x = base.add(x, y);
        }
        return a;
    }
    [[nodiscard]] auto sub(Element a, const Element& b) const -> Element {
        for (auto&& [x, y] : std::views::zip(a, b)) {
            x = base.sub(x, y);
        }
        return a;
    }
    [[nodiscard]] auto padded(std::vector<u64> f) const -> Element {
        f.resize(length(), 0);
        return f;
    }
    [[nodiscard]] auto mul(const Element& a, const Element& b) const -> Element {
        if (length() == 1) {  // F_p itself: polynomials over it call this very often
            return Element{base.mul(a.front(), b.front())};
        }
        return padded(remainder(base, times(base, a, b), modulus));
    }
    // a != 0: the extended Euclidean algorithm, keeping only the cofactor of a.
    [[nodiscard]] auto inv(const Element& a) const -> Element {
        if (a == one()) {  // the common leading coefficient of a divisor
            return a;
        }
        std::vector<u64> r0 = modulus;
        std::vector<u64> r1 = a;
        std::vector<u64> t0;
        std::vector<u64> t1{1};
        trim(base, r1);
        while (r1.size() > 1) {
            auto [q, r] = long_division(base, r0, r1);
            auto t = minus(base, t0, times(base, q, t1));
            r0 = std::exchange(r1, std::move(r));
            t0 = std::exchange(t1, std::move(t));
        }
        const u64 scale = base.inv(r1.front());
        for (u64& c : t1) {
            c = base.mul(c, scale);
        }
        return padded(std::move(t1));
    }
    [[nodiscard]] auto pow(Element a, const BigInt& e) const -> Element;
    [[nodiscard]] auto pow(Element a, u64 e) const -> Element {
        Element r = one();
        for (; e > 0; e >>= 1U) {
            if ((e & 1U) != 0) {
                r = mul(r, a);
            }
            if (e > 1) {
                a = mul(a, a);
            }
        }
        return r;
    }
    [[nodiscard]] auto characteristic() const -> u64 { return base.p; }
    [[nodiscard]] auto extension_degree() const -> std::size_t { return length(); }
};

auto big(u64 v) -> BigInt { return BigInt::from_u64(v); }

// v >= 0 below 2^64.
auto to_u64(const BigInt& v) -> u64 {
    u64 r = 0;
    for (const char c : v.to_string()) {
        r = 10 * r + static_cast<u64>(c - '0');
    }
    return r;
}

// Division for divisors that are not 0 by the course of the computation. It is total: a = q b + r
// holds for b = 0 too, with the quotient 0 and the remainder a.
auto quotient(const BigInt& a, const BigInt& b) -> BigInt { return a.divide(b).value_or(BigInt{}); }
auto divided(const BigInt& a, const BigInt& b) -> std::pair<BigInt, BigInt> { return a.divmod(b).value_or(std::pair{BigInt{}, a}); }

auto ExtensionOps::pow(Element a, const BigInt& e) const -> Element {
    // e >= 0: take it 32 bits at a time, lowest first.
    const BigInt radix = big(u64{1} << 32U);
    BigInt rest = e;
    Element r = one();
    while (!rest.is_zero()) {
        const auto [q, low] = divided(rest, radix);
        r = mul(r, pow(a, to_u64(low)));
        rest = q;
        if (!rest.is_zero()) {
            a = pow(std::move(a), u64{1} << 32U);
        }
    }
    return r;
}

auto prime_divisors(std::size_t n) -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (std::size_t d = 2; d <= n; ++d) {
        if (n % d == 0) {
            out.push_back(d);
            while (n % d == 0) {
                n /= d;
            }
        }
    }
    return out;
}

// The prime factorization of p^n - 1, from the factorizations of the cyclotomic values
// Phi_d(p) for d | n.
auto unit_group_factors(u64 p, std::size_t n) -> Result<std::map<BigInt, std::uint32_t>> {
    std::map<BigInt, std::uint32_t> primes;
    std::map<std::size_t, BigInt> cyclotomic;
    const BigInt limit = big(2).pow(kMaxFactorBits);
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n + 1)), [&](std::size_t d) -> Result<void> {
        if (n % d != 0) {
            return {};
        }
        BigInt value = big(p).pow(d).subtract(big(1));
        for (const auto& [e, phi] : cyclotomic) {
            if (d % e == 0) {
                value = quotient(value, phi);
            }
        }
        cyclotomic.emplace(d, value);
        if (value > limit) {
            return make_error<void>(MathError::not_converged);
        }
        return integers::factor(value).and_then([&](const auto& f) -> Result<void> {
            if (!f.complete() || !std::ranges::all_of(f.primes, &integers::PrimePower::proved)) {
                return make_error<void>(MathError::not_converged);
            }
            for (const auto& power : f.primes) {
                primes[power.prime] += power.exponent;
            }
            return {};
        });
    }).and_then([&]() -> Result<std::map<BigInt, std::uint32_t>> { return std::move(primes); });
}

auto order_of(const ExtensionOps& ops, const Element& a,
              const std::map<BigInt, std::uint32_t>& primes) -> BigInt {
    BigInt order = big(ops.base.p).pow(ops.length()).subtract(big(1));
    for (const auto& [prime, exponent] : primes) {
        for (std::uint32_t i = 0; i < exponent; ++i) {
            const BigInt smaller = quotient(order, prime);
            if (ops.pow(a, smaller) != ops.one()) {
                break;
            }
            order = smaller;
        }
    }
    return order;
}

// The k in [0, l) with g^k = h, for g of prime order l and h a power of g.
auto baby_giant(const ExtensionOps& ops, const Element& g, const Element& h, u64 l) -> u64 {
    u64 m = static_cast<u64>(std::sqrt(static_cast<double>(l)));
    while (m * m < l) {
        ++m;
    }
    std::map<Element, u64> table;
    Element x = ops.one();
    for (u64 j = 0; j < m; ++j) {
        table.emplace(x, j);
        x = ops.mul(x, g);
    }
    const Element back = ops.inv(x);
    Element y = h;
    for (u64 i = 0; i < m; ++i) {
        if (const auto found = table.find(y); found != table.end()) {
            return i * m + found->second;
        }
        y = ops.mul(y, back);
    }
    return 0;  // not reached: h is a power of g
}

// p is below 2^32, so trial division up to its square root settles it.
auto proved_prime(u64 p) -> bool {
    for (u64 d = 3; d * d <= p; d += 2) {
        if (p % d == 0) {
            return false;
        }
    }
    return p == 2 || (p > 2 && p % 2 != 0);
}

// The coefficients of x^n + t, where t has index `tail`.
auto with_tail(u64 p, std::size_t n, u64 tail) -> std::vector<u64> {
    std::vector<u64> m(n + 1, 0);
    for (u64& c : std::span{m}.first(n)) {
        c = tail % p;
        tail /= p;
    }
    m.back() = 1;
    return m;
}

auto default_modulus(u64 p, std::size_t n) -> std::vector<u64> {
    const PrimeOps ops{p};
    if (n == 1) {
        return {0, 1};
    }
    for (u64 tail = 1; tail <= 8 * n + 64; ++tail) {
        auto m = with_tail(p, n, tail);
        if (m.front() != 0 && irreducible(ops, m)) {
            return m;
        }
    }
    std::mt19937_64 random(kSeed);
    while (true) {
        std::vector<u64> m(n + 1, 1);
        for (u64& c : std::span{m}.first(n)) {
            c = random() % p;
        }
        if (m.front() != 0 && irreducible(ops, m)) {
            return m;
        }
    }
}

// Orders elements by their index.
auto element_less(const Element& a, const Element& b) -> bool {
    return std::ranges::lexicographical_compare(a | std::views::reverse, b | std::views::reverse);
}
// By degree, then by the coefficients from the leading one down.
auto poly_less(const FieldPoly& f, const FieldPoly& g) -> bool {
    if (f.size() != g.size()) {
        return f.size() < g.size();
    }
    return std::ranges::lexicographical_compare(f | std::views::reverse, g | std::views::reverse,
                                                element_less);
}

auto ops_of(const Field& field) -> ExtensionOps {
    return ExtensionOps{PrimeOps{field.characteristic()}, field.modulus()};
}

auto checked(const Field& field, FieldPoly f) -> Result<FieldPoly> {
    if (!std::ranges::all_of(f, [&](const Element& a) { return field.contains(a); })) {
        return make_error<FieldPoly>(MathError::domain_error);
    }
    trim(ops_of(field), f);
    if (f.size() > kMaxPolyDegree + 1) {
        return make_error<FieldPoly>(MathError::overflow);
    }
    return f;
}

auto derived(const ExtensionOps& ops, const FieldPoly& f) -> FieldPoly {
    FieldPoly d;
    for (std::size_t i = 1; i < f.size(); ++i) {
        Element c = f[i];
        for (u64& x : c) {
            x = ops.base.mul(x, i % ops.base.p);
        }
        d.push_back(std::move(c));
    }
    trim(ops, d);
    return d;
}

// f monic. Yun's algorithm; what is left has a zero derivative and is a p-th power.
auto squarefree_parts(const ExtensionOps& ops, const FieldPoly& f, std::size_t scale,
                      std::vector<PolyFactor>& out) -> void {
    if (f.size() < 2) {
        return;
    }
    FieldPoly c = common_divisor(ops, f, derived(ops, f));
    FieldPoly w = long_division(ops, f, c).first;
    for (std::size_t i = 1; w.size() > 1; ++i) {
        FieldPoly y = common_divisor(ops, w, c);
        FieldPoly z = long_division(ops, w, y).first;
        if (z.size() > 1) {
            out.push_back({std::move(z), i * scale});
        }
        c = long_division(ops, c, y).first;
        w = std::move(y);
    }
    if (c.size() > 1) {
        const std::size_t p = ops.base.p;  // c has degree at least p here
        FieldPoly root;
        for (std::size_t i = 0; i < c.size(); i += p) {
            // The p-th root of a coefficient is its image under Frobenius n - 1 times.
            Element a = c[i];
            for (std::size_t k = 1; k < ops.length(); ++k) {
                a = ops.pow(std::move(a), ops.base.p);
            }
            root.push_back(std::move(a));
        }
        squarefree_parts(ops, root, scale * p, out);
    }
}

auto degree_parts(const ExtensionOps& ops, FieldPoly f) -> std::vector<DegreePart> {
    std::vector<DegreePart> out;
    FieldPoly h = variable(ops);
    for (std::size_t d = 1; 2 * d < f.size(); ++d) {
        h = power_q(ops, std::move(h), f);
        FieldPoly g = common_divisor(ops, minus(ops, h, variable(ops)), f);
        if (g.size() > 1) {
            f = long_division(ops, f, g).first;
            h = remainder(ops, std::move(h), f);
            out.push_back({std::move(g), d});
        }
    }
    if (f.size() > 1) {
        const std::size_t d = f.size() - 1;
        out.push_back({std::move(f), d});
    }
    return out;
}

// f monic, a product of distinct irreducibles of degree d.
auto split(const ExtensionOps& ops, const FieldPoly& f, std::size_t d, std::mt19937_64& random,
           std::vector<FieldPoly>& out) -> void {
    if (f.size() == d + 1) {
        out.push_back(f);
        return;
    }
    const u64 p = ops.base.p;
    while (true) {
        FieldPoly a(f.size() - 1, ops.zero());
        for (Element& c : a) {
            for (u64& x : c) {
                x = random() % p;
            }
        }
        trim(ops, a);
        // The trace of a for p = 2, else a^((q^d - 1) / 2) - 1, both built from p-th powers.
        FieldPoly term = p == 2 ? a : power_small(ops, a, (p - 1) / 2, f);
        FieldPoly total = term;
        for (std::size_t i = 1; i < d * ops.length(); ++i) {
            term = power_small(ops, std::move(term), p, f);
            total = p == 2 ? plus(ops, std::move(total), term) : times_mod(ops, total, term, f);
        }
        if (p != 2) {
            total = minus(ops, std::move(total), FieldPoly{ops.one()});
        }
        FieldPoly g = common_divisor(ops, total, f);
        if (g.size() > 1 && g.size() < f.size()) {
            split(ops, long_division(ops, f, g).first, d, random, out);
            split(ops, g, d, random, out);
            return;
        }
    }
}

auto equal_degree_factors(const ExtensionOps& ops, const FieldPoly& f, std::size_t d)
    -> std::vector<FieldPoly> {
    std::mt19937_64 random(kSeed);
    std::vector<FieldPoly> out;
    split(ops, f, d, random, out);
    std::ranges::sort(out, poly_less);
    return out;
}

auto is_squarefree(const ExtensionOps& ops, const FieldPoly& f) -> bool {
    return common_divisor(ops, f, derived(ops, f)).size() == 1;
}

}  // namespace

// ---- Field ------------------------------------------------------------------------------------

auto Field::extension(std::uint64_t p, std::size_t n) -> Result<Field> {
    if (p >= kMaxPrime || n > kMaxExtension) {
        return make_error<Field>(MathError::overflow);
    }
    if (n == 0 || !proved_prime(p)) {
        return make_error<Field>(MathError::domain_error);
    }
    return Field{p, default_modulus(p, n)};
}

auto Field::with_modulus(std::uint64_t p, std::vector<std::uint64_t> modulus) -> Result<Field> {
    if (p >= kMaxPrime || modulus.size() > kMaxExtension + 1) {
        return make_error<Field>(MathError::overflow);
    }
    if (modulus.size() < 2 || !proved_prime(p) || modulus.back() != 1 ||
        !std::ranges::all_of(modulus, [p](u64 c) { return c < p; }) ||
        !irreducible(PrimeOps{p}, modulus)) {
        return make_error<Field>(MathError::domain_error);
    }
    return Field{p, std::move(modulus)};
}

auto Field::order() const -> BigInt { return big(p_).pow(degree()); }
auto Field::zero() const -> Element { return ops_of(*this).zero(); }
auto Field::one() const -> Element { return ops_of(*this).one(); }

auto Field::generator() const -> Element {
    // In a field of degree 1 the class of x is the root of x + c.
    return ops_of(*this).padded(remainder(PrimeOps{p_}, std::vector<u64>{0, 1}, modulus_));
}

auto Field::from_integer(std::int64_t v) const -> Element {
    const auto p = static_cast<std::int64_t>(p_);
    Element r = zero();
    r.front() = static_cast<u64>(((v % p) + p) % p);
    return r;
}

auto Field::from_index(const BigInt& i) const -> Result<Element> {
    if (i.is_negative() || i >= order()) {
        return make_error<Element>(MathError::domain_error);
    }
    BigInt rest = i;
    Element r = zero();
    for (u64& c : r) {
        const auto [q, digit] = divided(rest, big(p_));
        c = to_u64(digit);
        rest = q;
    }
    return r;
}

auto Field::contains(const Element& a) const -> bool {
    return a.size() == degree() && std::ranges::all_of(a, [this](u64 c) { return c < p_; });
}

auto Field::index_of(const Element& a) const -> Result<BigInt> {
    if (!contains(a)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    BigInt r;
    for (const u64 c : a | std::views::reverse) {
        r = r.multiply(big(p_)).add(big(c));
    }
    return r;
}

auto Field::add(const Element& a, const Element& b) const -> Result<Element> {
    if (!contains(a) || !contains(b)) {
        return make_error<Element>(MathError::domain_error);
    }
    return ops_of(*this).add(a, b);
}
auto Field::subtract(const Element& a, const Element& b) const -> Result<Element> {
    if (!contains(a) || !contains(b)) {
        return make_error<Element>(MathError::domain_error);
    }
    return ops_of(*this).sub(a, b);
}
auto Field::negate(const Element& a) const -> Result<Element> { return subtract(zero(), a); }
auto Field::multiply(const Element& a, const Element& b) const -> Result<Element> {
    if (!contains(a) || !contains(b)) {
        return make_error<Element>(MathError::domain_error);
    }
    return ops_of(*this).mul(a, b);
}

auto Field::inverse(const Element& a) const -> Result<Element> {
    if (!contains(a)) {
        return make_error<Element>(MathError::domain_error);
    }
    const auto ops = ops_of(*this);
    if (ops.is_zero(a)) {
        return make_error<Element>(MathError::division_by_zero);
    }
    return ops.inv(a);
}
auto Field::divide(const Element& a, const Element& b) const -> Result<Element> {
    return inverse(b).and_then([&](const Element& r) { return multiply(a, r); });
}

auto Field::power(const Element& a, const BigInt& e) const -> Result<Element> {
    if (!contains(a)) {
        return make_error<Element>(MathError::domain_error);
    }
    const auto ops = ops_of(*this);
    if (!e.is_negative()) {
        return ops.pow(a, e);
    }
    if (ops.is_zero(a)) {
        return make_error<Element>(MathError::division_by_zero);
    }
    return ops.pow(ops.inv(a), e.negate());
}

auto Field::frobenius(const Element& a, std::size_t k) const -> Result<Element> {
    if (!contains(a)) {
        return make_error<Element>(MathError::domain_error);
    }
    const auto ops = ops_of(*this);
    Element r = a;
    for (std::size_t i = 0; i < k % degree(); ++i) {
        r = ops.pow(std::move(r), p_);
    }
    return r;
}

auto Field::conjugates(const Element& a) const -> Result<std::vector<Element>> {
    if (!contains(a)) {
        return make_error<std::vector<Element>>(MathError::domain_error);
    }
    const auto ops = ops_of(*this);
    std::vector<Element> orbit{a};
    for (Element next = ops.pow(a, p_); next != a; next = ops.pow(next, p_)) {
        orbit.push_back(next);
    }
    return orbit;
}

auto Field::trace(const Element& a) const -> Result<std::uint64_t> {
    if (!contains(a)) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    const auto ops = ops_of(*this);
    Element image = a;
    Element sum = a;
    for (std::size_t i = 1; i < degree(); ++i) {
        image = ops.pow(std::move(image), p_);
        sum = ops.add(std::move(sum), image);
    }
    return sum.front();
}

auto Field::norm(const Element& a) const -> Result<std::uint64_t> {
    if (!contains(a)) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    const auto ops = ops_of(*this);
    Element image = a;
    Element product = a;
    for (std::size_t i = 1; i < degree(); ++i) {
        image = ops.pow(std::move(image), p_);
        product = ops.mul(product, image);
    }
    return product.front();
}

auto Field::minimal_polynomial(const Element& a) const -> Result<std::vector<std::uint64_t>> {
    return conjugates(a).and_then([&](const auto& orbit) -> Result<std::vector<std::uint64_t>> {
        const auto ops = ops_of(*this);
        FieldPoly product{ops.one()};
        for (const Element& root : orbit) {
            product = times(ops, product, FieldPoly{ops.sub(ops.zero(), root), ops.one()});
        }
        // The product over a Frobenius orbit has its coefficients in F_p.
        return std::ranges::to<std::vector<u64>>(
            product | std::views::transform([](const Element& c) { return c.front(); }));
    });
}

auto Field::element_order(const Element& a) const -> Result<BigInt> {
    const auto ops = ops_of(*this);
    if (!contains(a) || ops.is_zero(a)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return unit_group_factors(p_, degree()).and_then([&](const auto& primes) -> Result<BigInt> { return order_of(ops, a, primes); });
}

auto Field::is_primitive(const Element& a) const -> Result<bool> {
    if (!contains(a)) {
        return make_error<bool>(MathError::domain_error);
    }
    if (ops_of(*this).is_zero(a)) {
        return false;
    }
    return element_order(a).transform(
        [this](const BigInt& k) { return k == order().subtract(big(1)); });
}

auto Field::primitive_element() const -> Result<Element> {
    return unit_group_factors(p_, degree()).and_then([&](const auto& primes) -> Result<Element> {
        const auto ops = ops_of(*this);
        const BigInt group = order().subtract(big(1));
        // No element of F_p generates a proper extension, so the search starts above it.
        const BigInt first = degree() == 1 ? big(1) : big(p_);
        for (u64 k = 0; k < kPrimitiveSearch; ++k) {
            const auto a = from_index(first.add(big(k)));
            if (!a) {
                break;
            }
            if (std::ranges::all_of(primes, [&](const auto& prime) {
                    return ops.pow(*a, quotient(group, prime.first)) != ops.one();
                })) {
                return *a;
            }
        }
        return make_error<Element>(MathError::not_converged);
    });
}

auto Field::discrete_log(const Element& base, const Element& a) const
    -> Result<std::optional<BigInt>> {
    using Answer = Result<std::optional<BigInt>>;
    const auto ops = ops_of(*this);
    if (!contains(base) || !contains(a) || ops.is_zero(base)) {
        return make_error<std::optional<BigInt>>(MathError::domain_error);
    }
    if (ops.is_zero(a)) {
        return Answer{std::nullopt};
    }
    return unit_group_factors(p_, degree()).and_then([&](const auto& primes) -> Result<std::optional<BigInt>> {
        const BigInt order = order_of(ops, base, primes);
        // The group is cyclic, so the powers of base are exactly the elements whose order divides its.
        if (ops.pow(a, order) != ops.one()) {
            return Answer{std::nullopt};
        }
        std::vector<BigInt> residues;
        std::vector<BigInt> moduli;
        for (const auto& [prime, exponent] : primes) {
            std::uint32_t e = 0;
            BigInt power = big(1);
            while (e < exponent && divided(order, power.multiply(prime)).second.is_zero()) {
                power = power.multiply(prime);
                ++e;
            }
            if (e == 0) {
                continue;
            }
            if (prime > big(kMaxSubgroup)) {
                return make_error<std::optional<BigInt>>(MathError::not_converged);
            }
            const BigInt cofactor = quotient(order, power);
            const Element g = ops.pow(base, cofactor);
            const Element h = ops.pow(a, cofactor);
            const Element gamma = ops.pow(g, quotient(power, prime));
            BigInt x;
            BigInt digit = big(1);
            for (std::uint32_t k = 0; k < e; ++k) {
                const Element rest = ops.mul(ops.inv(ops.pow(g, x)), h);
                const Element target = ops.pow(rest, quotient(power, digit.multiply(prime)));
                x = x.add(digit.multiply(big(baby_giant(ops, gamma, target, to_u64(prime)))));
                digit = digit.multiply(prime);
            }
            residues.push_back(x);
            moduli.push_back(power);
        }
        if (moduli.empty()) {
            return Answer{BigInt{}};
        }
        return nimblecas::crt(residues, moduli).and_then([&](const BigInt& x) { return x.mod(order); }).transform([](BigInt x) { return std::optional{std::move(x)}; });
    });
}

// ---- PolynomialRing ---------------------------------------------------------------------------

auto PolynomialRing::make(FieldPoly f) const -> Result<FieldPoly> {
    return checked(field_, std::move(f));
}

auto PolynomialRing::from_integers(std::span<const std::int64_t> c) const -> Result<FieldPoly> {
    FieldPoly f;
    for (const std::int64_t v : c) {
        f.push_back(field_.from_integer(v));
    }
    return make(std::move(f));
}

auto PolynomialRing::add(const FieldPoly& f, const FieldPoly& g) const -> Result<FieldPoly> {
    return zip_results(make(f), make(g)).and_then(unpacked([&](const auto& a, const auto& b) -> Result<FieldPoly> { return plus(ops_of(field_), a, b); }));
}
auto PolynomialRing::subtract(const FieldPoly& f, const FieldPoly& g) const -> Result<FieldPoly> {
    return zip_results(make(f), make(g)).and_then(unpacked([&](const auto& a, const auto& b) -> Result<FieldPoly> { return minus(ops_of(field_), a, b); }));
}
auto PolynomialRing::multiply(const FieldPoly& f, const FieldPoly& g) const -> Result<FieldPoly> {
    return zip_results(make(f), make(g)).and_then(unpacked([&](const auto& a, const auto& b) -> Result<FieldPoly> {
        if (!a.empty() && !b.empty() && a.size() + b.size() > kMaxPolyDegree + 2) {
            return make_error<FieldPoly>(MathError::overflow);
        }
        return times(ops_of(field_), a, b);
    }));
}

auto PolynomialRing::divide(const FieldPoly& f, const FieldPoly& g) const -> Result<PolyDivision> {
    return zip_results(make(f), make(g)).and_then(unpacked([&](const auto& a, const auto& b) -> Result<PolyDivision> {
        if (b.empty()) {
            return make_error<PolyDivision>(MathError::division_by_zero);
        }
        auto [q, r] = long_division(ops_of(field_), a, b);
        return PolyDivision{std::move(q), std::move(r)};
    }));
}

auto PolynomialRing::gcd(const FieldPoly& f, const FieldPoly& g) const -> Result<FieldPoly> {
    return zip_results(make(f), make(g)).and_then(unpacked([&](const auto& a, const auto& b) -> Result<FieldPoly> { return common_divisor(ops_of(field_), a, b); }));
}

auto PolynomialRing::monic(const FieldPoly& f) const -> Result<FieldPoly> {
    return make(f).and_then([this](FieldPoly a) -> Result<FieldPoly> {
        if (a.empty()) {
            return make_error<FieldPoly>(MathError::domain_error);
        }
        return made_monic(ops_of(field_), std::move(a));
    });
}

auto PolynomialRing::derivative(const FieldPoly& f) const -> Result<FieldPoly> {
    return make(f).transform(
        [this](const FieldPoly& a) { return derived(ops_of(field_), a); });
}

auto PolynomialRing::evaluate(const FieldPoly& f, const Element& x) const -> Result<Element> {
    const auto a = make(f);
    if (!a || !field_.contains(x)) {
        return make_error<Element>(!a ? a.error() : MathError::domain_error);
    }
    const auto ops = ops_of(field_);
    Element r = ops.zero();
    for (const Element& c : *a | std::views::reverse) {
        r = ops.add(ops.mul(r, x), c);
    }
    return r;
}

auto PolynomialRing::power_mod(const FieldPoly& f, const BigInt& e, const FieldPoly& g) const
    -> Result<FieldPoly> {
    return zip_results(make(f), make(g)).and_then(unpacked([&](const auto& a, const auto& m) -> Result<FieldPoly> {
        if (m.empty()) {
            return make_error<FieldPoly>(MathError::division_by_zero);
        }
        if (e.is_negative()) {
            return make_error<FieldPoly>(MathError::domain_error);
        }
        const auto ops = ops_of(field_);
        const BigInt radix = big(u64{1} << 32U);
        FieldPoly square = remainder(ops, a, m);
        FieldPoly r = remainder(ops, FieldPoly{ops.one()}, m);
        for (BigInt rest = e; !rest.is_zero();) {
            const auto [q, low] = divided(rest, radix);
            r = times_mod(ops, r, power_small(ops, square, to_u64(low), m), m);
            rest = q;
            if (!rest.is_zero()) {
                square = power_small(ops, std::move(square), u64{1} << 32U, m);
            }
        }
        return std::move(r);
    }));
}

auto PolynomialRing::is_irreducible(const FieldPoly& f) const -> Result<bool> {
    return make(f).transform([this](const FieldPoly& a) {
        if (field_.degree() > 1) {
            return irreducible(ops_of(field_), a);
        }
        // Over F_p, on bare residues: the same test without a vector for each coefficient.
        return irreducible(PrimeOps{field_.characteristic()},
                           std::ranges::to<std::vector<u64>>(
                               a | std::views::transform(
                                       [](const Element& c) { return c.front(); })));
    });
}

auto PolynomialRing::squarefree(const FieldPoly& f) const -> Result<std::vector<PolyFactor>> {
    return monic(f).and_then([&](const auto& a) -> Result<std::vector<PolyFactor>> {
        std::vector<PolyFactor> out;
        squarefree_parts(ops_of(field_), a, 1, out);
        std::ranges::sort(out, {}, &PolyFactor::multiplicity);
        return std::move(out);
    });
}

auto PolynomialRing::distinct_degree(const FieldPoly& f) const
    -> Result<std::vector<DegreePart>> {
    return make(f).and_then([&](const auto& a) -> Result<std::vector<DegreePart>> {
        const auto ops = ops_of(field_);
        if (a.empty() || a.back() != ops.one() || !is_squarefree(ops, a)) {
            return make_error<std::vector<DegreePart>>(MathError::domain_error);
        }
        return degree_parts(ops, a);
    });
}

auto PolynomialRing::equal_degree(const FieldPoly& f, std::size_t d) const
    -> Result<std::vector<FieldPoly>> {
    return distinct_degree(f).and_then([&](const auto& parts) -> Result<std::vector<FieldPoly>> {
        if (d == 0 || parts.size() != 1 || parts.front().degree != d) {
            return make_error<std::vector<FieldPoly>>(MathError::domain_error);
        }
        return equal_degree_factors(ops_of(field_), parts.front().product, d);
    });
}

auto PolynomialRing::factor(const FieldPoly& f) const -> Result<PolyFactorization> {
    return make(f).and_then([&](const auto& a) -> Result<PolyFactorization> {
        if (a.empty()) {
            return make_error<PolyFactorization>(MathError::domain_error);
        }
        const auto ops = ops_of(field_);
        std::vector<PolyFactor> parts;
        squarefree_parts(ops, made_monic(ops, a), 1, parts);
        PolyFactorization out{.leading = a.back(), .factors = {}};
        for (const PolyFactor& part : parts) {
            for (const DegreePart& same : degree_parts(ops, part.factor)) {
                for (FieldPoly& g : equal_degree_factors(ops, same.product, same.degree)) {
                    out.factors.push_back({std::move(g), part.multiplicity});
                }
            }
        }
        std::ranges::sort(out.factors, poly_less, &PolyFactor::factor);
        return std::move(out);
    });
}

auto PolynomialRing::roots(const FieldPoly& f) const -> Result<std::vector<Element>> {
    return monic(f).and_then([&](const auto& a) -> Result<std::vector<Element>> {
        const auto ops = ops_of(field_);
        std::vector<Element> out;
        if (a.size() < 2) {
            return std::move(out);
        }
        // gcd(x^q - x, f) is the product of x - r over the roots r.
        const FieldPoly linear =
            common_divisor(ops, minus(ops, power_q(ops, variable(ops), a), variable(ops)), a);
        if (linear.size() < 2) {
            return std::move(out);
        }
        for (const FieldPoly& g : equal_degree_factors(ops, linear, 1)) {
            out.push_back(ops.sub(ops.zero(), g.front()));
        }
        std::ranges::sort(out, element_less);
        return std::move(out);
    });
}

}  // namespace nimblecas::gf
