// NimbleCAS p-adic numbers.
// @author Olumuyiwa Oluwasanmi

module nimblecas.padic;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.integers;
import nimblecas.numbertheory;

namespace nimblecas::padic {
namespace {

constexpr std::uint64_t kMaxPrecision = 2000;
constexpr std::int64_t kMaxValuation = 1000000000;
constexpr std::size_t kMaxFormSize = 30;

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto bigu(std::uint64_t v) -> BigInt { return BigInt::from_u64(v); }
auto one() -> BigInt { return big(1); }
// Division for divisors that are not 0 by the course of the computation. It is total: a = q b + r
// holds for b = 0 too, with the quotient 0 and the remainder a.
auto quotient(const BigInt& a, const BigInt& b) -> BigInt { return a.divide(b).value_or(BigInt{}); }
auto remainder(const BigInt& a, const BigInt& b) -> BigInt { return a.mod(b).value_or(a); }
auto divides(const BigInt& d, const BigInt& n) -> bool { return remainder(n, d).is_zero(); }
// In [0, m), m > 0.
auto reduce(const BigInt& a, const BigInt& m) -> BigInt {
    BigInt r = remainder(a, m);
    return r.is_negative() ? r.add(m) : r;
}
auto power_of(std::uint64_t p, std::uint64_t k) -> BigInt { return bigu(p).pow(k); }
auto mulmod(const BigInt& a, const BigInt& b, const BigInt& m) -> BigInt {
    return reduce(a.multiply(b), m);
}
// a / b modulo m; domain_error unless b is a unit.
auto divmod_unit(const BigInt& a, const BigInt& b, const BigInt& m) -> Result<BigInt> {
    return mod_inverse(reduce(b, m), m).transform([&](const BigInt& inverse) { return mulmod(a, inverse, m); });
}
auto limit() -> const BigInt& {
    static const BigInt bound = big(2).pow(2048);
    return bound;
}

template <class T>
auto fail(MathError e) -> Result<T> {
    return make_error<T>(e);
}

auto is_prime(std::uint64_t p) -> bool {
    if (p < 1024) {
        return p >= 2 && std::ranges::none_of(std::views::iota(std::uint64_t{2}, p),
                                              [&](std::uint64_t d) { return d * d <= p && p % d == 0; });
    }
    return p >= 2 && integers::primality(bigu(p)).value_or(integers::Primality::not_prime) ==
                         integers::Primality::prime;
}

// The exponent of p in n != 0, and n with those factors removed.
auto strip(const BigInt& n, std::uint64_t p) -> std::pair<std::int64_t, BigInt> {
    const BigInt prime = bigu(p);
    BigInt rest = n;
    std::int64_t v = 0;
    while (divides(prime, rest)) {
        rest = quotient(rest, prime);
        ++v;
    }
    return {v, rest};
}

}  // namespace

auto Padic::from_parts(std::uint64_t p, std::int64_t valuation, const BigInt& unit,
                       std::uint64_t precision) -> Result<Padic> {
    if (!is_prime(p)) {
        return fail<Padic>(MathError::domain_error);
    }
    if (precision == 0) {
        return fail<Padic>(MathError::domain_error);
    }
    if (precision > kMaxPrecision || valuation > kMaxValuation || valuation < -kMaxValuation) {
        return fail<Padic>(MathError::overflow);
    }
    const BigInt modulus = power_of(p, precision);
    const BigInt u = reduce(unit, modulus);
    Padic out;
    out.prime_ = p;
    if (u.is_zero()) {
        out.valuation_ = valuation + static_cast<std::int64_t>(precision);
        out.unit_ = BigInt{};
        out.precision_ = 0;
        out.zero_ = true;
        return out;
    }
    const auto [v, rest] = strip(u, p);
    out.valuation_ = valuation + v;
    out.precision_ = precision - static_cast<std::uint64_t>(v);
    out.unit_ = rest;
    out.zero_ = false;
    return out;
}

auto Padic::from_integer(std::uint64_t p, const BigInt& n, std::uint64_t precision)
    -> Result<Padic> {
    if (n.abs() > limit()) {
        return fail<Padic>(MathError::overflow);
    }
    if (n.is_zero()) {
        if (!is_prime(p)) {
            return fail<Padic>(MathError::domain_error);
        }
        return zero(p, static_cast<std::int64_t>(precision));
    }
    // The valuation and the unit are exact: the precision counts digits above the valuation.
    const auto [v, rest] = strip(n, p);
    return from_parts(p, v, rest, precision);
}

auto Padic::from_rational(std::uint64_t p, const BigInt& num, const BigInt& den,
                          std::uint64_t precision) -> Result<Padic> {
    if (den.is_zero()) {
        return fail<Padic>(MathError::division_by_zero);
    }
    if (num.abs() > limit() || den.abs() > limit()) {
        return fail<Padic>(MathError::overflow);
    }
    return from_integer(p, num, precision).and_then([&](const Padic& a) {
        return from_integer(p, den, precision).and_then([&](const Padic& b) {
            return a.divide(b);
        });
    });
}

auto Padic::zero(std::uint64_t p, std::int64_t absolute_precision) -> Result<Padic> {
    if (!is_prime(p)) {
        return fail<Padic>(MathError::domain_error);
    }
    if (absolute_precision > kMaxValuation || absolute_precision < -kMaxValuation) {
        return fail<Padic>(MathError::overflow);
    }
    Padic out;
    out.prime_ = p;
    out.valuation_ = absolute_precision;
    return out;
}

auto Padic::valuation() const noexcept -> std::optional<std::int64_t> {
    return zero_ ? std::nullopt : std::optional{valuation_};
}

auto Padic::absolute_precision() const noexcept -> std::int64_t {
    return zero_ ? valuation_ : valuation_ + static_cast<std::int64_t>(precision_);
}

auto Padic::digits() const -> std::vector<std::uint64_t> {
    std::vector<std::uint64_t> out;
    const BigInt prime = bigu(prime_);
    BigInt rest = unit_;
    for (std::uint64_t i = 0; i < precision_; ++i) {
        out.push_back(remainder(rest, prime).to_u64().value_or(0));
        rest = quotient(rest, prime);
    }
    return out;
}

namespace {

// An integer x mod p^k with x = p^v u: the value of `a` expressed at valuation `at`, modulo
// p^(top - at), or nullopt when it vanishes there.
struct Aligned {
    BigInt value;
    BigInt modulus;
    std::int64_t top;
};

// The sum of two numbers with the same prime, as an integer at the lower valuation.
auto sum_of(const Padic& a, const Padic& b, bool subtract) -> Result<Padic> {
    const std::uint64_t p = a.prime();
    const std::int64_t top = std::min(a.absolute_precision(), b.absolute_precision());
    const auto low = [&](const Padic& x) {
        return x.is_zero() ? std::numeric_limits<std::int64_t>::max() : *x.valuation();
    };
    const std::int64_t base = std::min(low(a), low(b));
    if (a.is_zero() && b.is_zero()) {
        return Padic::zero(p, top);
    }
    if (base >= top) {
        return Padic::zero(p, top);
    }
    const auto width = static_cast<std::uint64_t>(top - base);
    if (width > kMaxPrecision) {
        // The digits between the lower valuation and the precision are too many to hold.
        return fail<Padic>(MathError::overflow);
    }
    const BigInt modulus = power_of(p, width);
    const auto place = [&](const Padic& x) {
        if (x.is_zero() || *x.valuation() - base >= static_cast<std::int64_t>(width)) {
            return BigInt{};
        }
        return mulmod(x.unit(), power_of(p, static_cast<std::uint64_t>(*x.valuation() - base)),
                      modulus);
    };
    const BigInt y = place(b);
    return Padic::from_parts(p, base, subtract ? place(a).subtract(y) : place(a).add(y), width);
}

auto same_prime(const Padic& a, const Padic& b) -> Result<void> {
    if (a.prime() != b.prime()) {
        return make_error<void>(MathError::domain_error);
    }
    return {};
}

}  // namespace

auto Padic::add(const Padic& o) const -> Result<Padic> {
    return same_prime(*this, o).and_then([&] { return sum_of(*this, o, false); });
}

auto Padic::subtract(const Padic& o) const -> Result<Padic> {
    return same_prime(*this, o).and_then([&] { return sum_of(*this, o, true); });
}

auto Padic::multiply(const Padic& o) const -> Result<Padic> {
    return same_prime(*this, o).and_then([&]() -> Result<Padic> {
        if (zero_ && o.zero_) {
            return zero(prime_, valuation_ + o.valuation_);
        }
        if (zero_ || o.zero_) {
            const Padic& z = zero_ ? *this : o;
            const Padic& other = zero_ ? o : *this;
            return zero(prime_, z.valuation_ + *other.valuation());
        }
        const std::uint64_t n = std::min(precision_, o.precision_);
        return from_parts(prime_, valuation_ + o.valuation_, unit_.multiply(o.unit_), n);
    });
}

auto Padic::negate() const -> Padic {
    Padic out = *this;
    if (!zero_) {
        out.unit_ = power_of(prime_, precision_).subtract(unit_);
    }
    return out;
}

auto Padic::inverse() const -> Result<Padic> {
    if (zero_) {
        return fail<Padic>(MathError::division_by_zero);
    }
    return divmod_unit(one(), unit_, power_of(prime_, precision_)).and_then([&](const BigInt& u) {
        return from_parts(prime_, -valuation_, u, precision_);
    });
}

auto Padic::divide(const Padic& o) const -> Result<Padic> {
    return same_prime(*this, o).and_then([&]() -> Result<Padic> { return o.inverse().and_then([&](const Padic& r) { return multiply(r); }); });
}

auto Padic::pow(std::int64_t exponent) const -> Result<Padic> {
    constexpr std::int64_t bound = 1000000000;
    if (exponent > bound || exponent < -bound) {
        return fail<Padic>(MathError::overflow);
    }
    if (exponent < 0) {
        return inverse().and_then([&](const Padic& r) { return r.pow(-exponent); });
    }
    if (zero_) {
        return exponent == 0 ? from_integer(prime_, one(), 1)
                             : zero(prime_, valuation_ * exponent);
    }
    if (valuation_ > kMaxValuation / std::max<std::int64_t>(exponent, 1) ||
        valuation_ < -kMaxValuation / std::max<std::int64_t>(exponent, 1)) {
        return fail<Padic>(MathError::overflow);
    }
    return unit_.modpow(big(exponent), power_of(prime_, precision_)).and_then([&](const BigInt& u) {
        return from_parts(prime_, valuation_ * exponent, u, precision_);
    });
}

auto Padic::congruent(const Padic& o) const -> Result<bool> {
    return same_prime(*this, o).and_then([&] { return sum_of(*this, o, true); }).transform(
        [&](const Padic& d) { return d.is_zero(); });
}

auto Padic::to_string() const -> std::string {
    if (zero_) {
        return std::format("O({}^{})", prime_, valuation_);
    }
    std::string out;
    std::uint64_t at = 0;
    for (const std::uint64_t d : digits()) {
        if (d != 0) {
            out += std::format("{}{}{}", out.empty() ? "" : " + ", d,
                               at == 0 ? "" : std::format("*{}^{}", prime_, at));
        }
        ++at;
    }
    return std::format("{}^{} * ({}) + O({}^{})", prime_, valuation_, out, prime_,
                       absolute_precision());
}

auto rational_valuation(const BigRational& x, std::uint64_t p) -> Result<std::int64_t> {
    if (!is_prime(p) || x.is_zero()) {
        return fail<std::int64_t>(MathError::domain_error);
    }
    if (x.numerator().abs() > limit() || x.denominator() > limit()) {
        return fail<std::int64_t>(MathError::overflow);
    }
    return strip(x.numerator(), p).first - strip(x.denominator(), p).first;
}

namespace {

using Poly = std::vector<BigInt>;

auto evaluate(const Poly& f, const BigInt& x, const BigInt& m) -> BigInt {
    BigInt r;
    for (const BigInt& c : std::views::reverse(f)) {
        r = reduce(r.multiply(x).add(c), m);
    }
    return r;
}
auto derivative(const Poly& f) -> Poly {
    Poly d;
    for (std::size_t i = 1; i < f.size(); ++i) {
        d.push_back(f[i].multiply(bigu(i)));
    }
    return d;
}
auto trimmed(Poly f) -> Poly {
    while (!f.empty() && f.back().is_zero()) {
        f.pop_back();
    }
    return f;
}

auto check_polynomial(const Poly& f) -> Result<void> {
    if (trimmed(f).empty()) {
        return make_error<void>(MathError::domain_error);
    }
    if (f.size() > 101 ||
        std::ranges::any_of(f, [](const BigInt& c) { return c.abs() > limit(); })) {
        return make_error<void>(MathError::overflow);
    }
    return {};
}

// The root of f modulo p^n that is r0 modulo p, f'(r0) a unit: Newton's iteration, doubling.
auto newton(const Poly& f, std::uint64_t p, BigInt r, std::uint64_t n) -> Result<BigInt> {
    struct Root {
        BigInt r;
        std::uint64_t have;  // r is a root modulo p^have
    };
    const Poly df = derivative(f);
    return try_while(Root{std::move(r), 1}, [n](const Root& x) { return x.have < n; }, [&](const Root& x) {
        const std::uint64_t have = std::min(2 * x.have, n);
        const BigInt m = power_of(p, have);
        return divmod_unit(evaluate(f, x.r, m), evaluate(df, x.r, m), m).transform([&](const BigInt& step) {
            return Root{reduce(x.r.subtract(step), m), have};
        });
    }).transform([](Root x) { return std::move(x.r); });
}

struct Context {
    std::uint64_t p;
    std::uint64_t precision;
    std::size_t nodes{};
    std::vector<BigInt> roots;  // integers modulo p^precision
};

// f(base + p^shift y) as a polynomial in y, divided by the largest power of p dividing it.
auto shifted(const Poly& f, const BigInt& base, std::uint64_t p, std::uint64_t shift) -> Poly {
    // Taylor shift by `base`, then scale y -> p^shift y; exact over the integers.
    Poly g = f;
    for (std::size_t i = 0; i + 1 < g.size(); ++i) {
        for (std::size_t j = g.size() - 1; j > i; --j) {
            const std::size_t below = j - 1;
            g[below] = g[below].add(base.multiply(g[j]));
        }
    }
    const BigInt scale = power_of(p, shift);
    BigInt factor = one();
    for (BigInt& c : g) {
        c = c.multiply(factor);
        factor = factor.multiply(scale);
    }
    return g;
}

auto content_valuation(const Poly& f, std::uint64_t p) -> std::int64_t {
    std::int64_t least = std::numeric_limits<std::int64_t>::max();
    for (const BigInt& c : f) {
        if (!c.is_zero()) {
            least = std::min(least, strip(c, p).first);
        }
    }
    return least;
}

// The largest valuation among the non-zero coefficients: it bounds the valuation of any root.
auto max_valuation(const Poly& f, std::uint64_t p) -> std::int64_t {
    std::int64_t most = 0;
    for (const BigInt& c : f) {
        if (!c.is_zero()) {
            most = std::max(most, strip(c, p).first);
        }
    }
    return most;
}

// Roots x = base + p^shift y of f in Z_p modulo p^precision; f is the polynomial for y.
auto collect(Context& ctx, const Poly& f, const BigInt& base, std::uint64_t shift)
    -> Result<void> {
    if (++ctx.nodes > 20000) {
        return make_error<void>(MathError::not_converged);
    }
    const std::uint64_t p = ctx.p;
    Poly g = trimmed(f);
    if (g.empty()) {
        return make_error<void>(MathError::domain_error);
    }
    const BigInt prime = bigu(p);
    const BigInt divisor = power_of(p, static_cast<std::uint64_t>(content_valuation(g, p)));
    for (BigInt& c : g) {
        c = quotient(c, divisor);
    }
    const Poly dg = derivative(g);
    for (std::uint64_t t = 0; t < p; ++t) {
        const BigInt residue = bigu(t);
        if (!evaluate(g, residue, prime).is_zero()) {
            continue;
        }
        const BigInt next = base.add(residue.multiply(power_of(p, shift)));
        if (!evaluate(dg, residue, prime).is_zero()) {
            // A simple root: it is determined by Newton's iteration from here on.
            const std::uint64_t rest = ctx.precision - shift;
            const auto found = newton(g, p, residue, rest).transform([&](const BigInt& y) {
                ctx.roots.push_back(base.add(y.multiply(power_of(p, shift))));
            });
            if (!found) {
                return found;
            }
            continue;
        }
        if (shift + 1 >= ctx.precision) {
            // Not separated at this precision: whether a root lies here is undecided.
            return make_error<void>(MathError::not_converged);
        }
        // x = next + p^(shift + 1) z: substitute into g(y), y = t + p z.
        const Poly h = shifted(g, residue, p, 1);
        if (auto ok = collect(ctx, h, next, shift + 1); !ok) {
            return ok;
        }
    }
    return {};
}

// The distinct roots in Z_p, as integers modulo p^precision.
auto roots_in_zp(const Poly& f, std::uint64_t p, std::uint64_t precision)
    -> Result<std::vector<BigInt>> {
    Context ctx{p, precision, 0, {}};
    Poly g = trimmed(f);
    bool zero_root = false;
    while (!g.empty() && g.front().is_zero()) {
        g.erase(g.begin());
        zero_root = true;
    }
    if (g.size() == 1 && !zero_root) {
        return std::vector<BigInt>{};
    }
    return (g.size() > 1 ? collect(ctx, g, BigInt{}, 0) : Result<void>{}).transform([&] {
        if (zero_root) {
            ctx.roots.push_back(BigInt{});
        }
        std::ranges::sort(ctx.roots);
        const auto repeated = std::ranges::unique(ctx.roots);
        ctx.roots.erase(repeated.begin(), repeated.end());
        return std::move(ctx.roots);
    });
}

// f / gcd(f, f'), cleared of denominators and content: the same roots, all simple.
auto squarefree(const Poly& f) -> Poly {
    std::vector<BigRational> c;
    for (const BigInt& v : f) {
        c.push_back(BigRational::from_bigint(v));
    }
    const auto poly = BigRationalPoly::from_coeffs(std::move(c));
    const auto g = poly.gcd(poly.derivative());
    if (!g || g->degree() <= 0) {
        return trimmed(f);
    }
    const auto q = poly.divide(*g);
    if (!q) {
        return trimmed(f);
    }
    BigInt common = one();
    for (const BigRational& r : q->quotient.coefficients()) {
        common = common.multiply(quotient(r.denominator(), BigInt::gcd(common, r.denominator())));
    }
    Poly out;
    BigInt content;
    for (const BigRational& r : q->quotient.coefficients()) {
        out.push_back(quotient(r.numerator().multiply(common), r.denominator()));
        content = BigInt::gcd(content, out.back());
    }
    for (BigInt& v : out) {
        v = quotient(v, content);
    }
    return out;
}

}  // namespace

auto hensel_lift(const std::vector<BigInt>& f, std::uint64_t p, const BigInt& r0,
                 std::uint64_t precision) -> Result<Padic> {
    return check_polynomial(f).and_then([&]() -> Result<Padic> {
        if (!is_prime(p) || precision == 0) {
            return fail<Padic>(MathError::domain_error);
        }
        if (precision > kMaxPrecision || r0.abs() > limit()) {
            return fail<Padic>(MathError::overflow);
        }
        const BigInt prime = bigu(p);
        const BigInt r = reduce(r0, prime);
        if (!evaluate(f, r, prime).is_zero() || evaluate(derivative(f), r, prime).is_zero()) {
            return fail<Padic>(MathError::domain_error);
        }
        return newton(f, p, r, precision).and_then([&](const BigInt& root) { return Padic::from_parts(p, 0, root, precision); });
    });
}

auto padic_roots(const std::vector<BigInt>& f, std::uint64_t p, std::uint64_t precision)
    -> Result<std::vector<Padic>> {
    return check_polynomial(f).and_then([&]() -> Result<std::vector<Padic>> {
        if (!is_prime(p) || precision == 0) {
            return fail<std::vector<Padic>>(MathError::domain_error);
        }
        if (precision > kMaxPrecision || p > 1000000) {
            return fail<std::vector<Padic>>(MathError::overflow);
        }
        Poly g = squarefree(f);
        return roots_in_zp(g, p, precision).and_then([&](const auto& integral_part) -> Result<std::vector<Padic>> {
            std::vector<Padic> out;
            const auto push = [&](const BigInt& root, std::uint64_t digits) -> Result<void> {
                return Padic::from_parts(p, 0, root, digits).transform([&](auto x) { out.push_back(std::move(x)); });
            };
            return try_for_each(integral_part, [&](const BigInt& r) -> Result<void> {
                return push(r, precision);
            }).and_then([&]() -> Result<std::vector<Padic>> {
                // Roots with negative valuation are the inverses of the roots of the reversed polynomial that
                // lie in p Z_p; they need B more digits, where B bounds their valuation.
                Poly reversed(g.rbegin(), g.rend());
                reversed = trimmed(reversed);
                while (!reversed.empty() && reversed.front().is_zero()) {
                    reversed.erase(reversed.begin());
                }
                if (reversed.size() <= 1) {
                    return std::move(out);
                }
                const auto extra = static_cast<std::uint64_t>(max_valuation(reversed, p));
                if (precision + extra > kMaxPrecision) {
                    return fail<std::vector<Padic>>(MathError::overflow);
                }
                return roots_in_zp(reversed, p, precision + extra).and_then([&](const std::vector<BigInt>& inverted) {
                    return try_for_each(inverted, [&](const BigInt& y) -> Result<void> {
                        if (y.is_zero() || !divides(bigu(p), y)) {
                            return {};
                        }
                        return Padic::from_parts(p, 0, y, precision + extra).and_then([](const Padic& v) { return v.inverse(); }).transform([&](const Padic& root) { out.push_back(root); });
                    });
                }).transform([&] { return std::move(out); });
            });
        });
    });
}

namespace {

// The unit part as an integer, and the digits it has. Empty when u is not a square.
auto lift_unit_square_root(const BigInt& u, std::uint64_t p, std::uint64_t n)
    -> Result<std::optional<BigInt>> {
    if (p == 2) {
        // u = 1 mod 8: lift r bit by bit, r^2 = u mod 2^k, adding 2^(k-1) when bit k is wrong.
        if (reduce(u, big(8)) != one()) {
            return std::nullopt;
        }
        BigInt r = one();
        for (std::uint64_t k = 3; k < n; ++k) {
            if (reduce(r.multiply(r).subtract(u), power_of(2, k + 1)) != BigInt{}) {
                r = r.add(power_of(2, k - 1));
            }
        }
        return r;
    }
    return integers::square_roots_mod(u, bigu(p)).and_then([&](const std::vector<BigInt>& roots) -> Result<std::optional<BigInt>> {
        if (roots.empty()) {
            return std::nullopt;
        }
        const std::vector<BigInt> poly{u.negate(), BigInt{}, one()};
        return newton(poly, p, roots.front(), n);
    });
}

}  // namespace

auto square_root(const Padic& x) -> Result<std::optional<Padic>> {
    using Answer = Result<std::optional<Padic>>;
    const std::uint64_t p = x.prime();
    if (x.is_zero()) {
        const std::int64_t k = x.absolute_precision();
        const std::int64_t half = k / 2 + (k % 2 != 0 && k > 0 ? 1 : 0);
        return Padic::zero(p, half).transform([](Padic z) { return std::optional{std::move(z)}; });
    }
    if (*x.valuation() % 2 != 0) {
        return Answer{std::nullopt};
    }
    const std::uint64_t n = x.relative_precision();
    if (p == 2 && n < 3) {
        return fail<std::optional<Padic>>(MathError::not_converged);
    }
    return lift_unit_square_root(x.unit(), p, n).and_then([&](const std::optional<BigInt>& root) {
        if (!root) {
            return Answer{std::nullopt};
        }
        // For p = 2 the square is known to n digits but the root only to n - 1.
        const std::uint64_t digits = p == 2 ? n - 1 : n;
        return Padic::from_parts(p, *x.valuation() / 2, *root, digits)
            .transform([](Padic z) { return std::optional{std::move(z)}; });
    });
}

auto teichmuller(const Padic& x) -> Result<Padic> {
    if (x.is_zero() || *x.valuation() != 0) {
        return fail<Padic>(MathError::domain_error);
    }
    const std::uint64_t p = x.prime();
    const std::uint64_t n = x.relative_precision();
    const BigInt exponent = power_of(p, n - 1);
    return x.unit().modpow(exponent, power_of(p, n)).and_then([&](const BigInt& u) { return Padic::from_parts(p, 0, u, n); });
}

namespace {

// x = p^v u as an integer modulo p^k (k the absolute precision), for v >= 0.
auto integer_value(const Padic& x) -> std::pair<BigInt, std::uint64_t> {
    const std::uint64_t p = x.prime();
    const auto k = static_cast<std::uint64_t>(x.absolute_precision());
    if (x.is_zero()) {
        return {BigInt{}, k};
    }
    return {mulmod(x.unit(), power_of(p, static_cast<std::uint64_t>(*x.valuation())),
                   power_of(p, k)),
            k};
}

// The valuation of n!.
auto factorial_valuation(std::uint64_t n, std::uint64_t p) -> std::uint64_t {
    std::uint64_t v = 0;
    for (std::uint64_t q = n / p; q > 0; q /= p) {
        v += q;
    }
    return v;
}

}  // namespace

auto exp(const Padic& x) -> Result<Padic> {
    const std::uint64_t p = x.prime();
    const std::int64_t needed = p == 2 ? 2 : 1;
    const std::int64_t k = x.absolute_precision();
    if (!x.is_zero() && *x.valuation() < needed) {
        return fail<Padic>(MathError::domain_error);
    }
    if (x.is_zero() && k < needed) {
        // O(p^k) with k too small might be outside the disc of convergence.
        return fail<Padic>(MathError::domain_error);
    }
    if (k > static_cast<std::int64_t>(kMaxPrecision) || k < 0) {
        return fail<Padic>(MathError::overflow);
    }
    const auto [value, precision] = integer_value(x);
    // The term i has valuation >= i (w - 1/(p-1)) >= i (w (p-1) - 1) / (p-1); it is below the
    // precision no longer once i reaches precision (p-1) / (w (p-1) - 1).
    const auto w = static_cast<std::uint64_t>(x.is_zero() ? k : *x.valuation());
    // For a large p that product may not fit, and 1/(p-1) is less than the rounding up.
    const std::uint64_t terms =
        p > (std::uint64_t{1} << 32U) ? precision / w + 3 : precision * (p - 1) / (w * (p - 1) - 1) + 2;
    const std::uint64_t extra = factorial_valuation(terms, p) + 1;
    const BigInt modulus = power_of(p, precision + extra);
    // sum of x^k / k!, with the p-part of k! divided out of x^k exactly.
    struct Partial {
        BigInt sum = one();
        BigInt term = one();  // x^k / (k! with its p part removed), modulo p^(precision + extra)
        std::uint64_t lost = 0;
    };
    const BigInt prime = bigu(p);
    const BigInt x_int = value;
    const std::uint64_t known = precision;
    return try_fold(std::views::iota(std::uint64_t{1}, terms + 1), Partial{}, [&](Partial s, std::uint64_t i) {
        BigInt factor = bigu(i);
        std::uint64_t v = 0;
        while (divides(prime, factor)) {
            factor = quotient(factor, prime);
            ++v;
        }
        return divmod_unit(s.term.multiply(x_int), factor, modulus).transform([&](BigInt term) {
            const std::uint64_t lost = s.lost + v;
            // x^i has valuation >= i w >= lost, so dividing by p^lost is exact.
            const BigInt scaled = quotient(term, power_of(p, lost));
            return Partial{reduce(s.sum.add(scaled), power_of(p, known)), std::move(term), lost};
        });
    }).and_then([&](const Partial& s) { return Padic::from_parts(p, 0, s.sum, known); });
}

namespace {

// log(1 + t) for t = 0 modulo p, divided by p - 1 for an odd p, to n digits (n - 1 for p = 2).
auto log_near_one(const BigInt& t, std::uint64_t p, std::uint64_t n) -> Result<Padic> {
    if (t.is_zero()) {
        return Padic::zero(p, static_cast<std::int64_t>(n));
    }
    // log(1 + t) = sum (-1)^(k+1) t^k / k; the term k has valuation k w - v(k), which does not
    // decrease with k and reaches n + 1 at K: the terms before K are enough.
    const auto w = static_cast<std::uint64_t>(strip(t, p).first);
    const auto valuation_of = [&](std::uint64_t k) {
        std::uint64_t v = 0;
        for (std::uint64_t q = k; q % p == 0; q /= p) {
            ++v;
        }
        return v;
    };
    std::uint64_t last = 1;
    while (last * w - valuation_of(last) < n + 1) {
        ++last;
    }
    std::uint64_t extra = 0;
    for (std::uint64_t q = last; q > 0; q /= p) {
        ++extra;
    }
    const BigInt wide = power_of(p, n + extra);
    BigInt power = one();
    return try_fold(std::views::iota(std::uint64_t{1}, last), BigInt{}, [&](const BigInt& sum, std::uint64_t k) {
        power = mulmod(power, t, wide);
        const BigInt divided = power_of(p, valuation_of(k));
        return divmod_unit(quotient(power, divided), quotient(bigu(k), divided), wide).transform([&](const BigInt& term) {
            return k % 2 == 1 ? sum.add(term) : sum.subtract(term);
        });
    }).and_then([&](const BigInt& sum) {
        return divmod_unit(reduce(sum, wide), p == 2 ? one() : bigu(p - 1), wide);
    }).and_then([&](const BigInt& result) {
        // For p = 2 the logarithm is not an isometry on 1 + 2 Z_2: one digit is lost.
        const std::uint64_t digits = p == 2 ? n - 1 : n;
        return digits == 0 ? Padic::zero(p, 0) : Padic::from_parts(p, 0, reduce(result, power_of(p, digits)), digits);
    });
}

}  // namespace

auto log(const Padic& x) -> Result<Padic> {
    const std::uint64_t p = x.prime();
    if (x.is_zero() || *x.valuation() != 0) {
        return fail<Padic>(MathError::domain_error);
    }
    const std::uint64_t n = x.relative_precision();
    const BigInt modulus = power_of(p, n);
    // y = x^(p-1) lies in 1 + p Z_p; log x = log y / (p - 1), and for p = 2 y = x.
    return (p == 2 ? Result<BigInt>{x.unit()} : x.unit().modpow(bigu(p - 1), modulus)).and_then([&](const BigInt& y) {
        return log_near_one(reduce(y.subtract(one()), modulus), p, n);
    });
}

// ---- Hilbert symbols and quadratic forms ------------------------------------------------------

namespace {

// The square class of a non-zero rational, as the integer num * den.
auto integer_class(const BigRational& x) -> BigInt { return x.numerator().multiply(x.denominator()); }

auto check_rational(const BigRational& x) -> Result<void> {
    if (x.is_zero()) {
        return make_error<void>(MathError::domain_error);
    }
    if (x.numerator().abs() > limit() || x.denominator() > limit()) {
        return make_error<void>(MathError::overflow);
    }
    return {};
}

auto residue_symbol(const BigInt& u, std::uint64_t p) -> int {
    return jacobi_symbol(reduce(u, bigu(p)), bigu(p)).value_or(0);
}

auto small_mod(const BigInt& u, std::int64_t m) -> std::int64_t {
    return reduce(u, big(m)).to_i64().value_or(0);
}

auto hilbert(const BigInt& a, const BigInt& b, std::uint64_t p) -> int {
    const auto [alpha, u] = strip(a, p);
    const auto [beta, v] = strip(b, p);
    if (p == 2) {
        const auto epsilon = [](const BigInt& n) { return small_mod(n, 4) == 3 ? 1 : 0; };
        const auto omega = [](const BigInt& n) {
            const auto r = small_mod(n, 8);
            return r == 3 || r == 5 ? 1 : 0;
        };
        const std::int64_t e = epsilon(u) * epsilon(v) + (alpha % 2) * omega(v) +
                               (beta % 2) * omega(u);
        return e % 2 == 0 ? 1 : -1;
    }
    int sign = (alpha * beta % 2 != 0 && (p - 1) / 2 % 2 == 1) ? -1 : 1;
    if (beta % 2 != 0) {
        sign *= residue_symbol(u, p);
    }
    if (alpha % 2 != 0) {
        sign *= residue_symbol(v, p);
    }
    return sign;
}

auto check_form(const std::vector<BigRational>& a) -> Result<void> {
    if (a.empty()) {
        return make_error<void>(MathError::domain_error);
    }
    if (a.size() > kMaxFormSize) {
        return make_error<void>(MathError::overflow);
    }
    for (const BigRational& x : a) {
        if (auto ok = check_rational(x); !ok) {
            return ok;
        }
    }
    return {};
}

auto check_prime(std::uint64_t p) -> Result<void> {
    return is_prime(p) ? Result<void>{} : make_error<void>(MathError::domain_error);
}

auto product_of(const std::vector<BigRational>& a) -> BigRational {
    BigRational d = BigRational::from_int(1);
    for (const BigRational& x : a) {
        d = d.multiply(x);
    }
    return d;
}

auto square_class_in_qp(const BigInt& n, std::uint64_t p) -> bool {
    const auto [v, u] = strip(n, p);
    if (v % 2 != 0) {
        return false;
    }
    return p == 2 ? small_mod(u, 8) == 1 : residue_symbol(u, p) == 1;
}

auto hasse(const std::vector<BigRational>& a, std::uint64_t p) -> int {
    int sign = 1;
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = i + 1; j < a.size(); ++j) {
            sign *= hilbert(integer_class(a[i]), integer_class(a[j]), p);
        }
    }
    return sign;
}

auto isotropic_at(const std::vector<BigRational>& a, std::uint64_t p) -> bool {
    const std::size_t n = a.size();
    const auto cls = [&](std::size_t i) { return integer_class(a[i]); };
    if (n == 1) {
        return false;
    }
    if (n == 2) {
        return square_class_in_qp(cls(0).multiply(cls(1)).negate(), p);
    }
    if (n == 3) {
        return hilbert(cls(0).multiply(cls(2)).negate(), cls(1).multiply(cls(2)).negate(), p) == 1;
    }
    if (n == 4) {
        const BigInt d = integer_class(product_of(a));
        if (!square_class_in_qp(d, p)) {
            return true;
        }
        return hasse(a, p) == hilbert(big(-1), big(-1), p);
    }
    return true;
}

auto isotropic_real(const std::vector<BigRational>& a) -> bool {
    if (a.size() == 1) {
        return false;
    }
    const bool positive = std::ranges::any_of(a, [](const BigRational& x) { return x.sign() > 0; });
    const bool negative = std::ranges::any_of(a, [](const BigRational& x) { return x.sign() < 0; });
    return positive && negative;
}

// 2 and every prime dividing a numerator or a denominator of a form's coefficients.
auto bad_primes(const std::vector<std::vector<BigRational>>& forms)
    -> Result<std::vector<std::uint64_t>> {
    std::set<std::uint64_t> primes{2};
    return try_find_first(forms, [&](const auto& a) -> Result<std::optional<std::vector<std::uint64_t>>> {
        return try_find_first(a, [&](const BigRational& x) -> Result<std::optional<std::optional<std::vector<std::uint64_t>>>> {
            return integers::factor(integer_class(x).abs()).and_then([&](const auto& f) -> Result<std::optional<std::optional<std::vector<std::uint64_t>>>> {
                if (!f.complete()) {
                    return fail<std::vector<std::uint64_t>>(MathError::not_converged);
                }
                for (const auto& [q, e, proved] : f.primes) {
                    if (q > bigu(std::numeric_limits<std::uint64_t>::max())) {
                        return fail<std::vector<std::uint64_t>>(MathError::overflow);
                    }
                    primes.insert(q.to_u64().value_or(0));
                }
                return {};
            });
        }).and_then([&](auto settled) -> Result<std::optional<std::vector<std::uint64_t>>> {
            if (settled) {
                return *std::move(settled);
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<std::vector<std::uint64_t>> {
        if (decided) {
            return *std::move(decided);
        }
        return std::vector<std::uint64_t>(primes.begin(), primes.end());
    });
}

}  // namespace

auto hilbert_symbol(const BigRational& a, const BigRational& b, std::uint64_t p) -> Result<int> {
    return check_rational(a).and_then([&]() -> Result<int> {
        return check_rational(b).and_then([&]() -> Result<int> { return check_prime(p).and_then([&]() -> Result<int> { return hilbert(integer_class(a), integer_class(b), p); }); });
    });
}

auto hilbert_symbol_real(const BigRational& a, const BigRational& b) -> Result<int> {
    return check_rational(a).and_then([&]() -> Result<int> { return check_rational(b).and_then([&]() -> Result<int> { return a.sign() < 0 && b.sign() < 0 ? -1 : 1; }); });
}

auto is_square_in_qp(const BigRational& x, std::uint64_t p) -> Result<bool> {
    return check_rational(x).and_then([&]() -> Result<bool> { return check_prime(p).and_then([&]() -> Result<bool> { return square_class_in_qp(integer_class(x), p); }); });
}

auto form_discriminant(const std::vector<BigRational>& a) -> Result<BigRational> {
    return check_form(a).and_then([&]() -> Result<BigRational> { return product_of(a); });
}

auto form_signature(const std::vector<BigRational>& a)
    -> Result<std::pair<std::size_t, std::size_t>> {
    return check_form(a).and_then([&]() -> Result<std::pair<std::size_t, std::size_t>> {
        const auto positive = static_cast<std::size_t>(
            std::ranges::count_if(a, [](const BigRational& x) { return x.sign() > 0; }));
        return std::pair{positive, a.size() - positive};
    });
}

auto hasse_invariant(const std::vector<BigRational>& a, std::uint64_t p) -> Result<int> {
    return check_form(a).and_then([&]() -> Result<int> { return check_prime(p).and_then([&]() -> Result<int> { return hasse(a, p); }); });
}

auto isotropic_over_qp(const std::vector<BigRational>& a, std::uint64_t p) -> Result<bool> {
    return check_form(a).and_then([&]() -> Result<bool> { return check_prime(p).and_then([&]() -> Result<bool> { return isotropic_at(a, p); }); });
}

auto isotropic_over_r(const std::vector<BigRational>& a) -> Result<bool> {
    return check_form(a).and_then([&]() -> Result<bool> { return isotropic_real(a); });
}

auto isotropic_over_q(const std::vector<BigRational>& a) -> Result<bool> {
    return check_form(a).and_then([&]() -> Result<bool> {
        if (!isotropic_real(a)) {
            return false;
        }
        if (a.size() >= 5) {
            return true;
        }
        if (a.size() == 1) {
            return false;
        }
        return bad_primes({a}).and_then([&](const auto& primes) -> Result<bool> { return std::ranges::all_of(primes, [&](std::uint64_t p) { return isotropic_at(a, p); }); });
    });
}

auto equivalent_over_qp(const std::vector<BigRational>& a, const std::vector<BigRational>& b,
                        std::uint64_t p) -> Result<bool> {
    return check_form(a).and_then([&]() -> Result<bool> {
        return check_form(b).and_then([&]() -> Result<bool> {
            return check_prime(p).and_then([&]() -> Result<bool> {
                if (a.size() != b.size()) {
                    return false;
                }
                return product_of(a).divide(product_of(b)).transform([&](const BigRational& ratio) {
                    return square_class_in_qp(integer_class(ratio), p) && hasse(a, p) == hasse(b, p);
                });
            });
        });
    });
}

auto equivalent_over_q(const std::vector<BigRational>& a, const std::vector<BigRational>& b)
    -> Result<bool> {
    return check_form(a).and_then([&]() -> Result<bool> {
        return check_form(b).and_then([&]() -> Result<bool> {
            if (a.size() != b.size() || form_signature(a) != form_signature(b)) {
                return false;
            }
            return zip_results(bad_primes({a, b}), product_of(a).divide(product_of(b)))
                .and_then(unpacked([&](const std::vector<std::uint64_t>& primes, const BigRational& ratio) -> Result<bool> {
                    if (ratio.numerator().sign() <= 0) {
                        return false;
                    }
                    // The discriminants agree modulo squares at every prime when their ratio is a rational square.
                    return integers::integer_root(integer_class(ratio), 2).transform([&](const integers::IntegerRoot& root) {
                        return root.exact && std::ranges::all_of(primes, [&](std::uint64_t p) { return hasse(a, p) == hasse(b, p); });
                    });
                }));
        });
    });
}

}  // namespace nimblecas::padic
