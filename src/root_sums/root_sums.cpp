// Exact real numbers c1 sqrt(n1) + ... + ck sqrt(nk).
// @author Olumuyiwa Oluwasanmi

module nimblecas.root_sums;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas {

namespace {

constexpr std::size_t kMostGenerators = 6;
constexpr std::size_t kMostBits = 16384;

auto whole(std::uint64_t n) -> BigInt { return BigInt::from_u64(n); }
auto one() -> BigInt { return whole(1); }
auto over(const BigInt& a) -> BigRational { return BigRational::from_bigint(a); }
// For a divisor that is not 0.
auto quotient(const BigInt& a, const BigInt& b) -> BigInt { return a.divide(b).value_or(BigInt{}); }
auto ratio(const BigInt& a, const BigInt& b) -> BigRational { return BigRational::make(a, b).value_or(BigRational{}); }
auto power_of_two(std::size_t bits) -> BigInt { return whole(2).pow(bits); }
auto bit_length(const BigInt& n) -> std::size_t {
    const auto limbs = n.limbs();
    return limbs.empty() ? 0 : (limbs.size() - 1) * 32 + static_cast<std::size_t>(std::bit_width(limbs.back()));
}
// The whole part of the root of n >= 0, by Newton's method from above. (integer_root of
// nimblecas.integers refuses numbers above 2^2048, and sums here must not fail.)
auto floor_root(const BigInt& n) -> BigInt {
    if (const auto word = n.to_u64(); word && *word < (std::uint64_t{1} << 52)) {
        return whole(static_cast<std::uint64_t>(std::sqrt(static_cast<double>(*word))));  // exact below 2^52
    }
    BigInt x = power_of_two((bit_length(n) + 1) / 2);
    while (true) {
        BigInt next = quotient(x + quotient(n, x), whole(2));
        if (next >= x) {
            return x;
        }
        x = std::move(next);
    }
}
// The root of a square; nothing for another number.
auto exact_root(const BigInt& n) -> std::optional<BigInt> {
    const auto limbs = n.limbs();
    const std::uint32_t low = limbs.empty() ? 0 : limbs.front() % 16;
    if (low != 0 && low != 1 && low != 4 && low != 9) {
        return std::nullopt;
    }
    BigInt r = floor_root(n);
    return r * r == n ? std::optional{std::move(r)} : std::nullopt;
}

auto small_primes() -> const std::vector<std::uint64_t>& {
    static const auto primes = [] {
        std::vector<std::uint64_t> found;
        for (std::uint64_t n = 2; n < 1000; ++n) {
            if (std::ranges::none_of(found, [&](std::uint64_t p) { return n % p == 0; })) {
                found.push_back(n);
            }
        }
        return found;
    }();
    return primes;
}

// sqrt(n) = outside * sqrt(inside).
struct Root {
    BigInt outside;
    BigInt inside;
};
auto simplest(BigInt n) -> Root {
    if (n.is_zero()) {
        return {.outside = {}, .inside = one()};
    }
    Root r{.outside = one(), .inside = one()};
    for (const std::uint64_t p : small_primes()) {
        const BigInt prime = whole(p);
        if (n < prime) {
            break;
        }
        std::size_t times = 0;
        for (auto split = n.divmod(prime); split && split->second.is_zero(); split = n.divmod(prime)) {
            n = split->first;
            ++times;
        }
        r.outside = r.outside * prime.pow(times / 2);
        r.inside = times % 2 == 1 ? r.inside * prime : r.inside;
    }
    if (const auto root = exact_root(n)) {
        r.outside = r.outside * *root;
    } else {
        r.inside = r.inside * n;
    }
    return r;
}
// sqrt(a) sqrt(b), for radicands that are in simplest form.
auto product_of_roots(const BigInt& a, const BigInt& b) -> Root {
    if (a == one() || b == one()) {
        return {.outside = one(), .inside = a == one() ? b : a};
    }
    if (a == b) {
        return {.outside = a, .inside = one()};
    }
    const BigInt g = BigInt::gcd(a, b);
    const BigInt inside = quotient(a, g) * quotient(b, g);
    const auto root = exact_root(inside);
    return root ? Root{.outside = g * *root, .inside = one()} : Root{.outside = g, .inside = inside};
}
// sqrt(a) / sqrt(b) if that is rational.
auto rational_quotient(const BigInt& a, const BigInt& b) -> std::optional<BigRational> {
    if (a == b) {
        return BigRational::from_int(1);
    }
    const BigInt g = BigInt::gcd(a, b);
    const auto top = exact_root(quotient(a, g));
    const auto bottom = top ? exact_root(quotient(b, g)) : std::nullopt;
    return bottom ? std::optional{ratio(*top, *bottom)} : std::nullopt;
}
auto insert(std::vector<RootTerm>& terms, const BigRational& coefficient, const BigInt& radicand) -> void {
    if (coefficient.is_zero()) {
        return;
    }
    for (auto t = terms.begin(); t != terms.end(); ++t) {
        if (const auto q = rational_quotient(radicand, t->radicand)) {
            t->coefficient = t->coefficient.add(coefficient.multiply(*q));
            if (t->coefficient.is_zero()) {
                terms.erase(t);
            }
            return;
        }
    }
    terms.insert(std::ranges::upper_bound(terms, radicand, {}, &RootTerm::radicand), {coefficient, radicand});
}

// The value times 2^bits, as low <= value < low + width.
struct Scaled {
    BigInt low;
    BigInt width;
};
auto scaled(const std::vector<RootTerm>& terms, std::size_t bits) -> Scaled {
    Scaled sum;
    const BigInt square = power_of_two(2 * bits);
    for (const auto& [c, n] : terms) {
        // floor(floor(x) / b) = floor(x / b) for whole b, so this is exact to one unit.
        const BigInt size = quotient(floor_root(c.numerator() * c.numerator() * n * square), c.denominator());
        sum.low = c.sign() > 0 ? sum.low + size : sum.low - size - one();
        sum.width = sum.width + one();
    }
    return sum;
}

// The field over Q that some radicands make. With generators g0, g1, ... its basis is the products of
// different sqrt(gi); an element is the list of its coordinates, where bit i of the place says whether
// sqrt(gi) is a factor. basis[s] = outside * sqrt(inside).
struct RootField {
    std::vector<BigInt> generators;
    std::vector<Root> basis{{.outside = one(), .inside = one()}};
    using Element = std::vector<BigRational>;

    // The place of sqrt(n) and its coordinate there.
    [[nodiscard]] auto find(const BigInt& n) const -> std::optional<std::pair<std::size_t, BigRational>> {
        for (std::size_t s = 0; s < basis.size(); ++s) {
            if (const auto q = rational_quotient(n, basis[s].inside)) {
                return std::pair{s, q->multiply(ratio(one(), basis[s].outside))};
            }
        }
        return std::nullopt;
    }
    [[nodiscard]] static auto of(const std::vector<RootTerm>& terms) -> Result<RootField> {
        RootField field;
        for (const RootTerm& t : terms) {
            if (field.find(t.radicand)) {
                continue;
            }
            if (field.generators.size() == kMostGenerators) {
                return make_error<RootField>(MathError::overflow);
            }
            field.generators.push_back(t.radicand);
            const std::vector<Root> old = field.basis;
            for (const Root& r : old) {
                Root next = product_of_roots(r.inside, t.radicand);
                next.outside = next.outside * r.outside;
                field.basis.push_back(std::move(next));
            }
        }
        return field;
    }
    [[nodiscard]] auto element(const std::vector<RootTerm>& terms) const -> Element {
        Element e(basis.size());
        for (const RootTerm& t : terms) {
            if (const auto at = find(t.radicand)) {
                e[at->first] = t.coefficient.multiply(at->second);
            }
        }
        return e;
    }
    [[nodiscard]] auto multiply(const Element& a, const Element& b) const -> Element {
        Element product(basis.size());
        for (std::size_t s = 0; s < a.size(); ++s) {
            for (std::size_t t = 0; t < b.size(); ++t) {
                if (a[s].is_zero() || b[t].is_zero()) {
                    continue;
                }
                BigRational c = a[s].multiply(b[t]);
                for (std::size_t i = 0; i < generators.size(); ++i) {
                    if (((s & t) >> i & 1) != 0) {
                        c = c.multiply(over(generators[i]));
                    }
                }
                const std::size_t place = s ^ t;
                product[place] = product[place].add(c);
            }
        }
        return product;
    }
    // sqrt(gi) becomes -sqrt(gi).
    [[nodiscard]] static auto conjugate(Element e, std::size_t i) -> Element {
        for (std::size_t s = 0; s < e.size(); ++s) {
            if ((s >> i & 1) != 0) {
                e[s] = e[s].negate();
            }
        }
        return e;
    }
    [[nodiscard]] auto terms(const Element& e) const -> std::vector<RootTerm> {
        std::vector<RootTerm> out;
        for (std::size_t s = 0; s < e.size(); ++s) {
            insert(out, e[s].multiply(over(basis[s].outside)), basis[s].inside);
        }
        return out;
    }
};

// Each step takes one generator out of the number, or finds a part of the root; the limit stops the
// rare search that does not end by itself.
auto root_within(const RootSum& x, std::size_t& steps) -> Result<RootSum> {
    if (x.sign() < 0) {
        return make_error<RootSum>(MathError::domain_error);
    }
    if (const auto q = x.rational()) {
        return RootSum::root_of(*q);
    }
    if (steps == 0) {
        return make_error<RootSum>(MathError::not_implemented);
    }
    --steps;
    return RootField::of(x.terms()).and_then([&](const auto& field) -> Result<RootSum> {
        // x = u + v, where v changes its sign with the last generator. If x = r^2 in a field of roots, then
        // u^2 - v^2 is the square of r times its conjugate, and (u + that root) / 2 the square of the part
        // of r that does not change. That part is a sum of roots if r is one.
        const std::size_t last = field.generators.size() - 1;
        const auto element = field.element(x.terms());
        return RootSum::make(field.terms(RootField::conjugate(element, last))).and_then([&](const auto& mirrored) -> Result<RootSum> {
            const BigRational half = ratio(one(), whole(2));
            const RootSum u = (x + mirrored).scale(half);
            const RootSum v = (x - mirrored).scale(half);
            const auto not_a_sum = [](MathError e) { return e == MathError::domain_error ? MathError::not_implemented : e; };
            return root_within(u * u - v * v, steps)
                .and_then([&](const RootSum& n) { return root_within((u + n).scale(half), steps); })
                .and_then([&](const RootSum& part) { return v.scale(half).divide(part).transform([&](const RootSum& rest) { return part + rest; }); })
                .transform_error(not_a_sum);
        });
    });
}

}  // namespace

auto RootSum::from_rational(const BigRational& value) -> RootSum {
    return value.is_zero() ? RootSum{} : RootSum{{{.coefficient = value, .radicand = one()}}};
}
auto RootSum::from_int(std::int64_t value) -> RootSum { return from_rational(BigRational::from_int(value)); }
auto RootSum::make(std::span<const RootTerm> terms) -> Result<RootSum> {
    RootSum sum;
    for (const auto& [c, n] : terms) {
        if (n.is_negative()) {
            return make_error<RootSum>(MathError::domain_error);
        }
        const Root r = simplest(n);
        insert(sum.terms_, c.multiply(over(r.outside)), r.inside);
    }
    return sum;
}
auto RootSum::root_of(const BigRational& square) -> Result<RootSum> {
    // sqrt(p/q) = sqrt(p q) / q
    return make(std::array{RootTerm{.coefficient = ratio(one(), square.denominator()), .radicand = square.numerator() * square.denominator()}});
}

auto RootSum::rational() const -> std::optional<BigRational> {
    if (terms_.empty()) {
        return BigRational{};
    }
    return terms_.size() == 1 && terms_.front().radicand == one() ? std::optional{terms_.front().coefficient} : std::nullopt;
}
auto RootSum::sign() const -> int {
    if (terms_.empty()) {
        return 0;
    }
    const int first = terms_.front().coefficient.sign();
    if (std::ranges::all_of(terms_, [&](const RootTerm& t) { return t.coefficient.sign() == first; })) {
        return first;
    }
    // The value is not 0, so that some precision separates it from 0.
    for (std::size_t bits = 64;; bits *= 2) {
        const auto [low, width] = scaled(terms_, bits);
        if (low.sign() > 0) {
            return 1;
        }
        if ((low + width).sign() <= 0) {
            return -1;
        }
    }
}

auto RootSum::add(const RootSum& o) const -> RootSum {
    RootSum sum = *this;
    std::ranges::for_each(o.terms_, [&](const RootTerm& t) { insert(sum.terms_, t.coefficient, t.radicand); });
    return sum;
}
auto RootSum::subtract(const RootSum& o) const -> RootSum { return add(o.negate()); }
auto RootSum::multiply(const RootSum& o) const -> RootSum {
    RootSum product;
    for (const RootTerm& a : terms_) {
        for (const RootTerm& b : o.terms_) {
            const Root r = product_of_roots(a.radicand, b.radicand);
            insert(product.terms_, a.coefficient.multiply(b.coefficient).multiply(over(r.outside)), r.inside);
        }
    }
    return product;
}
auto RootSum::negate() const -> RootSum { return scale(BigRational::from_int(-1)); }
auto RootSum::scale(const BigRational& factor) const -> RootSum {
    if (factor.is_zero()) {
        return {};
    }
    RootSum out = *this;
    std::ranges::for_each(out.terms_, [&](RootTerm& t) { t.coefficient = t.coefficient.multiply(factor); });
    return out;
}
auto RootSum::reciprocal() const -> Result<RootSum> {
    if (is_zero()) {
        return make_error<RootSum>(MathError::division_by_zero);
    }
    return RootField::of(terms_).and_then([&](const RootField& field) {
        // The product with a conjugate is without that generator; after the last one it is rational.
        RootField::Element rest = field.element(terms_);
        RootField::Element factor(rest.size());
        factor.front() = BigRational::from_int(1);
        for (std::size_t i = 0; i < field.generators.size(); ++i) {
            const auto mirrored = RootField::conjugate(rest, i);
            rest = field.multiply(rest, mirrored);
            factor = field.multiply(factor, mirrored);
        }
        return rest.front().reciprocal().transform([&](const BigRational& r) { return RootSum{field.terms(factor)}.scale(r); });
    });
}
auto RootSum::divide(const RootSum& o) const -> Result<RootSum> {
    return o.reciprocal().transform([&](const RootSum& r) { return multiply(r); });
}
auto RootSum::root() const -> Result<RootSum> {
    std::size_t steps = 64;
    return sign() < 0 ? make_error<RootSum>(MathError::domain_error) : root_within(*this, steps);
}

auto RootSum::enclosure(std::size_t bits) const -> Result<std::pair<BigRational, BigRational>> {
    if (bits > kMostBits) {
        return make_error<std::pair<BigRational, BigRational>>(MathError::overflow);
    }
    if (const auto q = rational()) {
        return std::pair{*q, *q};
    }
    const std::size_t fine = bits + static_cast<std::size_t>(std::bit_width(terms_.size()));
    const auto [low, width] = scaled(terms_, fine);
    const BigInt unit = power_of_two(fine);
    return std::pair{ratio(low, unit), ratio(low + width, unit)};
}
auto RootSum::approximate() const -> Result<double> {
    if (is_zero()) {
        return 0.0;
    }
    // Enough bits for the double and for the width of the enclosure.
    for (std::size_t bits = 64;; bits *= 2) {
        const auto [low, width] = scaled(terms_, bits);
        if (bit_length(low) >= 64 + bit_length(width)) {
            const double value = ratio(low, power_of_two(bits)).to_double();
            return std::isfinite(value) ? Result<double>{value} : make_error<double>(MathError::overflow);
        }
    }
}
auto RootSum::to_string() const -> std::string {
    if (terms_.empty()) {
        return "0";
    }
    std::string out;
    for (const auto& [c, n] : terms_) {
        const bool negative = c.sign() < 0;
        out += out.empty() ? (negative ? "-" : "") : (negative ? " - " : " + ");
        const BigRational size = negative ? c.negate() : c;
        const bool unit = size == BigRational::from_int(1);
        out += n == one() ? size.to_string() : (unit ? "" : size.to_string() + "*") + "sqrt(" + n.to_string() + ")";
    }
    return out;
}

}  // namespace nimblecas
