// Fuzz tests for nimblecas.finite_field (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// In fields of at most 4096 elements every search (order, logarithm, roots, irreducibility) is
// compared with exhaustion. In larger fields the answers are substituted back.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.finite_field;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::gf;

namespace {

using i64 = std::int64_t;
using u64 = std::uint64_t;
using Picks = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(i64 v) -> BigInt { return BigInt::from_i64(v); }

struct Shape {
    u64 p;
    std::size_t n;
};
// The first kSmall fields are small enough to enumerate.
constexpr std::array<Shape, 16> kShapes{{{2, 1}, {2, 2}, {2, 3}, {2, 4}, {3, 1}, {3, 2}, {3, 3},
                                         {5, 1}, {5, 2}, {7, 2}, {11, 1}, {2, 8}, {101, 3},
                                         {65537, 2}, {4294967291ULL, 3}, {2, 61}}};
constexpr i64 kSmall = 12;

auto field(i64 k) -> const Field& {
    static const std::vector<Field> all = std::ranges::to<std::vector<Field>>(
        kShapes | std::views::transform(
                      [](const Shape& s) { return Field::extension(s.p, s.n).value(); }));
    return all.at(static_cast<std::size_t>(k));
}
auto size_of(const Field& f) -> i64 { return std::stoll(f.order().to_string()); }
// Spreads a pick over the whole field.
auto element(const Field& f, i64 pick) -> Element {
    const BigInt spread = big(pick).pow(5).add(big(pick));
    return f.from_index(spread.mod(f.order()).value()).value();
}
// In a small field the pick is the index, so that 0 and 1 come up.
auto small_element(const Field& f, i64 pick) -> Element {
    return f.from_index(big(pick % size_of(f))).value();
}
auto everything(const Field& f) -> std::vector<Element> {
    std::vector<Element> out;
    for (i64 i = 0; i < size_of(f); ++i) {
        out.push_back(f.from_index(big(i)).value());
    }
    return out;
}
auto is_zero(const Element& a) -> bool {
    return std::ranges::all_of(a, [](u64 c) { return c == 0; });
}

auto axioms(i64 k, i64 x, i64 y, i64 z) -> fuzz::Verdict {
    const Field& f = field(k);
    const auto a = element(f, x);
    const auto b = element(f, y);
    const auto c = element(f, z);
    const auto add = [&](const Element& u, const Element& v) { return f.add(u, v).value(); };
    const auto mul = [&](const Element& u, const Element& v) { return f.multiply(u, v).value(); };
    if (add(add(a, b), c) != add(a, add(b, c)) || mul(mul(a, b), c) != mul(a, mul(b, c))) {
        return "not associative";
    }
    if (mul(a, b) != mul(b, a) || add(a, b) != add(b, a)) {
        return "not commutative";
    }
    if (mul(a, add(b, c)) != add(mul(a, b), mul(a, c))) {
        return "not distributive";
    }
    if (add(a, f.zero()) != a || mul(a, f.one()) != a ||
        add(a, f.negate(a).value()) != f.zero() || f.subtract(add(a, b), b) != a) {
        return "identities";
    }
    if (is_zero(a)) {
        return holds(f.inverse(a) == std::unexpected(MathError::division_by_zero), "inverted 0");
    }
    return holds(mul(a, f.inverse(a).value()) == f.one() && f.divide(mul(a, b), a) == b,
                 "not a field");
}

auto structure(i64 k, i64 x, i64 y) -> fuzz::Verdict {
    const Field& f = field(k);
    const auto a = element(f, x);
    const auto b = element(f, y);
    const u64 p = f.characteristic();
    const auto sum = f.add(a, b).value();
    const auto product = f.multiply(a, b).value();
    if (f.frobenius(a) != f.power(a, BigInt::from_u64(p)) ||
        f.frobenius(a, f.degree()) != a || f.power(a, f.order()) != a) {
        return "Frobenius";
    }
    if (f.frobenius(sum) != f.add(f.frobenius(a).value(), f.frobenius(b).value())) {
        return "Frobenius is not additive";
    }
    if (f.trace(sum).value() != (f.trace(a).value() + f.trace(b).value()) % p ||
        f.norm(product).value() != (f.norm(a).value() * f.norm(b).value()) % p) {
        return "trace or norm";
    }
    const auto orbit = f.conjugates(a).value();
    const auto m = f.minimal_polynomial(a).value();
    if (m.size() != orbit.size() + 1 || m.back() != 1 || f.degree() % orbit.size() != 0) {
        return "degree of the minimal polynomial";
    }
    Element value = f.zero();
    for (const u64 c : m | std::views::reverse) {
        value = f.add(f.multiply(value, a).value(), f.from_integer(static_cast<i64>(c))).value();
    }
    const PolynomialRing prime(Field::extension(p, 1).value());
    const auto as_poly = std::ranges::to<FieldPoly>(
        m | std::views::transform([](u64 c) { return Element{c}; }));
    return holds(is_zero(value) && prime.is_irreducible(as_poly) == true,
                 "not the minimal polynomial");
}

auto conversions(i64 k, i64 x, i64 v) -> fuzz::Verdict {
    const Field& f = field(k);
    const auto a = element(f, x);
    const auto index = f.index_of(a);
    const auto p = static_cast<i64>(f.characteristic());
    const auto c = f.from_integer(v);
    // The generator is a root of the modulus.
    Element at = f.zero();
    for (const u64 m : f.modulus() | std::views::reverse) {
        at = f.add(f.multiply(at, f.generator()).value(), f.from_integer(static_cast<i64>(m))).value();
    }
    return holds(is_zero(at) && index && f.from_index(*index) == a && f.contains(a) && f.contains(c) &&
                     c.front() == static_cast<u64>(((v % p) + p) % p) &&
                     !f.from_index(f.order()) && !f.from_index(big(-1)) &&
                     !f.contains(Element(f.degree() + 1, 0)) &&
                     f.order() == BigInt::from_u64(f.characteristic()).pow(f.degree()) &&
                     f.modulus().size() == f.degree() + 1 && f.zero() == f.from_integer(0) &&
                     f.one() == f.from_integer(1),
                 "conversions");
}

auto groups(i64 k, i64 x, i64 y) -> fuzz::Verdict {
    const Field& f = field(k);
    const auto g = small_element(f, x);
    const auto a = small_element(f, y);
    if (is_zero(g)) {
        return holds(!f.element_order(g) && !f.discrete_log(g, a) && f.is_primitive(g) == false,
                     "0 has no order");
    }
    // The powers of g, by multiplication.
    std::vector<Element> powers{f.one()};
    for (auto next = g; next != f.one(); next = f.multiply(next, g).value()) {
        powers.push_back(next);
    }
    const auto order = f.element_order(g);
    if (!order || *order != big(static_cast<i64>(powers.size()))) {
        return "order";
    }
    const bool primitive = static_cast<i64>(powers.size()) == size_of(f) - 1;
    if (f.is_primitive(g) != primitive) {
        return "is_primitive";
    }
    const auto log = f.discrete_log(g, a);
    const auto found = std::ranges::find(powers, a);
    if (!log) {
        return "no logarithm";
    }
    if (found == powers.end()) {
        return holds(!*log, "a logarithm of a non-power");
    }
    return holds(*log && **log == big(found - powers.begin()), "wrong logarithm");
}

auto least_primitive(i64 k) -> fuzz::Verdict {
    const Field& f = field(k);
    const auto root = f.primitive_element();
    if (!root || f.is_primitive(*root) != true) {
        return "no primitive element";
    }
    for (const auto& a : everything(f)) {
        if (a == *root) {
            return fuzz::pass();
        }
        if (f.is_primitive(a) != false) {
            return "not the least";
        }
    }
    return "not in the field";
}

// Large fields: logarithms and orders are substituted back.
auto large_logarithm(i64 x, i64 e) -> fuzz::Verdict {
    const Field& f = field(12);  // GF(101^3): every prime factor of the group order is small
    const auto g = element(f, x);
    if (is_zero(g)) {
        return fuzz::skip();
    }
    const auto a = f.power(g, big(e).pow(3)).value();
    const auto log = f.discrete_log(g, a);
    const auto order = f.element_order(g);
    if (!log || !*log || !order) {
        return "no logarithm";
    }
    return holds(f.power(g, **log) == a && **log < *order && !(**log).is_negative() &&
                     f.power(g, *order) == f.one() &&
                     f.multiply(f.power(g, big(e)).value(), f.power(g, big(-e)).value()) == f.one(),
                 "wrong logarithm");
}

// Whether a monic polynomial of degree at most 4 over GF(p) has no monic divisor, by trial.
auto irreducible_by_trial(const PolynomialRing& r, const FieldPoly& f) -> bool {
    const Field& k = r.field();
    const i64 q = size_of(k);
    for (std::size_t d = 1; 2 * d < f.size(); ++d) {
        i64 count = 1;
        for (std::size_t i = 0; i < d; ++i) {
            count *= q;
        }
        for (i64 tail = 0; tail < count; ++tail) {
            FieldPoly g;
            i64 rest = tail;
            for (std::size_t i = 0; i < d; ++i) {
                g.push_back(k.from_index(big(rest % q)).value());
                rest /= q;
            }
            g.push_back(k.one());
            if (r.divide(f, g).value().remainder.empty()) {
                return false;
            }
        }
    }
    return f.size() > 1;
}

auto moduli(i64 p, i64 n, Picks c) -> fuzz::Verdict {
    const auto up = static_cast<u64>(p);
    const auto un = static_cast<std::size_t>(n);
    const bool prime = p > 1 && std::ranges::none_of(std::views::iota(i64{2}, std::max(p, i64{2})),
                                                     [p](i64 d) { return p % d == 0; });
    const auto made = Field::extension(up, un);
    if (!prime || n == 0) {
        return holds(!made, "accepted a bad field");
    }
    if (!made) {
        return "refused";
    }
    const PolynomialRing ring(Field::extension(up, 1).value());
    const auto lift = [](const std::vector<u64>& m) {
        return std::ranges::to<FieldPoly>(
            m | std::views::transform([](u64 v) { return Element{v}; }));
    };
    if (!irreducible_by_trial(ring, lift(made->modulus()))) {
        return "a reducible default modulus";
    }
    // A monic candidate is accepted exactly when it is irreducible.
    std::vector<u64> m;
    for (const i64 v : c) {
        m.push_back(static_cast<u64>(v) % up);
    }
    m.resize(un, 0);
    m.push_back(1);
    return holds(Field::with_modulus(up, m).has_value() == irreducible_by_trial(ring, lift(m)),
                 "with_modulus disagrees with trial division");
}

auto polynomial(const PolynomialRing& r, const Picks& picks) -> FieldPoly {
    FieldPoly f;
    for (const i64 pick : picks) {
        f.push_back(small_element(r.field(), pick));
    }
    return r.make(std::move(f)).value();
}

auto ring_laws(i64 k, const Picks& a, const Picks& b, i64 x) -> fuzz::Verdict {
    const PolynomialRing r(field(k));
    const Field& base = r.field();
    const auto f = polynomial(r, a);
    const auto g = polynomial(r, b);
    const auto at = small_element(base, x);
    const auto eval = [&](const FieldPoly& h) { return r.evaluate(h, at).value(); };
    const auto sum = r.add(f, g).value();
    const auto product = r.multiply(f, g).value();
    if (eval(sum) != base.add(eval(f), eval(g)).value() ||
        eval(product) != base.multiply(eval(f), eval(g)).value() ||
        r.subtract(sum, g) != f) {
        return "not a ring";
    }
    // (f g)' = f' g + f g'
    const auto leibniz = r.add(r.multiply(r.derivative(f).value(), g).value(),
                               r.multiply(f, r.derivative(g).value()).value());
    if (r.derivative(product) != leibniz) {
        return "derivative";
    }
    if (g.empty()) {
        return holds(r.divide(f, g) == std::unexpected(MathError::division_by_zero), "divided by 0");
    }
    const auto d = r.divide(f, g).value();
    if (r.add(r.multiply(d.quotient, g).value(), d.remainder) != f ||
        d.remainder.size() >= g.size()) {
        return "f != q g + r";
    }
    const auto m = r.monic(g).value();
    return holds(m.back() == base.one() &&
                     r.multiply(m, FieldPoly{g.back()}) == g,
                 "monic");
}

auto gcds(i64 k, const Picks& a, const Picks& b, const Picks& c) -> fuzz::Verdict {
    const PolynomialRing r(field(k));
    const auto h = polynomial(r, c);
    const auto f = r.multiply(polynomial(r, a), h).value();
    const auto g = r.multiply(polynomial(r, b), h).value();
    const auto d = r.gcd(f, g).value();
    if (d.empty()) {
        return holds(f.empty() && g.empty(), "gcd 0");
    }
    const auto divides = [&](const FieldPoly& u, const FieldPoly& v) {
        return r.divide(v, u).value().remainder.empty();
    };
    return holds(d.back() == r.field().one() && divides(d, f) && divides(d, g) &&
                     (h.empty() || divides(h, d)),
                 "not a greatest common divisor");
}

auto powers(i64 k, const Picks& a, const Picks& m, i64 e) -> fuzz::Verdict {
    const PolynomialRing r(field(k));
    const auto f = polynomial(r, a);
    const auto g = polynomial(r, m);
    if (g.empty()) {
        return holds(!r.power_mod(f, big(e), g), "modulus 0");
    }
    FieldPoly want = r.divide(FieldPoly{r.field().one()}, g).value().remainder;
    for (i64 i = 0; i < e; ++i) {
        want = r.divide(r.multiply(want, f).value(), g).value().remainder;
    }
    return holds(r.power_mod(f, big(e), g) == want, "power_mod");
}

// The factorization of a product of random pieces, checked against trial division.
auto factorization(i64 k, const Picks& a, const Picks& b, i64 e, i64 c) -> fuzz::Verdict {
    const PolynomialRing r(field(k));
    const Field& base = r.field();
    const auto g = polynomial(r, a);
    auto f = polynomial(r, b);
    for (i64 i = 0; i < e; ++i) {
        f = r.multiply(f, g).value();
    }
    f = r.multiply(f, FieldPoly{small_element(base, c)}).value();
    if (f.empty()) {
        return holds(!r.factor(f) && !r.roots(f) && !r.squarefree(f), "factored 0");
    }
    const auto got = r.factor(f);
    if (!got) {
        return "no factorization";
    }
    FieldPoly product{got->leading};
    for (const auto& [h, multiplicity] : got->factors) {
        if (h.back() != base.one() || multiplicity == 0) {
            return "a factor is not monic";
        }
        if (size_of(base) <= 5 && h.size() <= 9 && !irreducible_by_trial(r, h)) {
            return "a reducible factor";
        }
        if (r.is_irreducible(h) != true) {
            return "is_irreducible refuses a factor";
        }
        for (std::size_t i = 0; i < multiplicity; ++i) {
            product = r.multiply(product, h).value();
        }
    }
    if (product != f) {
        return "the factors do not multiply to f";
    }
    for (auto i = got->factors.begin(); i != got->factors.end(); ++i) {
        if (std::ranges::any_of(std::next(i), got->factors.end(),
                                [&](const PolyFactor& o) { return o.factor == i->factor; })) {
            return "a factor appears twice";
        }
    }
    FieldPoly squares{base.one()};
    for (const auto& [part, multiplicity] : r.squarefree(f).value()) {
        for (std::size_t i = 0; i < multiplicity; ++i) {
            squares = r.multiply(squares, part).value();
        }
    }
    if (squares != r.monic(f).value()) {
        return "squarefree parts";
    }
    std::vector<Element> zeros;
    for (const auto& x : everything(base)) {
        if (is_zero(r.evaluate(f, x).value())) {
            zeros.push_back(x);
        }
    }
    return holds(r.roots(f) == zeros, "roots differ from a search");
}

auto degrees(i64 k, const Picks& a) -> fuzz::Verdict {
    const PolynomialRing r(field(k));
    const auto f = polynomial(r, a);
    if (f.empty()) {
        return holds(!r.distinct_degree(f) && !r.equal_degree(f, 1), "split 0");
    }
    const auto m = r.monic(f).value();
    const auto parts = r.distinct_degree(m);
    const bool squarefree = r.gcd(m, r.derivative(m).value()).value().size() == 1;
    if (!squarefree) {
        return holds(!parts && !r.equal_degree(m, 1), "accepted a repeated factor");
    }
    if (!parts) {
        return "refused";
    }
    FieldPoly product{r.field().one()};
    for (const auto& [part, d] : *parts) {
        const auto pieces = r.equal_degree(part, d);
        if (!pieces) {
            return "equal_degree refused";
        }
        for (const auto& piece : *pieces) {
            if (piece.size() != d + 1 || r.is_irreducible(piece) != true) {
                return "a piece of the wrong degree";
            }
            product = r.multiply(product, piece).value();
        }
        if (r.equal_degree(part, d + 1)) {
            return "accepted the wrong degree";
        }
    }
    return holds(product == m, "the parts do not multiply to f");
}

auto integer_polys(i64 k, const Picks& c) -> fuzz::Verdict {
    const PolynomialRing r(field(k));
    const auto f = r.from_integers(c);
    if (!f) {
        return "refused";
    }
    const auto p = static_cast<i64>(r.field().characteristic());
    std::size_t i = 0;
    for (const i64 v : c) {
        const Element want = r.field().from_integer(v % p);
        const Element got = i < f->size() ? f->at(i) : r.field().zero();
        if (got != want) {
            return "from_integers";
        }
        ++i;
    }
    return holds(r.make(*f) == *f && r.field().degree() == field(k).degree(), "make");
}

}  // namespace

auto main() -> int {
    const auto any = fuzz::integers(0, kShapes.size() - 1);
    const auto small = fuzz::integers(0, kSmall - 1);
    // Polynomial work over the prime fields and the smallest extensions.
    const auto tiny = fuzz::one_of(std::vector<i64>{0, 1, 2, 4, 5, 7, 10});
    const auto pick = fuzz::integers(0, 1000000);
    const auto coefficients = fuzz::vectors_of(fuzz::integers(0, 4095), 0, 6);
    const auto wide = fuzz::vectors_of(fuzz::integers(-100000, 100000), 0, 8);
    return fuzz::Suite("fuzz: nimblecas.finite_field", 400)
        .law("axioms", axioms, any, pick, pick, pick)
        .law("structure", structure, any, pick, pick)
        .law("conversions", conversions, any, pick, fuzz::integers(-1000000, 1000000))
        .law("groups", groups, small, fuzz::integers(0, 4095), fuzz::integers(0, 4095))
        .law("least_primitive", least_primitive, small)
        .law("large_logarithm", large_logarithm, pick, fuzz::integers(-1000, 1000))
        .law("moduli", moduli, fuzz::integers(0, 13), fuzz::integers(0, 4),
             fuzz::vectors_of(fuzz::integers(0, 20), 0, 4))
        .law("ring_laws", ring_laws, small, coefficients, coefficients, fuzz::integers(0, 4095))
        .law("gcds", gcds, small, coefficients, coefficients, coefficients)
        .law("powers", powers, small, coefficients, coefficients, fuzz::integers(0, 40))
        .law("factorization", factorization, tiny, coefficients, coefficients,
             fuzz::integers(0, 4), fuzz::integers(0, 4095))
        .law("degrees", degrees, tiny, coefficients)
        .law("integer_polys", integer_polys, small, wide)
        .run();
}
