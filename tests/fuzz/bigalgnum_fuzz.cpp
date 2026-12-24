// Fuzz tests for nimblecas.bigalgnum (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is arithmetic on coefficient vectors over BigRational: a convolution reduced
// by the monic modulus from the top, and the determinant of the multiplication matrix. The
// moduli are drawn from families known to be irreducible or known to factor.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigalgnum;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;

using namespace nimblecas;

namespace {

using Field = BigNumberField;
using Number = BigAlgebraicNumber;
using Poly = BigRationalPoly;
using Coeff = BigRational;
using V = std::vector<BigRational>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto widen(const BigRational& r) -> BigRational { return r; }

auto poly(const std::vector<std::int64_t>& c) -> Poly {
    std::vector<Coeff> out;
    for (const std::int64_t v : c) {
        out.push_back(Coeff::from_int(v));
    }
    return Poly::from_coeffs(std::move(out));
}

auto widen(const Poly& p, std::size_t size) -> V {
    V out(size);
    auto it = out.begin();
    for (const Coeff& c : p.coefficients()) {
        *it++ = widen(c);
    }
    return out;
}

// The remainder of p modulo the monic m (both lowest degree first), with m.size() - 1 entries.
auto reduced(V p, const V& m) -> V {
    const auto d = m.size() - 1;
    while (p.size() > d) {
        const BigRational top = p.back();
        p.pop_back();
        auto target = p.end() - static_cast<std::ptrdiff_t>(d);
        for (auto c = m.begin(); target != p.end(); ++c, ++target) {
            *target = target->subtract(top.multiply(*c));
        }
    }
    p.resize(d);
    return p;
}

auto product(const V& a, const V& b, const V& m) -> V {
    V out(a.size() + b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        auto target = out.begin() + static_cast<std::ptrdiff_t>(i);
        for (const BigRational& y : b) {
            *target = target->add(a.at(i).multiply(y));
            ++target;
        }
    }
    return reduced(std::move(out), m);
}

// Row j holds the coordinates of a x^j: the transpose of the multiplication matrix, with the
// same determinant and trace.
auto matrix(const V& a, const V& m) -> std::vector<V> {
    std::vector<V> rows;
    V current = a;
    for (std::size_t j = 0; j < a.size(); ++j) {
        rows.push_back(current);
        current.insert(current.begin(), BigRational{});
        current = reduced(std::move(current), m);
    }
    return rows;
}

auto determinant(std::vector<V> a) -> BigRational {
    BigRational out = integer(1);
    for (std::size_t k = 0; k < a.size(); ++k) {
        std::size_t pivot = k;
        while (pivot < a.size() && a.at(pivot).at(k).is_zero()) {
            ++pivot;
        }
        if (pivot == a.size()) {
            return BigRational{};
        }
        if (pivot != k) {
            std::swap(a.at(pivot), a.at(k));
            out = out.negate();
        }
        out = out.multiply(a.at(k).at(k));
        for (std::size_t r = k + 1; r < a.size(); ++r) {
            const auto f = *a.at(r).at(k).divide(a.at(k).at(k));
            for (std::size_t c = k; c < a.size(); ++c) {
                a.at(r).at(c) = a.at(r).at(c).subtract(f.multiply(a.at(k).at(c)));
            }
        }
    }
    return out;
}

// Monic moduli, irreducible by Eisenstein at p (which covers x - p and x^2 + p x + p) or as
// x^2 + c with c > 0.
struct Modulus {
    std::vector<std::int64_t> coefficients;
};

auto irreducible(std::int64_t degree, std::int64_t pick, std::int64_t k, std::int64_t l)
    -> std::vector<std::int64_t> {
    const std::array<std::int64_t, 3> primes{2, 3, 5};
    const auto p = primes.at(static_cast<std::size_t>(pick));
    std::vector<std::int64_t> c{(k % p == 0 ? 1 : k) * p};  // p divides it once
    for (std::int64_t i = 1; i < degree; ++i) {
        c.push_back(i == 1 ? l * p : 0);
    }
    c.push_back(1);
    return c;
}

auto is(const Result<Number>& r, const V& expected, bool small, std::string_view name)
    -> fuzz::Verdict {
    if (!r) {
        return false && small ? fuzz::skip()
                         : fuzz::Verdict{std::format("{}: refused: {}", name,
                                                     to_string_view(r.error()))};
    }
    return holds(r->value().degree() < static_cast<std::int64_t>(expected.size()) &&
                     widen(r->value(), expected.size()) == expected,
                 std::format("{}: wrong residue", name));
}

auto first_of(std::initializer_list<fuzz::Verdict> verdicts) -> fuzz::Verdict {
    for (const auto& v : verdicts) {
        if (v && *v != fuzz::Suite::kSkipped) {
            return v;
        }
    }
    return fuzz::pass();
}

auto field_of(std::int64_t degree, std::int64_t pick, std::int64_t k, std::int64_t l)
    -> std::pair<Result<Field>, V> {
    const auto c = irreducible(degree, pick, k, l);
    V m;
    for (const std::int64_t v : c) {
        m.push_back(integer(v));
    }
    return {Field::create(poly(c)), std::move(m)};
}

auto arithmetic(std::int64_t degree, std::int64_t pick, std::int64_t k, const Poly& p,
                const Poly& q, std::int64_t e) -> fuzz::Verdict {
    const auto [field, m] = field_of(degree, pick, k, k - 1);
    if (!field) {
        return "an irreducible modulus was refused";
    }
    const auto d = static_cast<std::size_t>(degree);
    const auto a = field->from_poly(p);
    const auto b = field->from_poly(q);
    if (!a || !b) {
        return fuzz::skip();
    }
    const auto full = [&](const Poly& r) {
        return reduced(widen(r, static_cast<std::size_t>(std::max<std::int64_t>(r.degree() + 1, 0))),
                       m);
    };
    const auto x = full(p);
    const auto y = full(q);
    if (widen(a->value(), d) != x || widen(b->value(), d) != y) {
        return "from_poly is not the remainder";
    }
    V sum = x;
    V difference = x;
    V negated = x;
    std::ranges::transform(x, y, sum.begin(),
                           [](const auto& u, const auto& v) { return u.add(v); });
    std::ranges::transform(x, y, difference.begin(),
                           [](const auto& u, const auto& v) { return u.subtract(v); });
    std::ranges::transform(x, negated.begin(), [](const auto& u) { return u.negate(); });
    V power(d);
    power.front() = integer(1);
    for (std::int64_t i = 0; i < e; ++i) {
        power = product(power, x, m);
    }
    const bool small = degree <= 3 && p.degree() <= 2 && q.degree() <= 2;
    if (const auto bad = first_of({is(a->add(*b), sum, small, "add"),
                                   is(a->subtract(*b), difference, small, "subtract"),
                                   is(a->negate(), negated, small, "negate"),
                                   is(a->multiply(*b), product(x, y, m), small, "multiply"),
                                   is(a->pow(e), power, false && small, "pow"),
                                   is(a->scale(integer(e - 4)),
                                      product(x, reduced({integer(e - 4)}, m), m), small, "scale")})) {
        return bad;
    }
    const auto norm = a->norm();
    const auto trace = a->trace();
    const auto rows = matrix(x, m);
    BigRational diagonal;
    std::size_t i = 0;
    for (const V& row : rows) {
        diagonal = diagonal.add(row.at(i++));
    }
    if ((norm && widen(*norm) != determinant(rows)) || (trace && widen(*trace) != diagonal)) {
        return "norm or trace";
    }
    const auto inverse = b->inverse();
    const auto quotient = a->divide(*b);
    if (b->is_zero()) {
        return holds(!inverse && !quotient && inverse == std::unexpected(MathError::division_by_zero) &&
                         quotient == std::unexpected(MathError::division_by_zero),
                     "divided by zero");
    }
    // The modulus is irreducible, so every other element has an inverse.
    if (inverse) {
        V one(d);
        one.front() = integer(1);
        if (product(widen(inverse->value(), d), y, m) != one) {
            return "b times its inverse is not 1";
        }
        if (quotient && product(widen(quotient->value(), d), y, m) != x) {
            return "(a / b) b != a";
        }
    } else if (true) {
        return "an inverse was refused";
    }
    const auto negative = a->pow(-1 - e);
    return holds(!negative && negative == std::unexpected(MathError::domain_error), "a negative power");
}

auto parts(std::int64_t degree, std::int64_t pick, std::int64_t k, const Poly& p,
           std::int64_t c, std::int64_t other) -> fuzz::Verdict {
    const auto [field, m] = field_of(degree, pick, k, 0);
    const auto [second, n] = field_of(other, pick, k, 0);
    const auto modulus = poly(irreducible(degree, pick, k, 0));
    // A non-monic multiple names the same field.
    const auto multiple = Field::create(poly([&] {
        auto v = irreducible(degree, pick, k, 0);
        for (auto& u : v) {
            u *= 3;
        }
        return v;
    }()));
    if (!field || !second || !multiple) {
        return "a field was refused";
    }
    const auto a = field->from_poly(p);
    const auto g = field->generator();
    if (!a || !g) {
        return fuzz::skip();
    }
    const auto d = static_cast<std::size_t>(degree);
    const auto constant = field->from_bigrational(Coeff::from_int(c));
    V unit(d);
    unit.front() = integer(1);
    V wanted(d);
    wanted.front() = integer(c);
    const auto x = reduced({BigRational{}, integer(1)}, m);
    const bool same = m == n;
    const auto mixed = a->add(second->one());
    const auto mixed_product = a->multiply(second->one());
    const auto mixed_quotient = a->divide(second->one());
    const auto mixed_difference = a->subtract(second->one());
    return holds(
        field->degree() == degree && field->modulus().is_equal(modulus) &&
            multiple->is_same(*field) && field->is_same(*second) == same &&
            field->to_string("t") == "Q[t]/(" + modulus.to_string("t") + ")" &&
            field->zero().is_zero() && field->one().is_one() &&
            widen(field->one().value(), d) == unit && widen(constant.value(), d) == wanted &&
            widen(g->value(), d) == x && a->field().is_same(*field) &&
            a->is_zero() == (widen(a->value(), d) == V(d)) &&
            a->is_one() == (widen(a->value(), d) == unit) && a->is_equal(*a) &&
            a->is_equal(constant) == (widen(a->value(), d) == wanted) &&
            a->to_string("t") == a->value().to_string("t") &&
            mixed.has_value() == same && mixed_product.has_value() == same &&
            mixed_quotient.has_value() == same && mixed_difference.has_value() == same,
        "a factory or predicate");
}

// Constants and zero define no field; a product does, with zero divisors.
auto factorable(std::int64_t r, std::int64_t s, std::int64_t c) -> fuzz::Verdict {
    const auto d = MathError::domain_error;
    const auto zero = Field::create(Poly{});
    const auto flat = Field::create(poly({c}));
    if (zero || flat || zero.error() != d || flat.error() != d) {
        return "a constant modulus was accepted";
    }
    const auto field = Field::create(poly({r * s, -(r + s), 1}));  // (x - r)(x - s)
    if (!field) {
        return "refused";
    }
    const auto a = field->from_poly(poly({-r, 1}));
    const auto b = field->from_poly(poly({c, 1}));
    if (!a || !b) {
        return "from_poly";
    }
    // x + c is a unit exactly when -c is neither root; x - r never is.
    const auto unit = b->inverse();
    const auto none = a->inverse();
    const bool invertible = -c != r && -c != s;
    return holds(!none && none == std::unexpected(MathError::division_by_zero) &&
                     unit.has_value() == invertible &&
                     (!unit || b->multiply(*unit)->is_one()),
                 "inversion modulo a product");
}

// A power whose coefficients could not be held is refused; a root of unity still has one.
auto huge_powers(std::int64_t pick, std::int64_t c) -> fuzz::Verdict {
    const auto exponent = std::int64_t{1} << 40;
    const auto [field, m] = field_of(2, pick, 1, 0);
    const auto i = Field::create(poly({1, 0, 1}));
    const auto a = field->from_poly(poly({c, 1}));
    const auto grows = a->pow(exponent);
    const auto turns = i->generator()->pow(exponent + 1);
    return holds(!grows && grows == std::unexpected(MathError::overflow) && turns &&
                     turns->is_equal(*i->generator()),
                 "a huge power");
}

}  // namespace

auto main() -> int {
    const auto degree = fuzz::integers(1, 4);
    const auto pick = fuzz::integers(0, 2);
    const auto k = fuzz::integers(-4, 4);
    const auto polys = fuzz::mapped(fuzz::rational_polys(4, fuzz::small_rationals(9)),
                                    [](const RationalPoly& p) {
                                        std::vector<BigRational> c;
                                        for (const Rational& v : p.coefficients()) {
                                            c.push_back(*BigRational::make(
                                                BigInt::from_i64(v.numerator()),
                                                BigInt::from_i64(v.denominator())));
                                        }
                                        return BigRationalPoly::from_coeffs(std::move(c));
                                    });
    const auto root = fuzz::integers(-6, 6);
    return fuzz::Suite("fuzz: nimblecas.bigalgnum", 600)
        .law("arithmetic", arithmetic, degree, pick, k, polys, polys, fuzz::integers(0, 9))
        .law("parts", parts, degree, pick, k, polys, root, degree)
        .law("factorable", factorable, root, root, root)
        .law("huge_powers", huge_powers, pick, fuzz::integers(-3, 3))
        .run();
}
