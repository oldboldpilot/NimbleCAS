// Fuzz tests for nimblecas.bigsplitfield (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are construction and substitution: a polynomial over Q(sqrt d) is built from
// linear and irreducible quadratic factors that must come back, every returned root must be a
// root, their product (x - root) must give the polynomial back, and the degree of a quadratic or
// cubic splitting field is fixed by which discriminants are squares.

import std;
import nimblecas.core;
import nimblecas.bigalgnum;
import nimblecas.bigalgpoly;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.bigsplitfield;

using namespace nimblecas;

namespace {

using Q = BigRational;
using QPoly = BigRationalPoly;
using Field = BigNumberField;
using Number = BigAlgebraicNumber;
using Poly = BigAlgebraicPoly;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> Q { return Q::from_int(v); }

auto rational_poly(std::initializer_list<std::int64_t> c) -> QPoly {
    std::vector<Q> out;
    for (const std::int64_t v : c) {
        out.push_back(integer(v));
    }
    return QPoly::from_coeffs(std::move(out));
}

auto quadratic_field(std::int64_t d) -> Field { return *Field::create(rational_poly({-d, 0, 1})); }

// a + b sqrt d
auto element(const Field& k, std::int64_t a, std::int64_t b) -> Number {
    return *k.from_poly(rational_poly({a, b}));
}

// from_coeffs returns a Result in one tier and a value in the other.
auto unwrap(Poly p) -> Poly { return p; }
auto unwrap(Result<Poly> p) -> Poly { return *std::move(p); }

auto make(const Field& k, std::vector<Number> c) -> Poly {
    return unwrap(Poly::from_coeffs(k, std::move(c)));
}

auto linear(const Field& k, const Number& root) -> Poly {
    return make(k, {*root.negate(), k.one()});
}

auto square_free_part(std::int64_t v) -> std::int64_t {
    std::int64_t out = v < 0 ? -1 : 1;
    std::int64_t n = std::abs(v);
    for (std::int64_t p = 2; p <= n; ++p) {
        int exponent = 0;
        for (; n % p == 0; n /= p) {
            ++exponent;
        }
        if (exponent % 2 != 0) {
            out *= p;
        }
    }
    return out;
}

// prod (x - (a + b sqrt d)) over distinct roots, times x^2 - p for a prime p with d != p.
auto planted(std::int64_t d, const std::vector<std::int64_t>& codes, bool quadratic)
    -> fuzz::Verdict {
    const Field k = quadratic_field(d);
    std::set<std::pair<std::int64_t, std::int64_t>> roots;
    for (const std::int64_t c : codes) {
        roots.insert({c / 5 - 2, c % 5 - 2});
    }
    Poly f = make(k, {k.one()});
    for (const auto& [a, b] : roots) {
        f = *f.multiply(linear(k, element(k, a, b)));
    }
    if (quadratic) {
        f = *f.multiply(Poly::embed(k, rational_poly({-11, 0, 1})));
    }
    const auto found = factor_over_field(k, f);
    const auto in_field = roots_in_field(k, f);
    if (!found || !in_field) {
        if (f.degree() > 4) {
            return fuzz::skip();  // beyond the work budget
        }
        const MathError why = found ? in_field.error() : found.error();
        return why == MathError::overflow
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused {}: {}", f.to_string(), to_string_view(why))};
    }
    std::size_t linears = 0;
    for (const Poly& g : *found) {
        linears += g.degree() == 1 ? 1U : 0U;
    }
    if (found->size() != roots.size() + (quadratic ? 1U : 0U) || linears != roots.size() ||
        in_field->size() != roots.size()) {
        return std::format("wrong factors of {}", f.to_string());
    }
    for (const auto& [a, b] : roots) {
        const Number want = element(k, a, b);
        if (std::ranges::none_of(*in_field, [&](const Number& r) { return r.is_equal(want); })) {
            return std::format("lost a root of {}", f.to_string());
        }
    }
    return fuzz::pass();
}

// x^2 - n adjoined to Q(sqrt d): degree 4 unless n is d times a square.
auto adjunction(std::int64_t d, std::int64_t n) -> fuzz::Verdict {
    const Field k = quadratic_field(d);
    const Poly g = Poly::embed(k, rational_poly({-n, 0, 1}));
    const auto got = adjoin_root(k, g);
    const bool irreducible = square_free_part(n) != 1 && square_free_part(n) != square_free_part(d);
    if (!irreducible) {
        return got ? holds(got->field.degree() != 4, "a field for a reducible polynomial")
                   : fuzz::pass();
    }
    if (!got) {
        return std::format("refused sqrt({}) over sqrt({})", n, d);
    }
    const Field& m = got->field;
    const auto root = got->root.multiply(got->root);
    const auto old = got->old_generator.multiply(got->old_generator);
    return holds(m.degree() == 4 && root && old && root->is_equal(element(m, n, 0)) &&
                     old->is_equal(element(m, d, 0)),
                 "not the roots in the new field");
}

// Each root satisfies its polynomial, and they are all of them.
auto splits(const std::vector<QPoly>& inputs, std::int64_t cap, std::int64_t degree)
    -> fuzz::Verdict {
    const auto got = splitting_field(inputs, cap);
    if (!got) {
        const MathError why = got.error();
        return degree <= std::min<std::int64_t>(cap, 6) && !(why == MathError::overflow)
                   ? fuzz::Verdict{std::format("refused a field of degree {}: {}", degree,
                                               to_string_view(why))}
                   : fuzz::pass();
    }
    const Field& k = got->field;
    if (k.degree() != degree || degree > cap || got->roots.size() != inputs.size()) {
        return std::format("a field of degree {} instead of {}", k.degree(), degree);
    }
    auto input = inputs.begin();
    for (const auto& [p, roots] : got->roots) {
        if (!p.is_equal(*input++) || roots.size() != static_cast<std::size_t>(p.degree())) {
            return "wrong polynomial or number of roots";
        }
        Poly product = make(k, {element(k, 1, 0)});
        for (const Number& r : roots) {
            product = *product.multiply(linear(k, r));
        }
        if (!product.is_equal(Poly::embed(k, *p.monic()))) {
            return std::format("the roots of {} do not give it back", p.to_string());
        }
    }
    return fuzz::pass();
}

auto quadratics(std::int64_t m, std::int64_t n, std::int64_t cap) -> fuzz::Verdict {
    const std::int64_t a = square_free_part(m);
    const std::int64_t b = square_free_part(n);
    if (a == 1 || b == 1 || m == 0 || n == 0) {
        return fuzz::skip();  // reducible input
    }
    return splits({rational_poly({-m, 0, 1}), rational_poly({-n, 0, 1})}, cap, a == b ? 2 : 4);
}

// x^3 + p x + q without a rational root: degree 3 if -4p^3 - 27q^2 is a square, else 6.
auto cubic(std::int64_t p, std::int64_t q, std::int64_t cap) -> fuzz::Verdict {
    for (std::int64_t r = -30; r <= 30; ++r) {
        if (r * r * r + p * r + q == 0) {
            return fuzz::skip();
        }
    }
    const std::int64_t disc = -4 * p * p * p - 27 * q * q;
    const auto side = static_cast<std::int64_t>(std::llround(
        std::sqrt(static_cast<double>(std::max<std::int64_t>(disc, 0)))));
    const bool square = disc >= 0 && side * side == disc;
    return splits({rational_poly({q, p, 0, 1})}, cap, square ? 3 : 6);
}

auto factor_text(std::int64_t d, const std::vector<Q>& c) -> Result<std::vector<std::string>> {
    const Field k = quadratic_field(d);
    return factor_over_field(k, Poly::embed(k, QPoly::from_coeffs(c)))
        .transform([](const std::vector<Poly>& list) {
            std::vector<std::string> out;
            for (const Poly& g : list) {
                out.push_back(g.to_string());
            }
            return out;
        });
}

auto root_text(std::int64_t d, const std::vector<Q>& c) -> Result<std::vector<std::string>> {
    const Field k = quadratic_field(d);
    return roots_in_field(k, Poly::embed(k, QPoly::from_coeffs(c)))
        .transform([](const std::vector<Number>& list) {
            std::vector<std::string> out;
            for (const Number& r : list) {
                out.push_back(r.to_string());
            }
            return out;
        });
}

auto adjoined_text(std::int64_t d, const std::vector<Q>& c) -> Result<std::string> {
    const Field k = quadratic_field(d);
    return adjoin_root(k, Poly::embed(k, QPoly::from_coeffs(c)))
        .transform([](const auto& r) { return r.field.to_string() + r.root.to_string(); });
}

auto field_text(const std::vector<std::vector<Q>>& c, std::int64_t cap) -> Result<std::string> {
    std::vector<QPoly> inputs;
    for (const auto& p : c) {
        inputs.push_back(QPoly::from_coeffs(p));
    }
    return splitting_field(inputs, cap).transform([](const auto& r) { return r.field.to_string(); });
}

}  // namespace

auto main() -> int {
    const auto radicand = fuzz::one_of(std::vector<std::int64_t>{-7, -3, -1, 2, 3, 5, 6, 7});
    const auto coefficient = fuzz::mixed(
        fuzz::mapped(fuzz::integers(-5, 5), [](std::int64_t v) { return integer(v); }),
        fuzz::big_rationals(30), 0.2);
    const auto coefficients = fuzz::vectors_of(coefficient, 0, 5);
    const auto batch = fuzz::vectors_of(fuzz::vectors_of(coefficient, 0, 5), 0, 3);
    const auto cap = fuzz::mixed(
        fuzz::integers(-1, 24),
        fuzz::one_of(std::vector<std::int64_t>{std::numeric_limits<std::int64_t>::min(),
                                               std::numeric_limits<std::int64_t>::max()}),
        0.05);
    return fuzz::Suite("fuzz: nimblecas.bigsplitfield", 30)
        .function("factor_over_field", factor_text, radicand, coefficients)
        .function("roots_in_field", root_text, radicand, coefficients)
        .function("adjoin_root", adjoined_text, radicand, coefficients)
        .function("splitting_field", field_text, batch, cap)
        .law("planted", planted, radicand, fuzz::vectors_of(fuzz::integers(0, 24), 0, 4),
             fuzz::Arbitrary<bool>::make())
        .law("adjunction", adjunction, radicand, fuzz::integers(-12, 12))
        .law("quadratics", quadratics, fuzz::integers(-12, 12), fuzz::integers(-12, 12),
             fuzz::integers(4, 24))
        .law("cubic", cubic, fuzz::integers(-7, 4), fuzz::integers(-4, 4), fuzz::integers(6, 24))
        .run();
}
