// Fuzz tests for nimblecas.field_tower (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// With numbers of any size, over the fields Q, Q(sqrt 2) and Q(2^(1/3)).

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigalgnum;
import nimblecas.bigalgpoly;
import nimblecas.bigfactor;
import nimblecas.bigfrobenius;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigresultant;
import nimblecas.field_tower;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using i64 = std::int64_t;
using Q = BigRational;
using P = BigRationalPoly;
using E = BigAlgebraicNumber;
using F = BigAlgebraicPoly;

struct Tier {
    using Number = Q;
    using Polynomial = P;
    using Field = BigNumberField;
    using Element = E;
    using FieldPolynomial = F;
    using MatrixType = BigMatrix;
    static constexpr MathError kTooLarge = MathError::not_implemented;
    static auto element(const BigNumberField& field, const Q& r) -> E { return field.from_bigrational(r); }
    static auto resultant(const P& p, const P& q) -> Result<Q> { return nimblecas::resultant(p, q); }
    static auto factors(const P& p) { return factor_over_Q(p); }
    static auto minimal_polynomial(const BigMatrix& m) -> Result<P> { return nimblecas::minimal_polynomial(m); }
    static auto check_irreducible(const P&) -> Result<void> { return {}; }
};

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 v) -> Q { return Q::from_int(v); }
auto poly(const std::vector<i64>& c) -> P { return P::from_coeffs(c | std::views::transform(q) | std::ranges::to<std::vector>()); }
auto field_of(i64 which) -> Result<BigNumberField> {
    const std::array moduli{poly({0, 1}), poly({-2, 0, 1}), poly({-2, 0, 0, 1})};
    return BigNumberField::create(moduli.at(static_cast<std::size_t>(which)));
}
// c[0] + c[1] a, c[2] + c[3] a, ... with the generator a.
auto elements(const BigNumberField& field, const std::vector<i64>& c) -> Result<std::vector<E>> {
    return try_transform(std::views::iota(0UZ, c.size() / 2), [&](std::size_t i) { return field.from_poly(poly({c.at(2 * i), c.at(2 * i + 1)})); });
}
// The polynomial with these coefficients and then 1.
auto over(const BigNumberField& field, const std::vector<i64>& c) -> Result<F> {
    return elements(field, c).and_then([&](std::vector<E> e) {
        e.push_back(field.one());
        return F::from_coeffs(field, std::move(e));
    });
}

auto interpolate(const std::vector<i64>& c, i64 more) -> fuzz::Verdict {
    const P p = poly(c);
    std::vector<Q> nodes;
    std::vector<Q> values;
    for (i64 k = 0; k < std::ssize(c) + more; ++k) {
        nodes.push_back(q(field_tower::alternating(k)));
        values.push_back(p.evaluate(nodes.back()).value_or(Q{}));
    }
    const auto got = field_tower::interpolate<Tier>(nodes, values);
    return holds(got && got->is_equal(p), "not the polynomial with these values");
}
auto alternating(i64 k) -> fuzz::Verdict {
    const i64 s = field_tower::alternating(k);
    return holds((s > 0 ? 2 * s - 1 : -2 * s) == k, "not the inverse of the numbering");
}
auto degree_product(i64 a, i64 b) -> fuzz::Verdict {
    const auto got = field_tower::degree_product(a, b);
    return holds(static_cast<__int128>(a) * b <= std::numeric_limits<i64>::max() ? got == a * b : !got, "a wrong product");
}
// f(x - a) at x is f at x - a, and shifting back gives f.
auto shifted(i64 which, const std::vector<i64>& c, i64 a0, i64 a1, i64 x) -> fuzz::Verdict {
    const auto law = [&](const BigNumberField& field, const F& f, const E& a) {
        const E at = field.from_bigrational(q(x));
        return zip_results(field_tower::shifted<Tier>(f, a), a.negate(), at.subtract(a)).and_then(unpacked([&](const F& g, const E& back, const E& moved) {
            return zip_results(field_tower::shifted<Tier>(g, back), g.evaluate(at), f.evaluate(moved)).transform(unpacked([&](const F& again, const E& left, const E& right) {
                return holds(again.is_equal(f) && left.is_equal(right), "not f(x - a)");
            }));
        }));
    };
    return field_of(which).and_then([&](const BigNumberField& field) {
        return zip_results(over(field, c), field.from_poly(poly({a0, a1}))).and_then(unpacked([&](const F& f, const E& a) { return law(field, f, a); }));
    }).value_or(fuzz::Verdict{"an error"});
}
// The norm of a product is the product of the norms.
auto norm(i64 which, const std::vector<i64>& c, const std::vector<i64>& d) -> fuzz::Verdict {
    const auto of = [](const F& f) { return field_tower::norm<Tier>(f, f.field().degree() * f.degree()); };
    return field_of(which).and_then([&](const BigNumberField& field) {
        return zip_results(over(field, c), over(field, d)).and_then(unpacked([&](const F& f, const F& g) {
            return zip_results(of(f), of(g), f.multiply(g).and_then(of)).transform(unpacked([](const P& a, const P& b, const P& ab) {
                return holds(a.multiply(b).is_equal(ab), "another norm for the product");
            }));
        }));
    }).value_or(fuzz::Verdict{"an error"});
}
// The roots of a product of linear factors are found.
auto factor(i64 which, const std::vector<i64>& c) -> fuzz::Verdict {
    const auto same = [](const E& a, const E& b) { return a.is_equal(b); };
    const auto law = [&](const BigNumberField& field, const std::vector<E>& roots) {
        return try_fold(roots, F::embed(field, poly({3})), [&](const F& f, const E& root) {
            return root.negate().and_then([&](const E& a) { return field_tower::linear<Tier>(field, a); }).and_then([&](const F& factor) { return f.multiply(factor); });
        })
            .and_then([&](const F& f) { return field_tower::factor<Tier>(field, f); })
            .and_then([](const std::vector<F>& factors) { return field_tower::linear_roots<Tier>(factors); })
            .transform([&](const std::vector<E>& found) { return holds(std::ranges::is_permutation(found, roots, same), "other roots"); });
    };
    return field_of(which).and_then([&](const BigNumberField& field) {
        return elements(field, c).and_then([&](const std::vector<E>& roots) {
            const bool repeated = std::ranges::any_of(roots, [&](const E& r) { return std::ranges::count_if(roots, [&](const E& s) { return same(r, s); }) > 1; });
            return repeated ? Result<fuzz::Verdict>{fuzz::skip()} : law(field, roots);
        });
    }).value_or(fuzz::Verdict{"an error"});
}
// Q(sqrt 2) with a root of x^2 - n: its square is n, and that of the image of sqrt 2 is 2.
auto adjoin(i64 n) -> fuzz::Verdict {
    if (std::ranges::contains(std::array{0, 1, 2, 4, 8, 9}, n)) {
        return fuzz::skip();  // the root is in the field
    }
    return field_of(1).and_then([&](const BigNumberField& field) { return field_tower::adjoin<Tier>(field, F::embed(field, poly({-n, 0, 1}))); })
        .and_then([&](const field_tower::Extension<Tier>& x) {
            return zip_results(x.root.multiply(x.root), x.old_generator.multiply(x.old_generator)).transform(unpacked([&](const E& a, const E& b) {
                return holds(x.field.degree() == 4 && a.is_equal(x.field.from_bigrational(q(n))) && b.is_equal(x.field.from_bigrational(q(2))), "not the roots");
            }));
        })
        .value_or(fuzz::Verdict{"an error"});
}
auto ordered(const std::vector<i64>& c) -> fuzz::Verdict {
    std::vector<P> p;
    for (std::span<const i64> rest{c}; rest.size() >= 3; rest = rest.subspan(3)) {
        p.push_back(poly({rest[0], rest[1], rest[2]}));
    }
    const auto order = field_tower::ordered(std::span<const P>{p}, std::less{});
    const auto complete = field_tower::with_all_roots(std::span<const P>{p}, std::vector<std::vector<E>>(p.size()));
    const bool constants = std::ranges::all_of(p, [](const P& x) { return x.degree() == 0; });
    return holds(order.size() == p.size() && std::ranges::is_sorted(order, {}, [&](std::size_t i) { return p.at(i).degree(); }) && complete.has_value() == constants,
                 "a wrong order, or missing roots were not seen");
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-3, 3);
    const auto fields = fuzz::integers(0, 2);
    return fuzz::Suite("fuzz: nimblecas.field_tower")
        .law("interpolate", interpolate, fuzz::vectors_of(fuzz::integers(-50, 50), 1, 7), fuzz::integers(0, 3))
        .law("alternating", alternating, fuzz::integers(0, 1'000'000))
        .law("degree_product", degree_product, fuzz::mixed(fuzz::integers(0, 99), fuzz::integers(0, std::numeric_limits<i64>::max()), 0.5), fuzz::integers(0, 1'000'000'000'000))
        .law("shifted", shifted, fields, fuzz::vectors_of(small, 2, 6), small, small, small)
        .law("norm", norm, fields, fuzz::vectors_of(small, 2, 4), fuzz::vectors_of(small, 2, 4))
        .law("factor", factor, fields, fuzz::vectors_of(small, 2, 6))
        .law("adjoin", adjoin, fuzz::integers(-12, 12))
        .law("ordered", ordered, fuzz::vectors_of(small, 0, 12))
        .excluded("linear", "law factor")
        .excluded("linear_roots", "law factor")
        .excluded("root_of_linear", "law factor")
        .excluded("mapped", "inside adjoin, which verifies it")
        .excluded("from_columns", "inside adjoin, which verifies it")
        .excluded("with_all_roots", "law ordered, and the fuzz tests of splitfield")
        .run();
}
