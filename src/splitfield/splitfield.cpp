// The implementation of nimblecas.splitfield.
// @author Olumuyiwa Oluwasanmi

module nimblecas.splitfield;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.algnum;
import nimblecas.algpoly;
import nimblecas.factor;
import nimblecas.resultant;
import nimblecas.frobenius;
import nimblecas.field_tower;

namespace nimblecas {
namespace {

// The types of nimblecas.field_tower for numbers of 64 bits.
struct Tier {
    using Number = Rational;
    using Polynomial = RationalPoly;
    using Field = NumberField;
    using Element = AlgebraicNumber;
    using FieldPolynomial = AlgebraicPoly;
    using MatrixType = Matrix;
    static constexpr MathError kTooLarge = MathError::overflow;

    [[nodiscard]] static auto element(const NumberField& field, const Rational& r) -> AlgebraicNumber { return field.from_rational(r); }
    [[nodiscard]] static auto resultant(const RationalPoly& p, const RationalPoly& q) -> Result<Rational> { return resultant_int64(p, q); }
    [[nodiscard]] static auto factors(const RationalPoly& p) { return factor_over_Q_int64(p); }
    [[nodiscard]] static auto minimal_polynomial(const Matrix& m) -> Result<RationalPoly> { return minimal_polynomial_int64(m); }
    // NumberField::create refuses a reducible polynomial.
    [[nodiscard]] static auto check_irreducible(const RationalPoly&) -> Result<void> { return {}; }
};

// a < b by cross multiplication in 128 bits, which cannot overflow. Only for a deterministic order.
[[nodiscard]] auto rational_less(const Rational& a, const Rational& b) -> bool {
    const __int128 lhs = static_cast<__int128>(a.numerator()) * static_cast<__int128>(b.denominator());
    const __int128 rhs = static_cast<__int128>(b.numerator()) * static_cast<__int128>(a.denominator());
    return lhs < rhs;
}

using Pieces = std::vector<std::vector<AlgebraicPoly>>;  // the factors of each polynomial

// A field on the way to the splitting field.
struct Tower {
    NumberField field;
    Pieces pieces;  // over this field
    int adjunctions = 0;
    bool split = false;
};

// The first field: Q[t]/(t), or Q[t]/(p) for the first p in the order that is not linear.
[[nodiscard]] auto first_field(std::span<const RationalPoly> polynomials, const std::vector<std::size_t>& order, std::int64_t max_degree) -> Result<NumberField> {
    const auto nonlinear = std::ranges::find_if(order, [&](std::size_t i) { return polynomials[i].degree() >= 2; });
    if (nonlinear == order.end()) {
        return NumberField::create(RationalPoly::monomial(Rational::from_int(1), 1));
    }
    return NumberField::create(polynomials[*nonlinear]).and_then([&](NumberField field) {
        return field.degree() > max_degree ? make_error<NumberField>(MathError::not_implemented) : Result<NumberField>{std::move(field)};
    });
}

// Factors all polynomials over the field, and adjoins a root of the first factor that is not linear, if there is one.
[[nodiscard]] auto grow(std::span<const RationalPoly> polynomials, const std::vector<std::size_t>& order, std::int64_t max_degree, Tower t) -> Result<Tower> {
    // Each adjunction at least doubles the degree, an int64: there are at most 63.
    constexpr int kMaxAdjunctions = 63;
    if (t.adjunctions > kMaxAdjunctions) {
        return make_error<Tower>(MathError::not_implemented);
    }
    const auto adjoined = [&](const AlgebraicPoly& piece) -> Result<Tower> {
        const auto degree = field_tower::degree_product(t.field.degree(), piece.degree());
        if (!degree || *degree > max_degree) {
            return make_error<Tower>(MathError::not_implemented);
        }
        return field_tower::adjoin<Tier>(t.field, piece).transform([&](field_tower::Extension<Tier> larger) {
            return Tower{.field = std::move(larger.field), .pieces = std::move(t.pieces), .adjunctions = t.adjunctions + 1};
        });
    };
    return try_for_each(order, [&](std::size_t i) {
        return field_tower::factor<Tier>(t.field, AlgebraicPoly::embed(t.field, polynomials[i])).transform(assign_to(t.pieces[i]));
    }).and_then([&]() -> Result<Tower> {
        for (const std::size_t i : order) {
            const auto next = std::ranges::find_if(t.pieces[i], [](const AlgebraicPoly& p) { return p.degree() >= 2; });
            if (next != t.pieces[i].end()) {
                return adjoined(*next);
            }
        }
        t.split = true;
        return std::move(t);
    });
}

}  // namespace

auto factor_over_field_int64(const NumberField& l, const AlgebraicPoly& f)
    -> Result<std::vector<AlgebraicPoly>> {
    return f.field().is_same(l) && !f.is_zero() ? field_tower::factor<Tier>(l, f) : make_error<std::vector<AlgebraicPoly>>(MathError::domain_error);
}

auto roots_in_field_int64(const NumberField& l, const AlgebraicPoly& f)
    -> Result<std::vector<AlgebraicNumber>> {
    return factor_over_field_int64(l, f).and_then([](const std::vector<AlgebraicPoly>& factors) { return field_tower::linear_roots<Tier>(factors); });
}

auto adjoin_root_int64(const NumberField& l, const AlgebraicPoly& g) -> Result<AdjoinedRoot> {
    if (!g.field().is_same(l) || g.degree() < 2) {
        return make_error<AdjoinedRoot>(MathError::domain_error);
    }
    return field_tower::adjoin<Tier>(l, g).transform([](field_tower::Extension<Tier> x) {
        return AdjoinedRoot{.field = std::move(x.field), .old_generator = std::move(x.old_generator), .root = std::move(x.root)};
    });
}

auto splitting_field_int64(std::span<const RationalPoly> irreducibles, std::int64_t max_degree)
    -> Result<SplittingField> {
    if (std::ranges::any_of(irreducibles, [](const RationalPoly& p) { return p.degree() < 1; })) {
        return make_error<SplittingField>(MathError::domain_error);
    }
    const std::vector<std::size_t> order = field_tower::ordered(irreducibles, rational_less);
    return first_field(irreducibles, order, max_degree)
        .and_then([&](NumberField field) {
            return try_while(Tower{.field = std::move(field), .pieces = Pieces(irreducibles.size())}, [](const Tower& t) { return !t.split; },
                             [&](Tower t) { return grow(irreducibles, order, max_degree, std::move(t)); });
        })
        .and_then([&](const Tower& t) {
            // The factors are monic and linear.
            return try_transform(t.pieces, [](const std::vector<AlgebraicPoly>& factors) {
                return try_transform(factors, [](const AlgebraicPoly& p) { return p.coefficient(0).negate(); });
            })
                .and_then([&](std::vector<std::vector<AlgebraicNumber>> roots) { return field_tower::with_all_roots(irreducibles, std::move(roots)); })
                .transform([&](auto roots) { return SplittingField{.field = t.field, .roots = std::move(roots)}; });
        });
}

}  // namespace nimblecas
