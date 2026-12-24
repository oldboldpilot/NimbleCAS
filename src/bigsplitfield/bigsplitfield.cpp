// The implementation of nimblecas.bigsplitfield.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigsplitfield;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.bigalgnum;
import nimblecas.bigalgpoly;
import nimblecas.bigfactor;
import nimblecas.bigresultant;
import nimblecas.bigfrobenius;
import nimblecas.field_tower;

namespace nimblecas {
namespace {

// The types of nimblecas.field_tower for numbers of any size.
struct Tier {
    using Number = BigRational;
    using Polynomial = BigRationalPoly;
    using Field = BigNumberField;
    using Element = BigAlgebraicNumber;
    using FieldPolynomial = BigAlgebraicPoly;
    using MatrixType = BigMatrix;
    static constexpr MathError kTooLarge = MathError::not_implemented;  // nothing overflows here

    [[nodiscard]] static auto element(const BigNumberField& field, const BigRational& r) -> BigAlgebraicNumber { return field.from_bigrational(r); }
    [[nodiscard]] static auto resultant(const BigRationalPoly& p, const BigRationalPoly& q) -> Result<BigRational> { return nimblecas::resultant(p, q); }
    [[nodiscard]] static auto factors(const BigRationalPoly& p) { return factor_over_Q(p); }
    [[nodiscard]] static auto minimal_polynomial(const BigMatrix& m) -> Result<BigRationalPoly> { return nimblecas::minimal_polynomial(m); }
    // BigNumberField::create does not prove this. A minimal polynomial of the full degree generates all of L[y]/(g), so
    // a reducible one shows that this ring is no field: g is reducible, and no other element can do better.
    [[nodiscard]] static auto check_irreducible(const BigRationalPoly& p) -> Result<void> {
        return factor_over_Q(p).and_then([&](const auto& parts) {
            const bool irreducible = parts.size() == 1 && parts.front().second == 1 && parts.front().first.degree() == p.degree();
            return irreducible ? Result<void>{} : make_error<void>(MathError::not_implemented);
        });
    }
};

// Bits of the nonzero coefficients of p, to within a few per coefficient.
[[nodiscard]] auto coefficient_bits(const BigRationalPoly& p) -> std::size_t {
    const auto bits = [](const BigInt& v) {
        const std::string digits = v.abs().to_string();
        return (digits.size() - 1) * 10 / 3 + 1;
    };
    std::size_t total = 0;
    for (const BigRational& c : p.coefficients()) {
        if (!c.is_zero()) {
            total += bits(c.numerator()) + bits(c.denominator()) - 1;
        }
    }
    return total;
}

[[nodiscard]] auto within_budget(const BigNumberField& l, const BigAlgebraicPoly& g) -> bool {
    if (l.degree() > kMaxNormDegree / std::max<std::int64_t>(g.degree(), 1)) {
        return false;
    }
    std::size_t total = coefficient_bits(l.modulus());
    for (const BigAlgebraicNumber& c : g.coefficients()) {
        total += coefficient_bits(c.value());
    }
    const auto n = static_cast<std::size_t>(l.degree() * g.degree());
    return total <= kMaxFieldWork / std::max<std::size_t>(n * n, 1);
}

}  // namespace

auto factor_over_field(const BigNumberField& l, const BigAlgebraicPoly& f)
    -> Result<std::vector<BigAlgebraicPoly>> {
    using Factors = std::vector<BigAlgebraicPoly>;
    if (!f.field().is_same(l) || f.is_zero()) {
        return make_error<Factors>(MathError::domain_error);
    }
    return f.degree() <= 1 || within_budget(l, f) ? field_tower::factor<Tier>(l, f) : make_error<Factors>(MathError::not_implemented);
}

auto roots_in_field(const BigNumberField& l, const BigAlgebraicPoly& f)
    -> Result<std::vector<BigAlgebraicNumber>> {
    return factor_over_field(l, f).and_then([](const std::vector<BigAlgebraicPoly>& factors) { return field_tower::linear_roots<Tier>(factors); });
}

auto adjoin_root(const BigNumberField& l, const BigAlgebraicPoly& g) -> Result<BigAdjoinedRoot> {
    if (!g.field().is_same(l) || g.degree() < 2) {
        return make_error<BigAdjoinedRoot>(MathError::domain_error);
    }
    if (!within_budget(l, g)) {
        return make_error<BigAdjoinedRoot>(MathError::not_implemented);
    }
    return field_tower::adjoin<Tier>(l, g).transform([](field_tower::Extension<Tier> x) {
        return BigAdjoinedRoot{.field = std::move(x.field), .old_generator = std::move(x.old_generator), .root = std::move(x.root)};
    });
}

namespace {

// The constant 1: a polynomial of which all roots are found.
[[nodiscard]] auto poly_one(const BigNumberField& field) -> BigAlgebraicPoly {
    return BigAlgebraicPoly::embed(field, BigRationalPoly::constant(BigRational::from_int(1)));
}

// p / (x - root); domain_error when a remainder is left.
[[nodiscard]] auto divide_out_root(const BigAlgebraicPoly& p, const BigAlgebraicNumber& root) -> Result<BigAlgebraicPoly> {
    return root.negate()
        .and_then([&](const BigAlgebraicNumber& c) { return field_tower::linear<Tier>(p.field(), c); })
        .and_then([&](const BigAlgebraicPoly& factor) { return p.divide(factor); })
        .and_then([](auto division) {
            return division.remainder.is_zero() ? Result<BigAlgebraicPoly>{std::move(division.quotient)} : make_error<BigAlgebraicPoly>(MathError::domain_error);
        });
}

// A field on the way to the splitting field. Only what is left of each polynomial after the division by its known
// roots is ever factored: over the field of degree 6 that splits x^3 - 2, the norm of x^3 - 2 would have the degree 18,
// far beyond what can be factored, and that of the rest has at most 6.
struct Tower {
    BigNumberField field;
    std::vector<BigAlgebraicPoly> rest;
    std::vector<std::vector<BigAlgebraicNumber>> roots;
    bool split = false;
};
// A factor that is not linear, and the place of the polynomial it belongs to.
struct Target {
    std::size_t of = 0;
    BigAlgebraicPoly piece;
};

// Takes the linear factors out of what is left of the polynomials. The first other factor is the target.
[[nodiscard]] auto sweep(const std::vector<std::size_t>& order, Tower& t) -> Result<std::optional<Target>> {
    std::optional<Target> target;
    const auto take = [&](std::size_t i, const BigAlgebraicPoly& piece) -> Result<void> {
        if (piece.degree() == 1) {
            return field_tower::root_of_linear<Tier>(piece).transform([&](BigAlgebraicNumber root) { t.roots[i].push_back(std::move(root)); });
        }
        if (!target) {
            target = Target{i, piece};
        }
        return t.rest[i].multiply(piece).transform(assign_to(t.rest[i]));
    };
    return try_for_each(order, [&](std::size_t i) -> Result<void> {
        if (t.rest[i].degree() < 1) {
            return {};
        }
        const BigAlgebraicPoly before = std::exchange(t.rest[i], poly_one(t.field));
        if (before.degree() == 1) {
            return take(i, before);
        }
        return factor_over_field(t.field, before).and_then([&](const std::vector<BigAlgebraicPoly>& factors) {
            return try_for_each(factors, [&](const BigAlgebraicPoly& piece) { return take(i, piece); });
        });
    }).transform([&] { return std::move(target); });
}

// The tower over the larger field x, which has a root of the target.
[[nodiscard]] auto moved(const Tower& t, const Target& target, const BigAdjoinedRoot& x) -> Result<Tower> {
    Tower out{.field = x.field, .rest = {}, .roots = {}};
    const auto rest_there = [&](const BigAlgebraicPoly& p) {
        return p.degree() >= 1 ? field_tower::mapped<Tier>(p, x.field, x.old_generator) : Result<BigAlgebraicPoly>{poly_one(x.field)};
    };
    const auto roots_there = [&](const std::vector<BigAlgebraicNumber>& roots) {
        return try_transform(roots, [&](const BigAlgebraicNumber& r) { return field_tower::mapped<Tier>(r, x.field, x.old_generator); });
    };
    return try_transform(t.rest, rest_there)
        .transform(assign_to(out.rest))
        .and_then([&] { return try_transform(t.roots, roots_there); })
        .transform(assign_to(out.roots))
        .and_then([&] { return divide_out_root(out.rest[target.of], x.root); })
        .transform([&](BigAlgebraicPoly left) {
            out.rest[target.of] = std::move(left);
            out.roots[target.of].push_back(x.root);
            return std::move(out);
        });
}

[[nodiscard]] auto grow(const std::vector<std::size_t>& order, std::int64_t max_degree, Tower t) -> Result<Tower> {
    return sweep(order, t).and_then([&](const std::optional<Target>& target) -> Result<Tower> {
        if (!target) {
            t.split = true;
            return std::move(t);
        }
        const auto degree = field_tower::degree_product(t.field.degree(), target->piece.degree());
        if (!degree || *degree > max_degree) {
            return make_error<Tower>(MathError::not_implemented);
        }
        return adjoin_root(t.field, target->piece).and_then([&](const BigAdjoinedRoot& x) { return moved(t, *target, x); });
    });
}

}  // namespace

auto splitting_field(std::span<const BigRationalPoly> irreducibles, std::int64_t max_degree)
    -> Result<BigSplittingField> {
    if (std::ranges::any_of(irreducibles, [](const BigRationalPoly& p) { return p.degree() < 1; })) {
        return make_error<BigSplittingField>(MathError::domain_error);
    }
    if (max_degree < 1) {
        return make_error<BigSplittingField>(MathError::not_implemented);
    }
    const std::vector<std::size_t> order = field_tower::ordered(irreducibles, std::less{});
    // From Q[t]/(t) one root after the other. Each at least doubles the degree, up to max_degree, so this ends.
    return BigNumberField::create(BigRationalPoly::monomial(BigRational::from_int(1), 1))
        .and_then([&](const BigNumberField& field) {
            Tower start{.field = field, .rest = {}, .roots = std::vector<std::vector<BigAlgebraicNumber>>(irreducibles.size())};
            std::ranges::transform(irreducibles, std::back_inserter(start.rest), [&](const BigRationalPoly& p) { return BigAlgebraicPoly::embed(field, p); });
            return try_while(std::move(start), [](const Tower& t) { return !t.split; }, [&](Tower t) { return grow(order, max_degree, std::move(t)); });
        })
        .and_then([&](Tower t) {
            return field_tower::with_all_roots(irreducibles, std::move(t.roots)).transform([&](auto roots) { return BigSplittingField{.field = t.field, .roots = std::move(roots)}; });
        });
}

}  // namespace nimblecas
