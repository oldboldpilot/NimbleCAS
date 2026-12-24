// Implementation of nimblecas.expression_ratio.
// @author Olumuyiwa Oluwasanmi

module nimblecas.expression_ratio;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.ratpoly;

namespace nimblecas {
namespace {

using Quotient = PolynomialQuotient;
using Fraction = std::pair<std::int64_t, std::int64_t>;

// The items without the first that is x, when the others are free of x.
[[nodiscard]] auto others(const std::vector<Expr>& items, const Expr& x) -> std::optional<std::vector<Expr>> {
    std::vector<Expr> rest;
    rest.reserve(items.size());
    bool found = false;
    for (const Expr& item : items) {
        if (!found && item.is_equivalent_to(x)) {
            found = true;
        } else if (free_of(item, x)) {
            rest.push_back(item);
        } else {
            return std::nullopt;
        }
    }
    return found ? std::optional{std::move(rest)} : std::nullopt;
}

// The only item, or what `join` makes of several, or `none`.
template <typename F>
[[nodiscard]] auto joined(std::vector<Expr> items, std::int64_t none, F join) -> Expr {
    return items.empty() ? Expr::integer(none) : items.size() == 1 ? items.front() : join(std::move(items));
}

[[nodiscard]] auto one() -> RationalPoly { return RationalPoly::constant(Rational::from_int(1)); }

[[nodiscard]] auto bounded(Quotient q) -> Result<Quotient> {
    return std::max(q.num.degree(), q.den.degree()) > kMaxQuotientDegree ? make_error<Quotient>(MathError::not_implemented) : Result<Quotient>{std::move(q)};
}

[[nodiscard]] auto quotient(Result<RationalPoly> num, Result<RationalPoly> den) -> Result<Quotient> {
    return zip_results(std::move(num), std::move(den)).transform(unpacked([](RationalPoly n, RationalPoly d) { return Quotient{.num = std::move(n), .den = std::move(d)}; }));
}

[[nodiscard]] auto sum(const Quotient& a, const Quotient& b) -> Result<Quotient> {
    auto num = a.num.multiply(b.den).and_then([&](const RationalPoly& left) {
        return b.num.multiply(a.den).and_then([&](const RationalPoly& right) { return left.add(right); });
    });
    return quotient(std::move(num), a.den.multiply(b.den)).and_then(bounded);
}

[[nodiscard]] auto product(const Quotient& a, const Quotient& b) -> Result<Quotient> {
    return quotient(a.num.multiply(b.num), a.den.multiply(b.den)).and_then(bounded);
}

[[nodiscard]] auto repeated(const RationalPoly& p, std::int64_t times) -> Result<RationalPoly> {
    return try_fold(std::views::iota(std::int64_t{0}, times), one(), [&](const RationalPoly& power, std::int64_t) { return power.multiply(p); });
}

[[nodiscard]] auto power(const Quotient& base, std::int64_t k) -> Result<Quotient> {
    const std::int64_t most = kMaxQuotientDegree / std::max({base.num.degree(), base.den.degree(), std::int64_t{1}});
    if (k > most || k < -most) {
        return make_error<Quotient>(MathError::not_implemented);
    }
    if (k >= 0) {
        return quotient(repeated(base.num, k), repeated(base.den, k));
    }
    return base.num.is_zero() ? make_error<Quotient>(MathError::division_by_zero) : quotient(repeated(base.den, -k), repeated(base.num, -k));
}

}  // namespace

auto rational_value(const Expr& e) -> Result<Rational> {
    if (const auto constant = as<ConstantNode>(e.node().value)) {
        if (const auto whole = as<std::int64_t>((*constant)->value)) {
            return Rational::from_int(**whole);
        }
        if (const auto fraction = as<Fraction>((*constant)->value)) {
            return Rational::make((*fraction)->first, (*fraction)->second);
        }
    }
    return make_error<Rational>(MathError::not_implemented);
}

auto whole_value(const Expr& e) -> std::optional<std::int64_t> {
    const auto r = rational_value(e);
    return r && r->is_integer() ? std::optional{r->numerator()} : std::nullopt;
}

auto rational_constant(const Rational& r) -> Result<Expr> {
    return r.is_integer() ? Result<Expr>{Expr::integer(r.numerator())} : Expr::rational(r.numerator(), r.denominator());
}

auto linear_factor(const Expr& e, const Expr& x) -> std::optional<Expr> {
    if (e.is_equivalent_to(x)) {
        return Expr::integer(1);
    }
    const auto factors = as<MulNode>(e.node().value);
    return (factors ? others((*factors)->factors, x) : std::nullopt).transform([](std::vector<Expr> rest) { return joined(std::move(rest), 1, Expr::product); });
}

auto shift_from(const Expr& e, const Expr& x) -> std::optional<Expr> {
    if (e.is_equivalent_to(x)) {
        return Expr::integer(0);
    }
    const auto terms = as<AddNode>(e.node().value);
    return (terms ? others((*terms)->terms, x) : std::nullopt).transform([](std::vector<Expr> rest) { return joined(std::move(rest), 0, Expr::sum); });
}

auto quotient_of(const Expr& e, std::string_view variable) -> Result<PolynomialQuotient> {
    const auto& node = e.node().value;
    const auto combined = [&](const std::vector<Expr>& items, Quotient start, auto combine) {
        return try_fold(items, std::move(start), [&](const Quotient& so_far, const Expr& item) {
            return quotient_of(item, variable).and_then([&](const Quotient& next) { return combine(so_far, next); });
        });
    };
    if (const auto symbol = as<SymbolNode>(node); symbol && (*symbol)->name == variable) {
        return Quotient{.num = RationalPoly::monomial(Rational::from_int(1), 1), .den = one()};
    }
    if (const auto terms = as<AddNode>(node)) {
        return combined((*terms)->terms, Quotient{.num = {}, .den = one()}, sum);
    }
    if (const auto factors = as<MulNode>(node)) {
        return combined((*factors)->factors, Quotient{.num = one(), .den = one()}, product);
    }
    if (const auto raised = as<PowerNode>(node)) {
        const auto k = whole_value((*raised)->exponent);
        return k ? quotient_of((*raised)->base, variable).and_then([&](const Quotient& base) { return power(base, *k); }) : make_error<Quotient>(MathError::not_implemented);
    }
    return rational_value(e).transform([](const Rational& r) { return Quotient{.num = RationalPoly::constant(r), .den = one()}; });
}

}  // namespace nimblecas
