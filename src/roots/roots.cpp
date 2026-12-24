// Rational roots and Sturm real-root isolation -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.roots;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.bigfactor;
import nimblecas.roots.real_roots;

namespace nimblecas {
namespace {

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return to_ratpoly(BigRationalPoly::constant(v)).and_then([&](const auto& p) -> Result<Rational> { return p.coefficient(0); });
}

}  // namespace

auto evaluate(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    const std::span<const Rational> coeffs = p.coefficients();
    Result<Rational> acc = Rational{};
    for (const Rational& c : coeffs | std::views::reverse) {
        acc = acc->multiply(x).and_then([&](const Rational& s) { return s.add(c); });
        if (!acc) {
            break;
        }
    }
    if (acc || acc.error() != MathError::overflow) {
        return acc;
    }
    // An intermediate value overflowed; the result may still fit.
    if (p.degree() > 4096) {
        return make_error<Rational>(MathError::not_implemented);
    }
    return to_bigratpoly(p).evaluate(
        to_bigratpoly(RationalPoly::constant(x)).coefficient(0)).and_then([&](const auto& value) -> Result<Rational> { return narrow(value); });
}

auto rational_roots(const RationalPoly& p)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>> {
    using Roots = std::vector<std::pair<Rational, std::int64_t>>;
    if (p.is_zero()) {
        return make_error<Roots>(MathError::domain_error);  // every value is a root
    }
    if (p.degree() == 0) {
        return Roots{};  // nonzero constant: no roots
    }
    if (p.degree() > kMaxRootDegree) {
        return make_error<Roots>(MathError::not_implemented);
    }

    // The linear factors over Q are the rational roots. Modular factorization keeps its
    // numbers small, which a Sturm chain of high degree does not.
    return factor_over_Q(to_bigratpoly(p)).and_then([&](const auto& factors) -> Result<Roots> {
        std::vector<std::pair<BigRational, std::int64_t>> found;
        return try_for_each(factors, [&](const auto& entry) -> Result<void> {
            const auto& [factor, multiplicity] = entry;
            if (factor.degree() != 1) {
                return {};
            }
            return factor.coefficient(0).negate().divide(factor.coefficient(1)).transform([&](auto root) { found.emplace_back(std::move(root), multiplicity); });
        }).and_then([&]() -> Result<Roots> {
            std::ranges::sort(found, [](const auto& x, const auto& y) { return x.first < y.first; });
            Roots roots;
            return try_for_each(found, [&](const auto& entry) -> Result<void> {
                const auto& [value, multiplicity] = entry;
                return narrow(value).transform([&](const auto& r) { roots.emplace_back(r, multiplicity); });
            }).and_then([&]() -> Result<Roots> { return std::move(roots); });
        });
    });
}

}  // namespace nimblecas
