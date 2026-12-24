// Implementation of nimblecas.fuzz_exact.ratpoly.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact.ratpoly;

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.ratpoly;

namespace nimblecas::fuzz {

namespace {

[[nodiscard]] auto rational_or_zero(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value_or(Rational::from_int(0));
}

[[nodiscard]] auto rationals_from(Domain<std::int64_t> top, Domain<std::int64_t> bottom)
    -> Domain<Rational> {
    return {.draw =
                [=](Source& s) {
                    const std::int64_t n = top.draw(s);
                    return s.chance(0.5) ? Rational::from_int(n)
                                         : rational_or_zero(n, bottom.draw(s));
                },
            .simpler =
                [=](const Rational& r) {
                    std::vector<Rational> out;
                    if (!r.is_integer()) {
                        out.push_back(Rational::from_int(r.numerator() / r.denominator()));
                        out.push_back(Rational::from_int(r.numerator()));
                    }
                    for (const std::int64_t n : top.simpler(r.numerator())) {
                        out.push_back(rational_or_zero(n, r.denominator()));
                    }
                    return out;
                }};
}

}  // namespace

auto rationals() -> Domain<Rational> { return rationals_from(coefficients(), coefficients()); }

auto small_rationals(std::int64_t bound) -> Domain<Rational> {
    return rationals_from(integers(-bound, bound), integers(1, bound));
}

auto rational_polys(std::size_t max_degree, Domain<Rational> coefficient)
    -> Domain<RationalPoly> {
    const auto list = vectors_of(std::move(coefficient), 0, max_degree + 1);
    return {.draw = [=](Source& s) { return RationalPoly::from_coeffs(list.draw(s)); },
            .simpler =
                [=](const RationalPoly& p) {
                    std::vector<RationalPoly> out;
                    const auto c = p.coefficients();
                    for (auto& simpler : list.simpler({c.begin(), c.end()})) {
                        out.push_back(RationalPoly::from_coeffs(std::move(simpler)));
                    }
                    return out;
                }};
}

}  // namespace nimblecas::fuzz
