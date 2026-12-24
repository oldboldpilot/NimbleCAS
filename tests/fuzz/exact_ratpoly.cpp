// Implementation of nimblecas.fuzz_exact.ratpoly.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact.ratpoly;

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.ratpoly;

namespace nimblecas::fuzz {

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
