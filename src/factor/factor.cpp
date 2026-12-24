// Factorization over Q on int64 rationals -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.factor;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;
import nimblecas.bigfactor;

namespace nimblecas {

auto factor_over_Q_int64(const RationalPoly& p)
    -> Result<std::vector<std::pair<RationalPoly, std::int64_t>>> {
    return factor_over_Q(BigRationalPoly::from_ratpoly(p)).and_then([](const std::vector<std::pair<BigRationalPoly, std::int64_t>>& wide) {
        return try_transform(wide, [](const std::pair<BigRationalPoly, std::int64_t>& one) {
            return one.first.to_ratpoly().transform([&](RationalPoly g) { return std::pair{std::move(g), one.second}; });
        });
    });
}

}  // namespace nimblecas
