// Factorization over Q on int64 rationals -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.factor;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.bigfactor;

namespace nimblecas {

auto factor_over_Q_int64(const RationalPoly& p)
    -> Result<std::vector<std::pair<RationalPoly, std::int64_t>>> {
    return factor_over_Q(to_bigratpoly(p)).and_then([](const std::vector<std::pair<BigRationalPoly, std::int64_t>>& wide) {
        return try_transform(wide, [](const std::pair<BigRationalPoly, std::int64_t>& one) {
            return to_ratpoly(one.first).transform([&](RationalPoly g) { return std::pair{std::move(g), one.second}; });
        });
    });
}

}  // namespace nimblecas
