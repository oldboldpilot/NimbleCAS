// Factorization over Q on int64 rationals -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.factor;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;
import nimblecas.bigfactor;

namespace nimblecas {

auto factor_over_Q(const RationalPoly& p)
    -> Result<std::vector<std::pair<RationalPoly, std::int64_t>>> {
    using Out = std::vector<std::pair<RationalPoly, std::int64_t>>;
    auto wide = factor_over_Q(BigRationalPoly::from_ratpoly(p));
    if (!wide) {
        return make_error<Out>(wide.error());
    }
    Out out;
    for (const auto& [g, m] : *wide) {
        auto narrow = g.to_ratpoly();
        if (!narrow) {
            return make_error<Out>(narrow.error());
        }
        out.emplace_back(*std::move(narrow), m);
    }
    return out;
}

}  // namespace nimblecas
