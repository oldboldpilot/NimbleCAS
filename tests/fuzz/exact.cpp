// Fuzz domains for the exact and symbolic types -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact;

import std;
import nimblecas.fuzz;

namespace nimblecas::fuzz {
auto coefficients() -> Domain<std::int64_t> {
    using Limits = std::numeric_limits<std::int64_t>;
    return mixed(integers(-12, 12),
                 one_of(std::vector<std::int64_t>{Limits::min(), Limits::min() + 1, Limits::max(),
                                                  3037000500, -3037000500}),
                 0.04);
}

}  // namespace nimblecas::fuzz
