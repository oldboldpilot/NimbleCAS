// Stability tables with parameters.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.linear_systems.symbolic;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas::lti {

struct RouthTable {
    std::vector<std::vector<Expr>> rows;
    std::vector<Expr> first_column;  // all of one sign exactly when the polynomial is stable
};
// Coefficients in ascending powers; they may contain parameters. A pivot that simplifies to zero
// is undefined_value: use root_distribution for numbers. A pivot that is zero but does not
// simplify to it gives a table that cannot be evaluated there.
[[nodiscard]] auto routh_table(std::span<const Expr> coefficients) -> Result<RouthTable>;
// The table of (1 - w)^n p((1 + w) / (1 - w)): stable in the unit disc.
[[nodiscard]] auto jury_table(std::span<const Expr> coefficients) -> Result<RouthTable>;

}  // namespace nimblecas::lti
