// A metric over a chart, and the arrays of its components. nimblecas.tensor exports it again.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.tensor.metric;

import std;
import nimblecas.symbolic;

export namespace nimblecas {

using ExprVector = std::vector<Expr>;
using ExprMatrix = std::vector<std::vector<Expr>>;
using ExprRank3 = std::vector<ExprMatrix>;              // [i][j][k]
using ExprRank4 = std::vector<ExprRank3>;               // [i][j][k][l]

// A rank-2 covariant metric tensor g_{ij} over a named coordinate chart. The components are
// exact symbolic expressions; the tensor is assumed symmetric (g_{ij} = g_{ji}).
struct Metric {
    std::vector<std::string> coords;  // coordinate names x^0, x^1, ...
    ExprMatrix g;                     // g_{ij}, coords.size() x coords.size()

    [[nodiscard]] auto dim() const noexcept -> std::size_t { return coords.size(); }
};

}  // namespace nimblecas
