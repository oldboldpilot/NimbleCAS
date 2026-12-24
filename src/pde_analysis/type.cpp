// Implementation of nimblecas.pde_analysis.type.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pde_analysis.type;

import std;
import nimblecas.core;
import nimblecas.bigmatrix.matrix;
import nimblecas.matrix;
import nimblecas.normal_forms;
import nimblecas.pde_analysis;
import nimblecas.ratpoly.rational;

namespace nimblecas {

auto classify_pde(const Pde& pde, std::span<const std::pair<std::string, Rational>> at) -> Result<SecondOrderType> {
    return principal_part_at(pde, at).and_then(Matrix::from_rows).and_then(to_bigmatrix).and_then(congruence_diagonalization).transform([](const CongruenceDiagonal& d) {
        SecondOrderType out{.positive = d.positive, .negative = d.negative, .zero = d.zero, .transform = d.transform};
        const std::size_t low = std::min(d.positive, d.negative);
        if (d.zero == 0) {
            out.type = low == 0 ? PdeType::elliptic : low == 1 ? PdeType::hyperbolic : PdeType::ultrahyperbolic;
        } else if (d.zero == 1 && low == 0 && d.positive + d.negative > 0) {
            out.type = PdeType::parabolic;
        }
        return out;
    });
}

}  // namespace nimblecas
