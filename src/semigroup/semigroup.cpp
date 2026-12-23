// A decision of nimblecas.semigroup in exact numbers of any size.
// @author Olumuyiwa Oluwasanmi

module nimblecas.semigroup;

import std;
import nimblecas.core;
import nimblecas.matrix;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.bigeigen;

namespace nimblecas {

auto is_psd_symmetric(const Matrix& m) -> Result<bool> {
    return BigMatrix::from_matrix(m)
        .and_then([](const BigMatrix& big) { return characteristic_polynomial(big); })
        .transform([](const std::vector<BigRational>& coefficients) {
            // From the leading coefficient down the signs alternate, zeros aside.
            int wanted = -1;
            return std::ranges::all_of(coefficients | std::views::reverse, [&wanted](const BigRational& c) {
                wanted = -wanted;
                return c.sign() * wanted >= 0;
            });
        });
}

}  // namespace nimblecas
