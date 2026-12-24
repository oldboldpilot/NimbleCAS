// Implementation of nimblecas.matrix_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matrix_arguments;

import std;
import nimblecas.core;
import nimblecas.library;
import nimblecas.statbase;

namespace nimblecas {

auto Conversion<RealMatrix>::from(const Value& v) -> std::optional<RealMatrix> {
    const auto rows = Conversion<std::vector<std::vector<double>>>::from(v);
    const auto out = rows ? RealMatrix::from_rows(*rows) : make_error<RealMatrix>(MathError::domain_error);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<RealMatrix>::to(const RealMatrix& x) -> Value {
    std::vector<std::vector<double>> rows;
    for (std::size_t i = 0; i < x.rows(); ++i) {
        rows.emplace_back(std::from_range, x.row(i));
    }
    return Conversion<std::vector<std::vector<double>>>::to(rows);
}

}  // namespace nimblecas
