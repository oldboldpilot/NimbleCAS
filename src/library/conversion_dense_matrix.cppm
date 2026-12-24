// Matrices of doubles and of complex doubles as values of nimblecas.library: the list of the rows.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.dense_matrix;

import std;
import nimblecas.dense_matrix;
import nimblecas.library;

export namespace nimblecas {

template <>
struct Conversion<RealMatrix> {
    static constexpr std::string_view name = "a list of rows of real numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<RealMatrix>;
    [[nodiscard]] static auto to(const RealMatrix& x) -> Value;
};
template <>
struct Conversion<DenseMatrix> {
    static constexpr std::string_view name = "a list of rows of complex numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<DenseMatrix>;
    [[nodiscard]] static auto to(const DenseMatrix& x) -> Value;
};

}  // namespace nimblecas
