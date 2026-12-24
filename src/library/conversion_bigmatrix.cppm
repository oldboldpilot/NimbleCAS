// Matrices of exact numbers as values of nimblecas.library: the list of the rows.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.bigmatrix;

import std;
import nimblecas.bigmatrix;
import nimblecas.library;

export namespace nimblecas {

template <>
struct Conversion<BigMatrix> {
    static constexpr std::string_view name = "a list of rows of exact numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<BigMatrix>;
    [[nodiscard]] static auto to(const BigMatrix& x) -> Value;
};

}  // namespace nimblecas
