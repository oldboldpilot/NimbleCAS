// Matrices of rationals of 64 bits as values of nimblecas.library: the list of the rows.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.matrix;

import std;
import nimblecas.matrix;
import nimblecas.library;

export namespace nimblecas {

template <>
struct Conversion<Matrix> {
    static constexpr std::string_view name = "a list of rows of exact numbers within 64 bits";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Matrix>;
    [[nodiscard]] static auto to(const Matrix& x) -> Value;
};

}  // namespace nimblecas
