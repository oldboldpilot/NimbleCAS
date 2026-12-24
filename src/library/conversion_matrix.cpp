// Implementation of nimblecas.library.matrix.
// @author Olumuyiwa Oluwasanmi

module nimblecas.library.matrix;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.library;
import nimblecas.library.ratpoly;

namespace nimblecas {

auto Conversion<Matrix>::from(const Value& v) -> std::optional<Matrix> {
    const auto rows = Conversion<std::vector<std::vector<Rational>>>::from(v);
    return rows ? Matrix::from_rows(*rows).transform([](auto m) { return std::optional{std::move(m)}; }).value_or(std::nullopt) : std::nullopt;
}
auto Conversion<Matrix>::to(const Matrix& x) -> Value {
    const auto row = [&](std::size_t i) {
        return std::views::iota(std::size_t{0}, x.cols()) | std::views::transform([&, i](std::size_t j) { return x.at(i, j); }) | std::ranges::to<std::vector>();
    };
    return Conversion<std::vector<std::vector<Rational>>>::to(std::views::iota(std::size_t{0}, x.rows()) | std::views::transform(row) | std::ranges::to<std::vector>());
}

}  // namespace nimblecas
