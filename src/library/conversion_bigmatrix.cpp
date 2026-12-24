// Implementation of nimblecas.library.bigmatrix.
// @author Olumuyiwa Oluwasanmi

module nimblecas.library.bigmatrix;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.library;
import nimblecas.library.bigrational;

namespace nimblecas {

auto Conversion<BigMatrix>::from(const Value& v) -> std::optional<BigMatrix> {
    const auto rows = Conversion<std::vector<std::vector<BigRational>>>::from(v);
    return rows ? BigMatrix::from_rows(*rows).transform([](auto m) { return std::optional{std::move(m)}; }).value_or(std::nullopt) : std::nullopt;
}
auto Conversion<BigMatrix>::to(const BigMatrix& x) -> Value {
    const auto row = [&](std::size_t i) {
        return std::views::iota(std::size_t{0}, x.cols()) | std::views::transform([&, i](std::size_t j) { return x.at(i, j); }) | std::ranges::to<std::vector>();
    };
    return Conversion<std::vector<std::vector<BigRational>>>::to(std::views::iota(std::size_t{0}, x.rows()) | std::views::transform(row) | std::ranges::to<std::vector>());
}

}  // namespace nimblecas
