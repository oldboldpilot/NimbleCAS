// Implementation of nimblecas.library.dense_matrix.
// @author Olumuyiwa Oluwasanmi

module nimblecas.library.dense_matrix;

import std;
import nimblecas.dense_matrix;
import nimblecas.library;

namespace nimblecas {

namespace {

template <class T>
using Rows = std::vector<std::vector<T>>;

template <class T>
auto matrix_from(const Value& v) -> std::optional<RowMatrix<T>> {
    return Conversion<Rows<T>>::from(v).and_then([](const Rows<T>& rows) {
        return RowMatrix<T>::from_rows(rows).transform([](RowMatrix<T> m) { return std::optional{std::move(m)}; }).value_or(std::nullopt);
    });
}
template <class T>
auto matrix_to(const RowMatrix<T>& x) -> Value {
    Rows<T> rows;
    for (std::size_t i = 0; i < x.rows(); ++i) {
        rows.push_back(x.row(i) | std::ranges::to<std::vector>());
    }
    return Conversion<Rows<T>>::to(rows);
}

}  // namespace

auto Conversion<RealMatrix>::from(const Value& v) -> std::optional<RealMatrix> { return matrix_from<double>(v); }
auto Conversion<RealMatrix>::to(const RealMatrix& x) -> Value { return matrix_to(x); }
auto Conversion<DenseMatrix>::from(const Value& v) -> std::optional<DenseMatrix> { return matrix_from<std::complex<double>>(v); }
auto Conversion<DenseMatrix>::to(const DenseMatrix& x) -> Value { return matrix_to(x); }

}  // namespace nimblecas
