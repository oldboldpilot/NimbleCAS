// Implementation of nimblecas.fuzz_exact.matrix.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact.matrix;

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;

namespace nimblecas::fuzz {

namespace {

[[nodiscard]] auto rows_of(const Matrix& m) -> std::vector<std::vector<Rational>> {
    std::vector<std::vector<Rational>> rows(m.rows());
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            rows[i].push_back(m.at(i, j));
        }
    }
    return rows;
}

}  // namespace

auto matrices(std::size_t min_rows, std::size_t max_rows, std::size_t min_cols,
              std::size_t max_cols, Domain<Rational> element) -> Domain<Matrix> {
    return {.draw =
                [=](Source& s) {
                    const std::size_t rows = min_rows + s.below(max_rows - min_rows + 1);
                    const std::size_t cols = min_cols + s.below(max_cols - min_cols + 1);
                    std::vector<std::vector<Rational>> data(rows);
                    for (auto& row : data) {
                        for (std::size_t j = 0; j < cols; ++j) {
                            row.push_back(element.draw(s));
                        }
                    }
                    // Repeated rows make the singular matrices that random ones never are.
                    if (rows > 1 && s.chance(0.25)) {
                        data.back() = data.front();
                    }
                    return Matrix::from_rows(std::move(data)).value_or(Matrix::identity(1));
                },
            .simpler =
                [=](const Matrix& m) {
                    std::vector<Matrix> out;
                    const auto rows = rows_of(m);
                    for (std::size_t i = 0; i < m.rows(); ++i) {
                        for (std::size_t j = 0; j < m.cols(); ++j) {
                            for (const Rational& e : element.simpler(m.at(i, j))) {
                                auto changed = rows;
                                changed[i][j] = e;
                                if (auto next = Matrix::from_rows(std::move(changed))) {
                                    out.push_back(*std::move(next));
                                }
                            }
                        }
                    }
                    return out;
                }};
}

auto square_matrices(std::size_t max_size, Domain<Rational> element) -> Domain<Matrix> {
    auto out = matrices(1, 1, 1, 1, element);
    out.draw = [=](Source& s) {
        const std::size_t n = 1 + s.below(max_size);
        return matrices(n, n, n, n, element).draw(s);
    };
    return out;
}

}  // namespace nimblecas::fuzz
