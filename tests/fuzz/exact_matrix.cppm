// Matrices of rationals for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.matrix;

import std;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.rational;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;

export namespace nimblecas::fuzz {

[[nodiscard]] auto matrices(std::size_t min_rows, std::size_t max_rows, std::size_t min_cols,
                            std::size_t max_cols, Domain<Rational> element) -> Domain<Matrix>;
[[nodiscard]] auto square_matrices(std::size_t max_size, Domain<Rational> element)
    -> Domain<Matrix>;

template <>
struct Arbitrary<Matrix> {
    // Half of the matrices are square: most functions of a matrix accept nothing else.
    static auto make() -> Domain<Matrix> {
        return mixed(square_matrices(4, rationals()), matrices(1, 4, 1, 4, rationals()), 0.5);
    }
};

}  // namespace nimblecas::fuzz
