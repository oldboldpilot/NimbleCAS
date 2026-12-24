// The Baker-Campbell-Hausdorff series, exactly.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.matrix_functions.lie;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.matrix;

export namespace nimblecas {

// coefficient * [w1, [w2, ... [w(n-1), wn]]] where w is a word in the letters X and Y. A word of
// one letter stands for that letter.
struct LieTerm {
    std::string word;
    BigRational coefficient;

    [[nodiscard]] auto operator==(const LieTerm&) const -> bool = default;
};

// The largest degree of the two functions below.
inline constexpr std::size_t kMaxBchDegree = 10;

// The terms of degrees 1..max_degree of Z = log(e^X e^Y) in the free Lie algebra, by Dynkin's
// formula; the entry at index d - 1 holds degree d. The bracket words are not a basis: they are
// not reduced by the Jacobi identity.
[[nodiscard]] auto bch_series(std::size_t max_degree)
    -> Result<std::vector<std::vector<LieTerm>>>;
// The same terms evaluated on two square rational matrices of one size.
[[nodiscard]] auto bch_matrices(const Matrix& x, const Matrix& y, std::size_t max_degree)
    -> Result<std::vector<Matrix>>;

}  // namespace nimblecas
