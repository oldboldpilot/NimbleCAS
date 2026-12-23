// Rough paths: the truncated tensor algebra, signatures and log-signatures of piecewise linear paths, exact over Q,
// and rough differential equations by the log-ODE method.
// @author Olumuyiwa Oluwasanmi
//
// The letters 0 .. d - 1 are the coordinates of the path X. The signature has, for the word i_1 .. i_n, the
// iterated integral of dX_(i_1)(t_1) .. dX_(i_n)(t_n) over 0 < t_1 < .. < t_n < T. Everything is
// truncated: an element of depth N knows the words of length 0 .. N.
//
// Limits (not_implemented): dimension 16, depth 12, and 100000 words of the largest length, d^N.

export module nimblecas.rough_paths;

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.symbolic;

export namespace nimblecas {

using LetterWord = std::vector<std::size_t>;
using WordSum = std::map<LetterWord, BigRational>;  // without zero coefficients

// An element of the truncated tensor algebra over Q^d, with concatenation as the product.
class TensorSeries {
public:
    // domain_error for a dimension 0, a letter that is not below it, or a word longer than the depth.
    [[nodiscard]] static auto make(std::size_t dimension, std::size_t depth, const WordSum& terms) -> Result<TensorSeries>;
    [[nodiscard]] static auto unit(std::size_t dimension, std::size_t depth) -> Result<TensorSeries>;

    [[nodiscard]] auto dimension() const noexcept -> std::size_t { return dimension_; }
    [[nodiscard]] auto depth() const noexcept -> std::size_t { return depth_; }
    [[nodiscard]] auto terms() const noexcept -> const WordSum& { return terms_; }
    // 0 for a word that is not there, also for one beyond the depth, about which nothing is known.
    [[nodiscard]] auto coefficient(const LetterWord& word) const -> BigRational;

    // domain_error when the dimensions or depths differ.
    [[nodiscard]] auto add(const TensorSeries& other) const -> Result<TensorSeries>;
    [[nodiscard]] auto subtract(const TensorSeries& other) const -> Result<TensorSeries>;
    [[nodiscard]] auto multiply(const TensorSeries& other) const -> Result<TensorSeries>;
    [[nodiscard]] auto scale(const BigRational& factor) const -> TensorSeries;
    // domain_error unless the coefficient of the empty word is 0 for the exponential, 1 for the logarithm, and not 0 for
    // the inverse.
    [[nodiscard]] auto exponential() const -> Result<TensorSeries>;
    [[nodiscard]] auto logarithm() const -> Result<TensorSeries>;
    [[nodiscard]] auto inverse() const -> Result<TensorSeries>;

    [[nodiscard]] auto operator==(const TensorSeries&) const -> bool = default;

private:
    TensorSeries(std::size_t dimension, std::size_t depth, WordSum terms)
        : dimension_(dimension), depth_(depth), terms_(std::move(terms)) {}
    std::size_t dimension_;
    std::size_t depth_;
    WordSum terms_;
};

// --- Signatures --------------------------------------------------------------------------------

// The signature of the path that joins the points by straight lines: the product of the exponentials of the
// increments (Chen). domain_error for no point, an empty point, or points of different sizes.
[[nodiscard]] auto path_signature(std::span<const std::vector<BigRational>> points, std::size_t depth) -> Result<TensorSeries>;
// E of the signature of Brownian motion on [0, t], with integrals of Stratonovich: exp(t / 2 sum of e_i e_i). t >= 0.
[[nodiscard]] auto expected_brownian_signature(std::size_t dimension, std::size_t depth, const BigRational& t) -> Result<TensorSeries>;

// The sum over the shuffles of two words, with multiplicity. For the signature S of any path, S(u) S(v) = S(u shuffled
// with v). not_implemented when the two have more than 16 letters.
[[nodiscard]] auto shuffle_product(const LetterWord& u, const LetterWord& v) -> Result<WordSum>;
// Whether all these identities hold up to the depth, so that the logarithm is a Lie element.
[[nodiscard]] auto is_group_like(const TensorSeries& s) -> bool;

// --- The free Lie algebra ----------------------------------------------------------------------

// The words of Lyndon of length 1 .. depth, in lexicographic order. They number the basis of the free Lie algebra.
[[nodiscard]] auto lyndon_basis(std::size_t dimension, std::size_t depth) -> Result<std::vector<LetterWord>>;
// The basis element: the letter, or [b(u), b(v)] where v is the longest proper suffix that is a word of Lyndon.
// domain_error for another word.
[[nodiscard]] auto lyndon_bracket(std::size_t dimension, std::size_t depth, const LetterWord& word) -> Result<TensorSeries>;
// The coordinates of a Lie element in this basis, and the element with these coordinates. domain_error for an element
// that is not a Lie series, or a word that is not of Lyndon.
[[nodiscard]] auto lyndon_coordinates(const TensorSeries& element) -> Result<WordSum>;
[[nodiscard]] auto from_lyndon_coordinates(std::size_t dimension, std::size_t depth, const WordSum& coordinates) -> Result<TensorSeries>;
// The coordinates of the logarithm of the signature.
[[nodiscard]] auto log_signature(std::span<const std::vector<BigRational>> points, std::size_t depth) -> Result<WordSum>;

// --- Rough differential equations --------------------------------------------------------------

// The linear equation dY = sum of A_i Y dX_i: the matrix that takes Y_0 to Y_T, sum over words of S(i_1 .. i_n)
// A_(i_n) .. A_(i_1), exact up to the words that are left out. domain_error unless there is one square matrix for
// each letter, all of one size.
[[nodiscard]] auto linear_rde_flow(std::span<const BigMatrix> matrices, const TensorSeries& signature) -> Result<BigMatrix>;

// The equation dY = sum of V_i(Y) dX_i with one vector field for each letter, by its components in the variables.
struct RoughEquation {
    std::vector<std::string> variables;
    std::vector<std::vector<Expr>> fields;
};
// The vector field sum of c_w V_w, where V_w is the bracket of the fields that belongs to the word of Lyndon w, and
// [V, W] = (dW) V - (dV) W. The flow of this field for the time 1 is the step of the log-ODE method.
[[nodiscard]] auto log_ode_field(const RoughEquation& equation, const WordSum& log_signature) -> Result<std::vector<Expr>>;

struct RoughSolution {
    std::vector<double> value;       // Y at the end of the path
    std::vector<double> difference;  // what the last level of the log-signature contributed, in size: an estimate
                                     // of the error, not a bound
};
// Y at the end of the path through the points, by one step of the method for every `window` segments. depth 2 .. 12.
// The flow of each field is integrated with the relative tolerance 1e-11. Errors of the fields, as a value outside their domain,
// are passed on. domain_error for sizes that do not fit, a window 0, or an expression with another symbol.
struct LogOdeOptions {
    std::size_t depth = 3;
    std::size_t window = 1;
};
[[nodiscard]] auto solve_rough_equation(const RoughEquation& equation, std::span<const double> start,
                                        std::span<const std::vector<BigRational>> points, const LogOdeOptions& options)
    -> Result<RoughSolution>;

}  // namespace nimblecas
