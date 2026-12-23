// Jacobians with few nonzero elements by differences in groups of columns, and Newton's method with them.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.sparse_newton;

import std;
import nimblecas.core;
import nimblecas.stationary;

export namespace nimblecas {

// fx = f(x), from n numbers to n numbers or, for a Jacobian alone, to m.
using SparseField = std::function<Result<void>(std::span<const double> x, std::span<double> fx)>;

// For each row the columns that can be nonzero, ascending.
using SparsityPattern = std::vector<std::vector<std::size_t>>;
// |i - j| at most `below` under the diagonal and at most `above` over it.
[[nodiscard]] auto banded_pattern(std::size_t n, std::size_t below, std::size_t above) -> Result<SparsityPattern>;
// By n evaluations of f: element j of x is replaced by NaN, and what becomes NaN depends on it. So a dependence whose
// derivative is 0 at x is found too, but not one through a comparison or a branch that is not taken at x. f must not refuse NaN.
[[nodiscard]] auto find_pattern(const SparseField& f, std::span<const double> x, std::size_t rows) -> Result<SparsityPattern>;

// Columns without a common row are found from one evaluation together (Curtis, Powell, Reid): a band of width w costs w + 1
// evaluations, whatever n is.
class SparseJacobian {
public:
    // domain_error for columns out of range or not ascending.
    [[nodiscard]] static auto make(SparsityPattern pattern, std::size_t columns) -> Result<SparseJacobian>;
    // The number of evaluations for one Jacobian.
    [[nodiscard]] auto groups() const -> std::size_t { return groups_.size(); }
    // By forward differences from fx = f(x), with steps of 1.5e-8 max(|x_j|, typical): about half of the digits are right.
    // domain_error for sizes that do not match and values that are not finite.
    [[nodiscard]] auto evaluate(const SparseField& f, std::span<const double> x, std::span<const double> fx, double typical) const
        -> Result<SparseRows>;

private:
    SparseJacobian() = default;
    SparsityPattern pattern_;
    std::size_t columns_ = 0;
    std::vector<std::vector<std::size_t>> groups_;
    std::vector<std::size_t> group_of_;  // each column
};

struct SparseNewtonOptions {
    double tolerance = 1e-10;  // stop when the last step is at most tolerance * max(|x|, typical), in the maximum norm
    double typical = 1.0;      // the size of an element of x that matters
    std::size_t max_iterations = 50;
    // The Jacobian at x, else differences.
    std::function<Result<SparseRows>(std::span<const double> x)> jacobian = {};
};
struct SparseNewtonResult {
    std::vector<double> x;
    double error = 0.0;     // an estimate: the length of one more step
    double residual = 0.0;  // the largest |f_i(x)|
    std::size_t iterations = 0;
    std::size_t evaluations = 0;
};
// A zero of f by Newton's method, with steps halved until |f| falls. The zero depends on the start. domain_error for wrong
// sizes, not_converged when it runs out of iterations or ends where |f| has a minimum that is not 0, division_by_zero for a
// singular Jacobian.
[[nodiscard]] auto solve_sparse_newton(const SparseField& f, std::span<const double> start, const SparsityPattern& pattern,
                                       const SparseNewtonOptions& options) -> Result<SparseNewtonResult>;

}  // namespace nimblecas
