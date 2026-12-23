// Infinite sums and products, limits and derivatives of functions given as code.
// @author Olumuyiwa Oluwasanmi
//
// Each function returns its value with an error estimate, or refuses. The estimate compares two
// extrapolations that use different data. It is reliable for terms that behave regularly from some
// index on, and it is not a proof: behaviour that starts after everything that was sampled (a term
// that is large only at index 10^5, a function that changes only within 10^-9 of the point) is
// invisible to any method that samples.

export module nimblecas.numerical_limits;

import std;
import nimblecas.core;

export namespace nimblecas {

struct LimitOptions {
    double absolute = 1e-12;  // stop when the error is at most max(absolute, relative * |value|)
    double relative = 1e-10;
    std::size_t max_terms = 16384;  // of a sum or product; between 16 and 2^20
    // The first distance from the point in `function_limit` and `numerical_derivative`, and the first
    // |x| for a limit at infinity: the size over which the function changes. Between 1e-100 and 1e100.
    double scale = 1.0;
};

struct LimitEstimate {
    double value;
    double error;  // estimated, absolute
    std::size_t evaluations;
};

// Errors of every function below:
//   domain_error   tolerances that are negative, NaN or both 0; max_terms or scale outside its range;
//                  an argument that is NaN; a sampled value that is not finite
//   not_converged  no extrapolation met the tolerance. A sum, product or limit that does not exist
//                  ends here.
// An error of the caller's function is passed on.

using TermFunction = std::function<Result<double>(std::uint64_t)>;
using LimitFunction = std::function<double(double)>;

// The sum of term(k) for k = first, first + 1, ... A few terms are also asked for at indices up to
// first + 2^40, to see that they go on to fall; there a value that is not finite is taken for a
// failure of the formula and only refused when the sum converges slowly. Slow convergence is
// refused when it is slower than about k^-1.04 for terms of one sign, or k^-0.04 for others.
// first <= 2^62.
[[nodiscard]] auto infinite_sum(const TermFunction& term, std::uint64_t first = 0,
                                const LimitOptions& options = {}) -> Result<LimitEstimate>;

// The product of factor(k) for k = first, first + 1, ... From the 17th on the factors must be
// positive (domain_error); the first 16 may have any sign. A product that tends to 0 without a
// factor 0 diverges to 0 and is not_converged.
[[nodiscard]] auto infinite_product(const TermFunction& factor, std::uint64_t first = 0,
                                    const LimitOptions& options = {}) -> Result<LimitEstimate>;

// The limit of element(n) for n to infinity, from elements with 11 <= n <= 1703936. Changes that
// fall slower than any power of n, such as 1 / log(n), are refused.
[[nodiscard]] auto sequence_limit(const TermFunction& element, const LimitOptions& options = {})
    -> Result<LimitEstimate>;

enum class LimitSide : std::uint8_t { both, left, right };

// The limit of f(x) for x to `point`, which may be infinite (`side` is then ignored). f is never
// evaluated at the point. With `both`, two limits that differ are undefined_value.
[[nodiscard]] auto function_limit(const LimitFunction& f, double point, LimitSide side = LimitSide::both,
                                  const LimitOptions& options = {}) -> Result<LimitEstimate>;

// f'(point), from central differences at distances scale / 2^k extrapolated to 0. f must be smooth
// around the point: a kink at the point itself is not seen, since central differences have a limit there.
// The rounding of f is in the error, so the default tolerances suit values of moderate size only.
[[nodiscard]] auto numerical_derivative(const LimitFunction& f, double point,
                                        const LimitOptions& options = {}) -> Result<LimitEstimate>;

}  // namespace nimblecas
