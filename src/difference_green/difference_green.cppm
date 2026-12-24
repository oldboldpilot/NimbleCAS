// NimbleCAS Green functions of linear difference equations, exactly.
// @author Olumuyiwa Oluwasanmi
//
// (L u)(n) = c_0(n) u(n) + c_1(n) u(n + 1) + .. + c_m(n) u(n + m) for n = 0, .., rows - 1, and L G(., s) = 1 for n = s and 0 else. The unknowns are u(0), .., u(rows + m - 1), and m
// conditions determine them. The second difference at the middle, u(n) - 2 u(n + 1) + u(n + 2), belongs to the row n: a book that writes it as the row n + 1 has the
// source one further.
//
// Sources: Agarwal, Difference Equations and Inequalities (2nd ed.), chapter 1 and 9; Kelley and Peterson, Difference Equations (2nd ed.), chapter 6.
//
// Errors: domain_error for sizes that do not agree, an index that does not exist, and conditions that do not determine the solution; not_implemented above 256 unknowns.
// nimblecas.rsolve has closed forms for given initial values, and nimblecas.recurrence those with rational roots.

export module nimblecas.difference_green;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.rsolve;

export namespace nimblecas::green {

struct DifferenceProblem {
    std::size_t order = 2;                       // m, 1 to 16
    std::vector<std::vector<BigRational>> rows;  // [n][k] = c_k(n), m + 1 entries each, and at least one row
    // m conditions: the sum of weight u(index) = value, with the values given to solve_difference.
    std::vector<std::vector<std::pair<std::size_t, BigRational>>> conditions;
};
// Constant coefficients c_0, .., c_m on so many rows, with the values at the first `left` unknowns and at the last m - left ones as conditions, from the first to the last.
[[nodiscard]] auto constant_difference(std::vector<BigRational> coefficients, std::size_t rows, std::size_t left) -> Result<DifferenceProblem>;

struct DifferenceGreen {
    std::vector<std::vector<BigRational>> green;      // [n][s] with all conditions 0
    std::vector<std::vector<BigRational>> responses;  // [n][j]: L u = 0, the condition j is 1 and the others are 0
};
[[nodiscard]] auto difference_green(const DifferenceProblem& problem) -> Result<DifferenceGreen>;
// u for L u = f, one entry for each row, and the values of the conditions.
[[nodiscard]] auto solve_difference(const DifferenceProblem& problem, const std::vector<BigRational>& f, const std::vector<BigRational>& values) -> Result<std::vector<BigRational>>;

// Constant coefficients without an end on the right: the solution h with L h = 1 at n = 0 and 0 after it, and h(0) = .. = h(m - 1) = 0, in closed form. The result is
// b(n) = h(n + 1), so that the causal Green function is G(n, s) = b(n - s - 1) for n > s and 0 for n <= s. domain_error for c_m = 0; else the errors of solve_linear_recurrence.
[[nodiscard]] auto difference_impulse(const std::vector<BigRational>& coefficients) -> Result<ClosedForm>;

}  // namespace nimblecas::green
