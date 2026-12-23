// Polynomials of Q[x_1, ..., x_n] as polynomials in one of the variables: coefficients, pseudo-division,
// contents, subresultants, resultants and discriminants.
// @author Olumuyiwa Oluwasanmi
//
// Everything is exact. A computation that would multiply more than kMaxEliminationWork pairs of terms
// is not_implemented; the coefficients themselves have no limit.

export module nimblecas.mvresultant;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.mvpoly;

export namespace nimblecas {

inline constexpr std::size_t kMaxEliminationWork = 6'000'000;
// Above this degree in the variable the functions that return a Result are not_implemented.
inline constexpr std::size_t kMaxEliminationDegree = 512;

// c with p = sum c[i] var^i, where no c[i] contains var and the last is not 0. Empty for p = 0.
// not_implemented above kMaxEliminationDegree.
[[nodiscard]] auto coefficients_in(const MvPoly& p, std::string_view var) -> Result<std::vector<MvPoly>>;

// sum c[i] var^i. The coefficients may contain var.
[[nodiscard]] auto from_coefficients(std::span<const MvPoly> c, const std::string& var) -> MvPoly;

// The coefficient of the highest power of var; 0 for p = 0.
[[nodiscard]] auto leading_coefficient_in(const MvPoly& p, std::string_view var) -> MvPoly;

// p with a value or a polynomial in place of var.
[[nodiscard]] auto replace_variable(const MvPoly& p, std::string_view var, const BigRational& value) -> Result<MvPoly>;
[[nodiscard]] auto replace_variable(const MvPoly& p, std::string_view var, const MvPoly& value) -> Result<MvPoly>;

// The multiple of p whose coefficients are whole numbers without a common factor and whose leading coefficient
// is positive; 0 for p = 0.
[[nodiscard]] auto primitive_integer(const MvPoly& p) -> MvPoly;
// The rational number c with p = c * primitive_integer(p); 0 for p = 0.
[[nodiscard]] auto numeric_content(const MvPoly& p) -> BigRational;

// The greatest common divisor of the coefficients of p as a polynomial in var, monic; 0 for p = 0.
[[nodiscard]] auto content_in(const MvPoly& p, std::string_view var) -> Result<MvPoly>;
// p / content_in(p, var).
[[nodiscard]] auto primitive_part_in(const MvPoly& p, std::string_view var) -> Result<MvPoly>;

// lc(b)^power a = quotient b + remainder, with the degree of the remainder in var below that of b and
// power = max(deg a - deg b + 1, 0).
struct PseudoDivision {
    MvPoly quotient;
    MvPoly remainder;
    std::size_t power{0};
};
// division_by_zero for b = 0.
[[nodiscard]] auto pseudo_divide(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<PseudoDivision>;

// The subresultants S_0, ..., S_(k - 1) of a and b with respect to var, k the smaller of the degrees m and n: S_j is
// the determinant polynomial of the rows var^(n - j - 1) a, ..., a, var^(m - j - 1) b, ..., b, of degree at most j.
// S_0 is the resultant. For values of the other variables that keep one of the two degrees, a and b have a common
// divisor of degree j exactly when the coefficients of var^i in S_i vanish for all i < j and that of var^j in S_j
// does not (or j = k). domain_error when a or b is 0.
[[nodiscard]] auto subresultants(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<std::vector<MvPoly>>;

// The coefficients of var^j in S_j, j = 0, ..., k - 1.
[[nodiscard]] auto principal_subresultants(const MvPoly& a, const MvPoly& b, std::string_view var)
    -> Result<std::vector<MvPoly>>;

// The determinant of the Sylvester matrix; 0 when a or b is 0.
[[nodiscard]] auto resultant_in(const MvPoly& a, const MvPoly& b, std::string_view var) -> Result<MvPoly>;

// (-1)^(n (n - 1) / 2) res(p, dp/dvar) / lc(p) for the degree n >= 1 in var; domain_error for a p free of var.
[[nodiscard]] auto discriminant_in(const MvPoly& p, std::string_view var) -> Result<MvPoly>;

}  // namespace nimblecas
