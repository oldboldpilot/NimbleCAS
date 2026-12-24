// Small dense matrices of 512 bits: for constants and filters that are computed once and rounded at the end.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.wide_dense;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.widefloat;

export namespace nimblecas {

using WideRow = std::vector<WideReal>;
using WideRows = std::vector<WideRow>;  // the rows, all of one length

[[nodiscard]] auto wide_zeros(std::size_t rows, std::size_t cols) -> WideRows;
[[nodiscard]] auto wide_identity(std::size_t n) -> WideRows;
[[nodiscard]] auto wide_transpose(const WideRows& a) -> WideRows;
// The sum of the products, over the shorter length.
[[nodiscard]] auto wide_dot(std::span<const WideReal> a, std::span<const WideReal> b) -> WideReal;
// target += factor * source, over the shorter length.
auto wide_accumulate(std::span<WideReal> target, const WideReal& factor, std::span<const WideReal> source) -> void;
// No rows when the shapes do not fit.
[[nodiscard]] auto wide_product(const WideRows& a, const WideRows& b) -> WideRows;

// X with A X = B, by elimination with pivots. domain_error when the shapes do not fit or a pivot is
// below 2^-480 times the largest entry of A. The relative error is about the condition number of A times 2^-500.
[[nodiscard]] auto wide_solve(WideRows a, WideRows b) -> Result<WideRows>;
// The lower triangular L with L L^T = A, from the lower triangle of A. domain_error unless A is square and positive
// definite.
[[nodiscard]] auto wide_cholesky(const WideRows& a) -> Result<WideRows>;

// The nearest doubles: domain_error for an undefined number or rows of different lengths, overflow.
[[nodiscard]] auto wide_rounded(const WideRow& row) -> Result<std::vector<double>>;
[[nodiscard]] auto wide_rounded(const WideRows& a) -> Result<RealMatrix>;

}  // namespace nimblecas
