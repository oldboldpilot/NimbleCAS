// NimbleCAS: the null space of a sparse matrix over the rationals. Exact.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.rational_null_space;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas {

// A row of a matrix: the entries that are not 0, by column.
using SparseRow = std::map<std::size_t, BigRational>;

// A basis of the x with sum over (column, value) of value x_column = 0 for every row, one vector for each column without
// a pivot, with 1 there and 0 at the other such columns. domain_error for a column index not below `columns`, or more
// than 5000 columns.
[[nodiscard]] auto rational_null_space(std::vector<SparseRow> rows, std::size_t columns) -> Result<std::vector<std::vector<BigRational>>>;

}  // namespace nimblecas
