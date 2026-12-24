// Implementation of nimblecas.graph.spanning_trees.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph.spanning_trees;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.graph;

namespace nimblecas {

auto spanning_tree_count(const Graph& g) -> Result<BigInt> {
    const std::size_t n = g.vertex_count();
    if (g.is_directed() || n == 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    if (n > 128) {
        return make_error<BigInt>(MathError::not_implemented);
    }
    if (connected_components(g)->count > 1) {
        return BigInt{};
    }
    if (n == 1) {
        return BigInt::from_i64(1);
    }
    // The Laplacian; its determinant without the first row and column counts the trees.
    std::vector<std::vector<std::int64_t>> laplacian(n, std::vector<std::int64_t>(n, 0));
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            ++laplacian[e.from][e.from];
            ++laplacian[e.to][e.to];
            --laplacian[e.from][e.to];
            --laplacian[e.to][e.from];
        }
    }
    std::vector<std::vector<BigRational>> rows;
    for (const auto& row : laplacian | std::views::drop(1)) {
        auto& out = rows.emplace_back();
        for (const std::int64_t value : row | std::views::drop(1)) {
            out.push_back(BigRational::from_int(value));
        }
    }
    return BigMatrix::from_rows(std::move(rows)).and_then([&](const auto& matrix) { return matrix.determinant(); }).and_then([&](const auto& determinant) -> Result<BigInt> {
        return determinant.numerator();  // an integer matrix has an integer determinant
    });
}

}  // namespace nimblecas
