// How many spanning trees a graph has, exactly.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.graph.spanning_trees;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.graph;

export namespace nimblecas {

// Kirchhoff's theorem, exact. Undirected only; parallel edges give different trees; weights are
// ignored. domain_error without vertices; not_implemented above 128 vertices.
[[nodiscard]] auto spanning_tree_count(const Graph& g) -> Result<BigInt>;

}  // namespace nimblecas
