# nimblecas.graph_measures

Distances, centralities, mixing, vertex similarity, and cohesive groups in networks. The functions are in `nimblecas::graph_measures`.

### Distances

| Name | Purpose |
| :--- | :--- |
| `DistanceSummary` | `eccentricity` and `status` (from each vertex), `radius` and `diameter`, `centre` and `periphery`, `total` (over all pairs), `pairs`, and `mean`. |
| `distance_summary` | These numbers. `eccentricity[v]` is the greatest distance from v to another vertex and `status[v]` the sum of these distances; both are nullopt if v does not reach all. Half of `total` is the Wiener index of an undirected graph. |
| `harmonic_centrality` | The sum of 1 / distance to all others, over n - 1; those out of reach count 0. |
| `radiality_centrality` | The mean of diameter + 1 - distance over all others (Valente and Foreman). |
| `Efficiency` | `global` (mean of 1 / distance over all pairs) and `local`: the mean over the vertices of this number for the graph of their neighbours (Latora and Marchiori). |
| `efficiency` | These two; 0 for no pairs. |

### Edges

| Name | Purpose |
| :--- | :--- |
| `edge_betweenness` | The sum over all pairs of vertices of the share of their shortest routes that use the edge (Girvan and Newman). Parallel edges give different routes; loops have 0. |
| `link_rank` | The share of its steps in which the walk of page_rank goes along the edge. |

### Mixing

| Name | Purpose |
| :--- | :--- |
| `assortativity` | The correlation between a number at one end of an edge and that at the other, over all edges; nullopt if the numbers at either end are all equal. |
| `degree_assortativity` | The same for the degrees: of a directed graph the number of edges that leave the first end and arrive at the second (Newman). |
| `reciprocity` | The share of the edges that have one the other way too. |
| `mean_neighbour_degrees` | The mean degree of the neighbours along the edges of each vertex. |
| `degree_connectivity` | The mean of these numbers over the vertices of each degree. |

### Similarity

| Name | Purpose |
| :--- | :--- |
| `NeighbourSimilarity` | For the sets A and B of the neighbours of two vertices: `common_neighbours`, the size of A and B in common; `jaccard`, it over the size of both together; `dice`, twice it over the sum of the sizes; `cosine`, it over the root of the product of the sizes; `correlation`; `adamic_adar`, the sum of 1 / log(degree) over the common ones with more than one neighbour. 0 for a quotient 0 / 0. |
| `vertex_similarity` | Similarity between all pairs of vertices. |

### Groups (undirected)

| Name | Purpose |
| :--- | :--- |
| `Communities` | `parts` (components) and `modularity`. |
| `divisive_communities` | Edges of the greatest betweenness are taken away one by one; of the parts that come about, the division with the greatest modularity (Girvan and Newman). |
| `percolation_communities` | Communities that may overlap: cliques of k vertices, together if they can be reached by exchanging one vertex at a time (Palla et al.). |
| `CohesiveGroup` | `distance_clique`: any two have a distance of at most k in the graph. `clan`: such a set, of the greatest kind, in which the distance over its own members is at most k too. `club`: the distance over its own members is at most k. `plex`: each member is joined to all but at most k of the members, itself among these k. |
| `cohesive_groups` | The sets of a kind that no other one contains. |
| `closed_groups` | The sets of at least two vertices, but not of all, of which every part has more edges to its outside than the whole set has (Luccio and Sami). |

## Signatures

The declarations from `src/graph_measures/graph_measures.cppm`, in the namespace `nimblecas::graph_measures`. The types DistanceSummary, Efficiency, Communities, NeighbourSimilarity, and CohesiveGroup are in the tables above.

```cpp declaration
auto distance_summary(const Graph& g, RouteLength by = RouteLength::hops) -> Result<DistanceSummary>;
auto harmonic_centrality(const Graph& g, RouteLength by = RouteLength::hops) -> Result<std::vector<double>>;
auto radiality_centrality(const Graph& g, RouteLength by = RouteLength::hops) -> Result<std::vector<double>>;
auto efficiency(const Graph& g, RouteLength by = RouteLength::hops) -> Result<Efficiency>;
auto edge_betweenness(const Graph& g, RouteLength by = RouteLength::hops) -> Result<std::vector<double>>;
auto link_rank(const Graph& g, double damping = 0.85, const PowerOptions& options = {}) -> Result<std::vector<double>>;
auto assortativity(const Graph& g, std::span<const double> values) -> Result<std::optional<double>>;
auto degree_assortativity(const Graph& g) -> Result<std::optional<double>>;
auto reciprocity(const Graph& g) -> Result<std::optional<double>>;
auto mean_neighbour_degrees(const Graph& g) -> std::vector<double>;
auto degree_connectivity(const Graph& g) -> std::map<std::size_t, double>;
auto vertex_similarity(const Graph& g, NeighbourSimilarity kind = NeighbourSimilarity::jaccard) -> Result<std::vector<std::vector<double>>>;
auto divisive_communities(const Graph& g) -> Result<Communities>;
auto percolation_communities(const Graph& g, std::size_t k) -> Result<std::vector<std::vector<Vertex>>>;
auto cohesive_groups(const Graph& g, std::size_t k, CohesiveGroup kind, std::size_t limit = 100'000) -> Result<std::vector<std::vector<Vertex>>>;
auto closed_groups(const Graph& g) -> Result<std::vector<std::vector<Vertex>>>;
```

## Limits

- At most 4096 vertices; `divisive_communities` at most 1024 edges, clubs and plexes at most 20 vertices, `closed_groups` at most 64.
- Results of type `double` are rounded; whole numbers are exact.
- Weights are read as lengths with `RouteLength::weights`, for the modularity in `divisive_communities`, as shares in `link_rank` and as numbers of edges in `closed_groups`. They do not count elsewhere.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A weight that is not positive with `RouteLength::weights`. `divisive_communities`, `closed_groups`: a negative weight; `divisive_communities` also without positive ones. |
| `domain_error` | `radiality_centrality`: some vertex does not reach some other. |
| `domain_error` | `assortativity`: a number that is not finite, or not one for each vertex. `reciprocity`: an undirected graph. |
| `domain_error` | `divisive_communities`, `percolation_communities`, `cohesive_groups`, `closed_groups`: a directed graph. `percolation_communities`: k < 2. `cohesive_groups`: k = 0. |
| `overflow` | The magnitudes of all weights together exceed `kMaxTotalWeight`, where weights are read. `edge_betweenness`: the number of routes does not fit a `double`. |
| `not_converged` | `percolation_communities`: more than 5000 maximal cliques. `cohesive_groups`: more than `limit` sets. `link_rank`: as `page_rank`. |
| `not_implemented` | More than the limits above. |

## Example

The lines are from the test `distances` in `tests/graph_measures_tests.cpp`. They check that a path of three vertices has radius 1, diameter 2, centre {1}, periphery {0, 2}, total distance 8 over 6 pairs, and mean 4/3.

```cpp
import nimblecas.bigint;
import nimblecas.graph;

auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }

const Graph path = built(path_graph(3));

auto near(double a, double b) -> bool { return std::abs(a - b) < 1e-13; }

using Whole = std::vector<std::optional<std::int64_t>>;

t.expect_that(distance_summary(path), [](const DistanceSummary& s) {
    return s.eccentricity == Whole{2, 1, 2} && s.status == Whole{3, 2, 3} && s.radius == 1 && s.diameter == 2 && s.centre == std::vector<Vertex>{1} && s.periphery == std::vector<Vertex>{0, 2} && s.total == BigInt::from_i64(8) && s.pairs == 6 && near(s.mean, 4.0 / 3);
}, "a path of three");
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [Documentation hub](../Index.md)
