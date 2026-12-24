// Fuzz tests for nimblecas.graph_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A graph is the same after it was written; its record and its matrix of weights give one graph.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.graph;
import nimblecas.library;
import nimblecas.library.bigrational;
import nimblecas.graph_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"edges", "vertices", "directed", "directed n=2 {0-1:5}", "undirected n=3 {0-1:1, 1-2:-4}", "directed n=2 {0-5:1}", "undirected n=1 {", "true", "2"});

auto number(std::int64_t n) -> Value { return Value{BigRational::from_int(n)}; }

auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 1 + s.below(6);
    const bool directed = s.chance(0.5);
    std::map<std::pair<std::size_t, std::size_t>, std::int64_t> drawn;  // no edge twice, which a matrix cannot say
    for (std::uint64_t k = s.below(10); k > 0; --k) {
        std::size_t from = s.below(n);
        std::size_t to = s.below(n);
        if (!directed && from > to) {
            std::swap(from, to);
        }
        const auto weight = static_cast<std::int64_t>(s.below(9)) - 4;
        drawn[{from, to}] = weight == 0 ? 7 : weight;
    }
    std::vector<Edge> edges;
    List lines;
    std::vector<std::vector<std::int64_t>> weights(n, std::vector<std::int64_t>(n, 0));
    for (const auto& [ends, weight] : drawn) {
        const auto [from, to] = ends;
        edges.push_back({from, to, weight});
        lines.push_back(Value{List{number(static_cast<std::int64_t>(from)), number(static_cast<std::int64_t>(to)), number(weight)}});
        weights.at(from).at(to) = weight;
        if (!directed) {
            weights.at(to).at(from) = weight;
        }
    }
    const auto made = Graph::make(n, edges, directed ? Directedness::directed : Directedness::undirected);
    if (!made) {
        return "no graph";
    }
    if (Conversion<Graph>::from(read_again(Conversion<Graph>::to(*made))) != *made) {
        return "the text of " + made->to_string();
    }
    const Value record{Record{{"edges", Value{std::move(lines)}}, {"vertices", number(static_cast<std::int64_t>(n))}, {"directed", Value{directed}}}};
    if (Conversion<Graph>::from(read_again(record)) != *made) {
        return "the record of " + made->to_string();
    }
    // A symmetric matrix stands for a graph without directions.
    const auto by_weights = Conversion<Graph>::from(Conversion<std::vector<std::vector<std::int64_t>>>::to(weights));
    const bool symmetric = std::ranges::all_of(drawn, [&](const auto& e) { return weights.at(e.first.second).at(e.first.first) == e.second; });
    return by_weights && ((directed && symmetric) || *by_weights == *made) ? fuzz::pass() : fuzz::Verdict{"the matrix of " + made->to_string()};
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<Graph>(seed, kWords); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.graph_arguments", 600)
        .law("reads_back", reads_back, seeds)
        .law("anything", anything, seeds)
        .run();
}
