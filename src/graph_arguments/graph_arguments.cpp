// Implementation of nimblecas.graph_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_arguments;

import std;
import nimblecas.core;
import nimblecas.library;
import nimblecas.graph;

namespace nimblecas {

namespace {

// "directed n=3 {0-1:5, 1-2:1}"
auto graph_from_text(std::string_view text) -> std::optional<Graph> {
    const bool directed = text.starts_with("directed ");
    if (!directed && !text.starts_with("undirected ")) {
        return std::nullopt;
    }
    const auto take = [&](std::string_view expected) {
        const bool there = text.starts_with(expected);
        text.remove_prefix(there ? expected.size() : 0);
        return there;
    };
    const auto number = [&]<class T>(T& out) {
        const auto read = parse_number(text, out);
        text.remove_prefix(read.ec == std::errc{} ? read.length : 0);
        return read.ec == std::errc{};
    };
    std::size_t vertices = 0;
    if (!take(directed ? "directed n=" : "undirected n=") || !number(vertices) || !take(" {")) {
        return std::nullopt;
    }
    std::vector<Edge> edges;
    while (!take("}")) {
        Edge e;
        if ((!edges.empty() && !take(", ")) || !number(e.from) || !take("-") || !number(e.to) || !take(":") || !number(e.weight)) {
            return std::nullopt;
        }
        edges.push_back(e);
    }
    const auto out = text.empty() ? Graph::make(vertices, std::move(edges), directed ? Directedness::directed : Directedness::undirected)
                                  : make_error<Graph>(MathError::syntax_error);
    return out ? std::optional{*out} : std::nullopt;
}

auto graph_from_weights(const std::vector<std::vector<std::int64_t>>& rows) -> std::optional<Graph> {
    const std::size_t n = rows.size();
    if (n > 2000 || !std::ranges::all_of(rows, [n](const auto& r) { return r.size() == n; })) {
        return std::nullopt;
    }
    bool symmetric = true;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            symmetric = symmetric && rows.at(i).at(j) == rows.at(j).at(i);
        }
    }
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = symmetric ? i : 0; j < n; ++j) {
            if (rows.at(i).at(j) != 0) {
                edges.push_back({i, j, rows.at(i).at(j)});
            }
        }
    }
    const auto out = Graph::make(n, std::move(edges), symmetric ? Directedness::undirected : Directedness::directed);
    return out ? std::optional{*out} : std::nullopt;
}

}  // namespace

auto Conversion<Graph>::from(const Value& v) -> std::optional<Graph> {
    if (const auto text = v.get<std::string>()) {
        return graph_from_text(*text);
    }
    if (const auto rows = Conversion<std::vector<std::vector<std::int64_t>>>::from(v)) {
        return graph_from_weights(*rows);
    }
    const auto lines = member_as<std::vector<std::vector<std::int64_t>>>(v, "edges");
    if (!lines || !has_only_members(v, {"edges", "vertices", "directed"})) {
        return std::nullopt;
    }
    std::vector<Edge> edges;
    std::size_t largest = 0;
    for (const auto& line : *lines) {
        if ((line.size() != 2 && line.size() != 3) || line.at(0) < 0 || line.at(1) < 0) {
            return std::nullopt;
        }
        const Edge e{static_cast<std::size_t>(line.at(0)), static_cast<std::size_t>(line.at(1)), line.size() == 3 ? line.at(2) : 1};
        largest = std::max({largest, e.from + 1, e.to + 1});
        edges.push_back(e);
    }
    const auto vertices = member_as<std::size_t>(v, "vertices");
    const auto directed = member_as<bool>(v, "directed");
    if ((has_member(v, "vertices") && !vertices) || (has_member(v, "directed") && !directed)) {
        return std::nullopt;
    }
    const auto out = Graph::make(vertices.value_or(largest), std::move(edges), directed.value_or(false) ? Directedness::directed : Directedness::undirected);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<Graph>::to(const Graph& x) -> Value { return Value{x.to_string()}; }

}  // namespace nimblecas
