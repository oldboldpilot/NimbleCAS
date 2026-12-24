// Fuzz tests for nimblecas.graph_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The four equations of the pseudo-inverse, the resistances of nimblecas.graph_spectra, probabilities that add up to 1, currents that add up to 0, and solutions that are put
// into their equation, all exact.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.graph;
import nimblecas.graph_green;
import nimblecas.graph_operations;
import nimblecas.graph_spectra;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto small(fuzz::Source& s) -> BigRational { return whole(static_cast<std::int64_t>(s.below(11)) - 5).divide(whole(1 + static_cast<std::int64_t>(s.below(4)))).value_or(BigRational{}); }

// A tree on all vertices when `joined`, and more edges, with weights 1 to 5, loops and parallel edges.
auto random_graph(fuzz::Source& s, bool joined) -> Graph {
    const std::size_t n = 2 + s.below(7);
    std::vector<Edge> edges;
    const auto weight = [&] { return 1 + static_cast<std::int64_t>(s.below(5)); };
    for (const std::size_t v : std::views::iota(std::size_t{1}, n)) {
        const std::size_t u = s.below(v);
        if (joined || s.below(3) != 0) {
            edges.push_back({.from = u, .to = v, .weight = weight()});
        }
    }
    const std::uint64_t more = s.below(6);
    for ([[maybe_unused]] const std::uint64_t i : std::views::iota(std::uint64_t{0}, more)) {
        const std::size_t u = s.below(n);
        const std::size_t v = s.below(n);
        edges.push_back({.from = u, .to = v, .weight = weight()});
    }
    return Graph::make(n, std::move(edges), Directedness::undirected).value_or(Graph{});
}
auto laplacian(const Graph& g) -> Result<ExactRows> {
    return graph_operations::laplacian_matrix(g, EdgeValue::weight).transform([](const auto& rows) {
        ExactRows out;
        for (const auto& row : rows) {
            out.push_back(row | std::views::transform(whole) | std::ranges::to<std::vector>());
        }
        return out;
    });
}
auto dot(const std::vector<BigRational>& a, const std::vector<BigRational>& b) -> BigRational {
    return std::ranges::fold_left(std::views::zip(a, b), BigRational{}, [](const BigRational& sum, const auto& p) { return sum.add(std::get<0>(p).multiply(std::get<1>(p))); });
}
auto turned(const ExactRows& m) -> ExactRows {
    ExactRows out(m.front().size());
    for (const auto& row : m) {
        for (auto&& [into, v] : std::views::zip(out, row)) {
            into.push_back(v);
        }
    }
    return out;
}
auto times(const ExactRows& a, const ExactRows& b) -> ExactRows {
    const ExactRows columns = turned(b);
    ExactRows out;
    for (const auto& row : a) {
        out.push_back(columns | std::views::transform([&](const auto& c) { return dot(row, c); }) | std::ranges::to<std::vector>());
    }
    return out;
}
auto sum(const std::vector<BigRational>& v) -> BigRational {
    return std::ranges::fold_left(v, BigRational{}, [](const BigRational& a, const BigRational& b) { return a.add(b); });
}

auto pseudo_inverse(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Graph g = random_graph(s, s.below(2) == 0);
    return zip_results(laplacian(g), laplacian_pseudo_inverse(g, EdgeValue::weight), graph_spectra::effective_resistances(g, EdgeValue::weight))
        .transform(unpacked([](const ExactRows& l, const ExactRows& p, const graph_spectra::Resistances& r) {
            const ExactRows projector = times(l, p);
            bool resistances = true;
            for (const auto& [u, row] : std::views::enumerate(r)) {
                for (const auto& [v, known] : std::views::enumerate(row)) {
                    const auto a = static_cast<std::size_t>(u);
                    const auto b = static_cast<std::size_t>(v);
                    resistances = resistances && (!known.has_value() || known == p[a][a].add(p[b][b]).subtract(p[a][b]).subtract(p[b][a]));
                }
            }
            return verdict(times(projector, l) == l && times(p, projector) == p && projector == turned(projector) && p == turned(p) && resistances, resistances ? "the equations of Penrose" : "the resistances");
        }))
        .value_or(fuzz::Verdict{"no value"});
}

auto dirichlet(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Graph g = random_graph(s, true);
    const std::size_t n = g.vertex_count();
    std::vector<std::pair<Vertex, BigRational>> boundary;
    for (const Vertex v : std::views::iota(std::size_t{0}, n)) {
        if (s.below(3) == 0) {
            boundary.emplace_back(v, small(s));
        }
    }
    if (boundary.empty()) {
        boundary.emplace_back(s.below(n), small(s));
    }
    std::vector<BigRational> load;
    for ([[maybe_unused]] const std::size_t v : std::views::iota(std::size_t{0}, n)) {
        load.push_back(small(s));
    }
    return zip_results(laplacian(g), graph_dirichlet_green(g, boundary | std::views::keys | std::ranges::to<std::vector>(), EdgeValue::weight), solve_graph_dirichlet(g, boundary, load, EdgeValue::weight))
        .transform(unpacked([&](const ExactRows& l, const DirichletGreen& d, const std::vector<BigRational>& u) {
            const bool inside = std::ranges::all_of(d.interior, [&](Vertex v) { return dot(l[v], u) == load[v]; });
            const bool edge = std::ranges::all_of(boundary, [&](const auto& b) { return u[b.first] == b.second; });
            const bool measure = std::ranges::all_of(d.measure, [](const auto& row) { return sum(row) == BigRational::from_int(1); });
            const bool response = d.response == turned(d.response) && std::ranges::all_of(d.response, [](const auto& row) { return sum(row).is_zero(); });
            // Without a load inside, what enters at the boundary is the response to the potentials there.
            std::vector<BigRational> harmonic(n);
            const auto given = d.boundary | std::views::transform([&](Vertex v) { return u[v]; }) | std::ranges::to<std::vector>();
            for (const auto& [v, value] : std::views::zip(d.boundary, given)) {
                harmonic[v] = value;
            }
            for (const auto& [v, row] : std::views::zip(d.interior, d.measure)) {
                harmonic[v] = dot(row, given);
            }
            const bool currents = std::ranges::all_of(std::views::zip(d.boundary, d.response), [&](const auto& p) { return dot(l[std::get<0>(p)], harmonic) == dot(std::get<1>(p), given); });
            return verdict(inside && edge && measure && response && currents, std::format("inside {}, edge {}, measure {}, response {}, currents {}", inside, edge, measure, response, currents));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

auto poisson(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Graph g = random_graph(s, true);
    std::vector<BigRational> load;
    for ([[maybe_unused]] const std::size_t v : std::views::iota(std::size_t{1}, g.vertex_count())) {
        load.push_back(small(s));
    }
    load.push_back(sum(load).negate());
    const BigRational shift = whole(1 + static_cast<std::int64_t>(s.below(5)));
    return zip_results(laplacian(g), solve_graph_poisson(g, load, EdgeValue::weight), graph_resolvent(g, shift, EdgeValue::weight))
        .transform(unpacked([&](const ExactRows& l, const std::vector<BigRational>& u, const ExactRows& r) {
            const bool solved = std::ranges::all_of(std::views::zip(l, load), [&](const auto& p) { return dot(std::get<0>(p), u) == std::get<1>(p); }) && sum(u).is_zero();
            // L R + shift R = 1: the constants give 1 / shift in each row.
            ExactRows left = times(l, r);
            bool resolvent = true;
            for (const auto& [i, row] : std::views::enumerate(left)) {
                for (const auto& [j, v] : std::views::enumerate(row)) {
                    resolvent = resolvent && v.add(shift.multiply(r[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)])) == whole(i == j ? 1 : 0);
                }
            }
            return verdict(solved && resolvent, solved ? "the resolvent" : "the solution");
        }))
        .value_or(fuzz::Verdict{"no value"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto sizes = fuzz::integers(0, 7);
    const auto numbers = fuzz::integers(-4, 4);
    // Cycles, whose sizes below 3 are refused.
    const auto on_cycle = [](std::int64_t n, const auto& f) { return cycle_graph(static_cast<std::size_t>(n)).and_then(f); };
    return fuzz::Suite("nimblecas.graph_green", 40)
        .function("laplacian_pseudo_inverse", [=](std::int64_t n) { return on_cycle(n, [](const Graph& g) { return laplacian_pseudo_inverse(g); }); }, sizes)
        .function("graph_resolvent", [=](std::int64_t n, std::int64_t shift) { return on_cycle(n, [&](const Graph& g) { return graph_resolvent(g, whole(shift)); }); }, sizes, numbers)
        .function("graph_dirichlet_green", [=](std::int64_t n, std::int64_t a, std::int64_t b) { return on_cycle(n, [&](const Graph& g) { return graph_dirichlet_green(g, {static_cast<Vertex>(a), static_cast<Vertex>(b)}).transform([](const DirichletGreen& d) { return d.green; }); }); }, fuzz::integers(3, 9), sizes, sizes)
        .function("solve_graph_dirichlet", [=](std::int64_t n, std::int64_t a, std::int64_t v) { return on_cycle(n, [&](const Graph& g) { return solve_graph_dirichlet(g, {{static_cast<Vertex>(a), whole(v)}}, std::vector<BigRational>(g.vertex_count(), whole(1))); }); }, fuzz::integers(3, 9), sizes, numbers)
        .function("solve_graph_poisson", [=](std::int64_t n, std::int64_t v) { return on_cycle(n, [&](const Graph& g) { std::vector<BigRational> load(g.vertex_count()); load.front() = whole(v); load.back() = whole(-v); return solve_graph_poisson(g, load); }); }, sizes, numbers)
        .law("pseudo_inverse", pseudo_inverse, seeds)
        .law("dirichlet", dirichlet, seeds)
        .law("poisson", poisson, seeds)
        .run();
}
