// Fuzz tests for nimblecas.metaheuristics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The methods promise no optimum, so the laws check what they do promise, on rugged random
// landscapes with forbidden points: the answer is allowed, costs what is said, and is the best of
// every point evaluated, which a recording cost function knows.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.metaheuristics;
import nimblecas.rng;

using namespace nimblecas;

namespace {

using Longs = std::vector<std::int64_t>;
using Sizes = std::vector<std::size_t>;
using Table = std::vector<Longs>;
constexpr double kInf = std::numeric_limits<double>::infinity();

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto unsigned_of(std::int64_t v) -> std::uint64_t { return static_cast<std::uint64_t>(v); }

// --- Strings of five digits below 4 --------------------------------------------------------

auto rugged(std::int64_t seed, const CandidateState& s) -> double {
    std::uint64_t h = splitmix64(unsigned_of(seed));
    for (const std::int64_t v : s) {
        h = splitmix64(h ^ unsigned_of(v));
    }
    const bool start = std::ranges::all_of(s, [](std::int64_t v) { return v == 0; });
    return !start && h % 5 == 0 ? kInf : static_cast<double>(h >> 40U) / 1e6;
}
auto changed(const CandidateState& s, Rng& rng) -> CandidateState {
    CandidateState next = s;
    const auto i = static_cast<std::size_t>(rng.next_u64() % s.size());
    next[i] = static_cast<std::int64_t>(rng.next_u64() % 4);
    return next;
}
auto around(const CandidateState& s) -> std::vector<CandidateState> {
    std::vector<CandidateState> out;
    for (std::size_t i = 0; i < s.size(); ++i) {
        for (std::int64_t v = 0; v < 4; ++v) {
            out.push_back(s);
            out.back()[i] = v;
        }
    }
    return out;
}
const CandidateState kStart(5, 0);

auto run(std::int64_t method, std::int64_t seed, const CandidateCost& cost) -> Result<CandidateResult> {
    const std::uint64_t s = unsigned_of(seed);
    const std::array<CandidateMove, 2> shakes{
        changed, [](const CandidateState& x, Rng& rng) { return changed(changed(x, rng), rng); }};
    switch (method) {
        case 0: return simulated_annealing(cost, changed, kStart, {.steps = 200, .hot = 5.0, .seed = s});
        case 1: return local_descent(cost, around, kStart);
        case 2: return iterated_local_search(cost, around, changed, kStart, 10, s);
        case 3: return variable_neighbourhood_search(cost, shakes, around, kStart, 10, s);
        case 4:
            return grasp(cost,
                         [seed](Rng& rng) {
                             CandidateState built = kStart;
                             do {
                                 built = changed(changed(built, rng), rng);
                             } while (rugged(seed, built) == kInf);
                             return built;
                         },
                         around, 5, s);
        default:
            return genetic_algorithm(cost, uniform_crossover, changed, kStart,
                                     {.population = 12, .generations = 15, .elite = s % 3, .seed = s});
    }
}
auto keeps_the_best(std::int64_t method, std::int64_t seed) -> fuzz::Verdict {
    double least = kInf;
    std::uint64_t asked = 0;
    const auto r = run(method, seed, [&](const CandidateState& s) {
        ++asked;
        const double c = rugged(seed, s);
        least = std::min(least, c);
        return c;
    });
    if (!r || !std::isfinite(r->cost) || rugged(seed, r->state) != r->cost) {
        return "not an allowed point of that cost";
    }
    if (method != 4 && r->cost > rugged(seed, kStart)) {  // which GRASP does not have
        return "worse than the start";
    }
    if (r->evaluations != asked) {
        return "evaluations were miscounted";
    }
    return holds(r->cost == least, "a better point was seen and lost");
}
auto descends_to_the_bottom(std::int64_t seed) -> fuzz::Verdict {
    const auto r = run(1, seed, [&](const CandidateState& s) { return rugged(seed, s); });
    return holds(r && std::ranges::all_of(around(r->state), [&](const CandidateState& s) {
                     return rugged(seed, s) >= r->cost;
                 }),
                 "a neighbour is better");
}
// With a flat cost and no neighbour better, annealing at a high temperature accepts everything;
// with a cost that only rises, a cold run stays where it is.
auto cold_annealing_is_descent(std::int64_t seed) -> fuzz::Verdict {
    CandidateState last = kStart;
    double worst_step = 0.0;
    const CandidateCost cost = [&](const CandidateState& s) { return rugged(seed, s); };
    const CandidateMove move = [&](const CandidateState& s, Rng& rng) {
        worst_step = std::max(worst_step, rugged(seed, s) - rugged(seed, last));
        last = s;
        return changed(s, rng);
    };
    const auto r = simulated_annealing(cost, move, kStart,
                                       {.steps = 100, .hot = 1e-9, .cold = 1e-9, .seed = unsigned_of(seed)});
    return holds(r && worst_step <= 0.0, "a cold run climbed");
}
auto hot_annealing_wanders(std::int64_t seed) -> fuzz::Verdict {
    std::set<CandidateState> visited;
    const CandidateMove move = [&](const CandidateState& s, Rng& rng) {
        visited.insert(s);
        return changed(s, rng);
    };
    const auto r = simulated_annealing([&](const CandidateState& s) { return rugged(seed, s); }, move, kStart,
                                       {.steps = 200, .hot = 1e9, .cold = 1e9, .seed = unsigned_of(seed)});
    return holds(r && visited.size() > 20, "a hot run stayed put");
}

auto permutation(std::int64_t n, Rng& rng) -> CandidateState {
    CandidateState p(unsigned_of(n));
    std::iota(p.begin(), p.end(), 0);
    for (std::size_t i = p.size(); i > 1; --i) {
        std::swap(p.at(i - 1), p.at(static_cast<std::size_t>(rng.next_u64() % i)));
    }
    return p;
}
auto crossed(std::int64_t n, std::int64_t seed) -> fuzz::Verdict {
    Rng rng = Rng::seeded(unsigned_of(seed));
    const auto a = permutation(n, rng);
    const auto b = permutation(n, rng);
    const auto ordered = order_crossover(a, b, rng);
    const auto uniform = uniform_crossover(a, b, rng);
    if (!ordered || !std::ranges::is_permutation(*ordered, a)) {
        return "not a permutation";
    }
    // Outside a stretch taken from a, the values stand in the order of b.
    bool explained = n == 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = i; j < a.size(); ++j) {
            CandidateState rest;
            bool same = true;
            for (std::size_t k = 0; k < a.size(); ++k) {
                if (k >= i && k <= j) {
                    same = same && (*ordered)[k] == a[k];
                } else {
                    rest.push_back((*ordered)[k]);
                }
            }
            CandidateState in_b = b;
            std::erase_if(in_b, [&](std::int64_t v) { return !std::ranges::contains(rest, v); });
            explained = explained || (same && in_b == rest);
        }
    }
    if (!explained) {
        return "not a stretch of one and the order of the other";
    }
    for (std::size_t k = 0; k < a.size(); ++k) {
        if ((*uniform)[k] != a[k] && (*uniform)[k] != b[k]) {
            return "a value from neither parent";
        }
    }
    return fuzz::pass();
}

// --- Boxes ------------------------------------------------------------------------------------

auto waves(std::int64_t seed, std::span<const double> x) -> double {
    double sum = 0.0;
    double k = 1.0 + static_cast<double>(seed % 7);
    for (const double v : x) {
        sum += (v - 0.3) * (v - 0.3) + std::sin(k * v);
        k += 1.7;
    }
    return sum > 40.0 ? kInf : sum;
}
auto solve(std::int64_t method, std::int64_t seed, const RealCost& cost, std::span<const RealInterval> box,
           std::span<const double> start) -> Result<RealResult> {
    const std::uint64_t s = unsigned_of(seed);
    switch (method) {
        case 0: return differential_evolution(cost, box, start, {.population = 8, .generations = 20, .seed = s});
        case 1: return particle_swarm(cost, box, start, {.particles = 8, .rounds = 20, .seed = s});
        default: return cma_es(cost, box, start, {.generations = 25, .seed = s});
    }
}
auto stays_in_the_box(std::int64_t method, std::int64_t seed, const std::vector<double>& sides) -> fuzz::Verdict {
    std::vector<RealInterval> box;
    std::vector<double> start;
    for (const double side : sides) {
        box.push_back({-side / 2.0, side});  // a side may be 0
        start.push_back(0.0);
    }
    double least = kInf;
    bool outside = false;
    std::uint64_t asked = 0;
    const auto r = solve(method, seed,
                         [&](std::span<const double> x) {
                             ++asked;
                             for (const auto& [v, i] : std::views::zip(x, box)) {
                                 outside = outside || !(v >= i.low && v <= i.high);
                             }
                             const double c = waves(seed, x);
                             least = std::min(least, c);
                             return c;
                         },
                         box, start);
    if (!r || outside) {
        return r ? "a point outside the box was evaluated" : "failed";
    }
    if (waves(seed, r->point) != r->cost || r->evaluations != asked) {
        return "not the cost of the point";
    }
    return holds(r->cost == least && r->cost <= waves(seed, start), "a better point was lost");
}
// A bowl with its bottom anywhere in the box, on sides of very different length.
auto finds_the_bottom(std::int64_t method, const std::vector<double>& where) -> fuzz::Verdict {
    const std::vector<RealInterval> box{{-1.0, 1.0}, {0.0, 1000.0}, {5.0, 5.5}};
    const std::vector<double> start{1.0, 0.0, 5.0};
    const auto bowl = [&](std::span<const double> x) {
        double sum = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            const double u = (x[i] - box[i].low) / (box[i].high - box[i].low) - where[i];
            sum += u * u;
        }
        return sum;
    };
    const auto r = method == 0   ? differential_evolution(bowl, box, start, {.generations = 200})
                   : method == 1 ? particle_swarm(bowl, box, start, {.rounds = 200})
                                 : cma_es(bowl, box, start, {.generations = 200});
    return holds(r && r->cost < 1e-4, "far from the bottom");
}

// --- Tours ---------------------------------------------------------------------------------------

auto prices(std::int64_t n, const Longs& flat, bool symmetric) -> Table {
    Table table(unsigned_of(n));
    auto next = flat.begin();
    for (std::size_t i = 0; i < table.size(); ++i) {
        for (std::size_t j = 0; j < table.size(); ++j) {
            table[i].push_back(symmetric && j < i ? table[j][i] : *next++);
        }
    }
    return table;
}
auto price(const Table& cost, const Sizes& tour) -> std::int64_t {
    std::int64_t total = 0;
    for (std::size_t i = 0; i < tour.size() && tour.size() > 1; ++i) {
        const std::size_t next = i + 1 == tour.size() ? 0 : i + 1;
        total += cost[tour[i]][tour[next]];
    }
    return total;
}
auto is_tour(const Table& cost, const TourEstimate& e) -> bool {
    Sizes sorted = e.tour;
    std::ranges::sort(sorted);
    return std::ranges::equal(sorted, std::views::iota(std::size_t{0}, cost.size())) && price(cost, e.tour) == e.cost;
}
// Every tour that one move of the kind can reach, as whole new tours.
auto reversals(const Sizes& tour) -> std::vector<Sizes> {
    std::vector<Sizes> out;
    Sizes turned = tour;
    for (std::size_t start = 0; start < tour.size(); ++start) {  // prices may differ with the direction
        for (std::size_t length = 2; length < tour.size(); ++length) {
            out.push_back(turned);
            std::ranges::reverse(std::span{out.back()}.first(length));
        }
        std::ranges::rotate(turned, std::next(turned.begin()));
    }
    return out;
}
auto moves(const Sizes& tour) -> std::vector<Sizes> {
    std::vector<Sizes> out;
    for (std::size_t start = 0; start < tour.size(); ++start) {
        Sizes turned = tour;
        std::ranges::rotate(turned, std::next(turned.begin(), static_cast<std::ptrdiff_t>(start)));
        for (std::size_t length = 1; length <= 3 && length < tour.size(); ++length) {
            for (std::size_t at = length; at <= tour.size(); ++at) {
                for (const bool flip : {false, true}) {
                    Sizes stretch(std::from_range, turned | std::views::take(length));
                    if (flip) {
                        std::ranges::reverse(stretch);
                    }
                    Sizes next(std::from_range, turned | std::views::take(at) | std::views::drop(length));
                    next.append_range(stretch);
                    next.append_range(turned | std::views::drop(at));
                    out.push_back(std::move(next));
                }
            }
        }
    }
    return out;
}
auto tours(std::int64_t n, const Longs& flat, bool symmetric, std::int64_t seed) -> fuzz::Verdict {
    const Table cost = prices(n, flat, symmetric);
    Rng rng = Rng::seeded(unsigned_of(seed));
    const auto random = permutation(n, rng);
    const Sizes start(random.begin(), random.end());
    const auto two = two_opt(cost, start);
    const auto moved = or_opt(cost, start);
    const auto near = nearest_neighbour(cost, start.front());
    const auto one = two_opt(cost, start, 1);
    if (!two || !moved || !near || !one || !is_tour(cost, *two) || !is_tour(cost, *moved) ||
        !is_tour(cost, *near) || !is_tour(cost, *one)) {
        return "not a tour of that cost";
    }
    if (std::max({two->cost, moved->cost, one->cost}) > price(cost, start)) {
        return "worse than the start";
    }
    if (one->local_optimum && one->cost != two->cost) {
        return "a local optimum that is not one";
    }
    const auto best_of = [&](const std::vector<Sizes>& all) {
        std::int64_t least = std::numeric_limits<std::int64_t>::max();
        for (const Sizes& t : all) {
            least = std::min(least, price(cost, t));
        }
        return least;
    };
    if (!two->local_optimum || best_of(reversals(two->tour)) < two->cost) {
        return "a reversal still helps";
    }
    if (!moved->local_optimum || best_of(moves(moved->tour)) < moved->cost) {
        return "a move still helps";
    }
    Sizes left(std::from_range, std::views::iota(std::size_t{0}, cost.size()));
    std::size_t at = near->tour.front();
    for (const std::size_t next : near->tour | std::views::drop(1)) {
        std::erase(left, at);
        if (std::ranges::any_of(left, [&](std::size_t j) { return cost[at][j] < cost[at][next]; })) {
            return "a nearer city was passed over";
        }
        at = next;
    }
    return holds(near->tour.front() == start.front(), "another first city");
}
auto ants(std::int64_t n, const Longs& flat, bool symmetric, std::int64_t seed) -> fuzz::Verdict {
    const Table cost = prices(n, flat, symmetric);
    const auto r = ant_colony_tour(cost, {.ants = 6, .rounds = 25, .nearness_power = 0.5, .seed = unsigned_of(seed)});
    if (!r || !is_tour(cost, *r) || r->cost > nearest_neighbour(cost)->cost) {
        return "not a tour, or worse than the nearest neighbour";
    }
    Sizes order(cost.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::int64_t least = price(cost, order);
    while (std::ranges::next_permutation(order).found) {
        least = std::min(least, price(cost, order));
    }
    // 150 walks among 6 cyclic orders cannot well miss one; among more they may.
    return holds(r->cost >= least && (n > 4 || r->cost == least), "the best of so few tours was missed");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::vectors_of;
    const auto seeds = integers(0, 1'000'000);
    const auto flags = fuzz::one_of(std::vector<bool>{false, true});
    const auto wild = fuzz::Arbitrary<std::int64_t>::make();
    const auto parameter = fuzz::mixed(fuzz::reals(0.0, 2.0), fuzz::any_real(), 0.3);
    const auto states = vectors_of(integers(0, 5), 0, 6);
    const auto candidate = [](std::int64_t method) {
        return [method](std::int64_t seed) {
            return run(method, seed, [seed](const CandidateState& s) { return rugged(seed, s); });
        };
    };
    const std::vector<RealInterval> box(3, {-2.0, 2.0});
    const std::vector<double> origin(3, 0.0);
    const RealCost cost = [](std::span<const double> x) { return waves(3, x); };
    return fuzz::Suite("metaheuristics_fuzz", 400)
        .function("simulated_annealing",
                  [](std::int64_t seed, double hot, double cold) {
                      return simulated_annealing([seed](const CandidateState& s) { return rugged(seed, s); },
                                                 changed, kStart, {.steps = 50, .hot = hot, .cold = cold});
                  },
                  seeds, parameter, parameter)
        .function("local_descent", candidate(1), seeds)
        .function("iterated_local_search", candidate(2), seeds)
        .function("variable_neighbourhood_search", candidate(3), seeds)
        .function("grasp", candidate(4), seeds)
        .function("genetic_algorithm", candidate(5), seeds)
        .function("uniform_crossover",
                  [](const Longs& a, const Longs& b) {
                      Rng rng = Rng::seeded(3);
                      return uniform_crossover(a, b, rng);
                  },
                  states, states)
        .function("order_crossover",
                  [](const Longs& a, const Longs& b) {
                      Rng rng = Rng::seeded(3);
                      return order_crossover(a, b, rng);
                  },
                  vectors_of(integers(0, 2), 0, 3), vectors_of(integers(0, 2), 0, 3))
        .function("differential_evolution",
                  [=](double weight, double crossover) {
                      return differential_evolution(cost, box, origin,
                                                    {.population = 6, .generations = 10, .weight = weight, .crossover = crossover});
                  },
                  parameter, fuzz::mixed(fuzz::reals(0, 1), fuzz::any_real(), 0.2))
        .function("particle_swarm",
                  [=](double inertia, double pull) {
                      return particle_swarm(cost, box, origin,
                                            {.particles = 6, .rounds = 10, .inertia = inertia, .own = pull, .social = pull});
                  },
                  parameter, parameter)
        .function("cma_es",
                  [=](double step, std::int64_t population) {
                      return cma_es(cost, box, origin,
                                    {.step = step, .population = unsigned_of(population), .generations = 20});
                  },
                  parameter, integers(0, 9))
        .function("cma_es_wild_box",
                  [=](double low, double high) {
                      return cma_es([](std::span<const double> x) { return x[0] > 0 ? 1.0 : 2.0; },
                                    std::vector<RealInterval>{{low, high}}, std::vector{low}, {.generations = 5});
                  },
                  fuzz::any_real(), fuzz::any_real())
        .function("nearest_neighbour",
                  [](std::int64_t n, const Longs& flat, std::int64_t from) {
                      return nearest_neighbour(prices(n, flat, false), unsigned_of(from));
                  },
                  integers(0, 5), vectors_of(wild, 25, 25), integers(0, 5))
        .function("two_opt",
                  [](std::int64_t n, const Longs& flat, const Longs& start) {
                      return two_opt(prices(n, flat, false), Sizes(start.begin(), start.end()));
                  },
                  integers(0, 3), vectors_of(wild, 9, 9), vectors_of(integers(0, 2), 0, 3))
        .function("or_opt",
                  [](std::int64_t n, const Longs& flat, const Longs& start) {
                      return or_opt(prices(n, flat, false), Sizes(start.begin(), start.end()));
                  },
                  integers(0, 3), vectors_of(wild, 9, 9), vectors_of(integers(0, 2), 0, 3))
        .function("ant_colony_tour",
                  [](std::int64_t n, const Longs& flat, double power) {
                      return ant_colony_tour(prices(n, flat, false), {.ants = 3, .rounds = 4, .trail_power = power});
                  },
                  integers(0, 5), vectors_of(wild, 25, 25), parameter)
        .law("keeps_the_best", keeps_the_best, integers(0, 5), seeds)
        .law("descends_to_the_bottom", descends_to_the_bottom, seeds)
        .law("cold_annealing_is_descent", cold_annealing_is_descent, seeds)
        .law("hot_annealing_wanders", hot_annealing_wanders, seeds)
        .law("crossed", crossed, integers(0, 7), seeds)
        .law("stays_in_the_box", stays_in_the_box, integers(0, 2), seeds,
             vectors_of(fuzz::mixed(fuzz::reals(0.0, 3.0), fuzz::reals(0.0, 0.0), 0.2), 1, 4))
        .law("finds_the_bottom", finds_the_bottom, integers(0, 2), vectors_of(fuzz::reals(0.0, 1.0), 3, 3))
        .law("tours", tours, integers(1, 8), vectors_of(integers(-5, 30), 64, 64), flags, seeds)
        .law("ants", ants, integers(1, 6), vectors_of(integers(0, 9), 36, 36), flags, seeds)
        .run();
}
