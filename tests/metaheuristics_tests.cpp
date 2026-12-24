// Known answers for nimblecas.metaheuristics. The methods promise no optimum, so these are small
// problems whose optimum is known (by hand; TSPLIB burma14 has optimum 3323; the minima of the
// sphere and Rosenbrock functions) and fixed seeds with which it is reached.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.metaheuristics;
import nimblecas.rng;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Longs = std::vector<std::int64_t>;
constexpr double kInf = std::numeric_limits<double>::infinity();

template <class T>
auto refused(const Result<T>& r, MathError error) -> bool {
    return !r && r.error() == error;
}

// Order 12 jobs by p / w to minimize the weighted sum of completion times (Smith's rule).
const Longs kTime{3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8};
const Longs kWeight{2, 7, 1, 8, 2, 8, 1, 8, 2, 8, 4, 5};
auto schedule_cost(const CandidateState& order) -> double {
    std::int64_t now = 0;
    std::int64_t total = 0;
    for (const std::int64_t j : order) {
        now += kTime[static_cast<std::size_t>(j)];
        total += now * kWeight[static_cast<std::size_t>(j)];
    }
    return static_cast<double>(total);
}
auto smith() -> double {
    CandidateState order(12);
    std::iota(order.begin(), order.end(), 0);
    std::ranges::sort(order, {}, [](std::int64_t j) {
        return static_cast<double>(kTime[static_cast<std::size_t>(j)]) /
               static_cast<double>(kWeight[static_cast<std::size_t>(j)]);
    });
    return schedule_cost(order);
}
auto swapped(const CandidateState& s, Rng& rng) -> CandidateState {
    CandidateState next = s;
    const auto i = static_cast<std::size_t>(rng.next_u64() % s.size());
    const auto j = static_cast<std::size_t>(rng.next_u64() % s.size());
    std::swap(next[i], next[j]);
    return next;
}
auto all_swaps(const CandidateState& s) -> std::vector<CandidateState> {
    std::vector<CandidateState> out;
    for (std::size_t i = 0; i < s.size(); ++i) {
        for (std::size_t j = i + 1; j < s.size(); ++j) {
            out.push_back(s);
            std::swap(out.back()[i], out.back()[j]);
        }
    }
    return out;
}

auto candidates(TestContext& t) -> void {
    CandidateState start(12);
    std::iota(start.begin(), start.end(), 0);
    const double best = smith();
    const auto reaches = [&](const Result<CandidateResult>& r, std::string_view what) {
        t.expect(r && r->cost == best && schedule_cost(r->state) == best, what);
    };
    reaches(simulated_annealing(schedule_cost, swapped, start, {.steps = 30'000, .hot = 200.0, .cold = 0.5}),
            "simulated annealing");
    reaches(local_descent(schedule_cost, all_swaps, start), "descent: swaps suffice here");
    reaches(iterated_local_search(schedule_cost, all_swaps, swapped, start, 5), "iterated local search");
    const std::array<CandidateMove, 2> shakes{
        swapped, [](const CandidateState& s, Rng& rng) { return swapped(swapped(s, rng), rng); }};
    reaches(variable_neighbourhood_search(schedule_cost, shakes, all_swaps, start, 5),
            "variable neighbourhood search");
    const auto shuffle = [&](Rng& rng) {
        CandidateState s = start;
        for (int i = 0; i < 30; ++i) {
            s = swapped(s, rng);
        }
        return s;
    };
    reaches(grasp(schedule_cost, shuffle, all_swaps, 5), "GRASP");
    reaches(genetic_algorithm(schedule_cost, order_crossover, swapped, start,
                              {.generations = 300, .mutation_rate = 0.5}),
            "genetic algorithm");

    t.expect(refused(simulated_annealing(schedule_cost, swapped, start, {.hot = 1.0, .cold = 2.0}),
                     MathError::domain_error),
             "colder at the start");
    t.expect(refused(local_descent([](const CandidateState&) { return std::nan(""); }, all_swaps, start),
                     MathError::domain_error),
             "a cost that is no number");
    t.expect(refused(local_descent([](const CandidateState&) { return kInf; }, all_swaps, start),
                     MathError::domain_error),
             "a start that is not allowed");
    Rng rng = Rng::seeded(1);
    t.expect(refused(order_crossover({1, 2}, {1, 3}, rng), MathError::domain_error), "other values");
    t.expect(refused(uniform_crossover({1, 2}, {1}, rng), MathError::domain_error), "other lengths");
}

auto sphere(std::span<const double> x) -> double {
    double sum = 0.0;
    for (const double v : x) {
        sum += (v - 1.0) * (v - 1.0);
    }
    return sum;
}
auto rosenbrock(std::span<const double> x) -> double {
    double sum = 0.0;
    for (const auto [a, b] : x | std::views::adjacent<2>) {
        sum += 100.0 * (b - a * a) * (b - a * a) + (1.0 - a) * (1.0 - a);
    }
    return sum;
}
auto rastrigin(std::span<const double> x) -> double {
    double sum = 0.0;
    for (const double v : x) {
        sum += v * v - 10.0 * std::cos(2.0 * std::numbers::pi * v) + 10.0;
    }
    return sum;
}

auto boxes(TestContext& t) -> void {
    const std::vector<RealInterval> box(4, {-5.0, 5.0});
    const std::vector<double> start{-3.0, 4.0, 2.0, -1.0};
    const auto small = [&](const Result<RealResult>& r, double tolerance, std::string_view what) {
        t.expect(r && r->cost < tolerance, what);
    };
    small(differential_evolution(sphere, box, start), 1e-12, "differential evolution, sphere");
    small(particle_swarm(sphere, box, start), 1e-12, "particle swarm, sphere");
    small(cma_es(sphere, box, start), 1e-12, "CMA-ES, sphere");
    small(cma_es(rosenbrock, box, start), 1e-12, "CMA-ES, Rosenbrock");
    small(differential_evolution(rosenbrock, box, start, {.generations = 1500}), 1e-8,
          "differential evolution, Rosenbrock");
    small(differential_evolution(rastrigin, box, start), 1e-8, "differential evolution, Rastrigin");
    // The minimum on the boundary: x = 1 is outside, so 0 is best in each coordinate.
    const std::vector<RealInterval> left(3, {-2.0, 0.0});
    const std::vector<double> inside(3, -1.0);
    for (const auto& r : {differential_evolution(sphere, left, inside), particle_swarm(sphere, left, inside),
                          cma_es(sphere, left, inside)}) {
        t.expect(r && std::abs(r->cost - 3.0) < 1e-9, "a minimum on the boundary");
    }
    // Found by fuzzing: from a corner, with the minimum near other walls, all three methods used
    // to come to rest on a wall.
    const std::vector<RealInterval> unit(3, {0.0, 1.0});
    const std::vector<double> corner{1.0, 0.0, 0.0};
    for (const std::vector<double>& where : {std::vector{0.0, 0.09, 0.0}, std::vector{0.9987, 1.0, 0.0101},
                                             std::vector{1.0, 0.055, 0.0}, std::vector{0.0013, 0.0, 0.9899}}) {
        const auto bowl = [&](std::span<const double> x) {
            double sum = 0.0;
            for (const auto& [a, b] : std::views::zip(x, where)) {
                sum += (a - b) * (a - b);
            }
            return sum;
        };
        const std::vector<double> opposite{0.0, 1.0, 1.0};
        for (const std::vector<double>& from : {corner, opposite}) {
            small(differential_evolution(bowl, unit, from), 1e-6, "differential evolution near a wall");
            small(particle_swarm(bowl, unit, from), 1e-6, "particle swarm near a wall");
            small(cma_es(bowl, unit, from), 1e-6, "CMA-ES near a wall");
        }
    }
    t.expect(refused(cma_es(sphere, left, start), MathError::domain_error), "the wrong dimension");
    t.expect(refused(particle_swarm(sphere, left, std::vector{1.0, 0.0, 0.0}), MathError::domain_error),
             "a start outside");
    t.expect(refused(differential_evolution(sphere, left, inside, {.population = 3}), MathError::domain_error),
             "three members");
}

auto burma14() -> std::vector<Longs> {
    constexpr std::array<std::pair<double, double>, 14> kPlaces{
        {{16.47, 96.10}, {16.47, 94.44}, {20.09, 92.54}, {22.39, 93.37}, {25.23, 97.24}, {22.00, 96.05},
         {20.47, 97.02}, {17.20, 96.29}, {16.30, 97.38}, {14.05, 98.12}, {16.53, 97.38}, {21.52, 95.59},
         {19.41, 97.13}, {20.09, 94.55}}};
    const auto radians = [](double x) {  // TSPLIB's geographical coordinates, degrees.minutes
        const double degrees = std::trunc(x);
        return 3.141592 * (degrees + 5.0 * (x - degrees) / 3.0) / 180.0;
    };
    std::vector<Longs> cost;
    for (const auto& [x1, y1] : kPlaces) {
        cost.emplace_back();
        for (const auto& [x2, y2] : kPlaces) {
            const double q1 = std::cos(radians(y1) - radians(y2));
            const double q2 = std::cos(radians(x1) - radians(x2));
            const double q3 = std::cos(radians(x1) + radians(x2));
            cost.back().push_back(static_cast<std::int64_t>(
                6378.388 * std::acos(0.5 * ((1.0 + q1) * q2 - (1.0 - q1) * q3)) + 1.0));
        }
    }
    return cost;
}

auto tours(TestContext& t) -> void {
    const auto cost = burma14();
    t.with(nearest_neighbour(cost), "nearest_neighbour gives a value", [&](const auto& near) {
        t.expect(near.cost >= 3323, "no tour is shorter than the best");
        t.with(two_opt(cost, near.tour), "two_opt gives a value", [&](const auto& two) {
            t.with(or_opt(cost, two.tour), "or_opt gives a value", [&](const auto& both) {
                t.expect(two.cost <= near.cost && both.cost <= two.cost && two.local_optimum, "each step helps");
            });
        });
    });
    t.with(ant_colony_tour(cost), "ant_colony_tour gives a value", [&](const auto& value) {
        t.expect_eq(value.cost, 3323, "the ants find the best tour");
    });
    // A square visited crosswise: 2-opt uncrosses it.
    const std::vector<Longs> square{{0, 10, 14, 10}, {10, 0, 10, 14}, {14, 10, 0, 10}, {10, 14, 10, 0}};
    t.with(two_opt(square, std::vector<std::size_t>{0, 2, 1, 3}), "two_opt gives a value", [&](const auto& value) {
        t.expect_eq(value.cost, 40, "uncrossed");
    });
    t.expect_that(two_opt(square, std::vector<std::size_t>{0, 2, 1, 3}, 0), [&](const auto& value) { return !value.local_optimum; }, "no move allowed");
    // Prices that differ with the direction: here only a stretch that contains city 0 helps.
    const std::vector<Longs> streets{{0, 5, 1, 3}, {7, 0, 5, 7}, {2, 8, 0, 4}, {4, 2, 9, 0}};
    t.with(two_opt(streets, std::vector<std::size_t>{0, 1, 2, 3}), "two_opt gives a value", [&](const auto& turned) {  // costs 18
        t.expect(turned.local_optimum && turned.cost == 12, "a stretch around the start");
    });
    t.expect(refused(two_opt(square, std::vector<std::size_t>{0, 1, 2}), MathError::domain_error), "a city short");
    t.expect(refused(nearest_neighbour(square, 4), MathError::domain_error), "no such city");
    const std::vector<Longs> huge{{0, std::numeric_limits<std::int64_t>::max()}, {0, 0}};
    t.expect(refused(nearest_neighbour(huge), MathError::overflow), "too expensive");
}

}  // namespace

auto main() -> int {
    return TestSuite("metaheuristics")
        .test("candidates", candidates)
        .test("boxes", boxes)
        .test("tours", tours)
        .run();
}
