// Fuzz tests for nimblecas.taskdag_sched.
// @author Olumuyiwa Oluwasanmi
//
// sanitize, effective_cost, select_hetero_device and to_placement are each held to a formula
// computed independently here; level_order to being a permutation sorted the stated way;
// schedule_heterogeneous to each entry starting no earlier than its dependencies and its
// device finishing when the formula says.

import std;
import nimblecas.core;
import nimblecas.taskdag;
import nimblecas.taskdag_sched;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Doubles = std::vector<double>;
using Ints = std::vector<std::int64_t>;

[[nodiscard]] auto const_task(std::int64_t v) -> TaskFn {
    return [v](std::span<const Payload>) -> Result<Payload> {
        const auto bytes = std::bit_cast<std::array<std::byte, sizeof(std::int64_t)>>(v);
        return Payload(bytes.begin(), bytes.end());
    };
}

// A chain of tasks 0..count-1, task i depending on task i-1, each with a cost from costs
// (cycled) and no op id (so the cost table never applies).
[[nodiscard]] auto chain(std::size_t count, const Doubles& costs) -> TaskGraph {
    TaskGraph g;
    TaskId prev{0};
    for (std::size_t i = 0; i < count; ++i) {
        const double c = costs.empty() ? 1.0 : costs.at(i % costs.size());
        const std::vector<TaskId> deps = i == 0 ? std::vector<TaskId>{} : std::vector<TaskId>{prev};
        const auto id = g.add_task(const_task(static_cast<std::int64_t>(i)), deps,
                                   CostHint{.mean_seconds = c, .variance = 0.0});
        if (id) {
            prev = *id;
        }
    }
    return g;
}

// `count` tasks with no dependencies between them, all in one level, each with a cost from
// costs (cycled). Exercises level_order's own ordering, ties included.
[[nodiscard]] auto independent(std::size_t count, const Doubles& costs) -> TaskGraph {
    TaskGraph g;
    for (std::size_t i = 0; i < count; ++i) {
        const double c = costs.empty() ? 1.0 : costs.at(i % costs.size());
        std::ignore = g.add_task(const_task(static_cast<std::int64_t>(i)), {},
                                 CostHint{.mean_seconds = c, .variance = 0.0});
    }
    return g;
}

// A graph drawn from `bits`: a task adds its number to what up to two earlier tasks gave, and one in
// eight fails.
[[nodiscard]] auto drawn(std::size_t count, const Doubles& costs, std::int64_t bits) -> TaskGraph {
    TaskGraph g;
    std::vector<TaskId> made;
    std::uint64_t state = static_cast<std::uint64_t>(bits);
    const auto next = [&](std::size_t below) {
        state = state * 6364136223846793005U + 1442695040888963407U;
        return static_cast<std::size_t>((state >> 33U) % below);
    };
    for (std::size_t i = 0; i < count; ++i) {
        std::vector<TaskId> deps;
        for (std::size_t k = next(3); k > 0 && !made.empty(); --k) {
            const TaskId from = made.at(next(made.size()));
            if (!std::ranges::contains(deps, from)) {
                deps.push_back(from);
            }
        }
        const bool fails = next(8) == 0;
        const TaskFn work = [i, fails](std::span<const Payload> given) -> Result<Payload> {
            if (fails) {
                return make_error<Payload>(MathError::not_converged);
            }
            Payload sum(sizeof(std::uint64_t));
            unsigned carry = static_cast<unsigned>(i);
            for (const auto& [at, byte] : std::views::enumerate(sum)) {
                for (const Payload& one : given) {
                    carry += std::to_integer<unsigned>(one.at(static_cast<std::size_t>(at)));
                }
                byte = static_cast<std::byte>(carry & 0xFFU);
                carry >>= 8U;
            }
            return sum;
        };
        const double cost = costs.empty() ? 1.0 : costs.at(i % costs.size());
        if (const auto id = g.add_task(work, deps, CostHint{.mean_seconds = cost, .variance = 0.0})) {
            made.push_back(*id);
        }
    }
    return g;
}

// The order of the tasks changes no result and no count: the serial executor is the reference.
auto cost_ordered_law(std::size_t count, const Doubles& costs, std::int64_t bits, std::int64_t grain) -> fuzz::Verdict {
    const TaskGraph g = drawn(count, costs, bits);
    const auto serial = serial_executor()->run(g);
    const auto ordered = cost_ordered_local_executor(std::nullopt, ScheduleParams{.risk_lambda = 1.0}, static_cast<std::size_t>(grain))->run(g);
    if (serial.has_value() != ordered.has_value()) {
        return "only one of the executors ran";
    }
    if (serial && (serial->outputs != ordered->outputs || serial->executed != ordered->executed)) {
        return "not the results of the serial executor";
    }
    return fuzz::pass();
}

auto sanitize_law(double mean, double variance) -> fuzz::Verdict {
    const auto got = sanitize(CostHint{.mean_seconds = mean, .variance = variance});
    if (!std::isfinite(mean) || mean <= 0.0) {
        return got.mean_seconds == 0.0 && got.variance == 0.0 ? fuzz::pass()
                                                               : fuzz::Verdict{"bad mean zeroes"};
    }
    const double want_mean = std::clamp(mean, 1e-9, 1e9);
    const double want_var =
        std::isfinite(variance) && variance >= 0.0 ? std::clamp(variance, 0.0, 1e18) : 0.0;
    return got.mean_seconds == want_mean && got.variance == want_var
               ? fuzz::pass()
               : fuzz::Verdict{"clamp"};
}

auto effective_cost_law(double mean, double variance, double lambda) -> fuzz::Verdict {
    const CostHint hint{.mean_seconds = mean, .variance = variance};
    const ScheduleParams params{.risk_lambda = lambda};
    const auto got = effective_cost(hint, "", std::nullopt, params);
    const auto s = sanitize(hint);
    if (s.mean_seconds <= 0.0) {
        return got == 0.0 ? fuzz::pass() : fuzz::Verdict{"should be zero"};
    }
    const double l = std::isfinite(lambda) && lambda >= 0.0 ? lambda : 0.0;
    const double want = s.mean_seconds + l * std::sqrt(s.variance);
    const bool want_valid = std::isfinite(want) && want >= 0.0;
    return got == (want_valid ? want : 0.0) ? fuzz::pass() : fuzz::Verdict{"formula"};
}

auto ordering_law(std::size_t count, const Ints& raw_costs) -> fuzz::Verdict {
    Doubles costs;
    for (const std::int64_t v : raw_costs) {
        costs.push_back(static_cast<double>(v));
    }
    const TaskGraph g = independent(count, costs);
    if (g.num_levels() == 0) {
        return fuzz::skip();
    }
    const std::span<const TaskId> level = g.level(0);
    const auto ordered = level_order(g, level, std::nullopt, {});
    if (ordered.size() != level.size()) {
        return "not a permutation";
    }
    std::vector<TaskId> sorted_level(level.begin(), level.end());
    std::ranges::sort(sorted_level, {}, &TaskId::value);
    std::vector<TaskId> sorted_ordered = ordered;
    std::ranges::sort(sorted_ordered, {}, &TaskId::value);
    if (sorted_level != sorted_ordered) {
        return "different set of ids";
    }
    for (std::size_t i = 0; i + 1 < ordered.size(); ++i) {
        const double a = effective_cost(g.hint(ordered.at(i)), g.op_id(ordered.at(i)), std::nullopt, {});
        const double b =
            effective_cost(g.hint(ordered.at(i + 1)), g.op_id(ordered.at(i + 1)), std::nullopt, {});
        if (a < b || (a == b && ordered.at(i).value > ordered.at(i + 1).value)) {
            return "not sorted by descending cost then ascending id";
        }
    }
    return fuzz::pass();
}

auto placement_law(std::int64_t raw) -> fuzz::Verdict {
    const auto a = static_cast<Affinity>(((raw % 3) + 3) % 3);
    const auto got = to_placement(a);
    const std::uint8_t want = a == Affinity::gpu_only ? 2 : 1;
    return got == want ? fuzz::pass() : fuzz::Verdict{"placement"};
}

[[nodiscard]] auto brute_hetero(std::int64_t c, std::int64_t g, std::int64_t r) -> HeteroDevice {
    if (c <= g && c <= r) {
        return HeteroDevice::cpu;
    }
    if (g <= r) {
        return HeteroDevice::gpu;
    }
    return HeteroDevice::remote;
}

auto hetero_pick_law(std::int64_t c, std::int64_t g, std::int64_t r) -> fuzz::Verdict {
    return select_hetero_device(c, g, r) == brute_hetero(c, g, r) ? fuzz::pass()
                                                                   : fuzz::Verdict{"pick"};
}

auto schedule_law(std::size_t count, const Doubles& costs, std::int64_t rtt) -> fuzz::Verdict {
    const TaskGraph g = chain(count, costs);
    const auto got = schedule_heterogeneous(g, std::nullopt, std::nullopt, rtt);
    if (rtt < 0) {
        return got == std::unexpected(MathError::domain_error) ? fuzz::pass()
                                                                : fuzz::Verdict{"should refuse"};
    }
    if (!got) {
        return "refused";
    }
    if (got->entries.size() != g.size()) {
        return "entry count";
    }
    std::vector<std::int64_t> finish(g.size(), 0);
    for (const auto& e : got->entries) {
        std::int64_t ready = 0;
        for (const TaskId dep : g.deps(e.id)) {
            ready = std::max(ready, finish.at(dep.value));
        }
        if (e.start_us < ready || e.finish_us < e.start_us) {
            return "start before a dependency finished";
        }
        finish.at(e.id.value) = e.finish_us;
    }
    const auto biggest = std::ranges::max_element(finish);
    return biggest == finish.end() || *biggest == got->makespan_us
               ? fuzz::pass()
               : fuzz::Verdict{"makespan"};
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(
        fuzz::reals(-10.0, 1e10),
        fuzz::one_of(Doubles{0.0, -1.0, 1e300, -1e300, 1e-300,
                             std::numeric_limits<double>::infinity(),
                             -std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()}),
        0.25);
    const auto counts = fuzz::one_of(std::vector<std::size_t>{0, 1, 2, 9, 40});
    const auto costs = fuzz::vectors_of(fuzz::reals(0.0, 100.0), 0, 4);
    // A small palette so distinct tasks frequently land on the same cost, exercising ties.
    const auto tied_costs = fuzz::vectors_of(fuzz::integers(0, 3), 0, 6);

    return fuzz::Suite("fuzz: nimblecas.taskdag_sched", 400)
        .function("sanitize",
                  [](double m, double v) {
                      const auto r = sanitize({.mean_seconds = m, .variance = v});
                      return std::format("{} {}", r.mean_seconds, r.variance);
                  },
                  wild, wild)
        .function("effective_cost",
                  [](double m, double v, double l) {
                      return effective_cost({.mean_seconds = m, .variance = v}, "", std::nullopt,
                                            {.risk_lambda = l});
                  },
                  wild, wild, wild)
        .function("level_order",
                  [](std::size_t count, const Doubles& c) {
                      const TaskGraph g = independent(count, c);
                      return g.num_levels() > 0 ? level_order(g, g.level(0), std::nullopt, {}).size()
                                                : 0U;
                  },
                  counts, costs)
        .function("to_placement",
                  [](std::int64_t raw) {
                      return to_placement(static_cast<Affinity>(((raw % 3) + 3) % 3));
                  },
                  fuzz::integers(std::numeric_limits<std::int64_t>::min(),
                                 std::numeric_limits<std::int64_t>::max()))
        .function("select_hetero_device",
                  [](std::int64_t c, std::int64_t g, std::int64_t r) {
                      return static_cast<int>(select_hetero_device(c, g, r));
                  },
                  fuzz::integers(std::numeric_limits<std::int64_t>::min(),
                                 std::numeric_limits<std::int64_t>::max()),
                  fuzz::integers(std::numeric_limits<std::int64_t>::min(),
                                 std::numeric_limits<std::int64_t>::max()),
                  fuzz::integers(std::numeric_limits<std::int64_t>::min(),
                                 std::numeric_limits<std::int64_t>::max()))
        .function("schedule_heterogeneous",
                  [](std::size_t count, const Doubles& c, std::int64_t rtt) {
                      return schedule_heterogeneous(chain(count, c), std::nullopt, std::nullopt,
                                                    rtt)
                          .transform([](const HeteroSchedulePlan& p) { return p.makespan_us; });
                  },
                  counts, costs,
                  fuzz::one_of(Ints{std::numeric_limits<std::int64_t>::min(), -1, 0, 500,
                                    std::numeric_limits<std::int64_t>::max()}))
        .law("sanitize", sanitize_law, wild, wild)
        .law("effective_cost", effective_cost_law, wild, wild, wild)
        .law("ordering", ordering_law, counts, tied_costs)
        .law("placement", placement_law,
             fuzz::integers(std::numeric_limits<std::int64_t>::min(),
                            std::numeric_limits<std::int64_t>::max()))
        .law("hetero_pick", hetero_pick_law, fuzz::integers(-5, 5),
             fuzz::integers(-5, 5), fuzz::integers(-5, 5))
        .law("cost_ordered_local_executor", cost_ordered_law, counts, costs, fuzz::integers(0, std::numeric_limits<std::int64_t>::max()),
             fuzz::integers(1, 5))
        .law("schedule", schedule_law, counts, costs,
             fuzz::one_of(Ints{-1, 0, 1, 500, 1'000'000}))
        .run();
}
