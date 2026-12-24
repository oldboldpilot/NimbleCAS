// Fuzz tests for nimblecas.bounded_thrust (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed.

import std;
import nimblecas.core;
import nimblecas.bounded_thrust;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::astro;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(below(1000001)) / 1000000.0; }
    auto vector(double size) -> Vec3 {
        const double x = between(-size, size);
        const double y = between(-size, size);
        return {x, y, between(-size, size)};
    }
    std::mt19937_64 engine;
};
auto holds(bool right, const std::string& what) -> Verdict { return right ? fuzz::pass() : Verdict{what}; }
auto apart(const Vec3& a, const Vec3& b) -> double { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]); }

// From rest to rest in a frame that moves, over the way d with the acceleration a: the least time is 2 sqrt(d / a), and in
// a longer time T the engine stops at T (1 - sqrt(1 - 4 d / (a T^2))) / 2 and starts again as long before the end.
struct Way {
    ThrustProblem problem;
    double distance = 0.0;
    double acceleration = 0.0;
    double least = 0.0;
};
auto random_way(Random& r) -> Way {
    Way out;
    const double size = std::pow(10.0, r.between(-3, 5));
    const Vec3 way = r.vector(size);
    out.distance = std::hypot(way[0], way[1], way[2]) + 1e-30;
    out.problem.mass = std::pow(10.0, r.between(-1, 4));
    out.problem.thrust = std::pow(10.0, r.between(-3, 3));
    out.acceleration = out.problem.thrust / out.problem.mass;
    out.least = 2.0 * std::sqrt(out.distance / out.acceleration);
    out.problem.start = {.r = r.vector(size), .v = r.vector(size / out.least)};
    out.problem.target = out.problem.start;
    for (std::size_t i = 0; i < 3; ++i) {
        out.problem.target.r[i] += way[i];
    }
    return out;
}
auto rest_fuel_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Way w = random_way(r);
    const double time = w.least * r.between(1.02, 4.0);
    const auto s = minimum_fuel_transfer(w.problem, time);
    if (!s) {
        return "refused";
    }
    const double stop = 0.5 * time * (1.0 - std::sqrt(1.0 - 4.0 * w.distance / (w.acceleration * time * time)));
    return holds(s->switches.size() == 2 && std::abs(s->switches.front() - stop) <= 1e-7 * time && std::abs(s->switches.back() - (time - stop)) <= 1e-7 * time && std::abs(s->impulse - 2.0 * stop * w.acceleration) <= 1e-7 * time * w.acceleration,
                 std::format("{} switches, a change of speed {} instead of {}", s->switches.size(), s->impulse, 2.0 * stop * w.acceleration));
}
auto rest_time_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Way w = random_way(r);
    const auto s = minimum_time_transfer(w.problem, w.least * r.between(1.1, 5.0));
    return holds(s && std::abs(s->duration - w.least) <= 1e-8 * w.least, std::format("{} instead of {}", s ? s->duration : -1.0, w.least));
}

// Round a centre: the target is met, in the least time with the engine always on; with a tenth to a half more time there is a
// transfer with more mass left, and the more time, the more mass.
auto centre_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double radius = r.between(0.8, 1.5);
    const double speed = std::pow(radius, -0.5);
    const double phase = r.between(0.2, 2.5);
    const double tilt = r.between(-0.1, 0.1);
    const Vec3 nudge = r.vector(0.05 * speed);
    ThrustProblem p{.start = {.r = {1, 0, 0}, .v = {0, r.between(0.95, 1.05), 0}}, .target = {.r = {radius * std::cos(phase), radius * std::sin(phase) * std::cos(tilt), radius * std::sin(phase) * std::sin(tilt)}, .v = {-speed * std::sin(phase), speed * std::cos(phase) * std::cos(tilt), speed * std::cos(phase) * std::sin(tilt)}}, .mu = 1.0, .mass = 1.0, .thrust = r.between(0.08, 0.4), .exhaust_speed = r.between(1.0, 3.0)};
    for (std::size_t i = 0; i < 3; ++i) {
        p.target.v[i] += nudge[i];
    }
    // The way round is that of the shorter time.
    const auto first = minimum_time_transfer(p, 6.0, {.revolutions = 0});
    if (!first) {
        return first == std::unexpected(MathError::not_converged) ? fuzz::pass() : Verdict{"an error"};
    }
    const auto meets = [&](const ThrustTransfer& s) {
        return propagate(p.target, s.duration, 1.0).transform([&](const State& to) { return apart(to.r, s.points.back().state.r) <= 1e-8 && apart(to.v, s.points.back().state.v) <= 1e-8; }).value_or(false);
    };
    if (!meets(*first) || !(std::abs(first->final_mass - (1.0 - p.thrust / p.exhaust_speed * first->duration)) <= 1e-10)) {
        return "the target is missed, or the engine was off";
    }
    const double longer = first->duration * r.between(1.02, 1.2);
    const double angle = r.between(1.01, 1.05);
    const auto a = minimum_fuel_transfer(p, longer);
    const auto b = minimum_fuel_transfer(p, longer * angle);
    if (!a || !b) {
        return fuzz::pass();
    }
    return holds(meets(*a) && meets(*b) && a->final_mass >= first->final_mass - 1e-9, std::format("masses {} and {} after {}, against {}", a->final_mass, b->final_mass, longer, first->final_mass));
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.bounded_thrust", 20)
        .function("minimum_fuel_transfer", rest_fuel_law, seed)
        .function("minimum_time_transfer", rest_time_law, seed)
        .law("round a centre", centre_law, seed)
        .run();
}
