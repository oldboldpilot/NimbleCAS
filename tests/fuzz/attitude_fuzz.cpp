// Fuzz tests for nimblecas.attitude (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed.

import std;
import nimblecas.core;
import nimblecas.attitude;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::astro;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(below(1000001)) / 1000000.0; }
    // Box and Muller's normal numbers.
    auto normal() -> double {
        const double u = (static_cast<double>(below(1ULL << 52U)) + 1.0) / 4503599627370497.0;
        return std::sqrt(-2.0 * std::log(u)) * std::cos(2.0 * std::numbers::pi * static_cast<double>(below(1ULL << 52U)) / 4503599627370496.0);
    }
    auto vector(double size) -> Vec3 {
        const double x = between(-size, size);
        const double y = between(-size, size);
        return {x, y, between(-size, size)};
    }
    // Of any direction and a length of 1.
    auto direction() -> Vec3 {
        const double x = normal();
        const double y = normal();
        const double z = normal();
        const double l = std::hypot(x, y, z) + 1e-300;
        return {x / l, y / l, z / l};
    }
    auto attitude() -> Attitude { return Attitude::about(direction(), between(0.0, 3.14)).value_or(Attitude{}); }
    std::mt19937_64 engine;
};

auto seen(const Attitude& q, const Vec3& reference) -> Vec3 { return q.to_body(reference); }
auto length(const Vec3& v) -> double { return std::hypot(v[0], v[1], v[2]); }
auto cross(const Vec3& a, const Vec3& b) -> Vec3 { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
auto holds(bool right, const std::string& what) -> Verdict { return right ? fuzz::pass() : Verdict{what}; }

// The form v' p^-1 v for a positive definite p of order 3, by Cramer's rule.
auto over(const Matrix3& p, const Vec3& v) -> double {
    const std::array<Vec3, 3> minors{cross(p[1], p[2]), cross(p[2], p[0]), cross(p[0], p[1])};
    const double det = p[0][0] * minors[0][0] + p[0][1] * minors[0][1] + p[0][2] * minors[0][2];
    double sum = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            sum += v[i] * minors[i][j] * v[j] / det;
        }
    }
    return sum;
}

// Turning back by the rotation found gives the first attitude.
auto rotation_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Attitude from = r.attitude();
    const Vec3 axis = r.direction();
    const double angle = r.below(3) == 0 ? std::pow(10.0, r.between(-12, 0)) : r.between(0, 3.14159);
    const Attitude to = from.turned({angle * axis[0], angle * axis[1], angle * axis[2]});
    const auto [w, x, y, z] = to.quaternion();
    const double factor = r.below(2) == 0 ? 2.0 : -0.5;
    const auto same = Attitude::make(factor * w, factor * x, factor * y, factor * z);
    const auto back = Attitude::from_matrix(to.matrix());
    const auto about = Attitude::about(axis, angle);
    if (!same || !back || !about || !(length(back->rotation_to(to)) <= 2e-15) || !(length(about->rotation_to(Attitude{}.turned({angle * axis[0], angle * axis[1], angle * axis[2]}))) <= 2e-15)) {
        return "the matrix, the quaternion or the axis and angle give another attitude";
    }
    const Vec3 v = r.direction();
    const Vec3 round = to.to_body(to.to_reference(v));
    if (!(length({round[0] - v[0], round[1] - v[1], round[2] - v[2]}) <= 2e-15)) {
        return "to the reference frame and back";
    }
    const Vec3 phi = from.rotation_to(*same);
    // The angle is known to rounding, so a small one is not known to all its digits.
    const Vec3 off{phi[0] - angle * axis[0], phi[1] - angle * axis[1], phi[2] - angle * axis[2]};
    return holds(length(off) <= 2e-15, std::format("off by {} at the angle {}", length(off), angle));
}

// The attitude from exact directions, whatever their lengths and sigmas.
auto exact_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Attitude q = r.attitude();
    std::vector<DirectionPair> all;
    const std::size_t n = 2 + r.below(4);
    double apart = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        const Vec3 d = r.direction();
        const double size = std::pow(10.0, r.between(-100, 100));
        const Vec3 body = seen(q, d);
        all.push_back({.body = {size * body[0], size * body[1], size * body[2]}, .reference = d, .sigma = std::pow(10.0, r.between(-6, 0))});
        apart = std::max(apart, length(cross(d, all.front().reference)));
    }
    if (apart < 1e-3) {
        return fuzz::pass();
    }
    // The misfit at the true attitude is that of rounding, and the best attitude has no more: its error counts by the
    // information that the directions give.
    double rounding = 0.0;
    for (const DirectionPair& d : all) {
        rounding += std::pow(1e-15 / d.sigma, 2.0);
    }
    const auto fix = attitude_from_directions(all);
    const double error = fix.transform([&](const AttitudeFix& f) { return over(f.covariance, q.rotation_to(f.attitude)); }).value_or(1e30);
    return holds(error <= 10.0 * rounding, std::format("an error {} for a rounding {}", error, rounding));
}
auto triad_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Attitude q = r.attitude();
    const Vec3 a = r.direction();
    const Vec3 b = r.direction();
    const double apart = length(cross(a, b));
    if (apart < 1e-6) {
        return fuzz::pass();
    }
    // The second direction moved towards the first: the plane is the same.
    const double shift = r.between(0, 2);
    const Vec3 sb = seen(q, {b[0] + shift * a[0], b[1] + shift * a[1], b[2] + shift * a[2]});
    const double error = triad({.body = seen(q, a), .reference = a}, {.body = sb, .reference = b}).transform([&](const Attitude& have) { return length(q.rotation_to(have)); }).value_or(1e9);
    return holds(error <= 1e-14 / apart, std::format("off by {} with directions {} apart", error, apart));
}

// Measurements with normal errors: the error of the attitude over its covariance has the mean 3 and the misfit the
// mean 2 n - 3. Over 200 draws these means scatter with sqrt(6 / 200) and sqrt((4 n - 6) / 200).
auto noise_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Attitude q = r.attitude();
    const std::size_t n = 2 + r.below(4);
    std::vector<DirectionPair> exact;
    double apart = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        const Vec3 d = r.direction();
        exact.push_back({.body = seen(q, d), .reference = d, .sigma = r.between(1e-5, 1e-4)});
        apart = std::max(apart, length(cross(d, exact.front().reference)));
    }
    if (apart < 0.1) {
        return fuzz::pass();
    }
    double error = 0.0;
    double misfit = 0.0;
    constexpr int kDraws = 200;
    for (int draw = 0; draw < kDraws; ++draw) {
        std::vector<DirectionPair> noisy = exact;
        for (DirectionPair& d : noisy) {
            const Vec3 push{d.sigma * r.normal(), d.sigma * r.normal(), d.sigma * r.normal()};
            const Vec3 across = cross(push, d.body);
            d.body = {d.body[0] + across[0], d.body[1] + across[1], d.body[2] + across[2]};
        }
        const auto fix = attitude_from_directions(noisy);
        if (!fix) {
            return "refused";
        }
        error += over(fix->covariance, q.rotation_to(fix->attitude)) / kDraws;
        misfit += fix->misfit / kDraws;
    }
    const double expected = 2.0 * static_cast<double>(n) - 3.0;
    return holds(std::abs(error - 3.0) <= 6.0 * std::sqrt(6.0 / kDraws) && std::abs(misfit - expected) <= 6.0 * std::sqrt(2.0 * expected / kDraws), std::format("means {} for 3 and {} for {}", error, misfit, expected));
}

// 60 runs of a filter whose noise is as it is told: the error of the attitude over its covariance has the mean 3.
auto filter_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const GyroErrors errors{.angle_walk = r.between(0.5, 5) * 1e-5, .bias_walk = r.between(0.5, 5) * 1e-6};
    const Vec3 rate = r.vector(0.05);
    const double sigma = r.between(1e-5, 1e-3);
    const double first = 1e-3;
    const double drift = 1e-4;
    Covariance6 start{};
    for (std::size_t i = 0; i < 6; ++i) {
        start[i][i] = i < 3 ? first * first : drift * drift;
    }
    double mean = 0.0;
    double surprise = 0.0;
    constexpr int kRuns = 60;
    constexpr int kSteps = 12;
    for (int run = 0; run < kRuns; ++run) {
        const auto draw = [&](double size) {
            const double x = r.normal();
            const double y = r.normal();
            return Vec3{size * x, size * y, size * r.normal()};
        };
        const Attitude guess = r.attitude();
        Attitude truth = guess.turned(draw(first));
        Vec3 bias = draw(drift);
        auto made = AttitudeFilter::make(guess, {}, start, errors);
        if (!made) {
            return "refused";
        }
        AttitudeFilter f = *made;
        for (int k = 0; k < kSteps; ++k) {
            // Over one time unit the bias walks: its mean over the step and its end are correlated as in the law of Farrenkopf.
            const Vec3 one = draw(errors.bias_walk);
            const Vec3 two = draw(errors.bias_walk / std::sqrt(12.0));
            const Vec3 walk = draw(errors.angle_walk);
            Vec3 measured{};
            for (std::size_t i = 0; i < 3; ++i) {
                measured[i] = rate[i] + bias[i] + 0.5 * one[i] + two[i] + walk[i];
                bias[i] += one[i];
            }
            truth = truth.turned(rate);
            const Vec3 star = r.direction();
            const Vec3 body = seen(truth, star);
            const Vec3 across = cross(draw(sigma), body);
            const auto taken = f.turn(measured, 1.0).and_then([&] { return f.observe({.body = {body[0] + across[0], body[1] + across[1], body[2] + across[2]}, .reference = star, .sigma = sigma}); });
            if (!taken) {
                return "a step is refused";
            }
            surprise += *taken / (kRuns * kSteps);
        }
        Matrix3 p{};
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                p[i][j] = f.covariance()[i][j];
            }
        }
        mean += over(p, f.attitude().rotation_to(truth)) / kRuns;
    }
    return holds(std::abs(mean - 3.0) <= 6.0 * std::sqrt(6.0 / kRuns) && std::abs(surprise - 2.0) <= 6.0 * std::sqrt(4.0 / (kRuns * kSteps)), std::format("means {} for 3 and {} for 2", mean, surprise));
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.attitude", 60)
        .function("Attitude::make", rotation_law, seed)
        .function("Attitude::about", rotation_law, seed)
        .function("Attitude::from_matrix", rotation_law, seed)
        .function("Attitude::matrix", rotation_law, seed)
        .function("Attitude::quaternion", rotation_law, seed)
        .function("Attitude::to_reference", rotation_law, seed)
        .function("Attitude::to_body", rotation_law, seed)
        .function("Attitude::turned", rotation_law, seed)
        .function("Attitude::rotation_to", rotation_law, seed)
        .function("triad", triad_law, seed)
        .function("attitude_from_directions", exact_law, seed)
        .law("the covariance of the attitude", noise_law, seed)
        .function("AttitudeFilter::make", filter_law, seed)
        .function("AttitudeFilter::turn", filter_law, seed)
        .function("AttitudeFilter::observe", filter_law, seed)
        .function("AttitudeFilter::attitude", filter_law, seed)
        .function("AttitudeFilter::bias", filter_law, seed)
        .function("AttitudeFilter::covariance", filter_law, seed)
        .run();
}
