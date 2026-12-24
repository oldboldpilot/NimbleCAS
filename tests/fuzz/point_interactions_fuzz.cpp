// Fuzz tests for nimblecas.point_interactions (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Green functions obey the condition at each center, the identity of the resolvents and symmetry; scattering keeps the probability; the matrix T has a pole at
// each level; kernels of time join, and their transform of Laplace is the Green function.

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.fuzz;
import nimblecas.point_interactions;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
using Point = std::vector<double>;
constexpr double kPi = std::numbers::pi;

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }
auto between(fuzz::Source& s, double low, double high) -> double { return low + (high - low) * unit(s); }

// Up to four centers, each in its own cell of a grid so that they stay apart.
auto centers(fuzz::Source& s, std::size_t dimension) -> PointInteractions {
    PointInteractions p{.mass = between(s, 0.4, 2.5), .centers = {}, .strengths = {}};
    const std::size_t count = 1 + s.below(4);
    for (const std::size_t i : std::views::iota(std::size_t{0}, count)) {
        Point a(dimension);
        for (double& c : a) {
            c = between(s, 0.0, 0.8);
        }
        a.front() += static_cast<double>(i);
        p.centers.push_back(std::move(a));
        const double strength = between(s, 0.3, 3.0);
        p.strengths.push_back(dimension != 2 && s.below(2) == 0 ? -strength : strength);
    }
    return p;
}
auto energy(fuzz::Source& s) -> Z {
    const double re = between(s, -3.0, 4.0);
    const double im = between(s, 0.2, 1.0);
    return s.below(3) == 0 ? Z{std::abs(re)} : Z{re, im};
}
auto point(fuzz::Source& s, std::size_t dimension) -> Point {
    Point x(dimension);
    for (double& c : x) {
        c = between(s, -2.0, 4.0);
    }
    return x;
}
auto direction(fuzz::Source& s, std::size_t dimension, double k) -> Point {
    const double angle = between(s, 0.0, 2 * kPi);
    const double cosine = between(s, -1.0, 1.0);
    const double sine = std::sqrt(1 - cosine * cosine);
    return dimension == 1 ? Point{cosine < 0 ? -k : k} : dimension == 2 ? Point{k * std::cos(angle), k * std::sin(angle)} : Point{k * sine * std::cos(angle), k * sine * std::sin(angle), k * cosine};
}

auto at_the_centers(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const std::size_t n = 1 + s.below(3);
    const PointInteractions p = centers(s, n);
    const Z e = energy(s);
    const Point y = point(s, n);
    const std::size_t which = s.below(p.centers.size());
    const Point& a = p.centers[which];
    const double strength = p.strengths[which];
    const auto beside = [&](double r) {
        Point x = a;
        x.back() += r;
        return point_green(p, e, x, y);
    };
    const double r = n == 1 ? 1e-6 : n == 2 ? 1e-9 : 1e-5;
    return zip_results(beside(r), beside(2 * r), beside(n == 1 ? -r : 4 * r), beside(n == 1 ? 0.0 : 8 * r))
        .transform(unpacked([&](Z g1, Z g2, Z g3, Z g4) {
            if (n == 1) {
                const Z jump = (g1 + g3 - 2.0 * g4) / r;
                return verdict(std::abs(jump - 2 * p.mass * strength * g4) <= 1e-4 * (1 + std::abs(jump)), std::format("the slope jumps by {}", jump.real()));
            }
            // c (log r - log a) or c (1 / r - 1 / a), and what vanishes with r.
            const auto shape = [&](double d) { return n == 2 ? std::log(d) : 1 / d; };
            const Z c = (g1 - g2) / (shape(r) - shape(2 * r));
            const Z rest = g1 - c * shape(r) + c * shape(strength);
            return verdict(std::abs(rest) <= 1e-3 * (std::abs(c) + 0.01), std::format("{} is left of {}", std::abs(rest), std::abs(c)));
        }))
        .value_or(fuzz::Verdict{"no kernel"});
}

// G(E) - G(F) = (F - E) G(E) G(F), and G is symmetric.
auto resolvents(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const PointInteractions p = centers(s, 1);
    const Z e{between(s, -2.0, 2.0), between(s, 0.6, 1.5)};
    const Z f{between(s, -2.0, 2.0), -between(s, 0.6, 1.5)};
    const double x = between(s, -1.0, 4.0);
    const double y = between(s, -1.0, 4.0);
    // Panels between the kinks, with the rule of Gauss and Legendre for five points, bisected.
    std::vector<double> ends{-24.0, 28.0, x, y};
    for (const Point& a : p.centers) {
        ends.push_back(a.front());
    }
    std::ranges::sort(ends);
    constexpr std::array kNodes{-0.90617984593866399280, -0.53846931010568309104, 0.0, 0.53846931010568309104, 0.90617984593866399280};
    constexpr std::array kWeights{0.23692688505618908751, 0.47862867049936646804, 0.56888888888888888889, 0.47862867049936646804, 0.23692688505618908751};
    const auto product = [&](double z) {
        return zip_results(point_green(p, e, Point{x}, Point{z}), point_green(p, f, Point{z}, Point{y})).transform(unpacked([](Z a, Z b) { return a * b; }));
    };
    const auto integral = try_fold(std::views::zip(ends, ends | std::views::drop(1)), Z{}, [&](Z sum, const auto& panel) {
        const auto [from, to] = panel;
        const int pieces = 1 + static_cast<int>((to - from) / 0.5);
        const double half = (to - from) / (2 * pieces);
        return try_fold(std::views::iota(0, pieces), sum, [&](Z so_far, int k) {
            return try_fold(std::views::zip(kNodes, kWeights), so_far, [&](Z all, const auto& q) { return product(from + half * (2 * k + 1 + std::get<0>(q))).transform([&](Z v) { return all + half * std::get<1>(q) * v; }); });
        });
    });
    return zip_results(point_green(p, e, Point{x}, Point{y}), point_green(p, e, Point{y}, Point{x}), point_green(p, f, Point{x}, Point{y}), integral)
        .transform(unpacked([&](Z a, Z turned, Z b, Z both) { return verdict(std::abs(a - b - (f - e) * both) <= 1e-6 * (std::abs(a) + std::abs(b) + 0.1) && std::abs(a - turned) <= 1e-13 * std::abs(a), std::format("{} is left", std::abs(a - b - (f - e) * both))); }))
        .value_or(fuzz::Verdict{"no kernel"});
}

// The waves that go out carry what the center takes from the one that comes in. The matrix gives the same amplitudes as the function for two directions.
auto probability(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const std::size_t n = 1 + 2 * s.below(2);
    const PointInteractions p = centers(s, n);
    const double k = between(s, 0.4, 2.5);
    const Point in = direction(s, n, k);
    const Point out = direction(s, n, k);
    return zip_results(point_transition(p, in, in), point_transition(p, out, in), point_t_matrix(p, k * k / (2 * p.mass)))
        .transform(unpacked([&](Z forward, Z other, const DenseMatrix& t) {
            const auto wave = [&](const Point& q, const Point& a) { return std::polar(1.0, std::inner_product(q.begin(), q.end(), a.begin(), 0.0)); };
            std::vector<Z> source;
            for (const std::size_t i : std::views::iota(std::size_t{0}, t.rows())) {
                const auto row = t.row(i);
                source.push_back(std::transform_reduce(row.begin(), row.end(), p.centers.begin(), Z{}, std::plus{}, [&](Z v, const Point& a) { return v * wave(in, a); }));
            }
            const auto amplitude = [&](const Point& q) { return std::transform_reduce(source.begin(), source.end(), p.centers.begin(), Z{}, std::plus{}, [&](Z v, const Point& a) { return v * std::conj(wave(q, a)); }); };
            const bool same = std::abs(amplitude(out) - other) <= 1e-12 * (1 + std::abs(other));
            if (n == 1) {
                const Point back{-in.front()};
                const double all = std::norm(1.0 - Z{0, p.mass / k} * forward) + std::norm(p.mass / k * amplitude(back));
                return verdict(same && std::abs(all - 1) <= 1e-12, std::format("probability {}", all));
            }
            // All directions, by the rule of Clenshaw and Curtis for the cosine.
            constexpr int kCircles = 48;
            constexpr int kAround = 64;
            double sum = 0.0;
            for (const int i : std::views::iota(1, kCircles)) {
                const double angle = kPi * i / kCircles;
                double weight = 1.0;
                for (const int j : std::views::iota(1, kCircles / 2 + 1)) {
                    weight -= (2 * j == kCircles ? 1.0 : 2.0) / (4.0 * j * j - 1) * std::cos(2 * j * angle);
                }
                for (const int j : std::views::iota(0, kAround)) {
                    const double around = 2 * kPi * j / kAround;
                    sum += 2.0 / kCircles * weight * 2 * kPi / kAround * std::norm(amplitude({k * std::sin(angle) * std::cos(around), k * std::sin(angle) * std::sin(around), k * std::cos(angle)}));
                }
            }
            for (const double sign : {-1.0, 1.0}) {
                sum += 2 * kPi / (kCircles * kCircles - 1.0) * std::norm(amplitude({0, 0, sign * k}));
            }
            // The total cross section is 4 pi / k Im f with f = -m / (2 pi) T.
            const double taken = -8 * kPi * kPi / (p.mass * k) * forward.imag();
            return verdict(same && std::abs(sum - taken) <= 1e-10 * taken, std::format("{} goes out, {} is taken", sum, taken));
        }))
        .value_or(fuzz::Verdict{"no amplitude"});
}

// T grows like 1 / (E - level) at each level, with another sign on the other side.
auto poles(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const PointInteractions p = centers(s, 1 + s.below(3));
    const auto trace = [&](double e) {
        return point_t_matrix(p, e).transform([](const auto& t) {
            return std::ranges::fold_left(std::views::iota(std::size_t{0}, t.rows()), 0.0, [&](double sum, std::size_t i) { return sum + t(i, i).real(); });
        });
    };
    return point_levels(p)
        .and_then([&](const std::vector<double>& levels) {
            return try_for_each(levels, [&](double e) {
                       return zip_results(trace(e * (1 + 1e-9)), trace(e * (1 - 1e-9)), trace(e * (1 + 2e-9))).and_then(unpacked([&](double below, double above, double further) -> Result<void> {
                           return below < 0 && above > 0 && std::abs(below / further - 2) < 0.02 && std::abs(below / above + 1) < 0.02 ? Result<void>{} : std::unexpected(MathError::not_converged);
                       }));
                   })
                .transform([&] { return verdict(std::ranges::is_sorted(levels), "not sorted"); });
        })
        .value_or(fuzz::Verdict{"no pole at a level"});
}

auto joined_times(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const double m = between(s, 0.5, 2.0);
    const double g = between(s, -1.5, 1.5);
    const double a = between(s, 0.5, 1.0);
    const Z first{a, between(s, -2.0, 2.0)};
    const double b = between(s, 0.5, 1.0);
    const Z second{b, between(s, -2.0, 2.0)};
    const double x = between(s, -1.0, 1.0);
    const double y = between(s, -1.0, 1.0);
    // Simpson on both sides of the kink at 0.
    constexpr int kPieces = 4000;
    constexpr double h = 40.0 / kPieces;
    const auto side = [&](double sign) {
        return try_fold(std::views::iota(0, kPieces + 1), Z{}, [&](Z sum, int k) {
            const double z = sign * h * k;
            const double weight = (k == 0 || k == kPieces ? 1.0 : k % 2 == 1 ? 4.0 : 2.0) * h / 3;
            return zip_results(delta_kernel(m, g, first, x, z), delta_kernel(m, g, second, z, y)).transform(unpacked([&](Z p, Z q) { return sum + weight * p * q; }));
        });
    };
    return zip_results(delta_kernel(m, g, first + second, x, y), side(-1.0), side(1.0))
        .transform(unpacked([&](Z whole, Z left, Z right) { return verdict(std::abs(whole - left - right) <= 1e-6 * (std::abs(whole) + 0.01), std::format("{} is left of {}", std::abs(whole - left - right), std::abs(whole))); }))
        .value_or(fuzz::Verdict{"no kernel"});
}

// The integral of exp(E tau) K over all tau > 0 is (H - E)^-1, for E below the level.
auto laplace_transform(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const double m = between(s, 0.5, 2.0);
    const double g = between(s, -1.5, 1.5);
    const double x = between(s, 0.3, 1.0);
    const double y = between(s, -1.0, 0.0);
    const double e = -m * g * g / 2 - between(s, 0.5, 2.0);
    constexpr double h = 0.02;
    return zip_results(point_green({.mass = m, .centers = {{0}}, .strengths = {g}}, e, Point{x}, Point{y}), try_fold(std::views::iota(-600, 230), 0.0, [&](double sum, int k) {
               const double tau = std::exp(h * k);
               return delta_kernel(m, g, tau, x, y).transform([&](Z v) { return sum + h * tau * std::exp(e * tau) * v.real(); });
           }))
        .transform(unpacked([&](Z green, double sum) { return verdict(std::abs(green.real() + sum) <= 1e-9 * sum, std::format("{} and {}", green.real(), sum)); }))
        .value_or(fuzz::Verdict{"no kernel"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 2, true), fuzz::any_real(), 0.2);
    const auto length = fuzz::mixed(fuzz::magnitudes(-2, 1, false), fuzz::any_real(), 0.1);
    const auto made = [](double a, double b, double g) { return PointInteractions{.centers = {{a, 0.5}, {b, 0.25}}, .strengths = {g, 0.5}}; };
    const auto line = [](double a, double b, double g) { return PointInteractions{.centers = {{a}, {b}}, .strengths = {g, -0.5}}; };
    return fuzz::Suite("nimblecas.point_interactions", 40)
        .function("point_green", [=](double a, double b, double g, double re, double x) { return point_green(made(a, b, g), {re, 0.1}, Point{x, 1.0}, Point{0.5, x}); }, number, number, length, number, number)
        .function("point_t_matrix", [=](double a, double b, double g, double re) { return point_t_matrix(line(a, b, g), re); }, number, number, number, number)
        .function("point_levels", [=](double a, double b, double g) { return point_levels(line(a, b, g)); }, number, number, number)
        .function("point_transition", [=](double a, double b, double g, double k) { return point_transition(line(a, b, g), Point{k}, Point{-k}); }, number, number, number, number)
        .function("delta_kernel", [](double m, double g, double re, double im, double x) { return delta_kernel(m, g, {re, im}, x, 0.5); }, length, number, length, number, number)
        .law("at_the_centers", at_the_centers, seeds)
        .law("resolvents", resolvents, seeds)
        .law("probability", probability, seeds)
        .law("poles", poles, seeds)
        .law("joined_times", joined_times, seeds)
        .law("laplace_transform", laplace_transform, seeds)
        .run();
}
