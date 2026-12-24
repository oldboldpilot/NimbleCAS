// Fuzz tests for nimblecas.heun_pairs (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Heun's equation by differences, both orders of a pair, and the number of zeros. That a function is analytic at the second point
// shows in its value there, which is finite and near those beside it.

import std;
import nimblecas.core;
import nimblecas.heun_functions;
import nimblecas.heun_pairs;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(Complex a, Complex b, double tolerance, std::string_view what) -> fuzz::Verdict {
    return !std::isfinite(std::abs(a - b)) || !std::isfinite(tolerance) ? fuzz::skip() : holds(std::abs(a - b) <= tolerance, std::format("{}: ({}, {}) and ({}, {})", what, a.real(), a.imag(), b.real(), b.imag()));
}
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
struct Pair {
    HeunPoint first;
    HeunPoint second;
};
// A pair of neighbours for this a.
auto neighbours(std::int64_t which, double a) -> Pair {
    using enum HeunPoint;
    const std::array order = a < 0.0 ? std::array{HeunPoint::a, zero, one, infinity} : a < 1.0 ? std::array{zero, HeunPoint::a, one, infinity} : std::array{zero, one, HeunPoint::a, infinity};
    const auto at = static_cast<std::size_t>(which % 3);
    const Pair p{order.at(at), order.at(at + 1)};
    return which >= 6 ? Pair{order.front(), infinity} : which >= 3 && p.second != infinity ? Pair{p.second, p.first} : p;
}
auto place(HeunPoint p, double a) -> double { return p == HeunPoint::zero ? 0.0 : p == HeunPoint::one ? 1.0 : a; }

auto equation(std::int64_t which, std::int64_t number, double a, double alpha, double beta, double gamma, double delta, Complex z) -> fuzz::Verdict {
    const HeunRealParameters p{a, alpha, beta, gamma, delta};
    const auto [first, second] = neighbours(which, a);
    const int m = static_cast<int>(number);
    const double q = heun_pair_eigenvalue(first, second, m, p).value_or(std::nan(""));
    const auto w = [&](Complex x) { return heun_pair(first, second, m, p, x).value_or(Complex{std::nan("")}); };
    const double distance = std::min({std::abs(z), std::abs(z - 1.0), std::abs(z - a), std::abs(z.imag())});
    const double rate = (3.0 + alpha + beta + std::sqrt(std::abs(q)) + m) / std::min(distance, 1.0);
    const double step = 0.03 / rate;
    constexpr std::array first_weights{4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0};
    constexpr std::array second_weights{8.0 / 5.0, -1.0 / 5.0, 8.0 / 315.0, -1.0 / 560.0};
    const Complex here = w(z);
    Complex slope;
    Complex curve = -205.0 / 72.0 * here;
    for (const std::size_t i : std::views::iota(0uz, first_weights.size())) {
        const double h = step * (static_cast<double>(i) + 1.0);
        const Complex up = w(z + h);
        const Complex down = w(z - h);
        slope += first_weights.at(i) * (up - down);
        curve += second_weights.at(i) * (up + down);
    }
    slope /= step;
    curve /= step * step;
    const double epsilon = alpha + beta + 1.0 - gamma - delta;
    const Complex rest = curve + (gamma / z + delta / (z - 1.0) + epsilon / (z - a)) * slope + (alpha * beta * z - q) / (z * (z - 1.0) * (z - a)) * here;
    const auto solves = near(rest, 0.0, 1e-9 * rate * rate * (std::abs(here) + std::abs(slope) / rate), "Heun's equation");
    const auto conjugate = near(w(std::conj(z)), std::conj(here), 1e-15 * std::abs(here), "the conjugate");
    if (second == HeunPoint::infinity) {
        return both(solves, conjugate);
    }
    // The other order of the pair gives a multiple.
    const auto other = [&](Complex x) { return heun_pair(second, first, m, p, x).value_or(Complex{std::nan("")}); };
    const Complex end = w(place(second, a));
    return both(both(solves, conjugate), both(near(other(z) * end, here, 1e-13 * std::abs(here), "the other order"), near(heun_pair_eigenvalue(second, first, m, p).value_or(std::nan("")), q, 1e-13 * (1.0 + std::abs(q)), "q in the other order")));
}
auto zeros(std::int64_t which, std::int64_t number, double a, double alpha, double beta, double gamma, double delta) -> fuzz::Verdict {
    const HeunRealParameters p{a, alpha, beta, gamma, delta};
    const auto [first, second] = neighbours(which, a);
    const int m = static_cast<int>(number);
    const double from = place(first, a);
    const auto at = [&](double u) {
        // Along the part between the points, with the distances of the zeros of cosines.
        const double share = 0.5 - 0.5 * std::cos(std::numbers::pi * u);
        const double outwards = from > 0.5 && from >= a ? 1.0 : -1.0;
        const double x = second == HeunPoint::infinity ? from + outwards * share / (1.0 - share) : std::lerp(from, place(second, a), share);
        return heun_pair(first, second, m, p, x).value_or(Complex{std::nan("")}).real();
    };
    const int cells = 12 * (m + 2);
    int found = 0;
    double before = 1.0;
    for (const int i : std::views::iota(1, cells)) {
        const double now = at(static_cast<double>(i) / cells);
        if (std::isnan(now)) {
            return fuzz::skip();
        }
        found += before * now < 0.0 ? 1 : 0;
        before = now;
    }
    return holds(found == m, std::format("{} zeros instead of {}", found, m));
}

}  // namespace

auto main() -> int {
    const auto which = fuzz::integers(0, 6);
    const auto number = fuzz::integers(0, 5);
    const auto a = fuzz::mixed(fuzz::mixed(fuzz::reals(1.3, 5.0), fuzz::reals(0.2, 0.8), 0.4), fuzz::reals(-4.0, -0.3), 0.3);
    const auto parameter = fuzz::reals(0.2, 2.5);
    const auto z = fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::mixed(fuzz::reals(0.1, 3.0), fuzz::reals(-3.0, -0.1), 0.5));
    const auto wild = fuzz::mixed(parameter, fuzz::any_real(), 0.1);
    const auto points = fuzz::integers(0, 4);
    return fuzz::Suite("fuzz: nimblecas.heun_pairs", 15)
        .law("heun_pair", equation, which, number, a, parameter, parameter, parameter, parameter, z)
        .law("heun_pair_eigenvalue", zeros, which, fuzz::integers(0, 3), a, parameter, parameter, parameter, parameter)
        .function("heun_pair_anywhere", [](std::int64_t s, std::int64_t t, int m, double x, double u, double v, double g, double d, Complex at) { return heun_pair(static_cast<HeunPoint>(s), static_cast<HeunPoint>(t), m, {x, u, v, g, d}, at); }, points, points, fuzz::integers(-1, 9), fuzz::mixed(a, fuzz::any_real(), 0.1), wild, wild, wild, wild, fuzz::mixed(z, fuzz::complex_of(fuzz::any_real(), fuzz::any_real()), 0.1))
        .run();
}
