// Lambert's problem, impulsive transfers, relative motion and mission geometry.
// @author Olumuyiwa Oluwasanmi

module nimblecas.astrodynamics;

import std;
import nimblecas.core;
import nimblecas.railway;

namespace nimblecas::astro {
namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * std::numbers::pi;

using detail::checked;
using detail::combine;
using detail::cross;
using detail::dot;
using detail::finite;
using detail::norm;
using detail::scaled;

auto positive(double v) -> bool { return std::isfinite(v) && v > 0.0; }

// A vector of length 1; scaled first, so that no component overflows or underflows.
auto unit(const Vec3& a) -> Vec3 {
    const double largest = std::max({std::abs(a[0]), std::abs(a[1]), std::abs(a[2])});
    const Vec3 b{a[0] / largest, a[1] / largest, a[2] / largest};
    return scaled(1.0 / norm(b), b);
}

// --- Lambert -------------------------------------------------------------------------------------

struct Chord {
    double lambda = 0.0;
    double rest = 0.0;  // 1 - lambda^2 = c / s, formed without cancellation
};

auto root_y(const Chord& g, double x) -> double {
    return std::sqrt(g.rest + g.lambda * g.lambda * x * x);
}

// Izzo's dimensionless time of flight for the variable x and m complete revolutions.
auto time_of_x(const Chord& g, double x, int m) -> double {
    const double l = g.lambda;
    const double y = root_y(g, x);
    const double eta = l * x > 0.0 ? g.rest / (y + l * x) : y - l * x;
    const double one = (1.0 - x) * (1.0 + x);
    if (std::abs(1.0 - x) < 0.2) {
        // Battin's series, which has no cancellation at x = 1.
        const double s1 = 0.5 * (1.0 - l - x * eta);
        double term = 1.0;
        double sum = 1.0;
        for (int n = 0; n < 200 && std::abs(term) > 1e-18 * std::abs(sum); ++n) {
            term *= (3.0 + n) / (2.5 + n) * s1;
            sum += term;
        }
        double t = 0.5 * (eta * eta * eta * (4.0 / 3.0) * sum + 4.0 * l * eta);
        if (m > 0) {
            t += m * kPi / (std::abs(one) * std::sqrt(std::abs(one)));
        }
        return t;
    }
    // x - lambda y
    const double lead = l * x > 0.0
                            ? g.rest * (x * x * (1.0 + l * l) - l * l) / (x + l * y)
                            : x - l * y;
    const double z = std::sqrt(std::abs(one));
    if (one > 0.0) {
        const double psi = std::atan2(eta * z, x * y + l * one);
        return ((psi + m * kPi) / z - lead) / one;
    }
    return (lead - std::asinh(eta * z) / z) / -one;
}

// Bisection on a bracket whose ends have different signs; `falls` says f(lo) > 0.
template <class F>
auto bisect(const F& f, double lo, double hi, bool falls) -> double {
    for (int i = 0; i < 1200; ++i) {
        const double mid = lo + 0.5 * (hi - lo);
        if (mid == lo || mid == hi) {
            break;
        }
        if ((f(mid) > 0.0) == falls) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo + 0.5 * (hi - lo);
}

struct Geometry {
    Chord chord;
    double time = 0.0;
    double gamma = 0.0;
    double rho = 0.0;
    double sigma = 0.0;
    double r1 = 0.0;
    double r2 = 0.0;
    Vec3 radial1{};
    Vec3 radial2{};
    Vec3 along1{};
    Vec3 along2{};
};

auto velocities(const Geometry& g, double x, int revolutions, int branch) -> Result<LambertSolution> {
    const double l = g.chord.lambda;
    const double y = root_y(g.chord, x);
    const double sum = l * x < 0.0 ? g.chord.rest / (y - l * x) : y + l * x;
    // With rho = (r1 - r2) / c the radial parts are ((l y - x) -+ rho (l y + x)). One of 1 - rho and
    // 1 + rho cancels when the radii are very unequal; take it from their product sigma^2.
    const double large = 1.0 + std::abs(g.rho);
    const double small = g.sigma / large * g.sigma;
    const double minus = g.rho > 0.0 ? small : large;  // 1 - rho
    const double plus = g.rho > 0.0 ? large : small;   // 1 + rho
    const double radial1 = g.gamma * (l * y * minus - x * plus) / g.r1;
    const double radial2 = -g.gamma * (l * y * plus - x * minus) / g.r2;
    const double transverse = g.gamma * g.sigma * sum;
    LambertSolution out{.revolutions = revolutions, .branch = branch};
    out.v1 = combine(radial1, g.radial1, transverse / g.r1, g.along1);
    out.v2 = combine(radial2, g.radial2, transverse / g.r2, g.along2);
    if (!finite(out.v1) || !finite(out.v2)) {
        return make_error<LambertSolution>(MathError::overflow);
    }
    return out;
}

auto solve_and_add(const Geometry& g, int m, int branch, double lo, double hi, bool falls,
                   std::vector<LambertSolution>& out) -> Result<void> {
    const double x = bisect([&](double v) { return time_of_x(g.chord, v, m) - g.time; }, lo, hi,
                            falls);
    if (!(std::abs(time_of_x(g.chord, x, m) - g.time) <= 1e-8 * g.time)) {
        return std::unexpected(MathError::not_converged);
    }
    return velocities(g, x, m, branch).transform([&](const auto& solution) { out.push_back(solution); });
}

// --- Relative motion -----------------------------------------------------------------------------

// Rows: radial, along the track, normal.
auto local_frame(const State& s) -> Matrix3 {
    const Vec3 x = unit(s.r);
    const Vec3 z = unit(cross(s.r, s.v));
    return {x, cross(z, x), z};
}

auto multiply(const Matrix6& a, const Matrix6& b) -> Matrix6 {
    Matrix6 out{};
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            for (std::size_t k = 0; k < 6; ++k) {
                out.at(i).at(j) += a.at(i).at(k) * b.at(k).at(j);
            }
        }
    }
    return out;
}

auto finite_matrix(const Matrix6& m) -> bool {
    return std::ranges::all_of(m, [](const auto& row) {
        return std::ranges::all_of(row, [](double x) { return std::isfinite(x); });
    });
}

auto speed_on(double mu, double r, double other) -> double {
    // The speed at radius r of the ellipse with apsides r and other.
    return std::sqrt(2.0 * mu / r * (other / (r + other)));
}

}  // namespace

auto lambert(const Vec3& r1, const Vec3& r2, double tof, double mu, int max_revolutions,
             bool retrograde) -> Result<std::vector<LambertSolution>> {
    using Out = std::vector<LambertSolution>;
    if (!finite(r1) || !finite(r2) || !positive(tof) || !positive(mu) || max_revolutions < 0 ||
        max_revolutions > 1000) {
        return make_error<Out>(MathError::domain_error);
    }
    Geometry g;
    g.r1 = norm(r1);
    g.r2 = norm(r2);
    if (!positive(g.r1) || !positive(g.r2)) {
        return make_error<Out>(MathError::domain_error);
    }
    g.radial1 = unit(r1);
    g.radial2 = unit(r2);
    const Vec3 normal = cross(g.radial1, g.radial2);
    const double sine = norm(normal);
    if (!(sine > 1e-8)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double theta = std::atan2(sine, dot(g.radial1, g.radial2));
    const Vec3 short_h = scaled(1.0 / sine, normal);
    const double tilt = short_h[2];
    const bool long_way = std::abs(tilt) <= 1e-12 ? retrograde : (tilt < 0.0) != retrograde;
    const Vec3 h = long_way ? scaled(-1.0, short_h) : short_h;
    g.along1 = cross(h, g.radial1);
    g.along2 = cross(h, g.radial2);

    const double chord = norm(combine(1.0, r2, -1.0, r1));
    const double s = 0.5 * (g.r1 + g.r2 + chord);
    const double mean_radius = std::sqrt(g.r1) * std::sqrt(g.r2);
    g.chord.lambda = mean_radius * std::cos(0.5 * theta) / s * (long_way ? -1.0 : 1.0);
    g.chord.rest = chord / s;
    g.time = std::sqrt(2.0 * mu / s) / s * tof;
    g.gamma = std::sqrt(0.5 * mu) * std::sqrt(s);
    g.rho = (g.r1 - g.r2) / chord;
    g.sigma = 2.0 * mean_radius * std::sin(0.5 * theta) / chord;
    if (!positive(g.time) || !finite(g.gamma) || !finite(chord)) {
        return make_error<Out>(MathError::overflow);
    }

    Out out;
    double upper = 1.0;
    while (time_of_x(g.chord, upper, 0) > g.time && upper < 1e150) {
        upper *= 2.0;
    }
    if (const auto done = solve_and_add(g, 0, 0, -1.0, upper, true, out); !done) {
        return make_error<Out>(done.error());
    }
    return try_find_first(std::views::iota(1) | std::views::take_while([&](int m) { return m <= max_revolutions && m * kPi < g.time; }), [&](int m) -> Result<std::optional<bool>> {
        // The least time lies in (0, 1), where the derivative of T changes sign.
        const double least = bisect(
            [&](double x) {
                const double l = g.chord.lambda;
                return 3.0 * time_of_x(g.chord, x, m) * x - 2.0 +
                       2.0 * l * l * l * x / root_y(g.chord, x);
            },
            0.0, 1.0, false);
        if (!(time_of_x(g.chord, least, m) < g.time)) {
            return true;
        }
        return try_for_each(std::views::iota(1, 2 + 1), [&](int branch) -> Result<void> {
            return (branch == 1
                                  ? solve_and_add(g, m, branch, -1.0, least, true, out)
                                  : solve_and_add(g, m, branch, least, 1.0, false, out));
        }).and_then([&]() -> Result<std::optional<bool>> { return {}; });
    }).and_then([&](const auto&) -> Result<Out> { return std::move(out); });
}

auto hohmann(double r1, double r2, double mu) -> Result<Transfer> {
    if (!positive(r1) || !positive(r2) || !positive(mu)) {
        return make_error<Transfer>(MathError::domain_error);
    }
    const double sum = r1 + r2;
    // sqrt(x) - 1 = (x - 1) / (sqrt(x) + 1)
    const auto step = [&](double r, double other) {
        return std::sqrt(mu / r) * std::abs((other - r) / sum) / (std::sqrt(2.0 * (other / sum)) + 1.0);
    };
    Transfer t{.first = step(r1, r2), .second = step(r2, r1)};
    t.total = t.first + t.second;
    t.time = kPi * std::sqrt(0.5 * sum / mu) * (0.5 * sum);
    if (!finite(t.total) || !finite(t.time)) {
        return make_error<Transfer>(MathError::overflow);
    }
    return t;
}

auto bielliptic(double r1, double r2, double rb, double mu) -> Result<Transfer> {
    if (!positive(r1) || !positive(r2) || !positive(rb) || !positive(mu) || rb < r1 || rb < r2) {
        return make_error<Transfer>(MathError::domain_error);
    }
    const double a1 = 0.5 * (r1 + rb);
    const double a2 = 0.5 * (r2 + rb);
    Transfer t;
    t.first = std::abs(speed_on(mu, r1, rb) - std::sqrt(mu / r1));
    t.second = std::abs(speed_on(mu, rb, r2) - speed_on(mu, rb, r1));
    t.third = std::abs(speed_on(mu, r2, rb) - std::sqrt(mu / r2));
    t.total = t.first + t.second + t.third;
    t.time = kPi * (std::sqrt(a1 / mu) * a1 + std::sqrt(a2 / mu) * a2);
    if (!finite(t.total) || !finite(t.time)) {
        return make_error<Transfer>(MathError::overflow);
    }
    return t;
}

auto combined_maneuver(double v1, double v2, double angle) -> Result<double> {
    if (!finite(v1) || !finite(v2) || !finite(angle) || v1 < 0.0 || v2 < 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    return checked(std::hypot(v1 - v2, 2.0 * std::sqrt(v1) * std::sqrt(v2) * std::sin(0.5 * angle)));
}

auto plane_change(double v, double angle) -> Result<double> {
    return combined_maneuver(v, v, angle);
}

auto phasing(double r, double lead, int revolutions, double mu) -> Result<Transfer> {
    if (!positive(r) || !positive(mu) || !finite(lead) || std::abs(lead) > 1e9 || revolutions < 1) {
        return make_error<Transfer>(MathError::domain_error);
    }
    const double angle = std::remainder(lead, kTwoPi);
    const double n = std::sqrt(mu / r) / r;
    const double time = (kTwoPi * revolutions - angle) / n;
    const double n_phase = kTwoPi * revolutions / time;
    const double a = std::cbrt(mu / n_phase / n_phase);
    if (!finite(a) || !finite(time)) {
        return make_error<Transfer>(MathError::overflow);
    }
    if (!(2.0 * a - r > 0.0)) {
        return make_error<Transfer>(MathError::domain_error);
    }
    Transfer t{.time = time};
    t.first = std::abs(speed_on(mu, r, 2.0 * a - r) - std::sqrt(mu / r));
    t.second = t.first;
    t.total = 2.0 * t.first;
    if (!finite(t.total)) {
        return make_error<Transfer>(MathError::overflow);
    }
    return t;
}

auto sphere_of_influence(double a, double body_mu, double central_mu) -> Result<double> {
    if (!positive(a) || !positive(body_mu) || !positive(central_mu)) {
        return make_error<double>(MathError::domain_error);
    }
    return checked(a * std::pow(body_mu / central_mu, 0.4));
}

auto hyperbolic_impulse(double v_infinity, double r, double e, double mu) -> Result<double> {
    if (!finite(v_infinity) || v_infinity < 0.0 || !positive(r) || !positive(mu) || !(e >= 0.0) ||
        !(e < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const double hyperbola = std::hypot(v_infinity, std::sqrt(2.0 * mu / r));
    const double parking = std::sqrt(mu / r * (1.0 + e));
    // The difference of the squares over the sum: no cancellation when e is near 1.
    return checked((v_infinity * v_infinity + mu / r * (1.0 - e)) / (hyperbola + parking));
}

auto turn_angle(double v_infinity, double rp, double mu) -> Result<double> {
    if (!positive(v_infinity) || !positive(rp) || !positive(mu)) {
        return make_error<double>(MathError::domain_error);
    }
    return checked(2.0 * std::asin(1.0 / (1.0 + rp / mu * v_infinity * v_infinity)));
}

auto flyby(const Vec3& v_in, double rp, double b_angle, const Vec3& pole, double mu) -> Result<Vec3> {
    if (!finite(v_in) || !finite(pole) || !finite(b_angle) || norm(v_in) == 0.0 || norm(pole) == 0.0) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const double speed = norm(v_in);
    return turn_angle(speed, rp, mu).and_then([&](const auto& turn) -> Result<Vec3> {
        const Vec3 forward = unit(v_in);
        const Vec3 side = cross(unit(pole), forward);
        if (!(norm(side) > 1e-8)) {
            return make_error<Vec3>(MathError::domain_error);
        }
        const Vec3 e1 = unit(side);
        const Vec3 e2 = cross(forward, e1);
        const Vec3 bend = combine(std::cos(b_angle), e1, std::sin(b_angle), e2);
        const Vec3 out = scaled(speed, combine(std::cos(turn), forward, std::sin(turn), bend));
        if (!finite(out)) {
            return make_error<Vec3>(MathError::overflow);
        }
        return out;
    });
}

auto synodic_period(double r1, double r2, double mu) -> Result<double> {
    if (!positive(r1) || !positive(r2) || !positive(mu) || r1 == r2) {
        return make_error<double>(MathError::domain_error);
    }
    return checked(kTwoPi / std::abs(std::sqrt(mu / r1) / r1 - std::sqrt(mu / r2) / r2));
}

auto hohmann_phase_angle(double r1, double r2) -> Result<double> {
    if (!positive(r1) || !positive(r2)) {
        return make_error<double>(MathError::domain_error);
    }
    const double ratio = 0.5 * (r1 / r2 + 1.0);
    const double angle = kPi * (1.0 - ratio * std::sqrt(ratio));
    if (!finite(angle)) {
        return make_error<double>(MathError::overflow);
    }
    return std::remainder(angle, kTwoPi);
}

auto porkchop(const Ephemeris& from, const Ephemeris& to, std::span<const double> departures,
              std::span<const double> arrivals, double mu) -> Result<std::vector<PorkchopPoint>> {
    using Out = std::vector<PorkchopPoint>;
    constexpr std::size_t kLimit = 250'000;
    if (!from || !to || !positive(mu) || departures.size() > kLimit || arrivals.size() > kLimit ||
        (!arrivals.empty() && departures.size() > kLimit / arrivals.size())) {
        return make_error<Out>(MathError::domain_error);
    }
    std::vector<Result<State>> targets;
    targets.reserve(arrivals.size());
    for (const double t : arrivals) {
        targets.push_back(to(t));
    }
    Out out;
    out.reserve(departures.size() * arrivals.size());
    for (const double departure : departures) {
        const Result<State> start = from(departure);
        for (std::size_t j = 0; j < arrivals.size(); ++j) {
            PorkchopPoint point{.departure = departure, .arrival = arrivals[j]};
            const Result<State>& end = targets[j];
            if (start && end) {
                const auto found = lambert(start->r, end->r, point.arrival - departure, mu, 0, false);
                if (found) {
                    const Vec3 leaving = combine(1.0, found->front().v1, -1.0, start->v);
                    const Vec3 arriving = combine(1.0, found->front().v2, -1.0, end->v);
                    const double c3 = dot(leaving, leaving);
                    const double speed = norm(arriving);
                    if (finite(c3) && finite(speed)) {
                        point.solved = true;
                        point.c3 = c3;
                        point.v_infinity = speed;
                    }
                }
            }
            out.push_back(point);
        }
    }
    return out;
}

auto powered_flyby(const Vec3& v_in, const Vec3& v_out, double mu) -> Result<PoweredFlyby> {
    using Out = PoweredFlyby;
    const double a = norm(v_in);
    const double b = norm(v_out);
    if (!finite(v_in) || !finite(v_out) || !positive(mu) || !(a > 0.0) || !(b > 0.0) || !finite(a) || !finite(b)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double turn = std::atan2(norm(cross(v_in, v_out)), dot(v_in, v_out));
    if (!(turn > 1e-9)) {
        return make_error<Out>(MathError::domain_error);
    }
    // Each hyperbola turns by asin(1 / (1 + rp v^2 / mu)) on its side of periapsis; the sum falls
    // from pi at rp = 0.
    const auto half = [mu](double speed, double rp) { return std::asin(1.0 / (1.0 + rp * speed * speed / mu)); };
    const auto short_of = [&](double rp) { return half(a, rp) + half(b, rp) < turn; };
    double low = 0.0;
    double high = mu / (a * a);
    // Speeds whose squares leave the range of a double would double zero for ever.
    if (!positive(high) || !positive(mu / (b * b))) {
        return make_error<Out>(MathError::overflow);
    }
    while (!short_of(high) && finite(high)) {
        high *= 2.0;
    }
    for (int i = 0; i < 200; ++i) {
        const double middle = 0.5 * low + 0.5 * high;
        (short_of(middle) ? high : low) = middle;
    }
    const double rp = 0.5 * low + 0.5 * high;
    const double escape = 2.0 * mu / rp;
    // The difference of the periapsis speeds without cancellation.
    const double dv = std::abs(b - a) * (a + b) / (std::sqrt(b * b + escape) + std::sqrt(a * a + escape));
    if (!(rp > 0.0) || !finite(rp) || !finite(dv)) {
        return make_error<Out>(MathError::overflow);
    }
    return Out{rp, dv, turn};
}

auto gravity_assist_tour(std::span<const Encounter> encounters, double central_mu) -> Result<Tour> {
    const std::size_t n = encounters.size();
    if (n < 2 || n > 100 || !positive(central_mu)) {
        return make_error<Tour>(MathError::domain_error);
    }
    std::vector<State> bodies;
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
        const Encounter& e = encounters[k];
        const std::size_t before = k == 0 ? 0 : k - 1;
        const bool ordered = k == 0 || e.time > encounters[before].time;
        if (!e.ephemeris || !finite(e.time) || !ordered) {
            return make_error<void>(MathError::domain_error);
        }
        return e.ephemeris(e.time).transform([&](const auto& body) { bodies.push_back(body); });
    }).and_then([&]() -> Result<Tour> {
        Tour out;
        Vec3 incoming{};
        std::size_t k = 0;
        return try_repeat([&] { return k + 1 < n; }, [&]() -> Result<void> {
            const std::size_t next = k + 1;
            return lambert(bodies[k].r, bodies[next].r, encounters[next].time - encounters[k].time,
                                     central_mu, 0, false).and_then([&](const auto& leg) -> Result<void> {
                const Vec3 leaving = combine(1.0, leg.front().v1, -1.0, bodies[k].v);
                const auto branch = [&]() -> Result<void> {
                    if (k == 0) {
                        out.departure_v_infinity = norm(leaving);
                    } else {
                        return powered_flyby(incoming, leaving, encounters[k].mu).transform([&](const auto& flight) { out.flybys.push_back(flight); });
                    }
                    return {};
                };
                return branch().transform([&] {
                    incoming = combine(1.0, leg.front().v2, -1.0, bodies[next].v);
                    ++k;
                });
            });
        }).and_then([&]() -> Result<Tour> {
            out.arrival_v_infinity = norm(incoming);
            if (!finite(out.departure_v_infinity) || !finite(out.arrival_v_infinity)) {
                return make_error<Tour>(MathError::overflow);
            }
            return std::move(out);
        });
    });
}

auto clohessy_wiltshire(double n, double t) -> Result<Matrix6> {
    if (!positive(n) || !finite(t)) {
        return make_error<Matrix6>(MathError::domain_error);
    }
    const double angle = n * t;
    if (!(std::abs(angle) <= 1e15)) {
        return make_error<Matrix6>(MathError::domain_error);
    }
    const double s = std::sin(angle);
    const double c = std::cos(angle);
    const double half = std::sin(0.5 * angle);
    const double v = 2.0 * half * half;  // 1 - cos
    const Matrix6 m{{{4.0 - 3.0 * c, 0.0, 0.0, s / n, 2.0 * v / n, 0.0},
                     {6.0 * (s - angle), 1.0, 0.0, -2.0 * v / n, (4.0 * s - 3.0 * angle) / n, 0.0},
                     {0.0, 0.0, c, 0.0, 0.0, s / n},
                     {3.0 * n * s, 0.0, 0.0, c, 2.0 * s, 0.0},
                     {-6.0 * n * v, 0.0, 0.0, -2.0 * s, 4.0 * c - 3.0, 0.0},
                     {0.0, 0.0, -n * s, 0.0, 0.0, c}}};
    if (!finite_matrix(m)) {
        return make_error<Matrix6>(MathError::overflow);
    }
    return m;
}

auto relative_transition(const State& chief, double t, double mu) -> Result<Matrix6> {
    return propagate_with_transition(chief, t, mu).and_then([&](const auto& moved) -> Result<Matrix6> {
        const State& end = moved.state;
        const Matrix3 start_frame = local_frame(chief);
        const Matrix3 end_frame = local_frame(end);
        // The frame turns about its z axis at h / r^2.
        const auto turn = [](const State& s) { return norm(cross(s.r, s.v)) / norm(s.r) / norm(s.r); };
        const double w0 = turn(chief);
        const double w1 = turn(end);
        Matrix6 into{};  // local to inertial at the start
        Matrix6 back{};  // inertial to local at the end
        for (std::size_t i = 0; i < 3; ++i) {
            const double x0 = start_frame[0].at(i);
            const double y0 = start_frame[1].at(i);
            for (std::size_t j = 0; j < 3; ++j) {
                into.at(i).at(j) = start_frame.at(j).at(i);
                into.at(3 + i).at(3 + j) = start_frame.at(j).at(i);
                back.at(i).at(j) = end_frame.at(i).at(j);
                back.at(3 + i).at(3 + j) = end_frame.at(i).at(j);
            }
            into.at(3 + i).at(0) = w0 * y0;
            into.at(3 + i).at(1) = -w0 * x0;
            back.at(3).at(i) = w1 * end_frame[1].at(i);
            back.at(4).at(i) = -w1 * end_frame[0].at(i);
        }
        const Matrix6 out = multiply(back, multiply(moved.transition, into));
        if (!finite_matrix(out)) {
            return make_error<Matrix6>(MathError::overflow);
        }
        return out;
    });
}

auto sub_point(const Vec3& r, double rotation) -> Result<SubPoint> {
    if (!finite(r) || !finite(rotation) || std::abs(rotation) > 1e15) {
        return make_error<SubPoint>(MathError::domain_error);
    }
    const double radius = norm(r);
    if (!positive(radius)) {
        return make_error<SubPoint>(radius == 0.0 ? MathError::domain_error : MathError::overflow);
    }
    double longitude = std::remainder(std::atan2(r[1], r[0]) - std::remainder(rotation, kTwoPi), kTwoPi);
    if (longitude <= -kPi) {
        longitude += kTwoPi;
    }
    return SubPoint{std::atan2(r[2], std::hypot(r[0], r[1])), longitude, radius};
}

auto shadow_fraction(const Vec3& satellite, const Vec3& sun, double body_radius, double sun_radius)
    -> Result<double> {
    if (!finite(satellite) || !finite(sun) || !positive(body_radius) || !positive(sun_radius)) {
        return make_error<double>(MathError::domain_error);
    }
    const Vec3 to_sun = combine(1.0, sun, -1.0, satellite);
    const double from_body = norm(satellite);
    const double from_sun = norm(to_sun);
    if (!(from_body > body_radius) || !(from_sun > sun_radius) || !finite(from_body) ||
        !finite(from_sun) || !(norm(sun) > body_radius + sun_radius)) {
        return make_error<double>(MathError::domain_error);
    }
    const double a = std::asin(sun_radius / from_sun);
    const double b = std::asin(body_radius / from_body);
    // Discs smaller than the rounding of the directions cannot be placed against each other.
    if (!(a > 1e-12) || !(b > 1e-12)) {
        return make_error<double>(MathError::domain_error);
    }
    if (from_sun < from_body) {
        return 0.0;  // the body is behind the sun
    }
    const Vec3 u = unit(to_sun);
    const Vec3 w = scaled(-1.0, unit(satellite));
    const double c = std::atan2(norm(cross(u, w)), dot(u, w));
    if (c >= a + b) {
        return 0.0;
    }
    if (c <= b - a) {
        return 1.0;
    }
    if (c <= a - b) {
        return (b / a) * (b / a);
    }
    // The overlap of two discs, treated as plane (Montenbruck and Gill, 3.4.2).
    // Each side of the common chord is a circular segment r^2 (2t - sin 2t) / 2, which keeps its
    // digits when the sliver is thin.
    const double x = (a * a + (c - b) * (c + b)) / (2.0 * c);
    const double y = std::sqrt(std::max(0.0, (a - x) * (a + x)));
    const double area = 0.5 * a * a * detail::x_minus_sin(2.0 * std::atan2(y, x)) +
                        0.5 * b * b * detail::x_minus_sin(2.0 * std::atan2(y, c - x));
    return checked(std::clamp(area / (kPi * a * a), 0.0, 1.0));
}

auto line_of_sight(const Vec3& a, const Vec3& b, double radius) -> Result<bool> {
    if (!finite(a) || !finite(b) || !finite(radius) || radius < 0.0) {
        return make_error<bool>(MathError::domain_error);
    }
    const Vec3 d = combine(1.0, b, -1.0, a);
    const double length = norm(d);
    if (!finite(length)) {
        return make_error<bool>(MathError::overflow);
    }
    if (length == 0.0) {
        return norm(a) > radius;
    }
    const Vec3 along = unit(d);
    const double t = std::clamp(-dot(a, along), 0.0, length);
    return norm(combine(1.0, a, t, along)) > radius;
}

auto coverage_angle(double altitude, double elevation, double body_radius) -> Result<double> {
    if (!finite(altitude) || altitude < 0.0 || !(elevation >= 0.0) || !(elevation < 0.5 * kPi) ||
        !positive(body_radius)) {
        return make_error<double>(MathError::domain_error);
    }
    const double ratio = body_radius / (body_radius + altitude);
    return checked(std::max(0.0, std::acos(ratio * std::cos(elevation)) - elevation));
}

namespace {

struct Oblate {
    double n;
    double factor;  // J2 (R / p)^2
    double root;    // sqrt(1 - e^2)
};

auto oblate(double a, double e, double mu, double j2, double body_radius) -> Result<Oblate> {
    if (!positive(a) || !(e >= 0.0) || !(e < 1.0) || !positive(mu) || !finite(j2) ||
        !positive(body_radius)) {
        return make_error<Oblate>(MathError::domain_error);
    }
    const double root2 = (1.0 - e) * (1.0 + e);
    const double ratio = body_radius / (a * root2);
    const Oblate o{std::sqrt(mu / a) / a, j2 * ratio * ratio, std::sqrt(root2)};
    if (!positive(o.n) || !finite(o.factor)) {
        return make_error<Oblate>(MathError::overflow);
    }
    return o;
}

auto rates_of(const Oblate& o, double i) -> SecularRates {
    const double s2 = std::sin(i) * std::sin(i);
    return {.raan = -1.5 * o.n * o.factor * std::cos(i),
            .argp = 0.75 * o.n * o.factor * (4.0 - 5.0 * s2),
            .mean_anomaly = o.n * (1.0 + 0.75 * o.factor * o.root * (2.0 - 3.0 * s2))};
}

}  // namespace

auto j2_secular_rates(double a, double e, double i, double mu, double j2, double body_radius)
    -> Result<SecularRates> {
    if (!finite(i)) {
        return make_error<SecularRates>(MathError::domain_error);
    }
    return oblate(a, e, mu, j2, body_radius).and_then([&](const auto& o) -> Result<SecularRates> {
        const SecularRates out = rates_of(o, i);
        if (!finite(out.raan) || !finite(out.argp) || !finite(out.mean_anomaly)) {
            return make_error<SecularRates>(MathError::overflow);
        }
        return out;
    });
}

auto sun_synchronous_inclination(double a, double e, double node_rate, double mu, double j2,
                                 double body_radius) -> Result<double> {
    if (!finite(node_rate) || j2 == 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    return oblate(a, e, mu, j2, body_radius).and_then([&](const auto& o) -> Result<double> {
        const double cosine = -node_rate / (1.5 * o.n * o.factor);
        if (!(std::abs(cosine) <= 1.0)) {
            return make_error<double>(MathError::domain_error);
        }
        return std::acos(cosine);
    });
}

auto repeat_ground_track(int revolutions, int days, double e, double i, double rotation_rate,
                         double mu, double j2, double body_radius) -> Result<double> {
    if (revolutions < 1 || days < 1 || revolutions > 100'000 || days > 100'000 || !finite(i) ||
        !positive(rotation_rate) || !positive(mu)) {
        return make_error<double>(MathError::domain_error);
    }
    const double wanted = rotation_rate * revolutions / days;
    const double two_body = std::cbrt(mu / wanted / wanted);
    if (!positive(two_body)) {
        return make_error<double>(MathError::overflow);
    }
    // Positive while the orbit is too high.
    const auto excess = [&](double a) -> std::optional<double> {
        const auto o = oblate(a, e, mu, j2, body_radius);
        if (!o) {
            return std::nullopt;
        }
        const SecularRates r = rates_of(*o, i);
        return revolutions * (rotation_rate - r.raan) - days * (r.argp + r.mean_anomaly);
    };
    double lo = 0.8 * two_body;
    double hi = 1.25 * two_body;
    const auto below = excess(lo);
    const auto above = excess(hi);
    if (!below || !above) {
        return make_error<double>(below || above ? MathError::overflow : MathError::domain_error);
    }
    if (!(*below < 0.0) || !(*above > 0.0)) {
        return make_error<double>(MathError::domain_error);
    }
    return bisect([&](double a) { return excess(a).value_or(0.0); }, lo, hi, false);
}

auto walker(int total, int planes, int phasing, bool star) -> Result<std::vector<WalkerSlot>> {
    using Out = std::vector<WalkerSlot>;
    if (total < 1 || total > 100'000 || planes < 1 || total % planes != 0 || phasing < 0 ||
        phasing >= planes) {
        return make_error<Out>(MathError::domain_error);
    }
    const int per_plane = total / planes;
    Out out;
    out.reserve(static_cast<std::size_t>(total));
    for (int plane = 0; plane < planes; ++plane) {
        for (int slot = 0; slot < per_plane; ++slot) {
            const long long turns =
                (static_cast<long long>(slot) * planes + static_cast<long long>(phasing) * plane) % total;
            out.push_back({.plane = plane,
                           .slot = slot,
                           .raan = (star ? kPi : kTwoPi) * plane / planes,
                           .argument_of_latitude = kTwoPi * static_cast<double>(turns) / total});
        }
    }
    return out;
}

}  // namespace nimblecas::astro
