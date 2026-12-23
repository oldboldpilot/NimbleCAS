// Fuzz tests for nimblecas.orbit_perturbations (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.orbit_perturbations;

using namespace nimblecas;
using namespace nimblecas::astro;

template <>
struct std::formatter<Tle> {
    constexpr auto parse(std::format_parse_context& context) { return context.begin(); }
    auto format(const Tle& t, auto& context) const {
        return std::format_to(context.out(), "Tle({}, {}, {}, {}, {}, {}, {}, {}, {})", t.epoch_year, t.epoch_day,
                              t.bstar, t.inclination, t.raan, t.eccentricity, t.argp, t.mean_anomaly, t.mean_motion);
    }
};

namespace {

constexpr double kMu = 398600.4418;
constexpr double kRadius = 6378.137;
constexpr double kPi = std::numbers::pi;

auto length(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
auto gap(const Vec3& a, const Vec3& b) -> double { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]); }
auto pick(fuzz::Source& s, double lo, double hi) -> double { return lo + (hi - lo) * s.unit(); }
auto hostile(fuzz::Source& s, double usual, double chance = 0.05) -> double {
    return s.chance(chance) ? fuzz::any_real().draw(s) : usual;
}

auto vectors() -> fuzz::Domain<Vec3> {
    return {.draw = [](fuzz::Source& s) {
        const double scale = std::pow(10.0, pick(s, 2.0, 5.0));
        Vec3 v{};
        for (double& x : v) {
            x = hostile(s, scale * pick(s, -1.0, 1.0));
        }
        if (s.chance(0.05)) {
            v = {0.0, 0.0, s.chance(0.5) ? 0.0 : 7000.0};
        }
        return v;
    }};
}
// A bound orbit about the Earth above the surface.
auto orbits() -> fuzz::Domain<State> {
    return {.draw = [](fuzz::Source& s) {
        const double perigee = pick(s, 6700.0, 12000.0);
        const double e = s.chance(0.2) ? 0.0 : pick(s, 0.0, 0.5);
        const double i = s.chance(0.1) ? 0.0 : pick(s, 0.0, 2.8);
        const ClassicalElements el{perigee * (1.0 + e), e, i, pick(s, 0.0, 6.2), pick(s, 0.0, 6.2),
                                   pick(s, -3.1, 3.1)};
        return *state_from_classical(el, kMu);
    }};
}
auto states() -> fuzz::Domain<State> {
    return {.draw = [](fuzz::Source& s) {
        if (s.chance(0.7)) {
            return orbits().draw(s);
        }
        State out{vectors().draw(s), vectors().draw(s)};
        if (s.chance(0.2)) {
            out.v = out.r;  // rectilinear
        }
        return out;
    }};
}
// A field of degree at most 8; sometimes ill shaped or not finite.
auto fields() -> fuzz::Domain<GravityField> {
    return {.draw = [](fuzz::Source& s) {
        GravityField f{.mu = hostile(s, kMu, 0.03), .radius = hostile(s, kRadius, 0.03)};
        const std::size_t degree = s.below(9);
        for (std::size_t n = 0; n <= degree; ++n) {
            f.c.emplace_back(n + 1, 0.0);
            f.s.emplace_back(n + 1, 0.0);
            for (std::size_t m = 0; m <= n; ++m) {
                f.c.at(n).at(m) = hostile(s, 1e-3 * pick(s, -1.0, 1.0), 0.005);
                f.s.at(n).at(m) = m == 0 ? 0.0 : 1e-3 * pick(s, -1.0, 1.0);
            }
        }
        if (s.chance(0.04)) {
            f.s.back().pop_back();
        }
        return f;
    }};
}
auto airs() -> fuzz::Domain<Atmosphere> {
    return {.draw = [](fuzz::Source& s) {
        return Atmosphere{hostile(s, pick(s, 0.0, 1e-2)), hostile(s, 400.0), hostile(s, pick(s, 20.0, 100.0)),
                          hostile(s, kRadius), hostile(s, pick(s, 0.0, 1e-4))};
    }};
}
auto scalars(double lo, double hi) -> fuzz::Domain<double> {
    return {.draw = [lo, hi](fuzz::Source& s) { return hostile(s, pick(s, lo, hi)); }};
}
auto equinoctials() -> fuzz::Domain<EquinoctialElements> {
    return {.draw = [](fuzz::Source& s) {
        return EquinoctialElements{hostile(s, pick(s, 100.0, 5e4)), hostile(s, pick(s, -1.2, 1.2)),
                                   hostile(s, pick(s, -1.2, 1.2)), hostile(s, pick(s, -2.0, 2.0)),
                                   hostile(s, pick(s, -2.0, 2.0)), hostile(s, pick(s, -7.0, 7.0))};
    }};
}
auto keplers() -> fuzz::Domain<KeplerElements> {
    return {.draw = [](fuzz::Source& s) {
        return KeplerElements{hostile(s, pick(s, -10.0, 5e4)), hostile(s, pick(s, -0.1, 1.1)),
                              hostile(s, pick(s, 0.0, 3.2)), hostile(s, pick(s, -7.0, 7.0)),
                              hostile(s, pick(s, -7.0, 7.0)), hostile(s, pick(s, -7.0, 7.0))};
    }};
}

// A low-orbit element set around which SGP4 and SDP4 are exercised.
auto tles() -> fuzz::Domain<Tle> {
    return {.draw = [](fuzz::Source& s) {
        Tle t{.number = "1", .epoch_year = 2000 + static_cast<int>(s.below(40)), .epoch_day = pick(s, 1.0, 366.0)};
        const bool deep = s.chance(0.4);
        const double revs = deep ? (s.chance(0.5) ? (s.chance(0.5) ? 1.0027 : 2.0056) : pick(s, 0.05, 6.3))
                                 : pick(s, 6.5, 16.6);
        t.mean_motion = hostile(s, revs * 2.0 * kPi / 1440.0, 0.02);
        t.eccentricity = hostile(s, s.chance(0.2) ? 0.0 : (deep ? pick(s, 0.0, 0.97) : pick(s, 0.0, 0.2)), 0.02);
        t.inclination = hostile(s, s.chance(0.2) ? pick(s, 0.0, 0.01) : pick(s, 0.0, 3.14159), 0.02);
        t.raan = pick(s, 0.0, 6.28);
        t.argp = pick(s, 0.0, 6.28);
        t.mean_anomaly = pick(s, 0.0, 6.28);
        t.bstar = hostile(s, pick(s, -1e-4, 1e-3), 0.02);
        return t;
    }};
}
// The first or second line of a set, mostly the one asked for, often damaged.
auto printable(bool second) -> fuzz::Domain<std::string> {
    return {.draw = [second](fuzz::Source& s) {
        constexpr std::string_view base1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753";
        std::string out{base1};
        if (second != s.chance(0.1)) {
            out = "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667";
        }
        constexpr std::string_view alphabet = " .+-0123456789AXz";
        for (std::uint64_t k = s.chance(0.5) ? 0 : s.below(4); k > 0; --k) {
            out.at(s.below(out.size())) = alphabet.at(s.below(alphabet.size()));
        }
        if (s.chance(0.1)) {
            out.resize(s.below(out.size() + 1));
        }
        return out;
    }};
}

auto flat(const State& s) -> std::array<Vec3, 2> { return {s.r, s.v}; }
auto flat(const EquinoctialElements& e) -> std::array<double, 6> { return {e.p, e.f, e.g, e.h, e.k, e.l}; }
auto flat(const KeplerElements& e) -> std::array<double, 6> {
    return {e.a, e.e, e.i, e.raan, e.argp, e.mean_anomaly};
}
auto flat(const Tle& t) -> std::array<double, 9> {
    return {t.epoch_day, t.bstar, t.inclination, t.raan, t.eccentricity, t.argp, t.mean_anomaly, t.mean_motion,
            t.ndot};
}

auto unit_disturbance(double, const State&) -> Result<Vec3> { return Vec3{1e-6, -2e-6, 5e-7}; }

// --- Laws ----------------------------------------------------------------------------------------

// The acceleration is the gradient of the potential.
auto gradient_of_potential(const GravityField& f, const Vec3& direction, double height) -> fuzz::Verdict {
    const double n = length(direction);
    if (!std::isfinite(n) || !(n > 0.0) || !(f.mu == kMu) || !(f.radius == kRadius)) {
        return fuzz::skip();
    }
    // A difference quotient loses everything when one coefficient dwarfs the others.
    const auto modest = [](const std::vector<std::vector<double>>& rows) {
        return std::ranges::all_of(rows, [](const auto& row) {
            return std::ranges::all_of(row, [](double x) { return std::abs(x) <= 1.0; });
        });
    };
    if (!modest(f.c) || !modest(f.s)) {
        return fuzz::skip();
    }
    const Vec3 r{direction[0] / n * height, direction[1] / n * height, direction[2] / n * height};
    const auto g = harmonic_acceleration(f, r);
    if (!g) {
        return fuzz::skip();
    }
    // The potential is the larger of the two and can overflow where the acceleration does not.
    const auto centre = harmonic_potential(f, r);
    if (!centre || !(std::abs(*centre) < 1e300)) {
        return fuzz::skip();
    }
    Vec3 difference{};
    const double scale = std::abs(*centre);
    for (std::size_t i = 0; i < 3; ++i) {
        const double h = 0.3;
        const auto at = [&](double step) {
            Vec3 p = r;
            p.at(i) += step;
            return *harmonic_potential(f, p);
        };
        difference.at(i) = (-at(2 * h) + 8 * at(h) - 8 * at(-h) + at(-2 * h)) / (12 * h);
    }
    return gap(*g, difference) <= 1e-7 * (length(*g) + scale / height) + 1e-15 * f.mu / height
               ? fuzz::pass()
               : fuzz::Verdict{std::format("off by {} of {}", gap(*g, difference), length(*g))};
}

// Turning the field about the axis turns the acceleration with it.
auto rotation_about_axis(const Vec3& r, double turn) -> fuzz::Verdict {
    const auto field = zonal_field(kMu, kRadius, std::array{1.1e-3, -2.5e-6, -1.6e-6, 2e-7});
    const auto a = harmonic_acceleration(*field, r);
    const double c = std::cos(turn);
    const double s = std::sin(turn);
    const auto spin = [&](const Vec3& v) { return Vec3{c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]}; };
    const auto b = harmonic_acceleration(*field, spin(r));
    if (!a || !b) {
        return fuzz::skip();
    }
    return gap(spin(*a), *b) <= 1e-12 * length(*a) + 1e-18 ? fuzz::pass() : fuzz::Verdict{"zonal field is not"};
}

auto three_formulations(const State& start, double span) -> fuzz::Verdict {
    const auto field = zonal_field(kMu, kRadius, std::array{1.08263e-3, -2.5e-6});
    const Acceleration extra = [&](double, const State& s) { return harmonic_acceleration(*field, s.r); };
    const Integration how{.tolerance = 1e-12};
    const auto a = cowell(start, 0.0, span, kMu, extra, how);
    const auto b = encke(start, 0.0, span, kMu, extra, how);
    const auto c = gauss_variation(start, 0.0, span, kMu, extra, how);
    if (!a || !b || !c) {
        return "one of them refused";
    }
    const double allowed = 1e-4;
    if (gap(a->r, b->r) > allowed || gap(a->r, c->r) > allowed) {
        return std::format("Encke {} Gauss {} from Cowell", gap(a->r, b->r), gap(a->r, c->r));
    }
    const auto back = cowell(*a, span, 0.0, kMu, extra, how);
    if (!back || gap(back->r, start.r) > allowed) {
        return "no way back";
    }
    // Energy in the static field, and the momentum about its axis.
    const auto energy = [&](const State& s) {
        return 0.5 * (s.v[0] * s.v[0] + s.v[1] * s.v[1] + s.v[2] * s.v[2]) - kMu / length(s.r) -
               *harmonic_potential(*field, s.r);
    };
    const auto spin = [](const State& s) { return s.r[0] * s.v[1] - s.r[1] * s.v[0]; };
    return std::abs(energy(*a) - energy(start)) <= 1e-8 && std::abs(spin(*a) - spin(start)) <= 1e-4
               ? fuzz::pass()
               : fuzz::Verdict{"energy or momentum drifts"};
}

// A fall with little angular momentum passes the centre closely: the right answer or a refusal.
auto close_passages(const Vec3& r, const Vec3& v, double speed, double span) -> fuzz::Verdict {
    const double distance = length(r);
    if (!(distance > 1e-3) || !(distance < 1e3) || !(length(v) > 1e-3) || !(length(v) < 1e3)) {
        return fuzz::skip();
    }
    const double a = 1.0 / distance;
    const double b = speed / length(v);
    const State start{{a * r[0], a * r[1], a * r[2]}, {b * v[0], b * v[1], b * v[2]}};
    const auto exact = propagate(start, span, 1.0);
    if (!exact || length(exact->r) < 0.1) {
        return fuzz::skip();
    }
    const Acceleration none = [](double, const State&) -> Result<Vec3> { return Vec3{}; };
    for (const auto& end : {cowell(start, 0.0, span, 1.0, none, {}), gauss_variation(start, 0.0, span, 1.0, none, {})}) {
        if (end && gap(end->r, exact->r) > 1e-5) {
            return std::format("off by {}", gap(end->r, exact->r));
        }
    }
    return fuzz::pass();
}

// Far from the disturbing body its pull is the tide mu (3 (r.n) n - r) / d^3.
auto third_body_is_a_tide(const Vec3& r, const Vec3& direction) -> fuzz::Verdict {
    const double n = length(direction);
    const double size = length(r);
    if (!(n > 0.0) || !std::isfinite(n) || !(size > 0.0) || !(size < 1e6)) {
        return fuzz::skip();
    }
    const double d = 1e5 * size;
    const Vec3 u{direction[0] / n, direction[1] / n, direction[2] / n};
    const auto a = third_body(r, {d * u[0], d * u[1], d * u[2]}, 1.0);
    if (!a) {
        return fuzz::skip();
    }
    const double along = r[0] * u[0] + r[1] * u[1] + r[2] * u[2];
    const Vec3 tide{(3 * along * u[0] - r[0]) / d / d / d, (3 * along * u[1] - r[1]) / d / d / d,
                    (3 * along * u[2] - r[2]) / d / d / d};
    return gap(*a, tide) <= 1e-4 * length(tide) ? fuzz::pass()
                                                 : fuzz::Verdict{std::format("{}", gap(*a, tide) / length(tide))};
}

// With the body close by, the plain difference of the two pulls loses nothing and must agree.
auto third_body_is_the_difference(const Vec3& r, const Vec3& direction, double distance) -> fuzz::Verdict {
    const double n = length(direction);
    const double size = length(r);
    if (!(n > 0.0) || !std::isfinite(n) || !(size > 0.0) || !(size < 1e6)) {
        return fuzz::skip();
    }
    const double d = distance * size;
    const Vec3 body{direction[0] / n * d, direction[1] / n * d, direction[2] / n * d};
    const Vec3 to{body[0] - r[0], body[1] - r[1], body[2] - r[2]};
    const double near = length(to);
    if (!(near > 0.5 * size)) {
        return fuzz::skip();
    }
    const auto a = third_body(r, body, 1.0);
    if (!a) {
        return "refused";
    }
    Vec3 plain{};
    for (std::size_t i = 0; i < 3; ++i) {
        plain.at(i) = to.at(i) / near / near / near - body.at(i) / d / d / d;
    }
    return gap(*a, plain) <= 1e-13 * (1.0 / near / near + 1.0 / d / d) ? fuzz::pass() : fuzz::Verdict{"differs"};
}

// SGP4's velocity is the derivative of its position only to the accuracy of the theory, which
// leaves derivatives of periodic terms out. An element set whose perigee is inside the atmosphere
// has drag terms that the velocity does not follow (python-sgp4 gives the same 3 per cent).
auto sgp4_moves_as_it_says(const Tle& tle, double minutes) -> fuzz::Verdict {
    const auto satellite = sgp4_initialize(tle, Sgp4Gravity::wgs72, Sgp4Mode::improved);
    // Below a third of a revolution a day the lunar periodics move faster than the orbit, and their
    // derivatives are among those left out (10 per cent at 73 days, in python-sgp4 too).
    if (!satellite || tle.mean_motion < 0.00145 || tle.eccentricity > 0.7 || !(tle.eccentricity >= 0.0) || tle.inclination < 0.21 ||
        tle.inclination > 2.9 ||
        std::pow(0.0743669161 / tle.mean_motion, 2.0 / 3.0) * (1.0 - tle.eccentricity) < 1.03 || std::abs(minutes) > 1440.0 || std::abs(tle.bstar) > 2e-3) {
        return fuzz::skip();
    }
    const auto a = sgp4(*satellite, minutes - 0.01);
    const auto b = sgp4(*satellite, minutes);
    const auto c = sgp4(*satellite, minutes + 0.01);
    if (!a || !b || !c) {
        return fuzz::skip();
    }
    Vec3 rate{};
    for (std::size_t i = 0; i < 3; ++i) {
        rate.at(i) = (c->r.at(i) - a->r.at(i)) / 1.2;  // per second
    }
    return gap(rate, b->v) <= 3e-2 * length(b->v) ? fuzz::pass()
                                                   : fuzz::Verdict{std::format("{}", gap(rate, b->v) / length(b->v))};
}

// The same state whatever was asked before, and the mean elements are those of the set at epoch.
auto sgp4_is_a_function(const Tle& tle, double minutes) -> fuzz::Verdict {
    const auto one = sgp4_initialize(tle, Sgp4Gravity::wgs72, Sgp4Mode::afspc);
    if (!one) {
        return fuzz::skip();
    }
    const auto before = sgp4(*one, minutes);
    static_cast<void>(sgp4(*one, -minutes));
    const auto after = sgp4(*one, minutes);
    if (before.has_value() != after.has_value()) {
        return "depends on history";
    }
    return !before || (before->r == after->r && before->v == after->v) ? fuzz::pass()
                                                                       : fuzz::Verdict{"depends on history"};
}

auto decay_loses_energy(double a, double e, double ballistic) -> fuzz::Verdict {
    const Atmosphere air{3e-3, 400.0, 60.0, kRadius, 0.0};
    const auto d = decay_rates(a, e, kMu, ballistic, air);
    if (!d) {
        return fuzz::skip();
    }
    if (d->a > 0.0 || d->e > 0.0) {
        return std::format("grows: {} {}", d->a, d->e);
    }
    const auto twice = decay_rates(a, e, kMu, 2.0 * ballistic, air);
    return twice && std::abs(twice->a - 2.0 * d->a) <= 1e-12 * std::abs(d->a) ? fuzz::pass()
                                                                               : fuzz::Verdict{"not linear in Cd A/m"};
}

}  // namespace

auto main() -> int {
    fuzz::Suite suite("nimblecas.orbit_perturbations", 500);
    const auto time = scalars(-20000.0, 20000.0);
    const Integration quick{.tolerance = 1e-9, .max_steps = 2000};
    const auto states_ = states();

    suite.function("zonal_field",
                   [](double mu, double radius, const std::vector<double>& j) {
                       return zonal_field(mu, radius, j).transform([](const GravityField& f) { return f.c; });
                   },
                   scalars(-1.0, 1e6), scalars(-1.0, 1e4), fuzz::vectors_of(fuzz::any_real(), 0, 8))
        .function("harmonic_acceleration", harmonic_acceleration, fields(), vectors())
        .function("harmonic_potential", harmonic_potential, fields(), vectors())
        .function("third_body", third_body, vectors(), vectors(), scalars(-1.0, 1e11))
        .function("air_density", air_density, airs(), time)
        .function("drag", drag, states_, scalars(-1e-6, 1e-4), airs())
        .function("solar_pressure",
                  [](const Vec3& r, const Vec3& sun, double c, double p) {
                      // The sun beyond its own radius.
                      return solar_pressure(r, {1e4 * sun[0], 1e4 * sun[1], 1e4 * sun[2]}, c, {p, 1.5e8, kRadius, 695700.0});
                  },
                  vectors(), vectors(), scalars(-0.1, 1.0), scalars(-1e-6, 1e-5))
        .function("relativity", relativity, states_, scalars(-1.0, 1e6), scalars(-1.0, 3e5))
        .function("local_components", local_components, states_, vectors())
        .function("cowell",
                  [quick](const State& s, double t) {
                      return cowell(s, 0.0, t, kMu, unit_disturbance, quick).transform([](const State& x) { return flat(x); });
                  },
                  states_, time)
        .function("encke",
                  [quick](const State& s, double t) {
                      return encke(s, 0.0, t, kMu, unit_disturbance, quick).transform([](const State& x) { return flat(x); });
                  },
                  states_, time)
        .function("gauss_variation",
                  [quick](const State& s, double t) {
                      return gauss_variation(s, 0.0, t, kMu, unit_disturbance, quick)
                          .transform([](const State& x) { return flat(x); });
                  },
                  states_, time)
        .function("gauss_rates",
                  [](const EquinoctialElements& e, const Vec3& a, double mu) {
                      return gauss_rates(e, a, mu).transform([](const EquinoctialElements& x) { return flat(x); });
                  },
                  equinoctials(), vectors(), scalars(-1.0, 1e6))
        .function("lagrange_rates",
                  [](const KeplerElements& e, const KeplerElements& g, double mu) {
                      return lagrange_rates(e, g, mu).transform([](const KeplerElements& x) { return flat(x); });
                  },
                  keplers(), keplers(), scalars(-1.0, 1e6))
        .function("averaged_elements",
                  [quick](const State& s, int samples) {
                      return averaged_elements(s, kMu, unit_disturbance, samples, quick)
                          .transform([](const EquinoctialElements& x) { return flat(x); });
                  },
                  states_,
                  fuzz::mapped(fuzz::integers(-1, 70), [](std::int64_t v) { return static_cast<int>(v); }))
        .function("decay_rates",
                  [](double a, double e, double b, const Atmosphere& air) {
                      return decay_rates(a, e, kMu, b, air).transform(
                          [](const DecayRates& d) { return std::array{d.a, d.e}; });
                  },
                  scalars(6000.0, 3e4), scalars(-0.1, 1.0), scalars(-1e-6, 1e-4), airs())
        .function("orbital_lifetime",
                  [](double a, double e, double b, const Atmosphere& air, double floor, double limit) {
                      return orbital_lifetime(a, e, kMu, b, air, floor, limit);
                  },
                  scalars(6500.0, 8000.0), scalars(-0.01, 0.1), scalars(-1e-6, 1e-4), airs(), scalars(50.0, 200.0),
                  scalars(-1.0, 1e5))
        .function("parse_tle",
                  [](const std::string& a, const std::string& b) {
                      return parse_tle(a, b).transform([](const Tle& t) { return flat(t); });
                  },
                  printable(false), printable(true))
        .function("sgp4_initialize",
                  [](const Tle& t) {
                      return sgp4_initialize(t, Sgp4Gravity::wgs84, Sgp4Mode::improved)
                          .transform([](const Sgp4& s) { return std::array{s.deep_space ? 1.0 : 0.0}; });
                  },
                  tles())
        .function("sgp4",
                  [](const Tle& t, double minutes) {
                      const auto s = sgp4_initialize(t, Sgp4Gravity::wgs72, Sgp4Mode::improved);
                      return s.and_then([&](const Sgp4& x) { return sgp4(x, minutes); })
                          .transform([](const State& x) { return flat(x); });
                  },
                  tles(), scalars(-1e5, 1e5));

    const auto height = fuzz::reals(7000.0, 30000.0);
    suite.law("gradient_of_potential", gradient_of_potential, fields(), vectors(), height)
        .law("rotation_about_axis", rotation_about_axis, vectors(), fuzz::reals(-7.0, 7.0))
        .law("three_formulations", three_formulations, orbits(), fuzz::reals(-6000.0, 6000.0))
        .law("close_passages", close_passages, vectors(), vectors(), fuzz::magnitudes(-9.0, -1.0),
             fuzz::reals(-9.0, 9.0))
        .law("third_body_is_a_tide", third_body_is_a_tide, vectors(), vectors())
        .law("third_body_is_the_difference", third_body_is_the_difference, vectors(), vectors(),
             fuzz::reals(0.1, 10.0))
        .law("sgp4_moves_as_it_says", sgp4_moves_as_it_says, tles(), fuzz::reals(-1440.0, 1440.0))
        .law("sgp4_is_a_function", sgp4_is_a_function, tles(), time)
        .law("decay_loses_energy", decay_loses_energy, fuzz::reals(6500.0, 9000.0), fuzz::reals(0.0, 0.5),
             fuzz::reals(0.0, 1e-4));
    return suite.run();
}
