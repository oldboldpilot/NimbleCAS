// Fuzz tests for nimblecas.celestial (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every symbolic form evaluated at numbers and held against the mechanics it describes: Kepler's
// equation solved by iteration, Newton's law in a rotating frame, conserved quantities, canonical
// equations, and speeds from the energy of an orbit.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.powerseries;
import nimblecas.vectorcalc;
import nimblecas.bigrational;
import nimblecas.dynamics;
import nimblecas.mechanics;
import nimblecas.evalnum;
import nimblecas.celestial;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::celestial;
using fuzz::Verdict;

namespace {

using Values = std::unordered_map<std::string, double>;
using Doubles = std::vector<double>;
constexpr double kNone = std::numeric_limits<double>::quiet_NaN();

// NaN for an expression without a value, which no comparison accepts.
[[nodiscard]] auto at(const Expr& e, const Values& v) -> double { return eval_double(e, v).value_or(kNone); }
[[nodiscard]] auto at(const Result<Expr>& e, const Values& v) -> double {
    return e.and_then([&](const Expr& x) { return eval_double(x, v); }).value_or(kNone);
}
[[nodiscard]] auto all_at(const ExprVector& e, const Values& v) -> Doubles {
    Doubles out;
    std::ranges::transform(e, std::back_inserter(out), [&](const Expr& x) { return at(x, v); });
    return out;
}
[[nodiscard]] auto near(double a, double b, double tol) -> bool { return std::abs(a - b) <= tol; }
[[nodiscard]] auto close(double a, double b) -> bool { return near(a, b, 1e-11 * (1.0 + std::abs(a) + std::abs(b))); }
[[nodiscard]] auto close(const Doubles& a, const Doubles& b, double tol = 1e-11) -> bool {
    return std::ranges::equal(a, b, [tol](double x, double y) { return near(x, y, tol * (1.0 + std::abs(x) + std::abs(y))); });
}
[[nodiscard]] auto broken(std::string_view what, double got, double want) -> Verdict {
    return std::format("{}: {:.17g} instead of {:.17g}", what, got, want);
}
[[nodiscard]] auto sym(std::string_view name) -> Expr { return Expr::symbol(std::string(name)); }
[[nodiscard]] auto holds(bool right, std::string_view what) -> Verdict { return right ? fuzz::pass() : Verdict{std::string(what)}; }
[[nodiscard]] auto cross(const Doubles& a, const Doubles& b) -> Doubles {
    return {a.at(1) * b.at(2) - a.at(2) * b.at(1), a.at(2) * b.at(0) - a.at(0) * b.at(2), a.at(0) * b.at(1) - a.at(1) * b.at(0)};
}
[[nodiscard]] auto dot(const Doubles& a, const Doubles& b) -> double { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); }

// Numbers from a drawn seed.
class Draw {
public:
    explicit Draw(std::int64_t seed) : engine_(static_cast<std::uint64_t>(seed)) {}
    [[nodiscard]] auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(engine_() >> 11U) * 0x1p-53; }
    [[nodiscard]] auto whole(std::int64_t lo, std::int64_t hi) -> std::int64_t { return lo + static_cast<std::int64_t>(engine_() % static_cast<std::uint64_t>(hi - lo + 1)); }

private:
    std::mt19937_64 engine_;
};

// --- Kepler's equation -------------------------------------------------------

[[nodiscard]] auto eccentric_anomaly(double e, double mean) -> double {
    double big = mean;
    for (int i = 0; i < 100; ++i) {
        big = mean + e * std::sin(big);  // a contraction for e < 1, fast for the small e used here
    }
    return big;
}
auto kepler_law(std::int64_t order, double e, double mean) -> Verdict {
    const auto n = static_cast<std::size_t>(order);
    const double big = eccentric_anomaly(e, mean);
    const double distance = 1.0 - e * std::cos(big);
    const double truth = mean + std::remainder(2.0 * std::atan2(std::sqrt(1.0 + e) * std::sin(big / 2.0), std::sqrt(1.0 - e) * std::cos(big / 2.0)) - mean, 2.0 * std::numbers::pi);
    // The series in e converge below e = 0.6627; what is left out is of the first order omitted.
    const double left = 4.0 * std::pow(e / 0.6627, static_cast<double>(order + 1)) + 1e-14;
    const auto check = [&](std::string_view what, const Result<EccentricitySeries>& series, Harmonic kind, double want, double allowed) -> Verdict {
        return series
            .transform([&](const EccentricitySeries& s) -> Verdict {
                const double got = s.evaluate(e, mean);
                if (!near(got, want, allowed)) {
                    return broken(what, got, want);
                }
                if (s.kind() != kind || s.order() != n || !near(at(s.to_expr("x", "y"), {{"x", e}, {"y", mean}}), got, 1e-12)) {
                    return std::format("{}: the expression is another function", what);
                }
                return holds(std::ranges::all_of(s.terms(), [&](const FourierTerm& t) { return t.power <= n && s.coefficient(t.power, t.harmonic) == t.coefficient; }) &&
                                 s.coefficient(n + 1, 1).is_zero(),
                             "coefficients");
            })
            .value_or(std::format("{}: refused", what));
    };
    const auto bound = eccentric_anomaly_remainder_bound(n, e);
    const double proved = bound.value_or(kNone);
    for (const Verdict& v : {check("E - M", eccentric_anomaly_series(n), Harmonic::sine, big - mean, proved + 1e-14),
                             check("true anomaly", equation_of_centre_series(n), Harmonic::sine, truth - mean, 4.0 * left),
                             check("radius", radius_series(n), Harmonic::cosine, distance, left),
                             check("inverse radius", inverse_radius_series(n), Harmonic::cosine, 1.0 / distance, 4.0 * left)}) {
        if (v) {
            return v;
        }
    }
    return proved <= 60.0 * left ? fuzz::pass() : broken("the bound is loose", proved, left);
}
// The Bessel function by its integral over a period, for which equal steps converge at once.
auto bessel_law(std::int64_t n, std::int64_t s, double e) -> Verdict {
    double want = 0.0;
    for (int k = 0; k < 64; ++k) {
        const double angle = 2.0 * std::numbers::pi * k / 64.0;
        want += std::cos(static_cast<double>(n) * angle - static_cast<double>(s) * e * std::sin(angle)) / 64.0;
    }
    return bessel_j_series(n, s, 13)
        .transform([&](const PowerSeries& j) {
            double got = 0.0;
            for (std::size_t k = 14; k-- > 0;) {
                const Rational c = j.coefficient(k);
                got = got * e + static_cast<double>(c.numerator()) / static_cast<double>(c.denominator());
            }
            return near(got, want, 1e-15 + 2.0 * std::pow(std::abs(static_cast<double>(s)) * e / 2.0, 14.0) / 5040.0) ? fuzz::pass() : broken("Bessel function", got, want);
        })
        .value_or("refused");
}
// Position after a time t from that series, and from the eccentric anomaly.
auto fg_law(double e, double from, double step, double mu) -> Verdict {
    const double a = 1.3;
    const double n = std::sqrt(mu / (a * a * a));
    const double t = step / n;
    const double start = from + e * std::sin(from);  // eccentric anomaly at the start
    const double mean = start - e * std::sin(start);
    const double turned = eccentric_anomaly(e, mean + step) - start;
    const double r0 = a * (1.0 - e * std::cos(start));
    const double root = std::sqrt(1.0 - e * e);
    const Doubles r{a * (std::cos(start) - e), a * root * std::sin(start)};
    const Doubles v{-a * a * n / r0 * std::sin(start), a * a * n * root / r0 * std::cos(start)};
    const double f = 1.0 - a / r0 * (1.0 - std::cos(turned));
    const double g = t - (turned - std::sin(turned)) / n;
    const double u = mu / (r0 * r0 * r0);
    const Values values{{"u", u}, {"p", dot(r, v) / (r0 * r0)}, {"q", dot(v, v) / (r0 * r0) - u}, {"s", t}};
    static const Result<FGSeries> series = fg_series(7);
    return series
        .transform([&](const FGSeries& s) {
            const double got_f = at(s.f("s"), values);
            const double got_g = at(s.g("s"), values);
            // A step of 0.1 radians at the least distance 0.6 a; the eighth order is left out.
            const double left = 40.0 * std::pow(std::abs(step) / (1.0 - e), 8.0) + 1e-14;
            return s.order == 7 && near(got_f, f, left) && near(got_g * n, g * n, left) ? fuzz::pass() : broken("f", got_f, f);
        })
        .value_or("refused");
}
auto stumpff_law(double z, std::int64_t k) -> Verdict {
    const double root = std::sqrt(std::abs(z));
    // c_0 and c_1 are cosine and sine; the others follow from c_k = 1/k! - z c_(k+2).
    double c = z > 0.0 ? (k % 2 == 0 ? std::cos(root) : std::sin(root) / root) : (k % 2 == 0 ? std::cosh(root) : std::sinh(root) / root);
    double factorial = 1.0;
    for (std::int64_t j = k % 2; j < k; j += 2) {
        c = (1.0 / factorial - c) / z;
        factorial *= static_cast<double>((j + 1) * (j + 2));
    }
    const StumpffBranch branch = z > 0.0 ? StumpffBranch::elliptic : StumpffBranch::hyperbolic;
    const double closed = k == 2 ? at(stumpff_c(sym("z"), branch), {{"z", z}}) : k == 3 ? at(stumpff_s(sym("z"), branch), {{"z", z}}) : c;
    return stumpff_series(static_cast<std::size_t>(k), 7)
        .transform([&](const PowerSeries& s) {
            double got = 0.0;
            for (std::size_t j = 8; j-- > 0;) {
                const Rational q = s.coefficient(j);
                got = got * z + static_cast<double>(q.numerator()) / static_cast<double>(q.denominator());
            }
            // The first term left out is z^8 / (16 + k)!, and the closed form loses digits near 0.
            const double left = 2.0 * std::pow(std::abs(z), 8.0) / std::tgamma(17.0 + static_cast<double>(k));
            return near(got, c, left + 1e-12) && near(closed, c, 1e-12) ? fuzz::pass() : broken("Stumpff function", got, c);
        })
        .value_or("refused");
}

// --- Orbits in space ---------------------------------------------------------

auto elements_law(std::int64_t seed, double e, double inclination) -> Verdict {
    Draw u(seed);
    const double pi = std::numbers::pi;
    const double p = u.between(0.5, 3.0);
    const double mu = u.between(0.5, 3.0);
    const double raan = u.between(0.0, 2.0 * pi);
    const double argp = u.between(0.0, 2.0 * pi);
    const double nu = u.between(-0.9 * pi, 0.9 * pi);
    const Values v{{"p", p}, {"e", e}, {"i", inclination}, {"O", raan}, {"w", argp}, {"nu", nu}, {"mu", mu}};
    Doubles rotation;
    for (const ExprVector& row : perifocal_to_inertial(sym("O"), sym("i"), sym("w"))) {
        rotation.append_range(all_at(row, v));
    }
    static const Result<ElementsRoundTrip> proof = verify_elements_round_trip();
    const bool proved = proof.transform([](const ElementsRoundTrip& t) { return t.rotation_orthogonal && t.radius && t.angular_momentum && t.eccentricity_vector && t.energy; }).value_or(false);
    return elements_to_state({.p = sym("p"), .e = sym("e"), .i = sym("i"), .raan = sym("O"), .argp = sym("w"), .nu = sym("nu")}, sym("mu"))
        .transform([&](const StateVector& s) -> Verdict {
            const Doubles r = all_at(s.r, v);
            const Doubles w = all_at(s.v, v);
            const double distance = std::sqrt(dot(r, r));
            // The elements read back from the state.
            const Doubles h = cross(r, w);
            const double size = std::sqrt(dot(h, h));
            const Doubles node{-h.at(1), h.at(0), 0.0};
            Doubles shape = cross(w, h);
            for (std::size_t k = 0; k < 3; ++k) {
                shape.at(k) = shape.at(k) / mu - r.at(k) / distance;
            }
            const auto turn = [&](const Doubles& from, const Doubles& to) {  // about h
                return std::atan2(dot(cross(from, to), h) / size, dot(from, to));
            };
            const auto same_angle = [&](double a, double b) { return near(std::remainder(a - b, 2.0 * pi), 0.0, 1e-9 / e); };
            const bool right = close(distance, p / (1.0 + e * std::cos(nu))) && close(size * size / mu, p) && close(h.at(2) / size, std::cos(inclination)) &&
                               close(std::sqrt(dot(shape, shape)), e) && close(dot(w, w) / 2.0 - mu / distance, -mu * (1.0 - e * e) / (2.0 * p)) &&
                               same_angle(std::atan2(node.at(1), node.at(0)), raan) && same_angle(turn(node, shape), argp) && same_angle(turn(shape, r), nu);
            // The first column of the rotation is the direction of the least distance.
            const bool aimed = near(rotation.at(0), shape.at(0) / e, 1e-9 / e) && near(rotation.at(3), shape.at(1) / e, 1e-9 / e) && near(rotation.at(6), shape.at(2) / e, 1e-9 / e) &&
                               near(rotation.at(8), std::cos(inclination), 1e-14);
            return holds(right && aimed && proved, right ? "the rotation" : "elements of the state");
        })
        .value_or("refused");
}

// --- Three bodies ------------------------------------------------------------

// Two attracting masses at rest in a frame that turns once in 2 pi: attraction, centrifugal force
// and Coriolis force.
[[nodiscard]] auto rotating_field(double mu, const Doubles& s) -> Doubles {
    const auto pull = [&](double mass, double place, std::size_t k) {
        const double dx = s.at(0) - place;
        const double d = std::sqrt(dx * dx + s.at(1) * s.at(1) + s.at(2) * s.at(2));
        return -mass * (k == 0 ? dx : s.at(k)) / (d * d * d);
    };
    const auto both = [&](std::size_t k) { return pull(1.0 - mu, -mu, k) + pull(mu, 1.0 - mu, k); };
    return {s.at(3), s.at(4), s.at(5), both(0) + s.at(0) + 2.0 * s.at(4), both(1) + s.at(1) - 2.0 * s.at(3), both(2)};
}
[[nodiscard]] auto state_values(double mu, const Doubles& s) -> Values {
    return {{"m", mu}, {"x", s.at(0)}, {"y", s.at(1)}, {"z", s.at(2)}, {"xd", s.at(3)}, {"yd", s.at(4)}, {"zd", s.at(5)}};
}
auto three_body_law(double mu, std::int64_t seed) -> Verdict {
    Draw u(seed);
    Doubles s;
    std::generate_n(std::back_inserter(s), 6, [&] { return u.between(-1.5, 1.5); });
    const Doubles field = rotating_field(mu, s);
    static const Result<ExprVector> formula = cr3bp_vector_field(sym("m"));
    static const Result<bool> conserved = cr3bp_jacobi_conserved(sym("m"));
    static const Result<bool> triangular = cr3bp_verify_triangular(sym("m"));
    const auto distance = [&](double place) { return std::sqrt((s.at(0) - place) * (s.at(0) - place) + s.at(1) * s.at(1) + s.at(2) * s.at(2)); };
    const double potential = 0.5 * (s.at(0) * s.at(0) + s.at(1) * s.at(1)) + (1.0 - mu) / distance(-mu) + mu / distance(1.0 - mu);
    const double jacobi = 2.0 * potential - s.at(3) * s.at(3) - s.at(4) * s.at(4) - s.at(5) * s.at(5);
    const Values v = state_values(mu, s);
    if (!close(at(cr3bp_potential(sym("m")), v), potential) || !close(at(cr3bp_jacobi(sym("m")), v), jacobi)) {
        return "the potential";
    }
    const TriangularPoints points = cr3bp_triangular_points(sym("m"));
    for (const ExprVector& point : {points.l4, points.l5}) {
        Doubles rest = all_at(point, {{"m", mu}});
        rest.resize(6, 0.0);
        const Doubles still = rotating_field(mu, rest);
        if (!std::ranges::all_of(still, [](double f) { return near(f, 0.0, 1e-14); }) || near(rest.at(1), 0.0, 0.1)) {
            return "a triangular point is not at rest";
        }
    }
    return holds(formula.transform([&](const ExprVector& f) { return close(all_at(f, v), field, 1e-10); }).value_or(false) && conserved == true && triangular == true &&
                     all_at(points.l4, {{"m", mu}}).at(1) > 0.0,
                 "the field");
}
auto collinear_law(std::int64_t top, std::int64_t extra, std::int64_t which) -> Verdict {
    const std::int64_t bottom = 2 * top + extra;
    const double mu = static_cast<double>(top) / static_cast<double>(bottom);
    const CollinearPoint point = std::array{CollinearPoint::L1, CollinearPoint::L2, CollinearPoint::L3}.at(static_cast<std::size_t>(which));
    // The force along the axis falls or rises through 0 once in each region.
    const auto force = [&](double x) { return rotating_field(mu, {x, 0.0, 0.0, 0.0, 0.0, 0.0}).at(3); };
    double lo = which == 0 ? -mu : which == 1 ? 1.0 - mu : -2.0;
    double hi = which == 0 ? 1.0 - mu : which == 1 ? 2.0 : -mu;
    for (int i = 0; i < 100; ++i) {
        const double middle = std::midpoint(lo, hi);
        (force(middle) > 0.0 ? hi : lo) = middle;  // it grows with x between two poles
    }
    const auto width = BigRational::from_int(1).divide(BigRational::from_int(1'000'000'000'000));
    return zip_results(Rational::make(top, bottom), width)
        .and_then(unpacked([&](const Rational& m, const BigRational& w) {
            return zip_results(cr3bp_collinear_point(m, point, w), cr3bp_collinear_polynomial(m, point));
        }))
        .transform(unpacked([&](const RealAlgebraic& root, const RationalPoly& quintic) -> Verdict {
            const double a = root.interval.lo.to_double();
            const double b = root.interval.hi.to_double();
            if (!(a <= b) || b - a > 1.1e-12 || !near(a, lo, 1e-11)) {
                return broken("collinear point", a, lo);
            }
            // The polynomial of the root divides the quintic.
            const bool divides = quintic.divide(root.polynomial).transform([](const auto& d) { return d.remainder.is_zero(); }).value_or(false);
            return holds(quintic.degree() == 5 && divides, "the polynomial");
        }))
        .value_or("refused");
}
auto triangular_stability_law(std::int64_t top, std::int64_t extra, double lambda) -> Verdict {
    const std::int64_t bottom = 2 * top + extra;
    const double mu = static_cast<double>(top) / static_cast<double>(bottom);
    static const Result<ExprMatrix> matrix = cr3bp_l4_linearisation(sym("m"));
    static const Result<Expr> polynomial = cr3bp_l4_characteristic_polynomial(sym("m"), "s");
    static const Result<Expr> routh = cr3bp_routh_discriminant(sym("m"));
    const Doubles rest{0.5 - mu, std::sqrt(3.0) / 2.0, 0.0, 0.0, 0.0, 0.0};
    const std::array<std::size_t, 4> planar{0, 1, 3, 4};
    // The derivative of the field at L4 by differences.
    const auto slope = [&](std::size_t i, std::size_t j) {
        const auto moved = [&](double h) {
            Doubles s = rest;
            s.at(planar.at(j)) += h;
            return rotating_field(mu, s).at(planar.at(i));
        };
        return (8.0 * (moved(1e-3) - moved(-1e-3)) - (moved(2e-3) - moved(-2e-3))) / 12e-3;
    };
    const bool linear = matrix.transform([&](const ExprMatrix& a) {
        for (std::size_t i = 0; i < 4; ++i) {
            for (std::size_t j = 0; j < 4; ++j) {
                if (!near(at(a.at(i).at(j), {{"m", mu}}), slope(i, j), 1e-9)) {
                    return false;
                }
            }
        }
        return true;
    }).value_or(false);
    const double product = 27.0 * mu * (1.0 - mu);
    const double square = lambda * lambda;
    if (!linear || !close(at(polynomial, {{"m", mu}, {"s", lambda}}), square * square + square + product / 4.0) || !close(at(routh, {{"m", mu}}), 1.0 - product)) {
        return linear ? "the characteristic polynomial" : "the linear field at L4";
    }
    const std::int64_t exact = bottom * bottom - 27 * top * (bottom - top);  // the sign of 1 - 27 mu (1 - mu)
    return Rational::make(top, bottom)
        .and_then(cr3bp_l4_stability)
        .transform([&](const EvenSpectrum& s) { return holds(s.verdict == (exact > 0 ? SpectralStability::stable : exact < 0 ? SpectralStability::unstable : SpectralStability::degenerate), "the verdict"); })
        .value_or("refused");
}
auto routh_law(std::int64_t digits) -> Verdict {
    return BigRational::from_int(1)
        .divide(BigRational::from_int(static_cast<std::int64_t>(std::pow(10.0, static_cast<double>(digits)))))
        .and_then(routh_critical_mass_ratio)
        .transform([&](const RealAlgebraic& r) {
            const double want = 0.5 * (1.0 - std::sqrt(23.0 / 27.0));
            const double width = std::pow(10.0, -static_cast<double>(digits));
            return holds(r.irreducible && r.interval.lo.to_double() <= want + 1e-16 && r.interval.hi.to_double() >= want - 1e-16 && near(r.interval.lo.to_double(), want, 1.01 * width + 1e-16), "Routh's ratio");
        })
        .value_or("refused");
}

// --- Perturbations -----------------------------------------------------------

auto mean_law(std::int64_t seed) -> Verdict {
    Draw u(seed);
    const Expr angle = sym("w");
    std::vector<Expr> terms;
    for (std::int64_t n = u.whole(1, 4); n > 0; --n) {
        terms.push_back(Expr::product({Expr::integer(u.whole(-5, 5)), Expr::power(Expr::apply("sin", {angle}), Expr::integer(u.whole(0, 5))),
                                       Expr::power(Expr::apply("cos", {angle}), Expr::integer(u.whole(0, 5))), Expr::power(sym("k"), Expr::integer(u.whole(0, 2))),
                                       Expr::power(Expr::apply("sin", {sym("b")}), Expr::integer(u.whole(0, 1)))}));
    }
    const Expr f = Expr::sum(terms);
    const Values rest{{"k", u.between(-2.0, 2.0)}, {"b", u.between(-3.0, 3.0)}};
    double want = 0.0;
    for (int j = 0; j < 32; ++j) {  // exact for a trigonometric polynomial of degree below 32
        Values v = rest;
        v.emplace("w", 2.0 * std::numbers::pi * j / 32.0);
        want += at(f, v) / 32.0;
    }
    if (mean_over_angle(Expr::product({angle, f, sym("k")}), angle).transform([](const Expr& e) { return !e.is_equivalent_to(Expr::integer(0)); }).value_or(false)) {
        return "a mean of the angle itself";
    }
    const double got = at(mean_over_angle(f, angle), rest);
    return near(got, want, 1e-12) ? fuzz::pass() : broken("mean", got, want);
}

struct Orbit {
    double mu;
    double a;
    double e;
    double i;
};
[[nodiscard]] auto orbits() -> fuzz::Domain<Orbit> {
    return {.draw = [](fuzz::Source& s) {
        return Orbit{.mu = 0.5 + 2.0 * s.unit(), .a = 1.0 + 2.0 * s.unit(), .e = 0.02 + 0.7 * s.unit(), .i = 0.1 + 2.8 * s.unit()};
    }};
}
[[nodiscard]] auto values_of(const Orbit& o) -> Values { return {{"mu", o.mu}, {"a", o.a}, {"e", o.e}, {"i", o.i}, {"J2", 0.01}, {"Re", 0.7}}; }

// The force of the flattening averaged over time by quadrature, its rates in closed form, and its
// Hamiltonian in Delaunay's variables.
auto flattening_law(const Orbit& o, double argp) -> Verdict {
    const double p = o.a * (1.0 - o.e * o.e);
    const double root = std::sqrt(1.0 - o.e * o.e);
    const double strength = o.mu * 0.01 * 0.49;
    double mean = 0.0;
    for (int k = 0; k < 256; ++k) {
        const double nu = 2.0 * std::numbers::pi * k / 256.0;
        const double r = p / (1.0 + o.e * std::cos(nu));
        const double height = std::sin(o.i) * std::sin(argp + nu);
        mean += strength / (r * r * r) * (0.5 - 1.5 * height * height) * (r / o.a) * (r / o.a) / root / 256.0;
    }
    static const Result<Expr> averaged = j2_averaged_disturbing_function();
    static const Result<ElementRates> rates = averaged.and_then(lagrange_planetary_equations);
    const Values v = values_of(o);
    if (!close(at(averaged, v), mean)) {
        return broken("averaged function", at(averaged, v), mean);
    }
    const double n = std::sqrt(o.mu / (o.a * o.a * o.a));
    const double size = 0.75 * n * 0.01 * 0.49 / (p * p);
    const double c = std::cos(o.i);
    const DelaunayActions actions = delaunay_actions();
    const Values canonical{{"mu", o.mu}, {"J2", 0.01}, {"Re", 0.7}, {"L", at(actions.L, v)}, {"G", at(actions.G, v)}, {"H", at(actions.H, v)}};
    const Coordinates names = delaunay_coordinates();
    if (!close(at(delaunay_j2_hamiltonian(), canonical), -o.mu / (2.0 * o.a) - mean) || names.q != std::vector<std::string>{"l", "g", "h"} || names.p != std::vector<std::string>{"L", "G", "H"}) {
        return "Delaunay's Hamiltonian";
    }
    return rates
        .transform([&](const ElementRates& r) {
            return holds(close(at(r.raan, v), -2.0 * size * c) && close(at(r.argp, v), size * (5.0 * c * c - 1.0)) && close(at(r.M, v), n + size * root * (3.0 * c * c - 1.0)) &&
                             close(at(r.a, v), 0.0) && close(at(r.e, v), 0.0) && close(at(r.i, v), 0.0),
                         "the secular rates");
        })
        .value_or("refused");
}
// Lagrange's equations are Hamilton's for the actions L, G, H and the angles M, argp, raan.
auto planetary_law(const Orbit& o, double raan, double argp, double mean) -> Verdict {
    const auto part = [&](double a, double e, double i, double O, double w, double M) { return 0.01 * a * a * e * std::cos(i) * std::sin(O + 2.0 * w - M); };
    const Expr R = Expr::product({Expr::rational(1, 100).value_or(Expr::integer(0)), Expr::power(sym("a"), Expr::integer(2)), sym("e"), Expr::apply("cos", {sym("i")}),
                                  Expr::apply("sin", {Expr::sum({sym("raan"), Expr::product({Expr::integer(2), sym("argp")}), Expr::product({Expr::integer(-1), sym("M")})})})});
    Values v = values_of(o);
    v.insert({{"raan", raan}, {"argp", argp}, {"M", mean}});
    const double L = std::sqrt(o.mu * o.a);
    const double G = L * std::sqrt(1.0 - o.e * o.e);
    const double H = G * std::cos(o.i);
    const auto slope = [](const auto& f) {
        const double h = 1e-4;
        return (8.0 * (f(h) - f(-h)) - (f(2.0 * h) - f(-2.0 * h))) / (12.0 * h);
    };
    const double by_mean = slope([&](double h) { return part(o.a, o.e, o.i, raan, argp, mean + h); });
    const double by_argp = slope([&](double h) { return part(o.a, o.e, o.i, raan, argp + h, mean); });
    const double by_raan = slope([&](double h) { return part(o.a, o.e, o.i, raan + h, argp, mean); });
    return lagrange_planetary_equations(R)
        .transform([&](const ElementRates& r) {
            const double a = at(r.a, v);
            const double e = at(r.e, v);
            const double i = at(r.i, v);
            const double dL = 0.5 * std::sqrt(o.mu / o.a) * a;
            const double dG = dL * G / L - L * o.e * e / std::sqrt(1.0 - o.e * o.e);
            const double dH = dG * std::cos(o.i) - G * std::sin(o.i) * i;
            const bool actions = near(dL, by_mean, 1e-10) && near(dG, by_argp, 1e-9) && near(dH, by_raan, 1e-9);
            // The derivatives of R by the actions, through a = L^2/mu, e = sqrt(1 - G^2/L^2), cos i = H/G.
            const double value = part(o.a, o.e, o.i, raan, argp, mean);
            const double by_e = value / o.e;
            const double by_i = -value * std::tan(o.i);
            const double by_L = 4.0 * value / L + by_e * G * G / (L * L * L * o.e);
            const double by_G = -by_e * G / (L * L * o.e) + by_i * H / (G * G * std::sin(o.i));
            const double by_H = -by_i / (G * std::sin(o.i));
            const auto same = [&](double got, double want) { return near(got, want, 1e-12 * (1.0 + std::abs(want)) / o.e); };
            const bool angles = same(at(r.M, v), std::sqrt(o.mu / (o.a * o.a * o.a)) - by_L) && same(at(r.argp, v), -by_G) && same(at(r.raan, v), -by_H);
            return holds(actions && angles, actions ? "rates of the angles" : "rates of the actions");
        })
        .value_or("refused");
}

// --- Relative motion ---------------------------------------------------------

using Grid = std::vector<Doubles>;
[[nodiscard]] auto grid_at(const ExprMatrix& m, const Values& v) -> Grid {
    Grid out;
    std::ranges::transform(m, std::back_inserter(out), [&](const ExprVector& row) { return all_at(row, v); });
    return out;
}
[[nodiscard]] auto product(const Grid& a, const Grid& b) -> Grid {
    Grid out(a.size(), Doubles(b.front().size(), 0.0));
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t k = 0; k < b.size(); ++k) {
            for (std::size_t j = 0; j < b.front().size(); ++j) {
                out.at(i).at(j) += a.at(i).at(k) * b.at(k).at(j);
            }
        }
    }
    return out;
}
auto relative_motion_law(double n, double t, std::int64_t seed) -> Verdict {
    const Values v{{"n", n}, {"t", t}};
    const Grid a = grid_at(clohessy_wiltshire_matrix(sym("n")), v);
    // The difference of two Kepler orbits near a circle to first order: x'' = 3 n^2 x + 2 n y' ...
    Draw u(seed);
    Grid state(6, Doubles(1));
    for (Doubles& row : state) {
        row.front() = u.between(-1.0, 1.0);
    }
    const auto s = [&](std::size_t k) { return state.at(k).front(); };
    const Grid rate = product(a, state);
    const Doubles want{s(3), s(4), s(5), 3.0 * n * n * s(0) + 2.0 * n * s(4), -2.0 * n * s(3), -n * n * s(2)};
    for (std::size_t k = 0; k < 6; ++k) {
        if (!close(rate.at(k).front(), want.at(k))) {
            return broken("the equations of motion", rate.at(k).front(), want.at(k));
        }
    }
    // exp(A t) as (sum of the powers of A t / 64)^64.
    Grid term(6, Doubles(6, 0.0));
    for (std::size_t k = 0; k < 6; ++k) {
        term.at(k).at(k) = 1.0;
    }
    Grid sum = term;
    for (int k = 1; k <= 14; ++k) {
        term = product(term, a);
        for (std::size_t i = 0; i < 6; ++i) {
            for (std::size_t j = 0; j < 6; ++j) {
                term.at(i).at(j) *= t / 64.0 / k;
                sum.at(i).at(j) += term.at(i).at(j);
            }
        }
    }
    for (int k = 0; k < 6; ++k) {
        sum = product(sum, sum);
    }
    const Grid moved = grid_at(clohessy_wiltshire_stm(sym("n"), sym("t")), v);
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            if (!near(moved.at(i).at(j), sum.at(i).at(j), 1e-9 * (1.0 + std::abs(sum.at(i).at(j))) * (1.0 + t + 1.0 / n))) {
                return broken(std::format("entry {}, {}", i, j), moved.at(i).at(j), sum.at(i).at(j));
            }
        }
    }
    static const Result<Expr> drift = cw_along_track_drift(sym("n"));
    // After a whole turn only the drift is left.
    const double turn = 2.0 * std::numbers::pi / n;
    const double gone = product(grid_at(clohessy_wiltshire_stm(sym("n"), sym("t")), {{"n", n}, {"t", turn}}), state).at(1).front() - s(1);
    const double drifted = at(drift, {{"n", n}, {"x0", s(0)}, {"yd0", s(4)}});
    return near(gone, drifted * turn, 1e-10 * (1.0 + turn)) ? fuzz::pass() : broken("drift in a turn", gone, drifted * turn);
}
auto relative_proof_law(std::int64_t top, std::int64_t bottom, std::int64_t terms) -> Verdict {
    return zip_results(Rational::make(top, bottom), Rational::make(1, bottom + 1))
        .and_then(unpacked([&](const Rational& n, const Rational& tau) { return verify_clohessy_wiltshire(n, tau, terms); }))
        .transform([](const CWVerification& c) { return holds(c.satisfies_ode && c.identity_at_zero && c.matches_matexp, "a proof failed"); })
        .value_or("refused");
}

// --- Manoeuvres --------------------------------------------------------------

// The speed at distance r on an orbit of semi-axis a, for mu = 1.
[[nodiscard]] auto speed(double r, double a) -> double { return std::sqrt(2.0 / r - 1.0 / a); }
auto transfer_law(double ratio, double far) -> Verdict {
    const double beyond = ratio * far;
    const double half = (1.0 + ratio) / 2.0;
    const double direct = std::abs(speed(1.0, half) - 1.0) + std::abs(speed(ratio, 1e300) / std::numbers::sqrt2 - speed(ratio, half));
    const double out = (1.0 + beyond) / 2.0;
    const double back = (ratio + beyond) / 2.0;
    const double three = std::abs(speed(1.0, out) - 1.0) + std::abs(speed(beyond, back) - speed(beyond, out)) + std::abs(speed(ratio, back) - 1.0 / std::sqrt(ratio));
    const double escape = (std::numbers::sqrt2 - 1.0) * (1.0 + 1.0 / std::sqrt(ratio));
    const Values v{{"R", ratio}, {"b", beyond}};
    const double got_direct = at(hohmann_delta_v(sym("R")), v);
    const double got_three = at(bielliptic_delta_v(sym("R"), sym("b")), v);
    const double got_escape = at(biparabolic_delta_v(sym("R")), v);
    if (!near(got_direct, direct, 1e-13) || !near(got_three, three, 1e-13) || !near(got_escape, escape, 1e-13)) {
        return broken("a transfer", got_direct, direct);
    }
    // Below the first of the two ratios two burns are best, above the second three are.
    static const auto width = BigRational::from_int(1).divide(BigRational::from_int(1'000'000'000'000));
    static const auto first = width.and_then(hohmann_biparabolic_crossover);
    static const auto second = width.and_then(hohmann_bielliptic_crossover);
    return zip_results(first, second)
        .transform(unpacked([&](const Crossover& low, const Crossover& high) -> Verdict {
            const double lower = low.value.interval.lo.to_double();
            const double upper = high.value.interval.hi.to_double();
            if (!near(lower, 11.938765472645871, 1e-11) || !near(upper, 15.581718738763179, 1e-11) || !low.divides_norm || !high.divides_norm || !low.value.irreducible || !high.value.irreducible) {
                return broken("the ratios", lower, upper);
            }
            const bool right = (ratio >= lower - 1e-3 || direct < three) && (ratio <= upper + 1e-3 || three < direct) && (ratio < lower) == (direct < escape);
            return holds(right || near(ratio, lower, 1e-9), "the better transfer");
        }))
        .value_or("no ratios");
}
auto impulse_law(double v, double angle, double ve, double mass) -> Verdict {
    const double got = at(plane_change_delta_v(sym("v"), sym("d")), {{"v", v}, {"d", angle}});
    const double want = std::hypot(v * std::cos(angle) - v, v * std::sin(angle));  // the difference of the two velocities
    // The burn in 4000 parts, each at the mass in its middle.
    double burnt = 0.0;
    for (int k = 0; k < 4000; ++k) {
        const double part = (mass - 1.0) / 4000.0;
        burnt += ve * part / (1.0 + (k + 0.5) * part);
    }
    const double rocket = at(tsiolkovsky_delta_v(sym("ve"), sym("m0"), sym("mf")), {{"ve", ve}, {"m0", 3.0 * mass}, {"mf", 3.0}});
    return holds(near(got, want, 1e-12 * (1.0 + v)) && near(rocket, burnt, 1e-5 * (1.0 + burnt)), "an impulse");
}

// --- Rotation ----------------------------------------------------------------

auto rotation_law(std::int64_t seed, double lambda) -> Verdict {
    Draw u(seed);
    const std::array<std::int64_t, 3> moments{u.whole(1, 9), u.whole(1, 9), u.whole(1, 9)};
    const auto axis = static_cast<std::size_t>(u.whole(0, 2));
    const std::int64_t omega = u.whole(1, 5) * (u.whole(0, 1) == 0 ? 1 : -1);
    const Doubles w{u.between(-2.0, 2.0), u.between(-2.0, 2.0), u.between(-2.0, 2.0)};
    const auto moment = [&](std::size_t k) { return static_cast<double>(moments.at(k)); };
    const Values v{{"I1", moment(0)}, {"I2", moment(1)}, {"I3", moment(2)}, {"w1", w.at(0)}, {"w2", w.at(1)}, {"w3", w.at(2)}, {"Omega", static_cast<double>(omega)}, {"s", lambda}};
    const Doubles momentum{moment(0) * w.at(0), moment(1) * w.at(1), moment(2) * w.at(2)};
    // Without a torque the momentum is constant in space, so that in the body L' = L x w.
    const Doubles turning = cross(momentum, w);
    const Doubles rates = all_at(euler_rates(sym("I1"), sym("I2"), sym("I3")), v);
    for (std::size_t k = 0; k < 3; ++k) {
        if (!close(moment(k) * rates.at(k), turning.at(k))) {
            return broken("rate", rates.at(k), turning.at(k) / moment(k));
        }
    }
    static const Result<bool> conserved = rigid_body_integrals_conserved();
    if (!close(at(rigid_body_energy(sym("I1"), sym("I2"), sym("I3")), v), 0.5 * dot(momentum, w)) ||
        !close(at(rigid_body_momentum_squared(sym("I1"), sym("I2"), sym("I3")), v), dot(momentum, momentum)) || conserved != true) {
        return "the constants of the motion";
    }
    const std::size_t j = (axis + 1) % 3;
    const std::size_t l = (axis + 2) % 3;
    const std::int64_t sign = (moments.at(axis) - moments.at(j)) * (moments.at(axis) - moments.at(l));
    const double k = static_cast<double>(sign) / (moment(j) * moment(l)) * static_cast<double>(omega * omega);
    if (!close(at(spin_characteristic_polynomial(axis, "s"), v), lambda * lambda + k)) {
        return broken("characteristic polynomial", at(spin_characteristic_polynomial(axis, "s"), v), lambda * lambda + k);
    }
    // The rates of the two other axes when the spin is disturbed a little.
    const bool linear = spin_linearisation(axis).transform([&](const ExprMatrix& m) {
        return close(at(m.at(0).at(1), v), (moment(l) - moment(axis)) / moment(j) * static_cast<double>(omega)) &&
               close(at(m.at(1).at(0), v), (moment(axis) - moment(j)) / moment(l) * static_cast<double>(omega)) && at(m.at(0).at(0), v) == 0.0 && at(m.at(1).at(1), v) == 0.0;
    }).value_or(false);
    const auto q = [](std::int64_t n) { return Rational::from_int(n); };
    const auto verdict = spin_stability(axis, q(moments.at(0)), q(moments.at(1)), q(moments.at(2)), q(omega)).transform([](const EvenSpectrum& s) { return s.verdict; });
    const SpectralStability want = sign > 0 ? SpectralStability::stable : sign < 0 ? SpectralStability::unstable : SpectralStability::degenerate;
    return holds(linear && verdict == want && spin_linearisation(axis + 3) == std::unexpected(MathError::domain_error), linear ? "the verdict" : "the linear equations");
}

// --- Export ------------------------------------------------------------------

// Every formula of the list has a value when only its parameters are given, and both texts name it.
auto export_law(std::int64_t seed) -> Verdict {
    static const auto formulas = reference_formulas();
    static const auto code = formulas.and_then([](const std::vector<NamedFormula>& f) { return export_cpp(f); }).value_or("");
    static const auto text = formulas.transform([](const std::vector<NamedFormula>& f) { return export_latex(f); }).value_or("");
    Draw u(seed);
    return formulas
        .transform([&](const std::vector<NamedFormula>& all) -> Verdict {
            for (const NamedFormula& f : all) {
                Values v;
                std::string list;
                for (const std::string& name : f.params) {
                    v.emplace(name, u.between(0.05, 0.9));
                    list += (list.empty() ? "double " : ", double ") + name;
                }
                if (!std::isfinite(at(f.value, v))) {
                    return f.name + " needs more than its parameters";
                }
                if (!code.contains(std::format("inline auto {}({}) -> double {{ return ", f.name, list)) || !text.contains(f.name + "(") || !code.contains(f.note)) {
                    return f.name + " is not in the text";
                }
            }
            return holds(std::ranges::count(text, '=') >= static_cast<std::ptrdiff_t>(all.size()) && all.size() == 13, "the list");
        })
        .value_or("refused");
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(1, 1'000'000'000);
    const auto angle = fuzz::reals(-3.1, 3.1);
    const auto order = fuzz::integers(1, 7);
    const auto small = fuzz::reals(0.0, 0.25);
    const auto mass = fuzz::reals(0.001, 0.5);
    const auto part = fuzz::integers(1, 40);
    const auto extra = fuzz::integers(0, 900);
    const auto point = fuzz::integers(0, 2);
    const auto ratio = fuzz::mixed(fuzz::reals(1.01, 60.0), fuzz::reals(11.5, 16.0), 0.3);
    const auto far = fuzz::reals(1.05, 200.0);
    const auto lambda = fuzz::reals(-2.0, 2.0);
    return fuzz::Suite("fuzz: nimblecas.celestial", 60)
        .function("eccentric_anomaly_series", kepler_law, order, small, angle)
        .function("equation_of_centre_series", kepler_law, order, small, angle)
        .function("radius_series", kepler_law, order, small, angle)
        .function("inverse_radius_series", kepler_law, order, small, angle)
        .function("eccentric_anomaly_remainder_bound", [](std::int64_t n, double e) { return eccentric_anomaly_remainder_bound(static_cast<std::size_t>(n), e); }, fuzz::integers(0, 60), fuzz::any_real())
        .function("bessel_j_series", bessel_law, fuzz::integers(-6, 6), fuzz::integers(-3, 3), fuzz::reals(0.0, 0.5))
        .function("bessel_j_series, any order", [](std::int64_t n, std::int64_t s) { return bessel_j_series(n, s, 6).transform([](const PowerSeries& p) { return p.coefficient(0) == Rational::from_int(0); }); },
                  fuzz::one_of(std::vector{std::numeric_limits<std::int64_t>::min(), std::numeric_limits<std::int64_t>::max(), std::int64_t{-7}, std::int64_t{3}}), fuzz::integers(-3, 3))
        .function("fg_series", fg_law, fuzz::reals(0.0, 0.4), angle, fuzz::reals(-0.1, 0.1), fuzz::reals(0.3, 4.0))
        .function("stumpff_series", stumpff_law, fuzz::mapped(fuzz::reals(0.3, 4.0), [](double z) { return z < 2.0 ? z : 1.7 - z; }), fuzz::integers(0, 5))
        .function("stumpff_c", stumpff_law, fuzz::reals(0.3, 3.0), fuzz::integers(2, 2))
        .function("stumpff_s", stumpff_law, fuzz::reals(-3.0, -0.3), fuzz::integers(3, 3))
        .function("perifocal_to_inertial", elements_law, seed, fuzz::reals(0.01, 0.95), fuzz::reals(0.05, 3.1))
        .function("elements_to_state", elements_law, seed, fuzz::reals(0.01, 0.95), fuzz::reals(0.05, 3.1))
        .function("verify_elements_round_trip", elements_law, seed, fuzz::reals(0.01, 0.95), fuzz::reals(0.05, 3.1))
        .function("cr3bp_potential", three_body_law, mass, seed)
        .function("cr3bp_jacobi", three_body_law, mass, seed)
        .function("cr3bp_vector_field", three_body_law, mass, seed)
        .function("cr3bp_jacobi_conserved", three_body_law, mass, seed)
        .function("cr3bp_triangular_points", three_body_law, mass, seed)
        .function("cr3bp_verify_triangular", three_body_law, mass, seed)
        .function("cr3bp_collinear_polynomial", collinear_law, part, extra, point)
        .function("cr3bp_collinear_point", collinear_law, part, extra, point)
        .function("cr3bp_l4_linearisation", triangular_stability_law, part, extra, lambda)
        .function("cr3bp_l4_characteristic_polynomial", triangular_stability_law, part, extra, lambda)
        .function("cr3bp_routh_discriminant", triangular_stability_law, part, extra, lambda)
        .function("cr3bp_l4_stability", triangular_stability_law, part, extra, lambda)
        .function("routh_critical_mass_ratio", routh_law, fuzz::integers(1, 15))
        .function("mean_over_angle", mean_law, seed)
        .function("j2_averaged_disturbing_function", flattening_law, orbits(), angle)
        .function("delaunay_actions", flattening_law, orbits(), angle)
        .function("delaunay_j2_hamiltonian", flattening_law, orbits(), angle)
        .function("delaunay_coordinates", flattening_law, orbits(), angle)
        .function("lagrange_planetary_equations", planetary_law, orbits(), angle, angle, angle)
        .function("clohessy_wiltshire_matrix", relative_motion_law, fuzz::reals(0.2, 3.0), fuzz::reals(0.0, 6.0), seed)
        .function("clohessy_wiltshire_stm", relative_motion_law, fuzz::reals(0.2, 3.0), fuzz::reals(0.0, 6.0), seed)
        .function("cw_along_track_drift", relative_motion_law, fuzz::reals(0.2, 3.0), fuzz::reals(0.0, 6.0), seed)
        .function("verify_clohessy_wiltshire", relative_proof_law, fuzz::integers(1, 5), fuzz::integers(1, 5), fuzz::integers(1, 6))
        .function("hohmann_delta_v", transfer_law, ratio, far)
        .function("bielliptic_delta_v", transfer_law, ratio, far)
        .function("biparabolic_delta_v", transfer_law, ratio, far)
        .function("hohmann_biparabolic_crossover", transfer_law, ratio, far)
        .function("hohmann_bielliptic_crossover", transfer_law, ratio, far)
        .function("plane_change_delta_v", impulse_law, fuzz::reals(0.0, 9.0), fuzz::reals(0.0, 3.1), fuzz::reals(0.1, 5.0), fuzz::reals(1.0, 12.0))
        .function("tsiolkovsky_delta_v", impulse_law, fuzz::reals(0.0, 9.0), fuzz::reals(0.0, 3.1), fuzz::reals(0.1, 5.0), fuzz::reals(1.0, 12.0))
        .function("euler_rates", rotation_law, seed, lambda)
        .function("rigid_body_energy", rotation_law, seed, lambda)
        .function("rigid_body_momentum_squared", rotation_law, seed, lambda)
        .function("rigid_body_integrals_conserved", rotation_law, seed, lambda)
        .function("spin_linearisation", rotation_law, seed, lambda)
        .function("spin_characteristic_polynomial", rotation_law, seed, lambda)
        .function("spin_stability", rotation_law, seed, lambda)
        .function("reference_formulas", export_law, seed)
        .function("export_cpp", export_law, seed)
        .function("export_latex", export_law, seed)
        .run();
}
