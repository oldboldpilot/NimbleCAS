// Fuzz tests for nimblecas.planar_systems (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.mvpoly;
import nimblecas.odesolve;
import nimblecas.floquet;
import nimblecas.fuzz;
import nimblecas.planar_systems;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Ints = std::vector<std::int64_t>;

auto rat(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
}
auto vx(std::size_t n = 1) -> MvPoly { return MvPoly::variable("x", n); }
auto vy(std::size_t n = 1) -> MvPoly { return MvPoly::variable("y", n); }
auto num(std::int64_t n, std::int64_t d = 1) -> MvPoly { return MvPoly::constant(rat(n, d)); }

// The polynomial with these coefficients over the monomials 1, x, y, x^2, x y, y^2, x^3, ...
auto poly(std::span<const std::int64_t> c) -> MvPoly {
    MvPoly sum;
    std::size_t degree = 0;
    std::size_t i = 0;
    for (const std::int64_t value : c) {
        sum = sum + num(value) * vx(degree - i) * vy(i);
        if (++i > degree) {
            ++degree;
            i = 0;
        }
    }
    return sum;
}

auto coefficients(std::size_t n, std::int64_t bound = 3) -> fuzz::Domain<Ints> {
    return fuzz::vectors_of(fuzz::integers(-bound, bound), n, n);
}
auto any_coefficients() -> fuzz::Domain<Ints> { return fuzz::vectors_of(fuzz::integers(-3, 3), 0, 8); }

// The terms in double precision, converted once.
struct Terms {
    struct Term {
        double c;
        double i;
        double j;
    };
    std::vector<Term> terms;
    explicit Terms(const MvPoly& p) {
        for (const MvTerm& t : p.terms()) {
            terms.push_back({t.coeff.to_double(), static_cast<double>(t.mon.degree_in("x")),
                             static_cast<double>(t.mon.degree_in("y"))});
        }
    }
    [[nodiscard]] auto operator()(double x, double y) const -> double {
        double sum = 0.0;
        for (const Term& t : terms) {
            sum += t.c * std::pow(x, t.i) * std::pow(y, t.j);
        }
        return sum;
    }
};
auto value(const MvPoly& p, double x, double y) -> double { return Terms(p)(x, y); }

auto box(std::int64_t half) -> std::vector<PlanarPoint> {
    return {{rat(-half), rat(-half)}, {rat(half), rat(-half)}, {rat(half), rat(half)}, {rat(-half), rat(half)}};
}

// The winding number by adding up the turns of the angle along the sides.
auto sampled_winding(const PlanarField& f, double half) -> std::optional<int> {
    constexpr int kSteps = 4000;
    const std::array<std::array<double, 2>, 5> corner{{{-half, -half}, {half, -half}, {half, half}, {-half, half}, {-half, -half}}};
    const Terms fp(f.p);
    const Terms fq(f.q);
    double total = 0.0;
    double previous = std::atan2(fq(-half, -half), fp(-half, -half));
    for (std::size_t side = 0; side < 4; ++side) {
        for (int k = 1; k <= kSteps; ++k) {
            const double s = static_cast<double>(k) / kSteps;
            const double x = std::lerp(corner.at(side)[0], corner.at(side + 1)[0], s);
            const double y = std::lerp(corner.at(side)[1], corner.at(side + 1)[1], s);
            const double p = fp(x, y);
            const double q = fq(x, y);
            const double angle = std::atan2(q, p);
            const double step = std::remainder(angle - previous, 2 * std::numbers::pi);
            if (std::abs(step) > 1.0 || std::hypot(p, q) < 1e-6) {
                return std::nullopt;  // too close to a zero to count by sampling
            }
            total += step;
            previous = angle;
        }
    }
    return static_cast<int>(std::lround(total / (2 * std::numbers::pi)));
}

auto winding_matches_sampling(const Ints& p, const Ints& q, std::int64_t half) -> Verdict {
    const PlanarField f{poly(p), poly(q)};
    const auto exact = winding_number(f, box(half));
    const auto sampled = sampled_winding(f, static_cast<double>(half));
    if (!sampled) {
        return fuzz::skip();
    }
    if (!exact) {
        return std::string{to_string_view(exact.error())};
    }
    if (*exact != *sampled) {
        return std::format("{} against {} by sampling", *exact, *sampled);
    }
    return fuzz::pass();
}

// The equilibria found are zeros, and where every one is decided their indices add up to the
// winding number of a box that holds them all.
auto indices_add_up(const Ints& p, const Ints& q) -> Verdict {
    const PlanarField f{poly(p), poly(q)};
    const auto found = planar_equilibria(f);
    if (!found) {
        return fuzz::skip();
    }
    // The index from a small square of its own, which is cheaper than finding all of them again.
    const auto small_square = [](double x, double y) {
        const auto x0 = static_cast<std::int64_t>(std::floor(x * 65536.0));
        const auto y0 = static_cast<std::int64_t>(std::floor(y * 65536.0));
        const auto at = [](std::int64_t n) { return rat(n, 65536); };
        return std::vector<PlanarPoint>{{at(x0 - 1), at(y0 - 1)}, {at(x0 + 2), at(y0 - 1)},
                                        {at(x0 + 2), at(y0 + 2)}, {at(x0 - 1), at(y0 + 2)}};
    };
    for (const PlanarEquilibrium& a : *found) {
        for (const PlanarEquilibrium& b : *found) {
            if (std::addressof(a) != std::addressof(b) && std::abs(a.x_value - b.x_value) + std::abs(a.y_value - b.y_value) < 1e-3) {
                return fuzz::skip();
            }
        }
    }
    int total = 0;
    for (const PlanarEquilibrium& e : *found) {
        const double size = 1.0 + std::pow(std::abs(e.x_value) + std::abs(e.y_value), 2);
        if (std::abs(value(f.p, e.x_value, e.y_value)) > 1e-8 * size ||
            std::abs(value(f.q, e.x_value, e.y_value)) > 1e-8 * size) {
            return std::format("not a zero at ({}, {})", e.x_value, e.y_value);
        }
        const auto index = winding_number(f, small_square(e.x_value, e.y_value));
        if (!index) {
            return std::string{to_string_view(index.error())};
        }
        total += *index;
        using enum EquilibriumType;
        if (e.proved) {
            const int expected = e.type == saddle ? -1 : (e.type == saddle_node ? 0 : 1);
            if (*index != expected) {
                return std::format("index {} for a {}", *index, to_string(e.type));
            }
        }
    }
    const auto whole = winding_number(f, box(100'000));
    if (!whole) {
        return fuzz::skip();
    }
    if (*whole != total) {
        return std::format("indices add to {}, the box winds {}", total, *whole);
    }
    return fuzz::pass();
}

// p = (x + y - r1)(x + y - r2), q = (y - s1)(y - s2): four equilibria known by hand.
auto known_equilibria(std::int64_t r1, std::int64_t r2, std::int64_t s1, std::int64_t s2) -> Verdict {
    if (r1 == r2 || s1 == s2) {
        return fuzz::skip();
    }
    const MvPoly u = vx() + vy();
    const PlanarField f{(u - num(r1, 3)) * (u - num(r2, 3)), (vy() - num(s1, 2)) * (vy() - num(s2, 2))};
    const auto found = planar_equilibria(f);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    if (found->size() != 4) {
        return std::format("{} equilibria", found->size());
    }
    for (const PlanarEquilibrium& e : *found) {
        const bool first = std::abs(e.x_value + e.y_value - static_cast<double>(r1) / 3) < 1e-12;
        const bool low = std::abs(e.y_value - static_cast<double>(s1) / 2) < 1e-12;
        const int dp = (first ? 1 : -1) * (r1 > r2 ? 1 : -1);
        const int dq = (low ? 1 : -1) * (s1 > s2 ? 1 : -1);
        using enum EquilibriumType;
        const auto expected = dp * dq < 0 ? saddle : (dp > 0 ? unstable_node : stable_node);
        if (e.type != expected || !e.proved) {
            return std::format("{} at ({}, {})", to_string(e.type), e.x_value, e.y_value);
        }
    }
    return fuzz::pass();
}

// A weak focus r' = mu r^(2 m + 1) in coordinates sheared by an integer matrix.
auto weak_focus_sign(std::int64_t mu, std::int64_t m, std::int64_t a, std::int64_t b, std::int64_t w) -> Verdict {
    if (mu == 0 || w == 0) {
        return fuzz::skip();
    }
    // (u, v) = (x + a y, b u + y); determinant 1.
    const MvPoly u = vx() + num(a) * vy();
    const MvPoly v = num(b) * u + vy();
    const MvPoly r = (u * u + v * v).pow(static_cast<std::size_t>(m));
    const MvPoly du = num(-w) * v + num(mu) * u * r;
    const MvPoly dv = num(w) * u + num(mu) * v * r;
    const MvPoly dy = dv - num(b) * du;
    const PlanarField f{du - num(a) * dy, dy};
    const auto found = lyapunov_quantities(f, {}, static_cast<std::size_t>(m));
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    const auto expected = mu < 0 ? DynamicsVerdict::proved : DynamicsVerdict::refuted;
    if (found->asymptotically_stable != expected || found->values.size() != static_cast<std::size_t>(m)) {
        return std::format("{} values", found->values.size());
    }
    return fuzz::pass();
}

// r' = r (a - r^2): a ring of polygons traps a cycle exactly when the circle lies between them.
auto ring(std::int64_t a, std::int64_t inner, std::int64_t outer, std::int64_t spin) -> Verdict {
    if (!(inner < outer) || spin == 0) {
        return fuzz::skip();
    }
    const MvPoly r2 = vx(2) + vy(2);
    const PlanarField f{num(a, 4) * vx() - num(spin, 4) * vy() - vx() * r2,
                        num(spin, 4) * vx() + num(a, 4) * vy() - vy() * r2};
    const auto big = regular_polygon({}, rat(outer, 4), 16);
    const auto small = regular_polygon({}, rat(inner, 4), 16);
    if (!big || !small) {
        return "polygon";
    }
    const auto result = poincare_bendixson(f, *big, *small);
    if (!result) {
        return std::string{to_string_view(result.error())};
    }
    const double radius = std::sqrt(static_cast<double>(a) / 4);
    const double low = static_cast<double>(inner) / 4;
    const double high = static_cast<double>(outer) / 4;
    const bool proved = result->periodic_orbit == DynamicsVerdict::proved;
    if (proved && !(a > 0 && radius > low * 0.99 && radius < high)) {
        return "proved for a ring without the cycle";
    }
    // The chords cut into the circle by 2 per cent, and the spin tilts the field against them.
    if (!proved && a > 0 && std::abs(spin) <= 2 && radius > low * 1.2 && radius < high * 0.8) {
        return "undecided: " + result->reason;
    }
    return fuzz::pass();
}

auto dulac_is_sound(const Ints& p, const Ints& q) -> Verdict {
    const PlanarField f{poly(p), poly(q)};
    const PlanarRectangle region{rat(-1), rat(2), rat(-1), rat(1)};
    const auto result = dulac_test(f, num(1), region);
    if (!result) {
        return std::string{to_string_view(result.error())};
    }
    if (result->no_periodic_orbit != DynamicsVerdict::proved) {
        return fuzz::skip();
    }
    const MvPoly d = f.p.partial_derivative("x") + f.q.partial_derivative("y");
    for (int i = 0; i <= 60; ++i) {
        for (int j = 0; j <= 60; ++j) {
            const double at = value(d, -1 + 3.0 * i / 60, -1 + 2.0 * j / 60);
            if (at * result->sign < -1e-9) {
                return std::format("divergence {} against sign {}", at, result->sign);
            }
        }
    }
    const auto global = dulac_global(f, num(1));
    if (global && *global == DynamicsVerdict::proved && value(d, 7, -9) * result->sign < 0) {
        return "global sign";
    }
    return fuzz::pass();
}

auto integrals_of_a_hamiltonian(const Ints& h) -> Verdict {
    MvPoly energy = poly(h);
    energy = energy - MvPoly::constant(energy.constant_value());
    const PlanarField f{energy.partial_derivative("y"), -energy.partial_derivative("x")};
    const auto found = hamiltonian_of(f);
    if (!found || !*found || !(**found == energy)) {
        return "hamiltonian_of";
    }
    const auto gradient = potential_of({energy.partial_derivative("x"), energy.partial_derivative("y")});
    if (!gradient || !*gradient || !(**gradient == energy)) {
        return "potential_of";
    }
    if (energy.is_zero()) {
        return fuzz::skip();
    }
    const auto basis = first_integrals(f, std::max<std::size_t>(1, energy.total_degree()));
    if (!basis || basis->empty()) {
        return "no first integral";
    }
    for (const MvPoly& i : *basis) {
        if (!(f.p * i.partial_derivative("x") + f.q * i.partial_derivative("y")).is_zero()) {
            return "not an integral";
        }
    }
    return fuzz::pass();
}

// The leading part of the field is radial in the direction of an equilibrium at infinity.
auto infinity_is_radial(const Ints& p, const Ints& q) -> Verdict {
    const PlanarField f{poly(p), poly(q)};
    const auto found = equilibria_at_infinity(f);
    if (!found) {
        return fuzz::skip();
    }
    const std::size_t n = std::max(f.p.total_degree(), f.q.total_degree());
    for (const InfinitePoint& e : found->points) {
        const double x = e.chart == 1 ? 1.0 : 0.0;
        const double y = e.chart == 1 ? e.u_value : 1.0;
        const double far = 1e6;
        const double scale = std::pow(far, static_cast<double>(n));
        const double a = value(f.p, far * x, far * y) / scale;
        const double b = value(f.q, far * x, far * y) / scale;
        if (std::abs(a * y - b * x) > 1e-4 * (1 + std::pow(std::abs(e.u_value), static_cast<double>(n) + 1))) {
            return std::format("chart {} u = {}: {}", e.chart, e.u_value, a * y - b * x);
        }
    }
    return fuzz::pass();
}

auto lienard_cubic(std::int64_t c, std::int64_t d, std::int64_t k) -> Verdict {
    const auto f = BigRationalPoly::from_coeffs({rat(0), rat(-d), rat(0), rat(c)});
    const auto g = BigRationalPoly::from_coeffs({rat(0), rat(k)});
    const auto result = lienard_theorem(f, g);
    if (!result) {
        return std::string{to_string_view(result.error())};
    }
    const bool expected = c > 0 && d > 0 && k > 0;
    return (result->unique_limit_cycle == DynamicsVerdict::proved) == expected ? fuzz::pass()
                                                                               : Verdict{result->reason};
}

auto field(const Ints& c) -> PlanarField {
    const auto half = static_cast<std::ptrdiff_t>(c.size() / 2);
    return {poly(Ints(c.begin(), c.begin() + half)), poly(Ints(c.begin() + half, c.end()))};
}

template <class T>
auto count(const Result<T>& r) -> Result<std::size_t> {
    if (!r) {
        return make_error<std::size_t>(r.error());
    }
    return std::size_t{1};
}

}  // namespace

auto main() -> int {
    const auto c = any_coefficients();
    const auto real = fuzz::mixed(fuzz::reals(-3, 3), fuzz::any_real(), 0.1);
    const auto small = fuzz::integers(-6, 6);
    return fuzz::Suite("fuzz: nimblecas.planar_systems", 60)
        .function("planar_equilibria", [](const Ints& v) { return count(planar_equilibria(field(v))); }, c)
        .function("to_string",
                  [](std::int64_t t) {
                      return std::string{to_string(static_cast<EquilibriumType>(t))};
                  },
                  fuzz::integers(0, 8))
        .function("lyapunov_quantities",
                  [](const Ints& v, std::int64_t order) {
                      // A centre-focus linear part, then anything of degrees 2 and 3.
                      Ints p{0, 0, -1};
                      Ints q{0, 1, 0};
                      p.insert(p.end(), v.begin(), v.begin() + 7);
                      q.insert(q.end(), v.begin() + 7, v.end());
                      return count(lyapunov_quantities({poly(p), poly(q)}, {}, static_cast<std::size_t>(order)));
                  },
                  coefficients(14), fuzz::integers(0, 3))
        .function("winding_number",
                  [](const Ints& v, const Ints& corners) {
                      std::vector<PlanarPoint> polygon;
                      for (auto it = corners.begin(); std::distance(it, corners.end()) >= 2; std::advance(it, 2)) {
                          polygon.push_back({rat(*it, 2), rat(*std::next(it), 2)});
                      }
                      return winding_number(field(v), polygon);
                  },
                  c, fuzz::vectors_of(small, 0, 10))
        .function("equilibrium_index",
                  [](const Ints& v, std::int64_t i) {
                      return equilibrium_index(field(v), static_cast<std::size_t>(i));
                  },
                  c, fuzz::integers(0, 3))
        .function("dulac_test",
                  [](const Ints& v, const Ints& w, const Ints& r) {
                      return count(dulac_test(field(v), poly(w), {rat(r[0]), rat(r[1]), rat(r[2]), rat(r[3])}));
                  },
                  c, coefficients(3), coefficients(4))
        .function("dulac_global", [](const Ints& v, const Ints& w) { return count(dulac_global(field(v), poly(w))); },
                  c, coefficients(3))
        .function("poincare_bendixson",
                  [](const Ints& v, const Ints& corners) {
                      std::vector<PlanarPoint> polygon;
                      for (auto it = corners.begin(); std::distance(it, corners.end()) >= 2; std::advance(it, 2)) {
                          polygon.push_back({rat(*it, 2), rat(*std::next(it), 2)});
                      }
                      return count(poincare_bendixson(field(v), polygon));
                  },
                  c, fuzz::vectors_of(small, 4, 9))
        .function("regular_polygon",
                  [](std::int64_t r, std::int64_t n) {
                      return count(regular_polygon({}, rat(r, 3), static_cast<std::size_t>(n)));
                  },
                  small, fuzz::integers(0, 600))
        .function("lienard_theorem",
                  [](const Ints& f, const Ints& g) {
                      const auto lift = [](const Ints& v) {
                          std::vector<BigRational> out;
                          for (const std::int64_t i : v) {
                              out.push_back(rat(i));
                          }
                          return BigRationalPoly::from_coeffs(std::move(out));
                      };
                      return count(lienard_theorem(lift(f), lift(g)));
                  },
                  fuzz::vectors_of(small, 0, 8), fuzz::vectors_of(small, 0, 6))
        .function("equilibria_at_infinity", [](const Ints& v) { return count(equilibria_at_infinity(field(v))); }, c)
        .function("hamiltonian_of", [](const Ints& v) { return count(hamiltonian_of(field(v))); }, c)
        .function("potential_of", [](const Ints& v) { return count(potential_of(field(v))); }, c)
        .function("first_integrals",
                  [](const Ints& v, std::int64_t d) {
                      return count(first_integrals(field(v), static_cast<std::size_t>(d)));
                  },
                  c, fuzz::integers(0, 4))
        .function("planar_rhs",
                  [](const Ints& v, double x, double y) -> Result<double> {
                      const auto f = planar_rhs(field(v));
                      if (!f) {
                          return make_error<double>(f.error());
                      }
                      std::array<double, 2> in{x, y};
                      std::array<double, 2> out{};
                      const OdeRhs rhs = *f;
                      const auto r = rhs(0.0, in, out);
                      if (!r || !std::isfinite(out[0])) {
                          return make_error<double>(MathError::overflow);
                      }
                      return out[0];
                  },
                  c, real, real)
        .function("planar_orbit",
                  [](const Ints& v, double x, double t) -> Result<double> {
                      const auto r = planar_orbit(field(v), {x, 0.5}, t, 3);
                      if (!r) {
                          return make_error<double>(r.error());
                      }
                      return r->back().x + r->back().y;
                  },
                  c, real, real)
        .function("nullclines",
                  [](const Ints& v, std::int64_t lines) {
                      return count(nullclines(field(v), {rat(-2), rat(2), rat(-2), rat(2)},
                                              static_cast<std::size_t>(lines)));
                  },
                  c, fuzz::integers(0, 7))
        .function("separatrices",
                  [](const Ints& v, std::int64_t i, double t) {
                      return count(separatrices(field(v), static_cast<std::size_t>(i), t, 4.0));
                  },
                  c, fuzz::integers(0, 2), real)
        .function("poincare_return",
                  [](const Ints& v, double x, double s) -> Result<double> {
                      const auto r = poincare_return(field(v), {0, 0}, {x, 0.25}, s, 20.0);
                      if (!r) {
                          return make_error<double>(r.error());
                      }
                      return r->s + r->time;
                  },
                  c, real, real)
        .function("find_limit_cycle",
                  [](double x, double y, double t) -> Result<double> {
                      const MvPoly r2 = vx(2) + vy(2);
                      const auto r = find_limit_cycle({vx() - vy() - vx() * r2, vx() + vy() - vy() * r2}, {x, y}, t);
                      if (!r) {
                          return make_error<double>(r.error());
                      }
                      return r->period;
                  },
                  fuzz::reals(-1.5, 1.5), real, fuzz::reals(-1, 8))
        .function("smooth_equilibrium",
                  [](double x, double y, double k) -> Result<double> {
                      const OdeRhs f = [k](double, std::span<const double> z, std::span<double> d) -> Result<void> {
                          d[0] = z[1];
                          d[1] = -std::sin(z[0]) - k * z[1];
                          return {};
                      };
                      const auto r = smooth_equilibrium(f, {x, y});
                      if (!r) {
                          return make_error<double>(r.error());
                      }
                      return r->point.x + r->trace + r->determinant;
                  },
                  real, real, real)
        .law("winding number against sampling", winding_matches_sampling, coefficients(6), coefficients(10),
             fuzz::integers(1, 4))
        .law("indices of the equilibria add to the winding number", indices_add_up, coefficients(6, 1),
             coefficients(6, 1))
        .law("equilibria known by hand", known_equilibria, small, small, small, small)
        .law("focal values give the sign of a weak focus", weak_focus_sign, fuzz::integers(-3, 3),
             fuzz::integers(1, 3), fuzz::integers(-2, 2), fuzz::integers(-2, 2), fuzz::integers(-3, 3))
        .law("Poincare-Bendixson on a ring", ring, fuzz::integers(-4, 16), fuzz::integers(1, 10),
             fuzz::integers(2, 14), small)
        .law("Dulac certificates hold at sample points", dulac_is_sound, coefficients(8), coefficients(8))
        .law("Hamiltonian, potential and first integrals", integrals_of_a_hamiltonian, coefficients(10))
        .law("equilibria at infinity are radial directions", infinity_is_radial, coefficients(6), coefficients(6))
        .law("Lienard for a cubic", lienard_cubic, small, small, small)
        .run();
}
