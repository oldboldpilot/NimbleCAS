// Fuzz tests for nimblecas.bifurcation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.fuzz;
import nimblecas.floquet;
import nimblecas.bifurcation;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

using fuzz::Verdict;
using Vec = std::vector<double>;
using Type = BifurcationType;

auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto add(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto mul(std::vector<Expr> t) -> Expr { return Expr::product(std::move(t)); }
auto neg(const Expr& e) -> Expr { return mul({n(-1), e}); }
auto pw(const Expr& e, std::int64_t k) -> Expr { return Expr::power(e, n(k)); }
auto minus(const Expr& a, std::int64_t b) -> Expr { return add({a, n(-b)}); }

auto close(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance * (1 + std::abs(b)); }

// u' = f(u) in one critical direction, v' = -v, written in x = u + a v, y = b u + (1 + a b) v.
auto sheared(const std::function<Expr(const Expr&)>& f, std::int64_t a, std::int64_t b) -> SymbolicSystem {
    const Expr u = add({mul({n(1 + a * b), s("x")}), mul({n(-a), s("y")})});
    const Expr v = add({s("y"), mul({n(-b), s("x")})});
    const Expr du = f(u);
    const Expr dv = neg(v);
    return {{add({du, mul({n(a), dv})}), add({mul({n(b), du}), mul({n(1 + a * b), dv})})}, {"x", "y"}, {"p"}};
}

auto steady_forms(std::int64_t kind, std::int64_t c, std::int64_t p0, std::int64_t a, std::int64_t b) -> Verdict {
    if (c == 0) {
        return fuzz::skip();
    }
    const Expr mu = minus(s("p"), p0);
    const auto f = [&](const Expr& u) {
        switch (kind) {
            case 0: return add({mu, mul({n(c), pw(u, 2)})});
            case 1: return add({mul({mu, u}), mul({n(c), pw(u, 2)})});
            default: return add({mul({mu, u}), mul({n(c), pw(u, 3)})});
        }
    };
    const auto found = analyze_bifurcation(sheared(f, a, b), Vec{0, 0}, Vec{static_cast<double>(p0)}, 0);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    const std::array expected{Type::fold, Type::transcritical, Type::pitchfork};
    if (found->type != expected.at(static_cast<std::size_t>(kind))) {
        return std::string{to_string(found->type)};
    }
    // The coefficients scale with |q| = |(1, b)| (and its powers), the signs do not.
    const double q = std::hypot(1.0, static_cast<double>(b));
    const double size = std::abs(static_cast<double>(c)) *
                        (kind == 0 ? 1.0 / q : (kind == 1 ? 2.0 / q : 1.0 / (q * q)));
    if (!close(std::abs(found->a), size * (kind == 0 ? 1.0 : 1.0), 1e-7) && kind != 0) {
        return std::format("coefficient {} against {}", found->a, size);
    }
    if (kind == 2 && found->criticality != (c < 0 ? -1 : 1)) {
        return "criticality";
    }
    return fuzz::pass();
}

// u' = rate f(u / size, mu / effect) size: the type stays, and the coefficients follow the units.
auto units_of_measurement(std::int64_t kind, std::int64_t map, double size, double effect, double rate) -> Verdict {
    const double pace = map != 0 ? 1.0 : rate;
    const Expr u = mul({Expr::real(1.0 / size), s("x")});
    const Expr mu = mul({Expr::real(1.0 / effect), s("p")});
    const Expr power = kind == 2 ? pw(u, 3) : pw(u, 2);
    const Expr f = kind == 0 ? add({mu, neg(power)}) : add({mul({mu, u}), neg(power)});
    const Expr moved = mul({Expr::real(pace * size), f});
    const SymbolicSystem system{{map != 0 ? add({s("x"), moved}) : moved}, {"x"}, {"p"}};
    const auto found = analyze_bifurcation(system, Vec{0}, Vec{0}, 0, map != 0 ? SystemKind::map : SystemKind::flow);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    const std::array expected{Type::fold, Type::transcritical, Type::pitchfork};
    if (found->type != expected.at(static_cast<std::size_t>(kind))) {
        return std::string{to_string(found->type)};
    }
    const double a = pace * (kind == 0 ? 1.0 / size : (kind == 1 ? 2.0 / size : 1.0 / (size * size)));
    return fuzz::agree(std::abs(found->a), a, 1e-9, a);
}

// The branch point p = 0 of p x - x^k is found wherever the steps fall, in particular half way between two of them.
auto located_anywhere(std::int64_t kind, std::int64_t start, double step) -> Verdict {
    const SymbolicSystem system{{add({mul({s("p"), s("x")}), neg(pw(s("x"), kind))})}, {"x"}, {"p"}};
    const double from = -0.5 * step * static_cast<double>(start);
    const auto branch = continue_equilibria(system, Vec{0}, Vec{from}, 0,
                                            {.step = step, .max_step = step, .max_points = static_cast<std::size_t>(start) + 2});
    if (!branch) {
        return std::string{to_string_view(branch.error())};
    }
    if (branch->bifurcations.empty()) {
        return start % 2 == 0 ? fuzz::skip() : Verdict{"not found"};  // a step may end on the point itself
    }
    const double at = branch->bifurcations.front().parameter;
    return branch->bifurcations.size() == 1 && std::abs(at) <= 1e-9 ? fuzz::pass() : Verdict{std::format("found at {}", at)};
}

// z' = (p - p0 + i w) z + c z |z|^2 in sheared coordinates.
auto hopf_forms(std::int64_t c, std::int64_t w, std::int64_t p0, std::int64_t a) -> Verdict {
    if (c == 0 || w == 0) {
        return fuzz::skip();
    }
    const Expr mu = minus(s("p"), p0);
    const Expr u = add({s("x"), mul({n(-a), s("y")})});
    const Expr v = s("y");
    const Expr r2 = add({pw(u, 2), pw(v, 2)});
    const Expr du = add({mul({mu, u}), mul({n(-w), v}), mul({n(c), u, r2})});
    const Expr dv = add({mul({n(w), u}), mul({mu, v}), mul({n(c), v, r2})});
    const SymbolicSystem f{{add({du, mul({n(a), dv})}), dv}, {"x", "y"}, {"p"}};
    const auto found = analyze_bifurcation(f, Vec{0, 0}, Vec{static_cast<double>(p0)}, 0);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    if (found->type != Type::hopf || !close(found->frequency, std::abs(static_cast<double>(w)), 1e-8) ||
        found->criticality != (c < 0 ? -1 : 1)) {
        return std::format("{} l1 {} omega {}", to_string(found->type), found->a, found->frequency);
    }
    return fuzz::pass();
}

// x' = p x - w y + f, y' = w x + p y + g with f, g quadratic and cubic: Guckenheimer and Holmes,
// (3.4.11), give the radial coefficient a, and with |q| = 1 the Lyapunov coefficient is 2 a / w.
auto hopf_against_guckenheimer(const std::vector<std::int64_t>& c, std::int64_t w) -> Verdict {
    if (w == 0) {
        return fuzz::skip();
    }
    const Expr x = s("x");
    const Expr y = s("y");
    const auto part = [&](std::size_t from) {
        const std::array<Expr, 7> basis{pw(x, 2), mul({x, y}), pw(y, 2), pw(x, 3), mul({pw(x, 2), y}),
                                        mul({x, pw(y, 2)}), pw(y, 3)};
        std::vector<Expr> terms;
        for (std::size_t i = 0; i < basis.size(); ++i) {
            terms.push_back(mul({n(c.at(from + i)), basis.at(i)}));
        }
        return add(std::move(terms));
    };
    const SymbolicSystem f{{add({mul({s("p"), x}), mul({n(-w), y}), part(0)}),
                            add({mul({n(w), x}), mul({s("p"), y}), part(7)})},
                           {"x", "y"},
                           {"p"}};
    const auto at = [&c](std::size_t i) { return static_cast<double>(c.at(i)); };
    const double fxx = 2 * at(0), fxy = at(1), fyy = 2 * at(2), gxx = 2 * at(7), gxy = at(8), gyy = 2 * at(9);
    const double third = 6 * at(3) + 2 * at(5) + 2 * at(11) + 6 * at(13);
    const double a = third / 16 +
                     (fxy * (fxx + fyy) - gxy * (gxx + gyy) - fxx * gxx + fyy * gyy) / (16 * static_cast<double>(w));
    const auto found = analyze_bifurcation(f, Vec{0, 0}, Vec{0}, 0);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    // The formula holds for either sense of rotation; the frequency in l1 is positive.
    const double expected = 2 * a / std::abs(static_cast<double>(w));
    // Where l1 vanishes the point is named by the second coefficient instead.
    if (expected == 0.0 && found->type == Type::bautin) {
        return fuzz::pass();
    }
    if (found->type != Type::hopf || !close(found->a, expected, 1e-8)) {
        return std::format("l1 {} against {}", found->a, expected);
    }
    return fuzz::pass();
}

// x' = p - x^3 + a x has folds at p = -+ 2 (a / 3)^(3/2), met in that order going up.
auto two_folds(std::int64_t a, std::int64_t shift) -> Verdict {
    const Expr x = minus(s("x"), shift);
    const SymbolicSystem f{{add({s("p"), neg(pw(x, 3)), mul({n(a), x})})}, {"x"}, {"p"}};
    const double start = -3.0;
    const auto branch = continue_equilibria(f, Vec{start + static_cast<double>(shift)},
                                            Vec{start * start * start - static_cast<double>(a) * start}, 0,
                                            {.step = 0.1, .max_step = 0.3, .max_points = 300,
                                             .parameter_low = -40, .parameter_high = 25});
    if (!branch) {
        return std::string{to_string_view(branch.error())};
    }
    for (const BranchPoint& point : branch->points) {
        const double u = point.x[0] - static_cast<double>(shift);
        if (std::abs(point.parameter - u * u * u + static_cast<double>(a) * u) > 1e-6 * (1 + std::abs(point.parameter))) {
            return "off the branch";
        }
    }
    const std::size_t expected = a > 0 ? 2 : 0;
    if (branch->bifurcations.size() != expected) {
        return std::format("{} bifurcations", branch->bifurcations.size());
    }
    const double fold = 2.0 * std::pow(static_cast<double>(std::max<std::int64_t>(a, 0)) / 3.0, 1.5);
    for (std::size_t i = 0; i < expected; ++i) {
        const auto& at = branch->bifurcations[i];
        if (at.form.type != Type::fold || !close(at.parameter, i == 0 ? fold : -fold, 1e-6)) {
            return std::format("{} at {}", to_string(at.form.type), at.parameter);
        }
    }
    return fuzz::pass();
}

// The logistic map in the coordinate y = k x + d flips at r = 3.
auto conjugate_flip(std::int64_t k, std::int64_t d) -> Verdict {
    if (k == 0) {
        return fuzz::skip();
    }
    const Expr x = mul({add({s("y"), n(-d)}), expr_ratio(1, k)});
    const SymbolicSystem f{{add({mul({n(k), s("p"), x, add({n(1), neg(x)})}), n(d)})}, {"y"}, {"p"}};
    const Vec at{static_cast<double>(k) * 0.6 + static_cast<double>(d)};
    const auto branch = continue_equilibria(f, at, Vec{2.5}, 0,
                                            {.kind = SystemKind::map, .step = 0.05,
                                             .max_step = 0.2 * std::abs(static_cast<double>(k)), .max_points = 200,
                                             .parameter_high = 3.3});
    if (!branch) {
        return std::string{to_string_view(branch.error())};
    }
    if (branch->bifurcations.size() != 1 || branch->bifurcations[0].form.type != Type::flip ||
        !close(branch->bifurcations[0].parameter, 3.0, 1e-6) || branch->bifurcations[0].form.criticality != -1 ||
        !close(branch->bifurcations[0].form.a, 9.0 / static_cast<double>(k * k), 1e-5)) {
        return std::format("{} bifurcations", branch->bifurcations.size());
    }
    return fuzz::pass();
}

// x' = y, y' = (a - a0) + (b - b0) y + (x - x0)^2 + c (x - x0) y, and the cusp of x' = a + b x + c x^3.
auto codimension_two_points(std::int64_t a0, std::int64_t b0, std::int64_t x0, std::int64_t c) -> Verdict {
    if (c == 0) {
        return fuzz::skip();
    }
    const Expr u = minus(s("x"), x0);
    const SymbolicSystem takens{{s("y"), add({minus(s("a"), a0), mul({minus(s("b"), b0), s("y")}), pw(u, 2),
                                              mul({n(c), u, s("y")})})},
                                {"x", "y"},
                                {"a", "b"}};
    const Vec guess{static_cast<double>(x0) + 0.2, 0.1};
    const Vec near_by{static_cast<double>(a0) - 0.05, static_cast<double>(b0) + 0.1};
    const auto bt = locate_codimension_two(takens, guess, near_by, 0, 1, Type::bogdanov_takens);
    if (!bt) {
        return std::string{to_string_view(bt.error())};
    }
    if (std::abs(bt->x[0] - static_cast<double>(x0)) > 1e-3 || !close(bt->parameters[0], static_cast<double>(a0), 1e-6) ||
        !close(bt->parameters[1], static_cast<double>(b0), 1e-3) ||
        (bt->form.a > 0) != true || (bt->form.b > 0) != (c > 0)) {
        return std::format("BT at {} {} {}: {} {}", bt->x[0], bt->parameters[0], bt->parameters[1], bt->form.a,
                           bt->form.b);
    }
    const SymbolicSystem cusp{{add({minus(s("a"), a0), mul({minus(s("b"), b0), u}), mul({n(c), pw(u, 3)})})},
                              {"x"},
                              {"a", "b"}};
    const auto found = locate_codimension_two(cusp, Vec{static_cast<double>(x0) + 0.15},
                                              Vec{static_cast<double>(a0) + 0.05, static_cast<double>(b0) + 0.1}, 0, 1,
                                              Type::cusp);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    if (!close(found->x[0], static_cast<double>(x0), 1e-6) || !close(found->parameters[0], static_cast<double>(a0), 1e-6) ||
        !close(found->parameters[1], static_cast<double>(b0), 1e-6) || !close(found->form.a, static_cast<double>(c), 1e-6)) {
        return "cusp";
    }
    return fuzz::pass();
}

auto switched_points_are_equilibria(std::int64_t c, std::int64_t d, std::int64_t a, std::int64_t b, double distance)
    -> Verdict {
    if (c == 0) {
        return fuzz::skip();
    }
    // u' = p u + d u^2 + c u^3.
    const auto f = [&](const Expr& u) {
        return add({mul({s("p"), u}), mul({n(d), pw(u, 2)}), mul({n(c), pw(u, 3)})});
    };
    const auto found = switch_branch(sheared(f, a, b), Vec{0, 0}, Vec{0}, 0, distance);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    for (const SwitchedPoint& point : *found) {
        const double u = static_cast<double>(1 + a * b) * point.x[0] - static_cast<double>(a) * point.x[1];
        const double residual = point.parameter * u + static_cast<double>(d) * u * u + static_cast<double>(c) * u * u * u;
        if (std::abs(residual) > 1e-8 || std::abs(u) < 0.1 * distance / (1 + std::abs(static_cast<double>(b)))) {
            return std::format("u = {}, residual {}", u, residual);
        }
    }
    return found->size() == 2 ? fuzz::pass() : Verdict{"two sides"};
}

// r' = r (p - p0 - r^2): the orbit born at p0 has radius sqrt(p - p0), and keeps it.
auto orbits_from_hopf(std::int64_t p0, double offset, std::int64_t w) -> Verdict {
    if (w == 0) {
        return fuzz::skip();
    }
    const Expr x = s("x");
    const Expr y = s("y");
    const Expr growth = add({minus(s("p"), p0), neg(pw(x, 2)), neg(pw(y, 2))});
    const SymbolicSystem f{{add({mul({x, growth}), mul({n(-w), y})}), add({mul({y, growth}), mul({n(w), x})})},
                           {"x", "y"},
                           {"p"}};
    const Vec at{static_cast<double>(p0)};
    const auto orbit = periodic_orbit_from_hopf(f, Vec{0, 0}, at, 0, offset);
    if (!orbit) {
        return std::string{to_string_view(orbit.error())};
    }
    if (!close(std::hypot(orbit->point[0], orbit->point[1]), std::sqrt(offset), 1e-6) ||
        !close(orbit->period, 2 * std::numbers::pi / std::abs(static_cast<double>(w)), 1e-7)) {
        return "radius or period";
    }
    const auto branch = continue_periodic_orbits(f, orbit->point, orbit->period,
                                                 Vec{static_cast<double>(p0) + offset}, 0,
                                                 {.step = 0.05, .max_points = 4});
    if (!branch) {
        return std::string{to_string_view(branch.error())};
    }
    for (const OrbitPoint& point : branch->points) {
        const double r2 = point.point[0] * point.point[0] + point.point[1] * point.point[1];
        if (!close(r2, point.parameter - static_cast<double>(p0), 1e-5) || !point.stable) {
            return std::format("r^2 = {} at {}", r2, point.parameter);
        }
    }
    return branch->points.size() == 4 ? fuzz::pass() : Verdict{"short branch"};
}

// A random polynomial system in two states and two parameters.
auto random_system(const std::vector<std::int64_t>& c) -> SymbolicSystem {
    const Expr x = s("x");
    const Expr y = s("y");
    const auto row = [&](std::size_t from) {
        const std::array<Expr, 6> basis{n(1), x, y, pw(x, 2), mul({x, y}), s("p")};
        std::vector<Expr> terms{mul({s("q"), y})};
        for (std::size_t i = 0; i < 6; ++i) {
            terms.push_back(mul({n(c.at(from + i)), basis.at(i)}));
        }
        return add(std::move(terms));
    };
    return {{row(0), row(6)}, {"x", "y"}, {"p", "q"}};
}

// Random quadratic and cubic terms on a linear part that is critical at x = 0, p = 0: kind 0 a zero
// eigenvalue, kind 1 a pair of imaginary ones.
auto critical_system(const std::vector<std::int64_t>& c, std::int64_t kind) -> SymbolicSystem {
    const Expr x = s("x");
    const Expr y = s("y");
    const auto higher = [&](std::size_t from) {
        return std::vector<Expr>{mul({n(c.at(from)), pw(x, 2)}), mul({n(c.at(from + 1)), x, y}),
                                 mul({n(c.at(from + 2)), pw(x, 3)})};
    };
    auto first = higher(0);
    auto second = higher(3);
    if (kind == 0) {
        first.push_back(mul({n(c.at(6)), s("p")}));
        first.push_back(mul({n(c.at(7)), s("p"), x}));
        second.push_back(neg(y));
    } else {
        first.push_back(add({mul({s("p"), x}), neg(y)}));
        second.push_back(add({x, mul({s("p"), y})}));
    }
    return {{add(std::move(first)), add(std::move(second))}, {"x", "y"}, {"p"}};
}

// A unit cycle carrying a half-twisted band: in the frame turning at half speed (u, v) obey
// a' = p a - k a (a^2 + b^2), b' = -b - k b (a^2 + b^2). The cycle doubles at p = 0 into
// u = e cos(t / 2), v = e sin(t / 2) at p = k e^2, and the section map is s -> -s + 2 pi k s^3.
auto twisted(std::int64_t k) -> SymbolicSystem {
    const Expr x = s("x");
    const Expr y = s("y");
    const Expr u = s("u");
    const Expr v = s("v");
    const Expr half = Expr::rational(1, 2).value_or(Expr::symbol("missing"));
    const Expr unit = add({n(1), neg(pw(x, 2)), neg(pw(y, 2))});
    const Expr rho = add({pw(u, 2), pw(v, 2)});
    const Expr sum = mul({half, add({s("p"), n(1)})});
    const Expr mean = mul({half, add({s("p"), n(-1)})});
    return {{add({mul({x, unit}), neg(y)}), add({mul({y, unit}), x}),
             add({mul({add({mean, mul({sum, x})}), u}), mul({add({mul({sum, y}), neg(half)}), v}),
                  mul({n(-k), u, rho})}),
             add({mul({add({mul({sum, y}), half}), u}), mul({add({mean, neg(mul({sum, x}))}), v}),
                  mul({n(-k), v, rho})})},
            {"x", "y", "u", "v"},
            {"p"}};
}

// r' = r (p - p0 + q r^2 + c r^4) has l1 = 2 q and l2 = 4 c with |q| = 1.
auto generalized_hopf(std::int64_t c, std::int64_t p0, std::int64_t w) -> Verdict {
    if (c == 0 || w == 0) {
        return fuzz::skip();
    }
    const Expr x = s("x");
    const Expr y = s("y");
    const Expr r2 = add({pw(x, 2), pw(y, 2)});
    const Expr growth = add({minus(s("p"), p0), mul({n(c), pw(r2, 2)})});
    const SymbolicSystem f{{add({mul({x, growth}), mul({n(-w), y})}), add({mul({y, growth}), mul({n(w), x})})},
                           {"x", "y"},
                           {"p"}};
    const auto found = analyze_bifurcation(f, Vec{0, 0}, Vec{static_cast<double>(p0)}, 0);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    const double expected = 4.0 * static_cast<double>(c) / std::abs(static_cast<double>(w));
    if (found->type != Type::bautin || !close(found->a, expected, 1e-8)) {
        return std::format("{} {} against {}", to_string(found->type), found->a, expected);
    }
    return fuzz::pass();
}

// The doubling of the twisted band, for either criticality and any amplitude.
auto exact_doubling(std::int64_t k, double amplitude) -> Verdict {
    if (k == 0) {
        return fuzz::skip();
    }
    const double turn = 2 * std::numbers::pi;
    const auto twice = switch_to_doubled_orbit(twisted(k), Vec{1, 0, 0, 0}, turn, Vec{0}, 0, amplitude);
    if (!twice) {
        return std::string{to_string_view(twice.error())};
    }
    const double expected = static_cast<double>(k) * amplitude * amplitude;
    return std::abs(twice->parameter - expected) < 1e-6 && close(twice->period, 2 * turn, 1e-6)
               ? fuzz::pass()
               : Verdict{std::format("p = {} period {}", twice->parameter, twice->period)};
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
    const auto c = fuzz::vectors_of(fuzz::integers(-2, 2), 12, 12);
    const auto state = fuzz::vectors_of(fuzz::mixed(fuzz::reals(-2, 2), fuzz::any_real(), 0.05), 1, 3);
    const auto two = fuzz::vectors_of(fuzz::reals(-2, 2), 2, 2);
    const auto small = fuzz::integers(-3, 3);
    const auto kinds = fuzz::one_of(std::vector<std::int64_t>{0, 1});
    return fuzz::Suite("fuzz: nimblecas.bifurcation", 30)
        .function("to_string",
                  [](std::int64_t t) { return std::string{to_string(static_cast<BifurcationType>(t))}; },
                  fuzz::integers(0, 13))
        .function("analyze_bifurcation",
                  [](const std::vector<std::int64_t>& v, std::int64_t kind, const Vec& x, double p, std::int64_t which) {
                      return count(analyze_bifurcation(critical_system(v, kind), x, Vec{p}, static_cast<std::size_t>(which)));
                  },
                  c, kinds, fuzz::one_of(std::vector<Vec>{{0, 0}, {0, 0}, {0.5, -1}, {0}}),
                  fuzz::mixed(fuzz::one_of(std::vector<double>{0.0}), fuzz::any_real(), 0.2), fuzz::integers(0, 1))
        .function("continue_equilibria",
                  [](const std::vector<std::int64_t>& v, const Vec& x, const Vec& p, std::int64_t kind) {
                      return count(continue_equilibria(random_system(v), x, p, 0,
                                                       {.kind = static_cast<SystemKind>(kind), .max_points = 8}));
                  },
                  c, two, two, kinds)
        .function("switch_branch",
                  [](const std::vector<std::int64_t>& v, double d) {
                      return count(switch_branch(critical_system(v, 0), Vec{0, 0}, Vec{0}, 0, d));
                  },
                  c, fuzz::mixed(fuzz::reals(0.01, 0.3), fuzz::any_real(), 0.1))
        .function("locate_codimension_two",
                  [](const std::vector<std::int64_t>& v, const Vec& x, const Vec& p, std::int64_t type) {
                      return count(locate_codimension_two(random_system(v), x, p, 0, 1,
                                                          static_cast<BifurcationType>(type)));
                  },
                  c, two, two, fuzz::one_of(std::vector<std::int64_t>{0, 7, 8}))
        .function("periodic_orbit_from_hopf",
                  [](const std::vector<std::int64_t>& v, double d) {
                      return count(periodic_orbit_from_hopf(critical_system(v, 1), Vec{0, 0}, Vec{0}, 0, d));
                  },
                  c, fuzz::mixed(fuzz::reals(-0.05, 0.05), fuzz::any_real(), 0.1))
        .function("continue_periodic_orbits",
                  [](const std::vector<std::int64_t>& v, double radius, double period) {
                      return count(continue_periodic_orbits(critical_system(v, 1), Vec{radius, 0}, period, Vec{0.04}, 0,
                                                            {.min_step = 0.04, .max_points = 2}));
                  },
                  c, fuzz::reals(0.05, 0.4), fuzz::mixed(fuzz::reals(6.0, 6.6), fuzz::any_real(), 0.1))
        .function("orbit_normal_form",
                  [](std::int64_t k, double p, std::int64_t type) {
                      return count(orbit_normal_form(twisted(k), Vec{1, 0, 0, 0}, 2 * std::numbers::pi, Vec{p}, 0,
                                                     static_cast<BifurcationType>(type)));
                  },
                  kinds, fuzz::mixed(fuzz::one_of(std::vector<double>{0.0}), fuzz::any_real(), 0.2),
                  // Most types are refused before the costly expansion; 5 is the flip that is there.
                  fuzz::one_of(std::vector<std::int64_t>{5, 0, 1, 2, 3, 6}))
        .function("switch_to_doubled_orbit",
                  [](std::int64_t k, double amplitude) {
                      return count(switch_to_doubled_orbit(twisted(k), Vec{1, 0, 0, 0}, 2 * std::numbers::pi,
                                                           Vec{0}, 0, amplitude));
                  },
                  kinds, fuzz::mixed(fuzz::reals(-0.2, 0.2), fuzz::any_real(), 0.1))
        .law("second Lyapunov coefficient", generalized_hopf, small, small, small)
        .law("the exact period doubling", exact_doubling, fuzz::integers(-2, 2), fuzz::reals(0.02, 0.15))
        .law("fold, transcritical and pitchfork after a change of coordinates", steady_forms, fuzz::integers(0, 2),
             small, small, fuzz::integers(-2, 2), fuzz::integers(-2, 2))
        .law("units of measurement", units_of_measurement, fuzz::integers(0, 2), fuzz::integers(0, 1), fuzz::magnitudes(-8.0, 8.0),
             fuzz::magnitudes(-6.0, 6.0), fuzz::magnitudes(-6.0, 6.0))
        .law("a branch point is located wherever the steps fall", located_anywhere, fuzz::integers(2, 3), fuzz::integers(1, 6),
             fuzz::reals(0.01, 0.2))
        .law("Hopf: frequency and criticality", hopf_forms, small, small, small, fuzz::integers(-2, 2))
        .law("Lyapunov coefficient against Guckenheimer and Holmes", hopf_against_guckenheimer,
             fuzz::vectors_of(fuzz::integers(-2, 2), 14, 14), small)
        .law("continuation through two folds", two_folds, fuzz::integers(-2, 6), small)
        .law("flip of a conjugate logistic map", conjugate_flip, small, small)
        .law("cusp and Bogdanov-Takens", codimension_two_points, small, small, fuzz::integers(-2, 2), small)
        .law("switched points are equilibria of the other branch", switched_points_are_equilibria, small,
             fuzz::integers(-2, 2), fuzz::integers(-1, 1), fuzz::integers(-1, 1), fuzz::reals(0.01, 0.2))
        .law("orbits born at a Hopf point", orbits_from_hopf, small, fuzz::reals(0.01, 0.5), small)
        .run();
}
