// Fuzz tests for nimblecas.pde (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Series in time against solutions in closed form: a shifted profile for transport, the mean over
// a normal variable for heat, d'Alembert for waves, characteristics for Burgers, the logistic
// curve for a reaction. Every series is also put back into its equation at a point.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.pde;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;

namespace {

using Series = std::vector<RationalPoly>;
using Doubles = std::vector<double>;

[[nodiscard]] auto number(const Rational& r) -> double { return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator()); }
[[nodiscard]] auto value(const RationalPoly& p, double x) -> double {
    double sum = 0.0;
    for (const Rational& c : p.coefficients() | std::views::reverse) {
        sum = sum * x + number(c);
    }
    return sum;
}
// The k-th derivative at x.
[[nodiscard]] auto slope(const RationalPoly& p, double x, int k) -> double {
    double sum = 0.0;
    for (std::size_t i = p.coefficients().size(); i-- > static_cast<std::size_t>(k);) {
        double factor = 1.0;
        for (int j = 0; j < k; ++j) {
            factor *= static_cast<double>(i) - j;
        }
        sum = sum * x + factor * number(p.coefficient(i));
    }
    return sum;
}
[[nodiscard]] auto broken(std::string_view what, double got, double want) -> Verdict {
    return std::format("{}: {:.17g} instead of {:.17g}", what, got, want);
}
[[nodiscard]] auto near(double a, double b, double tol) -> bool { return std::abs(a - b) <= tol * (1.0 + std::abs(a) + std::abs(b)); }

[[nodiscard]] auto rationals(std::int64_t size, std::int64_t bottom) -> fuzz::Domain<Rational> {
    return {.draw = [=](fuzz::Source& s) {
        const auto top = static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(2 * size + 1))) - size;
        return Rational::make(top, 1 + static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(bottom)))).value_or(Rational{});
    }};
}
[[nodiscard]] auto polynomials(std::size_t degree) -> fuzz::Domain<RationalPoly> {
    return fuzz::mapped(fuzz::vectors_of(rationals(4, 2), 0, degree + 1), [](const std::vector<Rational>& c) { return RationalPoly::from_coeffs(c); });
}
// 64-bit fractions overflow at the higher orders; that is an answer, but not one to check.
template <class T>
[[nodiscard]] auto judged(const Result<T>& r, auto check) -> Verdict {
    if (r == std::unexpected(MathError::overflow)) {
        return fuzz::skip();
    }
    return r.transform(check).value_or("refused");
}
[[nodiscard]] auto coefficient_values(const Series& c, double x, int derivative) -> Doubles {
    Doubles out;
    std::ranges::transform(c, std::back_inserter(out), [&](const RationalPoly& p) { return slope(p, x, derivative); });
    return out;
}
// The coefficient of t^n of a product of series, from their values at a point.
[[nodiscard]] auto times(const Doubles& a, const Doubles& b) -> Doubles {
    Doubles out(a.size(), 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; i + j < a.size(); ++j) {
            out.at(i + j) += a.at(i) * b.at(j);
        }
    }
    return out;
}

// --- Linear equations --------------------------------------------------------

// u_t = c u_x + a u_xx has the solution E phi(x + c t + sqrt(2 a t) Z) with a normal variable Z,
// whose even moments are 1, 1, 3, 15, 105, ...
[[nodiscard]] auto spread_profile(const RationalPoly& phi, double x, double c, double a, double t) -> double {
    double sum = 0.0;
    double weight = 1.0;  // (2 a t)^j (2j - 1)!! / (2j)! = (a t)^j / j!
    for (int j = 0; 2 * j <= phi.degree(); ++j) {
        sum += weight * slope(phi, x + c * t, 2 * j);
        weight *= a * t / (j + 1);
    }
    return sum;
}
auto linear_law(const RationalPoly& phi, const Rational& speed, const Rational& spread, const Rational& x, const Rational& t) -> Verdict {
    const auto order = static_cast<std::size_t>(std::max<std::int64_t>(phi.degree(), 0) + 1);
    const double c = number(speed);
    const double a = number(spread);
    const auto at = [&](const Result<Series>& s) { return s.and_then([&](const Series& u) { return evaluate(u, x, t); }).transform(number); };
    const auto check = [&](std::string_view what, const SpatialOperator& l, double by_speed, double by_spread) {
        const double want = spread_profile(phi, number(x), by_speed, by_spread, number(t));
        return judged(at(solve_evolution_pde(l, phi, order)), [&](double got) { return near(got, want, 1e-11) ? fuzz::pass() : broken(what, got, want); });
    };
    Verdict last = fuzz::skip();
    for (const Verdict& v : {check("transport", transport_operator(speed), c, 0.0), check("heat", heat_operator(spread), 0.0, a), check("both", advection_diffusion(speed, spread), c, a)}) {
        if (v != fuzz::skip()) {
            last = v;
        }
        if (v && v != fuzz::skip()) {
            return v;
        }
    }
    return last;
}
// u_tt = c^2 u_xx: half of each profile goes each way, and the speeds add their integral between.
auto wave_law(const RationalPoly& phi, const RationalPoly& psi, const Rational& speed, const Rational& x, const Rational& t) -> Verdict {
    const auto order = static_cast<std::size_t>(std::max({phi.degree(), psi.degree() + 1, std::int64_t{1}}) + 1);
    const double c = number(speed);
    const double s = number(t);
    const double left = number(x) - c * s;
    const double right = number(x) + c * s;
    const auto integral = [&](double end) {
        double sum = 0.0;
        for (std::size_t i = psi.coefficients().size(); i-- > 0;) {
            sum = (sum + number(psi.coefficient(i)) / static_cast<double>(i + 1)) * end;
        }
        return sum;
    };
    const double moved = c == 0.0 ? s * value(psi, number(x)) : (integral(right) - integral(left)) / (2.0 * c);
    const double want = 0.5 * (value(phi, left) + value(phi, right)) + moved;
    return judged(wave_equation(speed, phi, psi, order).and_then([&](const Series& u) { return evaluate(u, x, t); }), [&](const Rational& got) {
        const auto direct = speed.multiply(speed).and_then([&](const Rational& c2) { return solve_wave_pde(heat_operator(c2), phi, psi, order); }).and_then([&](const Series& u) { return evaluate(u, x, t); });
        return near(number(got), want, 1e-10) && direct == got ? fuzz::pass() : broken("wave", number(got), want);
    });
}

// --- Equations with products -------------------------------------------------

// Puts a series back: (n+1) c_(n+1), or (n+2)(n+1) c_(n+2), against the right side of the equation.
[[nodiscard]] auto put_back(const Series& c, double x, int in_time, const auto& right_side) -> Verdict {
    const Doubles u = coefficient_values(c, x, 0);
    const Doubles right = right_side(u, coefficient_values(c, x, 1), coefficient_values(c, x, 2), coefficient_values(c, x, 3));
    const auto step = static_cast<std::size_t>(in_time);
    for (std::size_t n = 0; n + step < c.size(); ++n) {
        const double k = static_cast<double>(n) + 1.0;
        const double left = u.at(n + step) * (in_time == 1 ? k : k * (k + 1.0));
        if (!near(left, right.at(n), 1e-9)) {
            return broken(std::format("the equation at t^{}", n), left, right.at(n));
        }
    }
    return fuzz::pass();
}
[[nodiscard]] auto combined(std::size_t n, const auto& term) -> Doubles {
    Doubles out;
    for (std::size_t i = 0; i < n; ++i) {
        out.push_back(term(i));
    }
    return out;
}
auto burgers_law(const RationalPoly& phi, const Rational& viscosity, double x, std::int64_t order) -> Verdict {
    const double nu = number(viscosity);
    return judged(burgers(viscosity, phi, static_cast<std::size_t>(order)), [&](const Series& c) {
        return c.size() != static_cast<std::size_t>(order) + 1 || !c.front().is_equal(phi) ? Verdict{"the first terms"} : put_back(c, x, 1, [&](const Doubles& u, const Doubles& ux, const Doubles& uxx, const Doubles&) {
            const Doubles product = times(u, ux);
            return combined(u.size(), [&](std::size_t i) { return nu * uxx.at(i) - product.at(i); });
        });
    });
}
// Without viscosity every value keeps its speed: u(x, t) = phi(x - u t).
auto characteristics_law(const RationalPoly& phi, double x) -> Verdict {
    return judged(burgers(Rational{}, phi, 4), [&](const Series& c) {
        const double t = 1e-3;
        double u = value(phi, x);
        for (int i = 0; i < 60; ++i) {
            u = value(phi, x - u * t);
        }
        double got = 0.0;
        for (const RationalPoly& p : c | std::views::reverse) {
            got = got * t + value(p, x);
        }
        // The fifth order is left out: (|phi| + |phi'|) t to the fifth, times the profile.
        const double scale = 1.0 + std::abs(value(phi, x)) + std::abs(slope(phi, x, 1)) + std::abs(slope(phi, x, 2)) + std::abs(slope(phi, x, 3));
        return std::abs(got - u) <= 200.0 * scale * std::pow(scale * t, 5.0) + 1e-13 * scale ? fuzz::pass() : broken("along a characteristic", got, u);
    });
}
auto reaction_law(const RationalPoly& phi, const Rational& spread, double x, std::int64_t order) -> Verdict {
    const auto n = static_cast<std::size_t>(order);
    const double a = number(spread);
    const Verdict still = judged(reaction_diffusion_quadratic(Rational{}, phi, n), [&](const Series& c) -> Verdict {
        // Without diffusion each point has u = phi / (1 - phi t).
        for (std::size_t i = 0; i < c.size(); ++i) {
            const double want = std::pow(value(phi, x), static_cast<double>(i + 1));
            if (!near(value(c.at(i), x), want, 1e-9)) {
                return broken("reaction", value(c.at(i), x), want);
            }
        }
        return fuzz::pass();
    });
    if (still && still != fuzz::skip()) {
        return still;
    }
    return judged(reaction_diffusion_quadratic(spread, phi, n), [&](const Series& c) {
        return put_back(c, x, 1, [&](const Doubles& u, const Doubles&, const Doubles& uxx, const Doubles&) {
            const Doubles square = times(u, u);
            return combined(u.size(), [&](std::size_t i) { return a * uxx.at(i) + square.at(i); });
        });
    });
}
auto fisher_law(const RationalPoly& phi, const Rational& spread, const Rational& rate, double x, std::int64_t order) -> Verdict {
    const auto n = static_cast<std::size_t>(order);
    const double a = number(spread);
    const double k = number(rate);
    const Verdict still = judged(fisher_kpp(Rational{}, rate, phi, n), [&](const Series& c) -> Verdict {
        // Without diffusion each point follows the logistic curve; its slope at the start.
        const double start = value(phi, x);
        const double t = 1e-3;
        const double want = start / (start + (1.0 - start) * std::exp(-k * t));
        double got = 0.0;
        for (const RationalPoly& p : c | std::views::reverse) {
            got = got * t + value(p, x);
        }
        const double scale = (1.0 + std::abs(k)) * (1.0 + std::abs(start));
        return std::abs(got - want) <= 50.0 * scale * std::pow(scale * t, static_cast<double>(n + 1)) + 1e-13 * scale ? fuzz::pass() : broken("logistic curve", got, want);
    });
    if (still && still != fuzz::skip()) {
        return still;
    }
    return judged(fisher_kpp(spread, rate, phi, n), [&](const Series& c) {
        return put_back(c, x, 1, [&](const Doubles& u, const Doubles&, const Doubles& uxx, const Doubles&) {
            const Doubles square = times(u, u);
            return combined(u.size(), [&](std::size_t i) { return a * uxx.at(i) + k * (u.at(i) - square.at(i)); });
        });
    });
}
auto kdv_law(const RationalPoly& phi, double x, std::int64_t order) -> Verdict {
    return judged(kdv(phi, static_cast<std::size_t>(order)), [&](const Series& c) {
        return put_back(c, x, 1, [&](const Doubles& u, const Doubles& ux, const Doubles&, const Doubles& uxxx) {
            const Doubles product = times(u, ux);
            return combined(u.size(), [&](std::size_t i) { return -uxxx.at(i) - product.at(i); });
        });
    });
}
auto klein_gordon_law(const RationalPoly& phi, const RationalPoly& psi, const Rational& speed, const Rational& mass2, const Rational& coupling, double x, std::int64_t order) -> Verdict {
    return judged(klein_gordon_cubic(speed, mass2, coupling, phi, psi, static_cast<std::size_t>(order)), [&](const Series& c) {
        const bool data = c.at(0).is_equal(phi) && c.at(1).is_equal(psi) && c.size() == static_cast<std::size_t>(order) + 1;
        return !data ? Verdict{"the data at the start"} : put_back(c, x, 2, [&](const Doubles& u, const Doubles&, const Doubles& uxx, const Doubles&) {
            const Doubles cube = times(times(u, u), u);
            const double c2 = number(speed) * number(speed);
            return combined(u.size(), [&](std::size_t i) { return c2 * uxx.at(i) - number(mass2) * u.at(i) - number(coupling) * cube.at(i); });
        });
    });
}
// u_t = L u + N u with a product of the caller's: u_t = (u^2)_x + s u_x, by both methods.
auto general_law(const RationalPoly& phi, const Rational& speed, double x, std::int64_t order) -> Verdict {
    const TimeSeriesOperator flux = [](const Series& u) { return series_product(u, u).and_then(series_dx); };
    const auto n = static_cast<std::size_t>(order);
    const auto result = solve_nonlinear_evolution_pde(transport_operator(speed), flux, phi, n);
    const auto homotopy = solve_nonlinear_evolution_pde_hpm(transport_operator(speed), flux, phi, n);
    const bool refused = solve_nonlinear_evolution_pde(transport_operator(speed), {}, phi, n) == std::unexpected(MathError::domain_error) &&
                         solve_nonlinear_evolution_pde_hpm({}, flux, phi, 0) == std::unexpected(MathError::domain_error);
    if (!refused) {
        return "no operator, or no term";
    }
    return judged(result, [&](const Series& c) {
        const bool same = homotopy.transform([&](const Series& h) { return std::ranges::equal(h, c, [](const RationalPoly& a, const RationalPoly& b) { return a.is_equal(b); }); }).value_or(false);
        return !same ? Verdict{"the two methods differ"} : put_back(c, x, 1, [&](const Doubles& u, const Doubles& ux, const Doubles&, const Doubles&) {
            const Doubles product = times(u, ux);
            return combined(u.size(), [&](std::size_t i) { return 2.0 * product.at(i) + number(speed) * ux.at(i); });
        });
    });
}
auto series_law(const std::vector<RationalPoly>& a, const std::vector<RationalPoly>& b, const Rational& s, double x) -> Verdict {
    const auto n = std::min(a.size(), b.size());
    const Series left(a.begin(), a.begin() + static_cast<std::ptrdiff_t>(n));
    const Series right(b.begin(), b.begin() + static_cast<std::ptrdiff_t>(n));
    if (a.size() != b.size() && series_product(a, b) != std::unexpected(MathError::domain_error)) {
        return "series of different lengths";
    }
    return judged(zip_results(series_product(left, right), series_dx(left), series_scale(left, s)), unpacked([&](const Series& product, const Series& derivative, const Series& scaled) -> Verdict {
        const Doubles want = times(coefficient_values(left, x, 0), coefficient_values(right, x, 0));
        for (std::size_t i = 0; i < n; ++i) {
            if (!near(value(product.at(i), x), want.at(i), 1e-11) || !near(value(derivative.at(i), x), slope(left.at(i), x, 1), 1e-12) || !near(value(scaled.at(i), x), number(s) * value(left.at(i), x), 1e-12)) {
                return std::format("the coefficient of t^{}", i);
            }
        }
        return product.size() == n && derivative.size() == n && scaled.size() == n ? fuzz::pass() : Verdict{"length"};
    }));
}

// --- Schroedinger's equation -------------------------------------------------

auto schrodinger_law(const RationalPoly& potential, const RationalPoly& phi, double x, std::int64_t order) -> Verdict {
    const auto n = static_cast<std::size_t>(order);
    const auto back = [&](const std::vector<ComplexPoly>& c, double v) -> Verdict {
        // i u_t = -u_xx + V u, in both parts.
        for (std::size_t k = 0; k + 1 < c.size(); ++k) {
            const double m = static_cast<double>(k) + 1.0;
            const double re = slope(c.at(k).im, x, 2) * -1.0 + v * value(c.at(k).im, x);  // of u_t
            const double im = slope(c.at(k).re, x, 2) - v * value(c.at(k).re, x);
            if (!near(m * value(c.at(k + 1).re, x), re, 1e-9) || !near(m * value(c.at(k + 1).im, x), im, 1e-9)) {
                return std::format("the equation at t^{}", k);
            }
        }
        const ComplexPoly start = ComplexPoly::make(phi, RationalPoly{});
        return c.size() == n + 1 && c.front().is_equal(start) && start.is_zero() == phi.is_zero() ? fuzz::pass() : Verdict{"the start"};
    };
    const Verdict free = judged(schrodinger_free_particle(phi, n), [&](const std::vector<ComplexPoly>& c) { return back(c, 0.0); });
    return free && free != fuzz::skip() ? free : judged(solve_schrodinger(potential, phi, n), [&](const std::vector<ComplexPoly>& c) { return back(c, value(potential, x)); });
}

// --- Boundary values ---------------------------------------------------------

auto poisson_law(const RationalPoly& f, const Rational& a, const Rational& b, const std::vector<Rational>& ends) -> Verdict {
    const Rational alpha = ends.at(0);
    const Rational beta = ends.at(1);
    const auto solution = solve_poisson_bvp_1d(f, a, alpha, b, beta);
    if (a == b) {
        return solution == std::unexpected(MathError::domain_error) ? fuzz::pass() : Verdict{"an interval of no length"};
    }
    return judged(solution, [&](const RationalPoly& u) {
        const bool equation = u.derivative().and_then([](const RationalPoly& d) { return d.derivative(); }).transform([&](const RationalPoly& d2) { return d2.is_equal(f); }).value_or(false);
        return equation && evaluate({u}, a, Rational{}) == alpha && evaluate({u}, b, Rational{}) == beta ? fuzz::pass() : Verdict{"the equation or an end"};
    });
}
auto robin_law(const RationalPoly& f, const Rational& a, const Rational& b, const std::vector<Rational>& c) -> Verdict {
    const auto solution = solve_poisson_robin_1d(f, a, c.at(0), c.at(1), c.at(2), b, c.at(3), c.at(4), c.at(5));
    const auto v = [&](std::size_t i) { return number(c.at(i)); };
    // A line without load that meets both conditions with 0: then the values at the ends do not
    // fix the solution.
    const double determinant = (v(0) * number(a) + v(1)) * v(3) - (v(3) * number(b) + v(4)) * v(0);
    if (a == b || std::abs(determinant) < 1e-9) {
        return solution == std::unexpected(MathError::domain_error) || solution == std::unexpected(MathError::overflow) ? fuzz::pass() : Verdict{"conditions that fix nothing"};
    }
    return judged(solution, [&](const RationalPoly& u) {
        const bool equation = u.derivative().and_then([](const RationalPoly& d) { return d.derivative(); }).transform([&](const RationalPoly& d2) { return d2.is_equal(f); }).value_or(false);
        const double left = v(0) * value(u, number(a)) + v(1) * slope(u, number(a), 1);
        const double right = v(3) * value(u, number(b)) + v(4) * slope(u, number(b), 1);
        return equation && near(left, v(2), 1e-9) && near(right, v(5), 1e-9) ? fuzz::pass() : broken("an end", left, v(2));
    });
}
auto orders_law(std::int64_t order) -> Verdict {
    const auto n = static_cast<std::size_t>(order);
    const RationalPoly line = RationalPoly::monomial(Rational::from_int(1), 1);
    const auto refused = [](const auto& r) { return r == std::unexpected(MathError::domain_error) || r == std::unexpected(MathError::overflow); };
    const bool all = refused(solve_evolution_pde(heat_operator(Rational{}), line, n)) && refused(burgers(Rational{}, line, n)) && refused(wave_equation(Rational{}, line, line, n)) &&
                     refused(kdv(line, n)) && refused(solve_schrodinger(RationalPoly{}, line, n)) && refused(fisher_kpp(Rational{}, Rational{}, line, n)) &&
                     refused(klein_gordon_cubic(Rational{}, Rational{}, Rational{}, line, line, n));
    return all ? fuzz::pass() : Verdict{"an order without terms or beyond the limit"};
}

}  // namespace

auto main() -> int {
    const auto profile = polynomials(5);
    const auto small = polynomials(3);
    const auto q = rationals(5, 3);
    const auto positive = fuzz::mapped(rationals(5, 3), [](const Rational& r) { return r.numerator() < 0 ? r.negate().value_or(r) : r; });
    const auto x = fuzz::reals(-2.0, 2.0);
    const auto order = fuzz::integers(1, 4);
    const auto series = fuzz::vectors_of(small, 1, 4);
    return fuzz::Suite("fuzz: nimblecas.pde", 150)
        .function("solve_evolution_pde", linear_law, profile, q, positive, q, q)
        .function("evaluate", linear_law, profile, q, positive, q, q)
        .function("heat_operator", linear_law, profile, q, positive, q, q)
        .function("transport_operator", linear_law, profile, q, positive, q, q)
        .function("advection_diffusion", linear_law, profile, q, positive, q, q)
        .function("solve_wave_pde", wave_law, profile, small, q, q, q)
        .function("wave_equation", wave_law, profile, small, q, q, q)
        .function("series_scale", series_law, series, series, q, x)
        .function("series_dx", series_law, series, series, q, x)
        .function("series_product", series_law, series, series, q, x)
        .function("solve_nonlinear_evolution_pde", general_law, small, q, x, order)
        .function("solve_nonlinear_evolution_pde_hpm", general_law, small, q, x, order)
        .function("burgers", burgers_law, small, q, x, order)
        .function("burgers, characteristics", characteristics_law, small, x)
        .function("reaction_diffusion_quadratic", reaction_law, small, q, x, order)
        .function("fisher_kpp", fisher_law, small, q, q, x, order)
        .function("kdv", kdv_law, small, x, order)
        .function("klein_gordon_cubic", klein_gordon_law, small, small, q, q, q, x, fuzz::integers(1, 5))
        .function("solve_schrodinger", schrodinger_law, small, small, x, order)
        .function("schrodinger_free_particle", schrodinger_law, small, small, x, order)
        .function("is_zero", schrodinger_law, small, small, x, order)
        .function("make", schrodinger_law, small, small, x, order)
        .function("is_equal", schrodinger_law, small, small, x, order)
        .function("solve_poisson_bvp_1d", poisson_law, profile, q, q, fuzz::vectors_of(q, 2, 2))
        .function("solve_poisson_robin_1d", robin_law, small, q, q, fuzz::vectors_of(rationals(3, 1), 6, 6))
        .function("orders", orders_law, fuzz::one_of(std::vector<std::int64_t>{0, 1'000'000'000'000, std::numeric_limits<std::int64_t>::max()}))
        .run();
}
