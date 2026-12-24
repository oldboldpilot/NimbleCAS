// Tests for nimblecas.odesolve: the order conditions of the tableaux, problems with a closed
// solution, and published reference values.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.odesolve;
import nimblecas.testing;

using namespace nimblecas;
using std::numbers::pi;
using testing::TestContext;
using testing::TestSuite;

namespace {

using State = std::span<const double>;
using Slope = std::span<double>;

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

// --- Rooted trees ------------------------------------------------------------

struct Tree {
    std::vector<std::size_t> children;  // indices into the list of trees, not increasing
    int order = 1;
    double density = 1.0;  // gamma
};

// Every rooted tree with at most `order` vertices, smaller ones first.
auto trees(int order) -> std::vector<Tree> {
    std::vector<Tree> all{{}};
    for (int size = 2; size <= order; ++size) {
        std::vector<Tree> found;
        std::vector<std::size_t> picked;
        const auto choose = [&](this const auto& self, int left, std::size_t highest) -> void {
            if (left == 0) {
                Tree t{.children = picked, .order = size, .density = static_cast<double>(size)};
                for (std::size_t c : picked) {
                    t.density *= all.at(c).density;
                }
                found.push_back(std::move(t));
                return;
            }
            for (std::size_t i = 0; i <= highest && i < all.size(); ++i) {
                if (all.at(i).order <= left) {
                    picked.push_back(i);
                    self(left - all.at(i).order, i);
                    picked.pop_back();
                }
            }
        };
        choose(size - 1, all.size() - 1);
        all.insert(all.end(), found.begin(), found.end());
    }
    return all;
}

// The stage weights Phi(tree) of the matrix a, for every tree, in the arithmetic T.
template <class T>
auto stage_weights(const std::vector<Tree>& list, const std::vector<T>& a, std::size_t s,
                   const auto& add, const auto& multiply, const T& zero, const T& one)
    -> std::vector<std::vector<T>> {
    std::vector<std::vector<T>> phi;
    std::vector<std::vector<T>> moved;  // a * phi
    for (const Tree& tree : list) {
        std::vector<T> p(s, one);
        for (std::size_t c : tree.children) {
            for (std::size_t i = 0; i < s; ++i) {
                p.at(i) = multiply(p.at(i), moved.at(c).at(i));
            }
        }
        std::vector<T> m(s, zero);
        for (std::size_t i = 0; i < s; ++i) {
            for (std::size_t j = 0; j < s; ++j) {
                m.at(i) = add(m.at(i), multiply(a.at(i * s + j), p.at(j)));
            }
        }
        phi.push_back(std::move(p));
        moved.push_back(std::move(m));
    }
    return phi;
}

auto values(const std::vector<TableauEntry>& entries) -> std::vector<double> {
    std::vector<double> out;
    for (const TableauEntry& e : entries) {
        out.push_back(e.value());
    }
    return out;
}

// The largest miss of b . Phi(tree) = at^|tree| / gamma(tree) over the trees up to `order`.
auto order_defect(const ButcherTableau& t, const std::vector<double>& b, int order, double at = 1.0)
    -> double {
    const auto list = trees(order);
    const auto phi = stage_weights<double>(list, values(t.a), t.stages, std::plus{}, std::multiplies{}, 0.0, 1.0);
    double worst = 0.0;
    for (std::size_t k = 0; k < list.size(); ++k) {
        double sum = 0.0;
        for (std::size_t i = 0; i < t.stages; ++i) {
            sum += b.at(i) * phi.at(k).at(i);
        }
        worst = std::max(worst, std::abs(sum - std::pow(at, list.at(k).order) / list.at(k).density));
    }
    return worst;
}

// The weights of the continuous output at the fraction s of a step.
auto dense_weights(const ButcherTableau& t, double s) -> std::vector<double> {
    std::vector<double> b(t.stages, 0.0);
    for (std::size_t i = 0; i < t.stages; ++i) {
        for (std::size_t k = t.degree; k-- > 0;) {
            b.at(i) = (b.at(i) + t.dense.at(i * t.degree + k).value()) * s;
        }
    }
    return b;
}

auto rational(const TableauEntry& e) -> BigRational {
    const auto whole = [](double v) { return BigInt::from_i64(static_cast<std::int64_t>(v)); };
    return BigRational::make(whole(e.numerator), whole(e.denominator)).value_or(BigRational::from_int(-987654321));
}

// The same conditions in exact arithmetic: the number of trees that fail.
auto exact_failures(const ButcherTableau& t, const std::vector<TableauEntry>& b, int order,
                    const BigRational& at) -> std::size_t {
    const auto list = trees(order);
    std::vector<BigRational> a;
    for (const TableauEntry& e : t.a) {
        a.push_back(rational(e));
    }
    const auto phi = stage_weights<BigRational>(
        list, a, t.stages, [](const BigRational& x, const BigRational& y) { return x.add(y); },
        [](const BigRational& x, const BigRational& y) { return x.multiply(y); }, BigRational{},
        BigRational::from_int(1));
    std::size_t failures = 0;
    for (std::size_t k = 0; k < list.size(); ++k) {
        BigRational sum;
        for (std::size_t i = 0; i < t.stages; ++i) {
            sum = sum.add(rational(b.at(i)).multiply(phi.at(k).at(i)));
        }
        BigRational power = BigRational::from_int(1);
        for (int j = 0; j < list.at(k).order; ++j) {
            power = power.multiply(at);
        }
        const auto expected = power.divide(BigRational::from_int(static_cast<std::int64_t>(list.at(k).density)));
        failures += expected == sum ? 0 : 1;
    }
    return failures;
}

auto tree_counts(TestContext& t) -> void {
    // The number of rooted trees with up to n vertices (OEIS A000081, partial sums).
    constexpr std::array<std::size_t, 8> kCounts{1, 2, 4, 8, 17, 37, 85, 200};
    for (std::size_t n = 0; n < kCounts.size(); ++n) {
        t.expect(trees(static_cast<int>(n) + 1).size() == kCounts.at(n), "rooted trees");
    }
}

auto rows_sum_to_c(TestContext& t, const ButcherTableau& tab, std::string_view name) -> void {
    for (std::size_t i = 0; i < tab.stages; ++i) {
        double sum = 0.0;
        for (std::size_t j = 0; j < tab.stages; ++j) {
            sum += tab.a.at(i * tab.stages + j).value();
        }
        t.expect(std::abs(sum - tab.c.at(i).value()) < 2e-13, std::format("{}: row {} sums to c", name, i));
    }
}

auto rational_tableaux(TestContext& t) -> void {
    t.with(butcher_tableau(OdeMethod::dormand_prince54), "butcher_tableau gives a value", [&](const auto& dp) {
        const auto one = BigRational::from_int(1);
        t.expect(exact_failures(dp, dp.b, 5, one) == 0, "dp54 has order 5 exactly");
        t.expect(exact_failures(dp, dp.b, 6, one) > 0, "and not 6");
        t.expect(exact_failures(dp, dp.b_embedded, 4, one) == 0, "its embedded method order 4");
        t.expect(exact_failures(dp, dp.b_embedded, 5, one) > 0, "and not 5");
        for (int tenth : {1, 3, 5, 7, 10}) {
            t.with(BigRational::make(BigInt::from_i64(tenth), BigInt::from_i64(10)), "make gives a value", [&](const auto& s) {
                std::vector<TableauEntry> b(dp.stages);
                BigRational power = s;
                std::vector<BigRational> weights(dp.stages);
                for (std::size_t k = 0; k < dp.degree; ++k) {
                    for (std::size_t i = 0; i < dp.stages; ++i) {
                        weights.at(i) = weights.at(i).add(rational(dp.dense.at(i * dp.degree + k)).multiply(power));
                    }
                    power = power.multiply(s);
                }
                const auto list = trees(4);
                std::vector<BigRational> a;
                for (const TableauEntry& e : dp.a) {
                    a.push_back(rational(e));
                }
                const auto phi = stage_weights<BigRational>(
                    list, a, dp.stages, [](const BigRational& x, const BigRational& y) { return x.add(y); },
                    [](const BigRational& x, const BigRational& y) { return x.multiply(y); }, BigRational{}, one);
                for (std::size_t k = 0; k < list.size(); ++k) {
                    BigRational sum;
                    for (std::size_t i = 0; i < dp.stages; ++i) {
                        sum = sum.add(weights.at(i).multiply(phi.at(k).at(i)));
                    }
                    BigRational expected = one;
                    for (int j = 0; j < list.at(k).order; ++j) {
                        expected = expected.multiply(s);
                    }
                    t.with(expected.divide(BigRational::from_int(static_cast<std::int64_t>(list.at(k).density))), "divide gives a value", [&](const auto& value) {
                        expected = value;
                    });
                    t.expect(sum.subtract(expected).is_zero(), "dp54 continuous output has order 4 exactly");
                }
            });
        }
        t.with(butcher_tableau(OdeMethod::rk4), "butcher_tableau gives a value", [&](const auto& rk) {
            t.expect(exact_failures(rk, rk.b, 4, one) == 0, "rk4 has order 4 exactly");
            t.expect(exact_failures(rk, rk.b, 5, one) > 0, "and not 5");
        });
    });
}

auto tableaux(TestContext& t) -> void {
    using enum OdeMethod;
    for (const OdeMethod m : {dormand_prince54, dop853, rk4, implicit_midpoint, gauss4, gauss6, radau5}) {
        const auto tab = butcher_tableau(m);
        t.expect(tab.has_value(), "a tableau");
        if (!tab) {
            continue;
        }
        const std::string name = std::format("method {}", static_cast<int>(m));
        rows_sum_to_c(t, *tab, name);
        const double tol = 1e-13;
        const auto b = values(tab->b);
        const double defect = order_defect(*tab, b, tab->order);
        t.expect(defect < tol, std::format("{}: order {} defect {}", name, tab->order, defect));
        t.expect(order_defect(*tab, b, tab->order + 1) > 1e-7, name + ": the order is not higher");
        if (tab->embedded_order > 0) {
            const auto e = values(tab->b_embedded);
            t.expect(order_defect(*tab, e, tab->embedded_order) < tol, name + ": embedded order");
            t.expect(order_defect(*tab, e, tab->embedded_order + 1) > 1e-7, name + ": embedded not higher");
        }
        if (tab->embedded_low_order > 0) {
            const auto e = values(tab->b_embedded_low);
            t.expect(order_defect(*tab, e, tab->embedded_low_order) < tol, name + ": low embedded order");
            t.expect(order_defect(*tab, e, tab->embedded_low_order + 1) > 1e-7, name + ": low not higher");
        }
        for (const double s : {0.1, 0.3, 0.5, 0.77, 0.9, 1.0}) {
            const double d = order_defect(*tab, dense_weights(*tab, s), tab->dense_order, s);
            // The dop853 weights are sums of terms of size 500.
            t.expect(d < (m == dop853 ? 2e-12 : tol),
                     std::format("{}: continuous output at {}: defect {}", name, s, d));
        }
    }
    t.expect(!butcher_tableau(bdf).has_value(), "bdf is not a Runge-Kutta method");
}

// --- Problems with a closed solution -----------------------------------------

auto options(OdeMethod method, double relative = 1e-10, double absolute = 1e-12) -> OdeOptions {
    return {.method = method, .relative = relative, .absolute = absolute, .max_steps = 2'000'000};
}

auto decay(double, State y, Slope d) -> Result<void> {
    d[0] = -y[0];
    return {};
}
auto oscillator(double, State y, Slope d) -> Result<void> {
    d[0] = y[1];
    d[1] = -y[0];
    return {};
}
// q = (x, y), v: x'' = -x / r^3.
auto kepler(double, State y, Slope d) -> Result<void> {
    const double r2 = y[0] * y[0] + y[1] * y[1];
    const double r3 = r2 * std::sqrt(r2);
    d[0] = y[2];
    d[1] = y[3];
    d[2] = -y[0] / r3;
    d[3] = -y[1] / r3;
    return {};
}
// The orbit of eccentricity e and semi-major axis 1 that starts at the pericentre.
auto kepler_exact(double e, double t) -> std::vector<double> {
    double u = t;
    for (int i = 0; i < 100; ++i) {
        u -= (u - e * std::sin(u) - t) / (1.0 - e * std::cos(u));
    }
    const double b = std::sqrt(1.0 - e * e);
    const double rate = 1.0 / (1.0 - e * std::cos(u));
    return {std::cos(u) - e, b * std::sin(u), -std::sin(u) * rate, b * std::cos(u) * rate};
}
auto kepler_start(double e) -> std::vector<double> { return {1.0 - e, 0.0, 0.0, std::sqrt((1.0 + e) / (1.0 - e))}; }

// The restricted three body problem of the Arenstorf orbit (Hairer, Norsett and Wanner, Solving
// Ordinary Differential Equations I, II.0).
auto arenstorf(double, State y, Slope d) -> Result<void> {
    constexpr double mu = 0.012277471;
    constexpr double nu = 1.0 - mu;
    const double d1 = std::pow((y[0] + mu) * (y[0] + mu) + y[1] * y[1], 1.5);
    const double d2 = std::pow((y[0] - nu) * (y[0] - nu) + y[1] * y[1], 1.5);
    d[0] = y[2];
    d[1] = y[3];
    d[2] = y[0] + 2.0 * y[3] - nu * (y[0] + mu) / d1 - mu * (y[0] - nu) / d2;
    d[3] = y[1] - 2.0 * y[2] - nu * y[1] / d1 - mu * y[1] / d2;
    return {};
}

auto gap(std::span<const double> a, std::span<const double> b) -> double {
    double worst = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        worst = std::max(worst, std::abs(a[i] - b[i]));
    }
    return worst;
}

// Solves and compares at the end and, through the continuous output, along the way.
auto solves(TestContext& t, const OdeRhs& f, std::vector<double> y0, double t0, double t1,
            const OdeOptions& o, const std::function<std::vector<double>(double)>& exact, double tolerance,
            std::string_view what) -> void {
    const auto s = solve_ivp(f, t0, y0, t1, o);
    if (!s) {
        t.expect(false, std::format("{}: {}", what, to_string_view(s.error())));
        return;
    }
    double worst = gap(s->final_state(), exact(t1));
    t.expect(s->final_time() == t1 && worst <= tolerance, std::format("{}: end off by {}", what, worst));
    worst = 0.0;
    for (int i = 0; i <= 200; ++i) {
        const double at = i == 200 ? t1 : t0 + (t1 - t0) * i / 200.0;
        const auto y = s->at(at);
        worst = std::max(worst, y ? gap(*y, exact(at)) : kInf);
    }
    t.expect(worst <= tolerance, std::format("{}: between the steps off by {}", what, worst));
}

auto closed_forms(TestContext& t, OdeMethod m, double tolerance) -> void {
    const auto name = [m](std::string_view what) { return std::format("method {}: {}", static_cast<int>(m), what); };
    const OdeOptions o = options(m);
    solves(t, decay, {1.0}, 0.0, 3.0, o, [](double x) { return std::vector{std::exp(-x)}; }, tolerance, name("exp"));
    solves(t, decay, {1.0}, 1.0, -2.0, o, [](double x) { return std::vector{std::exp(1.0 - x)}; }, 50 * tolerance,
           name("exp backwards"));
    solves(t, oscillator, {1.0, 0.0}, 0.0, 10.0, o,
           [](double x) { return std::vector{std::cos(x), -std::sin(x)}; }, 10 * tolerance, name("oscillator"));
    solves(t,
           [](double, State y, Slope d) -> Result<void> {
               d[0] = 2.0 * y[0] * (1.0 - y[0]);
               return {};
           },
           {0.01}, 0.0, 6.0, o, [](double x) { return std::vector{1.0 / (1.0 + 99.0 * std::exp(-2.0 * x))}; },
           10 * tolerance, name("logistic"));
    solves(t,
           [](double, State y, Slope d) -> Result<void> {
               d[0] = 1.0 + y[0] * y[0];  // Riccati, y = tan t
               return {};
           },
           {0.0}, 0.0, 1.3, o, [](double x) { return std::vector{std::tan(x)}; }, 100 * tolerance, name("tan"));
    // A = [[-3, 1], [1, -3]] has eigenvalues -2 and -4 on (1, 1) and (1, -1).
    solves(t,
           [](double, State y, Slope d) -> Result<void> {
               d[0] = -3.0 * y[0] + y[1];
               d[1] = y[0] - 3.0 * y[1];
               return {};
           },
           {1.0, 0.0}, 0.0, 2.0, o,
           [](double x) {
               const double p = 0.5 * std::exp(-2.0 * x);
               const double q = 0.5 * std::exp(-4.0 * x);
               return std::vector{p + q, p - q};
           },
           tolerance, name("linear system"));
    solves(t, kepler, kepler_start(0.5), 0.0, 7.0, o, [](double x) { return kepler_exact(0.5, x); },
           100 * tolerance, name("Kepler"));
}

auto explicit_closed_forms(TestContext& t) -> void {
    closed_forms(t, OdeMethod::dormand_prince54, 3e-9);
    closed_forms(t, OdeMethod::dop853, 3e-9);
}

auto arenstorf_orbit(TestContext& t) -> void {
    const std::vector<double> y0{0.994, 0.0, 0.0, -2.00158510637908252240537862224};
    constexpr double period = 17.0652165601579625588917206249;
    for (const OdeMethod m : {OdeMethod::dormand_prince54, OdeMethod::dop853}) {
        const auto s = solve_ivp(arenstorf, 0.0, y0, period, options(m, 1e-13, 1e-13));
        const double miss = s ? gap(s->final_state(), y0) : kInf;
        t.expect(miss < 2e-7, std::format("the orbit closes: off by {}", miss));
    }
}

auto fixed_step(TestContext& t) -> void {
    // The error of rk4 falls by 16 when the step is halved.
    std::array<double, 2> error{};
    for (std::size_t i = 0; i < 2; ++i) {
        const auto s = solve_ivp(oscillator, 0.0, std::vector{1.0, 0.0}, 5.0,
                                 {.method = OdeMethod::rk4, .initial_step = i == 0 ? 0.05 : 0.025});
        error.at(i) = s ? gap(s->final_state(), std::vector{std::cos(5.0), -std::sin(5.0)}) : kInf;
    }
    const double order = std::log2(error.at(0) / error.at(1));
    t.expect(order > 3.8 && order < 4.3, std::format("rk4 order {}", order));
    const auto one = solve_ivp(decay, 0.0, std::vector{1.0}, 1.0, {.method = OdeMethod::rk4, .initial_step = 1.0});
    t.expect(one && std::abs(one->final_state().at(0) - 0.375) < 1e-15, "one step is the Taylor polynomial");
    t.expect(one && one->statistics().steps == 1, "one step");
    const auto uneven = solve_ivp(decay, 0.0, std::vector{1.0}, 1.0, {.method = OdeMethod::rk4, .initial_step = 0.3});
    t.expect(uneven && uneven->times().size() == 5 && uneven->final_time() == 1.0, "four equal steps");
}

auto refused(TestContext& t, const Result<OdeSolution>& r, MathError error, std::string_view what) -> void {
    t.expect(!r && r.error() == error,
             r ? std::format("{}: accepted", what) : std::format("{}: {}", what, to_string_view(r.error())));
}

auto errors(TestContext& t) -> void {
    const std::vector<double> one{1.0};
    refused(t, solve_ivp(decay, 0.0, {}, 1.0), MathError::domain_error, "no state");
    refused(t, solve_ivp(decay, 0.0, std::vector{kNan}, 1.0), MathError::domain_error, "a NaN state");
    refused(t, solve_ivp(decay, 0.0, one, kInf), MathError::domain_error, "an infinite end");
    refused(t, solve_ivp(decay, 0.0, one, 1.0, {.relative = -1.0}), MathError::domain_error, "a negative tolerance");
    refused(t, solve_ivp(decay, 0.0, one, 1.0, {.absolute = 0.0}), MathError::domain_error, "no absolute tolerance");
    refused(t, solve_ivp(decay, 0.0, one, 1.0, {.absolute_by_component = {1.0, 1.0}}), MathError::domain_error,
            "tolerances of the wrong size");
    refused(t, solve_ivp(decay, 0.0, one, 1.0, {.method = OdeMethod::rk4}), MathError::domain_error,
            "a fixed step method without a step");
    refused(t, solve_ivp(decay, 0.0, one, 1.0, {.method = OdeMethod::verlet, .initial_step = 0.1}),
            MathError::domain_error, "verlet needs a separable system");
    refused(t, solve_ivp(decay, 0.0, one, 1.0, {.mass = {1.0}}), MathError::domain_error, "a mass matrix");
    refused(t, solve_ivp(decay, 0.0, one, 100.0, {.max_steps = 3}), MathError::not_converged, "too few steps");
    refused(t, solve_ivp(decay, 0.0, one, 1.0, {.initial_step = 1e-3, .min_step = 0.5, .max_step = 1e-3}),
            MathError::not_converged, "a minimum step above the maximum");
    const auto blow = [](double, State y, Slope d) -> Result<void> {
        d[0] = y[0] * y[0];
        return {};
    };
    refused(t, solve_ivp(blow, 0.0, one, 2.0), MathError::not_converged, "a solution that blows up");
    const auto nan = [](double x, State, Slope d) -> Result<void> {
        d[0] = x < 0.5 ? 1.0 : kNan;
        return {};
    };
    refused(t, solve_ivp(nan, 0.0, one, 1.0), MathError::undefined_value, "NaN beyond a point");
    const auto fails = [](double x, State, Slope d) -> Result<void> {
        d[0] = 1.0;
        return x > 0.5 ? Result<void>{std::unexpected(MathError::overflow)} : Result<void>{};
    };
    refused(t, solve_ivp(fails, 0.0, one, 1.0), MathError::overflow, "the caller's error");
    const auto s = solve_ivp(decay, 0.0, one, 1.0);
    t.expect(s && !s->at(1.5) && !s->at(-0.1) && !s->at(kNan) && !s->state(10'000), "outside the solution");
    const auto still = solve_ivp(decay, 2.0, one, 2.0);
    t.expect(still && still->times().size() == 1 && still->at(2.0) == one, "an empty interval");
}

auto events(TestContext& t) -> void {
    // A falling ball: height 10, g = 9.81, first impact at sqrt(20 / 9.81), restitution 0.8.
    const auto fall = [](double, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = -9.81;
        return {};
    };
    const auto height = [](double, State y) -> Result<double> { return y[0]; };
    const double first = std::sqrt(20.0 / 9.81);
    const double speed = 9.81 * first;
    for (const OdeMethod m : {OdeMethod::dormand_prince54, OdeMethod::dop853}) {
        OdeOptions o = options(m);
        o.events = {{.g = height, .direction = -1, .reset = [](double, Slope y) -> Result<void> {
                         y[1] = -0.8 * y[1];
                         return {};
                     }}};
        double expected = first;
        std::vector<double> impacts{first};
        double v = speed;
        for (int i = 0; i < 5; ++i) {
            v *= 0.8;
            expected += 2.0 * v / 9.81;
            impacts.push_back(expected);
        }
        const auto s = solve_ivp(fall, 0.0, std::vector{10.0, 0.0}, impacts.back() + 0.01, o);
        t.expect(s && s->events().size() == 6, std::format("six impacts, {}", s ? s->events().size() : 0));
        if (!s || s->events().size() != 6) {
            continue;
        }
        for (std::size_t i = 0; i < 6; ++i) {
            t.expect(std::abs(s->events()[i].t - impacts.at(i)) < 1e-9,
                     std::format("impact {} at {}, expected {}", i, s->events()[i].t, impacts.at(i)));
        }
        const auto at = s->at(s->events()[0].t);
        t.expect(at && std::abs(at->at(1) - 0.8 * speed) < 1e-9, "after the bounce at the time of the event");
        // The ball comes to rest at first + 2 v0 r / (g (1 - r)) = 12.85; it must not fall through.
        refused(t, solve_ivp(fall, 0.0, std::vector{10.0, 0.0}, 20.0, o), MathError::not_converged, "a ball at rest");
    }
    // Zeros of cos on the oscillator: (1, 0) gives x = cos t.
    const auto position = [](double, State y) -> Result<double> { return y[0]; };
    const auto run = [&](int direction, bool terminal) {
        OdeOptions o = options(OdeMethod::dop853);
        o.events = {{.g = position, .direction = direction, .terminal = terminal}};
        return solve_ivp(oscillator, 0.0, std::vector{1.0, 0.0}, 10.0, o);
    };
    const auto all = run(0, false);
    t.expect(all && all->events().size() == 3 && all->final_time() == 10.0, "three zeros of cos below 10");
    if (all && all->events().size() == 3) {
        for (std::size_t i = 0; i < 3; ++i) {
            t.expect(std::abs(all->events()[i].t - (static_cast<double>(i) + 0.5) * pi) < 1e-9, "a zero of cos");
        }
    }
    const auto rising = run(1, false);
    t.expect(rising && rising->events().size() == 1 && std::abs(rising->events()[0].t - 1.5 * pi) < 1e-9, "rising");
    const auto falling = run(-1, false);
    t.expect(falling && falling->events().size() == 2, "falling");
    const auto stop = run(0, true);
    t.expect(stop && stop->stop_reason() == OdeStop::terminal_event && std::abs(stop->final_time() - 0.5 * pi) < 1e-9 &&
                 std::abs(stop->final_state().at(1) + 1.0) < 1e-9 && !stop->at(2.0),
             "a terminal event ends the solution");
    // A zero at the start is not an event.
    OdeOptions o = options(OdeMethod::dop853);
    o.events = {{.g = position}};
    const auto from_zero = solve_ivp(oscillator, 0.0, std::vector{0.0, 1.0}, 4.0, o);
    t.expect(from_zero && from_zero->events().size() == 1 && std::abs(from_zero->events()[0].t - pi) < 1e-9,
             "sin t has one later zero below 4");
    // Two events in one long step, and backwards.
    const auto line = [](double, State, Slope d) -> Result<void> {
        d[0] = 1.0;
        return {};
    };
    o.events = {{.g = [](double, State y) -> Result<double> { return y[0] - 2.0; }},
                {.g = [](double, State y) -> Result<double> { return y[0] - 2.5; }, .direction = -1}};
    const auto forward = solve_ivp(line, 0.0, std::vector{0.0}, 10.0, o);
    t.expect(forward && forward->events().size() == 1 && forward->events()[0].event == 0, "direction follows time");
    const auto backward = solve_ivp(line, 10.0, std::vector{10.0}, 0.0, o);
    t.expect(backward && backward->events().size() == 2 && backward->events()[0].event == 1 &&
                 std::abs(backward->events()[0].t - 2.5) < 1e-9 && std::abs(backward->events()[1].t - 2.0) < 1e-9,
             "backwards, in the order met");
    o.events = {{.g = [](double, State) -> Result<double> { return kNan; }}};
    refused(t, solve_ivp(decay, 0.0, std::vector{1.0}, 1.0, o), MathError::undefined_value, "an event that is NaN");
}

// g(t) only touches zero, at a time that the steps or their samples meet exactly.
auto touching_events(TestContext& t) -> void {
    const OdeRhs clock = [](double, State, Slope d) -> Result<void> {
        d[0] = 1.0;
        return {};
    };
    const auto times = [&](std::function<double(double)> g, int direction, double step) {
        OdeOptions o{.method = OdeMethod::rk4, .initial_step = step};
        o.events = {{.g = [g](double x, State) -> Result<double> { return g(x); }, .direction = direction}};
        const auto s = solve_ivp(clock, 0.0, std::vector{0.0}, 3.0, o);
        std::vector<double> out{s ? 0.0 : -1.0};  // the first entry tells whether it was solved
        if (s) {
            for (const OdeEventRecord& e : s->events()) {
                out.push_back(std::round(e.t * 1e12) / 1e12);
            }
        }
        return out;
    };
    const auto square = [](double y) { return (y - 1.0) * (y - 1.0); };
    const auto minus = [](double y) { return -(y - 1.0) * (y - 1.0); };
    for (const double step : {0.25, 0.5, 1.0, 3.0}) {
        // With a step of 3 no sample meets the zero, and the header says that it is then not seen.
        const std::vector<double> once = step == 3.0 ? std::vector{0.0} : std::vector{0.0, 1.0};
        t.expect(times(square, 0, step) == once, std::format("(t - 1)^2 with step {}", step));
        t.expect(times(square, -1, step) == once, std::format("(t - 1)^2 falling, step {}", step));
        t.expect(times(square, 1, step) == std::vector{0.0}, std::format("(t - 1)^2 does not rise to 0, step {}", step));
        t.expect(times(minus, 1, step) == once, std::format("-(t - 1)^2 rising, step {}", step));
    }
    // A touch, then a crossing; and a simple zero met exactly, then another in the same step.
    t.expect(times([](double y) { return (y - 1.0) * (y - 1.0) * (2.0 - y); }, 0, 0.25) == std::vector{0.0, 1.0, 2.0},
             "a touch and a crossing");
    const auto pair = times([](double y) { return (y - 1.0) * (y - 1.1); }, 0, 1.0);
    t.expect(pair.size() == 3 && pair[1] == 1.0 && std::abs(pair[2] - 1.1) < 1e-12, "two crossings");
}

// --- Stiff problems ----------------------------------------------------------

// y' = -L (y - cos(w s)) with s = t - start, L = 1e10, on an interval of 1e-9, and y' = cos(w s) late.
// The time of the forcing is far shorter than 1 and than t.
auto fast_forcing(TestContext& t) -> void {
    constexpr double rate = 1e10;
    const OdeRhs chase = [](double x, State y, Slope d) -> Result<void> {
        d[0] = -rate * (y[0] - std::cos(rate * x));
        return {};
    };
    const auto s = solve_ivp(chase, 0.0, std::vector{0.0}, 1e-9, options(OdeMethod::rodas4, 1e-6, 1e-9));
    // y = (cos z + sin z - exp(-z)) / 2 with z = L t = 10.
    const double want = 0.5 * (std::cos(10.0) + std::sin(10.0) - std::exp(-10.0));
    t.expect(s && std::abs(s->final_state()[0] - want) < 1e-5 && s->statistics().steps < 2000,
             std::format("fast forcing in {} steps", s ? s->statistics().steps : 0));
    constexpr double start = 1e6;
    const OdeRhs late = [](double x, State, Slope d) -> Result<void> {
        d[0] = std::cos(1e3 * (x - start));
        return {};
    };
    const auto after = solve_ivp(late, start, std::vector{0.0}, start + 0.01, options(OdeMethod::rodas4, 1e-6, 1e-9));
    t.expect(after && std::abs(after->final_state()[0] - 1e-3 * std::sin(1e3 * (start + 0.01 - start))) < 1e-7,
             "a fast forcing at a late time");
}

auto rosenbrock_tableau(TestContext& t) -> void {
    const RosenbrockTableau r = rodas4_tableau();
    const std::size_t s = r.stages;
    const double g = r.gamma;
    const auto alpha = [&](std::size_t i, std::size_t j) { return r.alpha.at(i * s + j); };
    const auto beta = [&](std::size_t i, std::size_t j) {
        return i == j ? 0.0 : r.alpha.at(i * s + j) + r.gammas.at(i * s + j);
    };
    std::vector<double> a(s, 0.0);
    std::vector<double> bp(s, 0.0);
    for (std::size_t i = 0; i < s; ++i) {
        double d = 0.0;
        for (std::size_t j = 0; j < s; ++j) {
            a.at(i) += alpha(i, j);
            bp.at(i) += beta(i, j);
            d += r.gammas.at(i * s + j);
        }
        t.expect(std::abs(a.at(i) - r.c.at(i)) < 1e-12, std::format("rodas: c_{} is the row sum", i));
        t.expect(std::abs(d - r.d.at(i)) < 1e-12, std::format("rodas: d_{} is the row sum", i));
    }
    // The order conditions of Hairer and Wanner, II, Table IV.7.1.
    const auto conditions = [&](const std::vector<double>& b) {
        std::array<double, 8> c{};
        for (std::size_t i = 0; i < s; ++i) {
            c[0] += b.at(i);
            c[1] += b.at(i) * bp.at(i);
            c[2] += b.at(i) * a.at(i) * a.at(i);
            c[4] += b.at(i) * a.at(i) * a.at(i) * a.at(i);
            for (std::size_t j = 0; j < s; ++j) {
                c[3] += b.at(i) * beta(i, j) * bp.at(j);
                c[5] += b.at(i) * a.at(i) * alpha(i, j) * bp.at(j);
                c[6] += b.at(i) * beta(i, j) * a.at(j) * a.at(j);
                for (std::size_t k = 0; k < s; ++k) {
                    c[7] += b.at(i) * beta(i, j) * beta(j, k) * bp.at(k);
                }
            }
        }
        const std::array<double, 8> want{1.0,
                                         0.5 - g,
                                         1.0 / 3.0,
                                         1.0 / 6.0 - g + g * g,
                                         0.25,
                                         0.125 - g / 3.0,
                                         1.0 / 12.0 - g / 3.0,
                                         1.0 / 24.0 - g / 2.0 + 1.5 * g * g - g * g * g};
        std::array<double, 8> miss{};
        std::ranges::transform(c, want, miss.begin(), [](double x, double y) { return std::abs(x - y); });
        return miss;
    };
    for (const double miss : conditions(r.b)) {
        t.expect(miss < 1e-12, std::format("rodas4 order 4: {}", miss));
    }
    const auto low = conditions(r.b_embedded);
    for (std::size_t i = 0; i < 4; ++i) {
        t.expect(low.at(i) < 1e-12, std::format("rodas4 embedded order 3: {}", low.at(i)));
    }
    t.expect(std::ranges::max(low) > 1e-4, "the embedded method is not of order 4");
}

constexpr std::array kStiff{OdeMethod::radau5, OdeMethod::bdf, OdeMethod::rodas4};

auto stiff_closed_forms(TestContext& t) -> void {
    closed_forms(t, OdeMethod::radau5, 3e-8);
    closed_forms(t, OdeMethod::bdf, 3e-7);
    closed_forms(t, OdeMethod::rodas4, 3e-8);
    // y' = -1e6 (y - cos t) - sin t has the solution cos t from y(0) = 1.
    for (const OdeMethod m : kStiff) {
        const auto f = [](double x, State y, Slope d) -> Result<void> {
            d[0] = -1e6 * (y[0] - std::cos(x)) - std::sin(x);
            return {};
        };
        const auto s = solve_ivp(f, 0.0, std::vector{1.0}, 10.0, options(m, 1e-8, 1e-10));
        t.expect(s && std::abs(s->final_state().at(0) - std::cos(10.0)) < 1e-7 && s->statistics().steps < 1000,
                 std::format("Prothero-Robinson, method {}: {} steps", static_cast<int>(m),
                             s ? s->statistics().steps : 0));
    }
}

auto relative_gap(std::span<const double> got, std::span<const double> want) -> double {
    double worst = 0.0;
    for (std::size_t i = 0; i < got.size(); ++i) {
        worst = std::max(worst, std::abs(got[i] - want[i]) / std::abs(want[i]));
    }
    return worst;
}

auto van_der_pol(double, State y, Slope d) -> Result<void> {
    d[0] = y[1];
    d[1] = 1000.0 * (1.0 - y[0] * y[0]) * y[1] - y[0];
    return {};
}
auto robertson(double, State y, Slope d) -> Result<void> {
    d[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
    d[2] = 3e7 * y[1] * y[1];
    d[1] = -d[0] - d[2];
    return {};
}
// HIRES (Hairer and Wanner II, IV.10).
auto hires(double, State y, Slope d) -> Result<void> {
    d[0] = -1.71 * y[0] + 0.43 * y[1] + 8.32 * y[2] + 0.0007;
    d[1] = 1.71 * y[0] - 8.75 * y[1];
    d[2] = -10.03 * y[2] + 0.43 * y[3] + 0.035 * y[4];
    d[3] = 8.32 * y[1] + 1.71 * y[2] - 1.12 * y[3];
    d[4] = -1.745 * y[4] + 0.43 * y[5] + 0.43 * y[6];
    d[5] = -280.0 * y[5] * y[7] + 0.69 * y[3] + 1.71 * y[4] - 0.43 * y[5] + 0.69 * y[6];
    d[6] = 280.0 * y[5] * y[7] - 1.81 * y[6];
    d[7] = -d[6];
    return {};
}
// Reference values: the IVP test set of Mazzia and Magherini (problems rober, vdpol, hires after
// Hairer and Wanner II), each also obtained from SciPy's Radau at a relative tolerance of 1e-12.
const std::vector<double> kRobertson40{0.7158270687194, 9.185534764558e-6, 0.2841637457458};
const std::vector<double> kRobertson1e11{2.083340149701e-8, 8.333360770335e-14, 0.9999999791665};
const std::vector<double> kVanDerPol3000{-1.510606936744, 1.178380000731e-3};
const std::vector<double> kHires{7.371312573325668e-4, 1.442485726316185e-4, 5.888729740967575e-5,
                                 1.175651343283149e-3, 2.386356198831331e-3, 6.238968252742796e-3,
                                 2.849998395185769e-3, 2.850001604814231e-3};

auto stiff_references(TestContext& t) -> void {
    for (const OdeMethod m : kStiff) {
        const auto check = [&](const OdeRhs& f, std::vector<double> y0, double end, const std::vector<double>& want,
                               double relative, double absolute, double allowed, std::string_view what) {
            const auto s = solve_ivp(f, 0.0, y0, end, options(m, relative, absolute));
            const double miss = s ? relative_gap(s->final_state(), want) : kInf;
            t.expect(miss < allowed, std::format("{}, method {}: relative error {} {}", what, static_cast<int>(m),
                                                 miss, s ? "" : to_string_view(s.error())));
        };
        check(robertson, {1.0, 0.0, 0.0}, 40.0, kRobertson40, 1e-9, 1e-14, 1e-6, "Robertson");
        check(robertson, {1.0, 0.0, 0.0}, 1e11, kRobertson1e11, 1e-9, 1e-17, 1e-4, "Robertson to 1e11");
        check(van_der_pol, {2.0, 0.0}, 3000.0, kVanDerPol3000, 1e-9, 1e-11, 1e-4, "Van der Pol");
        check(hires, {1.0, 0, 0, 0, 0, 0, 0, 0.0057}, 321.8122, kHires, 1e-9, 1e-13, 1e-5, "HIRES");
    }
}

auto jacobians(TestContext& t) -> void {
    const auto jacobian = [](double, State y, Slope j) -> Result<void> {
        const std::array<double, 9> values{-0.04, 1e4 * y[2], 1e4 * y[1],
                                           0.04,  -1e4 * y[2] - 6e7 * y[1], -1e4 * y[1],
                                           0.0,   6e7 * y[1], 0.0};
        std::ranges::copy(values, j.begin());
        return {};
    };
    for (const OdeMethod m : kStiff) {
        OdeOptions o = options(m, 1e-8, 1e-14);
        const auto without = solve_ivp(robertson, 0.0, std::vector{1.0, 0.0, 0.0}, 40.0, o);
        o.jacobian = jacobian;
        const auto with = solve_ivp(robertson, 0.0, std::vector{1.0, 0.0, 0.0}, 40.0, o);
        t.expect(with && without && relative_gap(with->final_state(), kRobertson40) < 1e-5,
                 "with the exact Jacobian");
        if (with && without) {
            t.expect(with->statistics().evaluations < without->statistics().evaluations, "fewer evaluations");
            t.expect(with->statistics().jacobians > 0 && with->statistics().factorizations > 0, "counted");
            t.expect(m == OdeMethod::rodas4 || with->statistics().factorizations < with->statistics().steps,
                     "factorizations are reused");
        }
    }
    OdeOptions o = options(OdeMethod::radau5);
    o.jacobian = [](double, State, Slope) -> Result<void> { return std::unexpected(MathError::gpu_error); };
    refused(t, solve_ivp(decay, 0.0, std::vector{1.0}, 1.0, o), MathError::gpu_error, "the Jacobian's error");
}

auto algebraic_systems(TestContext& t) -> void {
    for (const OdeMethod m : kStiff) {
        const auto name = std::format("method {}", static_cast<int>(m));
        // y' = -y, 0 = z - y^2.
        OdeOptions o = options(m, 1e-9, 1e-11);
        o.mass = {1.0, 0.0, 0.0, 0.0};
        const auto f = [](double, State y, Slope d) -> Result<void> {
            d[0] = -y[0];
            d[1] = y[1] - y[0] * y[0];
            return {};
        };
        const auto s = solve_ivp(f, 0.0, std::vector{1.0, 1.0}, 2.0, o);
        t.expect(s && gap(s->final_state(), std::vector{std::exp(-2.0), std::exp(-4.0)}) < 1e-7,
                 name + ": a semi-explicit system");
        refused(t, solve_ivp(f, 0.0, std::vector{1.0, 0.5}, 2.0, o), MathError::domain_error,
                name + ": inconsistent initial values");
        // Robertson with the conservation law in place of the third equation.
        o = options(m, 1e-9, 1e-14);
        o.mass = {1.0, 0, 0, 0, 1.0, 0, 0, 0, 0};
        const auto dae = [](double, State y, Slope d) -> Result<void> {
            d[0] = -0.04 * y[0] + 1e4 * y[1] * y[2];
            d[1] = -d[0] - 3e7 * y[1] * y[1];
            d[2] = y[0] + y[1] + y[2] - 1.0;
            return {};
        };
        const auto r = solve_ivp(dae, 0.0, std::vector{1.0, 0.0, 0.0}, 40.0, o);
        t.expect(r && relative_gap(r->final_state(), kRobertson40) < 1e-5,
                 std::format("{}: Robertson as a DAE {}", name, r ? "" : to_string_view(r.error())));
        // The same with a mass matrix that is not diagonal: (u + z)' = -u, 2 (u + z)' = -2 u + (z - t).
        // The second less twice the first is 0 = z - t, so u' = -u - 1.
        o = options(m, 1e-9, 1e-11);
        o.mass = {1.0, 1.0, 2.0, 2.0};
        const auto skew = [](double x, State y, Slope d) -> Result<void> {
            d[0] = -y[0];
            d[1] = -2.0 * y[0] + (y[1] - x);
            return {};
        };
        const auto k = solve_ivp(skew, 0.0, std::vector{1.0, 0.0}, 1.5, o);
        t.expect(k && gap(k->final_state(), std::vector{2.0 * std::exp(-1.5) - 1.0, 1.5}) < 1e-7,
                 std::format("{}: a full mass matrix {}", name, k ? "" : to_string_view(k.error())));
        // x' = y, 0 = x - sin t is of index 2.
        o.mass = {1.0, 0.0, 0.0, 0.0};
        const auto high = [](double x, State y, Slope d) -> Result<void> {
            d[0] = y[1];
            d[1] = y[0] - std::sin(x);
            return {};
        };
        refused(t, solve_ivp(high, 0.0, std::vector{0.0, 1.0}, 1.0, o), MathError::not_implemented,
                name + ": index 2");
        // A nonsingular mass matrix: 2 y' = -y.
        o.mass = {2.0};
        const auto half = solve_ivp(decay, 0.0, std::vector{1.0}, 2.0, o);
        t.expect(half && std::abs(half->final_state().at(0) - std::exp(-1.0)) < 1e-7, name + ": 2 y' = -y");
    }
}

auto stiff_events(TestContext& t) -> void {
    const auto position = [](double, State y) -> Result<double> { return y[0]; };
    for (const OdeMethod m : kStiff) {
        OdeOptions o = options(m);
        o.events = {{.g = position}};
        const auto s = solve_ivp(oscillator, 0.0, std::vector{1.0, 0.0}, 10.0, o);
        t.expect(s && s->events().size() == 3, "three zeros");
        if (s && s->events().size() == 3) {
            for (std::size_t i = 0; i < 3; ++i) {
                t.expect(std::abs(s->events()[i].t - (static_cast<double>(i) + 0.5) * pi) < 1e-6,
                         std::format("method {}: zero {} at {}", static_cast<int>(m), i, s->events()[i].t));
            }
        }
    }
}

// --- The automatic choice, Adams and the geometric methods -------------------

auto automatic(TestContext& t) -> void {
    closed_forms(t, OdeMethod::automatic, 3e-9);
    const auto easy = solve_ivp(oscillator, 0.0, std::vector{1.0, 0.0}, 20.0, options(OdeMethod::automatic, 1e-6, 1e-9));
    t.expect(easy && easy->statistics().method_switches == 0 && easy->statistics().jacobians == 0,
             "the oscillator is not stiff");
    const auto s = solve_ivp(van_der_pol, 0.0, std::vector{2.0, 0.0}, 3000.0, options(OdeMethod::automatic, 1e-8, 1e-10));
    t.expect(s && relative_gap(s->final_state(), kVanDerPol3000) < 1e-3, "Van der Pol");
    // Stiff stretches and fast transitions: it must change back and forth, and stay cheap.
    t.expect(s && s->statistics().method_switches >= 2 && s->statistics().steps < 20'000,
             std::format("{} switches, {} steps", s ? s->statistics().method_switches : 0,
                         s ? s->statistics().steps : 0));
    const auto r = solve_ivp(robertson, 0.0, std::vector{1.0, 0.0, 0.0}, 40.0, options(OdeMethod::automatic, 1e-8, 1e-13));
    t.expect(r && relative_gap(r->final_state(), kRobertson40) < 1e-5 && r->statistics().method_switches >= 1,
             "Robertson");
}

auto adams_method(TestContext& t) -> void {
    closed_forms(t, OdeMethod::adams, 1e-7);
    const auto s = solve_ivp(oscillator, 0.0, std::vector{1.0, 0.0}, 20.0, options(OdeMethod::adams, 1e-10, 1e-12));
    // A high order is reached: an order 2 method would need some 100 000 steps.
    t.expect(s && s->statistics().steps < 1500, std::format("{} steps", s ? s->statistics().steps : 0));
    t.expect(s && s->statistics().evaluations < 3 * (s->statistics().steps + s->statistics().rejected) + 10,
             "two evaluations a step");
}

// The observed order of a fixed step method on the Kepler problem.
auto observed_order(const std::function<Result<OdeSolution>(double)>& run, std::span<const double> exact, double h)
    -> double {
    const auto coarse = run(h);
    const auto fine = run(h / 2.0);
    return coarse && fine ? std::log2(gap(coarse->final_state(), exact) / gap(fine->final_state(), exact)) : kNan;
}

const SeparableSystem kKeplerSplit{
    .velocity = [](double, State p, Slope d) -> Result<void> {
        std::ranges::copy(p, d.begin());
        return {};
    },
    .force = [](double, State q, Slope d) -> Result<void> {
        const double r3 = std::pow(q[0] * q[0] + q[1] * q[1], 1.5);
        d[0] = -q[0] / r3;
        d[1] = -q[1] / r3;
        return {};
    }};

auto kepler_split(OdeMethod m, double e, double end, double h) -> Result<OdeSolution> {
    const auto y = kepler_start(e);
    const std::span<const double> all{y};
    return solve_separable(kKeplerSplit, 0.0, all.first(2), all.subspan(2), end,
                           {.method = m, .initial_step = h, .max_steps = 1'000'000});
}

auto energy(std::span<const double> y) -> double {
    return 0.5 * (y[2] * y[2] + y[3] * y[3]) - 1.0 / std::hypot(y[0], y[1]);
}
auto momentum(std::span<const double> y) -> double { return y[0] * y[3] - y[1] * y[2]; }

auto geometric(TestContext& t) -> void {
    using enum OdeMethod;
    const auto exact = kepler_exact(0.3, 5.0);
    struct Case {
        OdeMethod method;
        double order;
        double h;
    };
    for (const Case c : {Case{verlet, 2, 0.02}, Case{yoshida4, 4, 0.05}, Case{yoshida6, 6, 0.1},
                         Case{yoshida8, 8, 0.2}}) {
        const double order =
            observed_order([&](double h) { return kepler_split(c.method, 0.3, 5.0, h); }, exact, c.h);
        t.expect(std::abs(order - c.order) < 0.6,
                 std::format("method {}: observed order {}", static_cast<int>(c.method), order));
        // Over 100 revolutions the energy does not drift, and the momentum, a quadratic
        // invariant that splitting keeps, stays at rounding.
        const auto s = kepler_split(c.method, 0.3, 200.0 * pi, 0.05);
        if (!s) {
            t.expect(false, "a long run");
            continue;
        }
        double early = 0.0;
        double late = 0.0;
        double spin = 0.0;
        const auto y0 = kepler_start(0.3);
        for (std::size_t i = 0; i < s->times().size(); ++i) {
            t.with(s->state(i), "state gives a value", [&](const auto& y) {
                const double miss = std::abs(energy(y) - energy(y0));
                (i < s->times().size() / 10 ? early : late) = std::max(i < s->times().size() / 10 ? early : late, miss);
                spin = std::max(spin, std::abs(momentum(y) - momentum(y0)));
            });
        }
        t.expect(late < 1.5 * early + 1e-11, std::format("no drift: {} then {}", early, late));
        t.expect(spin < 1e-10, std::format("angular momentum off by {}", spin));
    }
    for (const Case c : {Case{implicit_midpoint, 2, 0.02}, Case{gauss4, 4, 0.05}, Case{gauss6, 6, 0.2}}) {
        const auto run = [&](double h) {
            return solve_ivp(kepler, 0.0, kepler_start(0.3), 5.0, {.method = c.method, .initial_step = h});
        };
        const double order = observed_order(run, exact, c.h);
        t.expect(std::abs(order - c.order) < 0.6,
                 std::format("method {}: observed order {}", static_cast<int>(c.method), order));
        // Every quadratic invariant is kept: the momentum of Kepler, the radius of the oscillator.
        const auto s = solve_ivp(oscillator, 0.0, std::vector{1.0, 0.0}, 500.0, {.method = c.method, .initial_step = 0.5});
        const auto k = solve_ivp(kepler, 0.0, kepler_start(0.3), 100.0, {.method = c.method, .initial_step = 0.1});
        t.expect(s && std::abs(std::hypot(s->final_state()[0], s->final_state()[1]) - 1.0) < 1e-12,
                 "the radius of the oscillator");
        t.expect(k && std::abs(momentum(k->final_state()) - momentum(kepler_start(0.3))) < 1e-12,
                 "the angular momentum");
        const auto mid = s ? s->at(250.25) : Result<std::vector<double>>{std::vector<double>{}};
        t.expect(s && mid && std::abs(mid->at(0) - std::cos(250.25)) < 30.0, "continuous output exists");
    }
    // One midpoint step of y' = -y is (1 - h/2) / (1 + h/2).
    const auto one = solve_ivp(decay, 0.0, std::vector{1.0}, 1.0, {.method = implicit_midpoint, .initial_step = 1.0});
    t.expect(one && std::abs(one->final_state()[0] - 1.0 / 3.0) < 1e-15, "a midpoint step");
    refused(t, solve_separable(kKeplerSplit, 0.0, std::vector{1.0, 0.0}, std::vector{0.0, 1.0}, 1.0, {.initial_step = 0.1}),
            MathError::domain_error, "a method that is not symplectic splitting");
    refused(t, kepler_split(verlet, 0.3, 1.0, 0.0), MathError::domain_error, "no step");
}

// --- Boundary value problems and sensitivities -------------------------------

auto boundary_values(TestContext& t) -> void {
    // y'' = -y, y(0) = 0, y(pi/2) = 2: y = 2 sin x.
    const BoundaryResidual ends = [](State a, State b, Slope r) -> Result<void> {
        r[0] = a[0];
        r[1] = b[0] - 2.0;
        return {};
    };
    // Bratu: y'' + exp(y) = 0, y(0) = y(1) = 0. The lower solution is
    // y = -2 log(cosh((x - 1/2) u / 2) / cosh(u / 4)) with u = sqrt(2) cosh(u / 4).
    const OdeRhs bratu = [](double, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = -std::exp(y[0]);
        return {};
    };
    const BoundaryResidual zero = [](State a, State b, Slope r) -> Result<void> {
        r[0] = a[0];
        r[1] = b[0];
        return {};
    };
    double u = 1.0;
    for (int i = 0; i < 100; ++i) {
        u = std::sqrt(2.0) * std::cosh(u / 4.0);
    }
    const auto exact = [u](double x) { return -2.0 * std::log(std::cosh((x - 0.5) * u / 2.0) / std::cosh(u / 4.0)); };
    // eps y'' = y, y(0) = 1, y(1) = 0: a boundary layer of width sqrt(eps).
    const OdeRhs layer = [](double, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = y[0] / 1e-4;
        return {};
    };
    const BoundaryResidual step_down = [](State a, State b, Slope r) -> Result<void> {
        r[0] = a[0] - 1.0;
        r[1] = b[0];
        return {};
    };
    const BvpGuess flat = [](double) { return std::vector{0.0, 0.0}; };
    const BvpOptions fine{.tolerance = 1e-8};

    const auto sine = solve_bvp_collocation(oscillator, ends, 0.0, pi / 2.0, flat, fine);
    const auto lower = solve_bvp_collocation(bratu, zero, 0.0, 1.0, flat, fine);
    const auto thin = solve_bvp_collocation(layer, step_down, 0.0, 1.0, flat, {.tolerance = 1e-6});
    t.expect(sine.has_value() && lower.has_value() && thin.has_value(), "collocation solves");
    for (int i = 0; i <= 50; ++i) {
        const double x = i / 50.0;
        if (sine) {
            t.expect_that(sine->at(x), [&](const auto& value) { return std::abs(value[0] - 2.0 * std::sin(x)) < 1e-7; }, "2 sin x");
        }
        if (lower) {
            t.expect_that(lower->at(x), [&](const auto& value) { return std::abs(value[0] - exact(x)) < 1e-7; }, std::format("Bratu at {}", x));
        }
        if (thin) {
            const double want = std::sinh((1.0 - x) * 100.0) / std::sinh(100.0);
            t.expect_that(thin->at(x), [&](const auto& value) { return std::abs(value[0] - want) < 1e-5; }, std::format("the layer at {}", x));
        }
    }
    if (thin) {
        const auto mesh = thin->mesh();
        const std::size_t last = mesh.size() - 1;
        const std::size_t before = last - 1;
        t.expect(mesh[1] - mesh[0] < 0.25 * (mesh[last] - mesh[before]), "the mesh is finer in the layer");
    }
    t.expect(sine && sine->residual() <= 1e-8 && !sine->at(2.0), "the residual, and outside");

    const auto shot = solve_bvp_shooting(oscillator, ends, 0.0, pi / 2.0, std::vector{0.0, 0.0}, fine);
    t.expect_that(shot, [&](const auto& got) { return got.state(0).transform([&](const auto& value) { return std::abs(value[1] - 2.0) < 1e-7; }).value_or(false); }, "shooting finds y'(0) = 2");
    const auto shot2 = solve_bvp_shooting(bratu, zero, 0.0, 1.0, std::vector{0.0, 0.0}, fine);
    t.expect_that(shot2, [&](const auto& got) { return got.at(0.5).transform([&](const auto& value) { return std::abs(value[0] - exact(0.5)) < 1e-7; }).value_or(false); }, "shooting Bratu");

    // Bratu with lambda = 4 has no solution.
    const OdeRhs none = [](double, State y, Slope d) -> Result<void> {
        d[0] = y[1];
        d[1] = -4.0 * std::exp(y[0]);
        return {};
    };
    const auto no = solve_bvp_collocation(none, zero, 0.0, 1.0, flat);
    t.expect(!no && no == std::unexpected(MathError::not_converged), "no solution is not_converged");
    t.expect(!solve_bvp_shooting(none, zero, 0.0, 1.0, std::vector{0.0, 0.0}), "and so by shooting");
    t.expect(!solve_bvp_collocation(oscillator, ends, 1.0, 0.0, flat), "a must be below b");
}

// y'' + w^2 y = 1 with y(0) = y(1) = 0 has no solution for w = pi: multiply by sin(pi x) and integrate.
// Otherwise y = (1 - cos(w (x - 1/2)) / cos(w / 2)) / w^2.
auto resonance(TestContext& t) -> void {
    const auto solve = [](double square, double tolerance, double load) {
        const OdeRhs f = [=](double, State y, Slope d) -> Result<void> {
            d[0] = y[1];
            d[1] = load - square * y[0];
            return {};
        };
        const BoundaryResidual zero = [](State a, State b, Slope r) -> Result<void> {
            r[0] = a[0];
            r[1] = b[0];
            return {};
        };
        return solve_bvp_collocation(f, zero, 0.0, 1.0, [](double) { return std::vector{0.0, 0.0}; },
                                     {.tolerance = tolerance});
    };
    for (const double tolerance : {1e-3, 1e-6, 1e-8, 1e-10}) {
        const auto s = solve(pi * pi, tolerance, 1.0);
        t.expect(s == std::unexpected(MathError::not_converged), std::format("no solution at tolerance {}", tolerance));
    }
    for (const double square : {pi * pi - 0.1, pi * pi + 1e-3, 80.0, -400.0}) {
        const auto s = solve(square, 1e-8, 1.0);
        const std::complex<double> w = std::sqrt(std::complex<double>{square});
        const double want = ((1.0 - 1.0 / std::cos(0.5 * w)) / square).real();
        t.with(s.and_then([](const auto& y) { return y.at(0.5); }), std::format("w^2 = {}: solved", square), [&](const auto& y) {
            t.expect(std::abs(y.front() - want) < 1e-4 * (1.0 + std::abs(want)), std::format("w^2 = {}: {} instead of {}", square, y.front(), want));
        });
    }
}

// f varies on a scale of 1e-9 or 1e-12 in p, far below any fixed increment.
auto steep_sensitivities(TestContext& t) -> void {
    const auto at_one = [&](const ParametricRhs& f, double p) {
        const auto s = solve_sensitivities(f, 0.0, std::vector{0.0}, std::vector{p}, 1.0);
        return s.and_then([](const auto& y) { return y.sensitivity(1.0); }).transform([](const auto& v) { return v.front(); }).value_or(kNan);
    };
    const auto near = [&](double got, double want, std::string_view what) {
        t.expect(std::abs(got / want - 1.0) < 1e-6, std::format("{}: {} instead of {}", what, got, want));
    };
    const ParametricRhs steep = [](double, State, State p, Slope d) -> Result<void> {
        d[0] = std::exp(-1e9 * p[0]);
        return {};
    };
    for (const double p : {1e-10, 1e-9, 1e-8, -1e-9}) {
        near(at_one(steep, p), -1e9 * std::exp(-1e9 * p), std::format("exp(-1e9 p) at {}", p));
    }
    const ParametricRhs shifted = [](double, State, State p, Slope d) -> Result<void> {
        d[0] = std::exp(-1e7 * (p[0] - 1.0));
        return {};
    };
    near(at_one(shifted, 1.0), -1e7, "exp(-1e7 (p - 1)) at 1");
    const ParametricRhs saturating = [](double, State, State p, Slope d) -> Result<void> {
        d[0] = p[0] / (std::abs(p[0]) + 1e-12);
        return {};
    };
    near(at_one(saturating, 1e-12), 1e-12 / (4e-24), "p / (p + K)");
    // A small parameter beside a large term: its digits need a large increment.
    const ParametricRhs additive = [](double, State, State p, Slope d) -> Result<void> {
        d[0] = 1.0 + p[0];
        return {};
    };
    near(at_one(additive, 1e-13), 1.0, "1 + p");
}

auto sensitivities(TestContext& t) -> void {
    // y' = -p0 y + p1, y(0) = 2: y = p1/p0 + (2 - p1/p0) exp(-p0 t).
    const ParametricRhs f = [](double, State y, State p, Slope d) -> Result<void> {
        d[0] = -p[0] * y[0] + p[1];
        return {};
    };
    const std::vector<double> p{0.7, 1.4};
    for (const OdeMethod m : {OdeMethod::dop853, OdeMethod::radau5, OdeMethod::bdf}) {
        const auto s = solve_sensitivities(f, 0.0, std::vector{2.0}, p, 3.0, options(m, 1e-9, 1e-11));
        t.expect(s.has_value(), "solves");
        if (!s) {
            continue;
        }
        const double x = 3.0;
        const double decayed = std::exp(-0.7 * x);
        const double by_rate = -1.4 / (0.7 * 0.7) * (1.0 - decayed) - x * (2.0 - 2.0) * decayed;
        const double by_source = (1.0 - decayed) / 0.7;
        t.with(s->sensitivity(x), "sensitivity gives a value", [&](const auto& j) {
            t.expect_that(s->state(x), [&](const auto& value) { return std::abs(value[0] - 2.0) < 1e-7; }, "y stays at 2");
            t.expect(j.size() == 2 && std::abs(j[0] - by_rate) < 1e-6 && std::abs(j[1] - by_source) < 1e-6,
                     std::format("dy/dp = {}, {}", j[0], j[1]));
        });
    }
    t.expect(!solve_sensitivities(f, 0.0, std::vector{2.0}, {}, 1.0), "no parameters");
}

// Cases found by the fuzz tests.
auto regressions(TestContext& t) -> void {
    // Newton corrections that are rounding noise were taken for divergence: radau5 refused a
    // constant solution, and bdf crawled.
    struct Case {
        double a, b, c, d, t;
    };
    for (const Case k : {Case{0.0, 0.0, 1.9, 0.8, 1.0},
                         Case{0.0, -1.7182569316988935e-06, 2.9028055892875587e-09, 3.0, 0.3400676333996904}}) {
        for (const OdeMethod m : kStiff) {
            OdeOptions o = options(m, 1e-8, 1e-10);
            o.mass = {1.0, 0.0, 0.0, 0.0};
            const auto s = solve_ivp(
                [k](double, State y, Slope d) -> Result<void> {
                    d[0] = k.a * y[0] + k.b * y[1];
                    d[1] = k.c * y[0] + k.d * y[1];
                    return {};
                },
                0.0, std::vector{1.0, -k.c / k.d}, k.t, o);
            t.expect(s && std::abs(s->final_state()[0] - 1.0) < 1e-7 && s->statistics().steps < 200,
                     std::format("method {}: an almost constant solution", static_cast<int>(m)));
        }
    }
    // An interval shorter than the square root of the smallest double.
    const auto tiny = solve_ivp(decay, 5e-186, std::vector{1.0}, 0.0);
    t.expect(tiny && tiny->final_time() == 0.0 && tiny->final_state()[0] == 1.0, "a tiny interval");
}

// y' = 1 and g = (y - 0.503)^2 - 1e-6 cross at 0.502 and 0.504 (closed form), far closer than the
// samples of a step that covers the whole interval.
auto close_crossings(TestContext& t) -> void {
    const OdeRhs rhs = [](double, std::span<const double>, std::span<double> out) -> Result<void> {
        std::ranges::fill(out, 1.0);
        return {};
    };
    OdeOptions o;
    o.events = {{.g = [](double, std::span<const double> y) -> Result<double> {
        return (y[0] - 0.503) * (y[0] - 0.503) - 1e-6;
    }}};
    const std::vector<double> start{0.0};
    const auto s = solve_ivp(rhs, 0.0, start, 1.0, o);
    t.expect(s && s->events().size() == 2, "two events");
    if (s && s->events().size() == 2) {
        t.expect(std::abs(s->events()[0].t - 0.502) < 1e-10, "first");
        t.expect(std::abs(s->events()[1].t - 0.504) < 1e-10, "second");
    }
    // One look in each step, without the search for a turn, does not see the pair.
    auto coarse = o;
    coarse.events.front().samples = 1;
    coarse.events.front().dips = false;
    const auto unseen = solve_ivp(rhs, 0.0, start, 1.0, coarse);
    t.expect(unseen && unseen->events().empty(), "coarse looks");
    o.events.front().direction = 1;
    const auto up = solve_ivp(rhs, 0.0, start, 1.0, o);
    t.expect(up && up->events().size() == 1 && std::abs(up->events()[0].t - 0.504) < 1e-10,
             "upward only");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.odesolve")
        .test("rooted trees", tree_counts)
        .test("rational tableaux, exactly", rational_tableaux)
        .test("tableaux", tableaux)
        .test("explicit methods, closed forms", explicit_closed_forms)
        .test("the Arenstorf orbit", arenstorf_orbit)
        .test("fixed step", fixed_step)
        .test("errors", errors)
        .test("events", events)
        .test("two crossings between samples", close_crossings)
        .test("touching events", touching_events)
        .test("the Rosenbrock tableau", rosenbrock_tableau)
        .test("stiff methods, closed forms", stiff_closed_forms)
        .test("stiff reference values", stiff_references)
        .test("Jacobians", jacobians)
        .test("differential-algebraic systems", algebraic_systems)
        .test("events with stiff methods", stiff_events)
        .test("the automatic choice", automatic)
        .test("Adams-Bashforth-Moulton", adams_method)
        .test("geometric methods", geometric)
        .test("boundary value problems", boundary_values)
        .test("sensitivities", sensitivities)
        .test("steep sensitivities", steep_sensitivities)
        .test("resonance", resonance)
        .test("fast forcing", fast_forcing)
        .test("regressions", regressions)
        .run();
}
