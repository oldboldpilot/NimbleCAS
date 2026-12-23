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
    return BigRational::make(whole(e.numerator), whole(e.denominator)).value();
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
        failures += sum.subtract(expected.value()).is_zero() ? 0 : 1;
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
    const auto dp = butcher_tableau(OdeMethod::dormand_prince54).value();
    const auto one = BigRational::from_int(1);
    t.expect(exact_failures(dp, dp.b, 5, one) == 0, "dp54 has order 5 exactly");
    t.expect(exact_failures(dp, dp.b, 6, one) > 0, "and not 6");
    t.expect(exact_failures(dp, dp.b_embedded, 4, one) == 0, "its embedded method order 4");
    t.expect(exact_failures(dp, dp.b_embedded, 5, one) > 0, "and not 5");
    for (int tenth : {1, 3, 5, 7, 10}) {
        const auto s = BigRational::make(BigInt::from_i64(tenth), BigInt::from_i64(10)).value();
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
            expected = expected.divide(BigRational::from_int(static_cast<std::int64_t>(list.at(k).density))).value();
            t.expect(sum.subtract(expected).is_zero(), "dp54 continuous output has order 4 exactly");
        }
    }
    const auto rk = butcher_tableau(OdeMethod::rk4).value();
    t.expect(exact_failures(rk, rk.b, 4, one) == 0, "rk4 has order 4 exactly");
    t.expect(exact_failures(rk, rk.b, 5, one) > 0, "and not 5");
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
    t.expect(still && still->times().size() == 1 && still->at(2.0).value() == one, "an empty interval");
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
        .run();
}
