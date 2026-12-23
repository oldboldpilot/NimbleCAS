// Fuzz tests for nimblecas.portfolio.
// @author Olumuyiwa Oluwasanmi
//
// Weights against the first order conditions of the minimum they claim: the gradient of the
// variance lies in the span of the constraints.

import std;
import nimblecas.core;
import nimblecas.analytics;
import nimblecas.portfolio;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::portfolio;

namespace {

using Ints = std::vector<std::int64_t>;
using Doubles = std::vector<double>;
using Grid = std::vector<std::vector<double>>;

[[nodiscard]] auto pick(const Ints& v, std::size_t i) -> double {
    return v.empty() ? 0.0 : static_cast<double>(v.at(i % v.size()));
}

// B B' + I, positive definite.
[[nodiscard]] auto covariance(const Ints& v, std::size_t n) -> Grid {
    Grid b(n, Doubles(n));
    std::size_t k = 0;
    for (auto& row : b) {
        for (double& x : row) {
            x = pick(v, k++);
        }
    }
    Grid c(n, Doubles(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            c.at(i).at(j) = i == j ? 1.0 : 0.0;
            for (std::size_t t = 0; t < n; ++t) {
                c.at(i).at(j) += b.at(i).at(t) * b.at(j).at(t);
            }
        }
    }
    return c;
}

[[nodiscard]] auto means(const Ints& v, std::size_t n) -> Doubles {
    Doubles m;
    for (std::size_t i = 0; i < n; ++i) {
        m.push_back(pick(v, 3 * i + 1) / 16.0);
    }
    return m;
}

[[nodiscard]] auto dot(const Doubles& a, const Doubles& b) -> double {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        s += a.at(i) * b.at(i);
    }
    return s;
}

[[nodiscard]] auto times(const Grid& c, const Doubles& w) -> Doubles {
    Doubles out;
    for (const Doubles& row : c) {
        out.push_back(dot(row, w));
    }
    return out;
}

// Whether g is a combination of the two vectors a and b, by least squares.
[[nodiscard]] auto spanned(const Doubles& g, const Doubles& a, const Doubles& b) -> bool {
    Doubles u = a;
    Doubles v = b;
    const auto reduce = [](Doubles& x, const Doubles& unit) {
        const double p = dot(x, unit);
        for (std::size_t i = 0; i < x.size(); ++i) {
            x.at(i) -= p * unit.at(i);
        }
    };
    const auto unit = [](Doubles& x) {
        const double size = std::sqrt(dot(x, x));
        if (size < 1e-9) {
            std::ranges::fill(x, 0.0);
            return;
        }
        for (double& y : x) {
            y /= size;
        }
    };
    unit(u);
    reduce(v, u);
    unit(v);
    Doubles rest = g;
    reduce(rest, u);
    reduce(rest, v);
    return std::sqrt(dot(rest, rest)) <= 1e-7 * (1.0 + std::sqrt(dot(g, g)));
}

auto weights(const Ints& v, std::int64_t dim, std::int64_t rf) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(dim);
    const Grid c = covariance(v, n);
    const Doubles mu = means(v, n);
    const Doubles ones(n, 1.0);
    const Doubles none(n, 0.0);
    const auto low = min_variance_weights(c);
    if (!low || std::abs(dot(*low, ones) - 1.0) > 1e-9 ||
        !spanned(times(c, *low), ones, none)) {
        return "minimum variance";
    }
    const double free = static_cast<double>(rf) / 16.0;
    Doubles excess = mu;
    for (double& x : excess) {
        x -= free;
    }
    const auto best = tangency_weights(c, mu, free);
    const double margin = dot(mu, *low) - free;
    if (!best) {
        return margin < 1e-9 ? fuzz::pass() : fuzz::Verdict{"no tangency where there is one"};
    }
    if (margin < -1e-9) {
        return "a tangency portfolio above the minimum variance return";
    }
    return std::abs(dot(*best, ones) - 1.0) <= 1e-7 && spanned(times(c, *best), excess, none)
               ? fuzz::pass()
               : fuzz::Verdict{"tangency"};
}

auto frontier(const Ints& v, std::int64_t dim, std::int64_t target, std::int64_t points)
    -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(dim);
    const Grid c = covariance(v, n);
    const Doubles mu = means(v, n);
    const Doubles ones(n, 1.0);
    const bool flat = std::ranges::all_of(mu, [&](double m) { return m == mu.front(); });
    const double aim = static_cast<double>(target) / 16.0;
    const auto p = efficient_portfolio(c, mu, aim);
    if (flat) {
        return p ? fuzz::Verdict{"a frontier with equal means"} : fuzz::pass();
    }
    if (!p || std::abs(dot(p->weights, ones) - 1.0) > 1e-7 ||
        std::abs(dot(p->weights, mu) - aim) > 1e-7 || p->ret != aim ||
        !spanned(times(c, p->weights), ones, mu)) {
        return "efficient_portfolio";
    }
    const double variance = dot(p->weights, times(c, p->weights));
    if (std::abs(p->risk * p->risk - variance) > 1e-7 * (1.0 + variance)) {
        return "risk";
    }
    const auto f = efficient_frontier(c, mu, static_cast<int>(points));
    const auto low = min_variance_weights(c);
    if (!f || !low || f->size() != static_cast<std::size_t>(points)) {
        return "efficient_frontier";
    }
    if (std::abs(f->front().ret - dot(*low, mu)) > 1e-7) {
        return "does not start at the minimum variance";
    }
    double last = 0.0;
    double ret = f->front().ret;
    for (const FrontierPoint& point : *f) {
        if (point.risk < last - 1e-7 || point.ret < ret - 1e-12 ||
            !spanned(times(c, point.weights), ones, mu)) {
            return "a point off the frontier";
        }
        last = point.risk;
        ret = point.ret;
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const auto reals = fuzz::one_of(std::vector<double>{0.0, 1.0, 1.0, 2.0, -1.0, 0.1, 4.0,
                                                        1e-20, 1e20, 1e300, inf, nan});
    const auto row = fuzz::vectors_of(reals, 0, 3);
    const auto grids = fuzz::vectors_of(row, 0, 3);
    const auto good = fuzz::mapped(fuzz::vectors_of(fuzz::integers(-3, 3), 1, 9),
                                   [](const Ints& v) { return covariance(v, 1 + v.size() % 3); });
    const auto lists = fuzz::vectors_of(reals, 0, 4);
    const auto returns = fuzz::vectors_of(
        fuzz::one_of(std::vector<double>{-0.5, -0.05, -0.01, 0.0, 0.01, 0.02, 0.1, -2.0, nan}),
        0, 8);
    const auto points = fuzz::one_of(std::vector<std::int64_t>{-1, 0, 1, 2, 5, 10'000, 10'001,
                                                               2'000'000'000});
    const auto point = [](const FrontierPoint& p) {
        std::vector<double> out = p.weights;
        out.push_back(p.risk);
        out.push_back(p.ret);
        return out;
    };

    return fuzz::Suite("fuzz: nimblecas.portfolio", 500)
        .function("analyze",
                  [](const Doubles& a, const Doubles& b, double rf, double confidence) {
                      return analyze(a, b, rf, confidence).transform([](const RiskReport& r) {
                          return std::vector<double>{
                              r.sharpe,         r.sortino,         r.treynor,
                              r.jensen_alpha,   r.beta,            r.max_drawdown,
                              r.var_historical, r.cvar_historical, r.var_parametric,
                              r.cvar_parametric};
                      });
                  },
                  returns, returns, fuzz::one_of(std::vector<double>{0.0, 0.001, nan, inf}),
                  fuzz::one_of(std::vector<double>{0.5, 0.95, 0.0, 1.0, nan}))
        .function("lu_solve_ridge",
                  [](const Grid& m, const Doubles& b, double ridge) {
                      return lu_solve_ridge(m, b, ridge);
                  },
                  grids, lists, reals)
        .function("min_variance_weights",
                  [](const Grid& m, double ridge) { return min_variance_weights(m, ridge); },
                  good, reals)
        .function("tangency_weights",
                  [](const Grid& m, const Doubles& mu, double rf, double ridge) {
                      return tangency_weights(m, mu, rf, ridge);
                  },
                  good, lists, reals, reals)
        .function("efficient_portfolio",
                  [point](const Grid& m, const Doubles& mu, double aim, double ridge) {
                      return efficient_portfolio(m, mu, aim, ridge).transform(point);
                  },
                  good, lists, reals, reals)
        .function("efficient_frontier",
                  [point](const Grid& m, const Doubles& mu, std::int64_t k, double ridge) {
                      return efficient_frontier(m, mu, static_cast<int>(k), ridge)
                          .transform([&](const std::vector<FrontierPoint>& f) {
                              return f.empty() ? std::vector<double>{} : point(f.back());
                          });
                  },
                  good,
                  fuzz::vectors_of(fuzz::one_of(std::vector<double>{0.0, 1.0, 2.0, -1.0, 0.1,
                                                                    1e300, nan}),
                                   1, 3),
                  points, fuzz::one_of(std::vector<double>{0.0, 0.0, 1.0, -1.0, nan}))
        .law("weights", weights, fuzz::vectors_of(fuzz::integers(-4, 4), 1, 25),
             fuzz::integers(1, 5), fuzz::integers(-20, 20))
        .law("frontier", frontier, fuzz::vectors_of(fuzz::integers(-4, 4), 1, 25),
             fuzz::integers(2, 5), fuzz::integers(-16, 16), fuzz::integers(2, 8))
        .run();
}
