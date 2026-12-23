// Fuzz tests for nimblecas.analytics.
// @author Olumuyiwa Oluwasanmi
//
// Statistics of small integers are compared with the textbook formulas in integer arithmetic,
// and portfolios with the conditions that make them optimal.

import std;
import nimblecas.core;
import nimblecas.analytics;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::analytics;

namespace {

using Integers = std::vector<std::int64_t>;
using Series = std::vector<double>;
using Table = std::vector<std::vector<double>>;

[[nodiscard]] auto real(const Integers& v) -> Series {
    Series out;
    for (const std::int64_t x : v) {
        out.push_back(static_cast<double>(x));
    }
    return out;
}

[[nodiscard]] auto near(double a, double b, double tol = 1e-9) -> bool {
    return std::fabs(a - b) <= tol * (1.0 + std::fabs(b));
}

auto statistics(const Integers& a, const Integers& b) -> fuzz::Verdict {
    const std::size_t n = std::min(a.size(), b.size());
    const Integers x(a.begin(), std::next(a.begin(), static_cast<std::ptrdiff_t>(n)));
    const Integers y(b.begin(), std::next(b.begin(), static_cast<std::ptrdiff_t>(n)));
    if (n < 2) {
        return !variance(real(x)) && !covariance(real(x), real(y)) && !correlation(real(x), real(y))
                   ? fuzz::pass()
                   : fuzz::Verdict{"a spread from fewer than two observations"};
    }
    std::int64_t sx = 0;
    std::int64_t sy = 0;
    std::int64_t sxx = 0;
    std::int64_t syy = 0;
    std::int64_t sxy = 0;
    for (std::size_t i = 0; i < n; ++i) {
        sx += x.at(i);
        sy += y.at(i);
        sxx += x.at(i) * x.at(i);
        syy += y.at(i) * y.at(i);
        sxy += x.at(i) * y.at(i);
    }
    const auto count = static_cast<std::int64_t>(n);
    const auto pairs = static_cast<double>(count * (count - 1));
    const double var_x = static_cast<double>(count * sxx - sx * sx) / pairs;
    const double var_y = static_cast<double>(count * syy - sy * sy) / pairs;
    const double cov = static_cast<double>(count * sxy - sx * sy) / pairs;
    const auto m = mean(real(x));
    const auto v = variance(real(x));
    const auto p = variance(real(x), false);
    const auto s = stddev(real(x));
    const auto c = covariance(real(x), real(y));
    if (!m || !v || !p || !s || !c) {
        return "refused";
    }
    if (!near(*m, static_cast<double>(sx) / static_cast<double>(count)) || !near(*v, var_x) ||
        !near(*p, var_x * static_cast<double>(count - 1) / static_cast<double>(count)) ||
        !near(*s, std::sqrt(var_x)) || !near(*c, cov)) {
        return "moments";
    }
    const auto matrix = covariance_matrix(Table{real(x), real(y)});
    if (!matrix || !near(matrix->at(0).at(0), var_x) || !near(matrix->at(1).at(1), var_y) ||
        !near(matrix->at(1).at(0), cov) || !near(matrix->at(0).at(1), cov)) {
        return "covariance matrix";
    }
    const auto r = correlation(real(x), real(y));
    const auto slope = beta(real(x), real(y));
    if (var_x == 0.0 || var_y == 0.0) {
        if (r) {
            return "a correlation with a constant";
        }
    } else if (!r || !near(*r, cov / std::sqrt(var_x * var_y)) || std::fabs(*r) > 1.0) {
        return "correlation";
    }
    if (var_y == 0.0 ? slope.has_value() : !slope || !near(*slope, cov / var_y)) {
        return "beta";
    }
    const auto jensen = alpha(real(x), real(y), 0.5);
    if (slope && (!jensen || !near(*jensen, *m - (0.5 + *slope * (static_cast<double>(sy) /
                                                                     static_cast<double>(count) -
                                                                 0.5))))) {
        return "alpha";
    }
    const auto treynor = treynor_ratio(real(x), real(y), 0.5);
    if (slope && *slope != 0.0 && (!treynor || !near(*treynor, (*m - 0.5) / *slope))) {
        return "Treynor";
    }
    return fuzz::pass();
}

auto ratios(const Integers& a, std::int64_t hurdle) -> fuzz::Verdict {
    const Series x = real(a);
    const auto h = static_cast<double>(hurdle);
    const auto sharpe = sharpe_ratio(x, h, Annualisation{4.0});
    const bool flat = std::ranges::adjacent_find(a, std::ranges::not_equal_to{}) == a.end();
    if (a.size() < 2 || flat) {
        return !sharpe ? fuzz::pass() : fuzz::Verdict{"a Sharpe ratio without a spread"};
    }
    const auto m = mean(x);
    const auto s = stddev(x);
    if (!sharpe || !m || !s || !near(*sharpe, (*m - h) / *s * 2.0)) {
        return "Sharpe";
    }
    double below = 0.0;
    for (const double v : x) {
        below += v < h ? (v - h) * (v - h) : 0.0;
    }
    const auto sortino = sortino_ratio(x, h);
    if (below == 0.0 ? sortino.has_value()
                     : !sortino ||
                           !near(*sortino,
                                 (*m - h) / std::sqrt(below / static_cast<double>(x.size())))) {
        return "Sortino";
    }
    // Against a benchmark that trails by the hurdle every period there is no tracking error.
    Series shifted = x;
    for (double& v : shifted) {
        v = v / 100.0 - h / 7.0;
    }
    Series base = x;
    for (double& v : base) {
        v = v / 100.0;
    }
    return !information_ratio(base, shifted) ? fuzz::pass()
                                             : fuzz::Verdict{"a ratio of rounding errors"};
}

auto prices(const Integers& a) -> fuzz::Verdict {
    Series p;
    for (const std::int64_t v : a) {
        p.push_back(static_cast<double>(v));
    }
    const auto simple = simple_returns(p);
    const auto logs = log_returns(p);
    const auto drawdown = max_drawdown(p);
    if (p.size() < 2) {
        return !simple && !logs ? fuzz::pass() : fuzz::Verdict{"a return from one price"};
    }
    if (!simple || !logs || !drawdown) {
        return "refused positive prices";
    }
    double grown = p.front();
    double sum = 0.0;
    for (std::size_t i = 0; i < simple->size(); ++i) {
        grown *= 1.0 + simple->at(i);
        sum += logs->at(i);
    }
    if (!near(grown, p.back()) || !near(sum, std::log(p.back() / p.front()))) {
        return "returns do not rebuild the prices";
    }
    double worst = 0.0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        for (std::size_t j = i; j < p.size(); ++j) {
            worst = std::max(worst, (p.at(i) - p.at(j)) / p.at(i));
        }
    }
    return near(*drawdown, worst) ? fuzz::pass() : fuzz::Verdict{"drawdown"};
}

// The confidence 1 - percent/100: the tail holds ceil(percent n / 100) returns.
auto tail(const Integers& a, std::int64_t percent) -> fuzz::Verdict {
    const Series x = real(a);
    const double conf = static_cast<double>(100 - percent) / 100.0;
    Integers sorted = a;
    std::ranges::sort(sorted);
    const std::size_t count = std::max<std::size_t>(
        1, (static_cast<std::size_t>(percent) * sorted.size() + 99) / 100);
    double sum = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        sum += static_cast<double>(sorted.at(i));
    }
    const auto var = value_at_risk_historical(x, conf);
    const auto cvar = conditional_var_historical(x, conf);
    return var && cvar && *var == -static_cast<double>(sorted.at(count - 1)) &&
                   near(*cvar, -sum / static_cast<double>(count)) && *cvar >= *var - 1e-12
               ? fuzz::pass()
               : fuzz::Verdict{"historical tail"};
}

auto gaussian(std::int64_t mu, std::int64_t sigma, std::int64_t permille) -> fuzz::Verdict {
    const double conf = static_cast<double>(permille) / 1000.0;
    const auto m = static_cast<double>(mu);
    const auto s = static_cast<double>(sigma);
    const auto var = value_at_risk_gaussian(m, s, conf);
    const auto es = conditional_var_gaussian(m, s, conf);
    const auto z = value_at_risk_gaussian(0.0, 1.0, conf);
    if (!var || !es || !z) {
        return "refused";
    }
    // P(loss > z) = 1 - conf, and the expected shortfall by Simpson's rule over the tail.
    if (!near(0.5 * std::erfc(*z / std::sqrt(2.0)), 1.0 - conf, 1e-12)) {
        return "quantile";
    }
    constexpr int kSteps = 4000;
    const double width = 16.0 / kSteps;
    double integral = 0.0;
    for (int i = 0; i <= kSteps; ++i) {
        const double t = *z + width * i;
        const double weight = i == 0 || i == kSteps ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
        integral += weight * t * std::exp(-0.5 * t * t) / std::sqrt(2.0 * std::numbers::pi);
    }
    const double shortfall = integral * width / 3.0 / (1.0 - conf);
    return near(*var, -m + s * *z) && near(*es, -m + s * shortfall, 1e-7)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("shortfall {} want {}", *es, -m + s * shortfall)};
}

// A A^T + I for a 3 x 3 integer A is symmetric positive definite.
[[nodiscard]] auto covariance_of(const Integers& a) -> Table {
    Table c(3, Series(3, 0.0));
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            double sum = i == j ? 1.0 : 0.0;
            for (std::size_t k = 0; k < 3; ++k) {
                sum += static_cast<double>(a.at(3 * i + k) * a.at(3 * j + k));
            }
            c.at(i).at(j) = sum;
        }
    }
    return c;
}

[[nodiscard]] auto times(const Table& m, const Series& v) -> Series {
    Series out;
    for (const Series& row : m) {
        double sum = 0.0;
        for (std::size_t j = 0; j < row.size(); ++j) {
            sum += row.at(j) * v.at(j);
        }
        out.push_back(sum);
    }
    return out;
}

[[nodiscard]] auto total(const Series& v) -> double {
    double sum = 0.0;
    for (const double x : v) {
        sum += x;
    }
    return sum;
}

auto portfolios(const Integers& a, const Integers& returns, std::int64_t rate) -> fuzz::Verdict {
    const Table cov = covariance_of(a);
    const Series mu = real(returns);
    const auto free = static_cast<double>(rate);
    const auto low = min_variance_weights(cov);
    if (!low || !near(total(*low), 1.0, 1e-7)) {
        return "minimum variance weights";
    }
    const Series gradient = times(cov, *low);
    if (!near(gradient.at(0), gradient.at(1), 1e-6) || !near(gradient.at(0), gradient.at(2), 1e-6)) {
        return "not a stationary point of the variance";
    }
    const auto least = portfolio_variance(*low, cov);
    const auto base = portfolio_return(*low, mu);
    if (!least || !base || !near(*least, gradient.at(0), 1e-6)) {
        return "minimum variance";
    }
    // Sigma w is a positive multiple of mu - rf, which exists only below the lowest-risk return.
    const auto tangent = tangency_weights(cov, mu, free);
    if (tangent) {
        const Series g = times(cov, *tangent);
        const Series excess{mu.at(0) - free, mu.at(1) - free, mu.at(2) - free};
        double scale = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            if (std::fabs(excess.at(i)) > std::fabs(scale)) {
                scale = excess.at(i);
            }
        }
        const std::size_t at = static_cast<std::size_t>(std::distance(
            excess.begin(), std::ranges::find(excess, scale)));
        const double factor = g.at(at) / scale;
        if (!(factor > 0.0) || !near(total(*tangent), 1.0, 1e-7)) {
            return "tangency weights";
        }
        for (std::size_t i = 0; i < 3; ++i) {
            if (!near(g.at(i), factor * excess.at(i), 1e-6)) {
                return "tangency direction";
            }
        }
    } else if (*base > free + 1e-6) {
        return "refused a tangency portfolio that exists";
    }
    const bool level = returns.at(0) == returns.at(1) && returns.at(1) == returns.at(2);
    const auto point = efficient_portfolio(cov, mu, free);
    const auto frontier = efficient_frontier(cov, mu, 4);
    if (level) {
        return !point && !frontier ? fuzz::pass() : fuzz::Verdict{"a frontier of equal means"};
    }
    if (!point || !frontier || frontier->size() != 4) {
        return "refused a frontier";
    }
    const auto reached = portfolio_return(point->weights, mu);
    if (!reached || !near(*reached, free, 1e-6) || !near(total(point->weights), 1.0, 1e-6) ||
        point->risk * point->risk < *least * (1.0 - 1e-9)) {
        return "efficient portfolio";
    }
    // Sigma w lies in the span of mu and 1: its determinant with them vanishes.
    const Series g = times(cov, point->weights);
    const double det = g.at(0) * (mu.at(1) - mu.at(2)) - g.at(1) * (mu.at(0) - mu.at(2)) +
                       g.at(2) * (mu.at(0) - mu.at(1));
    double size = 1.0;
    for (const double v : g) {
        size = std::max(size, std::fabs(v));
    }
    return std::fabs(det) <= 1e-6 * size * 20.0 ? fuzz::pass()
                                                : fuzz::Verdict{"not on the frontier"};
}

// A value that is not finite is refused wherever it appears.
auto refused(const Series& bad, std::int64_t at) -> fuzz::Verdict {
    Series x{1.0, 2.0, 4.0};
    const Series good = x;
    x.at(static_cast<std::size_t>(at)) = bad.at(0);
    if (std::isfinite(bad.at(0))) {
        return fuzz::skip();
    }
    const Table cov{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    const bool all =
        !simple_returns(x) && !log_returns(x) && !mean(x) && !variance(x) && !stddev(x) &&
        !covariance(x, good) && !correlation(good, x) && !covariance_matrix(Table{x, good}) &&
        !sharpe_ratio(x, 0.0) && !sortino_ratio(x, 0.0) && !treynor_ratio(x, good, 0.0) &&
        !information_ratio(x, good) && !beta(good, x) && !alpha(x, good, 0.0) &&
        !max_drawdown(x) && !value_at_risk_historical(x, 0.9) &&
        !conditional_var_historical(x, 0.9) && !value_at_risk_gaussian(bad.at(0), 1.0, 0.9) &&
        !conditional_var_gaussian(0.0, bad.at(0), 0.9) && !portfolio_return(x, good) &&
        !portfolio_variance(x, cov) && !tangency_weights(cov, x, 0.0) &&
        !efficient_portfolio(cov, x, 1.0) && !efficient_frontier(cov, x, 3) &&
        !sharpe_ratio(good, bad.at(0)) && !efficient_portfolio(cov, good, bad.at(0));
    return all ? fuzz::pass() : fuzz::Verdict{"accepted a value that is not finite"};
}

}  // namespace

auto main() -> int {
    const auto values = fuzz::vectors_of(fuzz::integers(-9, 9), 0, 8);
    const auto levels = fuzz::vectors_of(fuzz::integers(1, 9), 0, 8);
    const auto some = fuzz::vectors_of(fuzz::integers(-9, 9), 1, 25);
    const auto nine = fuzz::vectors_of(fuzz::integers(-3, 3), 9, 9);
    const auto three = fuzz::vectors_of(fuzz::integers(-5, 5), 3, 3);
    const auto reals = fuzz::vectors_of(fuzz::any_real(), 0, 5);
    const auto small = fuzz::mapped(fuzz::vectors_of(fuzz::integers(-3, 3), 2, 2), real);
    const auto covariances = fuzz::mapped(
        fuzz::vectors_of(fuzz::integers(-3, 3), 3, 3), [](const Integers& v) {
            const auto a = static_cast<double>(v.at(0) * v.at(0) + 1);
            const auto b = static_cast<double>(v.at(1));
            const auto d = static_cast<double>(v.at(2) * v.at(2) + 1);
            return Table{{a, b}, {b, d}};
        });
    const auto tables = fuzz::vectors_of(reals, 0, 3);
    const auto x = fuzz::any_real();
    const auto points = fuzz::one_of(std::vector<std::int64_t>{
        -1, 0, 1, 2, 5, kMaxFrontierPoints + 1, std::numeric_limits<std::int32_t>::max()});
    const auto simply = [](auto f) {
        return [f](const Series& a, const Series& b) { return f(a, b); };
    };
    const auto pack = [](const FrontierPoint& p) {
        return std::tuple{p.weights, p.risk, p.ret};
    };

    return fuzz::Suite("fuzz: nimblecas.analytics", 300)
        .function("simple_returns", [](const Series& a) { return simple_returns(a); }, reals)
        .function("log_returns", [](const Series& a) { return log_returns(a); }, reals)
        .function("mean", [](const Series& a) { return mean(a); }, reals)
        .function("variance", [](const Series& a, bool s) { return variance(a, s); }, reals,
                  fuzz::Arbitrary<bool>::make())
        .function("stddev", [](const Series& a) { return stddev(a); }, reals)
        .function("covariance",
                  simply([](const Series& a, const Series& b) { return covariance(a, b); }), reals,
                  reals)
        .function("correlation",
                  simply([](const Series& a, const Series& b) { return correlation(a, b); }),
                  reals, reals)
        .function("covariance_matrix", [](const Table& t) { return covariance_matrix(t); },
                  tables)
        .function("sharpe_ratio",
                  [](const Series& a, double r, double p) {
                      return sharpe_ratio(a, r, Annualisation{p});
                  },
                  reals, x, x)
        .function("sortino_ratio",
                  [](const Series& a, double r, double p) {
                      return sortino_ratio(a, r, Annualisation{p});
                  },
                  reals, x, x)
        .function("treynor_ratio",
                  [](const Series& a, const Series& b, double r) {
                      return treynor_ratio(a, b, r);
                  },
                  reals, reals, x)
        .function("information_ratio",
                  simply([](const Series& a, const Series& b) { return information_ratio(a, b); }),
                  reals, reals)
        .function("beta", simply([](const Series& a, const Series& b) { return beta(a, b); }),
                  reals, reals)
        .function("alpha",
                  [](const Series& a, const Series& b, double r) { return alpha(a, b, r); }, reals,
                  reals, x)
        .function("max_drawdown", [](const Series& a) { return max_drawdown(a); }, reals)
        .function("value_at_risk_historical",
                  [](const Series& a, double c) { return value_at_risk_historical(a, c); }, reals,
                  x)
        .function("conditional_var_historical",
                  [](const Series& a, double c) { return conditional_var_historical(a, c); },
                  reals, x)
        .function("value_at_risk_gaussian",
                  [](double m, double s, double c) { return value_at_risk_gaussian(m, s, c); }, x,
                  x, x)
        .function("conditional_var_gaussian",
                  [](double m, double s, double c) { return conditional_var_gaussian(m, s, c); },
                  x, x, x)
        .function("portfolio_return",
                  simply([](const Series& a, const Series& b) { return portfolio_return(a, b); }),
                  reals, reals)
        .function("portfolio_variance",
                  [](const Series& w, const Table& c) { return portfolio_variance(w, c); }, small,
                  covariances)
        .function("min_variance_weights",
                  [](const Table& c) { return min_variance_weights(c); },
                  covariances)
        .function("tangency_weights",
                  [](const Table& c, const Series& m, double r) {
                      return tangency_weights(c, m, r);
                  },
                  covariances, small, x)
        .function("efficient_portfolio",
                  [pack](const Table& c, const Series& m, double r) {
                      return efficient_portfolio(c, m, r).transform(pack);
                  },
                  covariances, small, x)
        .function("efficient_frontier",
                  [pack](const Table& c, const Series& m, std::int64_t n) {
                      return efficient_frontier(c, m, static_cast<int>(n))
                          .transform([pack](const std::vector<FrontierPoint>& f) {
                              std::vector<std::tuple<Series, double, double>> out;
                              for (const FrontierPoint& p : f) {
                                  out.push_back(pack(p));
                              }
                              return out;
                          });
                  },
                  covariances, small, points)
        .law("statistics", statistics, values, values)
        .law("ratios", ratios, values, fuzz::integers(-5, 5))
        .law("prices", prices, levels)
        .law("tail", tail, some, fuzz::integers(1, 99))
        // Twenty returns, where percent n / 100 is often a whole number.
        .law("tail_whole", tail, fuzz::vectors_of(fuzz::integers(-9, 9), 20, 20),
             fuzz::one_of(std::vector<std::int64_t>{5, 10, 15, 20, 35, 70}))
        .law("gaussian", gaussian, fuzz::integers(-9, 9), fuzz::integers(0, 9),
             fuzz::integers(1, 999))
        .law("portfolios", portfolios, nine, three, fuzz::integers(-9, 9))
        .law("refused", refused, fuzz::vectors_of(x, 1, 1), fuzz::integers(0, 2))
        .run();
}
