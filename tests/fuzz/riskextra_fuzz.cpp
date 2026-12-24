// Fuzz tests for nimblecas.riskextra (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Linear programs against all vertices in integer arithmetic, portfolios against the condition that
// no exchange of weights helps, CVaR against its definition, and annuities against 512 bits.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.riskextra;
import nimblecas.widefloat;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::riskextra;
using fuzz::Verdict;

namespace {

using Doubles = std::vector<double>;
using Matrix = std::vector<Doubles>;
constexpr double kEps = std::numeric_limits<double>::epsilon();

[[nodiscard]] auto near(double a, double b, double tol) -> bool { return std::abs(a - b) <= tol; }
[[nodiscard]] auto broken(std::string_view what, double got, double want) -> Verdict {
    return std::format("{}: {:.17g} instead of {:.17g}", what, got, want);
}
[[nodiscard]] auto relative(double got, const WideReal& want) -> double {
    return want.is_zero() ? std::abs(got) : std::abs(((WideReal{got} - want) / want).to_double());
}
[[nodiscard]] auto joined(const auto& f, const auto&... results) {
    return zip_results(results...).transform(unpacked(f));
}
[[nodiscard]] auto dot(const Doubles& a, const Doubles& b) -> double { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); }
[[nodiscard]] auto times(const Matrix& m, const Doubles& v) -> Doubles {
    Doubles out;
    std::ranges::transform(m, std::back_inserter(out), [&](const Doubles& row) { return dot(row, v); });
    return out;
}

// Numbers from a drawn seed.
class Draw {
public:
    explicit Draw(std::int64_t seed) : engine_(static_cast<std::uint64_t>(seed)) {}
    [[nodiscard]] auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(engine_() >> 11U) * 0x1p-53; }
    [[nodiscard]] auto below(std::int64_t n) -> std::int64_t { return static_cast<std::int64_t>(engine_() % static_cast<std::uint64_t>(n)); }
    [[nodiscard]] auto numbers(std::size_t n, double lo, double hi) -> Doubles {
        Doubles out(n);
        std::ranges::generate(out, [&] { return between(lo, hi); });
        return out;
    }

private:
    std::mt19937_64 engine_;
};

// A positive definite matrix of a size near `scale`.
[[nodiscard]] auto covariance(Draw& u, std::size_t n, double scale) -> Matrix {
    Matrix factor;
    for (std::size_t i = 0; i < n; ++i) {
        factor.push_back(u.numbers(n, -1.0, 1.0));
    }
    Matrix out(n, Doubles(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            out.at(i).at(j) = scale * (dot(factor.at(std::min(i, j)), factor.at(std::max(i, j))) + (i == j ? 0.1 : 0.0));
        }
    }
    return out;
}

// --- Moments -----------------------------------------------------------------

auto correlation_law(std::int64_t seed, std::int64_t size, double scale) -> Verdict {
    Draw u(seed);
    const auto n = static_cast<std::size_t>(size);
    const Matrix cov = covariance(u, n, scale);
    Doubles deviations;
    for (std::size_t i = 0; i < n; ++i) {
        deviations.push_back(std::sqrt(cov.at(i).at(i)));
    }
    return cov2corr(cov)
        .and_then([&](const Matrix& r) {
            return corr2cov(r, deviations).transform([&](const Matrix& back) -> Verdict {
                for (std::size_t i = 0; i < n; ++i) {
                    for (std::size_t j = 0; j < n; ++j) {
                        if (std::abs(r.at(i).at(j)) > 1.0 + 4 * kEps || (i == j && !near(r.at(i).at(i), 1.0, 4 * kEps)) ||
                            !near(back.at(i).at(j), cov.at(i).at(j), 1e-15 * deviations.at(i) * deviations.at(j))) {
                            return std::format("entry {}, {}", i, j);
                        }
                    }
                }
                return fuzz::pass();
            });
        })
        .value_or("refused");
}
auto partial_law(const Doubles& r, double order, double threshold) -> Verdict {
    WideReal sum;
    WideReal squares;
    for (const double x : r) {
        const WideReal below = WideReal{threshold} - WideReal{x};
        if (x < threshold) {
            sum += order == 0.0 ? WideReal{1.0} : wide_exp(WideReal{order} * wide_log(below));
            squares += below * below;
        }
    }
    const WideReal n{static_cast<double>(r.size())};
    return joined([&](double moment, double deviation) -> Verdict {
        // The differences are rounded once, which counts `order` times.
        if (relative(moment, sum / n) > kEps * (20.0 + 2.0 * order)) {
            return broken("moment", moment, (sum / n).to_double());
        }
        const WideReal root = wide_sqrt(squares / n);
        return relative(deviation, root) <= 20 * kEps ? fuzz::pass() : broken("deviation", deviation, root.to_double());
    }, lower_partial_moment(r, order, threshold), downside_deviation(r, threshold)).value_or("refused");
}
// The weighted moments by their definition in 512 bits.
auto weighted_law(std::int64_t seed, std::int64_t size, double lambda) -> Verdict {
    Draw u(seed);
    const auto n = static_cast<std::size_t>(size);
    const Matrix series{u.numbers(n, -1.0, 1.0), u.numbers(n, -5.0, 9.0)};
    WideReal w1;
    WideReal w2;
    WideReal mx;
    WideReal my;
    const auto weight = [&](std::size_t t) { return t + 1 == n ? WideReal{1.0} : wide_exp(WideReal{static_cast<double>(n - 1 - t)} * wide_log(WideReal{lambda})); };
    for (std::size_t t = 0; t < n; ++t) {
        w1 += weight(t);
        w2 += weight(t) * weight(t);
        mx += weight(t) * WideReal{series.at(0).at(t)};
        my += weight(t) * WideReal{series.at(1).at(t)};
    }
    WideReal cross;
    WideReal size_of;  // the same sum without cancellation, for the error allowed
    for (std::size_t t = 0; t < n; ++t) {
        const WideReal term = weight(t) * (WideReal{series.at(0).at(t)} - mx / w1) * (WideReal{series.at(1).at(t)} - my / w1);
        cross += term;
        size_of += term.abs();
    }
    const WideReal divisor = w1 - w2 / w1;
    const double want = (cross / divisor).to_double();
    return joined([&](double mean, double cov, double swapped, const Matrix& all) -> Verdict {
        if (!near(mean, (mx / w1).to_double(), 1e-14)) {
            return broken("mean", mean, (mx / w1).to_double());
        }
        if (!near(cov, want, 1e-13 * (size_of / divisor).to_double())) {
            return broken("covariance", cov, want);
        }
        return swapped == all.at(1).at(0) && cov == all.at(0).at(1) && near(swapped, cov, 1e-13 * (size_of / divisor).to_double())
                   ? fuzz::pass() : Verdict{"the matrix differs from the pairs"};
    }, ew_mean(series.at(0), lambda), ew_cov(series.at(0), series.at(1), lambda), ew_cov(series.at(0), series.at(1), lambda),
       ew_covariance_matrix(series, lambda)).value_or("refused");
}
// With the draws for the unit matrix known, every other covariance is a triangular factor of it.
auto simulation_law(std::int64_t seed, std::int64_t size, double scale) -> Verdict {
    Draw u(seed);
    const auto d = static_cast<std::size_t>(size);
    const Matrix cov = covariance(u, d, scale);
    const Doubles mean = u.numbers(d, -1.0, 1.0);
    Matrix unit(d, Doubles(d, 0.0));
    Matrix low(d, Doubles(d, 0.0));
    for (std::size_t i = 0; i < d; ++i) {
        unit.at(i).at(i) = 1.0;
        for (std::size_t j = 0; j <= i; ++j) {
            const double rest = cov.at(i).at(j) - dot(low.at(i), low.at(j));
            low.at(i).at(j) = i == j ? std::sqrt(rest) : rest / low.at(j).at(j);
        }
    }
    Matrix flat = cov;  // of rank 1, and one that is not symmetric
    Matrix skew = cov;
    for (std::size_t i = 0; i < d; ++i) {
        for (std::size_t j = 0; j < d; ++j) {
            flat.at(i).at(j) = std::sqrt(cov.at(i).at(i) * cov.at(j).at(j));
        }
    }
    skew.front().back() += scale;
    return joined([&](const Matrix& x, const Matrix& z) -> Verdict {
        double sum = 0.0;
        for (std::size_t s = 0; s < x.size(); ++s) {
            const Doubles want = times(low, z.at(s));
            for (std::size_t i = 0; i < d; ++i) {
                sum += z.at(s).at(i) * z.at(s).at(i);
                if (!near(x.at(s).at(i), mean.at(i) + want.at(i), 1e-12 * (1.0 + std::sqrt(scale)))) {
                    return broken("sample", x.at(s).at(i), mean.at(i) + want.at(i));
                }
            }
        }
        // The squares of k normal numbers have mean k and variance 2k.
        const auto k = static_cast<double>(d * z.size());
        return near(sum, k, 6.5 * std::sqrt(2.0 * k)) &&
                       (d == 1 || (simulate_correlated_returns(mean, flat, 5, 1) == std::unexpected(MathError::domain_error) &&
                                   simulate_correlated_returns(mean, skew, 5, 1) == std::unexpected(MathError::domain_error)))
                   ? fuzz::pass() : broken("sum of squares", sum, k);
    }, simulate_correlated_returns(mean, cov, 200, static_cast<std::uint64_t>(seed)),
       simulate_correlated_returns(Doubles(d, 0.0), unit, 200, static_cast<std::uint64_t>(seed))).value_or("refused");
}

// --- Linear programs ---------------------------------------------------------

using Row = std::vector<std::int64_t>;
struct Program {
    std::size_t n{};
    std::vector<Row> le;  // a.x <= b, with b as the last entry
    std::vector<Row> eq;
    Row cost;
};
[[nodiscard]] auto program(std::int64_t seed, std::int64_t unknowns, std::int64_t constraints) -> Program {
    Draw u(seed);
    Program p{.n = static_cast<std::size_t>(unknowns), .le = {}, .eq = {}, .cost = {}};
    const auto row = [&](std::int64_t low, std::int64_t high) {
        Row r;
        for (std::size_t j = 0; j <= p.n; ++j) {
            r.push_back(low + u.below(high - low + 1));
        }
        return r;
    };
    for (std::int64_t i = 0; i < constraints; ++i) {
        const bool equality = u.below(4) == 0;
        (equality ? p.eq : p.le).push_back(row(-4, 6));
    }
    p.cost = row(-5, 5);
    p.cost.pop_back();
    return p;
}
[[nodiscard]] auto determinant(const std::vector<Row>& m) -> std::int64_t {
    const auto at = [&m](std::size_t i, std::size_t j) { return m.at(i).at(j); };
    switch (m.size()) {
        case 1: return at(0, 0);
        case 2: return at(0, 0) * at(1, 1) - at(0, 1) * at(1, 0);
        default:
            return at(0, 0) * (at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1)) - at(0, 1) * (at(1, 0) * at(2, 2) - at(1, 2) * at(2, 0)) +
                   at(0, 2) * (at(1, 0) * at(2, 1) - at(1, 1) * at(2, 0));
    }
}
// A fraction with a positive denominator.
struct Fraction {
    std::int64_t top;
    std::int64_t bottom;
    [[nodiscard]] auto value() const -> double { return static_cast<double>(top) / static_cast<double>(bottom); }
};
// The least cost over the vertices of the region, or nothing when it is empty. Every vertex is the
// solution of n of the constraints as equations, by Cramer's rule.
[[nodiscard]] auto least_vertex(const Program& p, const std::vector<Row>& le) -> std::optional<Fraction> {
    std::vector<Row> all = le;
    for (std::size_t j = 0; j < p.n; ++j) {  // -x_j <= 0
        Row r(p.n + 1, 0);
        r.at(j) = -1;
        all.push_back(std::move(r));
    }
    const std::size_t inequalities = all.size();
    all.append_range(p.eq);
    std::optional<Fraction> best;
    std::vector<bool> chosen(all.size(), false);
    std::fill(std::prev(chosen.end(), static_cast<std::ptrdiff_t>(p.n)), chosen.end(), true);
    do {
        std::vector<Row> rows;
        for (std::size_t i = 0; i < all.size(); ++i) {
            if (chosen.at(i)) {
                rows.push_back(all.at(i));
            }
        }
        const auto with_column = [&](std::size_t j) {
            std::vector<Row> m = rows;
            for (Row& r : m) {
                if (j < p.n) {
                    r.at(j) = r.back();
                }
                r.pop_back();
            }
            return determinant(m);
        };
        const std::int64_t whole = with_column(p.n);
        if (whole == 0) {
            continue;
        }
        const std::int64_t sign = whole > 0 ? 1 : -1;
        Row x;
        for (std::size_t j = 0; j < p.n; ++j) {
            x.push_back(sign * with_column(j));
        }
        const auto excess = [&](const Row& r) {
            return std::inner_product(x.begin(), x.end(), r.begin(), std::int64_t{0}) - r.back() * std::abs(whole);
        };
        bool inside = true;
        for (std::size_t i = 0; i < all.size(); ++i) {
            const std::int64_t e = excess(all.at(i));
            inside = inside && (i < inequalities ? e <= 0 : e == 0);
        }
        const Fraction cost{std::inner_product(x.begin(), x.end(), p.cost.begin(), std::int64_t{0}), std::abs(whole)};
        if (inside && (!best || cost.top * best->bottom < best->top * cost.bottom)) {
            best = cost;
        }
    } while (std::next_permutation(chosen.begin(), chosen.end()));
    return best;
}
// The same program with rows, columns, right-hand sides and costs multiplied by powers of 2 has the
// same status, and the same least cost but for the factors.
auto program_law(std::int64_t seed, std::int64_t unknowns, std::int64_t constraints, std::int64_t spread) -> Verdict {
    const Program p = program(seed, unknowns, constraints);
    std::vector<Row> boxed = p.le;
    boxed.push_back(Row(p.n + 1, 1));
    boxed.back().back() = 1'000'000;  // far outside every vertex
    const std::optional<Fraction> want = least_vertex(p, p.le);
    const std::optional<Fraction> limited = least_vertex(p, boxed);
    const bool unbounded = want && limited->top * want->bottom < want->top * limited->bottom;

    Draw u(seed + 1);
    const auto power = [&] { return std::ldexp(1.0, static_cast<int>(u.below(2 * spread + 1) - spread)); };
    Doubles column;
    std::generate_n(std::back_inserter(column), p.n, power);
    const double size = power();
    const double price = power();
    Doubles cost;
    for (std::size_t j = 0; j < p.n; ++j) {
        cost.push_back(static_cast<double>(p.cost.at(j)) * column.at(j) * price);
    }
    const auto scaled = [&](const std::vector<Row>& rows) {
        std::pair<Matrix, Doubles> out;
        for (const Row& r : rows) {
            const double s = power();
            Doubles a;
            for (std::size_t j = 0; j < p.n; ++j) {
                a.push_back(static_cast<double>(r.at(j)) * column.at(j) * s);
            }
            out.first.push_back(std::move(a));
            out.second.push_back(static_cast<double>(r.back()) * s * size);
        }
        return out;
    };
    const auto [a_le, b_le] = scaled(p.le);
    const auto [a_eq, b_eq] = scaled(p.eq);
    return linprog(cost, a_le, b_le, a_eq, b_eq)
        .transform([&](const LinProgResult& r) -> Verdict {
            const LinProgStatus status = !want ? LinProgStatus::infeasible : unbounded ? LinProgStatus::unbounded : LinProgStatus::optimal;
            if (r.status != status) {
                return std::format("status {} instead of {}", static_cast<int>(r.status), static_cast<int>(status));
            }
            if (status != LinProgStatus::optimal) {
                return fuzz::pass();
            }
            Doubles x;
            for (std::size_t j = 0; j < p.n; ++j) {
                x.push_back(r.x.at(j) * column.at(j) / size);
            }
            const double got = r.objective / price / size;
            const auto excess = [&](const Row& row) {
                double sum = -static_cast<double>(row.back());
                for (std::size_t j = 0; j < p.n; ++j) {
                    sum += static_cast<double>(row.at(j)) * x.at(j);
                }
                return sum;
            };
            const bool inside = std::ranges::all_of(x, [](double v) { return v >= -1e-11; }) &&
                                std::ranges::all_of(p.le, [&](const Row& row) { return excess(row) <= 1e-9; }) &&
                                std::ranges::all_of(p.eq, [&](const Row& row) { return near(excess(row), 0.0, 1e-9); });
            return !inside ? Verdict{"outside the region"} : near(got, want->value(), 1e-9 * (1.0 + std::abs(want->value()))) ? fuzz::pass() : broken("least cost", got, want->value());
        })
        .value_or("refused");
}

// --- Portfolios --------------------------------------------------------------

struct Box {
    Doubles low;
    Doubles high;
};
[[nodiscard]] auto box(Draw& u, std::size_t n, bool shorts) -> Box {
    Box b;
    for (std::size_t i = 0; i < n; ++i) {
        const double low = shorts ? u.between(-0.5, 0.1) : u.below(3) == 0 ? u.between(0.0, 0.9 / static_cast<double>(n)) : 0.0;
        b.low.push_back(low);
        b.high.push_back(std::max(low, 0.0) + u.between(1.05 / static_cast<double>(n), 1.0));
    }
    return b;
}
// The least of cost.x in the box with the equations given: whether moving helps at all.
[[nodiscard]] auto least(const Doubles& cost, const Box& b, const Matrix& eq, const Doubles& at) -> double {
    const std::size_t n = cost.size();
    Matrix a(n, Doubles(n, 0.0));
    Doubles room;
    for (std::size_t i = 0; i < n; ++i) {
        a.at(i).at(i) = 1.0;
        room.push_back(b.high.at(i) - b.low.at(i));
    }
    Doubles right;
    std::ranges::transform(eq, at, std::back_inserter(right), [&](const Doubles& row, double v) { return v - dot(row, b.low); });
    return dot(cost, b.low) + linprog(cost, a, room, eq, right)
                                  .transform([](const LinProgResult& r) { return r.status == LinProgStatus::optimal ? r.objective : 1e300; })
                                  .value_or(1e300);
}
// A portfolio in the box has least variance when no other one there is lower to first order.
[[nodiscard]] auto check_portfolio(const Doubles& w, const Matrix& cov, const Box& b, const Matrix& eq, const Doubles& at, double scale) -> Verdict {
    for (std::size_t i = 0; i < w.size(); ++i) {
        if (w.at(i) < b.low.at(i) || w.at(i) > b.high.at(i)) {
            return std::format("weight {} is {}", i, w.at(i));
        }
    }
    for (std::size_t k = 0; k < eq.size(); ++k) {
        if (!near(dot(eq.at(k), w), at.at(k), 1e-10)) {
            return broken("equation", dot(eq.at(k), w), at.at(k));
        }
    }
    const Doubles slope = times(cov, w);
    const double lower = least(slope, b, eq, at);
    return lower >= dot(slope, w) - 1e-9 * scale ? fuzz::pass() : broken("variance can fall, slope", dot(slope, w), lower);
}
auto portfolio_law(std::int64_t seed, std::int64_t size, double scale, bool shorts, std::int64_t count) -> Verdict {
    Draw u(seed);
    const auto n = static_cast<std::size_t>(size);
    const Matrix cov = covariance(u, n, scale);
    const Box b = box(u, n, shorts);
    const Doubles mean = u.numbers(n, -0.02, 0.1);
    const Doubles ones(n, 1.0);
    const Doubles minus = [&] {
        Doubles m = mean;
        std::ranges::transform(m, m.begin(), std::negate{});
        return m;
    }();
    const double highest = -least(minus, b, {ones}, {1.0});
    const auto points = static_cast<int>(count);
    return joined([&](const Doubles& safest, const std::vector<FrontierPoint>& frontier) -> Verdict {
        if (const Verdict v = check_portfolio(safest, cov, b, {ones}, {1.0}, scale)) {
            return v;
        }
        if (frontier.size() != static_cast<std::size_t>(points) || !near(frontier.back().ret, highest, 1e-9) ||
            !near(frontier.front().ret, dot(mean, safest), 1e-9)) {
            return broken("ends of the frontier", frontier.back().ret, highest);
        }
        double before = 0.0;
        for (std::size_t i = 0; i < frontier.size(); ++i) {
            const FrontierPoint& p = frontier.at(i);
            const double target = std::lerp(frontier.front().ret, highest, static_cast<double>(i) / (points - 1));
            if (const Verdict v = check_portfolio(p.weights, cov, b, {ones, mean}, {1.0, target}, scale)) {
                return v;
            }
            const double risk = std::sqrt(dot(p.weights, times(cov, p.weights)));
            if (!near(p.risk, risk, 1e-12 * std::sqrt(scale)) || !near(p.ret, dot(mean, p.weights), 1e-14)) {
                return broken("risk", p.risk, risk);
            }
            if (p.risk < before - 1e-7 * std::sqrt(scale)) {
                return broken("a higher return at less risk", p.risk, before);
            }
            before = p.risk;
            const auto alone = constrained_efficient_portfolio(cov, mean, target, b.high, b.low).transform([](const FrontierPoint& q) { return q.risk; });
            if (!near(alone.value_or(-1.0), p.risk, 1e-6 * std::sqrt(scale))) {
                return broken("the portfolio for the same return", alone.value_or(-1.0), p.risk);
            }
        }
        const bool refused = constrained_efficient_portfolio(cov, mean, highest + 0.01, b.high, b.low) == std::unexpected(MathError::domain_error);
        return refused ? fuzz::pass() : Verdict{"a return that no portfolio has"};
    }, constrained_min_variance(cov, b.high, b.low), constrained_frontier(cov, mean, points, b.high, b.low)).value_or("refused");
}

// The mean of the worst 1 - beta of the losses, the last of them in part.
[[nodiscard]] auto tail_mean(const Matrix& scenarios, const Doubles& w, double beta) -> double {
    Doubles losses = times(scenarios, w);
    std::ranges::transform(losses, losses.begin(), std::negate{});
    std::ranges::sort(losses, std::greater{});
    const double tail = (1.0 - beta) * static_cast<double>(losses.size());
    double sum = 0.0;
    double used = 0.0;
    for (const double loss : losses) {
        const double part = std::clamp(tail - used, 0.0, 1.0);
        sum += part * loss;
        used += part;
    }
    return sum / used;
}
auto tail_law(std::int64_t seed, std::int64_t assets, std::int64_t count, double beta, double scale) -> Verdict {
    Draw u(seed);
    const auto n = static_cast<std::size_t>(assets);
    Matrix scenarios;
    for (std::int64_t k = 0; k < count; ++k) {
        scenarios.push_back(u.numbers(n, -scale, 1.2 * scale));
    }
    const Doubles caps = u.numbers(n, 1.05 / static_cast<double>(n), 1.0);
    const bool capped = u.below(2) == 0;
    return cvar_optimal_weights(scenarios, beta, capped ? caps : Doubles{})
        .transform([&](const CVaRResult& r) -> Verdict {
            if (!near(std::ranges::fold_left(r.weights, 0.0, std::plus{}), 1.0, 1e-12) || std::ranges::min(r.weights) < -1e-12) {
                return "the weights are not a portfolio";
            }
            for (std::size_t i = 0; i < n; ++i) {
                if (capped && r.weights.at(i) > caps.at(i) + 1e-12) {
                    return "a weight above its cap";
                }
            }
            const double own = tail_mean(scenarios, r.weights, beta);
            if (!near(r.cvar, own, 1e-10 * scale)) {
                return broken("CVaR of the weights", r.cvar, own);
            }
            // At least a part 1 - beta of the losses is VaR or more, and at most that part is more.
            Doubles losses = times(scenarios, r.weights);
            std::ranges::transform(losses, losses.begin(), std::negate{});
            const double tail = (1.0 - beta) * static_cast<double>(losses.size());
            const auto above = [&](double v) { return static_cast<double>(std::ranges::count_if(losses, [v](double l) { return l > v; })); };
            if (above(r.var + 1e-9 * scale) > tail + 1e-9 || above(r.var - 1e-9 * scale) < tail - 1e-9) {
                return broken("VaR", r.var, own);
            }
            // The CVaR is convex in the weights: nothing near by or far off is less.
            for (int trial = 0; trial < 60; ++trial) {
                Doubles other = u.numbers(n, 0.0, 1.0);
                const double sum = std::ranges::fold_left(other, 0.0, std::plus{});
                const double step = trial % 2 == 0 ? 1.0 : 0.01;
                for (std::size_t i = 0; i < n; ++i) {
                    other.at(i) = std::lerp(r.weights.at(i), other.at(i) / sum, step);
                }
                const bool allowed = !capped || std::ranges::equal(other, caps, std::less_equal{});
                if (allowed && tail_mean(scenarios, other, beta) < own - 1e-10 * scale) {
                    return broken("a better portfolio exists", own, tail_mean(scenarios, other, beta));
                }
            }
            return fuzz::pass();
        })
        .value_or("refused");
}

// --- Depreciation and annuities ----------------------------------------------

[[nodiscard]] auto all_periods(const auto& charge, std::int64_t periods) -> Result<Doubles> {
    Doubles out;
    Result<void> state;
    for (std::int64_t p = 0; p < periods && state; ++p) {
        state = charge(p).transform([&](double v) { out.push_back(v); });
    }
    return state.transform([&] { return out; });
}
auto linear_law(double cost, double part, double rate, double first) -> Verdict {
    const double salvage = part * cost;
    const auto periods = static_cast<std::int64_t>(1.0 / rate) + 3;
    return all_periods([&](std::int64_t p) { return amorlinc(cost, salvage, p, rate, first); }, periods)
        .transform([&](const Doubles& c) -> Verdict {
            const double sum = std::ranges::fold_left(c, 0.0, std::plus{});
            if (!near(sum, cost - salvage, 1e-12 * cost)) {
                return broken("total", sum, cost - salvage);
            }
            if (!near(c.front(), std::min(cost * rate * first, cost - salvage), 1e-14 * cost)) {
                return broken("first period", c.front(), cost * rate * first);
            }
            // Full charges, then what is left, then nothing.
            const auto partial = std::ranges::find_if(std::next(c.begin()), c.end(), [&](double v) { return !near(v, cost * rate, 1e-12 * cost); });
            const bool in_order = std::ranges::all_of(c, [&](double v) { return v >= 0.0 && v <= cost * rate * (1.0 + 1e-12); }) &&
                                  (partial == c.end() || std::ranges::all_of(std::next(partial), c.end(), [&](double v) { return near(v, 0.0, 1e-12 * cost); }));
            return in_order ? fuzz::pass() : Verdict{"charges out of order"};
        })
        .value_or("refused");
}
auto degressive_law(double cost, double part, double rate, double first) -> Verdict {
    const double salvage = std::floor(part * cost);
    const double whole = std::floor(cost);
    const double life = 1.0 / rate;
    const double factor = life < 3.0 ? 1.0 : life < 5.0 ? 1.5 : life <= 6.0 ? 2.0 : 2.5;
    if (amordegrc_coefficient(life) != factor) {
        return broken("coefficient", amordegrc_coefficient(life), factor);
    }
    return all_periods([&](std::int64_t p) { return amordegrc(whole, salvage, p, rate, first); }, static_cast<std::int64_t>(life) + 4)
        .transform([&](const Doubles& c) -> Verdict {
            double book = whole;
            for (std::size_t p = 0; p < c.size(); ++p) {
                // Whole amounts, at least the accelerated rate of the book value, never below salvage.
                const double due = std::min((p == 0 ? first : 1.0) * factor * rate * book, book - salvage);
                if (c.at(p) != std::nearbyint(c.at(p)) || c.at(p) < due - 0.5 - 1e-6 || c.at(p) > book - salvage) {
                    return broken(std::format("period {}", p), c.at(p), due);
                }
                book -= c.at(p);
            }
            return book == salvage ? fuzz::pass() : broken("book value at the end", book, salvage);
        })
        .value_or("refused");
}
auto continuous_law(double rate) -> Verdict {
    return joined([&](double effective, double nominal) -> Verdict {
        const WideReal up = wide_exp(WideReal{rate}) - WideReal{1.0};
        const WideReal down = wide_log(WideReal{1.0} + WideReal{std::expm1(rate)});
        return relative(effective, up) <= 2 * kEps && relative(nominal, down) <= 2 * kEps ? fuzz::pass() : broken("rate", effective, up.to_double());
    }, effective_continuous(rate), nominal_continuous(std::expm1(rate))).value_or("refused");
}
// Payment, interest and balance of a loan from the present value of the payments left.
auto annuity_law(double rate, std::int64_t n, double pv, double odd) -> Verdict {
    const WideReal r{rate};
    const auto worth = [&](std::int64_t k) {  // of k payments of 1
        return rate == 0.0 ? WideReal{static_cast<double>(k)}
                           : (WideReal{1.0} - wide_exp(-(WideReal{static_cast<double>(k)} * wide_log(WideReal{1.0} + r)))) / r;
    };
    const WideReal payment = WideReal{pv} / worth(n);
    const double loose = kEps * (8.0 + 4.0 * static_cast<double>(n) * std::abs(std::log1p(rate)));
    const WideReal compound = WideReal{pv} * (wide_exp(WideReal{odd} * wide_log(WideReal{1.0} + r)) - WideReal{1.0});
    return joined([&](double paid, const AmortSchedule& s, double simple, double compounded, double uniform) -> Verdict {
        if (relative(paid, payment) > loose || s.payment != paid || s.balance.size() != static_cast<std::size_t>(n)) {
            return broken("payment", paid, payment.to_double());
        }
        double before = pv;
        double sum = 0.0;
        for (std::int64_t k = 0; k < n; ++k) {
            const auto i = static_cast<std::size_t>(k);
            const double left = (payment * worth(n - 1 - k)).to_double();
            const double size = std::max({pv, std::abs(paid), std::abs(before * rate)});
            if (!near(s.balance.at(i), left, 4.0 * loose * size) || !near(s.interest.at(i), before * rate, 4.0 * loose * size) ||
                !near(s.interest.at(i) + s.principal.at(i), paid, 8.0 * loose * size)) {
                return broken(std::format("balance after payment {}", k), s.balance.at(i), left);
            }
            before = s.balance.at(i);
            sum += s.principal.at(i);
        }
        if (!near(sum, pv, 1e-11 * pv * (1.0 + loose / kEps)) || s.balance.back() != 0.0) {
            return broken("principal repaid", sum, pv);
        }
        if (relative(simple, WideReal{pv} * r * WideReal{odd}) > 4 * kEps || relative(compounded, compound) > 8 * kEps * (1.0 + odd * std::abs(std::log1p(rate)))) {
            return broken("odd interest", compounded, compound.to_double());
        }
        return relative(uniform, WideReal{pv + simple} / worth(n)) <= 2.0 * loose ? fuzz::pass() : broken("uniform payment", uniform, paid);
    }, pay_per(rate, n, pv), amortize(rate, n, pv), pay_odd(rate, odd, pv), pay_odd(rate, odd, pv, false), pay_uni(rate, n, pv, odd)).value_or("refused");
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(1, 1'000'000'000);
    const auto small = fuzz::integers(1, 6);
    const auto scale = fuzz::magnitudes(-9.0, 4.0);
    const auto returns = fuzz::vectors_of(fuzz::reals(-1.0, 1.0), 1, 12);
    const auto decay = fuzz::mixed(fuzz::reals(0.05, 1.0), fuzz::magnitudes(-6.0, 0.0), 0.3);
    const auto cost = fuzz::magnitudes(1.0, 7.0);
    const auto part = fuzz::reals(0.0, 1.0);
    const auto wear = fuzz::reals(0.02, 1.2);
    const auto first = fuzz::reals(0.01, 1.0);
    const auto rate = fuzz::mixed(fuzz::reals(-0.2, 0.5), fuzz::magnitudes(-19.0, 0.5), 0.4);
    const auto payments = fuzz::mixed(fuzz::integers(1, 60), fuzz::integers(60, 1000), 0.2);
    const auto pv = fuzz::magnitudes(0.0, 7.0);
    const auto odd = fuzz::reals(0.0, 3.0);
    const auto coin = fuzz::one_of(std::vector<bool>{false, true});
    const auto wild = fuzz::any_real();
    return fuzz::Suite("fuzz: nimblecas.riskextra", 300)
        .function("corr2cov", correlation_law, seed, small, scale)
        .function("cov2corr", correlation_law, seed, small, scale)
        .function("lower_partial_moment", partial_law, returns, fuzz::reals(0.0, 6.0), fuzz::reals(-1.0, 1.5))
        .function("downside_deviation", partial_law, returns, fuzz::reals(0.0, 6.0), fuzz::reals(-1.0, 1.5))
        .function("lower_partial_moment, any argument", [](const Doubles& r, double o, double t) { return lower_partial_moment(r, o, t); },
                  fuzz::vectors_of(wild, 0, 4), wild, wild)
        .function("ew_mean", weighted_law, seed, fuzz::integers(2, 12), decay)
        .function("ew_cov", weighted_law, seed, fuzz::integers(2, 12), decay)
        .function("ew_covariance_matrix", [](const Matrix& s, double lambda) { return ew_covariance_matrix(s, lambda); },
                  fuzz::vectors_of(fuzz::vectors_of(wild, 2, 3), 0, 3), fuzz::reals(-0.1, 1.1))
        .function("simulate_correlated_returns", simulation_law, seed, small, scale)
        .function("linprog", program_law, seed, fuzz::integers(1, 3), fuzz::integers(1, 5), fuzz::integers(0, 20))
        .function("constrained_min_variance", portfolio_law, seed, small, scale, coin, fuzz::integers(2, 6))
        .function("constrained_efficient_portfolio", portfolio_law, seed, small, scale, coin, fuzz::integers(2, 6))
        .function("constrained_frontier", portfolio_law, seed, fuzz::integers(5, 10), scale, coin, fuzz::integers(2, 4))
        .function("cvar_optimal_weights", tail_law, seed, small, fuzz::integers(1, 30), fuzz::reals(0.0, 0.95), fuzz::magnitudes(-6.0, 2.0))
        .function("amordegrc_coefficient", degressive_law, cost, part, wear, first)
        .function("amorlinc", linear_law, cost, part, wear, first)
        .function("amordegrc", degressive_law, cost, part, wear, first)
        .function("amordegrc, any argument", [](double c, double s, std::int64_t p, double r, double f) { return amordegrc(c, s, p, r, f); },
                  wild, wild, fuzz::integers(-2, 100), wild, wild)
        .function("effective_continuous", continuous_law, fuzz::mixed(fuzz::reals(-5.0, 5.0), fuzz::magnitudes(-18.0, 0.0, true), 0.4))
        .function("nominal_continuous", continuous_law, fuzz::mixed(fuzz::reals(-5.0, 5.0), fuzz::magnitudes(-18.0, 0.0, true), 0.4))
        .function("pay_per", annuity_law, rate, payments, pv, odd)
        .function("pay_odd", annuity_law, rate, payments, pv, odd)
        .function("pay_uni", annuity_law, rate, payments, pv, odd)
        .function("amortize", annuity_law, rate, payments, pv, odd)
        .function("amortize, any argument", [](double r, std::int64_t n, double p) { return amortize(r, n, p).transform([](const AmortSchedule& s) { return s.balance; }); },
                  wild, fuzz::integers(-2, 400), wild)
        .run();
}
