// Fuzz tests for nimblecas.survival (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.statbase;
import nimblecas.survival;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto near(double a, double b, double tolerance = 1e-8) -> bool {
    return std::abs(a - b) <= tolerance * (std::abs(b) + 1.0);
}

struct Data {
    Values times;
    std::vector<int> events;
};

// Each code gives a time (few distinct values, so ties are common) and an indicator.
auto data_of(std::span<const std::int64_t> codes) -> Data {
    Data d;
    for (const std::int64_t c : codes) {
        d.times.push_back(static_cast<double>(c / 3 + 1));
        d.events.push_back(c % 3 == 0 ? 0 : 1);
    }
    return d;
}

auto wild_data(std::span<const std::int64_t> codes, const Values& odd) -> Data {
    Data d = data_of(codes);
    auto time = d.times.begin();
    for (const double v : odd) {
        if (time == d.times.end()) {
            break;
        }
        *time++ = v;
    }
    return d;
}

auto covariate_matrix(const Values& v, std::size_t rows, std::int64_t columns) -> RealMatrix {
    RealMatrix x(rows, static_cast<std::size_t>(columns));
    auto next = v.begin();
    for (std::size_t i = 0; i < rows; ++i) {
        for (double& value : x.row(i)) {
            value = next != v.end() ? *next++ : 0.0;
        }
    }
    return x;
}

auto uncensored_km_is_empirical(const std::vector<std::int64_t>& codes) -> fuzz::Verdict {
    Data d = data_of(codes);
    std::ranges::fill(d.events, 1);
    const auto s = kaplan_meier(d.times, d.events);
    const auto h = nelson_aalen(d.times, d.events);
    if (!s || !h) {
        return fuzz::skip();
    }
    for (std::size_t k = 0; k < s->steps.size(); ++k) {
        const double time = s->steps[k].time;
        const auto above = std::ranges::count_if(d.times, [time](double v) { return v > time; });
        const double expected =
            static_cast<double>(above) / static_cast<double>(d.times.size());
        if (!near(s->steps[k].estimate, expected)) {
            return "not the empirical survival function";
        }
        if (expected > 0 && h->steps[k].estimate > -std::log(expected) * (1 + 1e-12)) {
            return "Nelson-Aalen above -log S";
        }
    }
    return fuzz::pass();
}

// Only the order of the times matters.
auto ranks_only(const std::vector<std::int64_t>& codes, const Values& v, bool efron)
    -> fuzz::Verdict {
    const Data d = data_of(codes);
    Values moved = d.times;
    for (double& t : moved) {
        t = t * t * 0.5 + 3.0;
    }
    const auto a = kaplan_meier(d.times, d.events);
    const auto b = kaplan_meier(moved, d.events);
    if (a.has_value() != b.has_value()) {
        return "Kaplan-Meier";
    }
    if (a) {
        for (std::size_t k = 0; k < a->steps.size(); ++k) {
            if (!near(a->steps[k].estimate, b->steps[k].estimate)) {
                return "estimates change";
            }
        }
    }
    const auto x = covariate_matrix(v, d.times.size(), 1);
    const std::vector<double> beta{0.7};
    const auto ties = efron ? CoxTies::efron : CoxTies::breslow;
    const auto p = cox_log_likelihood(d.times, d.events, x, beta, ties);
    const auto q = cox_log_likelihood(moved, d.events, x, beta, ties);
    return holds(p.has_value() == q.has_value() && (!p || near(*p, *q)), "Cox changes");
}

auto log_rank_ignores_names(const std::vector<std::int64_t>& codes) -> fuzz::Verdict {
    const Data d = data_of(codes);
    std::vector<std::size_t> groups;
    std::vector<std::size_t> renamed;
    for (std::size_t i = 0; i < d.times.size(); ++i) {
        groups.push_back(i % 3);
        renamed.push_back(2 - i % 3);
    }
    const auto a = log_rank(d.times, d.events, groups);
    const auto b = log_rank(d.times, d.events, renamed);
    if (!a || !b) {
        return fuzz::skip();
    }
    const double observed = std::accumulate(a->observed.begin(), a->observed.end(), 0.0);
    const double expected = std::accumulate(a->expected.begin(), a->expected.end(), 0.0);
    return holds(near(a->chi_square, b->chi_square) && near(observed, expected),
                 "depends on the labels");
}

auto cox_is_a_maximum(const std::vector<std::int64_t>& codes, const Values& v,
                      std::int64_t columns, bool efron) -> fuzz::Verdict {
    const Data d = data_of(codes);
    const auto x = covariate_matrix(v, d.times.size(), columns);
    const auto ties = efron ? CoxTies::efron : CoxTies::breslow;
    const auto f = fit_cox(d.times, d.events, x, ties);
    if (!f) {
        return fuzz::skip();
    }
    const auto at = cox_log_likelihood(d.times, d.events, x, f->coefficients, ties);
    if (!at || !near(*at, f->log_likelihood, 1e-7)) {
        return "reported likelihood";
    }
    for (std::size_t j = 0; j < f->coefficients.size(); ++j) {
        for (const double step : {-1e-3, 1e-3}) {
            Values beta = f->coefficients;
            beta[j] += step;
            const auto other = cox_log_likelihood(d.times, d.events, x, beta, ties);
            if (other && *other > *at + 1e-9) {
                return "a neighbour is higher";
            }
        }
    }
    return holds(f->likelihood_ratio >= -1e-8, "worse than no covariates");
}

// Without ties the two approximations are the same likelihood.
auto ties_rules_agree_without_ties(const Values& v, double beta) -> fuzz::Verdict {
    Data d;
    for (std::size_t i = 0; i < v.size(); ++i) {
        d.times.push_back(static_cast<double>((i * 7) % v.size()));
        d.events.push_back(i % 4 == 0 ? 0 : 1);
    }
    std::set<double> distinct(d.times.begin(), d.times.end());
    if (distinct.size() != d.times.size()) {
        return fuzz::skip();
    }
    const auto x = covariate_matrix(v, v.size(), 1);
    const std::vector<double> b{beta};
    const auto p = cox_log_likelihood(d.times, d.events, x, b, CoxTies::efron);
    const auto q = cox_log_likelihood(d.times, d.events, x, b, CoxTies::breslow);
    return holds(p && q && near(*p, *q), "differ");
}

// Adding a constant to a covariate changes nothing, however large the predictors become.
auto cox_ignores_a_shift(const std::vector<std::int64_t>& codes, const Values& v, double beta,
                         std::int64_t shift, bool efron) -> fuzz::Verdict {
    const Data d = data_of(codes);
    const auto x = covariate_matrix(v, d.times.size(), 1);
    RealMatrix moved = x;
    for (std::size_t i = 0; i < moved.rows(); ++i) {
        moved.set(i, 0, moved.at(i, 0) + static_cast<double>(shift));
    }
    const auto ties = efron ? CoxTies::efron : CoxTies::breslow;
    const std::vector<double> b{beta};
    const auto p = cox_log_likelihood(d.times, d.events, x, b, ties);
    const auto q = cox_log_likelihood(d.times, d.events, moved, b, ties);
    if (!p) {
        return fuzz::skip();
    }
    const double size = 1.0 + std::abs(*p) + std::abs(beta * static_cast<double>(shift));
    return fuzz::agree(p, q, 1e-12, size * static_cast<double>(d.times.size()));
}

auto weibull_is_a_maximum(const std::vector<std::int64_t>& codes, double scale)
    -> fuzz::Verdict {
    const Data d = data_of(codes);
    const auto w = fit_weibull(d.times, d.events);
    const auto e = fit_exponential_survival(d.times, d.events);
    if (!w || !e) {
        return fuzz::skip();
    }
    const auto likelihood = [&](double k, double s) {
        double total = 0.0;
        for (std::size_t i = 0; i < d.times.size(); ++i) {
            const double z = std::log(d.times[i] / s);
            total += d.events[i] * (std::log(k / s) + (k - 1) * z) - std::exp(k * z);
        }
        return total;
    };
    if (!near(likelihood(w->shape, w->scale), w->log_likelihood, 1e-7)) {
        return "reported likelihood";
    }
    for (const double a : {-1e-4, 1e-4}) {
        if (likelihood(w->shape * (1 + a), w->scale) > w->log_likelihood + 1e-8 ||
            likelihood(w->shape, w->scale * (1 + a)) > w->log_likelihood + 1e-8) {
            return "a neighbour is higher";
        }
    }
    if (e->log_likelihood > w->log_likelihood + 1e-8) {
        return "exponential above Weibull";
    }
    Values moved = d.times;
    for (double& t : moved) {
        t *= scale;
    }
    const auto m = fit_weibull(moved, d.events);
    return holds(m && near(m->shape, w->shape, 1e-7) && near(m->scale / scale, w->scale, 1e-7),
                 "not scale equivariant");
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 20), 2, 16);
    const auto values = fuzz::vectors_of(fuzz::reals(-3, 3), 2, 32);
    const auto wild = fuzz::vectors_of(
        fuzz::mixed(fuzz::reals(0, 9), fuzz::any_real(), 0.1), 0, 3);
    const auto flags =
        fuzz::mapped(fuzz::integers(0, 1), [](std::int64_t v) { return v == 1; });
    return fuzz::Suite("nimblecas.survival")
        .function("kaplan_meier",
                  [](const std::vector<std::int64_t>& c, const Values& t, double level) {
                      const Data d = wild_data(c, t);
                      return kaplan_meier(d.times, d.events, level).has_value();
                  }, codes, wild, fuzz::mixed(fuzz::reals(0, 1), fuzz::any_real(), 0.2))
        .function("nelson_aalen",
                  [](const std::vector<std::int64_t>& c, const Values& t, double level) {
                      const Data d = wild_data(c, t);
                      return nelson_aalen(d.times, d.events, level).has_value();
                  }, codes, wild, fuzz::reals(0.5, 0.999))
        .function("log_rank",
                  [](const std::vector<std::int64_t>& c, const Values& t, std::int64_t k) {
                      const Data d = wild_data(c, t);
                      std::vector<std::size_t> groups;
                      for (std::size_t i = 0; i < d.times.size(); ++i) {
                          groups.push_back(i % static_cast<std::size_t>(k));
                      }
                      return log_rank(d.times, d.events, groups).has_value();
                  }, codes, wild, fuzz::integers(1, 5))
        .function("fit_cox",
                  [](const std::vector<std::int64_t>& c, const Values& t, const Values& v,
                     std::int64_t p, bool efron) {
                      const Data d = wild_data(c, t);
                      return fit_cox(d.times, d.events, covariate_matrix(v, d.times.size(), p),
                                     efron ? CoxTies::efron : CoxTies::breslow)
                          .has_value();
                  }, codes, wild, fuzz::vectors_of(fuzz::mixed(fuzz::reals(-3, 3),
                                                               fuzz::any_real(), 0.05), 0, 24),
                  fuzz::integers(0, 3), flags)
        .function("cox_log_likelihood",
                  [](const std::vector<std::int64_t>& c, const Values& t, const Values& v,
                     const Values& beta) {
                      const Data d = wild_data(c, t);
                      return cox_log_likelihood(d.times, d.events,
                                                covariate_matrix(v, d.times.size(), 1), beta)
                          .has_value();
                  }, codes, wild, values,
                  fuzz::vectors_of(fuzz::mixed(fuzz::reals(-3, 3), fuzz::any_real(), 0.1), 0, 2))
        .function("fit_exponential_survival",
                  [](const std::vector<std::int64_t>& c, const Values& t) {
                      const Data d = wild_data(c, t);
                      return fit_exponential_survival(d.times, d.events).has_value();
                  }, codes, wild)
        .function("fit_weibull", [](const std::vector<std::int64_t>& c, const Values& t) {
            const Data d = wild_data(c, t);
            return fit_weibull(d.times, d.events).has_value();
        }, codes, wild)
        .law("uncensored_km_is_empirical", uncensored_km_is_empirical, codes)
        .law("ranks_only", ranks_only, codes, values, flags)
        .law("log_rank_ignores_names", log_rank_ignores_names, codes)
        .law("cox_is_a_maximum", cox_is_a_maximum, codes, values, fuzz::integers(1, 2), flags)
        .law("cox_ignores_a_shift", cox_ignores_a_shift, codes, values, fuzz::reals(-3, 3),
             fuzz::integers(-3000, 3000), flags)
        .law("ties_rules_agree_without_ties", ties_rules_agree_without_ties, values,
             fuzz::reals(-2, 2))
        .law("weibull_is_a_maximum", weibull_is_a_maximum, codes, fuzz::reals(0.01, 100))
        .run();
}
