// Fuzz tests for nimblecas.bayes (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.bayes;
import nimblecas.core;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;
using Counts = std::vector<std::int64_t>;

auto near(double a, double b, double tolerance = 1e-9) -> bool {
    return std::abs(a - b) <= tolerance * (std::abs(b) + 1.0);
}

auto holds(bool ok, std::string message) -> fuzz::Verdict {
    return ok ? fuzz::pass() : fuzz::Verdict{std::move(message)};
}

auto same(const Result<double>& a, double b, std::string_view what) -> fuzz::Verdict {
    if (!a) {
        return fuzz::Verdict{std::format("{} refused", what)};
    }
    return near(*a, b) ? fuzz::pass()
                       : fuzz::Verdict{std::format("{}: {} against {}", what, *a, b)};
}

auto log_choose(std::int64_t n, std::int64_t k) -> double {
    return std::lgamma(double(n) + 1) - std::lgamma(double(k) + 1) - std::lgamma(double(n - k) + 1);
}

// p(all) = p(first) p(second | first), for every family.
auto beta_binomial_chain(double a, double b, std::int64_t k1, std::int64_t f1, std::int64_t k2,
                         std::int64_t f2) -> fuzz::Verdict {
    const BetaDistribution prior{a, b};
    const auto first = beta_binomial_log_marginal(prior, k1, k1 + f1);
    const auto post = beta_binomial_posterior(prior, k1, k1 + f1);
    const auto second = beta_binomial_log_marginal(*post, k2, k2 + f2);
    const auto all = beta_binomial_log_marginal(prior, k1 + k2, k1 + f1 + k2 + f2);
    if (!first || !second || !all) {
        return "refused";
    }
    // The counted outcomes are orderings, so the coefficients differ.
    const double expected = *first + *second - log_choose(k1 + f1, k1) -
                            log_choose(k2 + f2, k2) +
                            log_choose(k1 + f1 + k2 + f2, k1 + k2);
    return same(all, expected, "beta-binomial");
}

auto poisson_chain(double a, double b, const Counts& x, const Counts& y) -> fuzz::Verdict {
    const GammaDistribution prior{a, b};
    Counts both = x;
    both.insert(both.end(), y.begin(), y.end());
    const auto first = gamma_poisson_log_marginal(prior, x);
    const auto post = gamma_poisson_posterior(prior, x);
    const auto second = gamma_poisson_log_marginal(*post, y);
    if (!first || !second) {
        return "refused";
    }
    return same(gamma_poisson_log_marginal(prior, both), *first + *second, "gamma-Poisson");
}

auto continuous_chains(double a, double b, double mean, const Values& x, const Values& y)
    -> fuzz::Verdict {
    Values both = x;
    both.insert(both.end(), y.begin(), y.end());
    const GammaDistribution gamma{a, b};
    const auto positive = [](Values v) {
        for (double& t : v) {
            t = std::abs(t);
        }
        return v;
    };
    const auto g = gamma_exponential_posterior(gamma, positive(x));
    const auto g1 = gamma_exponential_log_marginal(gamma, positive(x));
    const auto g2 = gamma_exponential_log_marginal(*g, positive(y));
    if (auto v = same(gamma_exponential_log_marginal(gamma, positive(both)), *g1 + *g2,
                      "gamma-exponential");
        v) {
        return v;
    }
    const NormalDistribution normal{mean, a};
    const auto n = normal_mean_posterior(normal, b, x);
    const auto n1 = normal_mean_log_marginal(normal, b, x);
    const auto n2 = normal_mean_log_marginal(*n, b, y);
    if (auto v = same(normal_mean_log_marginal(normal, b, both), *n1 + *n2, "normal"); v) {
        return v;
    }
    const NormalInverseGamma nig{mean, a, b, a + b};
    const auto m = normal_inverse_gamma_posterior(nig, x);
    const auto m1 = normal_inverse_gamma_log_marginal(nig, x);
    const auto m2 = normal_inverse_gamma_log_marginal(*m, y);
    return same(normal_inverse_gamma_log_marginal(nig, both), *m1 + *m2,
                "normal-inverse-gamma");
}

auto dirichlet_two_is_beta(double a, double b, std::int64_t k, std::int64_t f) -> fuzz::Verdict {
    const Values prior{a, b};
    const Counts counts{k, f};
    const auto d = dirichlet_multinomial_log_marginal(prior, counts);
    const auto e = beta_binomial_log_marginal({a, b}, k, k + f);
    if (!e) {
        return "refused";
    }
    return same(d, *e, "two categories");
}

auto predictives_are_distributions(double a, double b, std::int64_t n) -> fuzz::Verdict {
    const auto p = beta_binomial_predictive({a, b}, n);
    if (!p) {
        return "refused";
    }
    const double total = std::accumulate(p->begin(), p->end(), 0.0);
    double mean = 0.0;
    for (std::size_t k = 0; k < p->size(); ++k) {
        mean += static_cast<double>(k) * (*p)[k];
    }
    if (!near(total, 1.0) || !near(mean, static_cast<double>(n) * a / (a + b), 1e-8)) {
        return std::format("total {} mean {}", total, mean);
    }
    double poisson = 0.0;
    const GammaDistribution g{a, b + 1.0};
    for (std::int64_t k = 0; k < 2000; ++k) {
        poisson += gamma_poisson_predictive(g, k).value_or(0.0);
    }
    return near(poisson, 1.0, 1e-8) ? fuzz::pass()
                                    : fuzz::Verdict{std::format("negative binomial {}", poisson)};
}

// The interval holds the stated mass, with equal tails.
// The ratio of neighbouring predictive probabilities is rational in the parameters.
auto predictive_ratios(double a, double b, std::int64_t k, std::int64_t f) -> fuzz::Verdict {
    const double dk = static_cast<double>(k);
    const double df = static_cast<double>(f);
    const auto p = gamma_poisson_log_marginal({a, b}, Counts{k});
    const auto q = gamma_poisson_log_marginal({a, b}, Counts{k + 1});
    const auto u = beta_binomial_log_marginal({a, b}, k, k + f + 1);
    const auto v = beta_binomial_log_marginal({a, b}, k + 1, k + f + 1);
    if (!p || !q || !u || !v) {
        return std::string{"no value"};
    }
    const double poisson = std::log((a + dk) / ((b + 1.0) * (dk + 1.0)));
    const double binomial = std::log((df + 1.0) * (a + dk) / ((dk + 1.0) * (b + df)));
    if (std::abs(*q - *p - poisson) > 1e-12 * (1.0 + std::abs(*p) + std::abs(*q))) {
        return std::format("Poisson: {} against {}", *q - *p, poisson);
    }
    return fuzz::agree(*v - *u, binomial, 1e-12, 1.0 + std::abs(*u) + std::abs(*v));
}
// The posterior mean is between the prior mean and that of the data, and the pull of the prior is
// noise / (prior variance + noise) of the distance.
auto vague_priors_let_go(double mean, double prior, double noise, double x) -> fuzz::Verdict {
    const auto p = normal_mean_posterior({mean, prior}, noise, Values{x});
    if (!p) {
        return std::string{"no value"};
    }
    const double pull = noise / (prior + noise) * std::abs(mean - x);
    return holds(std::abs(p->mean - x) <= pull * (1.0 + 1e-12) + 1e-15 * std::abs(x),
                 std::format("the mean is {}", p->mean));
}

auto intervals_cover(double a, double b, double level) -> fuzz::Verdict {
    const double tail = 0.5 * (1.0 - level);
    // Midpoint rule for the mass of a density between the ends.
    const auto mass = [](const CredibleInterval& i, const auto& density) {
        constexpr int steps = 4000;
        const double h = (i.upper - i.lower) / steps;
        double total = 0.0;
        for (int s = 0; s < steps; ++s) {
            total += density(i.lower + (s + 0.5) * h) * h;
        }
        return total;
    };
    const double a1 = a + 1.0;
    const double b1 = b + 1.0;
    const auto beta_interval = beta_credible_interval({a1, b1}, level);
    const auto gamma_interval = gamma_credible_interval({a1, b}, level);
    const auto normal = normal_credible_interval({a, b}, level);
    const auto student = student_credible_interval({a1, -b, b}, level);
    if (!beta_interval || !gamma_interval || !normal || !student) {
        return "refused";
    }
    const double lb = std::lgamma(a1) + std::lgamma(b1) - std::lgamma(a1 + b1);
    const double beta_mass = mass(*beta_interval, [&](double x) {
        return std::exp((a1 - 1) * std::log(x) + (b1 - 1) * std::log1p(-x) - lb);
    });
    const double gamma_mass = mass(*gamma_interval, [&](double x) {
        return std::exp(a1 * std::log(b) + (a1 - 1) * std::log(x) - b * x - std::lgamma(a1));
    });
    const double normal_mass = mass(*normal, [&](double x) {
        return std::exp(-(x - a) * (x - a) / (2 * b)) / std::sqrt(2 * std::numbers::pi * b);
    });
    const double student_mass = mass(*student, [&](double x) {
        const double z = (x + b) / b;
        return std::exp(std::lgamma((a1 + 1) / 2) - std::lgamma(a1 / 2) -
                        (a1 + 1) / 2 * std::log1p(z * z / a1)) /
               (std::sqrt(a1 * std::numbers::pi) * b);
    });
    for (const double m : {beta_mass, gamma_mass, normal_mass, student_mass}) {
        if (std::abs(m - (1.0 - 2.0 * tail)) > 2e-4) {
            return std::format("mass {} {} {} {} for {}", beta_mass, gamma_mass, normal_mass,
                               student_mass, level);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(fuzz::reals(0, 20), fuzz::any_real(), 0.15);
    const auto counts = fuzz::vectors_of(fuzz::integers(0, 9), 0, 6);
    const auto odd_counts = fuzz::vectors_of(
        fuzz::mixed(fuzz::integers(0, 9), fuzz::integers(-4000000000000, 4000000000000), 0.1), 0, 4);
    const auto data = fuzz::vectors_of(fuzz::reals(-4, 4), 0, 6);
    const auto odd = fuzz::vectors_of(wild, 0, 5);
    const auto shape = fuzz::reals(0.3, 12);
    const auto count = fuzz::integers(0, 30);
    const auto whole = fuzz::mixed(fuzz::integers(0, 20), fuzz::integers(-4000000000000, 4000000000000), 0.1);
    return fuzz::Suite("nimblecas.bayes")
        .function("beta_binomial_posterior", [](double a, double b, std::int64_t k,
                                                std::int64_t n) {
            return beta_binomial_posterior({a, b}, k, n).has_value();
        }, wild, wild, whole, whole)
        .function("gamma_poisson_posterior", [](double a, double b, const Counts& x) {
            return gamma_poisson_posterior({a, b}, x).has_value();
        }, wild, wild, odd_counts)
        .function("gamma_exponential_posterior", [](double a, double b, const Values& x) {
            return gamma_exponential_posterior({a, b}, x).has_value();
        }, wild, wild, odd)
        .function("normal_mean_posterior", [](double m, double v, double s, const Values& x) {
            return normal_mean_posterior({m, v}, s, x).has_value();
        }, wild, wild, wild, odd)
        .function("normal_inverse_gamma_posterior",
                  [](double m, double k, double a, double b, const Values& x) {
                      return normal_inverse_gamma_posterior({m, k, a, b}, x).has_value();
                  }, wild, wild, wild, wild, odd)
        .function("dirichlet_multinomial_posterior", [](const Values& a, const Counts& c) {
            return dirichlet_multinomial_posterior(a, c).has_value();
        }, odd, odd_counts)
        .function("beta_binomial_log_marginal", [](double a, double b, std::int64_t k,
                                                   std::int64_t n) {
            return beta_binomial_log_marginal({a, b}, k, n).has_value();
        }, wild, wild, whole, whole)
        .function("gamma_poisson_log_marginal", [](double a, double b, const Counts& x) {
            return gamma_poisson_log_marginal({a, b}, x).has_value();
        }, wild, wild, odd_counts)
        .function("gamma_exponential_log_marginal", [](double a, double b, const Values& x) {
            return gamma_exponential_log_marginal({a, b}, x).has_value();
        }, wild, wild, odd)
        .function("normal_mean_log_marginal", [](double m, double v, double s, const Values& x) {
            return normal_mean_log_marginal({m, v}, s, x).has_value();
        }, wild, wild, wild, odd)
        .function("normal_inverse_gamma_log_marginal",
                  [](double m, double k, double a, double b, const Values& x) {
                      return normal_inverse_gamma_log_marginal({m, k, a, b}, x).has_value();
                  }, wild, wild, wild, wild, odd)
        .function("dirichlet_multinomial_log_marginal", [](const Values& a, const Counts& c) {
            return dirichlet_multinomial_log_marginal(a, c).has_value();
        }, odd, odd_counts)
        .function("beta_binomial_predictive", [](double a, double b, std::int64_t n) {
            return beta_binomial_predictive({a, b}, n).has_value();
        }, wild, wild, whole)
        .function("gamma_poisson_predictive", [](double a, double b, std::int64_t k) {
            return gamma_poisson_predictive({a, b}, k).has_value();
        }, wild, wild, whole)
        .function("gamma_exponential_predictive", [](double a, double b, double x) {
            return gamma_exponential_predictive({a, b}, x).has_value();
        }, wild, wild, wild)
        .function("normal_mean_predictive", [](double m, double v, double s) {
            return normal_mean_predictive({m, v}, s).has_value();
        }, wild, wild, wild)
        .function("normal_inverse_gamma_predictive",
                  [](double m, double k, double a, double b) {
                      return normal_inverse_gamma_predictive({m, k, a, b}).has_value();
                  }, wild, wild, wild, wild)
        .function("normal_inverse_gamma_mean", [](double m, double k, double a, double b) {
            return normal_inverse_gamma_mean({m, k, a, b}).has_value();
        }, wild, wild, wild, wild)
        .function("beta_credible_interval", [](double a, double b, double level) {
            return beta_credible_interval({a, b}, level).has_value();
        }, wild, wild, wild)
        .function("gamma_credible_interval", [](double a, double b, double level) {
            return gamma_credible_interval({a, b}, level).has_value();
        }, wild, wild, wild)
        .function("normal_credible_interval", [](double m, double v, double level) {
            return normal_credible_interval({m, v}, level).has_value();
        }, wild, wild, wild)
        .function("student_credible_interval", [](double d, double m, double s, double level) {
            return student_credible_interval({d, m, s}, level).has_value();
        }, wild, wild, wild, wild)
        .law("beta_binomial_chain", beta_binomial_chain, shape, shape, count, count, count,
             count)
        .law("poisson_chain", poisson_chain, shape, shape, counts, counts)
        .law("continuous_chains", continuous_chains, shape, shape, fuzz::reals(-3, 3), data,
             data)
        .law("dirichlet_two_is_beta", dirichlet_two_is_beta, shape, shape, count, count)
        .law("predictives_are_distributions", predictives_are_distributions, fuzz::reals(0.5, 5),
             fuzz::reals(0.5, 5), fuzz::integers(0, 20))
        .law("predictive_ratios", predictive_ratios, fuzz::magnitudes(-3, 7.9),
             fuzz::magnitudes(-3, 7.9), count, count)
        .law("vague_priors_let_go", vague_priors_let_go, fuzz::magnitudes(-3, 60),
             fuzz::magnitudes(-20, 120), fuzz::magnitudes(-20, 20), fuzz::magnitudes(-3, 3))
        .law("intervals_cover", intervals_cover, shape, shape, fuzz::reals(0.5, 0.99))
        .run();
}
