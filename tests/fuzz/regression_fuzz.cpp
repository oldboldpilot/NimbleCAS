// Fuzz tests for nimblecas.regression (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.regression;
import nimblecas.statbase;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto sized(double v) -> double { return std::max(1.0, std::abs(v)); }

// Points (x, y) on small grids, so that ties and degeneracies are common, sometimes wild.
struct Points {
    Values x;
    Values y;

    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("Points{{{}, {}}}", fuzz::show(x), fuzz::show(y));
    }
    [[nodiscard]] auto design() const -> RealMatrix {
        RealMatrix m(x.size(), 2);
        for (std::size_t i = 0; i < x.size(); ++i) {
            m.set(i, 0, 1.0);
            m.set(i, 1, x[i]);
        }
        return m;
    }
};

auto points(fuzz::Domain<double> x, fuzz::Domain<double> y, std::size_t lo, std::size_t hi)
    -> fuzz::Domain<Points> {
    return {.draw =
                [=](fuzz::Source& s) {
                    Points p;
                    const std::size_t n = lo + s.below(hi - lo + 1);
                    for (std::size_t i = 0; i < n; ++i) {
                        p.x.push_back(x.draw(s));
                        p.y.push_back(y.draw(s));
                    }
                    return p;
                },
            .simpler =
                [=](const Points& p) {
                    std::vector<Points> out;
                    for (std::size_t i = 0; i < p.x.size() && p.x.size() > lo; ++i) {
                        Points q = p;
                        q.x.erase(q.x.begin() + static_cast<std::ptrdiff_t>(i));
                        q.y.erase(q.y.begin() + static_cast<std::ptrdiff_t>(i));
                        out.push_back(q);
                    }
                    return out;
                }};
}

auto wild() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::reals(-4, 4), fuzz::any_real(), 0.03);
}
auto small_grid() -> fuzz::Domain<double> {
    return fuzz::mapped(fuzz::integers(-4, 4), [](std::int64_t v) { return double(v); });
}
auto binary() -> fuzz::Domain<double> {
    return fuzz::mapped(fuzz::integers(0, 1), [](std::int64_t v) { return double(v); });
}
auto counts() -> fuzz::Domain<double> {
    return fuzz::mapped(fuzz::integers(0, 12), [](std::int64_t v) { return double(v); });
}
auto families() -> fuzz::Domain<std::int64_t> { return fuzz::integers(0, 4); }
auto links() -> fuzz::Domain<std::int64_t> { return fuzz::integers(0, 5); }

auto spec_of(std::int64_t family, std::int64_t link) -> GlmSpec {
    return {.family = static_cast<GlmFamily>(family), .link = static_cast<GlmLink>(link),
            .shape = 1.5};
}

auto coefficients_of(const Result<GlmFit>& f) -> Result<Values> {
    return f ? Result<Values>{f->coefficients} : make_error<Values>(f.error());
}

// The fit solves the likelihood equations: X' w (y - mu) (dmu/deta) / V = 0.
auto score_vanishes(const Points& p, std::int64_t which) -> fuzz::Verdict {
    using enum GlmFamily;
    struct Model {
        GlmFamily family;
        GlmLink link;
    };
    constexpr std::array<Model, 8> models{{{binomial, GlmLink::logit},
                                           {binomial, GlmLink::probit},
                                           {binomial, GlmLink::cloglog},
                                           {poisson, GlmLink::log},
                                           {negative_binomial, GlmLink::log},
                                           {gamma, GlmLink::log},
                                           {gaussian, GlmLink::identity},
                                           {gaussian, GlmLink::log}}};
    const Model m = models.at(static_cast<std::size_t>(which));
    Values y = p.y;
    for (double& v : y) {
        if (m.family == binomial) {
            v = std::fmod(std::abs(v), 2.0);
        } else if (m.family == gamma || (m.family == gaussian && m.link == GlmLink::log)) {
            v = std::abs(v) + 1.0;
        }
    }
    const auto x = p.design();
    const auto fit = fit_glm(x, y, {.family = m.family, .link = m.link, .shape = 1.5});
    if (!fit) {
        // Honest refusals only: no estimate, or an ill-posed problem.
        return fit == std::unexpected(MathError::not_converged) && m.family != negative_binomial &&
                       m.family != gaussian && m.family != gamma
                   ? fuzz::Verdict{"did not converge"}
                   : fuzz::skip();
    }
    std::array<double, 2> score{};
    std::array<double, 2> size{};
    for (std::size_t i = 0; i < y.size(); ++i) {
        const double eta = fit->linear_predictor[i];
        const double mu = fit->fitted[i];
        double slope = 1.0;
        double variance = 1.0;
        if (m.link == GlmLink::log) {
            slope = mu;
        }
        if (m.family == binomial) {
            variance = mu * (1.0 - mu);
            slope = m.link == GlmLink::logit ? variance
                    : m.link == GlmLink::probit
                        ? std::exp(-0.5 * eta * eta) / std::sqrt(2.0 * std::numbers::pi)
                        : std::exp(eta - std::exp(eta));
        } else if (m.family == poisson) {
            variance = mu;
        } else if (m.family == gamma) {
            variance = mu * mu;
        } else if (m.family == negative_binomial) {
            variance = mu + mu * mu / 1.5;
        }
        if (!(variance > 1e-12)) {
            return fuzz::skip();
        }
        const double term = (y[i] - mu) * slope / variance;
        const double magnitude = (std::abs(y[i]) + std::abs(mu)) * std::abs(slope) / variance;
        for (std::size_t j = 0; j < 2; ++j) {
            score[j] += x.at(i, j) * term;
            size[j] += std::abs(x.at(i, j)) * magnitude;
        }
    }
    for (std::size_t j = 0; j < 2; ++j) {
        if (std::abs(score[j]) > 1e-6 * sized(size[j])) {
            return std::format("score {} of size {}", score[j], size[j]);
        }
    }
    return holds(fit->deviance <= fit->null_deviance * (1.0 + 1e-9) + 1e-9,
                 "worse than the intercept alone");
}

// With one regressor and an intercept, binary data overlap iff neither class lies entirely on
// one side of the other.
auto separation_by_order(const Points& p) -> fuzz::Verdict {
    Values zeros;
    Values ones;
    for (std::size_t i = 0; i < p.x.size(); ++i) {
        (p.y[i] == 0.0 ? zeros : ones).push_back(p.x[i]);
    }
    const auto x = p.design();
    const auto got = glm_separated(x, p.y, GlmFamily::binomial);
    if (!got) {
        return fuzz::skip();
    }
    bool expected = true;
    if (!zeros.empty() && !ones.empty()) {
        expected = std::ranges::max(zeros) <= std::ranges::min(ones) ||
                   std::ranges::max(ones) <= std::ranges::min(zeros);
    }
    return holds(*got == expected, expected ? "missed a separation" : "false separation");
}

auto check_loss(const Points& p, double b0, double b1, double tau) -> double {
    double total = 0.0;
    for (std::size_t i = 0; i < p.x.size(); ++i) {
        const double r = p.y[i] - b0 - b1 * p.x[i];
        total += r * (r < 0.0 ? tau - 1.0 : tau);
    }
    return total;
}

// Some optimal line passes through two of the points, so the pairs give the true minimum.
auto quantile_is_optimal(const Points& p, double tau) -> fuzz::Verdict {
    const auto fit = quantile_regression(p.design(), p.y, tau);
    if (!fit) {
        return fit == std::unexpected(MathError::domain_error) ? fuzz::skip()
                                                      : fuzz::Verdict{"refused"};
    }
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < p.x.size(); ++i) {
        for (std::size_t j = 0; j < p.x.size(); ++j) {
            if (p.x[i] != p.x[j]) {
                const double slope = (p.y[j] - p.y[i]) / (p.x[j] - p.x[i]);
                best = std::min(best, check_loss(p, p.y[i] - slope * p.x[i], slope, tau));
            }
        }
    }
    if (std::abs(fit->objective - best) > 1e-8 * sized(best)) {
        return std::format("objective {} but the best vertex has {}", fit->objective, best);
    }
    return holds(std::abs(check_loss(p, fit->coefficients[0], fit->coefficients[1], tau) - best) <=
                     1e-8 * sized(best),
                 "coefficients do not attain the objective");
}

// The subgradient conditions of the elastic net, checked column by column.
auto elastic_net_optimal(const Points& p, Values z, double lambda, double alpha)
    -> fuzz::Verdict {
    const std::size_t n = p.x.size();
    z.resize(n, 1.0);
    RealMatrix x(n, 2);
    for (std::size_t i = 0; i < n; ++i) {
        x.set(i, 0, p.x[i]);
        x.set(i, 1, z[i]);
    }
    const auto fit = elastic_net(x, p.y, lambda, alpha, true, 1e-13);
    if (!fit) {
        return fit == std::unexpected(MathError::not_converged) ? fuzz::Verdict{"did not converge"}
                                                       : fuzz::skip();
    }
    Values r(n);
    double total = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        r[i] = p.y[i] - fit->intercept - x.at(i, 0) * fit->coefficients[0] -
               x.at(i, 1) * fit->coefficients[1];
        total += r[i];
    }
    if (std::abs(total) > 1e-8 * sized(fit->intercept) * double(n)) {
        return "the residuals do not sum to zero";
    }
    for (std::size_t j = 0; j < 2; ++j) {
        double g = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            g += x.at(i, j) * r[i] / double(n);
        }
        const double b = fit->coefficients[j];
        g -= lambda * (1.0 - alpha) * b;
        const double l1 = lambda * alpha;
        if (b == 0.0 ? std::abs(g) > l1 + 1e-4 : std::abs(g - std::copysign(l1, b)) > 1e-4) {
            return std::format("condition of column {}: gradient {} at b = {}", j, g, b);
        }
    }
    return fuzz::pass();
}

// Adding a line to the data adds it to the estimate.
auto robust_is_equivariant(const Points& p, double a, double b) -> fuzz::Verdict {
    Points q = p;
    for (std::size_t i = 0; i < q.x.size(); ++i) {
        q.y[i] += a + b * q.x[i];
    }
    for (const auto loss : {RobustLoss::huber, RobustLoss::bisquare}) {
        const auto one = robust_regression(p.design(), p.y, loss);
        const auto two = robust_regression(q.design(), q.y, loss);
        if (!one || !two) {
            continue;
        }
        if (std::abs(two->coefficients[0] - one->coefficients[0] - a) > 1e-6 * sized(a) ||
            std::abs(two->coefficients[1] - one->coefficients[1] - b) > 1e-6 * sized(b)) {
            return std::format("moved to {} {}", two->coefficients[0], two->coefficients[1]);
        }
        // The estimating equations.
        std::array<double, 2> sum{};
        for (std::size_t i = 0; i < p.x.size(); ++i) {
            const double r = p.y[i] - one->coefficients[0] - one->coefficients[1] * p.x[i];
            sum[0] += one->weights[i] * r;
            sum[1] += one->weights[i] * r * p.x[i];
        }
        if (std::abs(sum[0]) > 1e-6 || std::abs(sum[1]) > 1e-6) {
            return std::format("psi sums {} {}", sum[0], sum[1]);
        }
    }
    return fuzz::pass();
}

auto theil_sen_adds_trends(const Points& p, double c) -> fuzz::Verdict {
    Points q = p;
    for (std::size_t i = 0; i < q.x.size(); ++i) {
        q.y[i] += c * q.x[i];
    }
    const auto one = theil_sen(p.x, p.y);
    const auto two = theil_sen(q.x, q.y);
    if (!one || !two) {
        return fuzz::skip();
    }
    // Rounding y + c x moves a slope by up to eps |y| / |dx|: large for nearly equal x.
    double error = 1e-13 * sized(c);
    for (std::size_t i = 0; i < q.x.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (q.x[i] != q.x[j]) {
                error = std::max(error, 1e-15 * (std::abs(q.y[i]) + std::abs(q.y[j]) + 1.0) /
                                            std::abs(q.x[i] - q.x[j]));
            }
        }
    }
    return holds(std::abs(two->slope - one->slope - c) <= error &&
                     std::abs(two->intercept - one->intercept) <= 10.0 * error,
                 "trend not added");
}

auto groups() -> fuzz::Domain<SampleGroups> {
    return fuzz::vectors_of(fuzz::vectors_of(wild(), 0, 5), 0, 4);
}
auto sound_groups() -> fuzz::Domain<SampleGroups> {
    return fuzz::vectors_of(fuzz::vectors_of(fuzz::reals(-4, 4), 2, 6), 2, 2);
}

// Two groups: ANOVA, contrast, Tukey and Dunnett are all the two sample t test.
auto two_groups_agree(const SampleGroups& g) -> fuzz::Verdict {
    const auto a = anova_one_way(g);
    if (!a) {
        return fuzz::skip();
    }
    const auto c = linear_contrast(g, Values{1.0, -1.0});
    const auto t = tukey_hsd(g);
    const auto d = dunnett(g);
    if (!c || !t || !d) {
        return "refused";
    }
    const double p = a->rows.front().p_value;
    if (std::abs(c->t * c->t - a->rows.front().f) > 1e-9 * sized(a->rows.front().f)) {
        return "F is not t squared";
    }
    const double slack = 1e-8 * p + 1e-12;
    if (std::abs(c->p_value - p) > slack) {
        return std::format("contrast p {} and F p {}", c->p_value, p);
    }
    if (std::abs(t->front().p_value - p) > slack) {
        return std::format("Tukey p {} and F p {}", t->front().p_value, p);
    }
    return holds(std::abs(d->front().p_value - p) <= slack, "Dunnett p differs");
}

auto p_values() -> fuzz::Domain<Values> {
    return fuzz::vectors_of(fuzz::mixed(fuzz::reals(0, 1), fuzz::magnitudes(-12, 0), 0.3), 1, 10);
}

auto adjustments_ordered(const Values& p) -> fuzz::Verdict {
    using enum PAdjust;
    const auto bonf = adjust_p_values(p, bonferroni);
    const auto h = adjust_p_values(p, holm);
    const auto hb = adjust_p_values(p, hochberg);
    const auto bh = adjust_p_values(p, benjamini_hochberg);
    const auto by = adjust_p_values(p, benjamini_yekutieli);
    if (!bonf || !h || !hb || !bh || !by) {
        return "refused";
    }
    for (std::size_t i = 0; i < p.size(); ++i) {
        const double e = 1e-12;
        if ((*bonf)[i] + e < (*h)[i] || (*h)[i] + e < (*hb)[i] || (*hb)[i] + e < (*bh)[i] ||
            (*by)[i] + e < (*bh)[i] || (*bh)[i] + e < p[i]) {
            return "the procedures are out of order";
        }
        for (std::size_t j = 0; j < p.size(); ++j) {
            if (p[i] <= p[j] && ((*h)[i] > (*h)[j] + e || (*bh)[i] > (*bh)[j] + e ||
                                 (*hb)[i] > (*hb)[j] + e)) {
                return "not monotone";
            }
        }
    }
    return fuzz::pass();
}

auto range_laws(double q, std::int64_t k, double df) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(k);
    const auto sf = studentized_range_sf(q, n, df);
    const auto cdf = studentized_range_cdf(q, n, df);
    const auto further = studentized_range_sf(q * 1.1, n, df);
    const auto wider = studentized_range_sf(q, n + 1, df);
    if (!sf || !cdf || !further || !wider) {
        return "refused";
    }
    if (std::abs(*sf + *cdf - 1.0) > 1e-9) {
        return std::format("sf + cdf = {}", *sf + *cdf);
    }
    // At least the tail of one pair, at most the sum over all pairs.
    const auto pair = student_t_two_sided(q / std::numbers::sqrt2, df);
    if (*sf < *pair * (1.0 - 1e-8) || *sf > *pair * double(k * (k - 1) / 2) * (1.0 + 1e-8)) {
        return std::format("sf {} outside the pair bounds of {}", *sf, *pair);
    }
    return holds(*further <= *sf * (1 + 1e-9) && *wider >= *sf * (1 - 1e-9), "not monotone");
}

// The range of two values is sqrt(2) |T|.
auto range_of_two(double q, double df) -> fuzz::Verdict {
    return fuzz::agree(studentized_range_sf(q, 2, df),
                       student_t_two_sided(q / std::numbers::sqrt2, df), 1e-9);
}
// The gamma family with the log link has a concave likelihood: responses of any size have a fit.
auto gamma_always_fits(const Points& p) -> fuzz::Verdict {
    const auto fit = fit_glm(p.design(), p.y, {.family = GlmFamily::gamma, .link = GlmLink::log});
    if (!fit) {
        return fit == std::unexpected(MathError::not_converged) ? fuzz::Verdict{"did not converge"}
                                                                : fuzz::skip();
    }
    double score = 0.0;
    double size = 0.0;
    for (std::size_t i = 0; i < p.y.size(); ++i) {
        score += p.y[i] / fit->fitted[i] - 1.0;
        size += p.y[i] / fit->fitted[i] + 1.0;
    }
    return holds(std::abs(score) <= 1e-7 * size, "the score does not vanish");
}
// A negative binomial with a large shape is a Poisson: the difference is of order y^2 / shape.
auto large_shape_is_poisson(const Points& p, double shape) -> fuzz::Verdict {
    const auto a = fit_glm(p.design(), p.y, {.family = GlmFamily::negative_binomial,
                                             .link = GlmLink::log, .shape = shape});
    const auto b = fit_glm(p.design(), p.y, {.family = GlmFamily::poisson, .link = GlmLink::log});
    if (!a || !b) {
        return fuzz::skip();
    }
    const double tolerance = 1e4 / shape + 1e-10;
    if (auto v = fuzz::agree(a->log_likelihood, b->log_likelihood, tolerance, 1.0)) {
        return v;
    }
    return fuzz::agree(a->deviance, b->deviance, tolerance, 1.0);
}

auto range_quantile_inverts(double p, std::int64_t k, double df) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(k);
    const auto q = studentized_range_quantile(p, n, df);
    if (!q) {
        return "refused";
    }
    return fuzz::agree(studentized_range_cdf(*q, n, df), p, 1e-9, 1.0);
}

auto balanced_types_agree(Values y) -> fuzz::Verdict {
    std::vector<TwoWayObservation> data;
    for (std::size_t i = 0; i < y.size(); ++i) {
        data.push_back({i % 2, (i / 2) % 3, y[i]});
    }
    const auto one = anova_two_way(data, SumsOfSquares::sequential);
    const auto two = anova_two_way(data, SumsOfSquares::hierarchical);
    if (!one || !two) {
        return fuzz::skip();
    }
    double total = 0.0;
    const auto mean = real_mean(y);
    for (const double v : y) {
        total += (v - *mean) * (v - *mean);
    }
    double sum = 0.0;
    for (std::size_t r = 0; r < 4; ++r) {
        sum += one->rows[r].sum_squares;
        if (std::abs(one->rows[r].sum_squares - two->rows[r].sum_squares) > 1e-8 * sized(total)) {
            return "types I and II differ on balanced data";
        }
    }
    return holds(std::abs(sum - total) <= 1e-8 * sized(total), "sums of squares do not add up");
}

// Permuting the conditions changes nothing.
auto repeated_is_symmetric(Values y) -> fuzz::Verdict {
    RealMatrix a(4, 3);
    RealMatrix b(4, 3);
    auto it = y.begin();
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            a.set(i, j, *it++);
        }
        for (std::size_t j = 0; j < 3; ++j) {
            b.set(i, j, a.at(i, 2 - j));
        }
    }
    const auto one = anova_repeated_measures(a);
    const auto two = anova_repeated_measures(b);
    if (!one || !two) {
        return fuzz::skip();
    }
    if (one->epsilon_greenhouse_geisser < 0.5 - 1e-9 || one->epsilon_greenhouse_geisser > 1.0) {
        return "epsilon outside [1/(k-1), 1]";
    }
    return fuzz::agree(one->table.rows[0].f, two->table.rows[0].f, 1e-8);
}

auto matrix_of(const Values& v, std::size_t cols) -> RealMatrix {
    RealMatrix m(v.size() / cols, cols);
    auto it = v.begin();
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (double& e : m.row(i)) {
            e = *it++;
        }
    }
    return m;
}

}  // namespace

auto main() -> int {
    const auto any_points = points(wild(), wild(), 0, 9);
    const auto real_points = points(fuzz::reals(-4, 4), fuzz::reals(-4, 4), 4, 10);
    const auto grid_points = points(small_grid(), small_grid(), 2, 10);
    const auto values = [](std::size_t lo, std::size_t hi) {
        return fuzz::vectors_of(wild(), lo, hi);
    };
    const auto ranges = fuzz::integers(2, 8);
    const auto freedom = fuzz::mapped(fuzz::integers(1, 80), [](std::int64_t v) { return double(v); });
    return fuzz::Suite("fuzz: nimblecas.regression", 200)
        .function("fit_glm", [](const Points& p, std::int64_t f, std::int64_t l) {
            return coefficients_of(fit_glm(p.design(), p.y, spec_of(f, l)));
        }, points(wild(), fuzz::mixed(counts(), wild(), 0.3), 0, 8), families(), links())
        .law("score_vanishes_counts", score_vanishes, points(small_grid(), counts(), 4, 10),
             fuzz::integers(3, 4))
        .law("score_vanishes_binary", score_vanishes, points(fuzz::reals(-3, 3), binary(), 5, 14),
             fuzz::integers(0, 2))
        .law("gamma_always_fits", gamma_always_fits,
             points(fuzz::reals(-3, 3), fuzz::magnitudes(-6, 2), 4, 10))
        .law("large_shape_is_poisson", large_shape_is_poisson,
             points(small_grid(), counts(), 4, 10), fuzz::magnitudes(6, 18))
        .law("score_vanishes_positive", score_vanishes, real_points, fuzz::integers(5, 6))
        .function("glm_separated", [](const Points& p, std::int64_t f) {
            return glm_separated(p.design(), p.y, static_cast<GlmFamily>(f));
        }, points(wild(), fuzz::mixed(binary(), wild(), 0.2), 0, 8), families())
        .law("separation_by_order", separation_by_order, points(small_grid(), binary(), 3, 9))
        .function("glm_predict", [](const Points& p, Values beta, std::int64_t l) {
            return glm_predict(p.design(), beta, static_cast<GlmLink>(l));
        }, any_points, values(0, 3), links())
        .function("anova_one_way", [](const SampleGroups& g) {
            const auto a = anova_one_way(g);
            return a ? Result<double>{a->rows.front().p_value} : make_error<double>(a.error());
        }, groups())
        .function("anova_two_way", [](const Points& p, std::int64_t type) {
            std::vector<TwoWayObservation> data;
            for (std::size_t i = 0; i < p.x.size(); ++i) {
                data.push_back({i % 2, (i / 2) % 2, p.y[i]});
            }
            const auto a = anova_two_way(data, static_cast<SumsOfSquares>(type));
            return a ? Result<double>{a->rows.front().p_value} : make_error<double>(a.error());
        }, points(wild(), wild(), 0, 12), fuzz::integers(0, 1))
        .law("balanced_types_agree", balanced_types_agree,
             fuzz::vectors_of(fuzz::reals(-4, 4), 12, 12))
        .function("anova_repeated_measures", [](const Values& v, std::int64_t cols) {
            const auto a = anova_repeated_measures(matrix_of(v, static_cast<std::size_t>(cols)));
            return a ? Result<double>{a->p_huynh_feldt} : make_error<double>(a.error());
        }, values(0, 12), fuzz::integers(1, 4))
        .law("repeated_is_symmetric", repeated_is_symmetric,
             fuzz::vectors_of(fuzz::reals(-4, 4), 12, 12))
        .function("linear_contrast", [](const SampleGroups& g, Values c) {
            // Mostly a contrast of the right length.
            if (c.size() != g.size() && !g.empty()) {
                c.resize(g.size(), 0.0);
                double sum = 0.0;
                for (std::size_t i = 1; i < c.size(); ++i) {
                    sum += c[i];
                }
                c.front() = -sum;
            }
            const auto r = linear_contrast(g, c);
            return r ? Result<double>{r->p_value_scheffe} : make_error<double>(r.error());
        }, fuzz::vectors_of(fuzz::vectors_of(wild(), 2, 5), 2, 3),
           fuzz::vectors_of(small_grid(), 0, 4))
        .law("two_groups_agree", two_groups_agree, sound_groups())
        .function("adjust_p_values", [](const Values& p, std::int64_t m) {
            return adjust_p_values(p, static_cast<PAdjust>(m));
        }, values(0, 8), fuzz::integers(0, 4))
        .law("adjustments_ordered", adjustments_ordered, p_values())
        .function("studentized_range_cdf", [](double q, std::int64_t k, double df) {
            return studentized_range_cdf(q, static_cast<std::size_t>(k), df);
        }, fuzz::any_real(), fuzz::integers(0, 12), fuzz::any_real())
        .function("studentized_range_sf", [](double q, std::int64_t k, double df) {
            return studentized_range_sf(q, static_cast<std::size_t>(k), df);
        }, fuzz::any_real(), fuzz::integers(0, 12), fuzz::any_real())
        .law("range_of_two", range_of_two, fuzz::reals(0.05, 40), fuzz::magnitudes(0, 20))
        .law("range_laws", range_laws, fuzz::reals(0.05, 12), ranges, freedom)
        .function("studentized_range_quantile", [](double p, std::int64_t k, double df) {
            return studentized_range_quantile(p, static_cast<std::size_t>(k), df);
        }, fuzz::mixed(fuzz::reals(0.01, 0.99), fuzz::any_real(), 0.2), ranges, freedom)
        .law("range_quantile_inverts", range_quantile_inverts, fuzz::reals(0.02, 0.999), ranges,
             freedom)
        .function("tukey_hsd", [](const SampleGroups& g, double c) {
            const auto r = tukey_hsd(g, c);
            return r ? Result<std::size_t>{r->size()} : make_error<std::size_t>(r.error());
        }, groups(), fuzz::mixed(fuzz::reals(0.9, 0.99), fuzz::any_real(), 0.1))
        .function("dunnett", [](const SampleGroups& g, std::int64_t control) {
            const auto r = dunnett(g, static_cast<std::size_t>(control));
            return r ? Result<std::size_t>{r->size()} : make_error<std::size_t>(r.error());
        }, groups(), fuzz::integers(0, 4))
        .function("robust_regression", [](const Points& p, std::int64_t loss, double tuning) {
            const auto r = robust_regression(p.design(), p.y, static_cast<RobustLoss>(loss),
                                             tuning);
            return r ? Result<Values>{r->coefficients} : make_error<Values>(r.error());
        }, any_points, fuzz::integers(0, 1), fuzz::mixed(fuzz::reals(-1, 5), fuzz::any_real(), 0.1))
        .law("robust_is_equivariant", robust_is_equivariant, real_points, fuzz::reals(-5, 5),
             fuzz::reals(-5, 5))
        .function("quantile_regression", [](const Points& p, double tau) {
            const auto r = quantile_regression(p.design(), p.y, tau);
            return r ? Result<Values>{r->coefficients} : make_error<Values>(r.error());
        }, any_points, fuzz::mixed(fuzz::reals(0.01, 0.99), fuzz::any_real(), 0.1))
        .law("quantile_is_optimal_with_ties", quantile_is_optimal, grid_points,
             fuzz::one_of(std::vector<double>{0.5, 0.25, 0.75, 0.1, 0.9, 0.37}))
        .law("quantile_is_optimal", quantile_is_optimal, real_points, fuzz::reals(0.02, 0.98))
        .function("least_absolute_deviations", [](const Points& p) {
            const auto r = least_absolute_deviations(p.design(), p.y);
            return r ? Result<double>{r->objective} : make_error<double>(r.error());
        }, any_points)
        .function("theil_sen", [](const Points& p) {
            const auto r = theil_sen(p.x, p.y);
            return r ? Result<double>{r->slope} : make_error<double>(r.error());
        }, any_points)
        .law("theil_sen_adds_trends", theil_sen_adds_trends, real_points, fuzz::reals(-5, 5))
        .function("elastic_net", [](const Points& p, double lambda, double alpha) {
            RealMatrix x(p.x.size(), 1);
            for (std::size_t i = 0; i < p.x.size(); ++i) {
                x.set(i, 0, p.x[i]);
            }
            const auto r = elastic_net(x, p.y, lambda, alpha);
            return r ? Result<Values>{r->coefficients} : make_error<Values>(r.error());
        }, any_points, fuzz::mixed(fuzz::reals(0.01, 3), fuzz::any_real(), 0.1),
           fuzz::mixed(fuzz::reals(0.1, 1), fuzz::any_real(), 0.1))
        .law("elastic_net_optimal", elastic_net_optimal, real_points,
             fuzz::vectors_of(fuzz::reals(-4, 4), 0, 10), fuzz::reals(0.01, 2), fuzz::reals(0.1, 1))
        .function("elastic_net_lambda_max", [](const Points& p, double alpha) {
            return elastic_net_lambda_max(p.design(), p.y, alpha);
        }, any_points, fuzz::mixed(fuzz::reals(0.1, 1), fuzz::any_real(), 0.1))
        .run();
}
