// Fuzz tests for nimblecas.multivariate (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.multivariate;
import nimblecas.statbase;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto near(double a, double b, double tolerance = 1e-7) -> bool {
    return std::abs(a - b) <= tolerance * (std::abs(b) + 1.0);
}

auto wild() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::reals(-4, 4), fuzz::any_real(), 0.02);
}
auto values(fuzz::Domain<double> d, std::size_t lo, std::size_t hi) -> fuzz::Domain<Values> {
    return fuzz::vectors_of(std::move(d), lo, hi);
}
auto flags() -> fuzz::Domain<bool> {
    return fuzz::mapped(fuzz::integers(0, 1), [](std::int64_t v) { return v == 1; });
}
auto columns() -> fuzz::Domain<std::int64_t> { return fuzz::integers(1, 3); }
// Few distinct values: ties, coincident points, singular covariances.
auto lattice() -> fuzz::Domain<double> {
    return fuzz::mapped(fuzz::integers(-3, 3), [](std::int64_t v) { return double(v); });
}
auto any_data() -> fuzz::Domain<Values> {
    return values(fuzz::mixed(wild(), lattice(), 0.4), 0, 24);
}

// The values cut into rows of p; what is left over is dropped.
auto table(const Values& v, std::int64_t p) -> RealMatrix {
    const auto cols = static_cast<std::size_t>(p);
    RealMatrix m(v.size() / cols, cols);
    auto next = v.begin();
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (double& x : m.row(i)) {
            x = *next++;
        }
    }
    return m;
}

// x A + b with A well conditioned (unit lower times diagonal).
auto transformed(const RealMatrix& x) -> RealMatrix {
    RealMatrix out(x.rows(), x.cols());
    for (std::size_t i = 0; i < x.rows(); ++i) {
        for (std::size_t j = 0; j < x.cols(); ++j) {
            double v = (2.0 + static_cast<double>(j)) * x.at(i, j) + 1.0;
            if (j + 1 < x.cols()) {
                v += 0.5 * x.at(i, j + 1);
            }
            out.set(i, j, v);
        }
    }
    return out;
}

// Smallest over largest eigenvalue of the covariance: how far laws can be tested.
auto conditioning(const RealMatrix& x) -> double {
    const auto s = covariance_summary(x);
    if (!s) {
        return 0.0;
    }
    const auto e = symmetric_eigen(s->covariance);
    if (!e || !(e->values.front() > 0.0)) {
        return 0.0;
    }
    return e->values.back() / e->values.front();
}

auto distance(const RealMatrix& x, std::size_t i, std::size_t j) -> double {
    double total = 0.0;
    for (std::size_t c = 0; c < x.cols(); ++c) {
        total = std::hypot(total, x.at(i, c) - x.at(j, c));
    }
    return total;
}

auto pca_rebuilds_covariance(const Values& v, std::int64_t p) -> fuzz::Verdict {
    const auto x = table(v, p);
    const auto pc = principal_components(x);
    const auto s = covariance_summary(x);
    if (!pc || !s) {
        return fuzz::skip();
    }
    const double scale = pc->variances.front();
    for (std::size_t a = 0; a < x.cols(); ++a) {
        for (std::size_t b = 0; b < x.cols(); ++b) {
            double cov = 0.0;
            double dot = 0.0;
            for (std::size_t j = 0; j < x.cols(); ++j) {
                cov += pc->components.at(a, j) * pc->variances[j] * pc->components.at(b, j);
                dot += pc->components.at(j, a) * pc->components.at(j, b);
            }
            if (std::abs(cov - s->covariance.at(a, b)) > 1e-9 * scale + 1e-12) {
                return "components do not rebuild the covariance";
            }
            if (std::abs(dot - (a == b ? 1.0 : 0.0)) > 1e-9) {
                return "components are not orthonormal";
            }
        }
    }
    return holds(std::ranges::is_sorted(pc->variances, std::greater{}), "order");
}

auto factors_reproduce_the_diagonal(const Values& v) -> fuzz::Verdict {
    const auto x = table(v, 3);
    const auto s = covariance_summary(x);
    if (!s) {
        return holds(!factor_analysis(x, 1), "a model without a covariance");
    }
    // One factor fits three variables exactly if each squared loading r_ab r_ac / r_bc lies between
    // 0 and 1. Where none does the search takes all of its 20000 steps to refuse: a sixteenth of
    // those tables is enough.
    const auto r = [&](std::size_t a, std::size_t b) {
        return s->covariance.at(a, b) / std::sqrt(s->covariance.at(a, a) * s->covariance.at(b, b));
    };
    const auto inside = [](double square) { return square > 0.0 && square < 1.0; };
    const bool fits = inside(r(0, 1) * r(0, 2) / r(1, 2)) && inside(r(0, 1) * r(1, 2) / r(0, 2)) &&
                      inside(r(0, 2) * r(1, 2) / r(0, 1));
    if (!fits && std::bit_cast<std::uint64_t>(r(0, 1)) % 16 != 0) {
        return fuzz::skip();
    }
    const auto f = factor_analysis(x, 1);
    if (!f) {
        return fuzz::skip();
    }
    // With three variables and one factor the model is saturated: R is reproduced exactly.
    for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t b = 0; b < 3; ++b) {
            const double wanted = r(a, b);
            const double model = f->loadings.at(a, 0) * f->loadings.at(b, 0) +
                                 (a == b ? f->uniquenesses[a] : 0.0);
            if (std::abs(model - wanted) > 1e-5) {
                return std::format("model {} against correlation {}", model, wanted);
            }
        }
    }
    return holds(f->discrepancy < 1e-8, "a saturated model has no discrepancy");
}

auto varimax_keeps_communalities(const Values& v) -> fuzz::Verdict {
    const auto a = table(v, 3);
    const auto b = varimax(a);
    if (!b) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t k = 0; k <= i; ++k) {
            double before = 0.0;
            double after = 0.0;
            for (std::size_t j = 0; j < 3; ++j) {
                before += a.at(i, j) * a.at(k, j);
                after += b->at(i, j) * b->at(k, j);
            }
            if (!near(after, before)) {
                return "not a rotation";
            }
        }
    }
    return fuzz::pass();
}

// With one response the canonical correlation is the multiple correlation of least squares.
auto canonical_is_multiple_correlation(const Values& v) -> fuzz::Verdict {
    const auto all = table(v, 3);
    if (all.rows() < 5 || !(conditioning(all) > 1e-4)) {
        return fuzz::skip();
    }
    RealMatrix x(all.rows(), 2);
    RealMatrix y(all.rows(), 1);
    for (std::size_t i = 0; i < all.rows(); ++i) {
        x.set(i, 0, all.at(i, 0));
        x.set(i, 1, all.at(i, 1));
        y.set(i, 0, all.at(i, 2));
    }
    const auto c = canonical_correlation(x, y);
    const auto fit = householder_least_squares(with_intercept(x), y.column(0));
    if (!c || !fit) {
        return fuzz::skip();
    }
    const double total = *real_variance(y.column(0)) * static_cast<double>(all.rows() - 1);
    const double r = std::sqrt(std::max(0.0, 1.0 - fit->residual_sum_squares / total));
    if (!near(c->correlations.front(), r, 1e-6)) {
        return std::format("{} instead of {}", c->correlations.front(), r);
    }
    const auto swapped = canonical_correlation(y, transformed(x));
    return holds(swapped && near(swapped->correlations.front(), r, 1e-6),
                 "changes under an affine map");
}

auto discriminant_is_affine_invariant(const Values& v, bool quadratic) -> fuzz::Verdict {
    const auto x = table(v, 2);
    if (x.rows() < 7 || !(conditioning(x) > 1e-3)) {
        return fuzz::skip();
    }
    std::vector<std::size_t> labels;
    for (std::size_t i = 0; i < x.rows(); ++i) {
        labels.push_back(i % 2);
    }
    const auto kind = quadratic ? DiscriminantKind::quadratic : DiscriminantKind::linear;
    const auto a = fit_discriminant(x, labels, kind);
    const auto moved = transformed(x);
    const auto b = fit_discriminant(moved, labels, kind);
    if (!a || !b) {
        return fuzz::skip();
    }
    const auto spread = [](const DiscriminantModel& m) {
        double worst = 0.0;
        for (const auto& p : m.precisions) {
            worst = std::max(worst, p.at(0, 0) + p.at(1, 1));
        }
        return worst;
    };
    if (spread(*a) > 1e3) {
        return fuzz::skip();
    }
    const auto pa = classify_discriminant(*a, x);
    const auto pb = classify_discriminant(*b, moved);
    if (!pa || !pb) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < x.rows(); ++i) {
        const double p0 = pa->probabilities.at(i, 0);
        if (!near(p0 + pa->probabilities.at(i, 1), 1.0) ||
            !near(pb->probabilities.at(i, 0), p0, 1e-6)) {
            return "probabilities differ after an affine map";
        }
    }
    return fuzz::pass();
}

// Two groups: Hotelling's test is the pooled t test for one variable, and every MANOVA
// statistic is a function of T^2.
auto two_groups_agree(const Values& a, const Values& b, std::int64_t p) -> fuzz::Verdict {
    const auto x = table(a, p);
    const auto y = table(b, p);
    if (x.rows() < 4 || y.rows() < 4 || !(conditioning(x) > 1e-3)) {
        return fuzz::skip();
    }
    const auto t = hotelling_two_sample(x, y);
    const auto m = manova({x, y});
    if (!t || !m || t->t_square > 1e6) {
        return fuzz::skip();
    }
    const double df = static_cast<double>(x.rows() + y.rows() - 2);
    if (!near(m->hotelling_lawley.statistic, t->t_square / df) ||
        !near(m->wilks.statistic, 1.0 / (1.0 + t->t_square / df))) {
        return "MANOVA and T^2 disagree";
    }
    for (const auto& test : {m->wilks, m->pillai, m->hotelling_lawley, m->roy}) {
        if (!near(test.p_value, t->p_value)) {
            return "p-values differ";
        }
    }
    const auto moved = hotelling_two_sample(transformed(x), transformed(y));
    return holds(moved && near(moved->t_square, t->t_square, 1e-6), "not affine invariant");
}

// Data on a grid can be moved and scaled by powers of 2 without rounding.
auto tests_ignore_the_level(const std::vector<std::int64_t>& a, const std::vector<std::int64_t>& b,
                            std::int64_t exponent) -> fuzz::Verdict {
    const auto on_grid = [](const std::vector<std::int64_t>& v, double level) {
        Values out;
        for (const std::int64_t k : v) {
            out.push_back(static_cast<double>(k) / 8.0 + level);
        }
        return table(out, 2);
    };
    const double level = std::ldexp(1.0, static_cast<int>(exponent));
    const auto t = hotelling_two_sample(on_grid(a, 0.0), on_grid(b, 0.0));
    const auto u = hotelling_two_sample(on_grid(a, level), on_grid(b, level));
    const auto s = covariance_summary(on_grid(a, 0.0));
    const auto r = covariance_summary(on_grid(a, level));
    if (!t || !s || t->t_square > 1e6) {
        return fuzz::skip();
    }
    if (!u || !near(u->t_square, t->t_square)) {
        return "T^2 depends on the level";
    }
    return holds(r && near(r->covariance.at(0, 1), s->covariance.at(0, 1)),
                 "the covariance depends on the level");
}

// y = x + d e with e apart from x: 1 - r^2 is the residual share, which has d^2 as its order.
auto near_perfect_correlation(const Values& v, std::int64_t exponent) -> fuzz::Verdict {
    const auto e = table(v, 2);
    if (e.rows() < 5 || !(conditioning(e) > 1e-2)) {
        return fuzz::skip();
    }
    const double d = std::ldexp(1.0, -static_cast<int>(exponent));
    RealMatrix x(e.rows(), 1);
    RealMatrix y(e.rows(), 1);
    RealMatrix offset(e.rows(), 1);
    for (std::size_t i = 0; i < e.rows(); ++i) {
        x.set(i, 0, e.at(i, 0));
        y.set(i, 0, e.at(i, 0) + d * e.at(i, 1));
        offset.set(i, 0, y.at(i, 0) - x.at(i, 0));  // exact, near the rounded y
    }
    const auto c = canonical_correlation(x, y);
    const auto fit = householder_least_squares(with_intercept(x), offset.column(0));
    const auto total = real_variance(y.column(0));
    if (!c || !fit || !total) {
        return "no value";
    }
    const double share =
        fit->residual_sum_squares / (*total * static_cast<double>(e.rows() - 1));
    return fuzz::agree(c->wilks_lambda.front() / share, 1.0, 1e-3);
}

auto one_sample_at_the_mean(const Values& a, std::int64_t p) -> fuzz::Verdict {
    const auto x = table(a, p);
    const auto s = covariance_summary(x);
    if (!s || !(conditioning(x) > 1e-6)) {
        return fuzz::skip();
    }
    const auto t = hotelling_one_sample(x, s->means);
    if (!t) {
        return fuzz::skip();
    }
    return holds(std::abs(t->t_square) < 1e-9 && near(t->p_value, 1.0), "T^2 at the mean");
}

auto kmeans_is_a_fixed_point(const Values& v, std::int64_t p, std::int64_t k, std::uint64_t seed)
    -> fuzz::Verdict {
    const auto x = table(v, p);
    const auto r = k_means(x, static_cast<std::size_t>(k), seed, 3);
    if (!r) {
        return fuzz::skip();
    }
    double inertia = 0.0;
    for (std::size_t i = 0; i < x.rows(); ++i) {
        const auto squared = [&](std::size_t c) {
            double total = 0.0;
            for (std::size_t j = 0; j < x.cols(); ++j) {
                total += std::pow(x.at(i, j) - r->centers.at(c, j), 2);
            }
            return total;
        };
        const double own = squared(r->labels[i]);
        inertia += own;
        for (std::size_t c = 0; c < r->centers.rows(); ++c) {
            if (squared(c) < own * (1.0 - 1e-9) - 1e-12) {
                return "a point has a nearer center";
            }
        }
    }
    for (std::size_t c = 0; c < r->centers.rows(); ++c) {
        for (std::size_t j = 0; j < x.cols(); ++j) {
            double sum = 0.0;
            double count = 0.0;
            for (std::size_t i = 0; i < x.rows(); ++i) {
                if (r->labels[i] == c) {
                    sum += x.at(i, j);
                    count += 1.0;
                }
            }
            if (count == 0.0 || std::abs(sum / count - r->centers.at(c, j)) >
                                    1e-9 * (std::abs(sum / count) + 1.0)) {
                return "a center is not the mean of its cluster";
            }
        }
    }
    return holds(near(r->inertia, inertia, 1e-9), "inertia");
}

// Single linkage merges at the edge lengths of a minimum spanning tree.
auto single_linkage_is_spanning_tree(const Values& v, std::int64_t p) -> fuzz::Verdict {
    const auto x = table(v, p);
    const auto merges = hierarchical_clustering(x, Linkage::single);
    if (!merges) {
        return fuzz::skip();
    }
    const std::size_t n = x.rows();
    Values reach(n, std::numeric_limits<double>::infinity());
    std::vector<bool> in(n, false);
    reach[0] = 0.0;
    Values edges;
    for (std::size_t step = 0; step < n; ++step) {
        std::size_t best = n;
        for (std::size_t i = 0; i < n; ++i) {
            if (!in[i] && (best == n || reach[i] < reach[best])) {
                best = i;
            }
        }
        in[best] = true;
        if (step > 0) {
            edges.push_back(reach[best]);
        }
        for (std::size_t i = 0; i < n; ++i) {
            reach[i] = std::min(reach[i], distance(x, best, i));
        }
    }
    std::ranges::sort(edges);
    for (std::size_t i = 0; i < edges.size(); ++i) {
        if (!near((*merges)[i].distance, edges[i])) {
            return "merge heights are not the tree's edges";
        }
    }
    return fuzz::pass();
}

// Every linkage against its definition on the two merged sets.
auto linkage_matches_definition(const Values& v, std::int64_t which) -> fuzz::Verdict {
    const auto x = table(v, 2);
    const auto linkage = static_cast<Linkage>(which);
    const auto merges = hierarchical_clustering(x, linkage);
    if (!merges || linkage == Linkage::weighted || linkage == Linkage::median) {
        return fuzz::skip();
    }
    std::vector<std::vector<std::size_t>> sets;
    for (std::size_t i = 0; i < x.rows(); ++i) {
        sets.push_back({i});
    }
    for (const auto& m : *merges) {
        const auto& a = sets[m.first];
        const auto& b = sets[m.second];
        double least = std::numeric_limits<double>::infinity();
        double most = 0.0;
        double sum = 0.0;
        for (const std::size_t i : a) {
            for (const std::size_t j : b) {
                const double d = distance(x, i, j);
                least = std::min(least, d);
                most = std::max(most, d);
                sum += d;
            }
        }
        const double na = static_cast<double>(a.size());
        const double nb = static_cast<double>(b.size());
        double gap = 0.0;  // between the centroids
        for (std::size_t c = 0; c < x.cols(); ++c) {
            double ca = 0.0;
            double cb = 0.0;
            for (const std::size_t i : a) {
                ca += x.at(i, c) / na;
            }
            for (const std::size_t j : b) {
                cb += x.at(j, c) / nb;
            }
            gap = std::hypot(gap, ca - cb);
        }
        const double expected =
            linkage == Linkage::single     ? least
            : linkage == Linkage::complete ? most
            : linkage == Linkage::average  ? sum / (na * nb)
            : linkage == Linkage::centroid ? gap
                                           : std::sqrt(2.0 * na * nb / (na + nb)) * gap;
        if (std::abs(m.distance - expected) > 1e-6 * (expected + 1.0) || m.size != a.size() + b.size()) {
            return std::format("merge at {} instead of {}", m.distance, expected);
        }
        auto joined = a;
        joined.insert(joined.end(), b.begin(), b.end());
        sets.push_back(std::move(joined));
    }
    return fuzz::pass();
}

auto cut_gives_k_clusters(const Values& v, std::int64_t which, std::int64_t k) -> fuzz::Verdict {
    const auto merges = hierarchical_clustering(table(v, 2), static_cast<Linkage>(which));
    if (!merges || static_cast<std::size_t>(k) > merges->size() + 1) {
        return fuzz::skip();
    }
    const auto labels = cut_dendrogram(*merges, static_cast<std::size_t>(k));
    if (!labels) {
        return "refused its own dendrogram";
    }
    const std::set<std::size_t> distinct(labels->begin(), labels->end());
    return holds(distinct.size() == static_cast<std::size_t>(k) &&
                     *distinct.rbegin() + 1 == distinct.size() && labels->front() == 0,
                 "wrong labels");
}

auto mixture_is_stationary(const Values& v, std::int64_t k, std::uint64_t seed) -> fuzz::Verdict {
    const auto x = table(v, 1);
    const auto g = gaussian_mixture(x, static_cast<std::size_t>(k), seed, 1);
    if (!g) {
        return fuzz::skip();
    }
    // The reported likelihood is that of the reported parameters.
    double ll = 0.0;
    for (std::size_t i = 0; i < x.rows(); ++i) {
        double density = 0.0;
        for (std::size_t c = 0; c < g->weights.size(); ++c) {
            const double var = g->covariances[c].at(0, 0);
            const double d = x.at(i, 0) - g->means.at(c, 0);
            density += g->weights[c] * std::exp(-0.5 * d * d / var) /
                       std::sqrt(2.0 * std::numbers::pi * var);
        }
        if (!(density > 1e-300)) {
            return fuzz::skip();
        }
        ll += std::log(density);
    }
    const double total = std::accumulate(g->weights.begin(), g->weights.end(), 0.0);
    if (!near(total, 1.0) || !near(g->log_likelihood, ll, 1e-7)) {
        return std::format("likelihood {} against {}", g->log_likelihood, ll);
    }
    // The overall mean is kept by every EM step.
    double mixed = 0.0;
    for (std::size_t c = 0; c < g->weights.size(); ++c) {
        mixed += g->weights[c] * g->means.at(c, 0);
    }
    return holds(near(mixed, *real_mean(x.column(0))), "mean not kept");
}

auto dbscan_matches_definition(const Values& v, std::int64_t p, double eps, std::int64_t least)
    -> fuzz::Verdict {
    const auto x = table(v, p);
    const auto r = dbscan(x, eps, static_cast<std::size_t>(least));
    if (!r) {
        return fuzz::skip();
    }
    const std::size_t n = x.rows();
    const auto close = [&](std::size_t i, std::size_t j) {
        double total = 0.0;
        for (std::size_t c = 0; c < x.cols(); ++c) {
            total += std::pow(x.at(i, c) - x.at(j, c), 2);
        }
        return total <= eps * eps;
    };
    std::vector<bool> core(n, false);
    for (std::size_t i = 0; i < n; ++i) {
        std::int64_t count = 0;
        for (std::size_t j = 0; j < n; ++j) {
            count += close(i, j) ? 1 : 0;
        }
        core[i] = count >= least;
    }
    for (std::size_t i = 0; i < n; ++i) {
        bool reached = false;
        bool own = false;
        for (std::size_t j = 0; j < n; ++j) {
            if (core[j] && close(i, j)) {
                reached = true;
                own = own || (*r)[j] == (*r)[i];
                if (core[i] && (*r)[j] != (*r)[i]) {
                    return "neighbouring core points in different clusters";
                }
            }
        }
        if (reached != ((*r)[i] >= 0) || (reached && !own)) {
            return "noise or border wrong";
        }
    }
    // As many clusters as connected components of the core graph.
    std::vector<std::size_t> root(n);
    std::iota(root.begin(), root.end(), std::size_t{0});
    const auto find = [&](std::size_t i) {
        while (root[i] != i) {
            i = root[i];
        }
        return i;
    };
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (core[i] && core[j] && close(i, j)) {
                root[find(i)] = find(j);
            }
        }
    }
    std::set<std::size_t> components;
    int highest = -1;
    for (std::size_t i = 0; i < n; ++i) {
        if (core[i]) {
            components.insert(find(i));
        }
        highest = std::max(highest, (*r)[i]);
    }
    return holds(components.size() == static_cast<std::size_t>(highest + 1), "cluster count");
}

auto silhouette_is_bounded_and_invariant(const Values& v, std::int64_t k) -> fuzz::Verdict {
    const auto x = table(v, 2);
    std::vector<int> labels;
    std::vector<int> renamed;
    for (std::size_t i = 0; i < x.rows(); ++i) {
        labels.push_back(static_cast<int>(i % static_cast<std::size_t>(k)));
        renamed.push_back(static_cast<int>(k) - labels.back());
    }
    const auto a = silhouette(x, labels);
    const auto b = silhouette(x, renamed);
    if (!a || !b) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < a->values.size(); ++i) {
        if (!(std::abs(a->values[i]) <= 1.0 + 1e-12) || !near(a->values[i], b->values[i])) {
            return "out of range or depends on the names";
        }
    }
    return fuzz::pass();
}

auto scaling_recovers_distances(const Values& v) -> fuzz::Verdict {
    const auto x = table(v, 2);
    if (x.rows() < 3 || !(conditioning(x) > 1e-4)) {
        return fuzz::skip();
    }
    RealMatrix d(x.rows(), x.rows());
    for (std::size_t i = 0; i < x.rows(); ++i) {
        for (std::size_t j = 0; j < x.rows(); ++j) {
            d.set(i, j, distance(x, i, j));
        }
    }
    const auto s = classical_scaling(d, 2);
    if (!s) {
        return "refused distances of points in the plane";
    }
    for (std::size_t i = 0; i < x.rows(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (!near(distance(s->coordinates, i, j), d.at(i, j), 1e-6)) {
                return "distance not recovered";
            }
        }
    }
    return holds(s->stress < 1e-6, "stress");
}

}  // namespace

auto main() -> int {
    const auto k = fuzz::integers(0, 4);
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1000),
                                    [](std::int64_t v) { return std::uint64_t(v); });
    const auto plain = values(fuzz::reals(-4, 4), 8, 30);
    const auto points = values(fuzz::mixed(fuzz::reals(-4, 4), lattice(), 0.5), 4, 24);
    const auto linkages = fuzz::integers(0, 6);
    return fuzz::Suite("nimblecas.multivariate")
        .function("covariance_summary", [](const Values& v, std::int64_t p, std::int64_t d) {
            return covariance_summary(table(v, p), static_cast<std::size_t>(d)).has_value();
        }, any_data(), columns(), fuzz::integers(0, 2))
        .function("principal_components", [](const Values& v, std::int64_t p, bool s) {
            return principal_components(table(v, p), s).has_value();
        }, any_data(), columns(), flags())
        .function("factor_analysis", [](const Values& v, std::int64_t p, std::int64_t f, bool r) {
            return factor_analysis(table(v, p), static_cast<std::size_t>(f), r).has_value();
        }, any_data(), fuzz::integers(1, 4), k, flags())
        .function("varimax", [](const Values& v, std::int64_t p) {
            return varimax(table(v, p)).has_value();
        }, any_data(), columns())
        .function("canonical_correlation",
                  [](const Values& a, const Values& b, std::int64_t p, std::int64_t q) {
                      return canonical_correlation(table(a, p), table(b, q)).has_value();
                  }, any_data(), any_data(), columns(), columns())
        .function("fit_discriminant",
                  [](const Values& v, std::int64_t p, std::int64_t n, bool q, const Values& prior) {
                      const auto x = table(v, p);
                      std::vector<std::size_t> labels;
                      for (std::size_t i = 0; i < x.rows(); ++i) {
                          labels.push_back(i % static_cast<std::size_t>(n + 1));
                      }
                      return fit_discriminant(x, labels,
                                              q ? DiscriminantKind::quadratic
                                                : DiscriminantKind::linear, prior).has_value();
                  }, any_data(), columns(), k, flags(), values(wild(), 0, 3))
        .function("classify_discriminant",
                  [](const Values& v, const Values& w, std::int64_t p, bool q) {
                      const auto x = table(v, p);
                      std::vector<std::size_t> labels;
                      for (std::size_t i = 0; i < x.rows(); ++i) {
                          labels.push_back(i % 2);
                      }
                      const auto model = fit_discriminant(
                          x, labels, q ? DiscriminantKind::quadratic : DiscriminantKind::linear);
                      return model && classify_discriminant(*model, table(w, p)).has_value();
                  }, any_data(), any_data(), columns(), flags())
        .function("hotelling_one_sample", [](const Values& v, std::int64_t p, const Values& m) {
            return hotelling_one_sample(table(v, p), m).has_value();
        }, any_data(), columns(), values(wild(), 0, 3))
        .function("hotelling_two_sample", [](const Values& a, const Values& b, std::int64_t p) {
            return hotelling_two_sample(table(a, p), table(b, p)).has_value();
        }, any_data(), any_data(), columns())
        .function("manova", [](const Values& a, const Values& b, const Values& c, std::int64_t p) {
            return manova({table(a, p), table(b, p), table(c, p)}).has_value();
        }, any_data(), any_data(), any_data(), columns())
        .function("k_means", [](const Values& v, std::int64_t p, std::int64_t n, std::uint64_t s) {
            return k_means(table(v, p), static_cast<std::size_t>(n), s, 2).has_value();
        }, any_data(), columns(), k, seeds)
        .function("hierarchical_clustering",
                  [](const Values& v, std::int64_t p, std::int64_t which) {
                      return hierarchical_clustering(table(v, p), static_cast<Linkage>(which))
                          .has_value();
                  }, any_data(), columns(), linkages)
        .function("cut_dendrogram",
                  [](const Values& v, std::int64_t n, std::int64_t a, std::int64_t b) {
                      std::vector<ClusterMerge> merges;
                      for (std::size_t i = 0; i + 1 < v.size() && i < 4; ++i) {
                          merges.push_back({static_cast<std::size_t>(a) + i,
                                            static_cast<std::size_t>(b) + i, v[i], 2});
                      }
                      return cut_dendrogram(merges, static_cast<std::size_t>(n)).has_value();
                  }, any_data(), k, k, k)
        .function("gaussian_mixture",
                  [](const Values& v, std::int64_t p, std::int64_t n, std::uint64_t s) {
                      return gaussian_mixture(table(v, p), static_cast<std::size_t>(n), s, 1)
                          .has_value();
                  }, any_data(), columns(), k, seeds)
        .function("dbscan", [](const Values& v, std::int64_t p, double eps, std::int64_t m) {
            return dbscan(table(v, p), eps, static_cast<std::size_t>(m)).has_value();
        }, any_data(), columns(), wild(), k)
        .function("silhouette", [](const Values& v, std::int64_t p, std::int64_t m) {
            const auto x = table(v, p);
            std::vector<int> labels;
            for (std::size_t i = 0; i < x.rows(); ++i) {
                labels.push_back(static_cast<int>(i % 4) - static_cast<int>(m));
            }
            return silhouette(x, labels).has_value();
        }, any_data(), columns(), k)
        .function("classical_scaling", [](const Values& v, std::int64_t n, std::int64_t d) {
            const auto size = static_cast<std::size_t>(n);
            RealMatrix m(size, size);
            auto next = v.begin();
            for (std::size_t i = 1; i < size && next != v.end(); ++i) {
                for (std::size_t j = 0; j < i && next != v.end(); ++j) {
                    const double value = std::abs(*next++);
                    m.set(i, j, value);
                    m.set(j, i, value);
                }
            }
            return classical_scaling(m, static_cast<std::size_t>(d)).has_value();
        }, any_data(), fuzz::integers(0, 7), k)
        .law("pca_rebuilds_covariance", pca_rebuilds_covariance, any_data(), columns())
        .law("factors_reproduce_the_diagonal", factors_reproduce_the_diagonal, plain)
        .law("varimax_keeps_communalities", varimax_keeps_communalities, plain)
        .law("canonical_is_multiple_correlation", canonical_is_multiple_correlation, plain)
        .law("discriminant_is_affine_invariant", discriminant_is_affine_invariant, plain,
             flags())
        .law("two_groups_agree", two_groups_agree, plain, plain, columns())
        .law("tests_ignore_the_level", tests_ignore_the_level,
             fuzz::vectors_of(fuzz::integers(-40, 40), 8, 30),
             fuzz::vectors_of(fuzz::integers(-40, 40), 8, 30), fuzz::integers(20, 46))
        .law("near_perfect_correlation", near_perfect_correlation, plain, fuzz::integers(4, 34))
        .law("one_sample_at_the_mean", one_sample_at_the_mean, plain, columns())
        .law("kmeans_is_a_fixed_point", kmeans_is_a_fixed_point, points, columns(),
             fuzz::integers(1, 4), seeds)
        .law("single_linkage_is_spanning_tree", single_linkage_is_spanning_tree, points, columns())
        .law("linkage_matches_definition", linkage_matches_definition, points, linkages)
        .law("cut_gives_k_clusters", cut_gives_k_clusters, points, linkages, fuzz::integers(1, 5))
        .law("mixture_is_stationary", mixture_is_stationary, points, fuzz::integers(1, 2), seeds)
        .law("dbscan_matches_definition", dbscan_matches_definition, points, columns(),
             fuzz::reals(0.3, 4), fuzz::integers(1, 4))
        .law("silhouette_is_bounded_and_invariant", silhouette_is_bounded_and_invariant, points,
             fuzz::integers(2, 4))
        .law("scaling_recovers_distances", scaling_recovers_distances, plain)
        .run();
}
