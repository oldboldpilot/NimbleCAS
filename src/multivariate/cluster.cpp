// Clustering, mixtures, silhouettes and scaling.
// @author Olumuyiwa Oluwasanmi
module nimblecas.multivariate;

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

[[nodiscard]] auto squared_distance(std::span<const double> a, std::span<const double> b)
    -> double {
    double total = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        total += (a[i] - b[i]) * (a[i] - b[i]);
    }
    return total;
}

[[nodiscard]] auto usable(const RealMatrix& data) -> bool {
    return data.rows() > 0 && data.cols() > 0 && data.finite();
}

struct Lloyd {
    std::vector<std::size_t> labels;
    RealMatrix centers;
    double inertia{};
    int iterations{};
};

// k-means++ seeding: each further center is drawn with probability proportional to the squared
// distance from the nearest one.
[[nodiscard]] auto seed_centers(const RealMatrix& data, std::size_t k, Rng& rng) -> RealMatrix {
    const std::size_t n = data.rows();
    RealMatrix centers(k, data.cols());
    Values nearest(n, std::numeric_limits<double>::infinity());
    auto chosen = std::min(static_cast<std::size_t>(rng.next_unit() * static_cast<double>(n)),
                           n - 1);
    for (std::size_t c = 0; c < k; ++c) {
        std::ranges::copy(data.row(chosen), centers.row(c).begin());
        double total = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            nearest[i] = std::min(nearest[i], squared_distance(data.row(i), centers.row(c)));
            total += nearest[i];
        }
        double target = rng.next_unit() * total;
        chosen = 0;
        while (chosen + 1 < n && (target >= nearest[chosen] || nearest[chosen] == 0.0)) {
            target -= nearest[chosen];
            ++chosen;
        }
    }
    return centers;
}

[[nodiscard]] auto lloyd(const RealMatrix& data, RealMatrix centers) -> Lloyd {
    const std::size_t n = data.rows();
    const std::size_t k = centers.rows();
    Lloyd out{std::vector<std::size_t>(n, k), std::move(centers), 0.0, 0};
    Values distance(n);
    for (int iteration = 1; iteration <= 1000; ++iteration) {
        out.iterations = iteration;
        bool changed = false;
        std::vector<std::size_t> size(k, 0);
        for (std::size_t i = 0; i < n; ++i) {
            std::size_t best = 0;
            double least = std::numeric_limits<double>::infinity();
            for (std::size_t c = 0; c < k; ++c) {
                const double d = squared_distance(data.row(i), out.centers.row(c));
                if (d < least) {
                    least = d;
                    best = c;
                }
            }
            changed = changed || best != out.labels[i];
            out.labels[i] = best;
            distance[i] = least;
            ++size[best];
        }
        // An empty cluster takes the point farthest from its center.
        for (std::size_t c = 0; c < k; ++c) {
            if (size[c] != 0) {
                continue;
            }
            std::size_t far = n;
            for (std::size_t i = 0; i < n; ++i) {
                if (size[out.labels[i]] > 1 && (far == n || distance[i] > distance[far])) {
                    far = i;
                }
            }
            if (far < n) {
                --size[out.labels[far]];
                out.labels[far] = c;
                distance[far] = 0.0;
                size[c] = 1;
                changed = true;
            }
        }
        if (!changed) {
            break;
        }
        for (std::size_t c = 0; c < k; ++c) {
            std::ranges::fill(out.centers.row(c), 0.0);
        }
        for (std::size_t i = 0; i < n; ++i) {
            const auto center = out.centers.row(out.labels[i]);
            const auto row = data.row(i);
            const double share = 1.0 / static_cast<double>(size[out.labels[i]]);
            for (std::size_t j = 0; j < center.size(); ++j) {
                center[j] += share * row[j];
            }
        }
    }
    out.inertia = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        out.inertia += squared_distance(data.row(i), out.centers.row(out.labels[i]));
    }
    return out;
}

[[nodiscard]] auto distinct_rows(const RealMatrix& data) -> std::size_t {
    std::set<Values> seen;
    for (std::size_t i = 0; i < data.rows(); ++i) {
        const auto row = data.row(i);
        seen.emplace(row.begin(), row.end());
    }
    return seen.size();
}

struct Mixture {
    Values weights;
    RealMatrix means;
    std::vector<RealMatrix> covariances;
    RealMatrix responsibilities;
    double log_likelihood{};
    int iterations{};
};

// The M step from responsibilities; false when a component has collapsed.
[[nodiscard]] auto maximize_step(const RealMatrix& data, Mixture& m, std::span<const double> floor)
    -> bool {
    const std::size_t n = data.rows();
    const std::size_t p = data.cols();
    for (std::size_t c = 0; c < m.weights.size(); ++c) {
        double total = 0.0;
        const auto mean = m.means.row(c);
        std::ranges::fill(mean, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            total += m.responsibilities.at(i, c);
        }
        if (!(total > static_cast<double>(p) + 1e-8)) {
            return false;
        }
        for (std::size_t i = 0; i < n; ++i) {
            const double share = m.responsibilities.at(i, c) / total;
            const auto row = data.row(i);
            for (std::size_t j = 0; j < p; ++j) {
                mean[j] += share * row[j];
            }
        }
        RealMatrix s(p, p);
        Values d(p);
        for (std::size_t i = 0; i < n; ++i) {
            const double share = m.responsibilities.at(i, c) / total;
            for (std::size_t j = 0; j < p; ++j) {
                d[j] = data.at(i, j) - mean[j];
            }
            for (std::size_t a = 0; a < p; ++a) {
                const auto row = s.row(a);
                for (std::size_t b = 0; b < p; ++b) {
                    row[b] += share * d[a] * d[b];
                }
            }
        }
        // The likelihood is unbounded as a covariance shrinks to a point or a plane.
        for (std::size_t j = 0; j < p; ++j) {
            if (!(s.at(j, j) > floor[j])) {
                return false;
            }
        }
        m.weights[c] = total / static_cast<double>(n);
        m.covariances[c] = std::move(s);
    }
    return true;
}

// The E step: responsibilities and log likelihood.
[[nodiscard]] auto expect_step(const RealMatrix& data, Mixture& m) -> bool {
    const std::size_t n = data.rows();
    const std::size_t p = data.cols();
    const std::size_t k = m.weights.size();
    std::vector<RealMatrix> factors;
    Values constant(k);
    for (std::size_t c = 0; c < k; ++c) {
        auto l = spd_cholesky(m.covariances[c]);
        if (!l) {
            return false;
        }
        double half_log_determinant = 0.0;
        for (std::size_t j = 0; j < p; ++j) {
            half_log_determinant += std::log(l->at(j, j));
        }
        constant[c] = std::log(m.weights[c]) - half_log_determinant -
                      0.5 * static_cast<double>(p) * std::log(2.0 * std::numbers::pi);
        factors.push_back(std::move(*l));
    }
    m.log_likelihood = 0.0;
    Values z(p);
    Values score(k);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t c = 0; c < k; ++c) {
            double square = 0.0;
            for (std::size_t a = 0; a < p; ++a) {
                const auto row = factors[c].row(a);
                double s = data.at(i, a) - m.means.at(c, a);
                for (std::size_t b = 0; b < a; ++b) {
                    s -= row[b] * z[b];
                }
                z[a] = s / row[a];
                square += z[a] * z[a];
            }
            score[c] = constant[c] - 0.5 * square;
        }
        const double top = std::ranges::max(score);
        double total = 0.0;
        for (const double s : score) {
            total += std::exp(s - top);
        }
        for (std::size_t c = 0; c < k; ++c) {
            m.responsibilities.set(i, c, std::exp(score[c] - top) / total);
        }
        m.log_likelihood += top + std::log(total);
    }
    return std::isfinite(m.log_likelihood);
}

[[nodiscard]] auto euclidean_distances(const RealMatrix& data) -> RealMatrix {
    RealMatrix d(data.rows(), data.rows());
    for (std::size_t i = 0; i < data.rows(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            const double v = std::sqrt(squared_distance(data.row(i), data.row(j)));
            d.set(i, j, v);
            d.set(j, i, v);
        }
    }
    return d;
}

}  // namespace

auto k_means(const RealMatrix& data, std::size_t k, std::uint64_t seed, std::size_t restarts)
    -> Result<KMeansResult> {
    if (!usable(data) || k == 0 || restarts == 0 || restarts > 1000 || k > distinct_rows(data)) {
        return make_error<KMeansResult>(MathError::domain_error);
    }
    const Rng base = Rng::seeded(seed);
    Lloyd best;
    best.inertia = std::numeric_limits<double>::infinity();
    for (std::size_t r = 0; r < restarts; ++r) {
        Rng rng = base.split(r);
        Lloyd run = lloyd(data, seed_centers(data, k, rng));
        if (run.inertia < best.inertia) {
            best = std::move(run);
        }
    }
    if (!std::isfinite(best.inertia) || !best.centers.finite()) {
        return make_error<KMeansResult>(MathError::overflow);
    }
    return KMeansResult{std::move(best.labels), std::move(best.centers), best.inertia,
                        best.iterations};
}

auto hierarchical_clustering(const RealMatrix& data, Linkage linkage)
    -> Result<std::vector<ClusterMerge>> {
    using Out = std::vector<ClusterMerge>;
    const std::size_t n = data.rows();
    if (!usable(data) || n < 2 || n > 2000) {
        return make_error<Out>(MathError::domain_error);
    }
    RealMatrix d = euclidean_distances(data);
    if (!d.finite()) {
        return make_error<Out>(MathError::overflow);
    }
    // The geometric linkages update squared distances.
    const bool squared = linkage == Linkage::centroid || linkage == Linkage::median ||
                         linkage == Linkage::ward;
    std::vector<std::size_t> active(n);
    std::iota(active.begin(), active.end(), std::size_t{0});
    std::vector<std::size_t> id = active;
    std::vector<double> size(n, 1.0);
    // The nearest later cluster of each slot, to avoid rescanning every pair.
    std::vector<std::size_t> nearest(n, n);
    Values reach(n, std::numeric_limits<double>::infinity());
    const auto rescan = [&](std::size_t a) {
        nearest[a] = n;
        reach[a] = std::numeric_limits<double>::infinity();
        for (const std::size_t b : active) {
            if (b > a && d.at(a, b) < reach[a]) {
                reach[a] = d.at(a, b);
                nearest[a] = b;
            }
        }
    };
    for (const std::size_t a : active) {
        rescan(a);
    }
    Out out;
    for (std::size_t step = 0; step + 1 < n; ++step) {
        std::size_t x = n;
        for (const std::size_t a : active) {
            if (nearest[a] < n && (x == n || reach[a] < reach[x])) {
                x = a;
            }
        }
        const std::size_t y = nearest[x];
        const double between = d.at(x, y);
        const double sx = size[x];
        const double sy = size[y];
        out.push_back({std::min(id[x], id[y]), std::max(id[x], id[y]), between,
                       static_cast<std::size_t>(sx + sy)});
        std::erase(active, y);
        for (const std::size_t other : active) {
            if (other == x) {
                continue;
            }
            const double a = d.at(x, other);
            const double b = d.at(y, other);
            const double so = size[other];
            double value = 0.0;
            if (squared) {
                const double aa = a * a;
                const double bb = b * b;
                const double cc = between * between;
                if (linkage == Linkage::ward) {
                    value = ((sx + so) * aa + (sy + so) * bb - so * cc) / (sx + sy + so);
                } else if (linkage == Linkage::centroid) {
                    value = (sx * aa + sy * bb) / (sx + sy) - sx * sy * cc /
                                                                  ((sx + sy) * (sx + sy));
                } else {
                    value = 0.5 * (aa + bb) - 0.25 * cc;
                }
                value = std::sqrt(std::max(value, 0.0));
            } else if (linkage == Linkage::single) {
                value = std::min(a, b);
            } else if (linkage == Linkage::complete) {
                value = std::max(a, b);
            } else if (linkage == Linkage::average) {
                value = (sx * a + sy * b) / (sx + sy);
            } else {
                value = 0.5 * (a + b);
            }
            d.set(x, other, value);
            d.set(other, x, value);
        }
        size[x] = sx + sy;
        id[x] = n + step;
        rescan(x);
        for (const std::size_t a : active) {
            if (a == x) {
                continue;
            }
            if (nearest[a] == x || nearest[a] == y) {
                rescan(a);
            } else if (a < x && d.at(a, x) < reach[a]) {
                reach[a] = d.at(a, x);
                nearest[a] = x;
            }
        }
    }
    return out;
}

auto cut_dendrogram(std::span<const ClusterMerge> merges, std::size_t k)
    -> Result<std::vector<std::size_t>> {
    using Out = std::vector<std::size_t>;
    const std::size_t n = merges.size() + 1;
    if (k == 0 || k > n) {
        return make_error<Out>(MathError::domain_error);
    }
    // Every cluster must be merged exactly once, after it exists.
    std::vector<std::size_t> parent(2 * n - 1);
    std::iota(parent.begin(), parent.end(), std::size_t{0});
    std::vector<bool> used(2 * n - 1, false);
    for (std::size_t step = 0; step < merges.size(); ++step) {
        const std::size_t made = n + step;
        for (const std::size_t child : {merges[step].first, merges[step].second}) {
            if (child >= made || used[child]) {
                return make_error<Out>(MathError::domain_error);
            }
            used[child] = true;
            if (step < n - k) {
                parent[child] = made;
            }
        }
    }
    Out labels;
    std::map<std::size_t, std::size_t> number;
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t root = i;
        while (parent[root] != root) {
            root = parent[root];
        }
        labels.push_back(number.emplace(root, number.size()).first->second);
    }
    return labels;
}

auto gaussian_mixture(const RealMatrix& data, std::size_t k, std::uint64_t seed,
                      std::size_t restarts) -> Result<GaussianMixture> {
    using Out = GaussianMixture;
    const std::size_t n = data.rows();
    const std::size_t p = data.cols();
    if (!usable(data) || k == 0 || k > 100 || restarts == 0 || restarts > 100 ||
        n <= k * (p + 1) || k > distinct_rows(data)) {
        return make_error<Out>(MathError::domain_error);
    }
    return covariance_summary(data).and_then([&](const auto& overall) -> Result<Out> {
        Values floor(p);
        for (std::size_t j = 0; j < p; ++j) {
            floor[j] = 1e-10 * overall.covariance.at(j, j);
        }
        const Rng base = Rng::seeded(seed);
        std::optional<Mixture> best;
        bool ran_out = false;
        for (std::size_t r = 0; r < restarts; ++r) {
            Rng rng = base.split(r);
            const Lloyd start = lloyd(data, seed_centers(data, k, rng));
            Mixture m{Values(k, 0.0), RealMatrix(k, p), std::vector<RealMatrix>(k), RealMatrix(n, k)};
            for (std::size_t i = 0; i < n; ++i) {
                m.responsibilities.set(i, start.labels[i], 1.0);
            }
            if (!maximize_step(data, m, floor) || !expect_step(data, m)) {
                continue;
            }
            for (int iteration = 1; iteration <= 5000; ++iteration) {
                const double previous = m.log_likelihood;
                if (!maximize_step(data, m, floor) || !expect_step(data, m)) {
                    break;
                }
                m.iterations = iteration;
                if (m.log_likelihood - previous <= 1e-11 * (std::abs(previous) + 1.0)) {
                    if (!best || m.log_likelihood > best->log_likelihood) {
                        best = m;
                    }
                    break;
                }
                ran_out = ran_out || iteration == 5000;
            }
        }
        if (!best) {
            return make_error<Out>(ran_out ? MathError::not_converged : MathError::undefined_value);
        }
        const double dk = static_cast<double>(k);
        const double dp = static_cast<double>(p);
        const double parameters = dk - 1.0 + dk * dp + dk * dp * (dp + 1.0) / 2.0;
        Out out{best->weights, best->means, best->covariances, best->responsibilities,
                best->log_likelihood, 0.0, 0.0, best->iterations};
        out.aic = -2.0 * out.log_likelihood + 2.0 * parameters;
        out.bic = -2.0 * out.log_likelihood + parameters * std::log(static_cast<double>(n));
        return std::move(out);
    });
}

auto dbscan(const RealMatrix& data, double eps, std::size_t min_points)
    -> Result<std::vector<int>> {
    using Out = std::vector<int>;
    const std::size_t n = data.rows();
    if (!usable(data) || n > 20000 || !(eps > 0.0 && std::isfinite(eps)) || min_points == 0) {
        return make_error<Out>(MathError::domain_error);
    }
    // In units of a power of 2 near eps no square under- or overflows where it matters.
    const int unit = -std::ilogb(eps);
    const double reach = std::ldexp(eps, unit);
    const auto near = [&](std::size_t i, std::size_t j) {
        double total = 0.0;
        for (const auto& [a, b] : std::views::zip(data.row(i), data.row(j))) {
            const double d = std::ldexp(a - b, unit);
            total += d * d;
        }
        return total <= reach * reach;
    };
    const auto neighbours = [&](std::size_t i) {
        std::vector<std::size_t> out;
        for (std::size_t j = 0; j < n; ++j) {
            if (near(i, j)) {
                out.push_back(j);
            }
        }
        return out;
    };
    constexpr int unvisited = -2;
    Out labels(n, unvisited);
    std::vector<bool> queued(n, false);
    int cluster = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (labels[i] != unvisited) {
            continue;
        }
        std::vector<std::size_t> queue = neighbours(i);
        if (queue.size() < min_points) {
            labels[i] = -1;
            continue;
        }
        labels[i] = cluster;
        for (const std::size_t j : queue) {
            queued.at(j) = true;
        }
        for (std::size_t head = 0; head < queue.size(); ++head) {
            const std::size_t j = queue[head];
            if (labels[j] == -1) {
                labels[j] = cluster;  // a border point
            }
            if (labels[j] != unvisited) {
                continue;
            }
            labels[j] = cluster;
            const auto more = neighbours(j);
            if (more.size() >= min_points) {
                for (const std::size_t next : more) {
                    if (!queued.at(next)) {
                        queued.at(next) = true;
                        queue.push_back(next);
                    }
                }
            }
        }
        ++cluster;
    }
    return labels;
}

auto silhouette(const RealMatrix& data, std::span<const int> labels) -> Result<Silhouette> {
    const std::size_t n = data.rows();
    if (!usable(data) || n > 20000 || labels.size() != n) {
        return make_error<Silhouette>(MathError::domain_error);
    }
    std::map<int, std::size_t> size;
    for (const int l : labels) {
        if (l >= 0) {
            ++size[l];
        }
    }
    if (size.size() < 2) {
        return make_error<Silhouette>(MathError::domain_error);
    }
    Silhouette out;
    std::map<int, double> sum;
    for (std::size_t i = 0; i < n; ++i) {
        if (labels[i] < 0) {
            continue;
        }
        sum.clear();
        for (std::size_t j = 0; j < n; ++j) {
            if (j != i && labels[j] >= 0) {
                sum[labels[j]] += std::sqrt(squared_distance(data.row(i), data.row(j)));
            }
        }
        double value = 0.0;
        if (size[labels[i]] > 1) {
            const double inside = sum[labels[i]] / static_cast<double>(size[labels[i]] - 1);
            double outside = std::numeric_limits<double>::infinity();
            for (const auto& [label, count] : size) {
                if (label != labels[i]) {
                    outside = std::min(outside, sum[label] / static_cast<double>(count));
                }
            }
            const double larger = std::max(inside, outside);
            value = larger > 0.0 ? (outside - inside) / larger : 0.0;
        }
        if (!std::isfinite(value)) {
            return make_error<Silhouette>(MathError::overflow);
        }
        out.values.push_back(value);
        out.mean += value;
    }
    out.mean /= static_cast<double>(out.values.size());
    return out;
}

auto classical_scaling(const RealMatrix& distances, std::size_t dimensions) -> Result<Scaling> {
    const std::size_t n = distances.rows();
    const auto bad = [] { return make_error<Scaling>(MathError::domain_error); };
    if (n < 2 || n > 1000 || distances.cols() != n || dimensions == 0 || dimensions >= n ||
        !distances.finite()) {
        return bad();
    }
    double largest = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const double v = distances.at(i, j);
            if (v < 0.0 || (i == j && v != 0.0) || v != distances.at(j, i)) {
                return bad();
            }
            largest = std::max(largest, v);
        }
    }
    // B = -1/2 J D^2 J
    RealMatrix b(n, n);
    Values row_mean(n, 0.0);
    double grand = 0.0;
    const double dn = static_cast<double>(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (const double v : distances.row(i)) {
            row_mean[i] += v * v / dn;
        }
        grand += row_mean[i] / dn;
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const double v = distances.at(i, j);
            b.set(i, j, -0.5 * (v * v - row_mean[i] - row_mean[j] + grand));
        }
    }
    return symmetric_eigen(b).and_then([&](const auto& e) -> Result<Scaling> {
        Scaling out;
        out.eigenvalues = e.values;
        out.coordinates = RealMatrix(n, dimensions);
        for (std::size_t j = 0; j < dimensions; ++j) {
            if (!(e.values[j] > 1e-12 * largest * largest)) {
                return bad();
            }
            const double size = std::sqrt(e.values[j]);
            for (std::size_t i = 0; i < n; ++i) {
                out.coordinates.set(i, j, size * e.vectors.at(i, j));
            }
        }
        const RealMatrix fitted = euclidean_distances(out.coordinates);
        double miss = 0.0;
        double total = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                miss += std::pow(fitted.at(i, j) - distances.at(i, j), 2);
                total += std::pow(fitted.at(i, j), 2);
            }
        }
        out.stress = std::sqrt(miss / total);
        if (!std::isfinite(out.stress)) {
            return make_error<Scaling>(MathError::overflow);
        }
        return std::move(out);
    });
}

}  // namespace nimblecas
