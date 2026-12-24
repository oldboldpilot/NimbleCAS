// NimbleCAS metaheuristics on boxes of real space.
// @author Olumuyiwa Oluwasanmi

module nimblecas.metaheuristics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.portable_math;
import nimblecas.rng;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas {
namespace {

constexpr double kForbidden = std::numeric_limits<double>::infinity();

using Point = std::vector<double>;

struct Placed {
    Point point;
    double cost{kForbidden};
};

// The problem, and the best point seen in it.
class Arena {
public:
    Arena(const RealCost& cost, std::span<const RealInterval> box) : cost_(cost), box_(box) {}

    [[nodiscard]] auto open(std::span<const double> start) -> Result<Placed> {
        const bool inside =
            cost_ && !box_.empty() && start.size() == box_.size() &&
            std::ranges::all_of(box_, [](const RealInterval& i) {
                return std::isfinite(i.low) && std::isfinite(i.high) && i.low <= i.high &&
                       std::isfinite(i.high - i.low);
            }) &&
            std::ranges::all_of(std::views::zip(start, box_), [](const auto& pair) {
                const auto& [x, i] = pair;
                return x >= i.low && x <= i.high;
            });
        if (!inside) {
            return std::unexpected(MathError::domain_error);
        }
        return place(Point(start.begin(), start.end())).and_then([](Placed p) -> Result<Placed> {
            return p.cost == kForbidden ? std::unexpected(MathError::domain_error)
                                        : Result<Placed>{std::move(p)};
        });
    }

    // Moves the point into the box and evaluates it.
    [[nodiscard]] auto place(Point point) -> Result<Placed> {
        for (std::size_t i = 0; i < point.size(); ++i) {
            // A step that overflowed to NaN goes to the lower end.
            point[i] = std::isnan(point[i]) ? box_[i].low
                                            : std::clamp(point[i], box_[i].low, box_[i].high);
        }
        ++evaluations_;
        const double cost = cost_(point);
        if (std::isnan(cost) || cost == -kForbidden) {
            return std::unexpected(MathError::domain_error);
        }
        Placed placed{.point = std::move(point), .cost = cost};
        if (best_.point.empty() || cost < best_.cost) {
            best_ = placed;
        }
        return placed;
    }

    [[nodiscard]] auto random(Rng& rng) const -> Point {
        Point point;
        for (const RealInterval& i : box_) {
            point.push_back(i.low + rng.next_unit() * (i.high - i.low));
        }
        return point;
    }

    // The start and random points.
    [[nodiscard]] auto populate(std::span<const double> start, std::size_t count, Rng& rng)
        -> Result<std::vector<Placed>> {
        return open(start).and_then([&](Placed first) -> Result<std::vector<Placed>> {
            std::vector<Placed> members{std::move(first)};
            return try_repeat([&] { return members.size() < count; }, [&]() -> Result<void> {
                return place(random(rng)).transform([&](Placed p) {
                    members.push_back(std::move(p));
                });
            }).and_then([&]() -> Result<std::vector<Placed>> { return std::move(members); });
        });
    }

    [[nodiscard]] auto best() const -> const Placed& { return best_; }
    [[nodiscard]] auto box() const -> std::span<const RealInterval> { return box_; }
    [[nodiscard]] auto result() const -> RealResult {
        return {.point = best_.point, .cost = best_.cost, .evaluations = evaluations_};
    }

private:
    const RealCost& cost_;
    std::span<const RealInterval> box_;
    Placed best_;
    std::uint64_t evaluations_{};
};

auto pick(Rng& rng, std::size_t count) -> std::size_t {
    return static_cast<std::size_t>(rng.next_u64() % count);
}
auto non_negative(double x) -> bool { return std::isfinite(x) && x >= 0.0; }

// --- Covariance matrix adaptation ---------------------------------------------------------

using Triangle = std::vector<std::vector<double>>;  // row i has entries 0 .. i

// The lower factor L with L L^T = c; nullopt if c is not positive definite in this precision.
auto cholesky(const Triangle& c) -> std::optional<Triangle> {
    Triangle l;
    for (std::size_t i = 0; i < c.size(); ++i) {
        std::vector<double> row;
        for (std::size_t j = 0; j <= i; ++j) {
            const std::vector<double>& other = j == i ? row : l[j];
            double sum = c[i][j];
            for (std::size_t k = 0; k < j; ++k) {
                sum -= row[k] * other[k];
            }
            if (j < i) {
                row.push_back(sum / other[j]);
            } else if (sum > 0.0 && std::isfinite(sum)) {
                row.push_back(std::sqrt(sum));
            } else {
                return std::nullopt;
            }
        }
        l.push_back(std::move(row));
    }
    return l;
}

auto identity(std::size_t n) -> Triangle {
    Triangle c;
    for (std::size_t i = 0; i < n; ++i) {
        c.emplace_back(i + 1, 0.0);
        c.back().back() = 1.0;
    }
    return c;
}

auto norm(const Point& v) -> double {
    double sum = 0.0;
    for (const double x : v) {
        sum += x * x;
    }
    return std::sqrt(sum);
}

struct Sample {
    Point z;     // standard normal
    Point y;     // z through the Cholesky factor
    double cost{};
    double outside{};  // squared distance to the box, in steps
};

// The strategy works in the unit cube, so that sides of any length count alike. Its constants are
// those of Hansen's tutorial.
class Covariance {
public:
    Covariance(Arena& arena, const CovarianceOptions& options, std::size_t samples, double log_mu)
        : arena_(arena), rng_(Rng::seeded(options.seed)), n_(arena.box().size()), samples_(samples),
          sigma_(options.step), c_(identity(n_)), factor_(c_), path_c_(n_, 0.0), path_s_(n_, 0.0) {
        const std::size_t parents = samples / 2;
        double sum = 0.0;
        double squares = 0.0;
        for (std::size_t i = 1; i <= parents; ++i) {
            const double w = log_mu - portable_log(static_cast<double>(i)).value_or(0.0);
            weights_.push_back(w);
            sum += w;
        }
        for (double& w : weights_) {
            w /= sum;
            squares += w * w;
        }
        const double n = static_cast<double>(n_);
        mu_ = 1.0 / squares;
        cc_ = (4.0 + mu_ / n) / (n + 4.0 + 2.0 * mu_ / n);
        cs_ = (mu_ + 2.0) / (n + mu_ + 5.0);
        c1_ = 2.0 / ((n + 1.3) * (n + 1.3) + mu_);
        cmu_ = std::min(1.0 - c1_, 2.0 * (mu_ - 2.0 + 1.0 / mu_) / ((n + 2.0) * (n + 2.0) + mu_));
        damping_ = 1.0 + 2.0 * std::max(0.0, std::sqrt((mu_ - 1.0) / (n + 1.0)) - 1.0) + cs_;
        expected_ = std::sqrt(n) * (1.0 - 1.0 / (4.0 * n) + 1.0 / (21.0 * n * n));
    }

    [[nodiscard]] auto run(const Placed& start, std::uint64_t generations) -> Result<void> {
        for (std::size_t i = 0; i < n_; ++i) {
            mean_.push_back(to_unit(i, start.point[i]));
        }
        std::uint64_t g = 0;
        return try_repeat([&] { return g < generations && sigma_ > 1e-14; }, [&]() -> Result<void> {
            return sample().and_then([&](std::vector<Sample> s) { return adapt(s); }).transform([&] { ++g; });
        });
    }

private:
    [[nodiscard]] auto to_unit(std::size_t i, double x) const -> double {
        const RealInterval& side = arena_.box()[i];
        return side.high > side.low ? (x - side.low) / (side.high - side.low) : 0.0;
    }

    [[nodiscard]] auto sample() -> Result<std::vector<Sample>> {
        std::vector<Sample> samples;
        return try_repeat([&] { return samples.size() < samples_; }, [&]() -> Result<void> {
            Sample s;
            Point x;
            for (std::size_t i = 0; i < n_; ++i) {
                s.z.push_back(portable_normal(rng_));
            }
            for (std::size_t i = 0; i < n_; ++i) {
                double y = 0.0;
                for (std::size_t j = 0; j <= i; ++j) {
                    y += factor_[i][j] * s.z[j];
                }
                s.y.push_back(y);
                const RealInterval& side = arena_.box()[i];
                const double u = mean_[i] + sigma_ * y;
                const double off = (u - std::clamp(u, 0.0, 1.0)) / sigma_;
                s.outside += off * off;
                x.push_back(side.low + u * (side.high - side.low));
            }
            return arena_.place(std::move(x)).transform([&](const Placed& p) {
                s.cost = p.cost;
                samples.push_back(std::move(s));
            });
        }).and_then([&]() -> Result<std::vector<Sample>> {
            // A sample outside is evaluated on the boundary, where many cost the same. Ranking it
            // behind by its distance keeps the distribution from drifting away from the box.
            std::ranges::stable_sort(samples, {}, &Sample::cost);
            const auto quartile = [&](std::size_t q) { return samples.at(samples.size() * q / 4).cost; };
            const double spread = quartile(3) - quartile(1);
            if (std::isfinite(spread)) {
                std::ranges::stable_sort(samples, {}, [&](const Sample& s) {
                    return s.cost + spread * s.outside;
                });
            }
            return std::move(samples);
        });
    }

    // The paths, the covariance and the step size, from the better half of the samples.
    [[nodiscard]] auto adapt(const std::vector<Sample>& samples)
        -> Result<void> {
        Point y(n_, 0.0);
        Point z(n_, 0.0);
        for (const auto& [w, s] : std::views::zip(weights_, samples)) {
            for (std::size_t i = 0; i < n_; ++i) {
                y[i] += w * s.y[i];
                z[i] += w * s.z[i];
            }
        }
        // z replaces C^(-1/2) y: the two differ by a rotation, which leaves the length alone.
        const double keep_s = std::sqrt(cs_ * (2.0 - cs_) * mu_);
        const double keep_c = std::sqrt(cc_ * (2.0 - cc_) * mu_);
        for (std::size_t i = 0; i < n_; ++i) {
            mean_[i] = std::clamp(mean_[i] + sigma_ * y[i], 0.0, 1.0);
            path_s_[i] = (1.0 - cs_) * path_s_[i] + keep_s * z[i];
        }
        decay_ *= (1.0 - cs_) * (1.0 - cs_);
        const double length = norm(path_s_);
        const bool steady = length / std::sqrt(1.0 - decay_) <
                            (1.4 + 2.0 / (static_cast<double>(n_) + 1.0)) * expected_;
        for (std::size_t i = 0; i < n_; ++i) {
            path_c_[i] = (1.0 - cc_) * path_c_[i] + (steady ? keep_c * y[i] : 0.0);
        }
        const double kept = 1.0 - c1_ - cmu_ + (steady ? 0.0 : c1_ * cc_ * (2.0 - cc_));
        for (std::size_t i = 0; i < n_; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                double rank_mu = 0.0;
                for (const auto& [w, s] : std::views::zip(weights_, samples)) {
                    rank_mu += w * s.y[i] * s.y[j];
                }
                c_[i][j] = kept * c_[i][j] + c1_ * path_c_[i] * path_c_[j] + cmu_ * rank_mu;
            }
        }
        // Rounding can destroy definiteness after very many steps: start the shape afresh.
        if (auto factor = cholesky(c_)) {
            factor_ = *std::move(factor);
        } else {
            c_ = identity(n_);
            factor_ = c_;
            std::ranges::fill(path_c_, 0.0);
        }
        const double growth = std::min(1.0, cs_ / damping_ * (length / expected_ - 1.0));
        return portable_exp(growth).transform([&](double factor) {
            sigma_ = std::min(sigma_ * factor, 1.0);  // wider than the box is no use
        });
    }

    Arena& arena_;
    Rng rng_;
    std::size_t n_;
    std::size_t samples_;
    double sigma_;
    double decay_{1.0};
    double mu_{};
    double cc_{};
    double cs_{};
    double c1_{};
    double cmu_{};
    double damping_{};
    double expected_{};  // length of a standard normal vector
    std::vector<double> weights_;
    Point mean_;
    Triangle c_;
    Triangle factor_;
    Point path_c_;
    Point path_s_;
};

}  // namespace

auto differential_evolution(const RealCost& cost, std::span<const RealInterval> box,
                            std::span<const double> start, const EvolutionOptions& options)
    -> Result<RealResult> {
    if (options.population < 4 || !(options.weight > 0.0 && options.weight <= 2.0) ||
        !(options.crossover >= 0.0 && options.crossover <= 1.0)) {
        return std::unexpected(MathError::domain_error);
    }
    Rng rng = Rng::seeded(options.seed);
    Arena arena(cost, box);
    return arena.populate(start, options.population, rng)
        .and_then([&](std::vector<Placed> members) -> Result<RealResult> {
            return try_for_each(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, options.generations)), [&](std::uint64_t g) -> Result<void> {
                return try_for_each(std::views::iota(0UZ, members.size()), [&](std::size_t i) -> Result<void> {
                    // Three others, all different.
                    std::vector<std::size_t> others;
                    while (others.size() < 3) {
                        const std::size_t k = pick(rng, members.size());
                        if (k != i && !std::ranges::contains(others, k)) {
                            others.push_back(k);
                        }
                    }
                    const Point& a = members[others[0]].point;
                    const Point& b = members[others[1]].point;
                    const Point& c = members[others[2]].point;
                    const std::size_t always = pick(rng, box.size());
                    Point trial = members[i].point;
                    for (std::size_t d = 0; d < trial.size(); ++d) {
                        if (rng.next_unit() < options.crossover || d == always) {
                            const double x = a[d] + options.weight * (b[d] - c[d]);
                            // Halfway to the wall that was crossed: on it, all members would come
                            // to agree, and differences of members are all that moves them.
                            trial[d] = x < box[d].low    ? 0.5 * (trial[d] + box[d].low)
                                       : x > box[d].high ? 0.5 * (trial[d] + box[d].high)
                                                         : x;
                        }
                    }
                    return arena.place(std::move(trial)).transform([&](Placed p) {
                        if (p.cost <= members[i].cost) {
                            members[i] = std::move(p);
                        }
                    });
                });
            }).and_then([&]() -> Result<RealResult> { return arena.result(); });
        });
}

auto particle_swarm(const RealCost& cost, std::span<const RealInterval> box,
                    std::span<const double> start, const SwarmOptions& options)
    -> Result<RealResult> {
    if (options.particles == 0 || !non_negative(options.inertia) || !non_negative(options.own) ||
        !non_negative(options.social)) {
        return std::unexpected(MathError::domain_error);
    }
    Rng rng = Rng::seeded(options.seed);
    Arena arena(cost, box);
    return arena.populate(start, options.particles, rng)
        .and_then([&](std::vector<Placed> own_best) -> Result<RealResult> {
            std::vector<Point> at;
            std::ranges::transform(own_best, std::back_inserter(at), &Placed::point);
            std::vector<Point> speed(at.size(), Point(box.size(), 0.0));
            return try_for_each(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, options.rounds)), [&](std::uint64_t round) -> Result<void> {
                return try_for_each(std::views::iota(0UZ, at.size()), [&](std::size_t p) -> Result<void> {
                    const Point& leader = arena.best().point;
                    for (std::size_t d = 0; d < box.size(); ++d) {
                        const double x = at[p][d];
                        const double pull = options.own * rng.next_unit() * (own_best[p].point[d] - x);
                        const double social = options.social * rng.next_unit() * (leader[d] - x);
                        const double side = box[d].high - box[d].low;
                        const double v = options.inertia * speed[p][d] + pull + social;
                        speed[p][d] = std::isfinite(v) ? std::clamp(v, -side, side) : 0.0;
                        at[p][d] = x + speed[p][d];
                    }
                    return arena.place(at[p]).transform([&](Placed placed) {
                        for (std::size_t d = 0; d < box.size(); ++d) {
                            if (placed.point[d] != at[p][d]) {
                                speed[p][d] *= -0.5;  // back from the wall, or it would stick there
                            }
                        }
                        at[p] = placed.point;
                        if (placed.cost < own_best[p].cost) {
                            own_best[p] = std::move(placed);
                        }
                    });
                });
            }).and_then([&]() -> Result<RealResult> { return arena.result(); });
        });
}

auto cma_es(const RealCost& cost, std::span<const RealInterval> box, std::span<const double> start,
            const CovarianceOptions& options) -> Result<RealResult> {
    if (box.size() > 200) {
        return std::unexpected(MathError::not_implemented);
    }
    if (!(options.step > 0.0 && options.step <= 1.0) || options.population == 1) {
        return std::unexpected(MathError::domain_error);
    }
    Arena arena(cost, box);
    return arena.open(start).and_then([&](const Placed& first) {
        return portable_log(static_cast<double>(box.size())).and_then([&](double log_n) {
            const std::size_t samples = options.population != 0
                                            ? options.population
                                            : 4 + static_cast<std::size_t>(3.0 * log_n);
            return portable_log((static_cast<double>(samples) + 1.0) / 2.0).and_then([&](double log_mu) {
                return Covariance(arena, options, samples, log_mu)
                    .run(first, options.generations)
                    .transform([&] { return arena.result(); });
            });
        });
    });
}

}  // namespace nimblecas
