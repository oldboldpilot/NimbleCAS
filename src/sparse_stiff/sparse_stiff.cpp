// An implicit Runge-Kutta method with one sparse matrix for all stages.
// @author Olumuyiwa Oluwasanmi

module nimblecas.sparse_stiff;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.odesolve;
import nimblecas.sparse_newton;
import nimblecas.sparse_solvers;
import nimblecas.stationary;

namespace nimblecas {

namespace {

using Vector = std::vector<double>;

constexpr double kGamma = 0.25;
constexpr std::size_t kStages = 6;
// The rows of the tableau below the diagonal, for the stages 2 to 6. The last one has the weights of the result.
constexpr std::array<std::array<double, kStages>, kStages - 1> kTableau{{
    {1.0 / 4.0},
    {8611.0 / 62500.0, -1743.0 / 31250.0},
    {5012029.0 / 34652500.0, -654441.0 / 2922500.0, 174375.0 / 388108.0},
    {15267082809.0 / 155376265600.0, -71443401.0 / 120774400.0, 730878875.0 / 902184768.0, 2285395.0 / 8070912.0},
    {82889.0 / 524892.0, 0.0, 15625.0 / 83664.0, 69875.0 / 102672.0, -2260.0 / 8211.0},
}};
constexpr std::array<double, kStages - 1> kNodes{1.0 / 2.0, 83.0 / 250.0, 31.0 / 50.0, 17.0 / 20.0, 1.0};
// The weights of order 4 less those of order 3.
constexpr std::array<double, kStages> kError{31666707.0 / 9881966720.0, 0.0, -256875.0 / 105007616.0, -2768025.0 / 128864768.0, 169839.0 / 3864644.0, -5247.0 / 225920.0};

auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
// y += factor x
auto add(Vector& y, double factor, std::span<const double> x) -> void {
    for (auto [a, b] : std::views::zip(y, x)) {
        a += factor * b;
    }
}

class Integrator {
public:
    Integrator(const OdeRhs& f, SparseJacobian differences, const SparseStiffOptions& options)
        : f_(f), differences_(std::move(differences)), options_(options) {}

    OdeStatistics statistics;

    [[nodiscard]] auto norm(std::span<const double> v, std::span<const double> y) const -> double {
        double sum = 0.0;
        for (const auto [a, b] : std::views::zip(v, y)) {
            const double part = a / (options_.absolute + options_.relative * std::abs(b));
            sum += part * part;
        }
        return std::sqrt(sum / static_cast<double>(v.size()));
    }
    // M y' at (t, y).
    auto slope(double t, std::span<const double> y) -> Result<Vector> {
        Vector k(y.size());
        ++statistics.evaluations;
        return f_(t, y, k).and_then([&]() -> Result<Vector> { return finite(k) ? Result<Vector>{std::move(k)} : make_error<Vector>(MathError::domain_error); });
    }
    auto refresh(double t, const Vector& y) -> Result<void> {
        ++statistics.jacobians;
        fresh_ = true;
        lu_.reset();
        const auto by_differences = [&] {
            // From f itself: the slopes of the stages are only as good as the solution of their equations.
            return slope(t, y).and_then([&](const Vector& fx) {
                return differences_.evaluate([&](std::span<const double> x, std::span<double> to) { return f_(t, x, to); }, y, fx, std::max(1e-3, options_.absolute / std::max(options_.relative, 1e-12)));
            });
        };
        auto j = options_.jacobian ? options_.jacobian(t, y) : by_differences();
        statistics.evaluations += options_.jacobian ? 0 : differences_.groups();
        return std::move(j).and_then([&](auto j) -> Result<void> {
            if (j.rows.size() != y.size()) {
                return make_error<void>(MathError::domain_error);
            }
            jacobian_ = std::move(j);
            return {};
        });
    }
    // M v
    [[nodiscard]] auto weighed(const Vector& v) const -> Vector {
        if (options_.mass.rows.empty()) {
            return v;
        }
        Vector out;
        for (const auto& row : options_.mass.rows) {
            out.push_back(std::ranges::fold_left(row, 0.0, [&](double sum, const SparseRows::Entry& e) { return sum + e.value * v[e.column]; }));
        }
        return out;
    }
    // y' at the start, where f0 = M y'. `length` is that of the whole time, with its sign.
    auto derivative(double t, double length, const Vector& y, const Vector& f0) -> Result<Vector> {
        if (options_.mass.rows.empty()) {
            return f0;
        }
        const auto direct = SparseLu::factorize(options_.mass).and_then([&](const SparseLu& lu) { return lu.solve(f0); });
        if (direct && finite(*direct)) {
            return direct;
        }
        // M is singular. (M - h J) k = f + h df/dt is a step of Euler's method with k = y' + O(h): the rows
        // without a derivative give J y' = -df/dt. Two values of h take away the first power of h.
        const double h = 1e-6 * length;
        return slope(t + 1e-2 * h, y).and_then([&](Vector change) {
            add(change, -1.0, f0);
            const auto with = [&](double step) {
                return factorize(step / kGamma).and_then([&] {
                    Vector right = f0;
                    add(right, step / (1e-2 * h), change);
                    return lu_->solve(right);
                });
            };
            return zip_results(with(h), with(0.5 * h));
        }).and_then(unpacked([&](const Vector& whole, Vector half) -> Result<Vector> {
            // What is left of h y' as h goes to 0 is how far y is from the equations without a derivative.
            Vector gap(y.size(), 0.0);
            add(gap, h, half);
            add(gap, -h, whole);
            for (double& v : half) {
                v *= 2.0;
            }
            add(half, -1.0, whole);
            lu_.reset();
            return finite(half) && norm(gap, y) <= 1.0 ? Result<Vector>{std::move(half)} : make_error<Vector>(MathError::domain_error);
        }));
    }
    [[nodiscard]] auto fresh() const -> bool { return fresh_; }
    auto aged() -> void { fresh_ = false; }

    struct Trial {
        Vector y;
        Vector slope;      // at y
        double error = 0.0;  // at most 1 for a step to be accepted
        bool slow = false;   // the matrix does not serve any more
    };
    // Nothing when a stage has no solution within reach.
    auto step(double t, double h, const Vector& y, const Vector& k0) -> Result<std::optional<Trial>> {
        return ((!lu_ || std::abs(h / matrix_step_ - 1.0) > 0.2) ? factorize(h) : Result<void>{}).and_then([&]() -> Result<std::optional<Trial>> {
            // The matrix belongs to another step nearby: this makes up for most of it.
            const double relaxation = 2.0 / (1.0 + h / matrix_step_);
            std::vector<Vector> k{k0};
            Trial trial;
            for (const auto& [row, node] : std::views::zip(kTableau, kNodes)) {
                Vector base = y;
                for (const auto& [a, slope_before] : std::views::zip(row, k)) {
                    add(base, h * a, slope_before);
                }
                Vector z = base;
                add(z, h * kGamma, k.back());
                double before = 0.0;
                bool solved = false;
                for (int round = 0; round < 8 && !solved; ++round) {
                    const auto value = slope(t + node * h, z);
                    if (!value) {
                        return std::nullopt;
                    }
                    Vector apart = base;
                    add(apart, -1.0, z);
                    Vector miss = weighed(apart);
                    add(miss, h * kGamma, *value);
                    auto change = lu_->solve(miss);
                    if (!change || !finite(*change)) {
                        return std::nullopt;
                    }
                    add(z, relaxation, *change);
                    const double size = norm(*change, y);
                    const double rate = round == 0 ? 0.0 : size / before;
                    if (round > 0 && rate >= 0.9) {
                        return std::nullopt;
                    }
                    trial.slow = trial.slow || rate > 0.4;
                    solved = size == 0.0 || (round > 0 ? size * rate / (1.0 - rate) <= 0.01 : size <= 1e-4);
                    before = size;
                }
                if (!solved) {
                    return std::nullopt;
                }
                Vector next = z;
                add(next, -1.0, base);
                for (double& v : next) {
                    v /= h * kGamma;
                }
                k.push_back(std::move(next));
                trial.y = std::move(z);
            }
            Vector error(y.size());
            for (const auto& [weight, slope_there] : std::views::zip(kError, k)) {
                add(error, h * weight, slope_there);
            }
            // Filtered by the matrix, so that very stiff components do not count beyond their error.
            const auto filtered = lu_->solve(weighed(error));
            if (!filtered || !finite(trial.y)) {
                return std::nullopt;
            }
            Vector size = y;
            std::ranges::transform(size, trial.y, size.begin(), [](double a, double b) { return std::max(std::abs(a), std::abs(b)); });
            trial.error = norm(*filtered, size);
            trial.slope = std::move(k.back());
            return std::move(trial);
        });
    }

private:
    auto factorize(double h) -> Result<void> {
        ++statistics.factorizations;
        matrix_step_ = h;
        const auto keep = [&](SparseLu lu) { lu_ = std::move(lu); };
        if (!options_.mass.rows.empty()) {
            return add_rows(-h * kGamma, jacobian_, 1.0, options_.mass, jacobian_.rows.size()).and_then([](const SparseRows& m) { return SparseLu::factorize(m); }).transform(keep);
        }
        SparseRows m = jacobian_;
        for (const auto [i, row] : m.rows | std::views::enumerate) {
            const auto diagonal = static_cast<std::size_t>(i);
            for (auto& entry : row) {
                entry.value *= -h * kGamma;
            }
            const auto place = std::ranges::lower_bound(row, diagonal, {}, &SparseRows::Entry::column);
            if (place != row.end() && place->column == diagonal) {
                place->value += 1.0;
            } else {
                row.insert(place, {diagonal, 1.0});
            }
        }
        return SparseLu::factorize(m).transform(keep);
    }

    const OdeRhs& f_;
    SparseJacobian differences_;
    const SparseStiffOptions& options_;
    SparseRows jacobian_;
    std::optional<SparseLu> lu_;
    double matrix_step_ = 0.0;
    bool fresh_ = false;
};

auto ordered(std::span<const double> times) -> bool {
    return times.size() >= 2 && finite(times) &&
           (std::ranges::adjacent_find(times, std::greater_equal{}) == times.end() || std::ranges::adjacent_find(times, std::less_equal{}) == times.end());
}

}  // namespace

auto solve_sparse_stiff(const OdeRhs& f, std::span<const double> times, std::span<const double> y0, const SparsityPattern& pattern,
                        const SparseStiffOptions& options) -> Result<SparseStiffSolution> {
    using Failure = std::unexpected<MathError>;
    if (!ordered(times) || y0.empty() || !finite(y0) || pattern.size() != y0.size() || !(options.relative >= 0.0 && options.relative < 1.0) ||
        !(options.absolute > 0.0 && std::isfinite(options.absolute)) || !(options.initial_step >= 0.0) || !(options.max_step >= 0.0)) {
        return Failure{MathError::domain_error};
    }
    auto differences = SparseJacobian::make(pattern, y0.size());
    if (!differences) {
        return Failure{differences.error()};
    }
    const auto& mass = options.mass.rows;
    const auto inside = [&](const SparseRows::Entry& e) { return e.column < y0.size() && std::isfinite(e.value); };
    if (!mass.empty() && (mass.size() != y0.size() || !std::ranges::all_of(mass, [&](const auto& row) { return std::ranges::all_of(row, inside); }))) {
        return Failure{MathError::domain_error};
    }
    Integrator integrator(f, std::move(*differences), options);
    double t = times.front();
    const double end = times.back();
    const double direction = end > t ? 1.0 : -1.0;
    Vector y(y0.begin(), y0.end());
    auto first = integrator.slope(t, y);
    if (!first) {
        return Failure{first.error()};
    }
    if (const auto done = integrator.refresh(t, y); !done) {
        return Failure{done.error()};
    }
    auto began = integrator.derivative(t, end - t, y, *first);
    if (!began) {
        return Failure{began.error()};
    }
    Vector k = std::move(*began);
    SparseStiffSolution solution{.states = {y}, .statistics = {}};
    auto wanted = times.subspan(1);
    const double most = options.max_step > 0.0 ? options.max_step : std::abs(end - t);
    double size = options.initial_step > 0.0 ? options.initial_step : 0.01 / std::max(integrator.norm(k, y), 0.01 / most);
    std::size_t attempts = 0;
    bool grows = true;  // not right after a rejection
    std::optional<Result<SparseStiffSolution>> decided;
    return try_repeat([&] { return !decided && !wanted.empty(); }, [&]() -> Result<void> {
        if (++attempts > options.max_steps) {
            decided = Failure{MathError::not_converged};
            return {};
        }
        // The steps end at every time asked for: between them only the states at the ends are controlled.
        size = std::min(size, most);
        const double planned = size;
        const double left = std::abs(wanted.front() - t);
        if (left < 1.1 * size) {
            size = left;
        }
        if (!(size > 16.0 * std::numeric_limits<double>::epsilon() * std::abs(t))) {
            decided = Failure{MathError::not_converged};
            return {};
        }
        const double h = direction * size;
        const auto tried = integrator.step(t, h, y, k);
        if (!tried) {
            decided = Failure{tried.error()};
            return {};
        }
        const auto& trial = *tried;
        if (!trial || !(trial->error <= 1.0)) {
            ++integrator.statistics.rejected;
            if (!trial && !integrator.fresh()) {
                if (const auto done = integrator.refresh(t, y); !done) {
                    decided = Failure{done.error()};
                    return {};
                }
                return {};
            }
            size *= trial && std::isfinite(trial->error) ? std::clamp(0.9 * std::pow(trial->error, -0.25), 0.1, 0.9) : 0.25;
            grows = false;
            return {};
        }
        ++integrator.statistics.steps;
        t += h;
        if (size == left) {
            t = wanted.front();
            solution.states.push_back(trial->y);
            wanted = wanted.subspan(1);
        }
        y = trial->y;
        k = trial->slope;
        integrator.aged();
        if (trial->slow && !wanted.empty()) {
            if (const auto done = integrator.refresh(t, y); !done) {
                decided = Failure{done.error()};
                return {};
            }
        }
        // A step a little longer is not worth another factorization.
        const double factor = trial->error > 0.0 ? 0.9 * std::pow(trial->error, -0.25) : 5.0;
        size *= factor < 1.0 ? std::max(factor, 0.3) : factor > 1.2 && grows ? std::min(factor, 5.0) : 1.0;
        size = std::max(size, factor < 1.0 ? 0.0 : planned);
        grows = true;
        return {};
    }).and_then([&]() -> Result<SparseStiffSolution> {
        if (decided) {
            return *std::move(decided);
        }
        solution.statistics = integrator.statistics;
        return std::move(solution);
    });
}

}  // namespace nimblecas
