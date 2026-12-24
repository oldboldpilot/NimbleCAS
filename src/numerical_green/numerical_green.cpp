// NimbleCAS numerical Green functions: panels, the linear system of the states between them, null functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.numerical_green;

import std;
import nimblecas.core;
import nimblecas.collocation;
import nimblecas.diff;
import nimblecas.eigensolve;
import nimblecas.evalnum;
import nimblecas.matrix_functions;
import nimblecas.pde_separation;
import nimblecas.quadrature;
import nimblecas.railway;
import nimblecas.symbolic;

namespace nimblecas::green {

constexpr std::size_t kDegree = 24;
constexpr std::size_t kMostFunctions = 8;
constexpr double kResolved = 1e-12;
constexpr double kGrowth = 1e4;
constexpr double kSingular = 1e11;
constexpr double kSame = 1e-12;

// Y' = A Y with Y(from) = 1, at the Chebyshev points; and V' = A V + f with V(from) = 0 if there is an f.
struct Panel {
    double from{};
    double to{};
    std::vector<ZMatrix> flow;
    std::vector<ZMatrix> load;
};
struct Mesh {
    SystemProblem problem;
    std::vector<Panel> panels;
    ZMatrix inverse;  // of the system for the states at the ends of the panels: conditions first, then one block row for each panel
    double condition{};
};
struct Curve {
    std::vector<Panel> panels;  // flow holds the columns y
};

namespace {

using std::views::iota;
auto indices(std::size_t n) { return iota(std::size_t{0}, n); }
auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto finite(const ZMatrix& m, MathError error) -> Result<ZMatrix> { return require(m.is_finite(), error).transform([&] { return m; }); }

auto nodes() -> const std::vector<double>& {
    static const std::vector<double> all = indices(kDegree + 1) | std::views::transform([](std::size_t j) { return -std::cos(std::numbers::pi * static_cast<double>(j) / kDegree); }) | std::ranges::to<std::vector<double>>();
    return all;
}
auto integration() -> const Result<DenseMatrix>& {
    static const Result<DenseMatrix> s = integration_matrix(nodes(), -1.0);
    return s;
}

// The interpolant at t.
auto interpolated(const Panel& p, const std::vector<ZMatrix>& values, double t) -> ZMatrix {
    const double x = (2.0 * t - p.from - p.to) / (p.to - p.from);
    ZMatrix sum = ZMatrix::zero(values.front().rows, values.front().cols);
    double weights = 0.0;
    double sign = 1.0;
    for (const auto& [j, pair] : std::views::enumerate(std::views::zip(nodes(), values))) {
        const auto& [node, value] = pair;
        if (x == node) {
            return value;
        }
        const double w = sign * (j == 0 || static_cast<std::size_t>(j) == kDegree ? 0.5 : 1.0) / (x - node);
        sum = sum.plus(value.scaled(w));
        weights += w;
        sign = -sign;
    }
    return sum.scaled(1.0 / weights);
}

// Whether the last Chebyshev coefficients are small against the largest value, or against a size that is given.
auto resolved(const std::vector<ZMatrix>& values, double size = 0.0) -> bool {
    double largest = size;
    for (const ZMatrix& v : values) {
        largest = std::max(largest, v.norm1());
    }
    const auto coefficient = [&](std::size_t k) {
        ZMatrix sum = ZMatrix::zero(values.front().rows, values.front().cols);
        for (const auto& [j, v] : std::views::enumerate(values)) {
            const double end = j == 0 || static_cast<std::size_t>(j) == kDegree ? 0.5 : 1.0;
            sum = sum.plus(v.scaled(end * std::cos(std::numbers::pi * static_cast<double>(k * static_cast<std::size_t>(j)) / kDegree)));
        }
        return sum.norm1() * 2.0 / kDegree;
    };
    return coefficient(kDegree) / 2.0 + coefficient(kDegree - 1) + coefficient(kDegree - 2) <= kResolved * largest;
}

// Y = 1 + h/2 S A Y at the nodes, with S the integration of the interpolant. Nothing if the panel has to be cut.
auto panel_on(const SystemProblem& problem, const std::optional<VectorOfTime>& f, double load_size, double from, double to) -> Result<std::optional<Panel>> {
    const std::size_t n = problem.dimension;
    const std::size_t count = kDegree + 1;
    const double half = (to - from) / 2.0;
    // The ends are where the functions may jump, so the points there are moved inside a little.
    const double inside = half * 1e-14;
    const auto time = [&](double x) { return x == -1.0 ? from + inside : x == 1.0 ? to - inside : from + half * (x + 1.0); };
    const auto matrices = try_transform(nodes(), [&](double x) {
        return problem.a(time(x)).and_then([&](const ZMatrix& a) { return require(a.rows == n && a.cols == n).and_then([&] { return finite(a, MathError::domain_error); }); });
    });
    const auto loads = try_transform(nodes(), [&](double x) -> Result<ComplexVector> {
        return !f ? Result<ComplexVector>{ComplexVector(n)} : f.value_or(VectorOfTime{})(time(x)).and_then([&](const ComplexVector& v) {
            return require(v.size() == n && std::ranges::all_of(v, [](ComplexDouble z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); })).transform([&] { return v; });
        });
    });
    return zip_results(matrices, loads, integration()).and_then(unpacked([&](const std::vector<ZMatrix>& a, const std::vector<ComplexVector>& load, const DenseMatrix& s) {
        ZMatrix m = ZMatrix::identity(count * n);
        ZMatrix right = ZMatrix::zero(count * n, n + 1);
        for (const std::size_t i : indices(count)) {
            for (const std::size_t j : indices(count)) {
                const ComplexDouble w = half * s(i, j);
                for (const std::size_t p : indices(n)) {
                    const std::size_t row = i * n + p;
                    for (const std::size_t q : indices(n)) {
                        const std::size_t column = j * n + q;
                        m(row, column) -= w * a[j](p, q);
                    }
                    right(row, n) += w * load[j][p];
                }
            }
            for (const std::size_t p : indices(n)) {
                const std::size_t row = i * n + p;
                right(row, p) = 1.0;
            }
        }
        return dense_solve(m, right).transform([&](const ZMatrix& x) -> std::optional<Panel> {
            Panel out{.from = from, .to = to, .flow = {}, .load = {}};
            double growth = 0.0;
            for (const std::size_t i : indices(count)) {
                ZMatrix y = ZMatrix::zero(n, n);
                ZMatrix v = ZMatrix::zero(n, 1);
                for (const std::size_t p : indices(n)) {
                    const std::size_t row = i * n + p;
                    v(p, 0) = x(row, n);
                    for (const std::size_t q : indices(n)) {
                        y(p, q) = x(row, q);
                    }
                }
                growth = std::max(growth, y.norm1());
                out.flow.push_back(std::move(y));
                out.load.push_back(std::move(v));
            }
            const bool flat = std::ranges::all_of(out.load, [](const ZMatrix& v) { return v.norm1() == 0.0; });
            const bool good = x.is_finite() && growth <= kGrowth && resolved(out.flow) && (flat || resolved(out.load, load_size));
            return good ? std::optional{std::move(out)} : std::nullopt;
        }).or_else([](MathError) { return Result<std::optional<Panel>>{std::nullopt}; });
    }));
}

// All panels, from cuts that must be ends of panels.
auto panels_between(const SystemProblem& problem, const std::optional<VectorOfTime>& f, std::vector<double> cuts) -> Result<std::vector<Panel>> {
    std::ranges::sort(cuts);
    // Those that differ by rounding only are one; the last one stays.
    const double same = kSame * (problem.to - problem.from);
    std::ranges::reverse(cuts);
    cuts.erase(std::unique(cuts.begin(), cuts.end(), [&](double kept, double next) { return kept - next <= same; }), cuts.end());
    std::ranges::reverse(cuts);
    if (cuts.front() - problem.from <= same) {
        cuts.front() = problem.from;
    }
    // About the integral of |f|, against which its small values do not count.
    const auto load_size = [&]() -> Result<double> {
        if (!f) {
            return 0.0;
        }
        const VectorOfTime load = f.value_or(VectorOfTime{});
        constexpr int kSamples = 512;
        const double step = (problem.to - problem.from) / kSamples;
        return try_fold(iota(0, kSamples), 0.0, [&](double sum, int k) {
            return load(problem.from + (k + 0.5) * step).transform([&](const ComplexVector& v) { return std::ranges::fold_left(v, sum, [&](double s, ComplexDouble z) { return s + step * std::abs(z); }); });
        });
    }();
    std::vector<std::pair<double, double>> open;
    for (const auto& [a, b] : std::views::zip(cuts, cuts | std::views::drop(1))) {
        open.emplace_back(a, b);
    }
    std::ranges::reverse(open);
    struct State {
        std::vector<std::pair<double, double>> open;  // the first one last
        std::vector<Panel> done;
    };
    const double width = 0.5 * kSame * (problem.to - problem.from);
    const std::size_t most = kMaxDenseDimension / problem.dimension - 1;
    return load_size.and_then([&](double size) { return try_while(State{.open = std::move(open), .done = {}}, [](const State& s) { return !s.open.empty(); }, [&](State s) {
               const auto [a, b] = s.open.back();
               s.open.pop_back();
               return require(b - a > width && s.done.size() + s.open.size() < most, MathError::not_converged).and_then([&] { return panel_on(problem, f, size, a, b); }).transform([&](std::optional<Panel> p) {
                   if (p) {
                       s.done.push_back(std::move(*p));
                   } else {
                       const double middle = a + (b - a) / 2.0;
                       s.open.emplace_back(middle, b);
                       s.open.emplace_back(a, middle);
                   }
                   return std::move(s);
               });
           });
           }).transform([](State s) { return std::move(s.done); });
}

auto put(ZMatrix& into, std::size_t row, std::size_t column, const ZMatrix& block) -> void {
    for (const std::size_t i : indices(block.rows)) {
        const std::size_t r = row + i;
        for (const std::size_t j : indices(block.cols)) {
            const std::size_t c = column + j;
            into(r, c) += block(i, j);
        }
    }
}
auto block_of(const ZMatrix& from, std::size_t row, std::size_t column, std::size_t rows, std::size_t cols) -> ZMatrix {
    ZMatrix out = ZMatrix::zero(rows, cols);
    for (const std::size_t i : indices(rows)) {
        const std::size_t r = row + i;
        for (const std::size_t j : indices(cols)) {
            const std::size_t c = column + j;
            out(i, j) = from(r, c);
        }
    }
    return out;
}

// Conditions first; then y(k + 1) - Y(end of k) y(k) = the load of the panel k.
auto states_matrix(const SystemProblem& problem, const std::vector<Panel>& panels) -> ZMatrix {
    const std::size_t n = problem.dimension;
    ZMatrix m = ZMatrix::zero((panels.size() + 1) * n, (panels.size() + 1) * n);
    for (const auto& [t, w] : std::views::zip(problem.points, problem.weights)) {
        const auto k = static_cast<std::size_t>(std::ranges::count_if(panels, [&](const Panel& p) { return p.to <= t + kSame * (problem.to - problem.from); }));
        put(m, 0, k * n, w);
    }
    for (const auto& [k, p] : std::views::enumerate(panels)) {
        const auto at = static_cast<std::size_t>(k) * n;
        put(m, at + n, at + n, ZMatrix::identity(n));
        put(m, at + n, at, p.flow.back().scaled(-1.0));
    }
    return m;
}

auto check(const SystemProblem& p) -> Result<void> {
    const std::size_t n = p.dimension;
    const auto inside = [&](double t) { return t >= p.from && t <= p.to; };
    const auto good_weight = [&](const ZMatrix& w) { return w.rows == n && w.cols == n && w.is_finite(); };
    return require(p.a && n >= 1 && std::isfinite(p.from) && std::isfinite(p.to) && p.from < p.to && !p.points.empty() && p.points.size() == p.weights.size() && p.points.size() <= 50 && p.breaks.size() <= 200 &&
                   std::ranges::adjacent_find(p.points, std::ranges::greater_equal{}) == p.points.end() && std::ranges::all_of(p.points, inside) && std::ranges::all_of(p.breaks, inside) && std::ranges::all_of(p.weights, good_weight));
}
auto cuts_of(const SystemProblem& p) -> std::vector<double> {
    std::vector<double> cuts{p.from, p.to};
    cuts.append_range(p.points);
    cuts.append_range(p.breaks);
    return cuts;
}

auto panel_index(const std::vector<Panel>& panels, double t) -> std::size_t {
    const auto above = static_cast<std::size_t>(std::ranges::count_if(panels, [&](const Panel& p) { return p.from <= t; }));
    return above == 0 ? 0 : above - 1;
}
// Y(to) Y(s)^-1: what a unit at s gives at the end of the panel.
auto carried(const Panel& p, const ZMatrix& to, double s) -> Result<ZMatrix> {
    return dense_solve(interpolated(p, p.flow, s).transposed(), to.transposed()).transform([](const ZMatrix& x) { return x.transposed(); });
}

// ---- Equations of order n as systems ----------------------------------------------------------------------------------------------------

auto coefficient_at(const Coefficient& c, double x) -> ComplexDouble { return c ? c(x) : ComplexDouble{}; }
auto check(const NumericalProblem& p) -> Result<void> {
    const std::size_t n = p.op.empty() ? 0 : p.op.size() - 1;
    return require(n >= 1 && n <= kMostFunctions && p.op.back() && p.conditions.size() == n && std::ranges::all_of(p.conditions, [&](const PointCondition& c) {
        return c.weights.size() == p.points.size() && std::ranges::all_of(c.weights, [&](const ComplexVector& w) { return w.size() <= n; });
    }));
}
// A rate r such that u^(k) is of the size of r^k u, from the coefficients at 33 points.
auto natural_rate(const NumericalProblem& p) -> double {
    const std::size_t n = p.op.size() - 1;
    double rate = 1.0 / (p.to - p.from);
    for (const int i : iota(0, 33)) {
        const double x = p.from + (p.to - p.from) * i / 32.0;
        const ComplexDouble leading = p.op.back()(x);
        for (const auto& [k, c] : std::views::enumerate(p.op | std::views::take(n))) {
            const double size = std::pow(std::abs(coefficient_at(c, x) / leading), 1.0 / static_cast<double>(n - static_cast<std::size_t>(k)));
            rate = std::isfinite(size) ? std::max(rate, size) : rate;
        }
    }
    return std::min(rate, 1e30);
}
auto powers_of(double rate, std::size_t n) -> std::vector<double> {
    std::vector<double> out{1.0};
    while (out.size() < n) {
        out.push_back(out.back() * rate);
    }
    return out;
}
// The unknown functions y_k = u^(k) / rate^k, k < n, as the first ones of `dimension`: y_k' = rate y_(k+1), and the last by L u = 0.
auto companion(const DifferentialOperator& op, double rate, std::size_t dimension) -> MatrixOfTime {
    return [op, rate, dimension](double x) -> Result<ZMatrix> {
        const std::size_t n = op.size() - 1;
        const ComplexDouble leading = op.back()(x);
        return require(std::abs(leading) > 0.0).transform([&] {
            ZMatrix a = ZMatrix::zero(dimension, dimension);
            for (std::size_t k = 0; k + 1 < n; ++k) {
                const std::size_t next = k + 1;
                a(k, next) = rate;
            }
            const std::size_t last = n - 1;
            const std::vector<double> powers = powers_of(rate, n);
            for (const auto& [k, c] : std::views::enumerate(op | std::views::take(n))) {
                const auto column = static_cast<std::size_t>(k);
                a(last, column) = -coefficient_at(c, x) / leading * (powers[column] / powers[last]);
            }
            return a;
        });
    };
}
auto as_system(const NumericalProblem& p, double rate, std::size_t dimension) -> SystemProblem {
    const std::vector<double> powers = powers_of(rate, p.op.size() - 1);
    std::vector<ZMatrix> weights;
    for (const std::size_t j : indices(p.points.size())) {
        ZMatrix w = ZMatrix::zero(dimension, dimension);
        for (const auto& [row, c] : std::views::enumerate(p.conditions)) {
            for (const auto& [k, pair] : std::views::enumerate(std::views::zip(c.weights[j], powers))) {
                w(static_cast<std::size_t>(row), static_cast<std::size_t>(k)) = std::get<0>(pair) * std::get<1>(pair);
            }
        }
        weights.push_back(std::move(w));
    }
    return {.a = companion(p.op, rate, dimension), .dimension = dimension, .from = p.from, .to = p.to, .points = p.points, .weights = std::move(weights), .breaks = p.breaks};
}

using Function = std::function<Result<ComplexDouble>(double)>;

// Gram and Schmidt twice, with inner products by 24 points of Gauss on each panel.
auto orthonormal(const std::vector<Function>& functions, const std::vector<Panel>& panels) -> Result<std::vector<Function>> {
    return jacobi_rule(kDegree, 0.0, 0.0).and_then([&](const GaussRule& rule) -> Result<std::vector<Function>> {
        std::vector<double> x;
        std::vector<double> w;
        for (const Panel& p : panels) {
            for (const auto& [node, weight] : std::views::zip(rule.nodes, rule.weights)) {
                x.push_back(p.from + (p.to - p.from) * (node + 1.0) / 2.0);
                w.push_back(weight * (p.to - p.from) / 2.0);
            }
        }
        return try_transform(functions, [&](const Function& f) { return try_transform(x, f); }).and_then([&](const std::vector<ComplexVector>& values) {
            const auto inner = [&](const ComplexVector& f, const ComplexVector& g) {  // conj(f) g
                return std::ranges::fold_left(std::views::zip(f, g, w), ComplexDouble{}, [](ComplexDouble s, const auto& p) { return s + std::conj(std::get<0>(p)) * std::get<1>(p) * std::get<2>(p); });
            };
            // rows of coefficients: the new functions by the old ones.
            std::vector<ComplexVector> coefficients;
            std::vector<ComplexVector> samples;
            return try_for_each(std::views::enumerate(values), [&](const auto& entry) {
                       const auto& [index, start] = entry;
                       ComplexVector c(functions.size());
                       c[static_cast<std::size_t>(index)] = 1.0;
                       ComplexVector v = start;
                       for ([[maybe_unused]] const int pass : {1, 2}) {
                           for (const auto& [known, row] : std::views::zip(samples, coefficients)) {
                               const ComplexDouble part = inner(known, v);
                               for (const auto& [a, b] : std::views::zip(v, known)) {
                                   a -= part * b;
                               }
                               for (const auto& [a, b] : std::views::zip(c, row)) {
                                   a -= part * b;
                               }
                           }
                       }
                       const double size = std::sqrt(inner(v, v).real());
                       const double before = std::sqrt(inner(start, start).real());
                       return require(size > 1e-8 * before && before > 0.0).transform([&] {
                           std::ranges::for_each(v, [&](ComplexDouble& z) { z /= size; });
                           std::ranges::for_each(c, [&](ComplexDouble& z) { z /= size; });
                           samples.push_back(v);
                           coefficients.push_back(c);
                       });
                   })
                .transform([&] {
                    return coefficients | std::views::transform([&](const ComplexVector& c) -> Function {
                               return [functions, c](double t) {
                                   return try_fold(std::views::zip(functions, c), ComplexDouble{}, [&](ComplexDouble sum, const auto& part) { return std::get<0>(part)(t).transform([&](ComplexDouble v) { return sum + std::get<1>(part) * v; }); });
                               };
                           }) |
                           std::ranges::to<std::vector<Function>>();
                });
        });
    });
}

// The right singular vectors of singular values that are 0 to rounding.
auto null_space(const ZMatrix& m) -> Result<std::vector<ComplexVector>> {
    DenseMatrix a(m.rows, m.cols);
    for (const std::size_t i : indices(m.rows)) {
        for (const std::size_t j : indices(m.cols)) {
            a(i, j) = m(i, j);
        }
    }
    return jacobi_svd(a).transform([&](const Svd& svd) {
        std::vector<ComplexVector> out;
        for (const auto& [k, sigma] : std::views::enumerate(svd.values)) {
            if (sigma * kSingular <= svd.values.front()) {
                out.push_back(indices(svd.v.rows()) | std::views::transform([&](std::size_t i) { return svd.v(i, static_cast<std::size_t>(k)); }) | std::ranges::to<ComplexVector>());
            }
        }
        return out;
    });
}

}  // namespace

// ---- Systems ------------------------------------------------------------------------------------------------------------------

auto NumericalCurve::at(double t) const -> Result<ComplexVector> {
    const std::vector<Panel>& panels = curve_->panels;
    return require(t >= panels.front().from && t <= panels.back().to).transform([&] {
        const Panel& p = panels[panel_index(panels, t)];
        return interpolated(p, p.flow, t).data;
    });
}

auto NumericalSystemGreen::make(SystemProblem problem) -> Result<NumericalSystemGreen> {
    // One with null functions has two more functions for each of them.
    return check(problem).and_then([&] { return require(problem.dimension <= 3 * kMostFunctions); }).and_then([&] { return panels_between(problem, std::nullopt, cuts_of(problem)); }).and_then([&](std::vector<Panel> panels) {
        const ZMatrix m = states_matrix(problem, panels);
        return dense_solve(m, ZMatrix::identity(m.rows)).and_then([&](ZMatrix inverse) {
            const double condition = m.norm1() * inverse.norm1();
            return require(condition < kSingular).transform([&] { return NumericalSystemGreen{std::make_shared<const Mesh>(Mesh{.problem = std::move(problem), .panels = std::move(panels), .inverse = std::move(inverse), .condition = condition})}; });
        });
    });
}
auto NumericalSystemGreen::panels() const -> std::size_t { return mesh_->panels.size(); }
auto NumericalSystemGreen::condition() const -> double { return mesh_->condition; }

auto NumericalSystemGreen::value(double t, double s) const -> Result<ZMatrix> {
    const Mesh& mesh = *mesh_;
    const std::size_t n = mesh.problem.dimension;
    const auto inside = [&](double u) { return u >= mesh.problem.from && u <= mesh.problem.to; };
    return require(inside(t) && inside(s)).and_then([&] {
        const std::size_t at = panel_index(mesh.panels, t);
        const std::size_t source = panel_index(mesh.panels, s);
        const Panel& p = mesh.panels[at];
        const Panel& q = mesh.panels[source];
        return carried(q, q.flow.back(), s).and_then([&](const ZMatrix& load) {
            const ZMatrix state = block_of(mesh.inverse, at * n, (source + 1) * n, n, n).times(load);
            const ZMatrix flow = interpolated(p, p.flow, t);
            const ZMatrix through = flow.times(state);
            return at == source && t >= s ? carried(p, flow, s).transform([&](const ZMatrix& direct) { return through.plus(direct); }) : Result<ZMatrix>{through};
        }).and_then([](const ZMatrix& g) { return finite(g, MathError::overflow); });
    });
}

auto NumericalSystemGreen::solve(const VectorOfTime& f, const ComplexVector& c, std::vector<double> breaks) const -> Result<NumericalCurve> {
    const SystemProblem& problem = mesh_->problem;
    const std::size_t n = problem.dimension;
    std::vector<double> cuts = cuts_of(problem);
    cuts.append_range(breaks);
    return require(f && c.size() == n && std::ranges::all_of(breaks, [&](double b) { return b >= problem.from && b <= problem.to; }) && breaks.size() <= 200).and_then([&] { return panels_between(problem, f, std::move(cuts)); }).and_then([&](std::vector<Panel> panels) {
        const ZMatrix m = states_matrix(problem, panels);
        ZMatrix right = ZMatrix::zero(m.rows, 1);
        put(right, 0, 0, {.rows = n, .cols = 1, .data = c});
        for (const auto& [k, p] : std::views::enumerate(panels)) {
            put(right, (static_cast<std::size_t>(k) + 1) * n, 0, p.load.back());
        }
        return dense_solve(m, right).and_then([](const ZMatrix& x) { return finite(x, MathError::overflow); }).transform([&](const ZMatrix& states) {
            for (const auto& [k, p] : std::views::enumerate(panels)) {
                const ZMatrix start = block_of(states, static_cast<std::size_t>(k) * n, 0, n, 1);
                for (const auto& [y, v] : std::views::zip(p.flow, p.load)) {
                    y = y.times(start).plus(v);
                }
            }
            return NumericalCurve{std::make_shared<const Curve>(Curve{.panels = std::move(panels)})};
        });
    });
}

// ---- Equations of order n --------------------------------------------------------------------------------------------------------------

auto sturm_liouville_operator(const SturmLiouville& problem, ComplexDouble lambda) -> Result<NumericalProblem> {
    const std::string x = problem.variable;
    return zip_results(differentiate(problem.p, x), eval_double(problem.p, x, problem.a), eval_double(problem.p, x, problem.b)).transform(unpacked([&](const Expr& slope, double at_a, double at_b) {
        // A point where an expression has no value gives a number that is not finite, which make refuses.
        const auto number = [x](const Expr& e, double t) { return eval_double(e, x, t).value_or(std::numeric_limits<double>::quiet_NaN()); };
        const auto [l0, l1] = problem.left;
        const auto [r0, r1] = problem.right;
        return NumericalProblem{.op = {[=, q = problem.q, w = problem.w](double t) { return number(q, t) - lambda * number(w, t); }, [=](double t) { return ComplexDouble{-number(slope, t)}; }, [=, p = problem.p](double t) { return ComplexDouble{-number(p, t)}; }},
                                .from = problem.a,
                                .to = problem.b,
                                .points = {problem.a, problem.b},
                                .conditions = {{.weights = {{l0, l1 * at_a}, {}}}, {.weights = {{}, {r0, r1 * at_b}}}},
                                .breaks = {}};
    }));
}

auto NumericalSolution::at(double x, std::size_t order) const -> Result<ComplexDouble> {
    return require(order < rate_powers_.size()).and_then([&] { return curve_.at(x); }).transform([&](const ComplexVector& y) { return y[order] * rate_powers_[order]; });
}

NumericalGreen::NumericalGreen(NumericalSystemGreen system, const NumericalProblem& problem, double rate)
    : system_{std::move(system)}, rate_powers_{powers_of(rate, problem.op.size() - 1)}, leading_{problem.op.back()}, order_{problem.op.size() - 1}, from_{problem.from}, to_{problem.to}, values_{std::from_range, problem.conditions | std::views::transform(&PointCondition::value)} {}
auto NumericalGreen::make(const NumericalProblem& problem) -> Result<NumericalGreen> {
    return check(problem).and_then([&] {
        const double rate = natural_rate(problem);
        return NumericalSystemGreen::make(as_system(problem, rate, problem.op.size() - 1)).transform([&](NumericalSystemGreen system) { return NumericalGreen{std::move(system), problem, rate}; });
    });
}

auto NumericalGreen::make_generalized(const NumericalProblem& problem) -> Result<NumericalGreen> {
    if (!check(problem)) {
        return std::unexpected(MathError::domain_error);
    }
    const std::size_t n = problem.op.size() - 1;
    const double rate = natural_rate(problem);
    // The load of a source is 1 over this, in the last function.
    const Coefficient leading = [c = problem.op.back(), last_power = powers_of(rate, n).back()](double x) { return c(x) * last_power; };
    const SystemProblem plain = as_system(problem, rate, n);
    return check(plain).and_then([&] {
        return panels_between(plain, std::nullopt, cuts_of(plain)).and_then([&](const std::vector<Panel>& panels) {
            const ZMatrix m = states_matrix(plain, panels);
            return zip_results(null_space(m), null_space(m.adjoint())).and_then(unpacked([&](const std::vector<ComplexVector>& right, const std::vector<ComplexVector>& left) {
                const auto shared = std::make_shared<const std::vector<Panel>>(panels);
                // v(x) = the first entry of Y(x) y(k).
                const auto direct = [&](const ComplexVector& states) -> Function {
                    return [shared, states, n](double x) -> Result<ComplexDouble> {
                        const std::size_t k = panel_index(*shared, x);
                        const Panel& p = (*shared)[k];
                        const ZMatrix y = interpolated(p, p.flow, x);
                        return std::ranges::fold_left(indices(n), ComplexDouble{}, [&](ComplexDouble s, std::size_t j) {
                            const std::size_t place = k * n + j;
                            return s + y(0, j) * states[place];
                        });
                    };
                };
                // w(s) = conj of the load of a source at s, as the equations weigh it.
                const auto dual = [&](const ComplexVector& weights) -> Function {
                    return [shared, weights, n, leading](double s) -> Result<ComplexDouble> {
                        const std::size_t k = panel_index(*shared, s);
                        const Panel& p = (*shared)[k];
                        return carried(p, p.flow.back(), s).transform([&](const ZMatrix& load) {
                            const std::size_t last = n - 1;
                            const ComplexDouble sum = std::ranges::fold_left(indices(n), ComplexDouble{}, [&](ComplexDouble all, std::size_t j) {
                                const std::size_t place = (k + 1) * n + j;
                                return all + std::conj(weights[place]) * load(j, last);
                            });
                            return std::conj(sum / leading(s));
                        });
                    };
                };
                return require(!right.empty() && right.size() == left.size())
                    .and_then([&] { return zip_results(orthonormal(right | std::views::transform(direct) | std::ranges::to<std::vector<Function>>(), panels), orthonormal(left | std::views::transform(dual) | std::ranges::to<std::vector<Function>>(), panels)); });
            }));
        });
    }).and_then(unpacked([&](std::vector<Function> v, std::vector<Function> w) {
        // More unknown functions: constants m_i with L u = f - sum m_i w_i, and the integrals of conj(v_i) u, which are 0 at both ends.
        const std::size_t count = v.size();
        const std::size_t all = n + 2 * count;
        SystemProblem more = as_system(problem, rate, all);
        more.a = [base = companion(problem.op, rate, all), v, w, n, count, leading](double x) {
            return base(x).and_then([&](ZMatrix a) {
                return try_for_each(indices(count), [&](std::size_t i) {
                           const std::size_t constant = n + i;
                           const std::size_t integral = n + count + i;
                           const std::size_t last = n - 1;
                           return zip_results(v[i](x), w[i](x)).transform(unpacked([&](ComplexDouble at_v, ComplexDouble at_w) {
                               a(last, constant) = -at_w / leading(x);
                               a(integral, 0) = std::conj(at_v);
                           }));
                       })
                    .transform([&] { return a; });
            });
        };
        const auto with_point = [&](double t, bool first) {
            auto place = std::ranges::find(more.points, t);
            if (place == more.points.end()) {
                place = more.points.insert(std::ranges::lower_bound(more.points, t), t);
                more.weights.insert(std::next(more.weights.begin(), std::distance(more.points.begin(), place)), ZMatrix::zero(all, all));
            }
            ZMatrix& weight = *std::next(more.weights.begin(), std::distance(more.points.begin(), place));
            for (const std::size_t i : indices(count)) {
                const std::size_t row = n + (first ? 0 : count) + i;
                const std::size_t integral = n + count + i;
                weight(row, integral) = 1.0;
            }
        };
        with_point(more.from, true);
        with_point(more.to, false);
        return NumericalSystemGreen::make(std::move(more)).transform([&](NumericalSystemGreen system) {
            NumericalGreen g{std::move(system), problem, rate};
            g.values_.resize(all);
            g.null_ = std::move(v);
            g.adjoint_null_ = std::move(w);
            return g;
        });
    }));
}

auto NumericalGreen::value(double x, double s, std::size_t order) const -> Result<ComplexDouble> {
    return require(order < order_).and_then([&] { return system_.value(x, s); }).and_then([&](const ZMatrix& g) {
        const std::size_t last = order_ - 1;
        const ComplexDouble v = g(order, last) * (rate_powers_[order] / rate_powers_[last]) / leading_(s);
        return require(std::isfinite(v.real()) && std::isfinite(v.imag()), MathError::overflow).transform([&] { return v; });
    });
}
auto NumericalGreen::solve(const Coefficient& f, std::vector<double> breaks) const -> Result<NumericalSolution> {
    const std::size_t size = values_.size();
    const VectorOfTime load = [this, &f, size](double x) -> Result<ComplexVector> {
        ComplexVector v(size);
        const std::size_t last = order_ - 1;
        v[last] = coefficient_at(f, x) / (leading_(x) * rate_powers_[last]);
        return v;
    };
    return system_.solve(load, values_, std::move(breaks)).and_then([&](const NumericalCurve& curve) {
        // The constants are the same at every point.
        return (null_.empty() ? Result<ComplexVector>{ComplexVector(size)} : curve.at(from_)).transform([&](const ComplexVector& y) {
            const double defect = std::sqrt(std::ranges::fold_left(y | std::views::drop(order_) | std::views::take(null_.size()), 0.0, [](double s, ComplexDouble z) { return s + std::norm(z); }));
            return NumericalSolution{curve, rate_powers_, defect};
        });
    });
}

auto NumericalGreen::null_function(std::size_t index, double x) const -> Result<ComplexDouble> {
    return require(index < null_.size() && x >= from_ && x <= to_).and_then([&] { return null_[index](x); });
}
auto NumericalGreen::adjoint_null_function(std::size_t index, double x) const -> Result<ComplexDouble> {
    return require(index < adjoint_null_.size() && x >= from_ && x <= to_).and_then([&] { return adjoint_null_[index](x); });
}

// ---- Expansion in eigenfunctions ----------------------------------------------------------------------------------------------------------

auto mode_green(std::span<const SturmLiouvilleMode> modes, ComplexDouble lambda, double x, double s, double gap) -> Result<ModeSum> {
    return require(!modes.empty() && gap >= 0.0 && std::isfinite(lambda.real()) && std::isfinite(lambda.imag())).and_then([&] {
        return try_fold(modes, ModeSum{}, [&](ModeSum sum, const SturmLiouvilleMode& m) {
            return zip_results(evaluate_solution(m.function, x), evaluate_solution(m.function, s)).and_then(unpacked([&](ComplexDouble a, ComplexDouble b) {
                const ComplexDouble distance = m.value - lambda;
                if (std::abs(distance) <= gap) {
                    ++sum.omitted;
                    return Result<ModeSum>{sum};
                }
                const ComplexDouble term = a * b / distance;
                sum.value += term;
                sum.last = std::abs(term);
                return require(std::isfinite(sum.last), MathError::overflow).transform([&] { return sum; });
            }));
        });
    });
}

}  // namespace nimblecas::green
