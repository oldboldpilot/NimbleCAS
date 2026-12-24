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
constexpr double kSingular = 1e11;
constexpr double kSame = 1e-12;
// How much a solution may grow on a panel in either direction, and how many numbers the states at the ends of the panels may have. In a panel
// values are right relative to the largest one there, so a small growth keeps small values right.
struct PanelRules {
    double growth = 100.0;
    std::size_t numbers = 4096;
};
constexpr PanelRules kForDense{.growth = 1e4, .numbers = kMaxDenseDimension};

// Y' = A Y with Y(from) = 1, at the Chebyshev points, and the same with Y(to) = 1 in `back`; and V' = A V + f with V(from) = 0 if there is an f.
struct Panel {
    double from{};
    double to{};
    std::vector<ZMatrix> flow;
    std::vector<ZMatrix> back;
    std::vector<ZMatrix> load;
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
auto panel_on(const SystemProblem& problem, const std::optional<VectorOfTime>& f, double load_size, double from, double to, double most_growth) -> Result<std::optional<Panel>> {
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
        // From the right end: Y = 1 - the integral of A Y from t to that end.
        ZMatrix m_back = m;
        ZMatrix ones = ZMatrix::zero(count * n, n);
        for (const std::size_t i : indices(count)) {
            for (const std::size_t j : indices(count)) {
                const ComplexDouble w = half * s(i, j);
                const ComplexDouble rest = half * (s(kDegree, j) - s(i, j));
                for (const std::size_t p : indices(n)) {
                    const std::size_t row = i * n + p;
                    for (const std::size_t q : indices(n)) {
                        const std::size_t column = j * n + q;
                        m(row, column) -= w * a[j](p, q);
                        m_back(row, column) += rest * a[j](p, q);
                    }
                    right(row, n) += w * load[j][p];
                }
            }
            for (const std::size_t p : indices(n)) {
                const std::size_t row = i * n + p;
                right(row, p) = 1.0;
                ones(row, p) = 1.0;
            }
        }
        return zip_results(dense_solve(m, right), dense_solve(m_back, ones)).transform(unpacked([&](const ZMatrix& x, const ZMatrix& z) -> std::optional<Panel> {
            Panel out{.from = from, .to = to, .flow = {}, .back = {}, .load = {}};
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
                ZMatrix back = block_of(z, i * n, 0, n, n);
                growth = std::max({growth, y.norm1(), back.norm1()});
                out.flow.push_back(std::move(y));
                out.back.push_back(std::move(back));
                out.load.push_back(std::move(v));
            }
            const bool flat = std::ranges::all_of(out.load, [](const ZMatrix& v) { return v.norm1() == 0.0; });
            const bool good = x.is_finite() && z.is_finite() && growth <= most_growth && resolved(out.flow) && resolved(out.back) && (flat || resolved(out.load, load_size));
            return good ? std::optional{std::move(out)} : std::nullopt;
        })).or_else([](MathError) { return Result<std::optional<Panel>>{std::nullopt}; });
    }));
}

// All panels, from cuts that must be ends of panels.
auto panels_between(const SystemProblem& problem, const std::optional<VectorOfTime>& f, std::vector<double> cuts, const PanelRules& rules = {}) -> Result<std::vector<Panel>> {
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
    const std::size_t most = rules.numbers / problem.dimension - 1;
    return load_size.and_then([&](double size) { return try_while(State{.open = std::move(open), .done = {}}, [](const State& s) { return !s.open.empty(); }, [&](State s) {
               const auto [a, b] = s.open.back();
               s.open.pop_back();
               return require(b - a > width && s.done.size() + s.open.size() < most, MathError::not_converged).and_then([&] { return panel_on(problem, f, size, a, b, rules.growth); }).transform([&](std::optional<Panel> p) {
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

// ---- The recursion over the panels --------------------------------------------------------------------------------------------------------
//
// Two spaces of solutions: the falling ones, which obey the conditions on the right, and the rising ones, which obey those on the left. Each is carried with
// orthonormal bases in the direction in which it grows, so that rounding errors die out, and G(t, s) is a falling solution for t > s and a rising one
// for t < s: a product of small matrices without any difference. An error in one panel changes it by G E G, which is small against itself, however
// small it is. The inverse of the matrix of all states has errors that are small against its largest entry only.

// What stands after the place k.
auto after(auto& all, std::size_t k) -> auto& { return *std::next(all.begin(), static_cast<std::ptrdiff_t>(k) + 1); }

struct Columns {
    ZMatrix q;
    ZMatrix r;
};
// x = q r with orthonormal columns by Gram and Schmidt, twice. domain_error when a column depends on those before it to about 11 digits.
auto orthonormal_columns(const ZMatrix& x) -> Result<Columns> {
    Columns out{.q = x, .r = ZMatrix::zero(x.cols, x.cols)};
    return try_for_each(indices(x.cols), [&](std::size_t j) {
               const auto size = [&] { return std::sqrt(std::ranges::fold_left(indices(x.rows), 0.0, [&](double s, std::size_t i) { return s + std::norm(out.q(i, j)); })); };
               const double before = size();
               for ([[maybe_unused]] const int pass : {1, 2}) {
                   for (const std::size_t k : indices(j)) {
                       const ComplexDouble part = std::ranges::fold_left(indices(x.rows), ComplexDouble{}, [&](ComplexDouble s, std::size_t i) { return s + std::conj(out.q(i, k)) * out.q(i, j); });
                       out.r(k, j) += part;
                       for (const std::size_t i : indices(x.rows)) {
                           out.q(i, j) -= part * out.q(i, k);
                       }
                   }
               }
               const double after = size();
               return require(after * kSingular > before && before > 0.0 && std::isfinite(before)).transform([&] {
                   out.r(j, j) = after;
                   for (const std::size_t i : indices(x.rows)) {
                       out.q(i, j) /= after;
                   }
               });
           })
        .transform([&] { return std::move(out); });
}
auto solved(const ZMatrix& a, const ZMatrix& b) -> Result<ZMatrix> { return a.rows == 0 ? Result<ZMatrix>{ZMatrix::zero(0, b.cols)} : dense_solve(a, b); }
auto beside(const ZMatrix& a, const ZMatrix& b) -> ZMatrix {
    ZMatrix out = ZMatrix::zero(a.rows, a.cols + b.cols);
    put(out, 0, 0, a);
    put(out, 0, a.cols, b);
    return out;
}
auto above(const ZMatrix& a, const ZMatrix& b) -> ZMatrix {
    ZMatrix out = ZMatrix::zero(a.rows + b.rows, a.cols);
    put(out, 0, 0, a);
    put(out, a.rows, 0, b);
    return out;
}
// The vectors in the space of the columns of k, orthonormal, that are nearest to those of v v^H: first `count` of them, then the others.
auto nearest(const ZMatrix& k, const ZMatrix& v) -> Result<ZMatrix> {
    if (k.cols == 0) {
        return k;
    }
    const ZMatrix part = v.adjoint().times(k);
    const ZMatrix square = part.adjoint().times(part);
    return hermitian_eigen(square.plus(square.adjoint()).scaled(0.5)).transform([&](const HermitianEigen& e) {
        ZMatrix turned = ZMatrix::zero(k.cols, k.cols);
        for (const std::size_t i : indices(k.cols)) {
            for (const std::size_t j : indices(k.cols)) {
                turned(i, j) = e.vectors(i, k.cols - 1 - j);
            }
        }
        return k.times(turned);
    });
}
// The vectors on which all rows are 0. domain_error for rows that depend on each other.
auto kernel(const ZMatrix& rows) -> Result<ZMatrix> {
    const ZMatrix one = ZMatrix::identity(rows.cols);
    if (rows.rows == 0) {
        return one;
    }
    return orthonormal_columns(rows.adjoint()).and_then([&](const Columns& c) { return hermitian_eigen(one.minus(c.q.times(c.q.adjoint()))); }).transform([&](const HermitianEigen& e) { return block_of(e.vectors, 0, rows.rows, rows.cols, rows.cols - rows.rows); });
}

// A solution by its coordinates at the ends of the panels, one column for each of several solutions.
struct Coordinates {
    std::vector<ZMatrix> falling;
    std::vector<ZMatrix> rising;
};
struct Condition {
    std::size_t node;
    ZMatrix weight;  // of the coupled rows
};
struct Split {
    std::size_t rising = 0;  // how many
    std::vector<ZMatrix> falling_basis;
    std::vector<ZMatrix> falling_step;  // the coordinates at the end of a panel by those at its start
    std::vector<ZMatrix> rising_basis;
    std::vector<ZMatrix> rising_step;  // those at the start by those at the end
    std::vector<std::size_t> left;     // the rows of the conditions that are at the left end only, at the right end only, and the others
    std::vector<std::size_t> right;
    std::vector<std::size_t> coupled;
    ZMatrix from_left;   // the coordinates at the left end by the values of the conditions there, with chosen ones after them for want of others
    ZMatrix from_right;
    std::vector<Condition> conditions;
    Coordinates chosen;    // the solutions for the unit values of the chosen conditions
    ZMatrix coupling;      // what the coupled conditions give for them
    double quality = 0.0;  // 1 for falling and rising solutions at right angles, and large when they are nearly the same
};

auto zeros(const Split& s, std::size_t nodes, std::size_t columns) -> Coordinates {
    const std::size_t n = s.falling_basis.front().rows;
    return {.falling = std::vector<ZMatrix>(nodes, ZMatrix::zero(n - s.rising, columns)), .rising = std::vector<ZMatrix>(nodes, ZMatrix::zero(s.rising, columns))};
}
// The solutions without a load for coordinates at the two ends.
auto carried_from_ends(const Split& s, const ZMatrix& first, const ZMatrix& last) -> Coordinates {
    Coordinates out = zeros(s, s.falling_basis.size(), first.cols);
    out.falling.front() = first;
    out.rising.back() = last;
    for (const auto& [k, step] : std::views::enumerate(s.falling_step)) {
        const auto at = static_cast<std::size_t>(k);
        after(out.falling, at) = step.times(out.falling[at]);
    }
    for (const auto& [k, step] : std::views::enumerate(s.rising_step) | std::views::reverse) {
        const auto at = static_cast<std::size_t>(k);
        out.rising[at] = step.times(after(out.rising, at));
    }
    return out;
}
auto state_at(const Split& s, const Coordinates& c, std::size_t node) -> ZMatrix { return s.falling_basis[node].times(c.falling[node]).plus(s.rising_basis[node].times(c.rising[node])); }
auto coupled_values(const Split& s, const Coordinates& c) -> ZMatrix {
    ZMatrix sum = ZMatrix::zero(s.coupled.size(), c.falling.front().cols);
    for (const Condition& w : s.conditions) {
        sum = sum.plus(w.weight.times(state_at(s, c, w.node)));
    }
    return sum;
}
auto rows_of(const ZMatrix& m, const std::vector<std::size_t>& rows) -> ZMatrix {
    ZMatrix out = ZMatrix::zero(rows.size(), m.cols);
    for (const auto& [i, row] : std::views::enumerate(rows)) {
        for (const std::size_t j : indices(m.cols)) {
            out(static_cast<std::size_t>(i), j) = m(row, j);
        }
    }
    return out;
}

// The sum over the panels of the logarithm of the growth, for each of n directions, the largest first, and the directions at the right end.
struct Growth {
    std::vector<double> logs;
    ZMatrix directions;
};
auto growth_of(const std::vector<Panel>& panels, std::size_t n) -> Result<Growth> {
    return try_fold(panels, Growth{.logs = std::vector<double>(n), .directions = ZMatrix::identity(n)}, [&](Growth g, const Panel& p) {
        return orthonormal_columns(p.flow.back().times(g.directions)).transform([&](const Columns& c) {
            for (const std::size_t i : indices(n)) {
                g.logs[i] += std::log(std::abs(c.r(i, i)));
            }
            g.directions = c.q;
            return std::move(g);
        });
    });
}

auto split_with(const SystemProblem& problem, const std::vector<Panel>& panels, const Growth& growth, std::size_t rising, Split s) -> Result<Split> {
    const std::size_t n = problem.dimension;
    const std::size_t falling = n - rising;
    s.rising = rising;
    const ZMatrix rows_left = rows_of(problem.weights.front(), s.left);
    const ZMatrix rows_right = rows_of(problem.weights.back(), s.right);
    // The directions that grow most from the left end on are those that shrink most on the way back.
    const ZMatrix strong_right = block_of(growth.directions, 0, 0, n, rising);
    const auto strong_left = try_fold(panels | std::views::reverse, strong_right, [&](const ZMatrix& v, const Panel& p) { return orthonormal_columns(p.flow.back().adjoint().times(v)).transform([](Columns c) { return std::move(c.q); }); });
    const ZMatrix weak_right = block_of(growth.directions, 0, rising, n, falling);
    return zip_results(kernel(rows_left), kernel(rows_right), strong_left)
        .and_then(unpacked([&](const ZMatrix& left, const ZMatrix& right, const ZMatrix& strong) { return zip_results(nearest(left, strong), nearest(right, weak_right)); }))
        .and_then(unpacked([&](const ZMatrix& left, const ZMatrix& right) {
            const std::size_t nodes = panels.size() + 1;
            s.rising_basis = {block_of(left, 0, 0, n, rising)};
            std::vector<ZMatrix> backwards{block_of(right, 0, 0, n, falling)};
            // Conditions are chosen for the directions that the given ones leave open.
            const ZMatrix all_left = above(rows_left, block_of(left, 0, rising, n, left.cols - rising).adjoint());
            const ZMatrix all_right = above(rows_right, block_of(right, 0, falling, n, right.cols - falling).adjoint());
            return try_for_each(panels, [&](const Panel& p) {
                       return orthonormal_columns(p.flow.back().times(s.rising_basis.back())).and_then([&](Columns c) {
                           s.rising_basis.push_back(std::move(c.q));
                           return solved(c.r, ZMatrix::identity(rising)).transform([&](ZMatrix step) { s.rising_step.push_back(std::move(step)); });
                       });
                   })
                .and_then([&] {
                    return try_for_each(panels | std::views::reverse, [&](const Panel& p) {
                        return orthonormal_columns(p.back.front().times(backwards.back())).and_then([&](Columns c) {
                            backwards.push_back(std::move(c.q));
                            return solved(c.r, ZMatrix::identity(falling)).transform([&](ZMatrix step) { s.falling_step.push_back(std::move(step)); });
                        });
                    });
                })
                .and_then([&] {
                    std::ranges::reverse(backwards);
                    std::ranges::reverse(s.falling_step);
                    s.falling_basis = std::move(backwards);
                    return try_fold(indices(nodes), 0.0, [&](double worst, std::size_t k) {
                        return dense_solve(beside(s.falling_basis[k], s.rising_basis[k]), ZMatrix::identity(n)).transform([&](const ZMatrix& inverse) { return std::max(worst, inverse.norm1()); });
                    });
                })
                .and_then([&](double quality) {
                    s.quality = quality;
                    return zip_results(solved(all_left.times(s.falling_basis.front()), ZMatrix::identity(falling)), solved(all_right.times(s.rising_basis.back()), ZMatrix::identity(rising)));
                })
                .transform(unpacked([&](ZMatrix first, ZMatrix last) {
                    s.from_left = std::move(first);
                    s.from_right = std::move(last);
                    const std::size_t chosen_left = falling - s.left.size();
                    const std::size_t chosen = chosen_left + rising - s.right.size();
                    ZMatrix values_left = ZMatrix::zero(falling, chosen);
                    ZMatrix values_right = ZMatrix::zero(rising, chosen);
                    for (const std::size_t i : indices(chosen)) {
                        if (i < chosen_left) {
                            values_left(s.left.size() + i, i) = 1.0;
                        } else {
                            values_right(s.right.size() + i - chosen_left, i) = 1.0;
                        }
                    }
                    s.chosen = carried_from_ends(s, s.from_left.times(values_left), s.from_right.times(values_right));
                    s.coupling = coupled_values(s, s.chosen);
                    return std::move(s);
                }));
        }));
}

auto split_of(const SystemProblem& problem, const std::vector<Panel>& panels) -> Result<Split> {
    const std::size_t n = problem.dimension;
    Split s;
    std::vector<std::size_t> node_of;
    for (const double t : problem.points) {
        node_of.push_back(static_cast<std::size_t>(std::ranges::count_if(panels, [&](const Panel& p) { return p.to <= t + kSame * (problem.to - problem.from); })));
    }
    SystemProblem ends = problem;
    ends.weights = {ZMatrix::zero(n, n), ZMatrix::zero(n, n)};
    for (const std::size_t row : indices(n)) {
        const auto used = [&](const auto& where) {
            return std::ranges::any_of(std::views::zip(node_of, problem.weights), [&](const auto& pair) { return where(std::get<0>(pair)) && std::ranges::any_of(indices(n), [&](std::size_t j) { return std::get<1>(pair)(row, j) != 0.0; }); });
        };
        const bool first = used([](std::size_t k) { return k == 0; });
        const bool last = used([&](std::size_t k) { return k == panels.size(); });
        const bool between = used([&](std::size_t k) { return k != 0 && k != panels.size(); });
        (between || first == last ? s.coupled : first ? s.left : s.right).push_back(row);
    }
    for (const auto& [node, w] : std::views::zip(node_of, problem.weights)) {
        s.conditions.push_back({.node = node, .weight = rows_of(w, s.coupled)});
        if (node == 0) {
            ends.weights.front() = w;
        } else if (node == panels.size()) {
            ends.weights.back() = w;
        }
    }
    const std::size_t least = s.right.size();
    const std::size_t most = n - s.left.size();
    return growth_of(panels, n).and_then([&](const Growth& growth) -> Result<Split> {
        // Free is only what coupled conditions leave: as many rising solutions as grow. Where nothing does, all could start from the left end.
        const auto natural = static_cast<std::size_t>(std::ranges::count_if(growth.logs, [](double g) { return g > 3.0; }));
        std::vector<std::size_t> candidates{std::clamp(natural, least, most)};
        candidates.append_range(iota(least, most + 1) | std::views::filter([&](std::size_t g) { return g != candidates.front(); }));
        Result<Split> best = std::unexpected(MathError::domain_error);
        for (const std::size_t g : candidates) {
            const auto quality = [](const Result<Split>& r) { return r.transform([](const Split& x) { return x.quality; }).value_or(std::numeric_limits<double>::infinity()); };
            Result<Split> next = split_with(ends, panels, growth, g, s);
            if (quality(next) < quality(best)) {
                best = std::move(next);
            }
            if (quality(best) < 1e3) {
                break;
            }
        }
        return best;
    });
}
// The solution without a load that takes the coupled conditions of another one back to the values `wanted`.
auto corrected(const Split& s, const Coordinates& c, const ZMatrix& wanted) -> Result<ZMatrix> { return solved(s.coupling, wanted.minus(coupled_values(s, c))); }

// What a load at the end of a panel, or inside, gives: x = falling a - rising b.
struct Parts {
    ZMatrix falling;
    ZMatrix rising;
};
auto parts_of(const ZMatrix& falling, const ZMatrix& rising, const ZMatrix& x) -> Result<Parts> {
    return dense_solve(beside(falling, rising.scaled(-1.0)), x).transform([&](const ZMatrix& c) { return Parts{.falling = block_of(c, 0, 0, falling.cols, x.cols), .rising = block_of(c, falling.cols, 0, rising.cols, x.cols)}; });
}
// Loads at one node, or in the panel before it.
auto from_source(const Split& s, std::size_t panel, const Parts& parts) -> Coordinates {
    Coordinates c = zeros(s, s.falling_basis.size(), parts.falling.cols);
    after(c.falling, panel) = parts.falling;
    c.rising[panel] = parts.rising;
    for (const auto& [k, step] : std::views::enumerate(s.falling_step) | std::views::drop(panel + 1)) {
        const auto at = static_cast<std::size_t>(k);
        after(c.falling, at) = step.times(c.falling[at]);
    }
    for (const auto& [k, step] : std::views::enumerate(s.rising_step) | std::views::take(panel) | std::views::reverse) {
        const auto at = static_cast<std::size_t>(k);
        c.rising[at] = step.times(after(c.rising, at));
    }
    return c;
}
// The values inside of a panel: the falling part from its right end and the rising one from its left end, where each is smallest.
auto inside_of(const Split& s, const Coordinates& c, std::size_t panel, const ZMatrix& flow, const ZMatrix& back) -> ZMatrix {
    return back.times(after(s.falling_basis, panel)).times(s.falling_step[panel].times(c.falling[panel])).plus(flow.times(s.rising_basis[panel]).times(c.rising[panel]));
}

// The norm of the matrix of all states times that of its inverse, whose columns are the solutions for unit loads and unit values of the conditions.
auto condition_of(const SystemProblem& problem, const std::vector<Panel>& panels, const Split& s) -> Result<double> {
    const std::size_t n = problem.dimension;
    const std::size_t nodes = panels.size() + 1;
    double largest = std::ranges::fold_left(panels, 0.0, [](double most, const Panel& p) { return std::max(most, 1.0 + p.flow.back().norm1()); });
    largest += std::ranges::fold_left(problem.weights, 0.0, [](double sum, const ZMatrix& w) { return sum + w.norm1(); });
    const auto column_sum = [&](const Coordinates& c, const ZMatrix& more) {
        std::vector<double> sums(c.falling.front().cols);
        for (const std::size_t k : indices(nodes)) {
            ZMatrix y = state_at(s, c, k);
            if (more.cols > 0) {
                y = y.plus(state_at(s, s.chosen, k).times(more));
            }
            for (const std::size_t i : indices(n)) {
                for (auto&& [j, sum] : std::views::enumerate(sums)) {
                    sum += std::abs(y(i, static_cast<std::size_t>(j)));
                }
            }
        }
        return std::ranges::fold_left(sums, 0.0, [](double most, double v) { return std::max(most, v); });
    };
    const auto whole = [&](const Coordinates& c, const ZMatrix& wanted) { return corrected(s, c, wanted).transform([&](const ZMatrix& more) { return column_sum(c, more); }); };
    // Unit values of all conditions, with the coupled ones last.
    const std::size_t separate = s.left.size() + s.right.size();
    ZMatrix values_left = ZMatrix::zero(n - s.rising, n);
    ZMatrix values_right = ZMatrix::zero(s.rising, n);
    ZMatrix wanted = ZMatrix::zero(s.coupled.size(), n);
    for (const std::size_t i : indices(n)) {
        (i < s.left.size() ? values_left(i, i) : i < separate ? values_right(i - s.left.size(), i) : wanted(i - separate, i)) = 1.0;
    }
    const auto of_values = whole(carried_from_ends(s, s.from_left.times(values_left), s.from_right.times(values_right)), wanted);
    // The loads at a sample of the ends of the panels, all of them when they are few.
    const std::size_t stride = 1 + panels.size() / 256;
    return of_values
        .and_then([&](double start) {
            return try_fold(indices(panels.size()) | std::views::stride(static_cast<std::ptrdiff_t>(stride)), start, [&](double most, std::size_t k) {
                return parts_of(after(s.falling_basis, k), after(s.rising_basis, k), ZMatrix::identity(n)).and_then([&](const Parts& parts) {
                    Coordinates c = from_source(s, k, {.falling = parts.falling, .rising = s.rising_step[k].times(parts.rising)});
                    return whole(c, ZMatrix::zero(s.coupled.size(), n));
                }).transform([&](double sum) { return std::max(most, sum); });
            });
        })
        .transform([&](double inverse) { return largest * inverse; });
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

struct Mesh {
    SystemProblem problem;
    std::vector<Panel> panels;
    Split split;
    double condition{};
};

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
        return split_of(problem, panels).and_then([&](Split split) {
            return condition_of(problem, panels, split).and_then([&](double condition) {
                return require(condition < kSingular).transform([&] { return NumericalSystemGreen{std::make_shared<const Mesh>(Mesh{.problem = std::move(problem), .panels = std::move(panels), .split = std::move(split), .condition = condition})}; });
            });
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
        const Split& split = mesh.split;
        const std::size_t at = panel_index(mesh.panels, t);
        const std::size_t source = panel_index(mesh.panels, s);
        const Panel& p = mesh.panels[at];
        const Panel& q = mesh.panels[source];
        const ZMatrix flow = interpolated(p, p.flow, t);
        const ZMatrix back = interpolated(p, p.back, t);
        const ZMatrix& falling = after(split.falling_basis, source);
        const ZMatrix& rising = split.rising_basis[source];
        return parts_of(interpolated(q, q.back, s).times(falling), interpolated(q, q.flow, s).times(rising), ZMatrix::identity(n)).and_then([&](const Parts& parts) {
            const Coordinates c = from_source(split, source, parts);
            const ZMatrix direct = at != source ? inside_of(split, c, at, flow, back) : t >= s ? back.times(falling).times(parts.falling) : flow.times(rising).times(parts.rising);
            return split.coupled.empty() ? Result<ZMatrix>{direct} : corrected(split, c, ZMatrix::zero(split.coupled.size(), n)).transform([&](const ZMatrix& more) { return direct.plus(inside_of(split, split.chosen, at, flow, back).times(more)); });
        }).and_then([](const ZMatrix& g) { return finite(g, MathError::overflow); });
    });
}

auto NumericalSystemGreen::solve(const VectorOfTime& f, const ComplexVector& c, std::vector<double> breaks) const -> Result<NumericalCurve> {
    const SystemProblem& problem = mesh_->problem;
    const std::size_t n = problem.dimension;
    std::vector<double> cuts = cuts_of(problem);
    cuts.append_range(breaks);
    return require(f && c.size() == n && std::ranges::all_of(breaks, [&](double b) { return b >= problem.from && b <= problem.to; }) && breaks.size() <= 200).and_then([&] { return panels_between(problem, f, std::move(cuts)); }).and_then([&](std::vector<Panel> panels) {
        return split_of(problem, panels).and_then([&](const Split& split) {
            // Each panel gives the load at its end; its falling part goes on to the right, the rising one to the left.
            return try_transform(indices(panels.size()), [&](std::size_t k) { return parts_of(after(split.falling_basis, k), after(split.rising_basis, k), panels[k].load.back()); }).and_then([&](const std::vector<Parts>& parts) {
                const ZMatrix values{.rows = n, .cols = 1, .data = c};
                const std::size_t chosen_left = n - split.rising - split.left.size();
                const std::size_t chosen_right = split.rising - split.right.size();
                Coordinates all = zeros(split, panels.size() + 1, 1);
                all.falling.front() = split.from_left.times(above(rows_of(values, split.left), ZMatrix::zero(chosen_left, 1)));
                all.rising.back() = split.from_right.times(above(rows_of(values, split.right), ZMatrix::zero(chosen_right, 1)));
                for (const auto& [k, part] : std::views::enumerate(parts)) {
                    const auto at = static_cast<std::size_t>(k);
                    after(all.falling, at) = split.falling_step[at].times(all.falling[at]).plus(part.falling);
                }
                for (const auto& [k, part] : std::views::enumerate(parts) | std::views::reverse) {
                    const auto at = static_cast<std::size_t>(k);
                    all.rising[at] = split.rising_step[at].times(after(all.rising, at).plus(part.rising));
                }
                return corrected(split, all, rows_of(values, split.coupled)).transform([&](const ZMatrix& more) {
                    for (const auto& [k, p] : std::views::enumerate(panels)) {
                        const auto at = static_cast<std::size_t>(k);
                        for (const auto& [y, back, v] : std::views::zip(p.flow, p.back, p.load)) {
                            y = inside_of(split, all, at, y, back).plus(inside_of(split, split.chosen, at, y, back).times(more)).plus(v);
                        }
                    }
                });
            });
        }).and_then([&]() -> Result<NumericalCurve> {
            const bool good = std::ranges::all_of(panels, [](const Panel& p) { return std::ranges::all_of(p.flow, [](const ZMatrix& y) { return y.is_finite(); }); });
            return require(good, MathError::overflow).transform([&] { return NumericalCurve{std::make_shared<const Curve>(Curve{.panels = std::move(panels)})}; });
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
        return panels_between(plain, std::nullopt, cuts_of(plain), kForDense).and_then([&](const std::vector<Panel>& panels) {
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
