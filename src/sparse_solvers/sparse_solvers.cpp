// Implementation of nimblecas.sparse_solvers.
// @author Olumuyiwa Oluwasanmi

module nimblecas.sparse_solvers;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.stationary;
import nimblecas.krylov;
import nimblecas.krylov.iteration;

namespace nimblecas {
namespace {

using Entry = SparseRows::Entry;
using Vector = std::vector<double>;

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }

auto good(const SparseRows& a, std::size_t columns) -> bool {
    return std::ranges::all_of(a.rows, [&](const std::vector<Entry>& row) {
        return std::ranges::all_of(row, [&](const Entry& e) { return e.column < columns && std::isfinite(e.value); }) &&
               std::ranges::adjacent_find(row, std::ranges::greater_equal{}, &Entry::column) == row.end();
    });
}
auto good_square(const SparseRows& a) -> bool { return !a.rows.empty() && good(a, a.rows.size()); }
auto finite(std::span<const double> x) -> bool { return std::ranges::all_of(x, [](double v) { return std::isfinite(v); }); }

auto times(const std::vector<Entry>& row, std::span<const double> x) -> double {
    double sum = 0;
    for (const auto& [j, v] : row) {
        sum += v * x[j];
    }
    return sum;
}
auto times(const SparseRows& a, std::span<const double> x, std::span<double> y) -> void {
    for (const auto& [row, slot] : std::views::zip(a.rows, y)) {
        slot = times(row, x);
    }
}
auto dot(std::span<const double> a, std::span<const double> b) -> double {
    return std::transform_reduce(a.begin(), a.end(), b.begin(), 0.0);
}
auto norm(std::span<const double> a) -> double { return std::sqrt(dot(a, a)); }
auto largest(std::span<const double> a) -> double {
    return std::ranges::fold_left(a, 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
}
auto residual(const SparseRows& a, std::span<const double> b, std::span<const double> x) -> Vector {
    Vector r(b.size());
    times(a, x, r);
    std::ranges::transform(b, r, r.begin(), std::minus{});
    return r;
}
// The diagonal, or division_by_zero.
auto diagonal_of(const SparseRows& a) -> Result<Vector> {
    Vector out;
    for (std::size_t i = 0; const auto& row : a.rows) {
        const auto at = std::ranges::lower_bound(row, i++, {}, &Entry::column);
        if (at == row.end() || at->column + 1 != i || at->value == 0) {
            return make_error<Vector>(MathError::division_by_zero);
        }
        out.push_back(at->value);
    }
    return out;
}

// Adds up rows of a sparse matrix in a dense line that is cleared by its own list of places.
class Accumulator {
public:
    explicit Accumulator(std::size_t columns) : values_(columns, 0.0), used_(columns, 0) {}
    auto add(std::size_t column, double value) -> void {
        if (used_[column] == 0) {
            used_[column] = 1;
            places_.push_back(column);
        }
        values_[column] += value;
    }
    auto take() -> std::vector<Entry> {
        std::ranges::sort(places_);
        std::vector<Entry> out;
        out.reserve(places_.size());
        for (const std::size_t c : places_) {
            out.push_back({c, values_[c]});
            values_[c] = 0;
            used_[c] = 0;
        }
        places_.clear();
        return out;
    }

private:
    Vector values_;
    std::vector<char> used_;
    std::vector<std::size_t> places_;
};

auto transposed(const SparseRows& a, std::size_t columns) -> SparseRows {
    SparseRows out{.rows = std::vector<std::vector<Entry>>(columns)};
    for (std::size_t i = 0; const auto& row : a.rows) {
        for (const auto& [j, v] : row) {
            out.rows[j].push_back({i, v});
        }
        ++i;
    }
    return out;
}
auto product(const SparseRows& a, const SparseRows& b, std::size_t columns) -> SparseRows {
    SparseRows out;
    out.rows.reserve(a.rows.size());
    Accumulator line(columns);
    for (const auto& row : a.rows) {
        for (const auto& [k, v] : row) {
            for (const auto& [j, w] : b.rows[k]) {
                line.add(j, v * w);
            }
        }
        out.rows.push_back(line.take());
    }
    return out;
}
auto checked(SparseRows a, std::size_t columns) -> Result<SparseRows> {
    return good(a, columns) ? Result<SparseRows>{std::move(a)} : domain<SparseRows>();
}

}  // namespace

// --- Assembly ----------------------------------------------------------------------

auto assemble_rows(std::size_t rows, std::size_t columns, std::span<const MatrixEntry> entries) -> Result<SparseRows> {
    constexpr std::size_t limit = 100'000'000;
    if (rows > limit || columns > limit || std::ranges::any_of(entries, [&](const MatrixEntry& e) { return e.row >= rows || e.column >= columns || !std::isfinite(e.value); })) {
        return domain<SparseRows>();
    }
    std::vector<std::vector<Entry>> raw(rows);
    for (const MatrixEntry& e : entries) {
        raw[e.row].push_back({e.column, e.value});
    }
    for (auto& row : raw) {
        std::ranges::stable_sort(row, {}, &Entry::column);
        std::vector<Entry> merged;
        for (const Entry& e : row) {
            if (!merged.empty() && merged.back().column == e.column) {
                merged.back().value += e.value;
            } else {
                merged.push_back(e);
            }
        }
        row = std::move(merged);
    }
    return checked({.rows = std::move(raw)}, columns);
}

auto apply_rows(const SparseRows& a, std::span<const double> x) -> Result<Vector> {
    if (!good(a, x.size()) || !finite(x)) {
        return domain<Vector>();
    }
    Vector y(a.rows.size());
    times(a, x, y);
    return finite(y) ? Result<Vector>{std::move(y)} : domain<Vector>();
}

auto transpose_rows(const SparseRows& a, std::size_t columns) -> Result<SparseRows> {
    return good(a, columns) && columns <= 100'000'000 ? Result<SparseRows>{transposed(a, columns)} : domain<SparseRows>();
}

auto multiply_rows(const SparseRows& a, const SparseRows& b, std::size_t b_columns) -> Result<SparseRows> {
    if (!good(a, b.rows.size()) || !good(b, b_columns) || b_columns > 100'000'000) {
        return domain<SparseRows>();
    }
    return checked(product(a, b, b_columns), b_columns);
}

auto add_rows(double alpha, const SparseRows& a, double beta, const SparseRows& b, std::size_t columns) -> Result<SparseRows> {
    if (a.rows.size() != b.rows.size() || !good(a, columns) || !good(b, columns) || columns > 100'000'000 || !std::isfinite(alpha) || !std::isfinite(beta)) {
        return domain<SparseRows>();
    }
    SparseRows out;
    Accumulator line(columns);
    for (const auto& [ra, rb] : std::views::zip(a.rows, b.rows)) {
        std::ranges::for_each(ra, [&](const Entry& e) { line.add(e.column, alpha * e.value); });
        std::ranges::for_each(rb, [&](const Entry& e) { line.add(e.column, beta * e.value); });
        out.rows.push_back(line.take());
    }
    return checked(std::move(out), columns);
}

auto as_matvec(SparseRows a) -> Result<MatVec> {
    if (!good_square(a)) {
        return domain<MatVec>();
    }
    return MatVec{[held = std::make_shared<const SparseRows>(std::move(a))](std::span<const double> x, std::span<double> y) { times(*held, x, y); }};
}

// --- Direct --------------------------------------------------------------------------------

auto bandwidth_order(const SparseRows& a) -> Result<std::vector<std::size_t>> {
    if (!good_square(a)) {
        return domain<std::vector<std::size_t>>();
    }
    const std::size_t n = a.rows.size();
    std::vector<std::vector<std::size_t>> neighbours(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (const Entry& e : a.rows[i]) {
            if (e.column != i) {
                neighbours[i].push_back(e.column);
                neighbours[e.column].push_back(i);
            }
        }
    }
    for (auto& list : neighbours) {
        std::ranges::sort(list);
        const auto repeated = std::ranges::unique(list);
        list.erase(repeated.begin(), repeated.end());
    }
    const auto degree = [&](std::size_t i) { return neighbours[i].size(); };
    std::vector<std::size_t> starts(n);
    std::ranges::iota(starts, std::size_t{0});
    std::ranges::stable_sort(starts, {}, degree);
    std::vector<char> seen(n, 0);
    std::vector<std::size_t> order;
    order.reserve(n);
    // Breadth first from `start`, neighbours by degree; the places in `order` from `from` on.
    const auto sweep = [&](std::size_t start) {
        const std::size_t from = order.size();
        order.push_back(start);
        seen[start] = 1;
        for (std::size_t k = from; k < order.size(); ++k) {
            std::vector<std::size_t> next;
            std::ranges::copy_if(neighbours[order[k]], std::back_inserter(next), [&](std::size_t j) { return seen[j] == 0; });
            std::ranges::stable_sort(next, {}, degree);
            for (const std::size_t j : next) {
                seen[j] = 1;
                order.push_back(j);
            }
        }
        return from;
    };
    for (const std::size_t start : starts) {
        if (seen[start] != 0) {
            continue;
        }
        // The last node that is reached lies at the far end, which is a better start.
        const std::size_t from = sweep(start);
        const std::size_t far = order.back();
        for (const std::size_t i : order | std::views::drop(from)) {
            seen[i] = 0;
        }
        order.resize(from);
        sweep(far);
    }
    std::ranges::reverse(order);
    return order;
}

auto SparseLu::factorize(const SparseRows& a, double threshold) -> Result<SparseLu> {
    if (!(threshold > 0 && threshold <= 1)) {
        return domain<SparseLu>();
    }
    return bandwidth_order(a).and_then([&](auto order) -> Result<SparseLu> {
        const std::size_t n = a.rows.size();
        constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
        const SparseRows columns = transposed(a, n);
        SparseLu out;
        out.column_ = std::move(order);
        std::vector<std::size_t> position(n, none);  // of a row among the pivots
        Accumulator line(n);
        Vector x(n, 0.0);
        std::vector<char> present(n, 0);
        for (const std::size_t column : out.column_) {
            std::vector<std::size_t> pattern;
            std::priority_queue<std::size_t, std::vector<std::size_t>, std::greater<>> pending;  // pivots to eliminate with
            const auto touch = [&](std::size_t row) {
                if (present[row] == 0) {
                    present[row] = 1;
                    pattern.push_back(row);
                    if (position[row] != none) {
                        pending.push(position[row]);
                    }
                }
            };
            for (const Entry& e : columns.rows[column]) {
                touch(e.column);
                x[e.column] = e.value;
            }
            Entries upper;
            while (!pending.empty()) {
                const std::size_t k = pending.top();
                pending.pop();
                const double u = x[out.pivot_row_[k]];
                upper.push_back({k, u});
                for (const Entry& e : out.lower_[k]) {
                    touch(e.column);
                    x[e.column] -= e.value * u;
                }
            }
            double largest_candidate = 0;
            std::size_t pivot = none;
            for (const std::size_t row : pattern) {
                if (position[row] == none && std::abs(x[row]) > largest_candidate) {
                    largest_candidate = std::abs(x[row]);
                    pivot = row;
                }
            }
            if (pivot == none || !std::isfinite(largest_candidate)) {
                return make_error<SparseLu>(MathError::division_by_zero);
            }
            if (position[column] == none && std::abs(x[column]) >= threshold * largest_candidate) {
                pivot = column;
            }
            Entries lower;
            for (const std::size_t row : pattern) {
                if (position[row] == none && row != pivot) {
                    lower.push_back({row, x[row] / x[pivot]});
                }
            }
            upper.push_back({out.pivot_row_.size(), x[pivot]});
            position[pivot] = out.pivot_row_.size();
            out.pivot_row_.push_back(pivot);
            out.lower_.push_back(std::move(lower));
            out.upper_.push_back(std::move(upper));
            for (const std::size_t row : pattern) {
                x[row] = 0;
                present[row] = 0;
            }
        }
        return std::move(out);
    });
}

auto SparseLu::solve(std::span<const double> b) const -> Result<Vector> {
    if (b.size() != pivot_row_.size() || b.empty() || !finite(b)) {
        return domain<Vector>();
    }
    Vector rest(b.begin(), b.end());
    Vector y;
    y.reserve(b.size());
    for (const auto& [row, lower] : std::views::zip(pivot_row_, lower_)) {
        const double v = rest[row];
        y.push_back(v);
        for (const Entry& e : lower) {
            rest[e.column] -= e.value * v;
        }
    }
    Vector x(b.size());
    for (std::size_t j = b.size(); j-- > 0;) {
        const auto& upper = upper_[j];
        const double v = y[j] / upper.back().value;
        x[column_[j]] = v;
        for (const Entry& e : upper | std::views::take(upper.size() - 1)) {
            y[e.column] -= e.value * v;
        }
    }
    return finite(x) ? Result<Vector>{std::move(x)} : make_error<Vector>(MathError::division_by_zero);
}

auto SparseLu::nonzeros() const -> std::size_t {
    const auto count = [](const std::vector<Entries>& v) { return std::transform_reduce(v.begin(), v.end(), std::size_t{0}, std::plus{}, [](const Entries& e) { return e.size(); }); };
    return count(lower_) + count(upper_) + lower_.size();
}

auto solve_sparse(const SparseRows& a, std::span<const double> b) -> Result<Vector> {
    if (b.size() != a.rows.size()) {
        return domain<Vector>();
    }
    return SparseLu::factorize(a).and_then([&](const SparseLu& lu) {
        return lu.solve(b).and_then([&](Vector x) {
            return lu.solve(residual(a, b, x)).and_then([&](const Vector& correction) -> Result<Vector> {
                std::ranges::transform(x, correction, x.begin(), std::plus{});
                double size = 0;
                for (const auto& row : a.rows) {
                    size = std::max(size, std::transform_reduce(row.begin(), row.end(), 0.0, std::plus{}, [](const Entry& e) { return std::abs(e.value); }));
                }
                const double error = largest(residual(a, b, x));
                return error <= 1e-10 * (size * largest(x) + largest(b)) ? Result<Vector>{x} : make_error<Vector>(MathError::not_converged);
            });
        });
    });
}

// --- Preconditioners -----------------------------------------------------------------------

auto jacobi_preconditioner(const SparseRows& a) -> Result<MatVec> {
    if (!good_square(a)) {
        return domain<MatVec>();
    }
    return diagonal_of(a).transform([](Vector d) {
        return MatVec{[held = std::make_shared<const Vector>(std::move(d))](std::span<const double> r, std::span<double> z) {
            std::ranges::transform(r, *held, z.begin(), std::divides{});
        }};
    });
}

namespace {

struct Swept {
    SparseRows matrix;
    Vector diagonal;
};

}  // namespace

auto ssor_preconditioner(SparseRows a, double omega) -> Result<MatVec> {
    if (!good_square(a) || !(omega > 0 && omega < 2)) {
        return domain<MatVec>();
    }
    return diagonal_of(a).transform([&](Vector d) {
        return MatVec{[held = std::make_shared<const Swept>(std::move(a), std::move(d)), omega](std::span<const double> r, std::span<double> z) {
            // (D + omega L) D^-1 (D + omega U) z = omega (2 - omega) r
            const auto& [matrix, diagonal] = *held;
            for (std::size_t i = 0; i < z.size(); ++i) {
                double sum = omega * (2 - omega) * r[i];
                for (const auto& [j, v] : matrix.rows[i] | std::views::take_while([i](const Entry& e) { return e.column < i; })) {
                    sum -= omega * v * z[j];
                }
                z[i] = sum / diagonal[i];
            }
            for (std::size_t i = z.size(); i-- > 0;) {
                double sum = 0;
                for (const auto& [j, v] : matrix.rows[i] | std::views::reverse | std::views::take_while([i](const Entry& e) { return e.column > i; })) {
                    sum += omega * v * z[j];
                }
                z[i] -= sum / diagonal[i];
            }
        }};
    });
}

auto ilu0_preconditioner(SparseRows a) -> Result<MatVec> {
    if (!good_square(a)) {
        return domain<MatVec>();
    }
    return diagonal_of(a).and_then([&](const auto&) -> Result<MatVec> {
        Vector pivots;
        for (std::size_t i = 0; i < a.rows.size(); ++i) {
            auto& row = a.rows[i];
            for (Entry& e : row | std::views::take_while([i](const Entry& x) { return x.column < i; })) {
                e.value /= pivots[e.column];
                // Subtract e.value times the part of row e.column right of its diagonal, on the pattern of this row.
                auto at = row.begin();
                for (const Entry& u : a.rows[e.column]) {
                    if (u.column <= e.column) {
                        continue;
                    }
                    at = std::ranges::lower_bound(at, row.end(), u.column, {}, &Entry::column);
                    if (at == row.end()) {
                        break;
                    }
                    if (at->column == u.column) {
                        at->value -= e.value * u.value;
                    }
                }
            }
            pivots.push_back(std::ranges::lower_bound(row, i, {}, &Entry::column)->value);
            if (pivots.back() == 0 || !std::isfinite(pivots.back())) {
                return make_error<MatVec>(MathError::division_by_zero);
            }
        }
        return MatVec{[held = std::make_shared<const Swept>(std::move(a), std::move(pivots))](std::span<const double> r, std::span<double> z) {
            const auto& [matrix, diagonal] = *held;
            for (std::size_t i = 0; i < z.size(); ++i) {
                double sum = r[i];
                for (const auto& [j, v] : matrix.rows[i] | std::views::take_while([i](const Entry& e) { return e.column < i; })) {
                    sum -= v * z[j];
                }
                z[i] = sum;
            }
            for (std::size_t i = z.size(); i-- > 0;) {
                double sum = z[i];
                for (const auto& [j, v] : matrix.rows[i] | std::views::reverse | std::views::take_while([i](const Entry& e) { return e.column > i; })) {
                    sum -= v * z[j];
                }
                z[i] = sum / diagonal[i];
            }
        }};
    });
}

namespace {

auto usable(const SparseRows& a, std::span<const double> b, const MatVec& m, double tolerance) -> bool {
    return good_square(a) && b.size() == a.rows.size() && finite(b) && m && tolerance >= 0 && std::isfinite(tolerance);
}
auto finished(const SparseRows& a, std::span<const double> b, Vector x, std::size_t iterations, double tolerance) -> Result<IterativeResult> {
    if (!finite(x)) {
        return IterativeResult{.x = Vector(b.size(), 0.0), .iterations = iterations, .residual = norm(b), .converged = norm(b) == 0};
    }
    const double error = norm(residual(a, b, x));
    return IterativeResult{.x = std::move(x), .iterations = iterations, .residual = error, .converged = error <= tolerance * norm(b)};
}
// Solves a m y = b by `method` and returns x = m y.
auto from_the_right(const SparseRows& a, std::span<const double> b, const MatVec& m, double tolerance,
                    const std::function<Result<IterativeResult>(const MatVec&)>& method) -> Result<IterativeResult> {
    Vector middle(b.size());
    const MatVec both = [&](std::span<const double> x, std::span<double> y) {
        m(x, middle);
        times(a, middle, y);
    };
    return method(both).and_then([&](const IterativeResult& y) {
        Vector x(b.size());
        m(y.x, x);
        return finished(a, b, std::move(x), y.iterations, tolerance);
    });
}

}  // namespace

auto preconditioned_cg(const SparseRows& a, std::span<const double> b, const MatVec& m, double tolerance, std::size_t max_iterations)
    -> Result<IterativeResult> {
    if (!usable(a, b, m, tolerance)) {
        return domain<IterativeResult>();
    }
    const double stop = tolerance * norm(b);
    Vector x(b.size(), 0.0);
    Vector r(b.begin(), b.end());
    Vector z(b.size());
    Vector q(b.size());
    m(r, z);
    Vector p = z;
    double energy = dot(r, z);
    std::size_t k = 0;
    while (k < max_iterations && norm(r) > stop && energy > 0) {
        ++k;
        times(a, p, q);
        const double curvature = dot(p, q);
        if (!(curvature > 0)) {  // not positive definite, or no digits left
            break;
        }
        const double step = energy / curvature;
        for (const auto& [xi, ri, pi, qi] : std::views::zip(x, r, p, q)) {
            xi += step * pi;
            ri -= step * qi;
        }
        m(r, z);
        const double next = dot(r, z);
        std::ranges::transform(z, p, p.begin(), [&](double zi, double pi) { return zi + next / energy * pi; });
        energy = next;
    }
    return finished(a, b, std::move(x), k, tolerance);
}

auto preconditioned_gmres(const SparseRows& a, std::span<const double> b, const MatVec& m, double tolerance, std::size_t max_iterations,
                          std::size_t restart) -> Result<IterativeResult> {
    if (!usable(a, b, m, tolerance) || restart == 0 || restart > 1000) {
        return domain<IterativeResult>();
    }
    return from_the_right(a, b, m, tolerance, [&](const MatVec& both) { return gmres(both, b, tolerance, max_iterations, restart); });
}

auto preconditioned_bicgstab(const SparseRows& a, std::span<const double> b, const MatVec& m, double tolerance, std::size_t max_iterations)
    -> Result<IterativeResult> {
    if (!usable(a, b, m, tolerance)) {
        return domain<IterativeResult>();
    }
    return from_the_right(a, b, m, tolerance, [&](const MatVec& both) { return bicgstab(both, b, tolerance, max_iterations); });
}

// --- Multigrid ----------------------------------------------------------------------------------

namespace {

auto entries_of(const SparseRows& a) -> double {
    return std::transform_reduce(a.rows.begin(), a.rows.end(), 0.0, std::plus{}, [](const auto& row) { return static_cast<double>(row.size()); });
}
auto good_options(const MultigridOptions& o) -> bool {
    return o.before >= 1 && o.before <= 10 && o.after >= 1 && o.after <= 10 && (o.recursion == 1 || o.recursion == 2) && o.strength >= 0 && o.strength < 1 &&
           o.coarsest >= 1 && o.coarsest <= 5000;
}

// Groups of strongly coupled neighbours: first whole neighbourhoods, then the nodes that are left join one.
auto aggregates(const SparseRows& a, const Vector& diagonal, double strength) -> std::pair<std::vector<std::size_t>, std::size_t> {
    constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
    const std::size_t n = a.rows.size();
    std::vector<std::size_t> group(n, none);
    std::size_t count = 0;
    const auto coupled = [&](std::size_t i, const Entry& e) {
        return e.column != i && e.value * e.value > strength * strength * std::abs(diagonal[i] * diagonal[e.column]);
    };
    for (std::size_t i = 0; i < n; ++i) {
        if (group[i] == none && std::ranges::none_of(a.rows[i], [&](const Entry& e) { return coupled(i, e) && group[e.column] != none; })) {
            group[i] = count;
            for (const Entry& e : a.rows[i]) {
                if (coupled(i, e)) {
                    group[e.column] = count;
                }
            }
            ++count;
        }
    }
    const std::vector<std::size_t> first = group;
    for (std::size_t i = 0; i < n; ++i) {
        if (first[i] != none) {
            continue;
        }
        double best = 0;
        for (const Entry& e : a.rows[i]) {
            if (coupled(i, e) && first[e.column] != none && std::abs(e.value) > best) {
                best = std::abs(e.value);
                group[i] = first[e.column];
            }
        }
        if (group[i] == none) {
            group[i] = count++;
        }
    }
    return {std::move(group), count};
}

}  // namespace

auto Multigrid::make(SparseRows a, std::vector<Prolongation> prolongations, const MultigridOptions& options) -> Result<Multigrid> {
    if (!good_square(a) || !good_options(options)) {
        return domain<Multigrid>();
    }
    Multigrid out;
    out.options_ = options;
    out.size_ = a.rows.size();
    const double finest = std::max(1.0, entries_of(a));
    double total = entries_of(a);
    return try_find_first(prolongations, [&](Prolongation& p) -> Result<std::optional<Multigrid>> {
        if (p.rows.rows.size() != a.rows.size() || p.columns == 0 || p.columns >= a.rows.size() || !good(p.rows, p.columns)) {
            return domain<Multigrid>();
        }
        return diagonal_of(a).and_then([&](auto diagonal) -> Result<std::optional<Multigrid>> {
            SparseRows restriction = transposed(p.rows, p.columns);
            SparseRows coarse = product(restriction, product(a, p.rows, p.columns), p.columns);
            if (!good(coarse, p.columns)) {
                return domain<Multigrid>();
            }
            out.levels_.push_back({.matrix = std::move(a), .diagonal = std::move(diagonal), .prolongation = std::move(p.rows), .restriction = std::move(restriction)});
            a = std::move(coarse);
            total += entries_of(a);
            return {};
        });
    }).and_then([&](auto decided) -> Result<Multigrid> {
        if (decided) {
            return *std::move(decided);
        }
        out.complexity_ = total / finest;
        return SparseLu::factorize(a).transform([&](SparseLu lu) {
            out.coarsest_ = std::move(lu);
            return std::move(out);
        });
    });
}

auto Multigrid::algebraic(SparseRows a, const MultigridOptions& options) -> Result<Multigrid> {
    if (!good_square(a) || !good_options(options)) {
        return domain<Multigrid>();
    }
    std::vector<Prolongation> prolongations;
    SparseRows level = a;
    while (level.rows.size() > options.coarsest) {
        const auto diagonal = diagonal_of(level);
        if (!diagonal) {
            return make_error<Multigrid>(diagonal.error());
        }
        const auto [group, count] = aggregates(level, *diagonal, options.strength);
        if (count >= level.rows.size()) {  // nothing is coupled; the direct solver takes the rest
            break;
        }
        // P = (I - omega D^-1 A) T, with omega = 4/3 over a bound of the spectrum of D^-1 A.
        double bound = 0;
        for (const auto& [row, d] : std::views::zip(level.rows, *diagonal)) {
            bound = std::max(bound, std::transform_reduce(row.begin(), row.end(), 0.0, std::plus{}, [](const Entry& e) { return std::abs(e.value); }) / std::abs(d));
        }
        SparseRows p;
        Accumulator line(count);
        for (const auto& [i, row] : std::views::zip(std::views::iota(std::size_t{0}), level.rows)) {
            line.add(group[i], 1);
            for (const Entry& e : row) {
                line.add(group[e.column], -4.0 / 3 / bound * e.value / (*diagonal)[i]);
            }
            p.rows.push_back(line.take());
        }
        level = product(transposed(p, count), product(level, p, count), count);
        if (!good(level, count)) {
            return domain<Multigrid>();
        }
        prolongations.push_back({.rows = std::move(p), .columns = count});
    }
    return make(std::move(a), std::move(prolongations), options);
}

auto Multigrid::descend(std::size_t level, std::span<const double> b, std::span<double> x) const -> void {
    if (level == levels_.size()) {
        // Called once, with x = 0. The size is right and b finite unless the cycle has overflowed, which the caller sees in x.
        const auto solved = coarsest_.solve(b);
        std::ranges::transform(x, solved.value_or(Vector(x.size(), std::numeric_limits<double>::quiet_NaN())), x.begin(), std::plus{});
        return;
    }
    const auto& [a, diagonal, prolongation, restriction] = levels_[level];
    const auto relax = [&](std::size_t i) { x[i] += (b[i] - times(a.rows[i], x)) / diagonal[i]; };
    for (std::size_t k = 0; k < options_.before; ++k) {
        std::ranges::for_each(std::views::iota(std::size_t{0}, x.size()), relax);
    }
    Vector coarse_b(restriction.rows.size());
    times(restriction, residual(a, b, x), coarse_b);
    Vector coarse_x(coarse_b.size(), 0.0);
    for (std::size_t k = 0; k < options_.recursion; ++k) {
        if (k > 0 && level + 1 == levels_.size()) {
            break;  // the coarsest level was solved exactly
        }
        descend(level + 1, coarse_b, coarse_x);
    }
    for (const auto& [row, slot] : std::views::zip(prolongation.rows, x)) {
        slot += times(row, coarse_x);
    }
    for (std::size_t k = 0; k < options_.after; ++k) {
        std::ranges::for_each(std::views::iota(std::size_t{0}, x.size()) | std::views::reverse, relax);
    }
}

auto Multigrid::cycle(std::span<const double> b) const -> Result<Vector> {
    if (b.size() != size_ || b.empty() || !finite(b)) {
        return domain<Vector>();
    }
    Vector x(b.size(), 0.0);
    descend(0, b, x);
    return finite(x) ? Result<Vector>{std::move(x)} : domain<Vector>();
}

auto Multigrid::preconditioner() const -> MatVec {
    return [held = std::make_shared<const Multigrid>(*this)](std::span<const double> r, std::span<double> z) {
        std::ranges::fill(z, 0.0);
        if (r.size() == held->size_ && z.size() == held->size_ && !r.empty()) {
            held->descend(0, r, z);
        }
    };
}

auto solve_multigrid(const SparseRows& a, const Multigrid& multigrid, std::span<const double> b, double tolerance, std::size_t max_cycles)
    -> Result<IterativeResult> {
    if (!good_square(a) || b.size() != a.rows.size() || !finite(b) || !(tolerance >= 0) || !std::isfinite(tolerance)) {
        return domain<IterativeResult>();
    }
    Vector x(b.size(), 0.0);
    Vector r(b.begin(), b.end());
    std::size_t k = 0;
    while (k < max_cycles && norm(r) > tolerance * norm(b)) {
        const auto step = multigrid.cycle(r);
        if (!step) {
            return k == 0 ? make_error<IterativeResult>(step.error()) : finished(a, b, std::move(x), k, tolerance);
        }
        ++k;
        std::ranges::transform(x, *step, x.begin(), std::plus{});
        r = residual(a, b, x);
        if (!finite(r)) {
            break;
        }
    }
    return finished(a, b, std::move(x), k, tolerance);
}

}  // namespace nimblecas
