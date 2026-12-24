// Factorizations on spans of rows, iterative refinement and active sets.
// @author Olumuyiwa Oluwasanmi

module nimblecas.dense_solvers;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.port.linear_solver;
import nimblecas.statbase;

namespace nimblecas {

namespace {

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
using Vector = std::vector<double>;
using Solver = std::function<Vector(std::span<const double>)>;

auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
auto usable(const RealMatrix& a) -> bool { return a.rows() > 0 && a.cols() > 0 && a.finite(); }
auto largest(std::span<const double> x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
}
auto total(std::span<const double> x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double m, double v) { return m + std::abs(v); });
}
auto dot(std::span<const double> x, std::span<const double> y) -> double {
    double sum = 0.0;
    for (const auto [a, b] : std::views::zip(x, y)) {
        sum += a * b;
    }
    return sum;
}
// Without overflow and underflow of the squares.
auto length(std::span<const double> x) -> double {
    const double size = largest(x);
    if (size == 0.0) {
        return 0.0;
    }
    double sum = 0.0;
    for (const double v : x) {
        sum += (v / size) * (v / size);
    }
    return size * std::sqrt(sum);
}
// y -= factor x
auto subtract(std::span<double> y, double factor, std::span<const double> x) -> void {
    for (auto [a, b] : std::views::zip(y, x)) {
        a -= factor * b;
    }
}

// b - row x, as if in twice the precision (Ogita, Rump, Oishi).
auto residual_of(std::span<const double> row, std::span<const double> x, double b) -> double {
    double sum = b;
    double lost = 0.0;
    for (const auto [a, v] : std::views::zip(row, x)) {
        const double product = -a * v;
        const double low = std::fma(-a, v, -product);
        const double next = sum + product;
        const double part = next - sum;
        lost += (sum - (next - part)) + (product - part) + low;
        sum = next;
    }
    return sum + lost;
}

// The 1-norm of a matrix known by its products and those of its transpose, from below (Hager, Higham).
auto one_norm(std::size_t n, const Solver& times, const Solver& transposed_times) -> double {
    Vector x(n, 1.0 / static_cast<double>(n));
    double norm = 0.0;
    for (int step = 0; step < 5; ++step) {
        Vector y = times(x);
        const double size = total(y);
        if (!(size > norm)) {
            return std::isnan(size) ? size : norm;
        }
        norm = size;
        for (double& v : y) {
            v = std::copysign(1.0, v);
        }
        const Vector z = transposed_times(y);
        const auto best = std::ranges::max_element(z, {}, [](double v) { return std::abs(v); });
        if (std::abs(*best) <= dot(z, x)) {
            break;
        }
        std::ranges::fill(x, 0.0);
        *std::next(x.begin(), best - z.begin()) = 1.0;
    }
    // A vector that the steps above cannot be blind to at the same time.
    for (const auto [i, v] : x | std::views::enumerate) {
        v = (i % 2 == 0 ? 1.0 : -1.0) * (1.0 + static_cast<double>(i) / static_cast<double>(std::max<std::size_t>(n, 2) - 1));
    }
    return std::max(norm, 2.0 * total(times(x)) / (3.0 * static_cast<double>(n)));
}

// Refines the solution of a x = b until the corrections stop shrinking.
auto refined(const RealMatrix& a, std::span<const double> b, const Solver& solve, const Solver& solve_transposed) -> Result<DenseSolution> {
    const auto singular = make_error<DenseSolution>(MathError::domain_error);
    const std::size_t n = a.rows();
    if (b.size() != n || !finite(b)) {
        return singular;
    }
    DenseSolution s{.x = solve(b)};
    double before = std::numeric_limits<double>::infinity();
    double rate = 0.5;
    for (int step = 0; step < 10; ++step) {
        if (!finite(s.x)) {
            return make_error<DenseSolution>(MathError::overflow);
        }
        Vector r;
        for (std::size_t i = 0; i < n; ++i) {
            r.push_back(residual_of(a.row(i), s.x, b[i]));
        }
        const Vector correction = solve(r);
        const double size = largest(correction);
        if (!finite(correction)) {
            return make_error<DenseSolution>(MathError::overflow);
        }
        const double rounding = kEpsilon * largest(s.x);
        if (step > 0) {
            rate = size / before;
        }
        if (size > 0.5 * before) {
            if (size > 4.0 * rounding) {
                return singular;
            }
            break;
        }
        subtract(s.x, -1.0, correction);
        before = size;
        if (size <= rounding) {
            break;
        }
    }
    s.error = 2.0 * before * std::min(rate, 0.5) + kEpsilon * largest(s.x);
    const double size = largest(s.x);
    if (size == 0.0) {
        s.condition = 1.0;
        return s;
    }
    // The largest element of |a^-1| w with w = |a| |x| + |b|: the 1-norm of diag(w) a^-T.
    Vector w;
    for (std::size_t i = 0; i < n; ++i) {
        double sum = std::abs(b[i]);
        for (const auto [v, x] : std::views::zip(a.row(i), s.x)) {
            sum += std::abs(v * x);
        }
        w.push_back(sum);
    }
    const auto weighted = [&w](Vector v) {
        std::ranges::transform(v, w, v.begin(), std::multiplies{});
        return v;
    };
    s.condition = one_norm(
                      n, [&](std::span<const double> v) { return weighted(solve_transposed(v)); },
                      [&](std::span<const double> v) { return solve(weighted(Vector(v.begin(), v.end()))); }) /
                  size;
    if (!(s.condition * kEpsilon < 0.1)) {
        return singular;
    }
    return s;
}

}  // namespace

// --- LU --------------------------------------------------------------------------------------------------------

auto solve_by_elimination(std::span<const double> a, std::span<const double> b) -> Result<ports::LinearSolution> {
    const std::size_t n = b.size();
    if (n == 0 || a.size() / n != n || a.size() % n != 0 || !finite(a) || !finite(b)) {
        return make_error<ports::LinearSolution>(MathError::domain_error);
    }
    Vector work(a.begin(), a.end());
    Vector x(b.begin(), b.end());
    // By iterators, whose use is not checked: with a checked view of each row a system of 20 equations takes a third
    // longer. `from(i, k)` is entry k of row i, for i and k below n.
    const auto from = [&](std::size_t i, std::size_t k) { return work.begin() + static_cast<std::ptrdiff_t>(i * n + k); };
    const auto width = static_cast<std::ptrdiff_t>(n);
    Vector sizes;
    sizes.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        sizes.push_back(largest({from(i, 0), n}));
    }
    double smallest = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t best = k;
        double size = 0.0;
        for (std::size_t i = k; i < n; ++i) {
            if (const double v = std::abs(*from(i, k)); v > size) {
                best = i;
                size = v;
            }
        }
        if (!(size > 0.0) || !std::isfinite(size)) {
            return make_error<ports::LinearSolution>(MathError::domain_error);
        }
        if (best != k) {
            std::swap_ranges(from(k, 0), from(k, 0) + width, from(best, 0));
            std::swap(x[k], x[best]);
            std::swap(sizes[k], sizes[best]);
        }
        smallest = std::min(smallest, size / sizes[k]);
        const auto top = from(k, k);
        const auto end = from(k, 0) + width;
        const double pivot = *top;
        for (std::size_t i = k + 1; i < n; ++i) {
            const auto below = from(i, k);
            const double factor = *below / pivot;
            if (factor != 0.0) {
                std::transform(top, end, below, below, [factor](double t, double v) { return std::fma(-factor, t, v); });
                x[i] = std::fma(-factor, x[k], x[i]);
            }
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        double sum = x[i];
        auto entry = from(i, i) + 1;
        for (std::size_t j = i + 1; j < n; ++j, ++entry) {
            sum = std::fma(-*entry, x[j], sum);
        }
        x[i] = sum / *from(i, i);
    }
    if (!finite(x)) {
        return make_error<ports::LinearSolution>(MathError::overflow);
    }
    return ports::LinearSolution{.x = std::move(x), .smallest_pivot = smallest};
}

auto RealLu::factorize(RealMatrix a) -> Result<RealLu> {
    if (!usable(a) || a.rows() != a.cols()) {
        return make_error<RealLu>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    RealLu f;
    f.lu_ = a;
    f.transposed_ = real_transpose(a);
    f.a_ = std::move(a);
    f.order_ = std::views::iota(std::size_t{0}, n) | std::ranges::to<std::vector>();
    for (std::size_t k = 0; k < n; ++k) {
        const auto pivot = std::ranges::max(std::views::iota(k, n), {}, [&](std::size_t i) { return std::abs(f.lu_.at(i, k)); });
        if (pivot != k) {
            std::ranges::swap_ranges(f.lu_.row(k), f.lu_.row(pivot));
            std::swap(f.order_[k], f.order_[pivot]);
            f.sign_ = -f.sign_;
        }
        const double head = f.lu_.at(k, k);
        if (head == 0.0) {
            return make_error<RealLu>(MathError::domain_error);
        }
        const auto pivot_row = std::as_const(f.lu_).row(k).subspan(k + 1);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double factor = f.lu_.at(i, k) / head;
            f.lu_.set(i, k, factor);
            if (factor != 0.0) {
                subtract(f.lu_.row(i).subspan(k + 1), factor, pivot_row);
            }
        }
    }
    if (!f.lu_.finite()) {
        return make_error<RealLu>(MathError::overflow);
    }
    return f;
}
auto RealLu::substitute(std::span<const double> b) const -> Vector {
    Vector x;
    for (const auto [i, from] : order_ | std::views::enumerate) {
        x.push_back(b[from] - dot(lu_.row(static_cast<std::size_t>(i)), x));
    }
    for (std::size_t i = x.size(); i-- > 0;) {
        const auto tail = lu_.row(i).subspan(i);
        x[i] = (x[i] - dot(tail.subspan(1), std::span{x}.subspan(i + 1))) / tail.front();
    }
    return x;
}
auto RealLu::substitute_transposed(std::span<const double> b) const -> Vector {
    Vector y(b.begin(), b.end());
    for (std::size_t i = 0; i < y.size(); ++i) {
        const auto tail = lu_.row(i).subspan(i);
        y[i] /= tail.front();
        subtract(std::span{y}.subspan(i + 1), y[i], tail.subspan(1));
    }
    for (std::size_t i = y.size(); i-- > 0;) {
        subtract(std::span{y}.first(i), y[i], lu_.row(i).first(i));
    }
    Vector x(y.size());
    for (const auto [value, to] : std::views::zip(y, order_)) {
        x[to] = value;
    }
    return x;
}
auto RealLu::solve(std::span<const double> b) const -> Result<DenseSolution> {
    return refined(a_, b, [this](auto v) { return substitute(v); }, [this](auto v) { return substitute_transposed(v); });
}
auto RealLu::solve_transposed(std::span<const double> b) const -> Result<DenseSolution> {
    return refined(transposed_, b, [this](auto v) { return substitute_transposed(v); }, [this](auto v) { return substitute(v); });
}
auto RealLu::inverse() const -> Result<RealMatrix> {
    const std::size_t n = a_.rows();
    RealMatrix rows(n, n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        // Row i of the inverse solves a' x = e_i.
        Vector e(n);
        e[i] = 1.0;
        return solve_transposed(e).transform([&](const auto& row) { std::ranges::copy(row.x, rows.row(i).begin()); });
    }).and_then([&]() -> Result<RealMatrix> { return std::move(rows); });
}
auto RealLu::log_determinant() const -> std::pair<double, int> {
    double sum = 0.0;
    int sign = sign_;
    for (std::size_t i = 0; i < a_.rows(); ++i) {
        const double pivot = lu_.at(i, i);
        sum += std::log(std::abs(pivot));
        sign = pivot < 0.0 ? -sign : sign;
    }
    return {sum, sign};
}
auto RealLu::condition() const -> double {
    double norm = 0.0;
    for (std::size_t j = 0; j < a_.cols(); ++j) {
        norm = std::max(norm, total(transposed_.row(j)));
    }
    return norm * one_norm(a_.rows(), [this](auto v) { return substitute(v); }, [this](auto v) { return substitute_transposed(v); });
}

// --- Symmetric matrices ---------------------------------------------------------------------------------------

namespace {

// Exchanges rows and columns k < p of the symmetric matrix whose lower triangle this is, and the rows of L before.
auto exchange(RealMatrix& a, std::size_t k, std::size_t p) -> void {
    const auto trade = [&a](std::pair<std::size_t, std::size_t> s, std::pair<std::size_t, std::size_t> t) {
        const double value = a.at(s.first, s.second);
        a.set(s.first, s.second, a.at(t.first, t.second));
        a.set(t.first, t.second, value);
    };
    std::ranges::swap_ranges(a.row(k).first(k), a.row(p).first(k));
    for (std::size_t j = k + 1; j < p; ++j) {
        trade({j, k}, {p, j});
    }
    for (std::size_t i = p + 1; i < a.rows(); ++i) {
        trade({i, k}, {i, p});
    }
    trade({k, k}, {p, p});
}
// The largest element of column k below row `from`, and its row.
auto largest_below(const RealMatrix& a, std::size_t k, std::size_t from) -> std::pair<double, std::size_t> {
    std::pair<double, std::size_t> best{0.0, from};
    for (std::size_t i = from; i < a.rows(); ++i) {
        if (std::abs(a.at(i, k)) > best.first) {
            best = {std::abs(a.at(i, k)), i};
        }
    }
    return best;
}

}  // namespace

auto SymmetricFactors::factorize(RealMatrix a) -> Result<SymmetricFactors> {
    if (!usable(a) || a.rows() != a.cols() || a != real_transpose(a)) {
        return make_error<SymmetricFactors>(MathError::domain_error);
    }
    static const double kGrowth = (1.0 + std::sqrt(17.0)) / 8.0;
    const std::size_t n = a.rows();
    SymmetricFactors f;
    f.factors_ = a;
    f.a_ = std::move(a);
    f.order_ = std::views::iota(std::size_t{0}, n) | std::ranges::to<std::vector>();
    RealMatrix& m = f.factors_;
    for (std::size_t k = 0; k < n;) {
        const double head = std::abs(m.at(k, k));
        const auto [below, r] = largest_below(m, k, k + 1);
        std::size_t block = 1;
        std::size_t pivot = k;
        if (below > 0.0 && head < kGrowth * below) {
            // The largest element beside the diagonal in row and column r of what is left.
            const double beside = std::max(largest(std::as_const(m).row(r).subspan(k, r - k)), largest_below(m, r, r + 1).first);
            if (head * (beside / below) < kGrowth * below) {
                pivot = r;
                block = std::abs(m.at(r, r)) >= kGrowth * beside ? 1 : 2;
            }
        }
        const std::size_t place = k + block - 1;
        if (pivot != place) {
            exchange(m, place, pivot);
            std::swap(f.order_[place], f.order_[pivot]);
        }
        const std::size_t next = k + block;
        if (block == 1) {
            const double d = m.at(k, k);
            if (d != 0.0) {
                const Vector column = m.column(k);
                for (std::size_t i = next; i < n; ++i) {
                    const double l = column[i] / d;
                    subtract(m.row(i).subspan(next, i - k), l, std::span{column}.subspan(next));
                    m.set(i, k, l);
                }
            }
        } else {
            const double e = m.at(place, k);  // the largest element of the block
            const double d0 = m.at(k, k) / e;
            const double d1 = m.at(place, place) / e;
            const double det = d0 * d1 - 1.0;
            const Vector first = m.column(k);
            const Vector second = m.column(place);
            for (std::size_t i = next; i < n; ++i) {
                const double l0 = (d1 * first[i] - second[i]) / (det * e);
                const double l1 = (d0 * second[i] - first[i]) / (det * e);
                const auto rest = m.row(i).subspan(next, i - place);
                subtract(rest, l0, std::span{first}.subspan(next));
                subtract(rest, l1, std::span{second}.subspan(next));
                m.set(i, k, l0);
                m.set(i, place, l1);
            }
        }
        f.blocks_.push_back(block);
        k = next;
    }
    if (!m.finite()) {
        return make_error<SymmetricFactors>(MathError::overflow);
    }
    return f;
}
auto SymmetricFactors::forward(Vector& x, std::size_t from) const -> void {
    std::size_t k = 0;
    for (const std::size_t block : blocks_) {
        for (std::size_t i = k; i < k + block && k > from; ++i) {
            x[i] -= dot(factors_.row(i).subspan(from, k - from), std::span{x}.subspan(from, k - from));
        }
        k += block;
    }
}
auto SymmetricFactors::divide(std::span<double> part, std::size_t k) const -> void {
    if (part.size() == 1) {
        part[0] /= factors_.at(k, k);
        return;
    }
    const std::size_t last = k + 1;
    const double e = factors_.at(last, k);
    const double d0 = factors_.at(k, k) / e;
    const double d1 = factors_.at(last, last) / e;
    const double det = (d0 * d1 - 1.0) * e;
    const double x0 = (d1 * part[0] - part[1]) / det;
    part[1] = (d0 * part[1] - part[0]) / det;
    part[0] = x0;
}
auto SymmetricFactors::substitute(std::span<const double> b) const -> Vector {
    Vector x;
    for (const std::size_t from : order_) {
        x.push_back(b[from]);
    }
    forward(x, 0);
    const auto y = std::span{x};
    std::size_t k = 0;
    for (const std::size_t block : blocks_) {
        divide(y.subspan(k, block), k);
        k += block;
    }
    for (const std::size_t block : blocks_ | std::views::reverse) {
        k -= block;
        for (std::size_t i = k; i < k + block; ++i) {
            subtract(y.first(k), x[i], factors_.row(i).first(k));
        }
    }
    Vector result(x.size());
    for (const auto [value, to] : std::views::zip(x, order_)) {
        result[to] = value;
    }
    return result;
}
auto SymmetricFactors::solve(std::span<const double> b) const -> Result<DenseSolution> {
    if (inertia().zero > 0) {
        return make_error<DenseSolution>(MathError::domain_error);
    }
    const auto solver = [this](auto v) { return substitute(v); };
    return refined(a_, b, solver, solver);
}
auto SymmetricFactors::inverse_diagonal() const -> Result<Vector> {
    if (inertia().zero > 0) {
        return make_error<Vector>(MathError::domain_error);
    }
    // e_i' a^-1 e_i = z' D^-1 z with L z = P e_i, which begins at the block of i.
    Vector diagonal(order_.size());
    std::size_t start = 0;
    for (const std::size_t first : blocks_) {
        for (std::size_t i = start; i < start + first; ++i) {
            Vector z(order_.size());
            z[i] = 1.0;
            forward(z, start);
            Vector w = z;
            std::size_t k = 0;
            for (const std::size_t block : blocks_) {
                divide(std::span{w}.subspan(k, block), k);
                k += block;
            }
            diagonal[order_[i]] = dot(z, w);
        }
        start += first;
    }
    return finite(diagonal) ? Result<Vector>{std::move(diagonal)} : make_error<Vector>(MathError::overflow);
}
auto SymmetricFactors::inertia() const -> MatrixInertia {
    MatrixInertia count;
    std::size_t k = 0;
    for (const std::size_t block : blocks_) {
        if (block == 2) {  // its determinant is negative
            ++count.positive;
            ++count.negative;
        } else {
            const double d = factors_.at(k, k);
            ++(d > 0.0 ? count.positive : d < 0.0 ? count.negative : count.zero);
        }
        k += block;
    }
    return count;
}

auto cholesky_update(RealMatrix l, std::vector<double> x, bool downdate) -> Result<RealMatrix> {
    const auto bad = make_error<RealMatrix>(MathError::domain_error);
    const std::size_t n = l.rows();
    if (!usable(l) || l.cols() != n || x.size() != n || !finite(x)) {
        return bad;
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (!(l.at(i, i) > 0.0) || largest(std::as_const(l).row(i).subspan(i + 1)) > 0.0) {
            return bad;
        }
    }
    for (std::size_t k = 0; k < n; ++k) {
        const double d = l.at(k, k);
        const double r = downdate ? std::sqrt(d - x[k]) * std::sqrt(d + x[k]) : std::hypot(d, x[k]);
        if (!(r > 0.0)) {
            return bad;
        }
        const double c = r / d;
        const double s = x[k] / d;
        l.set(k, k, r);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double updated = (l.at(i, k) + (downdate ? -s : s) * x[i]) / c;
            x[i] = c * x[i] - s * updated;
            l.set(i, k, updated);
        }
    }
    return l.finite() ? Result<RealMatrix>{std::move(l)} : make_error<RealMatrix>(MathError::overflow);
}

// --- Least squares --------------------------------------------------------------------------------------------

namespace {

// a P = Q R with column pivoting, up to the rank. Row j of `columns` is column j of a P: R above the diagonal, from
// there on the vector v_j of the reflection 1 - v v' / scale_j.
struct PivotedQr {
    RealMatrix columns;
    Vector diagonal;
    Vector scale;
    std::vector<std::size_t> order;
    std::size_t rank = 0;
    double smallest_kept = 0.0;
    double largest_dropped = 0.0;

    auto reflect(std::size_t k, std::span<double> y) const -> void {
        const auto v = columns.row(k).subspan(k);
        const auto tail = y.subspan(k);
        subtract(tail, dot(v, tail) / scale[k], v);
    }
    auto apply_transposed(Vector& y) const -> void {  // y = Q' y
        for (std::size_t k = 0; k < rank; ++k) {
            reflect(k, y);
        }
    }
    auto apply_q(Vector& y) const -> void {
        for (std::size_t k = rank; k-- > 0;) {
            reflect(k, y);
        }
    }
    // R11 z = y and R11' z = y, for the leading `rank` elements.
    auto back(Vector y) const -> Vector {
        y.resize(rank);
        for (std::size_t j = rank; j-- > 0;) {
            y[j] /= diagonal[j];
            subtract(std::span{y}.first(j), y[j], columns.row(j).first(j));
        }
        return y;
    }
    auto forward(Vector y) const -> Vector {
        y.resize(rank);
        for (std::size_t j = 0; j < rank; ++j) {
            y[j] = (y[j] - dot(columns.row(j).first(j), std::span{y}.first(j))) / diagonal[j];
        }
        return y;
    }
};
auto pivoted_qr(RealMatrix columns, double tolerance) -> PivotedQr {
    const std::size_t n = columns.rows();
    const std::size_t m = columns.cols();
    PivotedQr f{.columns = std::move(columns)};
    f.order = std::views::iota(std::size_t{0}, n) | std::ranges::to<std::vector>();
    double longest = 0.0;
    for (std::size_t k = 0; k < std::min(m, n); ++k) {
        std::pair<double, std::size_t> best{-1.0, k};
        for (std::size_t j = k; j < n; ++j) {
            const double size = length(std::as_const(f.columns).row(j).subspan(k));
            if (size > best.first) {
                best = {size, j};
            }
        }
        const auto [size, j] = best;
        longest = k == 0 ? size : longest;
        if (!(size > tolerance * longest)) {
            f.largest_dropped = longest > 0.0 ? size / longest : 0.0;
            break;
        }
        f.smallest_kept = size / longest;
        if (j != k) {
            std::ranges::swap_ranges(f.columns.row(k), f.columns.row(j));
            std::swap(f.order[k], f.order[j]);
        }
        const auto v = f.columns.row(k).subspan(k);
        // v is kept with length about 1; R has -sign(head) size.
        const double head = v.front() / size;
        for (double& value : v) {
            value /= size;
        }
        f.diagonal.push_back(-std::copysign(size, head));
        v.front() = head + std::copysign(1.0, head);
        f.scale.push_back(1.0 + std::abs(head));
        ++f.rank;
        for (std::size_t i = k + 1; i < n; ++i) {
            f.reflect(k, f.columns.row(i));
        }
    }
    return f;
}

auto default_tolerance(const RealMatrix& a) -> double {
    return static_cast<double>(std::max(a.rows(), a.cols())) * kEpsilon;
}
auto product(const RealMatrix& a, std::span<const double> x) -> Vector {
    Vector y;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        y.push_back(dot(a.row(i), x));
    }
    return y;
}
auto residual_length(const RealMatrix& a, std::span<const double> x, std::span<const double> b) -> double {
    Vector r;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        r.push_back(residual_of(a.row(i), x, b[i]));
    }
    return length(r);
}

}  // namespace

auto minimum_norm_least_squares(const RealMatrix& a, std::span<const double> b, double tolerance) -> Result<LeastSquares> {
    if (!usable(a) || b.size() != a.rows() || !finite(b) || !(tolerance >= 0.0 && tolerance < 1.0)) {
        return make_error<LeastSquares>(MathError::domain_error);
    }
    const PivotedQr qr = pivoted_qr(real_transpose(a), tolerance > 0.0 ? tolerance : default_tolerance(a));
    LeastSquares s{.x = Vector(a.cols()), .rank = qr.rank, .smallest_kept = qr.smallest_kept, .largest_dropped = qr.largest_dropped};
    Vector y(b.begin(), b.end());
    qr.apply_transposed(y);
    Vector z;
    if (qr.rank == a.cols()) {
        z = qr.back(std::move(y));
    } else if (qr.rank > 0) {
        // The shortest z with (R11 R12) z = y, by the factorization of the transpose of (R11 R12).
        RealMatrix rows(qr.rank, a.cols());
        for (std::size_t j = 0; j < a.cols(); ++j) {
            for (std::size_t i = 0; i < std::min(j, qr.rank); ++i) {
                rows.set(i, j, qr.columns.at(j, i));
            }
            if (j < qr.rank) {
                rows.set(j, j, qr.diagonal[j]);
            }
        }
        const PivotedQr again = pivoted_qr(std::move(rows), 0.0);
        Vector right;
        for (const std::size_t from : again.order) {
            right.push_back(y[from]);
        }
        z = again.forward(std::move(right));
        z.resize(a.cols());
        again.apply_q(z);
    }
    for (const auto [value, to] : std::views::zip(z, qr.order)) {
        s.x[to] = value;
    }
    s.residual = residual_length(a, s.x, b);
    return finite(s.x) && std::isfinite(s.residual) ? Result<LeastSquares>{std::move(s)} : make_error<LeastSquares>(MathError::overflow);
}

auto equality_least_squares(const RealMatrix& a, std::span<const double> b, const EqualityConstraints& constraints) -> Result<LeastSquares> {
    const auto bad = make_error<LeastSquares>(MathError::domain_error);
    const auto& [c, d] = constraints;
    const std::size_t n = a.cols();
    if (!usable(a) || !usable(c) || c.cols() != n || b.size() != a.rows() || d.size() != c.rows() || !finite(b) || !finite(d)) {
        return bad;
    }
    // c' P = Q R: with x = Q y the constraints fix the first elements of y, and a Q has to do with the others.
    const PivotedQr qr = pivoted_qr(c, default_tolerance(c));
    Vector right;
    for (const std::size_t from : qr.order) {
        right.push_back(d[from]);
    }
    Vector y = qr.forward(std::move(right));
    y.resize(n);
    Vector x = y;
    qr.apply_q(x);
    for (std::size_t i = 0; i < c.rows(); ++i) {
        const double size = length(c.row(i)) * length(x) + std::abs(d[i]);
        if (!(std::abs(residual_of(c.row(i), x, d[i])) <= 100.0 * default_tolerance(c) * size)) {
            return bad;
        }
    }
    LeastSquares s{.x = std::move(x), .rank = qr.rank, .smallest_kept = qr.smallest_kept, .largest_dropped = qr.largest_dropped};
    const auto branch = [&]() -> Result<void> {
        if (qr.rank < n) {
            RealMatrix open(a.rows(), n - qr.rank);
            for (std::size_t i = 0; i < a.rows(); ++i) {
                Vector row(a.row(i).begin(), a.row(i).end());
                qr.apply_transposed(row);
                std::ranges::copy(row | std::views::drop(qr.rank), open.row(i).begin());
            }
            Vector rest;
            for (std::size_t i = 0; i < a.rows(); ++i) {
                rest.push_back(residual_of(a.row(i), s.x, b[i]));
            }
            return minimum_norm_least_squares(open, rest, 0.0).transform([&](const auto& tail) {
                std::ranges::copy(tail.x, std::next(y.begin(), static_cast<std::ptrdiff_t>(qr.rank)));
                qr.apply_q(y);
                s.x = std::move(y);
                s.rank += tail.rank;
                if (tail.rank > 0) {
                    s.smallest_kept = qr.rank > 0 ? std::min(s.smallest_kept, tail.smallest_kept) : tail.smallest_kept;
                }
                s.largest_dropped = std::max(s.largest_dropped, tail.largest_dropped);
            });
        }
        return {};
    };
    return branch().and_then([&]() -> Result<LeastSquares> {
        s.residual = residual_length(a, s.x, b);
        return finite(s.x) && std::isfinite(s.residual) ? Result<LeastSquares>{std::move(s)} : make_error<LeastSquares>(MathError::overflow);
    });
}

auto bounded_least_squares(const RealMatrix& a, std::span<const double> b, const Bounds& bounds) -> Result<BoundedLeastSquares> {
    const auto bad = make_error<BoundedLeastSquares>(MathError::domain_error);
    constexpr double kInfinity = std::numeric_limits<double>::infinity();
    const std::size_t n = a.cols();
    if (!usable(a) || b.size() != a.rows() || !finite(b)) {
        return bad;
    }
    const Vector lower = bounds.lower.empty() ? Vector(n, -kInfinity) : bounds.lower;
    const Vector upper = bounds.upper.empty() ? Vector(n, kInfinity) : bounds.upper;
    if (lower.size() != n || upper.size() != n) {
        return bad;
    }
    BoundedLeastSquares s;
    std::vector<bool> free;
    for (const auto [low, high] : std::views::zip(lower, upper)) {
        if (!(low <= high) || low == kInfinity || high == -kInfinity) {
            return bad;
        }
        free.push_back(low == -kInfinity && high == kInfinity);
        s.x.push_back(free.back() ? 0.0 : std::abs(low) <= std::abs(high) ? low : high);
    }
    const RealMatrix columns = real_transpose(a);
    std::size_t entered = n;           // the variable that was set free last
    std::vector<bool> refused(n);      // set free without a way to go, since the last step
    for (const std::size_t most = 10 * (n + 10); s.iterations < most; ++s.iterations) {
        Vector residual;
        for (std::size_t i = 0; i < a.rows(); ++i) {
            residual.push_back(residual_of(a.row(i), s.x, b[i]));
        }
        const auto chosen = std::views::iota(std::size_t{0}, n) | std::views::filter([&](std::size_t j) { return free[j]; }) | std::ranges::to<std::vector>();
        bool inside = true;
        if (!chosen.empty()) {
            RealMatrix part(a.rows(), chosen.size());
            for (const auto [k, j] : chosen | std::views::enumerate) {
                for (const auto [i, value] : columns.row(j) | std::views::enumerate) {
                    part.set(static_cast<std::size_t>(i), static_cast<std::size_t>(k), value);
                }
            }
            const auto step = minimum_norm_least_squares(part, residual, 0.0);
            if (!step) {
                return std::unexpected(step.error());
            }
            const auto moves = std::views::zip(chosen, step->x);
            // Rounding can send the new variable the wrong way: then its gradient is 0 in truth.
            const bool wrong = std::ranges::any_of(moves, [&](const auto& move) {
                const auto [j, p] = move;
                return j == entered && ((s.x[j] == lower[j] && p <= 0.0) || (s.x[j] == upper[j] && p >= 0.0)) && lower[j] < upper[j];
            });
            if (wrong) {
                free[entered] = false;
                refused[entered] = true;
                entered = n;
                continue;
            }
            // As far as the first bound.
            double reach = 1.0;
            std::size_t stopped = n;
            double stop = 0.0;
            for (const auto [j, p] : moves) {
                const double limit = p < 0.0 ? lower[j] : upper[j];
                if (p != 0.0 && (limit - s.x[j]) / p < reach) {
                    reach = std::max(0.0, (limit - s.x[j]) / p);
                    stopped = j;
                    stop = limit;
                }
            }
            for (const auto [j, p] : moves) {
                s.x[j] = std::clamp(s.x[j] + reach * p, lower[j], upper[j]);
            }
            if (stopped < n) {
                s.x[stopped] = stop;
                free[stopped] = false;
                inside = false;
            }
            if (reach > 0.0) {
                std::ranges::fill(refused, false);
            }
        }
        entered = n;
        if (!inside) {
            continue;
        }
        residual.clear();
        for (std::size_t i = 0; i < a.rows(); ++i) {
            residual.push_back(residual_of(a.row(i), s.x, b[i]));
        }
        s.gradient = product(columns, residual);
        s.residual = length(residual);
        // The size of what cancels in the residual.
        double size = length(b);
        for (std::size_t j = 0; j < n; ++j) {
            size += std::abs(s.x[j]) * length(columns.row(j));
        }
        double most_gain = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            const double g = s.gradient[j];
            const bool helps = (g > 0.0 && s.x[j] == lower[j]) || (g < 0.0 && s.x[j] == upper[j]);
            const double column = length(columns.row(j));
            if (!free[j] && !refused[j] && lower[j] < upper[j] && helps && std::abs(g) > 10.0 * default_tolerance(a) * column * size &&
                std::abs(g) / column > most_gain) {
                most_gain = std::abs(g) / column;
                entered = j;
            }
        }
        if (entered == n) {
            return finite(s.x) && std::isfinite(s.residual) && finite(s.gradient) ? Result<BoundedLeastSquares>{std::move(s)}
                                                                                 : make_error<BoundedLeastSquares>(MathError::overflow);
        }
        free[entered] = true;
    }
    return make_error<BoundedLeastSquares>(MathError::not_converged);
}

}  // namespace nimblecas
