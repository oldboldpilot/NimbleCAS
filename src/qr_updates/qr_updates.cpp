// Rotations on Q and R together. Q is kept by columns, each a row in memory.
// @author Olumuyiwa Oluwasanmi

module nimblecas.qr_updates;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;

namespace nimblecas {
namespace {

using Vector = std::vector<double>;

[[nodiscard]] auto refused() -> std::unexpected<MathError> { return std::unexpected(MathError::domain_error); }
[[nodiscard]] auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
[[nodiscard]] auto dot(std::span<const double> x, std::span<const double> y) -> double { return std::inner_product(x.begin(), x.end(), y.begin(), 0.0); }
// Without overflow and underflow of the squares.
[[nodiscard]] auto length(std::span<const double> x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double sum, double v) { return std::hypot(sum, v); });
}
// y += factor x
auto add(std::span<double> y, double factor, std::span<const double> x) -> void {
    std::ranges::transform(y, x, y.begin(), [factor](double a, double b) { return a + factor * b; });
}

struct Rotation {
    double c = 1.0;
    double s = 0.0;
};
// (c, s) with c a + s b = |(a, b)| and -s a + c b = 0.
[[nodiscard]] auto onto_first(double a, double b) -> Rotation {
    // Scaled, so that a length beyond the largest number shows in what is rotated and not as a rotation by 0.
    const double most = std::max(std::abs(a), std::abs(b));
    if (most == 0.0) {
        return {};
    }
    const double size = std::hypot(a / most, b / most);
    return {.c = a / most / size, .s = b / most / size};
}
auto rotate(Rotation g, std::span<double> x, std::span<double> y) -> void {
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double a = x[i];
        const double b = y[i];
        x[i] = g.c * a + g.s * b;
        y[i] = g.c * b - g.s * a;
    }
}

// The matrix with the row `values` put before the row `at`.
[[nodiscard]] auto with_row(const RealMatrix& m, std::size_t at, std::span<const double> values) -> RealMatrix {
    RealMatrix out(m.rows() + 1, values.size());
    for (std::size_t i = 0; i < out.rows(); ++i) {
        const std::size_t from = i > at ? i - 1 : i;
        std::ranges::copy(i == at ? values : m.row(from), out.row(i).begin());
    }
    return out;
}
[[nodiscard]] auto without_row(const RealMatrix& m, std::size_t at) -> RealMatrix {
    RealMatrix out(m.rows() - 1, m.cols());
    for (std::size_t i = 0; i < out.rows(); ++i) {
        const std::size_t from = i < at ? i : i + 1;
        std::ranges::copy(m.row(from), out.row(i).begin());
    }
    return out;
}

// v = Q h + rho q with q a unit vector orthogonal to Q. When nothing but rounding is left of v, rho and q are 0.
struct Split {
    Vector h;
    double rho = 0.0;
    Vector q;
};
[[nodiscard]] auto split(const RealMatrix& columns, std::span<const double> v) -> Split {
    Split out{.h = Vector(columns.rows(), 0.0), .rho = 0.0, .q = {v.begin(), v.end()}};
    double before = length(v);
    // Once more as long as the rest shrinks by much: what it lost to rounding is not orthogonal.
    for (int round = 0; round < 4; ++round) {
        Vector part;
        for (std::size_t j = 0; j < columns.rows(); ++j) {
            part.push_back(dot(columns.row(j), out.q));
        }
        for (std::size_t j = 0; j < columns.rows(); ++j) {
            add(out.q, -part[j], columns.row(j));
            out.h[j] += part[j];
        }
        out.rho = length(out.q);
        if (out.rho > 0.7 * before) {
            std::ranges::for_each(out.q, [&](double& x) { x /= out.rho; });
            return out;
        }
        before = out.rho;
    }
    out.rho = 0.0;
    std::ranges::fill(out.q, 0.0);
    return out;
}

// A unit vector orthogonal to Q, which has fewer columns than rows: of the coordinate vector of which Q holds the least
// at least 1 / rows of the square is outside.
[[nodiscard]] auto outside(const RealMatrix& columns) -> Vector {
    Vector held(columns.cols(), 0.0);
    for (std::size_t j = 0; j < columns.rows(); ++j) {
        std::ranges::transform(held, columns.row(j), held.begin(), [](double sum, double v) { return sum + v * v; });
    }
    Vector unit(columns.cols(), 0.0);
    const auto place = static_cast<std::size_t>(std::distance(held.begin(), std::ranges::min_element(held)));
    unit[place] = 1.0;
    return split(columns, unit).q;
}

// R upper triangular again when its elements under the diagonal are at (i + 1, i) from row `first` on.
auto close_up(RealMatrix& columns, RealMatrix& r, std::size_t first) -> void {
    for (std::size_t i = first; i + 1 < r.rows() && i < r.cols(); ++i) {
        const std::size_t below = i + 1;
        const Rotation g = onto_first(r.at(i, i), r.at(below, i));
        rotate(g, r.row(i), r.row(below));
        rotate(g, columns.row(i), columns.row(below));
        r(below, i) = 0.0;
    }
}

}  // namespace

auto UpdatedQr::settle(RealMatrix columns, RealMatrix r) -> Result<void> {
    if (!columns.finite() || !r.finite()) {
        return std::unexpected(MathError::overflow);
    }
    columns_ = std::move(columns);
    r_ = std::move(r);
    return {};
}

auto UpdatedQr::factorize(const RealMatrix& a) -> Result<UpdatedQr> {
    if (a.cols() == 0 || a.rows() < a.cols() || !a.finite()) {
        return refused();
    }
    const std::size_t m = a.rows();
    const std::size_t n = a.cols();
    // Householder's reflections 1 - 2 v v' on the columns, and then on the first columns of the unit matrix.
    RealMatrix work = a.transposed();
    std::vector<Vector> mirrors;
    RealMatrix r(n, n);
    const auto reflect = [](std::span<const double> v, std::span<double> x) { add(x, -2.0 * dot(v, x), v); };
    for (std::size_t j = 0; j < n; ++j) {
        const auto tail = work.row(j).subspan(j);
        const double size = std::copysign(length(tail), -tail.front());
        Vector v(tail.begin(), tail.end());
        std::ranges::for_each(v, [size](double& x) { x = size != 0.0 ? x / size : 0.0; });
        v.front() -= size != 0.0 ? 1.0 : 0.0;
        const double scale = length(v);
        std::ranges::for_each(v, [scale](double& x) { x = scale > 0.0 ? x / scale : 0.0; });
        for (std::size_t k = j; k < n; ++k) {
            reflect(v, work.row(k).subspan(j));
            r(j, k) = k == j ? size : work.at(k, j);
        }
        mirrors.push_back(std::move(v));
    }
    RealMatrix columns(n, m);
    for (std::size_t k = 0; k < n; ++k) {
        columns(k, k) = 1.0;
        for (std::size_t j = k + 1; j-- > 0;) {
            reflect(mirrors[j], columns.row(k).subspan(j));
        }
    }
    if (!columns.finite() || !r.finite()) {
        return std::unexpected(MathError::overflow);
    }
    return UpdatedQr(std::move(columns), std::move(r));
}

auto UpdatedQr::insert_row(std::size_t at, std::span<const double> values) -> Result<void> {
    if (at > rows() || values.size() != cols() || !finite(values)) {
        return refused();
    }
    // [Q 0; 0 1] [R; values] with the new row at its place, and the last row of R turned into the others.
    RealMatrix wide(cols() + 1, rows() + 1);
    for (std::size_t j = 0; j < cols(); ++j) {
        const auto from = columns_.row(j);
        const auto gap = std::ranges::copy(from.first(at), wide.row(j).begin()).out;
        std::ranges::copy(from.subspan(at), std::next(gap));
    }
    wide(cols(), at) = 1.0;
    RealMatrix r = with_row(r_, cols(), values);
    for (std::size_t j = 0; j < cols(); ++j) {
        const Rotation g = onto_first(r.at(j, j), r.at(cols(), j));
        rotate(g, r.row(j), r.row(cols()));
        rotate(g, wide.row(j), wide.row(cols()));
    }
    return settle(without_row(wide, cols()), without_row(r, cols()));
}

auto UpdatedQr::remove_row(std::size_t at) -> Result<void> {
    if (at >= rows() || rows() == cols()) {
        return refused();
    }
    // With one column more, Q has the unit vector of the row in its span. Turned into that column, it is the
    // last one, and what R has beside it is the row that goes.
    Vector unit(rows(), 0.0);
    unit[at] = 1.0;
    Split rest = split(columns_, unit);
    if (rest.rho == 0.0) {
        rest.q = outside(columns_);
    }
    RealMatrix wide = with_row(columns_, cols(), rest.q);
    RealMatrix r = with_row(r_, cols(), Vector(cols(), 0.0));
    for (std::size_t j = cols(); j-- > 0;) {
        const Rotation g = onto_first(wide.at(cols(), at), wide.at(j, at));
        rotate(g, wide.row(cols()), wide.row(j));
        rotate(g, r.row(cols()), r.row(j));
    }
    RealMatrix shorter(cols(), rows() - 1);
    for (std::size_t j = 0; j < cols(); ++j) {
        const std::span<const double> from = wide.row(j);
        const auto gap = std::ranges::copy(from.first(at), shorter.row(j).begin()).out;
        std::ranges::copy(from.subspan(at).subspan(1), gap);
    }
    return settle(std::move(shorter), without_row(r, cols()));
}

auto UpdatedQr::insert_column(std::size_t at, std::span<const double> values) -> Result<void> {
    if (at > cols() || values.size() != rows() || rows() == cols() || !finite(values)) {
        return refused();
    }
    Split part = split(columns_, values);
    if (part.rho == 0.0) {
        part.q = outside(columns_);
    }
    RealMatrix wide = with_row(columns_, cols(), part.q);
    part.h.push_back(part.rho);
    RealMatrix r = with_row(with_row(r_, cols(), Vector(cols(), 0.0)).transposed(), at, part.h).transposed();
    // The new column from below, up to its place.
    for (std::size_t i = cols(); i > at; --i) {
        const std::size_t above = i - 1;
        const Rotation g = onto_first(r.at(above, at), r.at(i, at));
        rotate(g, r.row(above), r.row(i));
        rotate(g, wide.row(above), wide.row(i));
        r(i, at) = 0.0;
    }
    return settle(std::move(wide), std::move(r));
}

auto UpdatedQr::remove_column(std::size_t at) -> Result<void> {
    if (at >= cols() || cols() == 1) {
        return refused();
    }
    RealMatrix columns = columns_;
    RealMatrix r = without_row(r_.transposed(), at).transposed();
    close_up(columns, r, at);
    return settle(without_row(columns, cols() - 1), without_row(r, cols() - 1));
}

auto UpdatedQr::add_product(std::span<const double> u, std::span<const double> v) -> Result<void> {
    if (u.size() != rows() || v.size() != cols() || !finite(u) || !finite(v)) {
        return refused();
    }
    // a + u v' = [Q q] ([R; 0] + [h; rho] v'): h is turned into its first element, which leaves R with one more
    // diagonal, then its first row takes v.
    Split part = split(columns_, u);
    RealMatrix wide = with_row(columns_, cols(), part.q);
    RealMatrix r = with_row(r_, cols(), Vector(cols(), 0.0));
    part.h.push_back(part.rho);
    for (std::size_t i = cols(); i > 0; --i) {
        const std::size_t above = i - 1;
        const Rotation g = onto_first(part.h[above], part.h[i]);
        part.h[above] = std::hypot(part.h[above], part.h[i]);
        rotate(g, r.row(above), r.row(i));
        rotate(g, wide.row(above), wide.row(i));
    }
    add(r.row(0), part.h.front(), v);
    close_up(wide, r, 0);
    return settle(without_row(wide, cols()), without_row(r, cols()));
}

auto UpdatedQr::solve(std::span<const double> b) const -> Result<std::vector<double>> {
    if (b.size() != rows() || !finite(b)) {
        return refused();
    }
    double largest = 0.0;
    double least = std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < cols(); ++j) {
        largest = std::max(largest, std::abs(r_.at(j, j)));
        least = std::min(least, std::abs(r_.at(j, j)));
    }
    if (!(least > static_cast<double>(rows()) * std::numeric_limits<double>::epsilon() * largest)) {
        return refused();
    }
    Vector x;
    for (std::size_t j = 0; j < cols(); ++j) {
        x.push_back(dot(columns_.row(j), b));
    }
    for (std::size_t i = cols(); i-- > 0;) {
        const auto known = std::span{x}.subspan(i).subspan(1);
        x[i] = (x[i] - dot(r_.row(i).subspan(i).subspan(1), known)) / r_.at(i, i);
    }
    return finite(x) ? Result<Vector>{std::move(x)} : std::unexpected(MathError::overflow);
}

}  // namespace nimblecas
