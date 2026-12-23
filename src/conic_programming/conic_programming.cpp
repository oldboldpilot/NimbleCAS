// An interior-point method for conic programs on the homogeneous self-dual embedding (Ye, Todd and Mizuno), with the
// scaling of Nesterov and Todd and the predictor and corrector of Mehrotra, as in L. Vandenberghe, "The CVXOPT linear
// and quadratic cone program solvers" (2010).
// @author Olumuyiwa Oluwasanmi

module nimblecas.conic_programming;

import std;
import nimblecas.core;
import nimblecas.statbase;
import nimblecas.svd;

namespace nimblecas {

namespace {

using Vector = std::vector<double>;
using Columns = std::vector<Vector>;  // a matrix by columns

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kFloor = 1e-3;  // terms below this count as this much, in the program scaled to h and c of length 1

auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
auto dot(std::span<const double> x, std::span<const double> y) -> double {
    return std::transform_reduce(x.begin(), x.end(), y.begin(), 0.0);
}
auto largest(std::span<const double> x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
}
auto length(std::span<const double> x) -> double {
    const double square = dot(x, x);
    const double most = largest(x);
    if ((square > 1e-280 && square < 1e300) || most == 0.0) {
        return std::sqrt(square);
    }
    // The squares leave the range of a double.
    return most * std::sqrt(std::transform_reduce(x.begin(), x.end(), 0.0, std::plus{}, [most](double v) { return (v / most) * (v / most); }));
}
// y += factor x
auto add(std::span<double> y, double factor, std::span<const double> x) -> void {
    for (auto [a, b] : std::views::zip(y, x)) {
        a += factor * b;
    }
}
auto scale(std::span<double> x, double factor) -> void {
    std::ranges::for_each(x, [factor](double& v) { v *= factor; });
}
// x_i *= y_i
auto scale_each(std::span<double> x, std::span<const double> y) -> void {
    std::ranges::transform(x, y, x.begin(), std::multiplies{});
}
// a x and a' x for a matrix by columns with `rows` rows.
auto times(const Columns& a, std::span<const double> x, std::size_t rows) -> Vector {
    Vector y(rows);
    for (const auto& [column, v] : std::views::zip(a, x)) {
        add(y, v, column);
    }
    return y;
}
auto transposed_times(const Columns& a, std::span<const double> x) -> Vector {
    Vector y;
    y.reserve(a.size());
    std::ranges::transform(a, std::back_inserter(y), [x](const Vector& column) { return dot(column, x); });
    return y;
}
auto transposed(const Columns& a, std::size_t rows) -> Columns {
    Columns out(rows, Vector(a.size()));
    for (std::size_t j = 0; j < a.size(); ++j) {
        for (auto&& [row, v] : std::views::zip(out, a[j])) {
            row[j] = v;
        }
    }
    return out;
}

// a P = Q R by Householder reflections, with or without the choice of the longest column.
class Qr {
public:
    // With a tolerance, columns shorter than it times the longest one end the factorization.
    Qr(Columns a, std::size_t rows, std::optional<double> tolerance) : a_(std::move(a)), order_(a_.size()) {
        std::ranges::iota(order_, std::size_t{0});
        double longest = 0.0;
        for (std::size_t k = 0; k < std::min(rows, a_.size()); ++k) {
            if (tolerance) {
                const auto rest = std::views::iota(k, a_.size());
                const auto best = std::ranges::max(rest, {}, [&](std::size_t j) { return length(std::span{a_[j]}.subspan(k)); });
                std::swap(a_[k], a_[best]);
                std::swap(order_[k], order_[best]);
            }
            const auto v = std::span{a_[k]}.subspan(k);
            const double size = length(v);
            longest = std::max(longest, size);
            if (tolerance && size <= *tolerance * longest) {
                break;
            }
            const double head = v.front();
            diagonal_.push_back(head > 0.0 ? -size : size);
            // The reflection is 1 - v v' with |v|^2 = 2.
            v.front() -= diagonal_.back();
            scale(v, size > 0.0 ? 1.0 / std::sqrt(size * (size + std::abs(head))) : 0.0);
            for (auto& column : a_ | std::views::drop(k + 1)) {
                const auto part = std::span{column}.subspan(k);
                add(part, -dot(v, part), v);
            }
        }
    }
    [[nodiscard]] auto rank() const -> std::size_t { return diagonal_.size(); }
    [[nodiscard]] auto order() const -> const std::vector<std::size_t>& { return order_; }
    // Q x and Q' x.
    [[nodiscard]] auto rotate(Vector x) const -> Vector {
        for (const std::size_t k : std::views::iota(std::size_t{0}, rank()) | std::views::reverse) {
            reflect(x, k);
        }
        return x;
    }
    [[nodiscard]] auto rotate_back(Vector x) const -> Vector {
        for (const std::size_t k : std::views::iota(std::size_t{0}, rank())) {
            reflect(x, k);
        }
        return x;
    }
    // R x = b and R' x = b for the leading square block of R.
    [[nodiscard]] auto solve_upper(Vector b) const -> Vector {
        for (const std::size_t k : std::views::iota(std::size_t{0}, rank()) | std::views::reverse) {
            b[k] /= diagonal_[k];
            add(std::span{b}.first(k), -b[k], above(k));
        }
        return b;
    }
    [[nodiscard]] auto solve_lower(Vector b) const -> Vector {
        for (const std::size_t k : std::views::iota(std::size_t{0}, rank())) {
            b[k] = (b[k] - dot(above(k), std::span{b}.first(k))) / diagonal_[k];
        }
        return b;
    }
    // The part of column k of R within the square block and above the diagonal.
    [[nodiscard]] auto above(std::size_t k) const -> std::span<const double> { return std::span{a_[k]}.first(std::min(k, rank())); }

private:
    auto reflect(Vector& x, std::size_t k) const -> void {
        const auto v = std::span{a_[k]}.subspan(k);
        const auto part = std::span{x}.subspan(k);
        add(part, -dot(v, part), v);
    }

    Columns a_;
    std::vector<std::size_t> order_;
    Vector diagonal_;
};

// --- Cones -------------------------------------------------------------------------------------------------

// A symmetric matrix as the vector of its lower triangle by rows, the elements off the diagonal times sqrt 2: then
// the inner product of two is the trace of the product.
auto pack(const RealMatrix& a, std::span<double> into) -> void {
    auto to = into.begin();
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (const double v : a.row(i).first(i)) {
            *to++ = std::numbers::sqrt2 * v;
        }
        *to++ = a.at(i, i);
    }
}
auto unpack(std::span<const double> x, std::size_t order) -> RealMatrix {
    RealMatrix a(order, order);
    auto from = x.begin();
    for (std::size_t i = 0; i < order; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const double v = j == i ? *from : *from / std::numbers::sqrt2;
            a.set(i, j, v);
            a.set(j, i, v);
            ++from;
        }
    }
    return a;
}
// a b' for matrices whose shapes match.
auto product_transposed(const RealMatrix& a, const RealMatrix& b) -> RealMatrix {
    RealMatrix c(a.rows(), b.rows());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < b.rows(); ++j) {
            c.set(i, j, dot(a.row(i), b.row(j)));
        }
    }
    return c;
}
// r a r' for a symmetric a.
auto congruence(const RealMatrix& r, const RealMatrix& a) -> RealMatrix {
    return product_transposed(product_transposed(r, a), r);
}
auto diagonal_matrix(std::span<const double> values) -> RealMatrix {
    RealMatrix a(values.size(), values.size());
    for (std::size_t i = 0; i < values.size(); ++i) {
        a.set(i, i, values[i]);
    }
    return a;
}

enum class Shape : std::uint8_t { linear, norm, matrix };
struct Block {
    Shape shape = Shape::linear;
    std::size_t order = 0;  // of the vector or of the matrix
    std::size_t size = 0;   // the numbers it takes
};
auto degree(const Block& block) -> double {
    return block.shape == Shape::norm ? 1.0 : static_cast<double>(block.order);
}
// f(index, block, part of x, part of the others) for all blocks.
template <typename F, typename... Spans>
auto for_blocks(const std::vector<Block>& blocks, F f, Spans... x) -> void {
    std::size_t start = 0;
    for (std::size_t index = 0; index < blocks.size(); ++index) {
        const Block& block = blocks[index];
        f(index, block, x.subspan(start, block.size)...);
        start += block.size;
    }
}
auto diagonal_of(std::span<const double> x, std::size_t order) -> Vector {
    const RealMatrix a = unpack(x, order);
    return std::views::iota(std::size_t{0}, order) | std::views::transform([&a](std::size_t i) { return a.at(i, i); }) | std::ranges::to<Vector>();
}
// The product of Jordan of the cone.
auto jordan(const Block& block, std::span<const double> x, std::span<const double> y, std::span<double> into) -> void {
    switch (block.shape) {
        case Shape::linear:
            std::ranges::transform(x, y, into.begin(), std::multiplies{});
            break;
        case Shape::norm:
            for (auto [v, a, b] : std::views::zip(into, x, y)) {
                v = x.front() * b + y.front() * a;
            }
            into.front() = dot(x, y);
            break;
        case Shape::matrix: {
            const RealMatrix ab = product_transposed(unpack(x, block.order), unpack(y, block.order));
            RealMatrix half(block.order, block.order);
            for (std::size_t i = 0; i < block.order; ++i) {
                for (std::size_t j = 0; j < block.order; ++j) {
                    half.set(i, j, 0.5 * (ab.at(i, j) + ab.at(j, i)));
                }
            }
            pack(half, into);
            break;
        }
    }
}
// d becomes the x whose product with l is d. In the scaled space the point l of a matrix block is diagonal.
auto divide(const Block& block, std::span<const double> l, std::span<double> d) -> void {
    switch (block.shape) {
        case Shape::linear:
            std::ranges::transform(d, l, d.begin(), std::divides{});
            break;
        case Shape::norm: {
            const double tail = length(l.subspan(1));
            const double first = (l.front() * d.front() - dot(l.subspan(1), d.subspan(1))) / ((l.front() - tail) * (l.front() + tail));
            for (auto [v, a] : std::views::zip(d, l)) {
                v = (v - first * a) / l.front();
            }
            d.front() = first;
            break;
        }
        case Shape::matrix: {
            const Vector values = diagonal_of(l, block.order);
            RealMatrix a = unpack(d, block.order);
            for (std::size_t i = 0; i < block.order; ++i) {
                for (auto [v, w] : std::views::zip(a.row(i), values)) {
                    v *= 2.0 / (values[i] + w);
                }
            }
            pack(a, d);
            break;
        }
    }
}
// The neutral element of the product.
auto unit(const std::vector<Block>& blocks, std::size_t size) -> Vector {
    Vector e(size);
    for_blocks(
        blocks,
        [](std::size_t, const Block& block, std::span<double> x) {
            switch (block.shape) {
                case Shape::linear:
                    std::ranges::fill(x, 1.0);
                    break;
                case Shape::norm:
                    x.front() = 1.0;
                    break;
                case Shape::matrix:
                    pack(diagonal_matrix(Vector(block.order, 1.0)), x);
                    break;
            }
        },
        std::span{e});
    return e;
}
// The largest t for which x - t e is in the cone: how far inside x is, negative outside.
auto depth(const Block& block, std::span<const double> x) -> Result<double> {
    switch (block.shape) {
        case Shape::linear:
            return std::ranges::min(x);
        case Shape::norm:
            return x.front() - length(x.subspan(1));
        case Shape::matrix:
            break;
    }
    return symmetric_eigen(unpack(x, block.order)).transform([](const SymmetricEigen& s) { return s.values.back(); });
}

// W for one block: W z = W^-T s = l. For a norm it is beta times the hyperbolic reflection of w.
struct Scaling {
    Vector w;           // linear: the diagonal; norm: the unit vector of the reflection
    double beta = 1.0;  // norm
    RealMatrix r;       // matrix: s = r l r', z = r^-T l r^-1
    RealMatrix inverse;
};
enum class Map : std::uint8_t {
    to_scaled_s,    // W^-T
    from_scaled_z,  // W^-1
};
auto apply(const Block& block, const Scaling& scaling, Map map, std::span<double> x) -> void {
    switch (block.shape) {
        case Shape::linear:
            for (auto [v, w] : std::views::zip(x, scaling.w)) {
                v /= w;
            }
            break;
        case Shape::norm: {
            const double head = scaling.w.front();
            const auto tail = std::span{scaling.w}.subspan(1);
            const double inner = dot(tail, x.subspan(1));
            const double first = x.front();
            x.front() = head * first - inner;
            add(x.subspan(1), inner / (1.0 + head) - first, tail);
            scale(x, 1.0 / scaling.beta);
            break;
        }
        case Shape::matrix: {
            const RealMatrix a = unpack(x, block.order);
            pack(congruence(map == Map::to_scaled_s ? scaling.inverse : real_transpose(scaling.inverse), a), x);
            break;
        }
    }
}
auto norm_scaling(std::span<const double> s, std::span<const double> z) -> Result<Scaling> {
    const auto size = [](std::span<const double> x) {
        const double tail = length(x.subspan(1));
        return (x.front() - tail) * (x.front() + tail);
    };
    const double a = size(s);
    const double b = size(z);
    if (!(a > 0.0) || !(b > 0.0)) {
        return Result<Scaling>{std::unexpect, MathError::not_converged};
    }
    Scaling out{.w = Vector(s.begin(), s.end()), .beta = std::pow(a / b, 0.25)};
    scale(out.w, 1.0 / std::sqrt(a));
    Vector mirrored(z.begin(), z.end());
    scale(mirrored, -1.0 / std::sqrt(b));
    mirrored.front() = -mirrored.front();
    // s . z of the vectors of size 1 is that of s with the mirrored z, the tails with the other sign.
    const double inner = 2.0 * out.w.front() * mirrored.front() - dot(out.w, mirrored);
    add(out.w, 1.0, mirrored);
    scale(out.w, 1.0 / std::sqrt(2.0 * (1.0 + inner)));
    return out;
}
struct MatrixPoint {
    Scaling scaling;
    Vector values;
};
// The scaling of the point that is s and z in the scaling `old`.
auto matrix_scaling(const Scaling& old, const RealMatrix& s, const RealMatrix& z) -> Result<MatrixPoint> {
    const std::size_t n = s.rows();
    const auto ls = spd_cholesky(s);
    const auto lz = spd_cholesky(z);
    if (!ls || !lz) {
        return Result<MatrixPoint>{std::unexpect, MathError::not_converged};
    }
    const RealMatrix across = product_transposed(real_transpose(*lz), real_transpose(*ls));
    Vector flat;
    flat.reserve(n * n);
    for (std::size_t i = 0; i < n; ++i) {
        flat.append_range(across.row(i));
    }
    return svd(flat, n, n).and_then([&](const NumericSvd& d) -> Result<MatrixPoint> {
        if (!(d.singular_values.back() > 0.0)) {
            return Result<MatrixPoint>{std::unexpect, MathError::not_converged};
        }
        // The transposes of u and v, their rows over the roots of the values.
        RealMatrix u(n, n);
        RealMatrix v(n, n);
        for (std::size_t j = 0; j < n; ++j) {
            const double factor = 1.0 / std::sqrt(d.singular_values[j]);
            const auto fill = [&](const Vector& from, std::span<double> row) {
                std::ranges::transform(from | std::views::drop(j) | std::views::stride(n), row.begin(), [factor](double x) { return factor * x; });
            };
            fill(d.u, u.row(j));
            fill(d.v, v.row(j));
        }
        MatrixPoint out{.scaling = {}, .values = d.singular_values};
        out.scaling.r = product_transposed(product_transposed(old.r, real_transpose(*ls)), v);
        out.scaling.inverse = product_transposed(product_transposed(u, *lz), real_transpose(old.inverse));
        return out;
    });
}
// The largest a for which l + a d stays in the cone; infinity for all a.
auto longest_step(const Block& block, std::span<const double> l, std::span<const double> d) -> Result<double> {
    double speed = 0.0;
    switch (block.shape) {
        case Shape::linear:
            for (const auto [u, v] : std::views::zip(l, d)) {
                speed = std::max(speed, -v / u);
            }
            break;
        case Shape::norm: {
            const double tail = length(l.subspan(1));
            const double size = std::sqrt((l.front() - tail) * (l.front() + tail));
            const double inner = (l.front() * d.front() - dot(l.subspan(1), d.subspan(1))) / size;
            Vector rest(d.begin() + 1, d.end());
            add(rest, -(inner + d.front()) / (l.front() + size), l.subspan(1));
            speed = (length(rest) - inner) / size;
            break;
        }
        case Shape::matrix: {
            const Vector values = diagonal_of(l, block.order);
            RealMatrix a = unpack(d, block.order);
            for (std::size_t i = 0; i < block.order; ++i) {
                for (auto [v, w] : std::views::zip(a.row(i), values)) {
                    v /= std::sqrt(values[i]) * std::sqrt(w);
                }
            }
            const auto eigen = symmetric_eigen(a);
            if (!eigen) {
                return Result<double>{std::unexpect, MathError::not_converged};
            }
            speed = -eigen->values.back();
            break;
        }
    }
    return speed > 0.0 ? 1.0 / speed : std::numeric_limits<double>::infinity();
}

// --- The method --------------------------------------------------------------------------------------------

// Minimize c . x with g x + s = h and s in the cone. The columns of g are orthonormal, c and h of length 1 or 0.
struct Standard {
    std::vector<Block> blocks;
    Columns g;
    Vector c;
    Vector h;
};
struct Pair {
    Vector x;
    Vector u;
};
// a' u = p and a x - u = q. The rows of a differ by many orders of magnitude near a solution: with the large ones first
// and pivots the errors of each row are relative to that row (Cox and Higham).
class Augmented {
public:
    explicit Augmented(Columns a, std::size_t rows) : a_(std::move(a)), rows_(rows) {
        std::ranges::iota(rows_, std::size_t{0});
        Vector sizes(rows);
        for (const Vector& column : a_) {
            std::ranges::transform(sizes, column, sizes.begin(), [](double m, double v) { return std::max(m, std::abs(v)); });
        }
        std::ranges::stable_sort(rows_, std::greater{}, [&sizes](std::size_t i) { return sizes[i]; });
        Columns sorted = a_;
        std::ranges::for_each(sorted, [this](Vector& column) { column = sort(column); });
        qr_.emplace(std::move(sorted), rows, 0.0);
    }
    // Refined twice.
    [[nodiscard]] auto solve(const Vector& p, const Vector& q) const -> Pair {
        Pair out = once(p, q);
        for (int round = 0; round < 2; ++round) {
            Vector p_rest = p;
            add(p_rest, -1.0, transposed_times(a_, out.u));
            Vector q_rest = q;
            add(q_rest, 1.0, out.u);
            add(q_rest, -1.0, times(a_, out.x, q.size()));
            const Pair more = once(p_rest, q_rest);
            add(out.x, 1.0, more.x);
            add(out.u, 1.0, more.u);
        }
        return out;
    }

private:
    [[nodiscard]] auto sort(const Vector& x) const -> Vector {
        return rows_ | std::views::transform([&x](std::size_t i) { return x[i]; }) | std::ranges::to<Vector>();
    }
    [[nodiscard]] auto once(const Vector& p, const Vector& q) const -> Pair {
        const auto& order = qr_->order();
        const Vector first = qr_->solve_lower(order | std::views::transform([&p](std::size_t i) { return p[i]; }) | std::ranges::to<Vector>());
        Vector inner = qr_->rotate_back(sort(q));
        Vector y = first;
        add(y, 1.0, inner);
        y = qr_->solve_upper(std::move(y));
        // u = Q first - (1 - Q Q') q
        scale(inner, -1.0);
        std::ranges::copy(first, inner.begin());
        inner = qr_->rotate(std::move(inner));
        Pair out{Vector(p.size()), Vector(q.size())};
        for (const auto [i, v] : std::views::zip(order, y)) {
            out.x[i] = v;
        }
        for (const auto [i, v] : std::views::zip(rows_, inner)) {
            out.u[i] = v;
        }
        return out;
    }

    Columns a_;
    std::vector<std::size_t> rows_;
    std::optional<Qr> qr_;
};
struct Outcome {
    ConicStatus status = ConicStatus::optimal;
    Vector x;
    Vector z;
    std::size_t iterations = 0;
};
class Method {
public:
    Method(const Standard& program, const ConicOptions& options) : p_(program), options_(options), unit_(unit(program.blocks, program.h.size())) {
        for (const Block& block : program.blocks) {
            degree_ += degree(block);
        }
    }
    [[nodiscard]] auto run() -> Result<Outcome> {
        if (!start()) {
            return Result<Outcome>{std::unexpect, MathError::not_converged};
        }
        // Past the tolerance it goes on as long as every step halves what is missing.
        std::optional<Outcome> best;
        double best_miss = options_.tolerance;
        for (std::size_t k = 0; k <= options_.max_iterations; ++k) {
            measure();
            if (const auto status = certificate()) {
                return Outcome{*status, x_, z_, k};
            }
            const double miss = optimality();
            const bool better = miss <= (best ? 0.5 : 1.0) * best_miss;
            if (better) {
                best = Outcome{ConicStatus::optimal, x_, z_, k};
                scale(best->x, 1.0 / tau_);
                scale(best->z, 1.0 / tau_);
                best_miss = miss;
            }
            if ((best && !better) || miss <= kEpsilon || !step()) {
                break;
            }
        }
        if (!best) {
            return Result<Outcome>{std::unexpect, MathError::not_converged};
        }
        return *best;
    }

private:
    struct Direction {
        Pair xz;   // x and W z
        Vector unscaled_s;
        Vector s;  // W^-T s
        double tau = 0.0;
        double kappa = 0.0;
    };
    struct Target {
        double keep = 0.0;  // the part of the residuals that stays
        Vector product;     // of the scaled s and z
        double corner = 0.0;
    };

    // The least |g x - h|, the shortest z with g' z = -c, both moved into the cone.
    auto start() -> bool {
        x_ = transposed_times(p_.g, p_.h);
        s_ = p_.h;
        add(s_, -1.0, times(p_.g, x_, p_.h.size()));
        z_ = times(p_.g, p_.c, p_.h.size());
        scale(z_, -1.0);
        const bool ok = move_inside(s_) && move_inside(z_);
        l_.assign(s_.size(), 0.0);
        for (const Block& block : p_.blocks) {
            const RealMatrix e = diagonal_matrix(Vector(block.shape == Shape::matrix ? block.order : 0, 1.0));
            scalings_.push_back({.w = {}, .r = e, .inverse = e});
        }
        return ok && rescale(s_, z_);
    }
    [[nodiscard]] auto move_inside(Vector& x) const -> bool {
        bool ok = true;
        double deepest = std::numeric_limits<double>::infinity();
        for_blocks(
            p_.blocks,
            [&](std::size_t, const Block& block, std::span<const double> part) {
                const auto d = depth(block, part);
                ok = ok && d.has_value();
                deepest = std::min(deepest, d.value_or(0.0));
            },
            std::span<const double>{x});
        if (deepest < 0.1) {
            add(x, 1.0 - deepest, unit_);
        }
        return ok;
    }
    // The scaling and l for s and z. A matrix block of them is given in the scaling before.
    auto rescale(const Vector& s, const Vector& z) -> bool {
        bool ok = true;
        for_blocks(
            p_.blocks,
            [&](std::size_t index, const Block& block, std::span<const double> si, std::span<const double> zi, std::span<double> l) {
                Scaling& scaling = scalings_[index];
                switch (block.shape) {
                    case Shape::linear:
                        ok = ok && std::ranges::min(si) > 0.0 && std::ranges::min(zi) > 0.0;
                        scaling.w.resize(block.size);
                        for (auto [w, v, a, b] : std::views::zip(scaling.w, l, si, zi)) {
                            w = std::sqrt(a / b);
                            v = std::sqrt(a) * std::sqrt(b);
                        }
                        break;
                    case Shape::norm: {
                        const auto made = norm_scaling(si, zi);
                        ok = ok && made.has_value();
                        if (made) {
                            scaling = *made;
                            std::ranges::copy(si, l.begin());
                            apply(block, scaling, Map::to_scaled_s, l);
                            ok = ok && l.front() > length(l.subspan(1));
                        }
                        break;
                    }
                    case Shape::matrix: {
                        const auto made = matrix_scaling(scaling, unpack(si, block.order), unpack(zi, block.order));
                        ok = ok && made.has_value();
                        if (made) {
                            scaling = made->scaling;
                            pack(diagonal_matrix(made->values), l);
                        }
                        break;
                    }
                }
            },
            std::span<const double>{s}, std::span<const double>{z}, std::span{l_});
        return ok && finite(l_);
    }
    auto transform(Map map, std::span<double> x) const -> void {
        for_blocks(
            p_.blocks, [&](std::size_t index, const Block& block, std::span<double> part) { apply(block, scalings_[index], map, part); }, x);
    }
    auto measure() -> void {
        gz_ = transposed_times(p_.g, z_);
        dual_ = gz_;
        add(dual_, tau_, p_.c);
        primal_ = times(p_.g, x_, p_.h.size());
        add(primal_, 1.0, s_);
        ray_miss_ = length(primal_);
        add(primal_, -tau_, p_.h);
        cx_ = dot(p_.c, x_);
        hz_ = dot(p_.h, z_);
        corner_ = kappa_ + cx_ + hz_;
    }
    // Kappa and not tau stays away from 0 where there is a certificate; otherwise h . z and c . x are rounding.
    [[nodiscard]] auto certificate() const -> std::optional<ConicStatus> {
        if (kappa_ < tau_ || kappa_ < 1e-8) {
            return std::nullopt;
        }
        if (hz_ < 0.0 && length(gz_) <= -options_.tolerance * hz_) {
            return ConicStatus::infeasible;
        }
        if (cx_ < 0.0 && ray_miss_ <= -options_.tolerance * cx_) {
            return ConicStatus::unbounded;
        }
        return std::nullopt;
    }
    // The largest of the violations and the gap, each relative to its own terms: a bound far away from x says
    // nothing about the others.
    [[nodiscard]] auto optimality() const -> double {
        const double least = kFloor * tau_;
        const double dual = length(dual_) / (tau_ * length(p_.c) + length(gz_) + least);
        double worst = dual;
        double sum = dual;
        double terms = length(p_.c) * length(x_);
        const auto compare = [&](std::span<const double> miss, std::span<const double> h, std::span<const double> s, std::span<const double> z) {
            const double ratio = length(miss) / (tau_ * length(h) + length(s) + least);
            worst = std::max(worst, ratio);
            sum += ratio;
            terms += length(h) * length(z);
        };
        for_blocks(
            p_.blocks,
            [&](std::size_t, const Block& block, std::span<const double> miss, std::span<const double> h, std::span<const double> s,
                std::span<const double> z) {
                if (block.shape != Shape::linear) {
                    compare(miss, h, s, z);
                    return;
                }
                for (std::size_t i = 0; i < block.size; ++i) {
                    compare(miss.subspan(i, 1), h.subspan(i, 1), s.subspan(i, 1), z.subspan(i, 1));
                }
            },
            std::span<const double>{primal_}, std::span<const double>{p_.h}, std::span<const double>{s_}, std::span<const double>{z_});
        const double gap = std::max(std::abs(cx_ + hz_), dot(s_, z_) / tau_) / (terms + least);
        return std::isfinite(sum + gap) ? std::max(worst, gap) : std::numeric_limits<double>::infinity();
    }
    auto step() -> bool {
        Columns scaled = p_.g;
        std::ranges::for_each(scaled, [this](Vector& column) { transform(Map::to_scaled_s, column); });
        // g' W^-1 u = a and W^-T g x - u = b for u = W z.
        const Augmented system(std::move(scaled), p_.h.size());
        Vector minus_c = p_.c;
        scale(minus_c, -1.0);
        Vector h = p_.h;
        transform(Map::to_scaled_s, h);
        // The direction is `fixed` times that of tau plus a part that depends on the target.
        const Pair fixed = system.solve(minus_c, h);
        const auto direction = [&](Target target) {
            for_blocks(
                p_.blocks, [](std::size_t, const Block& block, std::span<const double> l, std::span<double> d) { divide(block, l, d); },
                std::span<const double>{l_}, std::span{target.product});
            const double part = -(1.0 - target.keep);
            Vector a = dual_;
            scale(a, part);
            Vector b = primal_;
            scale(b, part);
            transform(Map::to_scaled_s, b);
            add(b, -1.0, target.product);
            Direction d{.xz = system.solve(a, b)};
            const double rest = part * corner_ - target.corner / tau_ - dot(p_.c, d.xz.x) - dot(h, d.xz.u);
            // c . x + h . z of the fixed part is -|W z|^2.
            d.tau = -rest / (kappa_ / tau_ + dot(fixed.u, fixed.u));
            add(d.xz.x, d.tau, fixed.x);
            add(d.xz.u, d.tau, fixed.u);
            d.kappa = (target.corner - kappa_ * d.tau) / tau_;
            // The step of s from g dx + ds - h dtau = part primal, which keeps the violation at rounding.
            d.unscaled_s = primal_;
            scale(d.unscaled_s, part);
            add(d.unscaled_s, d.tau, p_.h);
            add(d.unscaled_s, -1.0, times(p_.g, d.xz.x, p_.h.size()));
            d.s = d.unscaled_s;
            transform(Map::to_scaled_s, d.s);
            return d;
        };
        const double mu = (dot(l_, l_) + kappa_ * tau_) / (degree_ + 1.0);
        Vector square = multiply(l_, l_);
        scale(square, -1.0);
        const Direction ahead = direction({.product = square, .corner = -kappa_ * tau_});
        const auto first = step_length(ahead);
        if (!first) {
            return false;
        }
        const double sigma = std::pow(1.0 - std::min(1.0, *first), 3);
        Vector product = multiply(ahead.s, ahead.xz.u);
        scale(product, -1.0);
        add(product, 1.0, square);
        add(product, sigma * mu, unit_);
        const Direction d = direction({.keep = sigma, .product = std::move(product), .corner = sigma * mu - kappa_ * tau_ - ahead.tau * ahead.kappa});
        const auto whole = step_length(d);
        return whole && move(d, std::min(1.0, 0.99 * *whole));
    }
    [[nodiscard]] auto multiply(const Vector& a, const Vector& b) const -> Vector {
        Vector into(a.size());
        for_blocks(
            p_.blocks,
            [](std::size_t, const Block& block, std::span<const double> x, std::span<const double> y, std::span<double> to) { jordan(block, x, y, to); },
            std::span<const double>{a}, std::span<const double>{b}, std::span{into});
        return into;
    }
    [[nodiscard]] auto step_length(const Direction& d) const -> std::optional<double> {
        if (!finite(d.s) || !finite(d.xz.u) || !finite(d.xz.x) || !std::isfinite(d.tau) || !std::isfinite(d.kappa)) {
            return std::nullopt;
        }
        double longest = std::numeric_limits<double>::infinity();
        for (const auto& [value, change] : {std::pair{tau_, d.tau}, std::pair{kappa_, d.kappa}}) {
            longest = change < 0.0 ? std::min(longest, -value / change) : longest;
        }
        bool ok = true;
        for_blocks(
            p_.blocks,
            [&](std::size_t, const Block& block, std::span<const double> l, std::span<const double> s, std::span<const double> z) {
                for (const auto part : {s, z}) {
                    const auto t = longest_step(block, l, part);
                    ok = ok && t.has_value() && *t > 0.0;
                    longest = std::min(longest, t.value_or(0.0));
                }
            },
            std::span<const double>{l_}, std::span<const double>{d.s}, std::span<const double>{d.xz.u});
        return ok ? std::optional{longest} : std::nullopt;
    }
    auto move(const Direction& d, double part) -> bool {
        Vector dz = d.xz.u;
        transform(Map::from_scaled_z, dz);
        add(x_, part, d.xz.x);
        add(s_, part, d.unscaled_s);
        add(z_, part, dz);
        tau_ += part * d.tau;
        kappa_ += part * d.kappa;
        // Matrices are scaled from the point in the old scaling, where it is well conditioned.
        Vector s = s_;
        Vector z = z_;
        const auto in_old_scaling = [&](const Vector& change, Vector& into) {
            for_blocks(
                p_.blocks,
                [part](std::size_t, const Block& block, std::span<const double> l, std::span<const double> c, std::span<double> to) {
                    if (block.shape == Shape::matrix) {
                        std::ranges::copy(l, to.begin());
                        add(to, part, c);
                    }
                },
                std::span<const double>{l_}, std::span<const double>{change}, std::span{into});
        };
        in_old_scaling(d.s, s);
        in_old_scaling(d.xz.u, z);
        return tau_ > 0.0 && kappa_ > 0.0 && finite(s) && finite(z) && rescale(s, z);
    }

    const Standard& p_;
    const ConicOptions& options_;
    Vector unit_;
    double degree_ = 0.0;
    Vector x_;
    Vector s_;
    Vector z_;
    Vector l_;
    double tau_ = 1.0;
    double kappa_ = 1.0;
    std::vector<Scaling> scalings_;
    // What measure() finds: g' z, g' z + c tau, g x + s - h tau, c . x, h . z and so on.
    Vector gz_;
    Vector dual_;
    Vector primal_;
    double cx_ = 0.0;
    double hz_ = 0.0;
    double corner_ = 0.0;
    double ray_miss_ = 0.0;
};

// --- From the program to the standard form and back --------------------------------------------------------

auto symmetric(const RealMatrix& a) -> bool {
    return a.rows() == a.cols() && a.rows() > 0 && a.finite() && real_transpose(a) == a;
}
auto valid(const ConicProgram& p) -> bool {
    const std::size_t n = p.objective.size();
    const auto fits = [n](const RealMatrix& a, const Vector& b) {
        return a.rows() == b.size() && (a.rows() == 0 || a.cols() == n) && a.finite() && finite(b);
    };
    const auto good_norm = [&](const NormConstraint& k) {
        return fits(k.a, k.b) && (k.c.empty() || k.c.size() == n) && finite(k.c) && std::isfinite(k.d);
    };
    const auto good_matrix = [n](const MatrixInequality& k) {
        return symmetric(k.constant) && k.coefficients.size() == n &&
               std::ranges::all_of(k.coefficients, [&k](const RealMatrix& a) { return a.rows() == k.constant.rows() && symmetric(a); });
    };
    return n > 0 && finite(p.objective) && fits(p.g, p.bound) && fits(p.e, p.value) && std::ranges::all_of(p.norms, good_norm) &&
           std::ranges::all_of(p.matrices, good_matrix);
}
auto column_of(const RealMatrix& a, std::size_t j) -> Vector {
    return a.rows() == 0 ? Vector{} : a.column(j);
}
// h - g x is in the cone for all inequalities together.
struct Stacked {
    std::vector<Block> blocks;
    Columns g;
    Vector h;
};
auto stack(const ConicProgram& p) -> Stacked {
    Stacked out;
    out.h = p.bound;
    if (!p.bound.empty()) {
        out.blocks.push_back({Shape::linear, p.bound.size(), p.bound.size()});
    }
    for (const NormConstraint& k : p.norms) {
        out.h.push_back(k.d);
        out.h.append_range(k.b);
        out.blocks.push_back({Shape::norm, k.b.size() + 1, k.b.size() + 1});
    }
    const auto packed = [](const RealMatrix& a) {
        Vector x(a.rows() * (a.rows() + 1) / 2);
        pack(a, x);
        return x;
    };
    for (const MatrixInequality& k : p.matrices) {
        const Vector constant = packed(k.constant);
        out.blocks.push_back({Shape::matrix, k.constant.rows(), constant.size()});
        out.h.append_range(constant);
    }
    for (std::size_t j = 0; j < p.objective.size(); ++j) {
        Vector column = column_of(p.g, j);
        column.reserve(out.h.size());
        for (const NormConstraint& k : p.norms) {
            column.push_back(k.c.empty() ? 0.0 : k.c[j]);
            column.append_range(column_of(k.a, j));
        }
        for (const MatrixInequality& k : p.matrices) {
            column.append_range(packed(k.coefficients[j]));
        }
        scale(std::span{column}.subspan(p.bound.size()), -1.0);
        out.g.push_back(std::move(column));
    }
    return out;
}
auto columns_of(const RealMatrix& a, std::size_t count) -> Columns {
    return std::views::iota(std::size_t{0}, count) | std::views::transform([&a](std::size_t j) { return column_of(a, j); }) | std::ranges::to<Columns>();
}
auto row_products(const RealMatrix& a, std::span<const double> x) -> Vector {
    return std::views::iota(std::size_t{0}, a.rows()) | std::views::transform([&](std::size_t i) { return dot(a.row(i), x); }) | std::ranges::to<Vector>();
}

// The program in the unknowns v of x = origin + basis v, with the equations solved and the columns of the
// inequalities orthonormal.
class Reduced {
public:
    Reduced(const ConicProgram& p, const Stacked& all)
        : program_(p), all_(all), units_(p.objective.size(), 1.0), rows_(all.h.size(), 1.0), e_rows_(p.e.rows(), 1.0) {
        Columns e = columns_of(p.e, p.objective.size());
        Columns g = all.g;
        for (int round = 0; round < 2; ++round) {
            balance(e, g);
        }
        solve_equations(transposed(e, p.e.rows()));
        orthogonalize(g);
    }
    [[nodiscard]] auto standard() const -> const Standard& { return standard_; }
    // A direction with slope -1 of the objective along which the constraints do not change, if there is one.
    [[nodiscard]] auto free_ray() const -> const std::optional<Vector>& { return free_ray_; }
    // Weights of the equations that add up to 0 = -1, if there are any.
    [[nodiscard]] auto contradiction() const -> const std::optional<Vector>& { return contradiction_; }
    [[nodiscard]] auto point(std::span<const double> v) const -> Vector {
        Vector x = direction(v);
        add(x, 1.0, origin_);
        return x;
    }
    [[nodiscard]] auto direction(std::span<const double> v) const -> Vector {
        Vector w = gn_->solve_upper(Vector(v.begin(), v.end()));
        scale(w, h_size_);
        return expand(w);
    }
    [[nodiscard]] auto multipliers(Vector z) const -> Vector {
        scale_each(z, rows_);
        scale(z, c_size_);
        return z;
    }
    // The y for which e' y is nearest to `right`.
    [[nodiscard]] auto equality_multipliers(Vector right) const -> Vector {
        scale_each(right, units_);
        const Vector inner = et_->solve_upper(et_->rotate_back(std::move(right)));
        Vector y(program_.e.rows());
        for (const auto [place, v] : std::views::zip(et_->order(), inner) | std::views::take(et_->rank())) {
            y[place] = v * e_rows_[place];
        }
        return y;
    }

private:
    // The largest element of each row, of each block other than the linear one, and then of each column becomes 1.
    auto balance(Columns& e, Columns& g) -> void {
        const auto row_factors = [](const Columns& a, std::size_t rows) {
            Vector most(rows);
            for (const Vector& column : a) {
                std::ranges::transform(most, column, most.begin(), [](double m, double v) { return std::max(m, std::abs(v)); });
            }
            return most;
        };
        const auto invert = [](double m) { return m > 0.0 ? 1.0 / m : 1.0; };
        Vector now = row_factors(g, rows_.size());
        Vector e_now = row_factors(e, e_rows_.size());
        for_blocks(
            all_.blocks,
            [](std::size_t, const Block& block, std::span<double> part) {
                if (block.shape != Shape::linear) {
                    std::ranges::fill(part, std::ranges::max(part));
                }
            },
            std::span{now});
        std::ranges::transform(now, now.begin(), invert);
        std::ranges::transform(e_now, e_now.begin(), invert);
        scale_each(rows_, now);
        scale_each(e_rows_, e_now);
        for (auto&& [column, equal, one] : std::views::zip(g, e, units_)) {
            scale_each(column, now);
            scale_each(equal, e_now);
            const double factor = invert(std::max(largest(column), largest(equal)));
            scale(column, factor);
            scale(equal, factor);
            one *= factor;
        }
    }
    [[nodiscard]] static auto rank_tolerance(std::size_t a, std::size_t b) -> double { return 8.0 * kEpsilon * static_cast<double>(std::max(a, b)); }
    // e' = Q R: the first columns of Q span the rows of e, the others the solutions of e x = 0.
    auto solve_equations(const Columns& rows) -> void {
        const std::size_t n = units_.size();
        et_.emplace(rows, n, rank_tolerance(n, rows.size()));
        Vector values = program_.value;
        scale_each(values, e_rows_);
        Vector right = et_->order() | std::views::transform([&values](std::size_t place) { return values[place]; }) | std::ranges::to<Vector>();
        right = et_->solve_lower(std::move(right));
        right.resize(et_->rank());
        right.resize(n);
        origin_ = et_->rotate(std::move(right));
        // What is left of the equations that depend on the others.
        Vector rest = values;
        for (auto [v, row] : std::views::zip(rest, rows)) {
            v -= dot(row, origin_);
        }
        if (largest(rest) > 1e-10 * std::max(largest(values), largest(origin_))) {
            contradict(transposed(rows, n), std::move(rest));
        }
        scale_each(origin_, units_);
    }
    // The part of the rest that no x can remove is orthogonal to the columns of e.
    auto contradict(const Columns& e, Vector rest) -> void {
        const Qr qr(e, rest.size(), rank_tolerance(e.size(), rest.size()));
        Vector y = qr.rotate_back(std::move(rest));
        std::ranges::fill(y | std::views::take(qr.rank()), 0.0);
        y = qr.rotate(std::move(y));
        scale_each(y, e_rows_);
        scale(y, -1.0 / dot(y, program_.value));
        contradiction_ = std::move(y);
    }
    // x = units basis w, w in the order of the factorization and 0 beyond its end.
    [[nodiscard]] auto expand(std::span<const double> w) const -> Vector {
        Vector x(units_.size());
        const auto part = std::span{x}.subspan(et_->rank());
        for (const auto [place, v] : std::views::zip(gn_->order(), w)) {
            part[place] = v;
        }
        x = et_->rotate(std::move(x));
        scale_each(x, units_);
        return x;
    }
    auto orthogonalize(const Columns& g) -> void {
        const std::size_t n = units_.size();
        const std::size_t m = rows_.size();
        const std::size_t left = n - et_->rank();
        // The rows of g in the coordinates of Q, without those of the equations.
        Columns rows = transposed(g, m);
        for (Vector& row : rows) {
            row = et_->rotate_back(std::move(row));
        }
        Columns gn = transposed(rows, n);
        gn.erase(gn.begin(), gn.begin() + static_cast<std::ptrdiff_t>(et_->rank()));
        gn_.emplace(std::move(gn), m, rank_tolerance(n, m));
        const std::size_t rank = gn_->rank();

        Vector c = program_.objective;
        scale_each(c, units_);
        c = et_->rotate_back(std::move(c));
        const auto free_part = std::span{c}.subspan(et_->rank());
        const Vector ordered = gn_->order() | std::views::transform([free_part](std::size_t place) { return free_part[place]; }) | std::ranges::to<Vector>();
        Vector inner = gn_->solve_lower(ordered);
        inner.resize(rank);
        // An objective that the equations fix leaves rounding, which would count as a slope.
        if (length(free_part) <= rank_tolerance(n, m) * length(c)) {
            std::ranges::fill(inner, 0.0);
        }
        // The directions that g does not see: a slope of the objective along them has no end.
        Vector w(left);
        for (std::size_t k = rank; k < left; ++k) {
            w[k] = dot(gn_->above(k), inner) - ordered[k];
        }
        if (largest(w) > 1e-10 * std::max(length(c), length(inner))) {
            for (std::size_t k = rank; k < left; ++k) {
                add(w, -w[k], gn_->above(k));
            }
            Vector ray = expand(gn_->solve_upper(std::move(w)));
            scale(ray, -1.0 / dot(ray, program_.objective));
            free_ray_ = std::move(ray);
        }
        standard_.blocks = all_.blocks;
        for (std::size_t k = 0; k < rank; ++k) {
            Vector e(m);
            e[k] = 1.0;
            standard_.g.push_back(gn_->rotate(std::move(e)));
        }
        standard_.h = all_.h;
        Vector sizes = all_.h;
        std::ranges::transform(sizes, sizes.begin(), [](double v) { return std::abs(v); });
        for (const auto& [column, v] : std::views::zip(all_.g, origin_)) {
            add(standard_.h, -v, column);
            std::ranges::transform(sizes, column, sizes.begin(), [v](double sum, double a) { return sum + std::abs(v * a); });
        }
        for (auto [v, size] : std::views::zip(standard_.h, sizes)) {
            v = std::abs(v) <= rank_tolerance(n, m) * size ? 0.0 : v;
        }
        scale_each(standard_.h, rows_);
        standard_.c = std::move(inner);
        const auto to_unit = [](Vector& x) {
            const double size = length(x) > 0.0 ? length(x) : 1.0;
            scale(x, 1.0 / size);
            return size;
        };
        h_size_ = to_unit(standard_.h);
        c_size_ = to_unit(standard_.c);
    }

    const ConicProgram& program_;
    const Stacked& all_;
    Vector units_;   // an unknown is its unit times the one in the balanced program
    Vector rows_;    // the factors of the inequalities
    Vector e_rows_;  // and of the equations
    std::optional<Qr> et_;
    std::optional<Qr> gn_;
    Vector origin_;
    Standard standard_;
    double h_size_ = 1.0;
    double c_size_ = 1.0;
    std::optional<Vector> free_ray_;
    std::optional<Vector> contradiction_;
};

// The largest by which x misses a constraint. With a constant of 0 instead of 1 those without their constant parts.
auto violation(const ConicProgram& p, const Stacked& all, std::span<const double> x, double constant) -> Result<double> {
    Vector s = times(all.g, x, all.h.size());
    scale(s, -1.0);
    add(s, constant, all.h);
    Vector rest = row_products(p.e, x);
    add(rest, -constant, p.value);
    bool ok = finite(s) && finite(rest);
    double worst = largest(rest);
    for_blocks(
        all.blocks,
        [&](std::size_t, const Block& block, std::span<const double> part) {
            const auto d = ok ? depth(block, part) : Result<double>{0.0};
            ok = ok && d.has_value() && std::isfinite(*d);
            worst = std::max(worst, -d.value_or(0.0));
        },
        std::span<const double>{s});
    return ok ? Result<double>{worst} : Result<double>{std::unexpect, MathError::overflow};
}
// About the multiplications of one iteration.
auto work_of(const ConicProgram& p) -> double {
    const auto n = static_cast<double>(p.objective.size());
    const auto equations = static_cast<double>(p.value.size());
    double numbers = static_cast<double>(p.bound.size()) + equations;
    double cubes = 0.0;
    for (const NormConstraint& k : p.norms) {
        numbers += static_cast<double>(k.b.size() + 1);
    }
    for (const MatrixInequality& k : p.matrices) {
        const auto order = static_cast<double>(k.constant.rows());
        numbers += 0.5 * order * order;
        cubes += order * order * order;
    }
    return n * numbers * (n + equations) + (n + 20.0) * cubes;
}

// g' z + objective c, the derivative of the Lagrangian without the equations.
auto slope_of(const ConicProgram& p, const Stacked& all, const Vector& z, double objective) -> Vector {
    Vector slope = transposed_times(all.g, z);
    add(slope, objective, p.objective);
    return slope;
}
// Writes the multipliers of the inequalities and what the derivative of the Lagrangian misses.
auto write_dual(ConicSolution& out, const ConicProgram& p, const Stacked& all, const Vector& z) -> void {
    Vector slope = slope_of(p, all, z, out.status == ConicStatus::optimal ? 1.0 : 0.0);
    for (std::size_t i = 0; i < p.e.rows(); ++i) {
        add(slope, out.equality_multipliers[i], p.e.row(i));
    }
    out.dual_violation = largest(slope);
    for_blocks(
        all.blocks,
        [&out](std::size_t, const Block& block, std::span<const double> part) {
            switch (block.shape) {
                case Shape::linear:
                    out.inequality_multipliers.assign(part.begin(), part.end());
                    break;
                case Shape::norm:
                    out.norm_multipliers.emplace_back(part.begin(), part.end());
                    break;
                case Shape::matrix:
                    out.matrix_multipliers.push_back(unpack(part, block.order));
                    break;
            }
        },
        std::span<const double>{z});
}
// The y that goes with z.
auto equality_part(const ConicProgram& p, const Stacked& all, const Reduced& reduced, const Vector& z, double objective) -> Vector {
    Vector right = slope_of(p, all, z, objective);
    scale(right, -1.0);
    return reduced.equality_multipliers(std::move(right));
}
auto infeasible(const ConicProgram& p, const Stacked& all, const Reduced& reduced, Vector z) -> Result<ConicSolution> {
    ConicSolution out{.status = ConicStatus::infeasible, .x = {}};
    out.equality_multipliers = equality_part(p, all, reduced, z, 0.0);
    const double value = -(dot(all.h, z) + dot(p.value, out.equality_multipliers));
    if (!(value > 0.0)) {
        return Result<ConicSolution>{std::unexpect, MathError::not_converged};
    }
    scale(z, 1.0 / value);
    scale(out.equality_multipliers, 1.0 / value);
    write_dual(out, p, all, z);
    if (!finite(z) || !finite(out.equality_multipliers) || !std::isfinite(out.dual_violation)) {
        return Result<ConicSolution>{std::unexpect, MathError::overflow};
    }
    return out;
}
auto optimal(const ConicProgram& p, const Stacked& all, const Reduced& reduced, const Outcome& found) -> Result<ConicSolution> {
    ConicSolution out{.x = reduced.point(found.x)};
    const Vector z = reduced.multipliers(found.z);
    out.equality_multipliers = equality_part(p, all, reduced, z, 1.0);
    out.objective = dot(p.objective, out.x);
    out.gap = std::abs(out.objective + dot(all.h, z) + dot(p.value, out.equality_multipliers));
    write_dual(out, p, all, z);
    if (!finite(out.x) || !finite(z) || !finite(out.equality_multipliers) || !std::isfinite(out.objective + out.gap + out.dual_violation)) {
        return Result<ConicSolution>{std::unexpect, MathError::overflow};
    }
    return violation(p, all, out.x, 1.0).transform([&out](double worst) {
        out.violation = worst;
        return out;
    });
}

}  // namespace

auto solve_conic(const ConicProgram& program, const ConicOptions& options) -> Result<ConicSolution> {
    using Answer = Result<ConicSolution>;
    if (!valid(program) || !(options.tolerance > 0.0) || !(options.tolerance < 0.01)) {
        return Answer{std::unexpect, MathError::domain_error};
    }
    if (work_of(program) > kMaxConicWork) {
        return Answer{std::unexpect, MathError::not_implemented};
    }
    const Stacked all = stack(program);
    const Reduced reduced(program, all);
    if (reduced.contradiction()) {
        ConicSolution out{.status = ConicStatus::infeasible, .x = {}, .equality_multipliers = *reduced.contradiction()};
        write_dual(out, program, all, Vector(all.h.size()));
        return finite(out.equality_multipliers) ? Answer{out} : Answer{std::unexpect, MathError::overflow};
    }
    Outcome found;
    std::optional<Vector> ray = reduced.free_ray();
    if (!ray && !all.h.empty()) {
        const auto done = Method(reduced.standard(), options).run();
        if (!done) {
            return Answer{std::unexpect, done.error()};
        }
        found = *done;
    }
    if (found.status == ConicStatus::unbounded) {
        ray = reduced.direction(found.x);
        scale(*ray, -1.0 / dot(*ray, program.objective));
    }
    if (ray && !finite(*ray)) {
        return Answer{std::unexpect, MathError::overflow};
    }
    if (ray) {
        // The objective has no bound if there is a feasible point at all.
        ConicProgram feasibility = program;
        std::ranges::fill(feasibility.objective, 0.0);
        return solve_conic(feasibility, options).and_then([&](ConicSolution point) -> Answer {
            point.iterations += found.iterations;
            if (point.status == ConicStatus::infeasible) {
                return point;
            }
            return violation(program, all, *ray, 0.0).transform([&](double worst) {
                return ConicSolution{.status = ConicStatus::unbounded, .x = {}, .ray = *ray, .violation = worst, .iterations = point.iterations};
            });
        });
    }
    auto out = found.status == ConicStatus::infeasible ? infeasible(program, all, reduced, reduced.multipliers(found.z)) : optimal(program, all, reduced, found);
    return std::move(out).transform([&found](ConicSolution s) {
        s.iterations = found.iterations;
        return s;
    });
}

auto minimize_trace(const TraceProgram& program, const ConicOptions& options) -> Result<TraceSolution> {
    using Answer = Result<TraceSolution>;
    const auto fits = [&program](const RealMatrix& a) { return a.rows() == program.cost.rows() && symmetric(a); };
    if (!symmetric(program.cost) || program.constraints.empty() || program.constraints.size() != program.values.size() || !finite(program.values) ||
        !std::ranges::all_of(program.constraints, fits)) {
        return Answer{std::unexpect, MathError::domain_error};
    }
    const std::size_t order = program.cost.rows();
    // Maximize values . y with cost - sum y_i constraints[i] positive semidefinite; its multiplier is X.
    ConicProgram dual{.objective = program.values, .matrices = {{.constant = program.cost, .coefficients = program.constraints}}};
    scale(dual.objective, -1.0);
    for (RealMatrix& a : dual.matrices.front().coefficients) {
        for (std::size_t i = 0; i < order; ++i) {
            scale(a.row(i), -1.0);
        }
    }
    const auto trace = [order](const RealMatrix& a, const RealMatrix& b) {
        return std::ranges::fold_left(std::views::iota(std::size_t{0}, order), 0.0, [&](double sum, std::size_t i) { return sum + dot(a.row(i), b.row(i)); });
    };
    return solve_conic(dual, options).and_then([&](const ConicSolution& s) -> Answer {
        TraceSolution out{.x = {}, .iterations = s.iterations};
        switch (s.status) {
            case ConicStatus::unbounded:
                out.status = ConicStatus::infeasible;
                return out;
            case ConicStatus::infeasible: {
                // The certificate is a direction in which the trace falls. What is left is whether there is an X at all;
                // with no cost y = 0 is feasible, so that this ends here.
                TraceProgram any = program;
                any.cost = RealMatrix(order, order);
                if (any.cost == program.cost) {
                    return Answer{std::unexpect, MathError::not_converged};
                }
                return minimize_trace(any, options).transform([&out](const TraceSolution& point) {
                    out.status = point.status == ConicStatus::optimal ? ConicStatus::unbounded : ConicStatus::infeasible;
                    out.iterations += point.iterations;
                    return out;
                });
            }
            case ConicStatus::optimal:
                break;
        }
        out.x = s.matrix_multipliers.front();
        out.objective = trace(program.cost, out.x);
        out.multipliers = s.x;
        out.gap = std::abs(out.objective + s.objective);
        for (const auto& [a, value] : std::views::zip(program.constraints, program.values)) {
            out.violation = std::max(out.violation, std::abs(trace(a, out.x) - value));
        }
        return out;
    });
}

}  // namespace nimblecas
