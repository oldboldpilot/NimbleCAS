// Fuzz tests for nimblecas.qr_updates (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed: a matrix and a run of changes, done on the factors and on the matrix itself.

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.qr_updates;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;

namespace {

using Vector = std::vector<double>;
using Rows = std::vector<Vector>;

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    // Often small integers, so that columns and rows depend on each other.
    auto number() -> double { return small ? static_cast<double>(below(3)) - 1.0 : scale * (static_cast<double>(below(2000001)) / 1000000.0 - 1.0); }
    auto vector(std::size_t n) -> Vector {
        Vector out(n);
        std::ranges::generate(out, [&] { return number(); });
        return out;
    }
    bool small = false;
    double scale = 1.0;
    std::mt19937_64 engine;
};

auto matrix(const Rows& rows) -> RealMatrix { return RealMatrix::from_rows(rows).value_or(RealMatrix{}); }
auto length(std::span<const double> x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double sum, double v) { return std::hypot(sum, v); });
}

// Q R = a and Q'Q = 1 within `bound` times |a|, and R upper triangular with exact zeros.
auto fits(const UpdatedQr& f, const Rows& rows, double size, double bound) -> Verdict {
    const RealMatrix a = matrix(rows);
    const RealMatrix q = f.q();
    if (f.rows() != a.rows() || f.cols() != a.cols() || q.rows() != a.rows() || f.r().rows() != a.cols()) {
        return "shapes";
    }
    for (std::size_t i = 0; i < a.cols(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (std::abs(f.r().at(i, j)) > bound * size) {
                return "R is not triangular";
            }
        }
    }
    const double off = length(q.times(f.r()).plus(a, -1.0).entries());
    const double skew = length(q.transposed().times(q).plus(RealMatrix::identity(a.cols()), -1.0).entries());
    return off <= bound * size && skew <= bound ? fuzz::pass() : Verdict{std::format("Q R is off by {} of {}, Q'Q by {}", off, size, skew)};
}

auto changes(std::int64_t seed, int kind) -> Verdict {
    Random r(seed);
    r.small = r.below(3) == 0;
    r.scale = std::pow(10.0, static_cast<double>(r.below(13)) - 6.0);
    const std::size_t n = 1 + r.below(5);
    const std::size_t m = n + r.below(6);
    Rows rows;
    for (std::size_t i = 0; i < m; ++i) {
        rows.push_back(r.vector(n));
    }
    auto made = UpdatedQr::factorize(matrix(rows));
    if (!made) {
        return "refused";
    }
    UpdatedQr f = *made;
    double size = length(matrix(rows).entries());  // the largest so far: errors stay when elements go
    if (const Verdict v = fits(f, rows, size, 1e-13)) {
        return v;
    }
    for (int k = 0; k < 12; ++k) {
        // The kind under test each second time.
        const int now = k % 2 == 0 ? kind : static_cast<int>(r.below(5));
        const std::size_t height = rows.size();
        const std::size_t width = rows.front().size();
        const Rows before = rows;
        Result<void> done;
        bool allowed = true;
        if (now == 0) {
            const std::size_t at = r.below(height + 1);
            const Vector row = r.vector(width);
            done = f.insert_row(at, row);
            rows.insert(std::next(rows.begin(), static_cast<std::ptrdiff_t>(at)), row);
        } else if (now == 1) {
            const std::size_t at = r.below(height);
            allowed = height > width;
            done = f.remove_row(at);
            rows.erase(std::next(rows.begin(), static_cast<std::ptrdiff_t>(at)));
        } else if (now == 2) {
            const std::size_t at = r.below(width + 1);
            const Vector column = r.vector(height);
            allowed = height > width;
            done = f.insert_column(at, column);
            for (std::size_t i = 0; i < height; ++i) {
                rows[i].insert(std::next(rows[i].begin(), static_cast<std::ptrdiff_t>(at)), column[i]);
            }
        } else if (now == 3) {
            const std::size_t at = r.below(width);
            allowed = width > 1;
            done = f.remove_column(at);
            for (Vector& row : rows) {
                row.erase(std::next(row.begin(), static_cast<std::ptrdiff_t>(at)));
            }
        } else {
            const Vector u = r.vector(height);
            const Vector v = r.vector(width);
            done = f.add_product(u, v);
            for (std::size_t i = 0; i < height; ++i) {
                std::ranges::transform(rows[i], v, rows[i].begin(), [&](double a, double b) { return a + u[i] * b; });
            }
            size = std::max(size, length(u) * length(v));
        }
        if (done.has_value() != allowed) {
            return std::format("change {} of kind {} on {} by {}", k, now, height, width);
        }
        if (!allowed) {
            rows = before;
        }
        size = std::max(size, length(matrix(rows).entries()));
        if (const Verdict v = fits(f, rows, size, 1e-12)) {
            return std::format("after change {} of kind {} on {} by {}: {}", k, now, height, width, *v);
        }
    }
    return fuzz::pass();
}
auto law_of(int kind) {
    return [kind](std::int64_t seed) { return changes(seed, kind); };
}

// The rest b - a x is orthogonal to the columns of a.
auto solve_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(5);
    Rows rows;
    const std::size_t m = n + r.below(6);
    for (std::size_t i = 0; i < m; ++i) {
        rows.push_back(r.vector(n));
    }
    const RealMatrix a = matrix(rows);
    const Vector b = r.vector(rows.size());
    const auto x = UpdatedQr::factorize(a).and_then([&](const UpdatedQr& f) { return f.solve(b); });
    if (!x) {
        return x == std::unexpected(MathError::domain_error) ? fuzz::pass() : Verdict{"an error"};
    }
    Vector rest = b;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        rest[i] -= std::inner_product(x->begin(), x->end(), rows[i].begin(), 0.0);
    }
    const double scale = length(a.entries());
    for (std::size_t j = 0; j < n; ++j) {
        double sum = 0.0;
        for (std::size_t i = 0; i < rows.size(); ++i) {
            sum += rest[i] * a.at(i, j);
        }
        if (!(std::abs(sum) <= 1e-13 * scale * (scale * length(*x) + length(b)))) {
            return std::format("the rest is not orthogonal to column {}: {}", j, sum);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.qr_updates", 300)
        .function("UpdatedQr::factorize", law_of(4), seed)
        .function("UpdatedQr::insert_row", law_of(0), seed)
        .function("UpdatedQr::remove_row", law_of(1), seed)
        .function("UpdatedQr::insert_column", law_of(2), seed)
        .function("UpdatedQr::remove_column", law_of(3), seed)
        .function("UpdatedQr::add_product", law_of(4), seed)
        .function("UpdatedQr::rows", law_of(0), seed)
        .function("UpdatedQr::cols", law_of(2), seed)
        .function("UpdatedQr::q", law_of(1), seed)
        .function("UpdatedQr::r", law_of(3), seed)
        .function("UpdatedQr::solve", solve_law, seed)
        .run();
}
