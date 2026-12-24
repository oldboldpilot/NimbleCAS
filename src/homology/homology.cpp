// nimblecas.homology: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.homology;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas::topology {
namespace {

using Words = std::vector<std::uint64_t>;

auto number(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto is_unit(const BigInt& v) -> bool {
    static const BigInt kOne = number(1);
    static const BigInt kMinusOne = number(-1);
    return v == kOne || v == kMinusOne;
}

// t += q s. Nearly every factor of a boundary matrix is 1 or -1, which needs no product.
auto add_scaled(BigInt& t, const BigInt& q, const BigInt& s) -> void {
    if (s.is_zero()) {
        return;
    }
    if (!is_unit(q)) {
        t = t + q * s;
    } else if (q.sign() > 0) {
        t = t + s;
    } else {
        t = t - s;
    }
}
// target += factor * source
auto add_multiple(Chain& target, const Chain& source, const BigInt& factor) -> void {
    for (auto [t, s] : std::views::zip(target, source)) {
        add_scaled(t, factor, s);
    }
}
auto negate_all(Chain& v) -> void {
    for (BigInt& x : v) {
        x = x.negate();
    }
}

// --- Smith normal form -------------------------------------------------------

// The transforms are kept only where a caller asks: they are as large as the matrix is wide.
class Elimination {
public:
    Elimination(const IntMatrix& a, bool left, bool right) : d_(a), left_(left), right_(right) {
        if (left_) {
            u_ = IntMatrix::identity(a.rows);
            u_inverse_ = IntMatrix::identity(a.rows);
        }
        if (right_) {
            v_ = IntMatrix::identity(a.cols);
            v_inverse_ = IntMatrix::identity(a.cols);
        }
    }

    auto run() -> SmithForm {
        std::vector<BigInt> factors;
        for (std::size_t t = 0; t < std::min(d_.rows, d_.cols); ++t) {
            if (!settle(t)) {
                break;
            }
            if (d_.data[t][t].sign() < 0) {
                negate_row(t);
            }
            factors.push_back(d_.data[t][t]);
        }
        const std::size_t rank = factors.size();
        return {std::move(u_),        std::move(d_), std::move(v_), std::move(u_inverse_),
                std::move(v_inverse_), rank,         std::move(factors)};
    }

private:
    // Brings the pivot of step t to (t, t), with its row and column clear and dividing all that
    // is left. False when nothing is left.
    auto settle(std::size_t t) -> bool {
        while (true) {
            const auto found = smallest(t);
            if (!found) {
                return false;
            }
            swap_rows(t, found->first);
            swap_columns(t, found->second);
            const BigInt pivot = d_.data[t][t];
            bool clear = true;
            for (std::size_t i = t + 1; i < d_.rows; ++i) {
                if (!d_.data[i][t].is_zero()) {
                    add_row(i, t, quotient(d_.data[i][t], pivot).negate());
                    clear = clear && d_.data[i][t].is_zero();
                }
            }
            for (std::size_t j = t + 1; j < d_.cols; ++j) {
                if (!d_.data[t][j].is_zero()) {
                    add_column(j, t, quotient(d_.data[t][j], pivot).negate());
                    clear = clear && d_.data[t][j].is_zero();
                }
            }
            if (!clear) {
                continue;  // a remainder is smaller than the pivot
            }
            const auto other = indivisible(t, pivot);
            if (!other) {
                return true;
            }
            add_row(t, *other, number(1));
        }
    }
    static auto quotient(const BigInt& a, const BigInt& nonzero) -> BigInt {
        return a.divide(nonzero).value_or(BigInt{});
    }
    [[nodiscard]] auto smallest(std::size_t t) const
        -> std::optional<std::pair<std::size_t, std::size_t>> {
        std::optional<std::pair<std::size_t, std::size_t>> best;
        BigInt size;
        for (std::size_t i = t; i < d_.rows; ++i) {
            for (std::size_t j = t; j < d_.cols; ++j) {
                const BigInt& v = d_.data[i][j];
                if (v.is_zero()) {
                    continue;
                }
                if (is_unit(v)) {
                    return std::pair{i, j};
                }
                BigInt magnitude = v.abs();
                if (!best || magnitude < size) {
                    best = {i, j};
                    size = std::move(magnitude);
                }
            }
        }
        return best;
    }
    [[nodiscard]] auto indivisible(std::size_t t, const BigInt& pivot) const
        -> std::optional<std::size_t> {
        if (is_unit(pivot)) {
            return std::nullopt;
        }
        for (std::size_t i = t + 1; i < d_.rows; ++i) {
            for (std::size_t j = t + 1; j < d_.cols; ++j) {
                if (!d_.data[i][j].mod(pivot).value_or(BigInt{}).is_zero()) {
                    return i;
                }
            }
        }
        return std::nullopt;
    }

    static auto column_add(IntMatrix& m, std::size_t target, std::size_t source, const BigInt& q)
        -> void {
        for (Chain& row : m.data) {
            add_scaled(row[target], q, row[source]);
        }
    }
    static auto column_swap(IntMatrix& m, std::size_t a, std::size_t b) -> void {
        for (Chain& row : m.data) {
            std::swap(row[a], row[b]);
        }
    }

    // row i += q row k
    auto add_row(std::size_t i, std::size_t k, const BigInt& q) -> void {
        add_multiple(d_.data[i], d_.data[k], q);
        if (left_) {
            add_multiple(u_.data[i], u_.data[k], q);
            column_add(u_inverse_, k, i, q.negate());
        }
    }
    // column j += q column k
    auto add_column(std::size_t j, std::size_t k, const BigInt& q) -> void {
        column_add(d_, j, k, q);
        if (right_) {
            column_add(v_, j, k, q);
            add_multiple(v_inverse_.data[k], v_inverse_.data[j], q.negate());
        }
    }
    auto swap_rows(std::size_t a, std::size_t b) -> void {
        if (a == b) {
            return;
        }
        std::swap(d_.data[a], d_.data[b]);
        if (left_) {
            std::swap(u_.data[a], u_.data[b]);
            column_swap(u_inverse_, a, b);
        }
    }
    auto swap_columns(std::size_t a, std::size_t b) -> void {
        if (a == b) {
            return;
        }
        column_swap(d_, a, b);
        if (right_) {
            column_swap(v_, a, b);
            std::swap(v_inverse_.data[a], v_inverse_.data[b]);
        }
    }
    auto negate_row(std::size_t t) -> void {
        negate_all(d_.data[t]);
        if (left_) {
            negate_all(u_.data[t]);
            for (Chain& row : u_inverse_.data) {
                row[t] = row[t].negate();
            }
        }
    }

    IntMatrix d_;
    IntMatrix u_;
    IntMatrix u_inverse_;
    IntMatrix v_;
    IntMatrix v_inverse_;
    bool left_;
    bool right_;
};

auto too_large(const IntMatrix& a) -> bool {
    return a.rows > kMaxMatrixSize || a.cols > kMaxMatrixSize;
}

// ker(out) / im(in), where out in = 0.
auto quotient_group(const IntMatrix& out, const IntMatrix& in) -> Result<HomologyGroup> {
    if (too_large(out) || too_large(in)) {
        return make_error<HomologyGroup>(MathError::not_implemented);
    }
    const std::size_t n = out.cols;
    const SmithForm s = Elimination(out, false, true).run();
    return multiply(s.v_inverse, in).and_then([&](const auto& changed) -> Result<HomologyGroup> {
        // In the basis given by v, the cycles are the last n - rank coordinates.
        const std::size_t free = n - s.rank;
        IntMatrix b{free, in.cols, {}};
        b.data.assign(std::next(changed.data.begin(), static_cast<std::ptrdiff_t>(s.rank)),
                      changed.data.end());
        const SmithForm t = Elimination(b, true, false).run();

        IntMatrix tail{free, n, {}};
        tail.data.assign(std::next(s.v_inverse.data.begin(), static_cast<std::ptrdiff_t>(s.rank)),
                         s.v_inverse.data.end());
        return multiply(t.u, tail).and_then([&](const auto& coordinates) -> Result<HomologyGroup> {
            HomologyGroup group;
            group.closing = out;
            group.coordinates = {0, n, {}};
            return try_for_each(std::views::iota(0UZ, free), [&](std::size_t i) -> Result<void> {
                const BigInt order = i < t.rank ? t.invariant_factors[i] : BigInt{};
                if (order == number(1)) {
                    return {};
                }
                Chain inner(s.rank);
                std::ranges::copy(t.u_inverse.column(i), std::back_inserter(inner));
                return multiply(s.v, inner).transform([&](auto generator) {
                    group.orders.push_back(order);
                    group.generators.push_back(std::move(generator));
                    group.coordinates.data.push_back(coordinates.data[i]);
                    ++group.coordinates.rows;
                });
            }).and_then([&]() -> Result<HomologyGroup> { return std::move(group); });
        });
    });
}

// --- Arithmetic modulo a prime -----------------------------------------------

auto is_prime(std::uint32_t p) -> bool {
    if (p < 2 || p >= (1U << 31U)) {
        return false;
    }
    for (std::uint64_t d = 2; d * d <= p; ++d) {
        if (p % d == 0) {
            return false;
        }
    }
    return true;
}
auto residue(const BigInt& v, std::uint32_t p) -> std::uint64_t {
    const BigInt modulus = BigInt::from_u64(p);
    BigInt r = v.mod(modulus).value_or(BigInt{});
    if (r.is_negative()) {
        r = r + modulus;
    }
    std::uint64_t out = 0;
    for (const char c : r.to_string()) {
        out = out * 10 + static_cast<std::uint64_t>(c - '0');
    }
    return out;
}
auto residues(const Chain& v, std::uint32_t p) -> Words {
    Words out;
    out.reserve(v.size());
    for (const BigInt& x : v) {
        out.push_back(residue(x, p));
    }
    return out;
}
auto inverse_mod(std::uint64_t a, std::uint64_t p) -> std::uint64_t {
    std::uint64_t result = 1;
    for (std::uint64_t e = p - 2; e > 0; e >>= 1U) {
        if (e % 2 == 1) {
            result = result * a % p;
        }
        a = a * a % p;
    }
    return result;
}
// target -= factor * source, the target growing to the length of the source.
auto subtract_mod(Words& target, const Words& source, std::uint64_t factor, std::uint64_t p)
    -> void {
    target.resize(std::max(target.size(), source.size()), 0);
    for (auto [t, s] : std::views::zip(target, source)) {
        if (s != 0) {
            t = (t + (p - factor) * s) % p;
        }
    }
}

// Reduces v by the stored rows, in the order they were added, and adds to `combination` the
// tags used.
auto reduce(const ModGroup& g, Words& v, Words& combination) -> void {
    const std::uint64_t p = g.p;
    for (const auto [row, tag, pivot] : std::views::zip(g.rows, g.tags, g.pivots)) {
        const std::uint64_t f = v[pivot];
        if (f != 0) {
            subtract_mod(v, row, f, p);
            subtract_mod(combination, tag, p - f, p);
        }
    }
}
auto leading(const Words& v) -> std::optional<std::size_t> {
    const auto it = std::ranges::find_if(v, [](std::uint64_t x) { return x != 0; });
    if (it == v.end()) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(std::distance(v.begin(), it));
}
auto store(ModGroup& g, Words v, Words tag, std::size_t pivot) -> void {
    const std::uint64_t p = g.p;
    const std::uint64_t scale = inverse_mod(v[pivot], p);
    for (std::uint64_t& x : v) {
        x = x * scale % p;
    }
    for (std::uint64_t& x : tag) {
        x = x * scale % p;
    }
    g.rows.push_back(std::move(v));
    g.tags.push_back(std::move(tag));
    g.pivots.push_back(pivot);
}

// Reduced row echelon form, the zero rows removed; returns the pivot columns.
auto row_reduce(std::vector<Words>& rows, std::size_t cols, std::uint64_t p)
    -> std::vector<std::size_t> {
    std::vector<std::size_t> pivots;
    std::size_t done = 0;
    for (std::size_t c = 0; c < cols && done < rows.size(); ++c) {
        std::size_t found = done;
        while (found < rows.size() && rows[found][c] == 0) {
            ++found;
        }
        if (found == rows.size()) {
            continue;
        }
        std::swap(rows[done], rows[found]);
        const std::uint64_t scale = inverse_mod(rows[done][c], p);
        for (std::uint64_t& x : rows[done]) {
            x = x * scale % p;
        }
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (i != done && rows[i][c] != 0) {
                subtract_mod(rows[i], rows[done], rows[i][c], p);
            }
        }
        pivots.push_back(c);
        ++done;
    }
    rows.resize(done);
    return pivots;
}
auto rows_mod(const IntMatrix& m, std::uint32_t p) -> std::vector<Words> {
    std::vector<Words> out;
    out.reserve(m.rows);
    for (const Chain& row : m.data) {
        out.push_back(residues(row, p));
    }
    return out;
}

auto quotient_mod(const IntMatrix& out, const IntMatrix& in, std::uint32_t p) -> Result<ModGroup> {
    if (!is_prime(p)) {
        return make_error<ModGroup>(MathError::domain_error);
    }
    if (too_large(out) || too_large(in)) {
        return make_error<ModGroup>(MathError::not_implemented);
    }
    ModGroup g;
    g.p = p;
    for (std::size_t c = 0; c < in.cols; ++c) {
        Words v = residues(in.column(c), p);
        Words combination;
        reduce(g, v, combination);
        if (const auto pivot = leading(v)) {
            store(g, std::move(v), {}, *pivot);
        }
    }
    auto equations = rows_mod(out, p);
    const auto pivots = row_reduce(equations, out.cols, p);
    std::vector<bool> bound(out.cols, false);
    for (const std::size_t c : pivots) {
        bound[c] = true;
    }
    for (std::size_t free = 0; free < out.cols; ++free) {
        if (bound[free]) {
            continue;
        }
        Words kernel(out.cols, 0);
        kernel[free] = 1;
        for (const auto [row, c] : std::views::zip(equations, pivots)) {
            kernel[c] = (p - row[free]) % p;
        }
        Words v = kernel;
        Words used;
        reduce(g, v, used);
        const auto pivot = leading(v);
        if (!pivot) {
            continue;
        }
        Chain generator;
        for (const std::uint64_t x : kernel) {
            generator.push_back(BigInt::from_u64(x));
        }
        Words tag(g.generators.size() + 1, 0);
        tag.back() = 1;
        subtract_mod(tag, used, 1, p);
        g.generators.push_back(std::move(generator));
        store(g, std::move(v), std::move(tag), *pivot);
    }
    return g;
}

auto augmentation(std::size_t vertices) -> IntMatrix {
    return {1, vertices, {Chain(vertices, number(1))}};
}

auto rank_of(const IntMatrix& m, std::uint32_t p) -> std::size_t {
    if (p == 0) {
        return Elimination(m, false, false).run().rank;
    }
    auto rows = rows_mod(m, p);
    return row_reduce(rows, m.cols, p).size();
}

}  // namespace

// --- Matrices ----------------------------------------------------------------

auto IntMatrix::zero(std::size_t rows, std::size_t cols) -> IntMatrix {
    return {rows, cols, std::vector<Chain>(rows, Chain(cols))};
}
auto IntMatrix::identity(std::size_t n) -> IntMatrix {
    IntMatrix out = zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        out.data[i][i] = number(1);
    }
    return out;
}
auto IntMatrix::from_rows(const std::vector<std::vector<std::int64_t>>& rows, std::size_t cols)
    -> Result<IntMatrix> {
    IntMatrix out{rows.size(), cols, {}};
    for (const auto& row : rows) {
        if (row.size() != cols) {
            return make_error<IntMatrix>(MathError::domain_error);
        }
        Chain converted;
        std::ranges::transform(row, std::back_inserter(converted), number);
        out.data.push_back(std::move(converted));
    }
    return out;
}
auto IntMatrix::column(std::size_t c) const -> Chain {
    Chain out;
    out.reserve(rows);
    for (const Chain& row : data) {
        out.push_back(row[c]);
    }
    return out;
}
auto IntMatrix::transposed() const -> IntMatrix {
    IntMatrix out{cols, rows, {}};
    out.data.reserve(cols);
    for (std::size_t c = 0; c < cols; ++c) {
        out.data.push_back(column(c));
    }
    return out;
}
auto IntMatrix::is_zero() const -> bool {
    return std::ranges::all_of(data, [](const Chain& row) {
        return std::ranges::all_of(row, [](const BigInt& v) { return v.is_zero(); });
    });
}

auto multiply(const IntMatrix& a, const IntMatrix& b) -> Result<IntMatrix> {
    if (a.cols != b.rows) {
        return make_error<IntMatrix>(MathError::domain_error);
    }
    IntMatrix out = IntMatrix::zero(a.rows, b.cols);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t k = 0; k < a.cols; ++k) {
            if (!a.data[i][k].is_zero()) {
                add_multiple(out.data[i], b.data[k], a.data[i][k]);
            }
        }
    }
    return out;
}
auto multiply(const IntMatrix& a, const Chain& v) -> Result<Chain> {
    if (a.cols != v.size()) {
        return make_error<Chain>(MathError::domain_error);
    }
    Chain out;
    out.reserve(a.rows);
    for (const Chain& row : a.data) {
        BigInt sum;
        for (const auto [x, y] : std::views::zip(row, v)) {
            if (!x.is_zero() && !y.is_zero()) {
                sum = sum + x * y;
            }
        }
        out.push_back(std::move(sum));
    }
    return out;
}
auto smith_normal_form(const IntMatrix& a) -> Result<SmithForm> {
    if (too_large(a)) {
        return make_error<SmithForm>(MathError::not_implemented);
    }
    if (a.data.size() != a.rows ||
        !std::ranges::all_of(a.data, [&](const Chain& row) { return row.size() == a.cols; })) {
        return make_error<SmithForm>(MathError::domain_error);
    }
    return Elimination(a, true, true).run();
}

auto determinant(const IntMatrix& a) -> Result<BigInt> {
    if (a.rows != a.cols || too_large(a)) {
        return make_error<BigInt>(a.rows != a.cols ? MathError::domain_error
                                                   : MathError::not_implemented);
    }
    std::vector<Chain> m = a.data;
    BigInt previous = number(1);
    int sign = 1;
    for (std::size_t k = 0; k < a.rows; ++k) {
        std::size_t found = k;
        while (found < a.rows && m[found][k].is_zero()) {
            ++found;
        }
        if (found == a.rows) {
            return BigInt{};
        }
        if (found != k) {
            std::swap(m[k], m[found]);
            sign = -sign;
        }
        // Bareiss: the division is exact.
        for (std::size_t i = k + 1; i < a.rows; ++i) {
            for (std::size_t j = k + 1; j < a.cols; ++j) {
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]).divide(previous).value_or(BigInt{});
            }
        }
        previous = m[k][k];
    }
    return sign > 0 ? previous : previous.negate();
}

auto Inertia::signature() const -> std::int64_t {
    return static_cast<std::int64_t>(positive) - static_cast<std::int64_t>(negative);
}

auto inertia(const IntMatrix& a) -> Result<Inertia> {
    if (too_large(a)) {
        return make_error<Inertia>(MathError::not_implemented);
    }
    if (a.rows != a.cols || a != a.transposed()) {
        return make_error<Inertia>(MathError::domain_error);
    }
    const std::size_t n = a.rows;
    std::vector<std::vector<BigRational>> m(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (const BigInt& v : a.data[i]) {
            m[i].push_back(BigRational::from_bigint(v));
        }
    }
    Inertia out;
    std::vector<bool> used(n, false);
    // Congruences: take a nonzero diagonal entry as pivot, or make one from an off-diagonal one.
    while (true) {
        std::optional<std::size_t> pivot;
        for (std::size_t i = 0; i < n && !pivot; ++i) {
            if (!used[i] && !m[i][i].is_zero()) {
                pivot = i;
            }
        }
        if (!pivot) {
            std::optional<std::pair<std::size_t, std::size_t>> pair;
            for (std::size_t i = 0; i < n && !pair; ++i) {
                for (std::size_t j = 0; j < n && !pair; ++j) {
                    if (!used[i] && !used[j] && !m[i][j].is_zero()) {
                        pair = {i, j};
                    }
                }
            }
            if (!pair) {
                break;
            }
            // e_i := e_i + e_j gives the entry 2 m_ij at (i, i), the diagonal being zero.
            const auto [i, j] = *pair;
            for (std::size_t c = 0; c < n; ++c) {
                m[i][c] = m[i][c].add(m[j][c]);
            }
            for (std::size_t r = 0; r < n; ++r) {
                m[r][i] = m[r][i].add(m[r][j]);
            }
            pivot = i;
        }
        const std::size_t k = *pivot;
        used[k] = true;
        ++(m[k][k].sign() > 0 ? out.positive : out.negative);
        for (std::size_t i = 0; i < n; ++i) {
            if (used[i] || m[i][k].is_zero()) {
                continue;
            }
            const BigRational factor = m[i][k].divide(m[k][k]).value_or(BigRational{});
            for (std::size_t j = 0; j < n; ++j) {
                if (!used[j]) {
                    m[i][j] = m[i][j].subtract(factor.multiply(m[k][j]));
                }
            }
        }
    }
    out.zero = n - out.positive - out.negative;
    return out;
}

// --- Chain complexes ---------------------------------------------------------

auto ChainComplex::make(std::vector<std::size_t> cells, std::vector<IntMatrix> boundaries)
    -> Result<ChainComplex> {
    if (boundaries.size() + 1 != cells.size() && !(cells.empty() && boundaries.empty())) {
        return make_error<ChainComplex>(MathError::domain_error);
    }
    if (std::ranges::any_of(cells, [](std::size_t n) { return n > kMaxMatrixSize; })) {
        return make_error<ChainComplex>(MathError::not_implemented);
    }
    ChainComplex out;
    out.cells_ = std::move(cells);
    out.boundaries_ = std::move(boundaries);
    for (int k = 1; k <= out.top(); ++k) {
        const IntMatrix& d = out.boundaries_.at(static_cast<std::size_t>(k) - 1);
        if (d.rows != out.cells(k - 1) || d.cols != out.cells(k) || d.data.size() != d.rows ||
            !std::ranges::all_of(d.data, [&](const Chain& row) { return row.size() == d.cols; })) {
            return make_error<ChainComplex>(MathError::domain_error);
        }
    }
    for (int k = 2; k <= out.top(); ++k) {
        const auto square = multiply(out.boundary(k - 1), out.boundary(k));
        if (!square || !square->is_zero()) {
            return make_error<ChainComplex>(MathError::domain_error);
        }
    }
    return out;
}
auto ChainComplex::top() const -> int { return static_cast<int>(cells_.size()) - 1; }
auto ChainComplex::cells(int k) const -> std::size_t {
    return k < 0 || k > top() ? 0 : cells_[static_cast<std::size_t>(k)];
}
auto ChainComplex::boundary(int k) const -> IntMatrix {
    if (k >= 1 && k <= top()) {
        return boundaries_.at(static_cast<std::size_t>(k) - 1);
    }
    const std::size_t below = k > std::numeric_limits<int>::min() ? cells(k - 1) : 0;
    return IntMatrix::zero(below, cells(k));
}

auto HomologyGroup::rank() const -> std::size_t {
    return static_cast<std::size_t>(std::ranges::count_if(orders, [](const BigInt& v) {
        return v.is_zero();
    }));
}
auto HomologyGroup::torsion() const -> std::vector<BigInt> {
    std::vector<BigInt> out;
    std::ranges::copy_if(orders, std::back_inserter(out),
                         [](const BigInt& v) { return !v.is_zero(); });
    return out;
}
auto HomologyGroup::to_string() const -> std::string {
    std::string out;
    const auto append = [&](const std::string& part) {
        out += (out.empty() ? "" : " + ") + part;
    };
    if (const std::size_t r = rank(); r > 0) {
        append(r == 1 ? std::string{"Z"} : std::format("Z^{}", r));
    }
    for (const BigInt& d : torsion()) {
        append("Z/" + d.to_string());
    }
    return out.empty() ? "0" : out;
}

auto class_of(const HomologyGroup& group, const Chain& cycle) -> Result<Chain> {
    return multiply(group.closing, cycle).and_then([&](const auto& image) -> Result<Chain> {
        if (!std::ranges::all_of(image, [](const BigInt& v) { return v.is_zero(); })) {
            return make_error<Chain>(MathError::domain_error);
        }
        return multiply(group.coordinates, cycle).and_then([&](auto out) -> Result<Chain> {
            for (auto [x, order] : std::views::zip(out, group.orders)) {
                if (!order.is_zero()) {
                    x = x.mod(order).value_or(BigInt{});
                    if (x.is_negative()) {
                        x = x + order;
                    }
                }
            }
            return out;
        });
    });
}

namespace {
// Degrees past the ends are asked for by loops over k, and are zero.
auto clamp_degree(const ChainComplex& c, int k) -> int { return std::clamp(k, -2, c.top() + 2); }
}  // namespace

auto homology(const ChainComplex& c, int k) -> Result<HomologyGroup> {
    k = clamp_degree(c, k);
    return quotient_group(c.boundary(k), c.boundary(k + 1));
}
auto cohomology(const ChainComplex& c, int k) -> Result<HomologyGroup> {
    k = clamp_degree(c, k);
    return quotient_group(c.boundary(k + 1).transposed(), c.boundary(k).transposed());
}
auto reduced_homology(const ChainComplex& c, int k) -> Result<HomologyGroup> {
    const std::size_t n = c.cells(0);
    const auto check = multiply(augmentation(n), c.boundary(1));
    if (n == 0 || !check || !check->is_zero()) {
        return make_error<HomologyGroup>(MathError::domain_error);
    }
    k = clamp_degree(c, k);
    if (k == 0) {
        return quotient_group(augmentation(n), c.boundary(1));
    }
    return homology(c, k);
}
auto homology_mod(const ChainComplex& c, int k, std::uint32_t p) -> Result<ModGroup> {
    k = clamp_degree(c, k);
    return quotient_mod(c.boundary(k), c.boundary(k + 1), p);
}
auto cohomology_mod(const ChainComplex& c, int k, std::uint32_t p) -> Result<ModGroup> {
    k = clamp_degree(c, k);
    return quotient_mod(c.boundary(k + 1).transposed(), c.boundary(k).transposed(), p);
}
auto class_of_mod(const ModGroup& group, const Chain& cycle) -> Result<Chain> {
    const bool fits = std::ranges::all_of(
        group.rows, [&](const Words& row) { return row.size() == cycle.size(); });
    if (group.p < 2 || !fits) {
        return make_error<Chain>(MathError::domain_error);
    }
    Words v = residues(cycle, group.p);
    Words combination;
    reduce(group, v, combination);
    if (leading(v)) {
        return make_error<Chain>(MathError::domain_error);
    }
    combination.resize(group.generators.size(), 0);
    Chain out;
    for (const std::uint64_t x : combination) {
        out.push_back(BigInt::from_u64(x));
    }
    return out;
}

auto betti_numbers(const ChainComplex& c, std::uint32_t p) -> Result<std::vector<std::size_t>> {
    if (p != 0 && !is_prime(p)) {
        return make_error<std::vector<std::size_t>>(MathError::domain_error);
    }
    std::vector<std::size_t> ranks(1, 0);
    for (int k = 1; k <= c.top(); ++k) {
        ranks.push_back(rank_of(c.boundary(k), p));
    }
    ranks.push_back(0);
    std::vector<std::size_t> out;
    for (int k = 0; k <= c.top(); ++k) {
        const auto i = static_cast<std::size_t>(k);
        out.push_back(c.cells(k) - ranks.at(i) - ranks.at(i + 1));
    }
    return out;
}
auto euler_characteristic(const ChainComplex& c) -> std::int64_t {
    std::int64_t sum = 0;
    for (int k = 0; k <= c.top(); ++k) {
        const auto n = static_cast<std::int64_t>(c.cells(k));
        sum += k % 2 == 0 ? n : -n;
    }
    return sum;
}

auto tensor_product(const ChainComplex& c, const ChainComplex& d) -> Result<ChainComplex> {
    if (c.top() < 0 || d.top() < 0) {
        return ChainComplex{};
    }
    const int top = c.top() + d.top();
    std::vector<std::size_t> cells;
    // start[n][i]: where the block C_i x D_{n-i} begins in degree n.
    std::vector<std::vector<std::size_t>> start;
    for (int n = 0; n <= top; ++n) {
        std::size_t total = 0;
        start.emplace_back();
        for (int i = 0; i <= n; ++i) {
            start.back().push_back(total);
            total += c.cells(i) * d.cells(n - i);
        }
        if (total > kMaxMatrixSize) {
            return make_error<ChainComplex>(MathError::not_implemented);
        }
        cells.push_back(total);
    }
    std::vector<IntMatrix> boundaries;
    for (int n = 1; n <= top; ++n) {
        const auto degree = static_cast<std::size_t>(n);
        IntMatrix out = IntMatrix::zero(cells.at(degree - 1), cells.at(degree));
        for (int i = 0; i <= n; ++i) {
            const int j = n - i;
            const IntMatrix dc = c.boundary(i);
            const IntMatrix dd = d.boundary(j);
            for (std::size_t a = 0; a < c.cells(i); ++a) {
                for (std::size_t b = 0; b < d.cells(j); ++b) {
                    const std::size_t from =
                        start.at(degree).at(static_cast<std::size_t>(i)) + a * d.cells(j) + b;
                    for (std::size_t face = 0; face < c.cells(i - 1); ++face) {
                        if (!dc.data[face][a].is_zero()) {
                            const std::size_t to =
                                start.at(degree - 1).at(static_cast<std::size_t>(i) - 1) +
                                face * d.cells(j) + b;
                            out.data.at(to).at(from) = dc.data[face][a];
                        }
                    }
                    for (std::size_t face = 0; face < d.cells(j - 1); ++face) {
                        if (!dd.data[face][b].is_zero()) {
                            const std::size_t to =
                                start.at(degree - 1).at(static_cast<std::size_t>(i)) +
                                a * d.cells(j - 1) + face;
                            out.data.at(to).at(from) =
                                i % 2 == 0 ? dd.data[face][b] : dd.data[face][b].negate();
                        }
                    }
                }
            }
        }
        boundaries.push_back(std::move(out));
    }
    return ChainComplex::make(std::move(cells), std::move(boundaries));
}

// --- Simplicial complexes ----------------------------------------------------

namespace {

auto without(const Simplex& s, std::size_t position) -> Simplex {
    Simplex out = s;
    out.erase(std::next(out.begin(), static_cast<std::ptrdiff_t>(position)));
    return out;
}

// Adds s and its faces; false when there are too many.
auto add_closure(std::set<Simplex>& all, const Simplex& s) -> bool {
    if (s.empty() || !all.insert(s).second) {
        return true;
    }
    if (all.size() > kMaxSimplices) {
        return false;
    }
    for (std::size_t i = 0; i < s.size(); ++i) {
        if (!add_closure(all, without(s, i))) {
            return false;
        }
    }
    return true;
}

auto fresh_label(const SimplicialComplex& k) -> std::size_t {
    const auto v = k.vertices();
    return v.empty() ? 0 : v.back() + 1;
}

auto shifted_facets(const SimplicialComplex& k, std::size_t offset) -> std::vector<Simplex> {
    auto out = k.facets();
    for (Simplex& s : out) {
        for (std::size_t& v : s) {
            v += offset;
        }
    }
    return out;
}

// Labels too close to the top of size_t would wrap when shifted.
auto labels_fit(const SimplicialComplex& a, const SimplicialComplex& b) -> bool {
    constexpr std::size_t kHalf = std::numeric_limits<std::size_t>::max() / 2;
    return fresh_label(a) < kHalf && fresh_label(b) < kHalf;
}

}  // namespace

auto SimplicialComplex::from_facets(std::vector<Simplex> facets) -> Result<SimplicialComplex> {
    std::set<Simplex> all;
    // Largest first, so that faces already present are not expanded again.
    std::ranges::stable_sort(facets, std::greater{}, [](const Simplex& s) { return s.size(); });
    for (Simplex& s : facets) {
        std::ranges::sort(s);
        if (s.empty() || std::ranges::adjacent_find(s) != s.end()) {
            return make_error<SimplicialComplex>(MathError::domain_error);
        }
        if (s.size() > kMaxSimplexSize || !add_closure(all, s)) {
            return make_error<SimplicialComplex>(MathError::not_implemented);
        }
    }
    SimplicialComplex out;
    for (const Simplex& s : all) {
        out.faces_.resize(std::max(out.faces_.size(), s.size()));
        out.faces_.at(s.size() - 1).push_back(s);  // the set is in lexicographic order
    }
    return out;
}
auto SimplicialComplex::dimension() const -> int { return static_cast<int>(faces_.size()) - 1; }
auto SimplicialComplex::faces(int k) const -> std::span<const Simplex> {
    if (k < 0 || k > dimension()) {
        return {};
    }
    return faces_[static_cast<std::size_t>(k)];
}
auto SimplicialComplex::index_of(const Simplex& s) const -> std::optional<std::size_t> {
    const auto level = faces(static_cast<int>(s.size()) - 1);
    const auto it = std::ranges::lower_bound(level, s);
    if (it == level.end() || *it != s) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(std::distance(level.begin(), it));
}
auto SimplicialComplex::facets() const -> std::vector<Simplex> {
    std::vector<Simplex> out;
    for (int k = 0; k <= dimension(); ++k) {
        std::vector<bool> covered(faces(k).size(), false);
        for (const Simplex& s : faces(k + 1)) {
            for (std::size_t i = 0; i < s.size(); ++i) {
                if (const auto face = index_of(without(s, i))) {
                    covered[*face] = true;
                }
            }
        }
        for (const auto [s, inner] : std::views::zip(faces(k), covered)) {
            if (!inner) {
                out.push_back(s);
            }
        }
    }
    return out;
}
auto SimplicialComplex::vertices() const -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (const Simplex& s : faces(0)) {
        out.push_back(s.front());
    }
    return out;
}
auto SimplicialComplex::size() const -> std::size_t {
    std::size_t total = 0;
    for (const auto& level : faces_) {
        total += level.size();
    }
    return total;
}

namespace {

// The boundaries of the faces kept, numbered within each dimension.
auto chains_of(const SimplicialComplex& k, const std::vector<std::vector<Simplex>>& kept)
    -> Result<ChainComplex> {
    std::vector<std::size_t> cells;
    for (const auto& level : kept) {
        if (level.size() > kMaxMatrixSize) {
            return make_error<ChainComplex>(MathError::not_implemented);
        }
        cells.push_back(level.size());
    }
    while (!cells.empty() && cells.back() == 0) {
        cells.pop_back();
    }
    std::vector<IntMatrix> boundaries;
    for (std::size_t d = 1; d < cells.size(); ++d) {
        const auto& below = kept.at(d - 1);
        const auto& level = kept.at(d);
        IntMatrix m = IntMatrix::zero(below.size(), level.size());
        for (std::size_t c = 0; c < level.size(); ++c) {
            for (std::size_t i = 0; i < level[c].size(); ++i) {
                const Simplex face = without(level[c], i);
                const auto it = std::ranges::lower_bound(below, face);
                if (it != below.end() && *it == face) {
                    const auto r = static_cast<std::size_t>(std::distance(below.begin(), it));
                    m.data.at(r).at(c) = number(i % 2 == 0 ? 1 : -1);
                }
            }
        }
        boundaries.push_back(std::move(m));
    }
    return ChainComplex::make(std::move(cells), std::move(boundaries));
}

}  // namespace

auto SimplicialComplex::chain_complex() const -> Result<ChainComplex> {
    return chains_of(*this, faces_);
}

auto relative_chain_complex(const SimplicialComplex& k, const SimplicialComplex& l)
    -> Result<ChainComplex> {
    for (int d = 0; d <= l.dimension(); ++d) {
        for (const Simplex& s : l.faces(d)) {
            if (!k.index_of(s)) {
                return make_error<ChainComplex>(MathError::domain_error);
            }
        }
    }
    std::vector<std::vector<Simplex>> kept;
    for (int d = 0; d <= k.dimension(); ++d) {
        kept.emplace_back();
        for (const Simplex& s : k.faces(d)) {
            if (!l.index_of(s)) {
                kept.back().push_back(s);
            }
        }
    }
    return chains_of(k, kept);
}

auto cup_product(const SimplicialComplex& k, const Chain& a, int p, const Chain& b, int q)
    -> Result<Chain> {
    if (p < 0 || q < 0 || p > k.dimension() || q > k.dimension() || a.size() != k.faces(p).size() ||
        b.size() != k.faces(q).size()) {
        return make_error<Chain>(MathError::domain_error);
    }
    Chain out;
    for (const Simplex& s : k.faces(p + q)) {
        const Simplex front(s.begin(), std::next(s.begin(), p + 1));
        const Simplex back(std::next(s.begin(), p), s.end());
        const auto i = k.index_of(front);
        const auto j = k.index_of(back);
        if (!i || !j) {
            return make_error<Chain>(MathError::domain_error);
        }
        out.push_back(a[*i] * b[*j]);
    }
    return out;
}

auto disjoint_union(const SimplicialComplex& a, const SimplicialComplex& b)
    -> Result<SimplicialComplex> {
    if (!labels_fit(a, b)) {
        return make_error<SimplicialComplex>(MathError::overflow);
    }
    auto facets = a.facets();
    std::ranges::move(shifted_facets(b, fresh_label(a)), std::back_inserter(facets));
    return SimplicialComplex::from_facets(std::move(facets));
}
auto join(const SimplicialComplex& a, const SimplicialComplex& b) -> Result<SimplicialComplex> {
    if (!labels_fit(a, b)) {
        return make_error<SimplicialComplex>(MathError::overflow);
    }
    const auto first = a.facets();
    const auto second = shifted_facets(b, fresh_label(a));
    if (first.empty() || second.empty()) {
        return SimplicialComplex::from_facets(first.empty() ? second : first);
    }
    if (first.size() > kMaxSimplices / second.size()) {
        return make_error<SimplicialComplex>(MathError::not_implemented);
    }
    std::vector<Simplex> facets;
    for (const Simplex& s : first) {
        for (const Simplex& t : second) {
            Simplex u = s;
            u.insert(u.end(), t.begin(), t.end());
            facets.push_back(std::move(u));
        }
    }
    return SimplicialComplex::from_facets(std::move(facets));
}
auto suspension(const SimplicialComplex& a) -> Result<SimplicialComplex> {
    return SimplicialComplex::from_facets({{0}, {1}}).and_then([&](const auto& poles) -> Result<SimplicialComplex> { return join(a, poles); });
}
auto wedge(const SimplicialComplex& a, std::size_t vertex_a, const SimplicialComplex& b,
           std::size_t vertex_b) -> Result<SimplicialComplex> {
    if (!a.index_of({vertex_a}) || !b.index_of({vertex_b})) {
        return make_error<SimplicialComplex>(MathError::domain_error);
    }
    if (!labels_fit(a, b)) {
        return make_error<SimplicialComplex>(MathError::overflow);
    }
    const std::size_t offset = fresh_label(a);
    auto facets = a.facets();
    for (Simplex s : b.facets()) {
        for (std::size_t& v : s) {
            v = v == vertex_b ? vertex_a : v + offset;
        }
        facets.push_back(std::move(s));
    }
    return SimplicialComplex::from_facets(std::move(facets));
}

namespace {

// Every monotone lattice path from (i, j) to the last vertices, as a list of product vertices.
auto staircases(const Simplex& s, const Simplex& t, std::size_t i, std::size_t j,
                std::size_t width, Simplex& path, std::vector<Simplex>& out) -> void {
    path.push_back(s.at(i) * width + t.at(j));
    const bool more_s = i + 1 < s.size();
    const bool more_t = j + 1 < t.size();
    if (more_s) {
        staircases(s, t, i + 1, j, width, path, out);
    }
    if (more_t) {
        staircases(s, t, i, j + 1, width, path, out);
    }
    if (!more_s && !more_t) {
        out.push_back(path);
    }
    path.pop_back();
}

// The facets with each label replaced by its position among the vertices.
auto positions(const SimplicialComplex& k) -> std::vector<Simplex> {
    auto out = k.facets();
    for (Simplex& s : out) {
        for (std::size_t& v : s) {
            v = k.index_of({v}).value_or(0);
        }
    }
    return out;
}

}  // namespace

auto product(const SimplicialComplex& a, const SimplicialComplex& b) -> Result<SimplicialComplex> {
    const auto first = positions(a);
    const auto second = positions(b);
    // A pair of facets of dimensions p and q gives (p + q)! / (p! q!) simplices.
    std::size_t count = 0;
    for (const Simplex& s : first) {
        for (const Simplex& t : second) {
            std::size_t paths = 1;
            for (std::size_t i = 1; i < t.size(); ++i) {
                paths = paths * (s.size() - 1 + i) / i;
                if (paths > kMaxSimplices) {
                    return make_error<SimplicialComplex>(MathError::not_implemented);
                }
            }
            count += paths;
            if (count > kMaxSimplices) {
                return make_error<SimplicialComplex>(MathError::not_implemented);
            }
        }
    }
    std::vector<Simplex> facets;
    Simplex path;
    for (const Simplex& s : first) {
        for (const Simplex& t : second) {
            staircases(s, t, 0, 0, b.vertices().size(), path, facets);
        }
    }
    return SimplicialComplex::from_facets(std::move(facets));
}

auto barycentric_subdivision(const SimplicialComplex& k) -> Result<Subdivision> {
    Subdivision out;
    std::vector<std::size_t> offset;
    for (int d = 0; d <= k.dimension(); ++d) {
        offset.push_back(out.carrier.size());
        std::ranges::copy(k.faces(d), std::back_inserter(out.carrier));
    }
    std::vector<Simplex> facets;
    for (Simplex s : k.facets()) {
        std::size_t orders = 1;
        for (std::size_t i = 2; i <= s.size() && orders <= kMaxSimplices; ++i) {
            orders *= i;
        }
        if (orders > kMaxSimplices || facets.size() + orders > kMaxSimplices) {
            return make_error<Subdivision>(MathError::not_implemented);
        }
        do {
            Simplex flag;
            Simplex prefix;
            for (const std::size_t v : s) {
                prefix.insert(std::ranges::upper_bound(prefix, v), v);
                const std::size_t d = prefix.size() - 1;
                flag.push_back(offset.at(d) + k.index_of(prefix).value_or(0));
            }
            facets.push_back(std::move(flag));
        } while (std::ranges::next_permutation(s).found);
    }
    return SimplicialComplex::from_facets(std::move(facets)).and_then([&](auto complex) -> Result<Subdivision> {
        out.complex = std::move(complex);
        return std::move(out);
    });
}

// --- Standard spaces ---------------------------------------------------------

namespace {
auto built(std::vector<Simplex> facets) -> SimplicialComplex {
    return SimplicialComplex::from_facets(std::move(facets)).value_or(SimplicialComplex{});
}
}  // namespace

auto sphere(std::size_t n) -> Result<SimplicialComplex> {
    if (n + 2 > kMaxSimplexSize) {
        return make_error<SimplicialComplex>(MathError::not_implemented);
    }
    Simplex all(n + 2);
    std::ranges::iota(all, std::size_t{0});
    std::vector<Simplex> facets;
    for (std::size_t i = 0; i < all.size(); ++i) {
        facets.push_back(without(all, i));
    }
    return SimplicialComplex::from_facets(std::move(facets));
}
auto circle(std::size_t vertices) -> Result<SimplicialComplex> {
    if (vertices < 3) {
        return make_error<SimplicialComplex>(MathError::domain_error);
    }
    if (vertices > kMaxSimplices / 2) {
        return make_error<SimplicialComplex>(MathError::not_implemented);
    }
    std::vector<Simplex> facets;
    for (std::size_t i = 0; i < vertices; ++i) {
        facets.push_back({i, (i + 1) % vertices});
    }
    return SimplicialComplex::from_facets(std::move(facets));
}
auto torus() -> SimplicialComplex {
    std::vector<Simplex> facets;
    for (std::size_t i = 0; i < 7; ++i) {
        facets.push_back({i, (i + 1) % 7, (i + 3) % 7});
        facets.push_back({i, (i + 2) % 7, (i + 3) % 7});
    }
    return built(std::move(facets));
}
auto klein_bottle() -> SimplicialComplex {
    constexpr std::size_t kSide = 4;
    // Row kSide is row 0 traversed the other way.
    const auto vertex = [](std::size_t i, std::size_t j) {
        const std::size_t column = i % kSide;
        return j == kSide ? (kSide - column) % kSide : kSide * j + column;
    };
    std::vector<Simplex> facets;
    for (std::size_t i = 0; i < kSide; ++i) {
        for (std::size_t j = 0; j < kSide; ++j) {
            facets.push_back({vertex(i, j), vertex(i + 1, j), vertex(i + 1, j + 1)});
            facets.push_back({vertex(i, j), vertex(i, j + 1), vertex(i + 1, j + 1)});
        }
    }
    return built(std::move(facets));
}
auto projective_plane() -> SimplicialComplex {
    return built({{0, 1, 4}, {0, 1, 5}, {0, 2, 3}, {0, 2, 5}, {0, 3, 4},
                  {1, 2, 3}, {1, 2, 4}, {1, 3, 5}, {2, 4, 5}, {3, 4, 5}});
}
auto complex_projective_plane() -> SimplicialComplex {
    // Vertex 3a + b is the point (a, b) of the affine plane over Z/3; the 36 facets are the
    // translates of four.
    const std::array<Simplex, 4> base{{{0, 1, 3, 4, 6}, {0, 1, 4, 5, 6},
                                       {0, 1, 3, 5, 7}, {0, 1, 2, 3, 4}}};
    std::vector<Simplex> facets;
    for (std::size_t da = 0; da < 3; ++da) {
        for (std::size_t db = 0; db < 3; ++db) {
            for (Simplex s : base) {
                for (std::size_t& v : s) {
                    v = 3 * ((v / 3 + da) % 3) + (v % 3 + db) % 3;
                }
                facets.push_back(std::move(s));
            }
        }
    }
    return built(std::move(facets));
}

auto examine_pseudomanifold(const SimplicialComplex& k) -> PseudomanifoldReport {
    PseudomanifoldReport out;
    const int d = k.dimension();
    const auto top = k.faces(d);
    out.pure = d >= 0 && std::ranges::all_of(k.facets(), [&](const Simplex& s) {
                   return s.size() == static_cast<std::size_t>(d) + 1;
               });
    if (!out.pure) {
        return out;
    }
    // Each ridge with the facets on it, and the sign of its place in each.
    std::map<Simplex, std::vector<std::pair<std::size_t, int>>> ridges;
    for (std::size_t f = 0; f < top.size(); ++f) {
        for (std::size_t i = 0; i < top[f].size(); ++i) {
            ridges[without(top[f], i)].emplace_back(f, i % 2 == 0 ? 1 : -1);
        }
    }
    bool closed = true;
    std::vector<std::vector<std::pair<std::size_t, int>>> next(top.size());
    for (const auto& [ridge, on] : ridges) {
        if (on.size() > 2) {
            return out;
        }
        closed = closed && on.size() == 2;
        if (on.size() == 2) {
            // sign[g] = relation * sign[f] makes the two induced orientations opposite.
            const int relation = -on[0].second * on[1].second;
            next[on[0].first].emplace_back(on[1].first, relation);
            next[on[1].first].emplace_back(on[0].first, relation);
        }
    }
    std::vector<int> sign(top.size(), 0);
    std::vector<std::size_t> pending{0};
    sign[0] = 1;
    std::size_t reached = 1;
    bool orientable = true;
    while (!pending.empty()) {
        const std::size_t f = pending.back();
        pending.pop_back();
        for (const auto& [g, relation] : next[f]) {
            if (sign[g] == 0) {
                sign[g] = relation * sign[f];
                pending.push_back(g);
                ++reached;
            } else {
                orientable = orientable && sign[g] == relation * sign[f];
            }
        }
    }
    out.pseudomanifold = reached == top.size();
    out.closed = out.pseudomanifold && closed;
    out.orientable = out.pseudomanifold && orientable;
    if (out.orientable) {
        out.orientation = std::move(sign);
    }
    return out;
}

// --- Cubical complexes -------------------------------------------------------

auto cubical_complex(const std::vector<Cube>& cubes) -> Result<ChainComplex> {
    if (cubes.empty()) {
        return ChainComplex{};
    }
    const std::size_t space = cubes.front().corner.size();
    std::vector<std::set<Cube>> levels;
    std::size_t total = 0;
    std::vector<Cube> pending = cubes;
    const auto degree = [](const Cube& c) {
        return static_cast<std::size_t>(std::ranges::count(c.extends, true));
    };
    // The faces of a cube in one direction: the far one first.
    const auto faces = [](const Cube& c, std::size_t axis) {
        Cube back = c;
        back.extends[axis] = false;
        Cube front = back;
        ++front.corner[axis];
        return std::pair{front, back};
    };
    for (const Cube& c : cubes) {
        const bool fits = c.corner.size() == space && c.extends.size() == space;
        if (!fits) {
            return make_error<ChainComplex>(MathError::domain_error);
        }
        if (std::ranges::contains(c.corner, std::numeric_limits<std::int64_t>::max())) {
            return make_error<ChainComplex>(MathError::overflow);
        }
        if (degree(c) > kMaxSimplexSize) {
            return make_error<ChainComplex>(MathError::not_implemented);
        }
    }
    while (!pending.empty()) {
        const Cube c = std::move(pending.back());
        pending.pop_back();
        const std::size_t d = degree(c);
        levels.resize(std::max(levels.size(), d + 1));
        if (!levels[d].insert(c).second) {
            continue;
        }
        if (++total > kMaxSimplices) {
            return make_error<ChainComplex>(MathError::not_implemented);
        }
        for (std::size_t axis = 0; axis < space; ++axis) {
            if (c.extends[axis]) {
                auto [front, back] = faces(c, axis);
                pending.push_back(std::move(front));
                pending.push_back(std::move(back));
            }
        }
    }
    std::vector<std::size_t> cells;
    std::vector<std::vector<Cube>> ordered;
    for (const auto& level : levels) {
        if (level.size() > kMaxMatrixSize) {
            return make_error<ChainComplex>(MathError::not_implemented);
        }
        ordered.emplace_back(level.begin(), level.end());
        cells.push_back(level.size());
    }
    std::vector<IntMatrix> boundaries;
    for (std::size_t d = 1; d < ordered.size(); ++d) {
        const auto& below = ordered.at(d - 1);
        const auto& level = ordered.at(d);
        IntMatrix m = IntMatrix::zero(below.size(), level.size());
        for (std::size_t column = 0; column < level.size(); ++column) {
            int sign = 1;
            for (std::size_t axis = 0; axis < space; ++axis) {
                if (!level[column].extends[axis]) {
                    continue;
                }
                const auto [front, back] = faces(level[column], axis);
                for (const auto& [face, value] : {std::pair{front, sign}, std::pair{back, -sign}}) {
                    const auto it = std::ranges::lower_bound(below, face);
                    const auto row = static_cast<std::size_t>(std::distance(below.begin(), it));
                    m.data.at(row).at(column) = number(value);
                }
                sign = -sign;
            }
        }
        boundaries.push_back(std::move(m));
    }
    return ChainComplex::make(std::move(cells), std::move(boundaries));
}

}  // namespace nimblecas::topology
