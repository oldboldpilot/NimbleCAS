// Fuzz tests for nimblecas.eigensolve (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws build matrices whose spectrum is known by construction (Q D Q^*, with repeated and
// clustered eigenvalues) and recompute residuals here, without the module's helpers.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.eigensolve;

using namespace nimblecas;

namespace {

// A case is a seed, a size and a kind; everything else follows from them.
struct Case {
    std::uint64_t seed;
    std::size_t n;
    int kind;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("Case{{{}, {}, {}}}", seed, n, kind);
    }
};

auto cases(std::size_t low, std::size_t high) -> fuzz::Domain<Case> {
    return {.draw =
                [=](fuzz::Source& s) {
                    return Case{s.bits(), low + s.below(high - low + 1), static_cast<int>(s.below(8))};
                },
            .simpler =
                [=](const Case& c) {
                    std::vector<Case> out;
                    if (c.n > low) {
                        out.push_back({c.seed, c.n - 1, c.kind});
                    }
                    if (c.kind != 0) {
                        out.push_back({c.seed, c.n, 0});
                    }
                    return out;
                }};
}

auto uniform(std::mt19937_64& r) -> double { return static_cast<double>(r() >> 11) * 0x1p-52 - 1.0; }

// Real symmetric kinds 0..3, complex Hermitian 4..7.
auto unitary(std::size_t n, std::mt19937_64& r, bool complex) -> DenseMatrix {
    DenseMatrix q(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (ComplexDouble& z : q.row(i)) {
            z = {uniform(r), complex ? uniform(r) : 0.0};
        }
        for (int pass = 0; pass < 2; ++pass) {
            for (std::size_t k = 0; k < i; ++k) {
                ComplexDouble dot{};
                for (std::size_t j = 0; j < n; ++j) {
                    dot += std::conj(q(k, j)) * q(i, j);
                }
                for (std::size_t j = 0; j < n; ++j) {
                    q(i, j) -= dot * q(k, j);
                }
            }
            double length = 0.0;
            for (const ComplexDouble z : q.row(i)) {
                length += std::norm(z);
            }
            for (ComplexDouble& z : q.row(i)) {
                z /= std::sqrt(length);
            }
        }
    }
    return q;
}

// Known eigenvalues, ascending: spread, repeated or clustered, by the kind.
auto spectrum(const Case& c, std::mt19937_64& r) -> std::vector<double> {
    std::vector<double> d(c.n);
    for (std::size_t i = 0; i < c.n; ++i) {
        switch (c.kind % 4) {
            case 0: d[i] = 10.0 * uniform(r); break;
            case 1: d[i] = static_cast<double>(r() % 4); break;                    // repeated
            case 2: d[i] = static_cast<double>(r() % 3) + 1e-9 * uniform(r); break;  // clustered
            default: d[i] = i < c.n / 2 ? 1.0 : 2.0 + static_cast<double>(i); break;
        }
    }
    std::ranges::sort(d);
    return d;
}

// sum_k d_k q_k q_k^*, with q_k the rows of a random unitary matrix.
auto assemble(const DenseMatrix& u, const DenseMatrix& v, const std::vector<double>& d) -> DenseMatrix {
    DenseMatrix a(u.rows(), v.rows());
    for (std::size_t k = 0; k < d.size(); ++k) {
        for (std::size_t i = 0; i < u.rows(); ++i) {
            for (std::size_t j = 0; j < v.rows(); ++j) {
                a(i, j) += d[k] * u(k, i) * std::conj(v(k, j));
            }
        }
    }
    return a;
}

struct Known {
    DenseMatrix a;
    std::vector<double> values;
};
auto known(const Case& c) -> Known {
    std::mt19937_64 r(c.seed);
    const auto u = unitary(c.n, r, c.kind >= 4);
    auto d = spectrum(c, r);
    auto a = assemble(u, u, d);
    for (std::size_t i = 0; i < c.n; ++i) {
        a(i, i) = a(i, i).real();
        for (std::size_t j = 0; j < i; ++j) {
            a(j, i) = std::conj(a(i, j));
        }
    }
    return {std::move(a), std::move(d)};
}

// Any matrix: dense, triangular with a repeated diagonal, a Jordan block, integers, zero.
auto general(const Case& c) -> DenseMatrix {
    std::mt19937_64 r(c.seed);
    DenseMatrix a(c.n, c.n);
    for (std::size_t i = 0; i < c.n; ++i) {
        for (std::size_t j = 0; j < c.n; ++j) {
            switch (c.kind) {
                case 0: a(i, j) = uniform(r); break;
                case 1: a(i, j) = {uniform(r), uniform(r)}; break;
                case 2: a(i, j) = static_cast<double>(r() % 3) - 1.0; break;
                case 3: a(i, j) = j > i ? ComplexDouble{uniform(r)} : (i == j ? ComplexDouble{1.0} : ComplexDouble{}); break;
                case 4: a(i, j) = i == j ? 2.0 : (j == i + 1 ? 1.0 : 0.0); break;
                case 5: a(i, j) = 0.0; break;
                case 6: a(i, j) = i == (j + 1) % c.n ? 1.0 : 0.0; break;  // a cyclic permutation
                default: a(i, j) = uniform(r) * std::pow(10.0, static_cast<double>(r() % 13) - 6.0); break;
            }
        }
    }
    return a;
}

auto size_of(const DenseMatrix& a) -> double {
    double sum = 0.0;
    for (const ComplexDouble z : a.entries()) {
        sum += std::norm(z);
    }
    return std::sqrt(sum);
}
auto length(std::span<const ComplexDouble> x) -> double {
    double sum = 0.0;
    for (const ComplexDouble z : x) {
        sum += std::norm(z);
    }
    return std::sqrt(sum);
}
// |A x - value B x|, computed here.
auto residual(const DenseMatrix& a, const DenseMatrix& b, ComplexDouble value, std::span<const ComplexDouble> x)
    -> double {
    double sum = 0.0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        ComplexDouble r{};
        for (std::size_t j = 0; j < a.cols(); ++j) {
            r += (a(i, j) - value * b(i, j)) * x[j];
        }
        sum += std::norm(r);
    }
    return std::sqrt(sum);
}

auto check_pairs(const DenseMatrix& a, const EigenSpectrum& s, double tolerance) -> fuzz::Verdict {
    const auto identity = DenseMatrix::identity(a.rows());
    for (const auto& pair : s.pairs) {
        const double r = residual(a, identity, pair.value, pair.vector);
        if (!(r <= tolerance * (1.0 + size_of(a))) || !(std::abs(length(pair.vector) - 1.0) < 1e-6)) {
            return std::format("residual {} of eigenvalue {}+{}i", r, pair.value.real(), pair.value.imag());
        }
    }
    return fuzz::pass();
}

// The first k of the wanted end of a known spectrum, in order, with the multiplicities.
auto matches(const Result<EigenSpectrum>& found, const Known& k, std::size_t count, bool from_top,
             double tolerance) -> fuzz::Verdict {
    if (!found) {
        return std::format("refused: {}", to_string_view(found.error()));
    }
    if (found->pairs.size() != count) {
        return std::format("{} pairs instead of {}", found->pairs.size(), count);
    }
    for (std::size_t i = 0; i < count; ++i) {
        const double expected = from_top ? k.values.at(k.values.size() - 1 - i) : k.values[i];
        const auto& pair = found->pairs[i];
        if (!(std::abs(pair.value - expected) <= tolerance)) {
            return std::format("eigenvalue {} is {}, expected {}", i, pair.value.real(), expected);
        }
        if (pair.enclosure && !std::ranges::any_of(k.values, [&](double v) {
                return v >= pair.enclosure->lower - 1e-12 && v <= pair.enclosure->upper + 1e-12;
            })) {
            return "an enclosure without an eigenvalue";
        }
    }
    // Distinct vectors: a repeated eigenvalue needs independent ones.
    for (std::size_t i = 0; i < count; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            ComplexDouble dot{};
            for (const auto [x, y] : std::views::zip(found->pairs[i].vector, found->pairs[j].vector)) {
                dot += std::conj(x) * y;
            }
            if (std::abs(dot) > 1e-5) {
                return std::format("vectors {} and {} are not orthogonal: {}", i, j, std::abs(dot));
            }
        }
    }
    return check_pairs(k.a, *found, 1e-7);
}

auto wanted(const Case& c) -> std::size_t { return 1 + c.seed % std::min<std::size_t>(c.n, 5); }

template <class Method>
auto on_known(const Method& method, bool from_top) {
    return [method, from_top](const Case& c) -> fuzz::Verdict {
        const auto k = known(c);
        const auto p = dense_problem(k.a);
        if (!p) {
            return "no problem";
        }
        const std::size_t count = wanted(c);
        const EigenTarget target{from_top ? Which::largest_real : Which::smallest_real};
        return matches(method(*p, count, target), k, count, from_top, 1e-7);
    };
}

struct Tridiagonal {
    std::vector<double> d;
    std::vector<double> e;
};
auto tridiagonal(const Case& c) -> Tridiagonal {
    std::mt19937_64 r(c.seed);
    Tridiagonal t{std::vector<double>(c.n), std::vector<double>(c.n - 1)};
    for (double& v : t.d) {
        v = c.kind == 0 ? 10.0 * uniform(r) : c.kind == 1 ? 1.0 : static_cast<double>(r() % 3);
    }
    for (double& v : t.e) {
        switch (c.kind) {
            case 2: v = r() % 3 == 0 ? 0.0 : 1.0; break;     // decoupled blocks
            case 3: v = 1e-12 * uniform(r); break;           // clusters
            case 4: v = 1.0; break;
            case 5: v = 1e-200; break;
            default: v = 3.0 * uniform(r); break;
        }
    }
    return t;
}
auto dense_of(const Tridiagonal& t) -> DenseMatrix {
    DenseMatrix a(t.d.size(), t.d.size());
    for (std::size_t i = 0; i < t.d.size(); ++i) {
        a(i, i) = t.d[i];
    }
    for (std::size_t i = 0; i < t.e.size(); ++i) {
        a(i + 1, i) = t.e[i];
        a(i, i + 1) = t.e[i];
    }
    return a;
}

// --- Laws --------------------------------------------------------------------

auto tridiagonal_methods_agree(const Case& c) -> fuzz::Verdict {
    const auto t = tridiagonal(c);
    const auto a = dense_of(t);
    const auto conquered = divide_and_conquer(t.d, t.e);
    const auto bisected = tridiagonal_eigenpairs(t.d, t.e, 0, c.n);
    const auto rotated = jacobi_eigen(a);
    if (!conquered || !bisected || !rotated) {
        return "a method refused";
    }
    for (std::size_t i = 0; i < c.n; ++i) {
        const ComplexDouble v = rotated->pairs[i].value;
        if (std::abs(conquered->pairs[i].value - v) > 1e-10 || std::abs(bisected->pairs[i].value - v) > 1e-10) {
            return std::format("eigenvalue {}: {} {} {}", i, v.real(), conquered->pairs[i].value.real(),
                               bisected->pairs[i].value.real());
        }
        // Sturm counts agree with the list.
        const auto below = sturm_count(t.d, t.e, v.real() + 1e-6);
        const auto expected = std::ranges::count_if(
            rotated->pairs, [&](const EigenPair& p) { return p.value.real() < v.real() + 1e-6; });
        if (!below || *below != static_cast<std::size_t>(expected)) {
            return "the Sturm count differs";
        }
    }
    for (const EigenSpectrum& s : {*conquered, *bisected}) {
        for (std::size_t i = 0; i < c.n; ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                ComplexDouble dot{};
                for (const auto [x, y] : std::views::zip(s.pairs[i].vector, s.pairs[j].vector)) {
                    dot += std::conj(x) * y;
                }
                if (std::abs(dot) > 1e-8) {
                    return std::format("vectors {} and {} overlap {}", i, j, std::abs(dot));
                }
            }
        }
        if (auto v = check_pairs(a, s, 1e-10)) {
            return v;
        }
    }
    return fuzz::pass();
}

auto jacobi_recovers(const Case& c) -> fuzz::Verdict {
    const auto k = known(c);
    return matches(jacobi_eigen(k.a), k, c.n, false, 1e-10);
}

// Trace, residuals, and Q T Q^* = A with Q unitary.
auto schur_is_a_decomposition(const Case& c) -> fuzz::Verdict {
    const auto a = general(c);
    const auto s = schur_decomposition(a);
    const auto e = general_eigen(a);
    if (!s || !e) {
        return "refused";
    }
    const double scale = 1e-11 * (1.0 + size_of(a)) * static_cast<double>(c.n);
    for (std::size_t i = 0; i < c.n; ++i) {
        for (std::size_t j = 0; j < c.n; ++j) {
            ComplexDouble back{};
            ComplexDouble overlap{};
            for (std::size_t k = 0; k < c.n; ++k) {
                ComplexDouble qt{};
                for (std::size_t l = 0; l <= k; ++l) {
                    qt += s->q(i, l) * s->t(l, k);
                }
                back += qt * std::conj(s->q(j, k));
                overlap += std::conj(s->q(k, i)) * s->q(k, j);
            }
            if (std::abs(back - a(i, j)) > scale || std::abs(overlap - (i == j ? 1.0 : 0.0)) > 1e-11) {
                return "Q T Q^* differs from A";
            }
        }
    }
    ComplexDouble trace{};
    ComplexDouble sum{};
    for (std::size_t i = 0; i < c.n; ++i) {
        trace += a(i, i);
        sum += e->pairs[i].value;
    }
    if (std::abs(trace - sum) > scale) {
        return "the eigenvalues do not add to the trace";
    }
    return check_pairs(a, *e, 1e-9);
}

// The determinant of A is the product of its eigenvalues: checked through A x = b.
// A change of relative size 1e-9 in every entry moves the solution by no more than the
// amplification says (eight random vectors may miss the worst direction by a factor), for matrices from
// well conditioned to singular up to `distance`.
auto amplification_bounds_the_change(const Case& c, double distance) -> fuzz::Verdict {
    auto a = general(c);
    const ComplexVector b(c.n, 1.0);
    // The last row becomes the sum of the others, but for a part `distance`.
    for (std::size_t j = 0; j < c.n; ++j) {
        ComplexDouble sum = distance * a(c.n - 1, j);
        for (std::size_t i = 0; i + 1 < c.n; ++i) {
            sum += a(i, j);
        }
        a(c.n - 1, j) = sum;
    }
    const auto s = solve_conditioned(a, b);
    if (!s) {
        return fuzz::skip();
    }
    std::mt19937_64 random(c.n);
    for (std::size_t i = 0; i < c.n; ++i) {
        for (ComplexDouble& z : a.row(i)) {
            z *= random() % 2 == 0 ? 1.0 + 1e-9 : 1.0 - 1e-9;
        }
    }
    const auto moved = solve_linear(a, b);
    if (!moved) {
        return fuzz::skip();
    }
    double change = 0.0;
    double size = 0.0;
    for (const auto [before, after] : std::views::zip(s->x, *moved)) {
        change = std::max(change, std::abs(after - before));
        size = std::max(size, std::abs(before));
    }
    if (s->amplification > 1e8) {
        return fuzz::pass();  // the change is not small: nothing is promised
    }
    return change <= 1e-9 * 200.0 * s->amplification * size
               ? fuzz::pass()
               : fuzz::Verdict{std::format("changed by {} of {}, amplification {}", change, size, s->amplification)};
}

auto solves_and_determinant(const Case& c) -> fuzz::Verdict {
    const auto a = general(c);
    ComplexVector b(c.n, 1.0);
    const auto x = solve_linear(a, b);
    const auto e = general_eigen(a);
    if (!x || !e) {
        return fuzz::skip();
    }
    const double r = [&] {
        double sum = 0.0;
        for (std::size_t i = 0; i < c.n; ++i) {
            ComplexDouble y = -b[i];
            for (std::size_t j = 0; j < c.n; ++j) {
                y += a(i, j) * (*x)[j];
            }
            sum += std::norm(y);
        }
        return std::sqrt(sum);
    }();
    if (!(r <= 1e-9 * (1.0 + size_of(a) * length(*x)))) {
        return std::format("A x - b = {}", r);
    }
    // Several right sides at once: b, a column of A and a unit vector.
    DenseMatrix sides(c.n, 3);
    for (std::size_t i = 0; i < c.n; ++i) {
        sides(i, 0) = b[i];
        sides(i, 1) = a(i, 0);
        sides(i, 2) = i + 1 == c.n ? 1.0 : 0.0;
    }
    return solve_linear(a, sides)
        .transform([&](const DenseMatrix& all) {
            const double missed = a.times(all).minus(sides).frobenius();
            return missed <= 1e-9 * (1.0 + size_of(a) * all.frobenius()) ? fuzz::pass() : fuzz::Verdict{std::format("A X - B = {}", missed)};
        })
        .value_or("only one right side is solved");
}

auto svd_reconstructs(const Case& c) -> fuzz::Verdict {
    const auto a = general(c);
    const auto f = jacobi_svd(a);
    if (!f) {
        return "refused";
    }
    for (std::size_t i = 0; i < c.n; ++i) {
        for (std::size_t j = 0; j < c.n; ++j) {
            ComplexDouble back{};
            for (std::size_t k = 0; k < c.n; ++k) {
                back += f->u(i, k) * f->values[k] * std::conj(f->v(j, k));
            }
            if (std::abs(back - a(i, j)) > 1e-12 * (1.0 + size_of(a)) * static_cast<double>(c.n)) {
                return "U S V^* differs from A";
            }
        }
    }
    return std::ranges::is_sorted(f->values, std::greater{}) ? fuzz::pass() : fuzz::Verdict{"unsorted"};
}

// The real kernel rebuilds its matrix, tall or wide, at scales where a sum of squares overflows or
// vanishes, and has the singular values the complex one finds at scale 1.
auto real_svd_reconstructs(const std::vector<std::int64_t>& entries, std::int64_t rows_, std::int64_t decade)
    -> fuzz::Verdict {
    const auto rows = static_cast<std::size_t>(rows_);
    const std::size_t cols = entries.size() / rows;
    if (cols == 0) {
        return fuzz::skip();
    }
    const double unit = std::pow(10.0, static_cast<double>(decade));
    std::vector<double> a;
    DenseMatrix plain(rows, cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            const auto x = static_cast<double>(entries.at(i * cols + j));
            a.push_back(x * unit);
            plain(i, j) = x;
        }
    }
    const auto f = real_jacobi_svd(rows, cols, a);
    const auto want = jacobi_svd(plain);
    const std::size_t r = std::min(rows, cols);
    if (!f || !want || f->values.size() != r || f->u.size() != rows * r || f->v.size() != cols * r) {
        return "refused, or of another shape";
    }
    for (std::size_t k = 0; k < r; ++k) {
        if (std::abs(f->values[k] / unit - want->values[k]) > 1e-11 * (1.0 + want->values.front())) {
            return "another singular value";
        }
    }
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            double back = 0.0;
            for (std::size_t k = 0; k < r; ++k) {
                back += f->u.at(i * r + k) * (f->values[k] / unit) * f->v.at(j * r + k);
            }
            if (std::abs(back - static_cast<double>(entries.at(i * cols + j))) > 1e-10) {
                return "U S V^T differs from A";
            }
        }
    }
    return fuzz::pass();
}

// Direct sums of 2 x 2 integer blocks, each with its own power of 10, in a shuffled order. The other
// SVD law measures the error against the norm of the matrix, which hides all small singular values.
auto svd_is_accurate_at_every_scale(std::uint64_t seed, std::int64_t blocks) -> fuzz::Verdict {
    std::mt19937_64 r(seed);
    const auto below = [&r](std::uint64_t n) { return static_cast<std::size_t>(r() % n); };
    const std::size_t n = 2 * static_cast<std::size_t>(blocks);
    const auto shuffled = [&] {
        std::vector<std::size_t> order(n);
        std::iota(order.begin(), order.end(), std::size_t{0});
        for (std::size_t i = n; i > 1; --i) {
            std::swap(order.at(i - 1), order.at(below(i)));
        }
        return order;
    };
    const auto rows = shuffled();
    const auto cols = shuffled();
    DenseMatrix a(n, n);
    std::vector<double> expected;
    for (std::size_t k = 0; k < n; k += 2) {
        const auto entry = [&] { return static_cast<double>(below(7)) - 3.0; };
        const double p = entry();
        const double q = entry();
        const double s = entry();
        const double u = entry();
        const double det = std::abs(p * u - q * s);
        if (det == 0.0) {
            return fuzz::skip();
        }
        const double scale = std::pow(10.0, -static_cast<double>(below(220)));
        a(rows.at(k), cols.at(k)) = p * scale;
        a(rows.at(k), cols.at(k + 1)) = q * scale;
        a(rows.at(k + 1), cols.at(k)) = s * scale;
        a(rows.at(k + 1), cols.at(k + 1)) = u * scale;
        const double large = 0.5 * (std::hypot(p + u, q - s) + std::hypot(p - u, q + s));
        expected.push_back(large * scale);
        expected.push_back(det / large * scale);
    }
    std::ranges::sort(expected, std::greater{});
    const auto f = jacobi_svd(a);
    if (!f) {
        return "refused";
    }
    for (const auto [got, want] : std::views::zip(f->values, expected)) {
        if (std::abs(got / want - 1.0) > 1e-13) {
            return std::format("{} instead of {}", got, want);
        }
    }
    return fuzz::pass();
}

// Blocks [a] and [a, b; b, a] with integers have integer eigenvalues, which are not below themselves.
auto sturm_is_strict(std::uint64_t seed, std::int64_t blocks, std::int64_t x) -> fuzz::Verdict {
    std::mt19937_64 r(seed);
    const auto entry = [&r] { return static_cast<double>(r() % 9) - 4.0; };
    std::vector<double> d;
    std::vector<double> e;
    std::vector<double> values;
    for (std::int64_t k = 0; k < blocks; ++k) {
        if (!d.empty()) {
            e.push_back(0.0);
        }
        const double a = entry();
        const double b = r() % 2 == 0 ? entry() : 0.0;
        if (b == 0.0) {
            d.push_back(a);
            values.push_back(a);
            continue;
        }
        d.insert(d.end(), {a, a});
        e.push_back(b);
        values.insert(values.end(), {a - b, a + b});
    }
    const auto at = static_cast<double>(x);
    const auto expected = static_cast<std::size_t>(std::ranges::count_if(values, [at](double v) { return v < at; }));
    const auto count = sturm_count(d, e, at);
    return count == expected ? fuzz::pass() : fuzz::Verdict{std::format("{} below {}, not {}", *count, x, expected)};
}

// diag(z^p - a^p, z^q - b^q) on the unit circle. The linear problems of the other law turn too slowly
// for any sampling to miss a turn.
auto winding_of_powers(std::int64_t p, std::int64_t q, double a, double b) -> fuzz::Verdict {
    if (std::abs(a - 1.0) < 0.05 || std::abs(b - 1.0) < 0.05) {
        return fuzz::skip();  // roots on the circle
    }
    const MatrixFunction t = [=](ComplexDouble z) {
        DenseMatrix m(2, 2);
        m(0, 0) = std::pow(z, static_cast<double>(p)) - std::pow(a, static_cast<double>(p));
        m(1, 1) = std::pow(z, static_cast<double>(q)) - std::pow(b, static_cast<double>(q));
        return m;
    };
    const auto expected = static_cast<std::size_t>((a < 1.0 ? p : 0) + (b < 1.0 ? q : 0));
    const auto count = winding_count(t, 0.0, 1.0);
    if (!count) {
        return p + q > 1000 ? fuzz::pass() : fuzz::Verdict{"refused"};
    }
    return *count == expected ? fuzz::pass() : fuzz::Verdict{std::format("{} roots, not {}", *count, expected)};
}

auto golub_kahan_recovers(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const std::size_t rows = c.n;
    const std::size_t cols = 1 + r() % 9;
    const auto u = unitary(rows, r, c.kind >= 4);
    const auto v = unitary(cols, r, c.kind >= 4);
    auto d = spectrum({c.seed, std::min(rows, cols), c.kind}, r);
    for (double& s : d) {
        s = std::abs(s);
    }
    std::ranges::sort(d, std::greater{});
    DenseMatrix a(rows, cols);
    for (std::size_t k = 0; k < d.size(); ++k) {
        for (std::size_t i = 0; i < rows; ++i) {
            for (std::size_t j = 0; j < cols; ++j) {
                a(i, j) += d[k] * u(k, i) * std::conj(v(k, j));
            }
        }
    }
    DenseMatrix star(cols, rows);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            star(j, i) = std::conj(a(i, j));
        }
    }
    const std::size_t k = 1 + r() % d.size();
    const auto found = golub_kahan_svd(as_operator(a), as_operator(star), rows, cols, k);
    if (!found) {
        return std::format("refused: {}", to_string_view(found.error()));
    }
    for (std::size_t i = 0; i < k; ++i) {
        const auto& t = (*found)[i];
        if (std::abs(t.value - d[i]) > 1e-7) {
            return std::format("singular value {} is {}, expected {}", i, t.value, d[i]);
        }
        if (t.u.size() != rows || t.v.size() != cols || std::abs(length(t.u) - 1.0) > 1e-6) {
            return "the vectors have the wrong shape";
        }
    }
    return fuzz::pass();
}

// The count below a shift equals the number of known eigenvalues below it, and slicing finds them.
auto inertia_counts(const Case& c) -> fuzz::Verdict {
    const auto k = known(c);
    std::mt19937_64 r(c.seed + 1);
    const double sigma = 8.0 * uniform(r);
    const auto count = inertia_below(k.a, sigma);
    const auto expected = std::ranges::count_if(k.values, [&](double v) { return v < sigma; });
    const bool close = std::ranges::any_of(k.values, [&](double v) { return std::abs(v - sigma) < 1e-6; });
    if (!count) {
        return close ? fuzz::pass() : fuzz::Verdict{"refused a regular shift"};
    }
    if (!close && *count != static_cast<std::size_t>(expected)) {
        return std::format("{} below {}, expected {}", *count, sigma, expected);
    }
    return fuzz::pass();
}
auto slicing_is_complete(const Case& c) -> fuzz::Verdict {
    const auto k = known(c);
    const auto p = dense_problem(k.a);
    const double low = -10.7319;
    const double high = 40.7;
    const auto s = spectrum_slice(*p, [&](double x) { return inertia_below(k.a, x); }, low, high);
    if (!s) {
        return std::format("refused: {}", to_string_view(s.error()));
    }
    if (!s->complete) {
        return "not marked complete";
    }
    return matches(s, k, c.n, false, 1e-7);
}

// Removing the last row and column interlaces the spectrum (Cauchy).
auto eigenvalues_interlace(const Case& c) -> fuzz::Verdict {
    const auto k = known(c);
    DenseMatrix smaller(c.n - 1, c.n - 1);
    for (std::size_t i = 0; i + 1 < c.n; ++i) {
        std::ranges::copy(k.a.row(i).first(c.n - 1), smaller.row(i).begin());
    }
    const auto s = jacobi_eigen(smaller);
    if (!s) {
        return "refused";
    }
    for (std::size_t i = 0; i + 1 < c.n; ++i) {
        const double v = s->pairs[i].value.real();
        if (v < k.values[i] - 1e-9 || v > k.values.at(i + 1) + 1e-9) {
            return "no interlacing";
        }
    }
    return fuzz::pass();
}

// lambda(s A + t I) = s lambda(A) + t.
auto shift_and_scale(const Case& c) -> fuzz::Verdict {
    auto k = known(c);
    std::mt19937_64 r(c.seed + 2);
    const double s = 0.5 + std::abs(3.0 * uniform(r));
    const double t = 5.0 * uniform(r);
    for (std::size_t i = 0; i < c.n; ++i) {
        for (ComplexDouble& z : k.a.row(i)) {
            z *= s;
        }
        k.a(i, i) += t;
    }
    for (double& v : k.values) {
        v = s * v + t;
    }
    const std::size_t count = wanted(c);
    return matches(krylov_schur(*dense_problem(k.a), count, {Which::largest_real}), k, count, true, 1e-7);
}

// A generalized pencil built as (L Q D Q^* L^*, L L^*) has the spectrum D.
auto generalized_pencil(const Case& c) -> fuzz::Verdict {
    const auto k = known(c);
    std::mt19937_64 r(c.seed + 3);
    DenseMatrix l(c.n, c.n);
    for (std::size_t i = 0; i < c.n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            l(i, j) = 0.3 * uniform(r);
        }
        l(i, i) = 1.0 + 0.3 * std::abs(uniform(r));
    }
    DenseMatrix a(c.n, c.n);
    DenseMatrix b(c.n, c.n);
    for (std::size_t i = 0; i < c.n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            for (std::size_t p = 0; p < c.n; ++p) {
                b(i, j) += l(i, p) * std::conj(l(j, p));
                for (std::size_t q = 0; q < c.n; ++q) {
                    a(i, j) += l(i, p) * k.a(p, q) * std::conj(l(j, q));
                }
            }
            a(j, i) = std::conj(a(i, j));
            b(j, i) = std::conj(b(i, j));
        }
        a(i, i) = a(i, i).real();
    }
    const auto problem = dense_problem(a, b);
    const std::size_t count = wanted(c);
    const auto methods = std::array{krylov_schur(*problem, count, {Which::smallest_real}),
                                    lanczos(*problem, count, {Which::nearest, -20.0}),
                                    jacobi_davidson(*problem, count, {Which::smallest_real}),
                                    lobpcg(*problem, count, {Which::smallest_real}, {.max_iterations = 3000})};
    for (std::size_t m = 0; m < methods.size(); ++m) {
        const auto& found = methods.at(m);
        if (!found) {
            return std::format("method {} refused: {}", m, to_string_view(found.error()));
        }
        for (std::size_t i = 0; i < count; ++i) {
            const auto& pair = found->pairs[i];
            if (std::abs(pair.value - k.values[i]) > 1e-6) {
                return std::format("method {}: eigenvalue {} is {}, expected {}", m, i, pair.value.real(),
                                   k.values[i]);
            }
            if (residual(a, b, pair.value, pair.vector) > 1e-6 * (size_of(a) + 10.0 * size_of(b))) {
                return "a large residual";
            }
            if (!pair.enclosure || !std::ranges::any_of(k.values, [&](double v) {
                    return v >= pair.enclosure->lower - 1e-10 && v <= pair.enclosure->upper + 1e-10;
                })) {
                return "the enclosure fails";
            }
        }
    }
    return fuzz::pass();
}

// Non-symmetric: S diag(d) S^-1 has the eigenvalues d; the Krylov methods find the largest.
auto non_symmetric(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    DenseMatrix a(c.n, c.n);
    std::vector<double> d(c.n);
    for (std::size_t i = 0; i < c.n; ++i) {
        d[i] = static_cast<double>(i + 1) * (c.kind % 2 == 0 ? 1.0 : -1.0);
        a(i, i) = d[i];
        for (std::size_t j = i + 1; j < c.n; ++j) {
            a(i, j) = 0.3 * uniform(r);  // triangular: the diagonal is the spectrum
        }
    }
    const auto u = unitary(c.n, r, c.kind >= 4);
    DenseMatrix m(c.n, c.n);
    for (std::size_t i = 0; i < c.n; ++i) {
        for (std::size_t j = 0; j < c.n; ++j) {
            for (std::size_t p = 0; p < c.n; ++p) {
                for (std::size_t q = 0; q < c.n; ++q) {
                    m(i, j) += std::conj(u(p, i)) * a(p, q) * u(q, j);
                }
            }
        }
    }
    const std::size_t count = std::min<std::size_t>(3, c.n);
    const auto problem = dense_problem(m);
    const auto methods = std::array{krylov_schur(*problem, count), jacobi_davidson(*problem, count),
                                    subspace_iteration(*problem, count, {Which::nearest, d.back() * 1.01})};
    for (std::size_t which = 0; which < methods.size(); ++which) {
        const auto& found = methods.at(which);
        if (!found) {
            return std::format("method {} refused: {}", which, to_string_view(found.error()));
        }
        for (std::size_t i = 0; i < count; ++i) {
            if (std::abs(found->pairs[i].value - d.at(c.n - 1 - i)) > 1e-6) {
                return std::format("method {}: eigenvalue {} is {}", which, i, found->pairs[i].value.real());
            }
        }
        if (auto v = check_pairs(m, *found, 1e-7)) {
            return v;
        }
    }
    return fuzz::pass();
}

auto one_vector_methods(const Case& c) -> fuzz::Verdict {
    const auto k = known(c);
    const auto p = dense_problem(k.a);
    std::mt19937_64 r(c.seed + 4);
    const double shift = 8.0 * uniform(r);
    const ComplexVector start(c.n, 1.0);
    const std::array found{power_iteration(*p, {.max_iterations = 300}), inverse_iteration(*p, shift),
                           rayleigh_quotient_iteration(*p, start)};
    double nearest = std::numeric_limits<double>::infinity();
    double modulus = 0.0;
    for (const double v : k.values) {
        nearest = std::min(nearest, std::abs(v - shift));
        modulus = std::max(modulus, std::abs(v));
    }
    for (std::size_t m = 0; m < found.size(); ++m) {
        const auto& pair = found.at(m);
        if (!pair) {
            if (pair.error() != MathError::not_converged) {
                return "an unexpected error";
            }
            continue;
        }
        const double value = pair->value.real();
        const bool is_one = std::ranges::any_of(k.values, [&](double v) { return std::abs(v - value) < 1e-6; });
        if (!is_one || residual(k.a, DenseMatrix::identity(c.n), pair->value, pair->vector) > 1e-6 * (1.0 + size_of(k.a))) {
            return std::format("method {} returned {}", m, value);
        }
        if (m == 0 && std::abs(std::abs(value) - modulus) > 1e-6) {
            return "not the dominant eigenvalue";
        }
        if (m == 1 && std::abs(std::abs(value - shift) - nearest) > 1e-6) {
            return std::format("not the nearest to {}: {}", shift, value);
        }
    }
    return fuzz::pass();
}

// Quadratics with chosen roots, hidden by random equivalence: U diag((z - a)(z - b)) V.
auto quadratic_roots(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const auto u = unitary(c.n, r, c.kind >= 4);
    const auto v = unitary(c.n, r, c.kind >= 4);
    std::vector<double> one(c.n, 1.0);
    std::vector<double> first;
    std::vector<double> constant;
    std::vector<double> roots;
    for (std::size_t i = 0; i < c.n; ++i) {
        const double a = c.kind % 2 == 0 ? 3.0 * uniform(r) : static_cast<double>(r() % 3);
        const double b = 3.0 * uniform(r) + 7.0;
        first.push_back(-(a + b));
        constant.push_back(a * b);
        roots.push_back(a);
        roots.push_back(b);
    }
    const auto result = quadratic_eigen(assemble(u, v, one), assemble(u, v, first), assemble(u, v, constant));
    if (!result || result->pairs.size() != 2 * c.n || result->infinite != 0) {
        return "wrong count";
    }
    std::vector<double> found;
    for (const auto& pair : result->pairs) {
        if (std::abs(pair.value.imag()) > 1e-5) {
            return "a complex root";
        }
        found.push_back(pair.value.real());
    }
    std::ranges::sort(found);
    std::ranges::sort(roots);
    for (const auto [x, y] : std::views::zip(found, roots)) {
        if (std::abs(x - y) > 1e-5) {
            return std::format("root {} expected {}", x, y);
        }
    }
    return fuzz::pass();
}

auto contour_finds_the_inside(const Case& c) -> fuzz::Verdict {
    const auto k = known(c);
    std::mt19937_64 r(c.seed + 5);
    const double centre = 4.0 * uniform(r);
    const double radius = 0.5 + 3.0 * std::abs(uniform(r));
    if (std::ranges::any_of(k.values,
                            [&](double v) { return std::abs(std::abs(v - centre) - radius) < 0.05 * radius; })) {
        return fuzz::skip();
    }
    const auto expected = std::ranges::count_if(k.values, [&](double v) { return std::abs(v - centre) < radius; });
    const MatrixFunction t = [&](ComplexDouble z) {
        DenseMatrix m = k.a;
        for (std::size_t i = 0; i < c.n; ++i) {
            m(i, i) -= z;
        }
        return m;
    };
    const auto count = winding_count(t, centre, radius);
    if (!count || *count != static_cast<std::size_t>(expected)) {
        return std::format("winding {} expected {}", count ? *count : 999, expected);
    }
    const auto found = contour_eigen(t, centre, radius);
    if (!found) {
        return std::format("refused: {}", to_string_view(found.error()));
    }
    if (found->pairs.size() != static_cast<std::size_t>(expected)) {
        return "the count differs";
    }
    for (const auto& pair : found->pairs) {
        if (!std::ranges::any_of(k.values, [&](double v) { return std::abs(v - pair.value) < 1e-6; }) ||
            residual(k.a, DenseMatrix::identity(c.n), pair.value, pair.vector) > 1e-6 * (1.0 + size_of(k.a))) {
            return "not an eigenpair";
        }
    }
    const auto newton = nonlinear_newton(
        t, [&](ComplexDouble) { auto m = DenseMatrix::identity(c.n); for (std::size_t i = 0; i < c.n; ++i) { m(i, i) = -1.0; } return m; },
        centre);
    if (newton && !std::ranges::any_of(k.values, [&](double v) { return std::abs(v - newton->value) < 1e-5; })) {
        return "Newton converged to something else";
    }
    return fuzz::pass();
}

// Normal matrices: sigma_min is the distance to the spectrum, and so are abscissa and radius.
auto normal_pseudospectra(const Case& c) -> fuzz::Verdict {
    const auto k = known(c);
    std::mt19937_64 r(c.seed + 6);
    const ComplexDouble z{6.0 * uniform(r), 2.0 * uniform(r)};
    const double eps = 0.01 + std::abs(uniform(r));
    double distance = std::numeric_limits<double>::infinity();
    double modulus = 0.0;
    for (const double v : k.values) {
        distance = std::min(distance, std::abs(z - v));
        modulus = std::max(modulus, std::abs(v));
    }
    const auto s = smallest_singular_value(k.a, z);
    if (!s || std::abs(*s - distance) > 1e-9) {
        return "sigma min is not the distance";
    }
    const auto grid = pseudospectrum(k.a, z, z + ComplexDouble{1.0, 1.0}, 2, 2);
    if (!grid || std::abs(grid->sigma.front() - distance) > 1e-9) {
        return "the grid differs";
    }
    const auto abscissa = pseudospectral_abscissa(k.a, eps);
    const auto radius = pseudospectral_radius(k.a, eps);
    if (!abscissa || !radius) {
        return std::format("refused: {} {}", abscissa ? "" : "abscissa", radius ? "" : "radius");
    }
    if (std::abs(*abscissa - k.values.back() - eps) > 1e-6 || std::abs(*radius - modulus - eps) > 1e-6) {
        return std::format("abscissa {} radius {}, expected {} {}", *abscissa, *radius, k.values.back() + eps,
                           modulus + eps);
    }
    return fuzz::pass();
}

// Non-normal: no sampled point of the pseudospectrum lies beyond the abscissa or the radius.
auto pseudospectra_bound_samples(const Case& c) -> fuzz::Verdict {
    const auto a = general(c);
    const double eps = 0.05 + 0.02 * static_cast<double>(c.seed % 7);
    const auto abscissa = pseudospectral_abscissa(a, eps);
    const auto radius = pseudospectral_radius(a, eps);
    if (!abscissa || !radius) {
        return c.kind == 7 ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const auto e = general_eigen(a);
    std::mt19937_64 r(c.seed + 7);
    for (int i = 0; i < 60; ++i) {
        const ComplexDouble centre = e->pairs.at(r() % c.n).value;
        const ComplexDouble z = centre + std::polar(3.0 * eps * std::abs(uniform(r)) + 0.3 * std::abs(uniform(r)),
                                              std::numbers::pi * uniform(r));
        const auto s = smallest_singular_value(a, z);
        if (s && *s < 0.999 * eps && (z.real() > *abscissa + 1e-6 || std::abs(z) > *radius + 1e-6)) {
            return std::format("{}+{}i is inside and beyond ({}, {})", z.real(), z.imag(), *abscissa, *radius);
        }
    }
    return fuzz::pass();
}

// --- Contracts on hostile input ---------------------------------------------

// Sizes 0..5, entries that include NaN, infinities and huge values.
struct Raw {
    DenseMatrix a;
    std::vector<double> d;
    std::vector<double> e;
    ComplexVector x;
    double s = 0.0;
    std::size_t k = 0;
};
auto raws() -> fuzz::Domain<Raw> {
    return {.draw = [](fuzz::Source& source) {
        const auto value = fuzz::any_real();
        const bool finite = source.chance(0.8);
        const auto next = [&] {
            const double v = source.chance(0.6) ? static_cast<double>(source.below(5)) - 2.0 : value.draw(source);
            return finite && !std::isfinite(v) ? 0.5 : v;
        };
        Raw raw;
        const std::size_t n = source.below(6);
        const std::size_t cols = source.chance(0.1) ? source.below(6) : n;
        raw.a = DenseMatrix(n, cols);
        for (std::size_t i = 0; i < n; ++i) {
            for (ComplexDouble& z : raw.a.row(i)) {
                z = next();
            }
        }
        if (n == cols && source.chance(0.5)) {
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < i; ++j) {
                    raw.a(j, i) = raw.a(i, j);
                }
            }
        }
        raw.d.resize(n);
        std::ranges::generate(raw.d, next);
        raw.e.resize(source.chance(0.1) || n == 0 ? source.below(4) : n - 1);
        std::ranges::generate(raw.e, next);
        raw.x.resize(source.chance(0.1) ? source.below(6) : n);
        std::ranges::generate(raw.x, next);
        raw.s = next();
        raw.k = source.below(n + 2);
        return raw;
    }};
}

// The iterative methods refuse or finish on anything: few iterations keep the cases short.
auto options() -> EigenOptions { return {.max_iterations = 30}; }
auto problem_of(const Raw& r) -> EigenProblem {
    const auto p = dense_problem(r.a);
    if (p) {
        return *p;
    }
    // A matrix the factory refuses, as a bare operator.
    return {.size = r.a.rows(), .apply = as_operator(r.a), .hermitian = r.k % 2 == 0};
}
template <class F>
auto matrix_function(const F& a) -> MatrixFunction {
    return [a](ComplexDouble z) {
        DenseMatrix m = a;
        for (std::size_t i = 0; i < std::min(m.rows(), m.cols()); ++i) {
            m(i, i) -= z;
        }
        return m;
    };
}

}  // namespace

auto main() -> int {
    const auto raw = raws();
    fuzz::Suite suite("fuzz: nimblecas.eigensolve", 150);
    suite
        .function("multiply", [](const Raw& r) { return multiply(r.a, r.x); }, raw)
        .function("as_operator", [](const Raw& r) { return as_operator(r.a)(r.x).size() <= r.a.rows(); }, raw)
        .function("real_map", [](const Raw& r) {
            return real_map([](std::span<const double> v) { return std::vector<double>(v.begin(), v.end()); })(r.x).size() ==
                   r.x.size();
        }, raw)
        .function("dense_problem", [](const Raw& r) { return dense_problem(r.a).has_value(); }, raw)
        .function("solve_linear", [](const Raw& r) { return solve_linear(r.a, r.x); }, raw)
        .function("solve_conditioned", [](const Raw& r) {
            return solve_conditioned(r.a, r.x).transform([](const ConditionedSolution& s) { return s.x; });
        }, raw)
        .function("jacobi_eigen", [](const Raw& r) { return jacobi_eigen(r.a); }, raw)
        .function("schur_decomposition", [](const Raw& r) { return schur_decomposition(r.a).has_value(); }, raw)
        .function("general_eigen", [](const Raw& r) { return general_eigen(r.a); }, raw)
        .function("jacobi_svd", [](const Raw& r) {
            const auto f = jacobi_svd(r.a);
            return f ? Result<std::vector<double>>{f->values} : make_error<std::vector<double>>(f.error());
        }, raw)
        .function("real_jacobi_svd", [](const Raw& r) {
            std::vector<double> entries;
            for (const ComplexDouble z : r.a.entries()) {
                entries.push_back(z.real());
            }
            const auto f = real_jacobi_svd(r.a.rows(), r.a.cols(), entries);
            return f ? Result<std::vector<double>>{f->values} : make_error<std::vector<double>>(f.error());
        }, raw)
        .law("real_svd_reconstructs", real_svd_reconstructs,
             fuzz::vectors_of(fuzz::integers(-9, 9), 1, 30), fuzz::integers(1, 6),
             fuzz::one_of(std::vector<std::int64_t>{-200, -3, 0, 4, 200}))
        .function("sturm_count", [](const Raw& r) { return sturm_count(r.d, r.e, r.s); }, raw)
        .function("bisection_eigenvalues", [](const Raw& r) { return bisection_eigenvalues(r.d, r.e, r.k / 2, r.k); }, raw)
        .function("tridiagonal_eigenpairs", [](const Raw& r) { return tridiagonal_eigenpairs(r.d, r.e, r.k / 2, r.k); }, raw)
        .function("divide_and_conquer", [](const Raw& r) { return divide_and_conquer(r.d, r.e); }, raw)
        .function("power_iteration", [](const Raw& r) { return power_iteration(problem_of(r), options()); }, raw)
        .function("inverse_iteration", [](const Raw& r) { return inverse_iteration(problem_of(r), r.s, options()); }, raw)
        .function("rayleigh_quotient_iteration",
                  [](const Raw& r) { return rayleigh_quotient_iteration(problem_of(r), r.x, options()); }, raw)
        .function("subspace_iteration",
                  [](const Raw& r) { return subspace_iteration(problem_of(r), r.k, {}, options()); }, raw)
        .function("lanczos", [](const Raw& r) {
            return lanczos(problem_of(r), r.k, {}, options(),
                           r.k % 2 == 0 ? Reorthogonalization::full : Reorthogonalization::selective);
        }, raw)
        .function("krylov_schur", [](const Raw& r) {
            return krylov_schur(problem_of(r), r.k, {Which::nearest, r.s}, options());
        }, raw)
        .function("jacobi_davidson", [](const Raw& r) { return jacobi_davidson(problem_of(r), r.k, {}, options()); }, raw)
        .function("lobpcg", [](const Raw& r) {
            return lobpcg(problem_of(r), r.k, {Which::smallest_real}, options());
        }, raw)
        .function("golub_kahan_svd", [](const Raw& r) {
            const auto f = golub_kahan_svd(as_operator(r.a), as_operator(r.a), r.a.rows(), r.a.cols(), r.k, options());
            return f ? Result<std::size_t>{f->size()} : make_error<std::size_t>(f.error());
        }, raw)
        .function("inertia_below", [](const Raw& r) { return inertia_below(r.a, r.s); }, raw)
        .function("spectrum_slice", [](const Raw& r) {
            return spectrum_slice(problem_of(r), [&](double x) { return inertia_below(r.a, x); }, -5.0, r.s, options());
        }, raw)
        .function("polynomial_eigen", [](const Raw& r) {
            const std::array c{r.a, r.a, DenseMatrix::identity(r.a.rows())};
            const auto f = polynomial_eigen(c);
            return f ? Result<std::size_t>{f->pairs.size()} : make_error<std::size_t>(f.error());
        }, raw)
        .function("quadratic_eigen", [](const Raw& r) {
            const auto f = quadratic_eigen(r.a, r.a, r.a);
            return f ? Result<std::size_t>{f->pairs.size()} : make_error<std::size_t>(f.error());
        }, raw)
        .function("nonlinear_newton", [](const Raw& r) {
            return nonlinear_newton(matrix_function(r.a), matrix_function(r.a), r.s, options());
        }, raw)
        .function("winding_count", [](const Raw& r) { return winding_count(matrix_function(r.a), r.s, 1.3); }, raw)
        .function("contour_eigen", [](const Raw& r) { return contour_eigen(matrix_function(r.a), r.s, 1.3); }, raw)
        .function("smallest_singular_value", [](const Raw& r) { return smallest_singular_value(r.a, r.s); }, raw)
        .function("pseudospectrum", [](const Raw& r) {
            const auto g = pseudospectrum(r.a, r.s, ComplexDouble{3.0, 1.0}, r.k, 3);
            return g ? Result<std::vector<double>>{g->sigma} : make_error<std::vector<double>>(g.error());
        }, raw)
        .function("pseudospectral_abscissa", [](const Raw& r) { return pseudospectral_abscissa(r.a, r.s); }, raw)
        .function("pseudospectral_radius", [](const Raw& r) { return pseudospectral_radius(r.a, r.s); }, raw)
        .law("dense_matrix_shape", [](const Case& c) -> fuzz::Verdict {
            const auto a = DenseMatrix::identity(c.n);
            return a.operator()(0, 0) == 1.0 && a.rows() == c.n && a.cols() == c.n && a.row(c.n - 1).size() == c.n && a.entries().size() == c.n * c.n
                       ? fuzz::pass() : fuzz::Verdict{"shape"};
        }, cases(1, 9))
        .law("jacobi_recovers_the_spectrum", jacobi_recovers, cases(1, 14))
        .law("tridiagonal_methods_agree", tridiagonal_methods_agree, cases(1, 45))
        .law("schur_is_a_decomposition", schur_is_a_decomposition, cases(1, 14))
        .law("amplification_bounds_the_change", amplification_bounds_the_change, cases(2, 10), fuzz::magnitudes(-14.0, 0.0))
        .law("solve_linear_solves", solves_and_determinant, cases(1, 10))
        .law("svd_reconstructs", svd_reconstructs, cases(1, 10))
        .law("svd_is_accurate_at_every_scale", svd_is_accurate_at_every_scale, fuzz::Arbitrary<std::uint64_t>::make(),
             fuzz::integers(1, 4))
        .law("sturm_is_strict", sturm_is_strict, fuzz::Arbitrary<std::uint64_t>::make(), fuzz::integers(1, 6),
             fuzz::integers(-9, 9))
        .law("winding_of_powers", winding_of_powers, fuzz::integers(1, 1200), fuzz::integers(1, 300),
             fuzz::reals(0.2, 1.3), fuzz::reals(0.2, 1.3))
        .law("golub_kahan_recovers", golub_kahan_recovers, cases(1, 30))
        .law("krylov_schur_recovers_the_bottom",
             on_known([](const EigenProblem& p, std::size_t k, EigenTarget t) { return krylov_schur(p, k, t); }, false),
             cases(1, 45))
        .law("lanczos_recovers_the_top",
             on_known([](const EigenProblem& p, std::size_t k, EigenTarget t) { return lanczos(p, k, t); }, true),
             cases(1, 45))
        .law("jacobi_davidson_recovers",
             on_known([](const EigenProblem& p, std::size_t k, EigenTarget t) { return jacobi_davidson(p, k, t); }, false),
             cases(1, 30))
        .law("lobpcg_recovers",
             on_known([](const EigenProblem& p, std::size_t k, EigenTarget t) {
                 return lobpcg(p, k, t, {.max_iterations = 500});
             }, true),
             cases(1, 30))
        .law("inertia_counts_the_eigenvalues", inertia_counts, cases(1, 14))
        .law("slicing_finds_every_eigenvalue", slicing_is_complete, cases(1, 30))
        .law("eigenvalues_interlace", eigenvalues_interlace, cases(2, 12))
        .law("shift_and_scale", shift_and_scale, cases(1, 30))
        .law("generalized_pencil", generalized_pencil, cases(1, 12))
        .law("non_symmetric_spectrum", non_symmetric, cases(1, 14))
        .law("one_vector_methods_return_eigenpairs", one_vector_methods, cases(1, 10))
        .law("quadratic_roots", quadratic_roots, cases(1, 6))
        .law("contour_finds_the_inside", contour_finds_the_inside, cases(1, 8))
        .law("normal_pseudospectra", normal_pseudospectra, cases(1, 6))
        .law("pseudospectra_bound_samples", pseudospectra_bound_samples, cases(1, 5));
    return suite.run();
}
