// NimbleCAS equations of Dyson for matrices.
// @author Olumuyiwa Oluwasanmi

module nimblecas.dyson_series;

import std;
import nimblecas.core;
import nimblecas.matrix_functions;
import nimblecas.railway;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto finite(ZMatrix m) -> Result<ZMatrix> { return require(m.is_finite(), MathError::overflow).transform([&] { return std::move(m); }); }

auto dense(const ComplexRows& rows) -> Result<ZMatrix> {
    const std::size_t n = rows.size();
    const bool square = n >= 1 && n <= kMaxDenseDimension && std::ranges::all_of(rows, [&](const auto& row) { return row.size() == n; });
    return require(square).and_then([&] { return ZMatrix::from_complex(n, n, rows | std::views::join | std::ranges::to<std::vector>()); });
}
struct Pair {
    ZMatrix a;
    ZMatrix b;
};
auto dense_pair(const ComplexRows& a, const ComplexRows& b) -> Result<Pair> {
    return require(a.size() == b.size()).and_then([&] { return zip_results(dense(a), dense(b)); }).transform(unpacked([](ZMatrix x, ZMatrix y) { return Pair{std::move(x), std::move(y)}; }));
}
auto rows_of(const ZMatrix& m) -> Result<ComplexRows> {
    return require(m.is_finite(), MathError::overflow).transform([&] {
        ComplexRows rows;
        for (const std::size_t i : std::views::iota(std::size_t{0}, m.rows)) {
            rows.push_back(std::views::iota(std::size_t{0}, m.cols) | std::views::transform([&](std::size_t j) { return m(i, j); }) | std::ranges::to<std::vector>());
        }
        return rows;
    });
}

// first, first factor, first factor factor, ..
auto powers(const ZMatrix& first, const ZMatrix& factor, int order) -> Result<std::vector<ComplexRows>> {
    return require(order >= 0 && order <= 1000).and_then([&] {
        return try_fold(std::views::iota(0, order), std::vector<ZMatrix>{first}, [&](std::vector<ZMatrix> all, int) {
            return finite(all.back().times(factor)).transform([&](ZMatrix next) {
                all.push_back(std::move(next));
                return std::move(all);
            });
        });
    }).and_then([](const std::vector<ZMatrix>& all) { return try_transform(all, rows_of); });
}

}  // namespace

auto resolvent_matrix(const ComplexRows& h, Z energy) -> Result<ComplexRows> {
    return require(std::isfinite(energy.real()) && std::isfinite(energy.imag())).and_then([&] { return dense(h); }).and_then([&](const ZMatrix& m) {
        const ZMatrix one = ZMatrix::identity(m.rows);
        return dense_solve(one.scaled(energy).minus(m), one);
    }).and_then(rows_of);
}
auto dyson_green(const ComplexRows& g0, const ComplexRows& self_energy) -> Result<ComplexRows> {
    return dense_pair(g0, self_energy).and_then([](const Pair& p) { return dense_solve(ZMatrix::identity(p.a.rows).minus(p.a.times(p.b)), p.a); }).and_then(rows_of);
}
auto transition_matrix(const ComplexRows& g0, const ComplexRows& v) -> Result<ComplexRows> {
    return dense_pair(g0, v).and_then([](const Pair& p) { return dense_solve(ZMatrix::identity(p.a.rows).minus(p.b.times(p.a)), p.b); }).and_then(rows_of);
}

auto born_terms(const ComplexRows& g0, const ComplexRows& v, int order) -> Result<std::vector<ComplexRows>> {
    return dense_pair(g0, v).and_then([&](const Pair& p) { return powers(p.b, p.a.times(p.b), order); });
}
auto dyson_terms(const ComplexRows& g0, const ComplexRows& self_energy, int order) -> Result<std::vector<ComplexRows>> {
    return dense_pair(g0, self_energy).and_then([&](const Pair& p) { return powers(p.a, p.b.times(p.a), order); });
}
auto born_radius(const ComplexRows& g0, const ComplexRows& v) -> Result<double> {
    return dense_pair(g0, v).and_then([](const Pair& p) { return finite(p.a.times(p.b)); }).and_then(complex_schur).transform([](const ComplexSchur& s) {
        return std::ranges::fold_left(std::views::iota(std::size_t{0}, s.t.rows), 0.0, [&](double largest, std::size_t i) { return std::max(largest, std::abs(s.t(i, i))); });
    });
}

auto time_ordered_terms(const ComplexRows& h0, const ComplexRows& v, double t, int order) -> Result<std::vector<ComplexRows>> {
    return require(std::isfinite(t) && order >= 0 && order < 512 && (static_cast<std::size_t>(order) + 1) * h0.size() <= kMaxDenseDimension)
        .and_then([&] { return dense_pair(h0, v); })
        .and_then([&](const Pair& p) {
            // -i H0 t on the diagonal and -i V t next to it: the first row of blocks of the exponential has the terms.
            const std::size_t n = p.a.rows;
            const std::size_t blocks = static_cast<std::size_t>(order) + 1;
            const Z turn{0.0, -t};
            ZMatrix all = ZMatrix::zero(blocks * n, blocks * n);
            for (const std::size_t k : std::views::iota(std::size_t{0}, blocks)) {
                for (const std::size_t i : std::views::iota(std::size_t{0}, n)) {
                    for (const std::size_t j : std::views::iota(std::size_t{0}, n)) {
                        all(k * n + i, k * n + j) = turn * p.a(i, j);
                        if (k + 1 < blocks) {
                            all(k * n + i, (k + 1) * n + j) = turn * p.b(i, j);
                        }
                    }
                }
            }
            return finite(std::move(all)).and_then(expm_pade13).and_then([&](const Expm& e) {
                return try_transform(std::views::iota(std::size_t{0}, blocks), [&](std::size_t k) {
                    ZMatrix term = ZMatrix::zero(n, n);
                    for (const std::size_t i : std::views::iota(std::size_t{0}, n)) {
                        for (const std::size_t j : std::views::iota(std::size_t{0}, n)) {
                            term(i, j) = e.value(i, k * n + j);
                        }
                    }
                    return rows_of(term);
                });
            });
        });
}

}  // namespace nimblecas::green
