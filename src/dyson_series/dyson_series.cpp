// NimbleCAS equations of Dyson for matrices.
// @author Olumuyiwa Oluwasanmi

module nimblecas.dyson_series;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.matrix_functions;
import nimblecas.railway;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto finite(DenseMatrix m) -> Result<DenseMatrix> { return require(m.finite(), MathError::overflow).transform([&] { return std::move(m); }); }
auto good(const DenseMatrix& m) -> Result<void> { return require(m.rows() == m.cols() && m.rows() >= 1 && m.rows() <= kMaxDenseDimension && m.finite()); }
auto good_pair(const DenseMatrix& a, const DenseMatrix& b) -> Result<void> { return good(a).and_then([&] { return good(b); }).and_then([&] { return require(a.rows() == b.rows()); }); }

// first, first factor, first factor factor, ..
auto powers(const DenseMatrix& first, const DenseMatrix& factor, int order) -> Result<std::vector<DenseMatrix>> {
    return require(order >= 0 && order <= 1000).and_then([&] {
        return try_fold(std::views::iota(0, order), std::vector<DenseMatrix>{first}, [&](std::vector<DenseMatrix> all, int) {
            return finite(all.back().times(factor)).transform([&](DenseMatrix next) {
                all.push_back(std::move(next));
                return std::move(all);
            });
        });
    });
}

}  // namespace

auto resolvent_matrix(const DenseMatrix& h, Z energy) -> Result<DenseMatrix> {
    return good(h).and_then([&] { return require(std::isfinite(energy.real()) && std::isfinite(energy.imag())); }).and_then([&] {
        const DenseMatrix one = DenseMatrix::identity(h.rows());
        return dense_solve(one.scaled(energy).minus(h), one);
    }).and_then(finite);
}
auto dyson_green(const DenseMatrix& g0, const DenseMatrix& self_energy) -> Result<DenseMatrix> {
    return good_pair(g0, self_energy).and_then([&] { return dense_solve(DenseMatrix::identity(g0.rows()).minus(g0.times(self_energy)), g0); }).and_then(finite);
}
auto transition_matrix(const DenseMatrix& g0, const DenseMatrix& v) -> Result<DenseMatrix> {
    return good_pair(g0, v).and_then([&] { return dense_solve(DenseMatrix::identity(g0.rows()).minus(v.times(g0)), v); }).and_then(finite);
}

auto born_terms(const DenseMatrix& g0, const DenseMatrix& v, int order) -> Result<std::vector<DenseMatrix>> {
    return good_pair(g0, v).and_then([&] { return powers(v, g0.times(v), order); });
}
auto dyson_terms(const DenseMatrix& g0, const DenseMatrix& self_energy, int order) -> Result<std::vector<DenseMatrix>> {
    return good_pair(g0, self_energy).and_then([&] { return powers(g0, self_energy.times(g0), order); });
}
auto born_radius(const DenseMatrix& g0, const DenseMatrix& v) -> Result<double> {
    return good_pair(g0, v).and_then([&] { return finite(g0.times(v)); }).and_then(complex_schur).transform([](const ComplexSchur& s) {
        return std::ranges::fold_left(std::views::iota(std::size_t{0}, s.t.rows()), 0.0, [&](double largest, std::size_t i) { return std::max(largest, std::abs(s.t(i, i))); });
    });
}

auto time_ordered_terms(const DenseMatrix& h0, const DenseMatrix& v, double t, int order) -> Result<std::vector<DenseMatrix>> {
    const std::size_t n = h0.rows();
    return good_pair(h0, v)
        .and_then([&] { return require(std::isfinite(t) && order >= 0 && order < 512 && (static_cast<std::size_t>(order) + 1) * n <= kMaxDenseDimension); })
        .and_then([&] {
            // -i H0 t on the diagonal and -i V t next to it: the first row of blocks of the exponential has the terms.
            const std::size_t blocks = static_cast<std::size_t>(order) + 1;
            const Z turn{0.0, -t};
            DenseMatrix all(blocks * n, blocks * n);
            for (const std::size_t k : std::views::iota(std::size_t{0}, blocks)) {
                for (const std::size_t i : std::views::iota(std::size_t{0}, n)) {
                    for (const std::size_t j : std::views::iota(std::size_t{0}, n)) {
                        all.set(k * n + i, k * n + j, turn * h0(i, j));
                        if (k + 1 < blocks) {
                            all.set(k * n + i, (k + 1) * n + j, turn * v(i, j));
                        }
                    }
                }
            }
            return finite(std::move(all)).and_then(expm_pade13).and_then([&](const Expm& e) {
                return try_transform(std::views::iota(std::size_t{0}, blocks), [&](std::size_t k) {
                    DenseMatrix term(n, n);
                    for (const std::size_t i : std::views::iota(std::size_t{0}, n)) {
                        std::ranges::copy(e.value.row(i).subspan(k * n, n), term.row(i).begin());
                    }
                    return finite(std::move(term));
                });
            });
        });
}

}  // namespace nimblecas::green
