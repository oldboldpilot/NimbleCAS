// Tests for nimblecas.sparse_solvers. Known answers: discrete Laplacians, whose eigenvectors are products of
// sines with the eigenvalues 4 sin^2(k pi h / 2), and factorizations worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.stationary;
import nimblecas.krylov;
import nimblecas.sparse_solvers;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto near(TestContext& t, double got, double want, double absolute, std::string_view what) -> void {
    t.expect(std::abs(got - want) <= absolute, std::format("{}: {}, not {}", what, got, want));
}
// The 5-point Laplacian (times h^2) on n x n interior points of the unit square.
auto laplacian(std::size_t n) -> SparseRows {
    std::vector<MatrixEntry> entries;
    const auto at = [&](std::size_t i, std::size_t j) { return i * n + j; };
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            entries.push_back({at(i, j), at(i, j), 4});
            if (i > 0) {
                entries.push_back({at(i, j), at(i - 1, j), -1});
                entries.push_back({at(i - 1, j), at(i, j), -1});
            }
            if (j > 0) {
                entries.push_back({at(i, j), at(i, j - 1), -1});
                entries.push_back({at(i, j - 1), at(i, j), -1});
            }
        }
    }
    return assemble_rows(n * n, n * n, entries).value();
}
// Bilinear interpolation from (n - 1)/2 to n points in each direction.
auto bilinear(std::size_t n) -> Prolongation {
    const std::size_t m = (n - 1) / 2;
    std::vector<MatrixEntry> entries;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            for (const auto& [di, wi] : std::array{std::pair{0UZ, 0.5}, std::pair{1UZ, 1.0}, std::pair{2UZ, 0.5}}) {
                for (const auto& [dj, wj] : std::array{std::pair{0UZ, 0.5}, std::pair{1UZ, 1.0}, std::pair{2UZ, 0.5}}) {
                    entries.push_back({(2 * i + di) * n + 2 * j + dj, i * m + j, wi * wj});
                }
            }
        }
    }
    return {.rows = assemble_rows(n * n, m * m, entries).value(), .columns = m * m};
}
auto wave(std::size_t n) -> std::vector<double> {
    std::vector<double> out;
    for (std::size_t i = 1; i <= n; ++i) {
        for (std::size_t j = 1; j <= n; ++j) {
            const double h = std::numbers::pi / static_cast<double>(n + 1);
            out.push_back(std::sin(static_cast<double>(i) * h) * std::sin(2 * static_cast<double>(j) * h));
        }
    }
    return out;
}
auto eigenvalue(std::size_t n) -> double {
    const double h = std::numbers::pi / static_cast<double>(n + 1);
    return 4 * std::pow(std::sin(h / 2), 2) + 4 * std::pow(std::sin(h), 2);
}

auto products(TestContext& t) -> void {
    const auto a = assemble_rows(2, 3, std::array{MatrixEntry{1, 2, 5}, MatrixEntry{0, 0, 1}, MatrixEntry{0, 0, 2}, MatrixEntry{0, 1, -1}}).value();
    t.expect(a.rows.front().size() == 2 && a.rows.front().front().value == 3, "equal places are added");
    t.expect(apply_rows(a, std::array{1.0, 2.0, 3.0}).value() == std::vector{1.0, 15.0}, "A x");
    const auto square = multiply_rows(a, transpose_rows(a, 3).value(), 2).value();  // [[10, 0], [0, 25]]
    t.expect(square.rows.front().front().value == 10 && square.rows.back().back().value == 25, "A A^T");
    t.expect(assemble_rows(2, 2, std::array{MatrixEntry{2, 0, 1}}).error_or(MathError::overflow) == MathError::domain_error, "a row outside");
    t.expect(apply_rows(add_rows(2, a, -1, a, 3).value(), std::array{1.0, 0.0, 1.0}).value() == std::vector{3.0, 5.0}, "2 A - A");
}
auto direct(TestContext& t) -> void {
    // A path whose nodes are shuffled: the order brings the bandwidth back to 1.
    constexpr std::array shuffled{3UZ, 0UZ, 4UZ, 1UZ, 5UZ, 2UZ};
    std::vector<MatrixEntry> entries;
    for (const auto& [i, j] : std::views::zip(shuffled, shuffled | std::views::drop(1))) {
        entries.push_back({i, j, 1});
        entries.push_back({j, i, 1});
    }
    const auto order = bandwidth_order(assemble_rows(6, 6, entries).value()).value();
    t.expect(std::ranges::equal(order, shuffled) || std::ranges::equal(order, shuffled | std::views::reverse), "a path");
    // No nonzero on the diagonal.
    const auto swap = assemble_rows(2, 2, std::array{MatrixEntry{0, 1, 2}, MatrixEntry{1, 0, 4}}).value();
    t.expect(solve_sparse(swap, std::array{2.0, 4.0}).value() == std::vector{1.0, 1.0}, "pivoting");
    const auto singular = assemble_rows(2, 2, std::array{MatrixEntry{0, 0, 1}, MatrixEntry{0, 1, 1}, MatrixEntry{1, 0, 1}, MatrixEntry{1, 1, 1}}).value();
    t.expect(solve_sparse(singular, std::array{1.0, 2.0}).error_or(MathError::overflow) == MathError::division_by_zero, "singular");
    const std::size_t n = 31;
    const auto b = wave(n);
    const auto x = solve_sparse(laplacian(n), b).value();
    near(t, x.at(40), b.at(40) / eigenvalue(n), 1e-10, "an eigenvector of the Laplacian");
}
auto krylov(TestContext& t) -> void {
    const std::size_t n = 31;
    const auto a = laplacian(n);
    std::vector<double> b(n * n, 1.0);
    const auto plain = preconditioned_cg(a, b, [](std::span<const double> r, std::span<double> z) { std::ranges::copy(r, z.begin()); }).value();
    const auto ssor = preconditioned_cg(a, b, ssor_preconditioner(a, 1.8).value()).value();
    const auto ilu = preconditioned_cg(a, b, ilu0_preconditioner(a).value()).value();
    const auto amg = Multigrid::algebraic(a).value();
    const auto multigrid = preconditioned_cg(a, b, amg.preconditioner()).value();
    t.expect(plain.converged && ssor.converged && ilu.converged && multigrid.converged, "converged");
    t.expect(ssor.iterations * 3 < plain.iterations * 2 && ilu.iterations * 3 < plain.iterations * 2 && multigrid.iterations <= 14,
             std::format("{} {} {} {}", plain.iterations, ssor.iterations, ilu.iterations, multigrid.iterations));
    const auto exact = solve_sparse(a, b).value();
    near(t, multigrid.x.at(480), exact.at(480), 1e-6, "against the direct solution");
    // ILU(0) of a tridiagonal matrix is its LU factorization: one application solves.
    const auto line = assemble_rows(3, 3, std::array{MatrixEntry{0, 0, 2}, MatrixEntry{0, 1, 1}, MatrixEntry{1, 0, 4}, MatrixEntry{1, 1, 5}, MatrixEntry{1, 2, 1},
                                                     MatrixEntry{2, 1, 6}, MatrixEntry{2, 2, 9}}).value();
    std::vector<double> z(3);
    ilu0_preconditioner(line).value()(std::array{3.0, 10.0, 15.0}, z);  // from (1, 1, 1)
    near(t, std::abs(z.front() - 1) + std::abs(z.at(1) - 1) + std::abs(z.back() - 1), 0, 1e-14, "tridiagonal");
    const auto one = preconditioned_gmres(line, std::array{3.0, 10.0, 15.0}, ilu0_preconditioner(line).value()).value();
    t.expect(one.converged && one.iterations <= 2, "GMRES with the exact inverse");
    t.expect(preconditioned_bicgstab(line, std::array{3.0, 10.0, 15.0}, jacobi_preconditioner(line).value()).value().converged, "BiCGSTAB");
}
auto multigrid(TestContext& t) -> void {
    // Cycles do not depend on the grid.
    std::vector<std::size_t> cycles;
    for (const std::size_t n : {15UZ, 63UZ}) {
        std::vector<Prolongation> down;
        for (std::size_t m = n; m > 3; m = (m - 1) / 2) {
            down.push_back(bilinear(m));
        }
        const auto a = laplacian(n);
        const auto v = Multigrid::make(a, down).value();
        const auto b = wave(n);
        const auto x = solve_multigrid(a, v, b).value();
        t.expect(x.converged, "converged");
        near(t, x.x.at(n + 2), b.at(n + 2) / eigenvalue(n), 1e-6, "the eigenvector");
        cycles.push_back(x.iterations);
        t.expect(v.operator_complexity() > 1 && v.operator_complexity() < 1.8, "complexity");
        const auto w = Multigrid::make(a, down, {.recursion = 2}).value();
        t.expect(solve_multigrid(a, w, b).value().iterations <= x.iterations, "W cycles");
    }
    t.expect(cycles.back() <= 14 && cycles.back() <= cycles.front() + 2, std::format("{} and {} cycles", cycles.front(), cycles.back()));
    t.expect(Multigrid::make(laplacian(3), {bilinear(7)}).error_or(MathError::overflow) == MathError::domain_error, "sizes");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.sparse_solvers")
        .test("products", products)
        .test("direct solution", direct)
        .test("preconditioned Krylov methods", krylov)
        .test("multigrid", multigrid)
        .run();
}
