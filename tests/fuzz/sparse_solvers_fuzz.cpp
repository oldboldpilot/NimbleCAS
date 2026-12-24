// Fuzz tests for nimblecas.sparse_solvers (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Random sparse matrices with small whole numbers, so that products are exact; solutions are chosen first.

import std;
import nimblecas.core;
import nimblecas.stationary;
import nimblecas.krylov;
import nimblecas.sparse_solvers;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Vector = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(fuzz::Source& s) -> double { return static_cast<double>(s.below(9)) - 4; }
auto vector(fuzz::Source& s, std::size_t n) -> Vector {
    Vector out(n);
    std::ranges::generate(out, [&] { return whole(s); });
    return out;
}
auto entries(fuzz::Source& s, std::size_t rows, std::size_t columns, std::size_t count) -> std::vector<MatrixEntry> {
    std::vector<MatrixEntry> out;
    for (std::size_t k = 0; k < count; ++k) {
        const std::size_t i = s.below(rows);
        const std::size_t j = s.below(columns);
        out.push_back({i, j, whole(s)});
    }
    return out;
}
auto dot(const Vector& a, const Vector& b) -> double { return std::transform_reduce(a.begin(), a.end(), b.begin(), 0.0); }
auto distance(const Vector& a, const Vector& b) -> double {
    double out = 0;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        out = std::max(out, std::abs(x - y));
    }
    return out;
}
// Dominant diagonal; symmetric on demand, and then positive definite.
auto dominant(fuzz::Source& s, std::size_t n, bool symmetric) -> SparseRows {
    auto list = entries(s, n, n, 2 * n);
    std::erase_if(list, [](const MatrixEntry& e) { return e.row == e.column; });
    if (symmetric) {
        const auto half = list;
        std::ranges::transform(half, std::back_inserter(list), [](const MatrixEntry& e) { return MatrixEntry{e.column, e.row, e.value}; });
    }
    Vector sums(n, 1.0);
    std::ranges::for_each(list, [&](const MatrixEntry& e) { sums.at(e.row) += std::abs(e.value); });
    for (std::size_t i = 0; const double v : sums) {
        list.push_back({i, i, v});
        ++i;
    }
    return assemble_rows(n, n, list).transform([&](const auto& value) -> SparseRows { return value; }).value_or(SparseRows{});
}

auto products(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t m = 1 + s.below(8);
    const std::size_t n = 1 + s.below(8);
    const std::size_t k = 1 + s.below(8);
    const auto list = entries(s, m, n, 12);
    const auto a = assemble_rows(m, n, list);
    const auto b = assemble_rows(n, k, entries(s, n, k, 12));
    const auto c = assemble_rows(m, n, entries(s, m, n, 12));
    const Vector x = vector(s, k);
    const Vector y = vector(s, n);
    const Vector z = vector(s, m);
    Vector direct(m, 0.0);
    std::ranges::for_each(list, [&](const MatrixEntry& e) { direct.at(e.row) += e.value * y.at(e.column); });
    if (apply_rows(*a, y) != direct) {
        return "A y";
    }
    const auto multiply_rows_result = multiply_rows(*a, *b, k);
    const auto apply_rows_result = apply_rows(*b, x);
    if (!multiply_rows_result || !apply_rows_result) { return "multiply_rows or apply_rows gives an error"; }
    if (apply_rows(*multiply_rows_result, x) != apply_rows(*a, *apply_rows_result)) {
        return "(A B) x = A (B x)";
    }
    const auto t = transpose_rows(*a, n);
    const auto apply_rows_result_2 = apply_rows(*t, z);
    if (!apply_rows_result_2) { return "apply_rows gives an error"; }
    if (dot(*apply_rows_result_2, y) != dot(z, direct)) {
        return "the transpose";
    }
    const auto add_rows_result = add_rows(2, *a, -3, *c, n);
    if (!add_rows_result) { return "add_rows gives an error"; }
    const auto sum = apply_rows(*add_rows_result, y);
    const auto cy = apply_rows(*c, y);
    for (const auto& [u, v, w] : std::views::zip(*sum, direct, *cy)) {
        if (u != 2 * v - 3 * w) {
            return "2 A - 3 C";
        }
    }
    return holds(!add_rows(1, *a, 1, SparseRows{}, n) && !assemble_rows(m, n, std::array{MatrixEntry{m, 0, 1}}), "sizes");
}
auto direct(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 1 + s.below(30);
    // A permuted diagonal and random entries: the diagonal may be empty.
    auto list = entries(s, n, n, 2 * n);
    const std::size_t shift = s.below(n);
    for (std::size_t i = 0; i < n; ++i) {
        list.push_back({i, (i + shift) % n, 13});
    }
    const auto a = assemble_rows(n, n, list);
    const auto order = bandwidth_order(*a);
    auto sorted = *order;
    std::ranges::sort(sorted);
    if (!std::ranges::equal(sorted, std::views::iota(std::size_t{0}, n))) {
        return "not a permutation";
    }
    const Vector x = vector(s, n);
    const auto b = apply_rows(*a, x);
    if (!b) { return "apply_rows gives an error"; }
    const auto lu = SparseLu::factorize(*a);
    if (!lu) {
        return holds(lu.transform([](const SparseLu&) { return true; }) == std::unexpected(MathError::division_by_zero), "the error");
    }
    const auto found = lu->solve(*b);
    const auto refined = solve_sparse(*a, *b);
    if (!found || !refined) {
        return refined.error_or(MathError::not_converged) == MathError::not_converged ? fuzz::skip() : fuzz::Verdict{"no solution"};
    }
    const auto back = apply_rows(*a, *refined);
    if (!back) { return "apply_rows gives an error"; }
    if (distance(*back, *b) > 1e-9 * (1 + std::ranges::max(*refined)) || lu->nonzeros() < n) {
        return "the residual";
    }
    // A matrix with a zero column is singular.
    std::ranges::for_each(list, [](MatrixEntry& e) { e.value = e.column == 0 ? 0 : e.value; });
    return assemble_rows(n, n, list).transform([&](const auto& value) -> fuzz::Verdict { return holds(!SparseLu::factorize(value) && !lu->solve(Vector(n + 1)) && !SparseLu::factorize(*a, 0), "singular"); }).value_or(fuzz::Verdict{"assemble_rows gives an error"});
}
auto preconditioners(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 2 + s.below(30);
    const bool symmetric = s.chance(0.5);
    const auto a = dominant(s, n, symmetric);
    const Vector x = vector(s, n);
    const auto b = apply_rows(a, x);
    if (!b) { return "apply_rows gives an error"; }
    const double omega = 0.2 + static_cast<double>(s.below(8)) / 5;
    const auto amg = Multigrid::algebraic(a, {.before = 1 + s.below(2), .after = 1 + s.below(2), .recursion = 1 + s.below(2), .coarsest = 3});
    const std::array<Result<MatVec>, 4> list{jacobi_preconditioner(a), ssor_preconditioner(a, omega), ilu0_preconditioner(a),
                                             amg.transform([](const Multigrid& m) { return m.preconditioner(); })};
    for (const auto& m : list) {
        if (!m) {
            return "no preconditioner";
        }
        for (const auto& r : {preconditioned_gmres(a, *b, *m, 1e-10, 500), preconditioned_bicgstab(a, *b, *m, 1e-10, 500)}) {
            if (!r || (r->converged && distance(r->x, x) > 1e-6)) {
                return "a wrong solution";
            }
        }
        const auto preconditioned_gmres_result = preconditioned_gmres(a, *b, *m, 1e-10, 500);
        if (!preconditioned_gmres_result) { return "preconditioned_gmres gives an error"; }
        if (!preconditioned_gmres_result->converged) {
            return "GMRES";
        }
        // Linear, and symmetric with a.
        const Vector u = vector(s, n);
        const Vector v = vector(s, n);
        Vector mu(n);
        Vector mv(n);
        if (!m) { return "m is an error"; }
        const MatVec& approximate = *m;
        approximate(u, mu);
        approximate(v, mv);
        if (&m == &list.back() || !symmetric) {
            continue;
        }
        if (std::abs(dot(mu, v) - dot(mv, u)) > 1e-10 * (1 + std::abs(dot(mu, v)))) {
            return "not symmetric";
        }
        // Conjugate gradients end after n steps, up to rounding.
        const auto cg = preconditioned_cg(a, *b, *m, 1e-10, 2 * n + 5);
        if (!cg || !cg->converged || distance(cg->x, x) > 1e-6) {
            return "conjugate gradients";
        }
    }
    return fuzz::pass();
}
auto operators(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 1 + s.below(9);
    const auto a = assemble_rows(n, n, entries(s, n, n, 15));
    const Vector x = vector(s, n);
    Vector y(n);
    const auto f = as_matvec(*a);
    if (!f) { return "as_matvec gives an error"; }
    std::invoke(*f, x, y);
    return holds(y == apply_rows(*a, x) && !as_matvec(SparseRows{}), "the operator");
}
// Cycles converge on a grid Laplacian with a random reaction term, and a symmetric cycle is symmetric.
auto cycles(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 10 + s.below(150);
    std::vector<MatrixEntry> list;
    for (std::size_t i = 0; i < n; ++i) {
        list.push_back({i, i, 2 + 0.1 * static_cast<double>(s.below(3))});
        if (i > 0) {
            list.push_back({i, i - 1, -1});
            list.push_back({i - 1, i, -1});
        }
    }
    const auto a = assemble_rows(n, n, list);
    const std::size_t sweeps = 1 + s.below(2);
    const auto m = Multigrid::algebraic(*a, {.before = sweeps, .after = sweeps, .recursion = 1 + s.below(2), .coarsest = 5});
    if (!m || m->levels() < 2 || !(m->operator_complexity() >= 1)) {
        return "no levels";
    }
    const Vector u = vector(s, n);
    const Vector v = vector(s, n);
    const auto cu = m->cycle(u);
    const auto cv = m->cycle(v);
    if (!cu || !cv || std::abs(dot(*cu, v) - dot(*cv, u)) > 1e-9 * (1 + std::sqrt(dot(*cu, *cu) * dot(v, v)))) {
        return "a cycle is not symmetric";
    }
    const auto b = apply_rows(*a, u);
    if (!b) { return "apply_rows gives an error"; }
    const auto x = solve_multigrid(*a, *m, *b, 1e-10, 45);
    // On the pattern of a line the incomplete factorization is exact.
    Vector exact(n);
    const auto incomplete = ilu0_preconditioner(*a);
    if (!incomplete) { return "ilu0_preconditioner gives an error"; }
    std::invoke(*incomplete, *b, exact);
    if (distance(exact, u) > 1e-8) {
        return "ILU(0)";
    }
    return holds(x && x->converged && distance(x->x, u) < 1e-4 && !m->cycle(Vector(n + 1)), "multigrid");
}
auto hostile(double value, std::int64_t column, double tolerance) -> fuzz::Verdict {
    const auto c = static_cast<std::size_t>(column);
    const SparseRows a{.rows = {{{0, value}, {c, 1.0}}, {{1, value}}}};
    const Vector b{1.0, value};
    const MatVec same = [](std::span<const double> x, std::span<double> y) { std::ranges::copy(x, y.begin()); };
    const auto finite = [](const auto& r) { return !r || std::ranges::all_of(*r, [](double v) { return std::isfinite(v); }); };
    const auto fine = [&](const Result<IterativeResult>& r) { return !r || (std::ranges::all_of(r->x, [](double v) { return std::isfinite(v); })); };
    const bool bad = c != 1 || !std::isfinite(value);
    return holds(finite(apply_rows(a, b)) && finite(solve_sparse(a, b)) && fine(preconditioned_cg(a, b, same, tolerance, 20)) &&
                     fine(preconditioned_gmres(a, b, same, tolerance, 20)) && fine(preconditioned_bicgstab(a, b, same, tolerance, 20)) &&
                     (!bad || (!apply_rows(a, b) && !transpose_rows(a, 2) && !as_matvec(a) && !bandwidth_order(a) && !solve_sparse(a, b) && !jacobi_preconditioner(a) &&
                               !ssor_preconditioner(a) && !ilu0_preconditioner(a) && !Multigrid::algebraic(a) && !multiply_rows(a, a, 2) && !add_rows(1, a, 1, a, 2))),
                 "a malformed matrix");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto doubles = fuzz::Arbitrary<double>::make();
    return fuzz::Suite("fuzz: nimblecas.sparse_solvers", 60)
        .function("assemble_rows", products, seeds)
        .function("apply_rows", products, seeds)
        .function("transpose_rows", products, seeds)
        .function("multiply_rows", products, seeds)
        .function("add_rows", products, seeds)
        .function("as_matvec", operators, seeds)
        .function("bandwidth_order", direct, seeds)
        .function("factorize", direct, seeds)
        .function("solve", direct, seeds)
        .function("nonzeros", direct, seeds)
        .function("solve_sparse", direct, seeds)
        .function("jacobi_preconditioner", preconditioners, seeds)
        .function("ssor_preconditioner", preconditioners, seeds)
        .function("ilu0_preconditioner", preconditioners, seeds)
        .function("preconditioned_cg", preconditioners, seeds)
        .function("preconditioned_gmres", preconditioners, seeds)
        .function("preconditioned_bicgstab", preconditioners, seeds)
        .function("make", cycles, seeds)
        .function("algebraic", cycles, seeds)
        .function("levels", cycles, seeds)
        .function("operator_complexity", cycles, seeds)
        .function("cycle", cycles, seeds)
        .function("preconditioner", preconditioners, seeds)
        .function("solve_multigrid", cycles, seeds)
        .law("any matrix", hostile, doubles, fuzz::integers(-1, 3), doubles)
        .run();
}
