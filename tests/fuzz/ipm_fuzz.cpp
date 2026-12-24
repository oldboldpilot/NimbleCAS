// Fuzz tests for nimblecas.ipm.
// @author Olumuyiwa Oluwasanmi
//
// The oracles are the exact rational simplex of nimblecas.lp and duality: a problem built from
// a feasible point and a feasible dual has its optimum between their values.

import std;
import nimblecas.core;
import nimblecas.ipm;
import nimblecas.lp;
import nimblecas.ratpoly.rational;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Matrix = std::vector<std::vector<double>>;

struct Problem {
    Matrix a;
    std::vector<double> b;
    std::vector<double> c;
};

[[nodiscard]] auto pick(const Ints& v, std::size_t i) -> std::int64_t {
    return v.empty() ? 0 : v.at(i % v.size());
}

[[nodiscard]] auto near(double a, double b) -> bool {
    return std::abs(a - b) <= 1e-6 * (1.0 + std::max(std::abs(a), std::abs(b)));
}

// max c . x subject to R x <= b, x >= 0, against the same problem with slack columns.
auto simplex(const Ints& v, std::int64_t rows, std::int64_t cols) -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(rows);
    const auto n = static_cast<std::size_t>(cols);
    const auto whole = [](std::int64_t x) { return Rational::from_int(x); };
    std::vector<std::vector<Rational>> r;
    std::vector<Rational> rb;
    std::vector<Rational> rc;
    Problem p;
    std::size_t k = 0;
    for (std::size_t i = 0; i < m; ++i) {
        std::vector<Rational> exact;
        std::vector<double> row;
        for (std::size_t j = 0; j < n; ++j) {
            const std::int64_t x = pick(v, k++) % 5;
            exact.push_back(whole(x));
            row.push_back(static_cast<double>(x));
        }
        for (std::size_t j = 0; j < m; ++j) {
            row.push_back(i == j ? 1.0 : 0.0);
        }
        const std::int64_t bound = std::abs(pick(v, k++)) % 8;
        r.push_back(exact);
        rb.push_back(whole(bound));
        p.a.push_back(row);
        p.b.push_back(static_cast<double>(bound));
    }
    for (std::size_t j = 0; j < n; ++j) {
        const std::int64_t x = pick(v, k++) % 5;
        rc.push_back(whole(x));
        p.c.push_back(-static_cast<double>(x));
    }
    p.c.resize(n + m, 0.0);

    const auto want = maximize(r, rb, rc);
    const auto got = solve_ipm(p.a, p.b, p.c);
    if (!want) {
        return fuzz::skip();
    }
    if (!got) {
        return "no answer";
    }
    if (want->status == LpStatus::unbounded) {
        return got->status == IpmStatus::unbounded ? fuzz::pass()
                                                   : fuzz::Verdict{"missed an unbounded one"};
    }
    const double best = static_cast<double>(want->value.numerator()) /
                        static_cast<double>(want->value.denominator());
    if (got->status != IpmStatus::optimal) {
        return "optimum " + std::to_string(best) + " reported as no optimum";
    }
    return near(-got->objective, best)
               ? fuzz::pass()
               : fuzz::Verdict{"value " + std::to_string(-got->objective) + " for " +
                               std::to_string(best)};
}

// b = A x0 with x0 >= 0 and c = A^T y0 + s0 with s0 >= 0, at any size of the right side.
auto duality(const Ints& v, std::int64_t rows, std::int64_t cols, std::int64_t shift)
    -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(rows);
    const auto n = static_cast<std::size_t>(cols);
    const double size = std::pow(10.0, static_cast<double>(shift));
    std::size_t k = 0;
    Problem p{{}, {}, std::vector<double>(n, 0.0)};
    std::vector<double> x0;
    std::vector<double> y0;
    for (std::size_t j = 0; j < n; ++j) {
        x0.push_back(static_cast<double>(std::abs(pick(v, k++)) % 4) * size);
        p.c.at(j) = static_cast<double>(std::abs(pick(v, k++)) % 4);
    }
    double upper = 0.0;
    double lower = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
        std::vector<double> row;
        double bi = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            row.push_back(static_cast<double>(pick(v, k++) % 4));
            bi += row.back() * x0.at(j);
        }
        y0.push_back(static_cast<double>(pick(v, k++) % 3));
        for (std::size_t j = 0; j < n; ++j) {
            p.c.at(j) += row.at(j) * y0.back();
        }
        lower += bi * y0.back();
        p.a.push_back(row);
        p.b.push_back(bi);
    }
    for (std::size_t j = 0; j < n; ++j) {
        upper += p.c.at(j) * x0.at(j);
    }
    const auto got = solve_ipm(p.a, p.b, p.c);
    if (!got) {
        return got == std::unexpected(MathError::not_implemented) ? fuzz::skip()
                                                        : fuzz::Verdict{"refused"};
    }
    if (got->status != IpmStatus::optimal) {
        return got->status == IpmStatus::infeasible ? "called a feasible one infeasible"
                                                    : "called a bounded one unbounded";
    }
    const double slack = 1e-6 * (size + std::abs(upper) + std::abs(lower));
    if (got->objective > upper + slack || got->objective < lower - slack) {
        return "objective outside the duality bounds";
    }
    for (std::size_t i = 0; i < m; ++i) {
        double ax = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            ax += p.a.at(i).at(j) * got->x.at(j);
        }
        if (std::abs(ax - p.b.at(i)) > 1e-6 * (size + std::abs(p.b.at(i)))) {
            return "x does not satisfy a constraint";
        }
    }
    return std::ranges::all_of(got->x, [](double x) { return x > 0.0; })
               ? fuzz::pass()
               : fuzz::Verdict{"x is not positive"};
}

// A row without a negative entry and a negative right side has no solution, at any cost.
auto no_solution(const Ints& v, std::int64_t cols) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(cols);
    std::vector<double> row;
    std::vector<double> c;
    for (std::size_t j = 0; j < n; ++j) {
        row.push_back(static_cast<double>(std::abs(pick(v, j)) % 4));
        c.push_back(static_cast<double>(pick(v, j + n) % 4));
    }
    const double b = -static_cast<double>(1 + std::abs(pick(v, 2 * n)) % 5);
    const auto got = solve_ipm({row}, {b}, c);
    if (!got) {
        return got == std::unexpected(MathError::not_implemented) ? fuzz::skip()
                                                        : fuzz::Verdict{"refused"};
    }
    return got->status == IpmStatus::infeasible ? fuzz::pass()
                                                : fuzz::Verdict{"missed infeasibility"};
}

}  // namespace

auto main() -> int {
    const auto ints = fuzz::vectors_of(fuzz::integers(-20, 20), 1, 40);
    const auto rows = fuzz::integers(1, 3);
    const auto cols = fuzz::integers(1, 4);
    const auto shifts = fuzz::integers(0, 6);
    const auto entries = fuzz::vectors_of(
        fuzz::one_of(std::vector<double>{0.0, 1.0, -1.0, 2.0, 1e-9, 1e9, 1e300,
                                         std::numeric_limits<double>::infinity()}),
        0, 4);
    const auto matrices = fuzz::vectors_of(entries, 0, 3);
    // Well shaped with few values, or anything at all.
    const auto systems = fuzz::mapped(
        fuzz::vectors_of(fuzz::integers(-3, 3), 9, 9), [](const Ints& v) {
            Problem p{{}, {}, {}};
            std::size_t k = 0;
            for (int i = 0; i < 2; ++i) {
                std::vector<double> row;
                for (int j = 0; j < 3; ++j) {
                    row.push_back(static_cast<double>(std::abs(v.at(k++ % 9))));
                }
                p.a.push_back(row);
                p.b.push_back(static_cast<double>(v.at(k++ % 9)));
            }
            p.c = {static_cast<double>(v.at(8)), 1.0, static_cast<double>(v.at(0))};
            return std::tuple{p.a, p.b, p.c};
        });
    const auto shown = [](const Matrix& a, const std::vector<double>& b,
                          const std::vector<double>& c) {
        return solve_ipm(a, b, c).transform([](const IpmSolution& s) {
            return std::tuple{static_cast<int>(s.status), s.objective, s.x, s.y};
        });
    };

    return fuzz::Suite("fuzz: nimblecas.ipm", 300)
        .function("solve_ipm",
                  [shown](const std::tuple<Matrix, std::vector<double>, std::vector<double>>& p,
                          const Matrix& a, const std::vector<double>& b, bool raw) {
                      return raw ? shown(a, b, b)
                                 : shown(std::get<0>(p), std::get<1>(p), std::get<2>(p));
                  },
                  systems, matrices, entries, fuzz::Arbitrary<bool>::make())
        .law("simplex", simplex, ints, rows, cols)
        .law("duality", duality, ints, rows, cols, shifts)
        .law("no_solution", no_solution, ints, cols)
        .run();
}
