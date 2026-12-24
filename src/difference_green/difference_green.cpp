// NimbleCAS Green functions of linear difference equations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.difference_green;

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.railway;
import nimblecas.rsolve;

namespace nimblecas::green {
namespace {

using Row = std::vector<BigRational>;
constexpr std::size_t kMostUnknowns = 256;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }

// The rows of L, then the conditions.
auto system_of(const DifferenceProblem& p) -> Result<BigMatrix> {
    const std::size_t m = p.order;
    const std::size_t count = p.rows.size();
    const bool good = m >= 1 && m <= 16 && count >= 1 && p.conditions.size() == m && std::ranges::all_of(p.rows, [&](const Row& r) { return r.size() == m + 1; });
    return require(good).and_then([&] { return require(count + m <= kMostUnknowns, MathError::not_implemented); }).and_then([&] {
        const std::size_t unknowns = count + m;
        std::vector<Row> all(unknowns, Row(unknowns));
        for (const auto& [n, row] : std::views::enumerate(p.rows)) {
            std::ranges::copy(row, std::next(all[static_cast<std::size_t>(n)].begin(), n));
        }
        bool inside = true;
        for (auto&& [into, condition] : std::views::zip(all | std::views::drop(count), p.conditions)) {
            for (const auto& [index, weight] : condition) {
                inside = inside && index < unknowns;
                if (inside) {
                    into[index] = into[index].add(weight);
                }
            }
        }
        return require(inside).and_then([&] { return BigMatrix::from_rows(std::move(all)); });
    });
}
auto solved(const DifferenceProblem& p, const std::function<Result<BigMatrix>(std::size_t)>& right) -> Result<BigMatrix> {
    return system_of(p).and_then([&](const BigMatrix& m) { return right(m.rows()).and_then([&](const BigMatrix& b) { return m.solve(b); }); }).transform_error([](MathError e) { return e == MathError::division_by_zero ? MathError::domain_error : e; });
}

}  // namespace

auto constant_difference(std::vector<BigRational> coefficients, std::size_t rows, std::size_t left) -> Result<DifferenceProblem> {
    const std::size_t entries = coefficients.size();
    return require(entries >= 2 && entries <= 17 && rows >= 1 && left < entries).and_then([&] { return require(rows <= kMostUnknowns, MathError::not_implemented); }).transform([&] {
        const std::size_t order = entries - 1;
        DifferenceProblem p{.order = order, .rows = std::vector<Row>(rows, coefficients), .conditions = {}};
        for (const std::size_t j : indices(order)) {
            // The last m - left of the rows + m unknowns come after the first ones.
            const std::size_t index = j < left ? j : rows + j;
            p.conditions.push_back({{index, BigRational::from_int(1)}});
        }
        return p;
    });
}

auto difference_green(const DifferenceProblem& problem) -> Result<DifferenceGreen> {
    return solved(problem, [](std::size_t n) { return Result<BigMatrix>{BigMatrix::identity(n)}; }).transform([&](const BigMatrix& inverse) {
        DifferenceGreen g;
        const std::size_t count = problem.rows.size();
        for (const std::size_t i : indices(inverse.rows())) {
            const auto from = [&](std::size_t first, std::size_t columns) { return std::views::iota(first, first + columns) | std::views::transform([&](std::size_t j) { return inverse.at(i, j); }) | std::ranges::to<Row>(); };
            g.green.push_back(from(0, count));
            g.responses.push_back(from(count, problem.order));
        }
        return g;
    });
}
auto solve_difference(const DifferenceProblem& problem, const std::vector<BigRational>& f, const std::vector<BigRational>& values) -> Result<std::vector<BigRational>> {
    return require(f.size() == problem.rows.size() && values.size() == problem.order).and_then([&] {
        return solved(problem, [&](std::size_t) {
            std::vector<Row> right;
            std::ranges::transform(f, std::back_inserter(right), [](const BigRational& v) { return Row{v}; });
            std::ranges::transform(values, std::back_inserter(right), [](const BigRational& v) { return Row{v}; });
            return BigMatrix::from_rows(std::move(right));
        });
    }).transform([](const BigMatrix& u) { return indices(u.rows()) | std::views::transform([&](std::size_t i) { return u.at(i, 0); }) | std::ranges::to<std::vector>(); });
}

auto difference_impulse(const std::vector<BigRational>& coefficients) -> Result<ClosedForm> {
    return require(coefficients.size() >= 2 && !coefficients.back().is_zero()).and_then([&] {
        const std::size_t order = coefficients.size() - 1;
        // h(n + m) = -(c_(m-1) h(n + m - 1) + .. + c_0 h(n)) / c_m, from h(1) = .. = h(m - 1) = 0 and h(m) = 1 / c_m.
        return try_transform(coefficients | std::views::take(order) | std::views::reverse, [&](const BigRational& c) { return c.negate().divide(coefficients.back()); }).and_then([&](std::vector<BigRational> back) {
            return coefficients.back().reciprocal().and_then([&](const BigRational& last) {
                std::vector<BigRational> initial(order);
                initial.back() = last;
                return solve_linear_recurrence({.coefficients = std::move(back), .initial = std::move(initial), .forcing = {}});
            });
        });
    });
}

}  // namespace nimblecas::green
