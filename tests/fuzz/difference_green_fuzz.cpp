// Fuzz tests for nimblecas.difference_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Random equations of the orders 1 to 4 with random conditions: the Green function and the responses are put into the equation and into the conditions, the solution is their sum, and
// the closed form of the impulse is the Green function for initial values, all exact.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.difference_green;
import nimblecas.fuzz;
import nimblecas.railway;
import nimblecas.rsolve;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Row = std::vector<BigRational>;

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto small(fuzz::Source& s) -> BigRational { return whole(static_cast<std::int64_t>(s.below(9)) - 4).divide(whole(1 + static_cast<std::int64_t>(s.below(3)))).value_or(BigRational{}); }
auto nonzero(fuzz::Source& s) -> BigRational {
    const BigRational v = small(s);
    return v.is_zero() ? whole(1) : v;
}
auto many(fuzz::Source& s, std::size_t n) -> Row {
    Row out;
    while (out.size() < n) {
        out.push_back(small(s));
    }
    return out;
}

auto random_problem(fuzz::Source& s) -> DifferenceProblem {
    const std::size_t order = 1 + s.below(4);
    const std::size_t count = 1 + s.below(8);
    DifferenceProblem p{.order = order, .rows = {}, .conditions = {}};
    for ([[maybe_unused]] const std::size_t n : std::views::iota(std::size_t{0}, count)) {
        Row row = many(s, order);
        row.push_back(nonzero(s));
        p.rows.push_back(std::move(row));
    }
    for (const std::size_t j : std::views::iota(std::size_t{0}, order)) {
        // Each condition has one place of its own, and some others.
        auto& condition = p.conditions.emplace_back();
        condition.emplace_back(s.below(2) == 0 ? j : count + j, nonzero(s));
        const std::uint64_t more = s.below(3);
        for ([[maybe_unused]] const std::uint64_t i : std::views::iota(std::uint64_t{0}, more)) {
            const std::size_t place = s.below(count + order);
            condition.emplace_back(place, small(s));
        }
    }
    return p;
}
auto applied(const DifferenceProblem& p, const Row& u) -> Row {
    Row out;
    for (const auto& [n, row] : std::views::enumerate(p.rows)) {
        out.push_back(std::ranges::fold_left(std::views::zip(row, u | std::views::drop(n)), BigRational{}, [](const BigRational& sum, const auto& c) { return sum.add(std::get<0>(c).multiply(std::get<1>(c))); }));
    }
    return out;
}
auto conditions_of(const DifferenceProblem& p, const Row& u) -> Row {
    Row out;
    for (const auto& condition : p.conditions) {
        out.push_back(std::ranges::fold_left(condition, BigRational{}, [&](const BigRational& sum, const auto& c) { return sum.add(c.second.multiply(u[c.first])); }));
    }
    return out;
}
auto column(const std::vector<Row>& m, std::size_t j) -> Row {
    return m | std::views::transform([&](const Row& row) { return row[j]; }) | std::ranges::to<Row>();
}
auto unit(std::size_t n, std::size_t j) -> Row {
    Row out(n);
    if (j < n) {
        out[j] = whole(1);
    }
    return out;
}

auto put_in(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const DifferenceProblem p = random_problem(s);
    const std::size_t count = p.rows.size();
    const Row f = many(s, count);
    const Row values = many(s, p.order);
    const auto g = difference_green(p);
    if (g.transform([](const DifferenceGreen&) { return true; }) == std::unexpected(MathError::domain_error)) {
        return fuzz::skip();  // the conditions do not determine the solution
    }
    return zip_results(g, solve_difference(p, f, values))
        .transform(unpacked([&](const DifferenceGreen& green, const Row& u) {
            const bool sources = std::ranges::all_of(std::views::iota(std::size_t{0}, count), [&](std::size_t j) { return applied(p, column(green.green, j)) == unit(count, j) && conditions_of(p, column(green.green, j)) == Row(p.order); });
            const bool responses = std::ranges::all_of(std::views::iota(std::size_t{0}, p.order), [&](std::size_t j) { return applied(p, column(green.responses, j)) == Row(count) && conditions_of(p, column(green.responses, j)) == unit(p.order, j); });
            return verdict(sources && responses && applied(p, u) == f && conditions_of(p, u) == values, std::format("sources {}, responses {}", sources, responses));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

auto impulse(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    // Roots that are whole numbers from -2 to 2, times a factor.
    const std::size_t order = 1 + s.below(3);
    Row c{nonzero(s)};
    for ([[maybe_unused]] const std::size_t i : std::views::iota(std::size_t{0}, order)) {
        const BigRational root = whole(static_cast<std::int64_t>(s.below(5)) - 2);
        Row next(c.size() + 1);
        for (const auto& [k, v] : std::views::enumerate(c)) {
            const auto low = static_cast<std::size_t>(k);
            next[low] = next[low].subtract(root.multiply(v));
            next.at(low + 1) = next.at(low + 1).add(v);
        }
        c = std::move(next);
    }
    constexpr std::size_t kRows = 8;
    return zip_results(difference_impulse(c), constant_difference(c, kRows, order).and_then(difference_green))
        .and_then(unpacked([&](const ClosedForm& b, const DifferenceGreen& g) {
            const std::size_t source = 0;
            return try_for_each(std::views::iota(static_cast<std::size_t>(std::max<std::int64_t>(1, b.valid_from + 1)), kRows + order), [&](std::size_t n) -> Result<void> {
                return b.value(static_cast<std::int64_t>(n) - 1).and_then([&](const BigRational& v) { return v == g.green[n][source] ? Result<void>{} : std::unexpected(MathError::undefined_value); });
            });
        }))
        .transform([] { return fuzz::pass(); })
        .value_or(fuzz::Verdict{"the closed form is not the Green function"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto numbers = fuzz::integers(-3, 3);
    const auto counts = fuzz::integers(0, 12);
    const auto problem = [](std::int64_t a, std::int64_t b, std::int64_t rows) { return constant_difference({whole(a), whole(b), whole(1)}, static_cast<std::size_t>(rows), 1); };
    return fuzz::Suite("nimblecas.difference_green", 40)
        .function("constant_difference", [=](std::int64_t a, std::int64_t b, std::int64_t rows) { return problem(a, b, rows).transform([](const DifferenceProblem& p) { return p.rows.size(); }); }, numbers, numbers, counts)
        .function("difference_green", [=](std::int64_t a, std::int64_t b, std::int64_t rows) { return problem(a, b, rows).and_then(difference_green).transform([](const DifferenceGreen& g) { return g.green; }); }, numbers, numbers, counts)
        .function("solve_difference", [=](std::int64_t a, std::int64_t b, std::int64_t rows) { return problem(a, b, rows).and_then([&](const DifferenceProblem& p) { return solve_difference(p, Row(static_cast<std::size_t>(rows), whole(a)), {whole(1), whole(b)}); }); }, numbers, numbers, counts)
        .function("difference_impulse", [=](std::int64_t a, std::int64_t b, std::int64_t c) { return difference_impulse({whole(a), whole(b), whole(c)}).and_then([](const ClosedForm& f) { return f.value(7); }); }, numbers, numbers, numbers)
        .law("put_in", put_in, seeds)
        .law("impulse", impulse, seeds)
        .run();
}
