// Fuzz tests for nimblecas.rational_null_space (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The vectors solve the equations, are independent, and are as many as columns less the rank of nimblecas.bigmatrix.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.rational_null_space;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

auto null_space(std::uint64_t seed, std::int64_t rows, std::int64_t columns) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto n = static_cast<std::size_t>(columns);
    const double density = s.unit();
    std::vector<std::vector<BigRational>> dense(static_cast<std::size_t>(rows), std::vector<BigRational>(n));
    std::vector<SparseRow> sparse;
    for (auto& row : dense) {
        sparse.emplace_back();
        for (std::size_t j = 0; j < n; ++j) {
            const auto v = static_cast<std::int64_t>(s.below(5)) - 2;
            const auto d = static_cast<std::int64_t>(s.below(3)) + 1;
            if (s.chance(density)) {
                row[j] = BigRational::make(BigInt::from_i64(v), BigInt::from_i64(d)).value_or(BigRational{});
                sparse.back().emplace(j, row[j]);
            }
        }
    }
    const auto rank_of = [](const std::vector<std::vector<BigRational>>& m) {
        return m.empty() ? Result<std::int64_t>{0} : BigMatrix::from_rows(m).transform([](const BigMatrix& b) { return b.rank(); });
    };
    const auto basis = rational_null_space(sparse, n);
    const auto size = basis.transform([](const auto& b) { return static_cast<std::int64_t>(b.size()); });
    if (zip_results(rank_of(dense), size).transform([](const auto& p) { return std::get<0>(p) + std::get<1>(p); }) != columns || basis.and_then(rank_of) != size) {
        return "the dimension";
    }
    const bool solves = basis.transform([&](const auto& vectors) {
        return std::ranges::all_of(vectors, [&](const auto& v) {
            return std::ranges::all_of(dense, [&](const auto& row) {
                BigRational sum;
                for (const auto& [a, b] : std::views::zip(row, v)) {
                    sum = sum.add(a.multiply(b));
                }
                return sum.is_zero();
            });
        });
    }).value_or(false);
    if (!solves) {
        return "a vector outside";
    }
    sparse.push_back({{n, BigRational::from_int(1)}});
    return holds(rational_null_space(sparse, n) == std::unexpected(MathError::domain_error), "a column out of range");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.rational_null_space", 300)
        .function("rational_null_space", null_space, fuzz::Arbitrary<std::uint64_t>::make(), fuzz::integers(1, 9), fuzz::integers(1, 9))
        .run();
}
