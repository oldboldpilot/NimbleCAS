// Fuzz tests for nimblecas.wide_tridiagonal (Code Policy Rule 76). The laws: the residual of an eigenpair, the
// trace, the count of the eigenvalues on both sides, and the variational bounds.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.wide_tridiagonal;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Rows = std::vector<std::vector<double>>;

// Rows (below, diagonal, above); with `real` the products of the couplings are made positive or 0.
auto matrix(const Rows& rows, bool real) -> WideTridiagonal {
    WideTridiagonal out;
    double last = 0.0;
    for (const auto& row : rows) {
        const double below = row.front();
        out.below.emplace_back(real && below * last < 0.0 ? -below : below);
        out.diagonal.emplace_back(row.at(1));
        out.above.emplace_back(row.back());
        last = row.back();
    }
    return out;
}
auto size_of(const WideTridiagonal& t) -> std::int64_t {
    const auto largest = [](const std::vector<WideReal>& v) { return std::ranges::max(v | std::views::transform([](const WideReal& x) { return x.exponent(); })); };
    return std::max({largest(t.below), largest(t.diagonal), largest(t.above), std::int64_t{0}});
}
auto residual_is_small(const WideTridiagonal& t, const WideEigenpair& pair) -> bool {
    WideReal before;
    std::vector<WideReal> after = pair.vector | std::views::drop(1) | std::ranges::to<std::vector>();
    after.push_back(WideReal{});
    for (const auto& [b, d, a, x, next] : std::views::zip(t.below, t.diagonal, t.above, pair.vector, after)) {
        const WideReal rest = b * before + (d - pair.value) * x + a * next;
        if (!rest.is_zero() && rest.exponent() > size_of(t) - 420) {
            return false;
        }
        before = x;
    }
    return true;
}

auto eigenpairs(const Rows& rows) -> fuzz::Verdict {
    const WideTridiagonal t = matrix(rows, true);
    WideReal sum = -std::ranges::fold_left(t.diagonal, WideReal{}, std::plus{});
    for (const std::size_t k : std::views::iota(0uz, rows.size())) {
        const auto pair = tridiagonal_eigenpair(t, k);
        if (!pair) {
            // Eigenvalues that are equal, or nearly so, cannot be separated.
            return pair.error_or(MathError::overflow) == MathError::not_implemented ? fuzz::skip() : fuzz::Verdict{"an error"};
        }
        if (!residual_is_small(t, *pair)) {
            return fuzz::Verdict{std::format("the residual of eigenvalue {}", k)};
        }
        const WideReal margin = WideReal{1.0}.scaled(size_of(t) - 430);
        if (tridiagonal_count_below(t, pair->value - margin) != k || tridiagonal_count_below(t, pair->value + margin) != k + 1) {
            return fuzz::Verdict{"the count at an eigenvalue"};
        }
        sum += pair->value;
    }
    return sum.is_zero() || sum.exponent() < size_of(t) - 420 ? fuzz::pass() : fuzz::Verdict{"the trace"};
}
auto counts(const Rows& rows, double x, double y) -> fuzz::Verdict {
    const WideTridiagonal t = matrix(rows, true);
    const auto low = tridiagonal_count_below(t, WideReal{std::min(x, y)});
    const auto high = tridiagonal_count_below(t, WideReal{std::max(x, y)});
    if (!low || !high || *low > *high || *high > rows.size()) {
        return fuzz::Verdict{"not monotone"};
    }
    // The smallest eigenvalue is not above the smallest diagonal element.
    const double least = std::ranges::min(rows | std::views::transform([](const auto& r) { return r.at(1); }));
    return tridiagonal_count_below(t, WideReal{least} + WideReal{1.0}.scaled(-300)).value_or(0) >= 1uz ? fuzz::pass() : fuzz::Verdict{"the variational bound"};
}
auto refined(const Rows& rows, double x) -> fuzz::Verdict {
    const WideTridiagonal t = matrix(rows, false);
    const auto pair = tridiagonal_refined(t, WideReal{x});
    if (!pair) {
        return fuzz::skip();  // no real eigenvalue, or no convergence
    }
    return residual_is_small(t, *pair) ? fuzz::pass() : fuzz::Verdict{"the residual"};
}
// The rows of a leading block that decays into a growing diagonal do not depend on the first size.
auto limit(const Rows& rows, std::int64_t start) -> fuzz::Verdict {
    const auto make = [&](std::size_t n) {
        auto t = matrix(rows, true);
        t.above.back() = WideReal{1.0};
        while (t.diagonal.size() < n) {
            const double k = static_cast<double>(t.diagonal.size());
            t.below.emplace_back(1.0);
            t.above.emplace_back(1.0);
            t.diagonal.emplace_back(100.0 + k * k);
        }
        return t;
    };
    const auto find = [](const WideTridiagonal& t) { return tridiagonal_eigenpair(t, 0); };
    const auto one = tridiagonal_limit(make, find, 10);
    const auto other = tridiagonal_limit(make, find, static_cast<std::size_t>(start));
    if (!one || !other) {
        return fuzz::skip();
    }
    const WideReal gap = one->value - other->value;
    return gap.is_zero() || gap.exponent() < -400 ? fuzz::pass() : fuzz::Verdict{"the limit depends on the start"};
}

}  // namespace

auto main() -> int {
    const auto entry = fuzz::mapped(fuzz::integers(-640, 640), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto rows = fuzz::vectors_of(fuzz::vectors_of(entry, 3, 3), 1, 7);
    return fuzz::Suite("fuzz: nimblecas.wide_tridiagonal", 60)
        .function("tridiagonal_eigenpair", eigenpairs, rows)
        .function("tridiagonal_count_below", counts, rows, entry, entry)
        .function("tridiagonal_refined", refined, rows, entry)
        .function("tridiagonal_limit", limit, rows, fuzz::integers(8, 40))
        .run();
}
