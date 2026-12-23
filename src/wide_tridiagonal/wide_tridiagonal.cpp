// Implementation of nimblecas.wide_tridiagonal.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wide_tridiagonal;

import std;
import nimblecas.core;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

auto valid(const WideTridiagonal& t) -> bool {
    const auto defined = [](const std::vector<WideReal>& v) { return std::ranges::all_of(v, [](const WideReal& x) { return x.defined(); }); };
    return !t.diagonal.empty() && t.below.size() == t.diagonal.size() && t.above.size() == t.diagonal.size() && defined(t.below) && defined(t.diagonal) && defined(t.above);
}

// The scale of the matrix: a bound for all eigenvalues.
auto bound(const WideTridiagonal& t) -> WideReal {
    return std::ranges::fold_left(std::views::zip_transform([](const WideReal& a, const WideReal& b, const WideReal& c) { return a.abs() + b.abs() + c.abs(); }, t.below, t.diagonal, t.above),
                                  WideReal{1.0}, [](const WideReal& m, const WideReal& v) { return m < v ? v : m; });
}

// above_(i-1) below_i, with 0 first.
auto products(const WideTridiagonal& t) -> std::vector<WideReal> {
    std::vector<WideReal> out{WideReal{}};
    out.append_range(std::views::zip_transform([](const WideReal& a, const WideReal& b) { return a * b; }, t.above, t.below | std::views::drop(1)));
    return out;
}

// The pivots of the elimination from the first row of T - x; an exact 0 becomes a number far below rounding.
auto pivots(const auto& diagonal, const auto& product, const WideReal& x, const WideReal& tiny) -> std::vector<WideReal> {
    std::vector<WideReal> out;
    WideReal last{1.0};
    for (const auto& [d, p] : std::views::zip(diagonal, product)) {
        last = d - x - p / last;
        if (last.is_zero()) {
            last = tiny;
        }
        out.push_back(last);
    }
    return out;
}

struct Twisted {
    WideReal correction;  // of the eigenvalue
    std::vector<WideReal> vector;
};

// The solution of (T - x) z = gamma e_j for the row j with the smallest gamma, and the Newton step for gamma(x).
auto twisted(const WideTridiagonal& t, const std::vector<WideReal>& product, const WideReal& x, const WideReal& tiny) -> Twisted {
    const auto down = pivots(t.diagonal, product, x, tiny);
    auto reversed = product | std::views::drop(1) | std::ranges::to<std::vector>();
    reversed.push_back(WideReal{});
    auto up = pivots(t.diagonal | std::views::reverse, reversed | std::views::reverse, x, tiny);
    std::ranges::reverse(up);
    const auto gamma = std::views::zip_transform([&](const WideReal& a, const WideReal& b, const WideReal& d) { return a + b - (d - x); }, down, up, t.diagonal) | std::ranges::to<std::vector>();
    const auto best = std::ranges::min_element(gamma, {}, [](const WideReal& v) { return v.exponent(); });
    const auto row = best - gamma.begin();
    std::vector<WideReal> z(gamma.size());
    const auto at = z.begin() + row;
    *at = WideReal{1.0};
    WideReal right{1.0};
    WideReal left{1.0};
    WideReal sum{1.0};
    // z_(i-1) = -above_(i-1) / down_(i-1) z_i, and the same with below for the left eigenvector.
    for (auto [target, a, b, d] : std::views::zip(z, t.above, t.below | std::views::drop(1), down) | std::views::take(row) | std::views::reverse) {
        right = -(a / d) * right;
        left = -(b / d) * left;
        target = right;
        sum += right * left;
    }
    right = WideReal{1.0};
    left = WideReal{1.0};
    for (auto [target, b, a, u] : std::views::zip(z | std::views::drop(1), t.below | std::views::drop(1), t.above, up | std::views::drop(1)) | std::views::drop(row)) {
        right = -(b / u) * right;
        left = -(a / u) * left;
        target = right;
        sum += right * left;
    }
    return {*best / sum, std::move(z)};
}

auto count(const WideTridiagonal& t, const std::vector<WideReal>& product, const WideReal& x, const WideReal& tiny) -> std::size_t {
    return static_cast<std::size_t>(std::ranges::count_if(pivots(t.diagonal, product, x, tiny), [](const WideReal& p) { return p.negative(); }));
}

auto newton(const WideTridiagonal& t, const std::vector<WideReal>& product, WideReal x, const WideReal& scale) -> Result<WideEigenpair> {
    const WideReal tiny = scale.scaled(-700);
    for (int k = 0; k < 40; ++k) {
        Twisted step = twisted(t, product, x, tiny);
        if (!step.correction.defined()) {
            break;
        }
        x += step.correction;
        if (step.correction.exponent() < scale.exponent() - 470) {
            const auto largest = std::ranges::max(step.vector | std::views::transform([](const WideReal& v) { return v.exponent(); }));
            std::ranges::for_each(step.vector, [&](WideReal& v) { v = v.scaled(1 - largest); });
            return WideEigenpair{x, std::move(step.vector)};
        }
    }
    return make_error<WideEigenpair>(MathError::not_implemented);
}

auto symmetrizable(const std::vector<WideReal>& product) -> bool {
    return std::ranges::none_of(product, [](const WideReal& p) { return !p.is_zero() && p.negative(); });
}

// The eigenvalue in double precision by bisection, unless the numbers are out of its range.
auto approximate(const WideTridiagonal& t, const std::vector<WideReal>& product, std::size_t index) -> std::optional<double> {
    const double scale = bound(t).to_double();
    if (!(scale < 1e100)) {
        return std::nullopt;
    }
    const auto rows = std::views::zip_transform([](const WideReal& d, const WideReal& p) { return std::pair{d.to_double(), p.to_double()}; }, t.diagonal, product) | std::ranges::to<std::vector>();
    const auto below = [&](double x) {
        double pivot = 1.0;
        std::size_t negative = 0;
        for (const auto& [d, p] : rows) {
            pivot = d - x - p / pivot;
            if (std::abs(pivot) < 1e-30 * scale) {
                pivot = 1e-30 * scale;
            }
            negative += pivot < 0.0 ? 1 : 0;
        }
        return negative;
    };
    double low = -2.0 * scale;
    double high = 2.0 * scale;
    for (int k = 0; k < 50; ++k) {
        const double middle = 0.5 * (low + high);
        (below(middle) > index ? high : low) = middle;
    }
    return 0.5 * (low + high);
}

}  // namespace

auto tridiagonal_count_below(const WideTridiagonal& t, const WideReal& x) -> Result<std::size_t> {
    if (!valid(t) || !x.defined()) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    const auto product = products(t);
    if (!symmetrizable(product)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    return count(t, product, x, bound(t).scaled(-700));
}

auto tridiagonal_refined(const WideTridiagonal& t, const WideReal& approximation) -> Result<WideEigenpair> {
    if (!valid(t) || !approximation.defined()) {
        return make_error<WideEigenpair>(MathError::domain_error);
    }
    return newton(t, products(t), approximation, bound(t));
}

auto tridiagonal_eigenpair(const WideTridiagonal& t, std::size_t index) -> Result<WideEigenpair> {
    if (!valid(t) || index >= t.diagonal.size()) {
        return make_error<WideEigenpair>(MathError::domain_error);
    }
    const auto product = products(t);
    if (!symmetrizable(product)) {
        return make_error<WideEigenpair>(MathError::domain_error);
    }
    const WideReal scale = bound(t);
    const WideReal tiny = scale.scaled(-700);
    WideReal low = -scale.scaled(1);
    WideReal high = scale.scaled(1);
    if (const auto start = approximate(t, product, index)) {
        // The interval of the double computation is used only when the exact counts confirm it.
        const WideReal width = scale.scaled(-36);
        const WideReal below = WideReal{*start} - width;
        const WideReal above = WideReal{*start} + width;
        if (count(t, product, below, tiny) <= index && count(t, product, above, tiny) > index) {
            low = below;
            high = above;
        }
    }
    // Newton's iteration from the middle of a short interval, unless it runs to a neighbour.
    constexpr int kRounds = 20;
    constexpr int kHalvings = 20;
    for (int round = 0; round < kRounds; ++round) {
        for (int k = 0; k < kHalvings; ++k) {
            const WideReal middle = (low + high).scaled(-1);
            (count(t, product, middle, tiny) > index ? high : low) = middle;
        }
        auto pair = newton(t, product, (low + high).scaled(-1), scale);
        const WideReal margin = scale.scaled(-440);
        if (pair && count(t, product, pair->value - margin, tiny) == index && count(t, product, pair->value + margin, tiny) == index + 1) {
            return pair;
        }
    }
    return make_error<WideEigenpair>(MathError::not_implemented);
}

}  // namespace nimblecas
