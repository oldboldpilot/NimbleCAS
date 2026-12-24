// The implementation of nimblecas.dde.
// @author Olumuyiwa Oluwasanmi

module nimblecas.dde;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.powerseries;

namespace nimblecas {

auto evaluate_series(const PowerSeries& series, const Rational& s) -> Result<Rational> {
    const auto coeffs = series.coefficients();  // index i is c_i; at least one entry
    // Horner from the top: acc = c_{N-1}; acc = acc*s + c_i down to c_0.
    Rational acc = coeffs.back();
    std::size_t i = coeffs.size() - 1;
    return try_repeat([&] { return i-- > 0; }, [&]() -> Result<void> {
        return acc.multiply(s).and_then([&](const auto& scaled) { return scaled.add(coeffs[i]); }).transform(assign_to(acc));
    }).and_then([&]() -> Result<Rational> { return std::move(acc); });
}

namespace {

// The most num_intervals * order^3 that is attempted: `order` sweeps on each interval, each a
// product of series of that order.
constexpr std::size_t kMaxWork = std::size_t{1} << 24;
// The most pieces kept, whatever their order.
constexpr std::size_t kMaxIntervals = 100'000;

// Solve one interval's IVP u'(s) = f(u, u_delayed, s), u(0) = ic, by the graded Picard
// fixed point u = ic + L^{-1}[f(u, u_delayed, s)]. Each iteration resolves one further
// coefficient (integration lifts the settled degree by one), so `order` sweeps suffice for
// all `order` coefficients. Exact for polynomial/rational f.
auto solve_interval(const DdeOperator& f, const PowerSeries& u_delayed, const Rational& ic,
                    const PowerSeries& s, std::size_t order) -> Result<PowerSeries> {
    return PowerSeries::constant(ic, order).and_then([&](const auto& ic_series) -> Result<PowerSeries> {
        PowerSeries u = ic_series;  // zeroth guess: the constant initial value
        return try_for_each(std::views::iota(0UZ, order), [&](std::size_t iter) -> Result<void> {
            // u'(s) = f(u, u_delayed, s)
            return f(u, u_delayed, s).and_then([&](const auto& rhs) -> Result<void> {
                if (rhs.order() != order) {
                    return make_error<void>(MathError::domain_error);  // f must preserve order
                }
                // L^{-1}: zero constant of integration
                return rhs.integrate().and_then([&](const auto& integ) {
                    // reinstate u(0) = ic
                    return ic_series.add(integ);
                }).transform(assign_to(u));
            });
        }).and_then([&]() -> Result<PowerSeries> { return std::move(u); });
    });
}

}  // namespace

auto solve_method_of_steps(const DdeOperator& f, const PowerSeries& history_on_first_interval,
                           Rational tau, std::size_t num_intervals, std::size_t order)
    -> Result<DdeSolution> {
    if (!f || order == 0 || num_intervals == 0 || tau.numerator() <= 0) {
        return make_error<DdeSolution>(MathError::domain_error);
    }

    // Divided, not multiplied, so that no count wraps.
    if (num_intervals > kMaxIntervals || order > kMaxWork / order / order || num_intervals > kMaxWork / (order * order * order)) {
        return make_error<DdeSolution>(MathError::not_implemented);
    }

    // The local variable s = t - k*tau, shared by every interval at the working order.
    return PowerSeries::variable(order).and_then([&](const PowerSeries& s) {
        // Normalise the history to the working order; it is the "piece -1" that seeds both the
        // interval-0 delayed term and the interval-0 initial value.
        return PowerSeries::from_coeffs(history_on_first_interval.coefficients() | std::ranges::to<std::vector>(), order).and_then([&](PowerSeries prev) {
            return try_transform(std::views::iota(0UZ, num_intervals), [&](std::size_t) {
                // Continuity: u(0) on this interval = previous piece at its right endpoint s = tau.
                return evaluate_series(prev, tau).and_then([&](const Rational& ic) {
                    // The delayed term in local s is exactly the previous piece read at the same s.
                    return solve_interval(f, prev, ic, s, order);
                }).transform([&](PowerSeries piece) { return prev = std::move(piece); });
            });
        });
    }).transform([&](std::vector<PowerSeries> pieces) { return DdeSolution{.pieces = std::move(pieces), .tau = tau}; });
}

auto evaluate(const DdeSolution& sol, const Rational& t) -> Result<Rational> {
    if (sol.pieces.empty() || sol.tau.numerator() <= 0) {
        return make_error<Rational>(MathError::domain_error);
    }
    // Interval index k = floor(t / tau), computed exactly over Q.
    // tau != 0, so this cannot divide by zero
    return t.divide(sol.tau).and_then([&](const auto& q) -> Result<Rational> {
        const std::int64_t n = q.numerator();
        const std::int64_t d = q.denominator();  // canonical: d > 0
        std::int64_t k = n / d;
        const std::int64_t rem = n % d;
        if (rem != 0 && n < 0) {
            --k;  // floor division for negative t
        }
        const auto size = static_cast<std::int64_t>(sol.pieces.size());

        std::size_t idx = 0;
        Rational s;  // 0
        if (k < 0) {
            return make_error<Rational>(MathError::domain_error);  // before the solved range
        }
        const auto branch = [&]() -> Result<void> {
            if (k >= size) {
                // Only the exact right endpoint t = size*tau is admissible: last piece at s = tau.
                if (k == size && rem == 0) {
                    idx = sol.pieces.size() - 1;
                    s = sol.tau;
                } else {
                    return make_error<void>(MathError::domain_error);  // beyond the solved range
                }
            } else {
                idx = static_cast<std::size_t>(k);
                // Local coordinate s = t - k*tau.
                return Rational::from_int(k).multiply(sol.tau).and_then([&](const auto& shift) { return t.subtract(shift); }).transform(assign_to(s));
            }
            return {};
        };
        return branch().and_then([&]() -> Result<Rational> { return evaluate_series(sol.pieces[idx], s); });
    });
}

}  // namespace nimblecas
