// The implementation of nimblecas.umbral.
// @author Olumuyiwa Oluwasanmi

module nimblecas.umbral;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigpowerseries;

namespace nimblecas {

namespace {

auto integer(std::size_t n) -> BigRational { return BigRational::from_int(static_cast<std::int64_t>(n)); }
auto valid_order(std::size_t order) -> bool { return order >= 2 && order <= kMaxUmbralOrder; }
auto is_delta(const BigPowerSeries& f) -> bool {
    return valid_order(f.order()) && f.coefficient(0).is_zero() && !f.coefficient(1).is_zero();
}

// 1, 1, 2, 6, ... : `count` factorials.
auto factorials(std::size_t count) -> std::vector<BigRational> {
    std::vector<BigRational> out;
    BigRational value = integer(1);
    for (std::size_t n = 0; n < count; ++n) {
        value = n == 0 ? value : value.multiply(integer(n));
        out.push_back(value);
    }
    return out;
}

// exp(a t).
auto exponential(const BigRational& a, std::size_t order) -> Result<BigPowerSeries> {
    return BigPowerSeries::from_coeffs({BigRational{}, a}, order).and_then([](const auto& s) { return s.exp(); });
}
auto half() -> BigRational { return *BigRational::from_string("1/2"); }

// t^k -> t^(k-1); the constant term is 0. The unknown last coefficient is left out.
auto divided_by_t(const BigPowerSeries& s) -> Result<BigPowerSeries> {
    return BigPowerSeries::from_coeffs(s.coefficients() | std::views::drop(1) | std::ranges::to<std::vector>(),
                                       s.order() - 1);
}

}  // namespace

auto series_reversion(const BigPowerSeries& f) -> Result<BigPowerSeries> {
    if (!is_delta(f)) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    // [t^n] h = [t^(n-1)] (t / f)^n / n.
    return divided_by_t(f).and_then([](const auto& s) { return s.inverse(); }).and_then([&](const auto& ratio) -> Result<BigPowerSeries> {
        std::vector<BigRational> h{BigRational{}};
        BigPowerSeries power = ratio;
        return try_repeat([&] { return h.size() < f.order(); }, [&]() -> Result<void> {
            const auto n = h.size();
            return zip_results(power.coefficient(n - 1).divide(integer(n)), power.multiply(ratio)).and_then(unpacked([&](const auto& coefficient, const auto& next) -> Result<void> {
                h.push_back(coefficient);
                power = next;
                return {};
            }));
        }).and_then([&]() -> Result<BigPowerSeries> {
            const std::size_t order = h.size();
            return BigPowerSeries::from_coeffs(std::move(h), order);
        });
    });
}

auto derivative_delta(std::size_t order) -> Result<BigPowerSeries> {
    return valid_order(order) ? BigPowerSeries::variable(order) : make_error<BigPowerSeries>(MathError::domain_error);
}
auto forward_delta(std::size_t order) -> Result<BigPowerSeries> {
    if (!valid_order(order)) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    return exponential(integer(1), order).and_then([order](const auto& e) {
        return BigPowerSeries::one(order).and_then([&e](const auto& one) { return e.subtract(one); });
    });
}
auto backward_delta(std::size_t order) -> Result<BigPowerSeries> {
    if (!valid_order(order)) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    return exponential(BigRational::from_int(-1), order).and_then([order](const auto& e) {
        return BigPowerSeries::one(order).and_then([&e](const auto& one) { return one.subtract(e); });
    });
}
auto central_delta(std::size_t order) -> Result<BigPowerSeries> {
    if (!valid_order(order)) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    return exponential(half(), order).and_then([order](const auto& up) {
        return exponential(half().negate(), order).and_then([&up](const auto& down) { return up.subtract(down); });
    });
}
auto touchard_delta(std::size_t order) -> Result<BigPowerSeries> {
    if (!valid_order(order)) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    return BigPowerSeries::from_coeffs({integer(1), integer(1)}, order).and_then([](const auto& s) { return s.log(); });
}
auto abel_delta(const BigRational& a, std::size_t order) -> Result<BigPowerSeries> {
    if (!valid_order(order)) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    return exponential(a, order).and_then([order](const auto& e) {
        return BigPowerSeries::variable(order).and_then([&e](const auto& t) { return t.multiply(e); });
    });
}

auto apply_operator(const BigPowerSeries& t, const BigRationalPoly& p) -> Result<BigRationalPoly> {
    if (p.degree() >= static_cast<std::int64_t>(t.order())) {
        return make_error<BigRationalPoly>(MathError::domain_error);
    }
    BigRationalPoly sum;
    BigRationalPoly derivative = p;
    for (const BigRational& c : t.coefficients()) {
        sum = sum.add(derivative.scale(c));
        derivative = derivative.derivative();
    }
    return sum;
}

auto expand_operator(const BigPowerSeries& t, const BigPowerSeries& delta) -> Result<BigPowerSeries> {
    if (t.order() != delta.order()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    return series_reversion(delta).and_then([&t](const auto& h) { return t.compose(h); });
}

// --- Riordan group -----------------------------------------------------------

auto RiordanArray::make(BigPowerSeries d, BigPowerSeries h) -> Result<RiordanArray> {
    if (d.order() != h.order() || !is_delta(h) || d.coefficient(0).is_zero()) {
        return make_error<RiordanArray>(MathError::domain_error);
    }
    return RiordanArray(std::move(d), std::move(h));
}

auto RiordanArray::rows() const -> Result<std::vector<std::vector<BigRational>>> {
    std::vector<std::vector<BigRational>> out(order());
    BigPowerSeries column = d_;
    return try_for_each(std::views::iota(0UZ, order()), [&](std::size_t k) -> Result<void> {
        for (const auto& [row, entry] : std::views::zip(out, column.coefficients()) | std::views::drop(k)) {
            row.push_back(entry);
        }
        return column.multiply(h_).transform(assign_to(column));
    }).and_then([&]() -> Result<std::vector<std::vector<BigRational>>> { return std::move(out); });
}

auto RiordanArray::multiply(const RiordanArray& other) const -> Result<RiordanArray> {
    if (order() != other.order()) {
        return make_error<RiordanArray>(MathError::domain_error);
    }
    // (d, h) (d', h') = (d d'(h), h'(h)).
    const auto d = other.d_.compose(h_).and_then([this](const auto& s) { return d_.multiply(s); });
    const auto h = other.h_.compose(h_);
    return d && h ? make(*d, *h) : make_error<RiordanArray>(d ? h.error() : d.error());
}

auto RiordanArray::inverse() const -> Result<RiordanArray> {
    return series_reversion(h_).and_then([this](const auto& back) {
        return d_.compose(back).and_then([](const auto& s) { return s.inverse(); }).and_then([&back](const auto& d) {
            return make(d, back);
        });
    });
}

// --- Sheffer sequences -------------------------------------------------------

auto ShefferSequence::from_generating(RiordanArray generating) -> Result<ShefferSequence> {
    return generating.inverse().transform([&](RiordanArray operators) {
        return ShefferSequence(std::move(generating), std::move(operators));
    });
}
auto ShefferSequence::make(const BigPowerSeries& g, const BigPowerSeries& f) -> Result<ShefferSequence> {
    return RiordanArray::make(g, f).and_then([](const RiordanArray& operators) {
        return operators.inverse().transform(
            [&](RiordanArray generating) { return ShefferSequence(std::move(generating), operators); });
    });
}
auto ShefferSequence::basic(const BigPowerSeries& f) -> Result<ShefferSequence> {
    return BigPowerSeries::one(f.order()).and_then([&f](const auto& one) { return make(one, f); });
}
auto ShefferSequence::appell(const BigPowerSeries& g) -> Result<ShefferSequence> {
    return derivative_delta(g.order()).and_then([&g](const auto& t) { return make(g, t); });
}

auto ShefferSequence::recognise(std::span<const BigRationalPoly> polynomials) -> Result<ShefferSequence> {
    if (!valid_order(polynomials.size())) {
        return make_error<ShefferSequence>(MathError::domain_error);
    }
    // The constant terms generate d, and the coefficients of x generate d h.
    std::vector<BigRational> constants;
    std::vector<BigRational> linear;
    return try_for_each(std::views::zip(polynomials, factorials(polynomials.size())), [&](const auto& entry) -> Result<void> {
        const auto& [p, factorial] = entry;
        return factorial.reciprocal().transform([&](const auto& scale) {
            constants.push_back(p.coefficient(0).multiply(scale));
            linear.push_back(p.coefficient(1).multiply(scale));
        });
    }).and_then([&]() -> Result<ShefferSequence> {
        const auto d = BigPowerSeries::from_coeffs(std::move(constants), polynomials.size());
        const auto dh = BigPowerSeries::from_coeffs(std::move(linear), polynomials.size());
        if (!d || !dh || d->coefficient(0).is_zero()) {
            return make_error<ShefferSequence>(MathError::domain_error);
        }
        return dh->divide(*d)
                         .and_then([&d](const auto& h) { return RiordanArray::make(*d, h); })
                         .and_then(from_generating).and_then([&](auto found) -> Result<ShefferSequence> {
            // Those two columns determine the rest, which must be what was given.
            return found.polynomials().and_then([&](const auto& expected) -> Result<ShefferSequence> {
                const bool same = std::ranges::equal(polynomials, expected,
                                                     [](const auto& p, const auto& q) { return p.is_equal(q); });
                return same ? found : make_error<ShefferSequence>(MathError::domain_error);
            });
        });
    });
}

auto ShefferSequence::polynomials() const -> Result<std::vector<BigRationalPoly>> {
    return generating_.rows().and_then([&](auto rows) -> Result<std::vector<BigRationalPoly>> {
        // The coefficient of x^k is n! / k! times the entry of the array.
        const auto factorial = factorials(order());
        std::vector<BigRationalPoly> out;
        for (auto&& [row, up] : std::views::zip(rows, factorial)) {
            for (auto&& [entry, down] : std::views::zip(row, factorial)) {
                const auto scaled = entry.multiply(up).divide(down);
                if (!scaled) {
                    return make_error<std::vector<BigRationalPoly>>(scaled.error());
                }
                entry = *scaled;
            }
            out.push_back(BigRationalPoly::from_coeffs(std::move(row)));
        }
        return std::move(out);
    });
}

auto ShefferSequence::compose(const ShefferSequence& other) const -> Result<ShefferSequence> {
    return generating_.multiply(other.generating_).and_then(from_generating);
}
auto ShefferSequence::inverse() const -> Result<ShefferSequence> { return ShefferSequence(operators_, generating_); }
auto ShefferSequence::connection_to(const ShefferSequence& other) const -> Result<ShefferSequence> {
    return generating_.multiply(other.operators_).and_then(from_generating);
}

auto bernoulli_sequence(std::size_t order) -> Result<ShefferSequence> {
    // g = (e^t - 1) / t, one order lost by the division.
    if (!valid_order(order)) {
        return make_error<ShefferSequence>(MathError::domain_error);
    }
    return exponential(integer(1), order + 1).and_then(divided_by_t).and_then(ShefferSequence::appell);
}
auto euler_sequence(std::size_t order) -> Result<ShefferSequence> {
    if (!valid_order(order)) {
        return make_error<ShefferSequence>(MathError::domain_error);
    }
    return exponential(integer(1), order).and_then([order](const auto& e) {
        return BigPowerSeries::one(order)
            .and_then([&e](const auto& one) { return e.add(one); })
            .and_then([](const auto& s) { return s.scale(half()); })
            .and_then(ShefferSequence::appell);
    });
}
auto hermite_sequence(std::size_t order) -> Result<ShefferSequence> {
    if (!valid_order(order)) {
        return make_error<ShefferSequence>(MathError::domain_error);
    }
    return BigPowerSeries::from_coeffs({BigRational{}, BigRational{}, half()}, std::max<std::size_t>(order, 3))
        .and_then([](const auto& s) { return s.exp(); })
        .and_then([order](const auto& s) {
            return BigPowerSeries::from_coeffs(
                s.coefficients() | std::views::take(order) | std::ranges::to<std::vector>(), order);
        })
        .and_then(ShefferSequence::appell);
}
auto laguerre_sequence(const BigRational& alpha, std::size_t order) -> Result<ShefferSequence> {
    if (!valid_order(order)) {
        return make_error<ShefferSequence>(MathError::domain_error);
    }
    // The generating function is (1 - t)^(-alpha - 1) exp(x t / (t - 1)).
    return BigPowerSeries::from_coeffs({integer(1), BigRational::from_int(-1)}, order).and_then([&](const auto& one_minus_t) -> Result<ShefferSequence> {
        // t / (t - 1) is its own compositional inverse, so f = h; and 1 - f = 1 / (1 - t), so
        // g = (1 - t)^(-alpha - 1) as well.
        const auto g = one_minus_t.log()
                           .and_then([&](const auto& s) { return s.scale(alpha.add(integer(1)).negate()); })
                           .and_then([](const auto& s) { return s.exp(); });
        const auto f = BigPowerSeries::from_coeffs({BigRational{}, BigRational::from_int(-1)}, order)
                           .and_then([&](const auto& s) { return s.divide(one_minus_t); });
        return g && f ? ShefferSequence::make(*g, *f)
                      : make_error<ShefferSequence>(g ? f.error() : g.error());
    });
}

// --- Umbrae ------------------------------------------------------------------

auto umbral_evaluate(const BigRationalPoly& p, std::span<const BigRational> moments) -> Result<BigRational> {
    if (p.coefficients().size() > moments.size()) {
        return make_error<BigRational>(MathError::domain_error);
    }
    BigRational sum;
    for (const auto& [c, m] : std::views::zip(p.coefficients(), moments)) {
        sum = sum.add(c.multiply(m));
    }
    return sum;
}

auto umbral_sum(std::span<const BigRational> a, std::span<const BigRational> b) -> std::vector<BigRational> {
    std::vector<BigRational> out;
    std::vector<BigRational> binomials{integer(1)};
    for (std::size_t n = 0; n < std::min(a.size(), b.size()); ++n) {
        BigRational sum;
        for (const auto& [c, x, y] :
             std::views::zip(binomials, a, b | std::views::take(n + 1) | std::views::reverse)) {
            sum = sum.add(c.multiply(x).multiply(y));
        }
        out.push_back(sum);
        // The next row of Pascal's triangle.
        std::vector<BigRational> next{integer(1)};
        for (const auto& [left, right] : binomials | std::views::adjacent<2>) {
            next.push_back(left.add(right));
        }
        next.push_back(integer(1));
        binomials = std::move(next);
    }
    return out;
}

}  // namespace nimblecas
