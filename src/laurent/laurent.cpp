// The implementation of nimblecas.laurent.
// @author Olumuyiwa Oluwasanmi

module nimblecas.laurent;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.powerseries;

namespace nimblecas {
namespace {

constexpr std::int64_t int64_max = std::numeric_limits<std::int64_t>::max();
constexpr std::int64_t int64_min = std::numeric_limits<std::int64_t>::min();

// A series of more terms than this is refused: the vector alone would take gigabytes.
constexpr std::uint64_t kMaxTerms = std::uint64_t{1} << 22;

// order_min + size must stay inside the int64 exponent range so truncation_order() and
// the exponent arithmetic below can never wrap.
[[nodiscard]] auto range_ok(std::int64_t order_min, std::size_t size) -> bool {
    if (size > kMaxTerms) {
        return false;
    }
    const auto n = static_cast<std::int64_t>(size);
    return !(order_min > int64_max - n);  // order_min + n <= int64_max
}

// Index of the first nonzero coefficient of a polynomial read as a series (its
// "trailing-zero" valuation about t = 0); nullopt for the zero polynomial.
[[nodiscard]] auto poly_valuation(const RationalPoly& p) -> std::optional<std::size_t> {
    const auto c = p.coefficients();
    for (std::size_t i = 0; i < c.size(); ++i) {
        if (!c[i].is_zero()) {
            return i;
        }
    }
    return std::nullopt;
}

// Taylor shift: return p(point + t) as a polynomial in t, exactly over Q. Evaluated by
// Horner in the linear polynomial (t + point): acc <- acc*(t + point) + p_i.
[[nodiscard]] auto taylor_shift(const RationalPoly& p, const Rational& point)
    -> Result<RationalPoly> {
    if (p.is_zero()) {
        return RationalPoly{};
    }
    const auto d = static_cast<std::size_t>(p.degree());  // degree() >= 0 here
    const RationalPoly t_plus_point =
        RationalPoly::from_coeffs({point, Rational::from_int(1)});  // point + t
    RationalPoly acc = RationalPoly::constant(p.coefficient(d));
    return try_for_each(std::views::iota(0UZ, d), [&](std::size_t step) -> Result<void> {
        const std::size_t i = d - 1 - step;
        return acc.multiply(t_plus_point).and_then([&](const auto& mul) { return mul.add(RationalPoly::constant(p.coefficient(i))); }).transform(assign_to(acc));
    }).and_then([&]() -> Result<RationalPoly> { return std::move(acc); });
}

}  // namespace

// --- Factories --------------------------------------------------------------

auto Laurent::from_coeffs(std::int64_t order_min, std::vector<Rational> coeffs)
    -> Result<Laurent> {
    if (coeffs.empty()) {
        return make_error<Laurent>(MathError::domain_error);
    }
    if (!range_ok(order_min, coeffs.size())) {
        return make_error<Laurent>(MathError::overflow);
    }
    return Laurent(order_min, std::move(coeffs));
}

auto Laurent::zero(std::int64_t order_min, std::size_t size) -> Result<Laurent> {
    if (size == 0) {
        return make_error<Laurent>(MathError::domain_error);
    }
    if (!range_ok(order_min, size)) {
        return make_error<Laurent>(MathError::overflow);
    }
    return Laurent(order_min, std::vector<Rational>(size));
}

auto Laurent::constant(const Rational& c, std::size_t size) -> Result<Laurent> {
    if (size == 0) {
        return make_error<Laurent>(MathError::domain_error);
    }
    if (!range_ok(0, size)) {
        return make_error<Laurent>(MathError::overflow);
    }
    std::vector<Rational> coeffs(size);
    coeffs[0] = c;
    return Laurent(0, std::move(coeffs));
}

auto Laurent::one(std::size_t size) -> Result<Laurent> {
    return constant(Rational::from_int(1), size);
}

auto Laurent::monomial(const Rational& c, std::int64_t exponent, std::int64_t order_min,
                       std::size_t size) -> Result<Laurent> {
    if (size == 0) {
        return make_error<Laurent>(MathError::domain_error);
    }
    if (!range_ok(order_min, size)) {
        return make_error<Laurent>(MathError::overflow);
    }
    const std::int64_t trunc = order_min + static_cast<std::int64_t>(size);
    if (exponent < order_min || exponent >= trunc) {
        return make_error<Laurent>(MathError::domain_error);
    }
    std::vector<Rational> coeffs(size);
    coeffs[static_cast<std::size_t>(exponent - order_min)] = c;
    return Laurent(order_min, std::move(coeffs));
}

auto Laurent::from_power_series(const PowerSeries& p) -> Result<Laurent> {
    const auto c = p.coefficients();
    return from_coeffs(0, std::vector<Rational>(c.begin(), c.end()));
}

auto Laurent::from_rational_function(const RationalPoly& num, const RationalPoly& den,
                                     const Rational& point, std::size_t order)
    -> Result<Laurent> {
    if (order == 0) {
        return make_error<Laurent>(MathError::domain_error);
    }
    if (den.is_zero()) {
        return make_error<Laurent>(MathError::division_by_zero);
    }
    if (!range_ok(0, order)) {
        return make_error<Laurent>(MathError::overflow);
    }
    // num(point + t)
    return taylor_shift(num, point).and_then([&](const auto& ps) -> Result<Laurent> {
        // den(point + t) (nonzero: den nonzero)
        return taylor_shift(den, point).and_then([&](const auto& qs) -> Result<Laurent> {
            const auto vq_opt = poly_valuation(qs);
            if (!vq_opt) {
                // den(point + t) identically zero is impossible for a nonzero den, but guard.
                return make_error<Laurent>(MathError::division_by_zero);
            }
            const auto vp_opt = poly_valuation(ps);
            if (!vp_opt) {
                // Numerator vanishes identically -> the quotient is the zero series.
                return zero(0, order);
            }
            const std::size_t vp = *vp_opt;
            const std::size_t vq = *vq_opt;

            // Factor out the t^vp / t^vq units: N = ps / t^vp, D = qs / t^vq, each with nonzero
            // constant term. Build them as PowerSeries of relative precision `order`.
            const auto pc = ps.coefficients();
            const auto qc = qs.coefficients();
            std::vector<Rational> n_terms(order);
            std::vector<Rational> d_terms(order);
            for (std::size_t i = 0; i < order; ++i) {
                if (vp + i < pc.size()) {
                    n_terms[i] = pc[vp + i];
                }
                if (vq + i < qc.size()) {
                    d_terms[i] = qc[vq + i];
                }
            }
            return PowerSeries::from_coeffs(std::move(n_terms), order).and_then([&](const auto& n_ps) -> Result<Laurent> {
                return PowerSeries::from_coeffs(std::move(d_terms), order).and_then([&](const auto& d_ps) {
                    // N / D, a power series to `order` terms (D_0 != 0)
                    return n_ps.divide(d_ps);
                }).and_then([&](const auto& unit) -> Result<Laurent> {
                    // Valuation of the quotient: v = vp - vq. Both are small polynomial multiplicities.
                    const std::int64_t v = static_cast<std::int64_t>(vp) - static_cast<std::int64_t>(vq);
                    const auto uc = unit.coefficients();
                    return from_coeffs(v, std::vector<Rational>(uc.begin(), uc.end()));
                });
            });
        });
    });
}

// --- Accessors --------------------------------------------------------------

auto Laurent::coefficient(std::int64_t k) const -> Rational {
    if (k < order_min_ || k >= truncation_order()) {
        return Rational::from_int(0);
    }
    return coeffs_[static_cast<std::size_t>(k - order_min_)];
}

auto Laurent::is_equal(const Laurent& o) const -> bool {
    if (order_min_ != o.order_min_ || coeffs_.size() != o.coeffs_.size()) {
        return false;
    }
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        if (!(coeffs_[i] == o.coeffs_[i])) {
            return false;
        }
    }
    return true;
}

auto Laurent::to_string(std::string_view var) const -> std::string {
    std::string out;
    bool first = true;
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        if (coeffs_[i].is_zero()) {
            continue;
        }
        const std::int64_t e = order_min_ + static_cast<std::int64_t>(i);
        if (!first) {
            out += " + ";
        }
        first = false;
        if (e == 0) {
            out += coeffs_[i].to_string();
        } else {
            if (!(coeffs_[i] == Rational::from_int(1))) {
                out += coeffs_[i].to_string();
                out += '*';
            }
            out += std::string(var);
            if (e != 1) {
                out += '^';
                out += std::to_string(e);
            }
        }
    }
    if (first) {
        out += '0';
    }
    out += " + O(";
    out += std::string(var);
    out += '^';
    out += std::to_string(truncation_order());
    out += ')';
    return out;
}

// --- Structure --------------------------------------------------------------

auto Laurent::valuation() const -> Result<std::int64_t> {
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        if (!coeffs_[i].is_zero()) {
            return order_min_ + static_cast<std::int64_t>(i);
        }
    }
    return make_error<std::int64_t>(MathError::domain_error);
}

auto Laurent::principal_part() const -> Result<Laurent> {
    const std::int64_t hi = std::min<std::int64_t>(0, truncation_order());  // exclusive
    if (order_min_ >= hi) {
        return zero(0, 1);  // no negative-power terms tracked
    }
    const auto len = static_cast<std::size_t>(hi - order_min_);
    std::vector<Rational> coeffs(coeffs_.begin(), coeffs_.begin() + static_cast<std::ptrdiff_t>(len));
    return from_coeffs(order_min_, std::move(coeffs));
}

auto Laurent::regular_part() const -> Result<Laurent> {
    const std::int64_t trunc = truncation_order();
    if (trunc <= 0) {
        return zero(0, 1);  // nothing of exponent >= 0 is tracked
    }
    const std::int64_t lo = std::max<std::int64_t>(order_min_, 0);
    const auto start = static_cast<std::size_t>(lo - order_min_);
    std::vector<Rational> coeffs(coeffs_.begin() + static_cast<std::ptrdiff_t>(start), coeffs_.end());
    return from_coeffs(lo, std::move(coeffs));
}

auto Laurent::residue() const -> Result<Rational> {
    constexpr std::int64_t k = -1;
    if (k < order_min_) {
        return Rational::from_int(0);  // genuine zero: below the (finite) principal part
    }
    if (k >= truncation_order()) {
        return make_error<Rational>(MathError::domain_error);  // x^{-1} beyond tracked order
    }
    return coeffs_[static_cast<std::size_t>(k - order_min_)];
}

// --- Arithmetic -------------------------------------------------------------

auto Laurent::add(const Laurent& o) const -> Result<Laurent> {
    const std::int64_t lo = std::min(order_min_, o.order_min_);
    const std::int64_t hi = std::min(truncation_order(), o.truncation_order());
    // hi > lo always: hi = min(T_a, T_b) and T_x > order_min_x >= lo.
    const auto len = static_cast<std::size_t>(hi - lo);
    std::vector<Rational> r(len);
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        const std::int64_t e = order_min_ + static_cast<std::int64_t>(i);
        if (e >= hi) {
            continue;
        }
        r[static_cast<std::size_t>(e - lo)] = coeffs_[i];
    }
    return try_for_each(std::views::iota(0UZ, o.coeffs_.size()), [&](std::size_t i) -> Result<void> {
        const std::int64_t e = o.order_min_ + static_cast<std::int64_t>(i);
        if (e >= hi) {
            return {};
        }
        return r[static_cast<std::size_t>(e - lo)].add(o.coeffs_[i]).transform([&](const auto& sum) { r[static_cast<std::size_t>(e - lo)] = sum; });
    }).and_then([&]() -> Result<Laurent> { return Laurent(lo, std::move(r)); });
}

auto Laurent::subtract(const Laurent& o) const -> Result<Laurent> {
    const std::int64_t lo = std::min(order_min_, o.order_min_);
    const std::int64_t hi = std::min(truncation_order(), o.truncation_order());
    const auto len = static_cast<std::size_t>(hi - lo);
    std::vector<Rational> r(len);
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        const std::int64_t e = order_min_ + static_cast<std::int64_t>(i);
        if (e >= hi) {
            continue;
        }
        r[static_cast<std::size_t>(e - lo)] = coeffs_[i];
    }
    return try_for_each(std::views::iota(0UZ, o.coeffs_.size()), [&](std::size_t i) -> Result<void> {
        const std::int64_t e = o.order_min_ + static_cast<std::int64_t>(i);
        if (e >= hi) {
            return {};
        }
        return r[static_cast<std::size_t>(e - lo)].subtract(o.coeffs_[i]).transform([&](const auto& diff) { r[static_cast<std::size_t>(e - lo)] = diff; });
    }).and_then([&]() -> Result<Laurent> { return Laurent(lo, std::move(r)); });
}

auto Laurent::scale(const Rational& s) const -> Result<Laurent> {
    std::vector<Rational> r(coeffs_.size());
    return try_for_each(std::views::iota(0UZ, coeffs_.size()), [&](std::size_t i) -> Result<void> {
        return coeffs_[i].multiply(s).transform(assign_to(r[i]));
    }).and_then([&]() -> Result<Laurent> { return Laurent(order_min_, std::move(r)); });
}

auto Laurent::multiply(const Laurent& o) const -> Result<Laurent> {
    // Valuation shift: the product starts at order_min_ + o.order_min_. Guard that sum.
    if ((o.order_min_ > 0 && order_min_ > int64_max - o.order_min_) ||
        (o.order_min_ < 0 && order_min_ < int64_min - o.order_min_)) {
        return make_error<Laurent>(MathError::overflow);
    }
    const std::int64_t lo = order_min_ + o.order_min_;
    // Relative precision of a truncated Cauchy product is the smaller of the two.
    const std::size_t len = std::min(coeffs_.size(), o.coeffs_.size());
    if (!range_ok(lo, len)) {
        return make_error<Laurent>(MathError::overflow);
    }
    std::vector<Rational> r(len);  // all zero
    return try_for_each(std::views::iota(0UZ, coeffs_.size()), [&](std::size_t i) -> Result<void> {
        return try_for_each(std::views::iota(0UZ, o.coeffs_.size()), [&](std::size_t j) -> Result<void> {
            const std::size_t m = i + j;
            if (m >= len) {
                return {};
            }
            return coeffs_[i].multiply(o.coeffs_[j]).and_then([&](const auto& prod) { return r[m].add(prod); }).transform(assign_to(r[m]));
        });
    }).and_then([&]() -> Result<Laurent> { return Laurent(lo, std::move(r)); });
}

auto Laurent::inverse() const -> Result<Laurent> {
    // Find the valuation index: Laurent = x^v * unit, unit a power series with nonzero
    // constant term. The inverse is x^{-v} * unit^{-1}.
    std::size_t j = 0;
    while (j < coeffs_.size() && coeffs_[j].is_zero()) {
        ++j;
    }
    if (j == coeffs_.size()) {
        return make_error<Laurent>(MathError::domain_error);  // no invertible leading term
    }
    const std::int64_t v = order_min_ + static_cast<std::int64_t>(j);
    if (v == int64_min) {
        return make_error<Laurent>(MathError::overflow);  // -v would wrap
    }
    const std::size_t m = coeffs_.size() - j;  // relative precision of the unit (>= 1)
    std::vector<Rational> unit_coeffs(coeffs_.begin() + static_cast<std::ptrdiff_t>(j), coeffs_.end());
    return PowerSeries::from_coeffs(std::move(unit_coeffs), m).and_then([&](const auto& unit) {
        // unit c_0 != 0, so the domain test passes
        return unit.inverse();
    }).and_then([&](const auto& inv) -> Result<Laurent> {
        const auto ic = inv.coefficients();
        return from_coeffs(-v, std::vector<Rational>(ic.begin(), ic.end()));
    });
}

auto Laurent::divide(const Laurent& o) const -> Result<Laurent> {
    return o.inverse().and_then([&](const auto& inv) -> Result<Laurent> { return multiply(inv); });
}

}  // namespace nimblecas
