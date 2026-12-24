// The implementation of nimblecas.powerseries.
// @author Olumuyiwa Oluwasanmi

module nimblecas.powerseries;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;

namespace nimblecas {
namespace {

// A series of more terms than this is refused: the vector alone would take gigabytes.
constexpr std::size_t kMaxOrder = std::size_t{1} << 22;

[[nodiscard]] auto unusable(std::size_t order) -> std::optional<MathError> {
    if (order == 0) {
        return MathError::domain_error;
    }
    return order > kMaxOrder ? std::optional{MathError::overflow} : std::nullopt;
}

}  // namespace

auto PowerSeries::from_coeffs(std::vector<Rational> coeffs, std::size_t order)
    -> Result<PowerSeries> {
    if (const auto bad = unusable(order)) {
        return make_error<PowerSeries>(*bad);
    }
    coeffs.resize(order);  // pads with Rational{} (= 0) or truncates to exactly `order`
    return PowerSeries(std::move(coeffs));
}

auto PowerSeries::constant(const Rational& c, std::size_t order) -> Result<PowerSeries> {
    if (const auto bad = unusable(order)) {
        return make_error<PowerSeries>(*bad);
    }
    std::vector<Rational> coeffs(order);  // all zero
    coeffs[0] = c;
    return PowerSeries(std::move(coeffs));
}

auto PowerSeries::variable(std::size_t order) -> Result<PowerSeries> {
    if (const auto bad = unusable(order)) {
        return make_error<PowerSeries>(*bad);
    }
    std::vector<Rational> coeffs(order);  // all zero
    if (order > 1) {
        coeffs[1] = Rational::from_int(1);
    }
    return PowerSeries(std::move(coeffs));
}

auto PowerSeries::zero(std::size_t order) -> Result<PowerSeries> {
    if (const auto bad = unusable(order)) {
        return make_error<PowerSeries>(*bad);
    }
    return PowerSeries(std::vector<Rational>(order));
}

auto PowerSeries::one(std::size_t order) -> Result<PowerSeries> {
    return constant(Rational::from_int(1), order);
}

auto PowerSeries::coefficient(std::size_t k) const -> Rational {
    if (k >= coeffs_.size()) {
        return Rational::from_int(0);
    }
    return coeffs_[k];
}

auto PowerSeries::is_equal(const PowerSeries& o) const -> bool {
    if (coeffs_.size() != o.coeffs_.size()) {
        return false;
    }
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        if (!(coeffs_[i] == o.coeffs_[i])) {
            return false;
        }
    }
    return true;
}

auto PowerSeries::to_string(std::string_view var) const -> std::string {
    std::string out;
    bool first = true;
    for (std::size_t k = 0; k < coeffs_.size(); ++k) {
        if (coeffs_[k].is_zero()) {
            continue;
        }
        if (!first) {
            out += " + ";
        }
        first = false;
        if (k == 0) {
            out += coeffs_[k].to_string();
        } else {
            if (!(coeffs_[k] == Rational::from_int(1))) {
                out += coeffs_[k].to_string();
                out += '*';
            }
            out += std::string(var);
            if (k > 1) {
                out += '^';
                out += std::to_string(k);
            }
        }
    }
    if (first) {
        out += '0';
    }
    out += " + O(";
    out += std::string(var);
    out += '^';
    out += std::to_string(coeffs_.size());
    out += ')';
    return out;
}

auto PowerSeries::add(const PowerSeries& o) const -> Result<PowerSeries> {
    if (coeffs_.size() != o.coeffs_.size()) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    std::vector<Rational> result(coeffs_.size());
    return try_for_each(std::views::iota(0UZ, coeffs_.size()), [&](std::size_t i) -> Result<void> {
        return coeffs_[i].add(o.coeffs_[i]).transform(assign_to(result[i]));
    }).and_then([&]() -> Result<PowerSeries> { return PowerSeries(std::move(result)); });
}

auto PowerSeries::subtract(const PowerSeries& o) const -> Result<PowerSeries> {
    if (coeffs_.size() != o.coeffs_.size()) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    std::vector<Rational> result(coeffs_.size());
    return try_for_each(std::views::iota(0UZ, coeffs_.size()), [&](std::size_t i) -> Result<void> {
        return coeffs_[i].subtract(o.coeffs_[i]).transform(assign_to(result[i]));
    }).and_then([&]() -> Result<PowerSeries> { return PowerSeries(std::move(result)); });
}

auto PowerSeries::scale(const Rational& s) const -> Result<PowerSeries> {
    std::vector<Rational> result(coeffs_.size());
    return try_for_each(std::views::iota(0UZ, coeffs_.size()), [&](std::size_t i) -> Result<void> {
        return coeffs_[i].multiply(s).transform(assign_to(result[i]));
    }).and_then([&]() -> Result<PowerSeries> { return PowerSeries(std::move(result)); });
}

auto PowerSeries::multiply(const PowerSeries& o) const -> Result<PowerSeries> {
    if (coeffs_.size() != o.coeffs_.size()) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    const std::size_t n = coeffs_.size();
    std::vector<Rational> result(n);  // all zero
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
        Rational acc;  // 0
        return try_for_each(std::views::iota(0UZ, k + 1), [&](std::size_t i) -> Result<void> {
            return coeffs_[i].multiply(o.coeffs_[k - i]).and_then([&](const auto& prod) { return acc.add(prod); }).transform(assign_to(acc));
        }).transform([&] { result[k] = acc; });
    }).and_then([&]() -> Result<PowerSeries> { return PowerSeries(std::move(result)); });
}

auto PowerSeries::inverse() const -> Result<PowerSeries> {
    const std::size_t n = coeffs_.size();
    if (coeffs_[0].is_zero()) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    std::vector<Rational> b(n);
    // b_0 = 1 / a_0.
    return Rational::from_int(1).divide(coeffs_[0]).and_then([&](const auto& b0) -> Result<PowerSeries> {
        b[0] = b0;
        return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t k) -> Result<void> {
            // s = sum_{i=1..k} a_i b_{k-i}.
            Rational s;  // 0
            return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, k + 1)), [&](std::size_t i) -> Result<void> {
                return coeffs_[i].multiply(b[k - i]).and_then([&](const auto& prod) { return s.add(prod); }).transform(assign_to(s));
            }).and_then([&] {
                // b_k = -(1/a_0) * s = -(b_0 * s).
                return s.multiply(b[0]);
            }).and_then([&](const auto& scaled) { return scaled.negate(); }).transform(assign_to(b[k]));
        }).and_then([&]() -> Result<PowerSeries> { return PowerSeries(std::move(b)); });
    });
}

auto PowerSeries::divide(const PowerSeries& o) const -> Result<PowerSeries> {
    if (coeffs_.size() != o.coeffs_.size()) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    return o.inverse().and_then([&](const auto& inv) -> Result<PowerSeries> { return multiply(inv); });
}

auto PowerSeries::derivative() const -> Result<PowerSeries> {
    const std::size_t n = coeffs_.size();
    std::vector<Rational> d(n);  // all zero; d_{n-1} stays 0 by convention
    std::size_t k = 0;
    return try_repeat([&] { return k + 1 < n; }, [&]() -> Result<void> {
        const auto factor = Rational::from_int(static_cast<std::int64_t>(k + 1));
        return coeffs_[k + 1].multiply(factor).transform([&](const auto& prod) {
            d[k] = prod;
            ++k;
        });
    }).and_then([&]() -> Result<PowerSeries> { return PowerSeries(std::move(d)); });
}

auto PowerSeries::integrate() const -> Result<PowerSeries> {
    const std::size_t n = coeffs_.size();
    std::vector<Rational> g(n);  // g_0 = 0
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t k) -> Result<void> {
        const auto denom = Rational::from_int(static_cast<std::int64_t>(k));
        return coeffs_[k - 1].divide(denom).transform(assign_to(g[k]));
    }).and_then([&]() -> Result<PowerSeries> { return PowerSeries(std::move(g)); });
}

auto PowerSeries::compose(const PowerSeries& g) const -> Result<PowerSeries> {
    const std::size_t n = coeffs_.size();
    if (n != g.coeffs_.size()) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    if (!g.coeffs_[0].is_zero()) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    // Horner over the truncated ring: acc = a_{n-1}; then repeatedly acc = acc*g + a_i.
    return constant(coeffs_[n - 1], n).and_then([&](const auto& acc_init) -> Result<PowerSeries> {
        PowerSeries acc = acc_init;
        std::size_t idx = n - 1;
        return try_repeat([&] { return idx-- > 0; }, [&]() -> Result<void> {
            return acc.multiply(g).and_then([&](const auto& prod) -> Result<void> { return constant(coeffs_[idx], n).and_then([&](const auto& term) { return prod.add(term); }).transform(assign_to(acc)); });
        }).and_then([&]() -> Result<PowerSeries> { return std::move(acc); });
    });
}

auto PowerSeries::exp() const -> Result<PowerSeries> {
    const std::size_t n = coeffs_.size();
    if (!coeffs_[0].is_zero()) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    std::vector<Rational> e(n);
    e[0] = Rational::from_int(1);
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t k) -> Result<void> {
        // s = sum_{i=1..k} i * f_i * e_{k-i}.
        Rational s;  // 0
        return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, k + 1)), [&](std::size_t i) -> Result<void> {
            return coeffs_[i].multiply(Rational::from_int(static_cast<std::int64_t>(i))).and_then([&](const auto& scaled) { return scaled.multiply(e[k - i]); }).and_then([&](const auto& term) { return s.add(term); }).transform(assign_to(s));
        }).and_then([&] {
            // e_k = s / k.
            return s.divide(Rational::from_int(static_cast<std::int64_t>(k)));
        }).transform(assign_to(e[k]));
    }).and_then([&]() -> Result<PowerSeries> { return PowerSeries(std::move(e)); });
}

auto PowerSeries::log() const -> Result<PowerSeries> {
    if (!(coeffs_[0] == Rational::from_int(1))) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    // log(f) = integrate(f' / f); the constant term of the integral is 0.
    return derivative().and_then([&](const auto& deriv) -> Result<PowerSeries> {
        // c_0 == 1 != 0, so this cannot fail on the domain test
        return inverse().and_then([&](const auto& inv) { return deriv.multiply(inv); }).and_then([&](const auto& quotient) -> Result<PowerSeries> { return quotient.integrate(); });
    });
}

}  // namespace nimblecas
