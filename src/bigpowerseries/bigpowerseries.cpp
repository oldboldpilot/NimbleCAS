// The implementation of nimblecas.bigpowerseries.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigpowerseries;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;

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

auto BigPowerSeries::from_coeffs(std::vector<BigRational> coeffs, std::size_t order)
    -> Result<BigPowerSeries> {
    if (const auto bad = unusable(order)) {
        return make_error<BigPowerSeries>(*bad);
    }
    coeffs.resize(order);  // pads with BigRational{} (= 0) or truncates to exactly `order`
    return BigPowerSeries(std::move(coeffs));
}

auto BigPowerSeries::constant(const BigRational& c, std::size_t order)
    -> Result<BigPowerSeries> {
    if (const auto bad = unusable(order)) {
        return make_error<BigPowerSeries>(*bad);
    }
    std::vector<BigRational> coeffs(order);  // all zero
    coeffs[0] = c;
    return BigPowerSeries(std::move(coeffs));
}

auto BigPowerSeries::variable(std::size_t order) -> Result<BigPowerSeries> {
    if (const auto bad = unusable(order)) {
        return make_error<BigPowerSeries>(*bad);
    }
    std::vector<BigRational> coeffs(order);  // all zero
    if (order > 1) {
        coeffs[1] = BigRational::from_int(1);
    }
    return BigPowerSeries(std::move(coeffs));
}

auto BigPowerSeries::zero(std::size_t order) -> Result<BigPowerSeries> {
    if (const auto bad = unusable(order)) {
        return make_error<BigPowerSeries>(*bad);
    }
    return BigPowerSeries(std::vector<BigRational>(order));
}

auto BigPowerSeries::one(std::size_t order) -> Result<BigPowerSeries> {
    return constant(BigRational::from_int(1), order);
}

auto BigPowerSeries::coefficient(std::size_t k) const -> BigRational {
    if (k >= coeffs_.size()) {
        return BigRational::from_int(0);
    }
    return coeffs_[k];
}

auto BigPowerSeries::is_equal(const BigPowerSeries& o) const -> bool {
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

auto BigPowerSeries::to_string(std::string_view var) const -> std::string {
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
            if (!(coeffs_[k] == BigRational::from_int(1))) {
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

auto BigPowerSeries::add(const BigPowerSeries& o) const -> Result<BigPowerSeries> {
    if (coeffs_.size() != o.coeffs_.size()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    std::vector<BigRational> result(coeffs_.size());
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        // BigRational::add is infallible (arbitrary precision cannot overflow).
        result[i] = coeffs_[i].add(o.coeffs_[i]);
    }
    return BigPowerSeries(std::move(result));
}

auto BigPowerSeries::subtract(const BigPowerSeries& o) const -> Result<BigPowerSeries> {
    if (coeffs_.size() != o.coeffs_.size()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    std::vector<BigRational> result(coeffs_.size());
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        result[i] = coeffs_[i].subtract(o.coeffs_[i]);
    }
    return BigPowerSeries(std::move(result));
}

auto BigPowerSeries::scale(const BigRational& s) const -> Result<BigPowerSeries> {
    std::vector<BigRational> result(coeffs_.size());
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        result[i] = coeffs_[i].multiply(s);
    }
    return BigPowerSeries(std::move(result));
}

auto BigPowerSeries::multiply(const BigPowerSeries& o) const -> Result<BigPowerSeries> {
    if (coeffs_.size() != o.coeffs_.size()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    const std::size_t n = coeffs_.size();
    std::vector<BigRational> result(n);  // all zero
    for (std::size_t k = 0; k < n; ++k) {
        BigRational acc;  // 0
        for (std::size_t i = 0; i <= k; ++i) {
            acc = acc.add(coeffs_[i].multiply(o.coeffs_[k - i]));
        }
        result[k] = acc;
    }
    return BigPowerSeries(std::move(result));
}

auto BigPowerSeries::inverse() const -> Result<BigPowerSeries> {
    const std::size_t n = coeffs_.size();
    if (coeffs_[0].is_zero()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    std::vector<BigRational> b(n);
    // b_0 = 1 / a_0.
    return BigRational::from_int(1).divide(coeffs_[0]).and_then([&](const auto& b0) -> Result<BigPowerSeries> {
        b[0] = b0;
        for (std::size_t k = 1; k < n; ++k) {
            // s = sum_{i=1..k} a_i b_{k-i}.
            BigRational s;  // 0
            for (std::size_t i = 1; i <= k; ++i) {
                s = s.add(coeffs_[i].multiply(b[k - i]));
            }
            // b_k = -(1/a_0) * s = -(b_0 * s).
            b[k] = s.multiply(b[0]).negate();
        }
        return BigPowerSeries(std::move(b));
    });
}

auto BigPowerSeries::divide(const BigPowerSeries& o) const -> Result<BigPowerSeries> {
    if (coeffs_.size() != o.coeffs_.size()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    return o.inverse().and_then([&](const auto& inv) -> Result<BigPowerSeries> { return multiply(inv); });
}

auto BigPowerSeries::derivative() const -> Result<BigPowerSeries> {
    const std::size_t n = coeffs_.size();
    std::vector<BigRational> d(n);  // all zero; d_{n-1} stays 0 by convention
    for (std::size_t k = 0; k + 1 < n; ++k) {
        const auto factor = BigRational::from_int(static_cast<std::int64_t>(k + 1));
        d[k] = coeffs_[k + 1].multiply(factor);
    }
    return BigPowerSeries(std::move(d));
}

auto BigPowerSeries::integrate() const -> Result<BigPowerSeries> {
    const std::size_t n = coeffs_.size();
    std::vector<BigRational> g(n);  // g_0 = 0
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t k) -> Result<void> {
        const auto denom = BigRational::from_int(static_cast<std::int64_t>(k));
        return coeffs_[k - 1].divide(denom).transform(assign_to(g[k]));
    }).and_then([&]() -> Result<BigPowerSeries> { return BigPowerSeries(std::move(g)); });
}

auto BigPowerSeries::compose(const BigPowerSeries& g) const -> Result<BigPowerSeries> {
    const std::size_t n = coeffs_.size();
    if (n != g.coeffs_.size()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    if (!g.coeffs_[0].is_zero()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    // Horner over the truncated ring: acc = a_{n-1}; then repeatedly acc = acc*g + a_i.
    return constant(coeffs_[n - 1], n).and_then([&](const auto& acc_init) -> Result<BigPowerSeries> {
        BigPowerSeries acc = acc_init;
        std::size_t idx = n - 1;
        return try_repeat([&] { return idx-- > 0; }, [&]() -> Result<void> {
            return acc.multiply(g).and_then([&](const auto& prod) -> Result<void> { return constant(coeffs_[idx], n).and_then([&](const auto& term) { return prod.add(term); }).transform(assign_to(acc)); });
        }).and_then([&]() -> Result<BigPowerSeries> { return std::move(acc); });
    });
}

auto BigPowerSeries::exp() const -> Result<BigPowerSeries> {
    const std::size_t n = coeffs_.size();
    if (!coeffs_[0].is_zero()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    std::vector<BigRational> e(n);
    e[0] = BigRational::from_int(1);
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t k) -> Result<void> {
        // s = sum_{i=1..k} i * f_i * e_{k-i}.
        BigRational s;  // 0
        for (std::size_t i = 1; i <= k; ++i) {
            const auto scaled = coeffs_[i].multiply(BigRational::from_int(static_cast<std::int64_t>(i)));
            s = s.add(scaled.multiply(e[k - i]));
        }
        // e_k = s / k.
        return s.divide(BigRational::from_int(static_cast<std::int64_t>(k))).transform(assign_to(e[k]));
    }).and_then([&]() -> Result<BigPowerSeries> { return BigPowerSeries(std::move(e)); });
}

auto BigPowerSeries::log() const -> Result<BigPowerSeries> {
    if (!(coeffs_[0] == BigRational::from_int(1))) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    // log(f) = integrate(f' / f); the constant term of the integral is 0.
    return derivative().and_then([&](const auto& deriv) -> Result<BigPowerSeries> {
        // c_0 == 1 != 0, so this cannot fail on the domain test
        return inverse().and_then([&](const auto& inv) { return deriv.multiply(inv); }).and_then([&](const auto& quotient) -> Result<BigPowerSeries> { return quotient.integrate(); });
    });
}

}  // namespace nimblecas
