// Implementation of nimblecas.ratpoly.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro, which import std does not have

module nimblecas.ratpoly;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.polynomial;

namespace nimblecas {
namespace {

[[nodiscard]] auto add_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_add_overflow(a, b, &out);
}
[[nodiscard]] auto mul_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_mul_overflow(a, b, &out);
}

constexpr std::int64_t int64_min = std::numeric_limits<std::int64_t>::min();

// std::gcd is UB when an argument is INT64_MIN (its magnitude is unrepresentable).
[[nodiscard]] auto checked_gcd(std::int64_t a, std::int64_t b) -> std::optional<std::int64_t> {
    if (a == int64_min || b == int64_min) {
        return std::nullopt;
    }
    return std::gcd(a, b);
}

}  // namespace

// --- Rational ---------------------------------------------------------------

auto Rational::make(std::int64_t num, std::int64_t den) -> Result<Rational> {
    if (den == 0) {
        return make_error<Rational>(MathError::division_by_zero);
    }
    // Normalise the sign onto the numerator so the denominator is positive. Negating
    // INT64_MIN overflows, so reject any INT64_MIN operand up front.
    if (num == int64_min || den == int64_min) {
        return make_error<Rational>(MathError::overflow);
    }
    if (den < 0) {
        num = -num;
        den = -den;
    }
    const auto g = checked_gcd(num, den);  // both magnitudes now representable
    if (!g) {
        return make_error<Rational>(MathError::overflow);
    }
    const std::int64_t d = *g;  // gcd(num, den) >= 1 here (den > 0)
    return Rational{num / d, den / d};
}

auto Rational::from_int(std::int64_t v) -> Rational {
    return Rational{v, 1};
}

// Common factors are cancelled before anything is multiplied. A product overflows only if its reduced
// value does not fit; a sum, if that or the numerator over the least common denominator does not.
auto Rational::add(const Rational& o) const -> Result<Rational> {
    const std::int64_t shared = std::gcd(den_, o.den_);
    std::int64_t t1 = 0;
    std::int64_t t2 = 0;
    std::int64_t num = 0;
    std::int64_t den = 0;
    if (mul_ov(num_, o.den_ / shared, t1) || mul_ov(o.num_, den_ / shared, t2) || add_ov(t1, t2, num)) {
        return make_error<Rational>(MathError::overflow);
    }
    // Only a factor of `shared` can still cancel. The remainder keeps INT64_MIN out of std::gcd.
    const std::int64_t left = std::gcd(num % shared, shared);
    if (mul_ov(den_ / shared, o.den_ / left, den)) {
        return make_error<Rational>(MathError::overflow);
    }
    return make(num / left, den);
}

auto Rational::subtract(const Rational& o) const -> Result<Rational> {
    auto neg = o.negate();
    if (!neg) {
        return neg;
    }
    return add(*neg);
}

auto Rational::multiply(const Rational& o) const -> Result<Rational> {
    const std::int64_t g1 = std::gcd(num_ % o.den_, o.den_);
    const std::int64_t g2 = std::gcd(o.num_ % den_, den_);
    std::int64_t num = 0;
    std::int64_t den = 0;
    if (mul_ov(num_ / g1, o.num_ / g2, num) || mul_ov(den_ / g2, o.den_ / g1, den)) {
        return make_error<Rational>(MathError::overflow);
    }
    return make(num, den);
}

auto Rational::divide(const Rational& o) const -> Result<Rational> {
    return make(o.den_, o.num_).and_then([this](const Rational& inverse) { return multiply(inverse); });
}

auto Rational::negate() const -> Result<Rational> {
    if (num_ == int64_min) {
        return make_error<Rational>(MathError::overflow);
    }
    return Rational{-num_, den_};  // already canonical (den_ > 0, gcd unchanged)
}

auto Rational::to_string() const -> std::string {
    return den_ == 1 ? std::format("{}", num_) : std::format("{}/{}", num_, den_);
}

// --- RationalPoly ------------------------------------------------------------

namespace {

// x = f(x, y) for the pairs of `values` and `others`, as far as the shorter one goes.
template <typename F>
[[nodiscard]] auto update_pairs(std::span<Rational> values, std::span<const Rational> others, F f) -> Result<void> {
    return try_for_each(std::views::zip(values, others), [&](const auto& pair) {
        auto& [x, y] = pair;
        return f(x, y).transform(assign_to(x));
    });
}

[[nodiscard]] auto trim(std::vector<Rational> c) -> std::vector<Rational> {
    while (!c.empty() && c.back().is_zero()) {
        c.pop_back();
    }
    return c;
}

}  // namespace

auto RationalPoly::from_coeffs(std::vector<Rational> coeffs) -> RationalPoly {
    return RationalPoly{trim(std::move(coeffs))};
}

auto RationalPoly::from_polynomial(const Polynomial& p) -> RationalPoly {
    std::vector<Rational> c;
    c.reserve(p.coefficients().size());
    for (const std::int64_t v : p.coefficients()) {
        c.push_back(Rational::from_int(v));
    }
    return RationalPoly{std::move(c)};  // already trimmed (p is trimmed)
}

auto RationalPoly::constant(const Rational& c) -> RationalPoly {
    if (c.is_zero()) {
        return RationalPoly{};
    }
    return RationalPoly{std::vector<Rational>{c}};
}

auto RationalPoly::monomial(const Rational& coeff, std::size_t degree) -> RationalPoly {
    if (coeff.is_zero()) {
        return RationalPoly{};
    }
    assert(degree < std::numeric_limits<std::size_t>::max() && "monomial degree too large");
    std::vector<Rational> c(degree + 1);  // Rational{} default is 0/1
    c[degree] = coeff;
    return RationalPoly{std::move(c)};
}

auto RationalPoly::add(const RationalPoly& o) const -> Result<RationalPoly> {
    std::vector<Rational> r(std::max(coeffs_.size(), o.coeffs_.size()));
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        r[i] = coeffs_[i];
    }
    return update_pairs(r, o.coeffs_, [](const Rational& x, const Rational& y) { return x.add(y); }).transform([&] { return from_coeffs(std::move(r)); });
}

auto RationalPoly::subtract(const RationalPoly& o) const -> Result<RationalPoly> {
    std::vector<Rational> r(std::max(coeffs_.size(), o.coeffs_.size()));
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        r[i] = coeffs_[i];
    }
    return update_pairs(r, o.coeffs_, [](const Rational& x, const Rational& y) { return x.subtract(y); }).transform([&] { return from_coeffs(std::move(r)); });
}

auto RationalPoly::scale(const Rational& s) const -> Result<RationalPoly> {
    if (s.is_zero()) {
        return RationalPoly{};
    }
    return try_transform(coeffs_, [&](const Rational& c) { return c.multiply(s); }).transform(from_coeffs);
}

auto RationalPoly::multiply(const RationalPoly& o) const -> Result<RationalPoly> {
    if (is_zero() || o.is_zero()) {
        return RationalPoly{};
    }
    // Guard the result-width computation itself against std::size_t wrap before
    // allocating (both operands are non-empty here).
    if (coeffs_.size() > std::numeric_limits<std::size_t>::max() - o.coeffs_.size()) {
        return make_error<RationalPoly>(MathError::overflow);
    }
    std::vector<Rational> r(coeffs_.size() + o.coeffs_.size() - 1);
    std::span<Rational> from_here = r;
    return try_for_each(coeffs_, [&](const Rational& a) {
        const std::span<Rational> target = std::exchange(from_here, from_here.subspan(1));
        return update_pairs(target, o.coeffs_, [&](const Rational& sum, const Rational& b) { return a.multiply(b).and_then([&](const Rational& term) { return sum.add(term); }); });
    }).transform([&] { return from_coeffs(std::move(r)); });
}

auto RationalPoly::monic() const -> Result<RationalPoly> {
    if (is_zero()) {
        return RationalPoly{};
    }
    const Rational lc = leading_coefficient();
    if (lc == Rational::from_int(1)) {
        return *this;
    }
    return Rational::from_int(1).divide(lc).and_then([this](const Rational& inverse) { return scale(inverse); });
}

auto RationalPoly::divide(const RationalPoly& divisor) const -> Result<RationalDivMod> {
    if (divisor.is_zero()) {
        return make_error<RationalDivMod>(MathError::division_by_zero);
    }
    if (degree() < divisor.degree()) {
        return RationalDivMod{.quotient = RationalPoly{}, .remainder = *this};
    }
    const Rational lc_b = divisor.leading_coefficient();
    std::vector<Rational> quotient(coeffs_.size() - divisor.coeffs_.size() + 1);
    std::vector<Rational> r = coeffs_;
    // From the highest power down: r -= q x^k divisor removes the coefficient at the end of the window.
    return try_for_each(std::views::iota(0UZ, quotient.size()) | std::views::reverse, [&](std::size_t k) {
        const std::span<Rational> window = std::span{r}.subspan(k, divisor.coeffs_.size());
        if (window.back().is_zero()) {
            return Result<void>{};
        }
        return window.back().divide(lc_b).and_then([&](const Rational& q) {
            quotient[k] = q;
            return update_pairs(window, divisor.coeffs_, [&](const Rational& x, const Rational& b) { return q.multiply(b).and_then([&](const Rational& term) { return x.subtract(term); }); });
        });
    }).transform([&] { return RationalDivMod{.quotient = from_coeffs(std::move(quotient)), .remainder = from_coeffs(std::move(r))}; });
}

auto RationalPoly::gcd(const RationalPoly& o) const -> Result<RationalPoly> {
    using Pair = std::pair<RationalPoly, RationalPoly>;
    const auto step = [](Pair p) {
        return p.first.divide(p.second).transform([&](RationalDivMod d) { return Pair{std::move(p.second), std::move(d.remainder)}; });
    };
    // Monic, or 0 when both are 0.
    return try_while(Pair{*this, o}, [](const Pair& p) { return !p.second.is_zero(); }, step).and_then([](const Pair& p) { return p.first.monic(); });
}

auto RationalPoly::derivative() const -> Result<RationalPoly> {
    if (coeffs_.size() <= 1) {
        return RationalPoly{};
    }
    // The exponent i is cast to int64 below; guard the (physically unreachable) case
    // of a degree beyond INT64_MAX so the cast can never wrap.
    if (coeffs_.size() > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max())) {
        return make_error<RationalPoly>(MathError::overflow);
    }
    return try_transform(coeffs_ | std::views::drop(1), [i = std::int64_t{0}](const Rational& c) mutable { return c.multiply(Rational::from_int(++i)); }).transform(from_coeffs);
}

auto RationalPoly::to_polynomial() const -> Result<Polynomial> {
    std::vector<std::int64_t> c(coeffs_.size());
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        if (!coeffs_[i].is_integer()) {
            return make_error<Polynomial>(MathError::domain_error);
        }
        c[i] = coeffs_[i].numerator();
    }
    return Polynomial{std::move(c)};
}

auto RationalPoly::to_string(std::string_view var) const -> std::string {
    if (coeffs_.empty()) {
        return "0";
    }
    std::string out;
    bool first = true;
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        if (coeffs_[i].is_zero()) {
            continue;
        }
        if (!first) {
            out += " + ";
        }
        first = false;
        const std::string c = coeffs_[i].to_string();
        if (i == 0) {
            out += c;
        } else if (i == 1) {
            out += std::format("({})*{}", c, var);
        } else {
            out += std::format("({})*{}^{}", c, var, i);
        }
    }
    return out;
}

}  // namespace nimblecas
