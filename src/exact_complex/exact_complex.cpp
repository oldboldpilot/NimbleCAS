// Numbers a + b i with rational parts and their polynomials: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.exact_complex;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

using Q = BigRational;
using Coefficients = std::vector<ExactComplex>;

auto times_real(const ExactComplex& a, const Q& b) -> ExactComplex { return {a.re.multiply(b), a.im.multiply(b)}; }
// b is not 0.
auto over(const ExactComplex& a, const ExactComplex& b) -> ExactComplex { return a * b.inverse().value_or(ExactComplex{}); }
auto monic(const ExactComplexPoly& p) -> ExactComplexPoly { return p.is_zero() ? p : p.scaled(p.coefficients().back().inverse().value_or(ExactComplex{})); }
auto quotient_of(const ExactComplexPoly& a, const ExactComplexPoly& b) -> ExactComplexPoly {
    return a.divide(b).transform([](const auto& p) { return p.first; }).value_or(ExactComplexPoly{});
}
// The coefficients of p(z0 + h): repeated division by h.
auto moved(const ExactComplexPoly& p, const ExactComplex& z0) -> Coefficients {
    Coefficients c = p.coefficients();
    for (auto from = c.begin(); from != c.end(); ++from) {
        ExactComplex carry;
        for (auto at = c.end(); at != from;) {
            --at;
            carry = *at + carry * z0;
            *at = carry;
        }
    }
    return c;
}

}  // namespace

// --- Numbers ------------------------------------------------------------------------------------------

auto ExactComplex::conjugate() const -> ExactComplex { return {re, im.negate()}; }
auto ExactComplex::norm() const -> Q { return re.multiply(re).add(im.multiply(im)); }
auto ExactComplex::inverse() const -> Result<ExactComplex> {
    return norm().reciprocal().transform([&](const Q& r) { return times_real(conjugate(), r); });
}
auto ExactComplex::to_double() const -> std::complex<double> { return {re.to_double(), im.to_double()}; }
auto ExactComplex::to_string() const -> std::string {
    if (im.is_zero()) {
        return re.to_string();
    }
    const Q size = im.sign() < 0 ? im.negate() : im;
    const std::string part = size == Q::from_int(1) ? "i" : size.to_string() + " i";
    if (re.is_zero()) {
        return im.sign() < 0 ? "-" + part : part;
    }
    return std::format("{} {} {}", re.to_string(), im.sign() < 0 ? "-" : "+", part);
}
auto exact_complex(std::int64_t re, std::int64_t im) -> ExactComplex { return {Q::from_int(re), Q::from_int(im)}; }
auto operator+(const ExactComplex& a, const ExactComplex& b) -> ExactComplex { return {a.re.add(b.re), a.im.add(b.im)}; }
auto operator-(const ExactComplex& a, const ExactComplex& b) -> ExactComplex { return {a.re.subtract(b.re), a.im.subtract(b.im)}; }
auto operator-(const ExactComplex& a) -> ExactComplex { return {a.re.negate(), a.im.negate()}; }
auto operator*(const ExactComplex& a, const ExactComplex& b) -> ExactComplex {
    return {a.re.multiply(b.re).subtract(a.im.multiply(b.im)), a.re.multiply(b.im).add(a.im.multiply(b.re))};
}

// --- Polynomials --------------------------------------------------------------------------------------

ExactComplexPoly::ExactComplexPoly(Coefficients coefficients) : coefficients_(std::move(coefficients)) {
    while (!coefficients_.empty() && coefficients_.back().is_zero()) {
        coefficients_.pop_back();
    }
}
auto ExactComplexPoly::at(const ExactComplex& z) const -> ExactComplex {
    return std::ranges::fold_left(coefficients_ | std::views::reverse, ExactComplex{}, [&](const ExactComplex& v, const ExactComplex& c) { return v * z + c; });
}
auto ExactComplexPoly::derivative() const -> ExactComplexPoly {
    Coefficients out;
    std::int64_t k = 0;
    for (const ExactComplex& c : coefficients_) {
        if (k > 0) {
            out.push_back(times_real(c, Q::from_int(k)));
        }
        ++k;
    }
    return ExactComplexPoly{std::move(out)};
}
auto ExactComplexPoly::scaled(const ExactComplex& c) const -> ExactComplexPoly {
    return ExactComplexPoly{coefficients_ | std::views::transform([&](const ExactComplex& v) { return v * c; }) | std::ranges::to<std::vector>()};
}
auto ExactComplexPoly::reversed(std::int64_t n) const -> Result<ExactComplexPoly> {
    if (n < degree() || n > 100'000) {
        return make_error<ExactComplexPoly>(MathError::domain_error);
    }
    Coefficients out(static_cast<std::size_t>(std::max<std::int64_t>(n, 0)) + 1);
    std::ranges::transform(coefficients_, out.rbegin(), [](const ExactComplex& c) { return c.conjugate(); });
    return ExactComplexPoly{std::move(out)};
}
auto ExactComplexPoly::divide(const ExactComplexPoly& d) const -> Result<std::pair<ExactComplexPoly, ExactComplexPoly>> {
    if (d.is_zero()) {
        return make_error<std::pair<ExactComplexPoly, ExactComplexPoly>>(MathError::division_by_zero);
    }
    Coefficients rest = coefficients_;
    Coefficients quotient;
    while (rest.size() >= d.coefficients_.size()) {
        const ExactComplex c = over(rest.back(), d.coefficients_.back());
        quotient.push_back(c);
        auto to = rest.rbegin();
        for (const ExactComplex& v : d.coefficients_ | std::views::reverse) {
            *to = *to - c * v;
            ++to;
        }
        rest.pop_back();
    }
    std::ranges::reverse(quotient);
    return std::pair{ExactComplexPoly{std::move(quotient)}, ExactComplexPoly{std::move(rest)}};
}
auto ExactComplexPoly::to_string() const -> std::string {
    std::string out;
    std::int64_t k = 0;
    for (const ExactComplex& c : coefficients_) {
        if (!c.is_zero()) {
            const std::string power = k == 0 ? "" : k == 1 ? " z" : std::format(" z^{}", k);
            out += std::format("{}({}){}", out.empty() ? "" : " + ", c.to_string(), power);
        }
        ++k;
    }
    return out.empty() ? "0" : out;
}
auto operator+(const ExactComplexPoly& a, const ExactComplexPoly& b) -> ExactComplexPoly {
    Coefficients out = a.coefficients();
    out.resize(std::max(out.size(), b.coefficients().size()));
    auto to = out.begin();
    for (const ExactComplex& c : b.coefficients()) {
        *to = *to + c;
        ++to;
    }
    return ExactComplexPoly{std::move(out)};
}
auto operator-(const ExactComplexPoly& a, const ExactComplexPoly& b) -> ExactComplexPoly { return a + b.scaled(exact_complex(-1)); }
auto operator*(const ExactComplexPoly& a, const ExactComplexPoly& b) -> ExactComplexPoly {
    if (a.is_zero() || b.is_zero()) {
        return {};
    }
    Coefficients out(a.coefficients().size() + b.coefficients().size() - 1);
    auto start = out.begin();
    for (const ExactComplex& x : a.coefficients()) {
        auto to = start++;
        for (const ExactComplex& y : b.coefficients()) {
            *to = *to + x * y;
            ++to;
        }
    }
    return ExactComplexPoly{std::move(out)};
}
auto common_divisor(const ExactComplexPoly& a, const ExactComplexPoly& b) -> ExactComplexPoly {
    ExactComplexPoly x = monic(a);
    ExactComplexPoly y = monic(b);
    while (!y.is_zero()) {
        ExactComplexPoly rest = x.divide(y).transform([](const auto& p) { return monic(p.second); }).value_or(ExactComplexPoly{});
        x = std::exchange(y, std::move(rest));
    }
    return x;
}
auto by_multiplicity(const ExactComplexPoly& p) -> std::vector<ExactComplexPoly> {
    // Yun: with g the common divisor of p and p', p / g has every zero of p once.
    std::vector<ExactComplexPoly> out;
    if (p.degree() < 1) {
        return out;
    }
    const ExactComplexPoly whole = monic(p);
    const ExactComplexPoly g = common_divisor(whole, whole.derivative());
    ExactComplexPoly simple = quotient_of(whole, g);
    ExactComplexPoly rest = quotient_of(whole.derivative(), g) - simple.derivative();
    while (simple.degree() > 0) {
        const ExactComplexPoly factor = common_divisor(simple, rest);
        out.push_back(factor);
        simple = quotient_of(simple, factor);
        rest = quotient_of(rest, factor) - simple.derivative();
    }
    return out;
}

// --- Quotients ----------------------------------------------------------------------------------------

auto reduced(const ExactComplexQuotient& f) -> Result<ExactComplexQuotient> {
    if (f.denominator.is_zero()) {
        return make_error<ExactComplexQuotient>(MathError::division_by_zero);
    }
    const ExactComplexPoly g = common_divisor(f.numerator, f.denominator);
    const ExactComplexPoly below = quotient_of(f.denominator, g);
    ExactComplex first;
    for (const ExactComplex& c : below.coefficients() | std::views::reverse) {
        first = c.is_zero() ? first : c;
    }
    return first.inverse().transform([&](const ExactComplex& c) { return ExactComplexQuotient{quotient_of(f.numerator, g).scaled(c), below.scaled(c)}; });
}
auto value_at(const ExactComplexQuotient& f, const ExactComplex& z) -> Result<ExactComplex> {
    return f.denominator.at(z).inverse().transform([&](const ExactComplex& d) { return f.numerator.at(z) * d; });
}
auto taylor_series(const ExactComplexQuotient& f, const ExactComplex& z0, std::size_t count) -> Result<Coefficients> {
    if (count > 10'000) {
        return make_error<Coefficients>(MathError::not_implemented);
    }
    Coefficients top = moved(f.numerator, z0);
    const Coefficients below = moved(f.denominator, z0);
    return (below.empty() ? ExactComplex{} : below.front()).inverse().transform([&](const ExactComplex& first) {
        top.resize(std::max(top.size(), count));
        Coefficients out;
        for (const ExactComplex& t : top | std::views::take(static_cast<std::ptrdiff_t>(count))) {
            // t - the sum of below_j out_(k - j) for j >= 1
            ExactComplex sum = t;
            auto earlier = out.rbegin();
            for (const ExactComplex& b : below | std::views::drop(1) | std::views::take(std::ssize(out))) {
                sum = sum - b * *earlier;
                ++earlier;
            }
            out.push_back(sum * first);
        }
        return out;
    });
}

}  // namespace nimblecas
