// Exact power rule for the fractional integral and derivatives.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fractional;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.doubledouble;
import nimblecas.ratpoly.rational;
import :gamma;

namespace nimblecas {
namespace {

constexpr std::int64_t kShiftLimit = 40;

auto is_pole(const Rational& r) -> bool { return r.is_integer() && r.numerator() <= 0; }

auto key(const Rational& r) {
    return std::tuple{static_cast<double>(r.numerator()) / static_cast<double>(r.denominator()),
                      r.numerator(), r.denominator()};
}

auto key(const FractionalTerm& t) {
    const GammaRatio g =
        t.gamma.value_or(GammaRatio{Rational::from_int(1), Rational::from_int(1)});
    return std::tuple{key(t.exponent), key(g.numerator), key(g.denominator)};
}

// Gamma(a) = factor * Gamma(r) with r in (0, 1]; nullopt when the factor does not fit or the
// shift is long. `a` is not a pole.
struct Reduced {
    Rational factor;
    Rational argument;
};

auto reduce(const Rational& a) -> std::optional<Reduced> {
    const std::int64_t n = a.numerator();
    const std::int64_t d = a.denominator();
    // shift = ceil(a) - 1
    const std::int64_t shift = n / d + (n % d > 0 ? 1 : 0) - 1;
    if (shift > kShiftLimit || shift < -kShiftLimit) {
        return std::nullopt;
    }
    const auto argument = a.subtract(Rational::from_int(shift));
    if (!argument) {
        return std::nullopt;
    }
    Result<Rational> product = Rational::from_int(1);
    for (std::int64_t k = std::min<std::int64_t>(shift, 0);
         k < std::max<std::int64_t>(shift, 0) && product; ++k) {
        const auto factor = argument->add(Rational::from_int(k));
        product = factor ? product->multiply(*factor) : factor;
    }
    if (product && shift < 0) {
        product = Rational::from_int(1).divide(*product);
    }
    if (!product) {
        return std::nullopt;
    }
    return Reduced{*product, *argument};
}

// The canonical form of coefficient * Gamma(top) / Gamma(bottom) * x^exponent: both arguments
// in (0, 1], so that equal values have equal terms. An argument whose factor does not fit is
// kept as given.
auto canonical(Rational coefficient, Rational top, Rational bottom, const Rational& exponent)
    -> FractionalTerm {
    if (const auto a = reduce(top)) {
        if (const auto c = coefficient.multiply(a->factor)) {
            coefficient = *c;
            top = a->argument;
        }
    }
    if (const auto b = reduce(bottom)) {
        if (const auto c = coefficient.divide(b->factor)) {
            coefficient = *c;
            bottom = b->argument;
        }
    }
    FractionalTerm term{coefficient, GammaRatio{top, bottom}, exponent};
    if (top == bottom) {
        term.gamma.reset();
    }
    return term;
}

auto to_dd(std::int64_t v) -> DoubleDouble {
    // Exact for every int64: the high and low 32 bits are each exact doubles.
    const auto high = static_cast<double>(v >> 32) * 4294967296.0;
    const auto low = static_cast<double>(v & 0xffffffff);
    return two_sum(high, low);
}

auto to_dd(const Rational& r) -> DoubleDouble {
    return to_dd(r.numerator()).divide(to_dd(r.denominator())).value_or(DoubleDouble{});
}

struct Magnitude {
    int sign{};
    DoubleDouble log_abs{};
};

// The constant coefficient * Gamma(a) / Gamma(b) of a term.
auto constant(const FractionalTerm& term) -> Result<Magnitude> {
    DoubleDouble c = to_dd(term.coefficient);
    Magnitude out{c.hi < 0.0 ? -1 : 1, {}};
    out.log_abs = dd::log(c.hi < 0.0 ? c.negate() : c);
    if (term.gamma) {
        const DoubleDouble a = to_dd(term.gamma->numerator);
        const DoubleDouble b = to_dd(term.gamma->denominator);
        // Beyond this the logarithms cancel too far in double-double, and the recurrence that
        // reaches Stirling's range is too long.
        if (a.hi > 1e9 || std::abs(b.hi) > 1e9 || b.hi < -1000.0) {
            return make_error<Magnitude>(MathError::not_implemented);
        }
        const dd::Signed top = dd::reciprocal_gamma(a);
        const dd::Signed bottom = dd::reciprocal_gamma(b);
        out.sign *= top.sign * bottom.sign;
        out.log_abs = out.log_abs.add(bottom.log_abs).subtract(top.log_abs);
    }
    return out;
}

auto show(const Rational& r) -> std::string { return r.to_string(); }

}  // namespace

auto PowerSum::collect(std::vector<FractionalTerm> terms) -> Result<PowerSum> {
    std::ranges::sort(terms, {}, [](const FractionalTerm& t) { return key(t); });
    PowerSum out;
    return try_for_each(terms, [&](const FractionalTerm& term) -> Result<void> {
        const auto branch = [&]() -> Result<void> {
            if (!out.terms_.empty() && out.terms_.back().exponent == term.exponent &&
                out.terms_.back().gamma == term.gamma) {
                return out.terms_.back().coefficient.add(term.coefficient).transform([&](const auto& sum) {
                    out.terms_.back().coefficient = sum;
                    if (sum.is_zero()) {
                        out.terms_.pop_back();
                    }
                });
            } else if (!term.coefficient.is_zero()) {
                out.terms_.push_back(term);
            }
            return {};
        };
        return branch();
    }).and_then([&]() -> Result<PowerSum> { return std::move(out); });
}

auto PowerSum::make(std::span<const PowerTerm> terms) -> Result<PowerSum> {
    std::vector<FractionalTerm> built;
    built.reserve(terms.size());
    for (const PowerTerm& t : terms) {
        built.push_back({t.coefficient, std::nullopt, t.exponent});
    }
    return collect(std::move(built));
}

auto PowerSum::add(const PowerSum& other) const -> Result<PowerSum> {
    std::vector<FractionalTerm> all = terms_;
    all.insert(all.end(), other.terms_.begin(), other.terms_.end());
    return collect(std::move(all));
}

auto PowerSum::scale(const Rational& factor) const -> Result<PowerSum> {
    std::vector<FractionalTerm> all = terms_;
    return try_for_each(all, [&](FractionalTerm& t) -> Result<void> {
        return t.coefficient.multiply(factor).transform(assign_to(t.coefficient));
    }).and_then([&]() -> Result<PowerSum> { return collect(std::move(all)); });
}

auto PowerSum::apply(Rule rule, const Rational& order) const -> Result<PowerSum> {
    const auto fail = [](MathError e) { return make_error<PowerSum>(e); };
    if (order.numerator() < 0) {
        return fail(MathError::domain_error);
    }
    if (order.is_zero()) {
        if (std::ranges::any_of(terms_, [](const FractionalTerm& t) {
                return t.exponent.numerator() <= -t.exponent.denominator();
            })) {
            return fail(MathError::domain_error);
        }
        return *this;
    }
    const Rational one = Rational::from_int(1);
    const std::int64_t n = order.numerator() / order.denominator() +
                           (order.numerator() % order.denominator() != 0 ? 1 : 0);
    std::vector<FractionalTerm> out;
    out.reserve(terms_.size());
    return try_find_first(terms_, [&](const FractionalTerm& term) -> Result<std::optional<PowerSum>> {
        const Rational p = term.exponent;
        if (p.numerator() <= -p.denominator()) {
            return fail(MathError::domain_error);
        }
        if (rule == Rule::caputo) {
            if (p.is_integer() && p.numerator() >= 0 && p.numerator() < n) {
                return {};
            }
            const auto above = p.subtract(Rational::from_int(n - 1));
            if (!above) {
                return fail(above.error());
            }
            if (above->numerator() <= 0) {
                return fail(MathError::domain_error);
            }
        }
        const auto exponent = rule == Rule::integral ? p.add(order) : p.subtract(order);
        const auto numerator = p.add(one);
        if (!exponent || !numerator) {
            return fail(MathError::overflow);
        }
        const auto denominator = exponent->add(one);
        if (!denominator) {
            return fail(denominator.error());
        }
        if (is_pole(*denominator)) {
            return {};
        }
        // The term's own ratio is Gamma(u) / Gamma(v) with v = p + 1, possibly reduced, so
        // Gamma(p+1) cancels it.
        Rational coefficient = term.coefficient;
        Rational top = *numerator;
        if (term.gamma) {
            top = term.gamma->numerator;
            if (!(term.gamma->denominator == *numerator)) {
                const auto shifted = reduce(*numerator);
                if (!shifted) {
                    return fail(MathError::overflow);
                }
                const auto c = coefficient.multiply(shifted->factor);
                if (!c) {
                    return fail(c.error());
                }
                coefficient = *c;
            }
        }
        out.push_back(canonical(coefficient, top, *denominator, *exponent));
        return {};
    }).and_then([&](auto decided) -> Result<PowerSum> {
        if (decided) {
            return *std::move(decided);
        }
        return collect(std::move(out));
    });
}

auto PowerSum::integral(const Rational& order) const -> Result<PowerSum> {
    return apply(Rule::integral, order);
}

auto PowerSum::derivative(const Rational& order) const -> Result<PowerSum> {
    return apply(Rule::derivative, order);
}

auto PowerSum::caputo(const Rational& order) const -> Result<PowerSum> {
    return apply(Rule::caputo, order);
}

auto PowerSum::evaluate(double x) const -> Result<double> {
    if (!(x >= 0.0) || !std::isfinite(x)) {
        return make_error<double>(MathError::domain_error);
    }
    DoubleDouble sum{};
    double absolute = 0.0;
    bool lost = false;
    return try_for_each(terms_, [&](const FractionalTerm& term) -> Result<void> {
        if (x == 0.0 && term.exponent.numerator() < 0) {
            return make_error<void>(MathError::domain_error);
        }
        if (x == 0.0 && !term.exponent.is_zero()) {
            return {};
        }
        return constant(term).and_then([&](const auto& c) -> Result<void> {
            DoubleDouble exponent = c.log_abs;
            if (x != 0.0) {
                exponent = exponent.add(dd::log(DoubleDouble::from_double(x))
                                            .multiply(to_dd(term.exponent)));
            }
            if (!(exponent.hi < 709.7)) {
                return make_error<void>(MathError::overflow);
            }
            DoubleDouble value = dd::exp(exponent);
            lost = lost || value.hi < std::numeric_limits<double>::min();
            absolute += value.hi;
            sum = sum.add(c.sign < 0 ? value.negate() : value);
            return {};
        });
    }).and_then([&]() -> Result<double> {
        // Double-double carries these logarithms to about 1e-24 relative in the worst case.
        if (sum.hi != 0.0 && 1e-24 * absolute > 1e-13 * std::abs(sum.hi)) {
            return make_error<double>(MathError::not_converged);
        }
        // A term below the normal range is harmless only beside a much larger sum.
        if (lost && std::abs(sum.hi) < 1e-290) {
            return make_error<double>(MathError::overflow);
        }
        if (!std::isfinite(sum.hi)) {
            return make_error<double>(MathError::overflow);
        }
        return sum.hi;
    });
}

auto PowerSum::to_string() const -> std::string {
    std::string out;
    for (const FractionalTerm& t : terms_) {
        out += out.empty() ? "" : " + ";
        out += std::format("({})", show(t.coefficient));
        if (t.gamma) {
            out += std::format(" Gamma({})/Gamma({})", show(t.gamma->numerator),
                               show(t.gamma->denominator));
        }
        out += std::format(" x^({})", show(t.exponent));
    }
    return out.empty() ? "0" : out;
}

}  // namespace nimblecas
