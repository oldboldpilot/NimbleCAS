// Fuzz tests for nimblecas.laurent (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A series is read here as a map from exponent to coefficient over BigRational, with the
// exponent from which nothing is known. Products and inverses are checked against that reading,
// and an expansion of num/den by multiplying it by den.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.laurent;
import nimblecas.powerseries;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto widen(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}

struct Model {
    std::map<std::int64_t, BigRational> terms;
    std::int64_t end;  // the first unknown exponent

    auto at(std::int64_t k) const -> BigRational {
        const auto it = terms.find(k);
        return it == terms.end() ? BigRational{} : it->second;
    }
};

auto model(const Laurent& s) -> Model {
    Model m{{}, s.truncation_order()};
    std::int64_t k = s.order_min();
    for (const Rational& c : s.coefficients()) {
        m.terms[k++] = widen(c);
    }
    return m;
}

// s has exactly the values of `expected` on [from, to), and claims to know nothing beyond.
auto matches(const Laurent& s, const Model& expected, std::int64_t from, std::int64_t to) -> bool {
    if (s.order_min() != from || s.truncation_order() != to) {
        return false;
    }
    for (std::int64_t k = from; k < to; ++k) {
        if (!(widen(s.coefficient(k)) == expected.at(k))) {
            return false;
        }
    }
    return true;
}

auto refusal(MathError error, bool small) -> fuzz::Verdict {
    return !small && error == MathError::overflow
               ? fuzz::skip()
               : fuzz::Verdict{std::format("refused: {}", to_string_view(error))};
}

auto is_small(const std::vector<Rational>& v) -> bool {
    return v.size() <= 4 && std::ranges::all_of(v, [](const Rational& r) {
               return r.denominator() <= 3 && r.numerator() >= -3 && r.numerator() <= 3;
           });
}

auto series(std::int64_t low, std::vector<Rational> c) -> Laurent {
    if (c.empty()) {
        c.emplace_back();
    }
    return *Laurent::from_coeffs(low, std::move(c));
}

auto ring(std::int64_t i, const std::vector<Rational>& a, std::int64_t j,
          const std::vector<Rational>& b, const Rational& s) -> fuzz::Verdict {
    const auto f = series(i, a);
    const auto g = series(j, b);
    const auto x = model(f);
    const auto y = model(g);
    const bool small = is_small(a) && is_small(b) && is_small({s});
    const auto low = std::min(f.order_min(), g.order_min());
    const auto end = std::min(x.end, y.end);
    Model sum{{}, end};
    Model difference{{}, end};
    for (std::int64_t k = low; k < end; ++k) {
        sum.terms[k] = x.at(k).add(y.at(k));
        difference.terms[k] = x.at(k).subtract(y.at(k));
    }
    for (const auto& [r, expected] : {std::pair{f.add(g), sum}, {f.subtract(g), difference}}) {
        if (!r) {
            return refusal(r.error(), small);
        }
        if (!matches(*r, expected, low, end)) {
            return std::format("sum or difference: {}", r->to_string());
        }
    }
    const auto scaled = f.scale(s);
    Model times{{}, x.end};
    for (const auto& [k, c] : x.terms) {
        times.terms[k] = c.multiply(widen(s));
    }
    if (!scaled) {
        return refusal(scaled.error(), small);
    }
    if (!matches(*scaled, times, f.order_min(), x.end)) {
        return "scale";
    }
    const auto product = f.multiply(g);
    if (!product) {
        return refusal(product.error(), small);
    }
    const auto first = f.order_min() + g.order_min();
    const auto length = static_cast<std::int64_t>(std::min(f.size(), g.size()));
    Model cauchy{{}, first + length};
    for (const auto& [k, c] : x.terms) {
        for (const auto& [l, d] : y.terms) {
            const auto e = k + l;
            cauchy.terms[e] = cauchy.at(e).add(c.multiply(d));
        }
    }
    return holds(matches(*product, cauchy, first, first + length),
                 std::format("product {}", product->to_string()));
}

auto quotients(std::int64_t i, const std::vector<Rational>& a, std::int64_t j,
               const std::vector<Rational>& b) -> fuzz::Verdict {
    const auto f = series(i, a);
    const auto g = series(j, b);
    const auto inverse = g.inverse();
    const auto quotient = f.divide(g);
    const auto v = g.valuation();
    if (!v) {
        return holds(!inverse && !quotient && inverse == std::unexpected(MathError::domain_error),
                     "inverted zero");
    }
    const bool small = is_small(a) && is_small(b);
    if (!inverse) {
        return refusal(inverse.error(), small);
    }
    // g / g = 1 to the relative precision of g.
    const auto one = g.multiply(*inverse);
    if (!one) {
        return refusal(one.error(), small);
    }
    const auto known = g.truncation_order() - *v;
    if (inverse->order_min() != -*v || static_cast<std::int64_t>(inverse->size()) != known) {
        return "inverse has the wrong range";
    }
    // Where both are known, the product with g's significant part is 1.
    const auto unit = model(g);
    const auto reciprocal = model(*inverse);
    for (std::int64_t k = 0; k < known; ++k) {
        BigRational sum;
        for (std::int64_t l = 0; l <= k; ++l) {
            sum = sum.add(unit.at(*v + l).multiply(reciprocal.at(-*v + k - l)));
        }
        if (!(sum == BigRational::from_int(k == 0 ? 1 : 0))) {
            return "g times its inverse is not 1";
        }
    }
    if (!quotient) {
        return refusal(quotient.error(), small);
    }
    const auto expected = f.multiply(*inverse);
    return holds(expected && quotient->is_equal(*expected), "f / g is not f times 1/g");
}

auto structure(std::int64_t i, const std::vector<Rational>& a, std::int64_t k)
    -> fuzz::Verdict {
    const auto f = series(i, a);
    const auto m = model(f);
    const auto v = f.valuation();
    const auto principal = f.principal_part();
    const auto regular = f.regular_part();
    const auto residue = f.residue();
    std::optional<std::int64_t> first;
    for (const auto& [e, c] : m.terms) {
        if (!c.is_zero() && !first) {
            first = e;
        }
    }
    if (v.has_value() != first.has_value() || (v && *v != *first)) {
        return "valuation";
    }
    const auto size = static_cast<std::int64_t>(f.size());
    if (f.truncation_order() != f.order_min() + size || !(widen(f.coefficient(k)) == m.at(k))) {
        return "an accessor";
    }
    const bool negative = f.order_min() < 0;
    if (!principal ||
        !(negative ? matches(*principal, m, f.order_min(), std::min<std::int64_t>(0, m.end))
                   : principal->is_equal(*Laurent::zero(0, 1)))) {
        return "principal part";
    }
    if (!regular ||
        !(m.end > 0 ? matches(*regular, m, std::max<std::int64_t>(0, f.order_min()), m.end)
                    : regular->is_equal(*Laurent::zero(0, 1)))) {
        return "regular part";
    }
    if (f.order_min() > -1 || m.end > -1) {
        return holds(residue && widen(*residue) == m.at(-1), "residue");
    }
    return holds(!residue && residue == std::unexpected(MathError::domain_error),
                 "gave a residue it does not know");
}

auto text(std::int64_t i, const std::vector<Rational>& a, std::int64_t j,
          const std::vector<Rational>& b) -> fuzz::Verdict {
    const auto f = series(i, a);
    const auto g = series(j, b);
    std::string expected;
    for (const auto& [k, c] : model(f).terms) {
        if (c.is_zero()) {
            continue;
        }
        expected += expected.empty() ? "" : " + ";
        if (k == 0) {
            expected += c.to_string();
        } else {
            expected += c == BigRational::from_int(1) ? "" : c.to_string() + "*";
            expected += k == 1 ? "t" : std::format("t^{}", k);
        }
    }
    expected = (expected.empty() ? "0" : expected) +
               std::format(" + O(t^{})", f.truncation_order());
    const auto ca = f.coefficients();
    const auto cb = g.coefficients();
    return holds(f.to_string("t") == expected &&
                     f.is_equal(g) == (f.order_min() == g.order_min() &&
                                       std::ranges::equal(ca, cb)),
                 "text or equality");
}

auto factories(const Rational& c, std::int64_t exponent, std::int64_t low, std::int64_t n)
    -> fuzz::Verdict {
    const auto size = static_cast<std::size_t>(n);
    const auto zero = Laurent::zero(low, size);
    const auto constant = Laurent::constant(c, size);
    const auto one = Laurent::one(size);
    const auto monomial = Laurent::monomial(c, exponent, low, size);
    const auto lifted = PowerSeries::from_coeffs({c, c}, std::max<std::size_t>(size, 1));
    const auto laurent = Laurent::from_power_series(*lifted);
    if (!laurent || laurent->order_min() != 0 ||
        !std::ranges::equal(laurent->coefficients(), lifted->coefficients())) {
        return "from_power_series";
    }
    if (size == 0) {
        return holds(!zero && !constant && !one && !monomial, "accepted no terms");
    }
    const Model nothing{{}, 0};
    Model single{{{0, widen(c)}}, 0};
    Model unit{{{0, BigRational::from_int(1)}}, 0};
    Model term{{{exponent, widen(c)}}, 0};
    const bool inside = exponent >= low && exponent < low + n;
    return holds(zero && matches(*zero, nothing, low, low + n) && constant &&
                     matches(*constant, single, 0, n) && one && matches(*one, unit, 0, n) &&
                     monomial.has_value() == inside &&
                     (!monomial || matches(*monomial, term, low, low + n)),
                 "a factory");
}

// Exponents at the ends of int64 and lengths no memory holds are refused, not wrapped.
auto extremes(std::int64_t low, std::int64_t other, std::int64_t n) -> fuzz::Verdict {
    const auto size = static_cast<std::size_t>(n);
    const auto a = Laurent::from_coeffs(low, {Rational::from_int(1)});
    const auto b = Laurent::from_coeffs(other, {Rational::from_int(2)});
    const auto long_series = Laurent::zero(0, size);
    const auto expansion = Laurent::from_rational_function(
        RationalPoly::constant(Rational::from_int(1)),
        RationalPoly::constant(Rational::from_int(1)), Rational{}, size);
    if (n > (std::int64_t{1} << 22) || n < 0) {
        if (long_series || expansion || Laurent::one(size) ||
            Laurent::constant(Rational{}, size) || Laurent::monomial(Rational{}, 0, 0, size)) {
            return "accepted a length that cannot be held";
        }
    }
    if (!a || !b) {
        return fuzz::pass();  // the exponent range itself was refused
    }
    const auto sum = a->add(*b);
    const auto difference = a->subtract(*b);
    const auto product = a->multiply(*b);
    const auto inverse = a->inverse();
    static_cast<void>(a->principal_part());
    static_cast<void>(a->regular_part());
    static_cast<void>(a->residue());
    const auto wide = [](std::int64_t v) { return BigInt::from_i64(v); };
    // A sum of two single terms is known up to the lower truncation only, however far apart.
    const auto first = std::min(low, other);
    if (!sum || !difference || sum->order_min() != first || sum->size() != 1 ||
        difference->size() != 1) {
        return "sum of two distant terms";
    }
    if (product) {
        if (wide(low).add(wide(other)) != wide(product->order_min())) {
            return "a product exponent wrapped";
        }
    }
    return holds(!inverse || wide(inverse->order_min()) == wide(low).negate(),
                 "an inverse exponent wrapped");
}

auto expansion(const RationalPoly& num, const RationalPoly& den, const Rational& point,
               std::int64_t n) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const auto r = Laurent::from_rational_function(num, den, point, order);
    if (den.is_zero()) {
        return holds(!r && r.error() == (n == 0 ? MathError::domain_error
                                                : MathError::division_by_zero),
                     "divided by zero");
    }
    if (n == 0) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "no terms");
    }
    if (!r) {
        return refusal(r.error(), false);
    }
    if (num.is_zero()) {
        return holds(std::ranges::all_of(r->coefficients(),
                                         [](const Rational& c) { return c.is_zero(); }),
                     "0 / den is not 0");
    }
    // num(point + t) and den(point + t) by the binomial theorem.
    const auto shifted = [&](const RationalPoly& p) {
        Model m{{}, 0};
        std::int64_t degree = 0;
        for (const Rational& c : p.coefficients()) {
            BigRational term = widen(c);
            for (std::int64_t k = 0; k <= degree; ++k) {
                const auto rest = widen(point).pow(degree - k);
                m.terms[k] = m.at(k).add(term.multiply(*rest));
                term = *term.multiply(BigRational::from_int(degree - k))
                            .divide(BigRational::from_int(k + 1));
            }
            ++degree;
        }
        std::erase_if(m.terms, [](const auto& e) { return e.second.is_zero(); });
        return m;
    };
    const auto top = shifted(num);
    const auto bottom = shifted(den);
    const auto vp = top.terms.begin()->first;
    const auto vq = bottom.terms.begin()->first;
    if (r->order_min() != vp - vq || static_cast<std::int64_t>(r->size()) != n) {
        return std::format("wrong range: {}", r->to_string());
    }
    const auto q = model(*r);
    for (std::int64_t k = 0; k < n; ++k) {
        BigRational sum;
        for (std::int64_t l = 0; l <= k; ++l) {
            sum = sum.add(bottom.at(vq + l).multiply(q.at(vp - vq + k - l)));
        }
        if (!(sum == top.at(vp + k))) {
            return std::format("{} times the denominator is not the numerator", r->to_string());
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto c = fuzz::rationals();
    const auto small = fuzz::small_rationals(3);
    const auto v = fuzz::mixed(fuzz::vectors_of(small, 0, 4), fuzz::vectors_of(c, 0, 6), 0.3);
    const auto i = fuzz::integers(-5, 5);
    constexpr auto low = std::numeric_limits<std::int64_t>::min();
    constexpr auto high = std::numeric_limits<std::int64_t>::max();
    const auto edge = fuzz::one_of(std::vector<std::int64_t>{
        low, low + 1, -(std::int64_t{1} << 40), -3, 0, 3, std::int64_t{1} << 40, high - 2,
        high - 1, high});
    const auto length = fuzz::one_of(std::vector<std::int64_t>{
        -1, 1, 4, (std::int64_t{1} << 22) + 1, std::int64_t{1} << 40, high});
    const auto poly = fuzz::rational_polys(3, fuzz::small_rationals(4));
    return fuzz::Suite("fuzz: nimblecas.laurent", 800)
        .law("ring", ring, i, v, i, v, c)
        .law("quotients", quotients, i, v, i, v)
        .law("structure", structure, i, v, fuzz::integers(-9, 9))
        .law("text", text, i, v, i, v)
        .law("factories", factories, c, fuzz::integers(-7, 7), i, fuzz::integers(0, 5))
        .law("extremes", extremes, edge, edge, length)
        .law("expansion", expansion, poly, poly, fuzz::small_rationals(3), fuzz::integers(0, 6))
        .run();
}
