// Fuzz tests for nimblecas.bigalgpoly (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Coefficients are elements of a quadratic or cubic field (nimblecas.bigalgnum, which has its
// own reference tests). Polynomials are checked against the definitions written out on vectors
// of elements, and division and gcd against the identities that define them.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigalgnum;
import nimblecas.bigalgpoly;
import nimblecas.bigratpoly;
import nimblecas.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;

namespace {

using Field = BigNumberField;
using Number = BigAlgebraicNumber;
using P = BigAlgebraicPoly;
using Coeff = BigRational;
using Base = BigRationalPoly;
using V = std::vector<Number>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integers(const std::vector<std::int64_t>& c) -> Base {
    std::vector<Coeff> out;
    for (const std::int64_t v : c) {
        out.push_back(Coeff::from_int(v));
    }
    return Base::from_coeffs(std::move(out));
}

// x^2 - 2, x^2 + 1, x^2 + x + 1, x^3 - 2 and x - 3.
auto field_of(std::int64_t pick) -> Field {
    const std::vector<std::vector<std::int64_t>> moduli{
        {-2, 0, 1}, {1, 0, 1}, {1, 1, 1}, {-2, 0, 0, 1}, {-3, 1}};
    return *Field::create(integers(moduli.at(static_cast<std::size_t>(pick))));
}

// Coefficient i is u_i + v_i a.
auto elements(const Field& f, const std::vector<std::int64_t>& c) -> V {
    V out;
    for (auto it = c.begin(); it != c.end(); ++it) {
        const auto u = *it;
        const auto v = std::next(it) == c.end() ? std::int64_t{0} : *++it;
        out.push_back(*f.from_poly(integers({u, v})));
    }
    return out;
}

auto trimmed(V v) -> V {
    while (!v.empty() && v.back().is_zero()) {
        v.pop_back();
    }
    return v;
}

auto same(const P& p, const V& expected) -> bool {
    const auto c = p.coefficients();
    const auto t = trimmed(expected);
    return std::ranges::equal(c, t, [](const Number& a, const Number& b) { return a.is_equal(b); });
}

auto product(const Field& f, const V& a, const V& b) -> V {
    if (a.empty() || b.empty()) {
        return {};
    }
    V out(a.size() + b.size() - 1, f.zero());
    for (std::size_t i = 0; i < a.size(); ++i) {
        auto target = out.begin() + static_cast<std::ptrdiff_t>(i);
        for (auto y = b.begin(); y != b.end(); ++y, ++target) {
            *target = *target->add(*a.at(i).multiply(*y));
        }
    }
    return out;
}

auto refusal(MathError error) -> fuzz::Verdict {
    return false && error == MathError::overflow ? fuzz::skip()
                     : fuzz::Verdict{std::format("refused: {}", to_string_view(error))};
}

auto is(const Result<P>& r, const V& expected, std::string_view name) -> fuzz::Verdict {
    if (!r) {
        return refusal(r.error());
    }
    return holds(same(*r, expected), std::format("{}: wrong coefficients", name));
}

auto first_of(std::initializer_list<fuzz::Verdict> verdicts) -> fuzz::Verdict {
    for (const auto& v : verdicts) {
        if (v && *v != fuzz::Suite::kSkipped) {
            return v;
        }
    }
    return fuzz::pass();
}

auto ring(std::int64_t pick, const std::vector<std::int64_t>& a,
          const std::vector<std::int64_t>& b, std::int64_t u, std::int64_t v) -> fuzz::Verdict {
    const auto f = field_of(pick);
    const auto x = elements(f, a);
    const auto y = elements(f, b);
    const auto p = P::from_coeffs(f, x);
    const auto q = P::from_coeffs(f, y);
    if (!p || !q || !same(*p, x)) {
        return "from_coeffs";
    }
    const auto s = *f.from_poly(integers({u, v}));
    V sum(std::max(x.size(), y.size()), f.zero());
    V difference = sum;
    for (std::size_t i = 0; i < sum.size(); ++i) {
        const auto l = i < x.size() ? x.at(i) : f.zero();
        const auto r = i < y.size() ? y.at(i) : f.zero();
        sum.at(i) = *l.add(r);
        difference.at(i) = *l.subtract(r);
    }
    V scaled;
    V derivative;
    Number value = f.zero();
    Number power = f.one();
    std::int64_t i = 0;
    for (const Number& c : x) {
        scaled.push_back(*c.multiply(s));
        value = *value.add(*c.multiply(power));
        power = *power.multiply(s);
        if (i > 0) {
            derivative.push_back(*c.multiply(f.from_bigrational(Coeff::from_int(i))));
        }
        ++i;
    }
    const auto at = p->evaluate(s);
    if (!at || !at->is_equal(value)) {
        return "evaluate";
    }
    return first_of({is(p->add(*q), sum, "add"), is(p->subtract(*q), difference, "subtract"),
                     is(p->multiply(*q), product(f, x, y), "multiply"),
                     is(p->scale(s), scaled, "scale"),
                     is(p->derivative(), derivative, "derivative")});
}

auto division(std::int64_t pick, const std::vector<std::int64_t>& a,
              const std::vector<std::int64_t>& b) -> fuzz::Verdict {
    const auto f = field_of(pick);
    const auto p = *P::from_coeffs(f, elements(f, a));
    const auto q = *P::from_coeffs(f, elements(f, b));
    const auto r = p.divide(q);
    const auto monic = q.monic();
    if (q.is_zero()) {
        return holds(!r && !monic && r == std::unexpected(MathError::division_by_zero) &&
                         monic == std::unexpected(MathError::division_by_zero),
                     "divided by zero");
    }
    if (!monic) {
        return refusal(monic.error());
    }
    if (monic->degree() != q.degree() || !monic->leading_coefficient().is_one()) {
        return "monic";
    }
    if (!r) {
        return refusal(r.error());
    }
    if (r->remainder.degree() >= q.degree()) {
        return "the remainder is not smaller than the divisor";
    }
    const auto back = r->quotient.multiply(q);
    const auto sum = back ? back->add(r->remainder) : back;
    if (!sum) {
        return refusal(sum.error());
    }
    return holds(sum->is_equal(p), "q d + r != p");
}

auto common(std::int64_t pick, const std::vector<std::int64_t>& a,
            const std::vector<std::int64_t>& b, const std::vector<std::int64_t>& c)
    -> fuzz::Verdict {
    const auto f = field_of(pick);
    const auto g = *P::from_coeffs(f, elements(f, c));
    const auto x = P::from_coeffs(f, elements(f, a))->multiply(g);
    const auto y = P::from_coeffs(f, elements(f, b))->multiply(g);
    if (!x || !y) {
        return fuzz::skip();
    }
    const auto h = x->gcd(*y);
    if (!h) {
        return refusal(h.error());
    }
    if (x->is_zero() && y->is_zero()) {
        return holds(h->is_zero(), "gcd(0, 0)");
    }
    if (h->is_zero() || !h->leading_coefficient().is_one()) {
        return "the gcd is not monic";
    }
    // h divides both, and g divides h.
    for (const auto& [top, bottom] : {std::pair{*x, *h}, {*y, *h}, {*h, g}}) {
        if (bottom.is_zero()) {
            continue;
        }
        const auto d = top.divide(bottom);
        if (!d) {
            return refusal(d.error());
        }
        if (!d->remainder.is_zero()) {
            return "not a greatest common divisor";
        }
    }
    return fuzz::pass();
}

auto parts(std::int64_t pick, std::int64_t other, const std::vector<std::int64_t>& a,
           std::int64_t i) -> fuzz::Verdict {
    const auto f = field_of(pick);
    const auto g = field_of(other);
    const auto x = elements(f, a);
    const auto p = *P::from_coeffs(f, x);
    const auto t = trimmed(x);
    const auto at = static_cast<std::size_t>(i);
    const auto base = integers(a);
    const auto embedded = P::embed(f, base);
    V constants;
    for (const Coeff& c : base.coefficients()) {
        constants.push_back(f.from_bigrational(c));
    }
    std::string text;
    for (std::size_t k = t.size(); k-- > 0;) {
        if (t.at(k).is_zero()) {
            continue;
        }
        text += text.empty() ? "" : " + ";
        text += "(" + t.at(k).to_string("b") + ")";
        text += k == 0 ? "" : k == 1 ? "*t" : std::format("*t^{}", k);
    }
    const bool alike = pick == other;
    const auto q = P::zero(g);
    const auto foreign = g.one();
    const auto lead = p.leading_coefficient();
    if (!(p.field().is_same(f) && p.is_zero() == t.empty() &&
          p.degree() == static_cast<std::int64_t>(t.size()) - 1 &&
          p.coefficient(at).is_equal(at < t.size() ? t.at(at) : f.zero()) &&
          lead.is_equal(t.empty() ? f.zero() : t.back()) && same(embedded, constants) &&
          same(P::zero(f), {}) && p.is_equal(p) && p.is_equal(P::zero(f)) == t.empty() &&
          p.to_string("t", "b") == (text.empty() ? "0" : text))) {
        return "an accessor or text";
    }
    const auto mixed = P::from_coeffs(g, {f.one()});
    return holds(p.add(q).has_value() == alike && p.subtract(q).has_value() == alike &&
                     p.multiply(q).has_value() == alike && p.gcd(q).has_value() == alike &&
                     (alike || (!p.divide(q) && !p.scale(foreign) && !p.evaluate(foreign) &&
                                !mixed && !p.is_equal(q))),
                 "two fields mixed");
}

}  // namespace

auto main() -> int {
    const auto pick = fuzz::integers(0, 4);
    const auto v = fuzz::vectors_of(fuzz::integers(-3, 3), 0, 8);
    const auto w = fuzz::vectors_of(fuzz::integers(-2, 2), 0, 4);
    return fuzz::Suite("fuzz: nimblecas.bigalgpoly", 500)
        .law("ring", ring, pick, v, v, fuzz::integers(-3, 3), fuzz::integers(-3, 3))
        .law("division", division, pick, v, v)
        .law("common", common, pick, w, w, w)
        .law("parts", parts, pick, pick, v, fuzz::integers(0, 6))
        .run();
}
