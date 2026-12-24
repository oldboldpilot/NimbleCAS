// Fuzz tests for nimblecas.polynomial (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Polynomial is exact over int64: an operation returns the true value or MathError::overflow.
// BigRationalPoly cannot overflow, and so is the reference.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.fuzz_exact.polynomial;
import nimblecas.polynomial;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto widen(const Polynomial& p) -> BigRationalPoly {
    return to_bigratpoly(RationalPoly::from_integers(p.coefficients()));
}

auto value(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto is_small(const Polynomial& p) -> bool {
    return p.degree() <= 8 && std::ranges::all_of(p.coefficients(), [](std::int64_t c) {
               return c >= -12 && c <= 12;
           });
}

auto refusal(MathError error, bool small) -> fuzz::Verdict {
    return !small && error == MathError::overflow
               ? fuzz::skip()
               : fuzz::Verdict{std::format("refused: {}", to_string_view(error))};
}

auto exact(const Result<Polynomial>& r, const BigRationalPoly& expected, bool small)
    -> fuzz::Verdict {
    if (!r) {
        return refusal(r.error(), small);
    }
    return holds(widen(*r).is_equal(expected),
                 std::format("{} instead of {}", r->to_string(), expected.to_string()));
}

auto ring(const Polynomial& p, const Polynomial& q, std::int64_t s) -> fuzz::Verdict {
    const bool small = is_small(p) && is_small(q) && s >= -12 && s <= 12;
    for (const auto& verdict :
         {exact(p.add(q), widen(p).add(widen(q)), small),
          exact(p.subtract(q), widen(p).subtract(widen(q)), small),
          exact(p.multiply(q), widen(p).multiply(widen(q)), small),
          exact(p.scale(s), widen(p).scale(value(s)), small),
          exact(p.derivative(), widen(p).derivative(), small)}) {
        if (verdict && *verdict != fuzz::Suite::kSkipped) {
            return verdict;
        }
    }
    return fuzz::pass();
}

auto accessors(const Polynomial& p, std::int64_t c, std::int64_t n) -> fuzz::Verdict {
    const auto size = static_cast<std::int64_t>(p.coefficients().size());
    const auto m = Polynomial::monomial(c, static_cast<std::size_t>(n));
    const auto k = Polynomial::constant(c);
    return holds(p.degree() == size - 1 && p.is_zero() == (size == 0) && p.is_equal(p) &&
                     p.coefficient(static_cast<std::size_t>(size)) == 0 &&
                     (p.is_zero() ? p.leading_coefficient() == 0
                                  : p.leading_coefficient() == p.coefficients().back() &&
                                        p.leading_coefficient() != 0) &&
                     m.degree() == (c == 0 ? -1 : n) &&
                     m.coefficient(static_cast<std::size_t>(n)) == c &&
                     std::ranges::count(m.coefficients(), 0) == (c == 0 ? 0 : n) &&
                     k.degree() == (c == 0 ? -1 : 0) && k.coefficient(0) == c,
                 "an accessor is wrong");
}

auto text(const Polynomial& p) -> fuzz::Verdict {
    std::string expected;
    std::int64_t i = 0;
    for (const std::int64_t c : p.coefficients()) {
        if (c != 0) {
            expected += expected.empty() ? "" : " + ";
            expected += i == 0   ? std::format("{}", c)
                        : i == 1 ? std::format("{}*t", c)
                                 : std::format("{}*t^{}", c, i);
        }
        ++i;
    }
    return holds(p.to_string("t") == (expected.empty() ? "0" : expected), "wrong text");
}

auto evaluation(const Polynomial& p, std::int64_t x) -> fuzz::Verdict {
    const auto r = p.evaluate(x);
    const auto expected = widen(p).evaluate(value(x));
    if (!r) {
        return refusal(r.error(), is_small(p) && x >= -12 && x <= 12);
    }
    return holds(expected && value(*r) == *expected, "wrong value");
}

auto contents(const Polynomial& p) -> fuzz::Verdict {
    const auto c = p.content();
    const auto prim = p.primitive_part();
    BigInt expected;
    for (const std::int64_t a : p.coefficients()) {
        expected = BigInt::gcd(expected, BigInt::from_i64(a));
    }
    if (!c) {
        return refusal(c.error(), is_small(p));
    }
    if (BigInt::from_i64(*c) != expected) {
        return "wrong content";
    }
    if (!prim) {
        return refusal(prim.error(), is_small(p));
    }
    if (p.is_zero()) {
        return holds(prim->is_zero(), "primitive part of zero");
    }
    const auto factor = value(p.leading_coefficient() < 0 ? -1 : 1).multiply(value(*c));
    return holds(prim->leading_coefficient() > 0 && widen(*prim).scale(factor).is_equal(widen(p)),
                 "content times primitive part is not the polynomial");
}

auto divides(const BigRationalPoly& d, const BigRationalPoly& n) -> bool {
    const auto r = n.divide(d);
    return r && r->remainder.is_zero();
}

auto pseudo(const Polynomial& p, const Polynomial& d) -> fuzz::Verdict {
    const auto r = p.pseudo_remainder(d);
    if (d.is_zero()) {
        return holds(!r && r == std::unexpected(MathError::division_by_zero), "divided by zero");
    }
    if (!r) {
        return refusal(r.error(), is_small(p) && is_small(d) && p.degree() <= 4);
    }
    if (p.degree() < d.degree()) {
        return holds(r->is_equal(p), "the remainder of a lower degree is itself");
    }
    const auto factor = value(d.leading_coefficient()).pow(p.degree() - d.degree() + 1);
    return holds(factor && r->degree() < d.degree() &&
                     divides(widen(d), widen(p).scale(*factor).subtract(widen(*r))),
                 "lc^e p - R is not a multiple of the divisor");
}

auto exact_division(const Polynomial& q, const Polynomial& d, const Polynomial& r)
    -> fuzz::Verdict {
    const auto product = q.multiply(d);
    const auto n = product ? product->add(r) : product;
    if (!n) {
        return fuzz::skip();
    }
    const auto quotient = n->divide_exact(d);
    if (d.is_zero()) {
        return holds(!quotient && quotient == std::unexpected(MathError::division_by_zero),
                     "divided by zero");
    }
    // Over Z the division is exact when the quotient over Q is integral and leaves nothing.
    const auto expected = widen(*n).divide(widen(d));
    const bool integral =
        expected->remainder.is_zero() &&
        std::ranges::all_of(expected->quotient.coefficients(),
                            [](const BigRational& c) { return c.is_integer(); });
    if (!quotient) {
        const bool small = is_small(q) && is_small(d) && is_small(r);
        if (quotient == std::unexpected(MathError::domain_error)) {
            return holds(!integral, "refused an exact division");
        }
        return refusal(quotient.error(), small);
    }
    return holds(integral && widen(*quotient).is_equal(expected->quotient), "wrong quotient");
}

// Any pair, the ends of int64 included: a quotient satisfies q d = n, a refusal has a reason.
auto any_division(const Polynomial& n, const Polynomial& d) -> fuzz::Verdict {
    const auto q = n.divide_exact(d);
    if (!q) {
        return holds(d.is_zero() == (q == std::unexpected(MathError::division_by_zero)), "wrong refusal");
    }
    return holds(widen(*q).multiply(widen(d)).is_equal(widen(n)), "q d != n");
}

auto greatest_common_divisor(const Polynomial& p, const Polynomial& q, const Polynomial& c)
    -> fuzz::Verdict {
    const auto pc = p.multiply(c);
    const auto qc = q.multiply(c);
    if (!pc || !qc) {
        return fuzz::skip();
    }
    const auto g = pc->gcd(*qc);
    const bool small = p.degree() <= 2 && q.degree() <= 2 && c.degree() <= 2 && is_small(p) &&
                       is_small(q) && is_small(c);
    if (!g) {
        return refusal(g.error(), small);
    }
    const auto expected = widen(*pc).gcd(widen(*qc));
    if (expected->is_zero()) {
        return holds(g->is_zero(), "gcd(0, 0) is not 0");
    }
    BigInt content;
    for (const Polynomial& side : {*pc, *qc}) {
        for (const std::int64_t a : side.coefficients()) {
            content = BigInt::gcd(content, BigInt::from_i64(a));
        }
    }
    BigInt found;
    for (const std::int64_t a : g->coefficients()) {
        found = BigInt::gcd(found, BigInt::from_i64(a));
    }
    return holds(g->leading_coefficient() > 0 && g->degree() == expected->degree() &&
                     divides(widen(*g), widen(*pc)) && divides(widen(*g), widen(*qc)) &&
                     found == content,
                 std::format("{} is not the greatest common divisor", g->to_string()));
}

auto square_free(const Polynomial& a, const Polynomial& b, const Polynomial& c)
    -> fuzz::Verdict {
    const auto bb = b.multiply(b);
    const auto cc = c.multiply(c);
    const auto ccc = cc ? cc->multiply(c) : cc;
    const auto ab = bb ? a.multiply(*bb) : bb;
    const auto p = ab && ccc ? ab->multiply(*ccc) : ab;
    if (!p || !ccc) {
        return fuzz::skip();
    }
    const auto factors = p->square_free_factorization();
    if (!factors) {
        return refusal(factors.error(), p->degree() <= 3);
    }
    auto product = BigRationalPoly::constant(value(1));
    for (auto it = factors->begin(); it != factors->end(); ++it) {
        const auto& [f, m] = *it;
        const auto wide = widen(f);
        if (f.degree() < 1 || m < 1 || wide.gcd(wide.derivative())->degree() != 0) {
            return "a factor is not square-free";
        }
        for (auto other = std::next(it); other != factors->end(); ++other) {
            if (wide.gcd(widen(other->first))->degree() != 0 || other->second == m) {
                return "factors share a root or a multiplicity";
            }
        }
        for (std::int64_t i = 0; i < m; ++i) {
            product = product.multiply(wide);
        }
    }
    if (p->degree() <= 0) {
        return holds(factors->empty(), "a constant has no factors");
    }
    return holds(product.degree() == p->degree() &&
                     product.monic()->is_equal(*widen(*p).monic()),
                 "the factors do not multiply back");
}

// Small integer coefficients and points are exact in float, so the batch paths must be too.
auto batch(const std::vector<std::int64_t>& c, const std::vector<std::int64_t>& points,
           std::int64_t grain, std::int64_t shortfall) -> fuzz::Verdict {
    const Polynomial p(c);
    std::vector<float> xs;
    std::vector<float> expected;
    for (const std::int64_t x : points) {
        xs.push_back(static_cast<float>(x));
        expected.push_back(static_cast<float>(*p.evaluate(x)));
    }
    std::vector<float> serial(xs.size(), -1.0F);
    std::vector<float> parallel(xs.size(), -1.0F);
    const bool ran = p.evaluate_batch_into(xs, serial) &&
                     p.evaluate_batch_parallel_into(xs, parallel, static_cast<std::size_t>(grain));
    if (!ran || serial != expected || parallel != expected || p.evaluate_batch(xs) != expected ||
        p.evaluate_batch_parallel(xs, static_cast<std::size_t>(grain)) != expected) {
        return "a batch path disagrees with evaluate";
    }
    if (shortfall > 0 && static_cast<std::size_t>(shortfall) <= xs.size()) {
        std::vector<float> narrow(xs.size() - static_cast<std::size_t>(shortfall), -1.0F);
        const bool accepted = p.evaluate_batch_into(xs, narrow) ||
                              p.evaluate_batch_parallel_into(xs, narrow);
        return holds(!accepted && std::ranges::all_of(narrow, [](float v) { return v == -1.0F; }),
                     "wrote into a buffer that is too small");
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto p = Arbitrary<Polynomial>::make();
    const auto small = [](std::size_t max_degree) {
        return fuzz::mapped(fuzz::vectors_of(fuzz::integers(-6, 6), 0, max_degree + 1),
                            [](std::vector<std::int64_t> c) { return Polynomial(std::move(c)); });
    };
    const auto any = fuzz::coefficients();
    return fuzz::Suite("fuzz: nimblecas.polynomial", 1500)
        .law("ring", ring, p, p, any)
        .law("accessors", accessors, p, any, fuzz::integers(0, 9))
        .law("text", text, p)
        .law("evaluation", evaluation, p, any)
        .law("contents", contents, p)
        .law("pseudo", pseudo, p, fuzz::mixed(p, small(3), 0.5))
        .law("exact_division", exact_division, p, fuzz::mixed(small(2), p, 0.3),
             fuzz::mixed(fuzz::one_of(std::vector<Polynomial>{Polynomial{}}), small(2), 0.5))
        .law("any_division", any_division, p,
             fuzz::mixed(fuzz::one_of(std::vector<Polynomial>{Polynomial::constant(-1),
                                                              Polynomial::monomial(-1, 1)}),
                         fuzz::mixed(small(2), p, 0.3), 0.6))
        .law("greatest_common_divisor", greatest_common_divisor, small(3), small(3),
             fuzz::mixed(small(2), p, 0.1))
        .law("square_free", square_free, small(2), small(2), small(2))
        .law("batch", batch, fuzz::vectors_of(fuzz::integers(-6, 6), 0, 7),
             fuzz::vectors_of(fuzz::integers(-4, 4), 0, 40), fuzz::integers(1, 9),
             fuzz::integers(0, 3))
        .run();
}
