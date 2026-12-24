// Fuzz tests for nimblecas.umbral (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The pairs (g, f) are drawn. The checks are the identities that define each object, computed by
// polynomial arithmetic that shares nothing with the generating functions.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigpowerseries;
import nimblecas.umbral;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.bigratpoly;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto exact_number(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-987654321)); }

using Polys = std::vector<BigRationalPoly>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto number(std::int64_t n) -> BigRational { return BigRational::from_int(n); }

auto series(fuzz::Source& source, std::size_t order, bool delta) -> Result<BigPowerSeries> {
    const auto rational = fuzz::big_rationals(2);
    std::vector<BigRational> c;
    while (c.size() < order) {
        c.push_back(rational.draw(source));
    }
    BigRational& leading = delta ? c[1] : c.front();
    leading = leading.is_zero() ? number(1) : leading;
    c.front() = delta ? BigRational{} : c.front();
    return BigPowerSeries::from_coeffs(std::move(c), order);
}
struct Pair {
    BigPowerSeries g;
    BigPowerSeries f;
};
auto draw(std::uint64_t seed, std::int64_t order) -> Result<Pair> {
    fuzz::Source source(seed);
    const auto n = static_cast<std::size_t>(order);
    const auto g = series(source, n, false);  // drawn first
    const auto f = series(source, n, true);
    return zip_results(g, f).transform(unpacked([](const auto& first, const auto& second) { return Pair{first, second}; }));
}
auto same(const Result<BigRationalPoly>& p, const BigRationalPoly& q) -> bool { return p && p->is_equal(q); }

// p with each x^k replaced by q_k: umbral composition by its definition.
auto replaced(const BigRationalPoly& p, const Polys& q) -> BigRationalPoly {
    BigRationalPoly sum;
    for (const auto& [c, r] : std::views::zip(p.coefficients(), q)) {
        sum = sum.add(r.scale(c));
    }
    return sum;
}

// f(D) s_n = n s_(n-1), and g(D) s_n = p_n is the basic sequence: p_0 = 1, p_n(0) = 0.
auto sheffer(std::uint64_t seed, std::int64_t order) -> fuzz::Verdict {
    const auto draw_result = draw(seed, order);
    if (!draw_result) { return "draw gives an error"; }
    const auto& [g, f] = *draw_result;
    const auto s = ShefferSequence::make(g, f);
    const auto polys = s ? s->polynomials() : make_error<Polys>(s.error());
    if (!polys || polys->size() != static_cast<std::size_t>(order) || !(s->g() == g) || !(s->f() == f)) {
        return "refused, or a wrong size, or g and f are not kept";
    }
    BigRationalPoly previous;
    std::int64_t n = 0;
    for (const auto& p : *polys) {
        if (p.degree() != n || !same(apply_operator(f, p), previous.scale(number(n)))) {
            return "f(D) s_n is not n s_(n-1)";
        }
        const auto basic = apply_operator(g, p);
        if (!basic || basic->coefficient(0) != number(n == 0 ? 1 : 0)) {
            return "g(D) s_n at 0";
        }
        previous = p;
        ++n;
    }
    const auto again = ShefferSequence::recognise(*polys);
    return holds(again && *again == *s, "recognise does not find it again");
}
// The generating function: s_n(0) / n! = [t^n] d, the coefficient of x is [t^n] d h, and an Appell
// sequence satisfies s_n' = n s_(n-1).
auto generating_function(std::uint64_t seed, std::int64_t order) -> fuzz::Verdict {
    const auto made = draw(seed, order);
    if (!made) { return "draw gives an error"; }
    const auto& [g, f] = *made;
    const auto s = ShefferSequence::make(g, f);
    const auto a = ShefferSequence::appell(g);
    const auto size = static_cast<std::size_t>(order);
    if (!s || !a || s->order() != size || s->generating().order() != size) {
        return "refused, or a wrong order";
    }
    const auto dh = s->generating().d().multiply(s->generating().h());
    const auto sp = s->polynomials();
    const auto ap = a->polynomials();
    if (!dh || !sp || !ap) {
        return "an operation failed";
    }
    BigRational factorial = number(1);
    BigRationalPoly previous;
    std::int64_t n = 0;
    for (const auto& [p, q, constant, linear] :
         std::views::zip(*sp, *ap, s->generating().d().coefficients(), dh->coefficients())) {
        factorial = n == 0 ? factorial : factorial.multiply(number(n));
        if (p.coefficient(0) != constant.multiply(factorial) || p.coefficient(1) != linear.multiply(factorial)) {
            return "the generating function";
        }
        if (!q.derivative().is_equal(previous.scale(number(n)))) {
            return "an Appell sequence with s_n' not n s_(n-1)";
        }
        previous = q;
        ++n;
    }
    return fuzz::pass();
}
auto altered_is_refused(std::uint64_t seed, std::int64_t order) -> fuzz::Verdict {
    const auto made_too = draw(seed, order);
    if (!made_too) { return "draw gives an error"; }
    const auto& [g, f] = *made_too;
    auto polys = ShefferSequence::make(g, f)->polynomials();
    if (!polys) { return "polynomials gives an error"; }
    // From n = 2 on, a change of the leading coefficient cannot be absorbed.
    polys->back() = polys->back().add(BigRationalPoly::monomial(number(1), polys->size() - 1));
    return holds(!ShefferSequence::recognise(*polys), "accepted an altered sequence");
}
auto group(std::uint64_t seed, std::int64_t order) -> fuzz::Verdict {
    const auto a = draw(seed, order);
    const auto b = draw(~seed, order);
    if (!a || !b) { return "draw gives an error"; }
    const auto s = ShefferSequence::make(a->g, a->f);
    const auto r = ShefferSequence::make(b->g, b->f);
    if (!s || !r) {
        return "refused";
    }
    const auto composed = s->compose(*r).and_then([](const auto& x) { return x.polynomials(); });
    const auto connection = s->connection_to(*r).and_then([](const auto& x) { return x.polynomials(); });
    const auto undone = s->inverse().and_then([&](const auto& x) { return s->compose(x); });
    const auto sp = s->polynomials();
    const auto rp = r->polynomials();
    if (!composed || !connection || !undone || !sp || !rp) {
        return "an operation failed";
    }
    for (const auto& [p, c, k] : std::views::zip(*sp, *composed, *connection)) {
        if (!replaced(p, *rp).is_equal(c)) {
            return "compose is not substitution";
        }
        if (!replaced(k, *rp).is_equal(p)) {
            return "connection constants";
        }
    }
    return holds(*undone == *derivative_delta(static_cast<std::size_t>(order)).and_then(ShefferSequence::basic),
                 "the inverse does not undo");
}
auto riordan(std::uint64_t seed, std::int64_t order) -> fuzz::Verdict {
    const auto a = draw(seed, order);
    const auto b = draw(~seed, order);
    if (!a || !b) { return "draw gives an error"; }
    const auto x = RiordanArray::make(a->g, a->f);
    const auto y = RiordanArray::make(b->g, b->f);
    if (!x || !y) {
        return "refused";
    }
    const auto xs = x->rows();
    const auto ys = y->rows();
    const auto product = x->multiply(*y).and_then([](const auto& p) { return p.rows(); });
    const auto unit = x->inverse().and_then([&](const auto& i) { return i.multiply(*x); });
    if (!xs || !ys || !product || !unit) {
        return "an operation failed";
    }
    for (const auto& [row, expected] : std::views::zip(*xs, *product)) {
        std::vector<BigRational> sum(row.size());
        for (const auto& [factor, other] : std::views::zip(row, *ys)) {
            for (auto&& [total, entry] : std::views::zip(sum, other)) {
                total = total.add(factor.multiply(entry));
            }
        }
        if (sum != expected) {
            return "multiply is not the matrix product";
        }
    }
    const auto n = static_cast<std::size_t>(order);
    return holds(unit->d() == *BigPowerSeries::one(n) && unit->h() == *BigPowerSeries::variable(n), "inverse");
}
auto reversion(std::uint64_t seed, std::int64_t order) -> fuzz::Verdict {
    const auto draw_result = draw(seed, order);
    if (!draw_result) { return "draw gives an error"; }
    const auto f = draw_result->f;
    const auto h = series_reversion(f);
    const auto x = BigPowerSeries::variable(static_cast<std::size_t>(order));
    return holds(h && f.compose(*h) == x && h->compose(f) == x, "f(h(t)) is not t");
}
// T = sum c_k Q^k, applied to a polynomial term by term.
auto expansion(std::uint64_t seed, std::int64_t order) -> fuzz::Verdict {
    const auto drawn = draw(seed, order);
    if (!drawn) { return "draw gives an error"; }
    const auto& [t, q] = *drawn;
    const auto c = expand_operator(t, q);
    if (!c) {
        return "refused";
    }
    const auto p = BigRationalPoly::monomial(number(1), static_cast<std::size_t>(order - 1));
    BigRationalPoly sum;
    BigRationalPoly power = p;
    for (const auto& k : c->coefficients()) {
        sum = sum.add(power.scale(k));
        const auto apply_operator_result = apply_operator(q, power);
        if (!apply_operator_result) { return "apply_operator gives an error"; }
        power = *apply_operator_result;
    }
    return holds(same(apply_operator(t, p), sum), "the expansion is another operator");
}

// f(D) p for the named operators, from their meaning: values at integers.
auto at(const BigRationalPoly& p, const BigRational& x) -> BigRational { return p.evaluate(x).value_or(BigRational::from_int(-987654321)); }
template <class Meaning>
auto named(const Result<BigPowerSeries>& f, const BigRationalPoly& p, const Meaning& meaning) -> fuzz::Verdict {
    const auto q = f.and_then([&p](const auto& s) { return apply_operator(s, p); });
    if (!q) {
        return "refused";
    }
    for (std::int64_t x = -4; x <= 4; ++x) {
        if (at(*q, number(x)) != meaning(number(x))) {
            return "not the operator it is named after";
        }
    }
    return fuzz::pass();
}
constexpr std::size_t kEnough = 8;  // above the degree of the drawn polynomials
auto derivative(const BigRationalPoly& p) -> fuzz::Verdict {
    return named(derivative_delta(kEnough), p, [&p](const BigRational& x) { return at(p.derivative(), x); });
}
auto forward(const BigRationalPoly& p) -> fuzz::Verdict {
    return named(forward_delta(kEnough), p,
                 [&p](const BigRational& x) { return at(p, x.add(number(1))).subtract(at(p, x)); });
}
auto backward(const BigRationalPoly& p) -> fuzz::Verdict {
    return named(backward_delta(kEnough), p,
                 [&p](const BigRational& x) { return at(p, x).subtract(at(p, x.subtract(number(1)))); });
}
auto central(const BigRationalPoly& p) -> fuzz::Verdict {
    const auto half = exact_number("1/2");
    return named(central_delta(kEnough), p, [&](const BigRational& x) {
        return at(p, x.add(half)).subtract(at(p, x.subtract(half)));
    });
}
auto abel(const BigRationalPoly& p, const BigRational& a) -> fuzz::Verdict {
    return named(abel_delta(a, kEnough), p, [&](const BigRational& x) { return at(p.derivative(), x.add(a)); });
}
// touchard_delta is log(1 + D): its exponential minus 1 is D.
auto touchard(std::int64_t order) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(order);
    const auto back = forward_delta(n).and_then(
        [n](const auto& e) { return touchard_delta(n).and_then([&e](const auto& l) { return e.compose(l); }); });
    return holds(back && *back == *BigPowerSeries::variable(n), "exp(log(1 + t)) - 1 is not t");
}

auto polys_of(const Result<ShefferSequence>& s) -> Polys {
    return s.and_then([](const auto& x) { return x.polynomials(); }).value_or(Polys{});
}
// B_n(x + 1) - B_n(x) = n x^(n-1), and the integral over [0, 1] is 0, seen from B_n' = n B_(n-1).
auto bernoulli(std::int64_t order, std::int64_t x) -> fuzz::Verdict {
    const auto b = polys_of(bernoulli_sequence(static_cast<std::size_t>(order)));
    std::int64_t n = 0;
    for (const auto& p : b) {
        const auto power = n == 0 ? BigRational{} : number(x).pow(n - 1)->multiply(number(n));
        if (at(p, number(x + 1)).subtract(at(p, number(x))) != power || p.leading_coefficient() != number(1)) {
            return "the difference of B_n";
        }
        ++n;
    }
    return holds(n == order, "size");
}
auto euler(std::int64_t order, std::int64_t x) -> fuzz::Verdict {
    const auto e = polys_of(euler_sequence(static_cast<std::size_t>(order)));
    std::int64_t n = 0;
    for (const auto& p : e) {
        const auto power = n == 0 ? number(1) : number(x).pow(n).value_or(BigRational::from_int(-987654321));
        if (at(p, number(x + 1)).add(at(p, number(x))) != power.multiply(number(2))) {
            return "E_n(x + 1) + E_n(x) is not 2 x^n";
        }
        ++n;
    }
    return holds(n == order, "size");
}
// The differential equations: He'' - x He' + n He = 0 and x L'' + (alpha + 1 - x) L' + n L = 0.
auto hermite(std::int64_t order) -> fuzz::Verdict {
    const auto x = BigRationalPoly::monomial(number(1), 1);
    std::int64_t n = 0;
    for (const auto& p : polys_of(hermite_sequence(static_cast<std::size_t>(order)))) {
        const auto d = p.derivative();
        if (!d.derivative().subtract(x.multiply(d)).add(p.scale(number(n))).is_zero() ||
            p.leading_coefficient() != number(1)) {
            return "Hermite's equation";
        }
        ++n;
    }
    return holds(n == order, "size");
}
auto laguerre(const BigRational& alpha, std::int64_t order) -> fuzz::Verdict {
    const auto x = BigRationalPoly::monomial(number(1), 1);
    const auto drift = BigRationalPoly::constant(alpha.add(number(1))).subtract(x);
    std::int64_t n = 0;
    for (const auto& p : polys_of(laguerre_sequence(alpha, static_cast<std::size_t>(order)))) {
        const auto d = p.derivative();
        if (!x.multiply(d.derivative()).add(drift.multiply(d)).add(p.scale(number(n))).is_zero() ||
            p.leading_coefficient() != number(n % 2 == 0 ? 1 : -1)) {
            return "Laguerre's equation";
        }
        ++n;
    }
    return holds(n == order, "size");
}

// Moments r^k behave as the number r, and the sum of umbrae as the sum of numbers.
auto numbers_as_umbrae(const BigRationalPoly& p, const BigRational& r, const BigRational& s) -> fuzz::Verdict {
    const auto powers = [](const BigRational& base) {
        std::vector<BigRational> out{number(1)};
        while (out.size() < kEnough) {
            out.push_back(out.back().multiply(base));
        }
        return out;
    };
    if (umbral_evaluate(p, powers(r)) != at(p, r)) {
        return "the umbra of a number is not the number";
    }
    return holds(umbral_sum(powers(r), powers(s)) == powers(r.add(s)), "the sum of two numbers");
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    using fuzz::integers;
    const auto seeds = Arbitrary<std::uint64_t>::make();
    const auto small = fuzz::big_rationals(3);
    const auto polys = Arbitrary<BigRationalPoly>::make();
    return fuzz::Suite("fuzz: nimblecas.umbral", 150)
        .function("series_reversion", reversion, seeds, integers(2, 6))
        .function("derivative_delta", derivative, polys)
        .function("forward_delta", forward, polys)
        .function("backward_delta", backward, polys)
        .function("central_delta", central, polys)
        .function("touchard_delta", touchard, integers(2, 12))
        .function("abel_delta", abel, polys, small)
        .function("expand_operator", expansion, seeds, integers(2, 6))
        .function("apply_operator", sheffer, seeds, integers(2, 6))
        .law("ShefferSequence: make, polynomials, g, f, order, recognise", sheffer, seeds, integers(2, 6))
        .law("ShefferSequence: recognise refuses an altered sequence", altered_is_refused, seeds, integers(3, 6))
        .law("ShefferSequence: appell, generating, order", generating_function, seeds, integers(2, 6))
        .law("ShefferSequence: compose, inverse, connection_to", group, seeds, integers(2, 5))
        .law("RiordanArray: make, rows, multiply, inverse, d, h", riordan, seeds, integers(2, 5))
        .function("bernoulli_sequence", bernoulli, integers(2, 10), integers(-6, 6))
        .function("euler_sequence", euler, integers(2, 10), integers(-6, 6))
        .function("hermite_sequence", hermite, integers(2, 10))
        .function("laguerre_sequence", laguerre, small, integers(2, 10))
        .function("umbral_evaluate", numbers_as_umbrae, polys, small, small)
        .function("umbral_sum", numbers_as_umbrae, polys, small, small)
        .run();
}
