// Fuzz tests for nimblecas.q_polynomials (Code Policy Rule 76).
// The laws compare each family with its basic hypergeometric sum at a point, and with recurrences,
// orthogonality and the q-derivative; all are exact.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigcombinatorics;
import nimblecas.q_polynomials;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;

using namespace nimblecas;

namespace {

using Q = BigRational;
using Poly = BigRationalPoly;
auto number(std::int64_t v) -> Q { return Q::from_int(v); }
auto times(const Q& a, const Q& b) -> Q { return a.multiply(b); }
auto over(const Q& a, const Q& b) -> Q { return a.divide(b).value_or(Q{}); }
auto minus(const Q& a) -> Q { return a.negate(); }
auto power(const Q& q, std::int64_t n) -> Q { return q.pow(n).value_or(Q{}); }
auto poch(const Q& a, const Q& q, std::int64_t n) -> Q { return exact_q_pochhammer(a, q, n).value_or(Q{}); }
auto verdict(bool holds, std::string_view what) -> fuzz::Verdict { return holds ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

// The value of p at x is the prefactor times the sum. Where the sum has a zero denominator the polynomial
// may still have a value.
auto matches(const Result<Poly>& p, const Q& x, const Q& prefactor, const Result<Q>& sum) -> fuzz::Verdict {
    if (!sum) {
        return fuzz::skip();
    }
    return verdict(p && p->evaluate(x) == times(prefactor, *sum), "the basic hypergeometric sum");
}
// The same where the coefficients of the polynomial have the denominators (c; q)_n: the sum may end before
// a zero of one, for this x alone.
auto matches_over(std::int64_t n, std::initializer_list<Q> lower, const Q& q, const Result<Poly>& p, const Q& x, const Q& prefactor, const Result<Q>& sum)
    -> fuzz::Verdict {
    const bool zero = std::ranges::any_of(lower, [&](const Q& c) { return poch(c, q, n).is_zero(); });
    return zero && !p ? fuzz::skip() : matches(p, x, prefactor, sum);
}
auto phi(std::int64_t n, const std::vector<Q>& a, const std::vector<Q>& b, const Q& q, const Q& z) -> Result<Q> {
    return exact_basic_hypergeometric(n, a, b, q, z);
}

using R = const Q&;
auto factorials(R a, R q, std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    const auto whole = exact_q_pochhammer(a, q, m + n);
    const auto first = exact_q_pochhammer(a, q, m);
    const auto rest = q.pow(m).and_then([&](R p) { return exact_q_pochhammer(times(a, p), q, n); });
    if (!first || !rest) {
        return fuzz::skip();
    }
    return verdict(whole == times(*first, *rest), "(a; q)_(m + n)");
}
auto gaussian(std::int64_t n, std::int64_t k, R q) -> fuzz::Verdict {
    const auto g = [](std::int64_t a, std::int64_t b) { return gaussian_polynomial(a, b).value_or(Poly{}); };
    const Poly p = g(n + 1, k);
    // 26.9.13 and the symmetry.
    if (!p.is_equal(g(n, k).multiply(Poly::monomial(number(1), static_cast<std::size_t>(std::max<std::int64_t>(k, 0)))).add(g(n, k - 1))) ||
        !p.is_equal(g(n + 1, n + 1 - k))) {
        return "Pascal's rule";
    }
    return verdict(q_binomial(n, k, number(1)) == binomial(n, k).transform([](const auto& v) { return Q::from_bigint(v); }) && q_binomial(n, k, q) == g(n, k).evaluate(q),
                   "the values");
}
// The q-analogue of Vandermonde's sum: 2 phi 1 (q^-n, b; c; q, q) = (c/b; q)_n b^n / (c; q)_n (17.6.3).
auto vandermonde(std::int64_t n, R b, R c, R q) -> fuzz::Verdict {
    const auto sum = phi(n, {b}, {c}, q, q);
    const Q bottom = poch(c, q, n);
    if (!sum || b.is_zero() || bottom.is_zero()) {
        return fuzz::skip();
    }
    // The q-binomial theorem as well: 1 phi 0 (q^-n; q, z) = (z q^-n; q)_n.
    return verdict(times(*sum, bottom) == times(poch(over(c, b), q, n), power(b, n)) && phi(n, {}, {}, q, c) == poch(times(c, power(q, -n)), q, n),
                   "Vandermonde's sum");
}
// q P(q X) - P(X) = n X [x]^(n - 1) - (1 - q) [x]^n with X = q^x and [x] = (1 - X) / (1 - q), from the sums over r of 17.3.7.
auto bernoulli(std::int64_t n, R x, R q) -> fuzz::Verdict {
    const auto p = q_bernoulli_polynomial(n, q);
    if (!p) {
        return fuzz::skip();
    }
    const Q rest = number(1).subtract(q);
    const Q bracket = over(number(1).subtract(x), rest);
    const Q left = times(q, p->evaluate(times(q, x)).value_or(number(0))).subtract(p->evaluate(x).value_or(number(0)));
    const Q first = n == 0 ? number(0) : times(times(number(n), x), power(bracket, n - 1));
    return verdict(left == first.subtract(times(rest, power(bracket, n))), "the difference of beta_n");
}
auto stirling(std::int64_t m, std::int64_t s, R q) -> fuzz::Verdict {
    const auto bracket = [&](std::int64_t k) { return poch(q, q, 1).is_zero() ? Q{} : over(number(1).subtract(power(q, k)), number(1).subtract(q)); };
    const auto a = [&](std::int64_t i, std::int64_t j) { return j < 0 ? Result<Q>{Q{}} : q_stirling(i, j, q); };
    const auto e = [&](std::int64_t i, std::int64_t j) { return j < 0 ? Result<Q>{Q{}} : q_euler_number(i, j, q); };
    const auto up = a(m + 1, s);
    const auto left = a(m, s - 1);
    const auto here = a(m, s);
    if (!up || !left || !here) {
        return fuzz::skip();
    }
    if (*up != left->add(times(bracket(s), *here))) {
        return "a(m + 1, s) = a(m, s - 1) + [s] a(m, s)";
    }
    // A(m + 1, s) = q^(2s - 2) [m + 2 - s] A(m, s - 1) + q^(m + 1 - s) [s] A(m, s).
    const auto next = e(m + 1, s);
    const auto low = e(m, s - 1);
    const auto same = e(m, s);
    if (!next || !low || !same || s < 1 || s > m + 1) {
        return fuzz::skip();
    }
    return verdict(*next == times(times(power(q, 2 * s - 2), bracket(m + 2 - s)), *low).add(times(times(power(q, m + 1 - s), bracket(s)), *same)), "the q-Euler numbers");
}
auto derivative(R a, R b, R c, R q) -> fuzz::Verdict {
    const Poly f = Poly::from_coeffs({a, b, c, a, number(1)});
    const Poly g = Poly::from_coeffs({b, a, c});
    const Poly scaled = Poly::from_coeffs({b, times(a, q), times(c, times(q, q))});  // g(qx)
    const auto d = [&](const Poly& p) { return q_derivative(p, q).value_or(Poly{}); };
    // D(fg) = Df g(qx) + f Dg.
    if (!d(f.multiply(g)).is_equal(d(f).multiply(scaled).add(f.multiply(d(g))))) {
        return "the product rule";
    }
    const auto back = q_antiderivative(f, q);
    return verdict(back ? d(*back).is_equal(f) && back->coefficient(0).is_zero() : q == number(-1), "the antiderivative");
}

// --- The q-Hahn class ---------------------------------------------------------------------

auto hahn(std::int64_t n, std::int64_t m, R a, R b, R q) -> fuzz::Verdict {
    constexpr std::int64_t kSize = 6;
    const auto p = q_hahn(n, a, b, kSize, q);
    const auto r = q_hahn(m, a, b, kSize, q);
    // Orthogonality 18.27.4 at x = q^-y: the weight is (aq, q^-N; q)_y / ((q, q^-N / b; q)_y (abq)^y).
    if (!p || !r || a.is_zero() || b.is_zero()) {
        return fuzz::skip();
    }
    Q sum;
    for (std::int64_t y = 0; y <= kSize; ++y) {
        const Q bottom = times(times(poch(q, q, y), poch(over(power(q, -kSize), b), q, y)), power(times(times(a, b), q), y));
        if (bottom.is_zero()) {
            return fuzz::skip();
        }
        const Q weight = over(times(poch(times(a, q), q, y), poch(power(q, -kSize), q, y)), bottom);
        const Q x = power(q, -y);
        sum = sum.add(times(weight, times(p->evaluate(x).value_or(Q{}), r->evaluate(x).value_or(Q{}))));
    }
    return verdict(n == m || sum.is_zero(), "orthogonality");
}
auto hahn_sum(std::int64_t n, R a, R b, R x, R q) -> fuzz::Verdict {
    return matches_over(n, {times(a, q)}, q, q_hahn(n, a, b, 7, q), x, number(1), phi(n, {times(times(a, b), power(q, n + 1)), x}, {times(a, q), power(q, -7)}, q, q));
}
auto big_jacobi(std::int64_t n, R a, R b, R c, R x, R q) -> fuzz::Verdict {
    return matches_over(n, {times(a, q), times(c, q)}, q, big_q_jacobi(n, a, b, c, q), x, number(1), phi(n, {times(times(a, b), power(q, n + 1)), x}, {times(a, q), times(c, q)}, q, q));
}
auto little_jacobi(std::int64_t n, R a, R b, R x, R q) -> fuzz::Verdict {
    const auto p = little_q_jacobi(n, a, b, q);
    const auto v = matches_over(n, {times(a, q)}, q, p, x, number(1), phi(n, {times(times(a, b), power(q, n + 1))}, {times(a, q)}, q, times(q, x)));
    if (v != fuzz::pass() || !p || n == 0) {
        return v;
    }
    // D_q p_n(x; a, b) is a multiple of p_(n-1)(x; aq, bq) (18.27.17 for this normalisation).
    const auto lower = little_q_jacobi(n - 1, times(a, q), times(b, q), q);
    const auto d = q_derivative(*p, q);
    return !lower ? fuzz::skip() : verdict(d && d->is_equal(lower->scale(d->coefficient(0))), "the q-derivative");
}
auto laguerre(std::int64_t n, R a, R x, R q) -> fuzz::Verdict {
    const Q bottom = poch(q, q, n);
    if (bottom.is_zero()) {
        return verdict(!q_laguerre(n, a, q), "a zero denominator");
    }
    return matches(q_laguerre(n, a, q), x, over(poch(times(a, q), q, n), bottom), phi(n, {}, {times(a, q)}, q, minus(times(times(x, a), power(q, n + 1)))));
}
auto wigert(std::int64_t n, R x, R q) -> fuzz::Verdict {
    const Q bottom = poch(q, q, n);
    if (bottom.is_zero()) {
        return verdict(!stieltjes_wigert(n, q), "a zero denominator");
    }
    return matches(stieltjes_wigert(n, q), x, over(number(1), bottom), phi(n, {}, {Q{}}, q, minus(times(power(q, n + 1), x))));
}
// Discrete q-Hermite: the q-derivative lowers the order, and the second kind is the first with 1 / q:
// h~_n(x; q) = i^(-n) h_n(ix; 1/q).
auto discrete(std::int64_t n, R q) -> fuzz::Verdict {
    const auto p = discrete_q_hermite_1(n + 1, q);
    const auto lower = discrete_q_hermite_1(n, q);
    const auto second = discrete_q_hermite_2(n, q);
    const auto other = discrete_q_hermite_1(n, over(number(1), q));
    if (!p || !lower || !second || !other) {
        return "no value";
    }
    Q bracket;
    for (std::int64_t k = 0; k <= n; ++k) {
        bracket = bracket.add(power(q, k));
    }
    const auto d = q_derivative(*p, q);
    if (!d || !d->is_equal(lower->scale(bracket))) {
        return "the q-derivative";
    }
    for (std::int64_t k = n; k >= 0; k -= 2) {
        const auto index = static_cast<std::size_t>(k);
        const Q want = (n - k) % 4 == 0 ? other->coefficient(index) : minus(other->coefficient(index));
        if (second->coefficient(index) != want) {
            return "the second kind";
        }
    }
    return fuzz::pass();
}

// --- The Askey-Wilson class -----------------------------------------------------------------

auto cosine(R z) -> Q { return over(z.add(over(number(1), z)), number(2)); }
auto wilson(std::int64_t n, std::array<Q, 4> v, R z, R q) -> fuzz::Verdict {
    const auto& [a, b, c, d] = v;
    const auto p = askey_wilson(n, a, b, c, d, q);
    const auto other = askey_wilson(n, d, c, a, b, q);
    if (p.has_value() != other.has_value() || (p && !p->is_equal(*other))) {
        return "the symmetry of the parameters";
    }
    if (a.is_zero()) {
        return verdict(p.has_value() || poch(q, q, n).is_zero(), "no value");
    }
    const Q ab = times(a, b);
    const Q ac = times(a, c);
    const Q ad = times(a, d);
    const Q front = times(times(poch(ab, q, n), poch(ac, q, n)), times(poch(ad, q, n), power(a, -n)));
    return matches(p, cosine(z), front, phi(n, {times(times(ab, times(c, d)), power(q, n - 1)), times(a, z), over(a, z)}, {ab, ac, ad}, q, q));
}
auto askey(std::int64_t n, R a, R b, R c, R d, R z, R q) -> fuzz::Verdict { return wilson(n, {a, b, c, d}, z, q); }
auto chihara(std::int64_t n, R a, R b, R z, R q) -> fuzz::Verdict {
    const auto p = al_salam_chihara(n, a, b, q);
    // 18.28(iv): the sum in 1 / q, with a z for x = (a q^-y + q^y / a) / 2 and z = q^-y.
    const auto inverse = al_salam_chihara(n, a, b, over(number(1), q));
    if (!a.is_zero() && !b.is_zero()) {
        const Q ab = over(number(1), times(a, b));
        const Q front = times(times(power(minus(b), n), power(q, -(n * (n - 1) / 2))), poch(ab, q, n));
        const auto sum = phi(n, {z, over(number(1), times(times(a, a), z))}, {ab}, q, times(power(q, n), over(a, b)));
        const auto v = matches(inverse, cosine(times(a, z)), front, sum);
        if (v != fuzz::pass() && v != fuzz::skip()) {
            return v;
        }
    }
    const Q ab = times(a, b);
    return a.is_zero() ? fuzz::skip() : matches(p, cosine(z), times(poch(ab, q, n), power(a, -n)), phi(n, {times(a, z), over(a, z)}, {ab, Q{}}, q, q));
}
auto ultraspherical(std::int64_t n, R beta, R z, R q) -> fuzz::Verdict {
    const Q bottom = poch(q, q, n);
    if (bottom.is_zero()) {
        return fuzz::skip();
    }
    Q sum;
    for (std::int64_t l = 0; l <= n; ++l) {
        sum = sum.add(times(times(times(poch(beta, q, l), poch(beta, q, n - l)), q_binomial(n, l, q).value_or(Q{})), power(z, n - 2 * l)));
    }
    const auto p = continuous_q_ultraspherical(n, beta, q);
    return verdict(p && p->evaluate(cosine(z)) == over(sum, bottom), "18.28.13");
}
auto hermite(std::int64_t n, R z, R q) -> fuzz::Verdict {
    const auto p = continuous_q_hermite(n, q);
    Q sum;
    for (std::int64_t l = 0; l <= n; ++l) {
        sum = sum.add(times(q_binomial(n, l, q).value_or(Q{}), power(z, n - 2 * l)));
    }
    if (!p || p->evaluate(cosine(z)) != sum) {
        return "18.28.16";
    }
    // x = (z - 1/z) / 2.
    const Q x = over(z.subtract(over(number(1), z)), number(2));
    return matches(continuous_q_inverse_hermite(n, q), x, power(z, n), phi(n, {}, {Q{}}, q, minus(over(q, times(z, z)))));
}
auto jacobi(std::int64_t n, R a, R b, R z, R r) -> fuzz::Verdict {
    const Q q = times(r, r);
    const Q bottom = poch(q, q, n);
    if (a.is_zero() || bottom.is_zero()) {
        return verdict(n == 0 || !a.is_zero() || !continuous_q_jacobi(n, a, b, r), "a zero denominator");
    }
    const Q first = times(times(a, a), r);
    const Q ab = minus(times(a, b));
    return matches_over(n, {first, ab, times(ab, r)}, q, continuous_q_jacobi(n, a, b, r), cosine(z), over(poch(first, q, n), bottom),
                   phi(n, {times(times(ab, ab), power(q, n)), times(a, z), over(a, z)}, {first, ab, times(ab, r)}, q, q));
}
auto racah(std::int64_t n, std::int64_t m, R a, R b, R d, R q) -> fuzz::Verdict {
    // gamma q = q^-N.
    constexpr std::int64_t kSize = 5;
    const Q g = power(q, -kSize - 1);
    const auto p = q_racah(n, a, b, g, d, q);
    const auto r = q_racah(m, a, b, g, d, q);
    const Q gd = times(times(g, d), q);  // gamma delta q
    const Q y = over(a, number(3));      // any value of q^-y
    if (!y.is_zero()) {
        const auto v = matches_over(n, {times(a, q), times(times(b, d), q)}, q, p, y.add(over(gd, y)), number(1), phi(n, {times(times(a, b), power(q, n + 1)), y, over(gd, y)}, {times(a, q), times(times(b, d), q), times(g, q)}, q, q));
        if (v != fuzz::pass() && v != fuzz::skip()) {
            return v;
        }
    }
    if (!p || !r || n == m || a.is_zero() || b.is_zero() || gd.is_zero()) {
        return fuzz::skip();
    }
    // 18.28.20: (aq, bdq, gq, gdq; q)_y (1 - gd q^(2y+1)) / ((q, gd/a q, g/b q, dq; q)_y (ab q)^y (1 - gdq)).
    Q sum;
    for (std::int64_t k = 0; k <= kSize; ++k) {
        const Q bottom = times(times(times(poch(q, q, k), poch(over(gd, a), q, k)), times(poch(times(over(g, b), q), q, k), poch(times(d, q), q, k))),
                               times(power(times(times(a, b), q), k), number(1).subtract(gd)));
        if (bottom.is_zero()) {
            return fuzz::skip();
        }
        const Q top = times(times(times(poch(times(a, q), q, k), poch(times(times(b, d), q), q, k)), times(poch(times(g, q), q, k), poch(gd, q, k))),
                            number(1).subtract(times(gd, power(q, 2 * k))));
        const Q x = power(q, -k).add(times(gd, power(q, k)));
        sum = sum.add(times(over(top, bottom), times(p->evaluate(x).value_or(Q{}), r->evaluate(x).value_or(Q{}))));
    }
    return verdict(sum.is_zero(), "orthogonality");
}

}  // namespace

auto main() -> int {
    const auto big = [](const Rational& v) { return over(number(v.numerator()), number(v.denominator())); };
    const auto any = fuzz::mapped(fuzz::small_rationals(9), big);
    // Not 0: a base and the point exp(i theta).
    const auto q = fuzz::mapped(fuzz::small_rationals(5), [big](const Rational& v) { return v.is_zero() ? number(7) : big(v); });
    const auto z = q;
    const auto order = fuzz::integers(0, 7);
    const auto small = fuzz::integers(0, 5);
    return fuzz::Suite("fuzz: nimblecas.q_polynomials", 200)
        .function("exact_q_pochhammer", factorials, any, q, fuzz::integers(-6, 6), fuzz::integers(-6, 6))
        .function("gaussian_polynomial", gaussian, fuzz::integers(0, 20), fuzz::integers(-1, 21), any)
        .function("q_binomial", gaussian, fuzz::integers(0, 12), fuzz::integers(-1, 13), any)
        .function("exact_basic_hypergeometric", vandermonde, order, any, any, q)
        .function("q_bernoulli_polynomial", bernoulli, order, any, q)
        .function("q_stirling", stirling, order, fuzz::integers(0, 8), q)
        .function("q_euler_number", stirling, order, fuzz::integers(0, 8), q)
        .function("q_derivative", derivative, any, any, any, q)
        .function("q_antiderivative", derivative, any, any, any, any)
        .function("q_hahn", hahn, small, small, any, any, q)
        .function("q_hahn", hahn_sum, order, any, any, any, q)
        .function("big_q_jacobi", big_jacobi, order, any, any, any, any, q)
        .function("little_q_jacobi", little_jacobi, order, any, any, any, q)
        .function("q_laguerre", laguerre, order, any, any, q)
        .function("stieltjes_wigert", wigert, order, any, q)
        .function("discrete_q_hermite_1", discrete, order, q)
        .function("discrete_q_hermite_2", discrete, order, q)
        .function("askey_wilson", askey, order, any, any, any, any, z, q)
        .function("al_salam_chihara", chihara, order, any, any, z, q)
        .function("continuous_q_ultraspherical", ultraspherical, order, any, z, q)
        .function("continuous_q_hermite", hermite, order, z, q)
        .function("continuous_q_inverse_hermite", hermite, order, z, q)
        .function("continuous_q_jacobi", jacobi, order, any, any, z, q)
        .function("q_racah", racah, small, small, any, any, any, q)
        .run();
}
