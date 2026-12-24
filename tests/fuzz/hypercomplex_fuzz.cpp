// Fuzz tests for nimblecas.hypercomplex (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Each algebra is pinned by its axioms and by an isomorphism with an independent implementation:
// Cl(0,1) and C_1 with nimblecas.complex, Cl(0,2) with nimblecas.quaternion, Cl(1,0) with the
// split-complex numbers, multicomplex products with their recursive definition, and the
// derivatives with exact differentiation of polynomials.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.complex;
import nimblecas.ratpoly.rational;
import nimblecas.quaternion;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.rational;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;

using namespace nimblecas;

namespace {

using D = Dual<double>;
using ED = Dual<BigRational>;
using M = Multicomplex<double>;
using EM = Multicomplex<BigRational>;
using V = Multivector;
using Rats = std::vector<Rational>;
using Reals = std::vector<double>;

constexpr double kEps = std::numeric_limits<double>::epsilon();

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto big(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}
auto num(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto close(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance; }

// --- Dual numbers --------------------------------------------------------------

auto dual(const Rats& v) -> ED {
    return *ED::make(big(v.front()), big(v.back()));
}

auto dual_ring(const Rats& a, const Rats& b, const Rats& c) -> fuzz::Verdict {
    const ED x = dual(a);
    const ED y = dual(b);
    const ED z = dual(c);
    if (*x.multiply(y) != *y.multiply(x) || *x.multiply(y)->multiply(z) !=
                                                *x.multiply(*y.multiply(z))) {
        return "product";
    }
    if (*x.multiply(*y.add(z)) != *x.multiply(y)->add(*x.multiply(z))) {
        return "not distributive";
    }
    if (*x.subtract(y)->add(y) != x || *x.add(x.negate()) != ED{}) {
        return "subtraction";
    }
    if (y.value().is_zero()) {
        return holds(!y.reciprocal() && !x.divide(y), "divided by a zero divisor");
    }
    return holds(*x.divide(y)->multiply(y) == x &&
                     *y.multiply(*y.reciprocal()) == *ED::constant(num(1)),
                 "quotient");
}

// Leibniz: (f g)' = f' g + f g', with f and g polynomials evaluated on x + eps, and each
// derivative also computed from the coefficients.
auto leibniz(const Rats& f, const Rats& g, const Rational& x) -> fuzz::Verdict {
    const BigRational at = big(x);
    const auto horner = [](const Rats& c, const ED& t) {
        ED out;
        for (const Rational& a : c) {
            out = *out.multiply(t)->add(*ED::constant(big(a)));
        }
        return out;
    };
    const auto derived = [&](const Rats& c) {
        BigRational value;
        BigRational slope;
        for (const Rational& a : c) {
            slope = slope.multiply(at).add(value);
            value = value.multiply(at).add(big(a));
        }
        return std::pair{value, slope};
    };
    const ED t = *ED::variable(at);
    const auto [fv, fs] = derived(f);
    const auto [gv, gs] = derived(g);
    if (horner(f, t) != *ED::make(fv, fs)) {
        return "the derivative of a polynomial";
    }
    return holds(*horner(f, t).multiply(horner(g, t)) ==
                     *ED::make(fv.multiply(gv), fs.multiply(gv).add(fv.multiply(gs))),
                 "Leibniz");
}

auto dual_powers(const Rats& a, std::int64_t n) -> fuzz::Verdict {
    const ED x = dual(a);
    ED product = *ED::constant(num(1));
    for (std::int64_t k = 0; k < std::abs(n); ++k) {
        product = *product.multiply(x);
    }
    const auto p = x.pow(n);
    if (n < 0 && x.value().is_zero()) {
        return holds(!p && p == std::unexpected(MathError::division_by_zero), "0^-n");
    }
    return holds(p && *p == (n < 0 ? *product.reciprocal() : product), "pow != repeated product");
}

auto same(const Result<D>& a, const D& b, double tolerance) -> bool {
    return a && close(a->value(), b.value(), tolerance * (1 + std::abs(b.value()))) &&
           close(a->derivative(), b.derivative(), tolerance * (1 + std::abs(b.derivative())));
}

auto dual_identities(double value, double slope) -> fuzz::Verdict {
    const D x = *D::make(value, slope);
    const D one = *D::constant(1);
    const auto s = x.sin();
    const auto c = x.cos();
    if (!same(s->multiply(*s)->add(*c->multiply(*c)), one, 1e-13)) {
        return "sin^2 + cos^2";
    }
    if (std::abs(c->value()) > 0.1 && !same(s->divide(*c), *x.tan(), 1e-11)) {
        return "tan = sin/cos";
    }
    if (std::abs(value) < 1.4) {
        if (!same(s->asin(), x, 1e-11) || !same(x.tan()->atan(), x, 1e-11)) {
            return "asin or atan";
        }
    }
    if (value > 0.1 && value < 3.0 && !same(c->acos(), x, 1e-11)) {
        return "acos";
    }
    const auto sh = x.sinh();
    const auto ch = x.cosh();
    if (std::abs(value) < 5 &&
        (!same(ch->multiply(*ch)->subtract(*sh->multiply(*sh)), one, 1e-9) ||
         !same(sh->divide(*ch), *x.tanh(), 1e-12))) {
        return "hyperbolic";
    }
    const auto e = x.exp();
    if (!same(e->log(), x, 1e-13) || !same(e->subtract(*e->reciprocal()), *sh->add(*sh), 1e-13)) {
        return "exp or log";
    }
    return holds(value <= 0 || same(x.sqrt()->multiply(*x.sqrt()), x, 1e-14), "sqrt");
}

auto derivative_matches_differences(double x) -> fuzz::Verdict {
    const auto f = [](const D& t) -> Result<D> {
        return t.sin()->exp()->multiply(*t.atan()->add(*D::constant(2))->log());
    };
    const auto value = [](double t) {
        return std::exp(std::sin(t)) * std::log(std::atan(t) + 2);
    };
    const auto d = derivative(f, x);
    const double h = 1e-5;
    const double difference = (value(x + h) - value(x - h)) / (2 * h);
    return holds(d && close(d->value(), value(x), 1e-14) &&
                     close(d->derivative(), difference, 1e-8),
                 "chain rule");
}

// --- Split-complex ---------------------------------------------------------------

auto split(const Rats& v) -> SplitComplex {
    return SplitComplex::make(big(v.front()), big(v.back()));
}

auto split_laws(const Rats& a, const Rats& b, const Rats& c) -> fuzz::Verdict {
    const auto x = split(a);
    const auto y = split(b);
    const auto z = split(c);
    if (!(x.multiply(y) == y.multiply(x)) ||
        !(x.multiply(y).multiply(z) == x.multiply(y.multiply(z))) ||
        !(x.multiply(y.add(z)) == x.multiply(y).add(x.multiply(z)))) {
        return "ring";
    }
    if (!(x.subtract(y).add(y) == x) || !(x.add(x.negate()) == SplitComplex{})) {
        return "subtraction";
    }
    const auto [xp, xm] = x.null_components();
    const auto [yp, ym] = y.null_components();
    if (x.multiply(y).null_components() != std::pair{xp.multiply(yp), xm.multiply(ym)} ||
        !(SplitComplex::from_null_components(xp, xm) == x)) {
        return "null components";
    }
    if (x.multiply(y).modulus() != x.modulus().multiply(y.modulus()) ||
        !(x.multiply(x.conjugate()) == SplitComplex::make(x.modulus(), {}))) {
        return "modulus";
    }
    const bool singular = yp.is_zero() || ym.is_zero();
    const auto q = x.divide(y);
    return holds(singular ? (!q && q == std::unexpected(MathError::division_by_zero))
                          : (q && q->multiply(y) == x),
                 "refused exactly at the zero divisors");
}

// --- Multicomplex ------------------------------------------------------------------

template <class S>
auto from(const Rats& v, std::size_t order) -> Multicomplex<S> {
    std::vector<BigRational> c;
    std::ranges::transform(v | std::views::take(std::ptrdiff_t{1} << order),
                           std::back_inserter(c), big);
    return *EM::make(std::move(c));
}

auto multicomplex_laws(const Rats& a, const Rats& b, const Rats& c, std::int64_t n)
    -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const EM x = from<BigRational>(a, order);
    const EM y = from<BigRational>(b, order);
    const EM z = from<BigRational>(c, order);
    const EM xy = *x.multiply(y);
    if (xy != *y.multiply(x) || *xy.multiply(z) != *x.multiply(*y.multiply(z)) ||
        *x.multiply(*y.add(z)) != *xy.add(*x.multiply(z))) {
        return "ring";
    }
    if (*x.subtract(y)->add(y) != x || *x.add(x.negate()) != *EM::scalar(order, {})) {
        return "subtraction";
    }
    for (std::size_t k = 1; k <= order; ++k) {
        if (*xy.conjugate(k) != *x.conjugate(k)->multiply(*y.conjugate(k))) {
            return "conjugation is not an automorphism";
        }
        const EM unit = *EM::unit(order, k);
        if (*unit.multiply(unit) != *EM::scalar(order, num(-1))) {
            return "i_k^2 != -1";
        }
    }
    // (a + b i_n)(c + d i_n) = (a c - b d) + (a d + b c) i_n.
    const auto [p, q] = *x.split();
    const auto [r, s] = *y.split();
    const EM real = *p.multiply(r)->subtract(*q.multiply(s));
    const EM imaginary = *p.multiply(s)->add(*q.multiply(r));
    return holds(xy == *EM::join(real, imaginary), "product differs from the recursion");
}

auto idempotents(const Rats& a, const Rats& b, std::int64_t n, std::uint64_t mask)
    -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const EM x = from<BigRational>(a, order);
    const EM y = from<BigRational>(b, order);
    const auto u = *x.idempotent_components();
    const auto v = *y.idempotent_components();
    const auto w = *x.multiply(y)->idempotent_components();
    auto pu = u.begin();
    auto pv = v.begin();
    for (const auto& p : w) {
        const auto& l = *pu++;
        const auto& r = *pv++;
        if (p.re != l.re.multiply(r.re).subtract(l.im.multiply(r.im)) ||
            p.im != l.re.multiply(r.im).add(l.im.multiply(r.re))) {
            return "the product is not componentwise";
        }
    }
    if (*EM::from_idempotent_components(u) != x) {
        return "round trip";
    }
    // Zero some components, so that zero divisors are common.
    auto cut = u;
    std::uint64_t bits = mask;
    bool singular = false;
    for (auto& p : cut) {
        if ((bits & 1U) != 0) {
            p = {};
        }
        bits >>= 1U;
        singular = singular || (p.re.is_zero() && p.im.is_zero());
    }
    const EM z = *EM::from_idempotent_components(cut);
    const auto inverse = z.reciprocal();
    if (singular) {
        return holds(!inverse && inverse == std::unexpected(MathError::division_by_zero) &&
                         !x.divide(z),
                     "inverted a zero divisor");
    }
    return holds(inverse && *z.multiply(*inverse) == *EM::scalar(order, num(1)) &&
                     *x.divide(z)->multiply(z) == x,
                 "no inverse for an invertible value");
}

auto first_order_is_complex(const Rats& a, const Rats& b) -> fuzz::Verdict {
    const Complex x = Complex::make(a.front(), a.back());
    const Complex y = Complex::make(b.front(), b.back());
    const auto product = x.multiply(y);
    const auto quotient = x.divide(y);
    const EM p = from<BigRational>(a, 1);
    const EM q = from<BigRational>(b, 1);
    if (!product) {
        return fuzz::skip();
    }
    const auto as_em = [](const Complex& z) {
        return *EM::make({big(z.real()), big(z.imag())});
    };
    if (*p.multiply(q) != as_em(*product)) {
        return "C_1 product differs from Complex";
    }
    return holds(!quotient || *p.divide(q) == as_em(*quotient), "C_1 quotient");
}

auto doubles(const Reals& v, std::size_t order) -> M {
    Reals c;
    std::ranges::copy(v | std::views::take(std::ptrdiff_t{1} << order), std::back_inserter(c));
    return *M::make(std::move(c));
}

auto size_of(const M& z) -> double {
    double s = 0;
    for (const double c : z.coefficients()) {
        s += std::abs(c);
    }
    return s;
}

auto near_to(const Result<M>& a, const Result<M>& b, double tolerance) -> bool {
    return a && b &&
           std::ranges::equal(a->coefficients(), b->coefficients(),
                              [&](double x, double y) { return close(x, y, tolerance); });
}

auto entire_identities(const Reals& a, const Reals& b, std::int64_t n) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const M x = doubles(a, order);
    const M y = doubles(b, order);
    const M one = *M::scalar(order, 1);
    const auto ex = x.exp();
    const auto ey = y.exp();
    const double grow = std::exp(size_of(x) + size_of(y));
    if (!near_to(x.add(y)->exp(), ex->multiply(*ey), 1e-13 * grow)) {
        return "exp(x+y) != exp x exp y";
    }
    const double square = std::exp(2 * size_of(x));
    const auto s = x.sin();
    const auto c = x.cos();
    if (!near_to(s->multiply(*s)->add(*c->multiply(*c)), one, 1e-13 * square)) {
        return "sin^2 + cos^2";
    }
    const auto sh = x.sinh();
    const auto ch = x.cosh();
    if (!near_to(ch->multiply(*ch)->subtract(*sh->multiply(*sh)), one, 1e-13 * square)) {
        return "cosh^2 - sinh^2";
    }
    return holds(near_to(sh->add(*ch), ex, 1e-13 * grow), "sinh + cosh != exp");
}

auto first_order_matches_std(double a, double b) -> fuzz::Verdict {
    const M z = *M::make({a, b});
    const std::complex<double> w{a, b};
    const auto check = [](const Result<M>& r, std::complex<double> t) {
        const double tolerance = 8 * kEps * std::abs(t) + 1e-300;
        return r && close(r->coefficients()[0], t.real(), tolerance) &&
               close(r->coefficients()[1], t.imag(), tolerance);
    };
    return holds(check(z.exp(), std::exp(w)) && check(z.sin(), std::sin(w)) &&
                     check(z.cos(), std::cos(w)) && check(z.sinh(), std::sinh(w)) &&
                     check(z.cosh(), std::cosh(w)),
                 "differs from std::complex");
}

auto double_reciprocal(const Reals& a, std::int64_t n) -> fuzz::Verdict {
    const M z = doubles(a, static_cast<std::size_t>(n));
    const auto w = z.reciprocal();
    if (!w) {
        // Far from every zero divisor, a refusal is a failure.
        double largest = 0;
        for (const double c : z.coefficients()) {
            largest = std::max(largest, std::abs(c));
        }
        double smallest = largest;
        if (z.order() > 0) {
            const auto components = z.idempotent_components();
            for (const auto& p : *components) {
                smallest = std::min(smallest, std::hypot(p.re, p.im));
            }
        }
        return largest > 0 && smallest > 0.01 * largest
                   ? fuzz::Verdict{"refused a well conditioned value"}
                   : fuzz::skip();
    }
    const M one = *M::scalar(z.order(), 1);
    return holds(near_to(z.multiply(*w), one, 2e-8) && near_to(z.divide(z), one, 2e-8),
                 "z z^-1 != 1");
}

// --- Multicomplex-step differentiation ----------------------------------------------

// f(x, y) = sum of c x^i y^j over the terms, and its partial derivative exactly.
auto mixed_derivatives(const Reals& coefficients, std::int64_t x, std::int64_t y,
                       std::int64_t order, std::uint64_t which) -> fuzz::Verdict {
    std::vector<std::size_t> wrt;
    std::int64_t dx = 0;
    std::int64_t dy = 0;
    for (std::int64_t k = 0; k < order; ++k) {
        const bool second = (which >> k & 1U) != 0;
        wrt.push_back(second ? 1 : 0);
        (second ? dy : dx) += 1;
    }
    const std::vector<double> at{static_cast<double>(x) / 4, static_cast<double>(y) / 4};
    const MulticomplexFunction f = [&](const std::vector<M>& a) -> Result<M> {
        M sum = *M::scalar(a.front().order(), 0);
        M row = *M::scalar(a.front().order(), 1);
        auto c = coefficients.begin();
        for (int i = 0; i < 4; ++i) {
            M term = row;
            for (int j = 0; j < 4; ++j) {
                sum = *sum.add(*term.scale(*c++));
                term = *term.multiply(a.back());
            }
            row = *row.multiply(a.front());
        }
        return sum;
    };
    double truth = 0;
    double scale = 0;
    auto c = coefficients.begin();
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            const double a = *c++;
            if (i < dx || j < dy) {
                continue;
            }
            double term = a * std::pow(at[0], i - dx) * std::pow(at[1], j - dy);
            for (std::int64_t k = 0; k < dx; ++k) {
                term *= static_cast<double>(i - k);
            }
            for (std::int64_t k = 0; k < dy; ++k) {
                term *= static_cast<double>(j - k);
            }
            truth += term;
            scale += std::abs(term);
        }
    }
    const auto d = multicomplex_derivative(f, at, wrt);
    return holds(d && close(*d, truth, 1e-12 * scale + 1e-12),
                 std::format("derivative {} != {}", d ? *d : 0.0, truth));
}

// d^n (1/(x+5)) = (-1)^n n! / (x+5)^(n+1), which goes through the reciprocal.
auto reciprocal_derivatives(double x, std::int64_t n) -> fuzz::Verdict {
    const MulticomplexFunction f = [](const std::vector<M>& a) {
        return a.front().add(*M::scalar(a.front().order(), 5))->reciprocal();
    };
    double truth = 1 / (x + 5);
    for (std::int64_t k = 1; k <= n; ++k) {
        truth *= -static_cast<double>(k) / (x + 5);
    }
    const auto d = multicomplex_derivative(
        f, {x}, std::vector<std::size_t>(static_cast<std::size_t>(n)));
    return holds(d && close(*d, truth, 1e-12 * std::abs(truth)), "derivative of 1/(x+5)");
}

// --- Clifford algebras -----------------------------------------------------------

// A multivector from coefficients for the blades 0, 1, 2, ...
auto multivector(Signature s, const Rats& v) -> V {
    V::Terms terms;
    std::uint32_t mask = 0;
    for (const Rational& c : v) {
        if (mask < (1U << (s.p + s.q + s.r))) {
            terms.emplace(mask++, big(c));
        }
    }
    return *V::make(s, std::move(terms));
}

auto signature(std::int64_t p, std::int64_t q, std::int64_t r) -> Signature {
    return {.p = static_cast<std::size_t>(p), .q = static_cast<std::size_t>(q),
            .r = static_cast<std::size_t>(r)};
}

auto clifford_ring(const Rats& a, const Rats& b, const Rats& c, std::int64_t p, std::int64_t q,
                   std::int64_t r) -> fuzz::Verdict {
    const Signature s = signature(p, q, r);
    const V x = multivector(s, a);
    const V y = multivector(s, b);
    const V z = multivector(s, c);
    const V xy = *x.geometric(y);
    if (*xy.geometric(z) != *x.geometric(*y.geometric(z))) {
        return "geometric product not associative";
    }
    if (*x.geometric(*y.add(z)) != *xy.add(*x.geometric(z)) ||
        *y.add(z)->geometric(x) != *y.geometric(x)->add(*z.geometric(x))) {
        return "not distributive";
    }
    if (*x.outer(y)->outer(z) != *x.outer(*y.outer(z))) {
        return "outer product not associative";
    }
    // (x ^ y) . z = x . (y . z) for the left contraction.
    if (*x.outer(y)->inner(z) != *x.inner(*y.inner(z))) {
        return "contraction";
    }
    if (xy.reverse() != *y.reverse().geometric(x.reverse()) ||
        xy.grade_involution() != *x.grade_involution().geometric(y.grade_involution()) ||
        xy.clifford_conjugate() != *y.clifford_conjugate().geometric(x.clifford_conjugate())) {
        return "involutions";
    }
    V sum = *V::make(s, {});
    for (std::size_t k = 0; k <= s.p + s.q + s.r; ++k) {
        sum = *sum.add(x.grade(k));
    }
    return holds(sum == x && sum.signature() == s && *x.subtract(y)->add(y) == x && x.add(x.negate())->is_zero() &&
                     x.scale(num(2)) == *x.add(x),
                 "grades or sums");
}

auto clifford_vectors(const Rats& a, const Rats& b, std::int64_t p, std::int64_t q,
                      std::int64_t r) -> fuzz::Verdict {
    const Signature s = signature(p, q, r);
    V u = *V::make(s, {});
    V v = u;
    BigRational dot;
    auto pa = a.begin();
    auto pb = b.begin();
    for (std::size_t k = 1; k <= s.p + s.q + s.r; ++k) {
        const BigRational x = big(*pa++);
        const BigRational y = big(*pb++);
        const V e = *V::generator(s, k);
        u = *u.add(e.scale(x));
        v = *v.add(e.scale(y));
        const BigRational square = num(k <= s.p ? 1 : (k <= s.p + s.q ? -1 : 0));
        dot = dot.add(x.multiply(y).multiply(square));
    }
    const V product = *u.geometric(v);
    if (product != *u.inner(v)->add(*u.outer(v))) {
        return "uv != u.v + u^v";
    }
    if (*u.inner(v) != *V::scalar(s, dot)) {
        return "u.v differs from the metric";
    }
    return holds(*u.outer(v) == v.outer(u)->negate(), "u^v != -v^u");
}

auto clifford_inverse(const Rats& a, std::int64_t p, std::int64_t q, std::int64_t r,
                      std::uint64_t grades) -> fuzz::Verdict {
    const Signature s = signature(p, q, r);
    const V all = multivector(s, a);
    V x = *V::make(s, {});
    for (std::size_t k = 0; k <= s.p + s.q + s.r; ++k) {
        if ((grades >> k & 1U) != 0) {
            x = *x.add(all.grade(k));
        }
    }
    const auto i = x.inverse();
    const V one = *V::scalar(s, num(1));
    if (i) {
        return holds(*x.geometric(*i) == one && *i->geometric(x) == one, "not an inverse");
    }
    if (i == std::unexpected(MathError::not_implemented)) {
        return fuzz::skip();
    }
    // Refused as non-existent: a zero divisor, so one of these vanishes.
    return holds(x.is_zero() || x.geometric(x.reverse())->is_zero() ||
                     x.geometric(x.clifford_conjugate())->is_zero(),
                 "refused without a witness");
}

auto complement_and_dual(const Rats& a, std::int64_t p, std::int64_t q, std::int64_t r)
    -> fuzz::Verdict {
    const Signature s = signature(p, q, r);
    const V x = multivector(s, a);
    const V top = *V::pseudoscalar(s);
    for (const auto& [mask, value] : x.terms()) {
        const V blade = *V::make(s, {{mask, num(1)}});
        if (*blade.outer(blade.complement()) != top) {
            return "blade ^ complement != I";
        }
    }
    const auto d = x.dual();
    if (s.r != 0) {
        return holds(!d && d == std::unexpected(MathError::domain_error), "dual of a degenerate algebra");
    }
    return holds(d && *d->geometric(top) == x, "dual(x) I != x");
}

auto clifford_is_complex_and_split(const Rats& a, const Rats& b) -> fuzz::Verdict {
    const Signature complex{.q = 1};
    const Signature hyperbolic{.p = 1};
    const auto x = multivector(complex, a).geometric(multivector(complex, b));
    const EM w = *from<BigRational>(a, 1).multiply(from<BigRational>(b, 1));
    if (x->coefficient(0) != w.coefficients()[0] || x->coefficient(1) != w.coefficients()[1]) {
        return "Cl(0,1) is not C";
    }
    const auto y = multivector(hyperbolic, a).geometric(multivector(hyperbolic, b));
    const auto z = split(a).multiply(split(b));
    return holds(y->coefficient(0) == z.real() && y->coefficient(1) == z.imag(),
                 "Cl(1,0) is not split-complex");
}

auto clifford_is_quaternions(const Rats& a, const Rats& b) -> fuzz::Verdict {
    const Signature s{.q = 2};
    const auto quaternion = [](const V& v) {
        return *Quaternion<BigRational>::make(v.coefficient(0), v.coefficient(1),
                                              v.coefficient(2), v.coefficient(3));
    };
    const V x = multivector(s, a);
    const V y = multivector(s, b);
    return holds(quaternion(*x.geometric(y)) == *quaternion(x).multiply(quaternion(y)) &&
                     quaternion(x.clifford_conjugate()) == quaternion(x).conjugate(),
                 "Cl(0,2) is not H");
}

}  // namespace

auto main() -> int {
    const auto rat = fuzz::small_rationals(9);
    const auto two = fuzz::vectors_of(rat, 2, 2);
    const auto few = fuzz::vectors_of(rat, 0, 6);
    const auto four = fuzz::vectors_of(rat, 4, 4);
    const auto eight = fuzz::vectors_of(rat, 8, 8);
    const auto sixteen = fuzz::vectors_of(rat, 16, 16);
    const auto order = fuzz::integers(1, 4);
    const auto small = fuzz::vectors_of(fuzz::reals(-1, 1), 8, 8);
    const auto any = fuzz::any_real();
    const auto spread = fuzz::mixed(fuzz::reals(-3, 3), fuzz::magnitudes(-300, 300, true), 0.2);
    const auto wild = fuzz::vectors_of(fuzz::mixed(spread, any, 0.1), 4, 4);
    const auto dim = fuzz::integers(0, 2);

    // Contracts: no NaN or infinity returned as a value, whatever the arguments.
    const auto dual_contract = [](auto op) {
        return [op](double a, double b) {
            return D::make(a, b).and_then(op).transform(
                [](const D& d) { return std::array{d.value(), d.derivative()}; });
        };
    };
    const auto two_duals = [](auto op) {
        return [op](double a, double b, double c, double d) {
            const auto x = D::make(a, b);
            const auto y = D::make(c, d);
            const Result<D> r = x && y ? op(*x, *y)
                                       : Result<D>{make_error<D>(MathError::domain_error)};
            return r.transform(
                [](const D& v) { return std::array{v.value(), v.derivative()}; });
        };
    };
    const auto parts = [](const Result<M>& r) {
        return r.transform([](const M& m) { return m.coefficients(); });
    };
    const auto one_multi = [parts](auto op) {
        return [op, parts](const Reals& a) { return parts(M::make(a).and_then(op)); };
    };
    const auto two_multi = [parts](auto op) {
        return [op, parts](const Reals& a, const Reals& b) {
            const auto x = M::make(a);
            const auto y = M::make(b);
            return parts(x && y ? op(*x, *y)
                                : Result<M>{make_error<M>(MathError::domain_error)});
        };
    };
    const auto exact_value = [](const Result<EM>& r) {
        return r.transform([](const EM& z) { return z.to_string(); });
    };

    return fuzz::Suite("fuzz: nimblecas.hypercomplex", 600)
        .function("make", dual_contract([](const D& d) { return Result<D>{d}; }), any, any)
        .function("constant",
                  [](double a) {
                      return D::constant(a).transform([](const D& d) { return d.value(); });
                  },
                  any)
        .function("variable",
                  [](double a) {
                      return D::variable(a).transform([](const D& d) { return d.value(); });
                  },
                  any)
        .function("add", two_duals([](const D& x, const D& y) { return x.add(y); }), any, any, any,
                  any)
        .function("subtract", two_duals([](const D& x, const D& y) { return x.subtract(y); }),
                  any, any, any, any)
        .function("multiply", two_duals([](const D& x, const D& y) { return x.multiply(y); }),
                  any, any, any, any)
        .function("divide", two_duals([](const D& x, const D& y) { return x.divide(y); }), any,
                  any, any, any)
        .function("reciprocal", dual_contract([](const D& d) { return d.reciprocal(); }), any, any)
        .function("pow",
                  [](double a, double b, std::int64_t n) {
                      return D::make(a, b)
                          .and_then([n](const D& d) { return d.pow(n); })
                          .transform([](const D& d) {
                              return std::array{d.value(), d.derivative()};
                          });
                  },
                  any, any, fuzz::Arbitrary<std::int64_t>::make())
        .function("exp", dual_contract([](const D& d) { return d.exp(); }), any, any)
        .function("log", dual_contract([](const D& d) { return d.log(); }), any, any)
        .function("sqrt", dual_contract([](const D& d) { return d.sqrt(); }), any, any)
        .function("sin", dual_contract([](const D& d) { return d.sin(); }), any, any)
        .function("cos", dual_contract([](const D& d) { return d.cos(); }), any, any)
        .function("tan", dual_contract([](const D& d) { return d.tan(); }), any, any)
        .function("asin", dual_contract([](const D& d) { return d.asin(); }), any, any)
        .function("acos", dual_contract([](const D& d) { return d.acos(); }), any, any)
        .function("atan", dual_contract([](const D& d) { return d.atan(); }), any, any)
        .function("sinh", dual_contract([](const D& d) { return d.sinh(); }), any, any)
        .function("cosh", dual_contract([](const D& d) { return d.cosh(); }), any, any)
        .function("tanh", dual_contract([](const D& d) { return d.tanh(); }), any, any)
        .function("derivative",
                  [](double x) {
                      return derivative([](const D& t) { return t.exp(); }, x)
                          .transform([](const D& d) { return d.derivative(); });
                  },
                  any)
        .function("negate",
                  [](double a, double b) { return D::make(a, b)->negate().derivative(); },
                  fuzz::reals(-9, 9), fuzz::reals(-9, 9))
        .function("to_string", [](const Rats& v) { return dual(v).to_string(); }, two)
        // make, join, unit, scalar and the double operations of Multicomplex.
        .function("unit",
                  [exact_value](std::int64_t n, std::int64_t k) {
                      return exact_value(EM::unit(static_cast<std::size_t>(n),
                                                  static_cast<std::size_t>(k)));
                  },
                  fuzz::integers(-1, 12), fuzz::integers(-1, 12))
        .function("scalar",
                  [exact_value](std::int64_t n) {
                      return exact_value(EM::scalar(static_cast<std::size_t>(n), num(1)));
                  },
                  fuzz::Arbitrary<std::int64_t>::make())
        .function("join", two_multi([](const M& x, const M& y) { return M::join(x, y); }), wild,
                  wild)
        .function("coefficient",
                  [](const Reals& a, std::int64_t mask) {
                      return M::make(a).and_then([mask](const M& z) {
                          return z.coefficient(static_cast<std::size_t>(mask));
                      });
                  },
                  wild, fuzz::integers(-1, 8))
        .function("scale",
                  [parts](const Reals& a, double s) {
                      return parts(
                          M::make(a).and_then([s](const M& z) { return z.scale(s); }));
                  },
                  wild, any)
        .function("conjugate",
                  [parts](const Reals& a, std::int64_t k) {
                      return parts(M::make(a).and_then([k](const M& z) {
                          return z.conjugate(static_cast<std::size_t>(k));
                      }));
                  },
                  wild, fuzz::integers(-1, 4))
        .function("split",
                  [](const Reals& a) {
                      return M::make(a).and_then([](const M& z) { return z.split(); })
                          .transform([](const auto& h) { return h.second.coefficients(); });
                  },
                  wild)
        .function("idempotent_components",
                  [](const Reals& a) {
                      return M::make(a)
                          .and_then([](const M& z) { return z.idempotent_components(); })
                          .transform([](const auto& c) {
                              Reals out;
                              for (const auto& p : c) {
                                  out.push_back(p.re);
                                  out.push_back(p.im);
                              }
                              return out;
                          });
                  },
                  wild)
        .function("from_idempotent_components",
                  [parts](double a, double b, double c, double d) {
                      return parts(M::from_idempotent_components({{a, b}, {c, d}}));
                  },
                  any, any, any, any)
        .function("Multicomplex::add",
                  two_multi([](const M& x, const M& y) { return x.add(y); }), wild, wild)
        .function("Multicomplex::multiply",
                  two_multi([](const M& x, const M& y) { return x.multiply(y); }), wild, wild)
        .function("Multicomplex::divide",
                  two_multi([](const M& x, const M& y) { return x.divide(y); }), wild, wild)
        .function("Multicomplex::reciprocal",
                  one_multi([](const M& x) { return x.reciprocal(); }), wild)
        .function("Multicomplex::exp", one_multi([](const M& x) { return x.exp(); }), wild)
        .function("Multicomplex::sin", one_multi([](const M& x) { return x.sin(); }), wild)
        .function("Multicomplex::cos", one_multi([](const M& x) { return x.cos(); }), wild)
        .function("Multicomplex::sinh", one_multi([](const M& x) { return x.sinh(); }), wild)
        .function("Multicomplex::cosh", one_multi([](const M& x) { return x.cosh(); }), wild)
        .function("order", [](const Reals& a) { return doubles(a, 2).order(); }, small)
        .function("multicomplex_derivative",
                  [](double x, double step, std::int64_t n) {
                      return multicomplex_derivative(
                          [](const std::vector<M>& a) { return a.front().exp(); }, {x},
                          std::vector<std::size_t>(static_cast<std::size_t>(n)), {.step = step});
                  },
                  any, fuzz::mixed(fuzz::magnitudes(-300, 0), any, 0.2), fuzz::integers(0, 6))
        .law("dual_ring", dual_ring, two, two, two)
        .law("leibniz", leibniz, few, few, rat)
        .law("dual_powers", dual_powers, two, fuzz::integers(-9, 9))
        .law("dual_identities", dual_identities, fuzz::reals(-6, 6), fuzz::reals(-3, 3))
        .law("derivative_matches_differences", derivative_matches_differences, fuzz::reals(-5, 5))
        .law("split_laws", split_laws, two, two, two)
        .law("multicomplex_laws", multicomplex_laws, sixteen, sixteen, sixteen, order)
        .law("idempotents", idempotents, sixteen, sixteen, order,
             fuzz::mapped(fuzz::integers(0, 255),
                          [](std::int64_t v) { return static_cast<std::uint64_t>(v); }))
        .law("first_order_is_complex", first_order_is_complex, two, two)
        .law("entire_identities", entire_identities, small, small, fuzz::integers(0, 3))
        .law("first_order_matches_std", first_order_matches_std, fuzz::reals(-20, 20),
             fuzz::reals(-20, 20))
        .law("double_reciprocal", double_reciprocal,
             fuzz::vectors_of(fuzz::reals(-4, 4), 8, 8), fuzz::integers(0, 3))
        .law("mixed_derivatives", mixed_derivatives,
             fuzz::vectors_of(fuzz::reals(-3, 3), 16, 16), fuzz::integers(-8, 8),
             fuzz::integers(-8, 8), fuzz::integers(1, 6),
             fuzz::mapped(fuzz::integers(0, 63),
                          [](std::int64_t v) { return static_cast<std::uint64_t>(v); }))
        .law("reciprocal_derivatives", reciprocal_derivatives, fuzz::reals(-3, 3),
             fuzz::integers(1, 6))
        .law("clifford_ring", clifford_ring, eight, eight, eight, dim, dim, fuzz::integers(0, 1))
        .law("clifford_vectors", clifford_vectors, eight, eight, dim, dim, dim)
        .law("clifford_inverse", clifford_inverse, eight, dim, dim, fuzz::integers(0, 1),
             fuzz::mapped(fuzz::integers(1, 31),
                          [](std::int64_t v) { return static_cast<std::uint64_t>(v); }))
        .law("complement_and_dual", complement_and_dual, eight, dim, dim, fuzz::integers(0, 1))
        .law("clifford_is_complex_and_split", clifford_is_complex_and_split, two, two)
        .law("clifford_is_quaternions", clifford_is_quaternions, four, four)
        .function("generator",
                  [](std::int64_t p, std::int64_t k) {
                      return V::generator(signature(p, 1, 1), static_cast<std::size_t>(k))
                          .transform([](const V& v) { return v.to_string(); });
                  },
                  fuzz::integers(-1, 20), fuzz::integers(-1, 20))
        .function("pseudoscalar",
                  [](std::int64_t p) {
                      return V::pseudoscalar(signature(p, 0, 0)).transform([](const V& v) {
                          return v.to_string();
                      });
                  },
                  fuzz::Arbitrary<std::int64_t>::make())
        .run();
}
