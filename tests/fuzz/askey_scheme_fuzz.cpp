// Fuzz tests for nimblecas.askey_scheme (Code Policy Rule 76).
// The laws are exact: dualities between the degree and the variable, symmetries in the parameters, derivatives,
// differential equations, orthogonality, and expansions of the recurrence of an associated family from its start.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigcombinatorics;
import nimblecas.askey_scheme;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Q = BigRational;
using Poly = BigRationalPoly;

auto num(std::int64_t v) -> Q { return Q::from_int(v); }
auto twelfth(std::int64_t v) -> Q { return Q::make(BigInt::from_i64(v), BigInt::from_i64(12)).value_or(Q{}); }
auto operator+(const Q& a, const Q& b) -> Q { return a.add(b); }
auto operator-(const Q& a, const Q& b) -> Q { return a.subtract(b); }
auto operator*(const Q& a, const Q& b) -> Q { return a.multiply(b); }
auto over(const Q& a, const Q& b) -> Result<Q> { return a.divide(b); }
auto at(const Result<Poly>& p, const Q& x) -> Result<Q> { return p.and_then([&](const Poly& f) { return f.evaluate(x); }); }
auto equal(const Q& a, const Q& b) -> bool { return a == b; }
auto equal(const Poly& a, const Poly& b) -> bool { return a.is_equal(b); }
template <class T>
auto same(const Result<T>& a, const Result<T>& b, std::string_view what) -> fuzz::Verdict {
    return !a || !b ? fuzz::skip() : equal(*a, *b) ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
// What the harness can compare and print.
auto listed(const Result<Poly>& p) -> Result<std::vector<Q>> {
    return p.transform([](const Poly& f) { return f.coefficients() | std::ranges::to<std::vector>(); });
}
auto sign(std::int64_t n) -> Q { return num(n % 2 == 0 ? 1 : -1); }

auto shifted(std::int64_t n, std::int64_t p) -> fuzz::Verdict {
    // T_n(2 y^2 - 1) = T_(2n)(y), and the same for the others: U_(2n)(y) = U_n(2 y^2 - 1) + U_(n-1)(2 y^2 - 1).
    const Q y = twelfth(p);
    const Q half = twelfth(6);
    const Q x = (y + num(1)) * half;
    const auto t = same(at(shifted_chebyshev_t(n), y * y), at(shifted_chebyshev_t(2 * n), x), "T*");
    const auto below = n == 0 ? Result<Q>{Q{}} : at(shifted_chebyshev_u(n - 1), y * y);
    const auto u = same(at(shifted_chebyshev_u(n), y * y).and_then([&](const Q& v) { return below.transform([&](const Q& w) { return v + w; }); }), at(shifted_chebyshev_u(2 * n), x), "U*");
    return both(both(t, u), same(shifted_legendre(n), exact_jacobi(n, Q{}, Q{}).transform([](const Poly& f) {
        Poly out;
        for (const Q& c : f.coefficients() | std::views::reverse) {
            out = out.multiply(Poly::from_coeffs({num(-1), num(2)})).add(Poly::constant(c));
        }
        return out;
    }), "P*"));
}
auto classical(std::int64_t n, std::int64_t p, std::int64_t q, std::int64_t point) -> fuzz::Verdict {
    const Q a = twelfth(p);
    const Q b = twelfth(q);
    const Q x = twelfth(point);
    const auto mirror = same(at(exact_jacobi(n, a, b), num(0) - x), at(exact_jacobi(n, b, a), x).transform([&](const Q& v) { return v * sign(n); }), "Jacobi, -x");
    if (n == 0) {
        return mirror;
    }
    const auto slope = [](const Result<Poly>& f) { return f.transform([](const Poly& v) { return v.derivative(); }); };
    const auto scaled = [](const Result<Poly>& f, const Q& c) { return f.transform([&](const Poly& v) { return v.scale(c); }); };
    const auto jacobi = same(slope(exact_jacobi(n, a, b)), scaled(exact_jacobi(n - 1, a + num(1), b + num(1)), (a + b + num(n + 1)) * twelfth(6)), "Jacobi, the derivative");
    const auto laguerre = same(slope(exact_laguerre(n, a)), scaled(exact_laguerre(n - 1, a + num(1)), num(-1)), "Laguerre, the derivative");
    const auto ultraspherical = same(slope(exact_ultraspherical(n, a)), scaled(exact_ultraspherical(n - 1, a + num(1)), num(2) * a), "ultraspherical, the derivative");
    return both(both(mirror, jacobi), both(laguerre, ultraspherical));
}
// f_n(x) = g_x(n) for whole x and n.
auto dual(std::int64_t n, std::int64_t x, std::int64_t p, std::int64_t q, std::int64_t more) -> fuzz::Verdict {
    const std::int64_t N = std::max(n, x) + more;
    const Q a = twelfth(p);
    const Q b = twelfth(q);
    const auto k = same(at(krawtchouk_polynomial(n, a, N), num(x)), at(krawtchouk_polynomial(x, a, N), num(n)), "Krawtchouk");
    const auto m = same(at(meixner_polynomial(n, a, b), num(x)), at(meixner_polynomial(x, a, b), num(n)), "Meixner");
    const auto c = same(at(charlier_polynomial(n, a), num(x)), at(charlier_polynomial(x, a), num(n)), "Charlier");
    const auto h = same(at(hahn_polynomial(n, a, b, N), num(x)), at(dual_hahn_polynomial(x, a, b, N), num(n) * (num(n + 1) + a + b)), "Hahn");
    return both(both(k, m), both(c, h));
}
auto racah(std::int64_t n, std::int64_t x, std::int64_t p, std::int64_t q, std::int64_t s, std::int64_t u) -> fuzz::Verdict {
    const auto [a, b, c, d] = std::array{twelfth(p), twelfth(q), twelfth(s), twelfth(u)};
    return same(at(racah_polynomial(n, a, b, c, d), num(x) * (num(x + 1) + c + d)), at(racah_polynomial(x, c, d, a, b), num(n) * (num(n + 1) + a + b)), "duality");
}
// sum over x of w(x) K_m(x) K_n(x) and the same for Hahn (18.19).
auto orthogonal(std::int64_t m, std::int64_t n, std::int64_t N, std::int64_t p, std::int64_t q) -> fuzz::Verdict {
    if (m == n || m > N || n > N) {
        return fuzz::skip();
    }
    const Q a = twelfth(p);
    const Q b = twelfth(q);
    Q first;
    Q second;
    // binomial(N, x) p^x (1 - p)^(N - x), and (a + 1)_x (b + 1)_(N - x) / (x! (N - x)!).
    for (std::int64_t x = 0; x <= N; ++x) {
        Q w = Q::from_bigint(binomial(N, x).value_or(BigInt{}));
        Q v = w;
        for (std::int64_t j = 0; j < N; ++j) {
            w = w * (j < x ? a : num(1) - a);
            v = v * (j < x ? a + num(j + 1) : b + num(j - x + 1));
        }
        const auto k = at(krawtchouk_polynomial(m, a, N), num(x)).and_then([&](const Q& f) { return at(krawtchouk_polynomial(n, a, N), num(x)).transform([&](const Q& g) { return f * g * w; }); });
        const auto h = at(hahn_polynomial(m, a, b, N), num(x)).and_then([&](const Q& f) { return at(hahn_polynomial(n, a, b, N), num(x)).transform([&](const Q& g) { return f * g * v; }); });
        if (!k || !h) {
            return fuzz::skip();
        }
        first = first + *k;
        second = second + *h;
    }
    return first.is_zero() && second.is_zero() ? fuzz::pass() : fuzz::Verdict{"a sum that is not 0"};
}
auto wilson(std::int64_t n, std::int64_t p, std::int64_t q, std::int64_t s, std::int64_t u) -> fuzz::Verdict {
    const auto [a, b, c, d] = std::array{twelfth(p), twelfth(q), twelfth(s), twelfth(u)};
    const auto w = wilson_polynomial(n, a, b, c, d);
    const auto h = continuous_dual_hahn_polynomial(n, a, b, c);
    const auto lead = !h ? fuzz::skip() : h->coefficient(static_cast<std::size_t>(n)) == sign(n) ? fuzz::pass() : fuzz::Verdict{"the leading coefficient"};
    const auto first = both(same(w, wilson_polynomial(n, b, a, c, d), "a, b"), same(w, wilson_polynomial(n, d, b, c, a), "a, d"));
    return both(first, both(both(same(h, continuous_dual_hahn_polynomial(n, b, a, c), "S: a, b"), same(h, continuous_dual_hahn_polynomial(n, c, b, a), "S: a, c")), lead));
}
auto continuous(std::int64_t n, std::int64_t p, std::int64_t q, std::int64_t s, std::int64_t u, std::int64_t point) -> fuzz::Verdict {
    const GaussianRational a{twelfth(p), twelfth(q)};
    const GaussianRational b{twelfth(s), twelfth(u)};
    const Q x = twelfth(point);
    const auto swap = same(continuous_hahn_polynomial(n, a, b), continuous_hahn_polynomial(n, b, a), "a, b");
    const auto mirror = same(at(continuous_hahn_polynomial(n, a, b), num(0) - x), at(continuous_hahn_polynomial(n, {a.re, num(0) - a.im}, {b.re, num(0) - b.im}), x).transform([&](const Q& v) { return v * sign(n); }), "-x");
    // p_n(x; a, a + 1/2) = (n + 4 a)_n / 4^n P_n^(2 a)(2 x; pi / 2) for real a: the weights are equal by the duplication
    // formula.
    const Q half = twelfth(6);
    Q scale = num(1);
    for (std::int64_t k = 0; k < n; ++k) {
        scale = scale * (num(4) * a.re + num(n + k)) * twelfth(3);
    }
    const auto joined = same(at(continuous_hahn_polynomial(n, {a.re, Q{}}, {a.re + half, Q{}}), x), at(meixner_pollaczek_polynomial(n, num(2) * a.re, num(1)), num(2) * x).transform([&](const Q& v) { return v * scale; }), "p_n and P_n");
    const auto turned = q == 0 ? fuzz::skip() : same(at(meixner_pollaczek_polynomial(n, a.re, a.im), num(0) - x), at(meixner_pollaczek_polynomial(n, a.re, a.im.reciprocal().value_or(Q{})), x).transform([&](const Q& v) { return v * sign(n); }), "pi - phi");
    return both(both(swap, mirror), both(joined, turned));
}
// x^2 y'' + (a x + 2) y' = n (n + a - 1) y.
auto bessel(std::int64_t n, std::int64_t p) -> fuzz::Verdict {
    const Q a = twelfth(p);
    const auto y = bessel_polynomial(n, a);
    if (!y) {
        return fuzz::Verdict{"no value"};
    }
    const Poly slope = y->derivative();
    const Poly left = slope.derivative().multiply(Poly::monomial(num(1), 2)).add(slope.multiply(Poly::from_coeffs({num(2), a})));
    return left.is_equal(y->scale(num(n) * (num(n - 1) + a))) && y->coefficient(0) == num(1) ? fuzz::pass() : fuzz::Verdict{"the equation"};
}
auto associated(std::int64_t n, std::int64_t p, std::int64_t q, std::int64_t point) -> fuzz::Verdict {
    const Q a = twelfth(p);
    const Q c = twelfth(q);
    const Q x = twelfth(point);
    const auto first = [&](const auto& f, const Result<Q>& here, const Result<Q>& back, std::string_view what) {
        // f_(n+1)(c) = here f_n(c + 1) - back f_(n-1)(c + 2)
        const auto one = at(f(n, c + num(1)), x);
        const auto two = n == 0 ? Result<Q>{Q{}} : at(f(n - 1, c + num(2)), x);
        if (!here || !back || !one || !two) {
            return fuzz::skip();
        }
        return same(at(f(n + 1, c), x), Result<Q>{*here * *one - *back * *two}, what);
    };
    const auto hermite = first([](std::int64_t k, const Q& s) { return associated_hermite(k, s); }, num(2) * x, num(2) * (c + num(1)), "Hermite");
    const auto laguerre = first([&](std::int64_t k, const Q& s) { return associated_laguerre(k, a, s); }, over(num(2) * c + a + num(1) - x, c + num(1)), over(c + num(1) + a, c + num(2)), "Laguerre");
    const auto pollaczek = first([&](std::int64_t k, const Q& s) { return pollaczek_polynomial(k, a, x, c, s); }, over(num(2) * (c + a + x) * x + num(2) * c, c + num(1)), over(c + num(2) * a, c + num(2)), "Pollaczek");
    // The ultraspherical case of the associated Jacobi polynomials.
    Q top = num(1);
    Q bottom = num(1);
    for (std::int64_t k = 0; k < n; ++k) {
        top = top * (num(2) * a + c + num(k));
        bottom = bottom * (a + twelfth(6) + c + num(k));
    }
    const auto jacobi = same(at(pollaczek_polynomial(n, a, Q{}, Q{}, c), x).transform([&](const Q& v) { return v * bottom; }), at(associated_jacobi(n, a - twelfth(6), a - twelfth(6), c), x).transform([&](const Q& v) { return v * top; }), "Jacobi");
    const auto start = same(associated_jacobi(n, a, c, Q{}), exact_jacobi(n, a, c), "Jacobi, c = 0");
    return both(both(hermite, laguerre), both(both(pollaczek, jacobi), start));
}
auto plane(std::int64_t m, std::int64_t n, std::int64_t p, std::int64_t q, std::int64_t s, std::int64_t point) -> fuzz::Verdict {
    const auto [a, b, c, x] = std::array{twelfth(p), twelfth(q), twelfth(s), twelfth(point)};
    const auto disk = disk_polynomial(m, n, a);
    const auto one = !disk ? fuzz::skip() : std::ranges::fold_left(*disk, Q{}, [](const Q& u, const Q& v) { return u + v; }) == num(1) && disk == disk_polynomial(n, m, a) ? fuzz::pass() : fuzz::Verdict{"the disk"};
    // At y = x: P_(m-n)(2 x - 1) x^n (b + 1)_n / n!.
    const std::int64_t degree = m + n;
    const auto triangle = triangle_polynomial(degree, n, a, b, c);
    if (!triangle) {
        return one;
    }
    Q left;
    for (const Poly& part : *triangle | std::views::reverse) {
        left = left * x + part.evaluate(x).value_or(Q{});
    }
    Q factor = num(1);
    for (std::int64_t k = 1; k <= n; ++k) {
        factor = factor * x * (b + num(k)) * num(k).reciprocal().value_or(Q{});
    }
    return both(one, same(Result<Q>{left}, at(exact_jacobi(m, a, b + c + num(2 * n + 1)), num(2) * x - num(1)).transform([&](const Q& v) { return v * factor; }), "the triangle"));
}

}  // namespace

auto main() -> int {
    const auto degree = fuzz::integers(0, 12);
    const auto parameter = fuzz::integers(-60, 60);
    const auto any = fuzz::mixed(fuzz::integers(-5, 15), fuzz::integers(std::numeric_limits<std::int64_t>::min(), std::numeric_limits<std::int64_t>::max()), 0.3);
    return fuzz::Suite("fuzz: nimblecas.askey_scheme", 40)
        .function("shifted_chebyshev_t", shifted, degree, parameter)
        .function("shifted_chebyshev_u", shifted, degree, parameter)
        .function("shifted_legendre", shifted, degree, parameter)
        .function("exact_jacobi", classical, degree, parameter, parameter, parameter)
        .function("exact_ultraspherical", classical, degree, parameter, parameter, parameter)
        .function("exact_laguerre", classical, degree, parameter, parameter, parameter)
        .function("hahn_polynomial", orthogonal, fuzz::integers(0, 7), fuzz::integers(0, 7), fuzz::integers(0, 7), parameter, parameter)
        .function("krawtchouk_polynomial", orthogonal, fuzz::integers(0, 7), fuzz::integers(0, 7), fuzz::integers(0, 7), parameter, parameter)
        .function("dual_hahn_polynomial", dual, degree, degree, parameter, parameter, fuzz::integers(0, 3))
        .function("meixner_polynomial", dual, degree, degree, parameter, parameter, fuzz::integers(0, 3))
        .function("charlier_polynomial", dual, degree, degree, parameter, parameter, fuzz::integers(0, 3))
        .function("racah_polynomial", racah, degree, degree, parameter, parameter, parameter, parameter)
        .function("wilson_polynomial", wilson, degree, parameter, parameter, parameter, parameter)
        .function("continuous_dual_hahn_polynomial", wilson, degree, parameter, parameter, parameter, parameter)
        .function("continuous_hahn_polynomial", continuous, degree, parameter, parameter, parameter, parameter, parameter)
        .function("meixner_pollaczek_polynomial", continuous, degree, parameter, parameter, parameter, parameter, parameter)
        .function("bessel_polynomial", bessel, degree, parameter)
        .function("pollaczek_polynomial", associated, degree, parameter, parameter, parameter)
        .function("associated_jacobi", associated, degree, parameter, parameter, parameter)
        .function("associated_laguerre", associated, degree, parameter, parameter, parameter)
        .function("associated_hermite", associated, degree, parameter, parameter, parameter)
        .function("disk_polynomial", plane, degree, degree, parameter, parameter, parameter, parameter)
        .function("triangle_polynomial", plane, degree, degree, parameter, parameter, parameter, parameter)
        .function("hahn_polynomial", [](std::int64_t n, std::int64_t a, std::int64_t b, std::int64_t N) { return listed(hahn_polynomial(n, twelfth(a), twelfth(b), N)); }, any, any, any, any)
        .function("krawtchouk_polynomial", [](std::int64_t n, std::int64_t a, std::int64_t N) { return listed(krawtchouk_polynomial(n, twelfth(a), N)); }, any, any, any)
        .function("dual_hahn_polynomial", [](std::int64_t n, std::int64_t a, std::int64_t b, std::int64_t N) { return listed(dual_hahn_polynomial(n, twelfth(a), twelfth(b), N)); }, any, any, any, any)
        .function("exact_jacobi", [](std::int64_t n, std::int64_t a, std::int64_t b) { return listed(exact_jacobi(n, twelfth(a), twelfth(b))); }, any, any, any)
        .function("wilson_polynomial", [](std::int64_t n, std::int64_t a, std::int64_t b, std::int64_t c) { return listed(wilson_polynomial(n, twelfth(a), twelfth(b), twelfth(c), twelfth(a))); }, any, any, any, any)
        .function("continuous_hahn_polynomial", [](std::int64_t n, std::int64_t a, std::int64_t b, std::int64_t c) { return listed(continuous_hahn_polynomial(n, {twelfth(a), twelfth(b)}, {twelfth(c), twelfth(a)})); }, any, any, any, any)
        .function("associated_jacobi", [](std::int64_t n, std::int64_t a, std::int64_t b, std::int64_t c) { return listed(associated_jacobi(n, twelfth(a), twelfth(b), twelfth(c))); }, any, any, any, any)
        .function("disk_polynomial", [](std::int64_t m, std::int64_t n, std::int64_t a) { return disk_polynomial(m, n, twelfth(a)); }, any, any, any)
        .function("triangle_polynomial", [](std::int64_t m, std::int64_t n, std::int64_t a, std::int64_t b, std::int64_t c) { return listed(triangle_polynomial(m, n, twelfth(a), twelfth(b), twelfth(c)).transform([](const std::vector<Poly>& p) { return p.back(); })); }, any, any, any, any, any)
        .run();
}
