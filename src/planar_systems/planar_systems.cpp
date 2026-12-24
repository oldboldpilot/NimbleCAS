// @author Olumuyiwa Oluwasanmi

module nimblecas.planar_systems;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.mvpoly;
import nimblecas.roots.real_roots;
import nimblecas.odesolve;
import nimblecas.floquet;

namespace nimblecas {
namespace {

using Q = BigRational;
using Poly = BigRationalPoly;

auto rat(std::int64_t n, std::int64_t d = 1) -> Q { return *Q::make(BigInt::from_i64(n), BigInt::from_i64(d)); }
auto half_of(const Q& a, const Q& b) -> Q { return a.add(b).multiply(rat(1, 2)); }
auto absolute(const Q& a) -> Q { return a.sign() < 0 ? a.negate() : a; }
auto quotient(const Q& a, const Q& b) -> Q { return *a.divide(b); }  // b != 0 at every call

// --- Polynomials in two variables ----------------------------------------------

// c[j] is the coefficient of y^j, a polynomial in x; no trailing zeros.
struct Poly2 {
    std::vector<Poly> c;

    [[nodiscard]] auto is_zero() const -> bool { return c.empty(); }
    [[nodiscard]] auto y_degree() const -> std::size_t { return c.empty() ? 0 : c.size() - 1; }
    [[nodiscard]] auto row(std::size_t j) const -> Poly { return j < c.size() ? c[j] : Poly{}; }
    [[nodiscard]] auto at(std::size_t i, std::size_t j) const -> Q { return row(j).coefficient(i); }
    [[nodiscard]] auto total_degree() const -> std::size_t {
        std::size_t d = 0;
        for (std::size_t j = 0; j < c.size(); ++j) {
            if (!c[j].is_zero()) {
                d = std::max(d, j + static_cast<std::size_t>(c[j].degree()));
            }
        }
        return d;
    }
    auto trim() -> void {
        while (!c.empty() && c.back().is_zero()) {
            c.pop_back();
        }
    }
    auto add(std::size_t i, std::size_t j, const Q& value) -> void {
        if (c.size() <= j) {
            c.resize(j + 1);
        }
        c[j] = c[j].add(Poly::monomial(value, i));
    }
    [[nodiscard]] auto dx() const -> Poly2 {
        Poly2 r;
        for (const Poly& p : c) {
            r.c.push_back(p.derivative());
        }
        r.trim();
        return r;
    }
    [[nodiscard]] auto dy() const -> Poly2 {
        Poly2 r;
        for (std::size_t j = 1; j < c.size(); ++j) {
            r.c.push_back(c[j].scale(rat(static_cast<std::int64_t>(j))));
        }
        r.trim();
        return r;
    }
    [[nodiscard]] auto transpose() const -> Poly2 {
        Poly2 r;
        for (std::size_t j = 0; j < c.size(); ++j) {
            for (std::size_t i = 0; i < c[j].coefficients().size(); ++i) {
                if (!c[j].coefficient(i).is_zero()) {
                    r.add(j, i, c[j].coefficient(i));
                }
            }
        }
        r.trim();
        return r;
    }
    // p(x0, y) as a polynomial in y.
    [[nodiscard]] auto at_x(const Q& x0) const -> Poly {
        std::vector<Q> out;
        for (const Poly& p : c) {
            out.push_back(*p.evaluate(x0));
        }
        return Poly::from_coeffs(std::move(out));
    }
    [[nodiscard]] auto value(const Q& x, const Q& y) const -> Q { return *at_x(x).evaluate(y); }
    // p(a(s), b(s)).
    [[nodiscard]] auto along(const Poly& a, const Poly& b) const -> Poly {
        Poly sum;
        for (std::size_t j = c.size(); j-- > 0;) {
            Poly inner;
            const auto coefficients = c[j].coefficients();
            for (std::size_t i = coefficients.size(); i-- > 0;) {
                inner = inner.multiply(a).add(Poly::constant(coefficients[i]));
            }
            sum = sum.multiply(b).add(inner);
        }
        return sum;
    }
};

auto to_poly2(const MvPoly& p) -> Result<Poly2> {
    Poly2 out;
    for (const MvTerm& term : p.terms()) {
        std::size_t i = 0;
        std::size_t j = 0;
        for (const auto& [name, power] : term.mon.powers) {
            if (power > 64) {
                return make_error<Poly2>(MathError::not_implemented);
            }
            if (name == "x") {
                i += power;
            } else if (name == "y") {
                j += power;
            } else {
                return make_error<Poly2>(MathError::domain_error);
            }
        }
        out.add(i, j, term.coeff);
    }
    out.trim();
    return out;
}

auto to_mv(const Poly2& p) -> MvPoly {
    std::vector<MvTerm> terms;
    for (std::size_t j = 0; j < p.c.size(); ++j) {
        for (std::size_t i = 0; i < p.c[j].coefficients().size(); ++i) {
            Monomial m;
            if (i > 0) {
                m.powers.emplace_back("x", i);
            }
            if (j > 0) {
                m.powers.emplace_back("y", j);
            }
            terms.push_back({std::move(m), p.c[j].coefficient(i)});
        }
    }
    return MvPoly::from_terms(std::move(terms));
}

struct System2 {
    Poly2 p;
    Poly2 q;
};

auto to_system(const PlanarField& field) -> Result<System2> {
    return zip_results(to_poly2(field.p), to_poly2(field.q)).and_then(unpacked([&](auto p, auto q) -> Result<System2> {
        if (p.total_degree() > max_planar_degree || q.total_degree() > max_planar_degree) {
            return make_error<System2>(MathError::not_implemented);
        }
        return System2{std::move(p), std::move(q)};
    }));
}

// --- Exact facts about real roots -----------------------------------------------

auto sign_at(const Poly& p, const Q& x) -> int { return p.evaluate(x)->sign(); }

// The number of distinct roots in (a, b].
auto roots_between(const Poly& p, const Q& a, const Q& b) -> std::size_t {
    if (p.degree() < 1 || !(a < b)) {
        return 0;
    }
    return count_real_roots(p, a, b).value_or(1);
}

auto real_roots(const Poly& p) -> Result<std::vector<RootInterval>> {
    if (p.degree() < 1) {
        return std::vector<RootInterval>{};
    }
    return isolate_real_roots(p);
}

auto floor_of(const Q& v) -> BigInt {
    const auto divided = v.numerator().divmod(v.denominator());
    BigInt q = divided->first;
    if (v.sign() < 0 && !divided->second.is_zero()) {
        q = q.subtract(BigInt::from_i64(1));
    }
    return q;
}

// The rational of smallest denominator in [lo, hi], by continued fractions.
auto simplest_between(const Q& lo, const Q& hi, int depth = 0) -> Q {
    const Q low = Q::from_bigint(floor_of(lo));
    if (low == lo) {
        return lo;
    }
    const Q above = low.add(rat(1));
    if (above <= hi || depth > 200) {
        return above <= hi ? above : lo;
    }
    const Q rest = simplest_between(*hi.subtract(low).reciprocal(), *lo.subtract(low).reciprocal(), depth + 1);
    return low.add(*rest.reciprocal());
}

// Narrow the isolating interval of p to at most `width`, to a point if the root is a rational that
// the width determines.
auto narrow(const Poly& p, RootInterval iv, const Q& width) -> RootInterval {
    if (iv.lo == iv.hi) {
        return iv;
    }
    // Bisection by the sign of the square-free part, which changes at the one root in (lo, hi]:
    // far cheaper than counting with the Sturm sequence at every step.
    Poly simple = p;
    if (const auto common = p.gcd(p.derivative()); common && common->degree() > 0) {
        simple = p.divide(*common)->quotient;
    }
    const int top = sign_at(simple, iv.hi);
    if (top == 0) {
        return {iv.hi, iv.hi};
    }
    while (iv.hi.subtract(iv.lo) > width) {
        const Q middle = half_of(iv.lo, iv.hi);
        const int here = sign_at(simple, middle);
        if (here == 0) {
            return {middle, middle};
        }
        (here == top ? iv.hi : iv.lo) = middle;
    }
    const Q guess = simplest_between(iv.lo, iv.hi);
    if (guess > iv.lo && sign_at(p, guess) == 0) {
        return {guess, guess};
    }
    return iv;
}

auto tiny(int bits) -> Q { return *rat(1, 2).pow(bits); }

// The sign of g at the root of p isolated by iv.
auto sign_at_root(const Poly& g, const Poly& p, RootInterval iv) -> Result<int> {
    iv = narrow(p, iv, tiny(30));
    if (iv.lo == iv.hi) {
        return sign_at(g, iv.lo);
    }
    if (g.is_zero()) {
        return 0;
    }
    return p.gcd(g).and_then([&](const auto& common) -> Result<int> {
        if (roots_between(common, iv.lo, iv.hi) > 0) {
            return 0;
        }
        for (int bits = 60; bits <= 1920; bits *= 2) {
            if (roots_between(g, iv.lo, iv.hi) == 0 && sign_at(g, iv.lo) != 0) {
                return sign_at(g, iv.hi);
            }
            iv = narrow(p, iv, tiny(bits));
            if (iv.lo == iv.hi) {
                return sign_at(g, iv.lo);
            }
        }
        return make_error<int>(MathError::not_converged);
    });
}

// --- Intervals --------------------------------------------------------------------

struct Range {
    Q lo;
    Q hi;
    [[nodiscard]] auto sign() const -> std::optional<int> {
        if (lo.sign() > 0) {
            return 1;
        }
        if (hi.sign() < 0) {
            return -1;
        }
        if (lo.is_zero() && hi.is_zero()) {
            return 0;
        }
        return std::nullopt;
    }
};
auto operator+(const Range& a, const Range& b) -> Range { return {a.lo.add(b.lo), a.hi.add(b.hi)}; }
auto operator-(const Range& a, const Range& b) -> Range { return {a.lo.subtract(b.hi), a.hi.subtract(b.lo)}; }
auto operator*(const Range& a, const Range& b) -> Range {
    const std::array<Q, 4> products{a.lo.multiply(b.lo), a.lo.multiply(b.hi), a.hi.multiply(b.lo),
                                    a.hi.multiply(b.hi)};
    const auto [low, high] = std::ranges::minmax(products);
    return {low, high};
}
auto point_range(const Q& v) -> Range { return {v, v}; }

auto range_of(const Poly2& p, const Range& x, const Range& y) -> Range {
    Range sum = point_range(Q{});
    for (std::size_t j = p.c.size(); j-- > 0;) {
        Range inner = point_range(Q{});
        const auto coefficients = p.c[j].coefficients();
        for (std::size_t i = coefficients.size(); i-- > 0;) {
            inner = inner * x + point_range(coefficients[i]);
        }
        sum = sum * y + inner;
    }
    return sum;
}

// --- Elimination ------------------------------------------------------------------

// The resultant with respect to y, by fraction-free elimination on the Sylvester matrix.
auto eliminate_y(const Poly2& p, const Poly2& q) -> Result<Poly> {
    const std::size_t m = p.y_degree();
    const std::size_t n = q.y_degree();
    const std::size_t size = m + n;
    if (size == 0) {
        return Poly::constant(rat(1));
    }
    std::vector<std::vector<Poly>> a(size, std::vector<Poly>(size));
    for (std::size_t r = 0; r < size; ++r) {
        const bool first = r < n;
        const std::size_t shift = first ? r : r - n;
        const std::size_t degree = first ? m : n;
        for (std::size_t k = 0; k <= degree; ++k) {
            a.at(r).at(shift + k) = (first ? p : q).row(degree - k);
        }
    }
    Poly previous = Poly::constant(rat(1));
    bool negate = false;
    std::size_t k = 0;
    std::optional<Result<Poly>> decided;
    return try_repeat([&] { return !decided && k + 1 < size; }, [&]() -> Result<void> {
        if (a.at(k).at(k).is_zero()) {
            std::size_t other = k + 1;
            while (other < size && a.at(other).at(k).is_zero()) {
                ++other;
            }
            if (other == size) {
                decided = Poly{};
                return {};
            }
            std::swap(a.at(k), a.at(other));
            negate = !negate;
        }
        return try_for_each(std::views::iota(k + 1, std::max<std::size_t>(k + 1, size)), [&](std::size_t i) -> Result<void> {
            return try_for_each(std::views::iota(k + 1, std::max<std::size_t>(k + 1, size)), [&](std::size_t j) -> Result<void> {
                const Poly top = a.at(i).at(j).multiply(a.at(k).at(k))
                                     .subtract(a.at(i).at(k).multiply(a.at(k).at(j)));
                return top.divide(previous).transform([&](const auto& divided) { a.at(i).at(j) = divided.quotient; });
            });
        }).transform([&] {
            previous = a.at(k).at(k);
            ++k;
        });
    }).and_then([&]() -> Result<Poly> {
        if (decided) {
            return *std::move(decided);
        }
        const Poly result = a.at(size - 1).at(size - 1);
        return negate ? result.negate() : result;
    });
}

// --- Equilibria ---------------------------------------------------------------------

struct Zero {
    RootInterval x;
    RootInterval y;
    Poly in_x;  // x is a root of this
    Poly in_y;
    [[nodiscard]] auto x_range() const -> Range { return {x.lo, x.hi}; }
    [[nodiscard]] auto y_range() const -> Range { return {y.lo, y.hi}; }
    auto refine(int bits) -> void {
        x = narrow(in_x, x, tiny(bits));
        y = narrow(in_y, y, tiny(bits));
    }
};

// A common factor in x alone would be a whole line of equilibria.
auto has_vertical_line(const System2& s) -> Result<bool> {
    Poly common;
    return try_for_each(std::array{s.p.c, s.q.c}, [&](const auto& rows) -> Result<void> {
        return try_for_each(rows, [&](const Poly& row) -> Result<void> {
            return common.gcd(row).transform(assign_to(common));
        });
    }).and_then([&] { return real_roots(common); }).and_then([&](const auto& roots) -> Result<bool> { return !roots.empty(); });
}

// Whether the box holds exactly one zero, by Krawczyk's operator.
auto krawczyk(const System2& s, const Range& x, const Range& y) -> bool {
    const Q mx = half_of(x.lo, x.hi);
    const Q my = half_of(y.lo, y.hi);
    const Poly2 px = s.p.dx();
    const Poly2 py = s.p.dy();
    const Poly2 qx = s.q.dx();
    const Poly2 qy = s.q.dy();
    const Q a = px.value(mx, my);
    const Q b = py.value(mx, my);
    const Q c = qx.value(mx, my);
    const Q d = qy.value(mx, my);
    const Q det = a.multiply(d).subtract(b.multiply(c));
    if (det.is_zero()) {
        return false;
    }
    const Q i11 = quotient(d, det);
    const Q i12 = quotient(b.negate(), det);
    const Q i21 = quotient(c.negate(), det);
    const Q i22 = quotient(a, det);
    const Q fx = s.p.value(mx, my);
    const Q fy = s.q.value(mx, my);
    const Range jpx = range_of(px, x, y);
    const Range jpy = range_of(py, x, y);
    const Range jqx = range_of(qx, x, y);
    const Range jqy = range_of(qy, x, y);
    const Range dx = x - point_range(mx);
    const Range dy = y - point_range(my);
    const auto inside = [&](const Q& centre, const Q& u, const Q& v, const Q& e1, const Q& e2,
                            const Range& box) {
        const Range m1 = point_range(e1) - (point_range(u) * jpx + point_range(v) * jqx);
        const Range m2 = point_range(e2) - (point_range(u) * jpy + point_range(v) * jqy);
        const Range k = point_range(centre.subtract(u.multiply(fx).add(v.multiply(fy)))) + m1 * dx + m2 * dy;
        return k.lo > box.lo && k.hi < box.hi;
    };
    return inside(mx, i11, i12, rat(1), Q{}, x) && inside(my, i21, i22, Q{}, rat(1), y);
}

auto inflate(const RootInterval& iv, const Q& by) -> Range { return {iv.lo.subtract(by), iv.hi.add(by)}; }

auto find_zeros(const System2& s) -> Result<std::vector<Zero>> {
    using Out = std::vector<Zero>;
    if (s.p.is_zero() || s.q.is_zero()) {
        const Poly2& other = s.p.is_zero() ? s.q : s.p;
        // The other component vanishes on a curve, unless it has no zero at all.
        if (!other.is_zero() && other.total_degree() == 0) {
            return Out{};
        }
        return make_error<Out>(MathError::not_implemented);
    }
    return zip_results(has_vertical_line(s), has_vertical_line({s.p.transpose(), s.q.transpose()})).and_then(unpacked([&](const auto& line, const auto& other_line) -> Result<Out> {
        if (line || other_line) {
            return make_error<Out>(MathError::not_implemented);
        }
        auto rx = eliminate_y(s.p, s.q);
        auto ry = eliminate_y(s.p.transpose(), s.q.transpose());
        if (!rx || !ry) {
            return make_error<Out>(!rx ? rx.error() : ry.error());
        }
        // A component free of y gives no equation through the Sylvester matrix of size 0.
        if (s.p.y_degree() == 0 && s.q.y_degree() == 0) {
            rx = s.p.row(0).gcd(s.q.row(0));
        }
        if (s.p.transpose().y_degree() == 0 && s.q.transpose().y_degree() == 0) {
            ry = s.p.transpose().row(0).gcd(s.q.transpose().row(0));
        }
        return zip_results(rx, ry).and_then(unpacked([&](const auto& rx, const auto& ry) -> Result<Out> {
            if (rx.is_zero() || ry.is_zero()) {
                return make_error<Out>(MathError::not_implemented);  // a common factor
            }
            return zip_results(real_roots(rx), real_roots(ry)).and_then(unpacked([&](const auto& xs, const auto& ys) -> Result<Out> {
                Out out;
                return try_for_each(xs, [&](const RootInterval& x0) -> Result<void> {
                    return try_for_each(ys, [&](const RootInterval& y0) -> Result<void> {
                        Zero z{x0, y0, rx, ry};
                        bool settled = false;
                        int bits = 16;
                        return try_repeat([&] { return bits <= 512 && !settled; }, [&]() -> Result<void> {
                            z.refine(bits);
                            const auto branch = [&]() -> Result<void> {
                                if (range_of(s.p, z.x_range(), z.y_range()).sign().value_or(0) != 0 ||
                                    range_of(s.q, z.x_range(), z.y_range()).sign().value_or(0) != 0) {
                                    settled = true;
                                } else if (z.x.lo == z.x.hi || z.y.lo == z.y.hi) {
                                    // One coordinate is rational: the other is a root of a gcd in one variable.
                                    const bool x_exact = z.x.lo == z.x.hi;
                                    const Q fixed = x_exact ? z.x.lo : z.y.lo;
                                    const Poly a = x_exact ? s.p.at_x(fixed) : s.p.transpose().at_x(fixed);
                                    const Poly b = x_exact ? s.q.at_x(fixed) : s.q.transpose().at_x(fixed);
                                    return a.gcd(b).transform([&](const auto& common) {
                                        const RootInterval& free = x_exact ? z.y : z.x;
                                        const bool here = free.lo == free.hi ? sign_at(common, free.lo) == 0
                                                                             : roots_between(common, free.lo, free.hi) > 0;
                                        if (here) {
                                            out.push_back(z);
                                        }
                                        settled = true;
                                    });
                                } else {
                                    const Q wide = z.x.hi.subtract(z.x.lo).add(z.y.hi.subtract(z.y.lo));
                                    // The inflated box must not reach another root of either eliminant.
                                    const Range bx = inflate(z.x, wide);
                                    const Range by = inflate(z.y, wide);
                                    if (roots_between(rx, bx.lo, bx.hi) <= 1 && roots_between(ry, by.lo, by.hi) <= 1 &&
                                        krawczyk(s, bx, by)) {
                                        out.push_back(z);
                                        settled = true;
                                    }
                                }
                                return {};
                            };
                            return branch().transform([&] { bits += bits / 2; });
                        }).and_then([&]() -> Result<void> {
                            if (!settled) {
                                return make_error<void>(MathError::not_converged);
                            }
                            return {};
                        });
                    });
                }).and_then([&]() -> Result<Out> { return std::move(out); });
            }));
        }));
    }));
}

// --- Weak foci and centres ----------------------------------------------------------

// The field about the point (x0, y0) moved to the origin.
auto shifted(const Poly2& p, const Q& x0, const Q& y0) -> Poly2 {
    Poly2 out;
    const Poly x = Poly::from_coeffs({x0, rat(1)});
    for (std::size_t j = 0; j < p.c.size(); ++j) {
        // (y + y0)^j spread over the powers of y.
        std::vector<Q> binomial{rat(1)};
        for (std::size_t k = 0; k < j; ++k) {
            std::vector<Q> next(binomial.size() + 1);
            for (std::size_t i = 0; i < binomial.size(); ++i) {
                next.at(i) = next.at(i).add(binomial.at(i).multiply(y0));
                next.at(i + 1) = next.at(i + 1).add(binomial.at(i));
            }
            binomial = std::move(next);
        }
        Poly moved;
        const auto coefficients = p.c[j].coefficients();
        for (std::size_t i = coefficients.size(); i-- > 0;) {
            moved = moved.multiply(x).add(Poly::constant(coefficients[i]));
        }
        for (std::size_t k = 0; k < binomial.size(); ++k) {
            if (out.c.size() <= k) {
                out.c.resize(k + 1);
            }
            out.c[k] = out.c[k].add(moved.scale(binomial.at(k)));
        }
    }
    out.trim();
    return out;
}

// Row reduction of `rows` (augmented by the last column). Returns the pivot column of each row.
auto row_reduce(std::vector<std::vector<Q>>& rows, std::size_t unknowns) -> std::vector<std::size_t> {
    std::vector<std::size_t> pivots;
    std::size_t next = 0;
    for (std::size_t col = 0; col < unknowns && next < rows.size(); ++col) {
        std::size_t found = next;
        while (found < rows.size() && rows.at(found).at(col).is_zero()) {
            ++found;
        }
        if (found == rows.size()) {
            continue;
        }
        std::swap(rows.at(found), rows.at(next));
        const Q scale = *rows.at(next).at(col).reciprocal();
        for (Q& v : rows.at(next)) {
            v = v.multiply(scale);
        }
        for (std::size_t r = 0; r < rows.size(); ++r) {
            const Q factor = rows.at(r).at(col);
            if (r != next && !factor.is_zero()) {
                std::ranges::transform(rows.at(r), rows.at(next), rows.at(r).begin(),
                                       [&](const Q& a, const Q& b) { return a.subtract(factor.multiply(b)); });
            }
        }
        pivots.push_back(col);
        ++next;
    }
    return pivots;
}

// Homogeneous polynomials of degree k as k + 1 coefficients, entry i that of x^i y^(k - i).
using Form = std::vector<Q>;

auto homogeneous(const Poly2& p, std::size_t k) -> Form {
    Form f(k + 1);
    for (std::size_t i = 0; i <= k; ++i) {
        f.at(i) = p.at(i, k - i);
    }
    return f;
}

auto focal_values(const System2& s, std::size_t order) -> Result<FocalValues> {
    const Q a = s.p.at(1, 0);
    const Q b = s.p.at(0, 1);
    const Q c = s.q.at(1, 0);
    const Q d = s.q.at(0, 1);
    const Q det = a.multiply(d).subtract(b.multiply(c));
    if (!s.p.at(0, 0).is_zero() || !s.q.at(0, 0).is_zero() || !a.add(d).is_zero() || det.sign() <= 0) {
        return make_error<FocalValues>(MathError::domain_error);
    }
    const std::size_t top = 2 * order + 2;
    std::vector<Form> v(top + 1);
    const Form v2{b.negate(), a.multiply(rat(-2)), c};
    v.at(2) = v2;
    Form power = v2;  // V2^(k/2) for the current even k
    FocalValues out{.values = {}, .asymptotically_stable = DynamicsVerdict::undecided};
    for (std::size_t k = 3; k <= top; ++k) {
        const bool even = k % 2 == 0;
        if (even) {
            Form next(power.size() + 2);
            for (std::size_t i = 0; i < power.size(); ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    next.at(i + j) = next.at(i + j).add(power.at(i).multiply(v2.at(j)));
                }
            }
            power = std::move(next);
        }
        // The terms of degree k of grad(V_2 + ... + V_{k-1}) . (nonlinear part).
        Form h(k + 1);
        for (std::size_t j = 2; j < k; ++j) {
            const std::size_t m = k - j + 1;
            const Form fp = homogeneous(s.p, m);
            const Form fq = homogeneous(s.q, m);
            for (std::size_t i = 0; i <= j; ++i) {
                const Q coefficient = v.at(j).at(i);
                if (coefficient.is_zero()) {
                    continue;
                }
                for (std::size_t l = 0; l <= m; ++l) {
                    if (i > 0) {
                        h.at(i - 1 + l) = h.at(i - 1 + l).add(
                            coefficient.multiply(rat(static_cast<std::int64_t>(i))).multiply(fp.at(l)));
                    }
                    if (j > i) {
                        h.at(i + l) = h.at(i + l).add(
                            coefficient.multiply(rat(static_cast<std::int64_t>(j - i))).multiply(fq.at(l)));
                    }
                }
            }
        }
        // L V_k - eta V2^(k/2) = -h.
        const std::size_t unknowns = k + 1 + (even ? 1 : 0);
        std::vector<std::vector<Q>> rows(k + 1, std::vector<Q>(unknowns + 1));
        for (std::size_t i = 0; i <= k; ++i) {
            const auto ii = static_cast<std::int64_t>(i);
            const auto rest = static_cast<std::int64_t>(k - i);
            rows.at(i).at(i) = a.multiply(rat(ii)).add(d.multiply(rat(rest)));
            if (i > 0) {
                Q& entry = rows.at(i - 1).at(i);
                entry = entry.add(b.multiply(rat(ii)));
            }
            if (i < k) {
                Q& entry = rows.at(i + 1).at(i);
                entry = entry.add(c.multiply(rat(rest)));
            }
        }
        for (std::size_t i = 0; i <= k; ++i) {
            if (even) {
                rows.at(i).at(k + 1) = power.at(i).negate();
            }
            rows.at(i).at(unknowns) = h.at(i).negate();
        }
        const auto pivots = row_reduce(rows, unknowns);
        Form solution(unknowns);
        for (std::size_t r = 0; r < pivots.size(); ++r) {
            solution.at(pivots.at(r)) = rows.at(r).at(unknowns);
        }
        v.at(k) = Form(solution.begin(), solution.begin() + static_cast<std::ptrdiff_t>(k + 1));
        if (!even) {
            continue;
        }
        const Q eta = solution.back();
        out.values.push_back(eta);
        if (!eta.is_zero()) {
            // V2 has the sign of c: for negative V2 the roles swap with the parity of the power.
            const std::size_t m = k / 2;
            const int sign = eta.sign() * ((c.sign() < 0 && (m + 1) % 2 != 0) ? -1 : 1);
            out.asymptotically_stable = sign < 0 ? DynamicsVerdict::proved : DynamicsVerdict::refuted;
            break;
        }
    }
    return out;
}

// p(x, -y) = -p(x, y) and q(x, -y) = q(x, y): a time-reversing symmetry about a line through the
// origin, which closes every orbit near a point with imaginary eigenvalues.
auto reversible(const System2& s) -> bool {
    const auto parity = [](const Poly2& f, std::size_t wanted) {
        for (std::size_t j = 0; j < f.c.size(); ++j) {
            if (j % 2 != wanted && !f.c[j].is_zero()) {
                return false;
            }
        }
        return true;
    };
    return (parity(s.p, 1) && parity(s.q, 0)) || (parity(s.q.transpose(), 1) && parity(s.p.transpose(), 0));
}

struct Classified {
    EquilibriumType type;
    bool proved;
};

// det = 0, trace != 0 at the origin: the flow on the centre manifold decides.
auto semi_hyperbolic(const System2& s) -> Classified {
    constexpr std::size_t kOrder = 12;
    const Q a = s.p.at(1, 0);
    const Q b = s.p.at(0, 1);
    const Q c = s.q.at(1, 0);
    const Q d = s.q.at(0, 1);
    const Q lambda = a.add(d);
    // Columns of the change of variables: the kernel, and the range of A (the other eigenvector).
    const bool first = !a.is_zero() || !b.is_zero();
    const Q k1 = first ? b : d;
    const Q k2 = first ? a.negate() : c.negate();
    const bool column = !a.is_zero() || !c.is_zero();
    const Q e1 = column ? a : b;
    const Q e2 = column ? c : d;
    const Q det = k1.multiply(e2).subtract(e1.multiply(k2));
    if (det.is_zero()) {
        return {EquilibriumType::degenerate, false};
    }
    // x = k1 u + e1 v, y = k2 u + e2 v; u' and v' as polynomials in (u, v).
    const auto substitute = [&](const Poly2& f) {
        Poly2 out;
        Poly2 xs;
        xs.add(1, 0, k1);
        xs.add(0, 1, e1);
        Poly2 ys;
        ys.add(1, 0, k2);
        ys.add(0, 1, e2);
        const auto product = [](const Poly2& l, const Poly2& r) {
            Poly2 m;
            if (l.is_zero() || r.is_zero()) {
                return m;
            }
            m.c.resize(l.c.size() + r.c.size() - 1);
            for (std::size_t i = 0; i < l.c.size(); ++i) {
                for (std::size_t j = 0; j < r.c.size(); ++j) {
                    const std::size_t at = i + j;
                    m.c[at] = m.c[at].add(l.c[i].multiply(r.c[j]));
                }
            }
            return m;
        };
        Poly2 one;
        one.add(0, 0, rat(1));
        Poly2 y_power = one;
        for (std::size_t j = 0; j <= max_planar_degree; ++j) {
            Poly2 term = y_power;
            for (std::size_t i = 0; i + j <= max_planar_degree; ++i) {
                const Q coefficient = f.at(i, j);
                if (!coefficient.is_zero()) {
                    out.c.resize(std::max(out.c.size(), term.c.size()));
                    for (std::size_t r = 0; r < term.c.size(); ++r) {
                        out.c[r] = out.c[r].add(term.c[r].scale(coefficient));
                    }
                }
                term = product(term, xs);
            }
            y_power = product(y_power, ys);
        }
        out.trim();
        return out;
    };
    const Poly2 fp = substitute(s.p);
    const Poly2 fq = substitute(s.q);
    Poly2 u;
    Poly2 w;
    const std::size_t rows = std::max(fp.c.size(), fq.c.size());
    u.c.resize(rows);
    w.c.resize(rows);
    for (std::size_t j = 0; j < rows; ++j) {
        u.c[j] = fp.row(j).scale(quotient(e2, det)).subtract(fq.row(j).scale(quotient(e1, det)));
        w.c[j] = fq.row(j).scale(quotient(k1, det)).subtract(fp.row(j).scale(quotient(k2, det)));
    }
    const auto truncate = [](const Poly& p) {
        std::vector<Q> kept(p.coefficients().begin(), p.coefficients().end());
        kept.resize(std::min(kept.size(), kOrder + 1));
        return Poly::from_coeffs(std::move(kept));
    };
    // f(u, h(u)), truncated.
    const auto on_curve = [&](const Poly2& f, const Poly& h) {
        Poly sum;
        for (std::size_t j = f.c.size(); j-- > 0;) {
            sum = truncate(sum.multiply(h).add(f.c[j]));
        }
        return sum;
    };
    // v = h(u) solves h' U = lambda h + (W - lambda v); each sweep fixes one more order.
    Poly2 rest = w;
    rest.add(0, 1, lambda.negate());
    rest.trim();
    Poly h;
    for (std::size_t sweep = 0; sweep < kOrder; ++sweep) {
        h = truncate(h.derivative().multiply(on_curve(u, h)).subtract(on_curve(rest, h))).scale(*lambda.reciprocal());
    }
    const Poly g = on_curve(u, h);
    for (std::size_t m = 2; m <= kOrder; ++m) {
        const int sign = g.coefficient(m).sign();
        if (sign == 0) {
            continue;
        }
        if (m % 2 == 0) {
            return {EquilibriumType::saddle_node, true};
        }
        if (sign * lambda.sign() < 0) {
            return {EquilibriumType::saddle, true};
        }
        return {lambda.sign() < 0 ? EquilibriumType::stable_node : EquilibriumType::unstable_node, true};
    }
    return {EquilibriumType::degenerate, false};
}

auto hyperbolic_type(int det, int trace, int disc) -> Classified {
    if (det < 0) {
        return {EquilibriumType::saddle, true};
    }
    if (disc >= 0) {
        return {trace < 0 ? EquilibriumType::stable_node : EquilibriumType::unstable_node, true};
    }
    return {trace < 0 ? EquilibriumType::stable_focus : EquilibriumType::unstable_focus, true};
}

auto classify(const System2& s, Zero z) -> Classified {
    const Poly2 trace_poly = [&] {
        Poly2 t = s.p.dx();
        const Poly2 other = s.q.dy();
        t.c.resize(std::max(t.c.size(), other.c.size()));
        for (std::size_t j = 0; j < other.c.size(); ++j) {
            t.c[j] = t.c[j].add(other.c[j]);
        }
        t.trim();
        return t;
    }();
    const Poly2 px = s.p.dx();
    const Poly2 py = s.p.dy();
    const Poly2 qx = s.q.dx();
    const Poly2 qy = s.q.dy();
    for (int bits = 32; bits <= 256; bits *= 2) {
        z.refine(bits);
        const Range x = z.x_range();
        const Range y = z.y_range();
        const Range trace = range_of(trace_poly, x, y);
        const Range det = range_of(px, x, y) * range_of(qy, x, y) - range_of(py, x, y) * range_of(qx, x, y);
        const Range disc = trace * trace - point_range(rat(4)) * det;
        const auto d = det.sign();
        const auto t = trace.sign();
        const bool exact = z.x.lo == z.x.hi && z.y.lo == z.y.hi;
        if (d && *d < 0) {
            return {EquilibriumType::saddle, true};
        }
        if (d && *d > 0 && t && *t != 0) {
            // disc is exact zero only at a point; a degenerate node is a node.
            const auto node = disc.sign();
            if (node) {
                return hyperbolic_type(*d, *t, *node);
            }
            continue;
        }
        if (d && *d > 0 && t && *t == 0) {
            if (trace_poly.is_zero()) {
                return {EquilibriumType::center, true};  // Hamiltonian
            }
            if (!exact) {
                return {EquilibriumType::centre_or_focus, false};
            }
            const System2 local{shifted(s.p, z.x.lo, z.y.lo), shifted(s.q, z.x.lo, z.y.lo)};
            if (reversible(local)) {
                return {EquilibriumType::center, true};
            }
            const auto focal = focal_values(local, 4);
            if (focal && focal->asymptotically_stable != DynamicsVerdict::undecided) {
                return {focal->asymptotically_stable == DynamicsVerdict::proved ? EquilibriumType::stable_focus
                                                                                 : EquilibriumType::unstable_focus,
                        true};
            }
            return {EquilibriumType::centre_or_focus, false};
        }
        if (exact) {
            if (t && *t != 0 && d && *d == 0) {
                return semi_hyperbolic({shifted(s.p, z.x.lo, z.y.lo), shifted(s.q, z.x.lo, z.y.lo)});
            }
            break;
        }
    }
    return {EquilibriumType::degenerate, false};
}

auto middle(const RootInterval& iv) -> double { return half_of(iv.lo, iv.hi).to_double(); }

auto equilibrium_of(const System2& s, Zero z) -> PlanarEquilibrium {
    const Classified c = classify(s, z);
    z.refine(60);
    return {z.x, z.y, middle(z.x), middle(z.y), c.type, c.proved};
}

// --- Polygons --------------------------------------------------------------------------

using Polygon = std::span<const PlanarPoint>;

auto cross(const PlanarPoint& o, const PlanarPoint& a, const PlanarPoint& b) -> int {
    return a.x.subtract(o.x).multiply(b.y.subtract(o.y))
        .subtract(a.y.subtract(o.y).multiply(b.x.subtract(o.x)))
        .sign();
}

auto within(const PlanarPoint& a, const PlanarPoint& b, const PlanarPoint& p) -> bool {
    return p.x >= std::min(a.x, b.x) && p.x <= std::max(a.x, b.x) && p.y >= std::min(a.y, b.y) &&
           p.y <= std::max(a.y, b.y);
}

auto segments_meet(const PlanarPoint& a, const PlanarPoint& b, const PlanarPoint& c, const PlanarPoint& d)
    -> bool {
    // Disjoint bounding boxes, without the multiplications.
    if (std::max(a.x, b.x) < std::min(c.x, d.x) || std::max(c.x, d.x) < std::min(a.x, b.x) ||
        std::max(a.y, b.y) < std::min(c.y, d.y) || std::max(c.y, d.y) < std::min(a.y, b.y)) {
        return false;
    }
    const int s1 = cross(a, b, c);
    const int s2 = cross(a, b, d);
    const int s3 = cross(c, d, a);
    const int s4 = cross(c, d, b);
    if (s1 * s2 < 0 && s3 * s4 < 0) {
        return true;
    }
    return (s1 == 0 && within(a, b, c)) || (s2 == 0 && within(a, b, d)) || (s3 == 0 && within(c, d, a)) ||
           (s4 == 0 && within(c, d, b));
}

auto next_vertex(Polygon p, std::size_t i) -> const PlanarPoint& {
    const std::size_t next = (i + 1) % p.size();
    return p[next];
}

auto is_simple(Polygon p) -> bool {
    const std::size_t n = p.size();
    if (n < 3 || n > 512) {
        return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        const PlanarPoint& a = p[i];
        const PlanarPoint& b = next_vertex(p, i);
        if (a.x == b.x && a.y == b.y) {
            return false;
        }
        // The neighbouring edge must not fold back along this one.
        const PlanarPoint& after = next_vertex(p, (i + 1) % n);
        if (cross(a, b, after) == 0 && (within(a, b, after) || within(b, after, a))) {
            return false;
        }
        for (std::size_t j = i + 2; j < n; ++j) {
            if ((j + 1) % n != i && segments_meet(a, b, p[j], next_vertex(p, j))) {
                return false;
            }
        }
    }
    return true;
}

// +1 counter-clockwise, -1 clockwise.
auto orientation(Polygon p) -> int {
    Q twice;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const PlanarPoint& a = p[i];
        const PlanarPoint& b = next_vertex(p, i);
        twice = twice.add(a.x.multiply(b.y).subtract(b.x.multiply(a.y)));
    }
    return twice.sign();
}

// For a point not on the boundary.
auto contains(Polygon p, const PlanarPoint& z) -> bool {
    bool inside = false;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const PlanarPoint& a = p[i];
        const PlanarPoint& b = next_vertex(p, i);
        if ((a.y > z.y) != (b.y > z.y)) {
            const int side = cross(a, b, z);
            if ((b.y > a.y) == (side > 0)) {
                inside = !inside;
            }
        }
    }
    return inside;
}

auto edge_path(const PlanarPoint& a, const PlanarPoint& b) -> std::pair<Poly, Poly> {
    return {Poly::from_coeffs({a.x, b.x.subtract(a.x)}), Poly::from_coeffs({a.y, b.y.subtract(a.y)})};
}

auto binomial(std::size_t n, std::size_t k) -> Q {
    Q r = rat(1);
    for (std::size_t i = 0; i < k; ++i) {
        r = r.multiply(rat(static_cast<std::int64_t>(n - i), static_cast<std::int64_t>(i + 1)));
    }
    return r;
}

// Whether p has a root in [0, 1].
auto vanishes_on_unit(const Poly& p) -> bool {
    if (p.is_zero()) {
        return true;
    }
    // Bernstein coefficients of one strict sign settle it at once; Sturm is needed only otherwise.
    const auto n = static_cast<std::size_t>(p.degree());
    int sign = sign_at(p, Q{});
    bool one_sign = sign != 0;
    for (std::size_t k = 1; k <= n && one_sign; ++k) {
        Q sum;
        for (std::size_t i = 0; i <= k; ++i) {
            sum = sum.add(p.coefficient(i).multiply(quotient(binomial(k, i), binomial(n, i))));
        }
        one_sign = sum.sign() == sign;
    }
    if (one_sign) {
        return false;
    }
    return sign_at(p, Q{}) == 0 || roots_between(p, Q{}, rat(1)) > 0;
}

auto wind(const System2& s, Polygon polygon) -> Result<int> {
    // The signs met going round: of q between its zeros, and of p at them.
    struct Mark {
        bool zero;
        int sign;
    };
    std::vector<Mark> marks;
    return try_for_each(std::views::iota(0UZ, polygon.size()), [&](std::size_t e) -> Result<void> {
        const auto [x, y] = edge_path(polygon[e], next_vertex(polygon, e));
        const Poly p = s.p.along(x, y);
        const Poly q = s.q.along(x, y);
        // A common zero is possible only where both vanish; the gcd is the expensive test.
        return ((vanishes_on_unit(p) && vanishes_on_unit(q)) ? p.gcd(q).and_then([&](const auto& common) -> Result<void> {
                if (vanishes_on_unit(common)) {
                    return make_error<void>(MathError::domain_error);
                }
                return {};
            }) : Result<void>{}).and_then([&]() -> Result<void> {
            if (q.is_zero()) {
                marks.push_back({true, sign_at(p, Q{})});
                return {};
            }
            const bool at_end = sign_at(q, rat(1)) == 0;
            // q without its zeros at the two ends.
            Poly inner = q;
            for (const Q& end : {Q{}, rat(1)}) {
                const Poly factor = Poly::from_coeffs({end.negate(), rat(1)});
                while (sign_at(inner, end) == 0) {
                    inner = inner.divide(factor)->quotient;
                }
            }
            return real_roots(inner).and_then([&](const auto& all) -> Result<void> {
                std::vector<RootInterval> roots;
                for (RootInterval r : all) {
                    for (int bits = 8; r.lo < r.hi && (r.lo < Q{} || r.hi >= rat(1)) && r.lo < rat(1) && r.hi > Q{}; bits *= 2) {
                        if (bits > 4096) {
                            return make_error<void>(MathError::not_converged);
                        }
                        r = narrow(inner, r, tiny(bits));
                    }
                    if (r.lo >= Q{} && r.hi < rat(1) && r.hi > Q{}) {
                        roots.push_back(r);
                    }
                }
                Q previous;  // the upper end of the last interval
                for (RootInterval r : roots) {
                    for (int bits = 16; !(previous < r.lo || (previous == Q{} && r.lo == Q{} && r.hi > Q{})); bits *= 2) {
                        if (bits > 4096) {
                            return make_error<void>(MathError::not_converged);
                        }
                        r = narrow(inner, r, tiny(bits));
                        if (r.lo == r.hi && previous < r.lo) {
                            break;
                        }
                    }
                    // A sample strictly between the previous root and this one.
                    Q sample = half_of(previous, r.lo);
                    if (r.lo == Q{}) {
                        sample = Q{};
                    }
                    Q probe = sample;
                    if (probe.is_zero() && sign_at(q, probe) == 0) {
                        Q step = r.hi;
                        do {
                            step = step.multiply(rat(1, 2));
                            probe = step;
                        } while (roots_between(inner, Q{}, probe) > 0);
                    }
                    marks.push_back({false, sign_at(q, probe)});
                    Q inside = r.lo == r.hi ? r.lo : r.hi;
                    for (int bits = 16; r.lo < r.hi && (roots_between(p, r.lo, r.hi) > 0 || sign_at(p, r.lo) == 0); bits *= 2) {
                        if (bits > 4096) {
                            return make_error<void>(MathError::not_converged);
                        }
                        r = narrow(inner, r, tiny(bits));
                        inside = r.hi;
                    }
                    marks.push_back({true, sign_at(p, inside)});
                    previous = r.hi;
                }
                // Past the last root.
                Q sample = half_of(previous, rat(1));
                if (!(sign_at(q, sample) != 0)) {
                    return make_error<void>(MathError::not_converged);
                }
                marks.push_back({false, sign_at(q, sample)});
                if (at_end) {
                    marks.push_back({true, sign_at(p, rat(1))});
                }
                return {};
            });
        });
    }).and_then([&]() -> Result<int> {
        const auto first = std::ranges::find_if(marks, [](const Mark& m) { return !m.zero; });
        if (first == marks.end()) {
            return 0;
        }
        std::ranges::rotate(marks, first);
        int before = marks.front().sign;
        int crossing = 0;  // the sign of p in the block of zeros since the last sample
        int total = 0;
        marks.push_back(marks.front());
        for (const Mark& m : marks) {
            if (m.zero) {
                crossing = m.sign;
                continue;
            }
            if (crossing > 0) {
                total += m.sign - before;
            }
            before = m.sign;
            crossing = 0;
        }
        return total / 2;
    });
}

auto square_about(Zero z, std::span<const Zero> others) -> std::vector<PlanarPoint> {
    Q h = rat(1);
    for (int bits = 8;; bits *= 2) {
        z.refine(bits);
        bool clear = true;
        for (Zero other : others) {
            other.refine(bits);
            const auto gap = [](const RootInterval& a, const RootInterval& b) {
                return std::max({Q{}, a.lo.subtract(b.hi), b.lo.subtract(a.hi)});
            };
            const Q far = std::max(gap(z.x, other.x), gap(z.y, other.y));
            const bool same = z.x.lo <= other.x.hi && other.x.lo <= z.x.hi && z.y.lo <= other.y.hi &&
                              other.y.lo <= z.y.hi;
            if (same) {
                continue;
            }
            h = std::min(h, far.multiply(rat(1, 4)));
            clear = clear && !far.is_zero();
        }
        const Q wide = std::max(z.x.hi.subtract(z.x.lo), z.y.hi.subtract(z.y.lo));
        if ((clear && !h.is_zero() && wide < h) || bits > 1024) {
            break;
        }
    }
    // Vertices with short denominators: exact arithmetic on the sides costs by the digit.
    Q unit = rat(1);
    while (unit.multiply(rat(4)) > h && unit > tiny(4096)) {
        unit = unit.multiply(rat(1, 2));
    }
    const auto snap = [&](const Q& v) { return Q::from_bigint(floor_of(quotient(v, unit))).multiply(unit); };
    const Q margin = h.multiply(rat(1, 2));
    const Q x0 = snap(z.x.lo.subtract(margin));
    const Q x1 = snap(z.x.hi.add(margin)).add(unit);
    const Q y0 = snap(z.y.lo.subtract(margin));
    const Q y1 = snap(z.y.hi.add(margin)).add(unit);
    return {{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}};
}

// Where an equilibrium lies; not_converged if it cannot be told from the boundary.
auto locate(Zero& z, Polygon polygon) -> Result<bool> {
    for (int bits = 16; bits <= 1024; bits *= 2) {
        z.refine(bits);
        const PlanarPoint low{z.x.lo, z.y.lo};
        const PlanarPoint high{z.x.hi, z.y.hi};
        const std::array<PlanarPoint, 4> box{low, {z.x.hi, z.y.lo}, high, {z.x.lo, z.y.hi}};
        bool touches = false;
        for (std::size_t i = 0; i < polygon.size() && !touches; ++i) {
            const PlanarPoint& a = polygon[i];
            const PlanarPoint& b = next_vertex(polygon, i);
            touches = a.x >= low.x && a.x <= high.x && a.y >= low.y && a.y <= high.y;
            for (std::size_t j = 0; j < 4 && !touches; ++j) {
                touches = segments_meet(a, b, box.at(j), box.at((j + 1) % 4));
            }
        }
        if (!touches) {
            return contains(polygon, low);
        }
    }
    return make_error<bool>(MathError::not_converged);
}

// --- Bernstein ---------------------------------------------------------------------------

// The Bernstein coefficients of d on the box; the corner ones are values of d.
struct Bernstein {
    int low_sign = 0;   // of the least coefficient
    int high_sign = 0;  // of the greatest
    bool corner_positive = false;
    bool corner_negative = false;
};
auto bernstein(const Poly2& d, const PlanarRectangle& box) -> Bernstein {
    const Poly x = Poly::from_coeffs({box.x_low, box.x_high.subtract(box.x_low)});
    const std::size_t m = d.y_degree();
    std::size_t n = 0;
    // q(u, v) = d(x_low + u wx, y_low + v wy).
    Poly2 q;
    for (std::size_t j = 0; j < d.c.size(); ++j) {
        Poly moved;
        const auto coefficients = d.c[j].coefficients();
        for (std::size_t i = coefficients.size(); i-- > 0;) {
            moved = moved.multiply(x).add(Poly::constant(coefficients[i]));
        }
        q.c.push_back(moved);
    }
    const Poly2 turned = q.transpose();  // now in (v, u)
    Poly2 done;
    const Poly y = Poly::from_coeffs({box.y_low, box.y_high.subtract(box.y_low)});
    for (const Poly& row : turned.c) {
        Poly moved;
        const auto coefficients = row.coefficients();
        for (std::size_t i = coefficients.size(); i-- > 0;) {
            moved = moved.multiply(y).add(Poly::constant(coefficients[i]));
        }
        done.c.push_back(moved);  // index: power of u; the polynomial: in v
        n = std::max(n, done.c.size() - 1);
    }
    Bernstein out;
    bool started = false;
    Q least;
    Q greatest;
    for (std::size_t k = 0; k <= n; ++k) {
        for (std::size_t l = 0; l <= m; ++l) {
            Q sum;
            for (std::size_t i = 0; i <= k; ++i) {
                for (std::size_t j = 0; j <= l; ++j) {
                    const Q a = done.row(i).coefficient(j);
                    if (!a.is_zero()) {
                        sum = sum.add(a.multiply(quotient(binomial(k, i), binomial(n, i)))
                                          .multiply(quotient(binomial(l, j), binomial(m, j))));
                    }
                }
            }
            if ((k == 0 || k == n) && (l == 0 || l == m)) {
                out.corner_positive |= sum.sign() > 0;
                out.corner_negative |= sum.sign() < 0;
            }
            least = started ? std::min(least, sum) : sum;
            greatest = started ? std::max(greatest, sum) : sum;
            started = true;
        }
    }
    out.low_sign = least.sign();
    out.high_sign = greatest.sign();
    return out;
}

auto weighted_divergence(const PlanarField& field, const MvPoly& weight) -> Result<Poly2> {
    return to_system(field).and_then([&](const auto&) { return to_poly2(weight); }).and_then([&](const auto& w) -> Result<Poly2> {
        if (w.total_degree() > max_planar_degree) {
            return make_error<Poly2>(MathError::not_implemented);
        }
        const MvPoly d = (weight * field.p).partial_derivative("x") + (weight * field.q).partial_derivative("y");
        return to_poly2(d);
    });
}

// --- Infinity -----------------------------------------------------------------------------

auto node_or_saddle(int first, int second) -> Classified {
    if (first == 0 || second == 0) {
        return {EquilibriumType::degenerate, false};
    }
    if (first * second < 0) {
        return {EquilibriumType::saddle, true};
    }
    return {first < 0 ? EquilibriumType::stable_node : EquilibriumType::unstable_node, true};
}

// --- Numerics ----------------------------------------------------------------------------------

struct Dense2 {
    std::size_t rows = 0;
    std::vector<double> values;  // coefficient of x^i y^j, row j
    std::size_t columns = 0;
    [[nodiscard]] auto operator()(double x, double y) const -> double {
        double sum = 0.0;
        for (std::size_t j = rows; j-- > 0;) {
            double inner = 0.0;
            const auto row = std::span<const double>{values}.subspan(j * columns, columns);
            for (std::size_t i = columns; i-- > 0;) {
                inner = inner * x + row[i];
            }
            sum = sum * y + inner;
        }
        return sum;
    }
};

auto dense(const Poly2& p) -> Dense2 {
    Dense2 d;
    d.rows = p.c.size();
    for (const Poly& row : p.c) {
        d.columns = std::max(d.columns, row.coefficients().size());
    }
    for (const Poly& row : p.c) {
        for (std::size_t i = 0; i < d.columns; ++i) {
            d.values.push_back(row.coefficient(i).to_double());
        }
    }
    return d;
}

auto rhs_of(const System2& s) -> OdeRhs {
    return [p = dense(s.p), q = dense(s.q)](double, std::span<const double> y, std::span<double> dydt)
               -> Result<void> {
        dydt[0] = p(y[0], y[1]);
        dydt[1] = q(y[0], y[1]);
        return {};
    };
}

auto finite(PlanarSample z) -> bool { return std::isfinite(z.x) && std::isfinite(z.y); }

const OdeOptions kOrbit{.method = OdeMethod::dop853, .relative = 1e-10, .absolute = 1e-12, .max_steps = 20'000};

auto from_double(double v) -> Q {
    int exponent = 0;
    const double mantissa = std::frexp(v, &exponent);
    const auto whole = static_cast<std::int64_t>(std::ldexp(mantissa, 53));
    return rat(whole).multiply(*rat(2).pow(exponent - 53));
}

}  // namespace

auto to_string(EquilibriumType type) -> std::string_view {
    switch (type) {
        case EquilibriumType::saddle: return "saddle";
        case EquilibriumType::stable_node: return "stable node";
        case EquilibriumType::unstable_node: return "unstable node";
        case EquilibriumType::stable_focus: return "stable focus";
        case EquilibriumType::unstable_focus: return "unstable focus";
        case EquilibriumType::center: return "center";
        case EquilibriumType::saddle_node: return "saddle-node";
        case EquilibriumType::centre_or_focus: return "centre or focus";
        case EquilibriumType::degenerate: return "degenerate";
    }
    return "unknown";
}

auto planar_equilibria(const PlanarField& field) -> Result<std::vector<PlanarEquilibrium>> {
    using Out = std::vector<PlanarEquilibrium>;
    return to_system(field).and_then([&](const auto& s) -> Result<Out> {
        return find_zeros(s).and_then([&](const auto& zeros) -> Result<Out> {
            Out out;
            for (const Zero& z : zeros) {
                out.push_back(equilibrium_of(s, z));
            }
            return std::move(out);
        });
    });
}

auto lyapunov_quantities(const PlanarField& field, const PlanarPoint& point, std::size_t order)
    -> Result<FocalValues> {
    return to_system(field).and_then([&](const auto& s) -> Result<FocalValues> {
        if (order < 1 || order > 6) {
            return make_error<FocalValues>(MathError::domain_error);
        }
        return focal_values({shifted(s.p, point.x, point.y), shifted(s.q, point.x, point.y)}, order);
    });
}

auto winding_number(const PlanarField& field, std::span<const PlanarPoint> polygon) -> Result<int> {
    return to_system(field).and_then([&](const auto& s) -> Result<int> {
        if (polygon.size() < 3 || polygon.size() > 512) {
            return make_error<int>(MathError::domain_error);
        }
        return wind(s, polygon);
    });
}

auto equilibrium_index(const PlanarField& field, std::size_t which) -> Result<int> {
    return to_system(field).and_then([&](const auto& s) -> Result<int> {
        return find_zeros(s).and_then([&](const auto& zeros) -> Result<int> {
            if (which >= zeros.size()) {
                return make_error<int>(MathError::domain_error);
            }
            return wind(s, square_about(zeros.at(which), zeros));
        });
    });
}

auto dulac_test(const PlanarField& field, const MvPoly& weight, const PlanarRectangle& region)
    -> Result<DulacCertificate> {
    return weighted_divergence(field, weight).and_then([&](const auto& d) -> Result<DulacCertificate> {
        if (!(region.x_low < region.x_high) || !(region.y_low < region.y_high)) {
            return make_error<DulacCertificate>(MathError::domain_error);
        }
        DulacCertificate out{DynamicsVerdict::undecided, 0, {}};
        if (d.is_zero()) {
            return std::move(out);
        }
        std::vector<PlanarRectangle> pending{region};
        int sign = 0;
        for (int budget = 600; !pending.empty(); --budget) {
            const PlanarRectangle box = pending.back();
            pending.pop_back();
            const Bernstein b = bernstein(d, box);
            if ((b.corner_positive && sign < 0) || (b.corner_negative && sign > 0) ||
                (b.corner_positive && b.corner_negative) || budget <= 0) {
                out.boxes.clear();
                return std::move(out);
            }
            const int here = b.low_sign >= 0 ? 1 : (b.high_sign <= 0 ? -1 : 0);
            if (here != 0) {
                if (sign != 0 && here != sign) {
                    out.boxes.clear();
                    return std::move(out);
                }
                sign = here;
                out.boxes.push_back(box);
                continue;
            }
            const Q mx = half_of(box.x_low, box.x_high);
            const Q my = half_of(box.y_low, box.y_high);
            pending.push_back({box.x_low, mx, box.y_low, my});
            pending.push_back({mx, box.x_high, box.y_low, my});
            pending.push_back({box.x_low, mx, my, box.y_high});
            pending.push_back({mx, box.x_high, my, box.y_high});
        }
        out.no_periodic_orbit = DynamicsVerdict::proved;
        out.sign = sign;
        return std::move(out);
    });
}

auto dulac_global(const PlanarField& field, const MvPoly& weight) -> Result<DynamicsVerdict> {
    return weighted_divergence(field, weight).and_then([&](const auto& d) -> Result<DynamicsVerdict> {
        int sign = 0;
        for (std::size_t j = 0; j < d.c.size(); ++j) {
            const auto coefficients = d.c[j].coefficients();
            for (std::size_t i = 0; i < coefficients.size(); ++i) {
                const int here = coefficients[i].sign();
                if (here == 0) {
                    continue;
                }
                if (i % 2 != 0 || j % 2 != 0 || (sign != 0 && here != sign)) {
                    return DynamicsVerdict::undecided;
                }
                sign = here;
            }
        }
        return sign != 0 ? DynamicsVerdict::proved : DynamicsVerdict::undecided;
    });
}

auto poincare_bendixson(const PlanarField& field, std::span<const PlanarPoint> outer,
                        std::span<const PlanarPoint> inner) -> Result<TrappingResult> {
    using Out = TrappingResult;
    return to_system(field).and_then([&](const auto& s) -> Result<Out> {
        if (!is_simple(outer) || (!inner.empty() && !is_simple(inner))) {
            return make_error<Out>(MathError::domain_error);
        }
        if (!inner.empty()) {
            for (std::size_t i = 0; i < inner.size(); ++i) {
                for (std::size_t j = 0; j < outer.size(); ++j) {
                    if (segments_meet(inner[i], next_vertex(inner, i), outer[j], next_vertex(outer, j))) {
                        return make_error<Out>(MathError::domain_error);
                    }
                }
            }
            if (!contains(outer, inner[0])) {
                return make_error<Out>(MathError::domain_error);
            }
        }
        const auto undecided = [](std::string why) {
            return Out{DynamicsVerdict::undecided, false, std::move(why)};
        };
        // +1 when the flow enters the region across every edge, -1 when it leaves across every edge.
        int sense = 0;
        const auto boundary = [&](Polygon polygon, bool hole) -> std::optional<std::string> {
            const int turn = orientation(polygon) * (hole ? -1 : 1);
            for (std::size_t e = 0; e < polygon.size(); ++e) {
                const PlanarPoint& a = polygon[e];
                const PlanarPoint& b = next_vertex(polygon, e);
                const auto [x, y] = edge_path(a, b);
                // The flux out of the polygon, if it runs counter-clockwise.
                const Poly flux = s.p.along(x, y).scale(b.y.subtract(a.y))
                                      .subtract(s.q.along(x, y).scale(b.x.subtract(a.x)));
                if (vanishes_on_unit(flux)) {
                    return std::format("the field is tangent to edge {} of the {} polygon somewhere", e,
                                       hole ? "inner" : "outer");
                }
                const int inward = -turn * sign_at(flux, Q{});
                if (sense != 0 && inward != sense) {
                    return std::format("the flux changes direction at edge {} of the {} polygon", e,
                                       hole ? "inner" : "outer");
                }
                sense = inward;
            }
            return std::nullopt;
        };
        if (auto why = boundary(outer, false)) {
            return undecided(*why);
        }
        if (!inner.empty()) {
            if (auto why = boundary(inner, true)) {
                return undecided(*why);
            }
        }
        auto zeros = find_zeros(s);
        if (!zeros) {
            if (zeros.error() == MathError::not_converged || zeros.error() == MathError::not_implemented) {
                return undecided("the equilibria could not all be isolated");
            }
            return make_error<Out>(zeros.error());
        }
        std::vector<Zero> inside;
        for (Zero& z : *zeros) {
            const auto in_outer = locate(z, outer);
            if (!in_outer) {
                return undecided("an equilibrium could not be placed");
            }
            if (!*in_outer) {
                continue;
            }
            if (!inner.empty()) {
                const auto in_inner = locate(z, inner);
                if (!in_inner) {
                    return undecided("an equilibrium could not be placed");
                }
                if (*in_inner) {
                    continue;
                }
            }
            inside.push_back(z);
        }
        const bool backward = sense < 0;
        if (inside.empty()) {
            return Out{DynamicsVerdict::proved, backward,
                       "the region is invariant in one direction of time and holds no equilibrium"};
        }
        if (inner.empty() && inside.size() == 1) {
            const Classified c = classify(s, inside.front());
            const bool repels = backward ? (c.type == EquilibriumType::stable_node || c.type == EquilibriumType::stable_focus)
                                         : (c.type == EquilibriumType::unstable_node || c.type == EquilibriumType::unstable_focus);
            if (c.proved && repels) {
                return Out{DynamicsVerdict::proved, backward,
                           "the region is invariant and its only equilibrium repels"};
            }
        }
        return undecided("the region holds an equilibrium that is not a repeller");
    });
}

auto regular_polygon(const PlanarPoint& centre, const BigRational& radius, std::size_t sides)
    -> Result<std::vector<PlanarPoint>> {
    using Out = std::vector<PlanarPoint>;
    if (sides < 3 || sides > 512 || radius.sign() <= 0) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto near = [](double v) { return rat(std::llround(v * 1048576.0), 1048576); };
    Out out;
    for (std::size_t k = 0; k < sides; ++k) {
        const double angle = 2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(sides);
        out.push_back({centre.x.add(radius.multiply(near(std::cos(angle)))),
                       centre.y.add(radius.multiply(near(std::sin(angle))))});
    }
    return out;
}

auto lienard_theorem(const BigRationalPoly& f_big, const BigRationalPoly& g) -> Result<LienardResult> {
    const auto no = [](std::string why) {
        return LienardResult{DynamicsVerdict::undecided, std::move(why)};
    };
    if (f_big.degree() > 64 || g.degree() > 64) {
        return make_error<LienardResult>(MathError::not_implemented);
    }
    const auto odd = [](const Poly& p) {
        for (std::size_t i = 0; i < p.coefficients().size(); i += 2) {
            if (!p.coefficient(i).is_zero()) {
                return false;
            }
        }
        return !p.is_zero();
    };
    if (!odd(f_big) || !odd(g)) {
        return no("F and g must be odd and not zero");
    }
    // Positive roots of a polynomial.
    const auto positive = [](const Poly& p) -> Result<std::vector<RootInterval>> {
        Poly rest = p;
        const Poly x = Poly::from_coeffs({Q{}, rat(1)});
        while (!rest.is_zero() && rest.coefficient(0).is_zero()) {
            rest = rest.divide(x)->quotient;
        }
        return real_roots(rest).and_then([&](const auto& all) -> Result<std::vector<RootInterval>> {
            std::vector<RootInterval> out;
            for (RootInterval r : all) {
                for (int bits = 8; r.lo < r.hi && r.lo.sign() < 0 && r.hi.sign() > 0 && bits <= 4096; bits *= 2) {
                    r = narrow(rest, r, tiny(bits));
                }
                if (r.hi.sign() > 0) {
                    out.push_back(r);
                }
            }
            return std::move(out);
        });
    };
    return zip_results(positive(g), positive(f_big)).and_then(unpacked([&](const auto& g_roots, const auto& f_roots) -> Result<LienardResult> {
        if (!g_roots.empty() || g.leading_coefficient().sign() <= 0) {
            return no("x g(x) is not positive for every x != 0");
        }
        if (f_roots.size() != 1) {
            return no("F does not have exactly one positive zero");
        }
        // The lowest coefficient of F gives its sign just right of 0.
        const auto lowest = std::ranges::find_if(f_big.coefficients(), [](const Q& c) { return !c.is_zero(); });
        if (lowest->sign() >= 0 || f_big.leading_coefficient().sign() <= 0) {
            return no("F must be negative before its zero and tend to infinity");
        }
        // F nondecreasing beyond a: its derivative has no zero of odd order there.
        const Poly slope = f_big.derivative();
        return positive(slope).and_then([&](const auto& turns) -> Result<LienardResult> {
            return try_find_first(turns, [&](RootInterval t) -> Result<std::optional<LienardResult>> {
                return sign_at_root(f_big, slope, t).and_then([&](const auto& at_turn) -> Result<std::optional<LienardResult>> {
                    t = narrow(slope, t, tiny(64));
                    // F > 0 at a turning point puts it beyond a; there F must not fall.
                    if (at_turn >= 0) {
                        const Q before = t.lo == t.hi ? t.lo.subtract(tiny(64)) : t.lo;
                        const Q after = t.hi.add(tiny(64));
                        if (roots_between(slope, before, after) != 1 || sign_at(slope, before) < 0 ||
                            sign_at(slope, after) < 0) {
                            return no("F is not nondecreasing beyond its zero");
                        }
                    }
                    return {};
                });
            }).and_then([&](auto decided) -> Result<LienardResult> {
                if (decided) {
                    return *std::move(decided);
                }
                return LienardResult{DynamicsVerdict::proved, "Lienard: exactly one limit cycle, and it is stable"};
            });
        });
    }));
}

auto equilibria_at_infinity(const PlanarField& field) -> Result<InfinityAnalysis> {
    using Out = InfinityAnalysis;
    return to_system(field).and_then([&](const auto& s) -> Result<Out> {
        const std::size_t n = std::max(s.p.total_degree(), s.q.total_degree());
        if (s.p.is_zero() && s.q.is_zero()) {
            return make_error<Out>(MathError::domain_error);
        }
        // P_n(1, u) and Q_n(1, u).
        std::vector<Q> pc(n + 1);
        std::vector<Q> qc(n + 1);
        for (std::size_t j = 0; j <= n; ++j) {
            pc.at(j) = s.p.at(n - j, j);
            qc.at(j) = s.q.at(n - j, j);
        }
        const Poly pn = Poly::from_coeffs(pc);
        const Poly qn = Poly::from_coeffs(qc);
        const Poly f = qn.subtract(Poly::from_coeffs({Q{}, rat(1)}).multiply(pn));
        Out out{f.is_zero(), {}};
        if (out.all_points) {
            return std::move(out);
        }
        const bool flips = n % 2 == 0;  // the antipode runs backward when the degree is even
        const auto add = [&](int chart, RootInterval u, int first, int second) {
            const Classified here = node_or_saddle(first, second);
            const Classified there = node_or_saddle(flips ? -first : first, flips ? -second : second);
            out.points.push_back({chart, u, middle(u), here.type, there.type, here.proved});
        };
        return real_roots(f).and_then([&](const auto& roots) -> Result<Out> {
            return try_for_each(roots, [&](RootInterval u) -> Result<void> {
                return zip_results(sign_at_root(f.derivative(), f, u), sign_at_root(pn, f, u)).and_then(unpacked([&](const auto& first, const auto& second) -> Result<void> {
                    add(1, narrow(f, u, tiny(60)), first, -second);
                    return {};
                }));
            }).and_then([&]() -> Result<Out> {
                // The direction (0, 1): v = x / y, where v' = P_n(v, 1) - v Q_n(v, 1).
                if (s.p.at(0, n).is_zero()) {
                    const int first = s.p.at(1, n == 0 ? 0 : n - 1).subtract(s.q.at(0, n)).sign();
                    add(2, {Q{}, Q{}}, n == 0 ? 0 : first, -s.q.at(0, n).sign());
                }
                return std::move(out);
            });
        });
    });
}

auto hamiltonian_of(const PlanarField& field) -> Result<std::optional<MvPoly>> {
    using Out = std::optional<MvPoly>;
    return to_system(field).and_then([&](const auto& s) -> Result<Out> {
        if (!(field.p.partial_derivative("x") + field.q.partial_derivative("y")).is_zero()) {
            return Out{};
        }
        // H = integral of p in y, plus the integral in x of -q(x, 0).
        Poly2 h;
        for (std::size_t j = 0; j < s.p.c.size(); ++j) {
            for (std::size_t i = 0; i < s.p.c[j].coefficients().size(); ++i) {
                h.add(i, j + 1, s.p.c[j].coefficient(i).multiply(rat(1, static_cast<std::int64_t>(j + 1))));
            }
        }
        const Poly base = s.q.row(0);
        for (std::size_t i = 0; i < base.coefficients().size(); ++i) {
            h.add(i + 1, 0, base.coefficient(i).multiply(rat(-1, static_cast<std::int64_t>(i + 1))));
        }
        h.trim();
        return Out{to_mv(h)};
    });
}

auto potential_of(const PlanarField& field) -> Result<std::optional<MvPoly>> {
    // (p, q) = grad V exactly when (q, -p) is Hamiltonian, with H_y = q and -H_x = -p, so H = V.
    return hamiltonian_of({field.q, -field.p});
}

auto first_integrals(const PlanarField& field, std::size_t max_degree)
    -> Result<std::vector<MvPoly>> {
    using Out = std::vector<MvPoly>;
    return to_system(field).and_then([&](const auto& s) -> Result<Out> {
        if (max_degree < 1 || max_degree > 8) {
            return make_error<Out>(MathError::domain_error);
        }
        std::vector<std::pair<std::size_t, std::size_t>> monomials;
        for (std::size_t degree = 1; degree <= max_degree; ++degree) {
            for (std::size_t i = 0; i <= degree; ++i) {
                monomials.emplace_back(i, degree - i);
            }
        }
        std::map<std::pair<std::size_t, std::size_t>, std::vector<Q>> equations;
        const auto contribute = [&](std::size_t unknown, const Poly2& f, std::size_t i, std::size_t j,
                                    std::size_t times) {
            for (std::size_t l = 0; l < f.c.size(); ++l) {
                for (std::size_t k = 0; k < f.c[l].coefficients().size(); ++k) {
                    auto& row = equations.try_emplace({i + k, j + l}, monomials.size() + 1).first->second;
                    row.at(unknown) = row.at(unknown).add(
                        f.c[l].coefficient(k).multiply(rat(static_cast<std::int64_t>(times))));
                }
            }
        };
        for (std::size_t u = 0; u < monomials.size(); ++u) {
            const auto [i, j] = monomials.at(u);
            if (i > 0) {
                contribute(u, s.p, i - 1, j, i);
            }
            if (j > 0) {
                contribute(u, s.q, i, j - 1, j);
            }
        }
        std::vector<std::vector<Q>> rows;
        for (auto& [key, row] : equations) {
            rows.push_back(std::move(row));
        }
        const auto pivots = row_reduce(rows, monomials.size());
        Out out;
        for (std::size_t free = 0; free < monomials.size(); ++free) {
            if (std::ranges::contains(pivots, free)) {
                continue;
            }
            Poly2 h;
            h.add(monomials.at(free).first, monomials.at(free).second, rat(1));
            for (std::size_t r = 0; r < pivots.size(); ++r) {
                const auto [i, j] = monomials.at(pivots.at(r));
                h.add(i, j, rows.at(r).at(free).negate());
            }
            h.trim();
            out.push_back(to_mv(h));
        }
        return std::move(out);
    });
}

auto planar_rhs(const PlanarField& field) -> Result<OdeRhs> {
    return to_system(field).and_then([&](const auto& s) -> Result<OdeRhs> { return rhs_of(s); });
}

auto planar_orbit(const PlanarField& field, PlanarSample start, double t, std::size_t samples)
    -> Result<std::vector<PlanarSample>> {
    using Out = std::vector<PlanarSample>;
    return to_system(field).and_then([&](const auto& s) -> Result<Out> {
        if (!finite(start) || !std::isfinite(t) || t == 0.0 || samples < 1 || samples > 100'000) {
            return make_error<Out>(MathError::domain_error);
        }
        const std::array<double, 2> y0{start.x, start.y};
        return solve_ivp(rhs_of(s), 0.0, y0, t, kOrbit).and_then([&](const auto& solution) -> Result<Out> {
            Out out;
            return try_for_each(std::views::iota(0UZ, samples + 1), [&](std::size_t k) -> Result<void> {
                return solution.at(k == samples ? t : t * static_cast<double>(k) / static_cast<double>(samples)).transform([&](const auto& z) { out.push_back({z.at(0), z.at(1)}); });
            }).and_then([&]() -> Result<Out> { return std::move(out); });
        });
    });
}

auto nullclines(const PlanarField& field, const PlanarRectangle& region, std::size_t lines)
    -> Result<Nullclines> {
    return to_system(field).and_then([&](const auto& s) -> Result<Nullclines> {
        if (!(region.x_low < region.x_high) || !(region.y_low < region.y_high) || lines < 2 || lines > 1000) {
            return make_error<Nullclines>(MathError::domain_error);
        }
        Nullclines out;
        const Q step = region.x_high.subtract(region.x_low).multiply(rat(1, static_cast<std::int64_t>(lines - 1)));
        return try_for_each(std::views::iota(0UZ, lines), [&](std::size_t k) -> Result<void> {
            const Q x = region.x_low.add(step.multiply(rat(static_cast<std::int64_t>(k))));
            return try_for_each(std::array{true, false}, [&](const bool first) -> Result<void> {
                const Poly on_line = (first ? s.p : s.q).at_x(x);
                return real_roots(on_line).transform([&](const auto& roots) {
                    for (const RootInterval& r : roots) {
                        const RootInterval fine = narrow(on_line, r, tiny(40));
                        const Q y = fine.hi;
                        if (y >= region.y_low && y <= region.y_high) {
                            (first ? out.p_zero : out.q_zero).push_back({x.to_double(), middle(fine)});
                        }
                    }
                });
            });
        }).and_then([&]() -> Result<Nullclines> { return std::move(out); });
    });
}

auto separatrices(const PlanarField& field, std::size_t which, double duration, double radius)
    -> Result<std::vector<Separatrix>> {
    using Out = std::vector<Separatrix>;
    return to_system(field).and_then([&](const auto& s) -> Result<Out> {
        if (!(duration > 0.0) || !std::isfinite(duration) || !(radius > 0.0) || !std::isfinite(radius)) {
            return make_error<Out>(MathError::domain_error);
        }
        return planar_equilibria(field).and_then([&](const auto& all) -> Result<Out> {
            if (which >= all.size() || all.at(which).type != EquilibriumType::saddle) {
                return make_error<Out>(MathError::domain_error);
            }
            const PlanarEquilibrium& e = all.at(which);
            const double a = dense(s.p.dx())(e.x_value, e.y_value);
            const double b = dense(s.p.dy())(e.x_value, e.y_value);
            const double c = dense(s.q.dx())(e.x_value, e.y_value);
            const double d = dense(s.q.dy())(e.x_value, e.y_value);
            const double half = 0.5 * (a + d);
            const double root = std::sqrt(std::max(0.0, half * half - (a * d - b * c)));
            const OdeRhs f = rhs_of(s);
            Out out;
            return try_for_each(std::array{true, false}, [&](const bool unstable) -> Result<void> {
                const double lambda = unstable ? half + root : half - root;
                double vx = b;
                double vy = lambda - a;
                if (std::hypot(vx, vy) < std::hypot(lambda - d, c)) {
                    vx = lambda - d;
                    vy = c;
                }
                const double length = std::hypot(vx, vy);
                if (!(length > 0.0) || !std::isfinite(length)) {
                    return make_error<void>(MathError::not_converged);
                }
                const double offset = 1e-7 * (1.0 + std::hypot(e.x_value, e.y_value)) / length;
                return try_for_each(std::array{1.0, -1.0}, [&](const double side) -> Result<void> {
                    const std::array<double, 2> y0{e.x_value + side * offset * vx, e.y_value + side * offset * vy};
                    OdeOptions options = kOrbit;
                    options.events = {{.g = [radius, e](double, std::span<const double> y) -> Result<double> {
                                           return std::hypot(y[0] - e.x_value, y[1] - e.y_value) - radius;
                                       },
                                       .direction = 0,
                                       .terminal = true}};
                    return solve_ivp(f, 0.0, y0, unstable ? duration : -duration, options).and_then([&](const auto& solution) -> Result<void> {
                        Separatrix branch{unstable, {}};
                        constexpr int kSamples = 400;
                        return try_for_each(std::views::iota(0, std::max<int>(0, kSamples + 1)), [&](int k) -> Result<void> {
                            return solution.at(k == kSamples ? solution.final_time()
                                                                      : solution.final_time() * k / kSamples).transform([&](const auto& z) { branch.points.push_back({z.at(0), z.at(1)}); });
                        }).transform([&] { out.push_back(std::move(branch)); });
                    });
                });
            }).and_then([&]() -> Result<Out> { return std::move(out); });
        });
    });
}

auto poincare_return(const PlanarField& field, PlanarSample from, PlanarSample to, double s,
                     double max_time) -> Result<PoincareReturn> {
    return to_system(field).and_then([&](const auto& system) -> Result<PoincareReturn> {
        const double dx = to.x - from.x;
        const double dy = to.y - from.y;
        const double squared = dx * dx + dy * dy;
        if (!finite(from) || !finite(to) || !std::isfinite(s) || !(squared > 0.0) || !std::isfinite(squared) ||
            !(max_time > 0.0) || !std::isfinite(max_time)) {
            return make_error<PoincareReturn>(MathError::domain_error);
        }
        const OdeRhs f = rhs_of(system);
        const std::array<double, 2> y0{from.x + s * dx, from.y + s * dy};
        std::array<double, 2> slope{};
        return f(0.0, y0, slope).and_then([&]() -> Result<PoincareReturn> {
            const double speed = dx * slope[1] - dy * slope[0];
            if (!(std::abs(speed) > 1e-12 * std::sqrt(squared) * std::hypot(slope[0], slope[1]))) {
                return make_error<PoincareReturn>(MathError::domain_error);  // not transversal
            }
            OdeOptions options = kOrbit;
            options.events = {{.g = [=](double, std::span<const double> y) -> Result<double> {
                                   return dx * (y[1] - from.y) - dy * (y[0] - from.x);
                               },
                               .direction = speed > 0.0 ? 1 : -1,
                               .terminal = true}};
            return solve_ivp(f, 0.0, y0, max_time, options).and_then([&](const auto& solution) -> Result<PoincareReturn> {
                if (solution.stop_reason() != OdeStop::terminal_event) {
                    return make_error<PoincareReturn>(MathError::not_converged);
                }
                const auto z = solution.final_state();
                const double landed = ((z.at(0) - from.x) * dx + (z.at(1) - from.y) * dy) / squared;
                if (!std::isfinite(landed)) {
                    return make_error<PoincareReturn>(MathError::not_converged);
                }
                return PoincareReturn{landed, solution.final_time()};
            });
        });
    });
}

auto find_limit_cycle(const PlanarField& field, PlanarSample start, double transient)
    -> Result<PeriodicOrbit> {
    return to_system(field).and_then([&](const auto& s) -> Result<PeriodicOrbit> {
        if (!finite(start) || !std::isfinite(transient) || std::abs(transient) > 1e4) {
            return make_error<PeriodicOrbit>(MathError::domain_error);
        }
        const OdeRhs f = rhs_of(s);
        std::vector<double> y{start.x, start.y};
        return (transient != 0.0 ? solve_ivp(f, 0.0, y, transient, kOrbit).transform([&](const auto& settled) { y = settled.final_state(); }) : Result<void>{}).and_then([&]() -> Result<PeriodicOrbit> {
            std::array<double, 2> slope{};
            return f(0.0, y, slope).and_then([&]() -> Result<PeriodicOrbit> {
                // The section through the point, across the flow.
                const PlanarSample from{y.at(0), y.at(1)};
                const PlanarSample to{y.at(0) - slope[1], y.at(1) + slope[0]};
                return poincare_return(field, from, to, 0.0).and_then([&](const auto& back) -> Result<PeriodicOrbit> { return find_periodic_orbit(f, y, back.time); });
            });
        });
    });
}

auto smooth_equilibrium(const OdeRhs& f, PlanarSample guess) -> Result<SmoothEquilibrium> {
    using Out = SmoothEquilibrium;
    if (!f || !finite(guess)) {
        return make_error<Out>(MathError::domain_error);
    }
    std::array<double, 2> z{guess.x, guess.y};
    const auto eval = [&](std::array<double, 2> at, std::array<double, 2>& out) -> Result<void> {
        auto r = f(0.0, at, out);
        if (r && !(std::isfinite(out[0]) && std::isfinite(out[1]))) {
            return make_error<void>(MathError::undefined_value);
        }
        return r;
    };
    return try_find_first(std::views::iota(0, 60), [&](int iteration) -> Result<std::optional<SmoothEquilibrium>> {
        std::array<double, 2> value{};
        return eval(z, value).and_then([&]() -> Result<std::optional<SmoothEquilibrium>> {
            std::array<std::array<double, 2>, 2> j{};
            return try_for_each(std::views::iota(0UZ, 2UZ), [&](std::size_t k) -> Result<void> {
                const double h = 6e-6 * (1.0 + std::abs(z.at(k)));
                auto high = z;
                auto low = z;
                high.at(k) += h;
                low.at(k) -= h;
                std::array<double, 2> a{};
                std::array<double, 2> b{};
                return eval(high, a).and_then([&]() -> Result<void> {
                    return eval(low, b).transform([&] {
                        for (std::size_t i = 0; i < 2; ++i) {
                            j.at(i).at(k) = (a.at(i) - b.at(i)) / (high.at(k) - low.at(k));
                        }
                    });
                });
            }).and_then([&]() -> Result<std::optional<SmoothEquilibrium>> {
                const double det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
                const double trace = j[0][0] + j[1][1];
                const double size = std::abs(j[0][0]) + std::abs(j[0][1]) + std::abs(j[1][0]) + std::abs(j[1][1]);
                if (!std::isfinite(det) || !std::isfinite(size) || det == 0.0) {
                    return make_error<std::optional<SmoothEquilibrium>>(MathError::not_converged);
                }
                const double sx = (j[1][1] * value[0] - j[0][1] * value[1]) / det;
                const double sy = (j[0][0] * value[1] - j[1][0] * value[0]) / det;
                z = {z[0] - sx, z[1] - sy};
                if (!std::isfinite(z[0]) || !std::isfinite(z[1])) {
                    return make_error<std::optional<SmoothEquilibrium>>(MathError::not_converged);
                }
                if (std::hypot(sx, sy) <= 1e-10 * (1.0 + std::hypot(z[0], z[1]))) {
                    const double slack = 1e-6 * size;
                    const double disc = trace * trace - 4.0 * det;
                    EquilibriumType type = EquilibriumType::degenerate;
                    if (det < -slack * size) {
                        type = EquilibriumType::saddle;
                    } else if (det > slack * size) {
                        if (std::abs(trace) <= slack) {
                            type = EquilibriumType::centre_or_focus;
                        } else if (disc >= 0.0) {
                            type = trace < 0 ? EquilibriumType::stable_node : EquilibriumType::unstable_node;
                        } else {
                            type = trace < 0 ? EquilibriumType::stable_focus : EquilibriumType::unstable_focus;
                        }
                    }
                    return Out{{z[0], z[1]}, type, trace, det};
                }
                return {};
            });
        });
    }).and_then([&](auto settled) -> Result<SmoothEquilibrium> {
        if (settled) {
            return *std::move(settled);
        }
        return make_error<Out>(MathError::not_converged);
    });
}

}  // namespace nimblecas
