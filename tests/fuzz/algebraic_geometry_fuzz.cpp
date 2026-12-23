// Fuzz tests for nimblecas.algebraic_geometry (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are theorems (Bezout, Lagrange, Hasse, the group axioms, Mazur's torsion
// families), the length of the local ring computed with nimblecas.groebner, brute force over
// F_p, and curves whose points are planted.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.groebner;
import nimblecas.algebraic_geometry;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Numbers = std::vector<std::int64_t>;

const MvPoly x = MvPoly::variable("x");
const MvPoly y = MvPoly::variable("y");
const MvPoly one = MvPoly::one();

auto holds(bool condition, std::string_view what) -> Verdict {
    return condition ? fuzz::pass() : Verdict{std::string{what}};
}
auto refused(MathError e) -> Verdict {
    return e == MathError::not_converged ? fuzz::skip()
                                         : Verdict{std::format("refused: {}", to_string_view(e))};
}
auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto k(std::int64_t v) -> MvPoly { return MvPoly::constant(integer(v)); }
auto item(const Numbers& v, std::size_t i) -> std::int64_t {
    return i < v.size() ? *std::next(v.begin(), static_cast<std::ptrdiff_t>(i)) : 0;
}

// The polynomial of degree at most `degree` with the coefficients of v in the order
// 1, x, y, x^2, x y, y^2, ...
auto curve(const Numbers& v, std::size_t degree) -> MvPoly {
    MvPoly out;
    std::size_t next = 0;
    for (std::size_t d = 0; d <= degree; ++d) {
        for (std::size_t j = 0; j <= d; ++j) {
            out = out + k(item(v, next++)) * MvPoly::variable("x", d - j) *
                            MvPoly::variable("y", j);
        }
    }
    return out;
}

auto value(const MvPoly& f, const BigRational& a, const BigRational& b) -> BigRational {
    return f.evaluate({{"x", a}, {"y", b}}).value_or(integer(-99999));
}

// f moved to vanish at (a, b).
auto through(const MvPoly& f, std::int64_t a, std::int64_t b) -> MvPoly {
    return f - MvPoly::constant(value(f, integer(a), integer(b)));
}

auto check_homogenize(const Numbers& v, std::int64_t a, std::int64_t b, std::int64_t l)
    -> Verdict {
    const auto f = curve(v, 3);
    const auto h = homogenize(f, "z");
    if (!h) {
        return "refused";
    }
    const auto at = [&](std::int64_t p, std::int64_t q, std::int64_t r) {
        return h->evaluate({{"x", integer(p)}, {"y", integer(q)}, {"z", integer(r)}})
            .value_or(integer(-99999));
    };
    const auto power = *integer(l).pow(static_cast<std::int64_t>(f.total_degree()));
    return holds(at(a, b, 1) == value(f, integer(a), integer(b)) &&
                     at(l * a, l * b, l) == power.multiply(at(a, b, 1)),
                 "not the homogenization");
}
auto check_dehomogenize(const Numbers& v) -> Verdict {
    const auto f = curve(v, 3);
    const auto h = homogenize(f, "z");
    return holds(h && dehomogenize(*h, "z") == f, "does not come back");
}

// A product of two curves through (a, b) is singular there, and every grid point where f and
// its partials vanish is listed.
auto check_singular(const Numbers& u, const Numbers& v, std::int64_t a, std::int64_t b,
                    std::int64_t degree) -> Verdict {
    const auto f = through(curve(u, 1), a, b) * through(curve(v, degree), a, b);
    const auto s = singular_points(f, "x", "y", Limits{300'000});
    if (f.is_zero()) {
        return holds(!s, "accepted zero");
    }
    if (!s) {
        return refused(s.error());
    }
    if (!s->finite) {
        const auto d = ideal_dimension(s->ideal, {"x", "y"});
        return holds(d && *d == 1, "not a repeated component");
    }
    const PlanePoint planted{integer(a), integer(b)};
    if (!std::ranges::contains(s->rational, planted)) {
        return "the planted point is missing";
    }
    for (std::int64_t i = -4; i <= 4; ++i) {
        for (std::int64_t j = -4; j <= 4; ++j) {
            const bool singular = std::ranges::all_of(s->ideal, [&](const MvPoly& g) {
                return value(g, integer(i), integer(j)).is_zero();
            });
            if (singular != std::ranges::contains(s->rational, PlanePoint{integer(i), integer(j)})) {
                return "a grid point is wrong";
            }
        }
    }
    return holds(s->distinct >= s->rational.size(), "fewer distinct than listed");
}

// Permuting the coordinates permutes the singular points.
auto check_projective_singular(const Numbers& u, const Numbers& v) -> Verdict {
    const auto f = curve(u, 1) * curve(v, 2);
    const auto h = homogenize(f, "z");
    if (!h) {
        return "refused";
    }
    const auto a = projective_singular_points(*h, "x", "y", "z", Limits{300'000});
    const auto b = projective_singular_points(*h, "z", "x", "y", Limits{300'000});
    if (h->is_zero()) {
        return holds(!a && !b, "accepted zero");
    }
    if (!a || !b) {
        return refused(!a ? a.error() : b.error());
    }
    if (a->finite != b->finite || a->distinct != b->distinct ||
        a->rational.size() != b->rational.size()) {
        return "the count depends on the names of the coordinates";
    }
    for (const auto& p : a->rational) {
        for (const auto& g : a->ideal) {
            const auto at = g.evaluate({{"x", p.x}, {"y", p.y}, {"z", p.z}});
            if (!at || !at->is_zero()) {
                return "a listed point is not singular";
            }
        }
    }
    return fuzz::pass();
}

// Multiplicities add and tangent cones multiply.
auto check_local_data(const Numbers& u, const Numbers& v, std::int64_t a, std::int64_t b)
    -> Verdict {
    const auto f = through(curve(u, 2), a, b);
    const auto g = curve(v, 2);
    const PlanePoint p{integer(a), integer(b)};
    const auto first = local_data(f, "x", "y", p);
    const auto second = local_data(g, "x", "y", p);
    const auto both = local_data(f * g, "x", "y", p);
    if (f.is_zero() || g.is_zero()) {
        return holds(!both, "accepted zero");
    }
    if (!first || !second || !both) {
        return "refused";
    }
    return holds(first->multiplicity >= 1 &&
                     (second->multiplicity == 0) == !value(g, p.x, p.y).is_zero() &&
                     both->multiplicity == first->multiplicity + second->multiplicity &&
                     both->tangent_cone == first->tangent_cone * second->tangent_cone,
                 "not additive");
}

auto check_tangent(const Numbers& u, std::int64_t a, std::int64_t b) -> Verdict {
    const auto f = through(curve(u, 3), a, b);
    const PlanePoint p{integer(a), integer(b)};
    const auto line = tangent_line(f, "x", "y", p);
    const bool smooth = !value(f.partial_derivative("x"), p.x, p.y).is_zero() ||
                        !value(f.partial_derivative("y"), p.x, p.y).is_zero();
    if (f.is_zero() || !smooth) {
        return holds(!line, "a tangent line at a singular point");
    }
    if (!line) {
        return "refused";
    }
    const auto m = intersection_multiplicity(f, *line, "x", "y", p);
    const bool contained = !m && m == std::unexpected(MathError::undefined_value);
    return holds(line->total_degree() == 1 && value(*line, p.x, p.y).is_zero() &&
                     (contained || (m && *m >= 2)),
                 "not tangent");
}

// The length of Q[x, y] / (f, g + m^n) at the origin m: it is the multiplicity if that is below
// n, and at least n otherwise, so n = claimed + 1 decides the claim.
auto length_at_origin(const MvPoly& f, const MvPoly& g, std::size_t n) -> Result<std::size_t> {
    std::vector<MvPoly> ideal{f, g};
    for (std::size_t i = 0; i <= n; ++i) {
        ideal.push_back(MvPoly::variable("x", i) * MvPoly::variable("y", n - i));
    }
    const auto basis = quotient_basis(ideal, {"x", "y"}, Limits{300'000});
    if (!basis) {
        return make_error<std::size_t>(basis.error());
    }
    return basis->size();
}

auto check_intersection(const Numbers& u, const Numbers& v, std::int64_t a, std::int64_t b)
    -> Verdict {
    const auto f = through(curve(u, 3), 0, 0);
    const auto g = through(curve(v, 2), 0, 0);
    // Move both curves so that the point of interest is (a, b).
    const auto moved = [&](const MvPoly& h) {
        MvPoly out;
        for (const auto& t : h.terms()) {
            out = out + MvPoly::constant(t.coeff) * (x - k(a)).pow(t.mon.degree_in("x")) *
                            (y - k(b)).pow(t.mon.degree_in("y"));
        }
        return out;
    };
    const PlanePoint p{integer(a), integer(b)};
    const auto at = [&](const MvPoly& s, const MvPoly& t) {
        return intersection_multiplicity(moved(s), moved(t), "x", "y", p);
    };
    const auto m = at(f, g);
    const auto common = mvgcd(f, g);
    const bool infinite = (f.is_zero() && g.is_zero()) ||
                          (common && value(*common, integer(0), integer(0)).is_zero());
    if (infinite) {
        return holds(!m && m == std::unexpected(MathError::undefined_value), "finite on a common part");
    }
    if (!m) {
        return refused(m.error());
    }
    const auto length = length_at_origin(f, g, *m + 1);
    if (!length) {
        return refused(length.error());
    }
    return holds(*m == *length, std::format("{} instead of {}", *m, *length));
}

// I(f, g) = I(g, f) = I(f, g + h f), and I(f, g h) = I(f, g) + I(f, h).
auto check_intersection_laws(const Numbers& u, const Numbers& v, const Numbers& w) -> Verdict {
    const auto f = through(curve(u, 3), 0, 0);
    const auto g = through(curve(v, 2), 0, 0);
    const auto h = curve(w, 1);
    const PlanePoint p{integer(0), integer(0)};
    const auto at = [&](const MvPoly& s, const MvPoly& t) {
        return intersection_multiplicity(s, t, "x", "y", p);
    };
    const auto m = at(f, g);
    const auto swapped = at(g, f);
    const auto added = at(f, g + h * f);
    const auto other = at(f, h);
    const auto product = at(f, g * h);
    if (!m || !swapped || !added || !other || !product) {
        return fuzz::skip();
    }
    const auto first = local_data(f, "x", "y", p);
    const auto second = local_data(g, "x", "y", p);
    return holds(*m == *swapped && *m == *added && *product == *m + *other && first && second &&
                     *m >= first->multiplicity * second->multiplicity,
                 "a property of the multiplicity fails");
}

// Lines a x + b y = c, so that every intersection is rational, at infinity or not: the
// multiplicities add up to m n.
auto lines(const Numbers& v) -> MvPoly {
    MvPoly out = one;
    for (std::size_t i = 0; i + 2 < v.size(); i += 3) {
        const auto a = item(v, i);
        const auto b = item(v, i + 1);
        out = out * (k(a == 0 && b == 0 ? 1 : a) * x + k(b) * y - k(item(v, i + 2)));
    }
    return out;
}
auto check_rational_intersections(const Numbers& u, const Numbers& v) -> Verdict {
    const auto f = lines(u);
    const auto g = lines(v);
    const auto r = rational_intersections(f, g, "x", "y", Limits{300'000});
    const auto common = mvgcd(f, g);
    if (!common || !common->is_constant()) {
        return holds(!r, "accepted a common component");
    }
    if (!r) {
        return refused(r.error());
    }
    std::size_t total = 0;
    for (const auto& p : r->rational) {
        total += p.multiplicity;
    }
    return holds(r->bezout == f.total_degree() * g.total_degree() && total == r->bezout,
                 std::format("{} of {} intersections", total, r->bezout));
}
// On any two curves the rational intersections are at most the Bezout number, and each is on both.
auto check_bezout(const Numbers& u, const Numbers& v) -> Verdict {
    const auto f = curve(u, 2);
    const auto g = curve(v, 2);
    const auto n = bezout_number(f, g, "x", "y");
    const auto common = mvgcd(f, g);
    if (f.is_zero() || g.is_zero() || !common || !common->is_constant()) {
        return holds(!n, "accepted zero or a common component");
    }
    const auto r = rational_intersections(f, g, "x", "y", Limits{300'000});
    if (!n || !r) {
        return refused(!n ? n.error() : r.error());
    }
    std::size_t total = 0;
    for (const auto& p : r->rational) {
        total += p.multiplicity;
        for (const auto& h : {f, g}) {
            const auto closure = homogenize(h, "z");
            const auto at =
                closure->evaluate({{"x", p.point.x}, {"y", p.point.y}, {"z", p.point.z}});
            if (!at || !at->is_zero() || p.multiplicity == 0) {
                return "a listed point is not an intersection";
            }
        }
    }
    return holds(*n == f.total_degree() * g.total_degree() && total <= *n, "too many");
}

// The genus of x^d + c y^d + 1 and of its images under affine changes of coordinates, and a
// refusal for a reducible curve, which is singular somewhere.
auto check_genus(std::int64_t d, std::int64_t c, std::int64_t a, std::int64_t b,
                 const Numbers& u) -> Verdict {
    const auto degree = static_cast<std::size_t>(d);
    const auto f = (x + k(a) * y).pow(degree) + k(c) * (y + k(b)).pow(degree) + one;
    const auto g = genus_of_smooth_curve(f, "x", "y", Limits{300'000});
    if (!g) {
        return refused(g.error());
    }
    if (*g != static_cast<std::size_t>((d - 1) * (d - 2) / 2)) {
        return "wrong genus";
    }
    const auto reducible = (x + k(a) * y - k(b)) * curve(u, 2);
    if (reducible.total_degree() < 2) {
        return fuzz::pass();
    }
    const auto refusal = genus_of_smooth_curve(reducible, "x", "y", Limits{300'000});
    return holds(!refusal && refusal.error() != MathError::domain_error,
                 "a genus for a reducible curve");
}

auto check_conic(const Numbers& u, std::int64_t a, std::int64_t b) -> Verdict {
    const auto f = through(curve(u, 2), a, b);
    const auto r = parametrize_conic(f, "x", "y", {integer(a), integer(b)}, "t");
    // A conic is degenerate exactly when its projective closure has a singular point.
    const auto h = homogenize(f, "z");
    if (f.total_degree() != 2) {
        return holds(!r, "not a conic");
    }
    const auto singular = projective_singular_points(*h, "x", "y", "z");
    if (!singular) {
        return refused(singular.error());
    }
    const bool degenerate = !singular->finite || singular->distinct > 0;
    if (degenerate || !r) {
        return holds(degenerate && !r, "degeneracy misjudged");
    }
    int reached = 0;
    for (std::int64_t at = -4; at <= 4; ++at) {
        const std::unordered_map<std::string, BigRational> env{{"t", integer(at)}};
        const auto den = r->denominator.evaluate(env);
        if (!den || den->is_zero()) {
            continue;
        }
        const auto px = *r->x_numerator.evaluate(env)->divide(*den);
        const auto py = *r->y_numerator.evaluate(env)->divide(*den);
        // On the curve, and on the line of slope t through the given point.
        if (!value(f, px, py).is_zero() ||
            py.subtract(integer(b)) != integer(at).multiply(px.subtract(integer(a)))) {
            return "a parameter gives a point off the curve or the line";
        }
        ++reached;
    }
    return holds(reached >= 7, "the denominator vanishes too often");
}

// --- Elliptic curves -------------------------------------------------------------------------

struct Planted {
    EllipticCurve curve;
    EllipticPoint p;
    EllipticPoint q;
};

// a1, a2, a3 drawn, a4 and a6 solved so that two drawn points are on the curve.
auto plant(const Numbers& v) -> std::optional<Planted> {
    const auto a1 = integer(item(v, 0));
    const auto a2 = integer(item(v, 1));
    const auto a3 = integer(item(v, 2));
    const auto x1 = integer(item(v, 3));
    const auto y1 = integer(item(v, 4));
    const auto x2 = integer(item(v, 3) + 1 + std::abs(item(v, 5)));
    const auto y2 = integer(item(v, 6));
    const auto rest = [&](const BigRational& px, const BigRational& py) {
        return py.multiply(py.add(a1.multiply(px)).add(a3))
            .subtract(px.add(a2).multiply(px).multiply(px));
    };
    const auto a4 = rest(x2, y2).subtract(rest(x1, y1)).divide(x2.subtract(x1));
    if (!a4) {
        return std::nullopt;
    }
    const auto a6 = rest(x1, y1).subtract(a4->multiply(x1));
    const auto e = EllipticCurve::make(a1, a2, a3, *a4, a6);
    if (!e) {
        return std::nullopt;
    }
    return Planted{*e, EllipticPoint::at(x1, y1), EllipticPoint::at(x2, y2)};
}

auto check_group_law(const Numbers& v) -> Verdict {
    const auto s = plant(v);
    if (!s) {
        return fuzz::skip();
    }
    const auto& [e, p, q] = *s;
    const EllipticPoint o;
    const auto pq = e.add(p, q);
    const auto qp = e.add(q, p);
    const auto pp = e.add(p, p);
    const auto minus = e.negate(p);
    if (!pq || !qp || !pp || !minus) {
        return "refused";
    }
    const auto left = e.add(*pq, *pp);
    const auto inner = e.add(q, *pp);
    const auto right = inner ? e.add(p, *inner) : inner;
    const auto cancel = e.add(*pq, *e.negate(q));
    return holds(e.contains(p) && e.contains(q) && e.contains(*pq) && e.contains(*pp) &&
                     *pq == *qp && left && right && *left == *right && e.add(p, o) == p &&
                     e.add(o, p) == p && e.add(p, *minus) == o && cancel && *cancel == p &&
                     *e.negate(*minus) == p && e.negate(o) == o,
                 "a group axiom fails");
}

auto check_multiply(const Numbers& v, std::int64_t m, std::int64_t n) -> Verdict {
    const auto s = plant(v);
    if (!s) {
        return fuzz::skip();
    }
    const auto& [e, p, q] = *s;
    const auto a = e.multiply(p, m);
    const auto b = e.multiply(p, n);
    const auto both = e.multiply(p, m + n);
    EllipticPoint walked;
    for (std::int64_t i = 0; i < std::abs(n); ++i) {
        walked = *e.add(walked, n < 0 ? *e.negate(p) : p);
    }
    if (!a || !b || !both) {
        return "refused";
    }
    return holds(e.add(*a, *b) == *both && *b == walked && e.multiply(p, 0) == EllipticPoint{},
                 "not a multiple");
}

// Kubert's normal forms: (0, 0) has order n on y^2 + (1 - c) x y - b y = x^3 - b x^2, and on
// two simpler shapes for n = 2 and 3.
auto check_torsion(std::int64_t n, std::int64_t num, std::int64_t den) -> Verdict {
    const auto t = *integer(num).divide(integer(den));
    const auto u = integer(1);
    BigRational b;
    BigRational c;
    Result<EllipticCurve> e = make_error<EllipticCurve>(MathError::domain_error);
    const auto less = t.subtract(u);
    switch (n) {
        case 2: e = EllipticCurve::make({}, t, {}, u, {}); break;
        case 3: e = EllipticCurve::make(t, {}, u, {}, {}); break;
        case 4: b = t; break;
        case 5: b = t; c = t; break;
        case 6: c = t; b = t.add(t.multiply(t)); break;
        case 7: c = t.multiply(less); b = c.multiply(t); break;
        case 8:
            if (t.is_zero()) {
                return fuzz::skip();
            }
            b = integer(2).multiply(t).subtract(u).multiply(less);
            c = *b.divide(t);
            break;
        default:
            c = t.multiply(t).multiply(less);
            b = c.multiply(t.multiply(less).add(u));
            break;
    }
    if (n >= 4) {
        e = EllipticCurve::make(u.subtract(c), b.negate(), b.negate(), {}, {});
    }
    if (!e) {
        return fuzz::skip();
    }
    const auto origin = EllipticPoint::at({}, {});
    const auto order = e->torsion_order(origin);
    if (!order) {
        return refused(order.error());
    }
    const auto full = e->multiply(origin, n * 1000);
    return holds(order->has_value() && **order == n && full && *full == EllipticPoint{},
                 std::format("order {} instead of {}", order->value_or(0), n));
}

// The short form is an isomorphism: same discriminant and j, a homomorphism, and invertible.
auto check_short_form(const Numbers& v) -> Verdict {
    const auto s = plant(v);
    if (!s) {
        return fuzz::skip();
    }
    const auto& [e, p, q] = *s;
    const auto other = e.to_short_form();
    const auto a = e.to_short_point(p);
    const auto b = e.to_short_point(q);
    const auto pq = e.add(p, q);
    if (!other || !a || !b || !pq) {
        return "refused";
    }
    const auto coefficients = other->coefficients();
    const auto back = e.from_short_point(*a);
    return holds(std::ranges::all_of(coefficients | std::views::take(3), &BigRational::is_zero) &&
                     other->discriminant() == e.discriminant() &&
                     other->j_invariant() == e.j_invariant() && other->contains(*a) &&
                     other->add(*a, *b) == e.to_short_point(*pq) && back && *back == p,
                 "not an isomorphism");
}
// j = c4^3 / disc, and scaling x by u^2 and y by u^3 multiplies the discriminant by u^12.
auto check_invariants(std::int64_t a, std::int64_t b, std::int64_t u) -> Verdict {
    const auto e = EllipticCurve::short_weierstrass(integer(a), integer(b));
    const std::int64_t d = -16 * (4 * a * a * a + 27 * b * b);
    if (d == 0) {
        return holds(!e, "accepted a singular curve");
    }
    const std::int64_t s = u == 0 ? 2 : u;
    const auto f = EllipticCurve::short_weierstrass(integer(a * s * s * s * s),
                                                    integer(b * s * s * s * s * s * s));
    if (!e || !f) {
        return "refused";
    }
    const auto j = integer(-1728 * 64 * a * a * a).divide(integer(d));
    return holds(e->discriminant() == integer(d) && e->j_invariant() == *j &&
                     f->discriminant() == integer(d).multiply(*integer(s).pow(12)) &&
                     f->j_invariant() == e->j_invariant(),
                 "wrong invariants");
}

// Over F_p: the points are those brute force finds, their number obeys Hasse, the group laws
// hold and the order of the group kills every point (Lagrange).
auto check_finite(std::int64_t p, const Numbers& a, std::int64_t i, std::int64_t j,
                  std::int64_t l) -> Verdict {
    const auto a1 = item(a, 0);
    const auto a2 = item(a, 1);
    const auto a3 = item(a, 2);
    const auto a4 = item(a, 3);
    const auto a6 = item(a, 4);
    const auto e = FiniteEllipticCurve::make(p, a1, a2, a3, a4, a6);
    const auto b2 = a1 * a1 + 4 * a2;
    const auto b4 = 2 * a4 + a1 * a3;
    const auto b6 = a3 * a3 + 4 * a6;
    const auto b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4;
    const auto d = -b2 * b2 * b8 - 8 * b4 * b4 * b4 - 27 * b6 * b6 + 9 * b2 * b4 * b6;
    if (d % p == 0) {
        return holds(!e, "accepted a singular curve");
    }
    if (!e) {
        return "refused";
    }
    std::vector<FpPoint> brute{FpPoint{}};
    for (std::int64_t px = 0; px < p; ++px) {
        for (std::int64_t py = 0; py < p; ++py) {
            const auto difference = py * py + a1 * px * py + a3 * py -
                                    (px * px * px + a2 * px * px + a4 * px + a6);
            if (difference % p == 0) {
                brute.push_back(FpPoint::at(static_cast<std::uint64_t>(px),
                                            static_cast<std::uint64_t>(py)));
            }
        }
    }
    const auto points = e->points();
    const auto count = static_cast<std::int64_t>(e->count());
    if (!points || *points != brute || count != static_cast<std::int64_t>(brute.size())) {
        return "the points differ from brute force";
    }
    if ((count - p - 1) * (count - p - 1) > 4 * p) {
        return "outside Hasse's bound";
    }
    const auto pick = [&](std::int64_t at) {
        return *std::next(brute.begin(), static_cast<std::ptrdiff_t>(at % count));
    };
    const auto r = pick(i);
    const auto s = pick(j);
    const auto t = pick(l);
    const auto rs = e->add(r, s);
    const auto st = e->add(s, t);
    const auto minus = e->negate(r);
    if (!rs || !st || !minus || !e->contains(*rs) || !e->contains(*minus)) {
        return "not closed";
    }
    FpPoint walked;
    for (std::int64_t n = 0; n < l % 20; ++n) {
        walked = *e->add(walked, r);
    }
    return holds(e->prime() == static_cast<std::uint64_t>(p) && e->add(*rs, t) == e->add(r, *st) &&
                     e->add(s, r) == *rs && e->add(r, *minus) == FpPoint{} &&
                     e->add(r, FpPoint{}) == r && e->multiply(r, count) == FpPoint{} &&
                     e->multiply(r, l % 20) == walked && e->multiply(r, -(l % 20)) ==
                                                             e->negate(walked),
                 "a group law fails");
}
auto check_finite_make(std::int64_t p) -> Verdict {
    const auto e = FiniteEllipticCurve::make(p, 0, 0, 0, 1, 1);
    bool prime = p >= 2;
    for (std::int64_t d = 2; prime && d * d <= p; ++d) {
        prime = p % d != 0;
    }
    if (!e) {
        return holds(!prime || p > 1'000'000 || p == 2 || p == 31, "refused a good curve");
    }
    const auto count = static_cast<std::int64_t>(e->count());
    return holds(prime && (count - p - 1) * (count - p - 1) <= 4 * p, "wrong");
}

}  // namespace

auto main() -> int {
    const auto digit = fuzz::integers(-3, 3);
    const auto few = fuzz::integers(-2, 2);
    const auto line = fuzz::vectors_of(digit, 3, 3);
    const auto conic = fuzz::vectors_of(few, 6, 6);
    const auto cubic = fuzz::vectors_of(few, 10, 10);
    const auto several = fuzz::vectors_of(few, 3, 9);
    const auto elliptic = fuzz::vectors_of(digit, 7, 7);
    const auto primes = fuzz::one_of(std::vector<std::int64_t>{2, 3, 5, 7, 11, 13, 31, 101});
    const auto index = fuzz::integers(0, 1000);
    return fuzz::Suite("fuzz: nimblecas.algebraic_geometry", 150)
        .function("homogenize", check_homogenize, cubic, digit, digit, digit)
        .function("dehomogenize", check_dehomogenize, cubic)
        .function("singular_points", check_singular, line, conic, few, few, fuzz::integers(1, 2))
        .function("projective_singular_points", check_projective_singular, line, conic)
        .function("local_data", check_local_data, conic, conic, few, few)
        .function("tangent_line", check_tangent, cubic, few, few)
        .function("intersection_multiplicity", check_intersection, cubic, conic, few, few)
        .law("intersection_multiplicity_laws", check_intersection_laws, cubic, conic, line)
        .function("rational_intersections", check_rational_intersections, several, several)
        .function("bezout_number", check_bezout, conic, conic)
        .function("genus_of_smooth_curve", check_genus, fuzz::integers(1, 4),
                  fuzz::integers(1, 3), few, few, conic)
        .function("parametrize_conic", check_conic, conic, few, few)
        .function("group_law", check_group_law, elliptic)
        .function("multiply", check_multiply, elliptic, fuzz::integers(-3, 3),
                  fuzz::integers(-3, 3))
        .function("torsion_order", check_torsion, fuzz::integers(2, 9), fuzz::integers(-6, 6),
                  fuzz::integers(1, 4))
        .function("to_short_form", check_short_form, elliptic)
        .function("discriminant", check_invariants, digit, digit, digit)
        .function("finite_curve", check_finite, primes, fuzz::vectors_of(digit, 5, 5), index,
                  index, index)
        .function("finite_curve_make", check_finite_make, fuzz::integers(-3, 400))
        .run();
}
