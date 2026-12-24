// Implementation of nimblecas.algebraic_geometry.
// @author Olumuyiwa Oluwasanmi

module nimblecas.algebraic_geometry;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.groebner;
import nimblecas.numbertheory;

namespace nimblecas {
namespace {

using Env = std::unordered_map<std::string, BigRational>;

auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto ratio(std::int64_t n, std::int64_t d) -> BigRational {
    return *integer(n).divide(integer(d));
}

// The names are distinct and non-empty, and f uses no other.
auto uses_only(const MvPoly& f, const std::vector<std::string>& names) -> bool {
    return std::ranges::all_of(f.variables(), [&](const std::string& v) {
        return std::ranges::contains(names, v);
    });
}
auto distinct_names(std::vector<std::string> names) -> bool {
    std::ranges::sort(names);
    return std::ranges::adjacent_find(names) == names.end() &&
           std::ranges::none_of(names, [](const std::string& s) { return s.empty(); });
}
auto valid(std::initializer_list<MvPoly> fs, const std::vector<std::string>& names) -> bool {
    return distinct_names(names) &&
           std::ranges::all_of(fs, [&](const MvPoly& f) { return uses_only(f, names); });
}

// f with `variable` replaced by `value`.
auto substitute(const MvPoly& f, const std::string& variable, const MvPoly& value) -> MvPoly {
    MvPoly out;
    for (const auto& t : f.terms()) {
        const auto rest = MvPoly::from_terms({MvTerm{t.mon.without_var(variable), t.coeff}});
        out = out + rest * value.pow(t.mon.degree_in(variable));
    }
    return out;
}

// f(x + a, y + b).
auto shift(const MvPoly& f, const std::string& x, const std::string& y, const BigRational& a,
           const BigRational& b) -> MvPoly {
    const auto first = substitute(f, x, MvPoly::variable(x) + MvPoly::constant(a));
    return substitute(first, y, MvPoly::variable(y) + MvPoly::constant(b));
}

auto value_at(const MvPoly& f, const std::string& x, const std::string& y, const PlanePoint& at)
    -> Result<BigRational> {
    return f.evaluate(Env{{x, at.x}, {y, at.y}});
}

// A variable name that none of `used` has.
auto fresh(const std::vector<std::string>& used) -> std::string {
    std::string name = "_w";
    while (std::ranges::contains(used, name)) {
        name += '_';
    }
    return name;
}

struct Solved {
    bool finite{true};
    std::size_t distinct{0};
    std::vector<std::vector<BigRational>> points;
};

auto solve(const std::vector<MvPoly>& system, const std::vector<std::string>& ring,
           const Limits& limits) -> Result<Solved> {
    return ideal_dimension(system, ring, limits).and_then([&](const auto& dimension) -> Result<Solved> {
        if (dimension > 0) {
            return Solved{false, 0, {}};
        }
        return solve_system(system, ring, limits).and_then([&](auto found) -> Result<Solved> { return Solved{true, found.distinct, std::move(found.rational_points)}; });
    });
}

struct ProjectiveSolved {
    bool finite{true};
    std::size_t distinct{0};
    std::vector<ProjectivePoint> points;
};

// The projective common zeros of homogeneous polynomials, chart by chart: z = 1, then the line
// z = 0 with y = 1, then the point (1 : 0 : 0).
auto projective_solve(const std::vector<MvPoly>& system, const std::string& x,
                      const std::string& y, const std::string& z, const Limits& limits)
    -> Result<ProjectiveSolved> {
    const auto one = MvPoly::one();
    std::vector<MvPoly> affine;
    std::vector<MvPoly> line;
    for (const auto& f : system) {
        affine.push_back(substitute(f, z, one));
        line.push_back(substitute(f, y, one));
    }
    line.push_back(MvPoly::variable(z));
    return zip_results(solve(affine, {x, y}, limits), solve(line, {x, z}, limits)).and_then(unpacked([&](const auto& first, const auto& second) -> Result<ProjectiveSolved> {
        ProjectiveSolved out;
        out.finite = first.finite && second.finite;
        if (!out.finite) {
            return std::move(out);
        }
        out.distinct = first.distinct + second.distinct;
        for (const auto& p : first.points) {
            out.points.push_back({p.front(), p.back(), integer(1)});
        }
        for (const auto& p : second.points) {
            out.points.push_back({p.front(), integer(1), integer(0)});
        }
        const Env corner{{x, integer(1)}, {y, integer(0)}, {z, integer(0)}};
        const bool at_corner = std::ranges::all_of(system, [&](const MvPoly& f) {
            const auto v = f.evaluate(corner);
            return v && v->is_zero();
        });
        if (at_corner) {
            ++out.distinct;
            out.points.push_back({integer(1), integer(0), integer(0)});
        }
        return std::move(out);
    }));
}

auto homogeneous(const MvPoly& f) -> bool {
    const auto degree = f.total_degree();
    return std::ranges::all_of(f.terms(), [&](const MvTerm& t) {
        return t.mon.total_degree() == degree;
    });
}

// --- Fulton's algorithm ----------------------------------------------------------------------

// f on the line y = 0.
auto on_axis(const MvPoly& f, const std::string& y) -> MvPoly {
    std::vector<MvTerm> terms;
    std::ranges::copy_if(f.terms(), std::back_inserter(terms),
                         [&](const MvTerm& t) { return t.mon.degree_in(y) == 0; });
    return MvPoly::from_terms(std::move(terms));
}

auto through_origin(const MvPoly& f) -> bool {
    return std::ranges::none_of(f.terms(), [](const MvTerm& t) { return t.mon.is_one(); });
}

// f and g have no common component.
auto multiplicity_at_origin(MvPoly f, MvPoly g, const std::string& x, const std::string& y,
                            std::size_t work) -> Result<std::size_t> {
    const auto y_poly = MvPoly::variable(y);
    std::size_t total = 0;
    return try_repeat([&] { return through_origin(f) && through_origin(g); }, [&]() -> Result<void> {
        const auto cost = f.terms().size() + g.terms().size() + 1;
        if (cost >= work) {
            return make_error<void>(MathError::not_converged);
        }
        work -= cost;
        auto r = on_axis(f, y);
        auto s = on_axis(g, y);
        if (s.is_zero()) {
            std::swap(f, g);
            std::swap(r, s);
        }
        if (s.is_zero()) {
            return make_error<void>(MathError::undefined_value);
        }
        if (r.is_zero()) {
            // f = y h: I(f, g) = I(y, g) + I(h, g), and I(y, g) is the order of g(x, 0).
            std::size_t order = s.degree_in(x);
            for (const auto& t : s.terms()) {
                order = std::min(order, t.mon.degree_in(x));
            }
            total += order;
            return exact_divide(f, y_poly).transform(assign_to(f));
        }
        if (r.degree_in(x) > s.degree_in(x)) {
            std::swap(f, g);
            std::swap(r, s);
        }
        return s.leading_coeff().divide(r.leading_coeff()).and_then([&](const auto& c) -> Result<void> {
            const auto factor = MvPoly::variable(x, s.degree_in(x) - r.degree_in(x)).scalar_mul(c);
            g = (g - factor * f).monic();
            if (g.is_zero()) {
                return make_error<void>(MathError::undefined_value);
            }
            return {};
        });
    }).and_then([&]() -> Result<std::size_t> { return std::move(total); });
}

// --- Elliptic curves -------------------------------------------------------------------------

struct Invariants {
    BigRational b2;
    BigRational c4;
    BigRational c6;
    BigRational discriminant;
};

auto invariants(const BigRational& a1, const BigRational& a2, const BigRational& a3,
                const BigRational& a4, const BigRational& a6) -> Invariants {
    const auto times = [](std::int64_t k, const BigRational& v) { return integer(k).multiply(v); };
    const auto b2 = a1.multiply(a1).add(times(4, a2));
    const auto b4 = times(2, a4).add(a1.multiply(a3));
    const auto b6 = a3.multiply(a3).add(times(4, a6));
    const auto b8 = a1.multiply(a1)
                        .multiply(a6)
                        .add(times(4, a2.multiply(a6)))
                        .subtract(a1.multiply(a3).multiply(a4))
                        .add(a2.multiply(a3).multiply(a3))
                        .subtract(a4.multiply(a4));
    const auto c4 = b2.multiply(b2).subtract(times(24, b4));
    const auto c6 = times(36, b2.multiply(b4))
                        .subtract(b2.multiply(b2).multiply(b2))
                        .subtract(times(216, b6));
    const auto discriminant = times(9, b2.multiply(b4).multiply(b6))
                                  .subtract(b2.multiply(b2).multiply(b8))
                                  .subtract(times(8, b4.multiply(b4).multiply(b4)))
                                  .subtract(times(27, b6.multiply(b6)));
    return {b2, c4, c6, discriminant};
}

// --- F_p -------------------------------------------------------------------------------------

auto reduce_mod(std::int64_t v, std::int64_t p) -> std::uint64_t {
    const auto r = v % p;
    return static_cast<std::uint64_t>(r < 0 ? r + p : r);
}

// base^e mod p, p <= max_prime so that products fit.
auto power_mod(std::uint64_t base, std::uint64_t e, std::uint64_t p) -> std::uint64_t {
    std::uint64_t out = 1;
    for (; e > 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            out = out * base % p;
        }
        base = base * base % p;
    }
    return out;
}

}  // namespace

auto homogenize(const MvPoly& f, const std::string& z) -> Result<MvPoly> {
    if (z.empty() || std::ranges::contains(f.variables(), z)) {
        return make_error<MvPoly>(MathError::domain_error);
    }
    const auto degree = f.total_degree();
    MvPoly out;
    for (const auto& t : f.terms()) {
        out = out + MvPoly::from_terms({t}) * MvPoly::variable(z, degree - t.mon.total_degree());
    }
    return out;
}

auto dehomogenize(const MvPoly& f, const std::string& z) -> MvPoly {
    return substitute(f, z, MvPoly::one());
}

auto singular_points(const MvPoly& f, const std::string& x, const std::string& y, Limits limits)
    -> Result<SingularPoints<PlanePoint>> {
    using Out = SingularPoints<PlanePoint>;
    if (!valid({f}, {x, y}) || f.is_zero()) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    out.ideal = {f, f.partial_derivative(x), f.partial_derivative(y)};
    return solve(out.ideal, {x, y}, limits).and_then([&](const auto& found) -> Result<Out> {
        out.finite = found.finite;
        out.distinct = found.distinct;
        for (const auto& p : found.points) {
            out.rational.push_back({p.front(), p.back()});
        }
        return std::move(out);
    });
}

auto projective_singular_points(const MvPoly& f, const std::string& x, const std::string& y,
                                const std::string& z, Limits limits)
    -> Result<SingularPoints<ProjectivePoint>> {
    using Out = SingularPoints<ProjectivePoint>;
    if (!valid({f}, {x, y, z}) || f.is_zero() || !homogeneous(f)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    out.ideal = {f, f.partial_derivative(x), f.partial_derivative(y), f.partial_derivative(z)};
    return projective_solve(out.ideal, x, y, z, limits).and_then([&](auto found) -> Result<Out> {
        out.finite = found.finite;
        out.distinct = found.distinct;
        out.rational = std::move(found.points);
        return std::move(out);
    });
}

auto local_data(const MvPoly& f, const std::string& x, const std::string& y, const PlanePoint& at)
    -> Result<LocalCurveData> {
    if (!valid({f}, {x, y}) || f.is_zero()) {
        return make_error<LocalCurveData>(MathError::domain_error);
    }
    const auto moved = shift(f, x, y, at.x, at.y);
    std::size_t lowest = moved.total_degree();
    for (const auto& t : moved.terms()) {
        lowest = std::min(lowest, t.mon.total_degree());
    }
    std::vector<MvTerm> part;
    std::ranges::copy_if(moved.terms(), std::back_inserter(part),
                         [&](const MvTerm& t) { return t.mon.total_degree() == lowest; });
    return LocalCurveData{
        lowest, shift(MvPoly::from_terms(std::move(part)), x, y, at.x.negate(), at.y.negate())};
}

auto tangent_line(const MvPoly& f, const std::string& x, const std::string& y,
                  const PlanePoint& at) -> Result<MvPoly> {
    return local_data(f, x, y, at).and_then([&](const auto& local) -> Result<MvPoly> {
        if (local.multiplicity != 1) {
            return make_error<MvPoly>(MathError::domain_error);
        }
        return local.tangent_cone;
    });
}

auto intersection_multiplicity(const MvPoly& f, const MvPoly& g, const std::string& x,
                               const std::string& y, const PlanePoint& at, Limits limits)
    -> Result<std::size_t> {
    if (!valid({f, g}, {x, y})) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    const auto first = value_at(f, x, y, at);
    const auto second = value_at(g, x, y, at);
    if (!first || !second) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    if (!first->is_zero() || !second->is_zero()) {
        return std::size_t{0};
    }
    return mvgcd(f, g).and_then([&](const auto& common) -> Result<std::size_t> {
        if (common.is_zero()) {
            return make_error<std::size_t>(MathError::undefined_value);
        }
        const auto through = value_at(common, x, y, at);
        if (!through || through->is_zero()) {
            return make_error<std::size_t>(MathError::undefined_value);
        }
        // A common factor that misses the point is a unit there.
        const auto a = exact_divide(f, common);
        const auto b = exact_divide(g, common);
        if (!a || !b) {
            return make_error<std::size_t>(MathError::domain_error);
        }
        return multiplicity_at_origin(shift(*a, x, y, at.x, at.y), shift(*b, x, y, at.x, at.y), x, y,
                                      limits.max_work);
    });
}

auto bezout_number(const MvPoly& f, const MvPoly& g, const std::string& x, const std::string& y)
    -> Result<std::size_t> {
    if (!valid({f, g}, {x, y}) || f.is_zero() || g.is_zero()) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    return mvgcd(f, g).and_then([&](const auto& common) -> Result<std::size_t> {
        if (!common.is_constant()) {
            return make_error<std::size_t>(MathError::domain_error);
        }
        return f.total_degree() * g.total_degree();
    });
}

auto rational_intersections(const MvPoly& f, const MvPoly& g, const std::string& x,
                            const std::string& y, Limits limits) -> Result<Intersections> {
    return bezout_number(f, g, x, y).and_then([&](const auto& bezout) -> Result<Intersections> {
        const auto z = fresh({x, y});
        const auto a = homogenize(f, z);
        const auto b = homogenize(g, z);
        if (!a || !b) {
            return make_error<Intersections>(MathError::domain_error);
        }
        return projective_solve({*a, *b}, x, y, z, limits).and_then([&](const auto& found) -> Result<Intersections> {
            if (!found.finite) {
                return make_error<Intersections>(MathError::domain_error);
            }
            Intersections out{bezout, {}};
            return try_for_each(found.points, [&](const auto& p) -> Result<void> {
                // The multiplicity in the chart of the last nonzero coordinate.
                const bool finite = !p.z.is_zero();
                const bool line = !finite && !p.y.is_zero();
                const auto& drop = finite ? z : line ? y : x;
                const auto& first = finite ? x : line ? x : y;
                const auto& second = finite ? y : z;
                const PlanePoint at{finite ? p.x : line ? p.x : p.y, finite ? p.y : p.z};
                return intersection_multiplicity(substitute(*a, drop, MvPoly::one()),
                                              substitute(*b, drop, MvPoly::one()), first, second, at,
                                              limits).transform([&](const auto& m) { out.rational.push_back({p, m}); });
            }).and_then([&]() -> Result<Intersections> { return std::move(out); });
        });
    });
}

auto genus_of_smooth_curve(const MvPoly& f, const std::string& x, const std::string& y,
                           Limits limits) -> Result<std::size_t> {
    if (!valid({f}, {x, y}) || f.is_constant()) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    const auto z = fresh({x, y});
    return homogenize(f, z).and_then([&](const auto& closure) { return projective_singular_points(closure, x, y, z, limits); }).and_then([&](const auto& singular) -> Result<std::size_t> {
        if (!singular.finite || singular.distinct > 0) {
            return make_error<std::size_t>(MathError::not_implemented);
        }
        const auto d = f.total_degree();
        return d < 3 ? std::size_t{0} : (d - 1) * (d - 2) / 2;
    });
}

auto parametrize_conic(const MvPoly& f, const std::string& x, const std::string& y,
                       const PlanePoint& through, const std::string& t)
    -> Result<ConicParametrization> {
    using Out = ConicParametrization;
    if (!valid({f}, {x, y}) || t.empty() || f.total_degree() != 2) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto on = value_at(f, x, y, through);
    if (!on || !on->is_zero()) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto coefficient = [&](std::size_t i, std::size_t j) {
        for (const auto& term : f.terms()) {
            if (term.mon.degree_in(x) == i && term.mon.degree_in(y) == j) {
                return term.coeff;
            }
        }
        return BigRational{};
    };
    const auto xx = coefficient(2, 0);
    const auto xy = coefficient(1, 1);
    const auto yy = coefficient(0, 2);
    const auto x1 = coefficient(1, 0);
    const auto y1 = coefficient(0, 1);
    const auto c = coefficient(0, 0);
    // Four times the determinant of the symmetric matrix of the conic.
    const auto determinant = integer(4)
                                 .multiply(xx.multiply(yy).multiply(c))
                                 .add(xy.multiply(x1).multiply(y1))
                                 .subtract(xx.multiply(y1).multiply(y1))
                                 .subtract(yy.multiply(x1).multiply(x1))
                                 .subtract(c.multiply(xy).multiply(xy));
    if (determinant.is_zero()) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto fx = value_at(f.partial_derivative(x), x, y, through);
    const auto fy = value_at(f.partial_derivative(y), x, y, through);
    if (!fx || !fy) {
        return make_error<Out>(MathError::domain_error);
    }
    // f(a + s, b + t s) = s (L + s Q), so the second intersection is at s = -L / Q.
    const auto slope = MvPoly::variable(t);
    const auto linear = MvPoly::constant(*fx) + slope.scalar_mul(*fy);
    const auto square = MvPoly::constant(xx) + slope.scalar_mul(xy) + slope.pow(2).scalar_mul(yy);
    return Out{square.scalar_mul(through.x) - linear,
               square.scalar_mul(through.y) - slope * linear, square};
}

auto EllipticCurve::make(BigRational a1, BigRational a2, BigRational a3, BigRational a4,
                         BigRational a6) -> Result<EllipticCurve> {
    if (invariants(a1, a2, a3, a4, a6).discriminant.is_zero()) {
        return make_error<EllipticCurve>(MathError::domain_error);
    }
    return EllipticCurve{std::move(a1), std::move(a2), std::move(a3), std::move(a4),
                         std::move(a6)};
}

auto EllipticCurve::short_weierstrass(BigRational a, BigRational b) -> Result<EllipticCurve> {
    return make({}, {}, {}, std::move(a), std::move(b));
}

auto EllipticCurve::coefficients() const -> std::vector<BigRational> {
    return {a1_, a2_, a3_, a4_, a6_};
}

auto EllipticCurve::discriminant() const -> BigRational {
    return invariants(a1_, a2_, a3_, a4_, a6_).discriminant;
}

auto EllipticCurve::j_invariant() const -> Result<BigRational> {
    const auto i = invariants(a1_, a2_, a3_, a4_, a6_);
    return i.c4.multiply(i.c4).multiply(i.c4).divide(i.discriminant);
}

auto EllipticCurve::contains(const EllipticPoint& p) const -> bool {
    if (p.infinity) {
        return true;
    }
    const auto left = p.y.multiply(p.y.add(a1_.multiply(p.x)).add(a3_));
    const auto right = p.x.add(a2_).multiply(p.x).add(a4_).multiply(p.x).add(a6_);
    return left == right;
}

auto EllipticCurve::negate(const EllipticPoint& p) const -> Result<EllipticPoint> {
    if (!contains(p)) {
        return make_error<EllipticPoint>(MathError::domain_error);
    }
    if (p.infinity) {
        return EllipticPoint{};
    }
    return EllipticPoint::at(p.x, p.y.negate().subtract(a1_.multiply(p.x)).subtract(a3_));
}

// The chord and tangent law (Silverman, III.2.3); p and q are on the curve.
auto EllipticCurve::sum(const EllipticPoint& p, const EllipticPoint& q) const
    -> Result<EllipticPoint> {
    if (p.infinity) {
        return q;
    }
    if (q.infinity) {
        return p;
    }
    BigRational numerator;
    BigRational denominator;
    if (p.x != q.x) {
        numerator = q.y.subtract(p.y);
        denominator = q.x.subtract(p.x);
    } else {
        denominator = p.y.add(q.y).add(a1_.multiply(q.x)).add(a3_);
        if (denominator.is_zero()) {
            return EllipticPoint{};
        }
        numerator = integer(3)
                        .multiply(p.x)
                        .add(integer(2).multiply(a2_))
                        .multiply(p.x)
                        .add(a4_)
                        .subtract(a1_.multiply(p.y));
    }
    return numerator.divide(denominator).and_then([&](const auto& slope) -> Result<EllipticPoint> {
        const auto x = slope.add(a1_).multiply(slope).subtract(a2_).subtract(p.x).subtract(q.x);
        // The third intersection lies on the line y = p.y + slope (x - p.x); negate it.
        const auto on_line = p.y.add(slope.multiply(x.subtract(p.x)));
        return EllipticPoint::at(x, on_line.negate().subtract(a1_.multiply(x)).subtract(a3_));
    });
}

auto EllipticCurve::add(const EllipticPoint& p, const EllipticPoint& q) const
    -> Result<EllipticPoint> {
    if (!contains(p) || !contains(q)) {
        return make_error<EllipticPoint>(MathError::domain_error);
    }
    return sum(p, q);
}

auto EllipticCurve::torsion_order(const EllipticPoint& p) const -> Result<std::optional<int>> {
    using Out = std::optional<int>;
    if (!contains(p)) {
        return make_error<Out>(MathError::domain_error);
    }
    // u clears the denominators of the coefficients. On the integral model x' = u^2 x every
    // torsion point has 4 x' integral (Silverman, VIII.7.1), so the first multiple without that
    // ends the search, before the heights grow.
    BigInt u = BigInt::from_u64(1);
    return try_for_each(coefficients(), [&](const auto& a) -> Result<void> {
        return u.divide(BigInt::gcd(u, a.denominator())).transform([&](const auto& part) { u = part * a.denominator(); });
    }).and_then([&]() -> Result<Out> {
        const auto scale = BigRational::from_bigint(BigInt::from_u64(4) * u * u);
        EllipticPoint multiple = p;
        return try_find_first(std::views::iota(1, 12 + 1), [&](int order) -> Result<std::optional<Out>> {
            if (multiple.infinity) {
                return Out{order};
            }
            if (!multiple.x.multiply(scale).is_integer()) {
                return Out{};
            }
            return sum(multiple, p).and_then([&](auto next) -> Result<std::optional<Out>> {
                multiple = std::move(next);
                return {};
            });
        }).and_then([&](auto decided) -> Result<Out> {
            if (decided) {
                return *std::move(decided);
            }
            return Out{};
        });
    });
}

auto EllipticCurve::multiply(const EllipticPoint& p, std::int64_t n) const
    -> Result<EllipticPoint> {
    return torsion_order(p).and_then([&](const auto& order) -> Result<EllipticPoint> {
        std::int64_t k = n;
        if (order) {
            const std::int64_t m = *order;
            k = (n % m + m) % m;
        } else if (n > 128 || n < -128) {
            return make_error<EllipticPoint>(MathError::overflow);
        }
        EllipticPoint base = p;
        return (k < 0 ? negate(p).transform([&](const auto& negated) {
                base = negated;
                k = -k;
            }) : Result<void>{}).and_then([&]() -> Result<EllipticPoint> {
            // Double and add from the top bit, so that no larger multiple than k p is formed.
            EllipticPoint out;
            const auto bits = static_cast<int>(std::bit_width(static_cast<std::uint64_t>(k)));
            for (int bit = bits - 1; bit >= 0; --bit) {
                auto doubled = sum(out, out);
                if (doubled && ((k >> bit) & 1) != 0) {
                    doubled = sum(*doubled, base);
                }
                if (!doubled) {
                    return doubled;
                }
                out = std::move(*doubled);
            }
            return std::move(out);
        });
    });
}

auto EllipticCurve::to_short_form() const -> Result<EllipticCurve> {
    const auto i = invariants(a1_, a2_, a3_, a4_, a6_);
    return short_weierstrass(i.c4.multiply(ratio(-1, 48)), i.c6.multiply(ratio(-1, 864)));
}

auto EllipticCurve::to_short_point(const EllipticPoint& p) const -> Result<EllipticPoint> {
    if (!contains(p)) {
        return make_error<EllipticPoint>(MathError::domain_error);
    }
    if (p.infinity) {
        return EllipticPoint{};
    }
    const auto b2 = invariants(a1_, a2_, a3_, a4_, a6_).b2;
    return EllipticPoint::at(p.x.add(b2.multiply(ratio(1, 12))),
                             p.y.add(a1_.multiply(p.x).add(a3_).multiply(ratio(1, 2))));
}

auto EllipticCurve::from_short_point(const EllipticPoint& p) const -> Result<EllipticPoint> {
    const auto target = to_short_form();
    if (!target || !target->contains(p)) {
        return make_error<EllipticPoint>(MathError::domain_error);
    }
    if (p.infinity) {
        return EllipticPoint{};
    }
    const auto x = p.x.subtract(invariants(a1_, a2_, a3_, a4_, a6_).b2.multiply(ratio(1, 12)));
    return EllipticPoint::at(x, p.y.subtract(a1_.multiply(x).add(a3_).multiply(ratio(1, 2))));
}

auto FiniteEllipticCurve::make(std::int64_t p, std::int64_t a1, std::int64_t a2, std::int64_t a3,
                               std::int64_t a4, std::int64_t a6) -> Result<FiniteEllipticCurve> {
    using Out = FiniteEllipticCurve;
    if (p < 2) {
        return make_error<Out>(MathError::domain_error);
    }
    if (static_cast<std::uint64_t>(p) > max_prime) {
        return make_error<Out>(MathError::not_implemented);
    }
    // Below the deterministic bound of the test, so the seed does not matter.
    const auto prime = is_probable_prime(BigInt::from_i64(p), 1);
    if (!prime || !*prime) {
        return make_error<Out>(!prime ? prime.error() : MathError::domain_error);
    }
    Out out;
    out.p_ = static_cast<std::uint64_t>(p);
    out.a1_ = reduce_mod(a1, p);
    out.a2_ = reduce_mod(a2, p);
    out.a3_ = reduce_mod(a3, p);
    out.a4_ = reduce_mod(a4, p);
    out.a6_ = reduce_mod(a6, p);
    const auto lift = [](std::uint64_t v) { return integer(static_cast<std::int64_t>(v)); };
    const auto discriminant = invariants(lift(out.a1_), lift(out.a2_), lift(out.a3_),
                                         lift(out.a4_), lift(out.a6_))
                                  .discriminant;
    const auto remainder = discriminant.numerator().mod(BigInt::from_i64(p));
    if (!remainder || remainder->is_zero()) {
        return make_error<Out>(!remainder ? remainder.error() : MathError::domain_error);
    }
    return out;
}

auto FiniteEllipticCurve::left(std::uint64_t x, std::uint64_t y) const -> std::uint64_t {
    return y * ((y + a1_ * x + a3_) % p_) % p_;
}

auto FiniteEllipticCurve::right(std::uint64_t x) const -> std::uint64_t {
    return ((((x + a2_) * x + a4_) % p_) * x + a6_) % p_;
}

auto FiniteEllipticCurve::contains(const FpPoint& point) const -> bool {
    return point.infinity ||
           (point.x < p_ && point.y < p_ && left(point.x, point.y) == right(point.x));
}

auto FiniteEllipticCurve::negate(const FpPoint& point) const -> Result<FpPoint> {
    if (!contains(point)) {
        return make_error<FpPoint>(MathError::domain_error);
    }
    if (point.infinity) {
        return FpPoint{};
    }
    return FpPoint::at(point.x, (3 * p_ - point.y - a1_ * point.x % p_ - a3_) % p_);
}

auto FiniteEllipticCurve::sum(const FpPoint& first, const FpPoint& second) const -> FpPoint {
    if (first.infinity) {
        return second;
    }
    if (second.infinity) {
        return first;
    }
    const auto [x1, y1] = std::pair{first.x, first.y};
    const auto [x2, y2] = std::pair{second.x, second.y};
    std::uint64_t numerator = 0;
    std::uint64_t denominator = 0;
    if (x1 != x2) {
        numerator = (p_ + y2 - y1) % p_;
        denominator = (p_ + x2 - x1) % p_;
    } else {
        denominator = (y1 + y2 + a1_ * x2 + a3_) % p_;
        if (denominator == 0) {
            return {};
        }
        numerator = (((3 * x1 + 2 * a2_) % p_ * x1 + a4_) % p_ + p_ - a1_ * y1 % p_) % p_;
    }
    const auto slope = numerator * power_mod(denominator, p_ - 2, p_) % p_;
    const auto x = ((slope + a1_) * slope % p_ + 3 * p_ - a2_ - x1 - x2) % p_;
    const auto on_line = (y1 + slope * ((p_ + x - x1) % p_)) % p_;
    return FpPoint::at(x, (3 * p_ - on_line - a1_ * x % p_ - a3_) % p_);
}

auto FiniteEllipticCurve::add(const FpPoint& first, const FpPoint& second) const
    -> Result<FpPoint> {
    if (!contains(first) || !contains(second)) {
        return make_error<FpPoint>(MathError::domain_error);
    }
    return sum(first, second);
}

auto FiniteEllipticCurve::multiply(const FpPoint& point, std::int64_t n) const -> Result<FpPoint> {
    auto base = n < 0 ? negate(point) : Result<FpPoint>{point};
    if (!base || !contains(point)) {
        return make_error<FpPoint>(MathError::domain_error);
    }
    // The magnitude in unsigned arithmetic, so that the least int64 has one.
    auto k = n < 0 ? ~static_cast<std::uint64_t>(n) + 1 : static_cast<std::uint64_t>(n);
    FpPoint out;
    for (auto power = *base; k > 0; k >>= 1U) {
        if ((k & 1U) != 0) {
            out = sum(out, power);
        }
        power = sum(power, power);
    }
    return out;
}

auto FiniteEllipticCurve::count() const -> std::uint64_t {
    std::uint64_t total = 1;  // the point at infinity
    if (p_ == 2) {
        for (std::uint64_t x = 0; x < 2; ++x) {
            for (std::uint64_t y = 0; y < 2; ++y) {
                total += left(x, y) == right(x) ? 1U : 0U;
            }
        }
        return total;
    }
    // w = 2 y + h(x) turns the equation into w^2 = h^2 + 4 (right side).
    std::vector<std::uint8_t> square_roots(p_, 0);
    for (std::uint64_t w = 0; w < p_; ++w) {
        ++square_roots.at(w * w % p_);
    }
    for (std::uint64_t x = 0; x < p_; ++x) {
        const auto h = (a1_ * x + a3_) % p_;
        total += square_roots.at((h * h + 4 * right(x)) % p_);
    }
    return total;
}

auto FiniteEllipticCurve::points() const -> Result<std::vector<FpPoint>> {
    if (p_ > max_listed_prime) {
        return make_error<std::vector<FpPoint>>(MathError::not_implemented);
    }
    std::vector<FpPoint> out{FpPoint{}};
    if (p_ == 2) {
        for (std::uint64_t x = 0; x < 2; ++x) {
            for (std::uint64_t y = 0; y < 2; ++y) {
                if (left(x, y) == right(x)) {
                    out.push_back(FpPoint::at(x, y));
                }
            }
        }
        return out;
    }
    std::vector<std::vector<std::uint64_t>> square_roots(p_);
    for (std::uint64_t w = 0; w < p_; ++w) {
        square_roots.at(w * w % p_).push_back(w);
    }
    const auto half = (p_ + 1) / 2;
    for (std::uint64_t x = 0; x < p_; ++x) {
        const auto h = (a1_ * x + a3_) % p_;
        std::vector<std::uint64_t> ys;
        for (const auto w : square_roots.at((h * h + 4 * right(x)) % p_)) {
            ys.push_back((w + p_ - h) % p_ * half % p_);
        }
        std::ranges::sort(ys);
        for (const auto y : ys) {
            out.push_back(FpPoint::at(x, y));
        }
    }
    return out;
}

}  // namespace nimblecas
