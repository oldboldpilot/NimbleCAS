// Fuzz tests for nimblecas.quaternion (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The double operations are checked against the exact ones: every double is a rational, so the
// error of a rounded result can be measured without rounding.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;
import nimblecas.quaternion;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.rational;

using namespace nimblecas;

namespace {

using Q = Quaternion<double>;
using E = Quaternion<BigRational>;
using Reals = std::vector<double>;
using Rats = std::vector<Rational>;

constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kPi = std::numbers::pi;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto big(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}
// Four components from a vector of at least four.
auto quad(const Reals& v) -> Q {
    auto it = v.begin();
    const double w = *it++;
    const double x = *it++;
    const double y = *it++;
    return *Q::make(w, x, y, *it);
}
auto equad(const Rats& v) -> E {
    auto it = v.begin();
    const BigRational w = big(*it++);
    const BigRational x = big(*it++);
    const BigRational y = big(*it++);
    return *E::make(w, x, y, big(*it));
}
auto octonion(const Rats& v) -> Octonion {
    std::array<BigRational, 8> c;
    std::ranges::transform(v, c.begin(), big);
    return Octonion::make(c);
}
auto vector3(const Reals& v) -> Vector3 {
    auto it = v.begin();
    const double a = *it++;
    const double b = *it++;
    return {a, b, *it};
}

auto close(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance; }
template <std::size_t N>
auto close(const std::array<double, N>& a, const std::array<double, N>& b, double tolerance)
    -> bool {
    return std::ranges::equal(a, b,
                              [&](double x, double y) { return close(x, y, tolerance); });
}
auto close(const Q& a, const Q& b, double tolerance) -> bool {
    return close(a.components(), b.components(), tolerance);
}
auto same_rotation(const Q& a, const Q& b, double tolerance) -> bool {
    return close(a, b, tolerance) || close(a, b.negate(), tolerance);
}

// --- Exact quaternions -------------------------------------------------------

auto ring_axioms(const Rats& a, const Rats& b, const Rats& c) -> fuzz::Verdict {
    const E p = equad(a);
    const E q = equad(b);
    const E r = equad(c);
    const E one = *E::make(BigRational::from_int(1), {}, {}, {});
    if (*p.add(q) != *q.add(p) || *p.multiply(one) != p || *one.multiply(p) != p) {
        return "identity or commutativity of +";
    }
    if (*p.multiply(q)->multiply(r) != *p.multiply(*q.multiply(r))) {
        return "not associative";
    }
    if (*p.multiply(*q.add(r)) != *p.multiply(q)->add(*p.multiply(r)) ||
        *q.add(r)->multiply(p) != *q.multiply(p)->add(*r.multiply(p))) {
        return "not distributive";
    }
    if (p.multiply(q)->conjugate() != *q.conjugate().multiply(p.conjugate())) {
        return "conj(pq) != conj(q) conj(p)";
    }
    return p.subtract(q)->add(q).transform([&](const auto& value) -> fuzz::Verdict { return holds(value == p && p.add(p.negate())->is_zero(), "inverse of +"); }).value_or(fuzz::Verdict{"add gives an error"});
}

auto exact_norm(const Rats& a, const Rats& b) -> fuzz::Verdict {
    const E p = equad(a);
    const E q = equad(b);
    const auto n = p.multiply(q)->norm_squared();
    if (*n != p.norm_squared()->multiply(*q.norm_squared())) {
        return "|pq|^2 != |p|^2 |q|^2";
    }
    return BigRational::from_int(2).reciprocal().transform([&](const auto& value) -> fuzz::Verdict { return holds(*p.dot(q) == *p.multiply(q.conjugate())->add(*q.multiply(p.conjugate()))
                                   ->scale(value)
                                   ->dot(*E::make(BigRational::from_int(1), {}, {}, {})),
                 "p.q != Re(p conj q)"); }).value_or(fuzz::Verdict{"reciprocal gives an error"});
}

auto exact_division(const Rats& a, const Rats& b) -> fuzz::Verdict {
    const E p = equad(a);
    const E d = equad(b);
    if (d.is_zero()) {
        return holds(!d.inverse() && !p.divide_left(d) && !p.divide_right(d), "divided by zero");
    }
    const E one = *E::make(BigRational::from_int(1), {}, {}, {});
    if (*d.multiply(*d.inverse()) != one || *d.inverse()->multiply(d) != one) {
        return "d d^-1 != 1";
    }
    return zip_results(p.divide_left(d), p.divide_right(d)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(*d.multiply(first) == p && *second.multiply(d) == p,
                 "a quotient does not solve its equation"); })).value_or(fuzz::Verdict{"divide_left or divide_right gives an error"});
}

auto exact_powers(const Rats& a, std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    const E q = equad(a);
    if (q.is_zero()) {
        return fuzz::skip();
    }
    return holds(*q.pow(m)->multiply(*q.pow(n)) == *q.pow(m + n), "q^m q^n != q^(m+n)");
}

// --- Octonions ---------------------------------------------------------------

auto octonion_laws(const Rats& a, const Rats& b, const Rats& c) -> fuzz::Verdict {
    const Octonion x = octonion(a);
    const Octonion y = octonion(b);
    const Octonion z = octonion(c);
    const Octonion one = *Octonion::basis(0);
    if (x.multiply(one) != x || one.multiply(x) != x) {
        return "identity";
    }
    if (x.multiply(y.add(z)) != x.multiply(y).add(x.multiply(z)) ||
        y.add(z).multiply(x) != y.multiply(x).add(z.multiply(x))) {
        return "not distributive";
    }
    if (x.multiply(x).multiply(y) != x.multiply(x.multiply(y)) ||
        x.multiply(y).multiply(y) != x.multiply(y.multiply(y))) {
        return "not alternative";
    }
    if (z.multiply(x.multiply(z.multiply(y))) != z.multiply(x).multiply(z).multiply(y)) {
        return "Moufang";
    }
    if (x.multiply(y).norm_squared() != x.norm_squared().multiply(y.norm_squared())) {
        return "|xy| != |x||y|";
    }
    return holds(x.multiply(y).conjugate() == y.conjugate().multiply(x.conjugate()) &&
                     x.subtract(y).add(y) == x,
                 "conjugate or subtraction");
}

auto octonion_division(const Rats& a, const Rats& b) -> fuzz::Verdict {
    const Octonion x = octonion(a);
    const Octonion d = octonion(b);
    if (d.is_zero()) {
        return holds(!d.inverse() && !x.divide_left(d) && !x.divide_right(d), "divided by zero");
    }
    return zip_results(x.divide_left(d), x.divide_right(d)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(d.multiply(first) == x && second.multiply(d) == x &&
                     d.multiply(*d.inverse()) == *Octonion::basis(0),
                 "a quotient does not solve its equation"); })).value_or(fuzz::Verdict{"divide_left or divide_right gives an error"});
}

// --- Doubles against the exact operations ---------------------------------------

// A double quaternion is an integer quaternion times a power of two, so it can be multiplied
// and compared exactly without ever reducing a fraction.
struct Dyadic {
    E digits;
    int exponent;
};

auto power_of_two(int e) -> BigInt {
    return BigInt::from_u64(2).pow(static_cast<std::uint64_t>(e));
}

auto dyadic(const Q& q) -> Dyadic {
    int lowest = 0;
    for (const double v : q.components()) {
        int e = 0;
        static_cast<void>(std::frexp(v, &e));
        lowest = std::min(lowest, e - 53);
    }
    std::array<BigRational, 4> c;
    std::ranges::transform(q.components(), c.begin(), [lowest](double v) {
        int e = 0;
        const double m = std::frexp(v, &e);
        const auto digits = static_cast<std::int64_t>(std::ldexp(m, 53));
        return BigRational::from_bigint(
            BigInt::from_i64(digits).multiply(power_of_two(v == 0 ? 0 : e - 53 - lowest)));
    });
    return {*E::make(c[0], c[1], c[2], c[3]), lowest};
}

auto times(const Dyadic& a, const Dyadic& b) -> Dyadic {
    return {*a.digits.multiply(b.digits), a.exponent + b.exponent};
}

struct Square {
    BigInt digits;
    int exponent;
};

auto square_norm(const Dyadic& a) -> Square {
    return {a.digits.norm_squared()->numerator(), 2 * a.exponent};
}

auto at_most(const Square& a, const Square& b) -> bool {
    const int low = std::min(a.exponent, b.exponent);
    return a.digits.multiply(power_of_two(a.exponent - low)) <=
           b.digits.multiply(power_of_two(b.exponent - low));
}

auto difference(const Dyadic& a, const Dyadic& b) -> Dyadic {
    const int low = std::min(a.exponent, b.exponent);
    const auto lifted = [low](const Dyadic& x) {
        return *x.digits.scale(BigRational::from_bigint(power_of_two(x.exponent - low)));
    };
    return {*lifted(a).subtract(lifted(b)), low};
}

// |error| <= k eps sqrt(size), squared: eps is 2^-52.
auto rounding(const Square& size, int k) -> Square {
    return {size.digits.multiply(BigInt::from_i64(static_cast<std::int64_t>(k) * k)),
            size.exponent - 104};
}

auto product_is_exact_to_rounding(const Reals& a, const Reals& b) -> fuzz::Verdict {
    const Q p = quad(a);
    const Q q = quad(b);
    const auto r = p.multiply(q);
    const Dyadic truth = times(dyadic(p), dyadic(q));
    const Square size = square_norm(truth);
    if (!r) {
        // Refused only when a component is out of range or within rounding of it.
        return holds(r == std::unexpected(MathError::overflow) &&
                         !at_most(size, {BigInt::from_u64(1), 2046}),
                     "a product in range was refused");
    }
    const Square error = square_norm(difference(dyadic(*r), truth));
    const Square floor{BigInt::from_u64(1), -2140};  // subnormal rounding
    return holds(at_most(error, rounding(size, 16)) || at_most(error, floor),
                 "product is inaccurate");
}

// x must satisfy d x = q (left) or x d = q (right) to within the rounding of x.
auto solves(const Result<Q>& x, const Q& d, const Q& q, bool left) -> fuzz::Verdict {
    const Square sd = square_norm(dyadic(d));
    const Square sq = square_norm(dyadic(q));
    if (!x) {
        // Refused only when |q| / |d| is out of range.
        return holds(x == std::unexpected(MathError::overflow) &&
                         !at_most(sq, {sd.digits, sd.exponent + 2040}),
                     "a quotient in range was refused");
    }
    const Dyadic dx = left ? times(dyadic(d), dyadic(*x)) : times(dyadic(*x), dyadic(d));
    const Square error = square_norm(difference(dx, dyadic(q)));
    const Square sx = square_norm(dyadic(*x));
    const Square size{sd.digits.multiply(sx.digits), sd.exponent + sx.exponent};
    const Square floor{sd.digits, sd.exponent - 2140};
    return holds(at_most(error, rounding(size, 32)) || at_most(error, floor),
                 left ? "d x != q" : "x d != q");
}

auto quotients_solve_their_equations(const Reals& a, const Reals& b) -> fuzz::Verdict {
    const Q q = quad(a);
    const Q d = quad(b);
    if (d.is_zero()) {
        return holds(!d.inverse() && !q.divide_left(d) && !q.divide_right(d), "divided by zero");
    }
    if (auto v = solves(q.divide_left(d), d, q, true)) {
        return v;
    }
    if (auto v = solves(q.divide_right(d), d, q, false)) {
        return v;
    }
    return solves(d.inverse(), d, *Q::make(1, 0, 0, 0), true);
}

auto norm_is_multiplicative(const Reals& a, const Reals& b) -> fuzz::Verdict {
    const Q p = quad(a);
    const Q q = quad(b);
    const auto r = p.multiply(q);
    const auto np = p.norm();
    const auto nq = q.norm();
    if (!r || !np || !nq || !r->norm() || *r->norm() < 1e-300) {
        return fuzz::skip();
    }
    return holds(close(*r->norm() / *np / *nq, 1.0, 16 * kEps), "|pq| != |p||q|");
}

auto norms_agree(const Reals& a) -> fuzz::Verdict {
    const Q q = quad(a);
    const auto n = q.norm();
    if (!n) {
        return holds(n == std::unexpected(MathError::overflow), "norm");
    }
    if (*n < 1e-300) {
        return fuzz::skip();
    }
    const Square truth = square_norm(dyadic(q));
    const Square got = square_norm(dyadic(*Q::make(*n, 0, 0, 0)));
    const int low = std::min(truth.exponent, got.exponent);
    const BigInt t = truth.digits.multiply(power_of_two(truth.exponent - low));
    const BigInt g = got.digits.multiply(power_of_two(got.exponent - low));
    // |g - t| <= 2^-47 t, that is 32 eps on the square.
    return holds(g.subtract(t).abs().multiply(power_of_two(47)) <= t, "norm is inaccurate");
}

auto exp_inverts_log(const Reals& a) -> fuzz::Verdict {
    const Q q = quad(a);
    if (q.is_zero()) {
        return fuzz::skip();
    }
    const auto l = q.log();
    if (!l) {
        return "log refused a nonzero quaternion";
    }
    const auto back = l->exp();
    const auto n = q.norm();
    if (!back || !n) {
        return fuzz::skip();  // at the very top of the range
    }
    const double tolerance = *n * 8 * kEps * (4.0 + std::abs(l->w())) + 1e-322;
    return holds(close(*back, q, tolerance), "exp(log q) != q: " + back->to_string());
}

auto log_inverts_exp(double w, const Reals& v) -> fuzz::Verdict {
    const auto u = vector3(v);
    const Q q = *Q::make(w, u[0], u[1], u[2]);
    if (std::hypot(u[0], u[1], u[2]) > 3.0) {
        return fuzz::skip();
    }
    const auto e = q.exp();
    if (!e || std::abs(w) > 700) {
        return fuzz::skip();
    }
    const auto back = e->log();
    return holds(back && close(*back, q, 1e-13 * (1 + std::abs(w))), "log(exp q) != q");
}

auto powers_agree(const Reals& a, std::int64_t n) -> fuzz::Verdict {
    const Q q = quad(a);
    const auto size = q.norm();
    if (q.is_zero() || !size || *size < 1e-30 || *size > 1e30) {
        return fuzz::skip();
    }
    const auto by_squaring = q.pow(n);
    const auto by_log = q.power(static_cast<double>(n));
    const auto root = q.power(0.5);
    if (!by_squaring || !by_log) {
        return fuzz::skip();
    }
    const double scale = *by_squaring->norm() + 1e-300;
    if (!close(*by_squaring, *by_log, 1e-11 * scale)) {
        return "pow and power differ";
    }
    return holds(root && close(*root->multiply(*root), q, 1e-12 * *size), "sqrt(q)^2 != q");
}

auto integer_powers_compose(const Reals& a, std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    const auto unit = quad(a).normalized();
    if (!unit) {
        return fuzz::skip();
    }
    const auto lhs = unit->pow(m)->multiply(*unit->pow(n));
    return holds(close(*lhs, *unit->pow(m + n), 1e-12), "q^m q^n != q^(m+n)");
}

auto unit_and_scale(const Reals& a) -> fuzz::Verdict {
    const Q q = quad(a);
    const auto u = q.normalized();
    if (q.is_zero()) {
        return holds(!u && u == std::unexpected(MathError::division_by_zero), "normalized zero");
    }
    if (!u || !close(*u->norm(), 1.0, 8 * kEps)) {
        return "not a unit quaternion";
    }
    const auto n = q.norm();
    return !n ? fuzz::skip() : holds(close(*u->scale(*n), q, 8 * kEps * *n + 1e-322), "|q| u != q");
}

// --- Rotations -----------------------------------------------------------------

auto rotation_composition(const Reals& a, const Reals& b, const Reals& v) -> fuzz::Verdict {
    const Q p = quad(a);
    const Q q = quad(b);
    const Vector3 u = vector3(v);
    if (p.is_zero() || q.is_zero()) {
        return holds(p.is_zero() == !p.rotate(u).has_value(), "zero must be refused");
    }
    const Q pq = *p.normalized()->multiply(*q.normalized());
    const auto once = pq.rotate(u);
    const auto inner = q.rotate(u);
    if (!once || !inner) {
        return fuzz::skip();
    }
    const auto twice = p.rotate(*inner);
    const double length = std::hypot(u[0], u[1], u[2]);
    const double tolerance = 64 * kEps * length + 1e-320;
    if (!twice || !close(*once, *twice, tolerance)) {
        return "R(pq) v != R(p) R(q) v";
    }
    return holds(close(std::hypot((*once)[0], (*once)[1], (*once)[2]), length, tolerance),
                 "length changed");
}

auto rotation_is_conjugation(const Reals& a, const Reals& v) -> fuzz::Verdict {
    const auto q = quad(a).normalized();
    const Vector3 u = vector3(v);
    const auto rotated = q ? q->rotate(u) : Result<Vector3>{std::unexpected(q.error())};
    const auto by_product =
        q ? q->multiply(*Q::make(0, u[0], u[1], u[2]))->multiply(q->conjugate())
          : Result<Q>{std::unexpected(q.error())};
    if (!rotated || !by_product) {
        return fuzz::skip();
    }
    const double tolerance = 32 * kEps * std::hypot(u[0], u[1], u[2]) + 1e-320;
    return holds(close(*rotated, {by_product->x(), by_product->y(), by_product->z()}, tolerance),
                 "R v != q v q*");
}

auto matrix_round_trip(const Reals& a) -> fuzz::Verdict {
    const auto q = quad(a).normalized();
    if (!q) {
        return fuzz::skip();
    }
    const auto m = q->to_rotation_matrix();
    const auto back = m ? Q::from_rotation_matrix(*m) : Result<Q>{std::unexpected(m.error())};
    if (!back) {
        return "a rotation matrix was refused";
    }
    if (back->w() < 0) {
        return "w < 0";
    }
    return holds(same_rotation(*back, *q, 16 * kEps), "not +-q: " + back->to_string());
}

auto axis_angle_round_trip(const Reals& a) -> fuzz::Verdict {
    const auto q = quad(a).normalized();
    if (!q) {
        return fuzz::skip();
    }
    const auto aa = q->to_axis_angle();
    if (!aa || !(aa->angle >= 0 && aa->angle <= kPi)) {
        return "angle out of range";
    }
    const auto back = Q::from_axis_angle(aa->axis, aa->angle);
    if (!back || !same_rotation(*back, *q, 16 * kEps)) {
        return "axis and angle give another rotation";
    }
    const auto fixed = back->rotate(aa->axis);
    return holds(fixed && close(*fixed, aa->axis, 16 * kEps), "the axis moved");
}

auto euler_round_trip(double yaw, double pitch, double roll) -> fuzz::Verdict {
    const auto q = Q::from_euler({.yaw = yaw, .pitch = pitch, .roll = roll});
    if (!q) {
        return "refused finite angles";
    }
    const auto a = q->to_euler();
    if (!a || !(std::abs(a->pitch) <= kPi / 2 + 4 * kEps && std::abs(a->yaw) <= kPi &&
                std::abs(a->roll) <= kPi)) {
        return "angles out of range";
    }
    const auto back = Q::from_euler(*a);
    return holds(back && same_rotation(*back, *q, 1e-11),
                 std::format("another rotation from yaw {} pitch {} roll {}", a->yaw, a->pitch,
                             a->roll));
}

auto slerp_walks_the_short_arc(const Reals& a, const Reals& b, double t) -> fuzz::Verdict {
    const auto p = quad(a).normalized();
    const auto q = quad(b).normalized();
    if (!p || !q) {
        return fuzz::skip();
    }
    const auto at = [&](double s) { return slerp(*p, *q, s); };
    const auto mid = at(t);
    if (!mid || !at(0) || !at(1) || !close(*at(0), *p, 16 * kEps) ||
        !same_rotation(*at(1), *q, 16 * kEps)) {
        return "wrong ends";
    }
    if (!close(*mid->norm(), 1.0, 8 * kEps)) {
        return "left the sphere";
    }
    // The chord, unlike the dot product, resolves small angles.
    const auto angle = [](const Q& x, const Q& y) {
        return 2 * std::atan2(*x.subtract(y)->norm(), *x.add(y)->norm());
    };
    // The sign of p . q exactly: the integer parts differ from p and q by positive factors.
    const Q near = dyadic(*p).digits.dot(dyadic(*q).digits)->sign() < 0 ? q->negate() : *q;
    const double whole = angle(*p, near);
    return holds(close(angle(*p, *mid), t * whole, 1e-7) &&
                     close(angle(*mid, near), (1 - t) * whole, 1e-7) && whole <= kPi / 2 + 1e-7,
                 "not proportional on the short arc");
}

}  // namespace

auto main() -> int {
    const auto any = fuzz::any_real();
    const auto moderate = fuzz::magnitudes(-6, 6, true);
    // Mostly ordinary, with the ends of the range and zeros mixed in.
    const auto finite = fuzz::mixed(fuzz::mixed(moderate, fuzz::reals(-2, 2), 0.3),
                                    fuzz::magnitudes(-323, 308, true), 0.2);
    const auto four = fuzz::vectors_of(finite, 4, 4);
    const auto plain = fuzz::vectors_of(fuzz::reals(-3, 3), 4, 4);
    const auto three = fuzz::vectors_of(finite, 3, 3);
    const auto wild = fuzz::vectors_of(any, 4, 4);
    const auto wild3 = fuzz::vectors_of(any, 3, 3);
    const auto rats = fuzz::vectors_of(fuzz::small_rationals(9), 4, 4);
    const auto rats8 = fuzz::vectors_of(fuzz::small_rationals(9), 8, 8);
    const auto power = fuzz::integers(-12, 12);
    const auto angles = fuzz::reals(-7, 7);
    const auto near_lock = fuzz::mapped(fuzz::magnitudes(-18, -2, true), [](double d) {
        return (d < 0 ? -kPi / 2 : kPi / 2) + d;
    });
    const auto pitches = fuzz::mixed(fuzz::reals(-4, 4), near_lock, 0.5);

    // Contracts: any argument at all, and no NaN or infinity returned as a value.
    const auto parts = [](const Result<Q>& q) {
        return q.transform([](const Q& v) { return v.components(); });
    };
    const auto one_arg = [&](auto op) {
        return [op, parts](const Reals& a) {
            return parts(Q::make(a[0], a[1], a[2], a[3]).and_then(op));
        };
    };
    const auto two_args = [&](auto op) {
        return [op, parts](const Reals& a, const Reals& b) {
            const auto p = Q::make(a[0], a[1], a[2], a[3]);
            const auto q = Q::make(b[0], b[1], b[2], b[3]);
            if (!p || !q) {
                return parts(Result<Q>{make_error<Q>(MathError::domain_error)});
            }
            return parts(op(*p, *q));
        };
    };
    const auto value = [](auto op) {
        return [op](const Reals& a) {
            return Q::make(a[0], a[1], a[2], a[3]).and_then(op);
        };
    };

    return fuzz::Suite("fuzz: nimblecas.quaternion", 600)
        .function("make", one_arg([](const Q& q) { return Result<Q>{q}; }), wild)
        .function("add", two_args([](const Q& p, const Q& q) { return p.add(q); }), wild, wild)
        .function("subtract", two_args([](const Q& p, const Q& q) { return p.subtract(q); }),
                  wild, wild)
        .function("multiply", two_args([](const Q& p, const Q& q) { return p.multiply(q); }),
                  wild, wild)
        .function("divide_left", two_args([](const Q& p, const Q& q) { return p.divide_left(q); }),
                  wild, wild)
        .function("divide_right",
                  two_args([](const Q& p, const Q& q) { return p.divide_right(q); }), wild, wild)
        .function("slerp", two_args([](const Q& p, const Q& q) { return slerp(p, q, 0.3); }),
                  wild, wild)
        .function("dot",
                  [](const Reals& a, const Reals& b) { return quad(a).dot(quad(b)); }, four, four)
        .function("scale",
                  [parts](const Reals& a, double s) { return parts(quad(a).scale(s)); }, four, any)
        .function("negate", [](const Reals& a) { return quad(a).negate().components(); }, four)
        .function("conjugate", [](const Reals& a) { return quad(a).conjugate().components(); },
                  four)
        .function("norm", value([](const Q& q) { return q.norm(); }), wild)
        .function("norm_squared", value([](const Q& q) { return q.norm_squared(); }), wild)
        .function("normalized", one_arg([](const Q& q) { return q.normalized(); }), wild)
        .function("inverse", one_arg([](const Q& q) { return q.inverse(); }), wild)
        .function("exp", one_arg([](const Q& q) { return q.exp(); }), wild)
        .function("log", one_arg([](const Q& q) { return q.log(); }), wild)
        .function("power",
                  [parts](const Reals& a, double t) { return parts(quad(a).power(t)); }, four, any)
        .function("pow",
                  [parts](const Reals& a, std::int64_t n) { return parts(quad(a).pow(n)); }, four,
                  fuzz::Arbitrary<std::int64_t>::make())
        .function("rotate",
                  [](const Reals& a, const Reals& v) { return quad(a).rotate(vector3(v)); }, four,
                  wild3)
        .function("to_rotation_matrix",
                  value([](const Q& q) { return q.to_rotation_matrix(); }), wild)
        .function("from_rotation_matrix",
                  [parts](const Reals& a, std::int64_t at, double entry) {
                      auto m = quad(a).to_rotation_matrix().value_or(RotationMatrix{});
                      std::int64_t k = 0;
                      for (auto& row : m) {
                          for (double& v : row) {
                              v = k++ == at ? entry : v;  // one entry replaced, or none
                          }
                      }
                      return parts(Q::from_rotation_matrix(m));
                  },
                  four, fuzz::integers(0, 20), any)
        .function("from_axis_angle",
                  [parts](const Reals& v, double angle) {
                      return parts(Q::from_axis_angle(vector3(v), angle));
                  },
                  wild3, any)
        .function("to_axis_angle",
                  [](const Reals& a) {
                      return quad(a).to_axis_angle().transform([](const AxisAngle& x) {
                          return std::array{x.axis[0], x.axis[1], x.axis[2], x.angle};
                      });
                  },
                  four)
        .function("from_euler",
                  [parts](double y, double p, double r) {
                      return parts(Q::from_euler({.yaw = y, .pitch = p, .roll = r}));
                  },
                  any, any, any)
        .function("to_euler",
                  [](const Reals& a) {
                      return quad(a).to_euler().transform([](const EulerAngles& e) {
                          return std::array{e.yaw, e.pitch, e.roll};
                      });
                  },
                  four)
        .function("to_string", [](const Reals& a) { return quad(a).to_string(); }, four)
        .function("is_zero", [](const Reals& a) { return quad(a).is_zero(); }, four)
        .function("basis", [](std::int64_t i) {
            return Octonion::basis(static_cast<std::size_t>(i))
                .transform([](const Octonion& o) { return o.to_string(); });
        }, fuzz::integers(-3, 12))
        .law("accessors",
             [](const Reals& a) {
                 const Q q = quad(a);
                 return holds(q.w() == a[0] && q.x() == a[1] && q.y() == a[2] && q.z() == a[3] &&
                                  q.components() == std::array{a[0], a[1], a[2], a[3]},
                              "a component changed");
             },
             four)
        .law("ring_axioms", ring_axioms, rats, rats, rats)
        .law("exact_norm", exact_norm, rats, rats)
        .law("exact_division", exact_division, rats, rats)
        .law("exact_powers", exact_powers, rats, power, power)
        .law("octonion_laws", octonion_laws, rats8, rats8, rats8)
        .law("octonion_division", octonion_division, rats8, rats8)
        .law("octonion_scale",
             [](const Rats& a, const Rational& s) {
                 const Octonion x = octonion(a);
                 const Octonion t = octonion(Rats{s, {}, {}, {}, {}, {}, {}, {}});
                 return holds(x.scale(big(s)) == x.multiply(t) && x.negate().add(x).is_zero() &&
                                  x.coefficients()[3] == big(a[3]),
                              "scale");
             },
             rats8, fuzz::small_rationals(9))
        .law("product_is_exact_to_rounding", product_is_exact_to_rounding, four, four)
        .law("quotients_solve_their_equations", quotients_solve_their_equations, four, four)
        .law("norm_is_multiplicative", norm_is_multiplicative, four, four)
        .law("norms_agree", norms_agree, four)
        .law("exp_inverts_log", exp_inverts_log, four)
        .law("log_inverts_exp", log_inverts_exp, fuzz::reals(-20, 20),
             fuzz::vectors_of(finite, 3, 3))
        .law("powers_agree", powers_agree, plain, power)
        .law("integer_powers_compose", integer_powers_compose, four, power, power)
        .law("unit_and_scale", unit_and_scale, four)
        .law("rotation_composition", rotation_composition, four, four, three)
        .law("rotation_is_conjugation", rotation_is_conjugation, four, three)
        .law("matrix_round_trip", matrix_round_trip, fuzz::mixed(four, plain, 0.5))
        .law("axis_angle_round_trip", axis_angle_round_trip, fuzz::mixed(four, plain, 0.5))
        .law("euler_round_trip", euler_round_trip, angles, pitches, angles)
        .law("slerp_walks_the_short_arc", slerp_walks_the_short_arc, plain, plain,
             fuzz::reals(0, 1))
        .run();
}
