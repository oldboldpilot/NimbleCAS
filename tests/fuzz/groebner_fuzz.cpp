// Fuzz tests for nimblecas.groebner (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the definitions (a Groebner basis reduces its ideal and its S-polynomials
// to zero, a certificate multiplies out), nimblecas.resultant for elimination and systems whose
// solutions are planted.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.ratpoly;
import nimblecas.resultant;
import nimblecas.mvpoly;
import nimblecas.groebner;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Polys = std::vector<MvPoly>;
using fuzz::Verdict;

constexpr Limits kLimits{150'000};
const std::vector<std::string> kXy{"x", "y"};
const std::vector<std::string> kXyz{"x", "y", "z"};
const MvPoly x = MvPoly::variable("x");
const MvPoly y = MvPoly::variable("y");
const MvPoly one = MvPoly::one();

auto holds(bool condition, std::string_view what) -> Verdict {
    return condition ? fuzz::pass() : Verdict{std::string{what}};
}
// A spent budget says nothing; any other error is a failure.
auto refused(MathError e) -> Verdict {
    return e == MathError::not_converged ? fuzz::skip()
                                         : Verdict{std::format("refused: {}", to_string_view(e))};
}
auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto constant(std::int64_t v) -> MvPoly { return MvPoly::constant(integer(v)); }

auto text(const MvPoly& p) -> std::string {
    std::string out;
    for (const auto& t : p.terms()) {
        out += (out.empty() ? "" : " + ") + t.coeff.to_string();
        for (const auto& [v, e] : t.mon.powers) {
            out += std::format("*{}^{}", v, e);
        }
    }
    return out.empty() ? "0" : out;
}

struct Poly {
    MvPoly p;
    [[nodiscard]] auto to_string() const -> std::string { return text(p); }
};
struct System {
    Polys g;
    [[nodiscard]] auto to_string() const -> std::string {
        std::string out = "{";
        for (const auto& p : g) {
            out += text(p) + ", ";
        }
        return out + "}";
    }
};

// Up to `terms` terms of total degree at most `degree` in the first `count` of x, y, z.
auto draw_poly(fuzz::Source& s, std::size_t count, std::uint64_t degree, std::uint64_t terms)
    -> MvPoly {
    std::vector<MvTerm> out;
    const auto n = 1 + s.below(terms);
    for (std::uint64_t i = 0; i < n; ++i) {
        MvPoly m = constant(static_cast<std::int64_t>(s.below(7)) - 3);
        auto left = s.below(degree + 1);
        for (const auto& name : kXyz | std::views::take(count)) {
            const auto e = s.below(left + 1);
            left -= e;
            m = m * MvPoly::variable(name, e);
        }
        std::ranges::copy(m.terms(), std::back_inserter(out));
    }
    return MvPoly::from_terms(std::move(out));
}

auto fewer_terms(const MvPoly& p) -> std::vector<MvPoly> {
    std::vector<MvPoly> out;
    for (std::size_t i = 0; i < p.terms().size(); ++i) {
        auto terms = p.terms();
        terms.erase(std::next(terms.begin(), static_cast<std::ptrdiff_t>(i)));
        out.push_back(MvPoly::from_terms(std::move(terms)));
    }
    return out;
}

auto polys(std::size_t count, std::uint64_t degree) -> fuzz::Domain<Poly> {
    return {.draw = [=](fuzz::Source& s) { return Poly{draw_poly(s, count, degree, 4)}; },
            .simpler =
                [](const Poly& p) {
                    std::vector<Poly> out;
                    for (auto& q : fewer_terms(p.p)) {
                        out.push_back(Poly{std::move(q)});
                    }
                    return out;
                }};
}

auto systems(std::size_t count, std::uint64_t degree, std::uint64_t size)
    -> fuzz::Domain<System> {
    return {.draw =
                [=](fuzz::Source& s) {
                    System out;
                    const auto n = 1 + s.below(size);
                    for (std::uint64_t i = 0; i < n; ++i) {
                        out.g.push_back(draw_poly(s, count, degree, 3));
                    }
                    return out;
                },
            .simpler =
                [](const System& sys) {
                    std::vector<System> out;
                    for (std::size_t i = 0; i < sys.g.size(); ++i) {
                        auto less = sys;
                        less.g.erase(std::next(less.g.begin(), static_cast<std::ptrdiff_t>(i)));
                        out.push_back(std::move(less));
                    }
                    auto p = sys.g.begin();
                    for (std::size_t i = 0; i < sys.g.size(); ++i, ++p) {
                        for (auto& q : fewer_terms(*p)) {
                            auto smaller = sys;
                            *std::next(smaller.g.begin(), static_cast<std::ptrdiff_t>(i)) =
                                std::move(q);
                            out.push_back(std::move(smaller));
                        }
                    }
                    return out;
                }};
}

auto order_of(std::int64_t which, const std::vector<std::string>& v) -> MonomialOrder {
    switch (which) {
        case 0: return MonomialOrder::lex(v);
        case 1: return MonomialOrder::grlex(v);
        case 2: return MonomialOrder::grevlex(v);
        default: return MonomialOrder::elimination({v.front()}, {std::next(v.begin()), v.end()});
    }
}

// The order, written again from its definition.
auto greater(const Monomial& a, const Monomial& b, std::int64_t which,
             std::span<const std::string> v) -> bool {
    const auto degree = [&](const Monomial& m, std::span<const std::string> names) {
        std::size_t d = 0;
        for (const auto& name : names) {
            d += m.degree_in(name);
        }
        return d;
    };
    const auto lex = [&](std::span<const std::string> names) -> int {
        for (const auto& name : names) {
            if (a.degree_in(name) != b.degree_in(name)) {
                return a.degree_in(name) > b.degree_in(name) ? 1 : -1;
            }
        }
        return 0;
    };
    const auto grevlex = [&](std::span<const std::string> names) -> int {
        if (degree(a, names) != degree(b, names)) {
            return degree(a, names) > degree(b, names) ? 1 : -1;
        }
        for (const auto& name : names | std::views::reverse) {
            if (a.degree_in(name) != b.degree_in(name)) {
                return a.degree_in(name) < b.degree_in(name) ? 1 : -1;
            }
        }
        return 0;
    };
    if (which == 0) {
        return lex(v) > 0;
    }
    if (which == 1) {
        return degree(a, v) != degree(b, v) ? degree(a, v) > degree(b, v) : lex(v) > 0;
    }
    if (which == 2) {
        return grevlex(v) > 0;
    }
    const int first = grevlex(v.first(1));
    return first != 0 ? first > 0 : grevlex(v.subspan(1)) > 0;
}

auto check_leading_term(const Poly& f, std::int64_t which) -> Verdict {
    const auto lead = leading_term(f.p, order_of(which, kXyz));
    if (f.p.is_zero()) {
        return holds(!lead, "zero has a leading term");
    }
    if (!lead) {
        return refused(lead.error());
    }
    return holds(std::ranges::all_of(f.p.terms(),
                                     [&](const MvTerm& t) {
                                         return t.mon == lead->mon
                                                    ? t.coeff == lead->coeff
                                                    : greater(lead->mon, t.mon, which, kXyz);
                                     }),
                 "not the largest term");
}

auto check_divide(const Poly& f, const System& d, std::int64_t which) -> Verdict {
    const auto order = order_of(which, kXyz);
    const auto r = divide(f.p, d.g, order, kLimits);
    if (std::ranges::any_of(d.g, &MvPoly::is_zero)) {
        return holds(!r && r == std::unexpected(MathError::division_by_zero), "divided by zero");
    }
    if (!r) {
        return refused(r.error());
    }
    MvPoly sum = r->remainder;
    for (auto&& [q, g] : std::views::zip(r->quotients, d.g)) {
        sum = sum + q * g;
    }
    for (const auto& g : d.g) {
        const auto lead = leading_term(g, order);
        for (const auto& t : r->remainder.terms()) {
            if (lead && t.mon.divisible_by(lead->mon)) {
                return "a remainder term is divisible";
            }
        }
    }
    return holds(r->quotients.size() == d.g.size() && sum == f.p, "f != sum q g + r");
}

auto check_s_polynomial(const Poly& f, const Poly& g, std::int64_t which) -> Verdict {
    const auto order = order_of(which, kXyz);
    const auto s = s_polynomial(f.p, g.p, order);
    if (f.p.is_zero() || g.p.is_zero()) {
        return holds(!s, "accepted zero");
    }
    const auto a = leading_term(f.p, order);
    const auto b = leading_term(g.p, order);
    if (!s || !a || !b) {
        return "refused";
    }
    Monomial l;
    for (const auto& name : kXyz) {
        const auto e = std::max(a->mon.degree_in(name), b->mon.degree_in(name));
        if (e > 0) {
            l.powers.emplace_back(name, e);
        }
    }
    const auto part = [&](const MvTerm& t) {
        return t.coeff.reciprocal().transform([&](const auto& value) { return MvPoly::from_terms({MvTerm{*l.divide_exact(t.mon), value}}); });
    };
    return zip_results(part(*a), part(*b)).transform(unpacked([&](const auto& x, const auto& y) -> fuzz::Verdict { return holds(*s == x * f.p - y * g.p, "not the S-polynomial"); })).value_or(fuzz::Verdict{"a leading coefficient without a reciprocal"});
}

// The reduced basis: it reduces the generators and its S-polynomials to zero, it is reduced, and
// each element is in the ideal by a certificate that multiplies out.
auto check_groebner_basis(const System& sys, std::int64_t which, const std::vector<std::string>& v)
    -> Verdict {
    const auto order = order_of(which, v);
    const auto basis = groebner_basis(sys.g, order, kLimits);
    if (!basis) {
        return refused(basis.error());
    }
    const auto zero_remainder = [&](const MvPoly& f) {
        if (basis->empty()) {
            return f.is_zero();
        }
        const auto r = divide(f, *basis, order);
        return r && r->remainder.is_zero();
    };
    if (!std::ranges::all_of(sys.g, zero_remainder)) {
        return "a generator does not reduce to zero";
    }
    for (std::size_t i = 0; i < basis->size(); ++i) {
        const auto& f = *std::next(basis->begin(), static_cast<std::ptrdiff_t>(i));
        const auto lead = leading_term(f, order);
        if (!lead || lead->coeff != integer(1)) {
            return "not monic";
        }
        for (std::size_t j = 0; j < basis->size(); ++j) {
            const auto& g = *std::next(basis->begin(), static_cast<std::ptrdiff_t>(j));
            if (i == j) {
                continue;
            }
            const auto s = s_polynomial(f, g, order);
            if (!s || !zero_remainder(*s)) {
                return "an S-polynomial does not reduce to zero";
            }
            if (std::ranges::any_of(g.terms(), [&](const MvTerm& t) {
                    return t.mon.divisible_by(lead->mon);
                })) {
                return "not reduced";
            }
        }
        const auto h = membership_certificate(f, sys.g, order, Limits{600'000});
        if (!h) {
            return h == std::unexpected(MathError::not_converged) ? fuzz::pass() : refused(h.error());
        }
        if (!h->has_value()) {
            return "a basis element is not in the ideal";
        }
        MvPoly sum;
        for (auto&& [c, g] : std::views::zip(**h, sys.g)) {
            sum = sum + c * g;
        }
        if (sum != f) {
            return "the certificate does not multiply out";
        }
    }
    return fuzz::pass();
}
auto basis_of_two(const System& s, std::int64_t which) -> Verdict {
    return check_groebner_basis(s, which, kXy);
}
auto basis_of_three(const System& s, std::int64_t which) -> Verdict {
    return check_groebner_basis(s, which, kXyz);
}

// The basis does not depend on the order or scaling of the generators, nor on redundant ones.
auto basis_is_canonical(const System& sys, std::int64_t which, std::int64_t scale) -> Verdict {
    const auto order = order_of(which, kXyz);
    const auto first = groebner_basis(sys.g, order, kLimits);
    Polys other;
    std::int64_t factor = scale;
    for (const auto& g : sys.g | std::views::reverse) {
        other.push_back(g.scalar_mul(integer(factor == 0 ? 7 : factor)));
        ++factor;
    }
    other.push_back(sys.g.front() * x + sys.g.back());
    const auto second = groebner_basis(other, order, kLimits);
    if (!first || !second) {
        return refused(!first ? first.error() : second.error());
    }
    return holds(*first == *second, "another presentation gave another basis");
}

auto combination(const Polys& g, const Polys& c) -> MvPoly {
    MvPoly sum;
    for (auto&& [a, b] : std::views::zip(c, g)) {
        sum = sum + a * b;
    }
    return sum;
}

auto check_certificate(const System& sys, const System& c, const Poly& extra, std::int64_t which)
    -> Verdict {
    const auto order = order_of(which, kXy);
    const auto f = combination(sys.g, c.g) + extra.p;
    const auto h = membership_certificate(f, sys.g, order, kLimits);
    const auto in = ideal_member(f, sys.g, order, kLimits);
    if (!h || !in) {
        return refused(!h ? h.error() : in.error());
    }
    if (h->has_value() != *in) {
        return "ideal_member and membership_certificate disagree";
    }
    if (!h->has_value()) {
        return holds(!extra.p.is_zero(), "a combination of the generators is not a member");
    }
    return holds((**h).size() == sys.g.size() && combination(sys.g, **h) == f,
                 "the certificate does not multiply out");
}
auto check_member(const System& sys, const System& c) -> Verdict {
    const auto in =
        ideal_member(combination(sys.g, c.g), sys.g, MonomialOrder::grevlex(kXy), kLimits);
    return !in ? refused(in.error()) : holds(*in, "a combination is not a member");
}

// Equal ideals are those whose generators are members of each other.
auto check_ideal_equal(const System& a, const System& b) -> Verdict {
    const auto order = MonomialOrder::grevlex(kXy);
    const auto equal = ideal_equal(a.g, b.g, order, kLimits);
    if (!equal) {
        return refused(equal.error());
    }
    bool mutual = true;
    for (const auto& [from, into] : {std::pair{a.g, b.g},
                                     std::pair{b.g, a.g}}) {
        for (const auto& f : from) {
            const auto in = ideal_member(f, into, order, kLimits);
            if (!in) {
                return refused(in.error());
            }
            mutual = mutual && *in;
        }
    }
    return holds(*equal == mutual, "disagrees with mutual membership");
}

auto all_members(const Polys& f, const Polys& ideal) -> Result<bool> {
    for (const auto& p : f) {
        const auto in = ideal_member(p, ideal, MonomialOrder::grevlex(kXy), kLimits);
        if (!in || !*in) {
            return in;
        }
    }
    return true;
}
auto members(const Polys& f, const Polys& ideal, std::string_view what) -> Verdict {
    const auto all = all_members(f, ideal);
    return !all ? refused(all.error()) : holds(*all, what);
}
auto first_failure(std::initializer_list<Verdict> verdicts) -> Verdict {
    for (const auto& v : verdicts) {
        if (v) {
            return v;
        }
    }
    return fuzz::pass();
}
auto products(const Polys& a, const Polys& b) -> Polys {
    Polys out;
    for (const auto& f : a) {
        for (const auto& g : b) {
            out.push_back(f * g);
        }
    }
    return out;
}

auto check_sum(const System& a, const System& b) -> Verdict {
    const auto s = ideal_sum(a.g, b.g, MonomialOrder::grevlex(kXy), kLimits);
    if (!s) {
        return refused(s.error());
    }
    auto both = a.g;
    both.insert(both.end(), b.g.begin(), b.g.end());
    return first_failure({members(both, *s, "misses a generator"),
                          members(*s, both, "has a stranger")});
}
auto check_product(const System& a, const System& b) -> Verdict {
    const auto p = ideal_product(a.g, b.g, MonomialOrder::grevlex(kXy), kLimits);
    if (!p) {
        return refused(p.error());
    }
    const auto want = products(a.g, b.g);
    return first_failure({members(want, *p, "misses a product"),
                          members(*p, want, "has a stranger")});
}
// Inside both, holding the products, and for principal ideals the least common multiple.
auto check_intersection(const System& a, const System& b, const Poly& c) -> Verdict {
    const auto order = MonomialOrder::grevlex(kXy);
    const auto i = ideal_intersection(a.g, b.g, order, kLimits);
    if (!i) {
        return refused(i.error());
    }
    Verdict principal;
    const auto f = a.g.front() * c.p;
    const auto g = b.g.front() * c.p;
    if (!f.is_zero() && !g.is_zero()) {
        const auto common = mvgcd(f, g);
        const auto both = ideal_intersection({f}, {g}, order, kLimits);
        if (common && both) {
            const auto lcm = exact_divide(f * g, *common);
            const auto want = groebner_basis({*lcm}, order, kLimits);
            principal = holds(want && *both == *want, "not the least common multiple");
        }
    }
    return first_failure({members(*i, a.g, "outside a"), members(*i, b.g, "outside b"),
                          members(products(a.g, b.g), *i, "misses a product"), principal});
}
// (c g) : g is (c), and every element of a : b times b is inside a.
auto check_quotient(const System& c, const Poly& g, const System& a, const System& b) -> Verdict {
    const auto order = MonomialOrder::grevlex(kXy);
    const auto general = ideal_quotient(a.g, b.g, order, kLimits);
    if (!general) {
        return refused(general.error());
    }
    Verdict planted;
    if (!g.p.is_zero()) {
        const auto got = ideal_quotient(products(c.g, {g.p}), {g.p}, order, kLimits);
        const auto want = groebner_basis(c.g, order, kLimits);
        if (got && want) {
            planted = holds(*got == *want, "(c g) : g is not (c)");
        }
    }
    return first_failure({members(products(*general, b.g), a.g, "r b is outside a"),
                          members(a.g, *general, "a is not inside a : b"), planted});
}
// s g^k is in a for some k, s : g = s, and saturation removes a planted power.
auto check_saturation(const System& a, const Poly& g, const Poly& c) -> Verdict {
    const auto order = MonomialOrder::grevlex(kXy);
    const auto s = saturation(a.g, {g.p}, order, kLimits);
    if (!s) {
        return refused(s.error());
    }
    for (const auto& f : *s) {
        const auto in = radical_member(f * g.p, a.g, kXy, kLimits);
        if (in && !*in) {
            return "no power of g carries an element into a";
        }
    }
    const auto again = ideal_quotient(*s, {g.p}, order, kLimits);
    Verdict planted;
    if (!g.p.is_zero() && !c.p.is_zero()) {
        const auto plain = saturation({c.p}, {g.p}, order, kLimits);
        const auto loaded = saturation({c.p * g.p.pow(2)}, {g.p}, order, kLimits);
        if (plain && loaded) {
            planted = holds(*plain == *loaded, "a factor g^2 survived");
        }
    }
    return first_failure({members(a.g, *s, "a is not inside its saturation"),
                          again ? holds(*again == *s, "not saturated") : fuzz::pass(), planted});
}

// f is in the radical if a power of it is a member, and is not if it misses a common zero.
auto check_radical(const System& sys, const Poly& f, std::int64_t a, std::int64_t b) -> Verdict {
    // Move every generator so that it vanishes at (a, b).
    Polys g;
    for (const auto& p : sys.g) {
        const auto value = p.evaluate({{"x", integer(a)}, {"y", integer(b)}});
        if (!value) {
            return "evaluation failed";
        }
        g.push_back(p - MvPoly::constant(*value));
    }
    auto powered = g;
    powered.push_back(f.p.pow(3));
    const auto in = radical_member(f.p, powered, kXy, kLimits);
    const auto zero = radical_member(f.p, g, kXy, kLimits);
    if (!in || !zero) {
        return refused(!in ? in.error() : zero.error());
    }
    const auto at = f.p.evaluate({{"x", integer(a)}, {"y", integer(b)}});
    return holds(*in && at && (at->is_zero() || !*zero), "wrong radical membership");
}

// The elimination ideal against the resultant: with f monic in x, the resultant in y generates an
// ideal with the roots of the elimination ideal, and its degree counts the solutions.
auto check_eliminate(const Poly& tail, const Poly& other, std::int64_t degree) -> Verdict {
    const auto power = static_cast<std::size_t>(degree);
    std::vector<MvTerm> low;
    for (const auto& t : tail.p.terms()) {
        if (t.mon.degree_in("x") < power) {
            low.push_back(t);
        }
    }
    const auto f = MvPoly::variable("x", power) + MvPoly::from_terms(std::move(low));
    const auto& g = other.p;
    // Interpolate res_x(f, g) through enough values of y.
    const auto bound = static_cast<std::int64_t>((f.total_degree() + 1) * (g.total_degree() + 1));
    BigRationalPoly r;
    BigRationalPoly basis = BigRationalPoly::constant(integer(1));
    for (std::int64_t at = 0; at <= bound; ++at) {
        const auto in_x = [&](const MvPoly& p) -> Result<RationalPoly> {
            std::vector<Rational> c(p.degree_in("x") + 1, Rational::from_int(0));
            for (const auto& t : p.terms()) {
                std::int64_t value = 1;
                for (std::size_t e = 0; e < t.mon.degree_in("y"); ++e) {
                    value *= at;
                }
                std::int64_t coefficient = 0;
                const auto digits = t.coeff.numerator().to_string();
                static_cast<void>(parse_number(digits, coefficient));
                auto slot = std::next(c.begin(),
                                      static_cast<std::ptrdiff_t>(t.mon.degree_in("x")));
                const auto sum = slot->add(Rational::from_int(coefficient * value));
                if (!sum) {
                    return sum.transform([](const Rational&) { return RationalPoly{}; });
                }
                *slot = *sum;
            }
            return RationalPoly::from_coeffs(std::move(c));
        };
        const auto a = in_x(f);
        const auto b = in_x(g);
        const auto value = a && b ? resultant_int64(*a, *b) : make_error<Rational>(MathError::overflow);
        if (!value) {
            return fuzz::skip();
        }
        const auto target = *BigRational::make(BigInt::from_i64(value->numerator()),
                                               BigInt::from_i64(value->denominator()));
        const auto now = r.evaluate(integer(at));
        const auto scale = basis.evaluate(integer(at));
        r = r.add(basis.scale(*target.subtract(*now).divide(*scale)));
        basis = basis.multiply(BigRationalPoly::from_coeffs({integer(-at), integer(1)}));
    }
    const auto h = eliminate({f, g}, {"x"}, {"y"}, kLimits);
    const auto count = quotient_basis({f, g}, kXy, kLimits);
    if (!h) {
        return refused(h.error());
    }
    if (r.is_zero()) {
        return holds(h->empty() && !count, "a common factor went unnoticed");
    }
    if (h->size() != 1 || !count) {
        return "no eliminant although the resultant is not zero";
    }
    std::vector<BigRational> c(h->front().degree_in("y") + 1);
    for (const auto& t : h->front().terms()) {
        *std::next(c.begin(), static_cast<std::ptrdiff_t>(t.mon.degree_in("y"))) = t.coeff;
    }
    const auto eliminant = BigRationalPoly::from_coeffs(std::move(c));
    const auto divides = [](const BigRationalPoly& d, const BigRationalPoly& n) {
        const auto q = n.divide(d);
        return q && q->remainder.is_zero();
    };
    auto raised = eliminant;
    for (std::int64_t i = 1; i < r.degree(); ++i) {
        raised = raised.multiply(eliminant);
    }
    return holds(divides(eliminant, r) && (r.degree() == 0 || divides(r, raised)) &&
                     static_cast<std::int64_t>(count->size()) == r.degree(),
                 std::format("eliminant {}, resultant {}, {} solutions", eliminant.to_string(),
                             r.to_string(), count->size()));
}

// A system with known solutions: x runs over the drawn roots (and maybe +-sqrt(2)), y = x^2 - x,
// written after the change of variables x -> x + s y.
auto check_solve(const std::vector<std::int64_t>& numerators, std::int64_t shear, bool irrational)
    -> Verdict {
    const auto u = x + constant(shear) * y;
    MvPoly p = one;
    std::set<BigRational> roots;
    for (const auto n : numerators) {
        const auto root = *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(2));
        p = p * (u - MvPoly::constant(root));
        roots.insert(root);
    }
    if (irrational) {
        p = p * (u * u - constant(2));
    }
    const Polys g{p, y - (u * u - u)};
    const auto s = solve_system(g, kXy, kLimits);
    if (!s) {
        return refused(s.error());
    }
    std::vector<std::vector<BigRational>> want;
    for (const auto& r : roots) {
        const auto second = r.multiply(r).subtract(r);
        want.push_back({r.subtract(second.multiply(integer(shear))), second});
    }
    std::ranges::sort(want);
    const std::size_t extra = irrational ? 2 : 0;
    if (s->rational_points != want || s->distinct != want.size() + extra ||
        s->with_multiplicity != numerators.size() + extra || s->all_rational() == irrational) {
        return std::format("{} rational of {} distinct, {} with multiplicity",
                           s->rational_points.size(), s->distinct, s->with_multiplicity);
    }
    // Each eliminant is in the ideal and vanishes at every planted coordinate.
    auto name = kXy.begin();
    std::size_t i = 0;
    for (const auto& e : s->eliminants) {
        MvPoly as_mv;
        std::size_t d = 0;
        for (const auto& c : e.coefficients()) {
            as_mv = as_mv + MvPoly::variable(*name, d++).scalar_mul(c);
        }
        const auto in = ideal_member(as_mv, g, MonomialOrder::grevlex(kXy), kLimits);
        if (in && !*in) {
            return "an eliminant is not in the ideal";
        }
        for (const auto& point : want) {
            const auto value =
                e.evaluate(*std::next(point.begin(), static_cast<std::ptrdiff_t>(i)));
            if (!value || !value->is_zero()) {
                return "an eliminant misses a solution";
            }
        }
        ++name;
        ++i;
    }
    return fuzz::pass();
}

// g(M_x, M_y) = 0 for every generator, and the matrices commute and fit the basis.
auto check_matrices(const System& sys) -> Verdict {
    const auto basis = quotient_basis(sys.g, kXy, kLimits);
    const auto mx = multiplication_matrix("x", sys.g, kXy, kLimits);
    const auto my = multiplication_matrix("y", sys.g, kXy, kLimits);
    if (!basis || !mx || !my) {
        const auto e = !basis ? basis.error() : !mx ? mx.error() : my.error();
        return e == MathError::domain_error ? fuzz::skip() : refused(e);
    }
    const auto n = basis->size();
    if (mx->rows() != n || my->cols() != n) {
        return "wrong size";
    }
    if (n == 0) {
        return fuzz::pass();
    }
    if (*mx->multiply(*my) != *my->multiply(*mx)) {
        return "the matrices do not commute";
    }
    for (const auto& g : sys.g) {
        auto sum = BigMatrix::zero(n, n);
        for (const auto& t : g.terms()) {
            auto m = BigMatrix::identity(n);
            for (std::size_t e = 0; e < t.mon.degree_in("x"); ++e) {
                m = *m.multiply(*mx);
            }
            for (std::size_t e = 0; e < t.mon.degree_in("y"); ++e) {
                m = *m.multiply(*my);
            }
            sum = *sum.add(*m.scale(t.coeff));
        }
        if (sum != BigMatrix::zero(n, n)) {
            return "a generator does not annihilate the quotient";
        }
    }
    return fuzz::pass();
}
auto check_quotient_basis(const System& sys) -> Verdict {
    const auto order = MonomialOrder::grevlex(kXy);
    const auto basis = quotient_basis(sys.g, kXy, kLimits);
    const auto dimension = ideal_dimension(sys.g, kXy, kLimits);
    if (!dimension) {
        return refused(dimension.error());
    }
    if (!basis) {
        return basis == std::unexpected(MathError::domain_error)
                   ? holds(*dimension > 0, "refused a finite quotient")
                   : refused(basis.error());
    }
    for (const auto& m : *basis) {
        const auto g = groebner_basis(sys.g, order, kLimits);
        if (!g) {
            return refused(g.error());
        }
        if (!g->empty()) {
            const auto r = divide(m, *g, order);
            if (!r || r->remainder != m) {
                return "not a standard monomial";
            }
        }
    }
    return holds(*dimension == (basis->empty() ? -1 : 0), "dimension of a finite quotient");
}

// A monomial ideal has dimension n minus the size of a smallest set of variables meeting every
// generator.
auto check_dimension(const std::vector<std::int64_t>& supports) -> Verdict {
    Polys g;
    for (const auto mask : supports) {
        MvPoly m = one;
        std::int64_t bit = 1;
        for (const auto& name : kXyz) {
            m = m * MvPoly::variable(name, (mask & bit) != 0 ? 2 : 0);
            bit *= 2;
        }
        g.push_back(std::move(m));
    }
    std::int64_t want = -1;
    for (std::int64_t cover = 0; cover < 8; ++cover) {
        if (std::ranges::all_of(supports, [&](std::int64_t s) { return (s & cover) != 0; })) {
            want = std::max<std::int64_t>(
                want, 3 - std::popcount(static_cast<std::uint64_t>(cover)));
        }
    }
    const auto got = ideal_dimension(g, kXyz, kLimits);
    return !got ? refused(got.error())
                : holds(*got == want, std::format("dimension {} instead of {}", *got, want));
}

// The implicit equations vanish on the image, and a plane curve has exactly one.
auto check_implicitize(const std::vector<std::int64_t>& a, const std::vector<std::int64_t>& b,
                       const std::vector<std::int64_t>& d) -> Verdict {
    const auto t = MvPoly::variable("t");
    const auto in_t = [&](const std::vector<std::int64_t>& c) {
        MvPoly p;
        std::size_t e = 0;
        for (const auto v : c) {
            p = p + constant(v) * MvPoly::variable("t", e++);
        }
        return p;
    };
    const Polys numerators{in_t(a), in_t(b)};
    const auto denominator = in_t(d);
    const auto got =
        implicitize(numerators, {denominator, denominator}, {"t"}, kXy, kLimits);
    if (denominator.is_zero()) {
        return holds(!got && got == std::unexpected(MathError::division_by_zero), "zero denominator");
    }
    if (!got) {
        return refused(got.error());
    }
    bool moves = false;
    for (std::int64_t at = -5; at <= 5; ++at) {
        const std::unordered_map<std::string, BigRational> env{{"t", integer(at)}};
        const auto den = denominator.evaluate(env);
        if (!den || den->is_zero()) {
            continue;
        }
        std::unordered_map<std::string, BigRational> point{
            {"x", *numerators.front().evaluate(env)->divide(*den)},
            {"y", *numerators.back().evaluate(env)->divide(*den)}};
        for (const auto& f : *got) {
            const auto value = f.evaluate(point);
            if (!value || !value->is_zero()) {
                return "an equation misses a point of the image";
            }
        }
    }
    for (const auto& n : numerators) {
        const auto common = mvgcd(n, denominator);
        if (!common) {
            continue;
        }
        const auto above = exact_divide(n, *common);
        const auto below = exact_divide(denominator, *common);
        if (!above || !below) {
            return "the common divisor does not divide";
        }
        moves = moves || above->total_degree() > 0 || below->total_degree() > 0;
    }
    return holds(got->size() == (moves ? 1U : 2U), "wrong number of equations");
}

}  // namespace

auto main() -> int {
    const auto which = fuzz::integers(0, 3);
    const auto small = fuzz::integers(-3, 3);
    const auto two = systems(2, 3, 2);
    const auto pair = systems(2, 2, 2);
    const auto three = systems(3, 2, 3);
    const auto line = polys(2, 1);
    const auto conic = polys(2, 2);
    const auto coefficients = fuzz::vectors_of(small, 1, 3);
    return fuzz::Suite("fuzz: nimblecas.groebner", 250)
        .function("leading_term", check_leading_term, polys(3, 3), which)
        .function("divide", check_divide, polys(3, 4), three, which)
        .function("s_polynomial", check_s_polynomial, polys(3, 3), polys(3, 3), which)
        .function("groebner_basis", basis_of_two, two, which)
        .law("groebner_basis_three", basis_of_three, three, which)
        .law("groebner_basis_canonical", basis_is_canonical, three, which, small)
        .function("membership_certificate", check_certificate, pair, pair,
                  fuzz::mixed(polys(2, 2), fuzz::one_of(std::vector<Poly>{Poly{}}), 0.6), which)
        .function("ideal_member", check_member, pair, pair)
        .function("ideal_equal", check_ideal_equal, pair, pair)
        .function("ideal_sum", check_sum, pair, pair)
        .function("ideal_product", check_product, pair, pair)
        .function("ideal_intersection", check_intersection, pair, pair, line)
        .function("ideal_quotient", check_quotient, pair, line, pair, systems(2, 1, 2))
        .function("saturation", check_saturation, pair, line, conic)
        .function("radical_member", check_radical, pair, conic, small, small)
        .function("eliminate", check_eliminate, conic, conic, fuzz::integers(1, 2))
        .function("solve_system", check_solve,
                  fuzz::vectors_of(fuzz::integers(-5, 5), 1, 3), small,
                  fuzz::Arbitrary<bool>::make())
        .function("multiplication_matrix", check_matrices, systems(2, 2, 3))
        .function("quotient_basis", check_quotient_basis, systems(2, 2, 3))
        .function("ideal_dimension", check_dimension,
                  fuzz::vectors_of(fuzz::integers(1, 7), 0, 4))
        .function("implicitize", check_implicitize, coefficients, coefficients, coefficients)
        .run();
}
