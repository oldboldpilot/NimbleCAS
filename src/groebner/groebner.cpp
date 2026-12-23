// Implementation of nimblecas.groebner.
// @author Olumuyiwa Oluwasanmi

module nimblecas.groebner;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.mvpoly;
import nimblecas.roots;

namespace nimblecas {
namespace {

using Exponents = std::vector<std::uint64_t>;

struct Term {
    Exponents exp;
    BigRational coeff;
};

// Sorted by increasing monomial, so that the leading term is at the back.
using Poly = std::vector<Term>;

constexpr std::uint64_t kMaxInputExponent = 1'000'000;

auto degree_of(std::span<const std::uint64_t> e) -> std::uint64_t {
    return std::ranges::fold_left(e, std::uint64_t{0}, std::plus{});
}

auto compare_lex(std::span<const std::uint64_t> a, std::span<const std::uint64_t> b)
    -> std::strong_ordering {
    return std::lexicographical_compare_three_way(a.begin(), a.end(), b.begin(), b.end());
}

auto compare_grevlex(std::span<const std::uint64_t> a, std::span<const std::uint64_t> b)
    -> std::strong_ordering {
    if (const auto d = degree_of(a) <=> degree_of(b); d != 0) {
        return d;
    }
    // The smaller exponent in the last differing variable is the larger monomial.
    return std::lexicographical_compare_three_way(b.rbegin(), b.rend(), a.rbegin(), a.rend());
}

struct Ring {
    MonomialOrder order;

    [[nodiscard]] auto size() const -> std::size_t { return order.variables.size(); }

    [[nodiscard]] auto compare(const Exponents& a, const Exponents& b) const
        -> std::strong_ordering {
        switch (order.kind) {
            case OrderKind::lex: return compare_lex(a, b);
            case OrderKind::grlex: {
                const auto d = degree_of(a) <=> degree_of(b);
                return d != 0 ? d : compare_lex(a, b);
            }
            case OrderKind::grevlex: return compare_grevlex(a, b);
            case OrderKind::elimination: break;
        }
        const std::span<const std::uint64_t> x{a};
        const std::span<const std::uint64_t> y{b};
        const auto k = std::min(order.block, x.size());
        const auto first = compare_grevlex(x.first(k), y.first(k));
        return first != 0 ? first : compare_grevlex(x.subspan(k), y.subspan(k));
    }
};

auto make_ring(const MonomialOrder& order) -> Result<Ring> {
    auto names = order.variables;
    std::ranges::sort(names);
    if (std::ranges::adjacent_find(names) != names.end() ||
        std::ranges::any_of(names, [](const std::string& s) { return s.empty(); })) {
        return make_error<Ring>(MathError::domain_error);
    }
    return Ring{order};
}

auto to_poly(const MvPoly& f, const Ring& ring) -> Result<Poly> {
    Poly out;
    out.reserve(f.terms().size());
    for (const auto& t : f.terms()) {
        Exponents e(ring.size(), 0);
        for (const auto& [name, power] : t.mon.powers) {
            const auto at = std::ranges::find(ring.order.variables, name);
            if (at == ring.order.variables.end()) {
                return make_error<Poly>(MathError::domain_error);
            }
            if (power > kMaxInputExponent) {
                return make_error<Poly>(MathError::overflow);
            }
            *std::next(e.begin(), std::distance(ring.order.variables.begin(), at)) += power;
        }
        out.push_back(Term{std::move(e), t.coeff});
    }
    std::ranges::sort(out, [&](const Term& a, const Term& b) {
        return ring.compare(a.exp, b.exp) < 0;
    });
    return out;
}

auto to_polys(const std::vector<MvPoly>& fs, const Ring& ring) -> Result<std::vector<Poly>> {
    std::vector<Poly> out;
    out.reserve(fs.size());
    for (const auto& f : fs) {
        auto p = to_poly(f, ring);
        if (!p) {
            return make_error<std::vector<Poly>>(p.error());
        }
        out.push_back(std::move(*p));
    }
    return out;
}

auto to_monomial(const Exponents& e, const Ring& ring) -> Monomial {
    Monomial m;
    for (const auto& [name, power] : std::views::zip(ring.order.variables, e)) {
        if (power > 0) {
            m.powers.emplace_back(name, static_cast<std::size_t>(power));
        }
    }
    std::ranges::sort(m.powers);
    return m;
}

auto to_mvpoly(const Poly& p, const Ring& ring) -> MvPoly {
    std::vector<MvTerm> terms;
    terms.reserve(p.size());
    for (const auto& t : p) {
        terms.push_back(MvTerm{to_monomial(t.exp, ring), t.coeff});
    }
    return MvPoly::from_terms(std::move(terms));
}

auto to_mvpolys(const std::vector<Poly>& ps, const Ring& ring) -> std::vector<MvPoly> {
    std::vector<MvPoly> out;
    out.reserve(ps.size());
    for (const auto& p : ps) {
        out.push_back(to_mvpoly(p, ring));
    }
    return out;
}

auto product_of(const Exponents& a, const Exponents& b) -> Exponents {
    Exponents out(a.size());
    std::ranges::transform(a, b, out.begin(), std::plus{});
    return out;
}
auto quotient_of(const Exponents& a, const Exponents& b) -> Exponents {
    Exponents out(a.size());
    std::ranges::transform(a, b, out.begin(), std::minus{});
    return out;
}
auto lcm_of(const Exponents& a, const Exponents& b) -> Exponents {
    Exponents out(a.size());
    std::ranges::transform(a, b, out.begin(),
                           [](std::uint64_t x, std::uint64_t y) { return std::max(x, y); });
    return out;
}
auto divides_exponents(const Exponents& d, const Exponents& m) -> bool {
    return std::ranges::equal(d, m, std::less_equal{});
}
auto coprime(const Exponents& a, const Exponents& b) -> bool {
    return std::ranges::all_of(std::views::zip(a, b), [](const auto& pair) {
        return std::get<0>(pair) == 0 || std::get<1>(pair) == 0;
    });
}

struct Budget {
    std::size_t left;

    auto spend(std::size_t amount) -> bool {
        if (amount >= left) {
            left = 0;
            return false;
        }
        left -= amount;
        return true;
    }
};

// p + c * x^m * q.
auto add_scaled(const Poly& p, const Poly& q, const BigRational& c, const Exponents& m,
                const Ring& ring, Budget& budget) -> Result<Poly> {
    if (!budget.spend(p.size() + q.size() + 1)) {
        return make_error<Poly>(MathError::not_converged);
    }
    Poly out;
    out.reserve(p.size() + q.size());
    auto a = p.begin();
    for (const auto& term : q) {
        Term t{product_of(term.exp, m), term.coeff.multiply(c)};
        while (a != p.end() && ring.compare(a->exp, t.exp) < 0) {
            out.push_back(*a++);
        }
        if (a != p.end() && a->exp == t.exp) {
            t.coeff = t.coeff.add(a->coeff);
            ++a;
        }
        if (!t.coeff.is_zero()) {
            out.push_back(std::move(t));
        }
    }
    out.insert(out.end(), a, p.end());
    return out;
}

// A basis element with its expression in the original generators (empty when not tracked).
struct Element {
    Poly poly;
    std::vector<Poly> cofactors;
};

auto scale(Poly& p, const BigRational& c) -> void {
    for (auto& t : p) {
        t.coeff = t.coeff.multiply(c);
    }
}

auto make_monic(Element& e) -> Result<bool> {
    const auto inverse = e.poly.back().coeff.reciprocal();
    if (!inverse) {
        return make_error<bool>(inverse.error());
    }
    scale(e.poly, *inverse);
    for (auto& h : e.cofactors) {
        scale(h, *inverse);
    }
    return true;
}

// target += c * x^m * source, componentwise.
auto add_scaled_all(std::vector<Poly>& target, const std::vector<Poly>& source,
                    const BigRational& c, const Exponents& m, const Ring& ring, Budget& budget)
    -> Result<bool> {
    for (auto&& [t, s] : std::views::zip(target, source)) {
        if (s.empty()) {
            continue;
        }
        auto sum = add_scaled(t, s, c, m, ring, budget);
        if (!sum) {
            return make_error<bool>(sum.error());
        }
        t = std::move(*sum);
    }
    return true;
}

// The full remainder of e.poly modulo `basis`, keeping e.poly_original - e.poly expressed in the
// cofactors: afterwards e.poly = sum e.cofactors[i] * generators[i] still holds up to the terms
// that are in the ideal. `skip` leaves one element out.
auto reduce(Element e, const std::vector<Element>& basis, const Ring& ring, Budget& budget,
            std::optional<std::size_t> skip = std::nullopt) -> Result<Element> {
    Poly remainder;  // collected from the leading term down
    while (!e.poly.empty()) {
        const Term lead = e.poly.back();
        bool reduced = false;
        for (std::size_t i = 0; i < basis.size(); ++i) {
            const Element& g = basis[i];
            if (skip == i || !divides_exponents(g.poly.back().exp, lead.exp)) {
                continue;
            }
            const auto ratio = lead.coeff.divide(g.poly.back().coeff);
            if (!ratio) {
                return make_error<Element>(ratio.error());
            }
            const auto c = ratio->negate();
            const auto m = quotient_of(lead.exp, g.poly.back().exp);
            auto next = add_scaled(e.poly, g.poly, c, m, ring, budget);
            if (!next) {
                return make_error<Element>(next.error());
            }
            e.poly = std::move(*next);
            if (auto ok = add_scaled_all(e.cofactors, g.cofactors, c, m, ring, budget); !ok) {
                return make_error<Element>(ok.error());
            }
            reduced = true;
            break;
        }
        if (!reduced) {
            if (!budget.spend(1)) {
                return make_error<Element>(MathError::not_converged);
            }
            remainder.push_back(lead);
            e.poly.pop_back();
        }
    }
    std::ranges::reverse(remainder);
    e.poly = std::move(remainder);
    return e;
}

auto s_element(const Element& f, const Element& g, const Ring& ring, Budget& budget)
    -> Result<Element> {
    const auto l = lcm_of(f.poly.back().exp, g.poly.back().exp);
    const auto a = f.poly.back().coeff.reciprocal();
    const auto b = g.poly.back().coeff.reciprocal();
    if (!a || !b) {
        return make_error<Element>(MathError::division_by_zero);
    }
    const auto mf = quotient_of(l, f.poly.back().exp);
    const auto mg = quotient_of(l, g.poly.back().exp);
    auto first = add_scaled({}, f.poly, *a, mf, ring, budget);
    if (!first) {
        return make_error<Element>(first.error());
    }
    auto both = add_scaled(*first, g.poly, b->negate(), mg, ring, budget);
    if (!both) {
        return make_error<Element>(both.error());
    }
    Element out{std::move(*both), std::vector<Poly>(f.cofactors.size())};
    auto ok = add_scaled_all(out.cofactors, f.cofactors, *a, mf, ring, budget);
    if (ok) {
        ok = add_scaled_all(out.cofactors, g.cofactors, b->negate(), mg, ring, budget);
    }
    if (!ok) {
        return make_error<Element>(ok.error());
    }
    return out;
}

// Buchberger's algorithm: normal selection, the coprime and chain criteria, then reduction.
auto buchberger(const std::vector<Poly>& generators, const Ring& ring, Budget& budget, bool track)
    -> Result<std::vector<Element>> {
    using Basis = std::vector<Element>;
    struct Pair {
        std::size_t i;
        std::size_t j;
        Exponents lcm;
    };
    Basis basis;
    std::vector<Pair> pairs;
    std::set<std::pair<std::size_t, std::size_t>> pending;
    const auto insert = [&](Element e) -> Result<bool> {
        if (auto ok = make_monic(e); !ok) {
            return ok;
        }
        const auto n = basis.size();
        for (std::size_t i = 0; i < n; ++i) {
            pairs.push_back(Pair{i, n, lcm_of(basis[i].poly.back().exp, e.poly.back().exp)});
            pending.emplace(i, n);
        }
        basis.push_back(std::move(e));
        return true;
    };

    for (std::size_t i = 0; i < generators.size(); ++i) {
        if (generators[i].empty()) {
            continue;
        }
        Element e{generators[i], {}};
        if (track) {
            e.cofactors.resize(generators.size());
            e.cofactors[i] = Poly{Term{Exponents(ring.size(), 0), BigRational::from_int(1)}};
        }
        if (auto ok = insert(std::move(e)); !ok) {
            return make_error<Basis>(ok.error());
        }
    }

    while (!pairs.empty()) {
        const auto next = std::ranges::min_element(pairs, [&](const Pair& a, const Pair& b) {
            return ring.compare(a.lcm, b.lcm) < 0;
        });
        const Pair pair = std::move(*next);
        pairs.erase(next);
        pending.erase({pair.i, pair.j});
        if (!budget.spend(basis.size() + 1)) {
            return make_error<Basis>(MathError::not_converged);
        }
        if (coprime(basis[pair.i].poly.back().exp, basis[pair.j].poly.back().exp)) {
            continue;
        }
        bool chain = false;
        for (std::size_t k = 0; k < basis.size() && !chain; ++k) {
            chain = k != pair.i && k != pair.j &&
                    divides_exponents(basis[k].poly.back().exp, pair.lcm) &&
                    !pending.contains(std::minmax(pair.i, k)) &&
                    !pending.contains(std::minmax(pair.j, k));
        }
        if (chain) {
            continue;
        }
        auto s = s_element(basis[pair.i], basis[pair.j], ring, budget);
        if (!s) {
            return make_error<Basis>(s.error());
        }
        auto r = reduce(std::move(*s), basis, ring, budget);
        if (!r) {
            return make_error<Basis>(r.error());
        }
        if (!r->poly.empty()) {
            if (auto ok = insert(std::move(*r)); !ok) {
                return make_error<Basis>(ok.error());
            }
        }
    }

    // Keep the elements whose leading monomial no other one divides, then reduce the tails.
    std::ranges::sort(basis, [&](const Element& a, const Element& b) {
        return ring.compare(a.poly.back().exp, b.poly.back().exp) < 0;
    });
    Basis minimal;
    for (auto& e : basis) {
        if (std::ranges::none_of(minimal, [&](const Element& m) {
                return divides_exponents(m.poly.back().exp, e.poly.back().exp);
            })) {
            minimal.push_back(std::move(e));
        }
    }
    for (std::size_t i = 0; i < minimal.size(); ++i) {
        auto r = reduce(minimal[i], minimal, ring, budget, i);
        if (!r) {
            return make_error<Basis>(r.error());
        }
        minimal[i] = std::move(*r);
    }
    std::ranges::reverse(minimal);
    return minimal;
}

auto polys_of(std::vector<Element> basis) -> std::vector<Poly> {
    std::vector<Poly> out;
    out.reserve(basis.size());
    for (auto& e : basis) {
        out.push_back(std::move(e.poly));
    }
    return out;
}

auto basis_in(const std::vector<MvPoly>& generators, const Ring& ring, Budget& budget)
    -> Result<std::vector<Element>> {
    auto input = to_polys(generators, ring);
    if (!input) {
        return make_error<std::vector<Element>>(input.error());
    }
    return buchberger(*input, ring, budget, false);
}

// A variable name that no ring variable has.
auto fresh(const std::vector<std::string>& used) -> std::string {
    std::string name = "_t";
    while (std::ranges::contains(used, name)) {
        name += '_';
    }
    return name;
}

// The reduced basis, in `order`, of the elements free of `eliminated`.
auto eliminate_into(const std::vector<MvPoly>& generators,
                    const std::vector<std::string>& eliminated, const MonomialOrder& order,
                    Budget& budget) -> Result<std::vector<MvPoly>> {
    using Out = std::vector<MvPoly>;
    const auto block = make_ring(MonomialOrder::elimination(eliminated, order.variables));
    const auto target = make_ring(order);
    if (!block || !target) {
        return make_error<Out>(MathError::domain_error);
    }
    auto basis = basis_in(generators, *block, budget);
    if (!basis) {
        return make_error<Out>(basis.error());
    }
    Out kept;
    for (const auto& e : *basis) {
        const std::span<const std::uint64_t> lead{e.poly.back().exp};
        if (degree_of(lead.first(eliminated.size())) == 0) {
            kept.push_back(to_mvpoly(e.poly, *block));
        }
    }
    auto again = basis_in(kept, *target, budget);
    if (!again) {
        return make_error<Out>(again.error());
    }
    return to_mvpolys(polys_of(std::move(*again)), *target);
}

auto intersect(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
               const MonomialOrder& order, Budget& budget) -> Result<std::vector<MvPoly>> {
    const auto name = fresh(order.variables);
    const auto t = MvPoly::variable(name);
    std::vector<MvPoly> mixed;
    for (const auto& f : a) {
        mixed.push_back(t * f);
    }
    for (const auto& g : b) {
        mixed.push_back((MvPoly::one() - t) * g);
    }
    return eliminate_into(mixed, {name}, order, budget);
}

// a : g.
auto quotient_by(const std::vector<MvPoly>& a, const MvPoly& g, const MonomialOrder& order,
                 Budget& budget) -> Result<std::vector<MvPoly>> {
    using Out = std::vector<MvPoly>;
    if (g.is_zero()) {
        return Out{MvPoly::one()};
    }
    auto common = intersect(a, {g}, order, budget);
    if (!common) {
        return common;
    }
    for (auto& f : *common) {
        auto q = exact_divide(f, g);
        if (!q) {
            return make_error<Out>(q.error());
        }
        f = std::move(*q);
    }
    return common;
}

auto saturate_by(const std::vector<MvPoly>& a, const MvPoly& g, const MonomialOrder& order,
                 Budget& budget) -> Result<std::vector<MvPoly>> {
    const auto name = fresh(order.variables);
    auto extended = a;
    extended.push_back(MvPoly::one() - MvPoly::variable(name) * g);
    return eliminate_into(extended, {name}, order, budget);
}

// The intersection over the generators of b of `step(a, g)`, as a reduced basis.
template <class Step>
auto over_generators(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                     const MonomialOrder& order, Budget& budget, const Step& step)
    -> Result<std::vector<MvPoly>> {
    const auto ring = make_ring(order);
    if (!ring) {
        return make_error<std::vector<MvPoly>>(ring.error());
    }
    // Reject foreign variables even when b is empty.
    if (const auto check = to_polys(a, *ring); !check) {
        return make_error<std::vector<MvPoly>>(check.error());
    }
    if (const auto check = to_polys(b, *ring); !check) {
        return make_error<std::vector<MvPoly>>(check.error());
    }
    std::vector<MvPoly> result{MvPoly::one()};
    for (const auto& g : b) {
        auto part = step(a, g, order, budget);
        if (!part) {
            return part;
        }
        auto both = intersect(result, *part, order, budget);
        if (!both) {
            return both;
        }
        result = std::move(*both);
    }
    return result;
}

// --- Zero-dimensional ideals ----------------------------------------------------------------

auto zero_dimensional(const std::vector<Element>& basis, const Ring& ring) -> bool {
    if (basis.size() == 1 && degree_of(basis.front().poly.back().exp) == 0) {
        return true;
    }
    for (std::size_t v = 0; v < ring.size(); ++v) {
        const bool pure = std::ranges::any_of(basis, [&](const Element& e) {
            const auto& lead = e.poly.back().exp;
            return lead[v] == degree_of(lead);
        });
        if (!pure) {
            return false;
        }
    }
    return true;
}

// The monomials no leading monomial divides, increasing. The ideal must be zero-dimensional.
auto standard_monomials(const std::vector<Element>& basis, const Ring& ring, Budget& budget)
    -> Result<std::vector<Exponents>> {
    using Out = std::vector<Exponents>;
    const auto standard = [&](const Exponents& m) {
        return std::ranges::none_of(basis, [&](const Element& e) {
            return divides_exponents(e.poly.back().exp, m);
        });
    };
    Out found;
    std::set<Exponents> seen;
    Out queue{Exponents(ring.size(), 0)};
    while (!queue.empty()) {
        const Exponents m = std::move(queue.back());
        queue.pop_back();
        if (!standard(m) || !seen.insert(m).second) {
            continue;
        }
        if (!budget.spend(basis.size() * ring.size() + 1)) {
            return make_error<Out>(MathError::not_converged);
        }
        found.push_back(m);
        for (std::size_t v = 0; v < ring.size(); ++v) {
            auto up = m;
            ++up[v];
            queue.push_back(std::move(up));
        }
    }
    std::ranges::sort(found, [&](const Exponents& a, const Exponents& b) {
        return ring.compare(a, b) < 0;
    });
    return found;
}

struct Quotient {
    Ring ring;
    std::vector<Element> basis;
    std::vector<Exponents> monomials;
};

auto quotient_ring(const std::vector<MvPoly>& generators, const std::vector<std::string>& ring,
                   Budget& budget) -> Result<Quotient> {
    const auto r = make_ring(MonomialOrder::grevlex(ring));
    if (!r) {
        return make_error<Quotient>(r.error());
    }
    auto basis = basis_in(generators, *r, budget);
    if (!basis) {
        return make_error<Quotient>(basis.error());
    }
    if (!zero_dimensional(*basis, *r)) {
        return make_error<Quotient>(MathError::domain_error);
    }
    auto monomials = standard_monomials(*basis, *r, budget);
    if (!monomials) {
        return make_error<Quotient>(monomials.error());
    }
    return Quotient{*r, std::move(*basis), std::move(*monomials)};
}

// The monic polynomial of least degree in variable v that lies in the ideal.
auto minimal_polynomial(const Quotient& q, std::size_t v, Budget& budget)
    -> Result<BigRationalPoly> {
    struct Row {
        Poly value;
        std::vector<BigRational> powers;  // value = sum powers[k] x^k modulo the ideal
    };
    const Exponents one(q.ring.size(), 0);
    Exponents x = one;
    x[v] = 1;
    std::vector<Row> rows;
    Element power{{Term{one, BigRational::from_int(1)}}, {}};
    for (std::size_t degree = 0; degree <= q.monomials.size(); ++degree) {
        auto normal = reduce(power, q.basis, q.ring, budget);
        if (!normal) {
            return make_error<BigRationalPoly>(normal.error());
        }
        std::vector<BigRational> powers(degree + 1);
        powers.back() = BigRational::from_int(1);
        Poly value = normal->poly;
        while (!value.empty()) {
            const auto row = std::ranges::find_if(rows, [&](const Row& r) {
                return r.value.back().exp == value.back().exp;
            });
            if (row == rows.end()) {
                break;
            }
            const auto ratio = value.back().coeff.divide(row->value.back().coeff);
            if (!ratio) {
                return make_error<BigRationalPoly>(ratio.error());
            }
            const auto c = ratio->negate();
            auto next = add_scaled(value, row->value, c, one, q.ring, budget);
            if (!next) {
                return make_error<BigRationalPoly>(next.error());
            }
            value = std::move(*next);
            for (auto&& [mine, theirs] :
                 std::views::zip(std::span{powers}.first(row->powers.size()), row->powers)) {
                mine = mine.add(theirs.multiply(c));
            }
        }
        if (value.empty()) {
            return BigRationalPoly::from_coeffs(std::move(powers));
        }
        rows.push_back(Row{std::move(value), std::move(powers)});
        auto times_x = add_scaled({}, normal->poly, BigRational::from_int(1), x, q.ring, budget);
        if (!times_x) {
            return make_error<BigRationalPoly>(times_x.error());
        }
        power.poly = std::move(*times_x);
    }
    return make_error<BigRationalPoly>(MathError::domain_error);
}

auto floor_of(const BigRational& r) -> Result<BigInt> {
    auto parts = r.numerator().divmod(r.denominator());
    if (!parts) {
        return make_error<BigInt>(parts.error());
    }
    // divmod truncates toward zero.
    return parts->second.is_negative() ? parts->first - BigInt::from_u64(1) : parts->first;
}

// The distinct rational roots of the square-free p. A rational root of an integer polynomial with leading
// coefficient L is k / L, so an isolating interval narrower than 1 / L holds one candidate.
auto rational_roots_of(const BigRationalPoly& p) -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    if (p.degree() < 1) {
        return Out{};
    }
    BigInt lead = BigInt::from_u64(1);
    for (const auto& c : p.coefficients()) {
        const auto part = lead.divide(BigInt::gcd(lead, c.denominator()));
        if (!part) {
            return make_error<Out>(part.error());
        }
        lead = *part * c.denominator();
    }
    const auto scaled = p.scale(BigRational::from_bigint(lead));
    BigInt content;
    for (const auto& c : scaled.coefficients()) {
        content = BigInt::gcd(content, c.numerator().abs());
    }
    const auto l = scaled.leading_coefficient().numerator().abs().divide(content);
    if (!l) {
        return make_error<Out>(l.error());
    }
    const auto width = BigRational::make(BigInt::from_u64(1), *l * BigInt::from_u64(2));
    const auto half = *BigRational::from_int(1).divide(BigRational::from_int(2));
    const auto intervals = isolate_real_roots(p);
    if (!width || !intervals) {
        return make_error<Out>(!width ? width.error() : intervals.error());
    }
    Out out;
    for (const auto& interval : *intervals) {
        // p is square-free, so it keeps the sign of p(hi) from the root to hi: bisect on the
        // sign alone, which is far cheaper than counting with the Sturm sequence again.
        BigRational lo = interval.lo;
        BigRational hi = interval.hi;
        const auto at_hi = p.evaluate(hi);
        if (!at_hi) {
            return make_error<Out>(at_hi.error());
        }
        if (at_hi->is_zero()) {
            out.push_back(std::move(hi));
            continue;
        }
        std::optional<BigRational> root;
        while (!root && *width < hi.subtract(lo)) {
            const auto middle = lo.add(hi).multiply(half);
            const auto value = p.evaluate(middle);
            if (!value) {
                return make_error<Out>(value.error());
            }
            if (value->is_zero()) {
                root = middle;
            } else if (value->sign() == at_hi->sign()) {
                hi = middle;
            } else {
                lo = middle;
            }
        }
        if (!root) {
            const auto k = floor_of(hi.multiply(BigRational::from_bigint(*l)));
            if (!k) {
                return make_error<Out>(k.error());
            }
            const auto candidate = BigRational::make(*k, *l);
            if (!candidate) {
                return make_error<Out>(candidate.error());
            }
            const auto value = p.evaluate(*candidate);
            if (!value) {
                return make_error<Out>(value.error());
            }
            if (value->is_zero() && lo < *candidate) {
                root = *candidate;
            }
        }
        if (root) {
            out.push_back(std::move(*root));
        }
    }
    return out;
}

auto as_mvpoly(const BigRationalPoly& p, const std::string& variable) -> MvPoly {
    MvPoly out;
    std::size_t degree = 0;
    for (const auto& c : p.coefficients()) {
        out = out + MvPoly::variable(variable, degree++).scalar_mul(c);
    }
    return out;
}

}  // namespace

auto MonomialOrder::lex(std::vector<std::string> variables) -> MonomialOrder {
    return {OrderKind::lex, std::move(variables), 0};
}
auto MonomialOrder::grlex(std::vector<std::string> variables) -> MonomialOrder {
    return {OrderKind::grlex, std::move(variables), 0};
}
auto MonomialOrder::grevlex(std::vector<std::string> variables) -> MonomialOrder {
    return {OrderKind::grevlex, std::move(variables), 0};
}
auto MonomialOrder::elimination(std::vector<std::string> eliminated,
                                const std::vector<std::string>& kept) -> MonomialOrder {
    const auto block = eliminated.size();
    eliminated.insert(eliminated.end(), kept.begin(), kept.end());
    return {OrderKind::elimination, std::move(eliminated), block};
}

auto leading_term(const MvPoly& f, const MonomialOrder& order) -> Result<MvTerm> {
    const auto ring = make_ring(order);
    if (!ring) {
        return make_error<MvTerm>(ring.error());
    }
    const auto p = to_poly(f, *ring);
    if (!p || p->empty()) {
        return make_error<MvTerm>(!p ? p.error() : MathError::domain_error);
    }
    return MvTerm{to_monomial(p->back().exp, *ring), p->back().coeff};
}

auto divide(const MvPoly& f, const std::vector<MvPoly>& divisors, const MonomialOrder& order,
            Limits limits) -> Result<Division> {
    const auto ring = make_ring(order);
    if (!ring) {
        return make_error<Division>(ring.error());
    }
    auto dividend = to_poly(f, *ring);
    auto input = to_polys(divisors, *ring);
    if (!dividend || !input) {
        return make_error<Division>(!dividend ? dividend.error() : input.error());
    }
    std::vector<Element> basis;
    for (std::size_t i = 0; i < input->size(); ++i) {
        if ((*input)[i].empty()) {
            return make_error<Division>(MathError::division_by_zero);
        }
        // The cofactor of divisor i is minus one, so that reduction collects the quotients.
        Element e{std::move((*input)[i]), std::vector<Poly>(input->size())};
        e.cofactors[i] = Poly{Term{Exponents(ring->size(), 0), BigRational::from_int(-1)}};
        basis.push_back(std::move(e));
    }
    Budget budget{limits.max_work};
    auto r = reduce(Element{std::move(*dividend), std::vector<Poly>(basis.size())}, basis, *ring,
                    budget);
    if (!r) {
        return make_error<Division>(r.error());
    }
    return Division{to_mvpolys(r->cofactors, *ring), to_mvpoly(r->poly, *ring)};
}

auto s_polynomial(const MvPoly& f, const MvPoly& g, const MonomialOrder& order) -> Result<MvPoly> {
    const auto ring = make_ring(order);
    if (!ring) {
        return make_error<MvPoly>(ring.error());
    }
    auto a = to_poly(f, *ring);
    auto b = to_poly(g, *ring);
    if (!a || !b) {
        return make_error<MvPoly>(!a ? a.error() : b.error());
    }
    if (a->empty() || b->empty()) {
        return make_error<MvPoly>(MathError::domain_error);
    }
    Budget budget{Limits{}.max_work};
    auto s = s_element(Element{std::move(*a), {}}, Element{std::move(*b), {}}, *ring, budget);
    if (!s) {
        return make_error<MvPoly>(s.error());
    }
    return to_mvpoly(s->poly, *ring);
}

auto groebner_basis(const std::vector<MvPoly>& generators, const MonomialOrder& order,
                    Limits limits) -> Result<std::vector<MvPoly>> {
    const auto ring = make_ring(order);
    if (!ring) {
        return make_error<std::vector<MvPoly>>(ring.error());
    }
    Budget budget{limits.max_work};
    auto basis = basis_in(generators, *ring, budget);
    if (!basis) {
        return make_error<std::vector<MvPoly>>(basis.error());
    }
    return to_mvpolys(polys_of(std::move(*basis)), *ring);
}

auto ideal_member(const MvPoly& f, const std::vector<MvPoly>& generators,
                  const MonomialOrder& order, Limits limits) -> Result<bool> {
    const auto ring = make_ring(order);
    if (!ring) {
        return make_error<bool>(ring.error());
    }
    auto p = to_poly(f, *ring);
    if (!p) {
        return make_error<bool>(p.error());
    }
    Budget budget{limits.max_work};
    const auto basis = basis_in(generators, *ring, budget);
    if (!basis) {
        return make_error<bool>(basis.error());
    }
    const auto r = reduce(Element{std::move(*p), {}}, *basis, *ring, budget);
    if (!r) {
        return make_error<bool>(r.error());
    }
    return r->poly.empty();
}

auto membership_certificate(const MvPoly& f, const std::vector<MvPoly>& generators,
                            const MonomialOrder& order, Limits limits)
    -> Result<std::optional<std::vector<MvPoly>>> {
    using Out = std::optional<std::vector<MvPoly>>;
    const auto ring = make_ring(order);
    if (!ring) {
        return make_error<Out>(ring.error());
    }
    auto p = to_poly(f, *ring);
    auto input = to_polys(generators, *ring);
    if (!p || !input) {
        return make_error<Out>(!p ? p.error() : input.error());
    }
    Budget budget{limits.max_work};
    const auto basis = buchberger(*input, *ring, budget, true);
    if (!basis) {
        return make_error<Out>(basis.error());
    }
    // Reduction subtracts multiples of the cofactors, so the certificate is their negation.
    auto r = reduce(Element{std::move(*p), std::vector<Poly>(generators.size())}, *basis, *ring,
                    budget);
    if (!r) {
        return make_error<Out>(r.error());
    }
    if (!r->poly.empty()) {
        return Out{};
    }
    for (auto& h : r->cofactors) {
        scale(h, BigRational::from_int(-1));
    }
    return Out{to_mvpolys(r->cofactors, *ring)};
}

auto ideal_equal(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                 const MonomialOrder& order, Limits limits) -> Result<bool> {
    const auto first = groebner_basis(a, order, limits);
    const auto second = groebner_basis(b, order, limits);
    if (!first || !second) {
        return make_error<bool>(!first ? first.error() : second.error());
    }
    return *first == *second;
}

auto eliminate(const std::vector<MvPoly>& generators, const std::vector<std::string>& eliminated,
               const std::vector<std::string>& kept, Limits limits)
    -> Result<std::vector<MvPoly>> {
    Budget budget{limits.max_work};
    return eliminate_into(generators, eliminated, MonomialOrder::grevlex(kept), budget);
}

auto ideal_sum(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
               const MonomialOrder& order, Limits limits) -> Result<std::vector<MvPoly>> {
    auto both = a;
    both.insert(both.end(), b.begin(), b.end());
    return groebner_basis(both, order, limits);
}

auto ideal_product(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                   const MonomialOrder& order, Limits limits) -> Result<std::vector<MvPoly>> {
    std::vector<MvPoly> products;
    for (const auto& f : a) {
        for (const auto& g : b) {
            products.push_back(f * g);
        }
    }
    // With one side empty the products would not show a foreign variable in the other.
    const auto ring = make_ring(order);
    if (!ring || !to_polys(a, *ring) || !to_polys(b, *ring)) {
        return make_error<std::vector<MvPoly>>(MathError::domain_error);
    }
    return groebner_basis(products, order, limits);
}

auto ideal_intersection(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                        const MonomialOrder& order, Limits limits) -> Result<std::vector<MvPoly>> {
    Budget budget{limits.max_work};
    return intersect(a, b, order, budget);
}

auto ideal_quotient(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                    const MonomialOrder& order, Limits limits) -> Result<std::vector<MvPoly>> {
    Budget budget{limits.max_work};
    return over_generators(a, b, order, budget, quotient_by);
}

auto saturation(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                const MonomialOrder& order, Limits limits) -> Result<std::vector<MvPoly>> {
    Budget budget{limits.max_work};
    return over_generators(a, b, order, budget, saturate_by);
}

auto radical_member(const MvPoly& f, const std::vector<MvPoly>& generators,
                    const std::vector<std::string>& ring, Limits limits) -> Result<bool> {
    const auto r = make_ring(MonomialOrder::grevlex(ring));
    if (!r || !to_poly(f, *r) || !to_polys(generators, *r)) {
        return make_error<bool>(MathError::domain_error);
    }
    const auto name = fresh(ring);
    auto extended = generators;
    extended.push_back(MvPoly::one() - MvPoly::variable(name) * f);
    auto variables = ring;
    variables.push_back(name);
    const auto basis = groebner_basis(extended, MonomialOrder::grevlex(variables), limits);
    if (!basis) {
        return make_error<bool>(basis.error());
    }
    return basis->size() == 1 && basis->front() == MvPoly::one();
}

auto ideal_dimension(const std::vector<MvPoly>& generators, const std::vector<std::string>& ring,
                     Limits limits) -> Result<std::int64_t> {
    const auto r = make_ring(MonomialOrder::grevlex(ring));
    if (!r) {
        return make_error<std::int64_t>(r.error());
    }
    if (ring.size() > 20) {
        return make_error<std::int64_t>(MathError::not_implemented);
    }
    Budget budget{limits.max_work};
    const auto basis = basis_in(generators, *r, budget);
    if (!basis) {
        return make_error<std::int64_t>(basis.error());
    }
    // The largest set of variables that contains the support of no leading monomial.
    std::vector<std::uint32_t> supports;
    for (const auto& e : *basis) {
        std::uint32_t support = 0;
        std::uint32_t bit = 1;
        for (const auto power : e.poly.back().exp) {
            support |= power > 0 ? bit : 0U;
            bit <<= 1U;
        }
        supports.push_back(support);
    }
    std::int64_t best = -1;
    for (std::uint32_t set = 0; set < (std::uint32_t{1} << ring.size()); ++set) {
        if (std::popcount(set) > best &&
            std::ranges::none_of(supports,
                                 [&](std::uint32_t s) { return (s & set) == s; })) {
            best = std::popcount(set);
        }
    }
    return best;
}

auto quotient_basis(const std::vector<MvPoly>& generators, const std::vector<std::string>& ring,
                    Limits limits) -> Result<std::vector<MvPoly>> {
    Budget budget{limits.max_work};
    const auto q = quotient_ring(generators, ring, budget);
    if (!q) {
        return make_error<std::vector<MvPoly>>(q.error());
    }
    std::vector<MvPoly> out;
    for (const auto& m : q->monomials) {
        out.push_back(to_mvpoly(Poly{Term{m, BigRational::from_int(1)}}, q->ring));
    }
    return out;
}

auto multiplication_matrix(const std::string& variable, const std::vector<MvPoly>& generators,
                           const std::vector<std::string>& ring, Limits limits)
    -> Result<BigMatrix> {
    const auto at = std::ranges::find(ring, variable);
    if (at == ring.end()) {
        return make_error<BigMatrix>(MathError::domain_error);
    }
    Budget budget{limits.max_work};
    const auto q = quotient_ring(generators, ring, budget);
    if (!q) {
        return make_error<BigMatrix>(q.error());
    }
    const auto n = q->monomials.size();
    if (n == 0) {
        return BigMatrix{};
    }
    if (!budget.spend(n * n)) {
        return make_error<BigMatrix>(MathError::not_converged);
    }
    Exponents x(ring.size(), 0);
    x[static_cast<std::size_t>(std::distance(ring.begin(), at))] = 1;
    std::vector<std::vector<BigRational>> rows(n, std::vector<BigRational>(n));
    std::size_t column = 0;
    for (const auto& m : q->monomials) {
        const auto image = reduce(Element{{Term{product_of(m, x), BigRational::from_int(1)}}, {}},
                                  q->basis, q->ring, budget);
        if (!image) {
            return make_error<BigMatrix>(image.error());
        }
        auto row = rows.begin();
        auto term = image->poly.begin();
        for (const auto& b : q->monomials) {
            if (term != image->poly.end() && term->exp == b) {
                (*row)[column] = (term++)->coeff;
            }
            ++row;
        }
        ++column;
    }
    return BigMatrix::from_rows(std::move(rows));
}

auto solve_system(const std::vector<MvPoly>& generators, const std::vector<std::string>& ring,
                  Limits limits) -> Result<ZeroDimensionalSolutions> {
    using Out = ZeroDimensionalSolutions;
    Budget budget{limits.max_work};
    const auto q = quotient_ring(generators, ring, budget);
    if (!q) {
        return make_error<Out>(q.error());
    }
    Out out;
    out.with_multiplicity = q->monomials.size();
    if (q->monomials.empty()) {
        out.eliminants.assign(ring.size(),
                              BigRationalPoly::constant(BigRational::from_int(1)));
        return out;
    }
    std::vector<std::vector<BigRational>> roots;
    // Adding the square-free part of every eliminant gives the radical (Seidenberg), whose
    // quotient dimension is the number of distinct solutions.
    auto radical = generators;
    for (std::size_t v = 0; v < ring.size(); ++v) {
        auto p = minimal_polynomial(*q, v, budget);
        if (!p) {
            return make_error<Out>(p.error());
        }
        const auto common = p->gcd(p->derivative());
        if (!common) {
            return make_error<Out>(common.error());
        }
        const auto square_free = p->divide(*common);
        if (!square_free) {
            return make_error<Out>(square_free.error());
        }
        radical.push_back(as_mvpoly(square_free->quotient, ring[v]));
        auto found = rational_roots_of(square_free->quotient);
        if (!found) {
            return make_error<Out>(found.error());
        }
        roots.push_back(std::move(*found));
        out.eliminants.push_back(std::move(*p));
    }
    const auto reduced = quotient_ring(radical, ring, budget);
    if (!reduced) {
        return make_error<Out>(reduced.error());
    }
    out.distinct = reduced->monomials.size();

    // Try the combinations of rational coordinates, one variable at a time.
    std::vector<std::unordered_map<std::string, BigRational>> partial(1);
    for (std::size_t v = 0; v < ring.size(); ++v) {
        decltype(partial) longer;
        for (const auto& point : partial) {
            for (const auto& value : roots[v]) {
                if (!budget.spend(generators.size() + 1)) {
                    return make_error<Out>(MathError::not_converged);
                }
                auto next = point;
                next.emplace(ring[v], value);
                const bool fails = std::ranges::any_of(generators, [&](const MvPoly& g) {
                    const auto at = g.evaluate(next);  // an error: not all variables are set yet
                    return at && !at->is_zero();
                });
                if (!fails) {
                    longer.push_back(std::move(next));
                }
            }
        }
        partial = std::move(longer);
    }
    for (const auto& point : partial) {
        std::vector<BigRational> coordinates;
        for (const auto& name : ring) {
            coordinates.push_back(point.at(name));
        }
        out.rational_points.push_back(std::move(coordinates));
    }
    std::ranges::sort(out.rational_points);
    return out;
}

auto implicitize(const std::vector<MvPoly>& numerators, const std::vector<MvPoly>& denominators,
                 const std::vector<std::string>& parameters,
                 const std::vector<std::string>& coordinates, Limits limits)
    -> Result<std::vector<MvPoly>> {
    using Out = std::vector<MvPoly>;
    const auto parameter_ring = make_ring(MonomialOrder::grevlex(parameters));
    if (!parameter_ring || numerators.size() != coordinates.size() ||
        denominators.size() != coordinates.size() ||
        std::ranges::any_of(coordinates, [&](const std::string& c) {
            return std::ranges::contains(parameters, c);
        }) ||
        !to_polys(numerators, *parameter_ring) || !to_polys(denominators, *parameter_ring)) {
        return make_error<Out>(MathError::domain_error);
    }
    auto used = parameters;
    used.insert(used.end(), coordinates.begin(), coordinates.end());
    const auto name = fresh(used);
    std::vector<MvPoly> system;
    MvPoly all = MvPoly::one();
    for (std::size_t i = 0; i < coordinates.size(); ++i) {
        if (denominators[i].is_zero()) {
            return make_error<Out>(MathError::division_by_zero);
        }
        system.push_back(denominators[i] * MvPoly::variable(coordinates[i]) - numerators[i]);
        all = all * denominators[i];
    }
    system.push_back(MvPoly::one() - MvPoly::variable(name) * all);
    auto eliminated = parameters;
    eliminated.push_back(name);
    Budget budget{limits.max_work};
    return eliminate_into(system, eliminated, MonomialOrder::grevlex(coordinates), budget);
}

}  // namespace nimblecas
