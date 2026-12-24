// Implementation of nimblecas.groebner.
// @author Olumuyiwa Oluwasanmi

module nimblecas.groebner;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.mvpoly;
import nimblecas.roots.real_roots;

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
    return try_transform(fs, [&](const MvPoly& f) { return to_poly(f, ring); });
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

auto make_monic(Element& e) -> Result<void> {
    return e.poly.back().coeff.reciprocal().transform([&](const BigRational& inverse) {
        scale(e.poly, inverse);
        for (auto& h : e.cofactors) {
            scale(h, inverse);
        }
    });
}

// target += c * x^m * source, componentwise.
auto add_scaled_all(std::vector<Poly>& target, const std::vector<Poly>& source,
                    const BigRational& c, const Exponents& m, const Ring& ring, Budget& budget)
    -> Result<void> {
    return try_for_each(std::views::zip(target, source), [&](const auto& pair) {
        auto& [t, s] = pair;
        return s.empty() ? Result<void>{} : add_scaled(t, s, c, m, ring, budget).transform(assign_to(t));
    });
}

// The full remainder of e.poly modulo `basis`, keeping e.poly_original - e.poly expressed in the
// cofactors: afterwards e.poly = sum e.cofactors[i] * generators[i] still holds up to the terms
// that are in the ideal. `skip` leaves one element out.
auto reduce(Element e, const std::vector<Element>& basis, const Ring& ring, Budget& budget,
            std::optional<std::size_t> skip = std::nullopt) -> Result<Element> {
    // The first element whose leading monomial divides this one.
    const auto divisor_of = [&](const Exponents& m) {
        auto at = basis.begin();
        for (std::size_t i = 0; at != basis.end() && (skip == i || !divides_exponents(at->poly.back().exp, m)); ++i) {
            ++at;
        }
        return at;
    };
    Poly remainder;  // collected from the leading term down
    const auto step = [&](Element now) -> Result<Element> {
        Term& lead = now.poly.back();
        const auto g = divisor_of(lead.exp);
        if (g == basis.end()) {
            if (!budget.spend(1)) {
                return make_error<Element>(MathError::not_converged);
            }
            remainder.push_back(std::move(lead));
            now.poly.pop_back();
            return now;
        }
        const Term& top = g->poly.back();
        return lead.coeff.divide(top.coeff).and_then([&](const BigRational& ratio) {
            const auto c = ratio.negate();
            const auto m = quotient_of(lead.exp, top.exp);
            return add_scaled(now.poly, g->poly, c, m, ring, budget)
                .transform(assign_to(now.poly))
                .and_then([&] { return add_scaled_all(now.cofactors, g->cofactors, c, m, ring, budget); })
                .transform([&] { return std::move(now); });
        });
    };
    return try_while(std::move(e), [](const Element& now) { return !now.poly.empty(); }, step).transform([&](Element done) {
        std::ranges::reverse(remainder);
        done.poly = std::move(remainder);
        return done;
    });
}

auto s_element(const Element& f, const Element& g, const Ring& ring, Budget& budget)
    -> Result<Element> {
    const Term& lead_f = f.poly.back();
    const Term& lead_g = g.poly.back();
    const auto l = lcm_of(lead_f.exp, lead_g.exp);
    const auto mf = quotient_of(l, lead_f.exp);
    const auto mg = quotient_of(l, lead_g.exp);
    Element out{{}, std::vector<Poly>(f.cofactors.size())};
    // out += c x^m h
    const auto add = [&](const Element& h, const BigRational& c, const Exponents& m) {
        return add_scaled(out.poly, h.poly, c, m, ring, budget).transform(assign_to(out.poly)).and_then([&] { return add_scaled_all(out.cofactors, h.cofactors, c, m, ring, budget); });
    };
    return zip_results(lead_f.coeff.reciprocal(), lead_g.coeff.reciprocal())
        .and_then(unpacked([&](const BigRational& a, const BigRational& b) { return add(f, a, mf).and_then([&] { return add(g, b.negate(), mg); }); }))
        .transform([&] { return std::move(out); });
}

using Basis = std::vector<Element>;

// The state of Buchberger's algorithm: normal selection, the coprime and the chain criterion.
class Completion {
public:
    Completion(const Ring& ring, Budget& budget) : ring_(ring), budget_(budget) {}

    auto insert(Element e) -> Result<void> {
        return make_monic(e).transform([&] {
            const auto n = basis_.size();
            for (std::size_t i = 0; const Element& other : basis_) {
                pairs_.push_back(Pair{i, n, lcm_of(other.poly.back().exp, e.poly.back().exp)});
                pending_.emplace(i++, n);
            }
            basis_.push_back(std::move(e));
        });
    }
    // Treats all pairs, those that arise on the way included.
    auto run() -> Result<void> {
        return try_while(true, [&](bool) { return !pairs_.empty(); }, [&](bool) { return treat(take()).transform([] { return true; }); }).transform([](bool) {});
    }
    [[nodiscard]] auto basis() -> Basis { return std::move(basis_); }

private:
    struct Pair {
        std::size_t i;
        std::size_t j;
        Exponents lcm;
    };

    // The pair with the least lcm.
    auto take() -> Pair {
        const auto next = std::ranges::min_element(pairs_, [&](const Pair& a, const Pair& b) { return ring_.compare(a.lcm, b.lcm) < 0; });
        Pair pair = std::move(*next);
        pairs_.erase(next);
        pending_.erase({pair.i, pair.j});
        return pair;
    }
    // Whether the S-polynomial is known to reduce to zero.
    [[nodiscard]] auto is_redundant(const Pair& pair) const -> bool {
        if (coprime(basis_[pair.i].poly.back().exp, basis_[pair.j].poly.back().exp)) {
            return true;
        }
        const auto links = [&](std::size_t k) {
            return k != pair.i && k != pair.j && divides_exponents(basis_[k].poly.back().exp, pair.lcm) && !pending_.contains(std::minmax(pair.i, k)) &&
                   !pending_.contains(std::minmax(pair.j, k));
        };
        return std::ranges::any_of(std::views::iota(0UZ, basis_.size()), links);
    }
    auto treat(const Pair& pair) -> Result<void> {
        if (!budget_.spend(basis_.size() + 1)) {
            return make_error<void>(MathError::not_converged);
        }
        if (is_redundant(pair)) {
            return {};
        }
        return s_element(basis_[pair.i], basis_[pair.j], ring_, budget_)
            .and_then([&](Element s) { return reduce(std::move(s), basis_, ring_, budget_); })
            .and_then([&](Element r) { return r.poly.empty() ? Result<void>{} : insert(std::move(r)); });
    }

    const Ring& ring_;
    Budget& budget_;
    Basis basis_;
    std::vector<Pair> pairs_;
    std::set<std::pair<std::size_t, std::size_t>> pending_;
};

// Keeps the elements whose leading monomial no other one divides, and reduces their tails.
auto reduced(Basis basis, const Ring& ring, Budget& budget) -> Result<Basis> {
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
    return try_for_each(std::views::iota(0UZ, minimal.size()), [&](std::size_t i) { return reduce(minimal[i], minimal, ring, budget, i).transform(assign_to(minimal[i])); }).transform([&] {
        std::ranges::reverse(minimal);
        return std::move(minimal);
    });
}

// The reduced basis of the ideal. With `track` each element comes with its expression in the generators.
auto buchberger(const std::vector<Poly>& generators, const Ring& ring, Budget& budget, bool track)
    -> Result<Basis> {
    Completion completion(ring, budget);
    return try_for_each(std::views::iota(0UZ, generators.size()), [&](std::size_t i) -> Result<void> {
        if (generators[i].empty()) {
            return {};
        }
        Element e{generators[i], {}};
        if (track) {
            e.cofactors.resize(generators.size());
            e.cofactors[i] = Poly{Term{Exponents(ring.size(), 0), BigRational::from_int(1)}};
        }
        return completion.insert(std::move(e));
    })
        .and_then([&] { return completion.run(); })
        .and_then([&] { return reduced(completion.basis(), ring, budget); });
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
    -> Result<Basis> {
    return to_polys(generators, ring).and_then([&](const std::vector<Poly>& input) { return buchberger(input, ring, budget, false); });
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
    return zip_results(make_ring(MonomialOrder::elimination(eliminated, order.variables)), make_ring(order)).and_then(unpacked([&](const Ring& block, const Ring& target) {
        return basis_in(generators, block, budget)
            .and_then([&](const Basis& basis) {
                std::vector<MvPoly> kept;
                for (const auto& e : basis) {
                    const std::span<const std::uint64_t> lead{e.poly.back().exp};
                    if (degree_of(lead.first(eliminated.size())) == 0) {
                        kept.push_back(to_mvpoly(e.poly, block));
                    }
                }
                return basis_in(kept, target, budget);
            })
            .transform([&](Basis again) { return to_mvpolys(polys_of(std::move(again)), target); });
    }));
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
    if (g.is_zero()) {
        return std::vector<MvPoly>{MvPoly::one()};
    }
    return intersect(a, {g}, order, budget).and_then([&](const std::vector<MvPoly>& common) { return try_transform(common, [&](const MvPoly& f) { return exact_divide(f, g); }); });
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
    return make_ring(order)
        // Reject foreign variables even when b is empty.
        .and_then([&](const Ring& ring) { return zip_results(to_polys(a, ring), to_polys(b, ring)); })
        .and_then([&](const auto&) {
            return try_fold(b, std::vector<MvPoly>{MvPoly::one()}, [&](const std::vector<MvPoly>& so_far, const MvPoly& g) {
                return step(a, g, order, budget).and_then([&](const std::vector<MvPoly>& part) { return intersect(so_far, part, order, budget); });
            });
        });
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
    return make_ring(MonomialOrder::grevlex(ring)).and_then([&](const Ring& r) {
        return basis_in(generators, r, budget).and_then([&](Basis basis) {
            return (zero_dimensional(basis, r) ? standard_monomials(basis, r, budget) : make_error<std::vector<Exponents>>(MathError::domain_error))
                .transform([&](std::vector<Exponents> monomials) { return Quotient{r, std::move(basis), std::move(monomials)}; });
        });
    });
}

// The monic polynomial of least degree in variable v that lies in the ideal.
auto minimal_polynomial(const Quotient& q, std::size_t v, Budget& budget)
    -> Result<BigRationalPoly> {
    // value = the sum of powers[k] x^k modulo the ideal
    struct Row {
        Poly value;
        std::vector<BigRational> powers;
    };
    const Exponents one(q.ring.size(), 0);
    Exponents x = one;
    x[v] = 1;
    std::vector<Row> rows;  // with different leading monomials
    const auto row_for = [&](const Poly& value) {
        return value.empty() ? rows.end() : std::ranges::find_if(rows, [&](const Row& r) { return r.value.back().exp == value.back().exp; });
    };
    // Removes the leading term of `now`, for which there is a row.
    const auto eliminated = [&](Row now) {
        const Row& row = *row_for(now.value);
        return now.value.back().coeff.divide(row.value.back().coeff).and_then([&](const BigRational& ratio) {
            const auto c = ratio.negate();
            for (const auto& [mine, theirs] : std::views::zip(now.powers, row.powers)) {
                mine = mine.add(theirs.multiply(c));
            }
            return add_scaled(now.value, row.value, c, one, q.ring, budget).transform(assign_to(now.value)).transform([&] { return std::move(now); });
        });
    };
    // The normal form of the next power; the polynomial once it depends on the lower ones.
    Element power{{Term{one, BigRational::from_int(1)}}, {}};
    const auto next = [&](std::size_t degree) {
        using Found = std::optional<BigRationalPoly>;
        return reduce(power, q.basis, q.ring, budget).and_then([&](const Element& normal) {
            std::vector<BigRational> powers(degree + 1);
            powers.back() = BigRational::from_int(1);
            return try_while(Row{normal.poly, std::move(powers)}, [&](const Row& now) { return row_for(now.value) != rows.end(); }, eliminated).and_then([&](Row now) -> Result<Found> {
                if (now.value.empty()) {
                    return Found{BigRationalPoly::from_coeffs(std::move(now.powers))};
                }
                rows.push_back(std::move(now));
                return add_scaled({}, normal.poly, BigRational::from_int(1), x, q.ring, budget).transform(assign_to(power.poly)).transform([] { return Found{}; });
            });
        });
    };
    return try_find_first(std::views::iota(0UZ, q.monomials.size() + 1), next).and_then([](std::optional<BigRationalPoly> found) {
        return found ? Result<BigRationalPoly>{*std::move(found)} : make_error<BigRationalPoly>(MathError::domain_error);
    });
}

auto floor_of(const BigRational& r) -> Result<BigInt> {
    // divmod truncates toward zero.
    return r.numerator().divmod(r.denominator()).transform([](const auto& parts) { return parts.second.is_negative() ? parts.first - BigInt::from_u64(1) : parts.first; });
}

// The leading coefficient, without sign, of the primitive integer polynomial that is a multiple of p.
auto primitive_leading(const BigRationalPoly& p) -> Result<BigInt> {
    // the least common multiple of the denominators
    return try_fold(p.coefficients(), BigInt::from_u64(1), [](const BigInt& lcm, const BigRational& c) {
        return lcm.divide(BigInt::gcd(lcm, c.denominator())).transform([&](const BigInt& part) { return part * c.denominator(); });
    }).and_then([&](const BigInt& lcm) {
        const auto scaled = p.scale(BigRational::from_bigint(lcm));
        BigInt content;
        for (const auto& c : scaled.coefficients()) {
            content = BigInt::gcd(content, c.numerator().abs());
        }
        return scaled.leading_coefficient().numerator().abs().divide(content);
    });
}

// The root of p in the interval, if it is a multiple of 1 / l. p has one root there, a simple one.
auto rational_root_in(const BigRationalPoly& p, const RootInterval& interval, const BigInt& l) -> Result<std::optional<BigRational>> {
    using Root = std::optional<BigRational>;
    struct Search {
        BigRational lo;
        BigRational hi;
        Root root = std::nullopt;
    };
    const auto width = BigRational::make(BigInt::from_u64(1), l * BigInt::from_u64(2));
    const auto half = BigRational::make(BigInt::from_u64(1), BigInt::from_u64(2));
    // p keeps the sign of p(hi) from the root to hi: bisect on the sign alone, which is far cheaper than counting
    // with the Sturm sequence again.
    const auto bisected = [&](int sign_at_hi, Search s) {
        return (half * s.lo.add(s.hi)).and_then([&](const BigRational& middle) {
            return p.evaluate(middle).transform([&](const BigRational& value) {
                if (value.is_zero()) {
                    s.root = middle;
                } else {
                    (value.sign() == sign_at_hi ? s.hi : s.lo) = middle;
                }
                return std::move(s);
            });
        });
    };
    // The only multiple of 1 / l in an interval narrower than that.
    const auto candidate = [&](Search s) -> Result<Root> {
        if (s.root) {
            return std::move(s.root);
        }
        return floor_of(s.hi.multiply(BigRational::from_bigint(l))).and_then([&](const BigInt& k) { return BigRational::make(k, l); }).and_then([&](const BigRational& c) {
            return p.evaluate(c).transform([&](const BigRational& value) { return value.is_zero() && s.lo < c ? Root{c} : Root{}; });
        });
    };
    return p.evaluate(interval.hi).and_then([&](const BigRational& at_hi) -> Result<Root> {
        if (at_hi.is_zero()) {
            return Root{interval.hi};
        }
        return width.and_then([&](const BigRational& narrow) {
            return try_while(Search{interval.lo, interval.hi}, [&](const Search& s) { return !s.root && narrow < s.hi.subtract(s.lo); },
                             [&](Search s) { return bisected(at_hi.sign(), std::move(s)); });
        }).and_then(candidate);
    });
}

// The distinct rational roots of the square-free p. A rational root of an integer polynomial with leading
// coefficient L is k / L, so an isolating interval narrower than 1 / L holds one candidate.
auto rational_roots_of(const BigRationalPoly& p) -> Result<std::vector<BigRational>> {
    if (p.degree() < 1) {
        return std::vector<BigRational>{};
    }
    return primitive_leading(p).and_then([&](const BigInt& l) {
        return isolate_real_roots(p).and_then([&](const auto& intervals) { return try_transform(intervals, [&](const RootInterval& i) { return rational_root_in(p, i, l); }); });
    }).transform([](const std::vector<std::optional<BigRational>>& found) {
        std::vector<BigRational> roots;
        for (const auto& root : found) {
            if (root) {
                roots.push_back(*root);
            }
        }
        return roots;
    });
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
    return make_ring(order).and_then([&](const Ring& ring) {
        return to_poly(f, ring).and_then([&](const Poly& p) {
            return p.empty() ? make_error<MvTerm>(MathError::domain_error) : Result<MvTerm>{MvTerm{to_monomial(p.back().exp, ring), p.back().coeff}};
        });
    });
}

auto divide(const MvPoly& f, const std::vector<MvPoly>& divisors, const MonomialOrder& order,
            Limits limits) -> Result<Division> {
    return make_ring(order).and_then([&](const Ring& ring) {
        return zip_results(to_poly(f, ring), to_polys(divisors, ring)).and_then(unpacked([&](Poly dividend, std::vector<Poly> input) {
            if (std::ranges::any_of(input, [](const Poly& p) { return p.empty(); })) {
                return make_error<Division>(MathError::division_by_zero);
            }
            Basis basis;
            for (std::size_t i = 0; Poly& divisor : input) {
                // The cofactor of divisor i is minus one, so that reduction collects the quotients.
                Element e{std::move(divisor), std::vector<Poly>(input.size())};
                e.cofactors[i++] = Poly{Term{Exponents(ring.size(), 0), BigRational::from_int(-1)}};
                basis.push_back(std::move(e));
            }
            Budget budget{limits.max_work};
            return reduce(Element{std::move(dividend), std::vector<Poly>(basis.size())}, basis, ring, budget).transform([&](const Element& r) {
                return Division{to_mvpolys(r.cofactors, ring), to_mvpoly(r.poly, ring)};
            });
        }));
    });
}

auto s_polynomial(const MvPoly& f, const MvPoly& g, const MonomialOrder& order) -> Result<MvPoly> {
    return make_ring(order).and_then([&](const Ring& ring) {
        return zip_results(to_poly(f, ring), to_poly(g, ring)).and_then(unpacked([&](Poly a, Poly b) {
            if (a.empty() || b.empty()) {
                return make_error<MvPoly>(MathError::domain_error);
            }
            Budget budget{Limits{}.max_work};
            return s_element(Element{std::move(a), {}}, Element{std::move(b), {}}, ring, budget).transform([&](const Element& s) { return to_mvpoly(s.poly, ring); });
        }));
    });
}

auto groebner_basis(const std::vector<MvPoly>& generators, const MonomialOrder& order,
                    Limits limits) -> Result<std::vector<MvPoly>> {
    return make_ring(order).and_then([&](const Ring& ring) {
        Budget budget{limits.max_work};
        return basis_in(generators, ring, budget).transform([&](Basis basis) { return to_mvpolys(polys_of(std::move(basis)), ring); });
    });
}

auto ideal_member(const MvPoly& f, const std::vector<MvPoly>& generators,
                  const MonomialOrder& order, Limits limits) -> Result<bool> {
    return make_ring(order).and_then([&](const Ring& ring) {
        return to_poly(f, ring).and_then([&](Poly p) {
            Budget budget{limits.max_work};
            return basis_in(generators, ring, budget)
                .and_then([&](const Basis& basis) { return reduce(Element{std::move(p), {}}, basis, ring, budget); })
                .transform([](const Element& r) { return r.poly.empty(); });
        });
    });
}

auto membership_certificate(const MvPoly& f, const std::vector<MvPoly>& generators,
                            const MonomialOrder& order, Limits limits)
    -> Result<std::optional<std::vector<MvPoly>>> {
    using Certificate = std::optional<std::vector<MvPoly>>;
    return make_ring(order).and_then([&](const Ring& ring) {
        return zip_results(to_poly(f, ring), to_polys(generators, ring)).and_then(unpacked([&](Poly p, const std::vector<Poly>& input) {
            Budget budget{limits.max_work};
            return buchberger(input, ring, budget, true)
                .and_then([&](const Basis& basis) { return reduce(Element{std::move(p), std::vector<Poly>(generators.size())}, basis, ring, budget); })
                .transform([&](Element r) {
                    if (!r.poly.empty()) {
                        return Certificate{};
                    }
                    // Reduction subtracts multiples of the cofactors, so the certificate is their negation.
                    for (auto& h : r.cofactors) {
                        scale(h, BigRational::from_int(-1));
                    }
                    return Certificate{to_mvpolys(r.cofactors, ring)};
                });
        }));
    });
}

auto ideal_equal(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                 const MonomialOrder& order, Limits limits) -> Result<bool> {
    return zip_results(groebner_basis(a, order, limits), groebner_basis(b, order, limits)).transform(unpacked(std::equal_to{}));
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
    return groebner_basis(extended, MonomialOrder::grevlex(variables), limits).transform([](const std::vector<MvPoly>& basis) {
        return basis.size() == 1 && basis.front() == MvPoly::one();
    });
}

namespace {

// The size of the largest set of variables that contains the support of no leading monomial; -1 when there is none.
auto dimension_of(const Basis& basis, std::size_t variables) -> std::int64_t {
    std::vector<std::uint32_t> supports;
    for (const auto& e : basis) {
        std::uint32_t support = 0;
        std::uint32_t bit = 1;
        for (const auto power : e.poly.back().exp) {
            support |= power > 0 ? bit : 0U;
            bit <<= 1U;
        }
        supports.push_back(support);
    }
    std::int64_t best = -1;
    for (std::uint32_t set = 0; set < (std::uint32_t{1} << variables); ++set) {
        if (std::popcount(set) > best &&
            std::ranges::none_of(supports,
                                 [&](std::uint32_t s) { return (s & set) == s; })) {
            best = std::popcount(set);
        }
    }
    return best;
}

}  // namespace

auto ideal_dimension(const std::vector<MvPoly>& generators, const std::vector<std::string>& ring,
                     Limits limits) -> Result<std::int64_t> {
    return make_ring(MonomialOrder::grevlex(ring)).and_then([&](const Ring& r) {
        Budget budget{limits.max_work};
        return (ring.size() > 20 ? make_error<Basis>(MathError::not_implemented) : basis_in(generators, r, budget)).transform([&](const Basis& basis) {
            return dimension_of(basis, ring.size());
        });
    });
}

auto quotient_basis(const std::vector<MvPoly>& generators, const std::vector<std::string>& ring,
                    Limits limits) -> Result<std::vector<MvPoly>> {
    Budget budget{limits.max_work};
    return quotient_ring(generators, ring, budget).transform([](const Quotient& q) {
        return q.monomials | std::views::transform([&](const Exponents& m) { return to_mvpoly(Poly{Term{m, BigRational::from_int(1)}}, q.ring); }) | std::ranges::to<std::vector>();
    });
}

auto multiplication_matrix(const std::string& variable, const std::vector<MvPoly>& generators,
                           const std::vector<std::string>& ring, Limits limits)
    -> Result<BigMatrix> {
    const auto at = std::ranges::find(ring, variable);
    if (at == ring.end()) {
        return make_error<BigMatrix>(MathError::domain_error);
    }
    Exponents x(ring.size(), 0);
    x[static_cast<std::size_t>(std::distance(ring.begin(), at))] = 1;
    Budget budget{limits.max_work};
    return quotient_ring(generators, ring, budget).and_then([&](const Quotient& q) -> Result<BigMatrix> {
        const auto n = q.monomials.size();
        if (n == 0) {
            return BigMatrix{};
        }
        if (!budget.spend(n * n)) {
            return make_error<BigMatrix>(MathError::not_converged);
        }
        std::vector<std::vector<BigRational>> rows(n, std::vector<BigRational>(n));
        // The coordinates of x times the monomial of a column. The terms and the monomials have the same order.
        const auto fill = [&](std::size_t column) {
            return reduce(Element{{Term{product_of(q.monomials[column], x), BigRational::from_int(1)}}, {}}, q.basis, q.ring, budget).transform([&](const Element& image) {
                auto term = image.poly.begin();
                for (const auto& [row, monomial] : std::views::zip(rows, q.monomials)) {
                    if (term != image.poly.end() && term->exp == monomial) {
                        row[column] = (term++)->coeff;
                    }
                }
            });
        };
        return try_for_each(std::views::iota(0UZ, n), fill).and_then([&] { return BigMatrix::from_rows(std::move(rows)); });
    });
}

namespace {

// The polynomial in one variable that all solutions satisfy, without its repeated factors, and its rational roots.
struct Coordinate {
    BigRationalPoly eliminant;
    BigRationalPoly square_free;
    std::vector<BigRational> roots;
};
auto coordinate(const Quotient& q, std::size_t v, Budget& budget) -> Result<Coordinate> {
    return minimal_polynomial(q, v, budget).and_then([](BigRationalPoly p) {
        return p.gcd(p.derivative()).and_then([&](const BigRationalPoly& common) { return p.divide(common); }).and_then([&](auto division) {
            return rational_roots_of(division.quotient).transform([&](std::vector<BigRational> roots) {
                return Coordinate{std::move(p), std::move(division.quotient), std::move(roots)};
            });
        });
    });
}

// The points with rational coordinates among the roots at which all generators vanish, tried one variable after the other.
auto rational_points(const std::vector<MvPoly>& generators, const std::vector<std::string>& ring, const std::vector<Coordinate>& coordinates, Budget& budget)
    -> Result<std::vector<std::vector<BigRational>>> {
    using Point = std::unordered_map<std::string, BigRational>;
    const auto vanish_so_far = [&](const Point& point) {
        return std::ranges::none_of(generators, [&](const MvPoly& g) {
            const auto at = g.evaluate(point);  // an error: not all variables are set yet
            return at && !at->is_zero();
        });
    };
    std::vector<Point> points(1);
    for (const auto& [name, coordinate] : std::views::zip(ring, coordinates)) {
        std::vector<Point> longer;
        for (const Point& point : points) {
            for (const BigRational& value : coordinate.roots) {
                if (!budget.spend(generators.size() + 1)) {
                    return make_error<std::vector<std::vector<BigRational>>>(MathError::not_converged);
                }
                auto next = point;
                next.emplace(name, value);
                if (vanish_so_far(next)) {
                    longer.push_back(std::move(next));
                }
            }
        }
        points = std::move(longer);
    }
    auto out = points | std::views::transform([&](const Point& point) {
                   return ring | std::views::transform([&](const std::string& name) { return point.at(name); }) | std::ranges::to<std::vector>();
               }) |
               std::ranges::to<std::vector>();
    std::ranges::sort(out);
    return out;
}

}  // namespace

auto solve_system(const std::vector<MvPoly>& generators, const std::vector<std::string>& ring,
                  Limits limits) -> Result<ZeroDimensionalSolutions> {
    using Out = ZeroDimensionalSolutions;
    Budget budget{limits.max_work};
    return quotient_ring(generators, ring, budget).and_then([&](const Quotient& q) -> Result<Out> {
        Out out;
        out.with_multiplicity = q.monomials.size();
        if (q.monomials.empty()) {
            out.eliminants.assign(ring.size(),
                                  BigRationalPoly::constant(BigRational::from_int(1)));
            return out;
        }
        return try_transform(std::views::iota(0UZ, ring.size()), [&](std::size_t v) { return coordinate(q, v, budget); }).and_then([&](const std::vector<Coordinate>& coordinates) {
            // Adding the square-free part of every eliminant gives the radical (Seidenberg), whose
            // quotient dimension is the number of distinct solutions.
            auto radical = generators;
            for (const auto& [name, c] : std::views::zip(ring, coordinates)) {
                radical.push_back(as_mvpoly(c.square_free, name));
                out.eliminants.push_back(c.eliminant);
            }
            return quotient_ring(radical, ring, budget)
                .and_then([&](const Quotient& simple) {
                    out.distinct = simple.monomials.size();
                    return rational_points(generators, ring, coordinates, budget);
                })
                .transform(assign_to(out.rational_points))
                .transform([&] { return std::move(out); });
        });
    });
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
