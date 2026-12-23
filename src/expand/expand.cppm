// NimbleCAS algebraic expansion (distributes products over sums; the multinomial
// expansion of integer powers of sums).
// @author Olumuyiwa Oluwasanmi
//
// expand(u) is the counterpart to simplify(u): where Cohen's automatic
// simplification deliberately never distributes (x*(y+z) stays factored, so like
// terms can be grouped by structural identity), expand(u) multiplies everything
// out into a flat sum of monomials and then runs simplify to collect like terms.
//
//   (a + b)*(c + d)  ->  a*c + a*d + b*c + b*d
//   (a + b)^n        ->  sum_k C(n,k) a^k b^(n-k)         (binomial / multinomial)
//
// Honesty (Rule 32): expansion is exact — it only ever rewrites an expression into
// an equal one. A power is expanded ONLY when its exponent is a literal non-negative
// integer no greater than `max_expand_exponent`; anything else (symbolic, negative,
// rational, or over the cap) is left intact — that is not an error, it is the honest
// unexpanded-but-exact answer. Blow-up is bounded two ways: the exponent cap, and a
// term cap (`max_expand_terms`) on how many monomials a single distribution/power may
// produce. Exceeding either leaves the relevant subtree undistributed (still exact).
// The only error channels are the ones simplify already owns (integer overflow while
// folding a genuinely huge coefficient/constant, an undefined form such as 0^0).

export module nimblecas.expand;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.combinatorics;

export namespace nimblecas {

// Distribute products over sums and expand integer non-negative powers of sums, then
// simplify. Exact and total: an unexpandable power is returned intact rather than as
// an error (see the file header for the honesty boundary).
[[nodiscard]] auto expand(const Expr& u) -> Result<Expr>;

// ---------------------------------------------------------------------------
// Expansion modulo quadratic relations (algebraic normal form).
//
// A SquareRelation names a symbol s together with the value of its square: s^2 = square.
// It models a square root adjoined to the polynomial ring -- r = sqrt(x^2 + y^2 + z^2) is
// {"r", x^2 + y^2 + z^2}, and sin(i) beside cos(i) is {"s", 1 - c^2}. `square` must be free
// of EVERY relation symbol (domain_error otherwise), and a symbol may be named only once.
// ---------------------------------------------------------------------------
struct SquareRelation {
    std::string symbol;  // the adjoined root s
    Expr square;         // s^2, free of every relation symbol
};

// expand(u), then rewrite every literal power s^n with n >= 2 of a relation symbol as
// s^(n mod 2) * square^(n div 2) and expand again, so the result has degree <= 1 in each
// relation symbol. Integer powers of products are distributed first ((a b)^n = a^n b^n), so
// a relation symbol inside a product under a power is reached. Exact: each rewrite uses only s^2 = square. A NEGATIVE power of a
// relation symbol is left intact (it is exact, just not reduced).
[[nodiscard]] auto expand_modulo(const Expr& u, std::span<const SquareRelation> relations)
    -> Result<Expr>;

// Replace every power radicand^(k/2) (k an integer; the radicand matched structurally,
// before or after simplify) by symbol^k. Pair it with SquareRelation{symbol, radicand}
// to treat sqrt(radicand) as an adjoined root. Exact and total.
[[nodiscard]] auto substitute_radical(const Expr& u, const Expr& radicand,
                                      const std::string& symbol) -> Expr;

// Decide whether u is ZERO in the ring Q[symbols][relation symbols] / (s_i^2 - square_i):
// u is expanded, its denominators (negative integer powers of a symbol or of a polynomial
// base) are cleared by multiplying by the matching powers -- every denominator is assumed
// nonzero, as it must be for u to be defined -- and the result is reduced by expand_modulo. With every square free of the relation symbols, the reduced
// form (degree <= 1 in each relation symbol) is a unique normal form, so:
//   true  -- u vanishes identically on every branch of the adjoined roots (a proof);
//   false -- u is a nonzero element of that ring (exact as a ring statement).
// If the cleared form still holds something outside that polynomial ring -- a function
// application, a non-integer power, or a negative power of a sum -- the normal form is not
// unique and the answer is MathError::not_implemented rather than a guess. A denominator
// that survives clearing (one hidden inside a nested expression) lands in that case too.
[[nodiscard]] auto is_zero_modulo(const Expr& u, std::span<const SquareRelation> relations)
    -> Result<bool>;

}  // namespace nimblecas

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {
namespace {

template <typename...>
inline constexpr bool always_false = false;

// --- expansion caps --------------------------------------------------------
//
// A power whose literal integer exponent exceeds this is left unexpanded. 64 is
// chosen so that every binomial coefficient of a two-term base stays inside int64:
// the central C(64,32) is about 1.8e18 < INT64_MAX (9.2e18), so a binomial expansion
// never overflows its coefficients under the cap.
inline constexpr std::int64_t max_expand_exponent = 64;

// Upper bound on the number of monomials a single distribution (product of two sums)
// or power expansion (estimated via the multinomial count C(n+m-1, m-1)) may produce.
// Exceeding it leaves that node undistributed (still exact), so expansion can never
// balloon without bound.
inline constexpr std::int64_t max_expand_terms = 4096;

// --- small helpers ---------------------------------------------------------

// The additive operands of e, FLATTENED: the terms of a sum (recursively splicing in
// the terms of any nested sum), or {e} for anything else. Flattening is essential —
// expand_raw rebuilds sums whose terms may themselves be sums (Expr::sum is the raw
// constructor and does not flatten), and expand_product relies on every operand here
// being a non-sum monomial. Without the recursion a term like (t^2 + x^3 t^2) would be
// multiplied as a single opaque factor product{c, (t^2 + x^3 t^2)} and left
// undistributed, so a genuinely-zero difference would fail to collapse to 0.
// Copies the operands so callers can slice/rebuild freely (Expr copies are O(1) COW bumps).
[[nodiscard]] auto as_terms(const Expr& e) -> std::vector<Expr> {
    if (auto a = as<AddNode>(e.node().value)) {
        std::vector<Expr> out;
        out.reserve((*a)->terms.size());
        for (const Expr& t : (*a)->terms) {
            // as_terms(t) is {t} when t is not itself a sum, so this both appends plain
            // terms and recursively splices in the terms of any nested sum.
            std::vector<Expr> sub = as_terms(t);
            out.insert(out.end(), std::make_move_iterator(sub.begin()),
                       std::make_move_iterator(sub.end()));
        }
        return out;
    }
    return {e};
}

// A literal non-negative integer exponent, if e is exactly that: a ConstantNode
// holding an int64 >= 0, or a reduced rational with denominator 1 and numerator >= 0.
// Everything else (double, negative, symbolic, compound) yields nullopt so the power
// is left unexpanded.
[[nodiscard]] auto as_nonneg_int(const Expr& e) -> std::optional<std::int64_t> {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    return std::visit(
        []<typename V>(const V& v) -> std::optional<std::int64_t> {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return v >= 0 ? std::optional<std::int64_t>{v} : std::nullopt;
            } else if constexpr (std::is_same_v<V, std::pair<std::int64_t, std::int64_t>>) {
                return (v.second == 1 && v.first >= 0) ? std::optional<std::int64_t>{v.first}
                                                       : std::nullopt;
            } else {  // double
                return std::nullopt;
            }
        },
        (*c)->value);
}

// base^e as a raw node, collapsing the trivial exponents so the tree stays small
// (simplify would do the same, but avoiding the extra node keeps intermediates lean).
// A power of a product is written as the product of the powers, (a b)^e = a^e b^e for a
// whole e, so that like monomials meet as like bases.
// What becomes of the number in (3 x)^n: 3^n x^n collects like terms, but 3^n may not fit in 64 bits.
enum class Numbers : std::uint8_t { split, keep };

[[nodiscard]] auto make_pow(const Expr& base, std::int64_t e, Numbers numbers = Numbers::split) -> Expr {
    if (e == 0) {
        return Expr::integer(1);
    }
    if (e == 1) {
        return base;
    }
    if (auto m = as<MulNode>(base.node().value);
        m && (numbers == Numbers::split || std::ranges::none_of((*m)->factors, [](const Expr& f) {
                  return std::holds_alternative<ConstantNode>(f.node().value);
              }))) {
        std::vector<Expr> factors;
        factors.reserve((*m)->factors.size());
        for (const Expr& f : (*m)->factors) {
            factors.push_back(make_pow(f, e, numbers));
        }
        return Expr::product(std::move(factors));
    }
    return Expr::power(base, Expr::integer(e));
}

// --- forward declarations of the mutually-recursive expanders --------------
[[nodiscard]] auto expand_raw(const Expr& u, Numbers numbers) -> Result<Expr>;
[[nodiscard]] auto expand_power(const Expr& base, std::int64_t n, Numbers numbers) -> Result<Expr>;

// Distribute the product a*b over any sums in either factor, yielding a flat sum of
// pairwise products. Never fallible: if the cross product would exceed the term cap,
// the factors are left multiplied but undistributed (product{a, b}) — still exact.
// a and b are assumed already expanded.
[[nodiscard]] auto expand_product(const Expr& a, const Expr& b) -> Expr {
    const std::vector<Expr> ta = as_terms(a);
    const std::vector<Expr> tb = as_terms(b);
    // Sizes are bounded by prior caps, so this int64 product cannot overflow.
    if (static_cast<std::int64_t>(ta.size()) * static_cast<std::int64_t>(tb.size()) >
        max_expand_terms) {
        return Expr::product({a, b});  // leave undistributed: exact, just not multiplied out
    }
    std::vector<Expr> out;
    out.reserve(ta.size() * tb.size());
    for (const Expr& x : ta) {
        for (const Expr& y : tb) {
            out.push_back(Expr::product({x, y}));
        }
    }
    if (out.size() == 1) {
        return std::move(out.front());
    }
    return Expr::sum(std::move(out));
}

// (sum of terms)^n via iterated binomial split: with f = first term and r = the rest,
// (f + r)^n = sum_{k=0}^{n} C(n,k) f^k r^(n-k), and r^(n-k) is expanded recursively
// (so an m-term base unfolds into its full multinomial). base is already expanded and
// n >= 0; the caller has bounded n and the resulting term count.
auto expand_power(const Expr& base, std::int64_t n, Numbers numbers) -> Result<Expr> {
    if (n == 0) {
        return Expr::integer(1);
    }
    if (n == 1) {
        return base;
    }
    std::vector<Expr> terms = as_terms(base);
    if (terms.size() < 2) {
        return make_pow(base, n, numbers);  // not a sum: nothing to distribute
    }
    const Expr f = terms.front();
    const Expr r = terms.size() == 2
                       ? terms[1]
                       : Expr::sum(std::vector<Expr>(terms.begin() + 1, terms.end()));

    std::vector<Expr> out;
    out.reserve(static_cast<std::size_t>(n) + 1);
    for (std::int64_t k = 0; k <= n; ++k) {
        auto coeff = binomial_int64(n, k);
        if (!coeff) {
            return make_error<Expr>(coeff.error());
        }
        const Expr fk = make_pow(f, k, numbers);
        auto rnk = expand_power(r, n - k, numbers);
        if (!rnk) {
            return rnk;
        }
        Expr term = expand_product(fk, *rnk);
        if (*coeff != 1) {
            term = expand_product(Expr::integer(*coeff), term);
        }
        out.push_back(std::move(term));
    }
    return Expr::sum(std::move(out));
}

// Recursively expand a node: distribute products, expand qualifying powers of sums,
// and rebuild sums / function applications from expanded operands. Returns the raw
// (pre-simplify) expanded tree; expand() simplifies it.
auto expand_raw(const Expr& u, Numbers numbers) -> Result<Expr> {
    return std::visit(
        [&u, numbers]<typename T>(const T& n) -> Result<Expr> {
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return u;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                std::vector<Expr> terms;
                terms.reserve(n.terms.size());
                for (const Expr& t : n.terms) {
                    auto e = expand_raw(t, numbers);
                    if (!e) {
                        return e;
                    }
                    terms.push_back(std::move(*e));
                }
                return Expr::sum(std::move(terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                if (n.factors.empty()) {
                    return Expr::integer(1);
                }
                auto acc = expand_raw(n.factors.front(), numbers);
                if (!acc) {
                    return acc;
                }
                Expr result = std::move(*acc);
                for (std::size_t i = 1; i < n.factors.size(); ++i) {
                    auto next = expand_raw(n.factors[i], numbers);
                    if (!next) {
                        return next;
                    }
                    result = expand_product(result, *next);
                }
                return result;
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                auto base = expand_raw(n.base, numbers);
                if (!base) {
                    return base;
                }
                auto exponent = expand_raw(n.exponent, numbers);
                if (!exponent) {
                    return exponent;
                }
                if (auto ni = as_nonneg_int(*exponent)) {
                    const std::int64_t nn = *ni;
                    if (nn > max_expand_exponent) {
                        return Expr::power(*base, *exponent);  // over cap: leave intact
                    }
                    const std::vector<Expr> parts = as_terms(*base);
                    if (parts.size() < 2) {
                        // 0^0 stays as written: simplify reports it.
                        return nn == 0 ? Expr::power(*base, *exponent) : make_pow(*base, nn, numbers);
                    }
                    // Estimate the expanded monomial count C(n + m - 1, m - 1); bail if it
                    // overflows int64 or exceeds the term cap.
                    const std::int64_t m = static_cast<std::int64_t>(parts.size());
                    auto estimate = binomial_int64(nn + m - 1, m - 1);
                    if (!estimate || *estimate > max_expand_terms) {
                        return Expr::power(*base, *exponent);
                    }
                    return expand_power(*base, nn, numbers);
                }
                return Expr::power(*base, *exponent);  // symbolic / negative / rational exponent
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                std::vector<Expr> args;
                args.reserve(n.args.size());
                for (const Expr& a : n.args) {
                    auto e = expand_raw(a, numbers);
                    if (!e) {
                        return e;
                    }
                    args.push_back(std::move(*e));
                }
                return Expr::apply(n.name, std::move(args));
            } else {
                static_assert(always_false<T>, "expand_raw: unhandled ExprNode kind");
            }
        },
        u.node().value);
}

}  // namespace

namespace {

// Whether nothing is left to multiply out: no sum among the factors of a product, and no sum
// or product under a whole power within the cap.
[[nodiscard]] auto settled(const Expr& u) -> bool {
    return std::visit(
        []<typename T>(const T& n) -> bool {
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return true;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return std::ranges::all_of(n.terms, settled);
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return std::ranges::all_of(n.factors, [](const Expr& f) {
                    return !std::holds_alternative<AddNode>(f.node().value) && settled(f);
                });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                const auto k = as_nonneg_int(n.exponent);
                const bool compound = std::holds_alternative<AddNode>(n.base.node().value) ||
                                      std::holds_alternative<MulNode>(n.base.node().value);
                return !(compound && k && *k <= max_expand_exponent) && settled(n.base) &&
                       settled(n.exponent);
            } else {
                return std::ranges::all_of(n.args, settled);
            }
        },
        u.node().value);
}

// Simplification can bring back something to multiply out: an exponent 4 - 1 becomes 3, and
// (x + 1)^(1/2) (x + 1)^(1/2) becomes x + 1 inside its product. A few rounds reach a fixed
// point; what a term cap leaves undistributed stays so.
inline constexpr int max_rounds = 8;

[[nodiscard]] auto expand_in_rounds(const Expr& u, Numbers numbers) -> Result<Expr> {
    Expr current = u;
    for (int round = 0; round < max_rounds; ++round) {
        auto expanded = expand_raw(current, numbers);
        auto next = expanded ? simplify(*expanded) : expanded;  // collect like terms in the distributed form
        if (!next && round > 0) {
            return current;  // equal to u, and expanded as far as the coefficients allow
        }
        if (!next || settled(*next) || *next == current) {
            return next;
        }
        current = std::move(*next);
    }
    return current;
}

}  // namespace

auto expand(const Expr& u) -> Result<Expr> {
    auto split = expand_in_rounds(u, Numbers::split);
    if (split || split.error() != MathError::overflow) {
        return split;
    }
    return expand_in_rounds(u, Numbers::keep);
}

}  // namespace nimblecas

namespace nimblecas {

// ===========================================================================
// Expansion modulo quadratic relations.
// ===========================================================================
namespace {

// An exact rational exponent num/den (den > 0) of a ConstantNode, or nullopt.
[[nodiscard]] auto as_rational_exponent(const Expr& e)
    -> std::optional<std::pair<std::int64_t, std::int64_t>> {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    return std::visit(
        []<typename V>(const V& v) -> std::optional<std::pair<std::int64_t, std::int64_t>> {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return std::pair<std::int64_t, std::int64_t>{v, 1};
            } else if constexpr (std::is_same_v<V, std::pair<std::int64_t, std::int64_t>>) {
                return v;
            } else {  // double: never an exact exponent
                return std::nullopt;
            }
        },
        (*c)->value);
}

[[nodiscard]] auto symbol_name(const Expr& e) -> std::optional<std::string> {
    if (auto s = as<SymbolNode>(e.node().value)) {
        return (*s)->name;
    }
    return std::nullopt;
}

[[nodiscard]] auto validate_relations(std::span<const SquareRelation> relations) -> bool {
    for (std::size_t i = 0; i < relations.size(); ++i) {
        if (relations[i].symbol.empty()) {
            return false;
        }
        for (std::size_t j = 0; j < relations.size(); ++j) {
            if (i != j && relations[i].symbol == relations[j].symbol) {
                return false;  // a symbol named twice
            }
            if (!free_of(relations[i].square, Expr::symbol(relations[j].symbol))) {
                return false;  // a square mentioning a relation symbol: no unique normal form
            }
        }
    }
    return true;
}

// Rewrite s^n (n >= 2) as s^(n mod 2) * square^(n div 2) everywhere in u.
[[nodiscard]] auto reduce_powers(const Expr& u, std::span<const SquareRelation> relations)
    -> Expr {
    return std::visit(
        [&]<typename T>(const T& n) -> Expr {
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return u;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                std::vector<Expr> terms;
                terms.reserve(n.terms.size());
                for (const Expr& t : n.terms) {
                    terms.push_back(reduce_powers(t, relations));
                }
                return Expr::sum(std::move(terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                std::vector<Expr> factors;
                factors.reserve(n.factors.size());
                for (const Expr& f : n.factors) {
                    factors.push_back(reduce_powers(f, relations));
                }
                return Expr::product(std::move(factors));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                if (auto name = symbol_name(n.base)) {
                    const auto rel = std::ranges::find_if(
                        relations, [&](const SquareRelation& r) { return r.symbol == *name; });
                    const auto ex = as_rational_exponent(n.exponent);
                    if (rel != relations.end() && ex && ex->second == 1 && ex->first >= 2) {
                        const std::int64_t k = ex->first / 2;
                        const Expr sq = make_pow(rel->square, k);
                        if (ex->first % 2 == 0) {
                            return sq;
                        }
                        return Expr::product({n.base, sq});
                    }
                }
                return Expr::power(reduce_powers(n.base, relations),
                                   reduce_powers(n.exponent, relations));
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                std::vector<Expr> args;
                args.reserve(n.args.size());
                for (const Expr& a : n.args) {
                    args.push_back(reduce_powers(a, relations));
                }
                return Expr::apply(n.name, std::move(args));
            } else {
                static_assert(always_false<T>, "reduce_powers: unhandled ExprNode kind");
            }
        },
        u.node().value);
}

// The denominators of the (expanded) u: every base that divides a top-level term with a
// negative integer exponent -- a symbol, or a sum/product (a polynomial denominator) --
// paired with the largest such exponent magnitude. Bases are matched structurally.
auto collect_denominators(const Expr& u, std::vector<std::pair<Expr, std::int64_t>>& need)
    -> void {
    auto visit_factor = [&](const Expr& f) {
        if (auto p = as<PowerNode>(f.node().value)) {
            const auto ex = as_rational_exponent((*p)->exponent);
            if (ex && ex->second == 1 && ex->first < 0) {
                const Expr& base = (*p)->base;
                const auto it = std::ranges::find_if(
                    need, [&](const auto& e) { return e.first.is_equivalent_to(base); });
                if (it == need.end()) {
                    need.emplace_back(base, -ex->first);
                } else {
                    it->second = std::max(it->second, -ex->first);
                }
            }
        }
    };
    for (const Expr& term : as_terms(u)) {
        if (auto m = as<MulNode>(term.node().value)) {
            for (const Expr& f : (*m)->factors) {
                visit_factor(f);
            }
        } else {
            visit_factor(term);
        }
    }
}

// Whether u (already reduced) lies in the polynomial ring over plain symbols: only sums,
// products, constants, symbols, and non-negative integer powers of symbols.
[[nodiscard]] auto is_symbol_polynomial(const Expr& u) -> bool {
    return std::visit(
        [&]<typename T>(const T& n) -> bool {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                return true;
            } else if constexpr (std::is_same_v<T, ConstantNode>) {
                // An IEEE double residue may be rounding noise, never a proof of non-vanishing.
                return !std::holds_alternative<double>(n.value);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return std::ranges::all_of(n.terms, is_symbol_polynomial);
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return std::ranges::all_of(n.factors, is_symbol_polynomial);
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                const auto ex = as_rational_exponent(n.exponent);
                return symbol_name(n.base).has_value() && ex && ex->second == 1 &&
                       ex->first >= 0;
            } else {
                return false;  // a function application is an opaque, possibly dependent atom
            }
        },
        u.node().value);
}

// (a b ...)^n = a^n b^n ... for an INTEGER n (exact for every integer n), everywhere in u, so
// that relation symbols buried in a product under a power surface to the reducer.
[[nodiscard]] auto distribute_powers(const Expr& u) -> Expr {
    return std::visit(
        [&]<typename T>(const T& n) -> Expr {
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return u;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                std::vector<Expr> terms;
                terms.reserve(n.terms.size());
                for (const Expr& t : n.terms) {
                    terms.push_back(distribute_powers(t));
                }
                return Expr::sum(std::move(terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                std::vector<Expr> factors;
                factors.reserve(n.factors.size());
                for (const Expr& f : n.factors) {
                    factors.push_back(distribute_powers(f));
                }
                return Expr::product(std::move(factors));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                const Expr base = distribute_powers(n.base);
                const auto ex = as_rational_exponent(n.exponent);
                if (auto m = as<MulNode>(base.node().value); m && ex && ex->second == 1) {
                    std::vector<Expr> factors;
                    factors.reserve((*m)->factors.size());
                    for (const Expr& f : (*m)->factors) {
                        factors.push_back(Expr::power(f, n.exponent));
                    }
                    return Expr::product(std::move(factors));
                }
                return Expr::power(base, distribute_powers(n.exponent));
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                std::vector<Expr> args;
                args.reserve(n.args.size());
                for (const Expr& a : n.args) {
                    args.push_back(distribute_powers(a));
                }
                return Expr::apply(n.name, std::move(args));
            } else {
                static_assert(always_false<T>, "distribute_powers: unhandled ExprNode kind");
            }
        },
        u.node().value);
}

}  // namespace

auto expand_modulo(const Expr& u, std::span<const SquareRelation> relations) -> Result<Expr> {
    if (!validate_relations(relations)) {
        return make_error<Expr>(MathError::domain_error);
    }
    auto expanded = expand(distribute_powers(u));
    if (!expanded) {
        return expanded;
    }
    // Every square is free of the relation symbols, so one rewrite pass leaves each relation
    // symbol at degree <= 1; the re-expansion only multiplies out the substituted squares.
    return expand(reduce_powers(distribute_powers(*expanded), relations));
}

auto substitute_radical(const Expr& u, const Expr& radicand, const std::string& symbol) -> Expr {
    const auto canonical = simplify(radicand);
    const auto matches = [&](const Expr& b) {
        return b.is_equivalent_to(radicand) || (canonical && b.is_equivalent_to(*canonical));
    };
    return std::visit(
        [&]<typename T>(const T& n) -> Expr {
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return u;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                std::vector<Expr> terms;
                terms.reserve(n.terms.size());
                for (const Expr& t : n.terms) {
                    terms.push_back(substitute_radical(t, radicand, symbol));
                }
                return Expr::sum(std::move(terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                std::vector<Expr> factors;
                factors.reserve(n.factors.size());
                for (const Expr& f : n.factors) {
                    factors.push_back(substitute_radical(f, radicand, symbol));
                }
                return Expr::product(std::move(factors));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                if (matches(n.base)) {
                    const auto ex = as_rational_exponent(n.exponent);
                    if (ex && (ex->second == 1 || ex->second == 2)) {
                        // radicand^(k/2) = symbol^k; radicand^k = symbol^(2k).
                        std::int64_t k = 0;
                        if (ex->second == 1 && __builtin_mul_overflow(ex->first, 2, &k)) {
                            return u;  // unrepresentable exponent: leave intact (exact)
                        }
                        if (ex->second == 2) {
                            k = ex->first;
                        }
                        return Expr::power(Expr::symbol(symbol), Expr::integer(k));
                    }
                }
                return Expr::power(substitute_radical(n.base, radicand, symbol),
                                   substitute_radical(n.exponent, radicand, symbol));
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                std::vector<Expr> args;
                args.reserve(n.args.size());
                for (const Expr& a : n.args) {
                    args.push_back(substitute_radical(a, radicand, symbol));
                }
                return Expr::apply(n.name, std::move(args));
            } else {
                static_assert(always_false<T>, "substitute_radical: unhandled ExprNode kind");
            }
        },
        u.node().value);
}

auto is_zero_modulo(const Expr& u, std::span<const SquareRelation> relations) -> Result<bool> {
    if (!validate_relations(relations)) {
        return make_error<bool>(MathError::domain_error);
    }
    auto expanded = expand(distribute_powers(u));
    if (!expanded) {
        return make_error<bool>(expanded.error());
    }
    std::vector<std::pair<Expr, std::int64_t>> need;
    collect_denominators(*expanded, need);
    // Multiply each term by the clearing factors and simplify THAT product first, so a
    // power base^(-k) meets base^k and cancels before expansion distributes the base.
    std::vector<Expr> cleared;
    for (const Expr& term : as_terms(*expanded)) {
        std::vector<Expr> factors{term};
        for (const auto& [base, k] : need) {
            factors.push_back(Expr::power(base, Expr::integer(k)));
        }
        auto st = simplify(Expr::product(std::move(factors)));
        if (!st) {
            return make_error<bool>(st.error());
        }
        cleared.push_back(std::move(*st));
    }
    auto reduced = expand_modulo(Expr::sum(std::move(cleared)), relations);
    if (!reduced) {
        return make_error<bool>(reduced.error());
    }
    if (reduced->is_equivalent_to(Expr::integer(0))) {
        return true;
    }
    if (!is_symbol_polynomial(*reduced)) {
        return make_error<bool>(MathError::not_implemented);  // normal form not unique here
    }
    return false;
}

}  // namespace nimblecas
