// NimbleCAS automatic simplification (Cohen ASAE) -- implementation unit of nimblecas.simplify.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simplify;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.parallel;
import nimblecas.cache;

namespace nimblecas {
namespace {

template <typename...>
inline constexpr bool always_false = false;

// --- numeric constant view -------------------------------------------------

// A constant is either an exact rational num/den (den > 0) or an IEEE double.
struct ConstVal {
    bool exact;
    std::int64_t num;
    std::int64_t den;
    double dbl;
    [[nodiscard]] auto as_double() const -> double {
        return exact ? static_cast<double>(num) / static_cast<double>(den) : dbl;
    }
};

[[nodiscard]] auto as_constant(const Expr& e) -> std::optional<ConstVal> {
    auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    return std::visit(
        []<typename V>(const V& v) -> ConstVal {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return ConstVal{.exact = true, .num = v, .den = 1, .dbl = 0.0};
            } else if constexpr (std::is_same_v<V, double>) {
                return ConstVal{.exact = false, .num = 0, .den = 1, .dbl = v};
            } else {  // std::pair<int64,int64>
                return ConstVal{.exact = true, .num = v.first, .den = v.second, .dbl = 0.0};
            }
        },
        c->get().value);
}

[[nodiscard]] auto is_constant(const Expr& e) -> bool {
    return std::holds_alternative<ConstantNode>(e.node().value);
}

[[nodiscard]] auto is_zero(const Expr& e) -> bool {
    auto c = as_constant(e);
    return c && (c->exact ? c->num == 0 : c->dbl == 0.0);
}

[[nodiscard]] auto is_one(const Expr& e) -> bool {
    auto c = as_constant(e);
    return c && (c->exact ? (c->num == 1 && c->den == 1) : c->dbl == 1.0);
}

// Build a canonical constant Expr from an exact rational: integers collapse to
// ConstantNode integers, everything else is a reduced fraction. Guards INT64_MIN
// and zero denominators (Rule 32).
[[nodiscard]] auto make_number(std::int64_t num, std::int64_t den) -> Result<Expr> {
    if (den == 0) {
        return make_error<Expr>(MathError::division_by_zero);
    }
    constexpr std::int64_t int64_min = std::numeric_limits<std::int64_t>::min();
    if (num == int64_min || den == int64_min) {
        return make_error<Expr>(MathError::overflow);
    }
    if (den < 0) {
        num = -num;
        den = -den;
    }
    const std::int64_t g = std::gcd(num, den);
    if (g > 1) {
        num /= g;
        den /= g;
    }
    if (den == 1) {
        return Expr::integer(num);
    }
    return Expr::rational(num, den);
}

// Overflow-checked int64 helpers (true == overflow).
[[nodiscard]] auto mul_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_mul_overflow(a, b, &out);
}
[[nodiscard]] auto add_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_add_overflow(a, b, &out);
}

[[nodiscard]] auto add_constants(const ConstVal& a, const ConstVal& b) -> Result<Expr> {
    if (!a.exact || !b.exact) {
        return Expr::real(a.as_double() + b.as_double());
    }
    // Common factors are cancelled first, so that sums such as 1/14! - 1/14! do not overflow.
    const std::int64_t shared = std::gcd(a.den, b.den);
    std::int64_t ad = 0;
    std::int64_t cb = 0;
    std::int64_t numerator = 0;
    std::int64_t denominator = 0;
    if (mul_ov(a.num, b.den / shared, ad) || mul_ov(b.num, a.den / shared, cb) || add_ov(ad, cb, numerator)) {
        return make_error<Expr>(MathError::overflow);
    }
    const std::int64_t left = std::gcd(numerator % shared, shared);
    if (mul_ov(a.den / shared, b.den / left, denominator)) {
        return make_error<Expr>(MathError::overflow);
    }
    return make_number(numerator / left, denominator);
}

[[nodiscard]] auto mul_constants(const ConstVal& a, const ConstVal& b) -> Result<Expr> {
    if (!a.exact || !b.exact) {
        return Expr::real(a.as_double() * b.as_double());
    }
    std::int64_t numerator = 0;
    std::int64_t denominator = 0;
    const std::int64_t g1 = std::gcd(a.num % b.den, b.den);
    const std::int64_t g2 = std::gcd(b.num % a.den, a.den);
    if (mul_ov(a.num / g1, b.num / g2, numerator) || mul_ov(a.den / g2, b.den / g1, denominator)) {
        return make_error<Expr>(MathError::overflow);
    }
    return make_number(numerator, denominator);
}

// Expr-level overloads of the two folders above. `simplify_sum` and `simplify_product` carry
// their running constant as an `Expr`, and every value they hand to a folder is one a
// `ConstantNode` test has just admitted -- but that is an invariant spread across a loop body,
// not something a reader (or a static analyser) can confirm at the call site, which is why the
// call sites used to dereference `as_constant` unchecked. Doing the conversion here, once, with
// an honest error on the branch the invariant says is unreachable, keeps the accumulators
// readable and leaves no unchecked optional access anywhere in the module.
[[nodiscard]] auto add_constants(const Expr& a, const Expr& b) -> Result<Expr> {
    const auto ca = as_constant(a);
    const auto cb = as_constant(b);
    if (!ca || !cb) {
        return make_error<Expr>(MathError::domain_error);
    }
    return add_constants(*ca, *cb);
}

[[nodiscard]] auto mul_constants(const Expr& a, const Expr& b) -> Result<Expr> {
    const auto ca = as_constant(a);
    const auto cb = as_constant(b);
    if (!ca || !cb) {
        return make_error<Expr>(MathError::domain_error);
    }
    return mul_constants(*ca, *cb);
}

// base^exp for exp >= 0 via exponentiation by squaring (O(log exp), not O(exp), so
// crafted large exponents cannot hang the simplifier). Returns true on overflow.
[[nodiscard]] auto ipow_checked(std::int64_t base, std::int64_t exp, std::int64_t& out) -> bool {
    std::int64_t result = 1;
    std::int64_t b = base;
    // The caller's contract is exp >= 0 (the loop below simply does nothing otherwise), so
    // the walk over its bits is unsigned; `base` stays signed because its sign is the point.
    auto e = exp < 0 ? 0ULL : static_cast<std::uint64_t>(exp);
    while (e > 0) {
        if ((e & 1U) != 0 && mul_ov(result, b, result)) {
            return true;
        }
        e >>= 1U;
        if (e > 0 && mul_ov(b, b, b)) {
            return true;
        }
    }
    out = result;
    return false;
}

// base^exponent for an exact rational base and integer exponent, overflow-checked.
[[nodiscard]] auto pow_constant(const ConstVal& base, std::int64_t exponent) -> Result<Expr> {
    if (!base.exact) {
        return Expr::real(std::pow(base.dbl, static_cast<double>(exponent)));
    }
    // Negating INT64_MIN is signed-overflow UB; reject before the sign flip below.
    if (exponent == std::numeric_limits<std::int64_t>::min()) {
        return make_error<Expr>(MathError::overflow);
    }
    std::int64_t num = base.num;
    std::int64_t den = base.den;
    if (exponent < 0) {
        if (num == 0) {
            return make_error<Expr>(MathError::division_by_zero);
        }
        std::swap(num, den);
        exponent = -exponent;  // safe: exponent != INT64_MIN (guarded above)
    }
    std::int64_t rnum = 0;
    std::int64_t rden = 0;
    if (ipow_checked(num, exponent, rnum) || ipow_checked(den, exponent, rden)) {
        return make_error<Expr>(MathError::overflow);
    }
    return make_number(rnum, rden);
}

// --- forward declarations of the mutually-recursive simplifiers ------------
// simplify_impl memoises (hash-cons) for sizeable subtrees; simplify_node does the
// actual work. The shared ExprMemo means identical subtrees are simplified once,
// even across the parallel recursion.
[[nodiscard]] auto simplify_impl(const Expr& u, ExprMemo& memo) -> Result<Expr>;
[[nodiscard]] auto simplify_node(const Expr& u, ExprMemo& memo) -> Result<Expr>;
[[nodiscard]] auto simplify_power(const Expr& base, const Expr& exponent) -> Result<Expr>;
[[nodiscard]] auto simplify_sum(std::vector<Expr> terms) -> Result<Expr>;
[[nodiscard]] auto simplify_product(std::vector<Expr> factors) -> Result<Expr>;

// Subtree size at/above which a simplify result is worth caching (below it, the
// memo lookup/lock costs more than recomputing the small node).
inline constexpr std::size_t memo_threshold = 32;

// Split a sum term into (constant coefficient, remaining factor product). The constant
// factor of a product is the coefficient; otherwise the coefficient is 1. simplify_product
// folds every constant into ONE factor but orders factors by their printed form, so the
// constant is not always first (a factor printed with a leading '(' -- a power of a sum,
// say -- sorts before "-3/2"); it is looked for at any position, or like terms such as
// 2*(x+1)^(1/2) and 3*(x+1)^(1/2) would never combine.
[[nodiscard]] auto split_coefficient(const Expr& term) -> std::pair<Expr, Expr> {
    if (const auto m = get_ref<MulNode>(term.node().value)) {
        const MulNode& mul = *m;
        const auto it = std::ranges::find_if(mul.factors, is_constant);
        if (it != mul.factors.end()) {
            const Expr coeff = *it;
            std::vector<Expr> rest;
            rest.reserve(mul.factors.size() - 1);
            for (auto f = mul.factors.begin(); f != mul.factors.end(); ++f) {
                if (f != it) {
                    rest.push_back(*f);
                }
            }
            if (rest.size() == 1) {
                return {coeff, rest.front()};
            }
            return {coeff, Expr::product(std::move(rest))};
        }
    }
    return {Expr::integer(1), term};
}

// Split a product factor into (base, exponent).
[[nodiscard]] auto split_base_exponent(const Expr& factor) -> std::pair<Expr, Expr> {
    if (const auto p = get_ref<PowerNode>(factor.node().value)) {
        return {p->get().base, p->get().exponent};
    }
    return {factor, Expr::integer(1)};
}

// Flatten nested Add terms / Mul factors into a single level. Uses a separate
// worklist stack: splicing children back into the source vector while iterating it
// would alias the container across a reallocation (UB). Order is preserved.
[[nodiscard]] auto flatten_terms(std::vector<Expr> items) -> std::vector<Expr> {
    std::vector<Expr> out;
    std::vector<Expr> stack(std::make_move_iterator(items.rbegin()),
                            std::make_move_iterator(items.rend()));
    while (!stack.empty()) {
        Expr e = std::move(stack.back());
        stack.pop_back();
        if (const auto a = get_ref<AddNode>(e.node().value)) {
            const AddNode& add = *a;
            for (auto it = add.terms.rbegin(); it != add.terms.rend(); ++it) {
                stack.push_back(*it);
            }
        } else {
            out.push_back(std::move(e));
        }
    }
    return out;
}

[[nodiscard]] auto flatten_factors(std::vector<Expr> items) -> std::vector<Expr> {
    std::vector<Expr> out;
    std::vector<Expr> stack(std::make_move_iterator(items.rbegin()),
                            std::make_move_iterator(items.rend()));
    while (!stack.empty()) {
        Expr e = std::move(stack.back());
        stack.pop_back();
        if (const auto m = get_ref<MulNode>(e.node().value)) {
            const MulNode& mul = *m;
            for (auto it = mul.factors.rbegin(); it != mul.factors.rend(); ++it) {
                stack.push_back(*it);
            }
        } else {
            out.push_back(std::move(e));
        }
    }
    return out;
}

// The canonical order of operands: that of their printed forms.
auto sort_printed(std::vector<Expr>& operands) -> void {
    std::ranges::sort(operands, [](const Expr& a, const Expr& b) { return compare_printed(a, b) < 0; });
}

auto simplify_power(const Expr& base, const Expr& exponent) -> Result<Expr> {
    const auto exp_c = as_constant(exponent);
    const auto base_c = as_constant(base);

    if (exp_c) {
        if (is_zero(exponent)) {
            if (is_zero(base)) {
                return make_error<Expr>(MathError::undefined_value);  // 0^0
            }
            return Expr::integer(1);
        }
        if (is_one(exponent)) {
            return base;
        }
    }
    if (is_one(base)) {
        return Expr::integer(1);
    }
    if (is_zero(base) && exp_c) {
        if (exp_c->exact && exp_c->den == 1 && exp_c->num > 0) {
            return Expr::integer(0);
        }
        if (exp_c->as_double() > 0.0) {
            return Expr::integer(0);
        }
        return make_error<Expr>(MathError::division_by_zero);  // 0^(<=0 already handled 0)
    }

    // constant ^ integer-constant  ->  fold
    if (base_c && exp_c && exp_c->exact && exp_c->den == 1) {
        return pow_constant(*base_c, exp_c->num);
    }

    // (v^w)^n = v^(w*n)  when n is an integer constant
    if (exp_c && exp_c->exact && exp_c->den == 1) {
        if (const auto p = get_ref<PowerNode>(base.node().value)) {
            auto inner = simplify_product({p->get().exponent, exponent});
            if (!inner) {
                return inner;
            }
            return simplify_power(p->get().base, *inner);
        }
    }

    return Expr::power(base, exponent);
}

// The operands of a sum or product that combine: like terms by their non-constant part, like
// bases by the base. Matched by structural equality, NOT by the printed form, which is not
// injective (a symbol named "f(x)" would collide with the call f(x) and wrongly fuse).
class Groups {
public:
    struct Group {
        Expr key;
        Expr amount;  // the coefficient, or the exponent
    };

    // The group with this key, if there is one.
    [[nodiscard]] auto find(const Expr& key) -> std::optional<std::reference_wrapper<Group>> {
        if (groups_.size() <= kScanned) {
            const auto it = std::ranges::find_if(groups_, [&key](const Group& g) { return g.key.is_equivalent_to(key); });
            return it == groups_.end() ? std::nullopt : std::optional{std::ref(*it)};
        }
        const auto [first, last] = by_hash_.equal_range(key.structural_hash());
        for (const auto& [hash, index] : std::ranges::subrange(first, last)) {
            if (groups_[index].key.is_equivalent_to(key)) {
                return std::ref(groups_[index]);
            }
        }
        return std::nullopt;
    }

    auto add(Expr key, Expr amount) -> void {
        groups_.push_back({.key = std::move(key), .amount = std::move(amount)});
        if (groups_.size() == kScanned + 1) {
            for (std::size_t i = 0; i < groups_.size(); ++i) {
                by_hash_.emplace(groups_[i].key.structural_hash(), i);
            }
        } else if (groups_.size() > kScanned) {
            by_hash_.emplace(groups_.back().key.structural_hash(), groups_.size() - 1);
        }
    }

    [[nodiscard]] auto all() const -> const std::vector<Group>& { return groups_; }

private:
    // Up to this many groups are searched one by one, which is faster than a table.
    static constexpr std::size_t kScanned = 16;
    std::vector<Group> groups_;  // in the order of first appearance
    std::unordered_multimap<std::size_t, std::size_t> by_hash_;
};

auto simplify_sum(std::vector<Expr> terms) -> Result<Expr> {
    terms = flatten_terms(std::move(terms));  // self-contained: never rely on caller flattening
    Expr constant_sum = Expr::integer(0);
    Groups groups;

    for (const Expr& term : terms) {
        if (is_constant(term)) {
            auto folded = add_constants(constant_sum, term);
            if (!folded) {
                return folded;
            }
            constant_sum = *folded;
            continue;
        }
        auto [coeff, rest] = split_coefficient(term);
        if (const auto group = groups.find(rest)) {
            auto combined = add_constants(group->get().amount, coeff);
            if (!combined) {
                return combined;
            }
            group->get().amount = *std::move(combined);
        } else {
            groups.add(std::move(rest), std::move(coeff));
        }
    }

    std::vector<Expr> result;
    for (const auto& [rest, coeff] : groups.all()) {
        if (is_zero(coeff)) {
            continue;
        }
        if (is_one(coeff)) {
            result.push_back(rest);
        } else {
            auto term = simplify_product({coeff, rest});
            if (!term) {
                return term;
            }
            result.push_back(*term);
        }
    }
    if (!is_zero(constant_sum)) {
        result.push_back(constant_sum);
    }

    if (result.empty()) {
        return Expr::integer(0);
    }
    if (result.size() == 1) {
        return result.front();
    }
    sort_printed(result);
    return Expr::sum(std::move(result));
}

auto simplify_product(std::vector<Expr> factors) -> Result<Expr> {
    factors = flatten_factors(std::move(factors));  // self-contained: flatten nested products
    Expr constant_product = Expr::integer(1);
    Groups groups;

    for (const Expr& factor : factors) {
        if (is_zero(factor)) {
            return Expr::integer(0);  // absorbing element
        }
        if (is_constant(factor)) {
            auto folded = mul_constants(constant_product, factor);
            if (!folded) {
                return folded;
            }
            constant_product = *folded;
            continue;
        }
        auto [base, exponent] = split_base_exponent(factor);
        if (const auto group = groups.find(base)) {
            auto combined = simplify_sum({group->get().amount, exponent});
            if (!combined) {
                return combined;
            }
            group->get().amount = *std::move(combined);
        } else {
            groups.add(std::move(base), std::move(exponent));
        }
    }

    std::vector<Expr> result;
    for (const auto& [base, exponent] : groups.all()) {
        auto factor = simplify_power(base, exponent);
        if (!factor) {
            return factor;
        }
        if (is_one(*factor)) {
            continue;
        }
        result.push_back(*factor);
    }

    if (is_zero(constant_product)) {
        return Expr::integer(0);
    }
    if (result.empty()) {
        return constant_product;
    }
    if (!is_one(constant_product)) {
        result.push_back(constant_product);
    }
    if (result.size() == 1) {
        return result.front();
    }
    sort_printed(result);
    return Expr::product(std::move(result));
}

// Recursively simplify operands, flattening nested sums/products, then apply the
// operator-specific simplification.
auto simplify_node(const Expr& u, ExprMemo& memo) -> Result<Expr> {
    return std::visit(
        [&u, &memo]<typename T>(const T& n) -> Result<Expr> {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                return u;
            } else if constexpr (std::is_same_v<T, ConstantNode>) {
                // normalise pair-form integers (e.g. 4/1 -> 4, 0/1 -> 0)
                if (const auto pr = get_ref<std::pair<std::int64_t, std::int64_t>>(n.value)) {
                    if (pr->get().second == 1) {
                        return Expr::integer(pr->get().first);
                    }
                }
                return u;
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                auto base = simplify_impl(n.base, memo);
                if (!base) {
                    return base;
                }
                auto exponent = simplify_impl(n.exponent, memo);
                if (!exponent) {
                    return exponent;
                }
                return simplify_power(*base, *exponent);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                // Simplify terms concurrently for large subtrees; independent because
                // the tree is immutable (COW). Errors resolved in index order after.
                const bool par = parallel::forks_subtree(u.size());
                auto results = parallel::transform_index_if(
                    par, n.terms.size(),
                    [&](std::size_t i) { return simplify_impl(n.terms[i], memo); });
                std::vector<Expr> terms;
                terms.reserve(results.size());
                for (auto& s : results) {
                    if (!s) {
                        return s;
                    }
                    if (const auto inner = get_ref<AddNode>(s->node().value)) {
                        const AddNode& add = *inner;
                        terms.insert(terms.end(), add.terms.begin(), add.terms.end());
                    } else {
                        terms.push_back(std::move(*s));
                    }
                }
                return simplify_sum(std::move(terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                const bool par = parallel::forks_subtree(u.size());
                auto results = parallel::transform_index_if(
                    par, n.factors.size(),
                    [&](std::size_t i) { return simplify_impl(n.factors[i], memo); });
                std::vector<Expr> factors;
                factors.reserve(results.size());
                for (auto& s : results) {
                    if (!s) {
                        return s;
                    }
                    if (const auto inner = get_ref<MulNode>(s->node().value)) {
                        const MulNode& mul = *inner;
                        factors.insert(factors.end(), mul.factors.begin(), mul.factors.end());
                    } else {
                        factors.push_back(std::move(*s));
                    }
                }
                return simplify_product(std::move(factors));
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                const bool par = parallel::forks_subtree(u.size());
                auto results = parallel::transform_index_if(
                    par, n.args.size(),
                    [&](std::size_t i) { return simplify_impl(n.args[i], memo); });
                std::vector<Expr> args;
                args.reserve(results.size());
                for (auto& s : results) {
                    if (!s) {
                        return s;
                    }
                    args.push_back(std::move(*s));
                }
                return Expr::apply(n.name, std::move(args));
            } else {
                static_assert(always_false<T>, "simplify: unhandled ExprNode kind");
            }
        },
        u.node().value);
}

// Hash-consing wrapper: reuse a cached simplify result for structurally-identical
// subtrees. Small nodes skip the memo (the lookup/lock costs more than recomputing).
auto simplify_impl(const Expr& u, ExprMemo& memo) -> Result<Expr> {
    if (u.size() == 1) {
        return simplify_node(u, memo);
    }
    if (u.size() < memo_threshold) {
        // An operand that did not change is returned itself: comparing shared nodes is free.
        return simplify_node(u, memo).transform([&u](Expr s) { return s.is_equivalent_to(u) ? u : std::move(s); });
    }
    return memo.get_or_compute(u, [&] { return simplify_node(u, memo); });
}

}  // namespace

auto simplify(const Expr& u) -> Result<Expr> {
    // Identical subtrees are simplified once. Only a parallel walk needs more than one shard.
    ExprMemo memo(parallel::forks_subtree(u.size()) ? 64 : 1);
    return simplify_impl(u, memo);
}

}  // namespace nimblecas
