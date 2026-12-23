// NimbleCAS symbolic engine -- implementation unit of nimblecas.symbolic.
// @author Olumuyiwa Oluwasanmi

module nimblecas.symbolic;

import std;
import nimblecas.core;
import nimblecas.parallel;

namespace nimblecas {

namespace {

// Dependent-false helper so a non-exhaustive std::visit chain fails to compile
// (rather than silently running off the end of a non-void lambda → UB) if a new
// ExprNode alternative is added without updating every visitor.
template <typename...>
inline constexpr bool always_false = false;

[[nodiscard]] auto vectors_equivalent(const std::vector<Expr>& a, const std::vector<Expr>& b)
    -> bool {
    return a.size() == b.size() &&
           std::ranges::equal(a, b, [](const Expr& x, const Expr& y) {
               return x.is_equivalent_to(y);
           });
}

// Structural (syntactic) equality of constants: doubles are compared bitwise so a
// NaN leaf is equivalent to itself and +0.0/-0.0 stay distinct, keeping equality
// syntactic rather than delegating to IEEE float semantics.
[[nodiscard]] auto constant_equal(const ConstantNode& a, const ConstantNode& b) -> bool {
    if (a.value.index() != b.value.index()) {
        return false;
    }
    return std::visit(
        [&b]<typename V>(const V& x) -> bool {
            const V& y = std::get<V>(b.value);
            if constexpr (std::is_same_v<V, double>) {
                return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y);
            } else {
                return x == y;  // std::int64_t or std::pair<int64,int64>
            }
        },
        a.value);
}

[[nodiscard]] auto hash_combine(std::size_t seed, std::size_t value) -> std::size_t {
    return seed ^ (value + 0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U));
}

// Hash of a constant, consistent with constant_equal (doubles hashed bitwise).
[[nodiscard]] auto hash_constant(const ConstantNode& c) -> std::size_t {
    const std::size_t kind = std::hash<std::size_t>{}(c.value.index());
    const std::size_t payload = std::visit(
        []<typename V>(const V& v) -> std::size_t {
            if constexpr (std::is_same_v<V, double>) {
                return std::hash<std::uint64_t>{}(std::bit_cast<std::uint64_t>(v));
            } else if constexpr (std::is_same_v<V, std::int64_t>) {
                return std::hash<std::int64_t>{}(v);
            } else {  // std::pair<int64,int64>
                return hash_combine(std::hash<std::int64_t>{}(v.first),
                                    std::hash<std::int64_t>{}(v.second));
            }
        },
        c.value);
    return hash_combine(kind, payload);
}

}  // namespace

namespace {

// Subtree node count = 1 + sum of children's (already-memoised) sizes.
[[nodiscard]] auto compute_size(const ExprNode& node) -> std::size_t {
    return std::visit(
        []<typename T>(const T& n) -> std::size_t {
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return 1;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                std::size_t s = 1;
                for (const Expr& e : n.terms) s += e.size();
                return s;
            } else if constexpr (std::is_same_v<T, MulNode>) {
                std::size_t s = 1;
                for (const Expr& e : n.factors) s += e.size();
                return s;
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return 1 + n.base.size() + n.exponent.size();
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                std::size_t s = 1;
                for (const Expr& e : n.args) s += e.size();
                return s;
            } else {
                static_assert(always_false<T>, "compute_size: unhandled ExprNode kind");
            }
        },
        node.value);
}

// Structural hash from the node kind + children's already-memoised hashes (O(1) per
// child). Consistent with is_equivalent_to (doubles hashed bitwise via hash_constant).
[[nodiscard]] auto compute_hash(const ExprNode& node) -> std::size_t {
    std::size_t seed = std::hash<std::size_t>{}(node.value.index());
    std::visit(
        [&seed]<typename T>(const T& n) {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                seed = hash_combine(seed, std::hash<std::string>{}(n.name));
            } else if constexpr (std::is_same_v<T, ConstantNode>) {
                seed = hash_combine(seed, hash_constant(n));
            } else if constexpr (std::is_same_v<T, AddNode>) {
                for (const Expr& e : n.terms) seed = hash_combine(seed, e.structural_hash());
            } else if constexpr (std::is_same_v<T, MulNode>) {
                for (const Expr& e : n.factors) seed = hash_combine(seed, e.structural_hash());
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                seed = hash_combine(seed, n.base.structural_hash());
                seed = hash_combine(seed, n.exponent.structural_hash());
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                seed = hash_combine(seed, std::hash<std::string>{}(n.name));
                for (const Expr& e : n.args) seed = hash_combine(seed, e.structural_hash());
            } else {
                static_assert(always_false<T>, "compute_hash: unhandled ExprNode kind");
            }
        },
        node.value);
    return seed;
}

}  // namespace

Expr::Expr(ExprNode value) : node_(CowPtr<ExprNode>::make(std::move(value))) {
    const ExprNode& n = node_.read();
    size_ = compute_size(n);
    hash_ = compute_hash(n);
}

auto Expr::symbol(std::string name) -> Expr {
    return Expr(ExprNode{.value = SymbolNode{.name = std::move(name)}});
}

auto Expr::integer(std::int64_t value) -> Expr {
    return Expr(ExprNode{.value = ConstantNode{.value = value}});
}

auto Expr::real(double value) -> Expr {
    return Expr(ExprNode{.value = ConstantNode{.value = value}});
}

auto Expr::rational(std::int64_t numerator, std::int64_t denominator) -> Result<Expr> {
    if (denominator == 0) {
        return make_error<Expr>(MathError::division_by_zero);
    }
    // Negating INT64_MIN is signed-overflow UB, and std::gcd takes absolute values
    // so INT64_MIN would overflow inside it too. Reject both up front (Rule 32).
    constexpr std::int64_t int64_min = std::numeric_limits<std::int64_t>::min();
    if (numerator == int64_min || denominator == int64_min) {
        return make_error<Expr>(MathError::overflow);
    }
    if (denominator < 0) {  // keep the sign on the numerator
        numerator = -numerator;
        denominator = -denominator;
    }
    const std::int64_t divisor = std::gcd(numerator, denominator);
    if (divisor > 1) {
        numerator /= divisor;
        denominator /= divisor;
    }
    return Expr(ExprNode{
        .value = ConstantNode{.value = std::pair{numerator, denominator}}});
}

auto Expr::sum(std::vector<Expr> terms) -> Expr {
    return Expr(ExprNode{.value = AddNode{.terms = std::move(terms)}});
}

auto Expr::product(std::vector<Expr> factors) -> Expr {
    return Expr(ExprNode{.value = MulNode{.factors = std::move(factors)}});
}

auto Expr::power(Expr base, Expr exponent) -> Expr {
    return Expr(ExprNode{
        .value = PowerNode{.base = std::move(base), .exponent = std::move(exponent)}});
}

auto Expr::apply(std::string name, std::vector<Expr> args) -> Expr {
    return Expr(ExprNode{
        .value = FunctionNode{.name = std::move(name), .args = std::move(args)}});
}

auto Expr::add(const Expr& other) const -> Expr { return Expr::sum({*this, other}); }
auto Expr::mul(const Expr& other) const -> Expr { return Expr::product({*this, other}); }
auto Expr::pow(const Expr& exponent) const -> Expr { return Expr::power(*this, exponent); }

auto Expr::is_equivalent_to(const Expr& other) const -> bool {
    const ExprNode& a = node_.read();
    const ExprNode& b = other.node_.read();
    if (&a == &b) {
        return true;  // same shared node (COW) — structurally identical, O(1)
    }
    if (hash_ != other.hash_) {
        return false;  // different structural hash cannot be equivalent, O(1)
    }
    if (a.value.index() != b.value.index()) {
        return false;
    }
    return std::visit(
        [&b]<typename T>(const T& lhs) -> bool {
            const T& rhs = std::get<T>(b.value);
            if constexpr (std::is_same_v<T, SymbolNode>) {
                return lhs.name == rhs.name;
            } else if constexpr (std::is_same_v<T, ConstantNode>) {
                return constant_equal(lhs, rhs);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return vectors_equivalent(lhs.terms, rhs.terms);
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return vectors_equivalent(lhs.factors, rhs.factors);
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return lhs.base.is_equivalent_to(rhs.base) &&
                       lhs.exponent.is_equivalent_to(rhs.exponent);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                return lhs.name == rhs.name && vectors_equivalent(lhs.args, rhs.args);
            } else {
                static_assert(always_false<T>, "is_equivalent_to: unhandled ExprNode kind");
            }
        },
        a.value);
}

namespace {

// A ConstantNode holding an exact rational a/b (as opposed to an int64 or double).
[[nodiscard]] auto is_rational_constant(const Expr& e) -> bool {
    if (const auto c = get_ref<ConstantNode>(e.node().value)) {
        return std::holds_alternative<std::pair<std::int64_t, std::int64_t>>(c->get().value);
    }
    return false;
}

// A ConstantNode with a strictly negative value (int, double, or rational numerator).
[[nodiscard]] auto is_negative_constant(const Expr& e) -> bool {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return false;
    }
    return std::visit(
        [](const auto& v) -> bool {
            using V = std::decay_t<decltype(v)>;
            if constexpr (std::is_same_v<V, std::pair<std::int64_t, std::int64_t>>) {
                return v.first < 0;
            } else {
                return v < 0;
            }
        },
        c->get().value);
}

// The BASE of a printed power `base^exp` needs explicit parentheses when its bare rendering
// would otherwise bind wrong: a rational (`1/2^x` -> `1/(2^x)`), a negative constant
// (`-2^x` -> `-(2^x)`), or a nested power (`a^b^c` -> right-assoc `a^(b^c)`). Sums and
// products already self-parenthesize in to_string, so they are safe.
[[nodiscard]] auto power_base_needs_parens(const Expr& e) -> bool {
    return std::holds_alternative<PowerNode>(e.node().value) || is_rational_constant(e) ||
           is_negative_constant(e);
}

// The EXPONENT needs parentheses only for a rational (`x^1/2` -> `(x^1)/2`); a negative
// constant is fine (`x^-2` parses as x^(-2) via unary minus), a nested power is the desired
// right-assoc form (`x^y^z` = x^(y^z)), and sums/products self-parenthesize.
[[nodiscard]] auto power_exp_needs_parens(const Expr& e) -> bool {
    return is_rational_constant(e);
}

auto append_constant(std::string& out, const ConstantNode& c) -> void {
    std::visit(
        [&out]<typename V>(const V& v) {
            if constexpr (std::is_same_v<V, std::pair<std::int64_t, std::int64_t>>) {
                std::format_to(std::back_inserter(out), "{}/{}", v.first, v.second);
            } else {
                std::format_to(std::back_inserter(out), "{}", v);
            }
        },
        c.value);
}

// The printed form, one piece at a time, so that two forms can be compared without building them.
// The expression must outlive the walk.
class PrintedWalk {
public:
    explicit PrintedWalk(const Expr& e) { frames_.push_back({.node = std::cref(e), .step = 0}); }
    PrintedWalk(const PrintedWalk&) = delete;
    auto operator=(const PrintedWalk&) -> PrintedWalk& = delete;

    // The text that is ready; empty when advance() has to be called first.
    [[nodiscard]] auto text() const -> std::string_view { return text_; }
    auto consume(std::size_t count) -> void { text_.remove_prefix(count); }

    [[nodiscard]] auto finished() const -> bool { return text_.empty() && frames_.empty(); }
    [[nodiscard]] auto at_start_of_node() const -> bool {
        return text_.empty() && !frames_.empty() && frames_.back().step == 0;
    }
    // Only at the start of a node.
    [[nodiscard]] auto node() const -> const Expr& { return frames_.back().node; }
    auto skip_node() -> void { frames_.pop_back(); }

    // One step: some text (possibly none), or the descent into an operand.
    auto advance() -> void;

private:
    struct Frame {
        std::reference_wrapper<const Expr> node;
        std::size_t step;
    };

    auto leaf(std::string_view text) -> void {
        text_ = text;
        frames_.pop_back();
    }
    auto enter(const Expr& child) -> void { frames_.push_back({.node = std::cref(child), .step = 0}); }
    // Step 0 prints `open`, the odd steps an operand and the others what follows it.
    auto list(std::size_t step, std::string_view open, const std::vector<Expr>& items, std::string_view separator)
        -> void;
    auto power(std::size_t step, const PowerNode& p) -> void;

    std::vector<Frame> frames_;
    std::string constant_;  // backs text_ for a constant
    std::string_view text_;
};

auto PrintedWalk::list(std::size_t step, std::string_view open, const std::vector<Expr>& items,
                       std::string_view separator) -> void {
    if (step == 0) {
        text_ = open;
        return;
    }
    const std::size_t index = (step - 1) / 2;
    if (index >= items.size()) {
        leaf(")");  // an empty list
    } else if (step % 2 == 1) {
        enter(items[index]);
    } else if (index + 1 < items.size()) {
        text_ = separator;
    } else {
        leaf(")");
    }
}

auto PrintedWalk::power(std::size_t step, const PowerNode& p) -> void {
    const bool base_parens = power_base_needs_parens(p.base);
    const bool exponent_parens = power_exp_needs_parens(p.exponent);
    switch (step) {
        case 0: text_ = base_parens ? "(" : ""; break;
        case 1: enter(p.base); break;
        case 2: text_ = base_parens ? ")^" : "^"; break;
        case 3: text_ = exponent_parens ? "(" : ""; break;
        case 4: enter(p.exponent); break;
        default: leaf(exponent_parens ? ")" : ""); break;
    }
}

auto PrintedWalk::advance() -> void {
    const Expr& e = frames_.back().node;
    const std::size_t step = frames_.back().step++;
    std::visit(
        [&]<typename T>(const T& n) {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                leaf(n.name);
            } else if constexpr (std::is_same_v<T, ConstantNode>) {
                constant_.clear();
                append_constant(constant_, n);
                leaf(constant_);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                list(step, "(", n.terms, " + ");
            } else if constexpr (std::is_same_v<T, MulNode>) {
                list(step, "(", n.factors, " * ");
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                power(step, n);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                if (step == 0) {
                    text_ = n.name;
                } else {
                    list(step - 1, "(", n.args, ", ");
                }
            } else {
                static_assert(always_false<T>, "PrintedWalk: unhandled ExprNode kind");
            }
        },
        e.node().value);
}

}  // namespace

auto Expr::to_string() const -> std::string {
    std::string out;
    PrintedWalk walk(*this);
    while (!walk.finished()) {
        if (walk.text().empty()) {
            walk.advance();
        } else {
            out += walk.text();
            walk.consume(walk.text().size());
        }
    }
    return out;
}

auto compare_printed(const Expr& a, const Expr& b) -> std::strong_ordering {
    PrintedWalk left(a);
    PrintedWalk right(b);
    const auto between_nodes = [](const PrintedWalk& w) {
        return w.text().empty() && !w.finished() && !w.at_start_of_node();
    };
    while (true) {
        if (between_nodes(left)) {
            left.advance();
        } else if (between_nodes(right)) {
            right.advance();
        } else if (left.at_start_of_node() && right.at_start_of_node() &&
                   left.node().is_equivalent_to(right.node())) {
            left.skip_node();  // equal operands print the same text
            right.skip_node();
        } else if (left.at_start_of_node()) {
            left.advance();
        } else if (right.at_start_of_node()) {
            right.advance();
        } else if (left.finished() || right.finished()) {
            return right.finished() <=> left.finished();
        } else {
            const std::size_t shared = std::min(left.text().size(), right.text().size());
            const auto order = left.text().substr(0, shared) <=> right.text().substr(0, shared);
            if (order != 0) {
                return order;
            }
            left.consume(shared);
            right.consume(shared);
        }
    }
}

auto free_of(const Expr& u, const Expr& t) -> bool {
    if (u.is_equivalent_to(t)) {
        return false;
    }
    return std::visit(
        [&t]<typename T>(const T& n) -> bool {
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return true;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return std::ranges::all_of(n.terms,
                                           [&t](const Expr& e) { return free_of(e, t); });
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return std::ranges::all_of(n.factors,
                                           [&t](const Expr& e) { return free_of(e, t); });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return free_of(n.base, t) && free_of(n.exponent, t);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                return std::ranges::all_of(n.args,
                                           [&t](const Expr& e) { return free_of(e, t); });
            } else {
                static_assert(always_false<T>, "free_of: unhandled ExprNode kind");
            }
        },
        u.node().value);
}

auto substitute(const Expr& u, const Expr& t, const Expr& r) -> Expr {
    if (u.is_equivalent_to(t)) {
        return r;
    }
    return std::visit(
        [&](const auto& n) -> Expr {
            using T = std::decay_t<decltype(n)>;
            if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
                return u;  // leaf that is not t itself: unchanged
            } else if constexpr (std::is_same_v<T, AddNode>) {
                // Children are independent -> cost-gated parallel map (immutable tree).
                const bool par = parallel::forks_subtree(u.size());
                auto out = parallel::transform_index_if(
                    par, n.terms.size(),
                    [&](std::size_t i) { return substitute(n.terms[i], t, r); });
                return Expr::sum(std::move(out));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                const bool par = parallel::forks_subtree(u.size());
                auto out = parallel::transform_index_if(
                    par, n.factors.size(),
                    [&](std::size_t i) { return substitute(n.factors[i], t, r); });
                return Expr::product(std::move(out));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return Expr::power(substitute(n.base, t, r), substitute(n.exponent, t, r));
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                const bool par = parallel::forks_subtree(u.size());
                auto out = parallel::transform_index_if(
                    par, n.args.size(),
                    [&](std::size_t i) { return substitute(n.args[i], t, r); });
                return Expr::apply(n.name, std::move(out));
            } else {
                static_assert(always_false<T>, "substitute: unhandled ExprNode kind");
            }
        },
        u.node().value);
}

// O(1): the structural hash is memoised on each Expr at construction (compute_hash).
auto hash_value(const Expr& u) -> std::size_t { return u.structural_hash(); }

}  // namespace nimblecas
