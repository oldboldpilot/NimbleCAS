// NimbleCAS symbolic engine: expression trees and the foundational Cohen
// algorithms (structural equality, FreeOf, Substitute).
// @author Olumuyiwa Oluwasanmi
//
// Expressions are immutable trees of variant nodes shared via CowPtr (Rule 22), so
// copies are cheap and safe to read across threads. No inheritance hierarchy is
// used: a node is a type-safe union (std::variant) to keep structures small and
// cache-friendly (ROADMAP 2.2).

export module nimblecas.symbolic;

import std;
import nimblecas.core;

export namespace nimblecas {

// The variant is wrapped in a struct so that Expr can hold CowPtr<ExprNode> while
// ExprNode is still incomplete (a std::variant alias cannot be forward-declared).
struct ExprNode;

// ---------------------------------------------------------------------------
// Expr — a copy-on-write handle to an immutable expression node.
// ---------------------------------------------------------------------------
class Expr {
public:
    // --- leaf factories ---
    [[nodiscard]] static auto symbol(std::string name) -> Expr;
    [[nodiscard]] static auto integer(std::int64_t value) -> Expr;
    [[nodiscard]] static auto real(double value) -> Expr;
    // Exact rational. Fails with MathError::division_by_zero on a zero denominator
    // (Rule 32); the result is canonicalised (sign on the numerator, reduced by gcd)
    // so structurally-equal fractions like 2/4 and 1/2 compare equivalent.
    [[nodiscard]] static auto rational(std::int64_t numerator, std::int64_t denominator)
        -> Result<Expr>;

    // --- compound factories ---
    [[nodiscard]] static auto sum(std::vector<Expr> terms) -> Expr;
    [[nodiscard]] static auto product(std::vector<Expr> factors) -> Expr;
    [[nodiscard]] static auto power(Expr base, Expr exponent) -> Expr;
    [[nodiscard]] static auto apply(std::string name, std::vector<Expr> args) -> Expr;

    // --- fluent builders (ROADMAP 8 fluent API) ---
    [[nodiscard]] auto add(const Expr& other) const -> Expr;
    [[nodiscard]] auto mul(const Expr& other) const -> Expr;
    [[nodiscard]] auto pow(const Expr& exponent) const -> Expr;

    [[nodiscard]] auto node() const -> const ExprNode& { return node_.read(); }

    // Structural (syntactic) equality — two expressions are equivalent when their
    // trees are identical. Cohen's automatic simplification is what later maps
    // mathematically-equal expressions to identical trees.
    [[nodiscard]] auto is_equivalent_to(const Expr& other) const -> bool;

    [[nodiscard]] auto to_string() const -> std::string;

    // Number of nodes in this subtree, memoised at construction (O(1) query). Drives
    // the cost gate for parallel tree recursion (large subtree -> fork children).
    [[nodiscard]] auto size() const noexcept -> std::size_t { return size_; }

    // Structural hash, memoised at construction (O(1) query): a.is_equivalent_to(b)
    // implies a.structural_hash() == b.structural_hash(). Used to fast-path equality
    // and as the key for hash-consing / memoisation.
    [[nodiscard]] auto structural_hash() const noexcept -> std::size_t { return hash_; }

private:
    explicit Expr(ExprNode value);
    CowPtr<ExprNode> node_;
    std::size_t size_{1};
    std::size_t hash_{0};
};

// The order of a.to_string() and b.to_string(), character by character as unsigned values,
// without building either text: it stops at the first difference and steps over equal operands.
[[nodiscard]] auto compare_printed(const Expr& a, const Expr& b) -> std::strong_ordering;

[[nodiscard]] auto operator==(const Expr& lhs, const Expr& rhs) -> bool {
    return lhs.is_equivalent_to(rhs);
}

// ---------------------------------------------------------------------------
// Node kinds.
// ---------------------------------------------------------------------------
struct SymbolNode {
    std::string name;
};

struct ConstantNode {
    // Integer, IEEE double, or exact rational (numerator, denominator).
    std::variant<std::int64_t, double, std::pair<std::int64_t, std::int64_t>> value;
};

struct AddNode {
    std::vector<Expr> terms;
};

struct MulNode {
    std::vector<Expr> factors;
};

struct PowerNode {
    Expr base;
    Expr exponent;
};

struct FunctionNode {
    std::string name;
    std::vector<Expr> args;
};

struct ExprNode {
    std::variant<SymbolNode, ConstantNode, AddNode, MulNode, PowerNode, FunctionNode> value;
};

// ---------------------------------------------------------------------------
// Cohen algorithms.
// ---------------------------------------------------------------------------

// FreeOf(u, t): true iff expression u does not contain the sub-expression t.
[[nodiscard]] auto free_of(const Expr& u, const Expr& t) -> bool;

// Substitute(u, t, r): replace every occurrence of the sub-expression t in u with r.
[[nodiscard]] auto substitute(const Expr& u, const Expr& t, const Expr& r) -> Expr;

// Structural hash consistent with is_equivalent_to: a == b implies
// hash_value(a) == hash_value(b). Used for the Python __hash__ and, later, for
// hash-consing (ROADMAP 6.2).
[[nodiscard]] auto hash_value(const Expr& u) -> std::size_t;

}  // namespace nimblecas
