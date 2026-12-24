// The implementation of nimblecas.quantum.
// @author Olumuyiwa Oluwasanmi

module nimblecas.quantum;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;   // Rational (exposed by Complex::real()/imag())
import nimblecas.complex;   // exact Gaussian-rational scalar coefficients

namespace nimblecas {

namespace {

// Dependent-false helper so a non-exhaustive std::visit chain fails to COMPILE if a new
// OpNode alternative is added without updating every visitor (mirrors symbolic.cppm).
template <typename...>
inline constexpr bool always_false = false;

[[nodiscard]] auto hash_combine(std::size_t seed, std::size_t value) -> std::size_t {
    return seed ^ (value + 0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U));
}

// Hash of an exact Complex, consistent with Complex::operator== (field-wise on the two
// canonical Rational parts).
[[nodiscard]] auto hash_complex(const Complex& c) -> std::size_t {
    const Rational re = c.real();
    const Rational im = c.imag();
    std::size_t h = std::hash<std::int64_t>{}(re.numerator());
    h = hash_combine(h, std::hash<std::int64_t>{}(re.denominator()));
    h = hash_combine(h, std::hash<std::int64_t>{}(im.numerator()));
    h = hash_combine(h, std::hash<std::int64_t>{}(im.denominator()));
    return h;
}

[[nodiscard]] auto vectors_equivalent(const std::vector<Op>& a, const std::vector<Op>& b)
    -> bool {
    return a.size() == b.size() &&
           std::ranges::equal(a, b,
                              [](const Op& x, const Op& y) { return x.is_equivalent_to(y); });
}

// Conjugate a scalar for the total `dagger`. conjugate() only negates the imaginary part,
// which overflows ONLY when that part is exactly INT64_MIN (its negation is unrepresentable).
// Rational::from_int can construct such a value (it bypasses Rational::make's INT64_MIN
// rejection), so this IS reachable for a caller that violates the documented precondition
// against INT64_MIN scalar parts (see the module header). There is no representable conjugate
// in that case, so the fallback returns the part unchanged (a saturating no-op on a degenerate
// input) rather than fabricating a wrong value; every non-degenerate scalar conjugates exactly.
[[nodiscard]] auto conj(const Complex& c) -> Complex { return c.conjugate().value_or(c); }

[[nodiscard]] auto one_scalar() -> Complex { return Complex::from_int(1); }

[[nodiscard]] auto join(const std::vector<Op>& items, std::string_view sep) -> std::string;

}  // namespace

// --- size / hash memoisation (needs a complete OpNode) ---
namespace {

[[nodiscard]] auto compute_size(const OpNode& node) -> std::size_t {
    return std::visit(
        []<typename T>(const T& n) -> std::size_t {
            if constexpr (std::is_same_v<T, OpSymbolNode> || std::is_same_v<T, OpScalarNode> ||
                          std::is_same_v<T, OpIdentityNode> || std::is_same_v<T, OpKetNode> ||
                          std::is_same_v<T, OpBraNode>) {
                return 1;
            } else if constexpr (std::is_same_v<T, OpSumNode>) {
                std::size_t s = 1;
                for (const Op& e : n.terms) s += e.size();
                return s;
            } else if constexpr (std::is_same_v<T, OpProductNode>) {
                std::size_t s = 1;
                for (const Op& e : n.factors) s += e.size();
                return s;
            } else if constexpr (std::is_same_v<T, OpScaleNode>) {
                return 1 + n.operand.size();
            } else {
                static_assert(always_false<T>, "compute_size: unhandled OpNode kind");
            }
        },
        node.value);
}

[[nodiscard]] auto compute_hash(const OpNode& node) -> std::size_t {
    std::size_t seed = std::hash<std::size_t>{}(node.value.index());
    std::visit(
        [&seed]<typename T>(const T& n) {
            if constexpr (std::is_same_v<T, OpSymbolNode>) {
                seed = hash_combine(seed, std::hash<std::string>{}(n.name));
                seed = hash_combine(seed, std::hash<bool>{}(n.adjoint));
                seed = hash_combine(seed, std::hash<bool>{}(n.self_adjoint));
                seed = hash_combine(seed, std::hash<bool>{}(n.unitary));
            } else if constexpr (std::is_same_v<T, OpScalarNode>) {
                seed = hash_combine(seed, hash_complex(n.value));
            } else if constexpr (std::is_same_v<T, OpIdentityNode>) {
                // no payload
            } else if constexpr (std::is_same_v<T, OpKetNode> || std::is_same_v<T, OpBraNode>) {
                seed = hash_combine(seed, std::hash<std::string>{}(n.name));
            } else if constexpr (std::is_same_v<T, OpSumNode>) {
                for (const Op& e : n.terms) seed = hash_combine(seed, e.structural_hash());
            } else if constexpr (std::is_same_v<T, OpProductNode>) {
                for (const Op& e : n.factors) seed = hash_combine(seed, e.structural_hash());
            } else if constexpr (std::is_same_v<T, OpScaleNode>) {
                seed = hash_combine(seed, hash_complex(n.coeff));
                seed = hash_combine(seed, n.operand.structural_hash());
            } else {
                static_assert(always_false<T>, "compute_hash: unhandled OpNode kind");
            }
        },
        node.value);
    return seed;
}

}  // namespace

Op::Op(OpNode value) : node_(CowPtr<OpNode>::make(std::move(value))) {
    const OpNode& n = node_.read();
    size_ = compute_size(n);
    hash_ = compute_hash(n);
}

// --- leaf / compound factories ---
auto Op::symbol(std::string name) -> Op {
    return Op(OpNode{.value = OpSymbolNode{.name = std::move(name)}});
}
auto Op::self_adjoint_symbol(std::string name) -> Op {
    return Op(OpNode{
        .value = OpSymbolNode{.name = std::move(name), .adjoint = false, .self_adjoint = true}});
}
auto Op::make_symbol(std::string name, bool adjoint, bool self_adj, bool unitary) -> Op {
    // A Hermitian symbol is its own adjoint, so it never carries the A† flag.
    return Op(OpNode{.value = OpSymbolNode{.name = std::move(name),
                                           .adjoint = self_adj ? false : adjoint,
                                           .self_adjoint = self_adj,
                                           .unitary = unitary}});
}
auto Op::unitary_symbol(std::string name) -> Op {
    return Op(OpNode{.value = OpSymbolNode{.name = std::move(name), .unitary = true}});
}
auto Op::scalar(Complex value) -> Op {
    return Op(OpNode{.value = OpScalarNode{.value = value}});
}
auto Op::identity() -> Op { return Op(OpNode{.value = OpIdentityNode{}}); }
auto Op::ket(std::string name) -> Op {
    return Op(OpNode{.value = OpKetNode{.name = std::move(name)}});
}
auto Op::bra(std::string name) -> Op {
    return Op(OpNode{.value = OpBraNode{.name = std::move(name)}});
}
auto Op::sum(std::vector<Op> terms) -> Op {
    return Op(OpNode{.value = OpSumNode{.terms = std::move(terms)}});
}
auto Op::product(std::vector<Op> factors) -> Op {
    return Op(OpNode{.value = OpProductNode{.factors = std::move(factors)}});
}
auto Op::scaled(Complex coeff, Op operand) -> Op {
    return Op(OpNode{.value = OpScaleNode{.coeff = coeff, .operand = std::move(operand)}});
}

// --- structural equality ---
auto Op::is_equivalent_to(const Op& other) const -> bool {
    const OpNode& a = node_.read();
    const OpNode& b = other.node_.read();
    if (&a == &b) {
        return true;  // same shared node (COW), O(1)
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
            if constexpr (std::is_same_v<T, OpSymbolNode>) {
                return lhs.name == rhs.name && lhs.adjoint == rhs.adjoint &&
                       lhs.self_adjoint == rhs.self_adjoint && lhs.unitary == rhs.unitary;
            } else if constexpr (std::is_same_v<T, OpScalarNode>) {
                return lhs.value == rhs.value;
            } else if constexpr (std::is_same_v<T, OpIdentityNode>) {
                return true;
            } else if constexpr (std::is_same_v<T, OpKetNode> || std::is_same_v<T, OpBraNode>) {
                return lhs.name == rhs.name;
            } else if constexpr (std::is_same_v<T, OpSumNode>) {
                return vectors_equivalent(lhs.terms, rhs.terms);
            } else if constexpr (std::is_same_v<T, OpProductNode>) {
                return vectors_equivalent(lhs.factors, rhs.factors);
            } else if constexpr (std::is_same_v<T, OpScaleNode>) {
                return lhs.coeff == rhs.coeff && lhs.operand.is_equivalent_to(rhs.operand);
            } else {
                static_assert(always_false<T>, "is_equivalent_to: unhandled OpNode kind");
            }
        },
        a.value);
}

// --- to_string ---
auto Op::to_string() const -> std::string {
    return std::visit(
        []<typename T>(const T& n) -> std::string {
            if constexpr (std::is_same_v<T, OpSymbolNode>) {
                return n.adjoint ? n.name + "†" : n.name;
            } else if constexpr (std::is_same_v<T, OpScalarNode>) {
                return std::format("({})", n.value.to_string());
            } else if constexpr (std::is_same_v<T, OpIdentityNode>) {
                return "I";
            } else if constexpr (std::is_same_v<T, OpKetNode>) {
                return std::format("|{}>", n.name);
            } else if constexpr (std::is_same_v<T, OpBraNode>) {
                return std::format("<{}|", n.name);
            } else if constexpr (std::is_same_v<T, OpSumNode>) {
                return std::format("({})", join(n.terms, " + "));
            } else if constexpr (std::is_same_v<T, OpProductNode>) {
                return std::format("({})", join(n.factors, " "));
            } else if constexpr (std::is_same_v<T, OpScaleNode>) {
                return std::format("({})*{}", n.coeff.to_string(), n.operand.to_string());
            } else {
                static_assert(always_false<T>, "to_string: unhandled OpNode kind");
            }
        },
        node().value);
}

namespace {

auto join(const std::vector<Op>& items, std::string_view sep) -> std::string {
    std::string out;
    for (std::size_t i = 0; i < items.size(); ++i) {
        if (i != 0) {
            out += sep;
        }
        out += items[i].to_string();
    }
    return out;
}

}  // namespace

// --- free-function builders ---
auto op_symbol(std::string name) -> Op { return Op::symbol(std::move(name)); }
auto self_adjoint(std::string name) -> Op { return Op::self_adjoint_symbol(std::move(name)); }
auto op_scalar(Complex value) -> Op { return Op::scalar(value); }
auto identity() -> Op { return Op::identity(); }
auto ket(std::string name) -> Op { return Op::ket(std::move(name)); }
auto bra(std::string name) -> Op { return Op::bra(std::move(name)); }

namespace {

// Flatten one level of an existing sum/product so builders keep trees shallow (normal_form
// would flatten regardless, but shallow trees read better and hash faster).
[[nodiscard]] auto sum_terms_of(const Op& a) -> std::vector<Op> {
    if (const auto s = get_ref<OpSumNode>(a.node().value)) {
        return s->get().terms;
    }
    return {a};
}
[[nodiscard]] auto product_factors_of(const Op& a) -> std::vector<Op> {
    if (const auto p = get_ref<OpProductNode>(a.node().value)) {
        return p->get().factors;
    }
    return {a};
}

}  // namespace

auto add(const Op& a, const Op& b) -> Op {
    std::vector<Op> terms = sum_terms_of(a);
    std::vector<Op> rhs = sum_terms_of(b);
    terms.insert(terms.end(), rhs.begin(), rhs.end());
    return Op::sum(std::move(terms));
}

auto scale(const Complex& c, const Op& a) -> Op { return Op::scaled(c, a); }

auto multiply(const Op& a, const Op& b) -> Op {
    std::vector<Op> factors = product_factors_of(a);
    std::vector<Op> rhs = product_factors_of(b);
    factors.insert(factors.end(), rhs.begin(), rhs.end());
    return Op::product(std::move(factors));
}

auto negate(const Op& a) -> Op { return Op::scaled(Complex::from_int(-1), a); }

auto subtract(const Op& a, const Op& b) -> Op { return add(a, negate(b)); }

auto commutator(const Op& a, const Op& b) -> Op {
    return subtract(multiply(a, b), multiply(b, a));  // AB - BA
}

auto anticommutator(const Op& a, const Op& b) -> Op {
    return add(multiply(a, b), multiply(b, a));  // AB + BA
}

// --- dagger / adjoint ---
auto dagger(const Op& a) -> Op {
    return std::visit(
        [&a]<typename T>(const T& n) -> Op {
            if constexpr (std::is_same_v<T, OpSymbolNode>) {
                if (n.self_adjoint) {
                    return a;  // Hermitian: fixed point of dagger
                }
                // Toggle the A† form, preserving the unitary tag (U ↔ U†).
                return Op::make_symbol(n.name, !n.adjoint, false, n.unitary);
            } else if constexpr (std::is_same_v<T, OpScalarNode>) {
                return Op::scalar(conj(n.value));  // scalars conjugate
            } else if constexpr (std::is_same_v<T, OpIdentityNode>) {
                return a;  // I† = I
            } else if constexpr (std::is_same_v<T, OpKetNode>) {
                return Op::bra(n.name);  // (|k>)† = <k|
            } else if constexpr (std::is_same_v<T, OpBraNode>) {
                return Op::ket(n.name);  // (<b|)† = |b>
            } else if constexpr (std::is_same_v<T, OpSumNode>) {
                std::vector<Op> out;
                out.reserve(n.terms.size());
                for (const Op& e : n.terms) out.push_back(dagger(e));  // (A+B)† = A†+B†
                return Op::sum(std::move(out));
            } else if constexpr (std::is_same_v<T, OpProductNode>) {
                std::vector<Op> out;
                out.reserve(n.factors.size());
                // (A·B·…·Z)† = Z†·…·B†·A† — REVERSE the factor order.
                for (const Op& e : n.factors | std::views::reverse) out.push_back(dagger(e));
                return Op::product(std::move(out));
            } else if constexpr (std::is_same_v<T, OpScaleNode>) {
                return Op::scaled(conj(n.coeff), dagger(n.operand));  // (cA)† = conj(c)A†
            } else {
                static_assert(always_false<T>, "dagger: unhandled OpNode kind");
            }
        },
        a.node().value);
}

// --- normal_form ---
namespace {

// A single generator inside a monomial: a non-commuting operator symbol, a ket, or a bra.
struct Atom {
    enum class Kind : std::uint8_t { Symbol, Ket, Bra };
    Kind kind;
    std::string name;
    bool adjoint = false;
    bool self_adjoint = false;
    bool unitary = false;

    [[nodiscard]] auto operator==(const Atom& o) const -> bool = default;
    // Deterministic total order (flags last so they never split a genuine collision).
    [[nodiscard]] auto key() const {
        return std::tuple{static_cast<std::uint8_t>(kind), std::string_view{name}, adjoint,
                          self_adjoint, unitary};
    }
};

// An ordered monomial (empty == identity) carrying an exact Complex coefficient.
struct Term {
    std::vector<Atom> mono;
    Complex coeff;
};

[[nodiscard]] auto mono_less(const std::vector<Atom>& a, const std::vector<Atom>& b) -> bool {
    return std::ranges::lexicographical_compare(
        a, b, [](const Atom& x, const Atom& y) { return x.key() < y.key(); });
}
[[nodiscard]] auto mono_equal(const std::vector<Atom>& a, const std::vector<Atom>& b) -> bool {
    return a == b;
}

// Flatten an Op into an (uncollected) list of coefficient·monomial terms, distributing
// products over sums and folding scalars. Complex arithmetic threads the Result railway.
[[nodiscard]] auto to_terms(const Op& a) -> Result<std::vector<Term>> {
    return std::visit(
        [&a]<typename T>(const T& n) -> Result<std::vector<Term>> {
            if constexpr (std::is_same_v<T, OpSymbolNode>) {
                return std::vector<Term>{
                    Term{.mono = {Atom{.kind = Atom::Kind::Symbol,
                                       .name = n.name,
                                       .adjoint = n.adjoint,
                                       .self_adjoint = n.self_adjoint,
                                       .unitary = n.unitary}},
                         .coeff = one_scalar()}};
            } else if constexpr (std::is_same_v<T, OpScalarNode>) {
                return std::vector<Term>{Term{.mono = {}, .coeff = n.value}};  // c·I
            } else if constexpr (std::is_same_v<T, OpIdentityNode>) {
                return std::vector<Term>{Term{.mono = {}, .coeff = one_scalar()}};
            } else if constexpr (std::is_same_v<T, OpKetNode>) {
                return std::vector<Term>{
                    Term{.mono = {Atom{.kind = Atom::Kind::Ket, .name = n.name}},
                         .coeff = one_scalar()}};
            } else if constexpr (std::is_same_v<T, OpBraNode>) {
                return std::vector<Term>{
                    Term{.mono = {Atom{.kind = Atom::Kind::Bra, .name = n.name}},
                         .coeff = one_scalar()}};
            } else if constexpr (std::is_same_v<T, OpSumNode>) {
                std::vector<Term> out;
                return try_for_each(n.terms, [&](const Op& e) -> Result<void> {
                    return to_terms(e).transform([&](auto ts) {
                        out.insert(out.end(), std::make_move_iterator(ts.begin()),
                                   std::make_move_iterator(ts.end()));
                    });
                }).and_then([&]() -> Result<std::vector<Term>> { return std::move(out); });
            } else if constexpr (std::is_same_v<T, OpScaleNode>) {
                return to_terms(n.operand).and_then([&](auto ts) -> Result<std::vector<Term>> {
                    return try_for_each(ts, [&](Term& t) -> Result<void> {
                        return n.coeff.multiply(t.coeff).transform(assign_to(t.coeff));
                    }).and_then([&]() -> Result<std::vector<Term>> { return std::move(ts); });
                });
            } else if constexpr (std::is_same_v<T, OpProductNode>) {
                // Distribute the ordered product: acc starts as the identity monomial and,
                // for each factor, forms the order-preserving Cartesian concatenation.
                std::vector<Term> acc{Term{.mono = {}, .coeff = one_scalar()}};
                return try_for_each(n.factors, [&](const Op& f) -> Result<void> {
                    return to_terms(f).and_then([&](const auto& fs) -> Result<void> {
                        std::vector<Term> next;
                        next.reserve(acc.size() * fs.size());
                        return try_for_each(acc, [&](const Term& left) -> Result<void> {
                            return try_for_each(fs, [&](const Term& right) -> Result<void> {
                                return left.coeff.multiply(right.coeff).transform([&](const auto& c) {
                                    std::vector<Atom> mono = left.mono;  // left factors first (order kept)
                                    mono.insert(mono.end(), right.mono.begin(), right.mono.end());
                                    next.push_back(Term{.mono = std::move(mono), .coeff = c});
                                });
                            });
                        }).transform([&] { acc = std::move(next); });
                    });
                }).and_then([&]() -> Result<std::vector<Term>> { return std::move(acc); });
            } else {
                static_assert(always_false<T>, "to_terms: unhandled OpNode kind");
            }
        },
        a.node().value);
}

[[nodiscard]] auto atom_to_op(const Atom& atom) -> Op {
    switch (atom.kind) {
        case Atom::Kind::Symbol:
            return Op::make_symbol(atom.name, atom.adjoint, atom.self_adjoint, atom.unitary);
        case Atom::Kind::Ket:
            return Op::ket(atom.name);
        case Atom::Kind::Bra:
            return Op::bra(atom.name);
    }
    return Op::identity();  // unreachable; keeps the function total
}

[[nodiscard]] auto mono_to_base(const std::vector<Atom>& mono) -> Op {
    if (mono.empty()) {
        return Op::identity();
    }
    if (mono.size() == 1) {
        return atom_to_op(mono.front());
    }
    std::vector<Op> factors;
    factors.reserve(mono.size());
    for (const Atom& atom : mono) {
        factors.push_back(atom_to_op(atom));
    }
    return Op::product(std::move(factors));
}

[[nodiscard]] auto term_to_op(const Term& t) -> Op {
    if (t.mono.empty()) {
        return Op::scalar(t.coeff);  // pure scalar coeff·I
    }
    Op base = mono_to_base(t.mono);
    if (t.coeff == one_scalar()) {
        return base;
    }
    return Op::scaled(t.coeff, std::move(base));
}

// Canonical ordering + collection shared by normal_form and normal_order: sort monomials by
// the fixed total order, merge adjacent like monomials with exact Complex addition, drop zero
// coefficients, and emit the zero operator / a lone term / a deterministically-ordered sum.
[[nodiscard]] auto collect_terms(std::vector<Term> terms) -> Result<Op> {
    std::ranges::stable_sort(terms, [](const Term& x, const Term& y) {
        return mono_less(x.mono, y.mono);
    });
    std::vector<Term> collected;
    return try_for_each(terms, [&](Term& t) -> Result<void> {
        const auto branch = [&]() -> Result<void> {
            if (!collected.empty() && mono_equal(collected.back().mono, t.mono)) {
                return collected.back().coeff.add(t.coeff).transform([&](const auto& s) { collected.back().coeff = s; });
            } else {
                collected.push_back(std::move(t));
            }
            return {};
        };
        return branch();
    }).and_then([&]() -> Result<Op> {
        std::erase_if(collected, [](const Term& t) { return t.coeff.is_zero(); });

        if (collected.empty()) {
            return Op::scalar(Complex{});  // the zero operator
        }
        if (collected.size() == 1) {
            return term_to_op(collected.front());
        }
        std::vector<Op> out;
        out.reserve(collected.size());
        for (const Term& t : collected) {
            out.push_back(term_to_op(t));
        }
        return Op::sum(std::move(out));
    });
}

// --- normal-ordering rewrite for the single bosonic mode `a` plus unitary cancellation ---

inline constexpr std::string_view kLadderMode = "a";  // the one symbol treated as a boson

[[nodiscard]] auto is_annihilation_atom(const Atom& x) -> bool {
    return x.kind == Atom::Kind::Symbol && !x.self_adjoint && !x.unitary && !x.adjoint &&
           x.name == kLadderMode;  // a
}
[[nodiscard]] auto is_creation_atom(const Atom& x) -> bool {
    return x.kind == Atom::Kind::Symbol && !x.self_adjoint && !x.unitary && x.adjoint &&
           x.name == kLadderMode;  // a†
}
// Adjacent U·U† or U†·U for the same named unitary: cancels to I.
[[nodiscard]] auto unitary_inverse_pair(const Atom& x, const Atom& y) -> bool {
    return x.kind == Atom::Kind::Symbol && y.kind == Atom::Kind::Symbol && x.unitary &&
           y.unitary && !x.self_adjoint && !y.self_adjoint && x.name == y.name &&
           x.adjoint != y.adjoint;
}

// Normal-order one monomial: repeatedly apply a·a† → a†·a + I (mode `a`) and cancel adjacent
// unitary inverse pairs, appending the resulting normal-ordered monomials (each carrying the
// caller's `coeff`) to `out`. This is a PURE structural rewrite — no scalar arithmetic, hence
// no overflow. Termination: each unitary cancellation strictly shortens the monomial, and each
// bosonic step strictly lowers the number of (a … a†) inversions — the swap branch removes
// exactly that adjacency-inversion (reordering the same two atoms creates no new ones), and the
// contraction branch removes at least it — so the lexicographic measure (length, #inversions)
// strictly decreases on every branch. The boson-normal-ordered / free-group-reduced form is
// unique, so the rewrite is confluent on this subalgebra.
auto normal_order_mono(std::vector<Atom> mono, const Complex& coeff, std::vector<Term>& out)
    -> void {
    std::vector<std::vector<Atom>> work;
    work.push_back(std::move(mono));
    while (!work.empty()) {
        std::vector<Atom> cur = std::move(work.back());
        work.pop_back();
        bool rewrote = false;
        for (std::size_t i = 0; i + 1 < cur.size(); ++i) {
            const auto idx = static_cast<std::ptrdiff_t>(i);
            if (unitary_inverse_pair(cur[i], cur[i + 1])) {
                std::vector<Atom> reduced = cur;
                reduced.erase(reduced.begin() + idx, reduced.begin() + idx + 2);  // U U† → I
                work.push_back(std::move(reduced));
                rewrote = true;
                break;
            }
            if (is_annihilation_atom(cur[i]) && is_creation_atom(cur[i + 1])) {
                std::vector<Atom> swapped = cur;  // a·a† → a†·a
                swapped[i].adjoint = true;        // a  → a†
                swapped[i + 1].adjoint = false;   // a† → a
                std::vector<Atom> contracted = cur;  // a·a† → I
                contracted.erase(contracted.begin() + idx, contracted.begin() + idx + 2);
                work.push_back(std::move(swapped));
                work.push_back(std::move(contracted));
                rewrote = true;
                break;
            }
        }
        if (!rewrote) {
            out.push_back(Term{.mono = std::move(cur), .coeff = coeff});
        }
    }
}

}  // namespace

auto normal_form(const Op& a) -> Result<Op> {
    return to_terms(a).and_then([&](auto terms) -> Result<Op> { return collect_terms(std::move(terms)); });
}

auto normal_order(const Op& a) -> Result<Op> {
    return to_terms(a).and_then([&](auto terms) -> Result<Op> {
        std::vector<Term> ordered;
        ordered.reserve(terms.size());
        for (Term& t : terms) {
            normal_order_mono(std::move(t.mono), t.coeff, ordered);
        }
        return collect_terms(std::move(ordered));
    });
}

// --- ladder / quadrature / expectation / unitary constructors ---
auto annihilation() -> Op { return Op::make_symbol(std::string{kLadderMode}, false, false); }
auto creation() -> Op { return dagger(annihilation()); }  // a†
auto number_operator() -> Op { return multiply(creation(), annihilation()); }  // N = a† a

auto position() -> Op { return add(annihilation(), creation()); }  // X = a + a†
auto momentum() -> Op {
    // P = i(a† − a) = i·a† + (−i)·a; coefficients ±i are exact Gaussian rationals.
    const Complex i = Complex::i();
    const Complex neg_i = Complex::make(Rational::from_int(0), Rational::from_int(-1));
    return add(scale(i, creation()), scale(neg_i, annihilation()));
}

auto canonical_xp_commutator() -> Result<Op> {
    // [X,P] = 2iI, so the physical [x,p] = (1/2)[X,P] = iI (exact: only the rational 1/2 enters).
    return Rational::make(1, 2).and_then([](const Rational& half) {
        return normal_order(scale(Complex::from_real(half), commutator(position(), momentum())));
    });
}

auto expectation(const Op& state_ket, const Op& op) -> Op {
    return multiply(multiply(dagger(state_ket), op), state_ket);  // <ψ| A |ψ>
}

auto unitary(std::string name) -> Op { return Op::unitary_symbol(std::move(name)); }
auto unitary_from(const Op& hamiltonian) -> Op {
    // U(θ) = exp(−iθH) kept OPAQUE: a named unitary tagged by H's rendering, so equal H give the
    // same U and dagger(U)·U reduces to I under normal_order. No exponential is expanded.
    return Op::unitary_symbol("U[" + hamiltonian.to_string() + "]");
}

}  // namespace nimblecas
