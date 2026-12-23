// NimbleCAS exact invariants of knots and links from planar diagrams and braid words.
// @author Olumuyiwa Oluwasanmi
//
// Conventions.
//   A planar diagram code lists for each crossing X[i, j, k, l] its four edges counterclockwise,
//   from the incoming lower one: the lower strand runs i -> k (the Knot Atlas convention).
//   The crossing is positive when the upper strand runs l -> j.
//   A braid word lists generators: +i is the positive crossing of strands i and i + 1 (1 based),
//   -i its inverse; the strands are oriented one way and the closure joins top to bottom.
//   Jones: V(t) = (-A^3)^(-writhe) <D> at A = t^(-1/4), 1 on the unknot, so that
//   t^-1 V(L+) - t V(L-) = (t^(1/2) - t^(-1/2)) V(L0).
//   Signature: positive knots have negative signature (-2 for the right-handed trefoil).

export module nimblecas.knots;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.homology;

export namespace nimblecas::topology {

inline constexpr std::size_t kMaxCrossings = 200;
inline constexpr std::size_t kMaxBracketStates = 50000;
inline constexpr std::size_t kMaxHomflyStrands = 7;

// A Laurent polynomial in one variable with integer coefficients, no zero term stored.
struct LaurentPolynomial {
    std::map<std::int64_t, BigInt> terms;  // exponent -> coefficient

    [[nodiscard]] static auto monomial(const BigInt& coefficient, std::int64_t exponent)
        -> LaurentPolynomial;
    [[nodiscard]] auto add(const LaurentPolynomial& other) const -> LaurentPolynomial;
    [[nodiscard]] auto multiply(const LaurentPolynomial& other) const -> LaurentPolynomial;
    [[nodiscard]] auto is_zero() const -> bool { return terms.empty(); }
    // The value at x = 1 or x = -1; domain_error for another x.
    [[nodiscard]] auto at_unit(int x) const -> Result<BigInt>;
    // "-s^-8 + s^-6 + s^-2" with the given variable.
    [[nodiscard]] auto to_string(std::string_view variable) const -> std::string;
    [[nodiscard]] auto operator==(const LaurentPolynomial&) const -> bool = default;
};

using PdCrossing = std::array<std::size_t, 4>;

// A diagram of an oriented link in the sphere.
class Link {
public:
    Link() = default;  // the empty link
    // free_loops circles without crossings are added. domain_error unless every edge label is
    // used exactly twice, the lower strands give a consistent orientation and the diagram is
    // planar; not_implemented past kMaxCrossings. A component that only passes over (it then lies
    // above all others) has no orientation in the code, and is given one: sign() and
    // seifert_circles() depend on that choice, the invariants of the link do not. from_braid and
    // mirror keep the orientation they know.
    [[nodiscard]] static auto from_pd(std::vector<PdCrossing> crossings, std::size_t free_loops = 0)
        -> Result<Link>;
    // The closure of a braid on `strands` strands. domain_error for a generator 0 or out of range.
    [[nodiscard]] static auto from_braid(const std::vector<int>& word, std::size_t strands)
        -> Result<Link>;

    [[nodiscard]] auto pd() const -> std::vector<PdCrossing>;
    [[nodiscard]] auto free_loops() const -> std::size_t;
    [[nodiscard]] auto crossings() const -> std::size_t;
    // Components that cross come first, by their least edge label; then the free loops.
    [[nodiscard]] auto components() const -> std::size_t;
    [[nodiscard]] auto sign(std::size_t crossing) const -> Result<int>;
    [[nodiscard]] auto writhe() const -> std::int64_t;
    // Half the sum of the signs of the crossings between two different components.
    [[nodiscard]] auto linking_number(std::size_t a, std::size_t b) const -> Result<std::int64_t>;
    [[nodiscard]] auto seifert_circles() const -> std::size_t;
    // Every crossing changed.
    [[nodiscard]] auto mirror() const -> Result<Link>;

private:
    // from_pd, the components that never pass under taking the orientation of `signs`.
    [[nodiscard]] static auto oriented(std::vector<PdCrossing> crossings, std::size_t free_loops,
                                       const std::vector<int>& signs) -> Result<Link>;

    struct Crossing {
        PdCrossing edges;
        int sign;
    };
    std::vector<Crossing> crossings_;
    std::size_t free_loops_{};
    std::vector<std::size_t> edge_labels_;                  // sorted
    std::vector<std::size_t> component_of_edge_;            // parallel to edge_labels_
    std::size_t crossed_components_{};
};

// <D> in the variable A, 1 on one circle. not_implemented when the intermediate states exceed
// kMaxBracketStates. domain_error for the empty link, as for all the invariants below.
[[nodiscard]] auto kauffman_bracket(const Link& link) -> Result<LaurentPolynomial>;
// V in the variable s = t^(1/2).
[[nodiscard]] auto jones_polynomial(const Link& link) -> Result<LaurentPolynomial>;

// The one-variable Alexander polynomial in s = t^(1/2), symmetric under s -> 1/s, by Fox
// calculus on the Wirtinger presentation. A knot has the value 1 at t = 1; a link, fixed only
// up to sign by this method, is given a positive leading coefficient.
[[nodiscard]] auto alexander_polynomial(const Link& link) -> Result<LaurentPolynomial>;

// The signature, by the Goeritz matrix and the correction of Gordon and Litherland.
[[nodiscard]] auto signature(const Link& link) -> Result<std::int64_t>;
// |Alexander polynomial at t = -1|.
[[nodiscard]] auto determinant(const Link& link) -> Result<BigInt>;

// The Seifert matrix of the surface of a closed braid (discs joined by twisted bands, made
// connected by tubes), after J. Collins. det(V - t V^T) is the Alexander polynomial up to a unit,
// and V + V^T has the signature.
[[nodiscard]] auto seifert_matrix(const std::vector<int>& word, std::size_t strands)
    -> Result<IntMatrix>;

struct GenusBounds {
    std::size_t lower{};  // half the breadth of the Alexander polynomial
    std::size_t upper{};  // the genus of the surface Seifert's algorithm gives this diagram
};
// Knots only (domain_error for more components). A split diagram of a knot does not occur.
[[nodiscard]] auto genus_bounds(const Link& link) -> Result<GenusBounds>;

// The Wirtinger presentation of the group of the complement. A relator is a word in the
// generators 1 .. generators, a negative number being an inverse.
struct KnotGroup {
    std::size_t generators{};
    std::vector<std::vector<int>> relators;
};
[[nodiscard]] auto wirtinger_presentation(const Link& link) -> Result<KnotGroup>;

// The HOMFLY-PT polynomial P(v, z) with v^-1 P(L+) - v P(L-) = z P(L0) and P(unknot) = 1:
// terms[{a, b}] is the coefficient of v^a z^b.
struct HomflyPolynomial {
    std::map<std::pair<int, int>, BigInt> terms;
    [[nodiscard]] auto operator==(const HomflyPolynomial&) const -> bool = default;
    [[nodiscard]] auto to_string() const -> std::string;
};
// Of the closure of a braid, by the Ocneanu trace on the Hecke algebra. Every link is a closed
// braid, but a diagram given as a PD code is not converted here. not_implemented over
// kMaxHomflyStrands strands or kMaxCrossings letters.
[[nodiscard]] auto homfly_polynomial(const std::vector<int>& word, std::size_t strands)
    -> Result<HomflyPolynomial>;

}  // namespace nimblecas::topology
