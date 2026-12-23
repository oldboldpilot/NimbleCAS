// NimbleCAS Groebner bases and ideal operations over Q[x_1, ..., x_n].
// @author Olumuyiwa Oluwasanmi
//
// Exact over BigRational. An ideal is given by a list of generators; the empty list is the zero
// ideal, and {1} is the whole ring. "Ring" arguments name the variables of the polynomial ring,
// which matters: the ideal (x) has dimension 0 in Q[x] and dimension 1 in Q[x, y]. A polynomial
// that uses a variable outside the ring, a repeated ring variable or an empty variable name is
// domain_error.
//
// Every computation has a work budget (Limits). When it is spent the result is not_converged:
// an incomplete basis is never returned as a basis. The budget counts polynomial terms handled,
// not the size of the coefficients, which can grow very large over Q (lex orders especially).

export module nimblecas.groebner;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.mvpoly;

export namespace nimblecas {

enum class OrderKind : std::uint8_t { lex, grlex, grevlex, elimination };

// A monomial order on Q[variables]; variables.front() is the largest. The elimination order
// compares the first `block` variables by grevlex and breaks ties by grevlex on the rest, so a
// monomial containing one of the first `block` variables exceeds every monomial without them.
struct MonomialOrder {
    OrderKind kind{OrderKind::grevlex};
    std::vector<std::string> variables;
    std::size_t block{0};

    [[nodiscard]] static auto lex(std::vector<std::string> variables) -> MonomialOrder;
    [[nodiscard]] static auto grlex(std::vector<std::string> variables) -> MonomialOrder;
    [[nodiscard]] static auto grevlex(std::vector<std::string> variables) -> MonomialOrder;
    // Ring variables: `eliminated` followed by `kept`.
    [[nodiscard]] static auto elimination(std::vector<std::string> eliminated,
                                          const std::vector<std::string>& kept) -> MonomialOrder;
};

struct Limits {
    std::size_t max_work{2'000'000};
};

// f = sum quotients[i] * divisors[i] + remainder, where no term of the remainder is divisible by
// a leading monomial of a divisor.
struct Division {
    std::vector<MvPoly> quotients;
    MvPoly remainder;
};

// The leading term of f. Zero is domain_error.
[[nodiscard]] auto leading_term(const MvPoly& f, const MonomialOrder& order) -> Result<MvTerm>;

// Multivariate division; the divisors are tried in the order given. A zero divisor is
// division_by_zero.
[[nodiscard]] auto divide(const MvPoly& f, const std::vector<MvPoly>& divisors,
                          const MonomialOrder& order, Limits limits = {}) -> Result<Division>;

// (L / LT(f)) f - (L / LT(g)) g with L the least common multiple of the leading monomials.
// Zero f or g is domain_error.
[[nodiscard]] auto s_polynomial(const MvPoly& f, const MvPoly& g, const MonomialOrder& order)
    -> Result<MvPoly>;

// The reduced Groebner basis: monic, no term divisible by another element's leading monomial,
// sorted by decreasing leading monomial. It is unique for the ideal and the order.
[[nodiscard]] auto groebner_basis(const std::vector<MvPoly>& generators,
                                  const MonomialOrder& order, Limits limits = {})
    -> Result<std::vector<MvPoly>>;

[[nodiscard]] auto ideal_member(const MvPoly& f, const std::vector<MvPoly>& generators,
                                const MonomialOrder& order, Limits limits = {}) -> Result<bool>;

// Cofactors h with f = sum h[i] * generators[i], one for each generator, or no value when f is
// not in the ideal.
[[nodiscard]] auto membership_certificate(const MvPoly& f, const std::vector<MvPoly>& generators,
                                          const MonomialOrder& order, Limits limits = {})
    -> Result<std::optional<std::vector<MvPoly>>>;

[[nodiscard]] auto ideal_equal(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                               const MonomialOrder& order, Limits limits = {}) -> Result<bool>;

// The operations below return reduced Groebner bases in `order`.

// Generators of I intersected with Q[kept], as the reduced grevlex basis in `kept`. The ring is
// `eliminated` together with `kept`.
[[nodiscard]] auto eliminate(const std::vector<MvPoly>& generators,
                             const std::vector<std::string>& eliminated,
                             const std::vector<std::string>& kept, Limits limits = {})
    -> Result<std::vector<MvPoly>>;

[[nodiscard]] auto ideal_sum(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                             const MonomialOrder& order, Limits limits = {})
    -> Result<std::vector<MvPoly>>;
[[nodiscard]] auto ideal_product(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                                 const MonomialOrder& order, Limits limits = {})
    -> Result<std::vector<MvPoly>>;
[[nodiscard]] auto ideal_intersection(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                                      const MonomialOrder& order, Limits limits = {})
    -> Result<std::vector<MvPoly>>;
// a : b, the f with f b inside a. The quotient by the zero ideal is the whole ring.
[[nodiscard]] auto ideal_quotient(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                                  const MonomialOrder& order, Limits limits = {})
    -> Result<std::vector<MvPoly>>;
// a : b^infinity, the f with f b^k inside a for some k.
[[nodiscard]] auto saturation(const std::vector<MvPoly>& a, const std::vector<MvPoly>& b,
                              const MonomialOrder& order, Limits limits = {})
    -> Result<std::vector<MvPoly>>;

// Whether some power of f is in the ideal (Rabinowitsch).
[[nodiscard]] auto radical_member(const MvPoly& f, const std::vector<MvPoly>& generators,
                                  const std::vector<std::string>& ring, Limits limits = {})
    -> Result<bool>;

// Krull dimension of Q[ring] / I; -1 for the whole ring. More than 20 variables is
// not_implemented.
[[nodiscard]] auto ideal_dimension(const std::vector<MvPoly>& generators,
                                   const std::vector<std::string>& ring, Limits limits = {})
    -> Result<std::int64_t>;

// The standard monomials of a grevlex basis: a basis of Q[ring] / I as a vector space, in
// increasing order. Its size is the number of solutions over the algebraic closure, counted with
// multiplicity. Positive dimension is domain_error.
[[nodiscard]] auto quotient_basis(const std::vector<MvPoly>& generators,
                                  const std::vector<std::string>& ring, Limits limits = {})
    -> Result<std::vector<MvPoly>>;

// The matrix of multiplication by `variable` on Q[ring] / I in the basis of quotient_basis:
// column j holds the coordinates of variable * basis[j]. Positive dimension is domain_error.
[[nodiscard]] auto multiplication_matrix(const std::string& variable,
                                         const std::vector<MvPoly>& generators,
                                         const std::vector<std::string>& ring,
                                         Limits limits = {}) -> Result<BigMatrix>;

// The solutions of a zero-dimensional system over the algebraic closure of Q.
struct ZeroDimensionalSolutions {
    std::size_t with_multiplicity{0};
    std::size_t distinct{0};
    // Every solution whose coordinates are all rational, in the order of `ring`; sorted.
    std::vector<std::vector<BigRational>> rational_points;
    // eliminants[i] is the monic generator of I intersected with Q[ring[i]] (the constant 1 when
    // there are no solutions): coordinate i of every solution, rational or not, is one of its
    // roots. Not every combination of roots is a solution.
    std::vector<BigRationalPoly> eliminants;

    // False when some solutions are irrational; they are then described only by the eliminants.
    [[nodiscard]] auto all_rational() const -> bool { return rational_points.size() == distinct; }
};

// Positive dimension (infinitely many solutions) is domain_error.
[[nodiscard]] auto solve_system(const std::vector<MvPoly>& generators,
                                const std::vector<std::string>& ring, Limits limits = {})
    -> Result<ZeroDimensionalSolutions>;

// The smallest variety containing the image of
//     coordinates[i] = numerators[i] / denominators[i] (polynomials in `parameters`),
// as the reduced grevlex basis of its ideal in Q[coordinates]. Sizes that differ, or a parameter
// that is also a coordinate, are domain_error; a zero denominator is division_by_zero.
[[nodiscard]] auto implicitize(const std::vector<MvPoly>& numerators,
                               const std::vector<MvPoly>& denominators,
                               const std::vector<std::string>& parameters,
                               const std::vector<std::string>& coordinates, Limits limits = {})
    -> Result<std::vector<MvPoly>>;

}  // namespace nimblecas
