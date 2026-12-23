// NimbleCAS: the Fano plane, the 480 multiplication tables of the octonions, automorphisms of the
// octonions (the group G2) and the zero divisors of the sedenions that they make. Exact.
// @author Olumuyiwa Oluwasanmi
//
// Elements are those of nimblecas.cayley_dickson with every gamma = -1; an element of another algebra is
// domain_error. A line (a, b, c) stands for e_a e_b = e_c, e_b e_c = e_a, e_c e_a = e_b and the
// opposite signs for the reversed products.

export module nimblecas.octonion_symmetry;

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.cayley_dickson_laws;

export namespace nimblecas {

// --- Tables -------------------------------------------------------------------------------------

using FanoLine = std::array<std::size_t, 3>;

// The unit sign e_index.
struct SignedUnit {
    int sign = 1;
    std::size_t index = 0;
    [[nodiscard]] auto operator<=>(const SignedUnit&) const = default;
};
// The linear map with e_i -> units[i].
using UnitMap = std::array<SignedUnit, 8>;

class OctonionTable {
public:
    // The table of nimblecas.quaternion and nimblecas.cayley_dickson: 123, 145, 176, 246, 257, 347, 365.
    OctonionTable();
    // The table of Baez: e1 e2 = e4 and, with every index raised by 1 from 7 to 1, 235, 346, 457, 561, 672, 713.
    [[nodiscard]] static auto cyclic() -> OctonionTable;
    // domain_error unless each pair of 1 .. 7 lies on exactly one line and the algebra is alternative, as it is for
    // 16 of the 128 ways to direct the seven lines.
    [[nodiscard]] static auto make(const std::array<FanoLine, 7>& lines) -> Result<OctonionTable>;

    // Each line from its least index on, in increasing order: equal tables have equal lines.
    [[nodiscard]] auto lines() const -> const std::array<FanoLine, 7>& { return lines_; }
    // e_i e_j; domain_error for an index above 7.
    [[nodiscard]] auto product(std::size_t i, std::size_t j) const -> Result<SignedUnit>;
    // x y by this table, on coefficients of e_0 .. e_7.
    [[nodiscard]] auto multiply(const std::array<BigRational, 8>& x, const std::array<BigRational, 8>& y) const -> std::array<BigRational, 8>;

    [[nodiscard]] auto operator<=>(const OctonionTable& o) const -> std::strong_ordering { return lines_ <=> o.lines_; }
    [[nodiscard]] auto operator==(const OctonionTable& o) const -> bool { return lines_ == o.lines_; }

private:
    explicit OctonionTable(const std::array<FanoLine, 7>& lines);

    std::array<FanoLine, 7> lines_{};
    std::array<std::array<SignedUnit, 8>, 8> products_{};
};

// The 30 ways to put 1 .. 7 on the Fano plane, each as its lines without directions, in increasing order.
[[nodiscard]] auto fano_planes() -> std::vector<std::array<FanoLine, 7>>;
// All tables with e_0 = 1 in which a product of units is a unit with a sign: 480, 16 for each plane, in increasing order.
[[nodiscard]] auto octonion_tables() -> std::vector<OctonionTable>;

// The unit maps f with f(x y) = f(x) f(y), x y by `from` and f(x) f(y) by `to`: always 1344. For from = to they are a
// group, an extension of the 168 collineations of the plane by 8 changes of sign.
[[nodiscard]] auto table_conversions(const OctonionTable& from, const OctonionTable& to) -> std::vector<UnitMap>;
// The one of these with the fewest minus signs, and the least map among those.
[[nodiscard]] auto table_conversion(const OctonionTable& from, const OctonionTable& to) -> UnitMap;
[[nodiscard]] auto convert_units(const std::array<BigRational, 8>& x, const UnitMap& map) -> Result<std::array<BigRational, 8>>;

// --- Automorphisms ------------------------------------------------------------------------------

// Three octonions without e_0, orthogonal to each other, and c also to a b. A basic triple when their norms
// are 1.
struct OctonionTriple {
    CayleyDickson<BigRational> a;
    CayleyDickson<BigRational> b;
    CayleyDickson<BigRational> c;
};
[[nodiscard]] auto is_orthogonal_triple(const OctonionTriple& t) -> Result<bool>;
[[nodiscard]] auto is_basic_triple(const OctonionTriple& t) -> Result<bool>;

// The automorphism with e1 -> a, e2 -> b, e4 -> c, as a matrix on columns of coefficients. Every automorphism comes
// from exactly one basic triple. domain_error for a triple that is not basic.
[[nodiscard]] auto automorphism_from_triple(const OctonionTriple& t) -> Result<BigMatrix>;
[[nodiscard]] auto triple_of_automorphism(const BigMatrix& map) -> Result<OctonionTriple>;
// x -> u x u^-1, which is an automorphism exactly when u or u^3 is a number: u = t + v with N(v) = 3 t^2 or
// v = 0. domain_error for another u and for 0.
[[nodiscard]] auto conjugation_automorphism(const CayleyDickson<BigRational>& u) -> Result<BigMatrix>;
[[nodiscard]] auto map_element(const BigMatrix& map, const CayleyDickson<BigRational>& x) -> Result<CayleyDickson<BigRational>>;

// The product of two octonions without e_0, without its e_0 part: the cross product of 7 dimensions,
// orthogonal to both.
[[nodiscard]] auto octonion_cross_product(const CayleyDickson<BigRational>& u, const CayleyDickson<BigRational>& v)
    -> Result<CayleyDickson<BigRational>>;
// <a, b x c>, the alternating form of degree 3 that G2 keeps.
[[nodiscard]] auto associative_form(const CayleyDickson<BigRational>& a, const CayleyDickson<BigRational>& b, const CayleyDickson<BigRational>& c)
    -> Result<BigRational>;

// --- Zero divisors of the sedenions -------------------------------------------------------------

// The sedenions x = (a, b) and y = (c, d) with d = (b c) a^-1, for which x y = 0. The triple has to be orthogonal
// with N(a) = N(b), and no element 0; domain_error else. All pairs with product 0 arise so, each once
// (Moreno, Corollaries 2.12 and 2.14: up to positive factors the pairs are the elements of G2).
[[nodiscard]] auto zero_product_from_triple(const OctonionTriple& t) -> Result<ZeroProduct>;
// The triple of a pair of sedenions with x y = 0, neither of them 0; domain_error for other pairs.
[[nodiscard]] auto triple_of_zero_product(const ZeroProduct& p) -> Result<OctonionTriple>;

}  // namespace nimblecas
