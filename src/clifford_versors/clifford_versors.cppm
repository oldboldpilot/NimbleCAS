// NimbleCAS: versors of Clifford algebras: reflections, rotors and motors, the groups Pin and Spin, matrices, exponentials of
// commuting blades, logarithms and interpolation of motions.
// @author Olumuyiwa Oluwasanmi
//
// A versor V is a product of vectors whose squares are not 0. It acts on vectors by x -> (-1)^k V x V^-1 for k factors, so that
// a vector v is the reflection that turns v round and keeps what is orthogonal to it, V W is first W and then V, and multiples of V
// act alike. A rotor is a versor with an even number of factors and V reverse(V) = 1; exp(B) for a bivector B is one. The rotor
// exp(-(t/2) e1 e2) of Cl(2, 0) turns e1 towards e2 by the angle t.
//
// Exact functions take any form of nimblecas.clifford_algebra. Those of doubles that need a decomposition take diagonal forms with
// the squares 1, -1 and at most one 0: this covers Euclidean space, space-time, and projective and conformal geometric algebra.
// They check their results and give an error rather than a wrong one. Elements of different algebras are domain_error.

export module nimblecas.clifford_versors;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.quaternion;

export namespace nimblecas {

// --- Versors ------------------------------------------------------------------------------------------

// V reverse(V), the product of the squares of the factors: the spinor norm. domain_error unless V is a versor; for double, to about 1e-9 of
// the largest coefficient of V squared.
template <QuaternionScalar S>
[[nodiscard]] auto versor_norm(const CliffordElement<S>& v) -> Result<S>;
[[nodiscard]] auto is_versor(const CliffordElement<BigRational>& v) -> bool;
// Pin: the versors with V reverse(V) = 1 or -1. Spin: the even ones among them. Other books ask for V reverse(V) = 1.
[[nodiscard]] auto is_in_pin(const CliffordElement<BigRational>& v) -> bool;
[[nodiscard]] auto is_in_spin(const CliffordElement<BigRational>& v) -> bool;

// The action of V on vectors, extended to products: A -> V A V^-1 for even V, V involution(A) V^-1 for odd V. domain_error for
// a V that is neither even nor odd; division_by_zero for one without inverse. That V is a versor is not checked.
// A versor keeps grades: for double, parts of grades that A has not are dropped where they are rounding, below 1e-12 of the largest coefficient.
template <QuaternionScalar S>
[[nodiscard]] auto apply_versor(const CliffordElement<S>& v, const CliffordElement<S>& a) -> Result<CliffordElement<S>>;
// The matrix of this map on columns of components of vectors, by rows.
template <QuaternionScalar S>
[[nodiscard]] auto versor_matrix(const CliffordElement<S>& v) -> Result<std::vector<std::vector<S>>>;

// Vectors whose reflections, the last one first, make a map, and their product.
template <QuaternionScalar S>
struct ReflectionFactors {
    std::vector<CliffordElement<S>> vectors;
    CliffordElement<S> versor;
};
// The reflections that make an orthogonal map, at most 2 for each dimension: the theorem of Cartan and Dieudonne. For a matrix Q, by rows,
// with Q' g Q = g that keeps the vectors orthogonal to all: so it takes also the matrices of motions of projective geometric algebra. For
// double the vectors have the squares 1 or -1. domain_error for another matrix; for double, for a deviation of more than 1e-9 of the
// largest entry squared.
template <QuaternionScalar S>
[[nodiscard]] auto versor_of_matrix(const CliffordAlgebra& algebra, const std::vector<std::vector<S>>& matrix) -> Result<ReflectionFactors<S>>;

// w + x i + y j + z k -> w - x e23 + y e13 - z e12 in Cl(3, 0): the products and the rotations of vectors are the same. domain_error for
// another algebra and for an element that is not even.
template <QuaternionScalar S>
[[nodiscard]] auto rotor_of_quaternion(const Quaternion<S>& q) -> Result<CliffordElement<S>>;
template <QuaternionScalar S>
[[nodiscard]] auto quaternion_of_rotor(const CliffordElement<S>& r) -> Result<Quaternion<S>>;

// --- Doubles: exponentials, logarithms, interpolation -------------------------------------------------

// The rotor that takes the direction of u to that of v in their plane, by the short way. domain_error for vectors with squares that are 0
// or of different signs, for opposite directions, and where the plane holds no such rotor.
[[nodiscard]] auto rotor_between(const CliffordElement<double>& u, const CliffordElement<double>& v) -> Result<CliffordElement<double>>;

// The invariant decomposition (Roelfs and De Keninck, arXiv:2107.03771): B as a sum of bivectors b_i with b_i ^ b_i = 0 that commute, so
// that exp(B) is the product of the exp(b_i). Largest coefficients first; not unique where two squares b_i^2 are equal. Nothing for 0.
// not_implemented where there is none with real coefficients, and where rounding hides it: the b_i commute and are simple to 1e-7 of |B|^2.
[[nodiscard]] auto commuting_blades(const CliffordElement<double>& bivector) -> Result<std::vector<CliffordElement<double>>>;

// A bivector B with exp(B) = R, to 1e-9 of the largest coefficient of R, for a rotor R. In Euclidean space its blades, the rotations, have
// lengths of at most pi / 2, but for one that can have up to pi where R asks for it: R and -R are the same motion. In other algebras a
// rotation may have up to pi. domain_error for an R that is no rotor to 1e-6, and for one that is no exponential: minus a boost or minus
// the exponential of a null bivector where no rotation commutes with it, as in Cl(1, 1). not_converged where rounding of R
// hides the bivector, and not_implemented for one that is too long for exp: coefficients of R above about 1e4 are at the limit.
[[nodiscard]] auto rotor_log(const CliffordElement<double>& rotor) -> Result<CliffordElement<double>>;

// exp(t log(+-B reverse(A))) A: the motion from A (t = 0) to B (t = 1) at a constant speed along one screw, by the short way: at t = 1 it is
// B or -B. t may be any number. Errors as for rotor_log.
[[nodiscard]] auto interpolate_rotors(const CliffordElement<double>& a, const CliffordElement<double>& b, double t) -> Result<CliffordElement<double>>;

}  // namespace nimblecas
