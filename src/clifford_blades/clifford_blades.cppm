// NimbleCAS: blades of Clifford algebras as subspaces: test, factors, join and meet, projection and rejection. Exact.
// @author Olumuyiwa Oluwasanmi
//
// A blade of grade k is an outer product of k vectors, not 0. It stands for the space of the vectors v with v ^ B = 0, which these
// vectors span; multiples of a blade stand for the same space. Numbers other than 0 are the blades of grade 0. The form may be any
// one of nimblecas.clifford_algebra. An argument that has to be a blade and is none is domain_error, and so are
// elements of different algebras.

export module nimblecas.clifford_blades;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;

export namespace nimblecas {

[[nodiscard]] auto is_blade(const CliffordElement<BigRational>& a) -> bool;
// A basis of the space of a blade, by the components of its vectors.
[[nodiscard]] auto blade_space(const CliffordElement<BigRational>& blade) -> Result<std::vector<std::vector<BigRational>>>;
// The outer product of independent vectors that span the space of the given ones; the number 1 for none and for zeros. domain_error for
// a wrong number of components.
[[nodiscard]] auto blade_of_space(const CliffordAlgebra& algebra, const std::vector<std::vector<BigRational>>& vectors)
    -> Result<CliffordElement<BigRational>>;

// Vectors v_1 .. v_k with v_1 ^ .. ^ v_k = blade. domain_error for grade 0.
[[nodiscard]] auto blade_factors(const CliffordElement<BigRational>& blade) -> Result<std::vector<CliffordElement<BigRational>>>;
// The same with v_i v_j = -v_j v_i, so that the blade is also their product.
[[nodiscard]] auto orthogonal_blade_factors(const CliffordElement<BigRational>& blade) -> Result<std::vector<CliffordElement<BigRational>>>;

// The sum and the intersection of the spaces, as blades whose first coefficient that is not 0 is 1, in the order of the masks. The
// meet is the number 1 where the spaces share only the vector 0. Neither depends on the form.
[[nodiscard]] auto blade_join(const CliffordElement<BigRational>& a, const CliffordElement<BigRational>& b) -> Result<CliffordElement<BigRational>>;
[[nodiscard]] auto blade_meet(const CliffordElement<BigRational>& a, const CliffordElement<BigRational>& b) -> Result<CliffordElement<BigRational>>;

// The linear map (A _| B^-1) _| B, which takes each vector to its orthogonal projection on the space of B, and outer products to
// those of the images. division_by_zero for a blade with the square 0: the form is degenerate on its space.
[[nodiscard]] auto project_onto_blade(const CliffordElement<BigRational>& a, const CliffordElement<BigRational>& blade)
    -> Result<CliffordElement<BigRational>>;
// A less its projection. For a vector it is orthogonal to the space.
[[nodiscard]] auto reject_from_blade(const CliffordElement<BigRational>& a, const CliffordElement<BigRational>& blade)
    -> Result<CliffordElement<BigRational>>;
// The map that keeps the vectors in the space of B and turns those orthogonal to it round, extended to products.
[[nodiscard]] auto reflect_in_blade(const CliffordElement<BigRational>& a, const CliffordElement<BigRational>& blade)
    -> Result<CliffordElement<BigRational>>;

}  // namespace nimblecas
