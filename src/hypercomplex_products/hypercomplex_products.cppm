// NimbleCAS: the products of coefficients behind quaternions, octonions, Cayley-Dickson and Clifford algebras.
// @author Olumuyiwa Oluwasanmi
//
// These functions know no elements, only lists of coefficients. nimblecas.quaternion, nimblecas.cayley_dickson,
// nimblecas.hypercomplex and nimblecas.clifford_algebra have the types that use them.

export module nimblecas.hypercomplex_products;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas {

// For each set of indices, as bits, the product of the factors in it: 2^n products, `one` for the empty set. Empty for
// more than 20 factors.
template <class T, class Times>
[[nodiscard]] auto subset_products(const std::vector<T>& factors, T one, const Times& times_of) -> std::vector<T> {
    if (factors.size() > 20) {
        return {};
    }
    std::vector<T> out{std::move(one)};
    out.reserve(std::size_t{1} << factors.size());
    for (const T& f : factors) {
        const std::size_t half = out.size();
        for (std::size_t i = 0; i < half; ++i) {
            out.push_back(times_of(out[i], f));
        }
    }
    return out;
}

// --- Doubling: the algebras of nimblecas.cayley_dickson, whose conventions these are ---------------

// Whether e_i e_j has a minus sign when every gamma is +1. From the highest unit down, the doubling formula takes
// the lower parts of i and j to conj(j) i, to j i or to i conj(j), and a conjugate changes the sign of
// every unit but e_0.
[[nodiscard]] constexpr auto negative_doubling_product(std::size_t i, std::size_t j) -> bool {
    bool negative = false;
    for (std::size_t bit = std::bit_floor(i | j); bit != 0; bit >>= 1) {
        const bool first = (i & bit) != 0;
        const bool second = (j & bit) != 0;
        i &= ~bit;
        j &= ~bit;
        negative ^= first && j != 0;
        if (second) {
            std::swap(i, j);
        }
    }
    return negative;
}

// The coefficients of x y in the algebra of dimension 2^n that n <= 12 numbers gamma make. O(n 2^n) products of
// numbers from dimension 32 on where every gamma is 1 or -1, O(3^n) else. domain_error for a gamma 0, more than 12 gammas or
// another number of coefficients; for doubles overflow where a gamma, the result or a sum on the way is
// out of range.
[[nodiscard]] auto doubling_product(const std::vector<BigRational>& gammas, const std::vector<BigRational>& x, const std::vector<BigRational>& y)
    -> Result<std::vector<BigRational>>;
[[nodiscard]] auto doubling_product(const std::vector<BigRational>& gammas, const std::vector<double>& x, const std::vector<double>& y)
    -> Result<std::vector<double>>;

// --- Blades: products of generators that anticommute, as bitmasks, bit k - 1 for e_k -----------------

// Whether the generators of a followed by those of b take an odd number of exchanges to come into order.
[[nodiscard]] constexpr auto odd_blade_order(std::uint32_t a, std::uint32_t b) -> bool {
    int exchanges = 0;
    for (a >>= 1U; a != 0; a >>= 1U) {
        exchanges += std::popcount(a & b);
    }
    return exchanges % 2 == 1;
}

// Which pairs of blades a product takes: all for the product of the algebra, the disjoint ones for the outer product, and
// those with the first inside of the second for the left contraction.
enum class BladePairs : std::uint8_t { all, disjoint, contained };
[[nodiscard]] constexpr auto takes_blades(BladePairs pairs, std::uint32_t a, std::uint32_t b) -> bool {
    return pairs == BladePairs::all || (a & (pairs == BladePairs::disjoint ? b : ~b)) == 0;
}

using BladeTerms = std::map<std::uint32_t, BigRational>;
// The product of two sums of blades over Q, where e_k^2 = squares[k - 1]: the terms that are not 0. domain_error for more than 16
// generators and for a mask with a bit beyond them.
[[nodiscard]] auto blade_product(const std::vector<BigRational>& squares, const BladeTerms& a, const BladeTerms& b, BladePairs pairs) -> Result<BladeTerms>;

}  // namespace nimblecas
