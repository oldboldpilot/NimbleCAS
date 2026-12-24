// NimbleCAS wavelet design: exact derivations from a filter, lifting, and wavelet processing.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.wavelet_design;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.wavelets.filters;

export namespace nimblecas::wavelet_design {

// Filters of the refinement equation phi(x) = 2 sum_k h_k phi(2x - k), so sum h = 1; taps[i]
// belongs to k = start + i. Every function refuses empty or non-finite input and parameters
// out of range with domain_error, and sizes beyond its limit with not_implemented.

struct Filter {
    std::vector<BigRational> taps;
    std::int64_t start{};
    friend auto operator==(const Filter&, const Filter&) -> bool = default;
};
struct FilterPair {
    Filter primal;
    Filter dual;
    friend auto operator==(const FilterPair&, const FilterPair&) -> bool = default;
};
struct NumericFilter {
    std::vector<double> taps;
    std::int64_t start{};
    friend auto operator==(const NumericFilter&, const NumericFilter&) -> bool = default;
};
struct NumericPair {
    NumericFilter primal;
    NumericFilter dual;
    friend auto operator==(const NumericPair&, const NumericPair&) -> bool = default;
};

// --- Construction (exact) ----------------------------------------------------------
// Filters hold at most 128 taps.

// The B-spline of the given order (1 = Haar): binomial coefficients over 2^order, centred.
[[nodiscard]] auto spline_filter(std::size_t order) -> Result<Filter>;
// The Cohen-Daubechies-Feauveau pair with a spline primal of order N and a dual with M zeros at
// z = -1; N + M even, N, M <= 24. (2, 2) is the 5/3 pair.
[[nodiscard]] auto biorthogonal_spline(std::size_t order, std::size_t dual_order)
    -> Result<FilterPair>;
// The CDF 9/7 pair; irrational, so numeric. primal has 7 taps, dual 9.
[[nodiscard]] auto cdf97() -> Result<NumericPair>;
// g_k = (-1)^k other_{1-k}: the high-pass filter that goes with the low-pass `other` of the
// opposite side.
[[nodiscard]] auto high_pass(const Filter& other) -> Result<Filter>;

// --- Analysis of a filter -------------------------------------------------------------

// sum_k h_k dual_{k+2m} = delta_{m0} / 2 for every m, exactly.
[[nodiscard]] auto is_perfect_reconstruction(const Filter& h, const Filter& dual) -> Result<bool>;
// The largest |sum_k h_k dual_{k+2m} - delta_{m0} / 2|.
[[nodiscard]] auto reconstruction_defect(const NumericFilter& h, const NumericFilter& dual)
    -> Result<double>;
// The multiplicity of the zero of the low-pass at z = -1: the vanishing moments of the wavelet
// on the other side.
[[nodiscard]] auto vanishing_moments(const Filter& h) -> Result<std::size_t>;
// The integrals of x^n phi, n = 0 .. count-1, count <= 32. sum h = 1 is required.
[[nodiscard]] auto scaling_moments(const Filter& h, std::size_t count)
    -> Result<std::vector<BigRational>>;
// The integrals of x^n psi for psi(x) = 2 sum g_k phi(2x - k).
[[nodiscard]] auto wavelet_moments(const Filter& h, const Filter& g, std::size_t count)
    -> Result<std::vector<BigRational>>;
// The Sobolev exponent of phi from the spectral radius rho of the transition matrix of the
// filter without its L zeros at -1: L - log2(rho) / 2. Numerical eigenvalues. phi is in L^2
// only if it is positive, and continuous if it exceeds 1/2.
[[nodiscard]] auto sobolev_exponent(const Filter& h) -> Result<double>;
// The same for a numeric filter known to have `zeros` zeros at -1; domain_error if it has not.
[[nodiscard]] auto sobolev_exponent_numeric(const NumericFilter& h, std::size_t zeros)
    -> Result<double>;

struct DyadicValues {
    std::vector<BigRational> values;  // phi at (first + i) / 2^level
    std::int64_t first{};
    friend auto operator==(const DyadicValues&, const DyadicValues&) -> bool = default;
};
// The exact values of phi at dyadic points over its support. undefined_value unless the Sobolev
// exponent exceeds 1/2 (point values need continuity). At most 49 taps, level 12 and
// (taps - 1) 2^level = 1024 steps; the exact arithmetic is slow beyond that.
[[nodiscard]] auto dyadic_values(const Filter& h, std::size_t level) -> Result<DyadicValues>;

// --- Lifting ---------------------------------------------------------------------------
// The analysis is a[n] = sum_k h_k x[2n+k], d[n] = sum_k g_k x[2n+k], periodic in x.

struct LiftingStep {
    bool updates_odd{};  // odd[n] += sum c_j even[n+j], else even[n] += sum c_j odd[n+j]
    Filter filter;
    friend auto operator==(const LiftingStep&, const LiftingStep&) -> bool = default;
};
struct Lifting {
    std::vector<LiftingStep> steps;
    BigRational low_scale;   // a[n] = low_scale * low[n + low_shift]
    BigRational high_scale;  // d[n] = high_scale * high[n + high_shift]
    std::int64_t low_shift{};
    std::int64_t high_shift{};
    bool swapped{};  // low is the odd channel
    friend auto operator==(const Lifting&, const Lifting&) -> bool = default;
};
struct Bands {
    std::vector<double> approx;
    std::vector<double> detail;
    friend auto operator==(const Bands&, const Bands&) -> bool = default;
};
// The Euclidean factorization of the polyphase matrix of any perfect reconstruction analysis
// pair; domain_error when the determinant is not a monomial.
[[nodiscard]] auto lifting_factorization(const Filter& h, const Filter& g) -> Result<Lifting>;
// Signals of even length up to 2^20. inexact when the accumulated bound on the rounding error
// exceeds 1e-7 of the input: the factorizations of long spline pairs cancel heavily.
[[nodiscard]] auto lifting_analysis(const Lifting& scheme, std::span<const double> x)
    -> Result<Bands>;
[[nodiscard]] auto lifting_synthesis(const Lifting& scheme, const Bands& bands)
    -> Result<std::vector<double>>;

// --- Transforms of finite signals ----------------------------------------------------
// With an orthonormal bank of nimblecas.wavelets.

enum class Extension : std::uint8_t { zero, symmetric, periodic, constant };

struct Pyramid {
    std::vector<std::vector<double>> details;  // finest first
    std::vector<double> approx;
    std::vector<std::size_t> lengths;  // of the signal entering each level
    friend auto operator==(const Pyramid&, const Pyramid&) -> bool = default;
};
// Every length from 1 on, odd ones included: each level keeps floor((n + L - 1) / 2)
// coefficients per band, so that the inverse is exact whatever the extension. symmetric
// repeats the end sample (half-sample symmetry). levels 1 .. 32.
[[nodiscard]] auto decompose(std::span<const double> x, const wavelets::FilterBank& bank,
                             std::size_t levels, Extension mode) -> Result<Pyramid>;
[[nodiscard]] auto reconstruct(const Pyramid& pyramid, const wavelets::FilterBank& bank)
    -> Result<std::vector<double>>;

struct Stationary {
    std::vector<std::vector<double>> details;
    std::vector<double> approx;
    friend auto operator==(const Stationary&, const Stationary&) -> bool = default;
};
// wavelets::swt level after level, and its exact inverse.
[[nodiscard]] auto stationary_decompose(std::span<const double> x, const wavelets::FilterBank& bank,
                                        std::size_t levels) -> Result<Stationary>;
[[nodiscard]] auto stationary_reconstruct(const Stationary& s, const wavelets::FilterBank& bank)
    -> Result<std::vector<double>>;

// --- Thresholding ------------------------------------------------------------------------

enum class Shrink : std::uint8_t { hard, soft };
// universal: sigma sqrt(2 ln n). sure: the minimizer of Stein's unbiased risk for soft
// thresholding. bayes: sigma^2 / deviation of the signal (BayesShrink).
enum class Rule : std::uint8_t { universal, sure, bayes };

[[nodiscard]] auto apply_threshold(std::span<const double> values, double threshold, Shrink kind)
    -> Result<std::vector<double>>;
// median |d| / 0.6744897501960817.
[[nodiscard]] auto noise_deviation(std::span<const double> detail) -> Result<double>;
[[nodiscard]] auto threshold_value(std::span<const double> detail, double sigma, Rule rule)
    -> Result<double>;
// decompose with the symmetric extension, threshold every detail band with the noise level of
// the finest one, and reconstruct.
[[nodiscard]] auto denoise(std::span<const double> x, const wavelets::FilterBank& bank,
                           std::size_t levels, Rule rule, Shrink kind)
    -> Result<std::vector<double>>;

// --- Best basis ------------------------------------------------------------------------

struct PacketNode {
    std::size_t level{};
    std::size_t index{};  // of 2^level, in the natural order of wavelets::wavelet_packet
    std::vector<double> coefficients;
    friend auto operator==(const PacketNode&, const PacketNode&) -> bool = default;
};
struct Basis {
    std::vector<PacketNode> nodes;  // left to right
    double cost{};                  // -sum c^2 ln c^2 over all coefficients
    friend auto operator==(const Basis&, const Basis&) -> bool = default;
};
// Coifman and Wickerhauser's search of the periodic packet tree for the least entropy. The
// length must be a multiple of 2^depth; depth <= 16.
[[nodiscard]] auto best_basis(std::span<const double> x, const wavelets::FilterBank& bank,
                              std::size_t depth) -> Result<Basis>;
[[nodiscard]] auto from_basis(const Basis& basis, const wavelets::FilterBank& bank)
    -> Result<std::vector<double>>;

}  // namespace nimblecas::wavelet_design
