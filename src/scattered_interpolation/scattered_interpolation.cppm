// Interpolation and smoothing of values at scattered points in any number of variables, by radial functions.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.scattered_interpolation;

import std;
import nimblecas.core;
import nimblecas.dense_solvers;
import nimblecas.spatial_index;

export namespace nimblecas {

// The interpolant is a sum of c_i K(|x - x_i|) and a polynomial of the degree given.
enum class RadialKernel : std::uint8_t {
    thin_plate,            // r^2 log r, degree 1: the smoothest surface through data in the plane
    cubic,                 // r^3, degree 1: the natural cubic spline in one variable
    linear,                // -r, degree 0: without a gradient at the data
    multiquadric,          // -sqrt(1 + (r / scale)^2), degree 0
    inverse_multiquadric,  // 1 / sqrt(1 + (r / scale)^2), degree 0
    gaussian,              // exp(-(r / scale)^2), degree 0
};

struct RadialOptions {
    RadialKernel kernel = RadialKernel::thin_plate;
    double scale = 1.0;      // the length of the last three kernels; the larger, the flatter
    double smoothing = 0.0;  // added to the diagonal: 0 meets the data, larger values smooth them
    // 0: one interpolant through all points, at most 2000. k > 0: for each point asked for, one through its k nearest
    // data, for up to 2^20 of them; it jumps a little where the nearest ones change. At most 200.
    std::size_t neighbours = 0;
};

// Every function also returns overflow when a result is too large for a double.
class RadialInterpolant {
public:
    // domain_error for points of different dimensions or none, more than 20 variables, numbers that are not finite,
    // options outside their range, too many points, and data that do not determine the interpolant to working
    // precision: two equal points without smoothing, all points on a line (a plane, ..) for the kernels of
    // degree 1, or a scale much larger than the distances.
    [[nodiscard]] static auto make(std::vector<std::vector<double>> points, std::vector<double> values,
                                   const RadialOptions& options) -> Result<RadialInterpolant>;

    // domain_error for a point with another number of coordinates or one that is not finite; with
    // `neighbours` also the errors of `make`. Far from the data the value is an extrapolation.
    [[nodiscard]] auto evaluate(std::span<const double> point) const -> Result<double>;
    // undefined_value at a data point with the kernel `linear`. With `neighbours` it is that of the local interpolant.
    [[nodiscard]] auto gradient(std::span<const double> point) const -> Result<std::vector<double>>;

    // About how much rounding can change a value among the data. It is large when the kernel is flat, since large
    // coefficients cancel then. 0 with `neighbours`, where it is not known in advance.
    [[nodiscard]] auto rounding() const -> double { return rounding_; }

    // For each datum its value less that of the interpolant through the others (Rippa): an estimate of the error,
    // and what to minimize over the scale and the smoothing. domain_error when the others do not determine an
    // interpolant, not_implemented with `neighbours`.
    [[nodiscard]] auto leave_one_out() const -> Result<std::vector<double>>;

private:
    RadialInterpolant() = default;
    [[nodiscard]] auto fits(std::span<const double> point) const -> bool;
    [[nodiscard]] auto near(std::span<const double> point) const -> Result<RadialInterpolant>;
    [[nodiscard]] auto local(std::span<const double> point) const -> std::vector<double>;

    RadialOptions options_;
    std::vector<std::vector<double>> points_;  // moved and scaled into [-1, 1], unless `neighbours`
    std::vector<double> values_;
    std::vector<double> centre_;
    double length_ = 1.0;
    std::vector<double> coefficients_;  // of the kernels, then of 1, x_1, x_2, ..
    double largest_ = 0.0;              // element of the matrix
    double rounding_ = 0.0;
    std::optional<SymmetricFactors> factors_;
    std::optional<spatial::KdTree> tree_;
};

}  // namespace nimblecas
