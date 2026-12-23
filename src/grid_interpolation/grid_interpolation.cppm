// Interpolation of values on a rectangular grid in several variables, with derivatives and integrals.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.grid_interpolation;

import std;
import nimblecas.core;

export namespace nimblecas {

enum class GridMethod : std::uint8_t {
    linear,    // continuous
    cubic,     // the cubic spline that has no knots next to the ends: two continuous derivatives
    monotone,  // cubic pieces that rise and fall only where the data do (Fritsch and Carlson), for one variable
};

// The nodes along each of 1 to 6 variables, at least two and ascending.
using GridAxes = std::vector<std::vector<double>>;

class GridInterpolant {
public:
    // The values at the nodes, in the order in which the last variable changes fastest: as many as the
    // product of the numbers of nodes, at most 2^24. domain_error for other sizes, nodes that do not
    // ascend, numbers that are not finite, and `monotone` with several variables. overflow when a slope is
    // too large for a double.
    [[nodiscard]] static auto make(GridAxes axes, std::vector<double> values, GridMethod method)
        -> Result<GridInterpolant>;

    [[nodiscard]] auto axes() const -> const GridAxes& { return axes_; }

    // domain_error outside the grid, since nothing is extrapolated, and for a point with another number of
    // variables; overflow when the result is too large. The same holds for the functions below.
    [[nodiscard]] auto evaluate(std::span<const double> point) const -> Result<double>;
    // The partial derivative with these orders (domain_error if negative), one for each variable. At a
    // node where it jumps it is that of the cell after the node, or of the last cell.
    [[nodiscard]] auto derivative(std::span<const double> point, std::span<const int> orders) const -> Result<double>;
    [[nodiscard]] auto gradient(std::span<const double> point) const -> Result<std::vector<double>>;
    // Over the box between two points; the sign changes with each variable that has from > to.
    [[nodiscard]] auto integral(std::span<const double> from, std::span<const double> to) const -> Result<double>;

private:
    // The part that a node has in a linear functional of a cubic: of the value there, and of the slope.
    struct Weight {
        std::size_t node;
        double of_value;
        double of_slope;
    };
    using Weights = std::vector<Weight>;

    GridInterpolant() = default;
    // The product of one functional for each variable, of the interpolant.
    [[nodiscard]] auto combined(const std::vector<Weights>& weights) const -> Result<double>;
    [[nodiscard]] auto cell_of(std::size_t axis, double x) const -> std::size_t;
    [[nodiscard]] auto weights_at(std::size_t axis, double x, int order) const -> Weights;
    [[nodiscard]] auto weights_between(std::size_t axis, double from, double to) const -> Weights;

    GridAxes axes_;
    GridMethod method_ = GridMethod::cubic;
    // The values and their derivatives: element k is differentiated once with respect to each variable
    // whose bit is set in k. The last variable has the lowest bit. Only element 0 for linear.
    std::vector<std::vector<double>> tables_;
};

}  // namespace nimblecas
