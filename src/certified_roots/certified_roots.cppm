// All zeros of functions and systems in a box, and of polynomials in the plane, with proofs.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.certified_roots;

import std;
import nimblecas.core;
import nimblecas.interval_arithmetic;

export namespace nimblecas {

struct RootSearchOptions {
    // Stop dividing a box when every side is at most this times max(1, |x|). Between 1e-15 and 1.
    double width = 1e-10;
    std::size_t max_boxes = 200'000;  // to examine
};

using RootBox = std::vector<RealEnclosure>;  // one interval for each variable

struct EnclosedRoots {
    // Each holds exactly one zero, and that zero is simple. In ascending order of the first variable.
    std::vector<RootBox> proved;
    // Boxes in which no zero could be proved or excluded: around a multiple zero, or where the function
    // is not defined everywhere. Any zero of the search box is in one of the two lists.
    std::vector<RootBox> undecided;
    auto operator==(const EnclosedRoots&) const -> bool = default;
};

using EnclosedFunction = std::function<EnclosedJet(const EnclosedJet&)>;
// The functions f_1 .. f_n of n variables. Constants among them may have an empty gradient.
using EnclosedSystem = std::function<std::vector<EnclosedJet>(std::span<const EnclosedJet>)>;

// The zeros of f in `range`, which is finite. f is written with the operations of
// nimblecas.interval_arithmetic, such as [](const auto& x) { return enclose_cos(x) - x; }; the result is as
// certain as they are. A proved interval around a zero at an end of the range can reach over it by the width.
// domain_error for an infinite range or bad options, not_converged when max_boxes is exceeded.
[[nodiscard]] auto enclose_roots(const EnclosedFunction& f, const RealEnclosure& range,
                                 const RootSearchOptions& options = {}) -> Result<EnclosedRoots>;

// The solutions of f_1 = .. = f_n = 0 in a finite box, n from 1 to 20, by the Krawczyk operator. The number of boxes
// grows exponentially with n when the box is large. domain_error also when the system does not
// return n functions with n derivatives each.
[[nodiscard]] auto enclose_solutions(const EnclosedSystem& system, const RootBox& box,
                                     const RootSearchOptions& options = {}) -> Result<EnclosedRoots>;

// A disc that holds exactly `count` zeros, with their multiplicity.
struct RootDisc {
    std::complex<double> centre;
    double radius;
    std::size_t count;
    auto operator==(const RootDisc&) const -> bool = default;
};
// Disjoint discs with all zeros of the polynomial sum c_k z^k, k from 0. Its coefficients are taken as exact.
// The discs of zeros too close to separate are united. The leading coefficients that are 0 are
// ignored; domain_error for the zero polynomial, for a coefficient that is not finite and a degree above 200.
// overflow when the discs cannot be computed in double precision.
[[nodiscard]] auto polynomial_root_discs(std::span<const std::complex<double>> coefficients)
    -> Result<std::vector<RootDisc>>;

}  // namespace nimblecas
