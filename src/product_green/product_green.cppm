// NimbleCAS Green functions on products of lines, half lines, intervals and circles: half space, quadrant, slab, wave guide, rectangle, box, torus.
// @author Olumuyiwa Oluwasanmi
//
// Convention: (-Delta + sigma) G(x, s) = delta(x - s) and (d/dt - Delta) K = 0 with K = delta(x - s) at t = 0, both with the conditions of the
// domain in x. Waves are outgoing for exp(-i w t): sigma = -k^2 without a further sign.
//
// Method: K is the product of the kernels of the factors, each by images for short times and by eigenfunctions for long ones. G is the
// integral of exp(-sigma t) K over the time, by Gauss rules in log t; for other sigma than those with |Im| <= Re, the times above some T are taken as the
// sum over the eigenfunctions instead (Ewald's method), which continues the integral. So the values keep about 12 digits for x next to s as well as far
// away. Sources: Carslaw and Jaeger, Conduction of Heat in Solids (2nd ed.), chapter 14; Ewald, Ann. Phys. 64 (1921) 253; Duffy, Green's Functions with
// Applications (2nd ed.), chapters 4 and 5.
//
// Errors: domain_error for sizes that do not agree, points outside, x = s where the kernel is infinite, and sigma at an eigenvalue or at the
// lower end of a continuous spectrum; not_converged for an integral that does not end, or more than 200000 eigenfunctions or images, or for waves on a half line with a film
// so small that a wave runs more than about 1000 lengths before the condition is felt; overflow.

export module nimblecas.product_green;

import std;
import nimblecas.core;
import nimblecas.free_green;

export namespace nimblecas::green {

// ---- Domains ----------------------------------------------------------------------------------------------------------------------------

// u = 0; du/dn = 0; du/dn + film u = 0 with film > 0 and the normal outward.
enum class EndCondition : std::uint8_t { value, slope, film };
struct DomainEnd {
    EndCondition kind = EndCondition::value;
    double film = 0.0;
};
struct WholeLine {};
struct HalfLine {  // x > 0
    DomainEnd end;
};
struct Interval {  // 0 < x < length
    double length = 1.0;
    DomainEnd left;
    DomainEnd right;
};
struct PeriodicLine {
    double length = 1.0;
};
using DomainFactor = std::variant<WholeLine, HalfLine, Interval, PeriodicLine>;
// 1 to 6 factors, one for each coordinate.
using ProductDomain = std::vector<DomainFactor>;

// Constants are eigenfunctions for 0: every factor has only ends of the kind `slope`, or is periodic.
[[nodiscard]] auto has_zero_mode(const ProductDomain& domain) -> bool;

// The images of the source up to a distance from x, the source among them. For ends of the kinds value and slope and for periodic factors, the
// Green function of any operator in Delta and the time is the sum of weight times the kernel in all of space at distance. overflow for more than a million.
struct ImageSource {
    std::vector<double> point;
    double weight = 1.0;
    double distance = 0.0;
};
[[nodiscard]] auto image_sources(const ProductDomain& domain, std::span<const double> x, std::span<const double> s, double radius) -> Result<std::vector<ImageSource>>;

// ---- Kernels -------------------------------------------------------------------------------------------------------------------------------

// A coordinate of s in which the derivative is taken; none by default.
using SourceAxis = std::optional<std::size_t>;

// For the diffusivity D take D t for t > 0.
[[nodiscard]] auto product_heat_kernel(const ProductDomain& domain, double t, std::span<const double> x, std::span<const double> s, SourceAxis axis = std::nullopt) -> Result<double>;
// 0 <= K <= upper for conditions u = 0 in any domain in n dimensions, and K >= lower: the kernel in all of space less the most that it reaches at
// the boundary up to the time t (the principle of the maximum). `depth` is the distance of x or of s to the boundary, the greater one is better.
struct KernelBounds {
    double lower = 0.0;
    double upper = 0.0;
};
[[nodiscard]] auto dirichlet_heat_bounds(int dimension, double t, double distance, double depth) -> Result<KernelBounds>;

// For sigma = 0:
//   where nothing decays (the line, the plane, a half plane with du/dn = 0, a slab with du/dn = 0) a constant is left open; it is the one for which
//   all of space has -r / 2 and -log(r) / (2 pi), and each image counts with these;
//   on a bounded domain with a zero mode this is the generalized function: -Delta G = delta(x - s) - 1 / volume, with the mean 0.
[[nodiscard]] auto product_green(const ProductDomain& domain, std::complex<double> sigma, std::span<const double> x, std::span<const double> s, SourceAxis axis = std::nullopt) -> Result<std::complex<double>>;
// (-Delta + sigma)^power for sigma >= 0 and 0 < power <= 100, without the zero mode for sigma = 0: power 2 is the plate on supports, 1/2 the root. domain_error where
// the integral over the time does not end.
[[nodiscard]] auto product_green_power(const ProductDomain& domain, double power, double sigma, std::span<const double> x, std::span<const double> s) -> Result<double>;

// The field of a source q(t) at s for the medium of wave_free in 1 to 3 dimensions, by the images that can have reached x.
[[nodiscard]] auto product_wave(const ProductDomain& domain, const WaveMedium& medium, const std::function<double(double)>& q, double t, std::span<const double> x, std::span<const double> s) -> Result<double>;
// The kernel of exp(tau Delta) for a complex tau with Re tau > 0, the heat kernel continued: tau = i a t + b is that of d/dt - i a Delta seen with the resolution sqrt(b). Relative error
// about 1e-12 of the largest value for a film between two ends, and of the value itself for the others.
[[nodiscard]] auto product_evolution_kernel(const ProductDomain& domain, std::complex<double> tau, std::span<const double> x, std::span<const double> s) -> Result<std::complex<double>>;
// d/dt - i a Delta, on lines and half lines with ends of the kinds value and slope. On an interval the kernel is no function, but a sum of points for special times: domain_error;
// product_evolution_kernel has it for complex times.
[[nodiscard]] auto product_schroedinger(const ProductDomain& domain, double a, double t, std::span<const double> x, std::span<const double> s) -> Result<std::complex<double>>;

// ---- Solutions ------------------------------------------------------------------------------------------------------------------------------

// The part of the boundary where the coordinate `axis` is 0, or its length.
struct DomainFace {
    std::size_t axis = 0;
    bool upper = false;
    auto operator==(const DomainFace&) const -> bool = default;
};
// What is given on a face: u for the kind value, du/dn for slope, du/dn + film u for film.
using BoundaryData = std::function<double(const DomainFace& face, std::span<const double> y)>;
using DomainFunction = std::function<double(std::span<const double> y)>;
// The kernel that carries boundary data at y inside: -dG/dn for the kind value, G for the others.
[[nodiscard]] auto product_poisson_kernel(const ProductDomain& domain, std::complex<double> sigma, std::span<const double> x, const DomainFace& face, std::span<const double> y) -> Result<std::complex<double>>;

struct DomainSolution {
    double value = 0.0;
    // With a zero mode: the integral of the source and of the boundary data, which has to be 0. The value belongs to the source less its mean.
    double defect = 0.0;
};
// -Delta u + sigma u = f with boundary data, sigma >= 0, in 1 to 3 dimensions; either function can be empty. By 40 points of Gauss for each coordinate at
// each time: for functions that are smooth on the scale of the domain, and on unbounded factors on the scale of the distance to their support.
// domain_error where nothing decays, as in the plane for sigma = 0: use the kernel.
[[nodiscard]] auto solve_on_product(const ProductDomain& domain, double sigma, const DomainFunction& f, const BoundaryData& g, std::span<const double> x) -> Result<DomainSolution>;

// du/dt - diffusivity Delta u = source with an initial state and boundary data that may depend on the time (Duhamel's principle); each can be empty.
struct HeatData {
    DomainFunction initial;
    std::function<double(std::span<const double> y, double t)> source;
    std::function<double(const DomainFace& face, std::span<const double> y, double t)> boundary;
};
[[nodiscard]] auto heat_on_product(const ProductDomain& domain, double diffusivity, const HeatData& data, double t, std::span<const double> x) -> Result<double>;

}  // namespace nimblecas::green

// Between the units of this module.
namespace nimblecas::green {

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void>;

struct FactorValue {
    double whole = 0.0;
    double lasting = 0.0;  // the part that stays longest: 1 / length for a zero mode, (4 pi t)^(-1/2) for each image on an unbounded factor
    double rest = 0.0;     // without it
};
struct FactorMode {
    double eigenvalue = 0.0;
    double product = 0.0;  // of the eigenfunction at x and at s, or its derivative there
};
struct FactorImage {
    double at = 0.0;
    double weight = 1.0;
    double sign = 1.0;  // of the derivative of `at` in s
};
// The heat kernel, eigenfunctions and images of one factor.
class FactorKernel {
public:
    static auto make(const DomainFactor& factor) -> Result<FactorKernel>;
    auto bounded() const -> bool { return length_ < std::numeric_limits<double>::infinity(); }
    auto zero_mode() const -> bool { return zero_mode_; }
    auto length() const -> double { return length_; }
    auto contains(double x) const -> bool;
    auto distance(double x, double s) const -> double;
    auto decay() const -> double;  // the power of 1 / t for long times on an unbounded factor
    auto at(double t, double x, double s, bool slope) const -> FactorValue;
    auto mode(std::size_t n, double x, double s, bool slope) const -> FactorMode;  // of a bounded factor
    auto images(double x, double s, double radius) const -> Result<std::vector<FactorImage>>;
    // The kernel for a complex time with Re tau > 0, by images or eigenfunctions, whichever are fewer.
    auto evolved(std::complex<double> tau, double x, double s) const -> Result<std::complex<double>>;

private:
    DomainFactor factor_;
    double length_ = std::numeric_limits<double>::infinity();
    double change_ = 0.0;  // the time from which eigenfunctions are used
    bool zero_mode_ = false;
    bool film_ = false;
};
auto factors_of(const ProductDomain& domain) -> Result<std::vector<FactorKernel>>;

// The integral of f(t) dt by panels in log t from exp(start) downward, and upward too, until five in a row are below the tolerance.
auto log_time_integral(const std::function<std::complex<double>(double)>& f, double start, bool down_only = false, double tolerance = 1e-17) -> Result<std::complex<double>>;

}  // namespace nimblecas::green
