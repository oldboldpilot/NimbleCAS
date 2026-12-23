// Intervals of real numbers with outward rounding, and derivatives over them.
// @author Olumuyiwa Oluwasanmi
//
// Every operation returns an interval that holds the exact result for all numbers of its arguments. The
// four operations and square roots are rounded to the next double at most. The elementary functions
// add 4 units in the last place to what the C++ library returns, and are correct if its error is less.

export module nimblecas.interval_arithmetic;

import std;
import nimblecas.core;

export namespace nimblecas {

// The numbers from lower to upper, which may be infinite. An operation that is not defined on the whole
// of its argument, such as 1/x or sqrt(x - 1) on [-1, 2], returns the whole line: it says nothing, and
// a test that relies on it fails safely. The same holds for an interval that was made from a NaN.
class RealEnclosure {
public:
    constexpr RealEnclosure() = default;  // 0
    RealEnclosure(double value);          // NOLINT(google-explicit-constructor): the exact double, so that 2.0 * x works
    // From the smaller to the larger; NaN gives the whole line, and infinity the numbers beyond the largest double.
    RealEnclosure(double a, double b);
    [[nodiscard]] static auto whole() -> RealEnclosure;
    // The double next to a decimal constant is not the constant: 0.1 lies in around(0.1).
    [[nodiscard]] static auto around(double value) -> RealEnclosure;

    [[nodiscard]] auto lower() const -> double { return lower_; }
    [[nodiscard]] auto upper() const -> double { return upper_; }
    [[nodiscard]] auto middle() const -> double;  // finite, and in the interval
    [[nodiscard]] auto width() const -> double;   // rounded up
    [[nodiscard]] auto magnitude() const -> double;  // the largest |x|
    [[nodiscard]] auto is_finite() const -> bool;
    [[nodiscard]] auto contains(double x) const -> bool { return lower_ <= x && x <= upper_; }
    [[nodiscard]] auto contains(const RealEnclosure& other) const -> bool;
    // Without the ends in common, except where both are infinite.
    [[nodiscard]] auto contains_inside(const RealEnclosure& other) const -> bool;

    auto operator==(const RealEnclosure&) const -> bool = default;
    [[nodiscard]] auto operator-() const -> RealEnclosure;
    friend auto operator+(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure;
    friend auto operator-(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure;
    friend auto operator*(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure;
    friend auto operator/(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure;

private:
    double lower_ = 0.0;
    double upper_ = 0.0;
};

[[nodiscard]] auto enclose_square(const RealEnclosure& x) -> RealEnclosure;
[[nodiscard]] auto enclose_power(const RealEnclosure& x, int exponent) -> RealEnclosure;  // x^0 is 1
[[nodiscard]] auto enclose_sqrt(const RealEnclosure& x) -> RealEnclosure;
[[nodiscard]] auto enclose_exp(const RealEnclosure& x) -> RealEnclosure;
[[nodiscard]] auto enclose_log(const RealEnclosure& x) -> RealEnclosure;
[[nodiscard]] auto enclose_sin(const RealEnclosure& x) -> RealEnclosure;  // [-1, 1] beyond |x| = 10^5
[[nodiscard]] auto enclose_cos(const RealEnclosure& x) -> RealEnclosure;
[[nodiscard]] auto enclose_atan(const RealEnclosure& x) -> RealEnclosure;

// The numbers in both, or nothing.
[[nodiscard]] auto common_part(const RealEnclosure& a, const RealEnclosure& b) -> std::optional<RealEnclosure>;
// The smallest interval that holds both.
[[nodiscard]] auto joined(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure;
// The union of any intervals as disjoint ones in ascending order.
[[nodiscard]] auto disjoint_union(std::vector<RealEnclosure> parts) -> std::vector<RealEnclosure>;

// A function value over a box with its partial derivatives there. The gradients of two operands have the
// same size, or one is empty, which stands for a constant; otherwise the result is the whole line with a
// gradient of whole lines.
struct EnclosedJet {
    RealEnclosure value;
    std::vector<RealEnclosure> gradient = {};

    // The variable with this index of `count`, which is at most 2^20. Beyond the count it has no derivative.
    [[nodiscard]] static auto variable(const RealEnclosure& value, std::size_t index, std::size_t count) -> EnclosedJet;
    [[nodiscard]] auto operator-() const -> EnclosedJet;
    friend auto operator+(const EnclosedJet& a, const EnclosedJet& b) -> EnclosedJet;
    friend auto operator-(const EnclosedJet& a, const EnclosedJet& b) -> EnclosedJet;
    friend auto operator*(const EnclosedJet& a, const EnclosedJet& b) -> EnclosedJet;
    friend auto operator/(const EnclosedJet& a, const EnclosedJet& b) -> EnclosedJet;
    friend auto operator+(const EnclosedJet& a, double b) -> EnclosedJet;
    friend auto operator-(const EnclosedJet& a, double b) -> EnclosedJet;
    friend auto operator*(double a, const EnclosedJet& b) -> EnclosedJet;
};
[[nodiscard]] auto enclose_square(const EnclosedJet& x) -> EnclosedJet;
[[nodiscard]] auto enclose_power(const EnclosedJet& x, int exponent) -> EnclosedJet;
[[nodiscard]] auto enclose_sqrt(const EnclosedJet& x) -> EnclosedJet;
[[nodiscard]] auto enclose_exp(const EnclosedJet& x) -> EnclosedJet;
[[nodiscard]] auto enclose_log(const EnclosedJet& x) -> EnclosedJet;
[[nodiscard]] auto enclose_sin(const EnclosedJet& x) -> EnclosedJet;
[[nodiscard]] auto enclose_cos(const EnclosedJet& x) -> EnclosedJet;
[[nodiscard]] auto enclose_atan(const EnclosedJet& x) -> EnclosedJet;

}  // namespace nimblecas
