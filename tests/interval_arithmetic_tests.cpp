// Tests for nimblecas.interval_arithmetic: exact rational cases, and mpmath values at 25 digits, whose nearest
// doubles have to lie inside.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.interval_arithmetic;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kEpsilon = std::numeric_limits<double>::epsilon();

auto show(const RealEnclosure& x) -> std::string { return std::format("[{}, {}]", x.lower(), x.upper()); }
auto same(TestContext& t, const RealEnclosure& got, const RealEnclosure& expected, std::string_view what) -> void {
    t.expect(got == expected, std::format("{}: {}", what, show(got)));
}
// Holds the value, and is no wider than some units in the last place.
auto tight(TestContext& t, const RealEnclosure& got, double value, std::string_view what) -> void {
    t.expect(got.contains(value) && got.lower() < value && got.upper() > value && got.width() <= 20.0 * kEpsilon * std::abs(value),
             std::format("{}: {}", what, show(got)));
}

auto exact_cases(TestContext& t) -> void {
    const RealEnclosure a{-1.0, 2.0};
    const RealEnclosure b{3.0, 4.0};
    same(t, a + b, {2.0, 6.0}, "sum");
    same(t, a - b, {-5.0, -1.0}, "difference");
    same(t, a * b, {-4.0, 8.0}, "product");
    same(t, a * a, {-2.0, 4.0}, "product of two that are the same");
    same(t, enclose_square(a), {0.0, 4.0}, "square");
    same(t, RealEnclosure(1.0, 2.0) / RealEnclosure(-4.0, -2.0), {-1.0, -0.25}, "quotient");
    same(t, enclose_power(a, 3), {-1.0, 8.0}, "cube");
    same(t, enclose_power(a, 0), 1.0, "power 0");
    same(t, enclose_power(b, -2), RealEnclosure(1.0 / 16.0, (RealEnclosure{1.0} / 9.0).upper()), "power -2");
    same(t, enclose_power({2.0, 4.0}, -1), {0.25, 0.5}, "power -1");
    same(t, enclose_sqrt({4.0, 9.0}), {2.0, 3.0}, "square root");
    same(t, RealEnclosure(3.0, 1.0), {1.0, 3.0}, "ends in the wrong order");
    same(t, RealEnclosure{-1e308, 1e308}.middle(), 0.0, "middle");
    t.expect(b.contains(3.0) && !b.contains(2.9) && a.contains(RealEnclosure{0.0, 2.0}) &&
                 !a.contains_inside({0.0, 2.0}) && a.contains_inside({0.0, 1.0}) && !b.contains(a),
             "membership");
    t.expect(a.width() == 3.0 && a.magnitude() == 2.0 && a.is_finite(), "sizes");
}
auto rounding(TestContext& t) -> void {
    // 1/3 lies strictly between two doubles next to each other.
    const auto third = RealEnclosure{1.0} / 3.0;
    t.expect(third.upper() == std::nextafter(third.lower(), 1.0) && third.contains(1.0 / 3.0), show(third));
    const auto small = RealEnclosure{1.0} + 1e-30;
    same(t, small, {1.0, 1.0 + kEpsilon}, "1 + 1e-30");
    same(t, RealEnclosure{1.0} - 1e-30, {1.0 - 0.5 * kEpsilon, 1.0}, "1 - 1e-30");
    const auto tenth = RealEnclosure::around(0.1);
    t.expect((tenth * 3.0).contains(RealEnclosure{0.3}) && tenth.lower() < 0.1 && tenth.upper() > 0.1, "0.1");
    const auto lost = RealEnclosure{1e-200} * 1e-200;
    t.expect(lost.lower() < 0.0 || lost.upper() > 0.0, "underflow keeps the product inside");
    t.expect(enclose_square(1e-200).lower() == 0.0 && enclose_sqrt(enclose_square(1e-200)).is_finite(), "a square is not negative");
    t.expect((RealEnclosure{1e200} * 1e200).lower() < kInf, "overflow keeps the product inside");

    tight(t, enclose_exp(1.0), 2.718281828459045235, "exp 1");
    tight(t, enclose_log(3.0), 1.098612288668109691, "log 3");
    tight(t, enclose_sin(2.0), 0.9092974268256816954, "sin 2");
    tight(t, enclose_cos(2.0), -0.4161468365471423870, "cos 2");
    tight(t, enclose_atan(3.0), 1.249045772398254426, "atan 3");
    t.expect(enclose_sqrt(2.0).contains(std::numbers::sqrt2) && enclose_sqrt(2.0).width() < 3e-16, "sqrt 2");
}
auto waves(TestContext& t) -> void {
    const auto around_top = enclose_sin({1.0, 2.0});
    t.expect(around_top.upper() == 1.0 && around_top.contains(std::sin(1.0)) && around_top.lower() > 0.84, "sin over its maximum");
    const auto around_bottom = enclose_cos({3.0, 4.0});
    t.expect(around_bottom.lower() == -1.0 && around_bottom.upper() < -0.65, "cos over its minimum");
    const auto falling = enclose_cos({1.0, 2.0});
    t.expect(falling.lower() > -0.417 && falling.upper() < 0.541, "cos where it falls");
    same(t, enclose_sin({-10.0, 10.0}), {-1.0, 1.0}, "several periods");
    same(t, enclose_sin(1e6), {-1.0, 1.0}, "a large angle");
}
auto without_value(TestContext& t) -> void {
    const auto all = RealEnclosure::whole();
    same(t, RealEnclosure{1.0} / RealEnclosure{-1.0, 1.0}, all, "1 / 0");
    same(t, enclose_sqrt({-1.0, 1.0}), all, "sqrt below 0");
    same(t, enclose_log({0.0, 1.0}), all, "log 0");
    same(t, RealEnclosure{kNan}, all, "NaN");
    same(t, all - all, all, "infinite ends");
    same(t, all * 0.0, 0.0, "0 times the line");
    same(t, enclose_exp(all), {0.0, kInf}, "exp of the line");
    t.expect(!all.is_finite() && all.middle() == 0.0 && std::isfinite(RealEnclosure(1.0, kInf).middle()), "the line");
}
auto sets(TestContext& t) -> void {
    t.expect(common_part({0.0, 2.0}, {1.0, 3.0}) == RealEnclosure(1.0, 2.0), "common part");
    t.expect(!common_part({0.0, 1.0}, {2.0, 3.0}), "no common part");
    same(t, joined({0.0, 1.0}, {2.0, 3.0}), {0.0, 3.0}, "joined");
    t.expect(disjoint_union({{4.0, 5.0}, {0.0, 1.0}, {1.0, 2.0}, {4.2, 4.5}}) ==
                 std::vector<RealEnclosure>{{0.0, 2.0}, {4.0, 5.0}}, "union");
}
auto jets(TestContext& t) -> void {
    const auto x = EnclosedJet::variable(2.0, 0, 2);
    const auto y = EnclosedJet::variable(3.0, 1, 2);
    const auto f = x * x * y - y / x + 5.0;  // 12 - 1.5 + 5; 2xy + y/x^2 = 12.75; x^2 - 1/x = 3.5
    same(t, f.value, 15.5, "value");
    t.expect(f.gradient == std::vector<RealEnclosure>{12.75, 3.5}, "gradient");
    const auto slope = [](const EnclosedJet& jet) { return jet.gradient.at(0); };
    same(t, slope(enclose_power(x, 3)), 12.0, "x^3");
    same(t, slope(enclose_power(x, -1)), -0.25, "1/x");
    same(t, slope(enclose_square(x)), 4.0, "x^2");
    same(t, slope(enclose_sqrt(EnclosedJet::variable(4.0, 0, 1))), 0.25, "sqrt");
    same(t, slope(enclose_log(x)), 0.5, "log");
    same(t, slope(-(3.0 * x) - 1.0), -3.0, "linear");
    tight(t, slope(enclose_exp(EnclosedJet::variable(1.0, 0, 1))), 2.718281828459045235, "exp");
    tight(t, slope(enclose_sin(x)), -0.4161468365471423870, "sin");
    tight(t, slope(enclose_cos(x)), -0.9092974268256816954, "cos");
    t.expect(slope(enclose_atan(x)).contains(0.2) && slope(enclose_atan(x)).width() < 1e-16, "atan");
    const auto clash = x + EnclosedJet::variable(1.0, 0, 1);
    t.expect(clash.value == RealEnclosure::whole() && slope(clash) == RealEnclosure::whole(), "gradients of two sizes");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.interval_arithmetic")
        .test("exact cases", exact_cases)
        .test("rounding", rounding)
        .test("sine and cosine", waves)
        .test("without a value", without_value)
        .test("sets", sets)
        .test("jets", jets)
        .run();
}
