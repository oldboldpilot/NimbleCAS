// Tests for nimblecas.heun_pairs. The table is from another program in mpmath with 40 digits, which matches the Frobenius series at
// the two points in the original variable and counts the zeros between them.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.heun_functions;
import nimblecas.heun_pairs;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;
using enum HeunPoint;

namespace {

struct Known {
    HeunPoint first;
    HeunPoint second;
    int m;
    HeunRealParameters p;
    double q;
    Complex z;
    Complex value;
};
constexpr HeunRealParameters kA{2, 0.5, 0.75, 1, 0.5};
constexpr HeunRealParameters kB{3, 1.5, 0.5, 0.75, 1};
constexpr HeunRealParameters kC{-1.5, 0.5, 1, 1.25, 0.5};
constexpr HeunRealParameters kD{0.4, 0.75, 1.5, 1, 1};
constexpr HeunRealParameters kG{-1, 1.25, 0.5, 0.5, 1};
constexpr HeunRealParameters kH{0.5, 0.75, 0.5, 1, 0.5};
constexpr HeunRealParameters kJ{2, 3.25, 0.75, 1.5, 0.5};
constexpr std::array kKnown = std::to_array<Known>({
    {one, a, 0, kA, 0.51672620428086083618, 1.25, 0.93777800341586842088},
    {one, a, 1, kA, 2.3116088760447555234, 1.25, 0.1859096326460445769},
    {one, a, 2, kA, 6.9756925215307339259, 1.25, -0.8261156779952414611},
    {one, a, 3, kA, 14.512236115208656537, {1.1, 0.3}, {-5.5891010913891234337, 1.5077189922625564596}},
    {zero, one, 0, kB, 0.32623110597570661057, {-0.25, 0.5}, {0.95892681836556720056, 0.064126061939247742599}},
    {zero, one, 3, kB, -27.389475596863676319, {-0.25, 0.5}, {-0.54734267659080269812, -12.218841507904207723}},
    {zero, a, 0, kC, -0.42901232208905016284, -0.5, 0.90678222471941790848},
    {zero, a, 4, kC, -32.887866419229503096, -0.5, 0.1331797344621627922},
    {zero, a, 1, kD, -1.5514215314549086211, 0.1, 0.56422858017727258804},
    {zero, a, 6, kD, -33.76484748642000343, 0.1, 0.25147394672571993421},
    {a, one, 0, kD, 0.80189032979702257583, 0.6, 0.82154068897698989753},
    {a, one, 4, kD, 14.439342838233502272, 0.6, 0.15068225821018026509},
    {a, infinity, 0, kA, 0.26147312196496513353, 2.5, 0.8694524614212819429},
    {a, infinity, 6, kA, -55.725320584556099366, 2.5, 0.46900015631059447469},
    {one, infinity, 0, kG, -1.0289865375600578526, 1.75, 0.60726054074862957865},
    {one, infinity, 1, kG, -4.9820536812345549029, 1.75, 0.025332593754914808587},
    {one, infinity, 1, kH, -1.1431046292815325493, {1.25, 0.25}, {-0.1582358134476829937, -0.47198794814682023306}},
    {one, infinity, 4, kH, -13.524289172376336398, {1.25, 0.25}, {1.4750080447214050704, 1.7270819135674165897}},
    {a, infinity, 0, kG, 1.5219651925708292202, -1.5, 0.6932620686488914094},
    {a, infinity, 4, kG, 35.980754868079856055, -1.5, -0.10795963238205359533},
    {one, zero, 0, kJ, 1.7432554296358056253, 0.75, 0.73979560159671290696},
    {one, zero, 6, kJ, -58.412943675817244428, 0.75, 0.024668555516865739055},
});

auto table(TestContext& t) -> void {
    std::ranges::for_each(kKnown, [&](const Known& k) {
        const std::string name = std::format("({}, {})Hf_{} for a = {}", static_cast<int>(k.first), static_cast<int>(k.second), k.m, k.p.a);
        t.expect_that(heun_pair_eigenvalue(k.first, k.second, k.m, k.p), [&](double q) { return std::abs(q - k.q) <= 4e-16 * std::abs(k.q); }, name + ": q");
        t.expect_that(heun_pair(k.first, k.second, k.m, k.p, k.z), [&](Complex v) { return std::abs(v - k.value) <= 4e-16 * std::abs(k.value); }, name);
    });
}

auto special_values(TestContext& t) -> void {
    t.expect(heun_pair(one, a, 2, kA, 1.0) == Complex{1.0} && heun_pair(a, infinity, 1, kA, 2.0) == Complex{1.0}, "1 at the first point");
    const auto near = [](double x, double y) { return std::abs(x - y) <= 1e-15 * std::abs(y); };
    // The power series of nimblecas.heun_functions.
    t.expect_that(heun_pair_eigenvalue(zero, one, 5, kB), [&](double q) { return near(q, heun_f_eigenvalue(5, kB).value_or(0.0)); }, "q of (0, 1)");
    t.expect_that(heun_pair(zero, one, 5, kB, {-1.5, 1.0}), [](Complex v) { return std::abs(v - heun_f(5, kB, {-1.5, 1.0}).value_or(Complex{})) <= 1e-15 * std::abs(v); }, "(0, 1)Hf");
    // Where that has too few terms.
    t.expect_error(heun_f_eigenvalue(0, {1.05, 0.5, 0.5, 1.0, 1.0}), MathError::not_implemented, "the power series near a = 1");
    t.expect_that(heun_pair_eigenvalue(zero, one, 0, {1.05, 0.5, 0.5, 1.0, 1.0}), [](double q) { return q > 0.0 && q < 0.25; }, "a = 1.05");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    t.expect(heun_pair_eigenvalue(zero, a, 0, kA) == domain && heun_pair_eigenvalue(one, infinity, 0, kA) == domain, "points that are not neighbours");
    t.expect(heun_pair_eigenvalue(infinity, a, 0, kA) == domain && heun_pair_eigenvalue(one, one, 0, kA) == domain && heun_pair_eigenvalue(one, a, -1, kA) == domain, "points and number");
    t.expect(heun_pair_eigenvalue(one, a, 0, {1, 0.5, 0.5, 1, 1}) == domain && heun_pair_eigenvalue(one, a, 0, {2, 0.5, 0.75, 1, -0.5}) == domain && heun_pair_eigenvalue(a, infinity, 0, {2, 0.5, 1.75, 1, 1}) == domain, "parameters");
    t.expect(heun_pair(one, a, 0, kA, 0.0) == domain && heun_pair(one, a, 0, kA, -3.0) == domain && heun_pair(a, infinity, 0, kA, 1.0) == domain && heun_pair(a, infinity, 0, kA, -4.0) == domain && heun_pair(one, a, 0, kA, std::nan("")) == domain, "the cuts");
    t.expect(heun_pair(one, a, 0, kA, 5.0).has_value() && heun_pair(a, infinity, 0, kA, 1.5).has_value(), "beyond the pair");
    t.expect(heun_pair_eigenvalue(one, a, 301, kA) == std::unexpected(MathError::not_implemented) && heun_pair_eigenvalue(zero, one, 0, {1.001, 0.5, 0.5, 1, 1}) == std::unexpected(MathError::not_implemented), "too large and too close");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.heun_pairs").test("table", table).test("special values", special_values).test("refusals", refusals).run(); }
