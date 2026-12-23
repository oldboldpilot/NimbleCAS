// Tests for nimblecas.bessel_complex_order. The tables are from mpmath with 60 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bessel_complex_order;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

// Relative to the modulus.
auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 4e-16) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
[[maybe_unused]] auto near(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 4e-16) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}
auto bessel_j(TestContext& t) -> void {
    near(t, bessel_j_of_order({0.5, 1.0}, {2.0, -1.0}), {2.771908252026087092, 1.111196031617690373}, "bessel_j_of_order");
    near(t, bessel_j_of_order({2.0, 0.0}, {-3.0, 0.0}), {0.4860912605858910769, -1.499813913737000359e-62}, "bessel_j_of_order");
    near(t, bessel_j_of_order({-1.5, 0.0}, {0.0, 0.125}), {12.66602747235508762, 12.66602747235508762}, "bessel_j_of_order");
    near(t, bessel_j_of_order({3.0, -20.0}, {40.0, 5.0}), {-29638167403674.83146, 162667226447351.0423}, "bessel_j_of_order");
    near(t, bessel_j_of_order({0.3333333333333333, 0.0}, {-300.0, 20.0}), {-2770793.261889583713, -10813215.10253898617}, "bessel_j_of_order");
    near(t, bessel_j_of_order({7.0, 0.0}, {260.0, 0.0}), -0.04909326861277208129, "bessel_j_of_order");
    near(t, bessel_j_of_order({0.0, 0.0}, {0.001, 0.0}), 0.999999750000015625, "bessel_j_of_order");
}
auto bessel_y(TestContext& t) -> void {
    near(t, bessel_y_of_order({0.5, 1.0}, {2.0, -1.0}), {1.107897478043893981, -2.72911794673771612}, "bessel_y_of_order");
    near(t, bessel_y_of_order({2.0, 0.0}, {-3.0, 0.0}), {-0.1604003934849237297, 0.9721825211717821538}, "bessel_y_of_order");
    near(t, bessel_y_of_order({-1.5, 0.0}, {0.0, 0.125}), {0.008324291159693582894, -0.008324291159693582894}, "bessel_y_of_order");
    near(t, bessel_y_of_order({3.0, -20.0}, {40.0, 5.0}), {-162667226447351.0423, -29638167403674.83146}, "bessel_y_of_order");
    near(t, bessel_y_of_order({0.3333333333333333, 0.0}, {-300.0, 20.0}), {10813215.10253898608, -2770793.261889583742}, "bessel_y_of_order");
    near(t, bessel_y_of_order({7.0, 0.0}, {260.0, 0.0}), -0.006266730189301775136, "bessel_y_of_order");
    near(t, bessel_y_of_order({0.0, 0.0}, {0.001, 0.0}), -4.471416611375923256, "bessel_y_of_order");
}
auto bessel_i(TestContext& t) -> void {
    near(t, bessel_i_of_order({0.5, 1.0}, {2.0, -1.0}), {1.867741853497673185, -2.70279161143281504}, "bessel_i_of_order");
    near(t, bessel_i_of_order({2.0, 0.0}, {-3.0, 0.0}), {2.245212440929951155, -2.456561923449308629e-60}, "bessel_i_of_order");
    near(t, bessel_i_of_order({-1.5, 0.0}, {0.0, 0.125}), {12.86549928893098568, 12.86549928893098568}, "bessel_i_of_order");
    near(t, bessel_i_of_order({3.0, -20.0}, {40.0, 5.0}), {2.395187135503260373e+18, -1.128881057125004811e+18}, "bessel_i_of_order");
    near(t, bessel_i_of_order({0.3333333333333333, 0.0}, {-300.0, 20.0}), {4.459123514283744135e+128, -3.124121150481399375e+127}, "bessel_i_of_order");
    near(t, bessel_i_of_order({7.0, 0.0}, {260.0, 0.0}), 1.858649300720330464e+111, "bessel_i_of_order");
    near(t, bessel_i_of_order({0.0, 0.0}, {0.001, 0.0}), 1.000000250000015625, "bessel_i_of_order");
}
auto bessel_k(TestContext& t) -> void {
    near(t, bessel_k_of_order({0.5, 1.0}, {2.0, -1.0}), {0.02064864049261812186, 0.08579590585560097426}, "bessel_k_of_order");
    near(t, bessel_k_of_order({2.0, 0.0}, {-3.0, 0.0}), {0.06151045847174203766, -7.053542910173942152}, "bessel_k_of_order");
    near(t, bessel_k_of_order({-1.5, 0.0}, {0.0, 0.125}), {-20.22211399341913624, -20.19604405745115709}, "bessel_k_of_order");
    near(t, bessel_k_of_order({3.0, -20.0}, {40.0, 5.0}), {5.133359429128267903e-21, 1.725445762930595428e-21}, "bessel_k_of_order");
    near(t, bessel_k_of_order({0.3333333333333333, 0.0}, {-300.0, 20.0}), {-1.262266889563840203e+129, -6.154395493481581436e+128}, "bessel_k_of_order");
    near(t, bessel_k_of_order({7.0, 0.0}, {260.0, 0.0}), 1.034290796354935242e-114, "bessel_k_of_order");
    near(t, bessel_k_of_order({0.0, 0.0}, {0.001, 0.0}), 7.023688800562381323, "bessel_k_of_order");
}
auto hankel_1(TestContext& t) -> void {
    near(t, hankel_1_of_order({0.5, 1.0}, {2.0, -1.0}), {5.501026198763803212, 2.219093509661584354}, "hankel_1_of_order");
    near(t, hankel_1_of_order({2.0, 0.0}, {-3.0, 0.0}), {-0.4860912605858910769, -0.1604003934849237297}, "hankel_1_of_order");
    near(t, hankel_1_of_order({-1.5, 0.0}, {0.0, 0.125}), {12.6743517635147812, 12.6743517635147812}, "hankel_1_of_order");
    near(t, hankel_1_of_order({3.0, -20.0}, {40.0, 5.0}), {-1.300300442662415322e-17, -4.066141321949457657e-17}, "hankel_1_of_order");
    near(t, hankel_1_of_order({0.3333333333333333, 0.0}, {-300.0, 20.0}), {2.960111035907395983e-11, -9.010444667998536547e-11}, "hankel_1_of_order");
    near(t, hankel_1_of_order({7.0, 0.0}, {260.0, 0.0}), {-0.04909326861277208129, -0.006266730189301775136}, "hankel_1_of_order");
    near(t, hankel_1_of_order({0.0, 0.0}, {0.001, 0.0}), {0.999999750000015625, -4.471416611375923256}, "hankel_1_of_order");
}
auto hankel_2(TestContext& t) -> void {
    near(t, hankel_2_of_order({0.5, 1.0}, {2.0, -1.0}), {0.04279030528837097255, 0.003298553573796392024}, "hankel_2_of_order");
    near(t, hankel_2_of_order({2.0, 0.0}, {-3.0, 0.0}), {1.458273781757673231, 0.1604003934849237297}, "hankel_2_of_order");
    near(t, hankel_2_of_order({-1.5, 0.0}, {0.0, 0.125}), {12.65770318119539403, 12.65770318119539403}, "hankel_2_of_order");
    near(t, hankel_2_of_order({3.0, -20.0}, {40.0, 5.0}), {-59276334807349.66292, 325334452894702.0846}, "hankel_2_of_order");
    near(t, hankel_2_of_order({0.3333333333333333, 0.0}, {-300.0, 20.0}), {-5541586.523779167455, -21626430.20507797225}, "hankel_2_of_order");
    near(t, hankel_2_of_order({7.0, 0.0}, {260.0, 0.0}), {-0.04909326861277208129, 0.006266730189301775136}, "hankel_2_of_order");
    near(t, hankel_2_of_order({0.0, 0.0}, {0.001, 0.0}), {0.999999750000015625, 4.471416611375923256}, "hankel_2_of_order");
}
auto spherical(TestContext& t) -> void {
    near(t, spherical_bessel_i2(0, {0.5, 0.0}), 2.25525193041276157, "spherical_bessel_i2");
    near(t, spherical_bessel_i2(1, {2.0, -1.0}), {0.6847657105052281154, -0.8333991422270765571}, "spherical_bessel_i2");
    near(t, spherical_bessel_i2(5, {0.0, 0.001}), {9.45000052500001757e+20, 0.0}, "spherical_bessel_i2");
    near(t, spherical_bessel_i2(12, {30.0, 0.0}), 13157141224.43225262, "spherical_bessel_i2");
}
auto kelvin(TestContext& t) -> void {
    near(t, kelvin_ber_of_order(0.0, 1.5), 0.9210721835462557641, "kelvin_ber_of_order");
    near(t, kelvin_bei_of_order(0.0, 1.5), 0.5575600623030866949, "kelvin_bei_of_order");
    near(t, kelvin_ker_of_order(0.0, 1.5), 0.05293491548771044053, "kelvin_ker_of_order");
    near(t, kelvin_kei_of_order(0.0, 1.5), -0.3313955623385584953, "kelvin_kei_of_order");
    near(t, kelvin_ber_of_order(1.0, 0.25), -0.08907708100912312232, "kelvin_ber_of_order");
    near(t, kelvin_bei_of_order(1.0, 0.25), 0.08769601776009940905, "kelvin_bei_of_order");
    near(t, kelvin_ker_of_order(1.0, 0.25), -2.938419069170929999, "kelvin_ker_of_order");
    near(t, kelvin_kei_of_order(1.0, 0.25), -2.583398907904346721, "kelvin_kei_of_order");
    near(t, kelvin_ber_of_order(-2.5, 7.0), 8.95088662525676564, "kelvin_ber_of_order");
    near(t, kelvin_bei_of_order(-2.5, 7.0), 12.89758626649880201, "kelvin_bei_of_order");
    near(t, kelvin_ker_of_order(-2.5, 7.0), -0.0005312418835075139071, "kelvin_ker_of_order");
    near(t, kelvin_kei_of_order(-2.5, 7.0), -0.004509930473885546206, "kelvin_kei_of_order");
    near(t, kelvin_ber_of_order(0.75, 60.0), 98454665399104324.21, "kelvin_ber_of_order");
    near(t, kelvin_bei_of_order(0.75, 60.0), -95206771879885157.93, "kelvin_bei_of_order");
    near(t, kelvin_ker_of_order(0.75, 60.0), 6.083713991492259045e-20, "kelvin_ker_of_order");
    near(t, kelvin_kei_of_order(0.75, 60.0), -1.017657664952961902e-21, "kelvin_kei_of_order");
}

auto special_values(TestContext& t) -> void {
    const double pi = std::numbers::pi;
    // Order 1/2: elementary functions; and the values on both sides of the cut.
    near(t, bessel_j_of_order(0.5, 2.0), std::sin(2.0) / std::sqrt(pi), "J_(1/2)");
    near(t, bessel_k_of_order(0.5, {0.0, 1.0}), std::sqrt(0.5 * pi) * std::polar(1.0, -1.0 - 0.25 * pi), "K_(1/2)");
    near(t, bessel_k_of_order(0.5, {-1.0, 0.0}), {0.0, -std::sqrt(0.5 * pi) * std::exp(1.0)}, "the cut, from above");
    near(t, bessel_k_of_order(0.5, {-1.0, -1e-300}), {0.0, std::sqrt(0.5 * pi) * std::exp(1.0)}, "below the cut");
    t.expect(bessel_j_of_order(0.0, 0.0) == Complex{1.0} && bessel_j_of_order(2.5, 0.0) == Complex{} && bessel_i_of_order(-3.0, 0.0) == Complex{}, "z = 0");
    t.expect(kelvin_ber_of_order(0.0, 0.0) == 1.0 && kelvin_bei_of_order(0.0, 0.0) == 0.0, "x = 0");
    // The cosine in ker_0 at its first zero 1.71854...
    t.expect(std::abs(kelvin_ker_of_order(0.0, 1.7185428).value_or(1.0)) < 1e-7, "a zero of ker");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const double nan = std::nan("");
    t.expect(bessel_j_of_order(nan, 1.0) == domain && bessel_i_of_order(1.0, {0.0, nan}) == domain && bessel_j_of_order(-0.5, 0.0) == domain, "J and I");
    t.expect(bessel_y_of_order(1.0, 0.0) == domain && bessel_k_of_order(1.0, 0.0) == domain && hankel_1_of_order(1.0, 0.0) == domain && hankel_2_of_order(1.0, 0.0) == domain, "z = 0");
    t.expect(spherical_bessel_i2(-1, 1.0) == domain && spherical_bessel_i2(0, 0.0) == domain && spherical_bessel_i2(1'000'000, 1.0) == std::unexpected(MathError::not_implemented), "i2");
    t.expect(kelvin_ber_of_order(1.0, -1.0) == domain && kelvin_bei_of_order(nan, 1.0) == domain && kelvin_ker_of_order(0.0, 0.0) == domain && kelvin_kei_of_order(1.0, -1.0) == domain, "Kelvin");
    t.expect(bessel_i_of_order(0.0, 800.0) == std::unexpected(MathError::overflow) && bessel_k_of_order(0.0, 800.0) == Complex{}, "the range of double");
    t.expect(bessel_j_of_order(1e7, 1e7) == std::unexpected(MathError::not_implemented), "large orders");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.bessel_complex_order")
        .test("J", bessel_j)
        .test("Y", bessel_y)
        .test("I", bessel_i)
        .test("K", bessel_k)
        .test("H1", hankel_1)
        .test("H2", hankel_2)
        .test("i2", spherical)
        .test("Kelvin", kelvin)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
