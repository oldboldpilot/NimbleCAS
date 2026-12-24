// Tests for nimblecas.elementary: values from mpmath with 900 bits, rounded to double, that have to agree in every bit.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.big_elementary;
import nimblecas.elementary;
import nimblecas.testing;

using nimblecas::MathError;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using F = nimblecas::ElementaryFunction;
namespace elementary = nimblecas::elementary;
using elementary::Complex;

namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kPi = std::numbers::pi;

struct Value {
    F f;
    Complex z;
    Complex w;
};
constexpr std::array kValues = std::to_array<Value>({
    {F::exp, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.13cd67aaae38cp-1, -0x1.f0bbf374d9244p+0}},
    {F::exp, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.c22fd8912de6fp-5, 0x1.68732f821f03dp-9}},
    {F::exp, {-0x1.7480000000000p+9, 0x1.8000000000000p+1}, {-0x0.0000000000001p-1022, 0x0.0p+0}},
    {F::expm1, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {-0x1.d86530aaa38e7p-2, -0x1.f0bbf374d9244p+0}},
    {F::expm1, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.e3dd0276ed219p-1, 0x1.68732f821f03dp-9}},
    {F::expm1, {0x1.12e0be826d695p-30, -0x1.7726636ae6e78p-15}, {-0x1.8987d1fa403c8p-62, -0x1.7726636f19135p-15}},
    {F::log, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.8f03ab95a3976p-2, -0x1.13acc43a9c24ep+0}},
    {F::log, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.109a9f484a2fdp+0, 0x1.8feacc6c461bbp+1}},
    {F::log, {0x1.3333333333333p-1, 0x1.999999999999ap-1}, {0x1.999999999999ap-56, 0x1.dac670561bb50p-1}},
    {F::log, {0x1.0000000000000p+0, 0x1.a2fe76a3f9475p-499}, {0x1.56e1fc2f8f359p-998, 0x1.a2fe76a3f9475p-499}},
    {F::log1p, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.858e10c74ebacp-1, -0x1.4e41e9e3c3616p-1}},
    {F::log1p, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.48ce71207fcd5p-1, 0x1.8ec1975cad467p+1}},
    {F::log1p, {-0x1.19799812dea11p-40, 0x1.7ba0041886991p-20}, {0x1.35976be68082bp-81, 0x1.7ba0041887243p-20}},
    {F::sqrt, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.0b0e5dfff7751p+0, -0x1.3f05a72ac9158p-1}},
    {F::sqrt, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.e1086e2dc657dp-7, 0x1.b3f7eedf222edp+0}},
    {F::sqrt, {-0x1.7e43c8800759cp+996, 0x1.b7cdfd9d7bdbbp-34}, {0x1.67e9c127b6e74p-533, 0x1.38d352e5096afp+498}},
    {F::cbrt, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.10eda052a17b6p+0, -0x1.999e230b72eb1p-2}},
    {F::cbrt, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.70b6804398597p-1, 0x1.3b1e691e989b2p+0}},
    {F::sin, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.450aea5dbf731p+0, -0x1.4c8ae7f32f500p+0}},
    {F::sin, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.ea986121e719fp-3, -0x1.8ddec51f69b1fp-5}},
    {F::sin, {0x1.0f0cf064dd592p+73, 0x1.0000000000000p-1}, {-0x1.ec0372acd4852p-1, 0x1.173030af6757cp-2}},
    {F::cos, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.81e77ad1bc7f8p+0, 0x1.1818c5e28a018p+0}},
    {F::cos, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.f1c08b264b31bp-1, 0x1.88264249346d1p-7}},
    {F::cos, {0x1.921fb54442d18p+0, 0x1.4484bfeebc2a0p-100}, {0x1.1a62633145c07p-54, -0x1.4484bfeebc2a0p-100}},
    {F::tan, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.22d9a0d264cdep-3, -0x1.edfa79cc66f4cp-1}},
    {F::tan, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.f74d6f7a4ac4ep-3, 0x1.b20aa9748a0b6p-5}},
    {F::tan, {0x1.921fb54442d18p+0, 0x1.b7cdfd9d7bdbbp-34}, {0x1.7eb3be724faf3p+12, 0x1.2a05f1ffff852p+33}},
    {F::cot, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.31d5243b13d36p-3, 0x1.03b658b5ca9f6p+0}},
    {F::cot, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.f1b68f49cc8cap+1, -0x1.ad38b163aa084p-1}},
    {F::cot, {0x1.87e92154ef7acp-665, -0x1.25eed8ffb39c1p-663}, {0x1.0b8e0acac4eafp+661, 0x1.9155103027606p+662}},
    {F::sec, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.bce98625578d8p-2, -0x1.42ed087426254p-2}},
    {F::sec, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.0749b7b55a990p+0, -0x1.9edba6af3a784p-7}},
    {F::csc, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.8a0c68bb24f27p-2, 0x1.9324026994e12p-2}},
    {F::csc, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.009ed43457c95p+2, 0x1.a03c5533d909ap-1}},
    {F::sinh, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.9f94a72476158p-3, -0x1.359d18fdacdbdp+0}},
    {F::sinh, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.218b2c7a7b8aep+3, 0x1.d278e85f7bdd3p-2}},
    {F::cosh, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.57d07bc32166dp-2, -0x1.763db4ee5890fp-1}},
    {F::cosh, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.234d5c530cb8dp+3, -0x1.cfa80200779f3p-2}},
    {F::tanh, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.78bca44ee3f81p+0, -0x1.97efaace62212p-2}},
    {F::tanh, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.fceca85cf1690p-1, 0x1.3b08498a2f334p-11}},
    {F::tanh, {0x1.12e0be826d695p-30, 0x1.921fb54442d18p+0}, {0x1.dcd64ffffffe0p+29, 0x1.e9dbd50d3393bp+5}},
    {F::coth, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.4428cb93302efp-1, 0x1.5f01260e0cb63p-3}},
    {F::coth, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.018c06b0162b8p+0, -0x1.3ed9f530cacb6p-11}},
    {F::sech, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.09b2690572b4bp-1, 0x1.2135db8a27914p+0}},
    {F::sech, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.c0d76f55a2beep-4, 0x1.65340aafe0f31p-8}},
    {F::csch, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.145623f2efd58p-3, 0x1.9bbfda2723576p-1}},
    {F::csch, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.c38a4e8219c91p-4, -0x1.6bbab406eeec3p-8}},
    {F::asin, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.a8b4e84d402cap-2, -0x1.265941a7be498p+0}},
    {F::asin, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.8d6c1bb6086dap+0, 0x1.ba157f9305cf1p+0}},
    {F::asin, {0x1.50a730353d530p-54, 0x1.e0a6e00000000p+26}, {0x1.669c0fb3106d2p-81, 0x1.3584df6f06976p+4}},
    {F::acos, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.27f27b30f2c66p+0, 0x1.265941a7be498p+0}},
    {F::acos, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.8fc5e87d259f9p+1, -0x1.ba157f9305cf1p+0}},
    {F::acos, {0x1.fffffca501acbp-1, -0x1.12e0be826d695p-30}, {0x1.d4f17ca95a752p-12, 0x1.2c1dc0955ca36p-19}},
    {F::atan, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.22b45a7b1ad45p+0, -0x1.2649eb82700d5p-1}},
    {F::atan, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.3d233939c1c99p+0, 0x1.5c2559c9353f3p-8}},
    {F::acot, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.bdad6b249ff4ep-2, 0x1.2649eb82700d5p-1}},
    {F::acot, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.53f1f02a041fdp-2, -0x1.5c2559c9353f3p-8}},
    {F::asec, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.4b5bb32d6196bp+0, -0x1.2beba106b1671p-1}},
    {F::asec, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.ec385aac708b1p+0, 0x1.9ef2579a6fde0p-8}},
    {F::asec, {0x1.4f8b588e368f1p-17, 0x1.12e0be826d695p-30}, {0x1.a36e2e9aa9789p-14, 0x1.869825a6723e2p+3}},
    {F::acsc, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.1b10085b84eb5p-2, 0x1.2beba106b1671p-1}},
    {F::acsc, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.686295a0b6e65p-2, -0x1.9ef2579a6fde0p-8}},
    {F::asinh, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.087b441a98146p+0, -0x1.ed669d8fef519p-1}},
    {F::asinh, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.c955d212f9795p+0, 0x1.0b081cd573c37p-6}},
    {F::asinh, {-0x1.7d78400000000p+26, 0x1.0000000000000p-1}, {-0x1.31d23d3ad26e5p+4, 0x1.5798ee2308c3ap-28}},
    {F::acosh, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.265941a7be498p+0, -0x1.27f27b30f2c66p+0}},
    {F::acosh, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.ba157f9305cf1p+0, 0x1.8fc5e87d259f9p+1}},
    {F::acosh, {0x1.000000006df38p+0, 0x1.12e0be826d695p-30}, {0x1.16d9434182504p-15, 0x1.f8b58c75b4183p-16}},
    {F::atanh, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.e3e243a25ee63p-3, -0x1.ff312cf2fb0f1p-1}},
    {F::atanh, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.700e3f72d41a3p-2, 0x1.9065abba09b1cp+0}},
    {F::atanh, {0x1.0000000000000p+0, 0x1.79ca10c924223p-67}, {0x1.75f57369e9343p+4, 0x1.921fb54442d18p-1}},
    {F::acoth, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.e3e243a25ee63p-3, 0x1.250e3d958a940p-1}},
    {F::acoth, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.700e3f72d41a3p-2, -0x1.ba098a391fc07p-8}},
    {F::asech, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.2beba106b1671p-1, 0x1.4b5bb32d6196bp+0}},
    {F::asech, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {0x1.9ef2579a6fde0p-8, -0x1.ec385aac708b1p+0}},
    {F::acsch, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.826e8e7ad029dp-2, 0x1.2e02ec9f79eb7p-1}},
    {F::acsch, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.5a5c9a025af03p-2, -0x1.70401f15c8121p-8}},
    {F::sin_pi, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {0x1.8077c442b4313p+4, 0x1.172c82ff3b8a8p+4}},
    {F::sin_pi, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.40586409120c3p-2, -0x1.3336b877c3ef2p-3}},
    {F::sin_pi, {0x1.8000000000000p+1, 0x1.0624dd2f1a9fcp-10}, {0x0.0p+0, -0x1.9bc687cca436fp-9}},
    {F::cos_pi, {0x1.6666666666666p-1, -0x1.4cccccccccccdp+0}, {-0x1.17550d5f1bac4p+4, 0x1.803ff7a74ceb2p+4}},
    {F::cos_pi, {-0x1.7333333333333p+1, 0x1.999999999999ap-5}, {-0x1.ecf5efe490c57p-1, 0x1.8f477967b9f50p-5}},
});
struct RealValue {
    F f;
    double x;
    double y;
};
constexpr std::array kRealValues = std::to_array<RealValue>({
    {F::exp, 0x1.6666666666666p-1, 0x1.01c2a61268987p+1},
    {F::exp, -0x1.3333333333333p-2, 0x1.7b4c869c37c05p-1},
    {F::exp, 0x1.62d999999999ap+9, 0x1.d75ae7a50ee14p+1023},
    {F::exp, -0x1.7480000000000p+9, 0x0.0000000000001p-1022},
    {F::exp, 0x1.4f8b588e368f1p-17, 0x1.0000a7c5e340ep+0},
    {F::expm1, 0x1.6666666666666p-1, 0x1.03854c24d130dp+0},
    {F::expm1, -0x1.3333333333333p-2, -0x1.0966f2c7907f6p-2},
    {F::log, 0x1.6666666666666p-1, -0x1.6d3c324e13f50p-2},
    {F::log, 0x0.0000000000001p-1022, -0x1.74385446d71c3p+9},
    {F::log, 0x1.000001ad7f29bp+0, 0x1.ad7f2847b6492p-24},
    {F::log1p, 0x1.6666666666666p-1, 0x1.0fae81914a991p-1},
    {F::log1p, -0x1.3333333333333p-2, -0x1.6d3c324e13f4ep-2},
    {F::log1p, 0x1.b7cdfd9d7bdbbp-34, 0x1.b7cdfd9d1d693p-34},
    {F::log1p, -0x1.fffffca501acbp-1, -0x1.01e3b8440ed2fp+4},
    {F::cbrt, 0x1.6666666666666p-1, 0x1.c69b5a72f1a99p-1},
    {F::cbrt, 0x1.7e43c8800759cp+996, 0x1.249ad2594c37dp+332},
    {F::sin, 0x1.6666666666666p-1, 0x1.49d6e694619b8p-1},
    {F::sin, -0x1.3333333333333p-2, -0x1.2e9cd95baba33p-2},
    {F::sin, 0x1.0f0cf064dd592p+73, -0x1.b453ab76bf397p-1},
    {F::sin, 0x1.921fb54442d18p+1, 0x1.1a62633145c07p-53},
    {F::cos, 0x1.6666666666666p-1, 0x1.87996529f9d93p-1},
    {F::cos, -0x1.3333333333333p-2, 0x1.e921dd42f09bap-1},
    {F::cos, 0x1.921fb54442d18p+0, 0x1.1a62633145c07p-54},
    {F::tan, 0x1.6666666666666p-1, 0x1.af406c2fc78aep-1},
    {F::tan, -0x1.3333333333333p-2, -0x1.3cc2a44e29998p-2},
    {F::sinh, 0x1.6666666666666p-1, 0x1.8465153d5bdbdp-1},
    {F::sinh, -0x1.3333333333333p-2, -0x1.37d42af54b926p-2},
    {F::cosh, 0x1.6666666666666p-1, 0x1.4152c1862342fp+0},
    {F::cosh, -0x1.3333333333333p-2, 0x1.0b9b4e0b6ec4cp+0},
    {F::tanh, 0x1.6666666666666p-1, 0x1.356fb17af2e91p-1},
    {F::tanh, -0x1.3333333333333p-2, -0x1.2a4dda7d914fap-2},
    {F::asin, 0x1.6666666666666p-1, 0x1.8d00e692afd95p-1},
    {F::asin, -0x1.3333333333333p-2, -0x1.380159e14f6ffp-2},
    {F::acos, 0x1.6666666666666p-1, 0x1.973e83f5d5c9bp-1},
    {F::acos, -0x1.3333333333333p-2, 0x1.e0200bbc96ad8p+0},
    {F::atan, 0x1.6666666666666p-1, 0x1.38b112d7bd4adp-1},
    {F::atan, -0x1.3333333333333p-2, -0x1.2a73a661eaf06p-2},
    {F::asinh, 0x1.6666666666666p-1, 0x1.4e2a4fe9085ddp-1},
    {F::asinh, -0x1.3333333333333p-2, -0x1.2ec4ea565fcc1p-2},
    {F::acosh, 0x1.b333333333333p+0, 0x1.1f8c10d010fe6p+0},
    {F::acosh, 0x1.0000000000001p+0, 0x1.6a09e667f3bccp-26},
    {F::atanh, 0x1.6666666666666p-1, 0x1.bc0ed0947fbe8p-1},
    {F::atanh, -0x1.3333333333333p-2, -0x1.3cf2b50617c95p-2},
    {F::atanh, 0x1.fffffffffffffp-1, 0x1.2b708872320e2p+4},
    {F::sin_pi, 0x1.6666666666666p-1, 0x1.9e3779b97f4a8p-1},
    {F::sin_pi, -0x1.3333333333333p-2, -0x1.9e3779b97f4a8p-1},
    {F::sin_pi, 0x1.f420000000000p+9, 0x1.6a09e667f3bcdp-1},
    {F::cos_pi, 0x1.6666666666666p-1, -0x1.2cf2304755a5dp-1},
    {F::cos_pi, -0x1.3333333333333p-2, 0x1.2cf2304755a5ep-1},
});

// The same number and the same sign of a zero; any NaN is the same.
auto same(double a, double b) -> bool { return std::isnan(a) ? std::isnan(b) : a == b && std::signbit(a) == std::signbit(b); }
auto same(Complex a, Complex b) -> bool { return same(a.real(), b.real()) && same(a.imag(), b.imag()); }
auto text(Complex z) -> std::string { return std::format("({:a}, {:a})", z.real(), z.imag()); }

auto real_value(F f, double x) -> double {
    const std::array in{x};
    std::array out{0.0};
    return elementary::apply_into(f, std::span<const double>{in}, std::span<double>{out}).transform([&out](std::size_t) { return out.front(); }).value_or(kNan);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.elementary")
        .test("every_function_against_mpmath",
              [](TestContext& t) {
                  std::ranges::for_each(kValues, [&](const Value& v) {
                      const Complex w = elementary::apply(v.f, v.z);
                      t.expect(same(w, v.w), std::format("{}{} = {}, not {}", to_string_view(v.f), text(v.z), text(w), text(v.w)));
                  });
                  std::ranges::for_each(kRealValues, [&](const RealValue& v) {
                      const double y = real_value(v.f, v.x);
                      t.expect(same(y, v.y), std::format("{}({:a}) = {:a}, not {:a}", to_string_view(v.f), v.x, y, v.y));
                  });
              })
        .test("powers",
              [](TestContext& t) {
                  t.expect(elementary::pow(0.7, -1.3) == 0x1.970457eca493dp+0 && elementary::pow(1e200, 1e-3) == 0x1.95bb8f6d46053p+0, "real powers");
                  t.expect(elementary::pow(1.0000000001, 3e10) == 0x1.415e61307f9f8p+4 && elementary::pow(-2.0, 3.0) == -8.0 && std::isnan(elementary::pow(-2.0, 0.5)), "near 1, and of a negative number");
                  const Complex z{0.7, -1.3};
                  t.expect(same(elementary::pow(z, Complex{1.5, 0.25}), {0x1.fce144f4cbceap-4, -0x1.2c2a8a7e90948p+1}), "a complex exponent");
                  t.expect(same(elementary::pow(z, -7), {0x1.4cda81d5500a6p-6, 0x1.fd0630ea69c55p-5}), "a whole exponent");
                  t.expect(same(elementary::pow(z, Complex{0.0, -2.0}), {0x1.5228f6f8a5904p-4, -0x1.4e13c8866bd00p-4}), "an imaginary exponent");
                  t.expect(same(elementary::pow(Complex{-0.5, 0.0}, 6), {0.015625, -0.0}) && same(elementary::pow(Complex{1.0, 2.0}, 3), {-11.0, -2.0}), "exact powers");
                  t.expect(same(elementary::pow(Complex{0.0, 0.0}, Complex{0.0, 0.0}), {1.0, 0.0}) && same(elementary::pow(Complex{0.0, 0.0}, Complex{2.0, 1.0}), {0.0, 0.0}) && std::isinf(elementary::pow(Complex{0.0, 0.0}, -1).real()), "powers of 0");
                  t.expect(elementary::pow(0.0, -3.0) == kInfinity && elementary::pow(-0.0, -3.0) == -kInfinity && elementary::pow(-kInfinity, 3.0) == -kInfinity && elementary::pow(0.5, kInfinity) == 0.0 && elementary::pow(kNan, 0.0) == 1.0, "real powers at the ends");
              })
        .test("both_sides_of_every_cut",
              [](TestContext& t) {
                  // With the zero of either sign the value is that of the points beside the cut.
                  const auto beside = [&](F f, Complex above, std::string_view what) {
                      const Complex up = elementary::apply(f, above);
                      const Complex near = elementary::apply(f, above.imag() == 0.0 ? Complex{above.real(), 1e-200} : Complex{1e-200, above.imag()});
                      const auto close = [](double a, double b) { return std::abs(a - b) <= 1e-15 * std::abs(b) || (a == 0.0 && std::abs(b) < 1e-150); };
                      t.expect(close(up.real(), near.real()) && close(up.imag(), near.imag()), std::format("{} above", what));
                      t.expect(same(elementary::apply(f, std::conj(above)), std::conj(up)), std::format("{} below", what));
                  };
                  beside(F::log, {-2.0, 0.0}, "log");
                  beside(F::sqrt, {-2.0, 0.0}, "sqrt");
                  beside(F::cbrt, {-2.0, 0.0}, "cbrt");
                  beside(F::log1p, {-3.0, 0.0}, "log1p");
                  beside(F::asin, {2.0, 0.0}, "asin");
                  beside(F::asin, {-2.0, 0.0}, "asin on the left");
                  beside(F::acos, {2.0, 0.0}, "acos");
                  beside(F::acosh, {0.5, 0.0}, "acosh");
                  beside(F::acosh, {-3.0, 0.0}, "acosh on the left");
                  beside(F::atanh, {2.0, 0.0}, "atanh");
                  beside(F::acoth, {0.5, 0.0}, "acoth");
                  beside(F::acsc, {0.5, 0.0}, "acsc");
                  beside(F::asec, {-0.5, 0.0}, "asec");
                  beside(F::asech, {2.0, 0.0}, "asech");
                  beside(F::asech, {-0.5, 0.0}, "asech on the left");
                  beside(F::atan, {0.0, 2.0}, "atan");
                  beside(F::asinh, {0.0, 2.0}, "asinh");
                  beside(F::acot, {0.0, 0.5}, "acot");
                  beside(F::acsch, {0.0, 0.5}, "acsch");
                  t.expect(same(elementary::atan(Complex{-0.0, 2.0}), {-kPi / 2.0, 0x1.193ea7aad030bp-1}) && same(elementary::asinh(Complex{-0.0, 2.0}), {-0x1.5124271980435p+0, kPi / 2.0}), "the left sides of the cuts on the imaginary axis");
              })
        .test("poles_and_infinite_arguments_as_in_annex_G",
              [](TestContext& t) {
                  using C = Complex;
                  const auto is = [&](F f, C z, C w) {
                      const C v = elementary::apply(f, z);
                      t.expect(same(v, w), std::format("{}{} = {}, not {}", to_string_view(f), text(z), text(v), text(w)));
                  };
                  is(F::log, {-0.0, 0.0}, {-kInfinity, kPi});
                  is(F::log1p, {-1.0, 0.0}, {-kInfinity, 0.0});
                  is(F::atanh, {1.0, 0.0}, {kInfinity, 0.0});
                  is(F::atan, {0.0, -1.0}, {0.0, -kInfinity});
                  is(F::cot, {0.0, 0.0}, {kInfinity, -0.0});
                  is(F::acoth, {-1.0, 0.0}, {-kInfinity, -0.0});
                  is(F::exp, {-kInfinity, 1.0}, {0.0, 0.0});
                  is(F::exp, {kInfinity, 0.0}, {kInfinity, 0.0});
                  is(F::exp, {kInfinity, 2.0}, {-kInfinity, kInfinity});
                  is(F::exp, {kInfinity, kInfinity}, {kInfinity, kNan});
                  is(F::exp, {kNan, 0.0}, {kNan, 0.0});
                  is(F::log, {-kInfinity, kInfinity}, {kInfinity, 0x1.2d97c7f3321d2p+1});
                  is(F::sqrt, {-kInfinity, 1.0}, {0.0, kInfinity});
                  is(F::sqrt, {kNan, kInfinity}, {kInfinity, kInfinity});
                  is(F::sinh, {0.0, kInfinity}, {0.0, kNan});
                  is(F::cosh, {kInfinity, 0.0}, {kInfinity, 0.0});
                  is(F::tanh, {-kInfinity, 1.0}, {-1.0, 0.0});
                  is(F::tan, {1.0, kInfinity}, {0.0, 1.0});
                  is(F::asinh, {1.0, kInfinity}, {kInfinity, kPi / 2.0});
                  is(F::acos, {-kInfinity, 1.0}, {kPi, -kInfinity});
                  is(F::acosh, {kInfinity, 1.0}, {kInfinity, 0.0});
                  is(F::atanh, {kInfinity, 1.0}, {0.0, kPi / 2.0});
                  is(F::sech, {kInfinity, 1.0}, {0.0, -0.0});
                  is(F::acot, {kInfinity, 1.0}, {0.0, -0.0});
                  t.expect(elementary::log(0.0) == -kInfinity && std::isnan(elementary::log(-1.0)) && elementary::log1p(-1.0) == -kInfinity && elementary::atanh(-1.0) == -kInfinity, "real logarithms");
                  t.expect(elementary::exp(kInfinity) == kInfinity && elementary::exp(-kInfinity) == 0.0 && elementary::atan(-kInfinity) == -kPi / 2.0 && elementary::tanh(kInfinity) == 1.0 && std::isnan(elementary::sin(kInfinity)), "real functions at infinity");
                  t.expect(std::isnan(elementary::asin(1.5)) && std::isnan(elementary::acosh(0.5)) && std::isnan(elementary::exp(kNan)), "outside the domain");
                  t.expect(elementary::cbrt(-27.0) == -3.0 && elementary::cbrt(-kInfinity) == -kInfinity && same(elementary::cbrt(-0.0), -0.0) && elementary::cbrt(-0x1p-1050) == -0x1p-350, "the real cube root");
              })
        .test("huge_and_tiny_arguments",
              [](TestContext& t) {
                  t.expect(same(elementary::tanh(Complex{1e300, 1.0}), {1.0, 0.0}) && same(elementary::exp(Complex{-1e300, 1.0}), {0.0, 0.0}) && same(elementary::exp(Complex{1e300, 2.0}), {-kInfinity, kInfinity}), "beyond every exponent");
                  t.expect(same(elementary::sin(Complex{1e-310, -5e-324}), {1e-310, -5e-324}), "subnormal");
                  t.expect(elementary::hypot(0x3p+1000, 0x4p+1000) == 0x5p+1000 && elementary::hypot(0x3p-1070, 0x4p-1070) == 0x5p-1070 && elementary::abs(Complex{kInfinity, kNan}) == kInfinity, "the hypotenuse");
                  t.expect(elementary::exp(-745.0) == 5e-324 && elementary::exp(-745.2) == 0.0 && elementary::exp(709.8) == kInfinity, "the ends of the range of exp");
                  // A subnormal result, rounded once: 0.758 2^-1022, a quarter of a unit above the double.
                  t.expect(elementary::pow(0x1.163dfbd306718p-651, 0x1.921fb54442d17p+0) == 0x0.c210a57b35697p-1022, "a subnormal power");
                  t.expect(elementary::sin_pi(1e300) == 0.0 && elementary::cos_pi(9007199254740994.0) == 1.0 && elementary::cos_pi(4503599627370497.0) == -1.0 && same(elementary::sin_pi(-3.0), -0.0) && same(elementary::cos_pi(2.5), 0.0), "multiples of pi");
              })
        .test("arithmetic",
              [](TestContext& t) {
                  using C = Complex;
                  t.expect(same(elementary::product({1.0, 2.0}, {3.0, 4.0}), {-5.0, 10.0}) && same(elementary::square({1.0, 2.0}), {-3.0, 4.0}) && same(elementary::quotient({-5.0, 10.0}, {3.0, 4.0}), {1.0, 2.0}), "small numbers");
                  // 1 - 2^-104 - 1: with one rounding of each product nothing would be left.
                  t.expect(same(elementary::product({1.0 + 0x1p-52, 1.0}, {1.0 - 0x1p-52, 1.0}), {-0x1p-104, 2.0}), "a difference of close products");
                  t.expect(elementary::product({0.1, 0.3}, {0.3, 0.1}).real() == 0.0 && elementary::square({0.1, 0.1}).real() == 0.0 && elementary::quotient({0.1, 0.3}, {0.3, -0.1}).real() == 0.0, "exact zeros");
                  t.expect(same(elementary::product({1e200, 1e200}, {1e200, 1e200}), {0.0, kInfinity}) && same(elementary::product({1e200, 1.0}, {1e200, 0.0}), {kInfinity, 1e200}), "an overflow in one part only");
                  t.expect(same(elementary::quotient({1e300, 1e300}, {1e300, 1e300}), {1.0, 0.0}) && same(elementary::quotient({5e-324, 0.0}, {5e-324, 5e-324}), {0.5, -0.5}) && elementary::quotient({1e-300, 0.0}, {1e-300, 1e10}).imag() == -1e-310, "no overflow or underflow in between");
                  t.expect(same(elementary::quotient({1.0, 0.0}, {0.0, 0.0}), {kInfinity, kNan}) && same(elementary::quotient({1.0, 1.0}, {kInfinity, 0.0}), {0.0, 0.0}) && elementary::product({kInfinity, kNan}, {1.0, 1.0}).real() == kInfinity, "infinities as in Annex G");
                  static_assert(elementary::product({1.0, 2.0}, {3.0, 4.0}) == C{-5.0, 10.0} && elementary::quotient({4.0, 2.0}, {2.0, 0.0}) == C{2.0, 1.0} && elementary::norm({3.0, 4.0}) == 25.0);
                  const std::vector<C> a{{1e20, 0.0}, {1.0, 1.0}, {-1e20, 0.0}};
                  const std::vector<C> b{{1.0, 0.0}, {2.0, 0.0}, {1.0, 0.0}};
                  t.expect_that(elementary::sum_of_products(a, b), [](C v) { return same(v, {2.0, 2.0}); }, "a sum that cancels");
                  t.expect_error(elementary::sum_of_products(a, std::span<const C>{b}.first(2)), MathError::domain_error, "different lengths");
              })
        .test("parts_and_polar_form",
              [](TestContext& t) {
                  t.expect(elementary::arg({-1.0, -0.0}) == -kPi && elementary::arg({0.0, 0.0}) == 0.0 && elementary::atan2(-0.0, -0.0) == -kPi && elementary::atan2(kInfinity, -kInfinity) == 0x1.2d97c7f3321d2p+1, "angles");
                  t.expect(elementary::log_abs({0.6, 0.8}) == elementary::log(Complex{0.6, 0.8}).real() && elementary::log_abs({0.0, 0.0}) == -kInfinity, "log |z|");
                  t.expect(same(elementary::polar(2.0, 0.0), {2.0, 0.0}) && same(elementary::exp_i(1.0), {elementary::cos(1.0), elementary::sin(1.0)}), "polar form");
                  const auto [s, c] = elementary::sincos(0.7);
                  const auto [sh, ch] = elementary::sinhcosh(0.7);
                  t.expect(s == elementary::sin(0.7) && c == elementary::cos(0.7) && sh == elementary::sinh(0.7) && ch == elementary::cosh(0.7), "pairs");
              })
        // The bits of 5000 results on every platform, with every number of lanes: made on Linux with clang and libc++.
        .test("the_same_bits_everywhere",
              [](TestContext& t) {
                  std::mt19937_64 source{20261224};
                  const auto next = [&source] { return std::ldexp(static_cast<double>(source() >> 11U), -50) - 4.0; };  // [-4, 4)
                  std::uint64_t digest = 14695981039346656037ULL;
                  const auto add = [&digest](double v) { digest = (digest ^ std::bit_cast<std::uint64_t>(std::isnan(v) ? 0.0 : v)) * 1099511628211ULL; };
                  const auto add_both = [&add](Complex w) {
                      add(w.real());
                      add(w.imag());
                  };
                  std::vector<Complex> z(67);
                  std::ranges::generate(z, [&next] {
                      const double x = next();
                      return Complex{x, next()};
                  });
                  std::vector<Complex> w(z.size());
                  for (std::size_t i = 0; i < nimblecas::kElementaryFunctions; ++i) {
                      const auto f = static_cast<F>(i);
                      t.expect(elementary::apply_into(f, z, w) == z.size(), "many arguments");
                      t.expect(std::ranges::equal(z, w, [f](Complex a, Complex b) { return same(elementary::apply(f, a), b); }), std::format("{} one at a time", to_string_view(f)));
                      std::ranges::for_each(w, add_both);
                  }
                  for (const auto& [a, b] : std::views::zip(z, std::views::drop(z, 1))) {
                      add_both(elementary::product(a, b));
                      add_both(elementary::quotient(a, b));
                      add_both(elementary::square(a));
                      add_both(elementary::pow(a, b));
                      add_both(elementary::polar(b.real(), a.real()));
                      add(elementary::hypot(a.real(), b.real()));
                      add(elementary::atan2(a.real(), b.imag()));
                      add(elementary::pow(std::abs(a.real()), b.imag()));
                      add(elementary::norm(a));
                  }
                  t.expect(digest == 17299952738723790349ULL, std::format("the digest is {}", digest));
              })
        .test("many_arguments",
              [](TestContext& t) {
                  std::vector<double> x{0.0, -0.0, 1e300, -1.0, 0.5, kNan, 2.0, 1e-320, 3.0};
                  std::vector<double> y(x.size());
                  t.expect(elementary::apply_into(F::log, x, y) == x.size(), "log");
                  t.expect(std::ranges::equal(x, y, [](double a, double b) { return same(elementary::log(a), b); }), "special arguments among others");
                  t.expect_error(elementary::apply_into(F::log, x, std::span<double>{y}.first(3)), MathError::domain_error, "different lengths");
                  t.expect_error(elementary::apply_into(F::acot, x, y), MathError::not_implemented, "no real version");
                  t.expect(elementary::apply_into(F::exp, x, x) == x.size() && x.front() == 1.0, "in place");
              })
        .run();
}
