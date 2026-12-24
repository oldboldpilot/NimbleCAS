// Tests for nimblecas.euler_constants with known answers.
// @author Olumuyiwa Oluwasanmi
//
// 70 digits from a separate program with mpmath, with the zeta function and the first 17 and 29 primes, which agree to 80 digits. Artin's constant and
// that of the twin primes are A005596 and A005597 of the OEIS.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.testing;
import nimblecas.euler_constants;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto polynomial(const std::vector<std::int64_t>& c) -> std::vector<BigInt> { return c | std::views::transform([](std::int64_t v) { return BigInt::from_i64(v); }) | std::ranges::to<std::vector>(); }
auto r(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
// The digits within 2^-220, and a radius below 2^-prec times the value.
auto is(std::string_view digits, std::int64_t prec) {
    return [=](const balls::Bounded& v) {
        const balls::Arithmetic a{2000};
        const balls::Ball got = widened(balls::from_bigfloat(v.middle), balls::power_of_two(balls::from_bigfloat(v.radius).top()));
        const balls::Ball wanted = BigFloat::from_string(digits, 400).transform([](const BigFloat& b) { return widened(balls::from_bigfloat(b), balls::power_of_two(-220)); }).value_or(balls::fails(MathError::syntax_error));
        const balls::Ball gap = a.subtract(got, wanted);
        return gap.usable() && !gap.has_sign() && balls::from_bigfloat(v.radius).top() <= balls::from_bigfloat(v.middle).top() - prec;
    };
}
const std::vector<std::pair<PrimeConstant, std::string_view>> kKnown{
    {PrimeConstant::artin, "0.3739558136192022880547280543464164151116292486061500420947428024173502"},
    {PrimeConstant::twin_primes, "0.6601618158468695739278121100145557784326233602847334133194484233354056"},
    {PrimeConstant::stephens, "0.5759599688929454396431633754924966925065139671764923636006407986653726"},
    {PrimeConstant::feller_tornier, "0.6613170494696223352897658462741185332854752898329163549809056262266250"},
    {PrimeConstant::totient, "1.943596436820759205057070362574763437187858501767805716026635688900535"},
    {PrimeConstant::murata, "2.826419997067591575546391747236953749013041105459266876179745834530758"},
    {PrimeConstant::taniguchi, "0.6782344919173919780355382794828948140963322391894401030364604159649834"},
    {PrimeConstant::quadratic_class, "0.8815138397251707769283918229032278471298692572080767336701685355486579"},
    {PrimeConstant::carefree, "0.4282495056770944402187657075818235461212985133559361440319013795321231"},
    {PrimeConstant::strongly_carefree, "0.2867474284344787341078927127898384464343318440970569956414778593366522"},
    {PrimeConstant::mertens, "0.2614972128476427837554268386086958590515666482611992061920642139249245"},
    {PrimeConstant::landau_ramanujan, "0.7642236535892206629906987312500923281167905413934095147216866737496146"},
};

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.euler_constants")
        .test("prime_constants",
              [](TestContext& t) {
                  for (const auto& [c, digits] : kKnown) {
                      t.expect_that(prime_constant(c, 200), is(digits, 200), to_string_view(c));
                      t.expect_that(prime_constant(c, 50), is(digits, 50), std::format("{} with 50 bits", to_string_view(c)));
                  }
                  t.expect_error(prime_constant(static_cast<PrimeConstant>(99), 60), MathError::domain_error, "no such constant");
              })
        .test("many_digits",
              [](TestContext& t) {
                  t.expect_that(prime_constant(PrimeConstant::artin, 1000), [](const balls::Bounded& v) { return v.middle.to_string(305).starts_with("0.373955813619202288054728054346416415111629248606150042094742802417350182040028082344304317087250568981603906684726306892164063898810217248821424051164807468847473244619031609837563050650817520739764588761611346104885577108954230015685939308615198219296422784126532125244466355213639166532148577760847"); }, "300 digits of Artin's constant");
              })
        .test("products",
              [](TestContext& t) {
                  // 1 - u^2 gives 1 / zeta(2) = 6 / pi^2, and without the first two primes 6 / pi^2 times 4/3 and 9/8.
                  t.expect_that(prime_product({polynomial({1, 0, -1}), polynomial({1})}, 2, 200), is("0.6079271018540266286632767792583658334261526480334792930736541913650387", 200), "6 / pi^2");
                  t.expect_that(prime_product({polynomial({1, 0, -1}), polynomial({1})}, 5, 200), is("0.9118906527810399429949151688875487501392289720502189396104812870475581", 200), "from 5 on");
                  t.expect_that(prime_product({polynomial({1, -2}), polynomial({1, -2, 1})}, 2, 100), [](const balls::Bounded& v) { return v.middle.is_zero() && v.radius.is_zero(); }, "a factor 0 at 2");
                  t.expect_error(prime_product({polynomial({1, -2, 1}), polynomial({1, -2})}, 2, 100), MathError::division_by_zero, "a pole at 1/2");
                  t.expect_error(prime_product({polynomial({1, -1}), polynomial({1})}, 2, 100), MathError::domain_error, "1 - 1/p diverges to 0");
                  t.expect_error(prime_product({polynomial({2}), polynomial({1})}, 2, 100), MathError::domain_error, "starts with 2");
                  t.expect_error(prime_product({polynomial({1, 0, 2'000'000}), polynomial({1})}, 2, 100), MathError::not_implemented, "a large coefficient");
                  t.expect_error(prime_product({polynomial({1, 0, -1}), polynomial({1})}, 2, 5000), MathError::not_implemented, "many bits");
              })
        .test("prime_zeta",
              [](TestContext& t) {
                  t.expect_that(big_prime_zeta(r(2, 1), 200), is("0.4522474200410654985065433648322479341732313432398924217364189303511650", 200), "P(2)");
                  t.expect_that(big_prime_zeta(r(3, 2), 200), is("0.8495626836215664463508930659176111873540020452754531194301618462680936", 200), "P(3/2)");
                  t.expect_error(big_prime_zeta(r(1, 1), 60), MathError::domain_error, "s = 1");
                  t.expect_error(big_prime_zeta(r(10001, 10000), 60), MathError::not_implemented, "too near to 1");
              })
        .test("bendersky",
              [](TestContext& t) {
                  t.expect_that(bendersky_constant(0, 200), is("2.506628274631000502415765284811045253006986740609938316629923576342294", 200), "sqrt(2 pi)");
                  t.expect_that(bendersky_constant(1, 200), is("1.282427129100622636875342568869791727767688927325001192063740021740406", 200), "Glaisher and Kinkelin");
                  t.expect_that(bendersky_constant(2, 200), is("1.030916752197392114193313096466942290633194306403487060227261741145166", 200), "A_2");
                  t.expect_that(bendersky_constant(5, 200), is("1.009680387285866161120089190462630692603276347211524918460924721562301", 200), "A_5");
                  t.expect_error(bendersky_constant(-1, 60), MathError::domain_error, "k = -1");
                  t.expect_error(bendersky_constant(201, 60), MathError::not_implemented, "k = 201");
              })
        .run();
}
