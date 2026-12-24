// Tests for nimblecas.big_elementary: 60 digits from mpmath for every function, and the arguments at which the functions of
// C++ libraries lose their digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.big_elementary;
import nimblecas.testing;

using nimblecas::big_elementary;
using nimblecas::BigComplex;
using nimblecas::BigFloat;
using nimblecas::MathError;
using nimblecas::Result;
using nimblecas::rounded_elementary;
using nimblecas::rounded_power;
using nimblecas::rounded_product;
using nimblecas::rounded_quotient;
using nimblecas::RoundedValue;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using F = nimblecas::ElementaryFunction;
using Complex = std::complex<double>;

namespace {

constexpr std::int64_t kPrec = 180;
constexpr double kInfinity = std::numeric_limits<double>::infinity();

struct Known {
    F f;
    Complex z;
    std::string_view re;
    std::string_view im;
};
constexpr std::array kKnown = std::to_array<Known>({
    {F::exp, {0.75, -1.25}, "0.667537446429131586942201977015932111972741837245433806225552", "-2.00900045494094876258347228145863909094174256013652368826008"},
    {F::expm1, {0.75, -1.25}, "-0.332462553570868413057798022984067888027258162754566193774448", "-2.00900045494094876258347228145863909094174256013652368826008"},
    {F::log, {0.75, -1.25}, "0.376885901188190075998919126749298415680851304752489512467599", "-1.03037682652431246378774332703115153196343644822496052237111"},
    {F::log1p, {0.75, -1.25}, "0.765738185482194258058199653328458729836788592043435200641436", "-0.620249485982821471336532556175932267050905689378748636225702"},
    {F::sqrt, {0.75, -1.25}, "1.05065169626078392338656675760808326164586938182024758649526", "-0.594868882070379067881984030639932656972131898198555837767501"},
    {F::cbrt, {0.75, -1.25}, "1.06763844451541415830645695754897777552197266374613153707104", "-0.381823188297704886106292329153173019271789979334029260786989"},
    {F::sin, {0.75, -1.25}, "1.2872229100264918857587351079056544070659921996510549300987", "-1.17210635989270256101081285116138862604106656133035070644869"},
    {F::cos, {0.75, -1.25}, "1.38173873063425888530729933139078644608263939169205685490323", "1.09193013555397466170919531722024128257040258506585065421142"},
    {F::tan, {0.75, -1.25}, "0.160807785916206426725166058173438663162122149040849797277586", "-0.975363285031235646193581759755216378967213098162265544553066"},
    {F::cot, {0.75, -1.25}, "0.164560980563519514763738566072501335529532553990480374276943", "0.998127905784564545019806971520880947678844773901383639358989"},
    {F::sec, {0.75, -1.25}, "0.445504687185285122576501818141970167069608644227582593249004", "-0.352063659129580856639260183670008773570402800960660219446174"},
    {F::csc, {0.75, -1.25}, "0.424717250958713875006690398936702252139958673337373774510381", "0.386734719470311653314222789665095780260312324274754427822624"},
    {F::sinh, {0.75, -1.25}, "0.25929485455116277915334983061843302759974575379669224812689", "-1.22863452409509552219214606515777593870616353600018461327343"},
    {F::cosh, {0.75, -1.25}, "0.408242591877968807788852146397499084372996083448741558098662", "-0.780365930845853240391326216300863152235579024136339074986648"},
    {F::tanh, {0.75, -1.25}, "1.37260757053378320258048606571226857222160349357682860087024", "-0.385795952609750664177596760720790220484380293717628705072321"},
    {F::coth, {0.75, -1.25}, "0.67520009946408520893298593455157700140923567528267747352692", "0.189777086449876807184457357105714367317700472087856118830749"},
    {F::sech, {0.75, -1.25}, "0.526334738153081619559331110494591452296982121652694093303445", "1.0061020237646193311859851333953990701113890217047828488429"},
    {F::csch, {0.75, -1.25}, "0.164446156810989780881208861774750613585767181350746316407291", "0.779206459620939036211500504960830608254167856868461839927507"},
    {F::asin, {0.75, -1.25}, "0.45327617763879391344892119610197174855280564045340094662433", "-1.1323936316053081952226633369683446658672800639408899497728"},
    {F::acos, {0.75, -1.25}, "1.11752014915610270578240049553777969354577905923415196386314", "1.1323936316053081952226633369683446658672800639408899497728"},
    {F::atan, {0.75, -1.25}, "1.10714871779409050301706546017853704007004764540143264667654", "-0.549306144334054845697622618461262852323745278911374725867347"},
    {F::acot, {0.75, -1.25}, "0.463647609000806116214256231461214402028537054286120263810933", "0.549306144334054845697622618461262852323745278911374725867347"},
    {F::asec, {0.75, -1.25}, "1.26567805110061587944527001281654302912611740439544512748687", "-0.583109838086944946535654295210441499292710025663119868812356"},
    {F::acsc, {0.75, -1.25}, "0.305118275694280739786051678823208412972467295292107783000599", "0.583109838086944946535654295210441499292710025663119868812356"},
    {F::asinh, {0.75, -1.25}, "1.03171853444778027336364058631006593572829572494169624991802", "-0.911738290968487636358489564316731207175389216392195552060698"},
    {F::acosh, {0.75, -1.25}, "1.1323936316053081952226633369683446658672800639408899497728", "-1.11752014915610270578240049553777969354577905923415196386314"},
    {F::atanh, {0.75, -1.25}, "0.261492138795671927078652057366532139773702410601857261806467", "-0.996825126463918666098902241310446707850952642639224722597743"},
    {F::acoth, {0.75, -1.25}, "0.261492138795671927078652057366532139773702410601857261806467", "0.57397120033097795313241945032930473424763205704832818788973"},
    {F::asech, {0.75, -1.25}, "0.583109838086944946535654295210441499292710025663119868812356", "1.26567805110061587944527001281654302912611740439544512748687"},
    {F::acsch, {0.75, -1.25}, "0.408617676406333087043076823555687670909959161648526154747707", "0.573203309100855018449111431421386562210942904264485432924048"},
    {F::sin_pi, {0.75, -1.25}, "17.9512217021599064677145795253253108098699173995539431929951", "17.9372896670622122646038312524453411557097195282667058801913"},
    {F::cos_pi, {0.75, -1.25}, "-17.9512217021599064677145795253253108098699173995539431929951", "17.9372896670622122646038312524453411557097195282667058801913"},
    {F::exp, {-3.5, 0.0625}, "0.0301384233543014205453193075029823906014973161743850286288487", "0.00188610796918281395670147445609816467469929639196719494908118"},
    {F::expm1, {-3.5, 0.0625}, "-0.969861576645698579454680692497017609398502683825614971371151", "0.00188610796918281395670147445609816467469929639196719494908118"},
    {F::log, {-3.5, 0.0625}, "1.25292238185555783677234202563745035526548306280790969396533", "3.12373740845024072419849657810068450268945031896066692330126"},
    {F::log1p, {-3.5, 0.0625}, "0.916603134258576105395644523233153406952583630771026804745546", "3.11659785997087307896092600962983117630361660687325764136661"},
    {F::sqrt, {-3.5, 0.0625}, "0.0167031619029399395953210557145601859256542597939295865096248", "1.87090325661632109528068261775182947053439996206020850347286"},
    {F::cbrt, {-3.5, 0.0625}, "0.767000351074656127460229204946836062176701068412761236751396", "1.31040971031185450148581692311475352263807254843303201199595"},
    {F::sin, {-3.5, 0.0625}, "0.351468574232212397379843678641884511131014717242163220796796", "-0.0585666549188095124088237665108068848140122067000985408599791"},
    {F::cos, {-3.5, 0.0625}, "-0.938286299718817824285646524506168509452123649412823286373216", "-0.0219382279247097683386900601823112458863237405498432827618435"},
    {F::tan, {-3.5, 0.0625}, "-0.372922348274832403854757402785855520276338062827304671547513", "0.0711381061553211954795007977539790205546524717648587798738417"},
    {F::cot, {-3.5, 0.0625}, "-2.58737201879434774989813803430268775545638307423233492870727", "-0.493563194020898040885088755577538672430985235939626758721497"},
    {F::sec, {-3.5, 0.0625}, "-1.06519046485152538654211795623070238033372030126545292901934", "0.0249053953022049522131564454452429924029871932176125928049398"},
    {F::csc, {-3.5, 0.0625}, "2.76833638989709030414969829923285438130336785326817971168753", "0.461299285150786707662707908870654451389979834671561766246955"},
    {F::sinh, {-3.5, 0.0625}, "-16.5103279848636424651776272285238360959135505781379558793408", "1.03512732367560897057846157816966887429050492096412986412338"},
    {F::cosh, {-3.5, 0.0625}, "16.5404664082179438857229465360268184865150478943123409079697", "-1.0332412157064261566217601037135707096158056245721626691743"},
    {F::tanh, {-3.5, 0.0625}, "-0.998192075629073039668313617081857269461548625670654795820945", "0.0002269663896683992621058513967103227815326266415118410797796"},
    {F::coth, {-3.5, 0.0625}, "-1.00181114708737393915216698787412164481816915966252794375749", "-0.000227789284983737086908948988149916596750924604831274539591185"},
    {F::sech, {-3.5, 0.0625}, "0.0602227868016355755049395707612289130515247723658841221858627", "0.00376196558866291918682695179809490620552355296194907468266918"},
    {F::csch, {-3.5, 0.0625}, "-0.0603310021910933245322404873502288152671235147512002966052467", "-0.00378249716722689962598677364156289611932600056327929986100239"},
    {F::asin, {-3.5, 0.0625}, "-1.55216487057964597241154246845260356342871467455313868537913", "1.92502842472431148802007859138212905102919032512220429618141"},
    {F::acos, {-3.5, 0.0625}, "3.1229611973745425916428641600923550055272993742406915958666", "-1.92502842472431148802007859138212905102919032512220429618141"},
    {F::atan, {-3.5, 0.0625}, "-1.29257452298960538494478961990159387535134330499858846998212", "0.0047157307428050005216066453567599485899222572913352757009378"},
    {F::acot, {-3.5, 0.0625}, "-0.278221803805291234286532071738157566747241394688964440505349", "-0.0047157307428050005216066453567599485899222572913352757009378"},
    {F::asec, {-3.5, 0.0625}, "1.86044876809333611499959377437635220907936681392835761374336", "0.00532209162211891360225665227886951541581119674094861679117677"},
    {F::acsc, {-3.5, 0.0625}, "-0.289652441298439495768272082736600766980782114240804703255883", "-0.00532209162211891360225665227886951541581119674094861679117677"},
    {F::asinh, {-3.5, 0.0625}, "-1.96586218877380164900200007017728805108572681789911488228064", "0.0171685743927217078499002815280120061052560951847362639848159"},
    {F::acosh, {-3.5, 0.0625}, "1.92502842472431148802007859138212905102919032512220429618141", "3.1229611973745425916428641600923550055272993742406915958666"},
    {F::atanh, {-3.5, 0.0625}, "-0.293785351916728254368134259098302390730079443377856982422684", "1.56524292795092007661499527589545564311152915300667053263905"},
    {F::acoth, {-3.5, 0.0625}, "-0.293785351916728254368134259098302390730079443377856982422684", "-0.00555339884397654261632641574429579898705554668088237784842021"},
    {F::asech, {-3.5, 0.0625}, "0.00532209162211891360225665227886951541581119674094861679117677", "-1.86044876809333611499959377437635220907936681392835761374336"},
    {F::acsch, {-3.5, 0.0625}, "-0.281878966542689974292840928171592291916678697322631790542822", "-0.0049043037806894409704423011133185657008337779164827021526411"},
    {F::sin_pi, {-3.5, 0.0625}, "1.01933858177075873746054075022415937211467381700520403689866", "0"},
    {F::cos_pi, {-3.5, 0.0625}, "0", "-0.197613623736881554779836482349594190636047423123838982216555"},
});

// |a - digits| <= 2^-(kPrec - 2) |digits|
auto agrees(const BigFloat& a, std::string_view digits) -> bool {
    if (digits == "0") {
        return a.is_zero();
    }
    return BigFloat::from_string(digits, 300)
        .and_then([&](const BigFloat& v) { return a.subtract(v, 300).and_then([&](const BigFloat& d) { return d.divide(v, 60); }); })
        .transform([](const BigFloat& r) { return std::abs(r.to_double()) <= std::ldexp(1.0, 2 - static_cast<int>(kPrec)); })
        .value_or(false);
}
auto big(F f, Complex z, std::int64_t prec) -> Result<BigComplex> {
    return nimblecas::to_big_complex(z, 53).and_then([&](const BigComplex& b) { return big_elementary(f, b, prec); });
}
// The same numbers, and the same signs of zeros.
auto same(double a, double b) -> bool { return a == b && std::signbit(a) == std::signbit(b); }
auto is(Complex w) {
    return [w](const RoundedValue& v) { return same(v.value.real(), w.real()) && same(v.value.imag(), w.imag()); };
}

struct Hard {
    F f;
    Complex z;
    Complex value;
};
constexpr std::array kHard = std::to_array<Hard>({
    {F::asin, {0x1.50a730353d530p-54, 0x1.e0a6ep+26}, {0x1.669c0fb3106d2p-81, 0x1.3584df6f06976p+4}},
    {F::asinh, {-0x1.7d784p+26, 0.5}, {-0x1.31d23d3ad26e5p+4, 0x1.5798ee2308c3ap-28}},
    {F::tan, {0x1.921fb54442d18p+0, 0x1.b7cdfd9d7bdbbp-34}, {0x1.7eb3be724faf3p+12, 0x1.2a05f1ffff852p+33}},
    {F::cot, {0x1.87e92154ef7acp-665, -0x1.25eed8ffb39c1p-663}, {0x1.0b8e0acac4eafp+661, 0x1.9155103027606p+662}},
    {F::log, {1.0, 0x1.a2fe76a3f9475p-499}, {0x1.56e1fc2f8f359p-998, 0x1.a2fe76a3f9475p-499}},
    {F::expm1, {0x1.12e0be826d695p-30, -0x1.7726636ae6e78p-15}, {-0x1.8987d1fa403c8p-62, -0x1.7726636f19135p-15}},
    {F::atanh, {1.0, 0x1.79ca10c924223p-67}, {0x1.75f57369e9343p+4, 0x1.921fb54442d18p-1}},
    {F::acosh, {-1.0, -0x1.4484bfeebc2a0p-100}, {0x1.203af9ee75616p-50, -0x1.921fb54442d16p+1}},
    {F::exp, {800.0, 0.0}, {kInfinity, 0.0}},
    {F::exp, {-745.0, 0.5}, {0x1p-1074, 0.0}},
});

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.big_elementary")
        .test("digits_of_every_function",
              [](TestContext& t) {
                  std::ranges::for_each(kKnown, [&](const Known& k) {
                      t.expect_that(big(k.f, k.z, kPrec), [&](const BigComplex& v) { return agrees(v.re, k.re) && agrees(v.im, k.im); }, std::format("{}({}, {})", to_string_view(k.f), k.z.real(), k.z.imag()));
                  });
                  t.expect(to_string_view(static_cast<F>(200)) == "unknown", "no such function");
                  t.expect_error(big(static_cast<F>(200), {1.0, 1.0}, 53), MathError::domain_error, "no such function");
              })
        .test("where_libraries_lose_digits",
              [](TestContext& t) { std::ranges::for_each(kHard, [&](const Hard& h) { t.expect_that(rounded_elementary(h.f, h.z), is(h.value), to_string_view(h.f)); }); })
        .test("both_sides_of_the_cuts",
              [](TestContext& t) {
                  constexpr double kPi = std::numbers::pi;
                  t.expect_that(rounded_elementary(F::log, {-1.0, 0.0}), is({0.0, kPi}), "log above");
                  t.expect_that(rounded_elementary(F::log, {-1.0, -0.0}), is({0.0, -kPi}), "log below");
                  t.expect_that(rounded_elementary(F::sqrt, {-4.0, 0.0}), is({0.0, 2.0}), "sqrt above");
                  t.expect_that(rounded_elementary(F::sqrt, {-4.0, -0.0}), is({0.0, -2.0}), "sqrt below");
                  t.expect_that(rounded_elementary(F::asin, {2.0, 0.0}), is({kPi / 2.0, 0x1.5124271980435p+0}), "asin above");
                  t.expect_that(rounded_elementary(F::asin, {2.0, -0.0}), is({kPi / 2.0, -0x1.5124271980435p+0}), "asin below");
                  t.expect_that(rounded_elementary(F::atan, {0.0, 2.0}), is({kPi / 2.0, 0x1.193ea7aad030bp-1}), "atan from the right");
                  t.expect_that(rounded_elementary(F::atan, {-0.0, 2.0}), is({-kPi / 2.0, 0x1.193ea7aad030bp-1}), "atan from the left");
                  t.expect_that(rounded_elementary(F::acosh, {-1.0, 0.0}), is({0.0, kPi}), "acosh(-1)");
                  t.expect_that(rounded_elementary(F::acot, {0.0, 0.0}), is({kPi / 2.0, -0.0}), "acot(0)");
              })
        .test("exact_values",
              [](TestContext& t) {
                  t.expect_that(rounded_elementary(F::exp, {0.0, 0.0}), is({1.0, 0.0}), "exp(0)");
                  t.expect_that(rounded_elementary(F::log, {1.0, 0.0}), is({0.0, 0.0}), "log(1)");
                  t.expect_that(rounded_elementary(F::cbrt, {27.0, 0.0}), is({3.0, 0.0}), "cbrt(27)");
                  t.expect_that(rounded_elementary(F::cbrt, {-0.0, -0.0}), is({0.0, -0.0}), "cbrt(0)");
                  t.expect_that(rounded_elementary(F::sin_pi, {-3.0, 0.0}), is({-0.0, -0.0}), "sin(-3 pi)");
                  t.expect_that(rounded_elementary(F::cos_pi, {2.5, 0.0}), is({0.0, -0.0}), "cos(5 pi / 2)");
                  t.expect_that(big(F::sqrt, {-3.0, 4.0}, 500), [](const BigComplex& v) { return v.re.to_double() == 1.0 && v.im.to_double() == 2.0; }, "sqrt(-3 + 4i)");
              })
        .test("powers",
              [](TestContext& t) {
                  t.expect_that(rounded_power({1.0, 2.0}, {3.0, 0.0}), is({-11.0, -2.0}), "(1 + 2i)^3");
                  t.expect_that(rounded_power({1.0, 2.0}, {-1.0, 0.0}), is({0.2, -0.4}), "1 / (1 + 2i)");
                  t.expect_that(rounded_power({-0.5, 0.0}, {6.0, 0.0}), is({0.015625, -0.0}), "(-1/2)^6");
                  t.expect_that(rounded_power({-4.0, 0.0}, {2.5, 0.0}), is({0.0, 32.0}), "(-4)^2.5");
                  t.expect_that(rounded_power({1.0, 1.0}, {1026.0, 0.0}), is({0.0, 0x1p+513}), "(1 + i)^1026");
                  t.expect_that(rounded_power({3.0, 0.0}, {34.0, 0.0}), is({16677181699666569.0, 0.0}), "3^34 is half way and goes to even");
                  // The zeros have the signs that they have beside the axes.
                  t.expect_that(rounded_power({4.0, -0.0}, {0.5, 0.0}), is({2.0, -0.0}), "4^(1/2) below the axis");
                  t.expect_that(rounded_power({4.0, 0.0}, {-0.5, 0.0}), is({0.5, -0.0}), "4^(-1/2)");
                  t.expect_that(rounded_power({-1.0, 0.0}, {1e300, 0.0}), is({1.0, -0.0}), "(-1)^(10^300)");
                  t.expect_that(rounded_power({0.0, 1.0}, {2002.0, 0.0}), is({-1.0, 0.0}), "i^2002");
                  t.expect_that(rounded_power({-0.0, 1.0}, {2001.0, 0.0}), is({-0.0, 1.0}), "i^2001 on the left");
                  t.expect_that(rounded_power({2.0, -0.0}, {3.0, 0.0}), is({8.0, -0.0}), "2^3 below the axis");
                  t.expect_that(rounded_power({2.0, -0.0}, {-3.0, 0.0}), is({0.125, 0.0}), "2^(-3) below the axis");
                  t.expect_that(rounded_power({-0.0, 2.0}, {5.0, 0.0}), is({-0.0, 32.0}), "(2i)^5 on the left");
                  t.expect_that(rounded_power({0.0, 1.0}, {0.0, 1.0}), is({0x1.a9bcc46f767dfp-3, 0.0}), "i^i");
                  t.expect_that(rounded_power({0.0, 0.0}, {0.0, 0.0}), is({1.0, 0.0}), "0^0");
                  t.expect_that(rounded_power({0.0, 0.0}, {0.5, 3.0}), is({0.0, 0.0}), "0^(1/2 + 3i)");
                  t.expect_error(rounded_power({0.0, 0.0}, {-1.0, 0.0}), MathError::domain_error, "1/0");
              })
        .test("products_and_quotients",
              [](TestContext& t) {
                  t.expect(is({-5.0, 10.0})(rounded_product({1.0, 2.0}, {3.0, 4.0})), "a product");
                  // The products of the parts are close or the same: 1 - 2^-104 - 1, and (1 + 2^-52) - (1 + 2^-52).
                  t.expect(is({-0x1p-104, 2.0})(rounded_product({1.0 + 0x1p-52, 1.0}, {1.0 - 0x1p-52, 1.0})), "a difference of close products");
                  t.expect(is({0.0, 2.0 + 0x1p-51})(rounded_product({1.0 + 0x1p-52, 1.0}, {1.0, 1.0 + 0x1p-52})), "a difference of the same products");
                  t.expect_that(rounded_quotient({1e300, 1e300}, {1e300, 1e300}), is({1.0, 0.0}), "no overflow in between");
                  t.expect_that(rounded_quotient({5e-324, 0.0}, {5e-324, 5e-324}), is({0.5, -0.5}), "no underflow in between");
                  t.expect_error(rounded_quotient({1.0, 0.0}, {0.0, -0.0}), MathError::domain_error, "1/0");
              })
        .test("modulus_and_argument",
              [](TestContext& t) {
                  const auto of = [](double x, double y) { return nimblecas::to_big_complex({x, y}, 53); };
                  t.expect_that(of(0x3p+600, 0x4p+600).and_then([](const BigComplex& z) { return nimblecas::big_modulus(z, 53); }), [](const BigFloat& v) { return v.to_double() == 0x5p+600; }, "|3 + 4i|");
                  t.expect_that(of(-1.0, 0.0).and_then([](const BigComplex& z) { return nimblecas::big_argument(z, 100); }).and_then([](const BigFloat& v) { return v.with_precision(53); }), [](const BigFloat& v) { return v.to_double() == std::numbers::pi; }, "the argument of -1");
                  t.expect_that(of(0.0, 0.0).and_then([](const BigComplex& z) { return nimblecas::big_argument(z, 100); }), [](const BigFloat& v) { return v.is_zero(); }, "the argument of 0");
              })
        .test("beyond_every_exponent",
              [](TestContext& t) {
                  t.expect_that(rounded_elementary(F::tanh, {1e300, 0.0}), is({1.0, 0.0}), "tanh(1e300)");
                  t.expect_that(rounded_elementary(F::tanh, {-1e300, 1.0}), is({-1.0, 0.0}), "tanh(-1e300 + i)");
                  t.expect_that(rounded_elementary(F::exp, {-1e300, 0.0}), is({0.0, 0.0}), "exp(-1e300)");
                  t.expect_that(rounded_elementary(F::exp, {1e300, 2.0}), is({-kInfinity, kInfinity}), "exp(1e300 + 2i)");
                  t.expect_that(rounded_elementary(F::expm1, {-1e300, 0.0}), is({-1.0, 0.0}), "expm1(-1e300)");
                  t.expect_that(rounded_elementary(F::cot, {1.0, 1e300}), is({0.0, -1.0}), "cot(1 + 1e300 i)");
                  t.expect_that(rounded_elementary(F::csc, {0.0, 1e300}), is({0.0, -0.0}), "csc(1e300 i)");
                  t.expect_that(rounded_power({2.0, 0.0}, {1e300, 0.0}), is({kInfinity, 0.0}), "2^(1e300)");
                  t.expect_that(rounded_power({0.5, 0.0}, {1e300, 0.0}), is({0.0, 0.0}), "2^(-1e300)");
                  t.expect_that(rounded_power({2.0, 1.0}, {1e300, 0.0}), [](const RoundedValue& v) { return std::isinf(v.value.real()) && std::isinf(v.value.imag()); }, "(2 + i)^(1e300)");
                  t.expect_that(big(F::tanh, {1e300, 0.0}, 200), [](const BigComplex& v) { return v.re.to_double() == 1.0 && v.im.is_zero(); }, "tanh(1e300) to 200 bits");
              })
        .test("thin_beyond_the_range_of_double",
              [](TestContext& t) {
                  // log(1 + i 2^-600000) = 2^-1200001 + i 2^-600000 with relative errors far below the last bit.
                  const auto tiny = [](std::int64_t e) { return BigFloat::from_parts(nimblecas::BigInt::from_i64(1), e, 53); };
                  const auto is_power = [](const BigFloat& v, std::int64_t e) { return v.mantissa() == nimblecas::BigInt::from_i64(1) && v.exponent() == e; };
                  const auto one = BigFloat::from_i64(1, 53);
                  const auto at = [](F f, const Result<BigFloat>& x, const Result<BigFloat>& y) {
                      return x.and_then([&](const BigFloat& a) { return y.and_then([&](const BigFloat& b) { return big_elementary(f, {a, b}, 53); }); });
                  };
                  t.expect_that(at(F::log, one, tiny(-600000)), [&](const BigComplex& v) { return is_power(v.re, -1200001) && is_power(v.im, -600000); }, "log beside 1");
                  t.expect_that(at(F::log, tiny(-600000), one), [&](const BigComplex& v) { return is_power(v.re, -1200001); }, "log beside i");
                  t.expect_that(at(F::log1p, tiny(-600000), tiny(-700000)), [&](const BigComplex& v) { return is_power(v.re, -600000) && is_power(v.im, -700000); }, "log1p beside 0");
                  t.expect_that(at(F::asec, one, tiny(-600000)), [](const BigComplex& v) { return v.re.exponent() < -299000 && v.im.exponent() < -299000; }, "asec beside 1");
              })
        .test("errors",
              [](TestContext& t) {
                  t.expect_error(rounded_elementary(F::log, {0.0, 0.0}), MathError::domain_error, "log(0)");
                  t.expect_error(rounded_elementary(F::cot, {0.0, 0.0}), MathError::domain_error, "cot(0)");
                  t.expect_error(rounded_elementary(F::atanh, {1.0, 0.0}), MathError::domain_error, "atanh(1)");
                  t.expect_error(rounded_elementary(F::asech, {0.0, 0.0}), MathError::domain_error, "asech(0)");
                  t.expect_error(rounded_elementary(F::exp, {kInfinity, 0.0}), MathError::domain_error, "not finite");
                  t.expect_error(big(F::exp, {1e30, 0.0}, 53), MathError::overflow, "exp(1e30) has no exponent");
                  t.expect_error(big(F::exp, {1.0, 0.0}, 1), MathError::domain_error, "one bit");
                  t.expect_error(big(F::exp, {1.0, 0.0}, 20000), MathError::not_implemented, "20000 bits");
              })
        .run();
}
