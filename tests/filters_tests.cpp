// Tests for nimblecas.filters. Reference values: scipy 1.16.3 (scipy.signal windows, ellipap,
// cheb1ap, cheb2ap, besselap, butter, cheby1, cheby2, ellip, bessel, buttord, cheb1ord, cheb2ord,
// ellipord, iirnotch, iirpeak, firwin, firwin2, firls, remez, savgol_coeffs, savgol_filter,
// upfirdn, resample_poly, sosfiltfilt, sosfilt_zi, group_delay, cont2discrete); the rest are hand
// derivations. scipy normalizes frequencies of remez to the sampling rate, this module to Nyquist.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.filters;
import nimblecas.ratpoly.rational;
import nimblecas.testing;

using namespace nimblecas::filters;
using nimblecas::MathError;
using nimblecas::Rational;
using nimblecas::Result;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using cd = std::complex<double>;
using CV = std::vector<cd>;
using RV = std::vector<double>;

[[nodiscard]] auto close(std::span<const double> got, std::span<const double> want,
                         double tolerance = 1e-12) -> bool {
    return std::ranges::equal(got, want, [tolerance](double a, double b) {
        return std::abs(a - b) <= tolerance;
    });
}
[[nodiscard]] auto close(const Result<RV>& got, const RV& want, double tolerance = 1e-12) -> bool {
    return got && close(std::span<const double>{*got}, want, tolerance);
}

// Every wanted root is matched by one of the others.
[[nodiscard]] auto same_roots(CV got, const CV& want, double tolerance = 1e-10) -> bool {
    if (got.size() != want.size()) {
        return false;
    }
    for (const cd& w : want) {
        const auto it = std::ranges::min_element(got, {}, [&w](const cd& g) { return std::abs(g - w); });
        if (std::abs(*it - w) > tolerance) {
            return false;
        }
        got.erase(it);
    }
    return true;
}

template <class T>
[[nodiscard]] auto fails(const Result<T>& r, MathError e) -> bool {
    return !r && r.error() == e;
}

auto windows(TestContext& t) -> void {
    t.expect(close(hann_window(7), {0, 0.25, 0.75, 1, 0.75, 0.25, 0}), "hann");
    t.expect(close(hamming_window(6), {0.08, 0.3978521825875243, 0.9121478174124759,
                                       0.9121478174124759, 0.3978521825875243, 0.08}), "hamming");
    t.expect(close(blackman_window(7), {0, 0.13, 0.63, 1, 0.63, 0.13, 0}), "blackman");
    t.expect(close(blackman_harris_window(7), {6e-05, 0.055645, 0.520575, 1, 0.520575, 0.055645, 6e-05}),
             "Blackman-Harris");
    t.expect(close(nuttall_window(7), {0.0003628, 0.0613345, 0.5292298, 1, 0.5292298, 0.0613345, 0.0003628}),
             "Nuttall");
    t.expect(close(flat_top_window(7), {-0.000421051, -0.051263156, 0.19821053, 1.000000003,
                                        0.19821053, -0.051263156, -0.000421051}), "flat top");
    t.expect(close(kaiser_window(7, 8.6), {0.0013325139979024198, 0.13040194654166437,
                                           0.6304119273359405, 1, 0.6304119273359405,
                                           0.13040194654166437, 0.0013325139979024198}), "Kaiser");
    t.expect(close(tukey_window(9, 0.5), {0, 0.5, 1, 1, 1, 1, 1, 0.5, 0}), "Tukey");
    t.expect(close(gaussian_window(7, 1.5), {0.1353352832366127, 0.41111229050718745,
                                             0.8007374029168081, 1, 0.8007374029168081,
                                             0.41111229050718745, 0.1353352832366127}), "Gaussian");
    t.expect(close(chebyshev_window(7, 50.0), {0.11169109836363081, 0.419629989244334,
                                               0.8137735925687217, 1, 0.8137735925687217,
                                               0.419629989244334, 0.11169109836363081}), "chebwin odd");
    t.expect(close(chebyshev_window(8, 60.0), {0.06847555416399577, 0.303219161655201,
                                               0.686846620773932, 1, 1, 0.686846620773932,
                                               0.303219161655201, 0.06847555416399577}), "chebwin even");
    const auto s = dpss_windows(16, 2.5, 3);
    const RV half0{0.007082725726011059, 0.027520528793145944, 0.06878098610509838,
                   0.13398202265528245, 0.218457103155104, 0.3087595071574084,
                   0.3855714243047406, 0.4298711279295851};
    const RV half1{0.034321517522878216, 0.10186197071862833, 0.200158658963963,
                   0.30361709676925364, 0.37198501003499945, 0.3667794238557184,
                   0.2707721531280768, 0.09990890742629431};
    t.expect(s && close(std::span{s->tapers[0]}.first(8), half0, 1e-10), "dpss 0");
    t.expect(s && close(std::span{s->tapers[1]}.first(8), half1, 1e-10), "dpss 1");
    t.expect(s && close(s->concentrations,
                        RV{0.999998413856241, 0.9998936965828714, 0.9970049366432122}, 1e-10),
             "dpss concentrations");
    t.expect(fails(hann_window(0), MathError::domain_error), "no points");
    t.expect(close(hann_window(1), {1.0}), "one point");
    t.expect(fails(kaiser_window(5, -1.0), MathError::domain_error), "negative beta");
}

// The poles above the real axis of elliptic prototypes with 60 dB, from the elliptic functions of mpmath with 120 digits. They
// go through the inverse sine of a large imaginary number, for which a library can lose its digits.
struct EllipticPoles {
    std::size_t order;
    double ripple_db;
    cd first;
    cd second;
};
constexpr std::array kEllipticPoles = std::to_array<EllipticPoles>({
    {3, 1.0, {-0.2427550995427268, 0.9684058490325828}, {-0.500422571955807, 0.0}},
    {3, 0.1, {-0.47784927979167036, 1.2074800194420658}, {-0.9779765533168434, 0.0}},
    {3, 0.001, {-1.2074683976557772, 2.2891994470825114}, {-2.463024834876251, 0.0}},
    {3, 1e-06, {-3.957317351356763, 6.995334310367946}, {-8.066705368833839, 0.0}},
    {3, 1e-10, {-18.436566914700837, 32.34961953894549}, {-37.57898334956181, 0.0}},
    {3, 1e-14, {-85.58968334192814, 150.12781338642455}, {-174.45562993485711, 0.0}},
    {3, 1e-100, {-1.8439892657193316e+16, 3.234378614810457e+16}, {-3.758563483454992e+16, 0.0}},
    {4, 1.0, {-0.12801300721845515, 0.9871672257855253}, {-0.34603361338459315, 0.4292195408893999}},
    {4, 0.1, {-0.24689146156183248, 1.1209810963555058}, {-0.6494557048582027, 0.48845100887139653}},
    {4, 0.001, {-0.5587991792272848, 1.690013706879491}, {-1.4457746487170975, 0.7419749042485818}},
    {4, 1e-06, {-1.4329657035556518, 3.735330973327476}, {-3.688979966744158, 1.6466337579110029}},
    {4, 1e-10, {-4.597720625302811, 11.644810270602196}, {-11.825608457878497, 5.137796156947797}},
    {4, 1e-14, {-14.560223249159083, 36.77122195847632}, {-37.446444957156814, 16.225225523911686}},
    {4, 1e-100, {-818912444720.5358, 2067467238854.3562}, {-2106084419394.5999, 912274572402.1045}},
});

auto prototypes(TestContext& t) -> void {
    using enum Family;
    std::ranges::for_each(kEllipticPoles, [&](const EllipticPoles& p) {
        const auto has = [&](const Zpk& f, cd w) { return std::ranges::any_of(f.poles, [w](cd g) { return std::abs(g - w) <= 2e-13 * std::abs(w); }); };
        t.expect_that(analog_prototype(elliptic, p.order, p.ripple_db, 60.0), [&](const Zpk& f) { return f.poles.size() == p.order && has(f, p.first) && has(f, p.second) && has(f, std::conj(p.first)); },
                      std::format("elliptic poles, order {}, {} dB", p.order, p.ripple_db));
    });
    t.expect(fails(analog_prototype(elliptic, 3, 1e-301, 60.0), MathError::domain_error), "the ratio of the ripples is below 1e-150");
    t.expect(fails(analog_prototype(chebyshev1, 3, 0.0, 60.0), MathError::domain_error), "no ripple");
    const auto e = analog_prototype(elliptic, 5, 0.5, 40.0);
    t.expect(e && same_roots(e->zeros, {{0, 1.8799561652780787}, {0, 1.3126047636776972},
                                        {0, -1.8799561652780787}, {0, -1.3126047636776972}}),
             "elliptic zeros");
    t.expect(e && same_roots(e->poles, {{-0.47000658823344227, 0},
                                        {-0.27570472081082814, -0.7504662123887257},
                                        {-0.06608604147806706, -1.0122405769852378},
                                        {-0.27570472081082814, 0.7504662123887257},
                                        {-0.06608604147806706, 1.0122405769852378}}),
             "elliptic poles");
    t.expect(e && std::abs(e->gain - 0.05076922956792033) < 1e-12, "elliptic gain");
    const auto e4 = analog_prototype(elliptic, 4, 1.0, 60.0);
    t.expect(e4 && same_roots(e4->poles, {{-0.34603361338459293, -0.4292195408893998},
                                          {-0.12801300721845504, -0.9871672257855252},
                                          {-0.34603361338459293, 0.4292195408893998},
                                          {-0.12801300721845504, 0.9871672257855252}}),
             "elliptic order 4 poles");
    t.expect(e4 && std::abs(e4->gain - 0.001) < 1e-12, "elliptic order 4 gain");
    const auto c2 = analog_prototype(chebyshev2, 4, 1.0, 40.0);
    t.expect(c2 && same_roots(c2->poles, {{-0.17116012188825785, -0.47610224689532044},
                                          {-0.5045370360501146, -0.24079048688074278},
                                          {-0.5045370360501146, 0.24079048688074278},
                                          {-0.17116012188825785, 0.47610224689532044}}) &&
                 std::abs(c2->gain - 0.01) < 1e-12, "Chebyshev II");
    const auto c1 = analog_prototype(chebyshev1, 4, 1.0, 40.0);
    t.expect(c1 && std::abs(c1->gain - 0.24565334104503395) < 1e-12, "Chebyshev I gain");
    const auto b = analog_prototype(bessel, 5, 1.0, 40.0);
    t.expect(b && same_roots(b->poles, {{-0.9576765485626815, 1.4711243207303943},
                                        {-1.3808773258604392, 0.717909587626768},
                                        {-1.5023162714474785, 0},
                                        {-1.3808773258604392, -0.717909587626768},
                                        {-0.9576765485626815, -1.4711243207303943}}),
             "Bessel poles");
    t.expect(b && std::abs(b->gain - 11.212836685370513) < 1e-10, "Bessel gain");
    t.expect(fails(analog_prototype(butterworth, 0, 1, 40), MathError::domain_error), "order 0");
    t.expect(fails(analog_prototype(butterworth, 65, 1, 40), MathError::not_implemented), "order 65");
    t.expect(fails(analog_prototype(elliptic, 3, 10.0, 5.0), MathError::domain_error),
             "ripple above attenuation");
}

auto check_design(TestContext& t, const IirSpec& spec, const CV& want, std::string_view what) -> void {
    const RV omega{0.0, 0.2 * std::numbers::pi, 0.3 * std::numbers::pi, 0.45 * std::numbers::pi,
                   0.7 * std::numbers::pi, 0.95 * std::numbers::pi};
    const auto f = design_iir(spec);
    const auto s = f ? zpk_to_sections(*f) : Result<std::vector<Section>>{std::unexpected(f.error())};
    const auto h = s ? sections_response(*s, omega) : Result<CV>{std::unexpected(s.error())};
    bool same = h && h->size() == want.size();
    for (std::size_t i = 0; same && i < want.size(); ++i) {
        same = std::abs((*h)[i] - want[i]) < 1e-9;
    }
    t.expect(same, what);
    const auto direct = f ? zpk_response(*f, omega) : h;
    t.expect(direct && same && std::abs((*direct)[2] - want[2]) < 1e-9, what);
}

auto designs(TestContext& t) -> void {
    using enum Family;
    using enum Band;
    check_design(t, {.family = butterworth, .order = 6, .low = 0.3},
                 {{1.0, 0}, {-0.8643177398961119, -0.4984508906035311}, {0, 0.707106781186547},
                  {0.0340184841167852, -0.029512627519409577},
                  {-0.00016243892976432095, -0.00025954905953477726},
                  {-4.108321740111274e-09, -6.417998512632613e-10}}, "butter");
    check_design(t, {.family = chebyshev1, .band = highpass, .order = 5, .low = 0.4, .passband_ripple_db = 0.5},
                 {{0, 0}, {0.00225936401959061, 0.003537643125968109},
                  {0.057059995554542976, 0.032617381384315074},
                  {-0.7822157158569832, -0.5408433399020722},
                  {0.10818060336420114, 0.9431636387073496},
                  {0.9667473248325004, 0.23617343973017804}}, "cheby1 highpass");
    check_design(t, {.family = chebyshev2, .band = bandpass, .order = 4, .low = 0.25, .high = 0.55},
                 {{0.009999999999999985, 0}, {-0.005979961311971471, 0.007364141800569739},
                  {-0.3762001504286868, -0.18371346272327416},
                  {-0.404987717305726, -0.8686100728335537},
                  {-0.002092319550558005, -0.0014317563049138177},
                  {0.009684011174384681, 0.0007834548078868368}}, "cheby2 bandpass");
    check_design(t, {.family = elliptic, .band = bandstop, .order = 4, .low = 0.25, .high = 0.55,
                     .passband_ripple_db = 0.5, .stopband_db = 50.0},
                 {{0.9440608762859228, 0}, {-0.3020306087179836, -0.90493288112754},
                  {0.017766364267834827, 0.018740227721752982},
                  {-0.002664937134781579, 0.001372246738130514},
                  {0.33730210381788095, 0.9398693500183042},
                  {0.9363527733366577, 0.13892673010918724}}, "elliptic bandstop");
    check_design(t, {.family = bessel, .order = 5, .low = 0.3},
                 {{1.0, 0}, {0.01996176263288705, -0.8727322779675142},
                  {-0.533853722805647, -0.46368114329412985},
                  {-0.2223384798258567, 0.24763675398142387},
                  {0.01192340214218765, 0.0008363590221611911},
                  {2.8474098779034916e-07, -1.124828110853157e-06}}, "Bessel");

    const auto order = [&t](Family f, Band b, double p0, double p1, double s0, double s1, double rp,
                            double rs, std::size_t n, double low, double high) {
        const auto o = iir_order(f, b, p0, p1, s0, s1, rp, rs);
        t.expect(o && o->order == n && std::abs(o->low - low) < 1e-7 && std::abs(o->high - high) < 1e-7,
                 std::format("order estimate {} -> {} {} {}", n, o ? o->order : 0, o ? o->low : 0.0,
                             o ? o->high : 0.0));
    };
    order(butterworth, lowpass, 0.2, 0, 0.3, 0, 1, 40, 12, 0.21077527313622169, 0);
    order(chebyshev1, lowpass, 0.2, 0, 0.3, 0, 1, 40, 6, 0.2, 0);
    order(chebyshev2, lowpass, 0.2, 0, 0.3, 0, 1, 40, 6, 0.2950241106106144, 0);
    order(elliptic, lowpass, 0.2, 0, 0.3, 0, 1, 40, 4, 0.2, 0);
    order(butterworth, bandpass, 0.3, 0.5, 0.2, 0.65, 1, 40, 6, 0.29020456, 0.51224418);
    order(elliptic, highpass, 0.4, 0, 0.3, 0, 0.5, 50, 6, 0.4, 0);
    order(chebyshev2, bandpass, 0.3, 0.5, 0.2, 0.65, 1, 40, 4, 0.209875, 0.62353111);

    const auto n = notch_filter(0.3, 20.0);
    t.expect(n && std::abs(n->b0 - 0.9769762779538816) < 1e-12 &&
                 std::abs(n->b1 + 1.1485044960417674) < 1e-12 &&
                 std::abs(n->a2 - 0.9539525559077633) < 1e-12, "notch");
    const auto p = peak_filter(0.3, 20.0);
    t.expect(p && std::abs(p->b0 - 0.023023722046118356) < 1e-12 && p->b1 == 0.0 &&
                 std::abs(p->b2 + p->b0) < 1e-12, "peak");
    t.expect(fails(design_iir({.low = 0.0}), MathError::domain_error), "cutoff 0");
    t.expect(fails(design_iir({.low = 1.0}), MathError::domain_error), "cutoff Nyquist");
    t.expect(fails(design_iir({.band = bandpass, .low = 0.5, .high = 0.4}), MathError::domain_error),
             "edges reversed");
    t.expect(fails(design_iir({.order = 8, .low = 1e-14}), MathError::inexact), "poles on the circle");

    // H(s) = 2 / ((s+1)(s+2)), period 0.5: h[n] = (e^{-n/2} - e^{-n}) exactly.
    const auto inv = impulse_invariance({.b = {2.0}, .a = {1.0, 3.0, 2.0}}, 0.5);
    t.expect(inv && close(std::span{inv->b}, RV{0.0, 0.2386512185411911}, 1e-12) &&
                 close(std::span{inv->a}, RV{1.0, -std::exp(-0.5) - std::exp(-1.0), std::exp(-1.5)}),
             "impulse invariance");
}

auto forms(TestContext& t) -> void {
    // (1 + z^-1) / (1 - 0.5 z^-1)
    const TransferFunction f{.b = {1.0, 1.0}, .a = {1.0, -0.5}};
    const auto z = transfer_to_zpk(f);
    t.expect(z && same_roots(z->zeros, {{-1, 0}}) && same_roots(z->poles, {{0.5, 0}}) && z->gain == 1.0,
             "transfer to zpk");
    const auto back = z ? zpk_to_transfer(*z) : Result<TransferFunction>{std::unexpected(z.error())};
    t.expect(back && close(std::span{back->b}, f.b) && close(std::span{back->a}, f.a), "and back");
    const auto ss = transfer_to_state_space(f);
    t.expect(ss && ss->d == 1.0 && ss->a.size() == 1 && ss->a[0][0] == 0.5 && ss->c[0] == 1.5,
             "controllable form");
    const auto tf = ss ? state_space_to_transfer(*ss) : back;
    t.expect(tf && close(std::span{tf->b}, f.b) && close(std::span{tf->a}, f.a), "state space back");
    const RV dc{0.0};
    const auto h = transfer_response(f, dc);
    t.expect(h && std::abs((*h)[0] - 4.0) < 1e-12, "DC gain 4");
    t.expect(ss && std::abs((*state_space_response(*ss, dc))[0] - 4.0) < 1e-12, "state space DC");
    // A pure delay has fewer zeros than poles.
    const auto delay = zpk_to_sections({.zeros = {}, .poles = {{0, 0}, {0, 0}}, .gain = 3.0});
    t.expect(delay && close(*impulse_response(*delay, 4), RV{0, 0, 3, 0}), "delay");
    t.expect(fails(zpk_to_sections({.zeros = {{0, 1}}, .poles = {{0, 0}}, .gain = 1.0}),
                   MathError::domain_error), "zero without its conjugate");
    // A 60th-order narrow filter cannot be expanded.
    const auto narrow = design_iir({.order = 60, .low = 0.05});
    t.expect(narrow && !zpk_to_transfer(*narrow), "high order refused in expanded form");

    const RV stable{1.0, -1.0, 0.5};
    t.expect(jury_stable(stable) == Result<bool>{true}, "stable");
    t.expect(jury_stable(RV{1.0, -2.0}) == Result<bool>{false}, "unstable");
    t.expect(jury_stable(RV{1.0, -1.0}) == Result<bool>{false}, "root on the circle");
    // One rounding step inside the circle: decided exactly.
    t.expect(jury_stable(RV{1.0, -std::nextafter(1.0, 0.0)}) == Result<bool>{true}, "just inside");
    const auto r = [](std::int64_t p, std::int64_t q) { return *Rational::make(p, q); };
    const std::vector<Rational> rational{r(1, 1), r(-5, 6), r(1, 6)};  // roots 1/2, 1/3
    t.expect(jury_stable_exact(rational) == Result<bool>{true}, "exact stable");
    const std::vector<Rational> on{r(3, 1), r(0, 1), r(-3, 1)};
    t.expect(jury_stable_exact(on) == Result<bool>{false}, "exact on the circle");

    const auto m = minimum_phase({.zeros = {{2, 0}}, .poles = {{0.5, 0}}, .gain = 1.0});
    t.expect(m && same_roots(m->zeros, {{0.5, 0}}) && m->gain == 2.0, "minimum phase");

    // A(z) = 1 + 0.9 z^-1 + 0.5 z^-2: k1 = 0.9/1.5 = 0.6, k2 = 0.5.
    t.expect(close(reflection_coefficients(RV{1.0, 0.9, 0.5}), {0.6, 0.5}), "step down");
    t.expect(close(from_reflection_coefficients(RV{0.6, 0.5}), {1.0, 0.9, 0.5}), "step up");
    t.expect(close(lattice_fir(RV{0.6, 0.5}, RV{1.0, 0.0, 0.0, 0.0}), {1.0, 0.9, 0.5, 0.0}),
             "FIR lattice");
    t.expect(close(lattice_all_pole(RV{0.6, 0.5}, RV{1.0, 0.0, 0.0}), {1.0, -0.9, 0.31}),
             "all-pole lattice");
}

const RV kSignal{1, 4, 2, 8, 5, 7, 1, 3, 9, 6, 2, 5, 8, 4, 1, 7, 3, 6, 2, 9, 5, 1, 4, 8};

auto filtering(TestContext& t) -> void {
    const auto f = design_iir({.order = 3, .low = 0.4});
    const auto s = f ? zpk_to_sections(*f) : Result<std::vector<Section>>{std::unexpected(f.error())};
    t.expect(s.has_value(), "design");
    if (!s) {
        return;
    }
    t.expect(close(filter_forward_backward(*s, kSignal),
                   {1.0017992572417427, 2.7483157264430877, 4.600064764141233, 5.95695188702711,
                    5.905466884372777, 4.630078197797186, 3.7586873541238486, 4.384112059786077,
                    5.481493631024795, 5.600682688250967, 5.099012589085832, 5.020313943800352,
                    5.091063739055889, 4.61905296561747, 3.9868965795260927, 3.8473978454988775,
                    4.176583821983362, 4.824912703744047, 5.589677450020582, 5.594551820658657,
                    4.272893523149204, 3.0375359658478938, 4.214069128383397, 8.001427095765989},
                   1e-10), "forward-backward");
    t.expect(close(filter_forward_backward(*s, RV(24, 2.0)), RV(24, 2.0)), "constants pass");
    t.expect(fails(filter_forward_backward(*s, RV(5, 1.0)), MathError::domain_error), "too short");
    // scipy splits the gain differently between sections; the response of the state is the same.
    const auto zi = steady_state(*s);
    const auto step = zi ? filter_sections(*s, RV(5, 1.0), *zi)
                         : Result<Filtered>{std::unexpected(zi.error())};
    t.expect(step && close(std::span{step->output}, RV(5, 1.0)), "steady state");

    const auto g = design_iir({.order = 4, .low = 0.35});
    const auto gs = g ? zpk_to_sections(*g) : s;
    const RV w{0.1, 1.0, 2.0};
    t.expect(close(group_delay(*gs, w), {2.1434001786920396, 4.141539925582219, 1.2180012743159123}, 1e-10),
             "group delay");
    const std::vector<Section> zero_on_circle{{1.0, 1.0, 0.0, 0.0, 0.0}};
    t.expect(fails(group_delay(zero_on_circle, RV{std::numbers::pi}), MathError::undefined_value),
             "group delay at a zero");
    t.expect(close(filter_transfer({.b = {1.0}, .a = {1.0, -0.5}}, RV{1.0, 0.0, 0.0}), {1.0, 0.5, 0.25}),
             "transfer filtering");
}

auto fir(TestContext& t) -> void {
    const auto with = [](std::size_t n) { return *hamming_window(n); };
    t.expect(close(fir_from_window(with(11), RV{0.3}, true),
                   {-0.005215537578805756, -0.008040161696770624, 0.013358630903322724,
                    0.10573868864477395, 0.2405481183953142, 0.30722052266433086, 0.2405481183953142,
                    0.10573868864477395, 0.013358630903322724, -0.008040161696770624,
                    -0.005215537578805756}), "window lowpass");
    t.expect(close(fir_from_window(with(12), RV{0.2, 0.5}, false),
                   {0.00623567283723049, 0.005711309670139482, -0.06376587355402148,
                    -0.17442912705017893, -0.024113135082187927, 0.32964902019031844,
                    0.32964902019031844, -0.024113135082187927, -0.17442912705017893,
                    -0.0637658735540215, 0.005711309670139477, 0.00623567283723049}), "window bandpass");
    t.expect(close(fir_from_window(*blackman_window(11), RV{0.4}, false),
                   {0, 0.0030439033408429625, 0.01252322245336955, -0.04769766279555267,
                    -0.257129032473544, 0.6000958988690704, -0.257129032473544, -0.04769766279555267,
                    0.01252322245336955, 0.0030439033408429625, 0}), "window highpass");
    t.expect(fails(fir_from_window(with(10), RV{0.4}, false), MathError::domain_error),
             "even highpass");
    t.expect(close(fir_frequency_sampling(11, RV{0, 0.3, 0.6, 1}, RV{1, 1, 0, 0}),
                   {0.0010565580941985834, -0.003912069391047673, -0.02616774590939211,
                    0.028451888739110767, 0.27615063600395834, 0.45052083333333326,
                    0.27615063600395817, 0.02845188873911069, -0.02616774590939211,
                    -0.003912069391047662, 0.001056558094198582}), "frequency sampling");
    t.expect(close(fir_least_squares(11, RV{0, 0.3, 0.5, 1}, RV{1, 1, 0, 0}, RV{1, 2}),
                   {-0.012655091745425872, -0.05387480031680043, -0.03897983396265896,
                    0.09637454346327247, 0.29108470661131847, 0.3851936292899991, 0.29108470661131847,
                    0.09637454346327247, -0.03897983396265896, -0.05387480031680043,
                    -0.012655091745425872}, 1e-10), "least squares");
    const auto even = fir_minimax(12, RV{0, 0.3, 0.5, 1}, RV{1, 0}, RV{1, 3});
    // scipy stops at a coarser grid, so the taps agree to about 1e-4.
    t.expect(even && close(std::span{even->taps},
                           RV{0.0030825667627047064, -0.05423848472609543, -0.07321353608849196,
                              0.009436457019693922, 0.19797269075101567, 0.36325884633819844,
                              0.36325884633819844, 0.19797269075101567, 0.009436457019693922,
                              -0.07321353608849196, -0.05423848472609543, 0.0030825667627047064}, 2e-3),
             "minimax, even length");
    const auto bp = fir_minimax(15, RV{0, 0.2, 0.4, 0.6, 0.8, 1}, RV{0, 1, 0}, RV{1, 1, 1});
    t.expect(bp && close(std::span{bp->taps},
                         RV{-1.9331357743608556e-05, 0.03886977695016703, 0, 0.07147080232115938,
                            1.9331357743609945e-05, -0.2888753868706845, 0, 0.4107325962003211, 0,
                            -0.2888753868706845, 1.9331357743609945e-05, 0.07147080232115938, 0,
                            0.03886977695016703, -1.9331357743608556e-05}, 2e-3),
             "minimax bandpass");
    t.expect(even && even->lower_bound <= even->max_error &&
                 even->max_error <= 1.01 * even->lower_bound && even->extrema.size() == 7,
             "certificate");
    t.expect(fails(fir_minimax(12, RV{0, 0.3, 0.5, 1}, RV{0, 1}, RV{1, 1}), MathError::domain_error),
             "even length highpass");

    t.expect(close(savitzky_golay_coefficients(7, 3, 0),
                   {-2.0 / 21, 1.0 / 7, 2.0 / 7, 1.0 / 3, 2.0 / 7, 1.0 / 7, -2.0 / 21}), "SG smooth");
    t.expect(close(savitzky_golay_coefficients(7, 3, 1),
                   {-0.08730158730158721, 0.2658730158730158, 0.23015873015873023, 0,
                    -0.23015873015873023, -0.2658730158730159, 0.08730158730158737}), "SG slope");
    t.expect(close(savitzky_golay_coefficients(9, 4, 2),
                   {-0.07342657342657546, 0.2162004662004666, 0.08799533799533725,
                    -0.12296037296037535, -0.21561771561771867, -0.12296037296037535,
                    0.0879953379953374, 0.21620046620046665, -0.0734265734265756}, 1e-10), "SG curve");
    t.expect(close(savitzky_golay(std::span{kSignal}.first(10), 5, 2, 1),
                   {2.3428571428571434, 1.7714285714285714, 1.2, 0.9, -0.3, -1.4, 0.4, 0.6,
                    2.0285714285714267, 3.4571428571428555}, 1e-10), "SG filter with its ends");
}

auto multirate(TestContext& t) -> void {
    t.expect(close(upsample_filter_downsample(RV{1, 2, 3}, std::span{kSignal}.first(5), 3, 2),
                   {1, 3, 8, 2, 6, 16, 5, 15}), "upfirdn");
    t.expect(close(resample(std::span{kSignal}.first(8), 3, 2),
                   {1.0006061735537777, 4.1390160322707255, 2.7003866736505944, 2.0012123471075554,
                    6.6857227251483025, 7.442234505999678, 5.003030867768886, 6.687980810631355,
                    5.573335270988036, 1.000606173553778, 1.7909656985418705, 3.019851333754135},
                   1e-10), "resample 3/2");
    const auto d = decimate(kSignal, 3);
    t.expect(d && d->size() == 8, "decimate length");
    t.expect(close(resample(kSignal, 7, 7), kSignal), "identity rate");
    const auto p = polyphase_components(RV{1, 2, 3, 4, 5}, 2);
    t.expect(p && (*p)[0] == RV{1, 3, 5} && (*p)[1] == RV{2, 4}, "polyphase");

    const double h = 1.0 / std::numbers::sqrt2;
    const auto haar = orthogonal_bank(RV{h, h});
    const auto check = haar ? check_bank(*haar)
                            : Result<BankCheck>{std::unexpected(haar.error())};
    t.expect(check && check->delay == 1 && std::abs(check->gain - 1.0) < 1e-12 &&
                 check->alias < 1e-12 && check->distortion < 1e-12, "Haar bank");
    if (haar) {
        for (std::size_t n : {1U, 2U, 5U, 24U}) {
            const auto x = std::span{kSignal}.first(n);
            const auto bands = bank_analysis(*haar, x);
            const auto y = bands ? bank_synthesis(*haar, *bands, n)
                                 : Result<RV>{std::unexpected(bands.error())};
            t.expect(y && close(std::span<const double>{*y}, x), std::format("reconstruction n={}", n));
        }
        FilterBank broken = *haar;
        broken.synthesis_low[0] = 0.0;
        const auto bands = bank_analysis(broken, kSignal);
        t.expect(bands && fails(bank_synthesis(broken, *bands, 24), MathError::inexact),
                 "a bank that does not reconstruct");
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.filters")
        .test("windows", windows)
        .test("prototypes", prototypes)
        .test("iir_design", designs)
        .test("forms_and_stability", forms)
        .test("filtering", filtering)
        .test("fir_design", fir)
        .test("multirate", multirate)
        .run();
}
