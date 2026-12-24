// Implementation of nimblecas.wavelets.filters.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wavelets.filters;

import std;
import nimblecas.core;

namespace nimblecas::wavelets::detail {

// Integer power of a double base (m >= 0). ipow(x,0) == 1, including 0^0 == 1.
[[nodiscard]] auto ipow(double base, int m) -> double {
    double acc = 1.0;
    for (int rest = m; rest > 0; rest /= 2) {
        acc *= rest % 2 == 1 ? base : 1.0;
        base *= base;
    }
    return acc;
}

// Quadrature-mirror high-pass from an orthogonal low-pass: g[k] = (-1)^k h[L-1-k].
[[nodiscard]] auto qmf(std::span<const double> lo) -> std::vector<double> {
    std::vector<double> hi(lo.rbegin(), lo.rend());
    for (std::size_t k = 1; k < hi.size(); k += 2) {
        hi[k] = -hi[k];
    }
    return hi;
}

// db1 and db2 are produced from closed form (exact transcription-free); db3..db10
// are the standard published tables (the same constants PyWavelets ships).
[[nodiscard]] auto daubechies_lo(int order) -> std::optional<std::vector<double>> {
    if (order == 1) {  // Haar
        const double c = 1.0 / std::numbers::sqrt2;
        return std::vector<double>{c, c};
    }
    if (order == 2) {  // closed form: (1±√3)/(4√2), (3±√3)/(4√2)
        const double r3 = std::sqrt(3.0);
        const double den = 4.0 * std::numbers::sqrt2;
        return std::vector<double>{(1.0 - r3) / den, (3.0 - r3) / den,
                                   (3.0 + r3) / den, (1.0 + r3) / den};
    }
    switch (order) {
        case 3:
            return std::vector<double>{
                0.035226291882100656, -0.08544127388224149, -0.13501102001039084,
                0.4598775021193313, 0.8068915093133388, 0.3326705529509569};
        case 4:
            return std::vector<double>{
                -0.010597401784997278, 0.032883011666982945, 0.030841381835986965,
                -0.18703481171888114, -0.02798376941698385, 0.6308807679295904,
                0.7148465705525415, 0.23037781330885523};
        case 5:
            return std::vector<double>{
                0.003335725285001549, -0.012580751999015526, -0.006241490213011705,
                0.07757149384006515, -0.03224486958502952, -0.24229488706619015,
                0.13842814590110342, 0.7243085284385744, 0.6038292697974729,
                0.160102397974125};
        case 6:
            return std::vector<double>{
                -0.00107730108499558, 0.004777257511010651, 0.0005538422009938016,
                -0.031582039318031156, 0.02752286553001629, 0.09750160558707936,
                -0.12976686756709563, -0.22626469396516913, 0.3152503517092432,
                0.7511339080215775, 0.4946238903983854, 0.11154074335008017};
        case 7:
            return std::vector<double>{
                0.0003537138000010399, -0.0018016407039998328, 0.00042957797300470274,
                0.012550998556013784, -0.01657454163101562, -0.03802993693503463,
                0.0806126091510659, 0.07130921926705004, -0.22403618499416572,
                -0.14390600392910627, 0.4697822874053586, 0.7291320908465551,
                0.39653931948230575, 0.07785205408506236};
        case 8:
            return std::vector<double>{
                -0.00011747678400228192, 0.0006754494059985568, -0.0003917403729959771,
                -0.00487035299301066, 0.008746094047015655, 0.013981027917015516,
                -0.04408825393106472, -0.01736930100202211, 0.128747426620186,
                0.00047248457399797254, -0.2840155429624281, -0.015829105256023893,
                0.5853546836548691, 0.6756307362980128, 0.3128715909144659,
                0.05441584224308161};
        case 9:
            return std::vector<double>{
                3.9347319995026124e-05, -0.0002519631889981789, 0.00023038576399541288,
                0.0018476468829611268, -0.004281503681904723, -0.004723204757894831,
                0.022361662123515244, 0.00025094711499193845, -0.06763282905952399,
                0.030725681478322865, 0.14854074933476008, -0.09684078322087904,
                -0.29327378327258685, 0.13319738582208895, 0.6572880780366389,
                0.6048231236767786, 0.24383467463766728, 0.03807794736316728};
        case 10:
            return std::vector<double>{
                -1.326420300235487e-05, 9.358867000108985e-05, -0.0001164668549943862,
                -0.0006858566950046825, 0.00199240529499085, 0.0013953517469940798,
                -0.010733175482979604, 0.0036065535669883944, 0.03321267405893324,
                -0.02945753682194567, -0.07139414716586077, 0.09305736460380659,
                0.12736934033574265, -0.19594627437659665, -0.24984642432648865,
                0.2811723436605715, 0.6884590394525921, 0.5272011889309198,
                0.18817680007762133, 0.026670057900950818};
        default:
            return std::nullopt;
    }
}

[[nodiscard]] auto symlet_lo(int order) -> std::optional<std::vector<double>> {
    if (order == 2 || order == 3) {
        return daubechies_lo(order);
    }
    switch (order) {
        case 4:
            return std::vector<double>{
                -0.07576571478927333, -0.02963552764599851, 0.49761866763201545,
                0.8037387518059161, 0.29785779560527736, -0.09921954357684722,
                -0.012603967262037833, 0.0322231006040427};
        case 5:
            return std::vector<double>{
                0.027333068345077982, 0.029519490925774643, -0.039134249302383094,
                0.1993975339773936, 0.7234076904024206, 0.6339789634582119,
                0.01660210576452232, -0.17532808990845047, -0.021101834024758855,
                0.019538882735286728};
        case 6:
            return std::vector<double>{
                0.015404109327027373, 0.0034907120842174702, -0.11799011114819057,
                -0.048311742585633, 0.4910559419267466, 0.787641141030194,
                0.3379294217276218, -0.07263752278646252, -0.021060292512300564,
                0.04472490177066578, 0.0017677118642428036, -0.007800708325034148};
        case 7:
            return std::vector<double>{
                0.002681814568257878, -0.0010473848886829163, -0.01263630340325193,
                0.03051551316596357, 0.0678926935013727, -0.049552834937127255,
                0.017441255086855827, 0.5361019170917628, 0.767764317003164,
                0.2886296317515146, -0.14004724044296152, -0.10780823770381774,
                0.004010244871533663, 0.010268176708511255};
        case 8:
            return std::vector<double>{
                -0.0033824159510061256, -0.0005421323317911481, 0.03169508781149298,
                0.007607487324917605, -0.1432942383508097, -0.061273359067658524,
                0.4813596512583722, 0.7771857517005235, 0.3644418948353314,
                -0.05194583810770904, -0.027219029917056003, 0.049137179673607506,
                0.003808752013890615, -0.01495225833704823, -0.0003029205147213668,
                0.0018899503327594609};
        default:
            return std::nullopt;
    }
}

[[nodiscard]] auto coiflet_lo(int order) -> std::optional<std::vector<double>> {
    switch (order) {
        case 1:
            return std::vector<double>{
                -0.01565572813546454, -0.0727326195128539, 0.38486484686420286,
                0.8525720202122554, 0.3378976624578092, -0.07273261951285821};
        case 2:
            return std::vector<double>{
                -0.0007205494453645122, -0.0018232088707029932, 0.0056114348193944995,
                0.023680171946334084, -0.0594344186464569, -0.0764885990783064,
                0.41700518442169254, 0.8127236354455423, 0.3861100668211622,
                -0.06737255472196302, -0.04146493678175915, 0.016387336463522112};
        case 3:
            return std::vector<double>{
                -3.459977283621256e-05, -7.098330313814125e-05, 0.0004662169601128863,
                0.0011175187708906016, -0.0025745176887502236, -0.00900797613666158,
                0.015880544863615904, 0.03455502757306163, -0.08230192710688598,
                -0.07179982161931202, 0.42848347637761874, 0.7937772226256206,
                0.4051769024096169, -0.06112339000267287, -0.0657719112818555,
                0.023452696141836267, 0.007782596427325418, -0.003793512864491014};
        default:
            return std::nullopt;
    }
}

}  // namespace nimblecas::wavelets::detail

namespace nimblecas::wavelets {

auto make_orthogonal(std::vector<double> lo) -> FilterBank {
    std::vector<double> hi = detail::qmf(lo);
    FilterBank fb;
    fb.analysis_lo = lo;
    fb.analysis_hi = hi;
    fb.synthesis_lo = std::move(lo);  // orthogonal: synthesis == analysis (adjoint)
    fb.synthesis_hi = std::move(hi);
    return fb;
}

auto daubechies(int order) -> Result<FilterBank> {
    auto lo = detail::daubechies_lo(order);
    if (!lo) {
        return make_error<FilterBank>(MathError::not_implemented);
    }
    return make_orthogonal(std::move(*lo));
}

auto symlet(int order) -> Result<FilterBank> {
    auto lo = detail::symlet_lo(order);
    if (!lo) {
        return make_error<FilterBank>(MathError::not_implemented);
    }
    return make_orthogonal(std::move(*lo));
}

auto coiflet(int order) -> Result<FilterBank> {
    auto lo = detail::coiflet_lo(order);
    if (!lo) {
        return make_error<FilterBank>(MathError::not_implemented);
    }
    return make_orthogonal(std::move(*lo));
}

auto orthogonal_filters(Family fam, int order) -> Result<FilterBank> {
    switch (fam) {
        case Family::daubechies: return daubechies(order);
        case Family::symlet:     return symlet(order);
        case Family::coiflet:    return coiflet(order);
    }
    return make_error<FilterBank>(MathError::not_implemented);
}

auto lowpass_sum(std::span<const double> h) -> double {
    double s = 0.0;
    for (const double v : h) {
        s += v;
    }
    return s;
}

auto lowpass_alternating_moment(std::span<const double> h, int m) -> double {
    double s = 0.0;
    for (std::size_t k = 0; k < h.size(); ++k) {
        const double sign = (k % 2 == 0) ? 1.0 : -1.0;
        s += sign * detail::ipow(static_cast<double>(k), m) * h[k];
    }
    return s;
}

auto highpass_moment(std::span<const double> g, int m) -> double {
    double s = 0.0;
    for (std::size_t k = 0; k < g.size(); ++k) {
        s += detail::ipow(static_cast<double>(k), m) * g[k];
    }
    return s;
}

auto orthogonality_defect(std::span<const double> h, int m) -> double {
    double s = 0.0;
    const auto L = static_cast<std::int64_t>(h.size());
    for (std::int64_t k = 0; k < L; ++k) {
        const std::int64_t j = k + (2 * static_cast<std::int64_t>(m));
        if (j >= 0 && j < L) {
            s += h[static_cast<std::size_t>(k)] * h[static_cast<std::size_t>(j)];
        }
    }
    return s - (m == 0 ? 1.0 : 0.0);
}

}  // namespace nimblecas::wavelets
