// Fuzz tests for nimblecas.filters (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.filters;
import nimblecas.fuzz;
import nimblecas.ratpoly.rational;

using namespace nimblecas;
using namespace nimblecas::filters;

namespace {

using cd = std::complex<double>;
using CV = std::vector<cd>;
using RV = std::vector<double>;
using fuzz::Verdict;

constexpr double kPi = std::numbers::pi;

auto value() -> fuzz::Domain<double> { return fuzz::reals(-4.0, 4.0); }
auto wild() -> fuzz::Domain<double> { return fuzz::mixed(value(), fuzz::any_real(), 0.15); }
auto signal(std::size_t lo = 1, std::size_t hi = 40) -> fuzz::Domain<RV> {
    return fuzz::vectors_of(value(), lo, hi);
}
auto hostile(std::size_t hi = 16) -> fuzz::Domain<RV> {
    return fuzz::mixed(fuzz::vectors_of(value(), 1, hi), fuzz::vectors_of(fuzz::any_real(), 0, 8), 0.3);
}
auto count(std::int64_t lo, std::int64_t hi) -> fuzz::Domain<std::size_t> {
    return fuzz::mapped(fuzz::integers(lo, hi),
                        [](std::int64_t v) { return static_cast<std::size_t>(v); });
}
auto sizes(std::int64_t hi = 40) -> fuzz::Domain<std::size_t> {
    return fuzz::mixed(count(0, hi), fuzz::Arbitrary<std::size_t>::make(), 0.1);
}
auto frequency() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::reals(0.02, 0.98), wild(), 0.1);
}
auto families() -> fuzz::Domain<Family> {
    using enum Family;
    return fuzz::one_of(std::vector{butterworth, chebyshev1, chebyshev2, elliptic, bessel});
}
auto band_kinds() -> fuzz::Domain<Band> {
    using enum Band;
    return fuzz::one_of(std::vector{lowpass, highpass, bandpass, bandstop});
}

// Roots closed under conjugation, in the disc of radius `radius`.
auto roots(double radius, std::size_t most) -> fuzz::Domain<CV> {
    return {.draw = [radius, most](fuzz::Source& s) {
        CV out;
        const std::size_t n = s.below(most + 1);
        while (out.size() < n) {
            const double r = radius * std::sqrt(s.unit());
            if (out.size() + 2 <= n && s.chance(0.6)) {
                const cd z = std::polar(r, kPi * s.unit());
                out.push_back(z);
                out.push_back(std::conj(z));
            } else {
                out.emplace_back(s.chance(0.1) ? 0.0 : (s.chance(0.5) ? r : -r), 0.0);
            }
        }
        return out;
    }};
}
// Stable filters with no more zeros than poles.
auto stable_zpk(std::size_t most) -> fuzz::Domain<Zpk> {
    return {.draw = [most](fuzz::Source& s) {
        Zpk f{.zeros = roots(1.5, most).draw(s), .poles = roots(0.95, most).draw(s), .gain = 0.0};
        while (f.poles.size() < f.zeros.size()) {
            f.poles.emplace_back(0.5 * s.unit(), 0.0);
        }
        f.gain = 0.25 + 2.0 * s.unit();
        return f;
    }};
}
auto any_zpk() -> fuzz::Domain<Zpk> {
    return {.draw = [](fuzz::Source& s) {
        const auto z = fuzz::vectors_of(fuzz::complex_of(wild(), wild()), 0, 4);
        return Zpk{.zeros = s.chance(0.5) ? roots(2.0, 4).draw(s) : z.draw(s),
                   .poles = s.chance(0.5) ? roots(2.0, 5).draw(s) : z.draw(s),
                   .gain = wild().draw(s)};
    }};
}
auto any_section() -> fuzz::Domain<Section> {
    return {.draw = [](fuzz::Source& s) {
        const auto v = wild();
        return Section{v.draw(s), v.draw(s), v.draw(s), v.draw(s), v.draw(s)};
    }};
}
auto any_sections() -> fuzz::Domain<std::vector<Section>> {
    return fuzz::vectors_of(any_section(), 0, 4);
}
auto any_transfer() -> fuzz::Domain<TransferFunction> {
    return {.draw = [](fuzz::Source& s) {
        return TransferFunction{.b = hostile(7).draw(s), .a = hostile(7).draw(s)};
    }};
}
auto any_state_space() -> fuzz::Domain<StateSpace> {
    return {.draw = [](fuzz::Source& s) {
        const std::size_t n = s.below(5);
        const auto v = wild();
        StateSpace out;
        for (std::size_t i = 0; i < n; ++i) {
            RV row(s.chance(0.95) ? n : n + 1);
            std::ranges::generate(row, [&] { return v.draw(s); });
            out.a.push_back(std::move(row));
            out.b.push_back(v.draw(s));
            out.c.push_back(v.draw(s));
        }
        out.d = v.draw(s);
        return out;
    }};
}
auto any_spec() -> fuzz::Domain<IirSpec> {
    return {.draw = [](fuzz::Source& s) {
        const auto db = fuzz::mixed(fuzz::reals(0.01, 80.0), fuzz::any_real(), 0.05);
        return IirSpec{.family = families().draw(s), .band = band_kinds().draw(s),
                       .order = sizes(14).draw(s), .low = frequency().draw(s),
                       .high = frequency().draw(s), .passband_ripple_db = db.draw(s),
                       .stopband_db = db.draw(s)};
    }};
}
auto any_bank() -> fuzz::Domain<FilterBank> {
    return {.draw = [](fuzz::Source& s) {
        const double h = 1.0 / std::numbers::sqrt2;
        if (s.chance(0.6)) {
            const auto made = orthogonal_bank(RV{h, h});
            return *made;
        }
        return FilterBank{hostile(6).draw(s), hostile(6).draw(s), hostile(6).draw(s),
                          hostile(6).draw(s)};
    }};
}
auto any_states() -> fuzz::Domain<std::vector<std::array<double, 2>>> {
    return fuzz::mapped(fuzz::vectors_of(wild(), 0, 8), [](const RV& v) {
        std::vector<std::array<double, 2>> out;
        for (std::size_t i = 0; i + 1 < v.size(); i += 2) {
            out.push_back({v[i], v.at(i + 1)});
        }
        return out;
    });
}
auto rationals() -> fuzz::Domain<std::vector<Rational>> {
    const auto one = fuzz::mapped(fuzz::integers(-40, 40), [](std::int64_t k) {
        return *Rational::make(k, 1 + (k < 0 ? -k : k) % 7);
    });
    return fuzz::vectors_of(one, 0, 7);
}

template <class V>
auto largest(const V& v) -> double {
    double m = 0.0;
    for (const auto& e : v) {
        m = std::max(m, static_cast<double>(std::abs(e)));
    }
    return m;
}

template <class V>
auto near(const V& got, const V& want, double tolerance) -> Verdict {
    if (got.size() != want.size()) {
        return std::format("sizes {} and {}", got.size(), want.size());
    }
    for (std::size_t i = 0; i < got.size(); ++i) {
        if (!(std::abs(got[i] - want[i]) <= tolerance)) {
            return std::format("index {}: {} and {} differ by more than {}", i, fuzz::show(got[i]),
                               fuzz::show(want[i]), tolerance);
        }
    }
    return fuzz::pass();
}

auto grid(std::size_t n = 97) -> RV {
    RV w;
    for (std::size_t i = 0; i < n; ++i) {
        w.push_back(kPi * (static_cast<double>(i) + 0.31) / static_cast<double>(n));
    }
    return w;
}

// --- Windows ---------------------------------------------------------------------

auto windows_are_symmetric(std::size_t n, double beta, double alpha) -> Verdict {
    const std::array made{hann_window(n), hamming_window(n), blackman_window(n),
                          blackman_harris_window(n), nuttall_window(n), flat_top_window(n),
                          kaiser_window(n, beta), tukey_window(n, alpha),
                          gaussian_window(n, 0.5 + beta), chebyshev_window(n, 20.0 + 4.0 * beta)};
    for (std::size_t k = 0; k < made.size(); ++k) {
        const auto& w = made[k];
        if (!w || w->size() != n) {
            return std::format("window {} refused", k);
        }
        for (std::size_t i = 0; i < n; ++i) {
            if (std::abs((*w)[i] - w->at(n - 1 - i)) > 1e-12) {
                return std::format("window {} is not symmetric at {}", k, i);
            }
            if (!((*w)[i] <= 1.0 + 1e-8)) {
                return std::format("window {} exceeds 1 at {}", k, i);
            }
        }
    }
    return fuzz::pass();
}
// The side lobes of a Dolph-Chebyshev window stay at or below the attenuation asked for.
auto chebyshev_sidelobes(std::size_t n, double db) -> Verdict {
    const auto w = chebyshev_window(n, db);
    if (!w) {
        return "refused";
    }
    const auto response = [&](double omega) {
        cd sum{};
        for (std::size_t i = 0; i < n; ++i) {
            sum += (*w)[i] * std::polar(1.0, -omega * static_cast<double>(i));
        }
        return std::abs(sum);
    };
    // The main lobe ends where T_{n-1}(beta cos(w/2)) = 1.
    const double beta = std::cosh(std::acosh(std::pow(10.0, db / 20.0)) / static_cast<double>(n - 1));
    const double edge = 2.0 * std::acos(1.0 / beta);
    const double limit = response(0.0) * std::pow(10.0, -db / 20.0) * (1.0 + 1e-8);
    for (int i = 0; i <= 200; ++i) {
        const double omega = edge + (kPi - edge) * i / 200.0;
        if (response(omega) > limit + 1e-9 * response(0.0)) {
            return std::format("side lobe at {}", omega);
        }
    }
    return fuzz::pass();
}
auto dpss_is_orthonormal(std::size_t n, double fraction, std::size_t k) -> Verdict {
    const double nw = 0.5 + fraction * std::min(4.0, 0.5 * static_cast<double>(n) - 1.0);
    const auto s = dpss_windows(n, nw, std::min(k, n));
    if (!s) {
        return "refused";
    }
    for (std::size_t i = 0; i < s->tapers.size(); ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const double dot = std::inner_product(s->tapers[i].begin(), s->tapers[i].end(),
                                                  s->tapers[j].begin(), 0.0);
            if (std::abs(dot - (i == j ? 1.0 : 0.0)) > 1e-9) {
                return std::format("tapers {} and {} have product {}", i, j, dot);
            }
        }
        const double c = s->concentrations[i];
        if (!(c > -1e-12 && c <= 1.0 + 1e-10) || (i > 0 && c > s->concentrations.at(i - 1) + 1e-10)) {
            return std::format("concentration {} is {}", i, c);
        }
    }
    return fuzz::pass();
}

// --- IIR design ------------------------------------------------------------------

auto response_of(const Zpk& f, const RV& omega) -> Result<CV> {
    return zpk_to_sections(f).and_then([&](const auto& s) -> Result<CV> {
        const auto stable = sections_stable(s);
        if (!stable || !*stable) {
            return std::unexpected(MathError::undefined_value);
        }
        return sections_response(s, omega);
    });
}

// A filter of the estimated order meets the specification it was estimated for, and is stable.
auto estimated_order_meets_the_specification(Family family, Band band, double a, double gap,
                                             double width, double rp, double rs) -> Verdict {
    const bool pair = band == Band::bandpass || band == Band::bandstop;
    double p0 = a;
    double p1 = 0.0;
    double s0 = a + gap;
    double s1 = 0.0;
    if (band == Band::highpass) {
        s0 = a;
        p0 = a + gap;
    } else if (band == Band::bandpass) {
        s0 = a;
        p0 = a + gap;
        p1 = p0 + width;
        s1 = p1 + gap;
    } else if (band == Band::bandstop) {
        p0 = a;
        s0 = a + gap;
        s1 = s0 + width;
        p1 = s1 + gap;
    }
    const auto o = iir_order(family, band, p0, p1, s0, s1, rp, rs);
    if (!o) {
        return fuzz::skip();
    }
    const auto f = design_iir({.family = family, .band = band, .order = o->order, .low = o->low,
                               .high = o->high, .passband_ripple_db = rp, .stopband_db = rs});
    if (!f) {
        return fuzz::skip();
    }
    RV omega = grid(301);
    for (double e : {p0, s0, p1, s1}) {
        if (e > 0.0) {
            omega.push_back(kPi * e);
        }
    }
    const auto h = response_of(*f, omega);
    if (!h) {
        return std::format("order {}: the sections are unusable or unstable", o->order);
    }
    for (std::size_t i = 0; i < omega.size(); ++i) {
        const double x = omega[i] / kPi;
        const double loss = -20.0 * std::log10(std::abs((*h)[i]));
        bool pass = false;
        bool stop = false;
        switch (band) {
            case Band::lowpass: pass = x <= p0; stop = x >= s0; break;
            case Band::highpass: pass = x >= p0; stop = x <= s0; break;
            case Band::bandpass: pass = x >= p0 && x <= p1; stop = x <= s0 || x >= s1; break;
            case Band::bandstop: pass = x <= p0 || x >= p1; stop = x >= s0 && x <= s1; break;
        }
        if (pass && !(loss <= rp + 1e-5 && loss >= -1e-5)) {
            return std::format("{} passband loss {} at {} (order {})", pair ? "band" : "edge", loss, x,
                               o->order);
        }
        if (stop && !(loss >= rs - 1e-5)) {
            return std::format("stopband loss only {} at {} (order {})", loss, x, o->order);
        }
    }
    return fuzz::pass();
}
// At its edges a designed filter has exactly the loss its family defines.
auto edges_have_the_defining_loss(Family family, Band band, std::size_t order, double low,
                                  double width) -> Verdict {
    const double rp = 0.7;
    const double rs = 33.0;
    const auto f = design_iir({.family = family, .band = band, .order = order, .low = low,
                               .high = low + width, .passband_ripple_db = rp, .stopband_db = rs});
    if (!f) {
        return fuzz::skip();
    }
    const bool pair = band == Band::bandpass || band == Band::bandstop;
    RV omega{kPi * low};
    if (pair) {
        omega.push_back(kPi * (low + width));
    }
    const auto h = response_of(*f, omega);
    if (!h) {
        return "the sections are unusable or unstable";
    }
    const double half_power = 10.0 * std::log10(2.0);
    const double want = family == Family::chebyshev2                             ? rs
                        : family == Family::chebyshev1 || family == Family::elliptic ? rp
                                                                                     : half_power;
    for (const cd& v : *h) {
        const double loss = -20.0 * std::log10(std::abs(v));
        if (!(std::abs(loss - want) <= 1e-5)) {
            return std::format("loss {} instead of {}", loss, want);
        }
    }
    return fuzz::pass();
}
auto notch_and_peak(double f, double q) -> Verdict {
    const auto n = notch_filter(f, q);
    const auto p = peak_filter(f, q);
    if (!n || !p) {
        return fuzz::skip();
    }
    const std::vector<Section> ns{*n};
    const std::vector<Section> ps{*p};
    const RV omega{kPi * f, 1e-9, kPi};
    const auto hn = sections_response(ns, omega);
    const auto hp = sections_response(ps, omega);
    const auto sn = sections_stable(ns);
    if (!hn || !hp || !sn || !*sn) {
        return "unstable or no response";
    }
    if (std::abs((*hn)[0]) > 1e-9 || std::abs(std::abs((*hp)[0]) - 1.0) > 1e-9) {
        return "wrong gain at the centre";
    }
    // The two are power complementary.
    for (std::size_t i = 0; i < omega.size(); ++i) {
        if (std::abs(std::norm((*hn)[i]) + std::norm((*hp)[i]) - 1.0) > 1e-9) {
            return "notch and peak are not complementary";
        }
    }
    return fuzz::pass();
}
// Frequency transformations evaluated at s against the prototype at the transformed point.
auto transformations_substitute(Family family, std::size_t order, double centre, double width,
                                double w) -> Verdict {
    const auto f = analog_prototype(family, order, 1.0, 30.0);
    if (!f) {
        return fuzz::skip();
    }
    const auto at = [](const Zpk& g, cd s) {
        cd h{g.gain, 0.0};
        for (std::size_t i = 0; i < g.poles.size(); ++i) {
            if (i < g.zeros.size()) {
                h *= s - g.zeros[i];
            }
            h /= s - g.poles[i];
        }
        return h;
    };
    const cd s{0.0, w};
    const std::array<std::pair<Result<Zpk>, cd>, 4> cases{{
        {to_lowpass(*f, centre), s / centre},
        {to_highpass(*f, centre), centre / s},
        {to_bandpass(*f, centre, width), (s * s + centre * centre) / (width * s)},
        {to_bandstop(*f, centre, width), (width * s) / (s * s + centre * centre)},
    }};
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const auto& [g, mapped] = cases[i];
        if (!g) {
            return std::format("transformation {} refused", i);
        }
        const cd want = at(*f, mapped);
        const cd got = at(*g, s);
        if (std::abs(want) < 1e6 && !(std::abs(got - want) <= 1e-7 * (std::abs(want) + 1e-6))) {
            return std::format("transformation {}: {} and {}", i, fuzz::show(got), fuzz::show(want));
        }
    }
    // The bilinear map sends z = e^{iw} to s = 2 rate i tan(w/2).
    const auto digital = bilinear_transform(*f, centre);
    const double theta = 2.0 * std::atan(w / (2.0 * centre));
    const auto h = digital ? zpk_response(*digital, RV{theta}) : Result<CV>{std::unexpected(digital.error())};
    if (!h) {
        return "bilinear refused";
    }
    return fuzz::agree_complex((*h)[0], at(*f, s), 1e-8, std::abs(at(*f, s)) + 1e-6);
}
auto impulse_invariance_samples(const RV& numerator, double p1, double p2, double p3, double period)
    -> Verdict {
    if (std::abs(p1 - p2) < 0.05 || std::abs(p1 - p3) < 0.05 || std::abs(p2 - p3) < 0.05) {
        return fuzz::skip();
    }
    const TransferFunction analog{
        .b = numerator,
        .a = {1.0, -(p1 + p2 + p3), p1 * p2 + p1 * p3 + p2 * p3, -p1 * p2 * p3}};
    const auto digital = impulse_invariance(analog, period);
    if (!digital) {
        return "refused";
    }
    const auto at = [&](double s) {
        double v = 0.0;
        for (double c : numerator) {
            v = v * s + c;
        }
        return v;
    };
    const std::array<double, 3> p{p1, p2, p3};
    RV impulse(16, 0.0);
    impulse[0] = 1.0;
    const auto h = filter_transfer(*digital, impulse);
    if (!h) {
        return "no impulse response";
    }
    for (std::size_t n = 0; n < h->size(); ++n) {
        double want = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            double derivative = 1.0;
            for (std::size_t j = 0; j < 3; ++j) {
                if (i != j) {
                    derivative *= p[i] - p.at(j);
                }
            }
            want += period * at(p[i]) / derivative * std::exp(p[i] * period * static_cast<double>(n));
        }
        if (!(std::abs((*h)[n] - want) <= 1e-6 * (largest(numerator) + 1.0))) {
            return std::format("sample {}: {} and {}", n, (*h)[n], want);
        }
    }
    return fuzz::pass();
}

// --- Forms and stability -------------------------------------------------------

auto conversions_keep_the_response(const Zpk& f) -> Verdict {
    const RV omega = grid(17);
    const auto want = zpk_response(f, omega);
    const auto sections = zpk_to_sections(f);
    if (!want || !sections) {
        return "refused";
    }
    const double tolerance = 1e-7 * (largest(*want) + 1e-3);
    const auto through_sections = sections_response(*sections, omega);
    if (!through_sections) {
        return "no section response";
    }
    if (auto v = near(*through_sections, *want, tolerance)) {
        return v;
    }
    const auto again = sections_to_zpk(*sections);
    const auto h2 = again ? zpk_response(*again, omega) : Result<CV>{std::unexpected(again.error())};
    if (!h2) {
        return "sections to zpk refused";
    }
    if (auto v = near(*h2, *want, 1e-6 * (largest(*want) + 1e-3))) {
        return v;
    }
    const auto tf = zpk_to_transfer(f);
    if (!tf) {
        return fuzz::pass();
    }
    const double loose = 1e-5 * (largest(*want) + 1e-3);
    const auto h3 = transfer_response(*tf, omega);
    if (!h3) {
        return "no transfer response";
    }
    if (auto v = near(*h3, *want, loose)) {
        return v;
    }
    const auto ss = transfer_to_state_space(*tf);
    const auto h4 = ss ? state_space_response(*ss, omega) : Result<CV>{std::unexpected(ss.error())};
    if (!h4) {
        return "state space refused";
    }
    if (auto v = near(*h4, *want, loose)) {
        return v;
    }
    const auto back = state_space_to_transfer(*ss);
    if (back) {
        const auto h5 = transfer_response(*back, omega);
        if (!h5) {
            return "no response after state space";
        }
        if (auto v = near(*h5, *want, loose)) {
            return v;
        }
    }
    // Repeated roots make the roots of a polynomial ill determined: a refusal is allowed.
    const auto z = transfer_to_zpk(*tf);
    if (z) {
        const auto h6 = zpk_response(*z, omega);
        if (!h6) {
            return "no response of the recovered roots";
        }
        return near(*h6, *want, loose);
    }
    return fuzz::pass();
}
// The roots chosen decide stability; Jury must agree from the coefficients.
auto jury_agrees_with_the_roots(const CV& r, double scale) -> Verdict {
    CV moved = r;
    bool stable = true;
    for (cd& z : moved) {
        z *= scale;
        if (std::abs(std::abs(z) - 1.0) < 0.02) {
            return fuzz::skip();
        }
        stable = stable && std::abs(z) < 1.0;
    }
    CV c{1.0};
    for (const cd& z : moved) {
        c.push_back(0.0);
        for (std::size_t i = c.size() - 1; i > 0; --i) {
            c[i] -= z * c.at(i - 1);
        }
    }
    RV a;
    for (const cd& v : c) {
        a.push_back(v.real());
    }
    const auto got = jury_stable(a);
    if (!got) {
        return "refused";
    }
    return *got == stable ? fuzz::pass() : Verdict{std::format("said {}", *got)};
}
auto jury_exact_agrees_with_double(const std::vector<std::int64_t>& k) -> Verdict {
    // Eighths are exact as doubles.
    std::vector<Rational> exact{*Rational::make(1, 1)};
    RV a{1.0};
    for (std::int64_t v : k) {
        exact.push_back(*Rational::make(v, 8));
        a.push_back(static_cast<double>(v) / 8.0);
    }
    const auto x = jury_stable_exact(exact);
    const auto y = jury_stable(a);
    if (!x || !y) {
        return "refused";
    }
    return *x == *y ? fuzz::pass() : Verdict{"the two disagree"};
}
auto minimum_phase_keeps_the_magnitude(const Zpk& f) -> Verdict {
    const auto m = minimum_phase(f);
    if (!m) {
        return "refused";
    }
    for (const cd& z : m->zeros) {
        if (std::abs(z) > 1.0 + 1e-12) {
            return "a zero is left outside";
        }
    }
    const RV omega = grid(13);
    const auto a = zpk_response(f, omega);
    const auto b = zpk_response(*m, omega);
    if (!a || !b) {
        return "no response";
    }
    for (std::size_t i = 0; i < omega.size(); ++i) {
        if (std::abs(std::abs((*a)[i]) - std::abs((*b)[i])) > 1e-9 * (std::abs((*a)[i]) + 1e-6)) {
            return "the magnitude changed";
        }
    }
    return fuzz::pass();
}
auto lattice_matches_the_direct_forms(const RV& k, const RV& x) -> Verdict {
    const auto a = from_reflection_coefficients(k);
    if (!a) {
        return "refused";
    }
    const auto back = reflection_coefficients(*a);
    const auto stable = jury_stable(*a);
    if (!back || !stable || !*stable) {
        return "|k| < 1 must give a stable polynomial with those coefficients";
    }
    if (auto v = near(*back, k, 1e-6)) {
        return v;
    }
    const double size = largest(x) * std::pow(20.0, static_cast<double>(k.size())) + 1.0;
    const auto fir = lattice_fir(k, x);
    const auto direct = filter_transfer({.b = *a, .a = {1.0}}, x);
    if (!fir || !direct) {
        return "filtering refused";
    }
    if (auto v = near(*fir, *direct, 1e-12 * size)) {
        return v;
    }
    const auto pole = lattice_all_pole(k, *fir);
    if (!pole) {
        return "all-pole refused";
    }
    return near(*pole, x, 1e-10 * size);
}

// --- Filtering -------------------------------------------------------------------

auto filtering_continues(const Zpk& f, const RV& x, std::size_t split) -> Verdict {
    const auto s = zpk_to_sections(f);
    if (!s) {
        return "refused";
    }
    const auto whole = filter_sections(*s, x, {});
    const std::size_t cut = split % x.size();
    const std::span<const double> all{x};
    const auto first = filter_sections(*s, all.first(cut), {});
    if (!whole || !first) {
        return "filtering refused";
    }
    const auto second = filter_sections(*s, all.subspan(cut), first->state);
    if (!second) {
        return "the state was refused";
    }
    RV joined = first->output;
    joined.insert(joined.end(), second->output.begin(), second->output.end());
    const double size = largest(whole->output) + largest(x) + 1.0;
    if (auto v = near(joined, whole->output, 1e-10 * size)) {
        return v;
    }
    // Filtering is the convolution with the impulse response.
    const auto h = impulse_response(*s, x.size());
    if (!h) {
        return "no impulse response";
    }
    RV convolved(x.size(), 0.0);
    for (std::size_t n = 0; n < x.size(); ++n) {
        for (std::size_t k = 0; k <= n; ++k) {
            convolved[n] += (*h)[k] * x.at(n - k);
        }
    }
    return near(whole->output, convolved, 1e-9 * (size + largest(*h) * largest(x) * 40.0));
}
// A steady state means a unit step stays at its limit; forward-backward then keeps constants
// multiplied by the squared DC gain, and is linear.
auto steady_state_and_forward_backward(const Zpk& f, const RV& x, const RV& other) -> Verdict {
    const auto s = zpk_to_sections(f);
    if (!s) {
        return "refused";
    }
    const auto zi = steady_state(*s);
    const auto dc = sections_response(*s, RV{0.0});
    if (!zi || !dc) {
        return "no steady state";
    }
    const double g = (*dc)[0].real();
    const double size = std::abs(g) + 1.0;
    const auto step = filter_sections(*s, RV(12, 1.0), *zi);
    if (!step) {
        return "refused the state";
    }
    if (auto v = near(step->output, RV(12, g), 1e-8 * size)) {
        return v;
    }
    const auto flat = filter_forward_backward(*s, RV(x.size(), 1.0));
    if (!flat) {
        return fuzz::skip();  // shorter than the extension
    }
    if (auto v = near(*flat, RV(x.size(), g * g), 1e-7 * size * size)) {
        return v;
    }
    RV sum(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        sum[i] = x[i] + other.at(i % other.size());
    }
    RV second(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        second[i] = other.at(i % other.size());
    }
    const auto a = filter_forward_backward(*s, x);
    const auto b = filter_forward_backward(*s, second);
    const auto c = filter_forward_backward(*s, sum);
    if (!a || !b || !c) {
        return "refused";
    }
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (std::abs((*c)[i] - (*a)[i] - (*b)[i]) > 1e-7 * (largest(*a) + largest(*b) + 1.0)) {
            return "not linear";
        }
    }
    return fuzz::pass();
}
auto group_delay_is_the_slope_of_the_phase(const Zpk& f, double w) -> Verdict {
    for (const cd& z : f.zeros) {
        if (std::abs(std::abs(z) - 1.0) < 0.1) {
            return fuzz::skip();
        }
    }
    const auto s = zpk_to_sections(f);
    if (!s) {
        return "refused";
    }
    const double h = 1e-6;
    const auto d = group_delay(*s, RV{w});
    const auto r = sections_response(*s, RV{w - h, w + h});
    if (!d || !r) {
        return "no delay";
    }
    const double slope = -std::arg((*r)[1] / (*r)[0]) / (2.0 * h);
    return fuzz::agree((*d)[0], slope, 1e-4, std::abs(slope) + 1.0);
}

// --- FIR -------------------------------------------------------------------------

auto window_design_passes_its_bands(std::size_t taps, double low, double width, bool pass_zero)
    -> Verdict {
    const auto window = hamming_window(taps);
    const RV cutoffs{low, low + width};
    const auto h = fir_from_window(window ? *window : RV{}, cutoffs, pass_zero);
    if (!h) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < taps; ++i) {
        if (std::abs((*h)[i] - h->at(taps - 1 - i)) > 1e-12) {
            return "not symmetric";
        }
    }
    // Away from the transitions of a Hamming design the gain is 0 or 1 within 1 per cent.
    const double transition = 3.6 / static_cast<double>(taps);
    for (double w : grid(120)) {
        const double x = w / kPi;
        if (std::abs(x - low) < transition || std::abs(x - low - width) < transition ||
            width < 2.0 * transition || low < transition || low + width > 1.0 - transition) {
            continue;
        }
        cd sum{};
        for (std::size_t n = 0; n < taps; ++n) {
            sum += (*h)[n] * std::polar(1.0, -w * static_cast<double>(n));
        }
        const bool inside = x > low && x < low + width;
        const double want = inside != pass_zero ? 1.0 : 0.0;
        if (std::abs(std::abs(sum) - want) > 0.02) {
            return std::format("gain {} at {} instead of {}", std::abs(sum), x, want);
        }
    }
    return fuzz::pass();
}
auto amplitude(const RV& h, double w) -> double {
    const double middle = 0.5 * static_cast<double>(h.size() - 1);
    double sum = 0.0;
    for (std::size_t n = 0; n < h.size(); ++n) {
        sum += h[n] * std::cos(w * (static_cast<double>(n) - middle));
    }
    return sum;
}
// No symmetric perturbation of the least-squares taps lowers the integral of the squared error.
auto least_squares_is_a_minimum(std::size_t half, double edge, double gap, double weight,
                                std::size_t which) -> Verdict {
    const std::size_t taps = 2 * half + 1;
    const auto h = fir_least_squares(taps, RV{0.0, edge, edge + gap, 1.0}, RV{1.0, 1.0, 0.0, 0.0},
                                     RV{1.0, weight});
    if (!h) {
        return fuzz::skip();
    }
    const auto cost = [&](const RV& taps_) {
        double total = 0.0;
        const auto band = [&](double a, double b, double want, double w) {
            constexpr int n = 400;
            const double step = (b - a) * kPi / n;
            for (int i = 0; i <= n; ++i) {
                const double e = amplitude(taps_, a * kPi + step * i) - want;
                total += w * step * (i == 0 || i == n ? 1.0 : i % 2 == 1 ? 4.0 : 2.0) * e * e / 3.0;
            }
        };
        band(0.0, edge, 1.0, 1.0);
        band(edge + gap, 1.0, 0.0, weight);
        return total;
    };
    const double base = cost(*h);
    const std::size_t i = which % (half + 1);
    for (double delta : {1e-3, -1e-3}) {
        RV moved = *h;
        moved[i] += delta;
        if (i != half) {
            moved.at(taps - 1 - i) += delta;
        }
        if (cost(moved) < base - 1e-10) {
            return std::format("moving tap {} by {} lowers the error", i, delta);
        }
    }
    return fuzz::pass();
}
// The certificate holds on a fine grid, and no nearby taps beat the lower bound.
auto minimax_is_certified(std::size_t taps, double edge, double gap, double weight,
                          std::size_t which) -> Verdict {
    const RV edges{0.0, edge, edge + gap, 1.0};
    const auto f = fir_minimax(taps, edges, RV{1.0, 0.0}, RV{1.0, weight});
    if (!f) {
        return fuzz::skip();
    }
    const auto worst = [&](const RV& h) {
        double m = 0.0;
        for (int i = 0; i <= 3000; ++i) {
            const double t = i / 3000.0;
            m = std::max(m, std::abs(amplitude(h, kPi * edge * t) - 1.0));
            m = std::max(m, weight * std::abs(amplitude(h, kPi * (edge + gap + (1.0 - edge - gap) * t))));
        }
        return m;
    };
    if (worst(f->taps) > f->max_error * (1.0 + 1e-4)) {
        return std::format("error {} above the reported {}", worst(f->taps), f->max_error);
    }
    double sign = 0.0;
    for (double x : f->extrema) {
        const double e = x <= edge + 1e-12 ? 1.0 - amplitude(f->taps, kPi * x)
                                           : -weight * amplitude(f->taps, kPi * x);
        if (std::abs(e) < f->lower_bound * (1.0 - 1e-9) || (sign != 0.0 && e * sign > 0.0)) {
            return "the error does not alternate at the extrema";
        }
        sign = e;
    }
    if (f->extrema.size() < (taps + 1) / 2 + 1) {
        return "too few alternations";
    }
    RV moved = f->taps;
    const std::size_t i = which % taps;
    const std::size_t j = taps - 1 - i;
    moved[i] += 0.01 * f->max_error;
    if (i != j) {
        moved[j] += 0.01 * f->max_error;
    }
    return worst(moved) >= f->lower_bound * (1.0 - 1e-9) ? fuzz::pass()
                                                          : Verdict{"beat the lower bound"};
}
auto frequency_sampling_follows_the_gains(std::size_t half, double edge) -> Verdict {
    const std::size_t taps = 2 * half + 1;
    const auto h = fir_frequency_sampling(taps, RV{0.0, edge, edge, 1.0}, RV{1.0, 1.0, 0.0, 0.0});
    if (!h) {
        return "refused";
    }
    const double transition = 5.0 / static_cast<double>(taps);
    for (double w : grid(60)) {
        if (std::abs(w / kPi - edge) < transition) {
            continue;
        }
        const double want = w / kPi < edge ? 1.0 : 0.0;
        if (std::abs(amplitude(*h, w) - want) > 0.03) {
            return std::format("gain {} at {}", amplitude(*h, w), w / kPi);
        }
    }
    return fuzz::pass();
}
// A polynomial of the fitted degree passes through unchanged, derivatives included.
auto savitzky_golay_is_exact_on_polynomials(std::size_t half, std::size_t degree,
                                            std::size_t derivative, const RV& coefficients,
                                            std::size_t extra) -> Verdict {
    const std::size_t window = 2 * half + 1;
    if (degree >= window) {
        return fuzz::skip();
    }
    const std::size_t n = window + extra;
    const auto at = [&](double t, std::size_t d) {
        double v = 0.0;
        for (std::size_t k = d; k <= degree; ++k) {
            double term = coefficients.at(k % coefficients.size()) /
                          std::pow(static_cast<double>(n), static_cast<double>(k));
            for (std::size_t j = 0; j < d; ++j) {
                term *= static_cast<double>(k - j);
            }
            v += term * std::pow(t, static_cast<double>(k - d));
        }
        return v;
    };
    RV x;
    for (std::size_t i = 0; i < n; ++i) {
        x.push_back(at(static_cast<double>(i), 0));
    }
    const auto y = savitzky_golay(x, window, degree, derivative);
    const auto c = savitzky_golay_coefficients(window, degree, derivative);
    if (!y || !c) {
        return "refused";
    }
    RV want;
    for (std::size_t i = 0; i < n; ++i) {
        want.push_back(at(static_cast<double>(i), derivative));
    }
    const double tolerance = 1e-7 * (largest(coefficients) + 1.0) *
                             std::pow(2.0 * static_cast<double>(degree) + 1.0, static_cast<double>(derivative));
    if (auto v = near(*y, want, tolerance)) {
        return v;
    }
    double centre = 0.0;
    for (std::size_t i = 0; i < window; ++i) {
        centre += (*c)[i] * x.at(window - 1 - i);
    }
    return std::abs(centre - want.at(half)) <= tolerance ? fuzz::pass()
                                                         : Verdict{"the coefficients disagree"};
}

// --- Multirate -------------------------------------------------------------------

auto upfirdn_is_the_definition(const RV& h, const RV& x, std::size_t up, std::size_t down)
    -> Verdict {
    RV stretched((x.size() - 1) * up + 1, 0.0);
    for (std::size_t i = 0; i < x.size(); ++i) {
        stretched.at(i * up) = x[i];
    }
    RV full(stretched.size() + h.size() - 1, 0.0);
    for (std::size_t i = 0; i < stretched.size(); ++i) {
        for (std::size_t j = 0; j < h.size(); ++j) {
            full.at(i + j) += stretched[i] * h[j];
        }
    }
    RV want;
    for (std::size_t i = 0; i < full.size(); i += down) {
        want.push_back(full[i]);
    }
    const auto got = upsample_filter_downsample(h, x, up, down);
    if (!got) {
        return "refused";
    }
    if (auto v = near(*got, want, 1e-12 * (largest(h) * largest(x) * 40.0 + 1.0))) {
        return v;
    }
    const auto parts = polyphase_components(h, up);
    if (!parts) {
        return "no components";
    }
    for (std::size_t i = 0; i < h.size(); ++i) {
        if ((*parts).at(i % up).at(i / up) != h[i]) {
            return "a component is misplaced";
        }
    }
    return fuzz::pass();
}
// A slow sinusoid survives a change of rate and back.
auto resampling_returns(std::size_t up, std::size_t down, double f, double phase) -> Verdict {
    constexpr std::size_t n = 400;
    // Below the Nyquist frequency of both rates.
    const double top = 0.5 * std::min(1.0, static_cast<double>(up) / static_cast<double>(down));
    const double w = kPi * f * top;
    RV x;
    for (std::size_t i = 0; i < n; ++i) {
        x.push_back(std::sin(w * static_cast<double>(i) + phase));
    }
    const auto there = resample(x, up, down);
    if (!there) {
        return "refused";
    }
    // The filter reaches 10 max(up, down) samples of the common rate to either side.
    const std::size_t margin = 12 * std::max(up, down) / down + 4;
    for (std::size_t i = margin; i + margin < there->size(); ++i) {
        const double t = static_cast<double>(i * down) / static_cast<double>(up);
        if (std::abs((*there)[i] - std::sin(w * t + phase)) > 5e-3) {
            return std::format("sample {} of the new rate is off", i);
        }
    }
    const auto back = resample(*there, down, up);
    if (!back || back->size() < n) {
        return "no return";
    }
    for (std::size_t i = 100; i + 100 < n; ++i) {
        if (std::abs((*back)[i] - x[i]) > 1e-2) {
            return std::format("sample {} did not return", i);
        }
    }
    const auto less = decimate(x, down);
    const auto more = interpolate(x, up);
    if (!less || !more || less->size() != (n + down - 1) / down || more->size() != n * up) {
        return "decimate or interpolate has the wrong length";
    }
    for (std::size_t i = 30; i + 30 < less->size(); ++i) {
        if (w * static_cast<double>(down) < 0.6 * kPi &&
            std::abs((*less)[i] - x.at(i * down)) > 1e-2) {
            return "decimation moved a slow sinusoid";
        }
    }
    return fuzz::pass();
}

// --- Banks -----------------------------------------------------------------------

auto banks_reconstruct(double angle, double second, const RV& x) -> Verdict {
    // Every orthogonal 4-tap filter is a lattice of two rotations.
    const double c0 = std::cos(angle);
    const double s0 = std::sin(angle);
    const double c1 = std::cos(second);
    const double s1 = std::sin(second);
    const RV h{c0 * c1, s0 * c1, -s0 * s1, c0 * s1};
    const auto bank = orthogonal_bank(h);
    const auto check = bank ? check_bank(*bank) : Result<BankCheck>{std::unexpected(bank.error())};
    if (!check || check->alias > 1e-12 || check->distortion > 1e-12) {
        return "not a reconstructing bank";
    }
    const auto bands = bank_analysis(*bank, x);
    if (!bands) {
        return "analysis refused";
    }
    const auto y = bank_synthesis(*bank, *bands, x.size());
    if (!y) {
        return "synthesis refused";
    }
    return near(*y, x, 1e-11 * (largest(x) + 1.0));
}

// Mostly a usable specification, sometimes anything.
auto usual(std::vector<RV> good) -> fuzz::Domain<RV> {
    return fuzz::mixed(fuzz::one_of(std::move(good)), hostile(4), 0.2);
}

}  // namespace

namespace {

// A factor with its roots on the circle makes any polynomial unstable: z - 1, z + 1, z^2 + z + 1.
auto jury_rejects_roots_on_the_circle(const std::vector<std::int64_t>& k, std::size_t which)
    -> Verdict {
    const std::array<RV, 3> factors{{{1.0, -1.0}, {1.0, 1.0}, {1.0, 1.0, 1.0}}};
    RV a{1.0};
    for (std::int64_t v : k) {
        a.push_back(static_cast<double>(v) / 32.0);
    }
    const RV& factor = factors.at(which);
    RV product(a.size() + factor.size() - 1, 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < factor.size(); ++j) {
            product.at(i + j) += a[i] * factor[j];
        }
    }
    const auto stable = jury_stable(product);
    if (!stable) {
        return "refused";
    }
    return *stable ? Verdict{"called stable"} : fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto reals = wild();
    const auto n_window = sizes(40);
    const auto order_estimates = fuzz::reals(0.02, 0.9);
    const auto frequencies = frequency();
    const auto db = fuzz::mixed(fuzz::reals(0.01, 90.0), fuzz::any_real(), 0.05);
    const auto omega = hostile(5);
    const auto coefficients = fuzz::vectors_of(value(), 1, 6);
    const auto inner = fuzz::reals(-0.95, 0.95);
    const auto edge = fuzz::reals(0.15, 0.6);
    const auto gap = fuzz::reals(0.08, 0.3);
    const auto pole = fuzz::reals(-3.0, -0.1);

    return fuzz::Suite("fuzz: nimblecas.filters", 300)
        .function("hann_window", hann_window, n_window)
        .function("hamming_window", hamming_window, n_window)
        .function("blackman_window", blackman_window, n_window)
        .function("blackman_harris_window", blackman_harris_window, n_window)
        .function("nuttall_window", nuttall_window, n_window)
        .function("flat_top_window", flat_top_window, n_window)
        .function("kaiser_window", kaiser_window, n_window, reals)
        .function("tukey_window", tukey_window, n_window, reals)
        .function("gaussian_window", gaussian_window, n_window, reals)
        .function("chebyshev_window", chebyshev_window, n_window, db)
        .function("dpss_windows", dpss_windows, sizes(24), reals, sizes(8))
        .function("analog_prototype", analog_prototype, families(), sizes(70), db, db)
        .function("to_lowpass", to_lowpass, any_zpk(), reals)
        .function("to_highpass", to_highpass, any_zpk(), reals)
        .function("to_bandpass", to_bandpass, any_zpk(), reals, reals)
        .function("to_bandstop", to_bandstop, any_zpk(), reals, reals)
        .function("bilinear_transform", bilinear_transform, any_zpk(), reals)
        .function("impulse_invariance", impulse_invariance, any_transfer(), reals)
        .function("design_iir", design_iir, any_spec())
        .function("iir_order", iir_order, families(), band_kinds(), frequencies, frequencies,
                  frequencies, frequencies, db, db)
        .function("notch_filter", notch_filter, frequencies, fuzz::mixed(fuzz::magnitudes(-2.0, 3.0), reals, 0.2))
        .function("peak_filter", peak_filter, frequencies, fuzz::mixed(fuzz::magnitudes(-2.0, 3.0), reals, 0.2))
        .function("zpk_to_transfer", zpk_to_transfer, any_zpk())
        .function("transfer_to_zpk", transfer_to_zpk, any_transfer())
        .function("zpk_to_sections", zpk_to_sections, any_zpk())
        .function("sections_to_zpk", sections_to_zpk, any_sections())
        .function("transfer_to_state_space", transfer_to_state_space, any_transfer())
        .function("state_space_to_transfer", state_space_to_transfer, any_state_space())
        .function("sections_response", sections_response, any_sections(), omega)
        .function("zpk_response", zpk_response, any_zpk(), omega)
        .function("transfer_response", transfer_response, any_transfer(), omega)
        .function("state_space_response", state_space_response, any_state_space(), omega)
        .function("group_delay", group_delay, any_sections(), omega)
        .function("impulse_response", impulse_response, any_sections(), sizes(30))
        .function("jury_stable", jury_stable, hostile(40))
        .function("jury_stable_exact", jury_stable_exact, rationals())
        .function("sections_stable", sections_stable, any_sections())
        .function("minimum_phase", minimum_phase, any_zpk())
        .function("reflection_coefficients", reflection_coefficients, hostile(9))
        .function("from_reflection_coefficients", from_reflection_coefficients, hostile(9))
        .function("lattice_fir", lattice_fir, hostile(5), hostile(12))
        .function("lattice_all_pole", lattice_all_pole, hostile(5), hostile(12))
        .function("filter_sections", filter_sections, any_sections(), hostile(), any_states())
        .function("steady_state", steady_state, any_sections())
        .function("filter_forward_backward", filter_forward_backward, any_sections(), hostile(40))
        .function("filter_transfer", filter_transfer, any_transfer(), hostile())
        .function("fir_from_window", fir_from_window, hostile(16), hostile(3), fuzz::Arbitrary<bool>::make())
        .function("fir_frequency_sampling", fir_frequency_sampling, sizes(20),
                  usual({{0.0, 1.0}, {0.0, 0.5, 0.5, 1.0}}), usual({{1.0, 0.0}, {1.0, 1.0, 0.0, 0.0}}))
        .function("fir_least_squares", fir_least_squares, sizes(20),
                  usual({{0.0, 0.3, 0.5, 1.0}, {0.2, 0.8}}), usual({{1.0, 1.0, 0.0, 0.0}, {1.0, 0.0}}),
                  usual({{1.0, 2.0}, {1.0}}))
        .function("fir_minimax", fir_minimax, sizes(20), usual({{0.0, 0.3, 0.5, 1.0}, {0.2, 0.8}}),
                  usual({{1.0, 0.0}, {1.0}}), usual({{1.0, 2.0}, {1.0}}))
        .function("savitzky_golay_coefficients", savitzky_golay_coefficients, sizes(21), sizes(8), sizes(8))
        .function("savitzky_golay", savitzky_golay, hostile(30), sizes(11), sizes(6), sizes(6))
        .function("upsample_filter_downsample", upsample_filter_downsample, hostile(8), hostile(),
                  sizes(6), sizes(6))
        .function("polyphase_components", polyphase_components, hostile(), sizes(6))
        .function("resample", resample, hostile(), sizes(6), sizes(6))
        .function("decimate", decimate, hostile(), sizes(6))
        .function("interpolate", interpolate, hostile(), sizes(6))
        .function("orthogonal_bank", orthogonal_bank, hostile(6))
        .function("check_bank", check_bank, any_bank())
        .function("bank_analysis", bank_analysis, any_bank(), hostile())
        .function("bank_synthesis", bank_synthesis, any_bank(),
                  fuzz::mapped(fuzz::vectors_of(wild(), 0, 12), [](const RV& v) { return Subbands{v, v}; }),
                  sizes(20))
        .law("windows_are_symmetric", windows_are_symmetric, count(2, 60), fuzz::reals(0.0, 20.0),
             fuzz::reals(0.0, 1.0))
        .law("chebyshev_sidelobes", chebyshev_sidelobes, count(3, 60), fuzz::reals(10.0, 100.0))
        .law("dpss_is_orthonormal", dpss_is_orthonormal, count(4, 80), fuzz::reals(0.0, 1.0),
             count(1, 6))
        .law("estimated_order_meets_the_specification", estimated_order_meets_the_specification,
             families(), band_kinds(), fuzz::reals(0.05, 0.35), fuzz::reals(0.04, 0.15),
             fuzz::reals(0.08, 0.25), fuzz::reals(0.05, 3.0), fuzz::reals(20.0, 70.0))
        .law("edges_have_the_defining_loss", edges_have_the_defining_loss, families(), band_kinds(),
             count(1, 12), order_estimates, fuzz::reals(0.03, 0.09))
        .law("notch_and_peak", notch_and_peak, fuzz::reals(0.01, 0.99), fuzz::reals(0.6, 100.0))
        .law("transformations_substitute", transformations_substitute, families(), count(1, 8),
             fuzz::reals(0.2, 5.0), fuzz::reals(0.1, 3.0), fuzz::reals(0.05, 8.0))
        .law("impulse_invariance_samples", impulse_invariance_samples, fuzz::vectors_of(value(), 1, 3),
             pole, pole, pole, fuzz::reals(0.1, 1.0))
        .law("conversions_keep_the_response", conversions_keep_the_response, stable_zpk(6))
        .law("jury_agrees_with_the_roots", jury_agrees_with_the_roots, roots(1.0, 8),
             fuzz::reals(0.3, 1.8))
        .law("jury_rejects_roots_on_the_circle", jury_rejects_roots_on_the_circle,
             fuzz::vectors_of(fuzz::integers(-16, 16), 0, 6), count(0, 2))
        .law("jury_exact_agrees_with_double", jury_exact_agrees_with_double,
             fuzz::vectors_of(fuzz::integers(-16, 16), 0, 6))
        .law("minimum_phase_keeps_the_magnitude", minimum_phase_keeps_the_magnitude, stable_zpk(6))
        .law("lattice_matches_the_direct_forms", lattice_matches_the_direct_forms,
             fuzz::vectors_of(inner, 0, 6), signal(1, 30))
        .law("filtering_continues", filtering_continues, stable_zpk(5), signal(), count(0, 40))
        .law("steady_state_and_forward_backward", steady_state_and_forward_backward, stable_zpk(4),
             signal(20, 50), signal(1, 20))
        .law("group_delay_is_the_slope_of_the_phase", group_delay_is_the_slope_of_the_phase,
             stable_zpk(5), fuzz::reals(0.01, 3.1))
        .law("window_design_passes_its_bands", window_design_passes_its_bands, count(31, 90),
             fuzz::reals(0.15, 0.45), fuzz::reals(0.25, 0.4), fuzz::Arbitrary<bool>::make())
        .law("least_squares_is_a_minimum", least_squares_is_a_minimum, count(1, 12), edge, gap,
             fuzz::reals(0.1, 10.0), count(0, 20))
        .law("minimax_is_certified", minimax_is_certified, count(3, 34), edge, gap,
             fuzz::reals(0.1, 10.0), count(0, 40))
        .law("frequency_sampling_follows_the_gains", frequency_sampling_follows_the_gains,
             count(20, 60), fuzz::reals(0.25, 0.75))
        .law("savitzky_golay_is_exact_on_polynomials", savitzky_golay_is_exact_on_polynomials,
             count(0, 12), count(0, 6), count(0, 4), coefficients, count(0, 20))
        .law("upfirdn_is_the_definition", upfirdn_is_the_definition, signal(1, 12), signal(1, 16),
             count(1, 6), count(1, 6))
        .law("resampling_returns", resampling_returns, count(1, 7), count(1, 7),
             fuzz::reals(0.01, 0.6), fuzz::reals(-3.0, 3.0))
        .law("banks_reconstruct", banks_reconstruct, fuzz::reals(-3.2, 3.2), fuzz::reals(-3.2, 3.2),
             signal(1, 40))
        .run();
}
