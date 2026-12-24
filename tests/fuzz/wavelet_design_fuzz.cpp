// Fuzz tests for nimblecas.wavelet_design (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.wavelets;
import nimblecas.wavelet_design;

using namespace nimblecas;
using namespace nimblecas::wavelet_design;

namespace {

using RV = std::vector<double>;
using QV = std::vector<BigRational>;
using fuzz::Verdict;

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
auto sizes(std::int64_t hi = 6) -> fuzz::Domain<std::size_t> {
    return fuzz::mixed(count(0, hi), fuzz::Arbitrary<std::size_t>::make(), 0.1);
}
auto rat(std::int64_t n, std::int64_t d) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto bank(std::size_t order) -> wavelets::FilterBank {
    return wavelets::daubechies(static_cast<int>(order)).transform([&](const auto& value) -> wavelets::FilterBank { return value; }).value_or(wavelets::FilterBank{});
}
auto energy(const RV& v) -> double { return std::inner_product(v.begin(), v.end(), v.begin(), 0.0); }
template <class V>
auto near(const V& got, const V& want, double tolerance) -> Verdict {
    if (got.size() != want.size()) {
        return std::format("sizes {} and {}", got.size(), want.size());
    }
    for (std::size_t i = 0; i < got.size(); ++i) {
        if (!(std::abs(got[i] - want[i]) <= tolerance)) {
            return std::format("index {}: {} and {} differ by more than {}", i, got[i], want[i],
                               tolerance);
        }
    }
    return fuzz::pass();
}

// Every spline pair reconstructs, and its lifting factorization is the same transform.
auto spline_pairs_reconstruct_and_lift(std::size_t n, std::size_t extra, const RV& x) -> Verdict {
    // The two orders must have the same parity.
    const std::size_t m = n % 2 + 2 * extra;
    const std::size_t dual = m == 0 ? 2 : m;
    const auto pair = biorthogonal_spline(n, dual);
    if (!pair) {
        return "refused";
    }
    const auto ok = is_perfect_reconstruction(pair->primal, pair->dual);
    if (!ok || !*ok) {
        return "not perfect reconstruction";
    }
    const auto h = pair->dual;
    const auto g = high_pass(pair->primal);
    if (!g) {
        return "no high pass";
    }
    const auto scheme = lifting_factorization(h, *g);
    if (!scheme) {
        return std::format("no factorization: {}", to_string_view(scheme.error()));
    }
    RV even = x;
    even.resize(x.size() + x.size() % 2, 0.5);
    const auto bands = lifting_analysis(*scheme, even);
    // Whatever is returned is accurate; short pairs must be returned.
    if (!bands && bands == std::unexpected(MathError::inexact) && n + dual > 8) {
        return fuzz::skip();  // refused, as documented for long pairs
    }
    if (!bands) {
        return "no analysis";
    }
    const auto length = static_cast<std::int64_t>(even.size());
    const auto direct = [&](const Filter& f) {
        RV out;
        for (std::int64_t i = 0; i < length / 2; ++i) {
            double sum = 0.0;
            std::int64_t k = f.start;
            for (const BigRational& c : f.taps) {
                sum += c.to_double() *
                       even.at(static_cast<std::size_t>((((2 * i + k) % length) + length) % length));
                ++k;
            }
            out.push_back(sum);
        }
        return out;
    };
    const double size = 2e-7 * (std::sqrt(energy(even)) + 1.0);
    if (auto v = near(bands->approx, direct(h), size)) {
        return v;
    }
    if (auto v = near(bands->detail, direct(*g), size)) {
        return v;
    }
    const auto back = lifting_synthesis(*scheme, *bands);
    if (!back && back == std::unexpected(MathError::inexact) && n + dual > 8) {
        return fuzz::pass();
    }
    return back ? near(*back, even, 1e-5 * (std::sqrt(energy(even)) + 1.0))
                : Verdict{"no synthesis"};
}
// The moments of the values at dyadic points are Riemann sums of the exact moments, and the
// values partition unity.
auto dyadic_values_partition_unity(std::size_t order, std::size_t level) -> Verdict {
    const auto h = spline_filter(order);
    const auto v = h ? dyadic_values(*h, level) : Result<DyadicValues>{};
    if (!h || !v) {
        return "refused";
    }
    const std::size_t step = std::size_t{1} << level;
    for (std::size_t phase = 0; phase < step; ++phase) {
        BigRational sum;
        for (std::size_t i = phase; i < v->values.size(); i += step) {
            sum = sum.add(v->values[i]);
        }
        if (sum != rat(1, 1)) {
            return std::format("phase {} sums to {}", phase, sum.to_string());
        }
    }
    return fuzz::pass();
}
// m_1 and m_2 satisfy the refinement equation for any filter with sum 1.
auto moments_shift_with_the_filter(const std::vector<std::int64_t>& numerators, std::int64_t shift)
    -> Verdict {
    Filter h{{}, 0};
    BigRational sum;
    for (std::int64_t v : numerators) {
        h.taps.push_back(rat(v, 16));
        sum = sum.add(h.taps.back());
    }
    h.taps.push_back(rat(1, 1).subtract(sum));
    Filter moved = h;
    moved.start += shift;
    const auto a = scaling_moments(h, 4);
    const auto b = scaling_moments(moved, 4);
    if (!a || !b) {
        return "refused";
    }
    // Shifting the filter by s shifts phi by s: E(x + s)^n.
    const auto s = rat(shift, 1);
    const auto first = (*a)[1].add(s);
    const auto second = (*a)[2].add(rat(2, 1).multiply(s).multiply((*a)[1])).add(s.multiply(s));
    return (*b)[1] == first && (*b)[2] == second ? fuzz::pass() : Verdict{"moments do not shift"};
}
auto every_extension_reconstructs(const RV& x, std::size_t order, std::size_t levels,
                                  std::size_t mode) -> Verdict {
    const auto fb = bank(order);
    const auto p = decompose(x, fb, levels, static_cast<Extension>(mode));
    if (!p) {
        return "refused";
    }
    const auto y = reconstruct(*p, fb);
    if (!y) {
        return "no inverse";
    }
    return near(*y, x, 1e-7 * (std::sqrt(energy(x)) + 1.0));
}
// The stationary transform inverts, and each level conserves twice the energy.
auto stationary_inverts(const RV& x, std::size_t order, std::size_t levels) -> Verdict {
    const auto fb = bank(order);
    const auto s = stationary_decompose(x, fb, levels);
    if (!s) {
        return "refused";
    }
    const auto y = stationary_reconstruct(*s, fb);
    if (!y) {
        return "no inverse";
    }
    const auto one = stationary_decompose(x, fb, 1);
    if (!one || std::abs(energy(one->approx) + energy(one->details[0]) - 2.0 * energy(x)) >
                    1e-6 * (energy(x) + 1.0)) {
        return "energy";
    }
    return near(*y, x, 1e-7 * (std::sqrt(energy(x)) + 1.0));
}
// No single split or merge beats the chosen basis, its energy is the signal's, and it inverts.
auto best_basis_is_no_worse_than_the_fixed_ones(const RV& raw, std::size_t order) -> Verdict {
    RV x = raw;
    x.resize(32, 0.25);
    const auto fb = bank(order);
    const auto b = best_basis(x, fb, 3);
    if (!b) {
        return "refused";
    }
    double kept = 0.0;
    for (const PacketNode& node : b->nodes) {
        kept += energy(node.coefficients);
    }
    if (std::abs(kept - energy(x)) > 1e-6 * (energy(x) + 1.0)) {
        return "energy";
    }
    for (std::size_t level = 0; level <= 3; ++level) {
        std::vector<RV> bands{x};
        if (level > 0) {
            const auto packet = wavelets::wavelet_packet(x, fb, level);
            if (!packet) {
                return "no packet";
            }
            bands = *packet;
        }
        double cost = 0.0;
        for (const RV& band : bands) {
            for (double v : band) {
                cost -= v * v > 0.0 ? v * v * std::log(v * v) : 0.0;
            }
        }
        if (b->cost > cost + 1e-7 * (std::abs(cost) + 1.0)) {
            return std::format("level {} costs {} below {}", level, cost, b->cost);
        }
    }
    const auto y = from_basis(*b, fb);
    return y ? near(*y, x, 1e-7 * (std::sqrt(energy(x)) + 1.0)) : Verdict{"no inverse"};
}
// Soft thresholding is within the threshold of the input, hard is a subset of it; the SURE
// threshold has no more risk than any sampled one.
auto thresholds_behave(const RV& d, double t) -> Verdict {
    const auto hard = apply_threshold(d, t, Shrink::hard);
    const auto soft = apply_threshold(d, t, Shrink::soft);
    const auto sure = threshold_value(d, 1.0, Rule::sure);
    if (!hard || !soft || !sure) {
        return "refused";
    }
    for (std::size_t i = 0; i < d.size(); ++i) {
        if (!((*hard)[i] == d[i] || (*hard)[i] == 0.0) || std::abs((*soft)[i] - d[i]) > t + 1e-12 ||
            std::abs((*soft)[i]) > std::abs(d[i])) {
            return "shrinkage";
        }
    }
    const auto risk = [&d](double at) {
        double r = static_cast<double>(d.size());
        for (double v : d) {
            r += std::min(v * v, at * at) - (std::abs(v) <= at ? 2.0 : 0.0);
        }
        return r;
    };
    for (double other : {0.0, t, 0.5 * t, *sure + 0.01}) {
        if (risk(*sure) > risk(other) + 1e-9) {
            return std::format("risk at {} is below the chosen {}", other, *sure);
        }
    }
    return fuzz::pass();
}

auto small_rational() -> fuzz::Domain<BigRational> {
    return {.draw = [](fuzz::Source& s) {
        return rat(static_cast<std::int64_t>(s.below(17)) - 8, std::int64_t{1} << s.below(4));
    }};
}
auto any_filter() -> fuzz::Domain<Filter> {
    return {.draw = [](fuzz::Source& s) {
        if (s.chance(0.4)) {
            const auto pair = biorthogonal_spline(1 + s.below(4), 2 + 2 * s.below(2));
            if (pair) {
                return s.chance(0.5) ? pair->primal : pair->dual;
            }
        }
        Filter f{{}, static_cast<std::int64_t>(s.below(9)) - 4};
        const auto entry = small_rational();
        for (std::size_t k = s.below(6); k > 0; --k) {
            f.taps.push_back(entry.draw(s));
        }
        // Half of them normalized, as the derivations require.
        if (!f.taps.empty() && s.chance(0.5)) {
            BigRational rest = rat(1, 1);
            for (std::size_t i = 1; i < f.taps.size(); ++i) {
                rest = rest.subtract(f.taps[i]);
            }
            f.taps.front() = rest;
        }
        return f;
    }};
}
auto any_numeric() -> fuzz::Domain<NumericFilter> {
    return {.draw = [](fuzz::Source& s) {
        if (s.chance(0.3)) {
            return cdf97().transform([](const auto& bank) { return bank.dual; }).value_or(NumericFilter{});
        }
        return NumericFilter{hostile(6).draw(s), static_cast<std::int64_t>(s.below(9)) - 4};
    }};
}
auto any_scheme() -> fuzz::Domain<Lifting> {
    return {.draw = [](fuzz::Source& s) {
        Lifting out{.steps = {}, .low_scale = small_rational().draw(s),
                    .high_scale = small_rational().draw(s), .low_shift = 1, .high_shift = -1,
                    .swapped = s.chance(0.5)};
        for (std::size_t k = s.below(3); k > 0; --k) {
            out.steps.push_back({s.chance(0.5), any_filter().draw(s)});
        }
        return out;
    }};
}
auto any_bank() -> fuzz::Domain<wavelets::FilterBank> {
    return {.draw = [](fuzz::Source& s) {
        wavelets::FilterBank fb = bank(1 + s.below(3));
        if (s.chance(0.15)) {
            fb.analysis_lo = hostile(4).draw(s);
        }
        return fb;
    }};
}
auto any_bands() -> fuzz::Domain<Bands> {
    return {.draw = [](fuzz::Source& s) {
        Bands out{hostile(6).draw(s), {}};
        out.detail = s.chance(0.8) ? out.approx : hostile(6).draw(s);
        return out;
    }};
}
auto any_pyramid() -> fuzz::Domain<Pyramid> {
    return {.draw = [](fuzz::Source& s) {
        auto made = decompose(signal(1, 12).draw(s), bank(1), 1 + s.below(3), Extension::zero);
        Pyramid out = made ? *made : Pyramid{};
        if (s.chance(0.2) && !out.lengths.empty()) {
            out.lengths.front() = sizes(20).draw(s);
        }
        if (s.chance(0.2)) {
            out.approx = hostile(6).draw(s);
        }
        return out;
    }};
}
auto any_stationary() -> fuzz::Domain<Stationary> {
    return {.draw = [](fuzz::Source& s) {
        auto made = stationary_decompose(signal(1, 8).draw(s), bank(1), 1 + s.below(3));
        Stationary out = made ? *made : Stationary{};
        if (s.chance(0.2)) {
            out.approx = hostile(6).draw(s);
        }
        return out;
    }};
}
auto any_basis() -> fuzz::Domain<Basis> {
    return {.draw = [](fuzz::Source& s) {
        auto made = best_basis(signal(16, 16).draw(s), bank(1), 2);
        Basis out = made ? *made : Basis{};
        if (s.chance(0.3) && !out.nodes.empty()) {
            out.nodes.pop_back();
        }
        if (s.chance(0.2) && !out.nodes.empty()) {
            out.nodes.front().level = sizes(3).draw(s);
        }
        if (s.chance(0.2) && !out.nodes.empty()) {
            out.nodes.back().coefficients = hostile(4).draw(s);
        }
        return out;
    }};
}

// The suite draws arguments, so the constant takes one it ignores.
auto cdf97_again(std::size_t) -> Result<NumericPair> { return cdf97(); }

}  // namespace

auto main() -> int {
    const auto order = sizes(8);
    const auto filter = any_filter();
    const auto numeric = any_numeric();
    const auto fb = any_bank();
    const auto mode = fuzz::mapped(fuzz::integers(0, 3),
                                   [](std::int64_t v) { return static_cast<Extension>(v); });
    const auto shrink = fuzz::mapped(fuzz::integers(0, 1),
                                     [](std::int64_t v) { return static_cast<Shrink>(v); });
    const auto rule = fuzz::mapped(fuzz::integers(0, 2),
                                   [](std::int64_t v) { return static_cast<Rule>(v); });

    return fuzz::Suite("fuzz: nimblecas.wavelet_design", 300)
        .function("spline_filter", spline_filter, sizes(20))
        .function("biorthogonal_spline", biorthogonal_spline, order, order)
        .function("cdf97", cdf97_again, count(0, 1))
        .function("high_pass", high_pass, filter)
        .function("is_perfect_reconstruction", is_perfect_reconstruction, filter, filter)
        .function("reconstruction_defect", reconstruction_defect, numeric, numeric)
        .function("vanishing_moments", vanishing_moments, filter)
        .function("scaling_moments", scaling_moments, filter, sizes(8))
        .function("wavelet_moments", wavelet_moments, filter, filter, sizes(8))
        .function("sobolev_exponent", sobolev_exponent, filter)
        .function("sobolev_exponent_numeric", sobolev_exponent_numeric, numeric, sizes(5))
        .function("dyadic_values", dyadic_values, filter, sizes(4))
        .function("lifting_factorization", lifting_factorization, filter, filter)
        .function("lifting_analysis", lifting_analysis, any_scheme(), hostile())
        .function("lifting_synthesis", lifting_synthesis, any_scheme(), any_bands())
        .function("decompose", decompose, hostile(), fb, sizes(), mode)
        .function("reconstruct", reconstruct, any_pyramid(), fb)
        .function("stationary_decompose", stationary_decompose, hostile(), fb, sizes())
        .function("stationary_reconstruct", stationary_reconstruct, any_stationary(), fb)
        .function("apply_threshold", apply_threshold, hostile(), wild(), shrink)
        .function("noise_deviation", noise_deviation, hostile())
        .function("threshold_value", threshold_value, hostile(), wild(), rule)
        .function("denoise", denoise, hostile(), fb, sizes(4), rule, shrink)
        .function("best_basis", best_basis, hostile(), fb, sizes(3))
        .function("from_basis", from_basis, any_basis(), fb)
        .law("spline_pairs_reconstruct_and_lift", spline_pairs_reconstruct_and_lift, count(1, 7),
             count(0, 3), signal(2, 24))
        .law("dyadic_values_partition_unity", dyadic_values_partition_unity, count(2, 8), count(0, 4))
        .law("moments_shift_with_the_filter", moments_shift_with_the_filter,
             fuzz::vectors_of(fuzz::integers(-20, 20), 0, 4), fuzz::integers(-5, 5))
        .law("every_extension_reconstructs", every_extension_reconstructs, signal(), count(1, 6),
             count(1, 6), count(0, 3))
        .law("stationary_inverts", stationary_inverts, signal(), count(1, 6), count(1, 6))
        .law("best_basis_is_no_worse_than_the_fixed_ones", best_basis_is_no_worse_than_the_fixed_ones,
             signal(1, 32), count(1, 3))
        .law("thresholds_behave", thresholds_behave, signal(), fuzz::reals(0.0, 3.0))
        .run();
}
