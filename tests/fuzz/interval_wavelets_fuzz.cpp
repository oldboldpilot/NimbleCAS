// Fuzz tests for nimblecas.interval_wavelets.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.fuzz;
import nimblecas.interval_wavelets;
import nimblecas.wavelet_design;
import nimblecas.wavelets.filters;

using namespace nimblecas;
using namespace nimblecas::interval_wavelets;

namespace {

using RV = std::vector<double>;
using fuzz::Verdict;
using wavelet_design::Pyramid;

// daubechies 1 .. 10, then symlet 4 .. 8.
constexpr std::int64_t kFilters = 15;
auto low_pass(std::int64_t choice) -> RV {
    return (choice < 10 ? wavelets::daubechies(static_cast<int>(choice) + 1) : wavelets::symlet(static_cast<int>(choice) - 6))
        .transform([](const wavelets::FilterBank& f) { return f.analysis_lo; })
        .value_or(RV{});
}
// Each bank is computed once.
auto banks() -> const std::vector<IntervalBank>& {
    static const std::vector<IntervalBank> all = std::ranges::to<std::vector>(
        std::views::iota(std::int64_t{0}, kFilters) | std::views::transform([](std::int64_t c) { return interval_bank(low_pass(c)).value_or(IntervalBank{}); }));
    return all;
}
auto bank_of(std::int64_t choice) -> const IntervalBank& { return banks().at(static_cast<std::size_t>(choice)); }
auto norm(std::span<const double> v) -> double { return std::sqrt(std::transform_reduce(v.begin(), v.end(), v.begin(), 0.0)); }
auto flat(const Pyramid& p) -> RV {
    RV out = p.approx;
    std::ranges::for_each(p.details, [&out](const RV& d) { out.append_range(d); });
    return out;
}
auto near(const RV& got, const RV& want, double tolerance, std::string_view what) -> Verdict {
    if (got.size() != want.size()) {
        return std::format("{}: sizes {} and {}", what, got.size(), want.size());
    }
    for (std::size_t i = 0; i < got.size(); ++i) {
        if (!(std::abs(got[i] - want[i]) <= tolerance)) {
            return std::format("{}: index {}: {} and {} differ by more than {}", what, i, got[i], want[i], tolerance);
        }
    }
    return fuzz::pass();
}
// A signal of 4N + 2 `extra` numbers, times 2^(levels - 1).
auto signal(const IntervalBank& bank, std::int64_t extra, std::int64_t levels, std::uint64_t seed) -> RV {
    fuzz::Source source(seed);
    RV x((4 * bank.moments + 2 * static_cast<std::size_t>(extra)) << static_cast<std::size_t>(levels - 1));
    std::ranges::generate(x, [&source] { return 8.0 * source.unit() - 4.0; });
    return x;
}

// The orthogonal transform keeps inner products, and the inverse gives the signal back; so does the pair with samples,
// up to the condition of the change of the ends.
auto inverse_and_energy(std::int64_t choice, std::int64_t extra, std::int64_t levels, std::uint64_t seed) -> Verdict {
    const IntervalBank& bank = bank_of(choice);
    const RV x = signal(bank, extra, levels, seed);
    const RV y = signal(bank, extra, levels, seed + 1);
    const auto level = static_cast<std::size_t>(levels);
    const auto px = interval_decompose(x, bank, level, EndValues::coefficients);
    const auto py = interval_decompose(y, bank, level, EndValues::coefficients);
    const auto ps = interval_decompose(x, bank, level, EndValues::samples);
    if (!px || !py || !ps) {
        return "refused";
    }
    const RV u = flat(*px);
    const RV v = flat(*py);
    const double size = 1e-13 * norm(x) * norm(y);
    const double before = std::transform_reduce(x.begin(), x.end(), y.begin(), 0.0);
    const double after = std::transform_reduce(u.begin(), u.end(), v.begin(), 0.0);
    if (u.size() != x.size() || !(std::abs(before - after) <= size)) {
        return std::format("{} numbers with the inner product {} from {} with {}", u.size(), after, x.size(), before);
    }
    if (auto bad = near(interval_reconstruct(*px, bank, EndValues::coefficients).value_or(RV{}), x, 1e-13 * norm(x), "the inverse")) {
        return bad;
    }
    const auto condition = [](const EdgeFilters& e) { return e.from_samples.frobenius() * e.to_samples.frobenius(); };
    return near(interval_reconstruct(*ps, bank, EndValues::samples).value_or(RV{}), x, 1e-13 * norm(x) * (condition(bank.left) + condition(bank.right)), "the inverse with samples");
}

// For samples of a polynomial p of degree < N all details are 0, and the approximation, as samples, continues the
// polynomial that the interior filter makes of p on the whole line.
auto polynomials_up_to_the_ends(std::int64_t choice, std::int64_t extra, const RV& drawn) -> Verdict {
    const IntervalBank& bank = bank_of(choice);
    const std::size_t half = 2 * bank.moments + static_cast<std::size_t>(extra);
    const RV coefficients(drawn.begin(), drawn.begin() + static_cast<std::ptrdiff_t>(std::min(drawn.size(), bank.moments)));
    const auto value = [&](double position) {
        const double z = (position - static_cast<double>(half)) / static_cast<double>(half);
        return std::ranges::fold_left(coefficients, 0.0, [z](double sum, double c) { return sum * z + c; });
    };
    RV x(2 * half);
    std::ranges::generate(x, [&, i = 0.0] mutable { return value(i++); });
    RV want(half);
    std::ranges::generate(want, [&, k = 0.0] mutable {
        const double sum = std::ranges::fold_left(bank.low, 0.0, [&, i = 2 * k++ + 1 - static_cast<double>(bank.moments)](double s, double tap) mutable { return s + tap * value(i++); });
        return sum;
    });
    const auto p = interval_decompose(x, bank, 1, EndValues::samples);
    if (!p) {
        return "refused";
    }
    const double error = 1e-14 * (1.0 + norm(coefficients)) * static_cast<double>(half);
    const double ends = 1.0 + bank.left.from_samples.frobenius() + bank.right.from_samples.frobenius();
    if (auto bad = near(p->details.front(), RV(half), error * ends, "a detail")) {
        return bad;
    }
    RV back = p->approx;
    const auto to_samples = [&](const RealMatrix& by, auto end) {
        const RealMatrix changed = by.times(RealMatrix(bank.moments, 1, std::ranges::to<RV>(end)));
        std::ranges::copy(changed.entries(), end.begin());
    };
    to_samples(bank.left.to_samples, std::span{back}.first(bank.moments));
    to_samples(bank.right.to_samples, std::span{back}.last(bank.moments) | std::views::reverse);
    return near(back, want, error * ends * (1.0 + bank.left.to_samples.frobenius() + bank.right.to_samples.frobenius()), "the approximation");
}

// The bank of the reversed filter transforms the reversed signal: approximations are reversed, details are reversed
// and change the sign.
auto mirrored(std::int64_t choice, std::int64_t extra, std::uint64_t seed) -> Verdict {
    const IntervalBank& bank = bank_of(choice);
    const RV low(bank.low.rbegin(), bank.low.rend());
    const RV x = signal(bank, extra, 1, seed);
    const RV y(x.rbegin(), x.rend());
    const auto other = interval_bank(low).and_then([&y](const IntervalBank& b) { return interval_decompose(y, b, 1, EndValues::samples); });
    const auto p = interval_decompose(x, bank, 1, EndValues::samples);
    if (!p || !other) {
        return "refused";
    }
    const double size = 1e-13 * norm(x) * (1.0 + bank.left.from_samples.frobenius() + bank.right.from_samples.frobenius());
    if (auto bad = near(RV(other->approx.rbegin(), other->approx.rend()), p->approx, size, "the approximation")) {
        return bad;
    }
    RV detail(other->details.front().rbegin(), other->details.front().rend());
    std::ranges::for_each(detail, [](double& d) { d = -d; });
    return near(detail, p->details.front(), size, "the details");
}

// Rounded taps give the same bank, other taps give an error or a filter close to them.
auto rounded_taps(std::int64_t choice, std::uint64_t seed, double size) -> Verdict {
    fuzz::Source source(seed);
    RV low = low_pass(choice);
    std::ranges::for_each(low, [&](double& x) { x += size * (source.unit() - 0.5); });
    const auto bank = interval_bank(low);
    if (!bank) {
        // The largest change allowed is 1e-8; the correction of an error can be larger than the error.
        return size < 1e-12 ? Verdict{"refused"} : fuzz::pass();
    }
    return near(bank->low, low, 1.1e-8, "the taps");
}

auto any_arguments(const RV& low, std::int64_t choice, const RV& x, std::size_t levels, const std::vector<RV>& details, const RV& approx,
                   std::vector<std::size_t> lengths, std::uint64_t damage) -> Verdict {
    if (interval_bank(low) && low.size() != 2) {
        return "a filter from nothing";
    }
    IntervalBank bank = bank_of(choice);
    if (damage % 8 == 0) {
        bank.left.low = RealMatrix(static_cast<std::size_t>(damage / 8 % 3), 2);
    } else if (damage % 8 == 1) {
        bank.moments = levels;
    } else if (damage % 8 == 2) {
        bank.high.resize(static_cast<std::size_t>(damage / 8 % 4));
    }
    const std::size_t most = interval_levels(x.size(), bank.moments);
    for (const EndValues ends : {EndValues::samples, EndValues::coefficients}) {
        const auto p = interval_decompose(x, bank, levels, ends);
        if (p && (levels == 0 || levels > most || p->details.size() != levels || flat(*p).size() != x.size())) {
            return "a transform that does not exist";
        }
        const auto back = interval_reconstruct({.details = details, .approx = approx, .lengths = lengths}, bank, ends);
        if (back && back->size() != approx.size() << details.size()) {
            return "a signal of another length";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto choice = fuzz::integers(0, kFilters - 1);
    const auto seed = fuzz::Arbitrary<std::uint64_t>::make();
    const auto wild = fuzz::vectors_of(fuzz::mixed(fuzz::reals(-1.0, 1.0), fuzz::any_real(), 0.05), 0, 24);
    const auto count = fuzz::mapped(fuzz::integers(0, 5), [](std::int64_t v) { return static_cast<std::size_t>(v); });
    return fuzz::Suite("fuzz: nimblecas.interval_wavelets", 300)
        .law("interval_reconstruct: inverse and energy", inverse_and_energy, choice, fuzz::integers(0, 9), fuzz::integers(1, 4), seed)
        .law("interval_decompose: polynomials up to the ends", polynomials_up_to_the_ends, choice, fuzz::integers(0, 9), fuzz::vectors_of(fuzz::reals(-3.0, 3.0), 1, 10))
        .law("interval_decompose: mirrored", mirrored, choice, fuzz::integers(0, 9), seed)
        .law("interval_bank: rounded taps", rounded_taps, choice, seed, fuzz::magnitudes(-16.0, -2.0))
        .law("interval_levels: any arguments", any_arguments, wild, choice, wild, count, fuzz::vectors_of(wild, 0, 3), wild, fuzz::vectors_of(count, 0, 3), seed)
        .run();
}
