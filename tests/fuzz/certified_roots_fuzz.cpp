// Fuzz tests for nimblecas.certified_roots (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Functions given by their factors, so that the zeros are known exactly: each simple zero is proved
// once, and no zero is lost.

import std;
import nimblecas.certified_roots;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.interval_arithmetic;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

// (x - r_1) .. (x - r_n) (x^2 + 1), the zeros on a grid of 1/8 with repetition.
auto product_of_factors(const std::vector<std::int64_t>& eighths) -> fuzz::Verdict {
    const auto f = [&](const EnclosedJet& x) {
        EnclosedJet value = enclose_square(x) + 1.0;
        for (const std::int64_t r : eighths) {
            value = value * (x - static_cast<double>(r) / 8.0);
        }
        return value;
    };
    const auto found = enclose_roots(f, {-5.0, 5.0}, {.width = 1e-6});
    if (!found) {
        return "refused";
    }
    std::map<std::int64_t, std::size_t> multiplicity;
    for (const std::int64_t r : eighths) {
        ++multiplicity[r];
    }
    const auto holding = [](const std::vector<RootBox>& boxes, double r) {
        return std::ranges::count_if(boxes, [r](const RootBox& b) { return b.front().contains(r); });
    };
    std::size_t simple = 0;
    for (const auto& [r, times] : multiplicity) {
        const double x = static_cast<double>(r) / 8.0;
        if (std::abs(x) > 5.0) {
            continue;
        }
        const auto proofs = holding(found->proved, x);
        simple += times == 1 ? 1 : 0;
        if (times == 1 ? proofs != 1 : proofs != 0 || holding(found->undecided, x) == 0) {
            return std::format("the zero {} of multiplicity {} is in {} proofs", x, times, proofs);
        }
    }
    return found->proved.size() == simple ? fuzz::pass() : fuzz::Verdict{"a proof without a zero"};
}
// The line y = slope x + c and the circle of radius r about 0.
auto line_and_circle(double slope, double c, double r) -> fuzz::Verdict {
    const auto system = [=](std::span<const EnclosedJet> x) {
        return std::vector{enclose_square(x[0]) + enclose_square(x[1]) - r * r, slope * x[0] + EnclosedJet{c} - x[1]};
    };
    const double discriminant = r * r * (1.0 + slope * slope) - c * c;
    if (std::abs(discriminant) < 1e-3) {
        return fuzz::skip();
    }
    const auto found = enclose_solutions(system, {{-6.0, 6.0}, {-60.0, 60.0}});
    if (!found || !found->undecided.empty()) {
        return "refused or undecided";
    }
    if (found->proved.size() != (discriminant > 0.0 ? 2 : 0)) {
        return std::format("{} solutions", found->proved.size());
    }
    for (const auto& [box, sign] : std::views::zip(found->proved, std::array{-1.0, 1.0})) {
        const double x = (-slope * c + sign * std::sqrt(discriminant)) / (1.0 + slope * slope);
        if (std::abs(box.front().middle() - x) > 1e-11 || std::abs(box.back().middle() - slope * x - c) > 1e-10) {
            return std::format("{} instead of {}", box.front().middle(), x);
        }
    }
    return fuzz::pass();
}
// frequency * x + shift = k pi, transcendental and with many zeros.
auto wave(double frequency, double shift) -> fuzz::Verdict {
    const auto found = enclose_roots([=](const EnclosedJet& x) { return enclose_sin(frequency * x + shift); }, {0.0, 3.0});
    if (!found || !found->undecided.empty()) {
        return "refused or undecided";
    }
    const double first = shift / std::numbers::pi;
    const double last = (3.0 * frequency + shift) / std::numbers::pi;
    if (std::abs(first - std::round(first)) < 1e-6 || std::abs(last - std::round(last)) < 1e-6) {
        return fuzz::skip();  // a zero at an end
    }
    const auto expected = static_cast<std::size_t>(std::floor(last) - std::floor(first));
    return found->proved.size() == expected ? fuzz::pass() : std::format("{} zeros instead of {}", found->proved.size(), expected);
}
// Zeros that are Gaussian integers, so that the coefficients are exact.
auto hold_the_zeros(const std::vector<Complex>& zeros) -> fuzz::Verdict {
    std::vector<Complex> c{1.0};
    for (const Complex z : zeros) {
        std::vector<Complex> next{0.0};
        std::ranges::copy(c, std::back_inserter(next));
        for (const auto& [n, old] : std::views::zip(next, c)) {
            n -= z * old;
        }
        c = std::move(next);
    }
    const auto discs = polynomial_root_discs(c);
    if (!discs) {
        return "refused";
    }
    std::size_t total = 0;
    for (const RootDisc& d : *discs) {
        const auto held = std::ranges::count_if(zeros, [&](Complex z) { return std::abs(z - d.centre) <= d.radius * (1.0 + 1e-14); });
        if (static_cast<std::size_t>(held) != d.count || (d.count == 1 && d.radius > 1e-6)) {
            return std::format("a disc of radius {} for {} holds {}", d.radius, d.count, held);
        }
        total += d.count;
    }
    return total == zeros.size() ? fuzz::pass() : fuzz::Verdict{"the counts do not add up to the degree"};
}
auto gaussian_integers(const std::vector<std::int64_t>& parts) -> fuzz::Verdict {
    std::vector<Complex> zeros;
    for (std::size_t i = 0; i + 1 < parts.size(); i += 2) {
        zeros.emplace_back(static_cast<double>(parts[i]), static_cast<double>(parts.at(i + 1)));
    }
    return hold_the_zeros(zeros);
}
// The approximations of a multiple zero lie on a circle around it, where a radius without the factor n is too small.
auto repeated_zeros(std::int64_t a, std::int64_t b, std::int64_t k) -> fuzz::Verdict {
    std::vector<Complex> zeros(static_cast<std::size_t>(k), Complex{static_cast<double>(b), static_cast<double>(1 - a)});
    for (int order = 1; order <= 6; ++order) {
        zeros.emplace_back(static_cast<double>(a), static_cast<double>(b));
        if (auto verdict = hold_the_zeros(zeros)) {
            return verdict;
        }
    }
    return fuzz::pass();
}
auto contract(double a, double b, double width, const std::vector<std::complex<double>>& c) -> fuzz::Verdict {
    const RootSearchOptions options{.width = width, .max_boxes = 500};
    const auto f = [=](const EnclosedJet& x) { return enclose_exp(x) - 1.0 - b * enclose_square(x); };
    const auto sound = [](const Result<EnclosedRoots>& r) {
        return !r || std::ranges::all_of(r->proved | std::views::join, &RealEnclosure::is_finite);
    };
    const auto both = enclose_solutions([&](std::span<const EnclosedJet> x) { return std::vector{f(x.back()), x.front() - x.back()}; },
                                        {{a, b}, {b, a}}, options);
    const auto discs = polynomial_root_discs(c);
    return sound(enclose_roots(f, {a, b}, options)) && sound(both) &&
                   (!discs || std::ranges::all_of(*discs, [](const RootDisc& d) { return std::isfinite(d.radius); }))
               ? fuzz::pass()
               : fuzz::Verdict{"not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::any_real;
    using fuzz::integers;
    using fuzz::reals;
    return fuzz::Suite("fuzz: nimblecas.certified_roots", 200)
        .law("enclose_roots", product_of_factors, fuzz::vectors_of(integers(-44, 44), 0, 6))
        .law("enclose_roots_wave", wave, reals(0.1, 60.0), reals(-10.0, 10.0))
        .law("enclose_solutions", line_and_circle, reals(-3.0, 3.0), reals(-6.0, 6.0), reals(0.1, 5.0))
        .law("polynomial_root_discs", gaussian_integers, fuzz::vectors_of(integers(-6, 6), 0, 12))
        .law("polynomial_root_discs of repeated zeros", repeated_zeros, integers(-4, 4), integers(-4, 4), integers(0, 3))
        .law("contract", contract, any_real(), any_real(), reals(-0.1, 1.1), fuzz::vectors_of(fuzz::complex_of(any_real(), any_real()), 0, 12))
        .excluded("enclose_roots", "laws enclose_roots, enclose_roots_wave and contract")
        .excluded("enclose_solutions", "laws enclose_solutions and contract")
        .excluded("polynomial_root_discs", "laws polynomial_root_discs and contract")
        .run();
}
