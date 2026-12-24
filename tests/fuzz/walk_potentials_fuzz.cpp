// Fuzz tests for nimblecas.walk_potentials (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The group inverse is put into its equations, mean times come out as in nimblecas.stochastic, and the potential of the plane is the mean of its neighbours off the origin.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.matrix;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.stochastic;
import nimblecas.walk_potentials;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }

// Rows of small numbers over their sum, all of them positive.
auto random_chain(fuzz::Source& s) -> Matrix {
    const std::size_t n = 2 + s.below(2);
    std::vector<std::vector<Rational>> rows;
    for ([[maybe_unused]] const std::size_t i : std::views::iota(std::size_t{0}, n)) {
        std::vector<std::int64_t> parts;
        while (parts.size() < n) {
            parts.push_back(1 + static_cast<std::int64_t>(s.below(4)));
        }
        const std::int64_t total = std::ranges::fold_left(parts, std::int64_t{0}, std::plus{});
        rows.push_back(parts | std::views::transform([&](std::int64_t v) { return Rational::make(v, total).value_or(Rational{}); }) | std::ranges::to<std::vector>());
    }
    return Matrix::from_rows(std::move(rows)).value_or(Matrix{});
}

auto group_inverse(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Matrix p = random_chain(s);
    const auto checked = zip_results(deviation_matrix(p), stationary_distribution(p), Matrix::identity(p.rows()).subtract(p)).and_then(unpacked([&](const Matrix& d, const std::vector<Rational>& pi, const Matrix& l) {
        // X D X = X and D X D = D and X D = D X for X = 1 - P, and X D = 1 - W.
        return zip_results(l.multiply(d), d.multiply(l), Matrix::from_rows(std::vector<std::vector<Rational>>(p.rows(), pi))).and_then(unpacked([&](const Matrix& ld, const Matrix& dl, const Matrix& w) {
            return zip_results(ld.multiply(l), dl.multiply(d), Matrix::identity(p.rows()).subtract(w)).transform(unpacked([&](const Matrix& back, const Matrix& same, const Matrix& rest) { return back == l && same == d && ld == dl && ld == rest; }));
        }));
    }));
    if (checked == std::unexpected(MathError::overflow)) {
        return fuzz::skip();
    }
    return verdict(checked == true, "not the group inverse");
}

auto kemeny(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Matrix p = random_chain(s);
    // The sum over j of pi_j m(0, j), without the time 0 to 0.
    const auto direct = zip_results(mean_first_passage_times(p), stationary_distribution(p)).and_then(unpacked([](const Matrix& m, const std::vector<Rational>& pi) {
        return try_fold(std::views::enumerate(pi) | std::views::drop(1), Rational{}, [&](const Rational& sum, const auto& entry) {
            const auto& [j, share] = entry;
            return share.multiply(m.at(0, static_cast<std::size_t>(j))).and_then([&](const Rational& part) { return sum.add(part); });
        });
    }));
    const auto constant = kemeny_constant(p);
    if (direct == std::unexpected(MathError::overflow) || constant == std::unexpected(MathError::overflow)) {
        return fuzz::skip();
    }
    return zip_results(direct, constant).transform(unpacked([](const Rational& a, const Rational& b) { return verdict(a == b, "the mean time"); })).value_or(fuzz::Verdict{"no value"});
}

auto harmonic(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const std::int64_t x = static_cast<std::int64_t>(s.below(41)) - 20;
    const std::int64_t y = static_cast<std::int64_t>(s.below(41)) - 20;
    const auto part = [](const std::array<PlanePotential, 5>& a, const auto& of) {
        return std::ranges::fold_left(a | std::views::drop(1), BigRational{}, [&](const BigRational& sum, const PlanePotential& p) { return sum.add(of(p)); }).subtract(BigRational::from_int(4).multiply(of(a.front())));
    };
    return zip_results(square_walk_potential(x, y), square_walk_potential(x + 1, y), square_walk_potential(x - 1, y), square_walk_potential(x, y + 1), square_walk_potential(x, y - 1), square_walk_potential(x, y).and_then([](const PlanePotential& p) { return p.to_double(); }))
        .transform(unpacked([&](const PlanePotential& at, const PlanePotential& e, const PlanePotential& w, const PlanePotential& n, const PlanePotential& t, double value) {
            const std::array all{at, e, w, n, t};
            const BigRational rational = part(all, [](const PlanePotential& p) { return p.rational; });
            const BigRational over_pi = part(all, [](const PlanePotential& p) { return p.over_pi; });
            const double r = std::hypot(static_cast<double>(x), static_cast<double>(y));
            const double far = r == 0 ? 0 : 2 / std::numbers::pi * std::log(r) + (2 * std::numbers::egamma + std::log(8.0)) / std::numbers::pi;
            const bool origin = x == 0 && y == 0;
            return verdict(rational == BigRational::from_int(origin ? 4 : 0) && over_pi.is_zero() && std::abs(value - far) <= 0.2 / std::max(1.0, r * r), std::format("at {} {}: {} and {} far away", x, y, value, far));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto chain = [](std::int64_t a, std::int64_t b) {
        const auto part = [](std::int64_t v) { return Rational::make(v, 5).value_or(Rational{}); };
        return Matrix::from_rows({{part(5 - a), part(a)}, {part(b), part(5 - b)}}).value_or(Matrix{});
    };
    const auto parts = fuzz::integers(-1, 6);
    const auto places = fuzz::integers(-40, 40);
    return fuzz::Suite("nimblecas.walk_potentials", 40)
        .function("deviation_matrix", [=](std::int64_t a, std::int64_t b) { return deviation_matrix(chain(a, b)).and_then([](const Matrix& d) { return d.trace(); }); }, parts, parts)
        .function("kemeny_constant", [=](std::int64_t a, std::int64_t b) { return kemeny_constant(chain(a, b)); }, parts, parts)
        .function("square_walk_potential", [](std::int64_t x, std::int64_t y) { return square_walk_potential(x, y).transform([](const PlanePotential& p) { return p.over_pi; }); }, places, places)
        .function("PlanePotential::to_double", [](std::int64_t x, std::int64_t y) { return PlanePotential{BigRational::from_int(x), BigRational::from_int(y)}.to_double(); }, places, places)
        .function("cubic_return_probability", [](std::int64_t) { return cubic_return_probability(); }, places)
        .law("group_inverse", group_inverse, seeds)
        .law("kemeny", kemeny, seeds)
        .law("harmonic", harmonic, seeds)
        .run();
}
