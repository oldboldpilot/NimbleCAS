// Fuzz tests for nimblecas.analytic_continuation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.complex_expressions;
import nimblecas.contour_integrals;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.analytic_continuation;

using namespace nimblecas;
using std::numbers::pi;

namespace {

using C = std::complex<double>;
using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
const Expr kZ = Expr::symbol("z");
const Expr kW = Expr::symbol("w");
auto fn(std::string name, const Expr& a) -> Expr { return Expr::apply(std::move(name), {a}); }
auto points() -> fuzz::Domain<C> { return fuzz::complex_of(fuzz::reals(-3.0, 3.0), fuzz::reals(-3.0, 3.0)); }

// exp(ln f), sqrt(f)^2 and tan(atan f), sin(asin f) stay f along every path that avoids the branch points.
auto inverses(const std::vector<C>& corners, std::int64_t shift, std::int64_t which) -> Verdict {
    const auto path = Contour::polygon(corners);
    if (!path) {
        return fuzz::skip();
    }
    const Expr u = Expr::sum({Expr::power(kZ, num(2)), num(shift)});
    static const std::array<std::pair<std::string, std::string>, 6> pairs{{{"exp", "ln"}, {"tan", "atan"}, {"sin", "asin"}, {"cos", "acos"}, {"sinh", "asinh"}, {"tanh", "atanh"}}};
    const auto& [outer, inner] = pairs.at(static_cast<std::size_t>(which));
    const auto one = continue_along(fn(inner, u), "z", *path);
    const auto back = continue_along(fn(outer, fn(inner, u)), "z", *path);
    if (!one || !back) {
        return fuzz::skip();
    }
    const auto direct = eval_complex(fn(inner, u), {{"z", corners.front()}});
    // On a cut the two may take different sides.
    const C at = corners.front() * corners.front() + static_cast<double>(shift);
    const bool on_cut = std::abs(at.real()) < 1e-9 || std::abs(at.imag()) < 1e-9;
    if (!on_cut && direct && std::abs(one->start - *direct) > 1e-7 * (1 + std::abs(*direct))) {
        return inner + " does not start at its principal value";
    }
    return std::abs(back->start - back->end) <= 1e-6 * (1 + std::abs(back->start)) ? fuzz::pass() : Verdict{inner + " is not continued as an inverse"};
}
// The change of ln p along a loop is 2 pi i times the winding number, and minus the sum of the jumps of
// the principal value.
auto logarithm_law(const std::vector<C>& corners, const std::vector<C>& zeros) -> Verdict {
    const auto path = Contour::polygon(corners);
    std::vector<Expr> factors;
    int turns = 0;
    bool close = false;  // a zero near the path, which may be refused
    for (const C c : zeros) {
        const C rounded{std::round(c.real()), std::round(c.imag())};
        factors.push_back(Expr::sum({kZ, num(-std::lround(rounded.real())), Expr::product({num(-std::lround(rounded.imag())), Expr::symbol("i")})}));
        const auto n = path.and_then([&](const Contour& p) { return winding_about(p, rounded); });
        if (!n) {
            return fuzz::skip();
        }
        turns += *n;
        for (const Contour::Piece& piece : path->pieces()) {
            for (int k = 0; k <= 200; ++k) {
                close = close || std::abs(piece.at(k / 200.0) - rounded) < 0.05;
            }
        }
    }
    const Expr f = fn("ln", Expr::product(factors));
    const auto end = continue_along(f, "z", *path);
    if (!end) {
        return close ? fuzz::skip() : Verdict{"refused"};
    }
    if (std::abs(end->end - end->start - C{0.0, 2 * pi * turns}) > 1e-8) {
        return "not the winding number";
    }
    if (close) {
        return fuzz::pass();  // the jumps lose digits next to a zero
    }
    const auto crossings = cut_crossings(f, "z", *path);
    if (!crossings) {
        return "crossings refused";
    }
    const C sum = std::ranges::fold_left(*crossings, C{}, [](C s, const CutCrossing& c) { return s + c.jump; });
    return std::abs(sum + C{0.0, 2 * pi * turns}) < 1e-6 ? fuzz::pass() : Verdict{"the jumps"};
}
// w^n = (z - a)^k (z - b): a small loop round a shifts the roots by k places, and a large one by k + 1.
auto shifts(std::int64_t n, std::int64_t k, std::int64_t a, std::int64_t b) -> Verdict {
    if (a == b) {
        return fuzz::skip();
    }
    const Expr p = Expr::sum({Expr::power(kW, num(n)), Expr::product({num(-1), Expr::power(Expr::sum({kZ, num(-a)}), num(k)), Expr::sum({kZ, num(-b)})})});
    const auto check = [&](const Contour& loop, std::int64_t places) {
        const auto paths = continue_roots(p, "z", "w", loop);
        const auto order = root_permutation(p, "z", "w", loop);
        if (!paths || !order) {
            return false;
        }
        const C factor = std::polar(1.0, 2 * pi * static_cast<double>(places) / static_cast<double>(n));
        for (std::size_t j = 0; j < paths->start.size(); ++j) {
            const C want = paths->start[j] * factor;
            if (std::abs(paths->end[j] - want) > 1e-9 * std::abs(want) || std::abs(paths->start.at(order->at(j)) - want) > 1e-9 * std::abs(want)) {
                return false;
            }
        }
        return true;
    };
    const auto small = Contour::circle(static_cast<double>(a), 0.5);
    const auto large = Contour::circle(0.0, 9.5);
    return small && large && check(*small, k) && check(*large, k + 1) ? fuzz::pass() : Verdict{"the shift of the roots"};
}
// w^n = c times the product of (z - a_j)^(m_j): the genus by the formula for cyclic covers.
auto cyclic_cover(std::int64_t n, const Codes& codes) -> Verdict {
    std::map<std::int64_t, std::int64_t> powers;
    for (const std::int64_t c : codes) {
        const std::int64_t point = c % 7 - 3;
        powers[point] = c / 7 + 1;
    }
    std::vector<Expr> factors{num(-2)};
    std::int64_t total = 0;
    std::int64_t common = n;
    std::int64_t euler = -2 * n;
    for (const auto& [a, m] : powers) {
        factors.push_back(Expr::power(Expr::sum({kZ, num(-a)}), num(m)));
        total += m;
        common = std::gcd(common, m);
        euler += n - std::gcd(n, m);
    }
    euler += n - std::gcd(n, total);
    if (total > 12) {
        return fuzz::skip();
    }
    const auto m = algebraic_monodromy(Expr::sum({Expr::power(kW, num(n)), Expr::product(factors)}), "z", "w");
    if (!m) {
        return "refused";
    }
    if (m->connected != (common == 1)) {
        return "connected";
    }
    return common != 1 || m->genus == static_cast<int>(euler / 2 + 1) ? fuzz::pass() : Verdict{"genus"};
}
// The loops one after another are the large loop.
auto product_law(const Codes& c) -> Verdict {
    std::vector<Expr> terms;
    for (const auto [k, code] : std::views::enumerate(c)) {
        terms.push_back(Expr::product({num(code), Expr::power(kZ, num(k % 3)), Expr::power(kW, num(k / 3))}));
    }
    const auto m = algebraic_monodromy(Expr::sum(terms), "z", "w");
    if (!m) {
        return m == std::unexpected(MathError::domain_error) || m == std::unexpected(MathError::not_converged) ? fuzz::skip() : Verdict{"error"};
    }
    std::vector<std::size_t> place(std::from_range, std::views::iota(std::size_t{0}, m->values.size()));
    for (const BranchLoop& loop : m->branch_points) {
        std::ranges::for_each(place, [&](std::size_t& k) { k = loop.permutation.at(k); });
    }
    if (place != m->at_infinity) {
        return "the loops do not make up the large one";
    }
    return !m->genus || *m->genus >= 0 ? fuzz::pass() : Verdict{"a negative genus"};
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("analytic_continuation", 40)
        .law("continue_along and inverse functions", inverses, fuzz::vectors_of(points(), 3, 5), fuzz::integers(-2, 2), fuzz::integers(0, 5))
        .law("continue_along, cut_crossings", logarithm_law, fuzz::vectors_of(points(), 3, 6), fuzz::vectors_of(points(), 1, 3))
        .law("continue_roots, root_permutation", shifts, fuzz::integers(1, 6), fuzz::integers(1, 5), fuzz::integers(-4, 4), fuzz::integers(-4, 4))
        .law("algebraic_monodromy of w^n = p(z)", cyclic_cover, fuzz::integers(2, 5), fuzz::vectors_of(fuzz::integers(0, 20), 1, 4))
        .function("algebraic_monodromy", product_law, fuzz::vectors_of(fuzz::integers(-3, 3), 4, 12))
        .function("continue_along", [](const Expr& f, C z) { return Contour::circle(z, 1.0).and_then([&](const Contour& c) { return continue_along(f, "x", c); }).transform([](const Continuation& c) { return c.end; }); },
                  fuzz::expressions(2), points())
        .function("cut_crossings", [](const Expr& f, C z) { return Contour::line(z, 1.0).and_then([&](const Contour& c) { return cut_crossings(f, "x", c); }).transform([](const auto& all) { return all.size(); }); },
                  fuzz::expressions(2), points())
        .function("continue_roots", [](const Expr& f, C z) { return Contour::line(z, 1.0).and_then([&](const Contour& c) { return continue_roots(f, "x", "y", c); }).transform([](const RootPaths& r) { return r.end; }); },
                  fuzz::expressions(3), points())
        .function("root_permutation", [](const Expr& f, C z) { return Contour::circle(z, 1.0).and_then([&](const Contour& c) { return root_permutation(f, "x", "y", c); }).transform([](const auto& p) { return p.size(); }); },
                  fuzz::expressions(3), points())
        .run();
}
