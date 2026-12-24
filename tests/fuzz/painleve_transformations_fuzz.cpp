// Fuzz tests for nimblecas.painleve_transformations (Code Policy Rule 76).
// The law is that the image of a solution is a solution: nimblecas.painleve carries a point and its image to another z. The
// other laws are the inverses of the symmetries and of the transformations of II.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.painleve;
import nimblecas.painleve_transformations;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto verdict(bool holds, std::string_view what) -> fuzz::Verdict { return holds ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, double b, double tolerance, double size) -> bool { return std::abs(a - b) <= tolerance * size; }

// The state for numbers of which each equation takes what it has, inside of the conditions of the transformations.
auto state_of(int number, const std::vector<double>& p) -> PainleveState {
    const double a = p.front();
    const double b = p.at(1);
    const double c = p.at(2);
    const double d = p.at(3);
    const PainlevePoint at{number == 6 ? 0.25 + std::abs(p.at(4)) / 5.0 : 0.5 + std::abs(p.at(4)), p.at(5), p.back()};
    switch (number) {
        case 2: return {{2, a}, at};
        case 3: return {{3, a, b, 1.0, -1.0}, at};
        case 4: return {{4, a, -std::abs(b)}, at};
        case 5: return {{5, std::abs(a), -std::abs(b), c, -0.5}, at};
        default: return {{6, std::abs(a), -std::abs(b), std::abs(c), 0.5 - std::abs(d)}, at};
    }
}

template <class Map>
auto carried(const PainleveState& start, Map map) -> fuzz::Verdict {
    // Away from the singular values of w, where the formulas and the solver lose digits.
    const auto tame = [](const PainleveState& s) {
        const double w = std::abs(s.point.value);
        const double z = s.point.z;
        return w < 30.0 && std::abs(s.point.derivative) < 300.0 && (s.equation.number == 2 || w > 0.03) && (s.equation.number < 5 || std::abs(s.point.value - 1.0) > 0.03) && (s.equation.number < 6 || std::abs(s.point.value - z) > 0.03);
    };
    const double z = start.point.z + 0x1p-5;
    const auto end = painleve(start.equation, start.point, z).transform([&](const PainlevePath& p) { return PainleveState{start.equation, p.end}; });
    return zip_results(map(start), end, end.and_then(map)).and_then([&](const auto& v) {
        const auto& [first, middle, last] = v;
        return painleve(first.equation, first.point, last.point.z).transform([&](const PainlevePath& p) {
            if (!tame(start) || !tame(middle) || !tame(first) || !tame(last)) {
                return fuzz::skip();
            }
            const double size = 1.0 + std::abs(last.point.value) + std::abs(last.point.derivative);
            const bool same = near(p.end.value, last.point.value, 1e-9, size) && near(p.end.derivative, last.point.derivative, 1e-7, size * size);
            return same ? fuzz::pass() : fuzz::Verdict{std::format("a solution: {} and {}, {} and {}", p.end.value, last.point.value, p.end.derivative, last.point.derivative)};
        });
    }).value_or(fuzz::skip());
}
auto backlund(std::int64_t number, std::int64_t index, const std::vector<double>& p) -> fuzz::Verdict {
    const PainleveState s = state_of(static_cast<int>(number), p);
    const int i = static_cast<int>(index) % painleve_backlund_count(s.equation.number);
    return carried(s, [i](const PainleveState& x) { return painleve_backlund(x, i); });
}
auto symmetry(std::int64_t number, std::int64_t which, const std::vector<double>& p) -> fuzz::Verdict {
    const auto kind = static_cast<PainleveSymmetry>(which);
    const PainleveState s = state_of(static_cast<int>(number), p);
    const auto map = [kind](const PainleveState& x) { return painleve_symmetry(x, kind); };
    const auto twice = map(s).and_then(map);
    // Every symmetry is its own inverse, up to the rounding of the image.
    const bool back = twice.transform([&](const PainleveState& x) {
        const double size = 1.0 + std::abs(s.point.derivative) + 1.0 / std::abs(s.point.value) + std::abs(s.point.value);
        return near(x.point.value, s.point.value, 1e-15, std::abs(s.point.value)) && near(x.point.derivative, s.point.derivative, 1e-14, size) && x.equation.number == s.equation.number && x.equation.alpha == s.equation.alpha &&
               x.equation.beta == s.equation.beta;
    }).value_or(true);
    return back ? carried(s, map) : fuzz::Verdict{"twice"};
}
// T^- T^+ is the identity.
auto inverse(double alpha, double z, double w, double slope) -> fuzz::Verdict {
    const PainleveState s{{2, alpha}, {z, w, slope}};
    return painleve_backlund(s, 0).and_then([&](const PainleveState& up) {
        return painleve_backlund(up, 1).transform([&](const PainleveState& back) {
            // The rounding of the image counts by the size of what cancels on the way back.
            const double under = std::abs(2.0 * w * w + 2.0 * slope + z);
            const double size = (1.0 + up.point.value * up.point.value + std::abs(up.point.derivative)) / std::max(under, 1e-300) * (1.0 + std::abs(2.0 * alpha + 1.0)) / std::min(1.0, under);
            return size > 1e5 || !std::isfinite(size) ? fuzz::skip() : verdict(near(back.point.value, w, 1e-14, 1.0 + size * size), "back to alpha");
        });
    }).value_or(fuzz::skip());
}

}  // namespace

auto main() -> int {
    const auto grid = fuzz::mapped(fuzz::integers(-160, 160), [](std::int64_t k) { return static_cast<double>(k) / 64.0; });
    const auto numbers = fuzz::vectors_of(grid, 7, 7);
    const auto equation = fuzz::integers(2, 6);
    const auto wild = fuzz::mixed(grid, fuzz::any_real(), 0.2);
    const auto wild_state = [](const std::vector<double>& v) {
        // Mostly an equation with its own parameters, and sometimes one with parameters that it does not have.
        const int number = static_cast<int>(std::abs(v.front()) * 3.0) % 8;
        PainleveState s = state_of(std::clamp(number, 2, 6), {v.at(1), v.at(2), v.at(3), v.at(4), v.at(5), v.at(6), v.back()});
        s.equation.number = number;
        return s;
    };
    return fuzz::Suite("fuzz: nimblecas.painleve_transformations", 60)
        .function("painleve_backlund", backlund, equation, fuzz::integers(0, 15), numbers)
        .function("painleve_symmetry", symmetry, equation, fuzz::integers(0, 4), numbers)
        .function("painleve_backlund", inverse, grid, grid, grid, grid)
        .function("painleve_backlund", [&](const std::vector<double>& v, std::int64_t index) { return painleve_backlund(wild_state(v), static_cast<int>(index)).transform([](const PainleveState& s) { return s.point.value + s.point.derivative; }); },
                  fuzz::vectors_of(wild, 8, 8), fuzz::integers(-1, 17))
        .function("painleve_symmetry", [&](const std::vector<double>& v, std::int64_t which) { return painleve_symmetry(wild_state(v), static_cast<PainleveSymmetry>(which)).transform([](const PainleveState& s) { return s.point.value; }); },
                  fuzz::vectors_of(wild, 8, 8), fuzz::integers(-1, 6))
        .function("painleve_backlund_count", painleve_backlund_count)
        .run();
}
