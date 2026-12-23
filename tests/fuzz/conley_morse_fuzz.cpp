// Fuzz tests for nimblecas.conley_morse (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.conley_morse;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Vec = std::vector<double>;
using Sizes = std::vector<std::size_t>;

auto sizes(const std::vector<std::int64_t>& n) -> Sizes {
    Sizes out;
    for (const std::int64_t v : n) {
        out.push_back(static_cast<std::size_t>(v));
    }
    return out;
}

template <class T>
auto count(const Result<T>& r) -> Result<std::size_t> {
    if (!r) {
        return make_error<std::size_t>(r.error());
    }
    return std::size_t{1};
}

// The image of every point of a box lies in the enclosure.
auto encloses(double a, double b, double x, double y, double wx, double wy, double s) -> Verdict {
    const Vec low{x, y};
    const Vec high{x + wx, y + wy};
    Vec out_low(2);
    Vec out_high(2);
    if (!henon_enclosure(a, b)(low, high, out_low, out_high)) {
        return "refused";
    }
    const double px = std::min(x + s * wx, high[0]);
    const double py = std::min(y + s * wy, high[1]);
    const double u = 1.0 - a * px * px + py;
    const double v = b * px;
    if (u < out_low[0] || u > out_high[0] || v < out_low[1] || v > out_high[1]) {
        return std::format("({}, {}) outside", u, v);
    }
    Vec l(1);
    Vec h(1);
    const double r = std::abs(a);
    const double from = std::abs(x) / 2;
    const Vec one{from};
    const Vec two{from + wx / 2};
    if (!logistic_enclosure(r)(one, two, l, h)) {
        return "refused";
    }
    const double q = std::min(from + s * wx / 2, two[0]);
    const double value = r * q * (1.0 - q);
    return value >= l[0] && value <= h[0] ? fuzz::pass() : Verdict{std::format("logistic {} outside", value)};
}

// Every fixed point and every point of period two in the domain lies in a Morse set.
auto recurrent_points_are_covered(double r, std::int64_t boxes) -> Verdict {
    const auto n = static_cast<std::size_t>(boxes);
    const auto m = morse_decomposition(logistic_enclosure(r), Vec{0}, Vec{1}, Sizes{n});
    if (!m) {
        return std::string{to_string_view(m.error())};
    }
    Vec points{0.0};
    if (r > 1) {
        points.push_back(1.0 - 1.0 / r);
    }
    if (r > 3) {
        const double root = std::sqrt((r - 3) * (r + 1));
        points.push_back((r + 1 + root) / (2 * r));
        points.push_back((r + 1 - root) / (2 * r));
    }
    for (const double p : points) {
        const auto box = std::min(n - 1, static_cast<std::size_t>(p * static_cast<double>(n)));
        if (!std::ranges::any_of(m->sets, [box](const MorseSet& s) {
                return std::ranges::binary_search(s.boxes, box);
            })) {
            return std::format("{} is in no Morse set", p);
        }
    }
    // The order has no cycle: a pair never appears both ways round.
    for (const auto& [i, j] : m->order) {
        if (i == j || std::ranges::find(m->order, std::pair{j, i}) != m->order.end()) {
            return "the order has a cycle";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(fuzz::reals(-2, 2), fuzz::any_real(), 0.1);
    const auto corner = fuzz::vectors_of(wild, 0, 3);
    const auto divisions = fuzz::vectors_of(fuzz::integers(0, 12), 0, 3);
    const auto one = fuzz::vectors_of(wild, 1, 1);
    const auto count_one = fuzz::vectors_of(fuzz::integers(0, 12), 1, 1);
    return fuzz::Suite("fuzz: nimblecas.conley_morse", 100)
        .function("logistic_enclosure",
                  [](double r, const Vec& low, const Vec& high, const std::vector<std::int64_t>& n) {
                      return count(morse_decomposition(logistic_enclosure(r), low, high, sizes(n)));
                  },
                  wild, one, one, count_one)
        .function("henon_enclosure",
                  [](double a, const Vec& low, const Vec& high, const std::vector<std::int64_t>& n) {
                      return count(morse_decomposition(henon_enclosure(a, 0.3), low, high, sizes(n)));
                  },
                  wild, corner, corner, divisions)
        .function("morse_decomposition",
                  [](double a, double x, double w, std::int64_t n) {
                      return count(morse_decomposition(logistic_enclosure(a), Vec{x}, Vec{x + w},
                                                       Sizes{static_cast<std::size_t>(n)}));
                  },
                  wild, wild, wild, fuzz::integers(0, 100))
        .law("enclosures hold the images", encloses, fuzz::reals(-2, 2), fuzz::reals(-2, 2), fuzz::reals(-2, 2),
             fuzz::reals(-2, 2), fuzz::reals(0, 1), fuzz::reals(0, 1), fuzz::reals(0, 1))
        .law("recurrent points are covered", recurrent_points_are_covered, fuzz::reals(0.5, 4.0),
             fuzz::integers(1, 400))
        .run();
}
