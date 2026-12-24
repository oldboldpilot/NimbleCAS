// Fuzz tests for nimblecas.painleve (Code Policy Rule 76).
// The laws are the way back, a stop on the way, and the transformations of DLMF 32.7.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.painleve;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

[[maybe_unused]] constexpr Complex kI{0.0, 1.0};
[[maybe_unused]] constexpr double kPi = std::numbers::pi;
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }
// The terms add up to 0, relative to the largest; without a value of one of them there is nothing to compare.
auto cancels(std::initializer_list<Complex> terms, double tolerance, std::string_view what) -> fuzz::Verdict {
    const Complex sum = std::ranges::fold_left(terms, Complex{}, std::plus{});
    const double scale = std::ranges::fold_left(terms, 0.0, [](double m, Complex v) { return std::max(m, std::abs(v)); });
    if (!std::isfinite(std::abs(sum)) || scale > 1e290 || scale < 1e-280) {
        return fuzz::skip();
    }
    return std::abs(sum) <= tolerance * scale ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} for terms of {}", what, std::abs(sum), scale)};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
[[maybe_unused]] auto reciprocal_gamma(Complex z) -> Complex { return value(ball_reciprocal_gamma(WideComplex{z}).rounded()); }
// z^a with the values from above on the cut.
[[maybe_unused]] auto power(Complex z, Complex a) -> Complex { return value(ball_pow(WideComplex{z}, WideComplex{a}).rounded()); }

using Equation = PainleveEquation;
using Point = PainlevePoint;

// Compares two solutions that are one transform of the other, with an allowance for the rounding of the start of
// the second: the change that a relative change 2^-30 of its start makes, times 2^-19.
template <class Back>
auto same(const Equation& e, const Point& start, double z, const Equation& other, const Point& other_start, double other_z, Back back, std::string_view what) -> fuzz::Verdict {
    const auto a = painleve(e, start, z);
    const auto b = painleve(other, other_start, other_z);
    constexpr double kChange = 0x1p-30;
    const auto c = painleve(other, {other_start.z, other_start.value * (1.0 + kChange), other_start.derivative * (1.0 - kChange) + kChange}, other_z);
    if (!a || !b || !c) {
        return fuzz::skip();
    }
    const Point u = back(b->end);
    const Point v = back(c->end);
    // The way back may enlarge the rounding of the end too. Of the value and of the slope alone, because the effects
    // of both together can cancel.
    const Point r = back({b->end.z, b->end.value * (1.0 + kChange), b->end.derivative});
    const Point q = back({b->end.z, b->end.value, b->end.derivative * (1.0 + kChange)});
    const double loss = 0x1p-19;
    const double value_error = loss * (std::abs(u.value - v.value) + std::abs(u.value - r.value) + std::abs(u.value - q.value)) + 1e-13 * std::abs(u.value);
    const double slope_error = loss * (std::abs(u.derivative - v.derivative) + std::abs(u.derivative - r.derivative) + std::abs(u.derivative - q.derivative)) + 1e-13 * std::abs(u.derivative) + 1e-13 * u.value * u.value;
    // When the change of the start changes the end by more than a little, twice the change is not twice the effect: the
    // start is next to a pole, and its rounding has lost the solution.
    if (std::abs(u.value - v.value) > 0x1p-7 * (1.0 + std::abs(u.value)) || std::abs(u.value - r.value) + std::abs(u.value - q.value) > 0x1p-7 * (1.0 + std::abs(u.value))) {
        return fuzz::skip();
    }
    const bool close = std::abs(a->end.value - u.value) <= value_error && std::abs(a->end.derivative - u.derivative) <= slope_error;
    return close ? fuzz::pass() : !std::isfinite(value_error + slope_error) ? fuzz::skip() : fuzz::Verdict{std::format("{}: {}, {} and {}, {}", what, a->end.value, a->end.derivative, u.value, u.derivative)};
}
auto same_point(const Point& p) -> Point { return p; }
auto negated(const Point& p) -> Point { return {p.z, -p.value, -p.derivative}; }
auto mirrored(const Point& p) -> Point { return {-p.z, -p.value, p.derivative}; }
auto inverted(const Point& p) -> Point { return {p.z, 1.0 / p.value, -p.derivative / (p.value * p.value)}; }

auto way_back(const Equation& e, const Point& start, double z) -> fuzz::Verdict {
    const auto end = painleve(e, start, z);
    return end ? same(e, start, start.z, e, end->end, start.z, same_point, "the way back") : fuzz::skip();
}
// A stop on the way. The poles of the two halves are those of the whole.
auto stopped(const Equation& e, const Point& start, double z) -> fuzz::Verdict {
    const auto end = painleve(e, start, z);
    const auto half = painleve(e, start, 0.5 * (start.z + z));
    if (!end || !half) {
        return fuzz::skip();
    }
    const auto rest = painleve(e, half->end, z);
    const bool count = !rest || std::abs(half->end.value) > 1e6 || half->poles.size() + rest->poles.size() == end->poles.size();
    return both(same(e, start, z, e, half->end, z, same_point, "a stop"), count ? fuzz::pass() : fuzz::Verdict{"the number of poles"});
}
// One of the two, by the last bit of the start, to bound the time of a case.
auto composed(const Equation& e, const Point& start, double z) -> fuzz::Verdict {
    return std::fmod(start.value * 64.0, 2.0) == 0.0 ? way_back(e, start, z) : stopped(e, start, z);
}
// One law of several, by the last bits of the slope: a solution can take a second, and every law needs several.
template <class... Laws>
auto one_of(double slope, const Laws&... laws) -> fuzz::Verdict {
    const auto wanted = static_cast<std::size_t>(std::fmod(std::abs(slope) * 64.0, static_cast<double>(sizeof...(Laws))));
    fuzz::Verdict out = fuzz::skip();
    std::size_t k = 0;
    ((k++ == wanted ? void(out = laws()) : void()), ...);
    return out;
}
auto first(double z0, double w, double slope, double z) -> fuzz::Verdict { return composed({1, 0.0, 0.0, 0.0, 0.0}, {z0, w, slope}, z); }
// 32.7(ii).
auto second(double alpha, double z0, double w, double slope, double z) -> fuzz::Verdict {
    const Equation e{2, alpha, 0.0, 0.0, 0.0};
    const Point p{z0, w, slope};
    const auto minus = [&] { return same(e, p, z, {2, -alpha, 0.0, 0.0, 0.0}, negated(p), z, negated, "-alpha"); };
    // T^- of the solution for alpha + 1 is the solution for alpha. With side = 1 the way up from a, with side = -1
    // the way down. In wide numbers, because next to a pole terms of w^3 cancel.
    const auto turned = [](double a, double side, const Point& q) {
        const WideReal z_{q.z};
        const WideReal w_{q.value};
        const WideReal slope_{q.derivative};
        const WideReal sign{side};
        const WideReal twice{2.0};
        const WideReal d = twice * w_ * w_ + sign * twice * slope_ + z_;
        const WideReal second_derivative = twice * w_ * w_ * w_ + z_ * w_ + WideReal{a};
        const WideReal c = twice * WideReal{a} + sign;
        const WideReal numerator = twice * twice * w_ * slope_ + sign * twice * second_derivative + WideReal{1.0};
        return Point{q.z, (-w_ - c / d).to_double(), (-slope_ + c * numerator / (d * d)).to_double()};
    };
    const auto up = [&](double a, const Point& q) { return turned(a, 1.0, q); };
    const auto down = [&](const Point& q) { return turned(alpha + 1.0, -1.0, q); };
    const auto shifted = [&] { return same(e, p, z, {2, alpha + 1.0, 0.0, 0.0, 0.0}, up(alpha, p), z, down, "alpha + 1"); };
    return one_of(slope, [&] { return composed(e, p, z); }, minus, shifted);
}
// 32.7(iii): -w and 1 / w.
auto third(double alpha, double beta, double gamma, double delta, double z0, double w, double slope, double z) -> fuzz::Verdict {
    const Equation e{3, alpha, beta, gamma, delta};
    const Point p{z0, w, slope};
    return one_of(slope, [&] { return composed(e, p, z); }, [&] { return same(e, p, z, {3, -alpha, -beta, gamma, delta}, negated(p), z, negated, "-w"); }, [&] { return same(e, p, z, {3, -beta, -alpha, -delta, -gamma}, inverted(p), z, inverted, "1 / w"); });
}
auto fourth(double alpha, double beta, double z0, double w, double slope, double z) -> fuzz::Verdict {
    const Equation e{4, alpha, beta, 0.0, 0.0};
    const Point p{z0, w, slope};
    return one_of(slope, [&] { return composed(e, p, z); }, [&] { return same(e, p, z, e, mirrored(p), -z, mirrored, "-w(-z)"); });
}
// 32.7(v): w(-z) and 1 / w.
auto fifth(double alpha, double beta, double gamma, double delta, double z0, double w, double slope, double z) -> fuzz::Verdict {
    const Equation e{5, alpha, beta, gamma, delta};
    const Point p{z0, w, slope};
    const auto turned = [](const Point& q) { return Point{-q.z, q.value, -q.derivative}; };
    return one_of(slope, [&] { return composed(e, p, z); }, [&] { return same(e, p, z, {5, alpha, beta, -gamma, delta}, turned(p), -z, turned, "w(-z)"); }, [&] { return same(e, p, z, {5, -beta, -alpha, -gamma, delta}, inverted(p), z, inverted, "1 / w"); });
}
// 32.7(vii): 1 - w(1 - z), and 1 / w at 1 / z.
auto sixth(double alpha, double beta, double gamma, double delta, double z0, double w, double slope, double z) -> fuzz::Verdict {
    const Equation e{6, alpha, beta, gamma, delta};
    const Point p{z0, w, slope};
    const auto other = [](const Point& q) { return Point{1.0 - q.z, 1.0 - q.value, q.derivative}; };
    const auto over = [](const Point& q) { return Point{1.0 / q.z, 1.0 / q.value, q.derivative * q.z * q.z / (q.value * q.value)}; };
    return one_of(slope, [&] { return composed(e, p, z); }, [&] { return same(e, p, z, {6, alpha, -gamma, -beta, delta}, other(p), 1.0 - z, other, "1 - w(1 - z)"); }, [&] { return same(e, p, z, {6, -beta, -alpha, gamma, delta}, over(p), 1.0 / z, over, "1 / w(1 / z)"); });
}

// Two ways to the same point, for the equations with fixed singular points a stop on the straight way; with an allowance as in
// `same` for the rounding of the point between. The conjugate, and the real solution on the axis.
auto two_ways(const PainleveEquation& real, Complex shift, Complex z0, Complex w, Complex slope, Complex z, Complex corner) -> fuzz::Verdict {
    const bool four = real.number == 3 || real.number > 4;
    const ComplexPainleveEquation e{real.number, real.number == 1 ? Complex{} : real.alpha + shift, real.number <= 2 ? Complex{} : real.beta + shift, real.gamma, four ? real.delta - shift : Complex{}};
    const Complex between = four ? 0.5 * (z0 + z) : corner;
    const auto direct = complex_painleve(e, {z0, w, slope}, z);
    const auto middle = complex_painleve(e, {z0, w, slope}, between);
    if (!direct || !middle) {
        return fuzz::skip();
    }
    constexpr double kChange = 0x1p-30;
    return zip_results(direct, middle).and_then([&](const auto& v) {
        const auto& [a, m] = v;
        const auto b = complex_painleve(e, m, z);
        const auto c = complex_painleve(e, {m.z, m.value * (1.0 + kChange), m.derivative * (1.0 - kChange) + kChange}, z);
        const auto mirrored = complex_painleve({e.number, std::conj(e.alpha), std::conj(e.beta), std::conj(e.gamma), std::conj(e.delta)}, {std::conj(z0), std::conj(w), std::conj(slope)}, std::conj(z));
        return zip_results(b, c, mirrored).transform([&, end = a](const auto& u) {
            const auto& [q, r, s] = u;
            const double spread = std::abs(q.value - r.value);
            if (spread > 0x1p-7 * (1.0 + std::abs(q.value))) {
                return fuzz::skip();
            }
            if (std::abs(end.value - q.value) > 0x1p-19 * spread + 1e-13 * std::abs(q.value)) {
                return fuzz::Verdict{std::format("two ways: {} + {} i and {} + {} i", end.value.real(), end.value.imag(), q.value.real(), q.value.imag())};
            }
            return s.value == std::conj(end.value) && s.derivative == std::conj(end.derivative) ? fuzz::pass() : fuzz::Verdict{"the conjugate"};
        });
    }).value_or(fuzz::skip());
}
auto on_the_axis(const PainleveEquation& e, const PainlevePoint& p, double z) -> fuzz::Verdict {
    return zip_results(painleve(e, p, z), complex_painleve({e.number, e.alpha, e.beta, e.gamma, e.delta}, {p.z, p.value, p.derivative}, z)).transform([](const auto& v) {
        const auto& [a, b] = v;
        const auto near = [](double x, Complex y) { return std::abs(x - y) <= 1e-14 * std::abs(x); };
        return near(a.end.value, b.value) && near(a.end.derivative, b.derivative) ? fuzz::pass() : fuzz::Verdict{"the real solution"};
    }).value_or(fuzz::skip());
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto parameter = grid(128);
    const auto z = grid(150);
    const auto w = grid(128);
    const auto positive = fuzz::mapped(fuzz::integers(20, 200), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto small = fuzz::complex_of(grid(128), grid(128));
    const auto inside = fuzz::mapped(fuzz::integers(8, 56), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto wild = fuzz::mixed(grid(200), fuzz::any_real(), 0.1);
    const auto equations = fuzz::mapped(fuzz::vectors_of(grid(128), 6, 6), [](const std::vector<double>& v) {
        const int number = static_cast<int>(std::abs(v.front()) * 3.99);
        const bool four = number == 3 || number > 4;
        return PainleveEquation{number, number == 1 ? 0.0 : v.at(1), number <= 2 ? 0.0 : v.at(2), four ? v.at(3) : 0.0, four ? v.at(4) : v.back() > 1.9 ? 1.0 : 0.0};
    });
    const auto points = fuzz::mapped(fuzz::vectors_of(wild, 3, 3), [](const std::vector<double>& v) { return PainlevePoint{v.front(), v.at(1), v.back()}; });
    return fuzz::Suite("fuzz: nimblecas.painleve", 20)
        .function("painleve", first, z, w, w, z)
        .function("painleve", second, parameter, z, w, w, z)
        .function("painleve", third, parameter, parameter, parameter, parameter, positive, w, w, positive)
        .function("painleve", fourth, parameter, parameter, z, w, w, z)
        .function("painleve", fifth, parameter, parameter, parameter, parameter, positive, w, w, positive)
        .function("painleve", sixth, parameter, parameter, parameter, parameter, inside, w, w, inside)
        .function("painleve", painleve, equations, points, wild)
        .law("complex_painleve", two_ways, equations, small, small, small, small, small, small)
        .law("complex_painleve_on_the_axis", on_the_axis, equations, points, w)
        .function("complex_painleve_anywhere", [](const PainleveEquation& e, const PainlevePoint& p, Complex v, Complex to) { return complex_painleve({e.number, e.alpha, e.beta, e.number == 3 || e.number > 4 ? v : Complex{}, e.delta}, {p.z, p.value, v}, to); }, equations, points, small, fuzz::mixed(small, any, 0.1))
        .run();
}
