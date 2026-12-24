// Implementation of nimblecas.painleve_transformations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.painleve_transformations;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.painleve;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

auto wide(double v) -> WideReal { return WideReal{v}; }

// a + b, and 0 when the terms cancel to less than their rounding.
auto settled(const WideReal& a, const WideReal& b) -> WideReal {
    constexpr std::int64_t kReliable = 440;
    const WideReal sum = a + b;
    return sum.defined() && !sum.is_zero() && sum.exponent() < std::max(a.exponent(), b.exponent()) - kReliable ? WideReal{} : sum;
}

// A quantity and its derivative in z along the solution.
struct Dual {
    WideReal v;
    WideReal d;
    Dual(double c) : v(c) {}
    Dual(WideReal value) : v(std::move(value)) {}
    Dual(WideReal value, WideReal slope) : v(std::move(value)), d(std::move(slope)) {}
};
auto operator+(const Dual& a, const Dual& b) -> Dual { return {settled(a.v, b.v), settled(a.d, b.d)}; }
auto operator-(const Dual& a) -> Dual { return {-a.v, -a.d}; }
auto operator-(const Dual& a, const Dual& b) -> Dual { return a + (-b); }
auto operator*(const Dual& a, const Dual& b) -> Dual { return {a.v * b.v, settled(a.v * b.d, a.d * b.v)}; }
auto operator/(const Dual& a, const Dual& b) -> Dual {
    // Undefined for b = 0.
    const WideReal quotient = a.v / b.v;
    return {quotient, settled(a.d, -(quotient * b.d)) / b.v};
}

struct Parameters {
    WideReal alpha;
    WideReal beta;
    WideReal gamma;
    WideReal delta;
};

// z, w and w' with their derivatives; that of w' by the equations 32.2.1 to 32.2.6.
struct Solution {
    Parameters p;
    Dual z;
    Dual w;
    Dual slope;
};

auto curvature(int number, const Parameters& p, const Dual& z, const Dual& w, const Dual& s) -> Dual {
    const Dual alpha{p.alpha};
    const Dual beta{p.beta};
    const Dual gamma{p.gamma};
    const Dual delta{p.delta};
    switch (number) {
        case 2: return 2.0 * w * w * w + z * w + alpha;
        case 3: return s * s / w - s / z + (alpha * w * w + beta) / z + gamma * w * w * w + delta / w;
        case 4: return s * s / (2.0 * w) + 1.5 * w * w * w + 4.0 * z * w * w + 2.0 * (z * z - alpha) * w + beta / w;
        case 5: {
            const Dual less = w - 1.0;
            return (1.0 / (2.0 * w) + 1.0 / less) * s * s - s / z + less * less / (z * z) * (alpha * w + beta / w) + gamma * w / z + delta * w * (w + 1.0) / less;
        }
        default: break;
    }
    const Dual less = w - 1.0;
    const Dual off = w - z;
    const Dual below = z - 1.0;
    return 0.5 * (1.0 / w + 1.0 / less + 1.0 / off) * s * s - (1.0 / z + 1.0 / below + 1.0 / off) * s +
           w * less * off / (z * z * below * below) * (alpha + beta * z / (w * w) + gamma * below / (less * less) + delta * z * below / (off * off));
}

auto solution_of(const PainleveState& state) -> Result<Solution> {
    const PainleveEquation& e = state.equation;
    const PainlevePoint& at = state.point;
    const bool finite = std::ranges::all_of(std::array{e.alpha, e.beta, e.gamma, e.delta, at.z, at.value, at.derivative}, [](double v) { return std::isfinite(v); });
    const bool four = e.number == 3 || e.number > 4;
    const bool shape = e.number >= 2 && e.number <= 6 && (e.number > 2 || e.beta == 0.0) && (four || (e.gamma == 0.0 && e.delta == 0.0));
    const bool regular = (e.number == 2 || at.value != 0.0) && (e.number < 5 || at.value != 1.0) && (e.number != 6 || (at.value != at.z && at.z != 1.0)) && (!four || at.z != 0.0);
    if (!finite || !shape || !regular) {
        return make_error<Solution>(MathError::domain_error);
    }
    const Parameters p{wide(e.alpha), wide(e.beta), wide(e.gamma), wide(e.delta)};
    const Dual z{wide(at.z), wide(1.0)};
    const Dual w{wide(at.value), wide(at.derivative)};
    return Solution{p, z, w, {wide(at.derivative), curvature(e.number, p, z, w, wide(at.derivative)).v}};
}

// The new variable, as a function of the old one, and the new solution.
struct Image {
    Parameters p;
    Dual z;
    Dual w;
};

auto rounded(int number, const Image& image) -> Result<PainleveState> {
    const auto value = [](const WideReal& v) { return v.is_zero() ? Result<double>{0.0} : v.rounded(); };
    const WideReal slope = image.w.d / image.z.d;
    if (!image.w.v.defined() || !slope.defined()) {
        return make_error<PainleveState>(MathError::domain_error);
    }
    const auto equation = zip_results(value(image.p.alpha), value(image.p.beta), value(image.p.gamma), value(image.p.delta)).transform([number](const auto& v) {
        const auto& [alpha, beta, gamma, delta] = v;
        return PainleveEquation{number, alpha, beta, gamma, delta};
    });
    const auto point = zip_results(value(image.z.v), value(image.w.v), value(slope)).transform([](const auto& v) {
        const auto& [z, w, derivative] = v;
        return PainlevePoint{z, w, derivative};
    });
    return zip_results(equation, point).transform([](const auto& v) { return PainleveState{std::get<0>(v), std::get<1>(v)}; });
}

auto symmetric_image(int number, const Solution& s, PainleveSymmetry symmetry) -> Result<Image> {
    const Parameters& p = s.p;
    const WideReal half = wide(0.5);
    const auto fails = [] { return make_error<Image>(MathError::domain_error); };
    switch (symmetry) {
        case PainleveSymmetry::negated:
            return number == 2 || number == 3 ? Result<Image>{Image{{-p.alpha, -p.beta, p.gamma, p.delta}, s.z, -s.w}} : fails();
        case PainleveSymmetry::inverted:
            return number == 3   ? Result<Image>{Image{{-p.beta, -p.alpha, -p.delta, -p.gamma}, s.z, 1.0 / s.w}}
                   : number == 5 ? Result<Image>{Image{{-p.beta, -p.alpha, -p.gamma, p.delta}, s.z, 1.0 / s.w}}
                   : number == 6 ? Result<Image>{Image{{-p.beta, -p.alpha, p.gamma, p.delta}, 1.0 / s.z, 1.0 / s.w}}
                                 : fails();
        case PainleveSymmetry::reflected:
            return number == 3   ? Result<Image>{Image{{-p.alpha, -p.beta, p.gamma, p.delta}, -s.z, s.w}}
                   : number == 4 ? Result<Image>{Image{p, -s.z, -s.w}}
                   : number == 5 ? Result<Image>{Image{{p.alpha, p.beta, -p.gamma, p.delta}, -s.z, s.w}}
                                 : fails();
        case PainleveSymmetry::reciprocal:
            return number == 6 ? Result<Image>{Image{{p.alpha, p.beta, settled(half, -p.delta), settled(half, -p.gamma)}, 1.0 / s.z, s.w / s.z}} : fails();
        case PainleveSymmetry::complementary:
            return number == 6 ? Result<Image>{Image{{p.alpha, -p.gamma, -p.beta, p.delta}, 1.0 - s.z, 1.0 - s.w}} : fails();
    }
    return fails();
}

auto sign_of(int index, int bit) -> WideReal { return wide((index >> bit) % 2 == 0 ? 1.0 : -1.0); }
auto square_root(const WideReal& v) -> Result<WideReal> { return v.negative() ? make_error<WideReal>(MathError::domain_error) : Result<WideReal>{v.is_zero() ? WideReal{} : wide_sqrt(v)}; }

// 32.7.2 and its companion.
auto second(const Solution& s, int index) -> Image {
    const Dual sign{sign_of(index, 0)};
    const Dual alpha{s.p.alpha};
    return {{(alpha + sign).v, {}, {}, {}}, s.z, -s.w - (2.0 * alpha + sign) / (2.0 * s.w * s.w + 2.0 * sign * s.slope + s.z)};
}

// W_1 to W_4 for gamma = 1 and delta = -1.
auto third(const Solution& s, int index) -> Result<Image> {
    if (s.p.gamma != wide(1.0) || s.p.delta != wide(-1.0)) {
        return make_error<Image>(MathError::domain_error);
    }
    const Dual& w = s.w;
    const Dual alpha{s.p.alpha};
    const Dual beta{s.p.beta};
    const bool up_alpha = index % 2 == 0;
    const bool up_beta = index < 2;
    const Dual a = up_alpha ? 1.0 : -1.0;
    const Dual b = up_beta ? 1.0 : -1.0;
    const Dual common = s.z * s.slope + a * s.z * w * w + b * s.z;
    const Dual top = common - (b * beta + 1.0) * w;
    const Dual bottom = w * (common + (a * alpha + 1.0) * w);
    return Image{{(alpha + 2.0 * a).v, (beta + 2.0 * b).v, s.p.gamma, s.p.delta}, s.z, a * b * top / bottom};
}

// w_j^(+-) with s = +-(-2 beta)^(1/2).
auto fourth(const Solution& s, int index) -> Result<Image> {
    return square_root(-s.p.beta.scaled(1)).transform([&](const WideReal& root) {
        const Dual r{root * sign_of(index, 0)};
        const Dual alpha{s.p.alpha};
        const Dual& w = s.w;
        const Dual even = w * w + 2.0 * s.z * w;
        const auto image = [&](const Dual& new_alpha, const Dual& new_root, const Dual& new_w) { return Image{{new_alpha.v, (-0.5 * new_root * new_root).v, {}, {}}, s.z, new_w}; };
        switch (index / 2) {
            case 0: return image(0.25 * (2.0 - 2.0 * alpha + 3.0 * r), 1.0 + alpha + 0.5 * r, (s.slope - even - r) / (2.0 * w));
            case 1: return image(-0.25 * (2.0 + 2.0 * alpha + 3.0 * r), 1.0 - alpha + 0.5 * r, -(s.slope + even - r) / (2.0 * w));
            case 2: return image(1.5 - 0.5 * alpha - 0.75 * r, 1.0 - alpha + 0.5 * r, w + 2.0 * (1.0 - alpha - 0.5 * r) * w / (s.slope + r + even));
            default: return image(-1.5 - 0.5 * alpha - 0.75 * r, -1.0 - alpha + 0.5 * r, w + 2.0 * (1.0 + alpha + 0.5 * r) * w / (s.slope - r - even));
        }
    });
}

auto fifth(const Solution& s, int index) -> Result<Image> {
    if (s.p.delta != wide(-0.5)) {
        return make_error<Image>(MathError::domain_error);
    }
    return zip_results(square_root(s.p.alpha.scaled(1)), square_root(-s.p.beta.scaled(1))).transform([&](const auto& roots) {
        const Dual e{sign_of(index, 0)};
        const Dual a{std::get<0>(roots) * sign_of(index, 1)};
        const Dual b{std::get<1>(roots) * sign_of(index, 2)};
        const Dual gamma{s.p.gamma};
        const Dual& w = s.w;
        const Dual phi = s.z * s.slope - a * w * w + b + (a - b + e * s.z) * w;
        const Dual shift = e * (1.0 - b - a);
        const Dual plus = gamma + shift;
        const Dual minus = gamma - shift;
        return Image{{(0.125 * plus * plus).v, (-0.125 * minus * minus).v, (e * (b - a)).v, s.p.delta}, s.z, (phi - 2.0 * e * s.z * w) / phi};
    });
}

auto sixth(const Solution& s, int index) -> Result<Image> {
    return zip_results(square_root(s.p.alpha.scaled(1)), square_root(-s.p.beta.scaled(1)), square_root(s.p.gamma.scaled(1)), square_root(settled(wide(1.0), -s.p.delta.scaled(1))))
        .transform([&](const auto& roots) {
            const Dual last = Dual{std::get<0>(roots) * sign_of(index, 0)} + 1.0;
            const Dual zero{std::get<1>(roots) * sign_of(index, 1)};
            const Dual one{std::get<2>(roots) * sign_of(index, 2)};
            const Dual two{std::get<3>(roots) * sign_of(index, 3)};
            // Not - 1 as in 32.7.45: only with - 2 is the image a solution, as the parameters of the affine group have the sum 1.
            const Dual sigma = zero + one + two + last - 2.0;
            const Dual half = 0.5 * sigma;
            const Dual& w = s.w;
            const Dual& z = s.z;
            const Dual less = w - 1.0;
            const Dual off = w - z;
            // sigma / (w - W)
            const Dual quotient = z * (z - 1.0) * s.slope / (w * less * off) + zero / w + one / less + (two - 1.0) / off;
            const Dual new_last = last - half - 1.0;
            const Dual new_zero = zero - half;
            const Dual new_one = one - half;
            const Dual new_two = two - half;
            const Parameters p{(0.5 * new_last * new_last).v, (-0.5 * new_zero * new_zero).v, (0.5 * new_one * new_one).v, (0.5 * (1.0 - new_two * new_two)).v};
            return Image{p, z, sigma.v.is_zero() ? w : w - sigma / quotient};
        });
}

}  // namespace

auto painleve_symmetry(const PainleveState& state, PainleveSymmetry symmetry) -> Result<PainleveState> {
    const int number = state.equation.number;
    return solution_of(state).and_then([&](const Solution& s) { return symmetric_image(number, s, symmetry); }).and_then([number](const Image& image) { return rounded(number, image); });
}

auto painleve_backlund_count(int equation) -> int {
    switch (equation) {
        case 2: return 2;
        case 3: return 4;
        case 4:
        case 5: return 8;
        case 6: return 16;
        default: return 0;
    }
}

auto painleve_backlund(const PainleveState& state, int index) -> Result<PainleveState> {
    const int number = state.equation.number;
    if (index < 0 || index >= painleve_backlund_count(number)) {
        return make_error<PainleveState>(MathError::domain_error);
    }
    const auto image = solution_of(state).and_then([&](const Solution& s) -> Result<Image> {
        switch (number) {
            case 2: return second(s, index);
            case 3: return third(s, index);
            case 4: return fourth(s, index);
            case 5: return fifth(s, index);
            default: return sixth(s, index);
        }
    });
    return image.and_then([number](const Image& i) { return rounded(number, i); });
}

}  // namespace nimblecas
