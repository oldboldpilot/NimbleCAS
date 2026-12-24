// Implementation of nimblecas.confluent_heun.
// @author Olumuyiwa Oluwasanmi

module nimblecas.confluent_heun;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.wide_linear_ode;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto number(double v) -> WideComplex { return WideComplex{v}; }

auto valid(const ConfluentHeunEquation& e) -> bool {
    const bool all = finite(e.q) && finite(e.alpha) && finite(e.gamma) && finite(e.delta) && finite(e.epsilon);
    switch (e.form) {
        case ConfluentHeunForm::confluent: return all;
        case ConfluentHeunForm::doubly_confluent:
        case ConfluentHeunForm::biconfluent: return all && e.epsilon == Complex{};
        case ConfluentHeunForm::triconfluent: return all && e.epsilon == Complex{} && e.delta == Complex{};
    }
    return false;
}

// The equation without denominators.
auto polynomial_form(const ConfluentHeunEquation& e) -> WideLinearOde {
    const WideComplex zero;
    const WideComplex one = number(1.0);
    const WideComplex gamma{e.gamma};
    const WideComplex delta{e.delta};
    const WideComplex epsilon{e.epsilon};
    const std::vector<WideComplex> last{-WideComplex{e.q}, WideComplex{e.alpha}};
    switch (e.form) {
        case ConfluentHeunForm::confluent: return {{zero, -one, one}, {-gamma, gamma + delta - epsilon, epsilon}, last, {zero, one}};
        case ConfluentHeunForm::doubly_confluent: return {{zero, zero, one}, {delta, gamma, one}, last, {zero}};
        case ConfluentHeunForm::biconfluent: return {{zero, one}, {-gamma, -delta, -one}, last, {zero}};
        case ConfluentHeunForm::triconfluent: break;
    }
    return {{one}, {zero, gamma, one}, last, {}};
}

// How fast the solutions change at most on the line from a to b: |Q / P| + |R / P|^(1/2), without the regular singular
// points, which shorten the steps anyway.
auto rate(const ConfluentHeunEquation& e, Complex a, Complex b) -> double {
    const double far = std::max(std::abs(a), std::abs(b));
    const double turning = std::sqrt(std::abs(e.alpha) + std::abs(e.q));
    switch (e.form) {
        case ConfluentHeunForm::confluent: return 1.0 + std::abs(e.epsilon) + turning;
        case ConfluentHeunForm::doubly_confluent: {
            // The distance of the line from 0.
            const Complex way = b - a;
            const double part = way == Complex{} ? 0.0 : std::clamp(-(a * std::conj(way)).real() / std::norm(way), 0.0, 1.0);
            const double near = std::max(std::abs(a + part * way), 1e-150);
            return 1.0 + (std::abs(e.delta) / near + std::abs(e.gamma) + std::sqrt(std::abs(e.alpha) * far + std::abs(e.q))) / near;
        }
        case ConfluentHeunForm::biconfluent: return 1.0 + far + std::abs(e.delta) + turning;
        case ConfluentHeunForm::triconfluent: break;
    }
    return 1.0 + far * (far + std::abs(e.gamma)) + std::sqrt(std::abs(e.alpha) * far + std::abs(e.q));
}

// Whether s lies on the line, exactly.
auto on_the_line(const WideComplex& s, Complex a, Complex b) -> bool {
    const WideComplex way = WideComplex{b} - WideComplex{a};
    const WideComplex turned = (s - WideComplex{a}) * way.conj();
    return turned.im.is_zero() && !turned.re.negative() && !(way.norm() < turned.re);
}

auto rounded(const BallJet& jet, Complex z) -> Result<ConfluentHeunPoint> {
    return zip_results(jet.value.rounded(), jet.derivative.rounded()).transform([z](const auto& v) { return ConfluentHeunPoint{z, std::get<0>(v), std::get<1>(v)}; });
}

// From a point of the line from a to z.
auto continued(const ConfluentHeunEquation& e, const WideLinearOde& ode, Complex a, const WideComplex& from, const BallJet& start, Complex z) -> Result<ConfluentHeunPoint> {
    // What is left after the exact test are points too close to the line for the steps.
    return ode_continued(ode, from, start, WideComplex{z}, 20.0 / rate(e, a, z))
        .transform_error([](MathError error) { return error == MathError::domain_error ? MathError::not_implemented : error; })
        .and_then([z](const BallJet& jet) { return rounded(jet, z); });
}

// The series at 0 of the confluent and the biconfluent form, where P(0) = 0. The coefficient of z^k in the equation is
// (p_1 k + q_0) (k + 1) c_(k+1) + (p_2 k (k - 1) + q_1 k + r_0) c_k + (q_2 (k - 1) + r_1) c_(k-1).
auto series(const WideLinearOde& ode, const WideComplex& z) -> BallJet {
    constexpr int kMostTerms = 5000;
    const auto coefficient = [](const std::vector<WideComplex>& v, std::size_t i) { return i < v.size() ? v.at(i) : WideComplex{}; };
    const WideComplex p1 = coefficient(ode.p, 1);
    const WideComplex p2 = coefficient(ode.p, 2);
    const WideComplex q0 = coefficient(ode.q, 0);
    const WideComplex q1 = coefficient(ode.q, 1);
    const WideComplex q2 = coefficient(ode.q, 2);
    const WideComplex r0 = coefficient(ode.r, 0);
    const WideComplex r1 = coefficient(ode.r, 1);
    WideComplex before;
    WideComplex term = number(1.0);  // c_k z^k
    WideComplex sum = number(1.0);
    WideComplex slope;
    std::int64_t largest = 1;
    int small = 0;
    for (int k = 0; k < kMostTerms && small < 8; ++k) {
        const WideComplex n = number(k);
        const WideComplex here = p2 * n * (n - number(1.0)) + q1 * n + r0;
        const WideComplex below = q2 * (n - number(1.0)) + r1;
        const WideComplex next = -((here * term + below * before * z) * z / ((p1 * n + q0) * number(k + 1.0)));
        before = std::exchange(term, next);
        sum += term;
        const WideComplex part = term * number(k + 1.0);
        slope += part;
        largest = part.is_zero() ? largest : std::max(largest, part.exponent());
        small = part.is_zero() || part.exponent() < largest - 520 ? small + 1 : 0;
    }
    if (small < 8) {
        return {WideBall{MathError::not_implemented}, WideBall{MathError::not_implemented}};
    }
    return {WideBall{sum, largest - 470}, WideBall{slope, largest - 470} / WideBall{z}};
}

auto is_whole(Complex v) -> bool { return v.imag() == 0.0 && v.real() == std::round(v.real()); }

}  // namespace

auto confluent_heun(const ConfluentHeunEquation& equation, const ConfluentHeunPoint& start, Complex z) -> Result<ConfluentHeunPoint> {
    if (!valid(equation) || !finite(start.z) || !finite(start.value) || !finite(start.derivative) || !finite(z)) {
        return make_error<ConfluentHeunPoint>(MathError::domain_error);
    }
    const WideLinearOde ode = polynomial_form(equation);
    if (std::ranges::any_of(ode.singular, [&](const WideComplex& s) { return on_the_line(s, start.z, z) || s == WideComplex{start.z}; })) {
        return make_error<ConfluentHeunPoint>(MathError::domain_error);
    }
    return continued(equation, ode, start.z, WideComplex{start.z}, {WideBall{WideComplex{start.value}}, WideBall{WideComplex{start.derivative}}}, z);
}

auto confluent_heun_at_zero(const ConfluentHeunEquation& equation, Complex z) -> Result<ConfluentHeunPoint> {
    if (equation.form == ConfluentHeunForm::triconfluent) {
        return confluent_heun(equation, {0.0, 1.0, 0.0}, z);
    }
    const bool simple = equation.form == ConfluentHeunForm::confluent;
    const bool pole = is_whole(equation.gamma) && (simple ? equation.gamma.real() <= 0.0 : equation.gamma.real() >= 0.0);
    if (!valid(equation) || !finite(z) || equation.form == ConfluentHeunForm::doubly_confluent || pole) {
        return make_error<ConfluentHeunPoint>(MathError::domain_error);
    }
    const WideLinearOde ode = polynomial_form(equation);
    if (z == Complex{}) {
        // c_1 = -r_0 / q_0
        return rounded({WideBall{1.0}, -(WideBall{ode.r.front()} / WideBall{ode.q.front()})}, z);
    }
    if (simple && on_the_line(number(1.0), 0.0, z)) {
        return make_error<ConfluentHeunPoint>(MathError::domain_error);
    }
    const double length = std::abs(z);
    constexpr double kStart = 0.375;
    if (length <= kStart) {
        return rounded(series(ode, WideComplex{z}), z);
    }
    // A double times the exact direction stays on the line.
    const WideComplex start = WideComplex{z} * number(kStart / length);
    return continued(equation, ode, 0.0, start, series(ode, start), z);
}

}  // namespace nimblecas
