// Fuzz tests for nimblecas.parameter_integrals (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.quadrature;
import nimblecas.fuzz;
import nimblecas.parameter_integrals;

using namespace nimblecas;

namespace {

using fuzz::Verdict;

const Expr kX = Expr::symbol("x");
const Expr kT = Expr::symbol("t");
const Expr kInf = Expr::apply("inf", {});
const Expr kMinusInf = Expr::apply("neg_inf", {});
auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto call(std::string name, const Expr& u) -> Expr { return Expr::apply(std::move(name), {u}); }

struct Case {
    ParameterIntegral integral;
    ParameterRange range;
};
// One of the kinds that the interface names.
auto draw(std::int64_t kind, std::int64_t k, std::int64_t a, std::int64_t b) -> Case {
    const Expr growth = num(a) * kT + num(b);
    const Rational zero = Rational::from_int(0);
    const auto over = [&](const Expr& f, const Expr& from, const Expr& to) { return ParameterIntegral{f, "x", "t", from, to}; };
    const Expr power = k == 0 ? num(1) : Expr::power(kX, num(k));
    switch (kind) {
        case 0: return {over(power * call("exp", -(growth * kX)), num(0), kInf), {zero}};
        case 1: return {over(power * call("exp", -(growth * kX)) * call(k % 2 == 0 ? "sin" : "cos", num(b) * kX), num(0), kInf), {zero}};
        case 2: return {over(Expr::power(kX, growth) * (k == 0 ? num(1) : Expr::power(call("ln", kX), num(k))), num(0), num(1)), {zero}};
        case 3: return {over(power * call("exp", -(growth * kX * kX)), k % 2 == 0 ? kMinusInf : num(0), kInf), {zero}};
        case 4: return {over(call("exp", -(num(b) * kX * kX)) * (k % 2 == 0 ? call("cos", growth * kX) : kX * call("sin", growth * kX)), num(0), kInf), {zero}};
        case 5: return {over(Expr::power(num(a) * kX * kX + growth, num(-1 - k)), kMinusInf, kInf), {zero}};
        case 6: return {over(num(1) / ((num(a) * kX * kX + kT * kT) * (kX * kX + num(b))), num(0), kInf), {zero}};
        case 7: return {over((num(k) + num(b) * call("cos", kX)) / (num(a) + num(1) + kT * call("cos", kX)), num(0), Expr::symbol("pi")), {zero, Rational::from_int(1)}};
        default: return {over(power * call("sin", growth * kX) + kT * kX, num(0), num(b)), {zero}};
    }
}
auto forms(std::int64_t kind, std::int64_t k, std::int64_t a, std::int64_t b, double t) -> Verdict {
    const Case c = draw(kind, k, a, b);
    const auto form = parameter_integral_form(c.integral, c.range);
    if (!form) {
        return "refused";
    }
    const auto exact = eval_double(*form, "t", t);
    const auto direct = parameter_integral_at(c.integral, t);
    if (!direct) {
        return fuzz::skip();
    }
    return exact && std::abs(*exact - direct->value) <= 1e-7 * (1.0 + std::abs(*exact)) ? fuzz::pass()
                                                                                     : Verdict{std::format("{} is not {}: {}", exact.value_or(std::nan("")), direct->value, form->to_string())};
}
// Leibniz's derivative against a central difference, with limits that move.
auto leibniz(std::int64_t kind, std::int64_t k, std::int64_t a, std::int64_t b, double t) -> Verdict {
    const Expr f = kind == 0 ? call("exp", num(a) * kX * kT / num(4)) : kind == 1 ? call("sin", num(a) * kX + kT * kT) : Expr::power(num(1) + kX * kX + kT * kT, num(-1 - k));
    const ParameterIntegral i{f, "x", "t", num(b) * kT - num(1), kT * kT + num(k)};
    const double h = 1e-3;
    const auto at = [&](double s) { return parameter_integral_at(i, s).transform([](const QuadratureResult& q) { return q.value; }).value_or(std::nan("")); };
    const double difference = (8.0 * (at(t + h) - at(t - h)) - (at(t + 2 * h) - at(t - 2 * h))) / (12.0 * h);
    const auto exact = leibniz_derivative_at(i, t);
    return exact && std::abs(exact->value - difference) <= 1e-5 * (1.0 + std::abs(difference)) ? fuzz::pass() : Verdict{std::format("{} is not {}", exact ? exact->value : 0.0, difference)};
}
// The technique gives back the logarithms and the arc tangent of the classic examples.
auto feynman(std::int64_t kind, std::int64_t a, std::int64_t b, double t) -> Verdict {
    const Expr late = num(a) * kT;
    ParameterIntegral i{num(0), "x", "t", num(0), kInf};
    std::optional<IntegralAnchor> anchor;
    Expr want = num(0);
    if (kind == 0) {
        i.integrand = (call("exp", -(late * kX)) - call("exp", -(num(a * b) * kX))) / kX;
        anchor = IntegralAnchor{num(b), num(0)};
        want = call("ln", num(b) / kT);
    } else if (kind == 1) {
        i.integrand = (Expr::power(kX, late) - num(1)) / call("ln", kX);
        i.upper = num(1);
        want = call("ln", late + num(1));
    } else {
        i.integrand = call("exp", -(kT * kX)) * call("sin", num(b) * kX) / kX;
        want = Expr::symbol("pi") / num(2) - call("atan", kT / num(b));
    }
    const auto found = feynman_integral(i, {Rational::from_int(0)}, anchor);
    const auto value = found.and_then([&](const FeynmanIntegral& v) { return eval_double(v.value, "t", t); });
    const auto exact = eval_double(want, "t", t);
    return value && exact && std::abs(*value - *exact) < 1e-9 ? fuzz::pass() : Verdict{found ? found->value.to_string() : "refused"};
}
auto identities(std::int64_t n, std::int64_t a, double t) -> Verdict {
    const Expr rate = kT + num(a);
    const auto found = differentiate_identity({{call("exp", -(rate * kX)), "x", "t", num(0), kInf}, num(1) / rate}, static_cast<std::size_t>(n));
    const auto exact = found.and_then([&](const IntegralIdentity& i) { return eval_double(i.value, "t", t); });
    const auto direct = found.and_then([&](const IntegralIdentity& i) { return parameter_integral_at(i.integral, t); });
    return exact && direct && std::abs(*exact - direct->value) <= 1e-7 * (1.0 + std::abs(*exact)) ? fuzz::pass() : Verdict{"not the integral"};
}

}  // namespace

auto main() -> int {
    const auto few = fuzz::integers(0, 4);
    const auto positive = fuzz::integers(1, 3);
    const auto inside = fuzz::reals(0.1, 0.9);
    return fuzz::Suite("parameter_integrals", 40)
        .function("parameter_integral_form", forms, fuzz::integers(0, 8), few, positive, positive, inside)
        .function("leibniz_derivative_at", leibniz, fuzz::integers(0, 2), few, positive, positive, fuzz::reals(-1.5, 1.5))
        .function("feynman_integral", feynman, fuzz::integers(0, 2), positive, positive, inside)
        .function("differentiate_identity", identities, few, positive, inside)
        .function("parameter_integral_at", [](std::int64_t k, double t) { return parameter_integral_at({Expr::power(kX, num(k)) * kT, "x", "t", num(0), kT}, t).transform([](const auto& q) { return q.value; }); }, few, inside)
        .function("leibniz_derivative", [](std::int64_t k, double t) {
            return leibniz_derivative({Expr::power(kX, num(k)) * kT, "x", "t", num(0), kT}).and_then([&](const LeibnizDerivative& d) { return eval_double(d.boundary, "t", t); }); }, few, inside)
        .run();
}
