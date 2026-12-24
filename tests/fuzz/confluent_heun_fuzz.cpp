// Fuzz tests for nimblecas.confluent_heun (Code Policy Rule 76).
// The laws are Abel's formula for the Wronskian, the exchange of the points 0 and 1, the way through a third point, and the
// functions of Kummer and Gauss, which the module does not use.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.confluent_heun;
import nimblecas.hypergeometric_functions;
import nimblecas.special;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;
using Point = ConfluentHeunPoint;

namespace {

auto close(Complex a, Complex b, double tolerance, double size) -> bool { return std::abs(a - b) <= tolerance * size; }
auto verdict(bool holds, std::string_view what) -> fuzz::Verdict { return holds ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
// The equation of this form, without the parameters that it does not have.
auto equation(std::int64_t form, const std::vector<Complex>& p) -> ConfluentHeunEquation {
    const auto which = static_cast<ConfluentHeunForm>(form);
    const bool last = which == ConfluentHeunForm::triconfluent;
    return {which, p.front(), p.at(1), p.at(2), last ? Complex{} : p.at(3), which == ConfluentHeunForm::confluent ? p.back() : Complex{}};
}
auto usable(const Point& p) -> bool { return std::abs(p.value) < 1e140 && std::abs(p.derivative) < 1e140; }

// w_1 w_2' - w_1' w_2 = exp(-int Q / P) times its value at the start. The line does not go around a singular point, so
// that the principal logarithms of the ratios are right.
auto wronskian(std::int64_t form, const std::vector<Complex>& p, Complex a, Complex z) -> fuzz::Verdict {
    const ConfluentHeunEquation e = equation(form, p);
    return zip_results(confluent_heun(e, {a, 1.0, 0.0}, z), confluent_heun(e, {a, 0.0, 1.0}, z)).transform([&](const auto& v) {
        const auto& [first, second] = v;
        if (!usable(first) || !usable(second)) {
            return fuzz::skip();
        }
        const Complex zero = std::log(z / a);
        const Complex exponent = e.form == ConfluentHeunForm::confluent          ? -e.gamma * zero - e.delta * std::log((z - 1.0) / (a - 1.0)) - e.epsilon * (z - a)
                                 : e.form == ConfluentHeunForm::doubly_confluent ? e.delta * (1.0 / z - 1.0 / a) - e.gamma * zero - (z - a)
                                 : e.form == ConfluentHeunForm::biconfluent      ? e.gamma * zero + e.delta * (z - a) + (z * z - a * a) / 2.0
                                                                                 : -e.gamma * (z * z - a * a) / 2.0 - (z * z * z - a * a * a) / 3.0;
        const Complex left = first.value * second.derivative;
        const Complex right = first.derivative * second.value;
        const Complex want = std::exp(exponent);
        const double size = std::abs(left) + std::abs(right) + std::abs(want) * (1.0 + 10.0 * std::abs(exponent) + std::norm(z) + std::norm(a));
        return verdict(close(left - right, want, 1e-13, size), "the Wronskian");
    }).value_or(fuzz::skip());
}
// A stop in the middle of the line, where the value is rounded: its error is transferred with the two basic solutions.
auto stop(std::int64_t form, const std::vector<Complex>& p, Point start, Complex z) -> fuzz::Verdict {
    const ConfluentHeunEquation e = equation(form, p);
    const Complex middle = start.z + 0.5 * (z - start.z);
    return zip_results(confluent_heun(e, start, z), confluent_heun(e, start, middle)).and_then([&](const auto& v) {
        const auto& [whole, half] = v;
        return zip_results(confluent_heun(e, half, z), confluent_heun(e, {middle, 1.0, 0.0}, z), confluent_heun(e, {middle, 0.0, 1.0}, z)).transform([&](const auto& w) {
            const auto& [rest, first, second] = w;
            const double size = std::abs(half.value * first.value) + std::abs(half.derivative * second.value) + std::abs(whole.value);
            // The rounding of the middle leaves the line of the other two by as much as a rounding error of z.
            const double shift = (std::abs(half.derivative) + std::abs(half.value)) * std::abs(middle) * (std::abs(first.value) + std::abs(second.value) + std::abs(first.derivative) + std::abs(second.derivative));
            return !std::isfinite(size + shift) ? fuzz::skip() : verdict(close(rest.value, whole.value, 1e-14, size + shift), "a stop on the line");
        });
    }).value_or(fuzz::skip());
}
// z -> 1 - z exchanges gamma and delta, and gives -epsilon, -alpha and q - alpha. z is a multiple of 1 / 64.
auto exchanged(const std::vector<Complex>& p, Point start, Complex z) -> fuzz::Verdict {
    const ConfluentHeunEquation e = equation(0, p);
    const ConfluentHeunEquation other{e.form, e.q - e.alpha, -e.alpha, e.delta, e.gamma, -e.epsilon};
    return zip_results(confluent_heun(e, start, z), confluent_heun(other, {1.0 - start.z, start.value, -start.derivative}, 1.0 - z)).transform([](const auto& v) {
        const auto& [a, b] = v;
        return verdict(close(a.value, b.value, 1e-15, std::abs(a.value)) && close(a.derivative, -b.derivative, 1e-15, std::abs(a.derivative)), "the exchange of 0 and 1");
    }).value_or(fuzz::skip());
}
auto known(Complex a, Complex b, Complex c, Complex epsilon, Complex z) -> fuzz::Verdict {
    const auto same = [](const Result<Point>& w, const Result<Complex>& f, Complex factor, std::string_view what) {
        return zip_results(w, f).transform([&](const auto& v) {
            const Complex want = std::get<1>(v) * factor;
            return verdict(!std::isfinite(std::abs(want)) || close(std::get<0>(v).value, want, 1e-12, std::abs(want) + 1e-3 * std::abs(factor)), what);
        }).value_or(fuzz::skip());
    };
    const Result<Complex> gamma = complex_gamma(c);
    return gamma.transform([&](Complex g) {
        // The parameters are multiples of 1 / 64, so that the products are exact.
        const auto kummer = same(confluent_heun_at_zero({ConfluentHeunForm::confluent, a * epsilon, a * epsilon, c, 0.0, epsilon}, z), olver_m(a, c, -epsilon * z), g, "Kummer's function");
        const auto gauss = same(confluent_heun_at_zero({ConfluentHeunForm::confluent, -a * b, 0.0, c, a + b + 1.0 - c, 0.0}, z), olver_f(a, b, c, z), g, "Gauss's function");
        return kummer && kummer != fuzz::skip() ? kummer : gauss == fuzz::skip() ? kummer : gauss;
    }).value_or(fuzz::skip());
}

}  // namespace

auto main() -> int {
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto parameter = fuzz::mixed(fuzz::complex_of(grid(300), zero), fuzz::complex_of(grid(250), grid(250)), 0.5);
    const auto parameters = fuzz::vectors_of(parameter, 5, 5);
    const auto z = fuzz::complex_of(grid(250), grid(250));
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto loose = fuzz::mixed(z, any, 0.1);
    const auto form = fuzz::integers(0, 3);
    const auto start = fuzz::mapped(fuzz::vectors_of(z, 3, 3), [](const std::vector<Complex>& v) { return Point{v.front(), v.at(1), v.back()}; });
    const auto wild_start = fuzz::mapped(fuzz::vectors_of(loose, 3, 3), [](const std::vector<Complex>& v) { return Point{v.front(), v.at(1), v.back()}; });
    const auto wild_equation = fuzz::mapped(fuzz::vectors_of(loose, 6, 6), [](const std::vector<Complex>& v) {
        const auto which = static_cast<std::int64_t>(std::abs(v.front().real()) * 4.0) % 5;
        ConfluentHeunEquation e = equation(which, {v.at(1), v.at(2), v.at(3), v.at(4), v.back()});
        return e;
    });
    return fuzz::Suite("fuzz: nimblecas.confluent_heun", 40)
        .function("confluent_heun", wronskian, form, parameters, z, z)
        .function("confluent_heun", stop, form, parameters, start, z)
        .function("confluent_heun", exchanged, parameters, start, z)
        .function("confluent_heun_at_zero", known, parameter, parameter, parameter, parameter, z)
        .function("confluent_heun", confluent_heun, wild_equation, wild_start, loose)
        .function("confluent_heun_at_zero", confluent_heun_at_zero, wild_equation, loose)
        .run();
}
