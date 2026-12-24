// Fuzz tests for nimblecas.wide_pencil (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The equation itself, multiplied out; the bisection of nimblecas.wide_tridiagonal for real parameters; conjugates; and that
// different branches stay different, which a step onto a wrong branch would break.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.wide_tridiagonal;
import nimblecas.wide_pencil;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

// The matrices of ce_n for even n (0), of period 2 pi (1), and rows (nu + 2 k)^2 to both sides (2).
auto pencil(std::int64_t kind, std::size_t index, double nu) {
    return [kind, index, nu](std::size_t rows) {
        const double side = kind == 2 ? static_cast<double>(rows / 2) : 0.0;
        WidePencil m{{}, std::vector<WideReal>(rows), std::vector<WideReal>(rows, WideReal{1.0}), index + static_cast<std::size_t>(side), kind == 2};
        for (const std::size_t i : std::views::iota(0uz, rows)) {
            const WideReal k = WideReal{kind == 2 ? nu : kind == 1 ? 1.0 : 0.0} + WideReal{2.0 * (static_cast<double>(i) - side)};
            m.fixed.push_back(k * k);
        }
        if (kind == 0) {
            m.coupling.front() = wide_sqrt(WideReal{2.0});
        } else if (kind == 1) {
            m.slope.front() = WideReal{1.0};
        }
        return m;
    };
}
auto found(std::int64_t kind, std::int64_t index, double nu, Complex p) { return pencil_eigenpair(pencil(kind, static_cast<std::size_t>(index), nu), WideComplex{p}, 40); }

auto solves(std::int64_t kind, std::int64_t index, double nu, Complex p) -> fuzz::Verdict {
    return found(kind, index, nu, p).transform([&](const WideComplexEigenpair& e) {
        const std::size_t rows = e.vector.size();
        const WidePencil m = pencil(kind, static_cast<std::size_t>(index), nu)(rows);
        const WideComplex x{p};
        const std::int64_t scale = std::max<std::int64_t>({e.value.exponent(), x.exponent(), 12});
        const std::int64_t size = std::ranges::max(e.vector | std::views::transform([](const WideComplex& v) { return v.exponent(); }));
        WideComplex before;
        WideReal coupling;
        bool good = true;
        for (const std::size_t i : std::views::iota(0uz, rows - 1)) {
            const WideComplex& v = e.vector.at(i);
            const WideComplex row = WideComplex{coupling} * x * before + (WideComplex{m.fixed.at(i)} + x * WideComplex{m.slope.at(i)} - e.value) * v + WideComplex{m.coupling.at(i)} * x * e.vector.at(i + 1);
            good = good && row.exponent() < scale + size - 400;
            before = v;
            coupling = m.coupling.at(i);
        }
        return holds(good, "not an eigenvector");
    }).value_or(fuzz::skip());
}
auto real_parameter(std::int64_t kind, std::int64_t index, double p) -> fuzz::Verdict {
    const auto make = pencil(kind, static_cast<std::size_t>(index), 0.0);
    const auto t = [&](std::size_t rows) {
        const WidePencil m = make(rows);
        WideTridiagonal out;
        WideReal coupling;
        for (const std::size_t i : std::views::iota(0uz, rows)) {
            out.below.push_back(coupling);
            out.diagonal.push_back(m.fixed.at(i) + WideReal{p} * m.slope.at(i));
            coupling = WideReal{p} * m.coupling.at(i);
            out.above.push_back(coupling);
        }
        return out;
    };
    const auto sorted = tridiagonal_limit(t, [&](const WideTridiagonal& m) { return tridiagonal_eigenpair(m, static_cast<std::size_t>(index)); }, 40);
    return zip_results(found(kind, index, 0.0, p), sorted).transform([](const auto& v) {
        const auto& [a, b] = v;
        const WideComplex off = a.value - WideComplex{b.value};
        return holds(off.exponent() < std::max<std::int64_t>(b.value.exponent(), 8) - 400, "not the eigenvalue of this number");
    }).value_or(fuzz::Verdict{"refused"});
}
auto branches(std::int64_t kind, double nu, Complex p) -> fuzz::Verdict {
    if (p.real() != 0.0 && std::abs(p.real()) < 1e-10 * std::abs(p)) {
        return fuzz::skip();  // beside the cuts on the imaginary axis
    }
    std::vector<Complex> values;
    for (const std::int64_t i : std::views::iota(0, 6)) {
        const auto v = found(kind, i, nu, p).and_then([](const WideComplexEigenpair& e) { return e.value.rounded(); });
        const auto mirrored = found(kind, i, nu, std::conj(p)).and_then([](const WideComplexEigenpair& e) { return e.value.rounded(); });
        if (v != mirrored.transform([](Complex w) { return std::conj(w); }) && p.imag() != 0.0) {
            return "the conjugate";
        }
        if (!v) {
            return fuzz::skip();
        }
        values.push_back(v.value_or(Complex{}));
    }
    for (const std::size_t i : std::views::iota(0uz, values.size())) {
        for (const std::size_t j : std::views::iota(0uz, i)) {
            if (std::abs(values.at(i) - values.at(j)) < 1e-10 * (1.0 + std::abs(values.at(i)))) {
                return std::format("the branches {} and {} are equal: {} + {} i", j, i, values.at(i).real(), values.at(i).imag());
            }
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto kinds = fuzz::integers(0, 2);
    const auto index = fuzz::integers(0, 9);
    const auto nu = fuzz::reals(0.05, 0.95);
    const auto part = fuzz::mixed(fuzz::reals(-30.0, 30.0), fuzz::reals(-3.0, 3.0), 0.5);
    const auto p = fuzz::mixed(fuzz::complex_of(part, part), fuzz::complex_of(fuzz::reals(0.0, 0.0), part), 0.2);
    return fuzz::Suite("fuzz: nimblecas.wide_pencil", 40)
        .law("pencil_eigenpair", solves, kinds, index, nu, p)
        .law("pencil_eigenpair_real", real_parameter, fuzz::integers(0, 1), index, fuzz::reals(-300.0, 300.0))
        .law("pencil_eigenpair_branches", branches, kinds, nu, p)
        .run();
}
