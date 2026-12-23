// Fuzz tests for nimblecas.quantum_stochastic (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.complex;
import nimblecas.cmatrix;
import nimblecas.fuzz;
import nimblecas.quantum_stochastic;

using namespace nimblecas;

namespace {

using M = ComplexMatrix;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto draw(fuzz::Source& source, std::int64_t lo, std::int64_t hi) -> std::int64_t { return fuzz::integers(lo, hi).draw(source); }
auto number(fuzz::Source& source) -> Complex {
    const auto re = draw(source, -2, 2);
    return Complex::make(Rational::from_int(re), Rational::from_int(draw(source, -2, 2)));
}
auto matrix(fuzz::Source& source, std::size_t size) -> M {
    std::vector<std::vector<Complex>> rows(size, std::vector<Complex>(size));
    std::ranges::for_each(rows, [&](auto& row) { std::ranges::generate(row, [&] { return number(source); }); });
    return M::from_rows(rows).value();
}
auto differential(fuzz::Source& source, std::size_t channels, std::size_t size) -> QuantumDifferential {
    QuantumDifferential out;
    for (std::size_t a = 0; a <= channels; ++a) {
        auto& row = out.coefficients.emplace_back();
        for (std::size_t b = 0; b <= channels; ++b) {
            row.push_back(matrix(source, size));
        }
    }
    return out;
}
// A permutation of the n * size places with phases, each phase a power of i or (3 + 4 i) / 5: unitary as one matrix, with
// blocks that do not commute.
auto scattering(fuzz::Source& source, std::size_t channels, std::size_t size) -> OperatorBlock {
    std::vector<std::size_t> images(channels * size);
    std::ranges::iota(images, std::size_t{0});
    for (std::size_t i = images.size(); i > 1; --i) {
        std::swap(images.at(i - 1), images.at(static_cast<std::size_t>(draw(source, 0, static_cast<std::int64_t>(i) - 1))));
    }
    const std::vector<Complex> phases{Complex::from_int(1), Complex::i(), Complex::from_int(-1), Complex::make(Rational::make(3, 5).value(), Rational::make(4, 5).value())};
    std::vector<std::vector<std::vector<std::vector<Complex>>>> entries(
        channels, std::vector<std::vector<std::vector<Complex>>>(channels, std::vector<std::vector<Complex>>(size, std::vector<Complex>(size))));
    for (const auto& [place, image] : std::views::enumerate(images)) {
        const auto p = static_cast<std::size_t>(place);
        entries.at(p / size).at(image / size).at(p % size).at(image % size) = phases.at(static_cast<std::size_t>(draw(source, 0, 3)));
    }
    OperatorBlock out(channels);
    for (auto&& [row, blocks] : std::views::zip(out, entries)) {
        std::ranges::transform(blocks, std::back_inserter(row), [](const auto& b) { return M::from_rows(b).value(); });
    }
    return out;
}
auto system(fuzz::Source& source, std::size_t channels, std::size_t size) -> OpenSystem {
    OpenSystem out;
    out.scattering = scattering(source, channels, size);
    for (std::size_t i = 0; i < channels; ++i) {
        out.coupling.push_back(matrix(source, size));
    }
    const auto a = matrix(source, size);
    out.hamiltonian = a.add(a.adjoint().value()).value();
    return out;
}
struct Shape {
    std::size_t channels;
    std::size_t size;
};
auto shape(fuzz::Source& source, std::int64_t least = 0) -> Shape {
    const auto channels = static_cast<std::size_t>(draw(source, least, 2));
    return {.channels = channels, .size = static_cast<std::size_t>(draw(source, 1, 2))};
}
auto minus(const QuantumDifferential& a, const QuantumDifferential& b) -> QuantumDifferential {
    QuantumDifferential out;
    for (const auto& [x, y] : std::views::zip(a.coefficients, b.coefficients)) {
        auto& row = out.coefficients.emplace_back();
        std::ranges::transform(x, y, std::back_inserter(row), [](const M& p, const M& r) { return p.subtract(r).value(); });
    }
    return out;
}

auto algebra(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto [channels, size] = shape(source);
    const auto f = differential(source, channels, size);
    const auto g = differential(source, channels, size);
    const auto h = differential(source, channels, size);
    const auto times = [](const auto& a, const auto& b) { return quantum_ito_product(a, b).value(); };
    const auto adjoint = [](const auto& a) { return quantum_adjoint(a).value(); };
    // Associative, distributive, and (F G)^+ = G^+ F^+. The defects of F and F^+ are exchanged.
    return holds(times(times(f, g), h) == times(f, times(g, h)) && minus(times(f, g), times(f, h)) == times(f, minus(g, h)) &&
                     adjoint(times(f, g)) == times(adjoint(g), adjoint(f)) && adjoint(adjoint(f)) == f &&
                     isometry_defect(f) == coisometry_defect(adjoint(f)) && adjoint(isometry_defect(f).value()) == isometry_defect(f).value(),
                 "the algebra of Ito");
}
auto unitarity(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto [channels, size] = shape(source);
    const auto s = system(source, channels, size);
    const auto f = unitary_equation(s).value();
    if (is_unitary_equation(f) != true || open_system(f) != s) {
        return "the equation of a system";
    }
    // Another coefficient makes it fail, unless it is a change of the energy.
    auto other = f;
    M& changed = other.coefficients.at(static_cast<std::size_t>(draw(source, 0, static_cast<std::int64_t>(channels)))).at(0);
    changed = changed.add(M::identity(size)).value();
    if (is_unitary_equation(other) != false || open_system(other).has_value()) {
        return "a change is not seen";
    }
    if (channels == 0) {
        return fuzz::pass();
    }
    // The product of the evolutions of two systems, one after the other.
    const auto t = system(source, channels, size);
    const auto u = system(source, channels, size);
    const auto joined = [](const auto& a, const auto& b) { return series_connection(a, b).value(); };
    const auto st = joined(s, t);
    for (std::size_t i = 0; i < channels; ++i) {
        M coupling = t.coupling.at(i);
        for (std::size_t j = 0; j < channels; ++j) {
            coupling = coupling.add(t.scattering.at(i).at(j).multiply(s.coupling.at(j)).value()).value();
        }
        if (coupling != st.coupling.at(i)) {
            return "L of a series";
        }
    }
    return holds(joined(st, u) == joined(s, joined(t, u)), "a series is associative");
}
auto flow(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto [channels, size] = shape(source);
    const auto s = system(source, channels, size);
    const auto f = unitary_equation(s).value();
    const auto x = matrix(source, size);
    const auto y = matrix(source, size);
    const auto tx = quantum_flow(f, x).value();
    const auto ty = quantum_flow(f, y).value();
    if (tx.coefficients.front().front() != heisenberg_generator(s, x).value()) {
        return "the generator";
    }
    // The flow is a homomorphism: T(X Y) = T(X) Y + X T(Y) + T(X) T(Y).
    const auto product = quantum_ito_product(tx, ty).value();
    const auto txy = quantum_flow(f, x.multiply(y).value()).value();
    for (std::size_t a = 0; a <= channels; ++a) {
        for (std::size_t b = 0; b <= channels; ++b) {
            const auto want = tx.coefficients.at(a).at(b).multiply(y)->add(x.multiply(ty.coefficients.at(a).at(b)).value())->add(product.coefficients.at(a).at(b)).value();
            if (txy.coefficients.at(a).at(b) != want) {
                return "the product rule of the flow";
            }
        }
    }
    // Trace(r G(X)) = trace(G'(r) X).
    const auto trace = [&](const M& a, const M& b) {
        const auto ab = a.multiply(b).value();
        Complex sum;
        for (std::size_t i = 0; i < size; ++i) {
            sum = sum.add(ab.at(i, i)).value();
        }
        return sum;
    };
    return holds(trace(y, heisenberg_generator(s, x).value()) == trace(master_equation(s, y).value(), x) &&
                     heisenberg_generator(s, M::identity(size)) == M::zero(size, size),
                 "duality");
}
auto misfits(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto [channels, size] = shape(source);
    const auto f = differential(source, channels, size);
    const auto g = differential(source, channels, size + 1);
    auto s = system(source, channels, size);
    const auto x = matrix(source, size + 1);
    s.coupling.push_back(matrix(source, size));
    auto ragged = f;
    ragged.coefficients.front().pop_back();
    return holds(!quantum_ito_product(f, g) && !quantum_flow(f, x) && !unitary_equation(s) && !heisenberg_generator(s, x) && !master_equation(s, x) &&
                     !series_connection(s, s) && !quantum_adjoint(ragged) && !isometry_defect(ragged) && !coisometry_defect(ragged) && !open_system(ragged),
                 "sizes that do not fit");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.quantum_stochastic", 100)
        .function("quantum_ito_product", algebra, seeds)
        .function("quantum_adjoint", algebra, seeds)
        .function("isometry_defect", algebra, seeds)
        .function("coisometry_defect", algebra, seeds)
        .function("is_unitary_equation", unitarity, seeds)
        .function("unitary_equation", unitarity, seeds)
        .function("open_system", unitarity, seeds)
        .function("series_connection", unitarity, seeds)
        .function("quantum_flow", flow, seeds)
        .function("heisenberg_generator", flow, seeds)
        .function("master_equation", flow, seeds)
        .law("shapes", misfits, seeds)
        .run();
}
