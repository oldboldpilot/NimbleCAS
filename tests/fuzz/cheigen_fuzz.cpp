// Fuzz tests for nimblecas.cheigen.
// @author Olumuyiwa Oluwasanmi
//
// Every answer against the trace of the matrix and of its square, and triangular matrices
// against their diagonal. The general route may refuse; it may not answer wrongly.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.complex;
import nimblecas.cmatrix;
import nimblecas.cheigen;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Value = std::complex<double>;

[[nodiscard]] auto pick(const Ints& v, std::size_t i) -> std::int64_t {
    return v.empty() ? 0 : v.at(i % v.size());
}

struct Built {
    ComplexMatrix m;
    std::vector<std::vector<Value>> d;
};

// kind 0 Hermitian, 1 skew-Hermitian, 2 upper triangular, 3 anything.
[[nodiscard]] auto make(const Ints& v, std::size_t n, std::int64_t kind) -> Built {
    std::vector<std::vector<Value>> d(n, std::vector<Value>(n));
    std::size_t k = 0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const auto re = static_cast<double>(pick(v, k++));
            const auto im = static_cast<double>(pick(v, k++));
            d.at(i).at(j) = {re, im};
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            if (kind == 0) {
                d.at(i).at(j) = i == j ? Value{d.at(i).at(i).real(), 0.0}
                                       : std::conj(d.at(j).at(i));
            } else if (kind == 1) {
                d.at(i).at(j) = i == j ? Value{0.0, d.at(i).at(i).imag()}
                                       : -std::conj(d.at(j).at(i));
            } else if (kind == 2 && i != j) {
                d.at(i).at(j) = 0.0;
            }
        }
    }
    std::vector<std::vector<Complex>> rows;
    for (const auto& row : d) {
        std::vector<Complex> out;
        for (const Value& z : row) {
            out.push_back(Complex::make(
                Rational::from_int(static_cast<std::int64_t>(z.real())),
                Rational::from_int(static_cast<std::int64_t>(z.imag()))));
        }
        rows.push_back(out);
    }
    return {ComplexMatrix::from_rows(rows).value_or(ComplexMatrix::zero(1, 1)), d};
}

[[nodiscard]] auto traces_match(const Built& b, const std::vector<Value>& values) -> bool {
    Value first{};
    Value second{};
    for (const Value& z : values) {
        first += z;
        second += z * z;
    }
    Value trace{};
    Value square{};
    for (std::size_t i = 0; i < b.d.size(); ++i) {
        trace += b.d.at(i).at(i);
        for (std::size_t j = 0; j < b.d.size(); ++j) {
            square += b.d.at(i).at(j) * b.d.at(j).at(i);
        }
    }
    return values.size() == b.d.size() && std::abs(first - trace) < 1e-5 &&
           std::abs(second - square) < 1e-3;
}

auto spectrum(const Ints& v, std::int64_t dim, std::int64_t kind) -> fuzz::Verdict {
    const Built b = make(v, static_cast<std::size_t>(dim), kind);
    const auto values = eigenvalues(b.m);
    if (!values) {
        if (values != std::unexpected(MathError::not_implemented)) {
            return "refused";
        }
        return kind < 2 ? fuzz::Verdict{"a normal matrix not solved"} : fuzz::skip();
    }
    if (!traces_match(b, *values)) {
        std::string got;
        for (const Value& z : *values) {
            got += std::format("({},{}) ", z.real(), z.imag());
        }
        return "the traces differ: " + got;
    }
    if (kind == 2) {
        for (std::size_t i = 0; i < b.d.size(); ++i) {
            const Value want = b.d.at(i).at(i);
            if (std::ranges::none_of(*values, [&](const Value& z) {
                    return std::abs(z - want) < 1e-3;
                })) {
                return "a diagonal entry is missing";
            }
        }
    }
    if (kind != 0) {
        return fuzz::pass();
    }
    const auto real = hermitian_eigenvalues(b.m);
    if (!real || !std::ranges::is_sorted(*real) || real->size() != b.d.size()) {
        return "hermitian_eigenvalues";
    }
    std::vector<Value> as_complex;
    for (const double x : *real) {
        as_complex.emplace_back(x, 0.0);
    }
    return traces_match(b, as_complex) ? fuzz::pass() : fuzz::Verdict{"hermitian traces"};
}

}  // namespace

auto main() -> int {
    const auto ints = fuzz::vectors_of(fuzz::integers(-6, 6), 1, 32);
    const auto sides = fuzz::integers(0, 4);
    const auto kinds = fuzz::integers(0, 3);
    const auto tolerances = fuzz::one_of(std::vector<double>{1e-12, 0.0, 1.0, -1.0});
    const auto iterations = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 1000, std::numeric_limits<std::size_t>::max()});

    return fuzz::Suite("fuzz: nimblecas.cheigen", 500)
        .function("hermitian_eigenvalues",
                  [](const Ints& v, std::int64_t n, std::int64_t kind, double tol,
                     std::size_t it) {
                      return hermitian_eigenvalues(
                          make(v, static_cast<std::size_t>(n), kind).m, tol, it);
                  },
                  ints, sides, kinds, tolerances, iterations)
        .function("eigenvalues",
                  [](const Ints& v, std::int64_t n, std::int64_t kind, double tol,
                     std::size_t it) {
                      return eigenvalues(make(v, static_cast<std::size_t>(n), kind).m, tol, it)
                          .transform([](const std::vector<Value>& z) {
                              std::vector<double> out;
                              for (const Value& x : z) {
                                  out.push_back(x.real());
                                  out.push_back(x.imag());
                              }
                              return out;
                          });
                  },
                  ints, sides, kinds, tolerances, iterations)
        .law("spectrum", spectrum, ints, fuzz::integers(1, 4), kinds)
        .run();
}
