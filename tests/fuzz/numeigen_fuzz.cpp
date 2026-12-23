// Fuzz tests for nimblecas.numeigen.
// @author Olumuyiwa Oluwasanmi
//
// The spectrum against the symmetric functions of the matrix, and companion matrices of
// polynomials with known roots, at any scale.

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.numeigen;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Values = std::vector<std::complex<double>>;

[[nodiscard]] auto cell(const std::vector<double>& m, std::size_t cols, std::size_t i,
                        std::size_t j) -> double {
    return std::span{m}.subspan(i * cols).subspan(j).front();
}

// The sum of the eigenvalues is the trace, the sum of their squares the trace of A^2.
auto traces(const Ints& v, std::int64_t dim, std::int64_t kind, std::int64_t shift)
    -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(dim);
    std::vector<double> a;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const std::size_t from = kind == 1 ? std::min(i, j) * 5 + std::max(i, j) : i * n + j;
            double x = v.empty() ? 0.0 : static_cast<double>(v.at(from % v.size()));
            if ((kind == 2 && i > j) || (kind == 3 && i != j)) {
                x = 0.0;
            }
            a.push_back(x);
        }
    }
    const double unit = std::pow(10.0, static_cast<double>(shift));
    std::vector<double> scaled = a;
    for (double& x : scaled) {
        x *= unit;
    }
    const auto values = eigenvalues_qr(scaled, n);
    if (!values) {
        return values == std::unexpected(MathError::not_implemented) ? fuzz::skip()
                                                                     : fuzz::Verdict{"refused"};
    }
    if (values->size() != n) {
        return "not n eigenvalues";
    }
    std::complex<double> first{};
    std::complex<double> second{};
    for (const auto& z : *values) {
        first += z / unit;
        second += (z / unit) * (z / unit);
    }
    double trace = 0.0;
    double square = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        trace += cell(a, n, i, i);
        for (std::size_t j = 0; j < n; ++j) {
            square += cell(a, n, i, j) * cell(a, n, j, i);
        }
    }
    const double size = 1.0 + static_cast<double>(n * n) * 100.0;
    return std::abs(first - trace) <= 1e-7 * size && std::abs(second - square) <= 1e-6 * size
               ? fuzz::pass()
               : fuzz::Verdict{std::format("sums {} and {} for {} and {}", first.real(),
                                           second.real(), trace, square)};
}

// Distinct whole roots are found again.
auto roots(const Ints& v, std::int64_t degree) -> fuzz::Verdict {
    std::vector<std::int64_t> want;
    for (const std::int64_t x : v) {
        if (std::ssize(want) < degree && !std::ranges::contains(want, x)) {
            want.push_back(x);
        }
    }
    std::vector<std::int64_t> c{1};
    for (const std::int64_t r : want) {
        std::vector<std::int64_t> next(c.size() + 1, 0);
        for (std::size_t i = 0; i < c.size(); ++i) {
            next.at(i + 1) += c.at(i);
            next.at(i) -= r * c.at(i);
        }
        c = next;
    }
    std::vector<Rational> exact;
    for (const std::int64_t x : c) {
        exact.push_back(Rational::from_int(x));
    }
    const auto found = companion_eigenvalues(RationalPoly::from_coeffs(exact));
    if (!found || found->size() != want.size()) {
        return "not as many roots as the degree";
    }
    for (const std::int64_t r : want) {
        const auto near = [r](const std::complex<double>& z) {
            return std::abs(z - static_cast<double>(r)) < 1e-5;
        };
        if (std::ranges::none_of(*found, near)) {
            return std::format("the root {} is missing", r);
        }
    }
    return fuzz::pass();
}

[[nodiscard]] auto shown(const Result<Values>& r) {
    return r.transform([](const Values& v) {
        std::vector<double> out;
        for (const auto& z : v) {
            out.push_back(z.real());
            out.push_back(z.imag());
        }
        return out;
    });
}

}  // namespace

auto main() -> int {
    const auto ints = fuzz::vectors_of(fuzz::integers(-9, 9), 1, 25);
    const auto sides = fuzz::integers(1, 6);
    const auto kinds = fuzz::integers(0, 3);
    const auto shifts = fuzz::one_of(std::vector<std::int64_t>{-300, -8, 0, 8, 300});
    const auto values = fuzz::vectors_of(
        fuzz::one_of(std::vector<double>{0.0, 1.0, -1.0, 3.0, 1e-200, 1e200, 1.7e308,
                                         std::numeric_limits<double>::quiet_NaN()}),
        4, 4);
    const auto tolerances = fuzz::one_of(std::vector<double>{1e-12, 0.0, 1.0, -1.0});
    const auto iterations = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 1000, std::numeric_limits<std::size_t>::max()});
    const auto whole = fuzz::vectors_of(fuzz::integers(-6, 6), 1, 6);

    return fuzz::Suite("fuzz: nimblecas.numeigen", 500)
        .function("eigenvalues_qr",
                  [](const std::vector<double>& a, double tol, std::size_t it) {
                      return shown(eigenvalues_qr(a, 2, tol, it));
                  },
                  values, tolerances, iterations)
        .function("companion_eigenvalues",
                  [](const std::vector<std::int64_t>& c, double tol, std::size_t it) {
                      std::vector<Rational> exact;
                      for (const std::int64_t x : c) {
                          exact.push_back(Rational::from_int(x));
                      }
                      return shown(companion_eigenvalues(RationalPoly::from_coeffs(exact),
                                                         tol, it));
                  },
                  whole, tolerances, iterations)
        .law("traces", traces, ints, sides, kinds, shifts)
        .law("roots", roots, whole, sides)
        .run();
}
