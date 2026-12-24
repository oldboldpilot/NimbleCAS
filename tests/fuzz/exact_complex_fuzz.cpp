// Fuzz tests for nimblecas.exact_complex (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Polynomials are built from known zeros, and everything is compared with values at a point, which are exact.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.exact_complex;

using namespace nimblecas;

namespace {

using Zeros = std::vector<std::int64_t>;  // n stands for (n mod 5 - 2) + (n / 5 - 2) i
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto number(std::int64_t n) -> ExactComplex { return exact_complex(n % 5 - 2, n / 5 - 2); }
auto with_zeros(const Zeros& zeros) -> ExactComplexPoly {
    return std::ranges::fold_left(zeros, ExactComplexPoly{{exact_complex(1)}}, [](const ExactComplexPoly& p, std::int64_t n) { return p * ExactComplexPoly{{-number(n), exact_complex(1)}}; });
}
auto counted(const Zeros& zeros, std::int64_t n) -> std::int64_t { return std::ranges::count(zeros, n); }

auto polynomials(const Zeros& a, const Zeros& b, std::int64_t at, std::int64_t lead) -> fuzz::Verdict {
    const ExactComplex x = number(at) * exact_complex(3, 1);
    const ExactComplexPoly p = with_zeros(a).scaled(number(lead));
    const ExactComplexPoly q = with_zeros(b);
    if ((p + q).at(x) != p.at(x) + q.at(x) || (p - q).at(x) != p.at(x) - q.at(x) || (p * q).at(x) != p.at(x) * q.at(x)) {
        return "sum or product";
    }
    if (p.divide(q).transform([&](const auto& r) { return r.first * q + r.second == p && r.second.degree() < std::max<std::int64_t>(q.degree(), 1); }) != true) {
        return "division";
    }
    Zeros shared;
    for (std::int64_t n = 0; n < 25; ++n) {
        shared.insert(shared.end(), static_cast<std::size_t>(std::min(counted(a, n), counted(b, n))), n);
    }
    if (!p.is_zero() && common_divisor(p, q) != with_zeros(shared)) {
        return "the common divisor";
    }
    std::int64_t k = 0;
    for (const ExactComplexPoly& factor : by_multiplicity(p)) {
        ++k;
        Zeros exactly;
        for (std::int64_t n = 0; n < 25; ++n) {
            if (counted(a, n) == k) {
                exactly.push_back(n);
            }
        }
        if (factor != with_zeros(exactly)) {
            return "the zeros by multiplicity";
        }
    }
    // The reversed polynomial is z^n conj(p) on the circle.
    const auto fifth = [](std::int64_t v) { return BigRational::make(BigInt::from_i64(v), BigInt::from_i64(5)).value_or(BigRational{}); };
    const ExactComplex on{fifth(3), fifth(-4)};
    const std::int64_t n = std::max<std::int64_t>(p.degree(), 0) + 1;
    ExactComplex power = exact_complex(1);
    for (std::int64_t j = 0; j < n; ++j) {
        power = power * on;
    }
    const bool reversed = p.reversed(n).transform([&](const ExactComplexPoly& r) { return r.at(on); }) == power * p.at(on).conjugate();
    return holds((p * q).derivative() == p.derivative() * q + p * q.derivative() && reversed, "the derivative or the reversed polynomial");
}

auto quotients(const Zeros& a, const Zeros& b, std::int64_t at, std::int64_t lead) -> fuzz::Verdict {
    const ExactComplexQuotient f{with_zeros(a).scaled(number(lead)), with_zeros(b)};
    const ExactComplex x = number(at);
    const auto simple = reduced(f);
    if (f.denominator.at(x).is_zero()) {
        return holds(value_at(f, x) == std::unexpected(MathError::division_by_zero) && taylor_series(f, x, 3) == std::unexpected(MathError::division_by_zero), "a pole");
    }
    if (simple.and_then([&](const ExactComplexQuotient& g) { return value_at(g, x); }) != value_at(f, x) || simple.and_then(reduced) != simple ||
        simple.transform([](const ExactComplexQuotient& g) { return common_divisor(g.numerator, g.denominator).degree(); }) != std::int64_t{0}) {
        return "lowest terms";
    }
    const ExactComplexPoly factor{{exact_complex(1, 7), exact_complex(2)}};
    if (reduced({f.numerator * factor, f.denominator * factor}) != simple) {
        return "equal functions";
    }
    // The series times the denominator is the numerator.
    const auto series = [&](const ExactComplexPoly& p) { return taylor_series({p, ExactComplexPoly{{exact_complex(1)}}}, x, 6).value_or(std::vector<ExactComplex>{}); };
    return holds(taylor_series(f, x, 6).transform([&](const std::vector<ExactComplex>& c) {
        std::vector<ExactComplex> product = (ExactComplexPoly{c} * ExactComplexPoly{series(f.denominator)}).coefficients();
        product.resize(6);
        return product == series(f.numerator) && c.front() == value_at(f, x);
    }) == true, "the Taylor series");
}

auto numbers(std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    const ExactComplex x = number(a);
    const ExactComplex y = number(b);
    // Different numbers and polynomials have different texts.
    if ((x == y) != (x.to_string() == y.to_string()) || (x == y) != (ExactComplexPoly{{y, x}}.to_string() == ExactComplexPoly{{y, y}}.to_string())) {
        return "the text";
    }
    if (y.is_zero()) {
        return holds(y.inverse() == std::unexpected(MathError::division_by_zero), "1 / 0");
    }
    return holds(y.inverse().transform([&](const ExactComplex& i) { return i * y; }) == exact_complex(1) && (x * y).conjugate() == x.conjugate() * y.conjugate() && (x * y).norm() == x.norm().multiply(y.norm()) &&
                     std::abs((x * y).to_double() - x.to_double() * y.to_double()) < 1e-12, "the field");
}

}  // namespace

auto main() -> int {
    const auto zeros = fuzz::vectors_of(fuzz::integers(0, 24), 0, 5);
    const auto one = fuzz::integers(0, 24);
    return fuzz::Suite("nimblecas.exact_complex", 100)
        .law("exact_complex", numbers, one, one)
        .law("common_divisor", polynomials, zeros, zeros, one, one)
        .law("by_multiplicity", polynomials, zeros, zeros, one, one)
        .law("reduced", quotients, zeros, zeros, one, one)
        .law("value_at", quotients, zeros, zeros, one, one)
        .law("taylor_series", quotients, zeros, zeros, one, one)
        .run();
}
