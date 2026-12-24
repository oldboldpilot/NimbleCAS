// Fuzz tests for nimblecas.solve (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the polynomial itself and Vieta: every root must satisfy it, and the
// product of (x - root) over all roots must give it back. The radicals are evaluated here, with
// principal branches, in complex double arithmetic.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.ratpoly;
import nimblecas.solve;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

using Complex = std::complex<double>;

auto value(const Expr& e) -> std::optional<Complex> {
    return std::visit(
        [](const auto& n) -> std::optional<Complex> {
            using Node = std::remove_cvref_t<decltype(n)>;
            if constexpr (std::same_as<Node, ConstantNode>) {
                return std::visit(
                    [](const auto& v) -> Complex {
                        if constexpr (requires { v.first; }) {
                            return static_cast<double>(v.first) / static_cast<double>(v.second);
                        } else {
                            return static_cast<double>(v);
                        }
                    },
                    n.value);
            } else if constexpr (requires { n.terms; }) {
                Complex sum{};
                for (const Expr& t : n.terms) {
                    const auto v = value(t);
                    if (!v) {
                        return std::nullopt;
                    }
                    sum += *v;
                }
                return sum;
            } else if constexpr (requires { n.factors; }) {
                Complex product{1.0};
                for (const Expr& t : n.factors) {
                    const auto v = value(t);
                    if (!v) {
                        return std::nullopt;
                    }
                    product *= *v;
                }
                return product;
            } else if constexpr (requires { n.base; n.exponent; }) {
                const auto base = value(n.base);
                const auto exponent = value(n.exponent);
                if (!base || !exponent) {
                    return std::nullopt;
                }
                if (std::abs(*base) == 0.0) {
                    return exponent->real() > 0 ? std::optional{Complex{}} : std::nullopt;
                }
                return std::pow(*base, *exponent);
            } else {
                return std::nullopt;
            }
        },
        e.node().value);
}

// Product of (x - z) times the leading coefficient, against p.
auto rebuilds(const RationalPoly& p, const Result<std::vector<Root>>& roots) -> fuzz::Verdict {
    if (!roots) {
        if (p.is_zero()) {
            return roots == std::unexpected(MathError::domain_error) ? fuzz::pass()
                                                            : fuzz::Verdict{"zero polynomial"};
        }
        return fuzz::skip();
    }
    std::vector<Complex> all;
    for (const Root& r : *roots) {
        const auto z = value(r.value);
        if (!z || !std::isfinite(z->real()) || !std::isfinite(z->imag())) {
            return std::format("a root of {} has no value: {}", p.to_string(), r.value.to_string());
        }
        const std::uint64_t times = r.multiplicity.value_or(1);
        for (std::uint64_t k = 0; k < times; ++k) {
            all.push_back(*z);
        }
    }
    if (p.degree() < 1) {
        return all.empty() ? fuzz::pass() : fuzz::Verdict{"roots of a constant"};
    }
    if (all.size() != static_cast<std::size_t>(p.degree())) {
        return std::format("{} roots of {}", all.size(), p.to_string());
    }
    const auto real = [](const Rational& r) {
        return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
    };
    std::vector<Complex> built{Complex{real(p.leading_coefficient())}};
    double size = std::abs(built.front());
    for (const Complex& z : all) {
        built.insert(built.begin(), Complex{});
        std::transform(built.begin() + 1, built.end(), built.begin(), built.begin(),
                               [z](const Complex& high, const Complex& low) {
                                   return low - z * high;
                               });
        size *= 1.0 + std::abs(z);
    }
    auto got = built.begin();
    for (const Rational& c : p.coefficients()) {
        if (std::abs(*got++ - real(c)) > 1e-6 * size) {
            return std::format("the roots of {} do not give it back", p.to_string());
        }
    }
    return fuzz::pass();
}

auto satisfies(const RationalPoly& p) -> fuzz::Verdict { return rebuilds(p, solve_poly(p)); }

// Products of factors of degree 1 to 4 (and 5), repeats included.
auto composed(const std::vector<std::int64_t>& picks, const Rational& lead) -> fuzz::Verdict {
    const auto poly = [](std::initializer_list<std::int64_t> c) {
        std::vector<Rational> out;
        for (const std::int64_t v : c) {
            out.push_back(Rational::from_int(v));
        }
        return RationalPoly::from_coeffs(std::move(out));
    };
    const std::vector<RationalPoly> pieces{
        poly({0, 1}),          poly({-3, 2}),       poly({1, 0, 1}),       poly({-2, 0, 1}),
        poly({1, 1, 1}),       poly({-1, -1, 1}),   poly({-2, 0, 0, 1}),   poly({1, -3, 0, 1}),
        poly({-1, -1, 0, 1}),  poly({5, 2, 0, 1}),  poly({1, 0, 0, 0, 1}), poly({-2, 0, 0, 0, 1}),
        poly({1, 1, 0, 0, 1}), poly({1, 0, -10, 0, 1}), poly({-1, 3, 2, 0, 1}),
        poly({-1, -1, 0, 0, 0, 1})};
    Result<RationalPoly> p = RationalPoly::constant(lead);
    for (const std::int64_t i : picks) {
        p = p->multiply(pieces.at(static_cast<std::size_t>(i)));
        if (!p) {
            return fuzz::skip();
        }
    }
    if (p->is_zero()) {
        return fuzz::skip();
    }
    const auto roots = solve_poly(*p);
    if (!roots) {
        return std::format("refused {}: {}", p->to_string(), to_string_view(roots.error()));
    }
    return rebuilds(*p, roots);
}

auto settings(const RationalPoly& p, double tol, std::size_t max_iter) -> Result<std::size_t> {
    return solve_poly(p, tol, max_iter).transform(&std::vector<Root>::size);
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::rational_polys(5, fuzz::small_rationals(6));
    const auto any = fuzz::mixed(small, fuzz::Arbitrary<RationalPoly>::make(), 0.3);
    const auto tolerance = fuzz::mixed(
        fuzz::one_of(std::vector<double>{1e-12, 1e-8, 1e-3}), fuzz::any_real(), 0.3);
    const auto iterations = fuzz::Arbitrary<std::size_t>::make();
    // x^5 - x - 1 has no radicals: it reaches the numerical solver and its two settings.
    const auto quintic = fuzz::one_of(std::vector<RationalPoly>{RationalPoly::from_coeffs(
        {Rational::from_int(-1), Rational::from_int(-1), Rational::from_int(0),
         Rational::from_int(0), Rational::from_int(0), Rational::from_int(1)})});
    return fuzz::Suite("fuzz: nimblecas.solve", 150)
        .function("solve_poly", settings, fuzz::mixed(any, quintic, 0.3), tolerance, iterations)
        .law("satisfies", satisfies, small)
        .law("composed", composed, fuzz::vectors_of(fuzz::integers(0, 15), 1, 3),
             fuzz::small_rationals(5))
        .run();
}
