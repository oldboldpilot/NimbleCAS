// Fuzz tests for nimblecas.cayley_dickson_laws (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A law that is said to hold is tried on random elements, and the elements that are said to break one
// must break it. Annihilators are compared with products and ranks, derivations with the rule of Leibniz on
// random elements, automorphisms with the conjugations of quaternions and octonions.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.cayley_dickson_laws;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Algebra = CayleyDicksonAlgebra;
using E = CayleyDickson<BigRational>;
using enum AlgebraLaw;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

struct Case {
    E x;
    E y;
    E z;
    [[nodiscard]] auto algebra() const -> const Algebra& { return x.algebra(); }
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("[{}: {} | {} | {}]", algebra().name(), x.to_string(), y.to_string(), z.to_string());
    }
};
auto cases(std::size_t max_steps) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t steps = s.below(max_steps + 1);
        const std::uint64_t kind = s.below(3);
        std::vector<BigRational> gammas;
        for (std::size_t k = 0; k < steps; ++k) {
            const auto numerator = static_cast<std::int64_t>(s.below(7)) + 1;
            const auto denominator = static_cast<std::int64_t>(s.below(3)) + 1;
            const std::int64_t sign = kind == 0 || s.chance(0.5) ? -1 : 1;
            gammas.push_back(kind == 2 ? BigRational::make(BigInt::from_i64(sign * numerator), BigInt::from_i64(denominator)).value_or(whole(-1))
                                       : whole(sign));
        }
        const Algebra a = Algebra::make(std::move(gammas)).value_or(Algebra{});
        const auto draw = [&] {
            const double keep = s.unit();
            std::vector<BigRational> c(a.dimension());
            std::ranges::generate(c, [&] {
                const auto v = static_cast<std::int64_t>(s.below(9)) - 4;
                return whole(s.chance(keep) ? v : 0);
            });
            return E::make(a, std::move(c)).value_or(E{});
        };
        E x = draw();
        E y = draw();
        E z = draw();
        return Case{std::move(x), std::move(y), std::move(z)};
    }};
}

auto times(const Result<E>& a, const Result<E>& b) -> Result<E> {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
}
auto product_is_zero(const E& x, const E& y) -> bool { return times(x, y).transform(&E::is_zero) == true; }

// Whether the law is true of these elements. An order is not true of a nonzero x whose square is a negative
// number, nor of two elements with product 0.
auto true_of(AlgebraLaw law, const E& x, const E& y, const E& z) -> bool {
    const auto norm = [](const Result<E>& v) { return v.and_then([](const E& e) { return e.norm_squared(); }); };
    const auto division_holds = [&] { return x.is_zero() || y.is_zero() || !product_is_zero(x, y); };
    switch (law) {
        case ordered: {
            const bool negative = x.coefficients().front().is_zero() &&
                                  x.multiply(x).transform([](const E& s) { return s.coefficients().front().sign() < 0; }).value_or(false);
            return !negative && division_holds();
        }
        case commutative: return times(x, y) == times(y, x);
        case associative: return times(times(x, y), z) == times(x, times(y, z));
        case alternative: return times(times(x, x), y) == times(x, times(x, y)) && times(times(y, x), x) == times(y, times(x, x));
        case flexible: return times(times(x, y), x) == times(x, times(y, x));
        case moufang: return times(z, times(x, times(z, y))) == times(times(times(z, x), z), y);
        case power_associative: {
            const auto square = times(x, x);
            return times(square, square) == times(times(square, x), x) && times(square, x) == times(x, square);
        }
        case composition:
            return norm(times(x, y)) ==
                   zip_results(norm(x), norm(y)).transform([](const auto& n) { return std::get<0>(n).multiply(std::get<1>(n)); });
        case division: return division_holds();
    }
    return false;
}

auto laws(const Case& c, bool real) -> fuzz::Verdict {
    const auto field = real ? CoefficientField::real : CoefficientField::rational;
    return algebra_laws(c.algebra(), field)
        .transform([&](const std::vector<LawReport>& all) -> fuzz::Verdict {
            for (const LawReport& l : all) {
                const std::string name = std::format("law {}: ", static_cast<int>(l.law));
                if (algebra_law(c.algebra(), l.law, field).transform([](const LawReport& a) { return a.holds; }) != l.holds || l.reason.empty()) {
                    return name + "another answer alone";
                }
                if (l.holds && !true_of(l.law, c.x, c.y, c.z)) {
                    return name + "said to hold, but does not here";
                }
                const E one = E::scalar(c.algebra(), whole(1)).value_or(E{});
                const auto at = [&](std::size_t i) { return i < l.counterexample.size() ? l.counterexample[i] : one; };
                if (!l.holds && !l.counterexample.empty() && true_of(l.law, at(0), at(1), at(2))) {
                    return name + "the counterexample is none";
                }
                if (!l.holds && l.counterexample.empty() && l.law != division && l.law != ordered) {
                    return name + "no counterexample";
                }
            }
            return fuzz::pass();
        })
        .value_or("no answer");
}

auto annihilators(const Case& c) -> fuzz::Verdict {
    // Also of an element that has one: x of a zero product, if there is any.
    const E u = basis_zero_products(c.algebra())
                    .transform([&](const std::vector<ZeroProduct>& p) {
                        const std::size_t pick = c.y.to_string().size() * 37 % std::max(p.size(), 1UZ);
                        return p.empty() ? c.x : p[pick].x;
                    })
                    .value_or(c.x);
    for (const E& x : {c.x, u}) {
        const auto left = left_annihilator(x);
        const auto right = right_annihilator(x);
        const auto all_zero = [](const Result<std::vector<E>>& basis, const auto& is_zero) {
            return basis.transform([&](const std::vector<E>& all) {
                return std::ranges::all_of(all, [&](const E& y) { return !y.is_zero() && is_zero(y); });
            }) == true;
        };
        if (!all_zero(left, [&](const E& y) { return product_is_zero(x, y); }) || !all_zero(right, [&](const E& y) { return product_is_zero(y, x); })) {
            return "a product is not 0";
        }
        const auto size = left.transform([](const auto& b) { return b.size(); });
        const auto rank = x.left_matrix()
                              .and_then([](auto rows) { return BigMatrix::from_rows(std::move(rows)); })
                              .transform([](const BigMatrix& m) { return static_cast<std::size_t>(m.rank()); });
        if (zip_results(rank, size).transform([](const auto& p) { return std::get<0>(p) + std::get<1>(p); }) != c.algebra().dimension()) {
            return "the dimension of the annihilator";
        }
        if (c.y.divide_left(x).has_value() != (size == 0UZ)) {
            return "division by a zero divisor";
        }
    }
    return fuzz::pass();
}

auto zero_products(const Case& c) -> fuzz::Verdict {
    return basis_zero_products(c.algebra())
        .transform([](const std::vector<ZeroProduct>& all) {
            return holds(std::ranges::all_of(all, [](const ZeroProduct& p) { return !p.x.is_zero() && !p.y.is_zero() && product_is_zero(p.x, p.y); }),
                         "a product is not 0");
        })
        .value_or("no answer");
}

auto image(const BigMatrix& m, const E& x) -> Result<E> {
    std::vector<BigRational> c;
    for (std::size_t i = 0; i < m.rows(); ++i) {
        BigRational sum;
        for (std::size_t j = 0; j < m.cols(); ++j) {
            sum = sum.add(m.at(i, j).multiply(x.coefficients()[j]));
        }
        c.push_back(sum);
    }
    return E::make(x.algebra(), std::move(c));
}

auto leibniz(const Case& c) -> fuzz::Verdict {
    return derivations(c.algebra())
        .transform([&](const std::vector<BigMatrix>& basis) -> fuzz::Verdict {
            constexpr std::array kDimensions{0UZ, 0UZ, 3UZ, 14UZ, 14UZ};
            if (basis.size() != kDimensions[c.algebra().steps()]) {
                return "the dimension";
            }
            // A random combination.
            const std::size_t n = c.algebra().dimension();
            BigMatrix d = BigMatrix::zero(n, n);
            for (const auto& [k, b] : basis | std::views::enumerate) {
                const std::size_t place = static_cast<std::size_t>(k) % n;
                const BigRational factor = c.z.coefficients()[place];
                d = b.scale(factor).and_then([&](const BigMatrix& m) { return d.add(m); }).value_or(d);
            }
            const auto product = c.x.multiply(c.y).and_then([&](const E& p) { return image(d, p); });
            const auto rule = zip_results(times(image(d, c.x), c.y), times(c.x, image(d, c.y)))
                                  .and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
            if (product != rule || is_derivation(c.algebra(), d) != true) {
                return "D(x y) != D(x) y + x D(y)";
            }
            return holds(d.add(BigMatrix::identity(n)).and_then([&](const BigMatrix& m) { return is_derivation(c.algebra(), m); }) == false,
                         "D + 1 is no derivation");
        })
        .value_or("no answer");
}

// y -> x y x^-1 is an automorphism for quaternions, and for octonions exactly when x or x^3 is a number.
auto conjugations(const Case& c) -> fuzz::Verdict {
    const auto inverse = c.x.inverse();
    if (!inverse || c.algebra().steps() > 3) {
        return fuzz::skip();
    }
    const std::size_t n = c.algebra().dimension();
    std::vector<std::vector<BigRational>> rows(n);
    for (std::size_t j = 0; j < n; ++j) {
        std::ignore = times(times(c.x, E::basis(c.algebra(), j)), inverse).transform([&](const E& e) {
            for (std::size_t i = 0; i < n; ++i) {
                rows[i].push_back(e.coefficients()[i]);
            }
            return true;
        });
    }
    const auto is_number = [](const E& e) { return std::ranges::all_of(e.coefficients() | std::views::drop(1), &BigRational::is_zero); };
    const bool expected = c.algebra().steps() <= 2 || is_number(c.x) || c.x.pow(3).transform(is_number) == true;
    return holds(BigMatrix::from_rows(std::move(rows)).and_then([&](const BigMatrix& m) { return is_automorphism(c.algebra(), m); }) == expected,
                 "y -> x y x^-1");
}

auto nucleus(const Case& c) -> fuzz::Verdict {
    return zip_results(nucleus_units(c.algebra()), centre_units(c.algebra()))
        .transform([&](const auto& p) -> fuzz::Verdict {
            const auto& inner = std::get<0>(p);
            const auto& centre = std::get<1>(p);
            const std::size_t n = c.algebra().dimension();
            if (inner.size() != (c.algebra().steps() <= 2 ? n : 1) || centre.size() != (c.algebra().steps() <= 1 ? n : 1)) {
                return "the dimension";
            }
            for (const std::size_t i : inner) {
                const auto e = E::basis(c.algebra(), i);
                if (times(times(e, c.x), c.y) != times(e, times(c.x, c.y))) {
                    return "a unit of the nucleus does not associate";
                }
                if (std::ranges::contains(centre, i) && times(e, c.x) != times(c.x, e)) {
                    return "a unit of the centre does not commute";
                }
            }
            return fuzz::pass();
        })
        .value_or("no answer");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.cayley_dickson_laws", 60)
        .law("algebra_law", laws, cases(5), fuzz::Arbitrary<bool>::make())
        .law("algebra_laws", laws, cases(3), fuzz::Arbitrary<bool>::make())
        .law("left_annihilator", annihilators, cases(4))
        .law("right_annihilator", annihilators, cases(4))
        .law("basis_zero_products", zero_products, cases(4))
        .law("derivations", leibniz, cases(4))
        .law("is_derivation", leibniz, cases(3))
        .law("is_automorphism", conjugations, cases(3))
        .law("nucleus_units", nucleus, cases(5))
        .law("centre_units", nucleus, cases(5))
        .run();
}
