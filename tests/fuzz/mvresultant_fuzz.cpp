// Fuzz tests for nimblecas.mvresultant (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references: values at rational points, the determinants that define the subresultants (by
// nimblecas.bigmatrix), the univariate discriminant of nimblecas.bigresultant, and the product rules of
// contents, resultants and discriminants.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigresultant;
import nimblecas.bigmatrix;
import nimblecas.mvpoly;
import nimblecas.mvresultant;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::int64_t>;
using List = std::vector<MvPoly>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto ratio(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }

// The verdict on the value of a result; these arguments are small, so an error is a failure.
template <typename T, typename F>
auto on(const Result<T>& result, F check) -> fuzz::Verdict {
    return result.transform([&](const T& value) -> fuzz::Verdict { return check(value); }).value_or(fuzz::Verdict{"refused"});
}

// Each code is one term: a coefficient n/d and exponents of x (to 3), y and z (to 2).
auto poly(const Codes& codes) -> MvPoly {
    std::vector<MvTerm> terms;
    for (const std::int64_t c : codes) {
        const Monomial m{.powers = {{"x", static_cast<std::size_t>(c % 4)}, {"y", static_cast<std::size_t>(c / 4 % 3)}, {"z", static_cast<std::size_t>(c / 12 % 3)}}};
        terms.push_back({.mon = m, .coeff = ratio(c / 36 % 9 - 4, 1 + c / 324 % 3)});
    }
    return MvPoly::from_terms(std::move(terms));
}
// The value at a point, with x given.
auto at(const MvPoly& p, const BigRational& x) -> BigRational {
    return p.evaluate({{"x", x}, {"y", ratio(3, 2)}, {"z", ratio(-5, 7)}}).value_or(BigRational{});
}
// p at that point as a polynomial in x with `size` coefficients, low degree first.
auto specialized(const MvPoly& p, std::size_t size) -> std::vector<BigRational> {
    std::vector<BigRational> out(size);
    for (const MvTerm& t : p.terms()) {
        BigRational& to = out.at(t.mon.degree_in("x"));
        to = to.add(at(MvPoly::from_terms({{t.mon.without_var("x"), t.coeff}}), q(0)));
    }
    return out;
}

auto coefficients(const Codes& codes) -> fuzz::Verdict {
    const MvPoly p = poly(codes);
    return on(coefficients_in(p, "x"), [&](const List& c) {
        const bool free = std::ranges::all_of(c, [](const MvPoly& x) { return x.degree_in("x") == 0; });
        const bool ends = p.is_zero() ? c.empty() : c.size() == p.degree_in("x") + 1 && !c.back().is_zero();
        const bool lead = leading_coefficient_in(p, "x") == (c.empty() ? MvPoly{} : c.back());
        return holds(free && ends && lead && from_coefficients(c, "x") == p, "coefficients");
    });
}
auto replacement(const Codes& codes, const Codes& other, std::int64_t n, std::int64_t d) -> fuzz::Verdict {
    const MvPoly p = poly(codes);
    const MvPoly r = poly(other);
    const BigRational x = ratio(n, d);
    const auto number = on(replace_variable(p, "x", x), [&](const MvPoly& v) { return holds(v.degree_in("x") == 0 && at(v, q(0)) == at(p, x), "a number for x"); });
    return number ? number : on(replace_variable(p, "x", r), [&](const MvPoly& v) { return holds(at(v, x) == at(p, at(r, x)), "a polynomial for x"); });
}
auto numeric(const Codes& codes) -> fuzz::Verdict {
    const MvPoly p = poly(codes);
    const MvPoly whole = primitive_integer(p);
    BigInt g;
    bool integers = true;
    for (const MvTerm& t : whole.terms()) {
        integers = integers && t.coeff.is_integer();
        g = BigInt::gcd(g, t.coeff.numerator());
    }
    const bool form = p.is_zero() ? whole.is_zero() && numeric_content(p).is_zero() : integers && g == BigInt::from_i64(1) && whole.leading_coeff().sign() > 0;
    return holds(form && whole.scalar_mul(numeric_content(p)) == p, "numeric content");
}
auto contents(const Codes& codes, const Codes& other) -> fuzz::Verdict {
    const MvPoly p = poly(codes);
    const MvPoly f = replace_variable(poly(other), "x", q(1)).value_or(MvPoly{});  // free of x
    return on(zip_results(content_in(p, "x"), primitive_part_in(p, "x"), content_in(p * f, "x")), [&](const auto& all) {
        const auto& [c, part, product] = all;
        return holds(c.degree_in("x") == 0 && c * part == p && c == c.monic() && product == (c * f).monic() && (p.is_zero() || content_in(part, "x") == MvPoly::one()), "content");
    });
}
auto pseudo(const Codes& a, const Codes& b) -> fuzz::Verdict {
    const MvPoly pa = poly(a);
    const MvPoly pb = poly(b);
    const auto result = pseudo_divide(pa, pb, "x");
    if (pb.is_zero()) {
        return holds(!result, "divided by 0");
    }
    const std::size_t m = pa.degree_in("x");
    const std::size_t n = pb.degree_in("x");
    return on(result, [&](const PseudoDivision& d) {
        const bool low = d.remainder.is_zero() || n == 0 || d.remainder.degree_in("x") < n;
        const bool power = d.power == (pa.is_zero() || m < n ? 0 : m - n + 1);
        return holds(low && power && (n > 0 || d.remainder.is_zero()) && leading_coefficient_in(pb, "x").pow(d.power) * pa == d.quotient * pb + d.remainder, "the identity");
    });
}

// S_j from its definition at the point: the coefficient of x^k is the determinant of the first m + n - 2 j - 1 columns
// and the column of x^k of the rows x^i a and x^i b, columns by falling power.
auto defined(const std::vector<BigRational>& a, const std::vector<BigRational>& b, std::size_t j, std::size_t k) -> Result<BigRational> {
    const std::size_t m = a.size() - 1;
    const std::size_t n = b.size() - 1;
    std::vector<std::vector<BigRational>> rows;
    const auto add_rows = [&](const std::vector<BigRational>& p, std::size_t count) {
        for (std::size_t shift = count; shift-- > 0;) {
            const auto entry = [&](std::size_t power) { return power >= shift && power - shift < p.size() ? p.at(power - shift) : BigRational{}; };
            std::vector<BigRational> row;
            for (std::size_t column = 0; column + 1 < m + n - 2 * j; ++column) {
                row.push_back(entry(m + n - j - 1 - column));
            }
            row.push_back(entry(k));
            rows.push_back(std::move(row));
        }
    };
    add_rows(a, n - j);
    add_rows(b, m - j);
    return BigMatrix::from_rows(std::move(rows)).and_then([](const BigMatrix& s) { return s.determinant(); });
}
auto determinants(const Codes& a, const Codes& b) -> fuzz::Verdict {
    const MvPoly pa = poly(a);
    const MvPoly pb = poly(b);
    if (pa.is_zero() || pb.is_zero()) {
        return holds(subresultants(pa, pb, "x") == std::unexpected(MathError::domain_error) && resultant_in(pa, pb, "x") == MvPoly{}, "0");
    }
    const auto x = specialized(pa, pa.degree_in("x") + 1);
    const auto y = specialized(pb, pb.degree_in("x") + 1);
    return on(zip_results(subresultants(pa, pb, "x"), principal_subresultants(pa, pb, "x")), [&](const auto& both) -> fuzz::Verdict {
        const auto& [chain, principal] = both;
        if (chain.size() != std::min(x.size(), y.size()) - 1 || principal.size() != chain.size()) {
            return "the number of subresultants";
        }
        for (std::size_t j = 0; j < chain.size(); ++j) {
            if (chain.at(j).degree_in("x") > j) {
                return "the degree";
            }
            const auto have = specialized(chain.at(j), j + 1);
            for (std::size_t k = 0; k <= j; ++k) {
                if (defined(x, y, j, k) != have.at(k)) {
                    return std::format("S_{} at x^{}", j, k);
                }
            }
            if (at(principal.at(j), q(0)) != have.back()) {
                return "a principal coefficient";
            }
        }
        return holds(chain.empty() || resultant_in(pa, pb, "x") == chain.front(), "S_0");
    });
}
auto products(const Codes& a, const Codes& b, const Codes& c) -> fuzz::Verdict {
    const MvPoly pa = poly(a);
    const MvPoly pb = poly(b);
    const MvPoly pc = poly(c);
    return on(zip_results(resultant_in(pa * pb, pc, "x"), resultant_in(pa, pc, "x"), resultant_in(pb, pc, "x")), [](const auto& r) {
        return holds(std::get<0>(r) == std::get<1>(r) * std::get<2>(r), "res(a b, c)");
    });
}
auto discriminants(const Codes& a, const Codes& b) -> fuzz::Verdict {
    const MvPoly pa = poly(a);
    const MvPoly pb = poly(b);
    if (pa.degree_in("x") == 0) {
        return holds(discriminant_in(pa, "x") == std::unexpected(MathError::domain_error), "free of x");
    }
    const auto one = on(discriminant_in(pa, "x"), [&](const MvPoly& d) {
        const auto c = specialized(pa, pa.degree_in("x") + 1);
        return c.back().is_zero() ? fuzz::pass() : holds(discriminant(BigRationalPoly::from_coeffs(c)) == at(d, q(0)), "the value at a point");
    });
    if (one || pb.degree_in("x") == 0) {
        return one;
    }
    return on(zip_results(discriminant_in(pa * pb, "x"), discriminant_in(pa, "x"), discriminant_in(pb, "x"), resultant_in(pa, pb, "x")), [](const auto& r) {
        const auto& [ab, da, db, mixed] = r;
        return holds(ab == da * db * mixed * mixed, "disc(a b)");
    });
}

}  // namespace

auto main() -> int {
    const auto codes = [](std::size_t most) { return fuzz::vectors_of(fuzz::integers(0, 971), 0, most); };
    const auto top = fuzz::integers(-6, 6);
    const auto bottom = fuzz::integers(1, 5);
    return fuzz::Suite("fuzz: nimblecas.mvresultant", 200)
        .function("coefficients_in", coefficients, codes(8))
        .function("from_coefficients", coefficients, codes(8))
        .function("leading_coefficient_in", coefficients, codes(8))
        .function("replace_variable", replacement, codes(6), codes(3), top, bottom)
        .function("primitive_integer", numeric, codes(6))
        .function("numeric_content", numeric, codes(6))
        .function("content_in", contents, codes(5), codes(3))
        .function("primitive_part_in", contents, codes(5), codes(3))
        .function("pseudo_divide", pseudo, codes(5), codes(4))
        .function("subresultants", determinants, codes(5), codes(5))
        .function("principal_subresultants", determinants, codes(4), codes(5))
        .function("resultant_in", products, codes(3), codes(2), codes(3))
        .function("discriminant_in", discriminants, codes(3), codes(3))
        .run();
}
