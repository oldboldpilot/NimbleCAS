// Fuzz domains for the exact and symbolic types -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.matrix;
import nimblecas.ratpoly;
import nimblecas.symbolic;

namespace nimblecas::fuzz {
namespace {

[[nodiscard]] auto rational_or_zero(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value_or(Rational::from_int(0));
}

[[nodiscard]] auto rationals_from(Domain<std::int64_t> top, Domain<std::int64_t> bottom)
    -> Domain<Rational> {
    return {.draw =
                [=](Source& s) {
                    const std::int64_t n = top.draw(s);
                    return s.chance(0.5) ? Rational::from_int(n)
                                         : rational_or_zero(n, bottom.draw(s));
                },
            .simpler =
                [=](const Rational& r) {
                    std::vector<Rational> out;
                    if (!r.is_integer()) {
                        out.push_back(Rational::from_int(r.numerator() / r.denominator()));
                        out.push_back(Rational::from_int(r.numerator()));
                    }
                    for (const std::int64_t n : top.simpler(r.numerator())) {
                        out.push_back(rational_or_zero(n, r.denominator()));
                    }
                    return out;
                }};
}

[[nodiscard]] auto rows_of(const Matrix& m) -> std::vector<std::vector<Rational>> {
    std::vector<std::vector<Rational>> rows(m.rows());
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            rows[i].push_back(m.at(i, j));
        }
    }
    return rows;
}

[[nodiscard]] auto draw_expression(Source& s, int depth) -> Expr {
    const auto child = [&] { return draw_expression(s, depth - 1); };
    if (depth <= 0 || s.chance(0.25)) {
        switch (s.below(6)) {
            case 0:
            case 1:
                return Expr::symbol("x");
            case 2:
                return Expr::symbol("y");
            case 3:
                return Expr::rational(static_cast<std::int64_t>(s.below(19)) - 9,
                                      static_cast<std::int64_t>(s.below(9)) + 1)
                    .value_or(Expr::integer(0));
            default:
                return Expr::integer(static_cast<std::int64_t>(s.below(13)) - 4);
        }
    }
    switch (s.below(8)) {
        case 0:
        case 1:
        case 2: {
            auto a = child();
            auto b = child();
            return Expr::sum({std::move(a), std::move(b)});
        }
        case 3:
        case 4: {
            auto a = child();
            auto b = child();
            return Expr::product({std::move(a), std::move(b)});
        }
        case 5:
            return Expr::power(child(), Expr::integer(static_cast<std::int64_t>(s.below(6)) - 2));
        case 6:
            return Expr::power(child(), child());
        default: {
            static constexpr std::array<std::string_view, 6> kNames{"sin", "cos",  "exp",
                                                                    "log", "sqrt", "atan"};
            return Expr::apply(std::string{kNames.at(s.below(kNames.size()))}, {child()});
        }
    }
}

// The parts of an expression are simpler than it.
[[nodiscard]] auto parts(const Expr& e) -> std::vector<Expr> {
    std::vector<Expr> out;
    if (e.size() > 1) {
        out = {Expr::integer(0), Expr::integer(1), Expr::symbol("x")};
    }
    std::visit(
        [&](const auto& node) {
            if constexpr (requires { node.terms; }) {
                out.append_range(node.terms);
            } else if constexpr (requires { node.factors; }) {
                out.append_range(node.factors);
            } else if constexpr (requires { node.args; }) {
                out.append_range(node.args);
            } else if constexpr (requires { node.base; node.exponent; }) {
                out.push_back(node.base);
                out.push_back(node.exponent);
            }
        },
        e.node().value);
    return out;
}

}  // namespace

auto coefficients() -> Domain<std::int64_t> {
    using Limits = std::numeric_limits<std::int64_t>;
    return mixed(integers(-12, 12),
                 one_of(std::vector<std::int64_t>{Limits::min(), Limits::min() + 1, Limits::max(),
                                                  3037000500, -3037000500}),
                 0.04);
}

auto big_integers(std::size_t max_digits) -> Domain<BigInt> {
    const auto read = [](std::string_view text) {
        return BigInt::from_string(text).value_or(BigInt::from_i64(0));
    };
    return {.draw =
                [=](Source& s) {
                    if (s.chance(0.4)) {
                        return BigInt::from_i64(static_cast<std::int64_t>(s.below(41)) - 20);
                    }
                    if (s.chance(0.2)) {
                        // Next to a power of 2^32, where carries and borrows run through limbs.
                        const auto power = BigInt::from_i64(2).pow(32 * (1 + s.below(4)));
                        const auto near = BigInt::from_i64(static_cast<std::int64_t>(s.below(3)) - 1);
                        return s.chance(0.5) ? power.add(near) : power.add(near).negate();
                    }
                    std::string text = s.chance(0.5) ? "-1" : "1";
                    for (std::size_t n = s.below(max_digits); n > 0; --n) {
                        text += static_cast<char>('0' + s.below(10));
                    }
                    return read(text);
                },
            .simpler =
                [=](const BigInt& v) {
                    const std::string text = v.abs().to_string();
                    std::vector<BigInt> out;
                    if (v.is_negative()) {
                        out.push_back(v.abs());
                    }
                    if (text.size() > 1) {
                        out.push_back(read(text.substr(0, text.size() / 2)));
                        out.push_back(read(text.substr(0, text.size() - 1)));
                    } else if (!v.is_zero()) {
                        out.push_back(v.abs().subtract(BigInt::from_i64(1)));
                    }
                    return out;
                }};
}

auto rationals() -> Domain<Rational> { return rationals_from(coefficients(), coefficients()); }

auto small_rationals(std::int64_t bound) -> Domain<Rational> {
    return rationals_from(integers(-bound, bound), integers(1, bound));
}

auto big_rationals(std::size_t max_digits) -> Domain<BigRational> {
    const auto part = big_integers(max_digits);
    return {.draw =
                [=](Source& s) {
                    const auto n = part.draw(s);
                    return s.chance(0.4) ? BigRational::from_bigint(n)
                                         : BigRational::make(n, part.draw(s))
                                               .value_or(BigRational::from_bigint(n));
                },
            .simpler =
                [=](const BigRational& r) {
                    std::vector<BigRational> out;
                    if (!r.is_integer()) {
                        out.push_back(BigRational::from_bigint(r.numerator()));
                    }
                    for (const auto& n : part.simpler(r.numerator())) {
                        out.push_back(BigRational::make(n, r.denominator()).value_or(r));
                    }
                    return out;
                }};
}

auto rational_polys(std::size_t max_degree, Domain<Rational> coefficient)
    -> Domain<RationalPoly> {
    const auto list = vectors_of(std::move(coefficient), 0, max_degree + 1);
    return {.draw = [=](Source& s) { return RationalPoly::from_coeffs(list.draw(s)); },
            .simpler =
                [=](const RationalPoly& p) {
                    std::vector<RationalPoly> out;
                    const auto c = p.coefficients();
                    for (auto& simpler : list.simpler({c.begin(), c.end()})) {
                        out.push_back(RationalPoly::from_coeffs(std::move(simpler)));
                    }
                    return out;
                }};
}

auto matrices(std::size_t min_rows, std::size_t max_rows, std::size_t min_cols,
              std::size_t max_cols, Domain<Rational> element) -> Domain<Matrix> {
    return {.draw =
                [=](Source& s) {
                    const std::size_t rows = min_rows + s.below(max_rows - min_rows + 1);
                    const std::size_t cols = min_cols + s.below(max_cols - min_cols + 1);
                    std::vector<std::vector<Rational>> data(rows);
                    for (auto& row : data) {
                        for (std::size_t j = 0; j < cols; ++j) {
                            row.push_back(element.draw(s));
                        }
                    }
                    // Repeated rows make the singular matrices that random ones never are.
                    if (rows > 1 && s.chance(0.25)) {
                        data.back() = data.front();
                    }
                    return Matrix::from_rows(std::move(data)).value_or(Matrix::identity(1));
                },
            .simpler =
                [=](const Matrix& m) {
                    std::vector<Matrix> out;
                    const auto rows = rows_of(m);
                    for (std::size_t i = 0; i < m.rows(); ++i) {
                        for (std::size_t j = 0; j < m.cols(); ++j) {
                            for (const Rational& e : element.simpler(m.at(i, j))) {
                                auto changed = rows;
                                changed[i][j] = e;
                                if (auto next = Matrix::from_rows(std::move(changed))) {
                                    out.push_back(*std::move(next));
                                }
                            }
                        }
                    }
                    return out;
                }};
}

auto square_matrices(std::size_t max_size, Domain<Rational> element) -> Domain<Matrix> {
    auto out = matrices(1, 1, 1, 1, element);
    out.draw = [=](Source& s) {
        const std::size_t n = 1 + s.below(max_size);
        return matrices(n, n, n, n, element).draw(s);
    };
    return out;
}

auto expressions(int depth) -> Domain<Expr> {
    return {.draw = [depth](Source& s) { return draw_expression(s, depth); }, .simpler = parts};
}

}  // namespace nimblecas::fuzz
