// The exact part of nimblecas.operator_theory: matrices and symbols over Q, and the catalogue.
// @author Olumuyiwa Oluwasanmi

module nimblecas.operator_theory;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.reader;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.roots.real_roots;
import nimblecas.matrix;
import nimblecas.semigroup;
import nimblecas.linear_systems.exact;
import nimblecas.tensor_algebra.zero;

namespace nimblecas {
namespace {

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
template <class T>
auto unsupported() -> Result<T> { return make_error<T>(MathError::not_implemented); }

auto operator_norm(const Matrix& a, OperatorNorm norm) -> Result<Rational> {
    switch (norm) {
        case OperatorNorm::one: return operator_norm_1(a);
        case OperatorNorm::infinity: return operator_norm_inf(a);
        default: return unsupported<Rational>();
    }
}
auto less(const Rational& a, const Rational& b) -> Result<bool> {
    return a.subtract(b).transform([](const Rational& d) { return d.numerator() < 0; });
}
auto shifted(const Matrix& a, const Rational& omega) -> Result<Matrix> {  // A - omega
    return Matrix::identity(a.rows()).scale(omega).and_then([&](const Matrix& s) { return a.subtract(s); });
}
// a^n for n >= 1, by squaring.
auto matrix_power(const Matrix& a, std::int64_t n) -> Result<Matrix> {
    Result<Matrix> out = Matrix::identity(a.rows());
    Result<Matrix> square = a;
    for (auto k = static_cast<std::uint64_t>(n); k > 0 && out && square; k >>= 1U) {
        if ((k & 1U) != 0) {
            out = out->multiply(*square);
        }
        if (k > 1) {
            square = square->multiply(*square);
        }
    }
    return square ? out : square;
}

}  // namespace

// --- Matrices ----------------------------------------------------------------

auto logarithmic_norm(const Matrix& a, OperatorNorm norm) -> Result<Rational> {
    if (!a.is_square() || a.rows() == 0) {
        return domain<Rational>();
    }
    if (norm != OperatorNorm::one && norm != OperatorNorm::infinity) {
        return unsupported<Rational>();
    }
    std::optional<Rational> largest;
    return try_for_each(std::views::iota(0UZ, a.rows()), [&](std::size_t i) -> Result<void> {
        Result<Rational> sum = a.at(i, i);
        for (std::size_t j = 0; j < a.rows() && sum; ++j) {
            if (j != i) {
                const Rational& e = norm == OperatorNorm::infinity ? a.at(i, j) : a.at(j, i);
                sum = e.numerator() < 0 ? sum->subtract(e) : sum->add(e);
            }
        }
        return sum.and_then([&](const Rational& s) { return largest ? less(*largest, s) : Result<bool>{true}; }).transform([&](const auto& larger) {
            if (larger) {
                largest = *sum;
            }
        });
    }).and_then([&]() -> Result<Rational> { return *largest; });
}

auto is_quasi_contraction_generator(const Matrix& a, const Rational& omega, OperatorNorm norm) -> Result<bool> {
    if (!a.is_square() || a.rows() == 0) {
        return domain<bool>();
    }
    if (norm == OperatorNorm::two) {
        return shifted(a, omega).and_then([](const Matrix& s) { return is_dissipative(s); });
    }
    return logarithmic_norm(a, norm).and_then([&](const Rational& mu) { return less(omega, mu); }).transform([](bool above) {
        return !above;
    });
}

auto hille_yosida_constant(const Matrix& a, const Rational& omega, const Rational& lambda, std::int64_t n, OperatorNorm norm)
    -> Result<Rational> {
    if (!a.is_square() || a.rows() == 0 || n < 1) {
        return domain<Rational>();
    }
    return less(omega, lambda)
        .and_then([&](bool right) { return right ? resolvent(a, lambda) : domain<Matrix>(); })
        .and_then([&](const Matrix& r) {
            return lambda.subtract(omega).and_then([&](const Rational& gap) { return r.scale(gap); });
        })
        .and_then([&](const Matrix& r) { return matrix_power(r, n); })
        .and_then([&](const Matrix& r) { return operator_norm(r, norm); });
}

auto yosida_approximation(const Matrix& a, const Rational& lambda) -> Result<Matrix> {
    if (!a.is_square() || lambda.numerator() <= 0) {
        return domain<Matrix>();
    }
    return resolvent(a, lambda)
        .and_then([&](const Matrix& r) { return a.multiply(r); })
        .and_then([&](const Matrix& r) { return r.scale(lambda); });
}

auto exponential_formula(const Matrix& a, const Rational& t, std::int64_t n) -> Result<Matrix> {
    if (!a.is_square() || t.numerator() < 0 || n < 1) {
        return domain<Matrix>();
    }
    return t.divide(Rational::from_int(n))
        .and_then([&](const Rational& h) { return a.scale(h); })
        .and_then([&](const Matrix& s) { return Matrix::identity(a.rows()).subtract(s); })
        .and_then([](const Matrix& s) { return s.inverse(); })
        .and_then([&](const Matrix& s) { return matrix_power(s, n); });
}

auto resolvent_gap(const Matrix& a, const Matrix& b, const Rational& lambda, OperatorNorm norm) -> Result<Rational> {
    if (!a.is_square() || a.rows() != b.rows() || a.cols() != b.cols()) {
        return domain<Rational>();
    }
    return resolvent(a, lambda)
        .and_then([&](const Matrix& ra) {
            return resolvent(b, lambda).and_then([&](const Matrix& rb) { return ra.subtract(rb); });
        })
        .and_then([&](const Matrix& d) { return operator_norm(d, norm); });
}

// --- Symbols -------------------------------------------------------------------

auto symbol_of_operator(const RationalPoly& coefficients) -> Result<OperatorSymbol> {
    std::vector<Rational> re;
    std::vector<Rational> im;
    int turn = 0;  // i^j
    return try_for_each(coefficients.coefficients(), [&](const Rational& c) -> Result<void> {
        return (turn < 2 ? Result<Rational>{c} : c.negate()).transform([&](const auto& value) {
            re.push_back(turn % 2 == 0 ? value : Rational{});
            im.push_back(turn % 2 == 1 ? value : Rational{});
            turn = (turn + 1) % 4;
        });
    }).and_then([&]() -> Result<OperatorSymbol> { return OperatorSymbol{.re = RationalPoly::from_coeffs(std::move(re)), .im = RationalPoly::from_coeffs(std::move(im))}; });
}

namespace {

auto floor_of(const BigRational& x) -> Result<BigInt> {
    return x.numerator().divide(x.denominator()).transform([&](const BigInt& q) {
        // Division truncates.
        return x.sign() < 0 && !x.is_integer() ? q - BigInt::from_i64(1) : q;
    });
}

// Is p <= 0 at every point of the domain? p is bounded above there. Between two roots p keeps its sign, so
// one point of the domain in each gap decides.
auto nowhere_positive(const BigRationalPoly& p, SymbolDomain where) -> Result<bool> {
    const BigRational one = BigRational::from_int(1);
    const auto positive = [&](const BigRational& x) {
        return p.evaluate(x).transform([](const BigRational& v) { return v.sign() > 0; });
    };
    std::vector<BigRational> points{BigRational::from_int(0)};
    const auto branch = [&]() -> Result<void> {
        if (p.degree() > 0) {
            return isolate_real_roots(p).and_then([&](const auto& roots) -> Result<void> {
                std::optional<BigRational> previous;  // a point at or right of the last root and left of the next one
                return try_for_each(roots, [&](RootInterval root) -> Result<void> {
                    if (where == SymbolDomain::reals) {
                        return try_for_each(std::views::iota(0) | std::views::take_while([&](int k) { return previous && root.lo == *previous && root.lo != root.hi; }), [&](int k) -> Result<void> {
                            const auto width = root.hi.subtract(root.lo).divide(BigRational::from_int(2));
                            const auto finer = width.and_then([&](const BigRational& w) { return refine_root(p, root, w); });
                            if (!finer || k > 200) {
                                return make_error<void>(finer ? MathError::not_implemented : finer.error());
                            }
                            root = *finer;
                            return {};
                        }).and_then([&]() -> Result<void> {
                            return (previous ? previous->add(root.lo).divide(BigRational::from_int(2)).transform([&](const auto& middle) { points.push_back(middle); }) : Result<void>{}).transform([&] { previous = root.hi; });
                        });
                    }
                    // The first integer after the root lies between floor(lo) and floor(hi) + 1.
                    const auto quarter = BigRational::from_int(4).reciprocal();
                    const auto fine = quarter.and_then([&](const BigRational& w) { return refine_root(p, root, w); });
                    return fine.and_then([](const RootInterval& r) { return floor_of(r.lo); }).transform([&](const auto& start) {
                        for (int k = 0; k < 4; ++k) {
                            const BigRational x = BigRational::from_bigint(start + BigInt::from_i64(k));
                            if (where == SymbolDomain::integers || x.sign() >= 0) {
                                points.push_back(x);
                            }
                        }
                    });
                });
            });
        }
        return {};
    };
    return branch().and_then([&]() -> Result<bool> {
        for (const BigRational& x : points) {
            const auto up = positive(x);
            if (!up || *up) {
                return up.transform([](bool) { return false; });
            }
        }
        return true;
    });
}

}  // namespace

auto classify_symbol(const OperatorSymbol& symbol, SymbolDomain where) -> Result<GenerationReport> {
    if (where != SymbolDomain::naturals && where != SymbolDomain::integers && where != SymbolDomain::reals) {
        return domain<GenerationReport>();
    }
    const std::int64_t p = std::max<std::int64_t>(symbol.re.degree(), 0);
    const std::int64_t q = std::max<std::int64_t>(symbol.im.degree(), 0);
    const bool falls = p > 0 && symbol.re.leading_coefficient().numerator() < 0 && (where == SymbolDomain::naturals || p % 2 == 0);
    GenerationReport out;
    out.generates = p == 0 || falls;
    out.group = p == 0;
    out.analytic = out.generates && (q == 0 || (falls && q <= p));
    out.cosine = out.generates && (q == 0 || (falls && 2 * q <= p));
    out.bounded = p == 0 && q == 0;
    out.self_adjoint = symbol.im.is_zero();
    out.skew_adjoint = symbol.re.is_zero();
    out.compact_resolvent = where != SymbolDomain::reals && !out.bounded;
    if (!out.generates) {
        return out;
    }
    return nowhere_positive(to_bigratpoly(symbol.re), where).transform([&](bool below) {
        out.contraction = below;
        return out;
    });
}

// --- The catalogue ----------------------------------------------------------------

namespace {

// The text of an entry; empty where there is nothing.
struct Entry {
    std::array<std::string_view, 3> coefficients;
    std::vector<BoundaryPoint> conditions;
    bool periodic = false;
    SpectrumShape spectrum = SpectrumShape::empty;
    std::string_view eigenvalue;
    std::int64_t first = 0;
    std::vector<std::string_view> functions;
    std::string_view below;  // G for x < y
    std::string_view above;
    std::string_view heat;
    std::string_view growth;
    // contraction, group, analytic, cosine, self-adjoint, skew-adjoint, compact resolvent
    std::array<bool, 7> flags;
};

auto entry(StandardOperator which) -> std::optional<Entry> {
    using enum StandardOperator;
    using enum SpectrumShape;
    constexpr std::array self_adjoint_discrete{true, false, true, true, true, false, true};
    constexpr std::array self_adjoint_continuous{true, false, true, true, true, false, false};
    constexpr std::array<std::string_view, 3> second{"0", "0", "1"};
    constexpr std::array<std::string_view, 3> first{"0", "1", "0"};
    switch (which) {
        case laplacian_dirichlet:
            return Entry{second, {{false, 0}, {true, 0}}, false, eigenvalues, "-(n*pi/L)^2", 1, {"sin(n*pi*x/L)"},
                         "(exp(mu*x) - exp(-mu*x))*(exp(mu*(L - y)) - exp(-mu*(L - y)))/(2*mu*(exp(mu*L) - exp(-mu*L)))",
                         "(exp(mu*y) - exp(-mu*y))*(exp(mu*(L - x)) - exp(-mu*(L - x)))/(2*mu*(exp(mu*L) - exp(-mu*L)))", "",
                         "-(pi/L)^2", self_adjoint_discrete};
        case laplacian_neumann:
            return Entry{second, {{false, 1}, {true, 1}}, false, eigenvalues, "-(n*pi/L)^2", 0, {"cos(n*pi*x/L)"},
                         "(exp(mu*x) + exp(-mu*x))*(exp(mu*(L - y)) + exp(-mu*(L - y)))/(2*mu*(exp(mu*L) - exp(-mu*L)))",
                         "(exp(mu*y) + exp(-mu*y))*(exp(mu*(L - x)) + exp(-mu*(L - x)))/(2*mu*(exp(mu*L) - exp(-mu*L)))", "",
                         "0", self_adjoint_discrete};
        case laplacian_mixed:
            return Entry{second, {{false, 0}, {true, 1}}, false, eigenvalues, "-((2*n + 1)*pi/(2*L))^2", 0,
                         {"sin((2*n + 1)*pi*x/(2*L))"},
                         "(exp(mu*x) - exp(-mu*x))*(exp(mu*(L - y)) + exp(-mu*(L - y)))/(2*mu*(exp(mu*L) + exp(-mu*L)))",
                         "(exp(mu*y) - exp(-mu*y))*(exp(mu*(L - x)) + exp(-mu*(L - x)))/(2*mu*(exp(mu*L) + exp(-mu*L)))", "",
                         "-(pi/(2*L))^2", self_adjoint_discrete};
        case laplacian_periodic:
            return Entry{second, {}, true, eigenvalues, "-(2*n*pi/L)^2", 0, {"cos(2*n*pi*x/L)", "sin(2*n*pi*x/L)"},
                         "(exp(mu*(y - x)) + exp(mu*(L - y + x)))/(2*mu*(exp(mu*L) - 1))",
                         "(exp(mu*(x - y)) + exp(mu*(L - x + y)))/(2*mu*(exp(mu*L) - 1))", "", "0", self_adjoint_discrete};
        case laplacian_line:
            return Entry{second, {}, false, negative_axis, "", 0, {}, "exp(mu*(x - y))/(2*mu)", "exp(mu*(y - x))/(2*mu)",
                         "exp(-(x - y)^2/(4*t))/sqrt(4*pi*t)", "0", self_adjoint_continuous};
        case laplacian_half_line_dirichlet:
            return Entry{second, {{false, 0}}, false, negative_axis, "", 0, {}, "(exp(mu*(x - y)) - exp(-mu*(x + y)))/(2*mu)",
                         "(exp(mu*(y - x)) - exp(-mu*(x + y)))/(2*mu)",
                         "(exp(-(x - y)^2/(4*t)) - exp(-(x + y)^2/(4*t)))/sqrt(4*pi*t)", "0", self_adjoint_continuous};
        case laplacian_half_line_neumann:
            return Entry{second, {{false, 1}}, false, negative_axis, "", 0, {}, "(exp(mu*(x - y)) + exp(-mu*(x + y)))/(2*mu)",
                         "(exp(mu*(y - x)) + exp(-mu*(x + y)))/(2*mu)",
                         "(exp(-(x - y)^2/(4*t)) + exp(-(x + y)^2/(4*t)))/sqrt(4*pi*t)", "0", self_adjoint_continuous};
        case oscillator:  // the functions are Hermite's: see standard_operator
            return Entry{{"-x^2", "0", "1"}, {}, false, eigenvalues, "-(2*n + 1)", 0, {}, "", "",
                         "exp(x*y/sinh(2*t) - cosh(2*t)*(x^2 + y^2)/(2*sinh(2*t)))/sqrt(2*pi*sinh(2*t))", "-1",
                         self_adjoint_discrete};
        case backward_heat:
            return Entry{{"0", "0", "-1"}, {}, false, positive_axis, "", 0, {}, "", "", "", "",
                         {false, false, false, false, true, false, false}};
        case derivative_line:
            return Entry{first, {}, false, imaginary_axis, "", 0, {}, "exp(lambda*(x - y))", "0", "", "0",
                         {true, true, false, false, false, true, false}};
        case derivative_periodic:
            return Entry{first, {}, true, eigenvalues, "2*n*pi/L", 0, {"cos(2*n*pi*x/L)", "sin(2*n*pi*x/L)"},
                         "exp(lambda*(x - y))/(1 - exp(-lambda*L))", "exp(lambda*(x - y - L))/(1 - exp(-lambda*L))", "", "0",
                         {true, true, false, false, false, true, true}};
        case derivative_interval:
            return Entry{first, {{true, 0}}, false, empty, "", 0, {}, "exp(lambda*(x - y))", "0", "", "",
                         {true, false, false, false, false, false, true}};
        case derivative_half_line:
            return Entry{first, {}, false, left_half_plane, "", 0, {}, "exp(lambda*(x - y))", "0", "", "0",
                         {true, false, false, false, false, false, false}};
        case absorbing_half_line:
            return Entry{{"0", "-1", "0"}, {{false, 0}}, false, left_half_plane, "", 0, {}, "0", "exp(lambda*(y - x))", "", "0",
                         {true, false, false, false, false, false, false}};
    }
    return std::nullopt;
}

auto sum(Expr a, Expr b) -> Expr { return Expr::sum({std::move(a), std::move(b)}); }
auto product(Expr a, Expr b) -> Expr { return Expr::product({std::move(a), std::move(b)}); }
auto minus(const Expr& a, const Expr& b) -> Expr { return sum(a, product(Expr::integer(-1), b)); }
auto zero() -> Expr { return Expr::integer(0); }

// The oscillator's eigenfunctions H_n(x) exp(-x^2/2) as one expression in n do not exist among elementary
// functions, so the first ones are listed: entry k is the function of index k.
auto hermite_functions() -> Result<std::vector<Expr>> {
    std::vector<Expr> out;
    return try_for_each(std::array<std::string_view, 4>{"1", "2*x", "4*x^2 - 2", "8*x^3 - 12*x"}, [&](const std::string_view h) -> Result<void> {
        return parse(std::format("({})*exp(-x^2/2)", h)).transform([&](auto f) { out.push_back(std::move(f)); });
    }).and_then([&]() -> Result<std::vector<Expr>> { return std::move(out); });
}

// A u for the coefficients of an entry.
auto applied(const OperatorFacts& facts, const Expr& u) -> Result<Expr> {
    return differentiate(u, "x").and_then([&](const Expr& u1) {
        return differentiate(u1, "x").transform([&](const Expr& u2) {
            const auto& [c0, c1, c2] = facts.coefficients;
            return Expr::sum({product(c0, u), product(c1, u1), product(c2, u2)});
        });
    });
}
auto derivative(const Expr& u, int order) -> Result<Expr> {
    Result<Expr> out = u;
    for (int k = 0; k < order && out; ++k) {
        out = differentiate(*out, "x");
    }
    return out;
}
auto at(const Expr& u, const Expr& x) -> Expr { return substitute(u, Expr::symbol("x"), x); }
auto end_point(const BoundaryPoint& p) -> Expr { return p.right_end ? Expr::symbol("L") : zero(); }

// sin and cos of k pi/2 as numbers, everywhere in e.
auto quarter_turns(const Expr& e) -> Result<Expr> {
    const auto all = [](const std::vector<Expr>& items) -> Result<std::vector<Expr>> {
        std::vector<Expr> out;
        return try_for_each(items, [&](const Expr& i) -> Result<void> {
            return quarter_turns(i).transform([&](auto r) { out.push_back(std::move(r)); });
        }).and_then([&]() -> Result<std::vector<Expr>> { return std::move(out); });
    };
    return std::visit(
        [&]<typename T>(const T& n) -> Result<Expr> {
            if constexpr (std::is_same_v<T, AddNode>) {
                return all(n.terms).transform([](std::vector<Expr> v) { return Expr::sum(std::move(v)); });
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return all(n.factors).transform([](std::vector<Expr> v) { return Expr::product(std::move(v)); });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return quarter_turns(n.base).transform([&](Expr b) { return Expr::power(std::move(b), n.exponent); });
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                if (n.args.size() != 1 || (n.name != "sin" && n.name != "cos")) {
                    return e;
                }
                for (int k = 0; k <= 16; ++k) {  // the arguments here are at most 4 pi
                    const Expr angle = Expr::product({Expr::integer(-k), Expr::power(Expr::integer(2), Expr::integer(-1)), Expr::symbol("pi")});
                    const auto same = prove_zero(sum(n.args.front(), angle));
                    if (same && *same == Proof::yes) {
                        constexpr std::array<int, 4> cosine{1, 0, -1, 0};
                        return Expr::integer(cosine.at(static_cast<std::size_t>(n.name == "cos" ? k : k + 3) % 4));
                    }
                }
                return e;
            } else {
                return e;
            }
        },
        e.node().value);
}

}  // namespace

auto standard_operator(StandardOperator which) -> Result<OperatorFacts> {
    const auto text = entry(which);
    if (!text) {
        return domain<OperatorFacts>();
    }
    OperatorFacts out;
    out.conditions = text->conditions;
    out.periodic = text->periodic;
    out.spectrum = text->spectrum;
    out.first_index = text->first;
    out.imaginary_eigenvalue = which == StandardOperator::derivative_periodic;
    const auto& [contraction, group, analytic, cosine, self_adjoint, skew_adjoint, compact] = text->flags;
    out.generation = {.generates = contraction, .contraction = contraction, .group = group, .analytic = analytic, .cosine = cosine,
                      .bounded = false, .self_adjoint = self_adjoint, .skew_adjoint = skew_adjoint, .compact_resolvent = compact};
    std::optional<MathError> failed;
    const auto read = [&](std::string_view s) -> Expr {
        auto e = parse(s);
        if (!e) {
            failed = e.error();
            return zero();
        }
        return std::move(*e);
    };
    const auto maybe = [&](std::string_view s) { return s.empty() ? std::optional<Expr>{} : std::optional{read(s)}; };
    std::ranges::transform(text->coefficients, out.coefficients.begin(), read);
    std::ranges::transform(text->functions, std::back_inserter(out.eigenfunctions), read);
    out.eigenvalue = maybe(text->eigenvalue);
    out.semigroup_kernel = maybe(text->heat);
    out.growth_bound = maybe(text->growth);
    if (!text->below.empty()) {
        out.resolvent_kernel = std::pair{read(text->below), read(text->above)};
    }
    return (which == StandardOperator::oscillator ? hermite_functions().transform(assign_to(out.eigenfunctions)) : Result<void>{}).and_then([&]() -> Result<OperatorFacts> { return failed ? make_error<OperatorFacts>(*failed) : Result<OperatorFacts>{std::move(out)}; });
}

namespace {

// The equations an entry has to satisfy, as expressions that should vanish.
auto eigen_equations(const OperatorFacts& facts, bool listed) -> Result<std::vector<Expr>> {
    std::vector<Expr> out;
    if (!facts.eigenvalue) {
        return out;
    }
    const Expr& value = *facts.eigenvalue;
    std::int64_t index = facts.first_index;
    return try_for_each(facts.eigenfunctions, [&](const Expr& phi) -> Result<void> {
        // A cos = -k sin and A sin = k cos make A (cos + i sin) = i k (cos + i sin).
        const bool cosine_part = phi == facts.eigenfunctions.front();
        const Expr other = facts.imaginary_eigenvalue ? (cosine_part ? facts.eigenfunctions.back() : facts.eigenfunctions.front()) : phi;
        const Expr sign = Expr::integer(facts.imaginary_eigenvalue && cosine_part ? 1 : -1);
        const Expr lambda = listed ? substitute(value, Expr::symbol("n"), Expr::integer(index)) : value;
        return applied(facts, phi).and_then([&](const auto& left) -> Result<void> {
            out.push_back(sum(left, Expr::product({sign, lambda, other})));
            ++index;
            std::int64_t k = 0;
            return try_repeat([&] { return k < 4 && !listed; }, [&]() -> Result<void> {
                const Expr one = substitute(phi, Expr::symbol("n"), Expr::integer(facts.first_index + k));
                return try_for_each(facts.conditions, [&](const BoundaryPoint& p) -> Result<void> {
                    return derivative(one, p.order).and_then([&](const Expr& d) { return quarter_turns(at(d, end_point(p))); }).transform([&](auto v) { out.push_back(std::move(v)); });
                }).and_then([&]() -> Result<void> {
                    return (facts.periodic ? quarter_turns(minus(at(one, Expr::symbol("L")), at(one, zero()))).transform([&](auto v) { out.push_back(std::move(v)); }) : Result<void>{}).transform([&] { ++k; });
                });
            });
        });
    }).and_then([&]() -> Result<std::vector<Expr>> { return std::move(out); });
}

auto resolvent_equations(const OperatorFacts& facts) -> Result<std::vector<Expr>> {
    std::vector<Expr> out;
    if (!facts.resolvent_kernel) {
        return out;
    }
    const auto& [below, above] = *facts.resolvent_kernel;
    const Expr y = Expr::symbol("y");
    const bool second = facts.coefficients.back() != zero();
    const Expr lambda = second ? Expr::power(Expr::symbol("mu"), Expr::integer(2)) : Expr::symbol("lambda");
    return try_for_each(std::array{below, above}, [&](const Expr& g) -> Result<void> {
        return applied(facts, g).transform([&](const auto& left) { out.push_back(minus(product(lambda, g), left)); });
    }).and_then([&]() -> Result<std::vector<Expr>> {
        const Expr jump = minus(at(above, y), at(below, y));
        const Expr one = Expr::integer(1);
        if (second) {  // continuous, and the slope jumps by -1/c2
            out.push_back(jump);
        } else {
            out.push_back(sum(product(facts.coefficients.at(1), jump), one));
        }
        return differentiate(above, "x").and_then([&](const Expr& a) {
            return differentiate(below, "x").transform([&](const Expr& b) { return std::pair{a, b}; });
        }).and_then([&](const auto& slopes) -> Result<std::vector<Expr>> {
            if (second) {
                out.push_back(sum(product(facts.coefficients.back(), minus(at(slopes.first, y), at(slopes.second, y))), one));
            }
            return try_for_each(facts.conditions, [&](const BoundaryPoint& p) -> Result<void> {
                return derivative(p.right_end ? above : below, p.order).transform([&](const auto& v) { out.push_back(at(v, end_point(p))); });
            }).and_then([&]() -> Result<std::vector<Expr>> {
                if (facts.periodic) {
                    const Expr length = Expr::symbol("L");
                    out.push_back(minus(at(above, length), at(below, zero())));
                    if (second) {
                        out.push_back(minus(at(slopes.first, length), at(slopes.second, zero())));
                    }
                }
                return std::move(out);
            });
        });
    });
}

}  // namespace

auto verify_standard_operator(StandardOperator which) -> Result<Proof> {
    return standard_operator(which).and_then([&](const OperatorFacts& facts) -> Result<Proof> {
        return zip_results(eigen_equations(facts, which == StandardOperator::oscillator), resolvent_equations(facts)).and_then(unpacked([&](auto equations, const auto& kernel) -> Result<Proof> {
            equations.append_range(kernel);
            return (facts.semigroup_kernel ? applied(facts, *facts.semigroup_kernel).and_then([&](const Expr& right) {
                    return differentiate(*facts.semigroup_kernel, "t").transform([&](const Expr& left) { return minus(left, right); });
                }).and_then([&](const auto& heat) -> Result<void> {
                    equations.push_back(heat);
                    return try_for_each(facts.conditions, [&](const BoundaryPoint& p) -> Result<void> {
                        return derivative(*facts.semigroup_kernel, p.order).transform([&](const auto& v) { equations.push_back(at(v, end_point(p))); });
                    });
                }) : Result<void>{}).and_then([&]() -> Result<Proof> {
                // The order 0 of an entry without formulas proves nothing.
                return equations.empty() ? Result<Proof>{Proof::undecided} : prove_all_zero(equations);
            });
        }));
    });
}

// --- Fredholm operators ---------------------------------------------------------------

auto fredholm_data(const Matrix& a) -> FredholmData {
    const std::int64_t rank = a.rank();
    const auto rows = static_cast<std::int64_t>(a.rows());
    const auto cols = static_cast<std::int64_t>(a.cols());
    return {.fredholm = true, .kernel = cols - rank, .cokernel = rows - rank, .index = cols - rows};
}

auto toeplitz_fredholm(const RationalPoly& p, std::int64_t lowest) -> Result<FredholmData> {
    if (lowest < -1'000'000 || lowest > 1'000'000) {
        return domain<FredholmData>();
    }
    if (p.is_zero()) {
        return FredholmData{};
    }
    return lti::unit_circle_distribution(to_bigratpoly(p)).transform([&](const lti::RootDistribution& roots) {
        if (roots.marginal > 0) {
            return FredholmData{};
        }
        const std::int64_t winding = static_cast<std::int64_t>(roots.stable) + lowest;
        return FredholmData{.fredholm = true, .kernel = std::max<std::int64_t>(-winding, 0),
                            .cokernel = std::max<std::int64_t>(winding, 0), .index = -winding};
    });
}

}  // namespace nimblecas
