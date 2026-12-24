// The exact layer of nimblecas.matrix_functions: spectral decomposition, closed forms and BCH.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matrix_functions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.eigen;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.rational_tools;

namespace nimblecas {
namespace {

// --- Polynomials modulo p^m ------------------------------------------------------

[[nodiscard]] auto remainder_of(const BigRationalPoly& a, const BigRationalPoly& m)
    -> Result<BigRationalPoly> {
    return a.divide(m).transform([](const auto& d) { return d.remainder; });
}

// u with u a = 1 (mod m), for a coprime to m.
[[nodiscard]] auto inverse_mod(const BigRationalPoly& a, const BigRationalPoly& m)
    -> Result<BigRationalPoly> {
    // Euclid's algorithm: a = r0 and s0 a = r0 modulo m, and the same for r1 and s1.
    struct State {
        BigRationalPoly r0;
        BigRationalPoly r1;
        BigRationalPoly s0;
        BigRationalPoly s1;
    };
    const auto step = [](State s) {
        return s.r0.divide(s.r1).transform([&](BigRatPolyDivMod d) {
            BigRationalPoly next = s.s0.subtract(d.quotient.multiply(s.s1));
            return State{.r0 = std::move(s.r1), .r1 = std::move(d.remainder), .s0 = std::move(s.s1), .s1 = std::move(next)};
        });
    };
    return remainder_of(a, m)
        .and_then([&](BigRationalPoly r) {
            State start{.r0 = m, .r1 = std::move(r), .s0 = {}, .s1 = BigRationalPoly::constant(BigRational::from_int(1))};
            return try_while(std::move(start), [](const State& s) { return !s.r1.is_zero(); }, step);
        })
        .and_then([&](const State& s) {
            if (s.r0.degree() != 0) {
                return make_error<BigRationalPoly>(MathError::domain_error);
            }
            return s.r0.leading_coefficient().reciprocal().and_then([&](const BigRational& unit) { return remainder_of(s.s0.scale(unit), m); });
        });
}

[[nodiscard]] auto at_matrix(const BigRationalPoly& p, const Matrix& a) -> Result<Matrix> {
    const Matrix one = Matrix::identity(a.rows());
    return p.to_ratpoly().and_then([&](const RationalPoly& exact) {
        return try_fold(exact.coefficients() | std::views::reverse, Matrix::zero(a.rows(), a.rows()), [&](const Matrix& sum, const Rational& c) { return sum.multiply(a) + one.scale(c); });
    });
}

[[nodiscard]] auto is_zero_matrix(const Matrix& m) -> bool {
    return m == Matrix::zero(m.rows(), m.cols());
}

// The square root of a rational that is a square.
[[nodiscard]] auto is_square_rational(const Rational& r) -> bool {
    const auto square = [](std::int64_t v) {
        if (v < 0) {
            return false;
        }
        const auto guess = static_cast<std::int64_t>(std::sqrt(static_cast<double>(v)));
        for (std::int64_t c = std::max<std::int64_t>(guess - 1, 0); c <= guess + 1; ++c) {
            std::int64_t s = 0;
            if (!__builtin_mul_overflow(c, c, &s) && s == v) {
                return true;
            }
        }
        return false;
    };
    return square(r.numerator()) && square(r.denominator());
}

// --- Linear and quadratic factors ----------------------------------------------------

// The roots in double precision: eigenvalues of the companion matrix, polished by Newton.
[[nodiscard]] auto approximate_roots(const BigRationalPoly& monic)
    -> Result<std::vector<std::complex<double>>> {
    const auto c = monic.coefficients() | std::views::transform([](const BigRational& v) { return v.to_double(); }) | std::ranges::to<std::vector>();
    const std::size_t n = c.size() - 1;
    ZMatrix companion = ZMatrix::zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        companion(i, n - 1) = -c.at(i);
        if (i + 1 < n) {
            companion(i + 1, i) = 1.0;
        }
    }
    const auto polished = [&](std::complex<double> z) {
        for (int step = 0; step < 4; ++step) {
            std::complex<double> value = 0.0;
            std::complex<double> slope = 0.0;
            for (const double a : std::views::reverse(c)) {
                slope = slope * z + value;
                value = value * z + a;
            }
            const auto delta = value / slope;
            if (!std::isfinite(delta.real()) || !std::isfinite(delta.imag())) {
                break;
            }
            z -= delta;
        }
        return z;
    };
    return complex_schur(companion).transform([&](const ComplexSchur& schur) {
        return std::views::iota(0UZ, n) | std::views::transform([&](std::size_t i) { return polished(schur.t(i, i)); }) | std::ranges::to<std::vector>();
    });
}

// The monic irreducible factors of p with their multiplicities, when at most one of them has a
// degree above 2; otherwise not_implemented. A candidate comes from the numeric roots: a factor
// of a primitive integer polynomial with leading coefficient L has coefficients in Z / L. Every
// candidate is confirmed by exact division, so rounding can lose a factor but not invent one.
// The least common denominator of the coefficients.
[[nodiscard]] auto common_denominator(const BigRationalPoly& p) -> Result<BigInt> {
    return try_fold(p.coefficients(), BigInt::from_u64(1), [](const BigInt& lead, const BigRational& c) {
        return BigRational::make(lead.multiply(c.numerator()), c.denominator()).transform([&](const BigRational& step) { return lead.multiply(step.denominator()); });
    });
}

// The factors of degree 1 and 2 of a monic polynomial without repeated factors, from approximations of its roots: a
// coefficient is a multiple of 1 / lead. not_implemented when more than a quadratic is left.
[[nodiscard]] auto factors_near(const BigRationalPoly& reduced, const BigInt& lead, const std::vector<std::complex<double>>& roots) -> Result<std::vector<BigRationalPoly>> {
    const double scale = BigRational::from_bigint(lead).to_double();
    std::vector<BigRationalPoly> found;
    BigRationalPoly rest = reduced;
    const auto near_grid = [&](std::complex<double> v) -> std::optional<BigRational> {
        const double numerator = std::round(v.real() * scale);
        if (!(std::abs(v.imag()) <= 1e-6 * (1.0 + std::abs(v))) || !(std::abs(numerator) < 9e15) || !(scale < 9e15)) {
            return std::nullopt;
        }
        return BigRational::make(BigInt::from_i64(static_cast<std::int64_t>(numerator)), lead).transform([](BigRational r) { return std::optional{std::move(r)}; }).value_or(std::nullopt);
    };
    const auto attempt = [&](const BigRationalPoly& f) {
        const auto d = rest.degree() < f.degree() ? make_error<BigRatPolyDivMod>(MathError::domain_error) : rest.divide(f);
        if (d && d->remainder.is_zero()) {
            found.push_back(f);
            rest = d->quotient;
        }
    };
    const BigRational one = BigRational::from_int(1);
    for (const auto z : roots) {
        if (const auto r = near_grid(z)) {
            attempt(BigRationalPoly::from_coeffs({r->negate(), one}));
        }
    }
    for (std::size_t i = 0; i < roots.size(); ++i) {
        for (const auto other : roots | std::views::drop(i + 1)) {
            const auto sum = near_grid(roots.at(i) + other);
            const auto product = near_grid(roots.at(i) * other);
            if (sum && product) {
                attempt(BigRationalPoly::from_coeffs({*product, sum->negate(), one}));
            }
        }
    }
    if (rest.degree() > 2) {
        return make_error<std::vector<BigRationalPoly>>(MathError::not_implemented);
    }
    if (rest.degree() > 0) {
        found.push_back(rest);
    }
    return found;
}

// How often f divides p.
[[nodiscard]] auto multiplicity_of(const BigRationalPoly& f, const BigRationalPoly& p) -> std::int64_t {
    std::int64_t multiplicity = 0;
    BigRationalPoly left = p;
    while (left.degree() >= f.degree()) {
        const auto d = left.divide(f);
        if (!d || !d->remainder.is_zero()) {
            break;
        }
        left = d->quotient;
        ++multiplicity;
    }
    return multiplicity;
}

[[nodiscard]] auto small_factors(const BigRationalPoly& p)
    -> Result<std::vector<std::pair<BigRationalPoly, std::int64_t>>> {
    return p.gcd(p.derivative())
        .and_then([&](const BigRationalPoly& common) { return p.divide(common); })
        .and_then([](const BigRatPolyDivMod& d) { return d.quotient.monic(); })
        .and_then([](const BigRationalPoly& reduced) {
            return common_denominator(reduced).and_then([&](const BigInt& lead) {
                return approximate_roots(reduced).and_then([&](const std::vector<std::complex<double>>& roots) { return factors_near(reduced, lead, roots); });
            });
        })
        .transform([&](const std::vector<BigRationalPoly>& found) {
            return found | std::views::transform([&](const BigRationalPoly& f) { return std::pair{f, multiplicity_of(f, p)}; }) | std::ranges::to<std::vector>();
        });
}

// Newton's iteration for the root of p near x, modulo p^multiplicity = power (Jordan and Chevalley).
[[nodiscard]] auto root_modulo(const BigRationalPoly& p, const BigRationalPoly& power, std::int64_t multiplicity) -> Result<BigRationalPoly> {
    const auto compose = [&](const BigRationalPoly& f, const BigRationalPoly& at) {
        return try_fold(f.coefficients() | std::views::reverse, BigRationalPoly{}, [&](const BigRationalPoly& acc, const BigRational& c) {
            return remainder_of(acc.multiply(at).add(BigRationalPoly::constant(c)), power);
        });
    };
    struct State {
        BigRationalPoly root;
        std::int64_t reach;
    };
    const auto step = [&](const State& s) {
        return zip_results(compose(p, s.root), compose(p.derivative(), s.root)).and_then(unpacked([&](const BigRationalPoly& value, const BigRationalPoly& slope) {
            return inverse_mod(slope, power).and_then([&](const BigRationalPoly& inverse) { return remainder_of(s.root.subtract(value.multiply(inverse)), power); });
        })).transform([&](BigRationalPoly root) { return State{.root = std::move(root), .reach = 2 * s.reach}; });
    };
    return remainder_of(BigRationalPoly::monomial(BigRational::from_int(1), 1), power)
        .and_then([&](BigRationalPoly x) { return try_while(State{.root = std::move(x), .reach = 1}, [&](const State& s) { return s.reach < multiplicity; }, step); })
        .transform([](State s) { return std::move(s.root); });
}

// The semisimple part of the component for the factor x - lambda.
[[nodiscard]] auto linear_part(SpectralComponent& out, const RationalPoly& factor) -> Result<Matrix> {
    return factor.coefficient(0).divide(factor.leading_coefficient()).and_then([](const Rational& r) { return r.negate(); }).and_then([&](const Rational& lambda) {
        out.alpha = lambda;
        out.beta = Rational{};
        out.rotation = Matrix::zero(out.projector.rows(), out.projector.rows());
        return out.projector.scale(lambda);
    });
}

// The same for x^2 + b x + c: alpha = -b/2, beta = alpha^2 - c.
[[nodiscard]] auto quadratic_part(SpectralComponent& out, const Matrix& a, const RationalPoly& factor, const BigRationalPoly& power, std::int64_t multiplicity) -> Result<Matrix> {
    return factor.monic().and_then([&](const RationalPoly& monic) {
        return monic.coefficient(1).divide(Rational::from_int(-2)).transform(assign_to(out.alpha))
            .and_then([&] { return (out.alpha.multiply(out.alpha) - monic.coefficient(0)).transform(assign_to(out.beta)); })
            .and_then([&] {
                out.quadratic = true;
                // A square: the roots were missed.
                return is_square_rational(out.beta) ? make_error<BigRationalPoly>(MathError::not_implemented) : root_modulo(BigRationalPoly::from_ratpoly(monic), power, multiplicity);
            });
    }).and_then([&](const BigRationalPoly& root) {
        return zip_results(at_matrix(root, a) * out.projector, out.projector.scale(out.alpha)).and_then(unpacked([&](const Matrix& semisimple, const Matrix& shift) {
            return semisimple.subtract(shift).transform(assign_to(out.rotation)).transform([&] { return semisimple; });
        }));
    });
}

// The least k with m^k = 0; undefined_value when it is above the order of m.
[[nodiscard]] auto nilpotency_index(const Matrix& m) -> Result<std::size_t> {
    struct State {
        Matrix power;
        std::size_t index;
    };
    return try_while(State{.power = m, .index = 1}, [](const State& s) { return !is_zero_matrix(s.power); }, [&](const State& s) {
        return s.power.multiply(m).and_then([&](Matrix next) {
            return s.index >= m.rows() ? make_error<State>(MathError::undefined_value) : Result<State>{State{.power = std::move(next), .index = s.index + 1}};
        });
    }).transform([](const State& s) { return s.index; });
}

[[nodiscard]] auto component_of(const Matrix& a, const RationalPoly& chi, const RationalPoly& factor,
                                std::int64_t multiplicity) -> Result<SpectralComponent> {
    const auto p = BigRationalPoly::from_ratpoly(factor);
    auto power = BigRationalPoly::constant(BigRational::from_int(1));
    for (std::int64_t i = 0; i < multiplicity; ++i) {
        power = power.multiply(p);
    }
    SpectralComponent out;
    // The idempotent: 1 modulo p^m and 0 modulo chi / p^m.
    return BigRationalPoly::from_ratpoly(chi)
        .divide(power)
        .and_then([&](const BigRatPolyDivMod& cofactor) {
            return inverse_mod(cofactor.quotient, power).and_then([&](const BigRationalPoly& u) { return at_matrix(u.multiply(cofactor.quotient), a); });
        })
        .transform(assign_to(out.projector))
        .and_then([&] { return factor.degree() == 1 ? linear_part(out, factor) : quadratic_part(out, a, factor, power, multiplicity); })
        .and_then([&](const Matrix& semisimple) { return a.multiply(out.projector) - semisimple; })
        .transform(assign_to(out.nilpotent))
        .and_then([&] { return nilpotency_index(out.nilpotent); })
        .transform(assign_to(out.index))
        .transform([&] { return std::move(out); });
}

// N^j P / j! for j below the index.
[[nodiscard]] auto nilpotent_powers(const SpectralComponent& c) -> Result<std::vector<Matrix>> {
    std::vector<Matrix> out{c.projector};
    return try_for_each(std::views::iota(1UZ, std::max(c.index, 1UZ)), [&](std::size_t j) {
        return zip_results(out.back().multiply(c.nilpotent), Rational::make(1, static_cast<std::int64_t>(j)))
            .and_then(unpacked([](const Matrix& m, const Rational& inverse) { return m.scale(inverse); }))
            .transform([&](Matrix next) { out.push_back(std::move(next)); });
    }).transform([&] { return std::move(out); });
}

// --- Canonical exponential forms ----------------------------------------------------

struct Key {
    Rational alpha;
    Rational beta;
    ExpKind kind;
    std::size_t power;
};

[[nodiscard]] auto rational_less(const Rational& a, const Rational& b) -> bool {
    return static_cast<__int128>(a.numerator()) * b.denominator() <
           static_cast<__int128>(b.numerator()) * a.denominator();
}

struct KeyLess {
    [[nodiscard]] auto operator()(const Key& a, const Key& b) const -> bool {
        if (a.alpha != b.alpha) {
            return rational_less(a.alpha, b.alpha);
        }
        if (a.beta != b.beta) {
            return rational_less(a.beta, b.beta);
        }
        return std::tie(a.kind, a.power) < std::tie(b.kind, b.power);
    }
};

class FormBuilder {
public:
    FormBuilder(std::size_t rows, std::size_t cols) : rows_(rows), cols_(cols) {}

    [[nodiscard]] auto add(const Key& key, const Matrix& m) -> Result<void> {
        auto [it, fresh] = terms_.try_emplace(key, m);
        return fresh ? Result<void>{} : it->second.add(m).transform(assign_to(it->second));
    }

    [[nodiscard]] auto build() const -> ExponentialForm {
        ExponentialForm f{.rows = rows_, .cols = cols_, .terms = {}};
        for (const auto& [k, m] : terms_) {
            if (!is_zero_matrix(m)) {
                f.terms.push_back({.alpha = k.alpha,
                                   .beta = k.beta,
                                   .kind = k.kind,
                                   .power = k.power,
                                   .coefficient = m});
            }
        }
        return f;
    }

private:
    std::size_t rows_;
    std::size_t cols_;
    std::map<Key, Matrix, KeyLess> terms_;
};

[[nodiscard]] auto rational_expr(const Rational& r) -> Result<Expr> {
    return Expr::rational(r.numerator(), r.denominator());
}

[[nodiscard]] auto to_real(const Rational& r) -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

[[nodiscard]] auto simplified_rows(const std::vector<std::vector<Expr>>& terms, std::size_t cols)
    -> Result<std::vector<std::vector<Expr>>> {
    const auto entry = [&](std::size_t k) { return simplify(terms.at(k).empty() ? Expr::integer(0) : Expr::sum(terms.at(k))); };
    return try_transform(std::views::iota(0UZ, cols == 0 ? 0 : terms.size() / cols), [&](std::size_t i) { return try_transform(std::views::iota(i * cols, (i + 1) * cols), entry); });
}

// Appends scalar * m(i, j) to entry (i, j) of the flat list of term lists.
[[nodiscard]] auto scatter(std::vector<std::vector<Expr>>& entries, const Matrix& m,
                           const Expr& scalar) -> Result<void> {
    return try_for_each(std::views::iota(0UZ, m.rows() * m.cols()), [&](std::size_t k) {
        const Rational& value = m.at(k / m.cols(), k % m.cols());
        return value.is_zero() ? Result<void>{} : rational_expr(value).transform([&](Expr c) { entries.at(k).push_back(Expr::product({std::move(c), scalar})); });
    });
}

// --- BCH ------------------------------------------------------------------------

// A series in the free associative algebra, holding for a word of length n its coefficient
// times n!, an integer. int64 suffices up to degree kMaxBchDegree.
using Series = std::map<std::string, std::int64_t>;

[[nodiscard]] auto choose(std::size_t n, std::size_t k) -> std::int64_t {
    std::int64_t out = 1;
    for (std::size_t i = 1; i <= k; ++i) {
        out = out * static_cast<std::int64_t>(n - k + i) / static_cast<std::int64_t>(i);
    }
    return out;
}

[[nodiscard]] auto series_product(const Series& a, const Series& b, std::size_t degree) -> Series {
    Series out;
    for (const auto& [u, x] : a) {
        for (const auto& [v, y] : b) {
            if (u.size() + v.size() <= degree) {
                const std::string word = u + v;
                out[word] += x * y * choose(word.size(), u.size());
            }
        }
    }
    return out;
}

[[nodiscard]] auto bracket(const Matrix& a, const Matrix& b) -> Result<Matrix> { return a.multiply(b) - b.multiply(a); }

}  // namespace

auto spectral_decomposition(const Matrix& a) -> Result<std::vector<SpectralComponent>> {
    if (!a.is_square() || a.rows() == 0) {
        return make_error<std::vector<SpectralComponent>>(MathError::domain_error);
    }
    return characteristic_polynomial_int64(a).and_then([&](const RationalPoly& chi) {
        return small_factors(BigRationalPoly::from_ratpoly(chi)).and_then([&](const std::vector<std::pair<BigRationalPoly, std::int64_t>>& factors) {
            return try_transform(factors, [&](const auto& factor) {
                return factor.first.to_ratpoly().and_then([&](const RationalPoly& f) { return component_of(a, chi, f, factor.second); });
            });
        });
    });
}

auto exponential_form(const Matrix& a) -> Result<ExponentialForm> {
    FormBuilder builder(a.rows(), a.cols());
    const auto add_power = [&](const SpectralComponent& c, const Matrix& m, std::size_t j) {
        if (!c.quadratic) {
            return builder.add({c.alpha, c.beta, ExpKind::plain, j}, m);
        }
        return c.rotation.multiply(m).and_then([&](const Matrix& jm) {
            return builder.add({c.alpha, c.beta, ExpKind::cosine, j}, m).and_then([&] { return builder.add({c.alpha, c.beta, ExpKind::sine, j}, jm); });
        });
    };
    return spectral_decomposition(a)
        .and_then([&](const std::vector<SpectralComponent>& parts) {
            return try_for_each(parts, [&](const SpectralComponent& c) {
                return nilpotent_powers(c).and_then([&](const std::vector<Matrix>& powers) {
                    return try_for_each(std::views::iota(0UZ, powers.size()), [&](std::size_t j) { return add_power(c, powers.at(j), j); });
                });
            });
        })
        .transform([&] { return builder.build(); });
}

auto affine_solution_form(const Matrix& a, const Matrix& b, const Matrix& x0)
    -> Result<ExponentialForm> {
    const std::size_t n = a.rows();
    if (!a.is_square() || n == 0 || b.rows() != n || b.cols() != 1 || x0.rows() != n ||
        x0.cols() != 1) {
        return make_error<ExponentialForm>(MathError::domain_error);
    }
    // (x, 1)' = [[A, b], [0, 0]] (x, 1), and x is the head of (x, 1).
    const auto one = Rational::from_int(1);
    const auto augmented = matrix_of(n + 1, n + 1, [&](std::size_t i, std::size_t j) { return i == n ? Rational{} : j == n ? b.at(i, 0) : a.at(i, j); });
    const auto initial = matrix_of(n + 1, 1, [&](std::size_t i, std::size_t) { return i == n ? one : x0.at(i, 0); });
    const auto head = matrix_of(n, n + 1, [&](std::size_t i, std::size_t j) { return i == j ? one : Rational{}; });
    FormBuilder builder(n, 1);
    return augmented.and_then([](const Matrix& m) { return exponential_form(m); })
        .and_then([&](const ExponentialForm& form) {
            return try_for_each(form.terms, [&](const ExponentialTerm& t) {
                return (head * (t.coefficient * initial)).and_then([&](const Matrix& v) { return builder.add({t.alpha, t.beta, t.kind, t.power}, v); });
            });
        })
        .transform([&] { return builder.build(); });
}

auto derivative_form(const ExponentialForm& f) -> Result<ExponentialForm> {
    FormBuilder builder(f.rows, f.cols);
    return try_for_each(f.terms, [&](const ExponentialTerm& t) {
        const auto push = [&](bool there, ExpKind kind, std::size_t power, const Rational& factor) {
            return there ? t.coefficient.scale(factor).and_then([&](const Matrix& m) { return builder.add({t.alpha, t.beta, kind, power}, m); }) : Result<void>{};
        };
        // cos' = beta sine and sine' = cos in the sense of ExpKind.
        return push(true, t.kind, t.power, t.alpha)
            .and_then([&] { return push(t.power > 0, t.kind, t.power - 1, Rational::from_int(static_cast<std::int64_t>(t.power))); })
            .and_then([&] { return push(t.kind == ExpKind::cosine, ExpKind::sine, t.power, t.beta); })
            .and_then([&] { return push(t.kind == ExpKind::sine, ExpKind::cosine, t.power, Rational::from_int(1)); });
    }).transform([&] { return builder.build(); });
}

auto value_at_zero(const ExponentialForm& f) -> Result<Matrix> {
    return try_fold(f.terms, Matrix::zero(f.rows, f.cols), [](const Matrix& sum, const ExponentialTerm& t) {
        return t.power != 0 || t.kind == ExpKind::sine ? Result<Matrix>{sum} : sum.add(t.coefficient);
    });
}

auto evaluate_form(const ExponentialForm& f, double t) -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (!std::isfinite(t)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out(f.rows * f.cols, 0.0);
    for (const ExponentialTerm& term : f.terms) {
        const double beta = to_real(term.beta);
        const double w = std::sqrt(std::abs(beta));
        double s = std::pow(t, static_cast<double>(term.power)) * std::exp(to_real(term.alpha) * t);
        if (term.kind == ExpKind::cosine) {
            s *= beta < 0 ? std::cos(w * t) : std::cosh(w * t);
        } else if (term.kind == ExpKind::sine) {
            s *= (beta < 0 ? std::sin(w * t) : std::sinh(w * t)) / w;
        }
        auto slot = out.begin();
        for (std::size_t i = 0; i < f.rows; ++i) {
            for (std::size_t j = 0; j < f.cols; ++j, ++slot) {
                *slot += s * to_real(term.coefficient.at(i, j));
            }
        }
    }
    if (!std::ranges::all_of(out, [](double v) { return std::isfinite(v); })) {
        return make_error<Out>(MathError::overflow);
    }
    return out;
}

namespace {

// t^power e^(alpha t), times the cosine or the sine over w for w = sqrt(|beta|).
[[nodiscard]] auto scalar_of(const ExponentialTerm& term, const Expr& t) -> Result<Expr> {
    const bool circular = term.beta.numerator() < 0;
    const auto frequency = (circular ? term.beta.negate() : Result<Rational>{term.beta}).and_then(rational_expr);
    return zip_results(rational_expr(term.alpha), frequency, Expr::rational(1, 2)).transform(unpacked([&](const Expr& alpha, const Expr& square, const Expr& half) {
        std::vector<Expr> factors;
        if (term.power > 0) {
            factors.push_back(Expr::power(t, Expr::integer(static_cast<std::int64_t>(term.power))));
        }
        if (!term.alpha.is_zero()) {
            factors.push_back(Expr::apply("exp", {Expr::product({alpha, t})}));
        }
        if (term.kind != ExpKind::plain) {
            const Expr w = Expr::power(square, half);
            const Expr angle = Expr::product({w, t});
            const bool cosine = term.kind == ExpKind::cosine;
            factors.push_back(Expr::apply(cosine ? (circular ? "cos" : "cosh") : (circular ? "sin" : "sinh"), {angle}));
            if (!cosine) {
                factors.push_back(Expr::power(w, Expr::integer(-1)));
            }
        }
        return factors.empty() ? Expr::integer(1) : Expr::product(std::move(factors));
    }));
}

}  // namespace

auto form_to_expr(const ExponentialForm& f, const std::string& t)
    -> Result<std::vector<std::vector<Expr>>> {
    const Expr var = Expr::symbol(t);
    std::vector<std::vector<Expr>> entries(f.rows * f.cols);
    return try_for_each(f.terms, [&](const ExponentialTerm& term) {
        return scalar_of(term, var).and_then([&](const Expr& scalar) { return scatter(entries, term.coefficient, scalar); });
    }).and_then([&] { return simplified_rows(entries, f.cols); });
}

auto primary_matrix_function(const Matrix& a, const SymbolicDerivatives& f)
    -> Result<std::vector<std::vector<Expr>>> {
    using Out = std::vector<std::vector<Expr>>;
    if (!f) {
        return make_error<Out>(MathError::domain_error);
    }
    std::vector<std::vector<Expr>> entries(a.rows() * a.cols());
    // f(alpha + J) with J^2 = beta: the even and odd parts in root = sqrt(beta).
    const auto add_pair = [&](const SpectralComponent& c, const Matrix& m, std::size_t j, const Expr& alpha, const Expr& beta, const Expr& half) {
        const Expr minus_one = Expr::integer(-1);
        const Expr root = Expr::power(beta, half);
        return zip_results(f(j, Expr::sum({alpha, root})), f(j, Expr::sum({alpha, Expr::product({minus_one, root})})), c.rotation.multiply(m), Expr::rational(-1, 2))
            .and_then(unpacked([&](const Expr& plus, const Expr& minus, const Matrix& jm, const Expr& minus_half) {
                const Expr even = Expr::product({half, Expr::sum({plus, minus})});
                const Expr odd = Expr::product({half, Expr::power(beta, minus_half), Expr::sum({plus, Expr::product({minus_one, minus})})});
                return scatter(entries, m, even).and_then([&] { return scatter(entries, jm, odd); });
            }));
    };
    const auto add_component = [&](const SpectralComponent& c) {
        return zip_results(nilpotent_powers(c), rational_expr(c.alpha), rational_expr(c.beta), Expr::rational(1, 2)).and_then(unpacked([&](const std::vector<Matrix>& powers, const Expr& alpha, const Expr& beta, const Expr& half) {
            if (c.quadratic && c.beta.numerator() < 0) {
                return make_error<void>(MathError::not_implemented);
            }
            return try_for_each(std::views::iota(0UZ, powers.size()), [&](std::size_t j) {
                const Matrix& m = powers.at(j);
                return c.quadratic ? add_pair(c, m, j, alpha, beta, half) : f(j, alpha).and_then([&](const Expr& value) { return scatter(entries, m, value); });
            });
        }));
    };
    return spectral_decomposition(a)
        .and_then([&](const std::vector<SpectralComponent>& parts) { return try_for_each(parts, add_component); })
        .and_then([&] { return simplified_rows(entries, a.cols()); });
}

auto bch_series(std::size_t max_degree) -> Result<std::vector<std::vector<LieTerm>>> {
    using Out = std::vector<std::vector<LieTerm>>;
    if (max_degree == 0 || max_degree > kMaxBchDegree) {
        return make_error<Out>(MathError::domain_error);
    }
    // W = e^X e^Y - 1.
    Series w;
    for (std::size_t i = 0; i <= max_degree; ++i) {
        for (std::size_t j = 0; i + j <= max_degree; ++j) {
            if (i + j > 0) {
                w.emplace(std::string(i, 'X') + std::string(j, 'Y'), choose(i + j, i));
            }
        }
    }
    // Z = log(1 + W), times the least common multiple of 1 .. kMaxBchDegree.
    constexpr std::int64_t kScale = 2520;
    Series z;
    Series power = w;
    for (std::size_t k = 1; k <= max_degree; ++k) {
        const std::int64_t c = (k % 2 == 1 ? kScale : -kScale) / static_cast<std::int64_t>(k);
        for (const auto& [word, x] : power) {
            z[word] += x * c;
        }
        if (k < max_degree) {
            power = series_product(power, w, max_degree);
        }
    }
    // Dynkin: a Lie element of degree d is 1/d times the bracketing of its words.
    std::vector<std::map<std::string, std::int64_t>> lie(max_degree);
    for (const auto& [word, x] : z) {
        std::string key = word;
        std::int64_t c = x;
        if (key.size() >= 2) {
            auto last = key.back();
            auto before = key.at(key.size() - 2);
            if (last == before) {
                continue;
            }
            if (before == 'Y') {
                key.replace(key.size() - 2, 2, "XY");
                c = -c;
            }
        }
        lie.at(word.size() - 1)[key] += c;
    }
    std::int64_t factorial = 1;
    return try_transform(std::views::iota(std::int64_t{1}, std::ssize(lie) + std::int64_t{1}), [&](std::int64_t d) {
        factorial *= d;
        const auto below = BigInt::from_i64(kScale * factorial * d);
        const auto occurs = [](const auto& entry) { return entry.second != 0; };
        return try_transform(lie.at(static_cast<std::size_t>(d - 1)) | std::views::filter(occurs), [&](const auto& entry) {
            return BigRational::make(BigInt::from_i64(entry.second), below).transform([&](BigRational q) { return LieTerm{.word = entry.first, .coefficient = std::move(q)}; });
        });
    });
}

auto bch_matrices(const Matrix& x, const Matrix& y, std::size_t max_degree)
    -> Result<std::vector<Matrix>> {
    if (!x.is_square() || !y.is_square() || x.rows() != y.rows() || x.rows() == 0) {
        return make_error<std::vector<Matrix>>(MathError::domain_error);
    }
    // Words share suffixes, whose brackets are computed once.
    std::map<std::string, Matrix> memo{{"X", x}, {"Y", y}};
    const auto value = [&](const std::string& word) {
        return try_for_each(std::views::iota(2UZ, std::max(word.size(), 1UZ) + 1), [&](std::size_t length) {
            const std::string suffix = word.substr(word.size() - length);
            return memo.contains(suffix) ? Result<void>{} : bracket(suffix.front() == 'X' ? x : y, memo.at(suffix.substr(1))).transform([&](Matrix m) { memo.emplace(suffix, std::move(m)); });
        }).transform([&] { return memo.at(word); });
    };
    const auto coefficient = [](const LieTerm& term) { return BigRationalPoly::constant(term.coefficient).to_ratpoly().transform([](const RationalPoly& c) { return c.coefficient(0); }); };
    return bch_series(max_degree).and_then([&](const std::vector<std::vector<LieTerm>>& series) {
        return try_transform(series, [&](const std::vector<LieTerm>& degree) {
            return try_fold(degree, Matrix::zero(x.rows(), x.rows()), [&](const Matrix& sum, const LieTerm& term) {
                return zip_results(coefficient(term), value(term.word)).and_then(unpacked([&](const Rational& c, const Matrix& m) { return sum + m.scale(c); }));
            });
        });
    });
}

}  // namespace nimblecas
