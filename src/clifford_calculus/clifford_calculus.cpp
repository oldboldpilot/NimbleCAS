// Calculus of functions with values in a Clifford algebra: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.clifford_calculus;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_algebra.symbolic;
import nimblecas.diff;
import nimblecas.forms;
import nimblecas.integers;
import nimblecas.symbolic;
import nimblecas.tensor_algebra.zero;

namespace nimblecas {
namespace {

using Field = CliffordElement<Expr>;

auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }

auto symbolic(const BigRational& a) -> Result<Expr> {
    const auto n = a.numerator().to_i64();
    const auto d = a.denominator().to_i64();
    return n && d ? Expr::rational(*n, *d) : make_error<Expr>(MathError::overflow);
}

auto fits(const CliffordAlgebra& algebra, const CoordinateNames& names) -> bool {
    return names.size() == algebra.generators() && std::set(names.begin(), names.end()).size() == names.size() && std::ranges::none_of(names, &std::string::empty);
}

// The inverse of the form, by rows; domain_error where there is none.
auto inverse_form(const ConstantMetric& g) -> Result<ConstantMetric> {
    if (g.empty()) {
        return g;
    }
    return BigMatrix::from_rows(g)
        .and_then([&](const BigMatrix& m) { return m.solve(BigMatrix::identity(g.size())); })
        .transform([&](const BigMatrix& m) {
            ConstantMetric out(g.size());
            for (const std::size_t i : indices(g.size())) {
                std::ranges::transform(indices(g.size()), std::back_inserter(out[i]), [&](std::size_t j) { return m.at(i, j); });
            }
            return out;
        })
        .transform_error([](MathError) { return MathError::domain_error; });
}

// The reciprocal vectors.
auto reciprocal_vectors(const CliffordAlgebra& algebra) -> Result<std::vector<Field>> {
    return inverse_form(algebra.form()).and_then([&](const ConstantMetric& inverse) {
        return try_transform(inverse, [&](const std::vector<BigRational>& row) {
            return try_transform(row, symbolic).and_then([&](const std::vector<Expr>& c) { return Field::vector(algebra, c); });
        });
    });
}

auto partial(const Field& f, const std::string& name) -> Result<Field> {
    return try_transform(f.coefficients(), [&](const Expr& c) { return differentiate(c, name); }).and_then([&](std::vector<Expr> c) { return Field::make(f.algebra(), std::move(c)); });
}

// The sum over i of product(e^i, dF/dx_i), for the coordinates from `first` on.
auto derivative_by(const Field& f, const CoordinateNames& names, const std::function<Result<Field>(const Field&, const Field&)>& product, std::size_t first = 0) -> Result<Field> {
    if (!fits(f.algebra(), names)) {
        return make_error<Field>(MathError::domain_error);
    }
    return zip_results(reciprocal_vectors(f.algebra()), Field::scalar(f.algebra(), Expr::integer(0))).and_then([&](const auto& parts) {
        const auto& [vectors, zero] = parts;
        return try_fold(indices(names.size()) | std::views::drop(first), zero, [&](const Field& sum, std::size_t i) {
            return partial(f, names[i]).and_then([&](const Field& d) { return product(vectors[i], d); }).and_then([&](const Field& term) { return sum.add(term); });
        });
    });
}
auto from_left(const Field& e, const Field& d) -> Result<Field> { return e.multiply(d); }

auto root_of_square(const BigRational& a) -> Result<BigRational> {
    return zip_results(integers::integer_root(a.numerator(), 2), integers::integer_root(a.denominator(), 2)).and_then([](const auto& r) {
        const auto& [p, q] = r;
        return p.exact && q.exact ? BigRational::make(p.root, q.root) : make_error<BigRational>(MathError::not_implemented);
    });
}

// The part of one grade as a form.
auto form_of_grade(const Field& a, const CoordinateNames& names, std::size_t grade) -> Result<DifferentialForm> {
    std::vector<std::pair<std::vector<std::size_t>, Expr>> terms;
    for (std::size_t m = 0; m < a.coefficients().size(); ++m) {
        if (static_cast<std::size_t>(std::popcount(m)) == grade) {
            std::vector<std::size_t> places;
            std::ranges::copy_if(indices(names.size()), std::back_inserter(places), [&](std::size_t k) { return (m >> k & 1) != 0; });
            terms.emplace_back(std::move(places), a.coefficients()[m]);
        }
    }
    return DifferentialForm::from_components(names, grade, terms);
}

}  // namespace

auto vector_derivative(const Field& f, const CoordinateNames& names) -> Result<Field> { return derivative_by(f, names, from_left); }

auto right_vector_derivative(const Field& f, const CoordinateNames& names) -> Result<Field> {
    return derivative_by(f, names, [](const Field& e, const Field& d) { return d.multiply(e); });
}

auto vector_derivative_parts(const Field& f, const CoordinateNames& names) -> Result<DerivativeParts> {
    return zip_results(derivative_by(f, names, [](const Field& e, const Field& d) { return e.left_contraction(d); }), derivative_by(f, names, [](const Field& e, const Field& d) { return e.outer(d); }))
        .transform([](auto parts) { return DerivativeParts{std::get<0>(std::move(parts)), std::get<1>(std::move(parts))}; });
}

auto clifford_laplacian(const Field& f, const CoordinateNames& names) -> Result<Field> {
    if (!fits(f.algebra(), names)) {
        return make_error<Field>(MathError::domain_error);
    }
    return zip_results(inverse_form(f.algebra().form()), Field::scalar(f.algebra(), Expr::integer(0))).and_then([&](const auto& parts) {
        const auto& [inverse, zero] = parts;
        return try_fold(indices(names.size()), zero, [&](const Field& sum, std::size_t i) {
            return partial(f, names[i]).and_then([&](const Field& d) {
                return try_fold(indices(names.size()), sum, [&](const Field& inner, std::size_t j) -> Result<Field> {
                    if (inverse[i][j].is_zero()) {
                        return inner;
                    }
                    return zip_results(partial(d, names[j]), symbolic(inverse[i][j])).and_then([](const auto& p) { return std::get<0>(p).scale(std::get<1>(p)); }).and_then([&](const Field& term) {
                        return inner.add(term);
                    });
                });
            });
        });
    });
}

auto is_monogenic(const Field& f, const CoordinateNames& names) -> Result<Proof> {
    return vector_derivative(f, names).and_then([](const Field& d) { return prove_all_zero(d.coefficients()); });
}

auto monogenic_extension(const Field& f, const CoordinateNames& names) -> Result<Field> {
    if (names.empty() || !fits(f.algebra(), names) || !std::ranges::all_of(f.coefficients(), [&](const Expr& c) { return free_of(c, Expr::symbol(names.front())); })) {
        return make_error<Field>(MathError::domain_error);
    }
    const Expr x = Expr::symbol(names.front());
    return reciprocal_vectors(f.algebra())
        .and_then([](const std::vector<Field>& vectors) { return vectors.front().inverse(); })
        .transform_error([](MathError e) { return e == MathError::division_by_zero ? MathError::domain_error : e; })
        .and_then([&](const Field& inverse) {
            struct State {
                Field sum;
                Field term;  // the k-th derivative by x_1 at x_1 = 0, divided by k!
            };
            const auto step = [&](State s, std::int64_t k) -> Result<State> {
                if (s.term.is_zero()) {
                    return s;
                }
                return derivative_by(s.term, names, from_left, 1)
                    .and_then([&](const Field& d) { return inverse.multiply(d); })
                    .and_then([&](const Field& d) { return Expr::rational(-1, k).and_then([&](const Expr& c) { return d.scale(c); }); })
                    .and_then([&](const Field& next) {
                        return next.scale(x.pow(Expr::integer(k))).and_then([&](const Field& t) { return s.sum.add(t); }).transform([&](const Field& sum) { return State{sum, next}; });
                    });
            };
            // 20! is the last factorial of 64 bits.
            return try_fold(std::views::iota(std::int64_t{1}, std::int64_t{21}), State{f, f}, step).and_then([&](const State& s) {
                return derivative_by(s.term, names, from_left, 1).and_then([&](const Field& next) { return next.is_zero() ? Result<Field>{s.sum} : make_error<Field>(MathError::not_implemented); });
            });
        });
}

// --- Forms ----------------------------------------------------------------------------------------------

auto clifford_of_form(const DifferentialForm& w, const ConstantMetric& g) -> Result<Field> {
    if (g.size() != w.dimension()) {
        return make_error<Field>(MathError::domain_error);
    }
    return inverse_form(g).and_then(CliffordAlgebra::from_form).and_then([&](const CliffordAlgebra& algebra) {
        std::map<std::uint32_t, Expr> terms;
        for (const auto& [places, c] : w.components()) {
            terms.emplace(std::ranges::fold_left(places, 0U, [](std::uint32_t m, std::size_t k) { return m | 1U << k; }), c);
        }
        return Field::from_terms(algebra, terms);
    });
}

auto forms_of_clifford(const Field& a, const CoordinateNames& names) -> Result<std::vector<DifferentialForm>> {
    if (!fits(a.algebra(), names)) {
        return make_error<std::vector<DifferentialForm>>(MathError::domain_error);
    }
    return try_transform(indices(names.size() + 1), [&](std::size_t k) { return form_of_grade(a, names, k); });
}

auto constant_metric_hodge_star(const DifferentialForm& w, const ConstantMetric& g) -> Result<DifferentialForm> {
    // u ^ (reverse(w) V) = <u, w> V for V = sqrt|det g| dx_1 ^ .. ^ dx_n.
    return clifford_of_form(w, g).and_then([&](const Field& a) {
        // The algebra has the inverse form.
        const BigRational inverse_determinant = a.algebra().determinant();
        const auto size = (inverse_determinant.sign() < 0 ? inverse_determinant.negate() : inverse_determinant).reciprocal().and_then(root_of_square).and_then(symbolic);
        return zip_results(size, Field::pseudoscalar(a.algebra()), a.reverse()).and_then([](const auto& p) {
            const auto& [root, top, back] = p;
            return back.multiply(top).and_then([&](const Field& s) { return s.scale(root); });
        });
    }).and_then([&](const Field& s) { return form_of_grade(s, w.coordinates(), w.dimension() - w.degree()); });
}

auto constant_metric_codifferential(const DifferentialForm& w, const ConstantMetric& g) -> Result<DifferentialForm> {
    if (w.degree() == 0) {
        return clifford_of_form(w, g).transform([&](const Field&) { return DifferentialForm::zero(w.coordinates(), 0); });
    }
    return clifford_of_form(w, g).and_then([&](const Field& a) {
        return zip_results(Field::scalar(a.algebra(), Expr::integer(0)), Result<Field>{a}).and_then([&](const auto& p) {
            return try_fold(indices(w.dimension()), std::get<0>(p), [&](const Field& sum, std::size_t i) {
                return zip_results(Field::generator(a.algebra(), i + 1), partial(a, w.coordinates()[i])).and_then([](const auto& f) { return std::get<0>(f).left_contraction(std::get<1>(f)); }).and_then([&](const Field& term) {
                    return sum.subtract(term);
                });
            });
        });
    }).and_then([&](const Field& d) { return form_of_grade(d, w.coordinates(), w.degree() - 1); });
}

auto kaehler_dirac_operator(const Field& a, const CoordinateNames& names) -> Result<Field> {
    if (!fits(a.algebra(), names)) {
        return make_error<Field>(MathError::domain_error);
    }
    return Field::scalar(a.algebra(), Expr::integer(0)).and_then([&](const Field& zero) {
        return try_fold(indices(names.size()), zero, [&](const Field& sum, std::size_t i) {
            return zip_results(Field::generator(a.algebra(), i + 1), partial(a, names[i])).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); }).and_then([&](const Field& term) {
                return sum.add(term);
            });
        });
    });
}

// --- Grassmann variables --------------------------------------------------------------------------------

namespace {

template <class S>
auto one_over(std::int64_t k) -> Result<S> {
    if constexpr (std::same_as<S, double>) {
        return 1.0 / static_cast<double>(k);
    } else if constexpr (std::same_as<S, BigRational>) {
        return BigRational::from_int(k).reciprocal();
    } else {
        return Expr::rational(1, k);
    }
}
template <class S>
auto negated(const S& a) -> S {
    if constexpr (std::same_as<S, double>) {
        return -a;
    } else if constexpr (std::same_as<S, BigRational>) {
        return a.negate();
    } else {
        return Expr::integer(-1).mul(a);
    }
}

}  // namespace

template <CliffordScalar S>
auto grassmann_derivative(const CliffordElement<S>& f, std::size_t k) -> Result<CliffordElement<S>> {
    if (k < 1 || k > f.algebra().generators()) {
        return make_error<CliffordElement<S>>(MathError::domain_error);
    }
    const std::uint32_t bit = 1U << (k - 1);
    std::map<std::uint32_t, S> terms;
    for (std::uint32_t m = 0; m < f.coefficients().size(); ++m) {
        if ((m & bit) != 0) {
            // e_k passes the generators before it.
            const bool odd = std::popcount(m & (bit - 1)) % 2 == 1;
            terms.emplace(m ^ bit, odd ? negated(f.coefficients()[m]) : f.coefficients()[m]);
        }
    }
    return CliffordElement<S>::from_terms(f.algebra(), terms);
}

template <CliffordScalar S>
auto berezin_integral(const CliffordElement<S>& f) -> Result<S> {
    return f.coefficient(static_cast<std::uint32_t>(f.algebra().dimension() - 1));
}

template <CliffordScalar S>
auto outer_exponential(const CliffordElement<S>& f) -> Result<CliffordElement<S>> {
    if (std::ranges::contains(f.grades(), std::size_t{0})) {
        return make_error<CliffordElement<S>>(MathError::domain_error);
    }
    // 1 + f (1 + f / 2 (1 + f / 3 ...)); f to the power n + 1 is 0.
    const auto order = static_cast<std::int64_t>(f.algebra().generators());
    return one_over<S>(1).and_then([&](const S& one) { return CliffordElement<S>::scalar(f.algebra(), one); }).and_then([&](const CliffordElement<S>& unit) {
        return try_fold(std::views::iota(std::int64_t{1}, order + 1) | std::views::reverse, unit, [&](const CliffordElement<S>& sum, std::int64_t k) {
            return zip_results(f.outer(sum), one_over<S>(k)).and_then([](const auto& p) { return std::get<0>(p).scale(std::get<1>(p)); }).and_then([&](const CliffordElement<S>& t) { return unit.add(t); });
        });
    });
}

template auto grassmann_derivative<double>(const CliffordElement<double>&, std::size_t) -> Result<CliffordElement<double>>;
template auto grassmann_derivative<BigRational>(const CliffordElement<BigRational>&, std::size_t) -> Result<CliffordElement<BigRational>>;
template auto grassmann_derivative<Expr>(const CliffordElement<Expr>&, std::size_t) -> Result<CliffordElement<Expr>>;
template auto berezin_integral<double>(const CliffordElement<double>&) -> Result<double>;
template auto berezin_integral<BigRational>(const CliffordElement<BigRational>&) -> Result<BigRational>;
template auto berezin_integral<Expr>(const CliffordElement<Expr>&) -> Result<Expr>;
template auto outer_exponential<double>(const CliffordElement<double>&) -> Result<CliffordElement<double>>;
template auto outer_exponential<BigRational>(const CliffordElement<BigRational>&) -> Result<CliffordElement<BigRational>>;
template auto outer_exponential<Expr>(const CliffordElement<Expr>&) -> Result<CliffordElement<Expr>>;

}  // namespace nimblecas
