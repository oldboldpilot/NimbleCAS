// Implementation of nimblecas.semigroup.
// @author Olumuyiwa Oluwasanmi

module nimblecas.semigroup;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.matexp;
import nimblecas.eigen;
import nimblecas.dynamics;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.bigmatrix.matrix;
import nimblecas.bigeigen;
import nimblecas.rational_tools;

namespace nimblecas {
namespace {

[[nodiscard]] auto magnitude(const Rational& r) -> Result<Rational> { return r.numerator() < 0 ? r.negate() : Result<Rational>{r}; }

[[nodiscard]] auto larger(const Rational& a, const Rational& b) -> Result<Rational> {
    return a.subtract(b).transform([&](const Rational& d) { return d.numerator() < 0 ? b : a; });
}
[[nodiscard]] auto smaller(const Rational& a, const Rational& b) -> Result<Rational> {
    return a.subtract(b).transform([&](const Rational& d) { return d.numerator() < 0 ? a : b; });
}

// The largest of the sums over i of |entry(k, i)|.
template <typename F>
[[nodiscard]] auto largest_sum(std::size_t sums, std::size_t terms, F entry) -> Result<Rational> {
    return try_fold(std::views::iota(0UZ, sums), Rational{}, [&](const Rational& best, std::size_t k) {
        return try_fold(std::views::iota(0UZ, terms), Rational{}, [&](const Rational& sum, std::size_t i) { return sum + magnitude(entry(k, i)); })
            .and_then([&](const Rational& sum) { return larger(best, sum); });
    });
}

// Whether the symmetric matrix m is positive semidefinite. Its eigenvalues are real, and none is negative exactly when
// the signs of the coefficients of the characteristic polynomial alternate from the leading one down, zeros aside.
[[nodiscard]] auto is_psd_symmetric(const Matrix& m) -> Result<bool> {
    return to_bigmatrix(m)
        .and_then([](const BigMatrix& big) { return characteristic_polynomial(big); })
        .transform([](const std::vector<BigRational>& coefficients) {
            int wanted = -1;
            return std::ranges::all_of(coefficients | std::views::reverse, [&wanted](const BigRational& c) {
                wanted = -wanted;
                return c.sign() * wanted >= 0;
            });
        });
}

[[nodiscard]] auto is_vector_for(const Matrix& a, const Matrix& v) -> bool { return a.is_square() && v.rows() == a.rows() && v.cols() == 1; }

}  // namespace

auto resolvent(const Matrix& a, const Rational& lambda) -> Result<Matrix> {
    if (!a.is_square()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return (Matrix::identity(a.rows()).scale(lambda) - a).and_then([](const Matrix& shifted) { return shifted.inverse(); });
}

auto spectrum(const Matrix& a) -> Result<Spectrum> {
    if (!a.is_square()) {
        return make_error<Spectrum>(MathError::domain_error);
    }
    return rational_eigenvalues_int64(a).transform([&](std::vector<std::pair<Rational, std::int64_t>> values) {
        const std::int64_t count = std::ranges::fold_left(values | std::views::values, std::int64_t{0}, std::plus{});
        const auto dimension = static_cast<std::int64_t>(a.rows());
        return Spectrum{.rational_values = std::move(values), .rational_count = count, .dimension = dimension, .fully_extracted = count == dimension};
    });
}

auto spectral_radius(const Matrix& a) -> Result<SpectralRadius> {
    return spectrum(a).and_then([&](const Spectrum& found) {
        const bool exact = found.fully_extracted;
        const auto value = exact ? try_fold(found.rational_values | std::views::keys, Rational{},
                                            [](const Rational& best, const Rational& v) { return magnitude(v).and_then([&](const Rational& size) { return larger(best, size); }); })
                                 : zip_results(operator_norm_1(a), operator_norm_inf(a)).and_then(unpacked(smaller));
        return value.transform([exact](const Rational& radius) { return SpectralRadius{.value = radius, .exact = exact}; });
    });
}

auto adjoint(const Matrix& a) -> Result<Matrix> { return a.transpose(); }

auto operator_norm_1(const Matrix& a) -> Result<Rational> {
    return largest_sum(a.cols(), a.rows(), [&](std::size_t j, std::size_t i) { return a.at(i, j); });
}

auto operator_norm_inf(const Matrix& a) -> Result<Rational> {
    return largest_sum(a.rows(), a.cols(), [&](std::size_t i, std::size_t j) { return a.at(i, j); });
}

auto semigroup(const Matrix& a, const Rational& t, std::int64_t terms) -> Result<Matrix> {
    if (!a.is_square() || terms < 1) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return a.scale(t).and_then([&](const Matrix& ta) { return matrix_exp_taylor(ta, terms); });
}

auto cauchy_solution(const Matrix& a, const Matrix& u0, const Rational& t, std::int64_t terms)
    -> Result<Matrix> {
    if (!is_vector_for(a, u0)) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return semigroup(a, t, terms).and_then([&](const Matrix& flow) { return flow.multiply(u0); });
}

auto verify_semigroup_property(const Matrix& a, const Rational& s, const Rational& t,
                               std::int64_t terms) -> Result<bool> {
    const auto at = [&](const Rational& time) { return semigroup(a, time, terms); };
    return zip_results(at(s), at(t)).and_then(unpacked([&](const Matrix& first, const Matrix& second) {
        return zip_results(s.add(t).and_then(at), first.multiply(second)).transform(unpacked([](const Matrix& whole, const Matrix& product) { return whole.is_equal(product); }));
    }));
}

auto pde_semigroup_solution(const Matrix& generator, const Matrix& u0, const Rational& t,
                            std::int64_t terms) -> Result<Matrix> {
    return cauchy_solution(generator, u0, t, terms);
}

auto is_dissipative(const Matrix& a) -> Result<bool> {
    if (!a.is_square()) {
        return make_error<bool>(MathError::domain_error);
    }
    return a.transpose()
        .and_then([&](const Matrix& at) { return a.add(at); })
        .and_then([](const Matrix& twice_symmetric) { return twice_symmetric.scale(Rational::from_int(-1)); })
        .and_then(is_psd_symmetric);
}

// Lumer and Phillips: a contraction semigroup is generated exactly by a dissipative matrix.
auto is_contraction_generator(const Matrix& a) -> Result<bool> { return is_dissipative(a); }

auto is_hurwitz(const Matrix& a) -> Result<bool> { return is_asymptotically_stable(a); }

auto sylvester_solve(const Matrix& a, const Matrix& b, const Matrix& c) -> Result<Matrix> {
    const std::size_t m = a.rows();
    const std::size_t n = b.rows();
    if (!a.is_square() || !b.is_square() || c.rows() != m || c.cols() != n) {
        return make_error<Matrix>(MathError::domain_error);
    }
    if (m != 0 && n > std::numeric_limits<std::size_t>::max() / m) {
        return make_error<Matrix>(MathError::overflow);
    }
    // The unknown X(i, j) has the number j m + i, so the system is I_n (x) A + B^T (x) I_m.
    const auto left = matrix_of(m * n, m * n, [&](std::size_t row, std::size_t col) {
        const Rational from_a = row / m == col / m ? a.at(row % m, col % m) : Rational{};
        return row % m == col % m ? from_a.add(b.at(col / m, row / m)) : Result<Rational>{from_a};
    });
    const auto right = matrix_of(m * n, 1, [&](std::size_t row, std::size_t) { return c.at(row % m, row / m); });
    return zip_results(left, right)
        .and_then(unpacked([](const Matrix& system, const Matrix& known) { return system.solve(known); }))
        .and_then([&](const Matrix& x) { return matrix_of(m, n, [&](std::size_t i, std::size_t j) { return x.at(j * m + i, 0); }); });
}

auto lyapunov_equation(const Matrix& a, const Matrix& c) -> Result<Matrix> {
    if (!a.is_square()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return a.transpose().and_then([&](const Matrix& at) { return sylvester_solve(a, at, c); });
}

namespace {

// The integral of T(t - s) c s^j over s from 0 to t: the sum over k of the terms j! t^(k + j + 1) / (k + j + 1)! A^k c.
// Each is A t / (k + j + 1) times the one before it. The sum ends at a term that is zero.
[[nodiscard]] auto forced_response(const Matrix& a, const Matrix& c, std::int64_t j, const Rational& t, std::int64_t terms) -> Result<Matrix> {
    struct State {
        Matrix sum;
        Matrix term;
        std::int64_t k;
    };
    const auto step = [&](std::int64_t k) { return t.divide(Rational::from_int(k + j + 1)); };
    const Matrix nothing = Matrix::zero(c.rows(), 1);
    const auto next_term = [&](const State& s) {
        return zip_results(a.multiply(s.term), step(s.k)).and_then(unpacked([](const Matrix& next, const Rational& factor) { return next.scale(factor); }));
    };
    return zip_results(rational_power(t, static_cast<std::size_t>(j)), step(0))
        .and_then(unpacked([](const Rational& power, const Rational& factor) { return power.multiply(factor); }))
        .and_then([&](const Rational& weight) { return c.scale(weight); })
        .and_then([&](const Matrix& first) {
            return try_while(State{.sum = first, .term = first, .k = 1}, [&](const State& s) { return s.k < terms && s.term != nothing; }, [&](State s) {
                return next_term(s).and_then([&](Matrix next) {
                    return s.sum.add(next).transform([&](Matrix sum) { return State{.sum = std::move(sum), .term = std::move(next), .k = s.k + 1}; });
                });
            });
        })
        .transform([](State s) { return std::move(s.sum); });
}

}  // namespace

auto variation_of_constants(const Matrix& a, const Matrix& u0, const std::vector<Matrix>& forcing,
                            const Rational& t, std::int64_t terms) -> Result<Matrix> {
    if (terms < 1 || !std::ranges::all_of(forcing, [&](const Matrix& c) { return is_vector_for(a, c); })) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return cauchy_solution(a, u0, t, terms).and_then([&](const Matrix& free) {
        return try_fold(std::views::zip(std::views::iota(std::int64_t{0}), forcing), free, [&](const Matrix& sum, const auto& force) {
            return forced_response(a, std::get<1>(force), std::get<0>(force), t, terms).and_then([&](const Matrix& response) { return sum.add(response); });
        });
    });
}

}  // namespace nimblecas
