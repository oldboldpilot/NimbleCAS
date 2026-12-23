// Characteristic polynomial, determinant, inverse and rational eigenvalues over the unbounded
// rationals -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigeigen;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.bigratpoly;
import nimblecas.bigfactor;

namespace nimblecas {
namespace {

// Bits of the nonzero entries, to within a few per entry.
[[nodiscard]] auto entry_bits(const BigMatrix& a) -> std::size_t {
    const auto bits = [](const BigInt& v) {
        return (v.abs().to_string().size() - 1) * 10 / 3 + 1;
    };
    std::size_t total = 0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            const BigRational& v = a.at(i, j);
            if (!v.is_zero()) {
                total += bits(v.numerator()) + bits(v.denominator()) - 1;
            }
        }
    }
    return total;
}


// Sum of the diagonal entries of m (trace). For the square matrices used here rows == cols;
// the std::min guard keeps it well defined for any shape. BigRational add is infallible, so
// this cannot fail.
[[nodiscard]] auto matrix_trace(const BigMatrix& m) -> BigRational {
    BigRational acc{};  // 0/1
    const std::size_t d = std::min(m.rows(), m.cols());
    for (std::size_t i = 0; i < d; ++i) {
        acc = acc.add(m.at(i, i));
    }
    return acc;
}

// The full Faddeev-LeVerrier state: the characteristic-polynomial coefficients (low-degree
// first, monic) and the final Faddeev matrix M_n (needed for the inverse byproduct).
struct FaddeevState {
    std::vector<BigRational> coeffs;  // p(x) low-degree-first, size n + 1, coeffs[n] == 1
    BigMatrix m_final;                // M_n, satisfying A * M_n + coeffs[0] * I == 0
    std::size_t n{};                  // dimension
};

// Run Faddeev-LeVerrier on a square matrix a. The recurrence (with M_1 = I, c_0 = 1) is
//   M_k     : current Faddeev matrix (starts at M_1 = I)
//   c_k     = -trace(A * M_k) / k
//   M_{k+1} = A * M_k + c_k * I
// and p(x) = x^n + c_1 x^{n-1} + ... + c_n = sum_{k=0}^{n} c_k x^{n-k} with c_0 = 1. Only one
// matrix product per iteration is needed: A * M_k, computed for the trace, is exactly the
// term reused to form M_{k+1}, so we never multiply twice. Every division is by an integer
// k in {1, ..., n} (never zero) and is exact over Q.
[[nodiscard]] auto run_faddeev_leverrier(const BigMatrix& a) -> Result<FaddeevState> {
    if (!a.is_square()) {
        return make_error<FaddeevState>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    if (n > kMaxBigEigenSize || entry_bits(a) > kMaxBigEigenBits) {
        return make_error<FaddeevState>(MathError::not_implemented);
    }

    // c_desc[k] = c_k (descending powers), with the leading coefficient c_0 = 1.
    std::vector<BigRational> c_desc(n + 1);
    c_desc[0] = BigRational::from_int(1);

    // M starts as M_1 = I. For n == 0 the loop below never runs and M stays the (empty) 0x0
    // identity, which is the correct M_0 for the degenerate case.
    BigMatrix m = BigMatrix::identity(n);
    for (std::size_t k = 1; k <= n; ++k) {
        // A * M_k, reused both for the trace and (when k < n) to build M_{k+1}.
        auto am = a.multiply(m);
        if (!am) {
            return make_error<FaddeevState>(am.error());
        }
        // c_k = -trace(A * M_k) / k. k >= 1, so the divisor is nonzero and the divide is exact.
        const BigRational tr = matrix_trace(*am);
        auto ck = tr.negate().divide(BigRational::from_int(static_cast<std::int64_t>(k)));
        if (!ck) {
            return make_error<FaddeevState>(ck.error());
        }
        c_desc[k] = *ck;

        if (k < n) {
            // M_{k+1} = A * M_k + c_k * I.
            auto scaled_id = BigMatrix::identity(n).scale(*ck);
            if (!scaled_id) {
                return make_error<FaddeevState>(scaled_id.error());
            }
            auto next = am->add(*scaled_id);
            if (!next) {
                return make_error<FaddeevState>(next.error());
            }
            m = std::move(*next);  // m is now M_{k+1}
        }
        // On the final iteration (k == n) m is left as M_n, exactly what the inverse needs.
    }

    // Reindex descending c_desc into a low-degree-first coefficient vector:
    //   p(x) = sum_{k=0}^{n} c_desc[k] x^{n-k}  =>  coeff of x^j is c_desc[n - j].
    std::vector<BigRational> coeffs(c_desc.rbegin(), c_desc.rend());
    return FaddeevState{std::move(coeffs), std::move(m), n};
}

}  // namespace

// --- Public API -------------------------------------------------------------

auto characteristic_polynomial(const BigMatrix& a) -> Result<std::vector<BigRational>> {
    auto state = run_faddeev_leverrier(a);
    if (!state) {
        return make_error<std::vector<BigRational>>(state.error());
    }
    return std::move(state->coeffs);
}

auto determinant(const BigMatrix& a) -> Result<BigRational> {
    auto state = run_faddeev_leverrier(a);
    if (!state) {
        return make_error<BigRational>(state.error());
    }
    // det(A) = (-1)^n * p(0); p(0) is the constant term (low-degree-first index 0).
    const BigRational& constant_term = state->coeffs.front();  // coeffs is size n+1 >= 1
    return (state->n % 2 == 0) ? constant_term : constant_term.negate();
}

auto inverse(const BigMatrix& a) -> Result<BigMatrix> {
    auto state = run_faddeev_leverrier(a);
    if (!state) {
        return make_error<BigMatrix>(state.error());
    }
    // A^{-1} = -M_n / c_n, where c_n = p(0) is the constant term. c_n == 0 <=> det(A) == 0
    // <=> A is singular, which has no inverse.
    const BigRational& c_n = state->coeffs.front();
    if (c_n.is_zero()) {
        return make_error<BigMatrix>(MathError::domain_error);  // singular
    }
    auto reciprocal = c_n.reciprocal();  // c_n != 0, so this succeeds
    if (!reciprocal) {
        return make_error<BigMatrix>(reciprocal.error());
    }
    // factor = -1 / c_n; scaling M_n by it yields the inverse.
    const BigRational factor = reciprocal->negate();
    return state->m_final.scale(factor);
}

auto rational_eigenvalues(const BigMatrix& a)
    -> Result<std::vector<std::pair<BigRational, std::int64_t>>> {
    using Eigenvalues = std::vector<std::pair<BigRational, std::int64_t>>;
    auto poly = characteristic_polynomial(a);
    if (!poly) {
        return make_error<Eigenvalues>(poly.error());
    }
    if (poly->size() <= 1) {
        return Eigenvalues{};  // 0x0
    }
    auto factors = factor_over_Q(BigRationalPoly::from_coeffs(*std::move(poly)));
    if (!factors) {
        return make_error<Eigenvalues>(factors.error());
    }
    Eigenvalues out;
    for (const auto& [f, multiplicity] : *factors) {
        if (f.degree() != 1) {
            continue;
        }
        auto root = f.coefficient(0).negate().divide(f.coefficient(1));
        if (!root) {
            return make_error<Eigenvalues>(root.error());
        }
        out.emplace_back(*std::move(root), multiplicity);
    }
    std::ranges::sort(out, [](const auto& x, const auto& y) { return x.first < y.first; });
    return out;
}

}  // namespace nimblecas
