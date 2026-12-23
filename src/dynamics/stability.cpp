// Decisions about the stability of linear systems, in exact numbers of any size.
// @author Olumuyiwa Oluwasanmi

module nimblecas.dynamics;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.bigeigen;

namespace nimblecas {

namespace {

// The Routh array of a monic polynomial of degree 1 or more, given from the constant term on.
auto routh_count(const std::vector<BigRational>& ascending) -> RouthCount {
    using Row = std::vector<BigRational>;
    constexpr RouthCount degenerate{.regular = false, .rhp = 0};
    const std::size_t n = ascending.size() - 1;
    // Two rows of the array, with a zero at the end: the coefficients of even and of odd places from the top.
    Row above(n / 2 + 2);
    Row row(n / 2 + 2);
    for (std::size_t i = 0; const BigRational& coefficient : ascending | std::views::reverse) {
        (i % 2 == 0 ? above : row).at(i / 2) = coefficient;
        ++i;
    }
    std::int64_t changes = 0;
    int sign = above.front().sign();
    for (std::size_t r = 1; r <= n; ++r) {
        if (row.front().sign() == 0) {
            return degenerate;
        }
        changes += row.front().sign() == sign ? 0 : 1;
        sign = row.front().sign();
        const BigRational factor = above.front().divide(row.front()).value_or(BigRational{});  // not by zero
        Row next(row.size());
        for (std::size_t j = 0; j + 1 < row.size(); ++j) {
            next.at(j) = above.at(j + 1).subtract(factor.multiply(row.at(j + 1)));
        }
        above = std::exchange(row, std::move(next));
    }
    return {.regular = true, .rhp = changes};
}

}  // namespace

auto routh_rhp_count(const Matrix& a) -> Result<RouthCount> {
    return BigMatrix::from_matrix(a)
        .and_then([](const BigMatrix& big) { return characteristic_polynomial(big); })
        .transform(routh_count);
}

auto is_asymptotically_stable(const Matrix& a) -> Result<bool> {
    if (!a.is_square() || a.rows() < 1) {
        return make_error<bool>(MathError::domain_error);
    }
    return routh_rhp_count(a).transform([](const RouthCount& count) { return count.regular && count.rhp == 0; });
}

auto classify_equilibrium(const Matrix& a) -> Result<std::string> {
    if (!a.is_square()) {
        return make_error<std::string>(MathError::domain_error);
    }
    const std::size_t n = a.rows();

    const auto answer = [](std::string_view text) { return Result<std::string>{std::string{text}}; };
    using Eigenvalues = std::vector<std::pair<BigRational, std::int64_t>>;
    return BigMatrix::from_matrix(a)
        .and_then([](const BigMatrix& big) { return rational_eigenvalues(big); })
        .and_then([&](const Eigenvalues& eigenvalues) -> Result<std::string> {
            // Do the rational eigenvalues account for the whole spectrum (multiplicities sum to n)?
            std::int64_t total_multiplicity = 0;
            bool has_negative = false;
            bool has_positive = false;
            bool has_zero = false;
            std::int64_t zero_multiplicity = 0;
            for (const auto& [value, multiplicity] : eigenvalues) {
                total_multiplicity += multiplicity;
                switch (value.sign()) {
                    case -1: has_negative = true; break;
                    case 1:  has_positive = true; break;
                    default:
                        has_zero = true;
                        zero_multiplicity += multiplicity;
                        break;
                }
            }

            if (total_multiplicity == static_cast<std::int64_t>(n)) {
                // Fully rational spectrum: classify by sign pattern. Any eigenvalue with positive
                // real part makes the origin UNSTABLE regardless of the others, so the positive
                // cases are decided before the zero (marginal) case — otherwise diag(0, +1), which
                // grows like e^t, would be mislabelled "marginal".
                if (has_positive && has_negative) {
                    return answer("saddle");  // stable and unstable directions coexist
                }
                if (has_positive) {
                    // All non-negative with at least one positive: unstable, possibly with a
                    // marginal (zero-eigenvalue) direction alongside the growing one.
                    return answer(has_zero ? "unstable (with marginal direction)" : "unstable node");
                }
                // Each eigenvector of the eigenvalue 0 is a direction of the kernel.
                if (has_zero && static_cast<std::int64_t>(n) - a.rank() < zero_multiplicity) {
                    return answer("unstable (defective zero eigenvalue)");
                }
                if (has_negative) {
                    // All non-positive with at least one negative: a zero eigenvalue makes it only
                    // marginally (not asymptotically) stable; otherwise a genuine stable node.
                    return answer(has_zero ? "marginally stable" : "stable node");
                }
                // No positive and no negative eigenvalue: the spectrum is all zeros (or empty for
                // n == 0) — no exponential motion, a fully degenerate/marginal equilibrium.
                return answer("degenerate/marginal");
            }

            // Irrational/complex part of the spectrum: defer to the exact Routh-Hurwitz verdict.
            return is_asymptotically_stable(a).transform([](bool stable) {
                return std::string{stable ? "asymptotically stable (spiral/node)" : "unstable or marginal (non-rational spectrum)"};
            });
        });
}

}  // namespace nimblecas
