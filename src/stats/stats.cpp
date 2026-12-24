// The implementation of nimblecas.stats.
// @author Olumuyiwa Oluwasanmi

module nimblecas.stats;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

namespace nimblecas {
namespace {

// Sum a span of rationals exactly, propagating any overflow.
[[nodiscard]] auto sum(std::span<const Rational> data) -> Result<Rational> {
    Rational acc;  // 0/1
    return try_for_each(data, [&](const auto& v) -> Result<void> {
        return acc.add(v).transform(assign_to(acc));
    }).and_then([&]() -> Result<Rational> { return std::move(acc); });
}

// The divisor for a (co)variance over n points: n - 1 for a sample statistic (requires
// n >= 2), n for a population statistic (requires n >= 1). Fails with domain_error when
// n is below the relevant threshold.
[[nodiscard]] auto degrees_of_freedom(std::size_t n, bool sample) -> Result<Rational> {
    if (sample) {
        if (n < 2) {
            return make_error<Rational>(MathError::domain_error);
        }
        return Rational::from_int(static_cast<std::int64_t>(n - 1));
    }
    if (n < 1) {
        return make_error<Rational>(MathError::domain_error);
    }
    return Rational::from_int(static_cast<std::int64_t>(n));
}

// The exact co-moment sum_i (x_i - xbar)(y_i - ybar), given precomputed means. The
// caller guarantees x and y have equal length.
[[nodiscard]] auto comoment(std::span<const Rational> x, std::span<const Rational> y,
                            const Rational& xbar, const Rational& ybar) -> Result<Rational> {
    Rational acc;  // 0/1
    return try_for_each(std::views::iota(0UZ, x.size()), [&](std::size_t i) -> Result<void> {
        return x[i].subtract(xbar).and_then([&](const auto& dx) -> Result<void> {
            return y[i].subtract(ybar).and_then([&](const auto& dy) { return dx.multiply(dy); }).and_then([&](const auto& prod) { return acc.add(prod); }).transform(assign_to(acc));
        });
    }).and_then([&]() -> Result<Rational> { return std::move(acc); });
}

// Exact ordering of two rationals by cross-multiplication: with both denominators positive
// (Rational's canonical form), a < b iff a.num * b.den < b.num * a.den. The two int64
// products are overflow-checked so a comparison that cannot be represented surfaces as
// MathError::overflow rather than wrapping.
[[nodiscard]] auto rat_less(const Rational& a, const Rational& b) -> Result<bool> {
    std::int64_t lhs = 0;  // a.num * b.den
    std::int64_t rhs = 0;  // b.num * a.den
    if (__builtin_mul_overflow(a.numerator(), b.denominator(), &lhs) ||
        __builtin_mul_overflow(b.numerator(), a.denominator(), &rhs)) {
        return make_error<bool>(MathError::overflow);
    }
    return lhs < rhs;
}

// A copy of the data sorted ascending under rat_less. Insertion sort keeps the code simple
// and, crucially, propagates an overflow from any single comparison instead of swallowing
// it (a fallible comparator cannot be handed to std::sort). Order statistics (median,
// quantile, range, mode) all build on this.
[[nodiscard]] auto sorted_copy(std::span<const Rational> data) -> Result<std::vector<Rational>> {
    std::vector<Rational> v(data.begin(), data.end());
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, v.size())), [&](std::size_t i) -> Result<void> {
        const Rational key = v[i];
        std::size_t j = i;
        bool done = false;
        return try_repeat([&] { return !done && j > 0; }, [&]() -> Result<void> {
            return rat_less(key, v[j - 1]).and_then([&](const auto& lt) -> Result<void> {
                if (!lt) {
                    done = true;
                    return {};
                }
                v[j] = v[j - 1];
                --j;
                return {};
            });
        }).transform([&] { v[j] = key; });
    }).and_then([&]() -> Result<std::vector<Rational>> { return std::move(v); });
}

// Exact integer power base^k by repeated squaring, k == 0 -> 1. Every multiply is checked,
// so an overflowing power surfaces as MathError::overflow.
[[nodiscard]] auto rat_pow(const Rational& base, unsigned k) -> Result<Rational> {
    Rational result = Rational::from_int(1);
    Rational b = base;
    unsigned e = k;
    return try_repeat([&] { return e > 0; }, [&]() -> Result<void> {
        return (((e & 1U) != 0U) ? result.multiply(b).transform(assign_to(result)) : Result<void>{}).and_then([&]() -> Result<void> { return (e > 1U ? b.multiply(b).transform(assign_to(b)) : Result<void>{}).transform([&] { e >>= 1U; }); });
    }).and_then([&]() -> Result<Rational> { return std::move(result); });
}

}  // namespace

auto mean(std::span<const Rational> data) -> Result<Rational> {
    if (data.empty()) {
        return make_error<Rational>(MathError::domain_error);
    }
    return sum(data).and_then([&](const auto& total) -> Result<Rational> { return total.divide(Rational::from_int(static_cast<std::int64_t>(data.size()))); });
}

auto variance(std::span<const Rational> data, bool sample) -> Result<Rational> {
    // The dof check also rejects empty data (n == 0 is below both thresholds).
    return degrees_of_freedom(data.size(), sample).and_then([&](const auto& dof) -> Result<Rational> {
        return mean(data).and_then([&](const auto& m) {
            // sum of squared deviations
            return comoment(data, data, m, m);
        }).and_then([&](const auto& ss) -> Result<Rational> { return ss.divide(dof); });
    });
}

auto covariance(std::span<const Rational> x, std::span<const Rational> y, bool sample)
    -> Result<Rational> {
    if (x.size() != y.size()) {
        return make_error<Rational>(MathError::domain_error);
    }
    return degrees_of_freedom(x.size(), sample).and_then([&](const auto& dof) -> Result<Rational> {
        return mean(x).and_then([&](const auto& xbar) -> Result<Rational> {
            return mean(y).and_then([&](const auto& ybar) { return comoment(x, y, xbar, ybar); }).and_then([&](const auto& cm) -> Result<Rational> { return cm.divide(dof); });
        });
    });
}

auto covariance_matrix(const std::vector<std::span<const Rational>>& variables, bool sample)
    -> Result<Matrix> {
    if (variables.empty()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    // Every variable must share the common sample length n; a mismatch is ragged input.
    const std::size_t n = variables.front().size();
    for (const auto& v : variables) {
        if (v.size() != n) {
            return make_error<Matrix>(MathError::domain_error);
        }
    }
    // Reject a sample length below the (co)variance constraint up front (this also
    // rejects zero-length variables), so covariance() below never fails on dof.
    return degrees_of_freedom(n, sample).and_then([&](const auto& dof) -> Result<Matrix> {
        const std::size_t d = variables.size();
        // Precompute each variable's mean once (two-pass), then fill the symmetric matrix.
        std::vector<Rational> means(d);
        return try_for_each(std::views::iota(0UZ, d), [&](std::size_t j) -> Result<void> {
            return mean(variables[j]).transform(assign_to(means[j]));
        }).and_then([&]() -> Result<Matrix> {
            std::vector<std::vector<Rational>> rows(d, std::vector<Rational>(d));
            return try_for_each(std::views::iota(0UZ, d), [&](std::size_t j) -> Result<void> {
                return try_for_each(std::views::iota(j, std::max<std::size_t>(j, d)), [&](std::size_t k) -> Result<void> {
                    return comoment(variables[j], variables[k], means[j], means[k]).and_then([&](const auto& cm) { return cm.divide(dof); }).transform([&](const auto& sigma) {
                        rows[j][k] = sigma;
                        rows[k][j] = sigma;  // covariance is symmetric
                    });
                });
            }).and_then([&]() -> Result<Matrix> { return Matrix::from_rows(std::move(rows)); });
        });
    });
}

auto weighted_mean(std::span<const Rational> data, std::span<const Rational> weights)
    -> Result<Rational> {
    if (data.empty() || data.size() != weights.size()) {
        return make_error<Rational>(MathError::domain_error);
    }
    Rational num;  // sum_i w_i x_i, 0/1
    Rational den;  // sum_i w_i, 0/1
    return try_for_each(std::views::iota(0UZ, data.size()), [&](std::size_t i) -> Result<void> {
        return data[i].multiply(weights[i]).and_then([&](const auto& term) { return num.add(term); }).and_then([&](const auto& nn) -> Result<void> {
            num = nn;
            return den.add(weights[i]).transform(assign_to(den));
        });
    }).and_then([&]() -> Result<Rational> {
        // A zero total weight leaves the weighted mean undefined; report it as a domain error
        // rather than leaking a division_by_zero from the field arithmetic.
        if (den.is_zero()) {
            return make_error<Rational>(MathError::domain_error);
        }
        return num.divide(den);
    });
}

auto raw_moment(std::span<const Rational> data, unsigned k) -> Result<Rational> {
    if (data.empty()) {
        return make_error<Rational>(MathError::domain_error);
    }
    Rational acc;  // 0/1
    return try_for_each(data, [&](const auto& x) -> Result<void> {
        return rat_pow(x, k).and_then([&](const auto& p) { return acc.add(p); }).transform(assign_to(acc));
    }).and_then([&]() -> Result<Rational> { return acc.divide(Rational::from_int(static_cast<std::int64_t>(data.size()))); });
}

auto central_moment(std::span<const Rational> data, unsigned k) -> Result<Rational> {
    if (data.empty()) {
        return make_error<Rational>(MathError::domain_error);
    }
    return mean(data).and_then([&](const auto& m) -> Result<Rational> {
        Rational acc;  // 0/1
        return try_for_each(data, [&](const auto& x) -> Result<void> {
            return x.subtract(m).and_then([&](const auto& dx) { return rat_pow(dx, k); }).and_then([&](const auto& p) { return acc.add(p); }).transform(assign_to(acc));
        }).and_then([&]() -> Result<Rational> { return acc.divide(Rational::from_int(static_cast<std::int64_t>(data.size()))); });
    });
}

auto skewness_squared(std::span<const Rational> data) -> Result<Rational> {
    return central_moment(data, 2).and_then([&](const auto& m2) -> Result<Rational> {
        // Zero variance leaves the (standardised) skewness undefined.
        if (m2.is_zero()) {
            return make_error<Rational>(MathError::domain_error);
        }
        return central_moment(data, 3).and_then([&](const auto& m3) { return m3.multiply(m3); }).and_then([&](const auto& m3sq) -> Result<Rational> {
            return rat_pow(m2, 3).and_then([&](const auto& m2cubed) -> Result<Rational> {
                return m3sq.divide(m2cubed);  // m_3^2 / m_2^3
            });
        });
    });
}

auto excess_kurtosis(std::span<const Rational> data) -> Result<Rational> {
    return central_moment(data, 2).and_then([&](const auto& m2) -> Result<Rational> {
        if (m2.is_zero()) {
            return make_error<Rational>(MathError::domain_error);
        }
        return central_moment(data, 4).and_then([&](const auto& m4) -> Result<Rational> {
            return m2.multiply(m2).and_then([&](const auto& m2sq) {
                // m_4 / m_2^2 (the raw kurtosis)
                return m4.divide(m2sq);
            }).and_then([&](const auto& ratio) -> Result<Rational> {
                return ratio.subtract(Rational::from_int(3));  // excess kurtosis
            });
        });
    });
}

auto median(std::span<const Rational> data) -> Result<Rational> {
    if (data.empty()) {
        return make_error<Rational>(MathError::domain_error);
    }
    return sorted_copy(data).and_then([&](const auto& sorted) -> Result<Rational> {
        const std::size_t n = sorted.size();
        if ((n & 1U) != 0U) {
            return sorted[n / 2];  // odd: the middle order statistic
        }
        // even: the exact rational average of the two middle order statistics.
        return (sorted[n / 2 - 1].add(sorted[n / 2])).and_then([&](const auto& s) -> Result<Rational> { return s.divide(Rational::from_int(2)); });
    });
}

auto quantile(std::span<const Rational> data, const Rational& p) -> Result<Rational> {
    if (data.empty()) {
        return make_error<Rational>(MathError::domain_error);
    }
    // Validate p in [0, 1] with exact comparisons.
    const Rational zero;  // 0/1
    const Rational one = Rational::from_int(1);
    return rat_less(p, zero).and_then([&](const auto& below) -> Result<Rational> {
        return rat_less(one, p).and_then([&](const auto& above) -> Result<Rational> {
            if (below || above) {
                return make_error<Rational>(MathError::domain_error);
            }
            return sorted_copy(data).and_then([&](const auto& sorted) -> Result<Rational> {
                const std::size_t n = sorted.size();
                if (n == 1) {
                    return sorted[0];  // a single point is its own every quantile
                }
                // Type-7: h = (n - 1) * p, lo = floor(h); interpolate between x_lo and x_{lo+1}.
                return Rational::from_int(static_cast<std::int64_t>(n - 1)).multiply(p).and_then([&](const auto& h) -> Result<Rational> {
                    // h >= 0 with a positive denominator, so truncating the numerator is exactly floor(h).
                    const std::int64_t lo = h.numerator() / h.denominator();
                    const auto lo_idx = static_cast<std::size_t>(lo);
                    if (lo_idx >= n - 1) {
                        return sorted[n - 1];  // h == n - 1 (p == 1): the maximum
                    }
                    // h - floor(h) in [0, 1)
                    return h.subtract(Rational::from_int(lo)).and_then([&](const auto& frac) -> Result<Rational> {
                        return (sorted[lo_idx + 1].subtract(sorted[lo_idx])).and_then([&](const auto& gap) { return frac.multiply(gap); }).and_then([&](const auto& step) -> Result<Rational> { return sorted[lo_idx].add(step); });
                    });
                });
            });
        });
    });
}

auto range(std::span<const Rational> data) -> Result<Rational> {
    if (data.empty()) {
        return make_error<Rational>(MathError::domain_error);
    }
    return sorted_copy(data).and_then([&](const auto& sorted) -> Result<Rational> {
        return sorted.back().subtract(sorted.front());  // max - min
    });
}

auto iqr(std::span<const Rational> data) -> Result<Rational> {
    const auto at = [&](std::int64_t quarters) {
        return Rational::make(quarters, 4).and_then([&](const Rational& p) { return quantile(data, p); });
    };
    return at(1).and_then([&](const Rational& q1) { return at(3) - q1; });
}

auto modes(std::span<const Rational> data) -> Result<std::vector<Rational>> {
    if (data.empty()) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    return sorted_copy(data).and_then([&](const auto& sorted) -> Result<std::vector<Rational>> {
        // Equal values are adjacent after sorting, so a single linear pass counts each run.
        std::size_t best = 0;  // largest run length seen
        std::vector<Rational> out;
        std::size_t i = 0;
        const std::size_t n = sorted.size();
        while (i < n) {
            std::size_t j = i + 1;
            while (j < n && sorted[j] == sorted[i]) {
                ++j;
            }
            const std::size_t count = j - i;
            if (count > best) {
                best = count;
                out.clear();
                out.push_back(sorted[i]);
            } else if (count == best) {
                out.push_back(sorted[i]);  // tie: keep, still ascending
            }
            i = j;
        }
        return std::move(out);
    });
}

auto mode(std::span<const Rational> data) -> Result<Rational> {
    return modes(data).and_then([&](const auto& all) -> Result<Rational> {
        // modes() returns the tied set ascending, so the first element is the smallest-valued
        // most-frequent datum — the documented tie-break.
        return all.front();
    });
}

auto pearson_correlation_squared(std::span<const Rational> x, std::span<const Rational> y)
    -> Result<Rational> {
    if (x.empty() || x.size() != y.size()) {
        return make_error<Rational>(MathError::domain_error);
    }
    // The 1/n (or 1/(n-1)) divisor cancels in cov^2 / (var*var); use the population form so
    // a single point is still admissible (its zero variance is caught below as domain_error).
    return covariance(x, y, false).and_then([&](const auto& cov) -> Result<Rational> {
        return variance(x, false).and_then([&](const auto& vx) -> Result<Rational> {
            return variance(y, false).and_then([&](const auto& vy) { return vx.multiply(vy); }).and_then([&](const auto& denom) -> Result<Rational> {
                // A zero-variance variable leaves the correlation undefined.
                if (denom.is_zero()) {
                    return make_error<Rational>(MathError::domain_error);
                }
                return cov.multiply(cov).and_then([&](const auto& numer) -> Result<Rational> {
                    return numer.divide(denom);  // r^2 = cov^2 / (var_x * var_y)
                });
            });
        });
    });
}

auto correlation_squared_matrix(const std::vector<std::span<const Rational>>& variables)
    -> Result<Matrix> {
    if (variables.empty()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const std::size_t n = variables.front().size();
    for (const auto& v : variables) {
        if (v.size() != n) {
            return make_error<Matrix>(MathError::domain_error);
        }
    }
    const std::size_t d = variables.size();
    std::vector<std::vector<Rational>> rows(d, std::vector<Rational>(d));
    return try_for_each(std::views::iota(0UZ, d), [&](std::size_t j) -> Result<void> {
        return try_for_each(std::views::iota(j, std::max<std::size_t>(j, d)), [&](std::size_t k) -> Result<void> {
            return pearson_correlation_squared(variables[j], variables[k]).transform([&](const auto& r2) {
                rows[j][k] = r2;
                rows[k][j] = r2;  // r^2 is symmetric
            });
        });
    }).and_then([&]() -> Result<Matrix> { return Matrix::from_rows(std::move(rows)); });
}

auto coefficient_of_variation_squared(std::span<const Rational> data, bool sample)
    -> Result<Rational> {
    return mean(data).and_then([&](const auto& m) -> Result<Rational> {
        // A zero mean leaves the coefficient of variation undefined.
        if (m.is_zero()) {
            return make_error<Rational>(MathError::domain_error);
        }
        return variance(data, sample).and_then([&](const auto& v) -> Result<Rational> {
            return m.multiply(m).and_then([&](const auto& msq) -> Result<Rational> {
                return v.divide(msq);  // (cv)^2 = var / mean^2
            });
        });
    });
}

}  // namespace nimblecas
