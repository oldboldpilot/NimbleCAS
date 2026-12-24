// @author Olumuyiwa Oluwasanmi

module nimblecas.centre_manifold;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.floquet;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
using Exponents = std::vector<unsigned>;

// --- The two kinds of scalar -------------------------------------------------------

auto zero_of(const GaussianRational&) -> GaussianRational { return {}; }
auto add(const GaussianRational& a, const GaussianRational& b) -> GaussianRational {
    return {a.re.add(b.re), a.im.add(b.im)};
}
auto sub(const GaussianRational& a, const GaussianRational& b) -> GaussianRational {
    return {a.re.subtract(b.re), a.im.subtract(b.im)};
}
auto mul(const GaussianRational& a, const GaussianRational& b) -> GaussianRational {
    return {a.re.multiply(b.re).subtract(a.im.multiply(b.im)),
            a.re.multiply(b.im).add(a.im.multiply(b.re))};
}
auto is_zero(const GaussianRational& a) -> bool { return a.re.is_zero() && a.im.is_zero(); }
auto quotient(const GaussianRational& a, const GaussianRational& b) -> Result<GaussianRational> {
    const BigRational norm = b.re.multiply(b.re).add(b.im.multiply(b.im));
    const GaussianRational top = mul(a, {b.re, b.im.negate()});
    return top.re.divide(norm).and_then([&](const BigRational& re) {
        return top.im.divide(norm).transform(
            [&](const BigRational& im) { return GaussianRational{re, im}; });
    });
}
auto whole(const GaussianRational&, std::int64_t k) -> GaussianRational {
    return {BigRational::from_int(k), BigRational{}};
}

auto zero_of(const Complex&) -> Complex { return {}; }
auto add(const Complex& a, const Complex& b) -> Complex { return a + b; }
auto sub(const Complex& a, const Complex& b) -> Complex { return a - b; }
auto mul(const Complex& a, const Complex& b) -> Complex { return a * b; }
auto whole(const Complex&, std::int64_t k) -> Complex { return {static_cast<double>(k), 0.0}; }

// --- Truncated series in the coordinates z -----------------------------------------

template <class C>
using Series = std::map<Exponents, C>;

auto degree(const Exponents& e) -> std::size_t {
    return std::accumulate(e.begin(), e.end(), std::size_t{0});
}

template <class C>
auto accumulate_term(Series<C>& into, const Exponents& at, const C& value) -> void {
    const auto [it, fresh] = into.try_emplace(at, value);
    if (!fresh) {
        it->second = add(it->second, value);
    }
}

// a b, keeping degrees up to `top`.
template <class C>
auto product(const Series<C>& a, const Series<C>& b, std::size_t top) -> Series<C> {
    Series<C> out;
    for (const auto& [ea, ca] : a) {
        const std::size_t da = degree(ea);
        for (const auto& [eb, cb] : b) {
            if (da + degree(eb) <= top) {
                Exponents e = ea;
                std::ranges::transform(e, eb, e.begin(), std::plus{});
                accumulate_term(out, e, mul(ca, cb));
            }
        }
    }
    return out;
}

template <class C>
struct Term {
    std::size_t component;
    Exponents exponents;
    C coefficient;
};

// sum over the terms of coefficient * prod_i values[i]^exponents[i], by component.
template <class C>
auto compose(std::span<const Term<C>> terms, const std::vector<Series<C>>& values, std::size_t components,
             std::size_t coordinates, std::size_t top) -> std::vector<Series<C>> {
    std::vector<std::vector<Series<C>>> powers(values.size());
    std::vector<Series<C>> out(components);
    for (const Term<C>& term : terms) {
        Series<C> monomial{{Exponents(coordinates, 0U), term.coefficient}};
        for (std::size_t i = 0; i < values.size() && !monomial.empty(); ++i) {
            const unsigned k = term.exponents.at(i);
            if (k == 0) {
                continue;
            }
            auto& cache = powers.at(i);
            if (cache.empty()) {
                cache.push_back(values.at(i));
            }
            while (cache.size() < k) {
                cache.push_back(product(cache.back(), values.at(i), top));
            }
            const std::size_t index = k - 1;
            monomial = product(monomial, cache.at(index), top);
        }
        for (const auto& [e, c] : monomial) {
            accumulate_term(out.at(term.component), e, c);
        }
    }
    return out;
}

// All exponent vectors of the given total degree.
auto exponents_of_degree(std::size_t variables, std::size_t total) -> std::vector<Exponents> {
    std::vector<Exponents> out;
    Exponents current(variables, 0U);
    const auto fill = [&](this const auto& self, std::size_t at, std::size_t left) -> void {
        if (at + 1 == variables) {
            current.at(at) = static_cast<unsigned>(left);
            out.push_back(current);
            return;
        }
        for (std::size_t k = 0; k <= left; ++k) {
            current.at(at) = static_cast<unsigned>(k);
            self(at + 1, left - k);
        }
    };
    fill(0, total);
    return out;
}

// --- Linear algebra over either scalar ---------------------------------------------

template <class C>
using Rows = std::vector<std::vector<C>>;

// What the reduction needs of the linear part: eigenvalues, the matrix of eigenvectors (by
// column) with its inverse, and the number of kept directions, which come first.
template <class C>
struct Spectrum {
    std::vector<C> values;
    Rows<C> vectors;
    Rows<C> inverse;
    std::size_t kept;
};

template <class C>
struct Reduced {
    std::vector<Series<C>> h;  // by state
    std::vector<Series<C>> r;  // by coordinate
};

// `resonant(alpha, j)` gives lambda . alpha - lambda_j (or lambda^alpha - lambda_j for a map), or
// nothing if that is zero.
template <class C>
auto solve_homological(std::span<const Term<C>> nonlinear, const Spectrum<C>& s, ReductionKind kind,
                       std::size_t order,
                       const std::function<std::optional<C>(const Exponents&, std::size_t)>& denominator,
                       const std::function<Result<C>(const C&, const C&)>& divide) -> Result<Reduced<C>> {
    const std::size_t n = s.values.size();
    const std::size_t m = s.kept;
    const C like = s.values.front();
    Reduced<C> out{std::vector<Series<C>>(n), std::vector<Series<C>>(m)};
    for (std::size_t j = 0; j < m; ++j) {
        Exponents e(m, 0U);
        e.at(j) = 1;
        for (std::size_t i = 0; i < n; ++i) {
            out.h.at(i).emplace(e, s.vectors.at(i).at(j));
        }
        out.r.at(j).emplace(e, s.values.at(j));
    }
    return try_for_each(std::views::iota(2UZ, std::max<std::size_t>(2, order + 1)), [&](std::size_t k) -> Result<void> {
        std::vector<Series<C>> g = compose(nonlinear, out.h, n, m, k);
        // Take away what the terms already known contribute to the left-hand side at degree k.
        if (kind == ReductionKind::flow) {
            for (std::size_t i = 0; i < n; ++i) {
                for (const auto& [e, c] : out.h.at(i)) {
                    if (degree(e) < 2) {
                        continue;
                    }
                    for (std::size_t j = 0; j < m; ++j) {
                        if (e.at(j) == 0) {
                            continue;
                        }
                        const C factor = mul(c, whole(like, e.at(j)));
                        for (const auto& [er, cr] : out.r.at(j)) {
                            if (degree(er) < 2 || degree(e) + degree(er) - 1 != k) {
                                continue;
                            }
                            Exponents at = e;
                            --at.at(j);
                            std::ranges::transform(at, er, at.begin(), std::plus{});
                            accumulate_term(g.at(i), at, sub(zero_of(like), mul(factor, cr)));
                        }
                    }
                }
            }
        } else {
            std::vector<Term<C>> higher;
            for (std::size_t i = 0; i < n; ++i) {
                for (const auto& [e, c] : out.h.at(i)) {
                    if (degree(e) >= 2) {
                        higher.push_back({i, e, c});
                    }
                }
            }
            const auto composed = compose(std::span<const Term<C>>{higher}, out.r, n, m, k);
            for (std::size_t i = 0; i < n; ++i) {
                for (const auto& [e, c] : composed.at(i)) {
                    accumulate_term(g.at(i), e, sub(zero_of(like), c));
                }
            }
        }
        return try_for_each(exponents_of_degree(m, k), [&](const Exponents& alpha) -> Result<void> {
            std::vector<C> right(n, zero_of(like));
            for (std::size_t i = 0; i < n; ++i) {
                if (const auto it = g.at(i).find(alpha); it != g.at(i).end()) {
                    right.at(i) = it->second;
                }
            }
            std::vector<C> eta(n, zero_of(like));
            return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
                C projected = zero_of(like);
                for (std::size_t i = 0; i < n; ++i) {
                    projected = add(projected, mul(s.inverse.at(j).at(i), right.at(i)));
                }
                const auto d = denominator(alpha, j);
                if (!d) {
                    if (j >= m) {
                        return make_error<void>(MathError::not_implemented);
                    }
                    out.r.at(j).emplace(alpha, projected);
                    return {};
                }
                return divide(projected, *d).transform([&](const auto& value) { eta.at(j) = value; });
            }).transform([&] {
                for (std::size_t i = 0; i < n; ++i) {
                    C sum = zero_of(like);
                    for (std::size_t j = 0; j < n; ++j) {
                        sum = add(sum, mul(s.vectors.at(i).at(j), eta.at(j)));
                    }
                    out.h.at(i).emplace(alpha, sum);
                }
            });
        });
    }).and_then([&]() -> Result<Reduced<C>> { return std::move(out); });
}

// --- Exact eigen decomposition -----------------------------------------------------

using Exact = GaussianRational;

// Reduced row echelon form; returns the pivot column of each leading row.
auto echelon(Rows<Exact>& a) -> Result<std::vector<std::size_t>> {
    std::vector<std::size_t> pivots;
    std::size_t row = 0;
    const std::size_t columns = a.front().size();
    return try_for_each(std::views::iota(0UZ) | std::views::take_while([&](std::size_t col) { return col < columns && row < a.size(); }), [&](std::size_t col) -> Result<void> {
        std::size_t found = row;
        while (found < a.size() && is_zero(a.at(found).at(col))) {
            ++found;
        }
        if (found == a.size()) {
            return {};
        }
        std::swap(a.at(row), a.at(found));
        const Exact pivot = a.at(row).at(col);
        return try_for_each(a.at(row), [&](Exact& x) -> Result<void> {
            return quotient(x, pivot).transform(assign_to(x));
        }).transform([&] {
            for (std::size_t i = 0; i < a.size(); ++i) {
                if (i == row || is_zero(a.at(i).at(col))) {
                    continue;
                }
                const Exact factor = a.at(i).at(col);
                for (std::size_t c = 0; c < columns; ++c) {
                    a.at(i).at(c) = sub(a.at(i).at(c), mul(factor, a.at(row).at(c)));
                }
            }
            pivots.push_back(col);
            ++row;
        });
    }).and_then([&]() -> Result<std::vector<std::size_t>> { return std::move(pivots); });
}

auto null_space(Rows<Exact> a) -> Result<Rows<Exact>> {
    const std::size_t n = a.front().size();
    return echelon(a).transform([&](const std::vector<std::size_t>& pivots) {
        Rows<Exact> basis;
        for (std::size_t free = 0; free < n; ++free) {
            if (std::ranges::contains(pivots, free)) {
                continue;
            }
            std::vector<Exact> v(n);
            v.at(free) = whole(Exact{}, 1);
            for (std::size_t r = 0; r < pivots.size(); ++r) {
                v.at(pivots.at(r)) = sub(Exact{}, a.at(r).at(free));
            }
            basis.push_back(std::move(v));
        }
        return basis;
    });
}

// The fraction with denominator at most 10^6 that a double stands for, by continued fractions.
auto fraction_of(double x) -> std::optional<BigRational> {
    if (!(std::abs(x) < 1e9)) {
        return std::nullopt;
    }
    std::int64_t p0 = 0, q0 = 1, p1 = 1, q1 = 0;
    double rest = x;
    for (int i = 0; i < 40; ++i) {
        const double whole_part = std::floor(rest);
        if (!(std::abs(whole_part) < 1e9)) {
            break;
        }
        const auto a = static_cast<std::int64_t>(whole_part);
        const std::int64_t p = a * p1 + p0;
        const std::int64_t q = a * q1 + q0;
        if (q > 1'000'000 || std::abs(p) > 1'000'000'000'000) {
            break;
        }
        p0 = p1, q0 = q1, p1 = p, q1 = q;
        if (std::abs(x - static_cast<double>(p) / static_cast<double>(q)) <= 1e-7 * (1.0 + std::abs(x))) {
            const auto made = BigRational::make(BigInt::from_i64(p), BigInt::from_i64(q));
            return made ? std::optional{*made} : std::nullopt;
        }
        rest = 1.0 / (rest - whole_part);
    }
    return std::nullopt;
}

auto centre(const Exact& z, ReductionKind kind) -> bool {
    if (kind == ReductionKind::flow) {
        return z.re.is_zero();
    }
    const BigRational norm = z.re.multiply(z.re).add(z.im.multiply(z.im));
    return norm.subtract(BigRational::from_int(1)).is_zero();
}

struct Candidate {
    Exact value;
    Complex approximate;
    std::vector<Exact> vector;
};

auto exact_spectrum(const Rows<Exact>& a, const ReductionOptions& options) -> Result<Spectrum<Exact>> {
    using Out = Spectrum<Exact>;
    const std::size_t n = a.size();
    std::vector<double> numeric;
    for (const auto& row : a) {
        for (const Exact& x : row) {
            numeric.push_back(x.re.to_double());
        }
    }
    return floquet_multipliers(numeric, n).and_then([&](const auto& approximate) -> Result<Out> {
        std::vector<Candidate> found;
        std::vector<Complex> tried;
        return try_for_each(approximate, [&](const Complex& z) -> Result<void> {
            const auto re = fraction_of(z.real());
            const auto im = fraction_of(std::abs(z.imag()) < 1e-7 * (1.0 + std::abs(z)) ? 0.0 : z.imag());
            if (!re || !im) {
                return make_error<void>(MathError::not_implemented);
            }
            const Exact value{*re, *im};
            const Complex stands{value.re.to_double(), value.im.to_double()};
            if (std::ranges::any_of(tried, [&](Complex t) { return std::abs(t - stands) < 1e-9; })) {
                return {};
            }
            tried.push_back(stands);
            Rows<Exact> shifted = a;
            for (std::size_t i = 0; i < n; ++i) {
                shifted.at(i).at(i) = sub(shifted.at(i).at(i), value);
            }
            return null_space(std::move(shifted)).transform([&](const auto& kernel) {
                for (const auto& v : kernel) {
                    found.push_back({value, stands, v});
                }
            });
        }).and_then([&]() -> Result<Out> {
            // The exact eigenvectors are independent; fewer than n means an irrational eigenvalue or a
            // Jordan block.
            if (found.size() != n) {
                return make_error<Out>(MathError::not_implemented);
            }
            const auto kept = [&](const Candidate& c) { return options.whole_space || centre(c.value, options.kind); };
            std::ranges::stable_sort(found, [&](const Candidate& l, const Candidate& r) {
                return std::tuple{!kept(l), -l.approximate.imag(), l.approximate.real()} <
                       std::tuple{!kept(r), -r.approximate.imag(), r.approximate.real()};
            });
            Out out{{}, Rows<Exact>(n, std::vector<Exact>(n)), {}, 0};
            Rows<Exact> augmented(n, std::vector<Exact>(2 * n));
            for (std::size_t j = 0; j < n; ++j) {
                out.values.push_back(found.at(j).value);
                out.kept += kept(found.at(j)) ? 1 : 0;
                for (std::size_t i = 0; i < n; ++i) {
                    out.vectors.at(i).at(j) = found.at(j).vector.at(i);
                    augmented.at(i).at(j) = found.at(j).vector.at(i);
                }
                augmented.at(j).at(n + j) = whole(Exact{}, 1);
            }
            return echelon(augmented).transform([&](const std::vector<std::size_t>&) {
                for (const auto& row : augmented) {
                    out.inverse.emplace_back(row.begin() + static_cast<std::ptrdiff_t>(n), row.end());
                }
                return std::move(out);
            });
        });
    });
}

// --- Numeric eigen decomposition ---------------------------------------------------

// Gauss-Jordan with partial pivoting; nothing if singular.
auto inverted(Rows<Complex> a) -> std::optional<Rows<Complex>> {
    const std::size_t n = a.size();
    Rows<Complex> out(n, std::vector<Complex>(n));
    for (std::size_t i = 0; i < n; ++i) {
        out.at(i).at(i) = 1.0;
    }
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t best = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            best = std::abs(a.at(i).at(k)) > std::abs(a.at(best).at(k)) ? i : best;
        }
        if (!(std::abs(a.at(best).at(k)) > 1e-12)) {
            return std::nullopt;
        }
        std::swap(a.at(k), a.at(best));
        std::swap(out.at(k), out.at(best));
        const Complex pivot = a.at(k).at(k);
        for (std::size_t j = 0; j < n; ++j) {
            a.at(k).at(j) /= pivot;
            out.at(k).at(j) /= pivot;
        }
        for (std::size_t i = 0; i < n; ++i) {
            if (i == k) {
                continue;
            }
            const Complex factor = a.at(i).at(k);
            for (std::size_t j = 0; j < n; ++j) {
                a.at(i).at(j) -= factor * a.at(k).at(j);
                out.at(i).at(j) -= factor * out.at(k).at(j);
            }
        }
    }
    return out;
}

// Eigenvectors of an eigenvalue of multiplicity `count`, by inverse iteration from several starts,
// orthogonalised against each other.
auto eigenvectors(const Rows<Complex>& a, Complex value, std::size_t count, double size)
    -> std::optional<Rows<Complex>> {
    const std::size_t n = a.size();
    Rows<Complex> shifted = a;
    for (std::size_t i = 0; i < n; ++i) {
        shifted.at(i).at(i) -= value + Complex{1e-10 * size, 0.0};
    }
    const auto inverse = inverted(std::move(shifted));
    if (!inverse) {
        return std::nullopt;
    }
    Rows<Complex> found;
    for (std::size_t start = 0; start < n && found.size() < count; ++start) {
        std::vector<Complex> v(n);
        v.at(start) = 1.0;
        bool usable = true;
        for (int sweep = 0; sweep < 3 && usable; ++sweep) {
            std::vector<Complex> next(n);
            for (std::size_t i = 0; i < n; ++i) {
                next.at(i) = std::inner_product(inverse->at(i).begin(), inverse->at(i).end(), v.begin(), Complex{});
            }
            for (const auto& u : found) {
                Complex overlap{};
                for (std::size_t i = 0; i < n; ++i) {
                    overlap += std::conj(u.at(i)) * next.at(i);
                }
                for (std::size_t i = 0; i < n; ++i) {
                    next.at(i) -= overlap * u.at(i);
                }
            }
            double length = 0.0;
            for (const Complex& z : next) {
                length += std::norm(z);
            }
            length = std::sqrt(length);
            usable = length > 0.0 && std::isfinite(length);
            for (Complex& z : next) {
                z /= length;
            }
            v = std::move(next);
        }
        if (!usable) {
            continue;
        }
        double residual = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            residual += std::norm(std::inner_product(a.at(i).begin(), a.at(i).end(), v.begin(), Complex{}) -
                                  value * v.at(i));
        }
        if (std::sqrt(residual) <= 1e-6 * size) {
            found.push_back(std::move(v));
        }
    }
    if (found.size() != count) {
        return std::nullopt;
    }
    return found;
}

auto numeric_spectrum(const std::vector<double>& a, std::size_t n, const ReductionOptions& options,
                      double size) -> Result<Spectrum<Complex>> {
    using Out = Spectrum<Complex>;
    return floquet_multipliers(a, n).and_then([&](std::vector<Complex> values) -> Result<Out> {
        Rows<Complex> matrix(n, std::vector<Complex>(n));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                matrix.at(i).at(j) = std::span<const double>{a}.subspan(i * n).subspan(j).front();
            }
        }
        const auto kept = [&](Complex z) {
            return options.whole_space ||
                   (options.kind == ReductionKind::flow ? std::abs(z.real()) <= 1e-6 * size
                                                        : std::abs(std::abs(z) - 1.0) <= 1e-6 * size);
        };
        std::ranges::stable_sort(values, [&](Complex l, Complex r) {
            return std::tuple{!kept(l), -l.imag(), l.real()} < std::tuple{!kept(r), -r.imag(), r.real()};
        });
        Out out{values, Rows<Complex>(n, std::vector<Complex>(n)), {}, 0};
        out.kept = static_cast<std::size_t>(std::ranges::count_if(values, kept));
        std::vector<bool> done(n, false);
        for (std::size_t j = 0; j < n; ++j) {
            if (done.at(j)) {
                continue;
            }
            std::vector<std::size_t> same;
            for (std::size_t k = j; k < n; ++k) {
                if (std::abs(values.at(k) - values.at(j)) <= 1e-6 * size) {
                    same.push_back(k);
                }
            }
            const auto vectors = eigenvectors(matrix, values.at(j), same.size(), size);
            if (!vectors) {
                return make_error<Out>(MathError::not_implemented);
            }
            for (std::size_t c = 0; c < same.size(); ++c) {
                done.at(same.at(c)) = true;
                for (std::size_t i = 0; i < n; ++i) {
                    out.vectors.at(i).at(same.at(c)) = vectors->at(c).at(i);
                }
            }
        }
        // Conjugate eigenvalues get conjugate eigenvectors, so that z2 = conj z1 means x is real.
        for (std::size_t j = 0; j < n; ++j) {
            if (!(values.at(j).imag() > 1e-6 * size)) {
                continue;
            }
            for (std::size_t k = 0; k < n; ++k) {
                if (std::abs(values.at(k) - std::conj(values.at(j))) <= 1e-6 * size) {
                    for (std::size_t i = 0; i < n; ++i) {
                        out.vectors.at(i).at(k) = std::conj(out.vectors.at(i).at(j));
                    }
                    break;
                }
            }
        }
        auto inverse = inverted(out.vectors);
        if (!inverse) {
            return make_error<Out>(MathError::not_implemented);
        }
        out.inverse = std::move(*inverse);
        return out;
    });
}

// Powers of two s for which the entries a_ij s_j / s_i of the balanced matrix are of the size of its eigenvalues, so
// that a tolerance relative to the largest entry means something in any units. A matrix within a factor 64 of that
// stays as it is.
auto balancing(const std::vector<double>& a, std::size_t n) -> Result<std::vector<double>> {
    return floquet_multipliers(a, n).transform([&](const std::vector<Complex>& values) {
        double largest = 0.0;
        for (const Complex z : values) {
            largest = std::max(largest, std::abs(z));
        }
        std::vector<double> scale(n, 1.0);
        const auto entry = [&](std::size_t i, std::size_t j) {
            const std::size_t at = i * n + j;
            return std::abs(a.at(at)) * (scale.at(j) / scale.at(i));
        };
        bool changed = true;
        for (int sweep = 0; sweep < 100 && changed; ++sweep) {
            changed = false;
            for (std::size_t k = 0; k < n; ++k) {
                // Without the eigenvalues a triangular matrix could be scaled for ever.
                double row = largest;
                double column = largest;
                for (std::size_t j = 0; j < n; ++j) {
                    row += j == k ? 0.0 : entry(k, j);
                    column += j == k ? 0.0 : entry(j, k);
                }
                const double ratio = row / column;
                if (row > 0.0 && column > 0.0 && std::isfinite(ratio) && (ratio > 64.0 || ratio < 1.0 / 64.0)) {
                    scale.at(k) *= std::exp2(std::round(0.5 * std::log2(ratio)));
                    changed = true;
                }
            }
        }
        return scale;
    });
}

auto valid(const ReductionOptions& o) -> bool { return o.order >= 2; }

template <class Out, class C>
auto terms_of(const std::vector<Series<C>>& series) -> std::vector<Out> {
    std::vector<Out> out;
    for (std::size_t i = 0; i < series.size(); ++i) {
        for (const auto& [e, c] : series.at(i)) {
            if constexpr (std::same_as<C, Exact>) {
                if (!is_zero(c)) {
                    out.push_back({i, e, c});
                }
            } else {
                if (c != Complex{}) {
                    out.push_back({i, e, c});
                }
            }
        }
    }
    return out;
}

// The coefficient of z1^(k+1) z2^k in R_1.
template <class C, class Reduction>
auto resonant_coefficients(const Reduction& reduction) -> std::vector<C> {
    std::vector<C> out;
    for (std::size_t k = 1; 2 * k + 1 <= reduction.order; ++k) {
        C value{};
        for (const auto& t : reduction.reduced) {
            if (t.component == 0 && t.exponents.at(0) == k + 1 && t.exponents.at(1) == k) {
                value = t.coefficient;
            }
        }
        out.push_back(value);
    }
    return out;
}

}  // namespace

auto exact_reduction(std::span<const MvPoly> equations, std::span<const std::string> variables,
                     const ReductionOptions& options) -> Result<ExactReduction> {
    using Out = ExactReduction;
    const std::size_t n = variables.size();
    if (n == 0 || equations.size() != n || !valid(options)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > max_reduction_dimension || options.order > max_reduction_order) {
        return make_error<Out>(MathError::not_implemented);
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (std::ranges::count(variables, variables[i]) != 1) {
            return make_error<Out>(MathError::domain_error);
        }
    }
    Rows<Exact> linear(n, std::vector<Exact>(n));
    std::vector<Term<Exact>> nonlinear;
    for (std::size_t i = 0; i < n; ++i) {
        for (const MvTerm& term : equations[i].terms()) {
            Exponents e(n, 0U);
            for (const auto& [name, power] : term.mon.powers) {
                const auto at = std::ranges::find(variables, name);
                if (at == variables.end() || power > 32) {
                    return make_error<Out>(MathError::domain_error);
                }
                e.at(static_cast<std::size_t>(at - variables.begin())) += static_cast<unsigned>(power);
            }
            const std::size_t d = degree(e);
            if (d == 0) {
                return make_error<Out>(MathError::domain_error);
            }
            if (d == 1) {
                const auto j = static_cast<std::size_t>(std::ranges::find(e, 1U) - e.begin());
                linear.at(i).at(j) = Exact{term.coeff, BigRational{}};
            } else if (d <= options.order) {
                nonlinear.push_back({i, e, Exact{term.coeff, BigRational{}}});
            }
        }
    }
    return exact_spectrum(linear, options).and_then([&](const Spectrum<Exact>& s) -> Result<Out> {
        if (s.kept == 0) {
            return make_error<Out>(MathError::domain_error);
        }
        const auto denominator = [&](const Exponents& alpha, std::size_t j) -> std::optional<Exact> {
            const bool flow = options.kind == ReductionKind::flow;
            Exact total = whole(Exact{}, flow ? 0 : 1);
            for (std::size_t i = 0; i < alpha.size(); ++i) {
                for (unsigned k = 0; k < alpha.at(i); ++k) {
                    total = flow ? add(total, s.values.at(i)) : mul(total, s.values.at(i));
                }
            }
            const Exact d = sub(total, s.values.at(j));
            return is_zero(d) ? std::nullopt : std::optional{d};
        };
        return solve_homological<Exact>(nonlinear, s, options.kind, options.order, denominator, quotient)
            .transform([&](const Reduced<Exact>& reduced) {
                return Out{s.values, s.kept, options.order, terms_of<ExactSeriesTerm>(reduced.h),
                           terms_of<ExactSeriesTerm>(reduced.r)};
            });
    });
}

auto numeric_reduction(std::span<const TaylorTerm> field, std::size_t dimension,
                       const ReductionOptions& options) -> Result<NumericReduction> {
    using Out = NumericReduction;
    const std::size_t n = dimension;
    if (n == 0 || !valid(options)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > max_reduction_dimension || options.order > max_reduction_order) {
        return make_error<Out>(MathError::not_implemented);
    }
    std::vector<double> linear(n * n, 0.0);
    std::vector<Term<Complex>> nonlinear;
    for (const TaylorTerm& term : field) {
        if (term.component >= n || term.exponents.size() != n || !std::isfinite(term.coefficient) ||
            std::ranges::any_of(term.exponents, [](unsigned k) { return k > 32; }) ||
            degree(term.exponents) == 0) {
            return make_error<Out>(MathError::domain_error);
        }
        const std::size_t d = degree(term.exponents);
        if (d == 1) {
            const auto j = static_cast<std::size_t>(std::ranges::find(term.exponents, 1U) - term.exponents.begin());
            const std::size_t at = term.component * n + j;
            linear.at(at) += term.coefficient;
        } else if (d <= options.order) {
            nonlinear.push_back({term.component, term.exponents, Complex{term.coefficient, 0.0}});
        }
    }
    return balancing(linear, n).and_then([&](const std::vector<double>& scale) -> Result<Out> {
        // In u, x_i = scale_i u_i, and for a slow flow in the time of its fastest rate.
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                const std::size_t at = i * n + j;
                linear.at(at) *= scale.at(j) / scale.at(i);
            }
        }
        double size = 0.0;
        for (const double a : linear) {
            size = std::max(size, std::abs(a));
        }
        const double pace = options.kind == ReductionKind::flow && size > 0.0 && size < 1.0 ? size : 1.0;
        size = std::max(size / pace, 1.0);
        for (double& a : linear) {
            a /= pace;
        }
        for (Term<Complex>& term : nonlinear) {
            double factor = 1.0 / (scale.at(term.component) * pace);
            for (std::size_t j = 0; j < n; ++j) {
                factor *= std::pow(scale.at(j), static_cast<double>(term.exponents.at(j)));
            }
            term.coefficient *= factor;
            if (!std::isfinite(term.coefficient.real())) {
                return make_error<Out>(MathError::overflow);
            }
        }
        return numeric_spectrum(linear, n, options, size).and_then([&](const Spectrum<Complex>& s) -> Result<Out> {
            if (s.kept == 0) {
                return make_error<Out>(MathError::domain_error);
            }
            const auto denominator = [&](const Exponents& alpha, std::size_t j) -> std::optional<Complex> {
                const bool flow = options.kind == ReductionKind::flow;
                Complex total{flow ? 0.0 : 1.0, 0.0};
                for (std::size_t i = 0; i < alpha.size(); ++i) {
                    for (unsigned k = 0; k < alpha.at(i); ++k) {
                        total = flow ? total + s.values.at(i) : total * s.values.at(i);
                    }
                }
                const Complex d = total - s.values.at(j);
                return std::abs(d) <= 1e-6 * size ? std::nullopt : std::optional{d};
            };
            const auto divide = [](const Complex& a, const Complex& b) -> Result<Complex> { return a / b; };
            return solve_homological<Complex>(nonlinear, s, options.kind, options.order, denominator, divide)
                .transform([&](const Reduced<Complex>& reduced) {
                    Out out{s.values, s.kept, options.order, terms_of<NumericSeriesTerm>(reduced.h),
                            terms_of<NumericSeriesTerm>(reduced.r)};
                    for (Complex& value : out.eigenvalues) {
                        value *= pace;
                    }
                    for (NumericSeriesTerm& term : out.manifold) {
                        term.coefficient *= scale.at(term.component);
                    }
                    for (NumericSeriesTerm& term : out.reduced) {
                        term.coefficient *= pace;
                    }
                    return out;
                });
        });
    });
}

auto hopf_coefficients(const ExactReduction& reduction) -> Result<std::vector<GaussianRational>> {
    using Out = std::vector<GaussianRational>;
    if (reduction.kept != 2 || reduction.eigenvalues.size() < 2) {
        return make_error<Out>(MathError::domain_error);
    }
    const Exact& first = reduction.eigenvalues.front();
    const Exact& second = reduction.eigenvalues.at(1);
    if (!first.re.is_zero() || first.im.is_zero() || !is_zero(add(first, second))) {
        return make_error<Out>(MathError::domain_error);
    }
    return resonant_coefficients<GaussianRational>(reduction);
}

auto hopf_coefficients(const NumericReduction& reduction) -> Result<std::vector<std::complex<double>>> {
    using Out = std::vector<std::complex<double>>;
    if (reduction.kept != 2 || reduction.eigenvalues.size() < 2) {
        return make_error<Out>(MathError::domain_error);
    }
    const Complex first = reduction.eigenvalues.front();
    const Complex second = reduction.eigenvalues.at(1);
    double largest = 0.0;
    for (const Complex z : reduction.eigenvalues) {
        largest = std::max(largest, std::abs(z));
    }
    const double slack = 1e-6 * largest;
    if (!(std::abs(first.real()) <= slack && first.imag() > slack && std::abs(first + second) <= slack)) {
        return make_error<Out>(MathError::domain_error);
    }
    return resonant_coefficients<Complex>(reduction);
}

}  // namespace nimblecas
