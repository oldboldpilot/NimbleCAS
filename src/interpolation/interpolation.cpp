// The implementation of nimblecas.interpolation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.interpolation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;

namespace nimblecas {
namespace {

[[nodiscard]] auto rat_one() -> Rational { return Rational::from_int(1); }

// The linear factor (x - root) as a RationalPoly. Fails (overflow) only when negating
// an INT64_MIN numerator.
[[nodiscard]] auto linear_factor(const Rational& root) -> Result<RationalPoly> {
    return root.negate().and_then([&](const auto& neg) -> Result<RationalPoly> { return RationalPoly::from_coeffs({neg, rat_one()}); });
}

// All nodes pairwise distinct? Duplicates make interpolation ill-posed (division by
// zero), so they are reported as domain_error.
[[nodiscard]] auto nodes_distinct(std::span<const Rational> nodes) -> bool {
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        for (std::size_t j = i + 1; j < nodes.size(); ++j) {
            if (nodes[i] == nodes[j]) {
                return false;
            }
        }
    }
    return true;
}

// Shared precondition for the (nodes, values) interpolators: equal, non-empty, distinct.
[[nodiscard]] auto validate_points(std::span<const Rational> nodes,
                                   std::span<const Rational> values) -> std::optional<MathError> {
    if (nodes.size() != values.size() || nodes.empty()) {
        return MathError::domain_error;
    }
    if (!nodes_distinct(nodes)) {
        return MathError::domain_error;
    }
    return std::nullopt;
}

}  // namespace

// --- Polynomial evaluation --------------------------------------------------

// --- Lagrange ---------------------------------------------------------------

auto lagrange_basis(std::span<const Rational> nodes, std::size_t i) -> Result<RationalPoly> {
    if (nodes.empty() || i >= nodes.size() || !nodes_distinct(nodes)) {
        return make_error<RationalPoly>(MathError::domain_error);
    }
    RationalPoly numerator = RationalPoly::constant(rat_one());  // Π_{j!=i} (x - x_j)
    Rational denominator = rat_one();                            // Π_{j!=i} (x_i - x_j)
    return try_for_each(std::views::iota(0UZ, nodes.size()), [&](std::size_t j) -> Result<void> {
        if (j == i) {
            return {};
        }
        return linear_factor(nodes[j]).and_then([&](const auto& factor) { return numerator.multiply(factor); }).and_then([&](const auto& num) -> Result<void> {
            numerator = num;

            // x_i - x_j, nonzero (distinct)
            return nodes[i].subtract(nodes[j]).and_then([&](const auto& diff) { return denominator.multiply(diff); }).transform(assign_to(denominator));
        });
    }).and_then([&] {
        // denominator != 0 here
        return rat_one().divide(denominator);
    }).and_then([&](const auto& inv) -> Result<RationalPoly> { return numerator.scale(inv); });
}

auto lagrange_basis_polynomials(std::span<const Rational> nodes)
    -> Result<std::vector<RationalPoly>> {
    if (nodes.empty() || !nodes_distinct(nodes)) {
        return make_error<std::vector<RationalPoly>>(MathError::domain_error);
    }
    std::vector<RationalPoly> basis;
    basis.reserve(nodes.size());
    return try_for_each(std::views::iota(0UZ, nodes.size()), [&](std::size_t i) -> Result<void> {
        return lagrange_basis(nodes, i).transform([&](auto li) { basis.push_back(std::move(li)); });
    }).and_then([&]() -> Result<std::vector<RationalPoly>> { return std::move(basis); });
}

auto lagrange_polynomial(std::span<const Rational> nodes, std::span<const Rational> values)
    -> Result<RationalPoly> {
    if (auto err = validate_points(nodes, values)) {
        return make_error<RationalPoly>(*err);
    }
    RationalPoly p{};  // zero
    return try_for_each(std::views::iota(0UZ, nodes.size()), [&](std::size_t i) -> Result<void> {
        return lagrange_basis(nodes, i).and_then([&](const auto& li) { return li.scale(values[i]); }).and_then([&](const auto& term) { return p.add(term); }).transform(assign_to(p));
    }).and_then([&]() -> Result<RationalPoly> { return std::move(p); });
}

// --- Newton -----------------------------------------------------------------

auto divided_differences(std::span<const Rational> nodes, std::span<const Rational> values)
    -> Result<std::vector<Rational>> {
    if (auto err = validate_points(nodes, values)) {
        return make_error<std::vector<Rational>>(*err);
    }
    // In-place table: c[i] starts as y_i and becomes f[x_{i-j},...,x_i] after column j.
    std::vector<Rational> c(values.begin(), values.end());
    const std::size_t n = c.size();
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t j) -> Result<void> {
        std::size_t i = n;
        return try_repeat([&] { return i-- > j; }, [&]() -> Result<void> {  // i = n-1 .. j (descending, in place)
            return c[i].subtract(c[i - 1]).and_then([&](const auto& num) -> Result<void> {
                // distinct -> nonzero
                return nodes[i].subtract(nodes[i - j]).and_then([&](const auto& den) { return num.divide(den); }).transform(assign_to(c[i]));
            });
        });
    }).and_then([&]() -> Result<std::vector<Rational>> {
        return std::move(c);  // c[k] = f[x_0,...,x_k], the Newton coefficients
    });
}

namespace {

// Assemble a polynomial from Newton coefficients c_k over the given nodes:
// Σ_k c_k · Π_{m<k} (x - nodes[m]).
[[nodiscard]] auto newton_form(std::span<const Rational> nodes, std::span<const Rational> coeffs)
    -> Result<RationalPoly> {
    RationalPoly p{};                                        // zero
    RationalPoly basis = RationalPoly::constant(rat_one());  // Π_{m<k} (x - x_m)
    return try_for_each(std::views::iota(0UZ, coeffs.size()), [&](std::size_t k) -> Result<void> {
        return basis.scale(coeffs[k]).and_then([&](const auto& term) { return p.add(term); }).and_then([&](const auto& sum) -> Result<void> {
            p = sum;
            return k + 1 < coeffs.size() ? linear_factor(nodes[k]).and_then([&](const auto& factor) { return basis.multiply(factor); }).transform(assign_to(basis)) : Result<void>{};
        });
    }).and_then([&]() -> Result<RationalPoly> { return std::move(p); });
}

}  // namespace

auto newton_polynomial(std::span<const Rational> nodes, std::span<const Rational> values)
    -> Result<RationalPoly> {
    // validates inputs
    return divided_differences(nodes, values).and_then([&](const auto& coeffs) -> Result<RationalPoly> { return newton_form(nodes, coeffs); });
}

auto NewtonInterpolant::from_points(std::span<const Rational> nodes,
                                    std::span<const Rational> values)
    -> Result<NewtonInterpolant> {
    // validates inputs
    return divided_differences(nodes, values).and_then([&](auto coeffs) -> Result<NewtonInterpolant> {
        NewtonInterpolant r;
        r.nodes_.assign(nodes.begin(), nodes.end());
        r.coeffs_ = std::move(coeffs);
        return std::move(r);
    });
}

auto NewtonInterpolant::with_point(const Rational& x, const Rational& y) const
    -> Result<NewtonInterpolant> {
    // A repeated node would divide by zero in the update below and is ill-posed anyway.
    for (const Rational& node : nodes_) {
        if (node == x) {
            return make_error<NewtonInterpolant>(MathError::domain_error);
        }
    }
    // Extend the divided-difference diagonal: the new coefficient is obtained by folding
    // the existing coefficients c_k in via (bottom - c_k) / (x - x_k).
    Rational bottom = y;
    return try_for_each(std::views::iota(0UZ, nodes_.size()), [&](std::size_t k) -> Result<void> {
        return bottom.subtract(coeffs_[k]).and_then([&](const auto& sub) -> Result<void> {
            // nonzero: x differs from every node
            return x.subtract(nodes_[k]).and_then([&](const auto& den) { return sub.divide(den); }).transform(assign_to(bottom));
        });
    }).and_then([&]() -> Result<NewtonInterpolant> {
        NewtonInterpolant r = *this;
        r.nodes_.push_back(x);
        r.coeffs_.push_back(bottom);
        return std::move(r);
    });
}

auto NewtonInterpolant::polynomial() const -> Result<RationalPoly> {
    return newton_form(nodes_, coeffs_);
}

auto NewtonInterpolant::evaluate(const Rational& x) const -> Result<Rational> {
    if (coeffs_.empty()) {
        return Rational{};  // empty interpolant is the zero polynomial
    }
    // Nested Newton (Horner): acc = c_{n-1}; acc = c_k + (x - x_k)·acc for k = n-2 .. 0.
    Rational acc = coeffs_.back();
    std::size_t k = coeffs_.size() - 1;
    return try_repeat([&] { return k-- > 0; }, [&]() -> Result<void> {
        return x.subtract(nodes_[k]).and_then([&](const auto& d) { return acc.multiply(d); }).and_then([&](const auto& m) { return m.add(coeffs_[k]); }).transform(assign_to(acc));
    }).and_then([&]() -> Result<Rational> { return std::move(acc); });
}

// --- Barycentric ------------------------------------------------------------

auto barycentric_weights(std::span<const Rational> nodes) -> Result<std::vector<Rational>> {
    if (nodes.empty() || !nodes_distinct(nodes)) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    std::vector<Rational> w(nodes.size());
    return try_for_each(std::views::iota(0UZ, nodes.size()), [&](std::size_t i) -> Result<void> {
        Rational prod = rat_one();  // Π_{j!=i} (x_i - x_j)
        return try_for_each(std::views::iota(0UZ, nodes.size()), [&](std::size_t j) -> Result<void> {
            if (j == i) {
                return {};
            }
            // nonzero (distinct)
            return nodes[i].subtract(nodes[j]).and_then([&](const auto& diff) { return prod.multiply(diff); }).transform(assign_to(prod));
        }).and_then([&] {
            // prod != 0
            return rat_one().divide(prod);
        }).transform(assign_to(w[i]));
    }).and_then([&]() -> Result<std::vector<Rational>> { return std::move(w); });
}

auto BarycentricInterpolant::make(std::span<const Rational> nodes,
                                  std::span<const Rational> values)
    -> Result<BarycentricInterpolant> {
    if (auto err = validate_points(nodes, values)) {
        return make_error<BarycentricInterpolant>(*err);
    }
    return barycentric_weights(nodes).and_then([&](auto w) -> Result<BarycentricInterpolant> {
        BarycentricInterpolant r;
        r.nodes_.assign(nodes.begin(), nodes.end());
        r.values_.assign(values.begin(), values.end());
        r.weights_ = std::move(w);
        return std::move(r);
    });
}

auto BarycentricInterpolant::evaluate(const Rational& x) const -> Result<Rational> {
    // At a node the barycentric quotient is 0/0; the interpolated value is simply y_i.
    for (std::size_t i = 0; i < nodes_.size(); ++i) {
        if (nodes_[i] == x) {
            return values_[i];
        }
    }
    Rational numerator{};    // Σ_i w_i/(x - x_i) · y_i
    Rational denominator{};  // Σ_i w_i/(x - x_i)
    return try_for_each(std::views::iota(0UZ, nodes_.size()), [&](std::size_t i) -> Result<void> {
        // nonzero: x is not a node here
        return x.subtract(nodes_[i]).and_then([&](const auto& diff) {
            // w_i / (x - x_i)
            return weights_[i].divide(diff);
        }).and_then([&](const auto& term) -> Result<void> {
            return denominator.add(term).and_then([&](const auto& dsum) -> Result<void> {
                denominator = dsum;

                return term.multiply(values_[i]).and_then([&](const auto& wy) { return numerator.add(wy); }).transform(assign_to(numerator));
            });
        });
    }).and_then([&]() -> Result<Rational> {
        return numerator.divide(denominator);  // denominator != 0 for a valid node set
    });
}

// --- Neville ----------------------------------------------------------------

auto neville_evaluate(std::span<const Rational> nodes, std::span<const Rational> values,
                      const Rational& x) -> Result<Rational> {
    if (auto err = validate_points(nodes, values)) {
        return make_error<Rational>(*err);
    }
    // p[i] holds the value at x of the interpolant through a growing window of nodes.
    std::vector<Rational> p(values.begin(), values.end());
    const std::size_t n = p.size();
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t j) -> Result<void> {
        std::size_t i = n;
        return try_repeat([&] { return i-- > j; }, [&]() -> Result<void> {  // i = n-1 .. j
            // p[i] <- ((x - x_{i-j})·p[i] - (x - x_i)·p[i-1]) / (x_i - x_{i-j}).
            return zip_results(x.subtract(nodes[i - j]), x.subtract(nodes[i])).and_then(unpacked([&](const auto& a, const auto& b) -> Result<void> {
                return zip_results(a.multiply(p[i]), b.multiply(p[i - 1])).and_then(unpacked([&](const auto& t1, const auto& t2) -> Result<void> {
                    return t1.subtract(t2).and_then([&](const auto& numer) -> Result<void> {
                        // distinct -> nonzero
                        return nodes[i].subtract(nodes[i - j]).and_then([&](const auto& den) { return numer.divide(den); }).transform(assign_to(p[i]));
                    });
                }));
            }));
        });
    }).and_then([&]() -> Result<Rational> { return p[n - 1]; });
}

// --- Hermite ----------------------------------------------------------------

auto hermite_polynomial(std::span<const Rational> nodes, std::span<const Rational> values,
                        std::span<const Rational> derivatives) -> Result<RationalPoly> {
    if (nodes.size() != values.size() || nodes.size() != derivatives.size() || nodes.empty() ||
        !nodes_distinct(nodes)) {
        return make_error<RationalPoly>(MathError::domain_error);
    }
    const std::size_t n = nodes.size();
    const std::size_t m = 2 * n;  // each node contributes two conditions (value + slope)

    // Confluent divided differences on the doubled node sequence z (Burden & Faires):
    // z[2i] = z[2i+1] = x_i. The Newton coefficients are the table's diagonal Q[i][i].
    std::vector<Rational> z(m);
    std::vector<std::vector<Rational>> q(m, std::vector<Rational>(m));
    for (std::size_t i = 0; i < n; ++i) {
        z[2 * i] = nodes[i];
        z[2 * i + 1] = nodes[i];
        q[2 * i][0] = values[i];
        q[2 * i + 1][0] = values[i];
    }
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, m)), [&](std::size_t i) -> Result<void> {
        return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, i + 1)), [&](std::size_t j) -> Result<void> {
            if (j == 1 && z[i] == z[i - 1]) {
                // Two copies of the same node: the first divided difference is f'(x).
                q[i][1] = derivatives[i / 2];
                return {};
            }
            // z[i] - z[i-j] is nonzero here: equal adjacent copies are handled above,
            // and for j >= 2 the endpoints belong to distinct original nodes.
            return q[i][j - 1].subtract(q[i - 1][j - 1]).and_then([&](const auto& num) -> Result<void> { return z[i].subtract(z[i - j]).and_then([&](const auto& den) { return num.divide(den); }).transform(assign_to(q[i][j])); });
        });
    }).and_then([&]() -> Result<RationalPoly> {
        // Assemble Σ_i Q[i][i] · Π_{k<i} (x - z[k]).
        std::vector<Rational> diag(m);
        for (std::size_t i = 0; i < m; ++i) {
            diag[i] = q[i][i];
        }
        return newton_form(z, diag);
    });
}

}  // namespace nimblecas
