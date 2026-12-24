// Versors, their matrices and factors: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.clifford_versors;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.normal_forms;
import nimblecas.quaternion;

namespace nimblecas {
namespace {

template <class S>
using Rows = std::vector<std::vector<S>>;

auto sum_of(double a, double b) -> double { return a + b; }
auto sum_of(const BigRational& a, const BigRational& b) -> BigRational { return a.add(b); }
auto difference_of(double a, double b) -> double { return a - b; }
auto difference_of(const BigRational& a, const BigRational& b) -> BigRational { return a.subtract(b); }
auto product_of(double a, double b) -> double { return a * b; }
auto product_of(const BigRational& a, const BigRational& b) -> BigRational { return a.multiply(b); }
auto size_of(double a) -> double { return std::abs(a); }
auto is_nothing(const BigRational& a) -> bool { return a.is_zero(); }

template <class S>
auto number(const BigRational& a) -> S {
    if constexpr (std::same_as<S, double>) {
        return a.to_double();
    } else {
        return a;
    }
}

// Whether a is 0, for double up to 1e-9 of the scale.
template <class S>
auto negligible(const S& a, double scale) -> bool {
    if constexpr (std::same_as<S, double>) {
        return size_of(a) <= 1e-9 * scale;
    } else {
        return is_nothing(a);
    }
}
template <class S>
auto largest(const std::vector<S>& v) -> double {
    if constexpr (std::same_as<S, double>) {
        return std::ranges::fold_left(v, 0.0, [](double m, double a) { return std::max(m, size_of(a)); });
    } else {
        return 1.0;
    }
}

// Whether every coefficient lies on a blade of the grades taken.
template <class S>
auto lies_on(const CliffordElement<S>& a, double scale, const std::function<bool(std::size_t)>& taken) -> bool {
    for (std::size_t m = 0; m < a.coefficients().size(); ++m) {
        if (!taken(static_cast<std::size_t>(std::popcount(m))) && !negligible(a.coefficients()[m], scale)) {
            return false;
        }
    }
    return true;
}
auto even_grade(std::size_t k) -> bool { return k % 2 == 0; }
auto odd_grade(std::size_t k) -> bool { return k % 2 == 1; }

template <class S>
auto components(const CliffordElement<S>& a) -> std::vector<S> {
    std::vector<S> out;
    for (std::size_t k = 0; k < a.algebra().generators(); ++k) {
        out.push_back(a.coefficients()[std::size_t{1} << k]);
    }
    return out;
}

// g(a, b).
template <class S>
auto form_of(const Rows<S>& g, const std::vector<S>& a, const std::vector<S>& b) -> S {
    S sum{};
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < b.size(); ++j) {
            sum = sum_of(sum, product_of(product_of(a[i], g[i][j]), b[j]));
        }
    }
    return sum;
}
template <class S>
auto image_of(const Rows<S>& m, const std::vector<S>& v) -> std::vector<S> {
    std::vector<S> out;
    for (const auto& row : m) {
        out.push_back(std::ranges::fold_left(std::views::zip_transform([](const S& a, const S& b) { return product_of(a, b); }, row, v), S{},
                                             [](const S& a, const S& b) { return sum_of(a, b); }));
    }
    return out;
}
template <class S>
auto column_of(const Rows<S>& m, std::size_t j) -> std::vector<S> {
    std::vector<S> out;
    std::ranges::transform(m, std::back_inserter(out), [&](const auto& row) { return row[j]; });
    return out;
}
template <class S>
auto quotient_of(const S& a, const S& b) -> Result<S> {
    if constexpr (std::same_as<S, double>) {
        return b == 0.0 ? make_error<double>(MathError::division_by_zero) : Result<double>{a / b};
    } else {
        return a.divide(b);
    }
}

// Vectors that are orthogonal to each other and have squares other than 0, as many as possible.
auto orthogonal_vectors(const CliffordAlgebra& algebra) -> Result<Rows<BigRational>> {
    if (algebra.generators() == 0) {
        return Rows<BigRational>{};
    }
    return BigMatrix::from_rows(algebra.form()).and_then(congruence_diagonalization).transform([&](const CongruenceDiagonal& d) {
        Rows<BigRational> out;
        for (std::size_t j = 0; j < algebra.generators(); ++j) {
            if (!d.diagonal.at(j, j).is_zero()) {
                out.emplace_back();
                for (std::size_t i = 0; i < algebra.generators(); ++i) {
                    out.back().push_back(d.transform.at(i, j));
                }
            }
        }
        return out;
    });
}

// The map x -> x - 2 g(x, v) / g(v, v) v after m.
template <class S>
auto reflected(const Rows<S>& g, Rows<S> m, const std::vector<S>& v) -> Result<Rows<S>> {
    return quotient_of(number<S>(BigRational::from_int(2)), form_of(g, v, v)).transform([&](const S& factor) {
        for (std::size_t j = 0; j < m.size(); ++j) {
            const S along = product_of(factor, form_of(g, column_of(m, j), v));
            for (std::size_t i = 0; i < m.size(); ++i) {
                m[i][j] = difference_of(m[i][j], product_of(along, v[i]));
            }
        }
        return std::move(m);
    });
}

template <class S>
struct Factoring {
    Rows<S> rest;     // the map still to be made
    Rows<S> vectors;  // of the reflections made
};

// Takes the image x of v back to v: by the reflection in x - v, or, where that has the square 0, by those in x + v and v. As
// (x - v)^2 + (x + v)^2 = 4 v^2, one of the two is not 0.
template <class S>
auto with_fixed(const Rows<S>& g, Factoring<S> f, const std::vector<S>& v) -> Result<Factoring<S>> {
    const std::vector<S> x = image_of(f.rest, v);
    std::vector<S> less;
    std::vector<S> more;
    for (const auto& [a, b] : std::views::zip(x, v)) {
        less.push_back(difference_of(a, b));
        more.push_back(sum_of(a, b));
    }
    const double scale = std::max(largest(x), largest(v));
    if (std::ranges::all_of(less, [&](const S& a) { return negligible(a, scale); })) {
        return f;
    }
    const S square = form_of(g, less, less);
    bool single = !negligible(square, 0.0);
    if constexpr (std::same_as<S, double>) {
        single = std::abs(square) >= 0.5 * std::abs(form_of(g, more, more));
    }
    const std::vector<std::vector<S>> steps = single ? std::vector<std::vector<S>>{less} : std::vector<std::vector<S>>{more, v};
    return try_fold(steps, std::move(f), [&](Factoring<S> done, const std::vector<S>& u) {
        return reflected(g, std::move(done.rest), u).transform([&](Rows<S> m) {
            done.vectors.push_back(u);
            return Factoring<S>{std::move(m), std::move(done.vectors)};
        });
    });
}

template <class S>
auto unit_length(const Rows<S>& g, std::vector<S> v) -> std::vector<S> {
    if constexpr (std::same_as<S, double>) {
        const double length = std::sqrt(std::abs(form_of(g, v, v)));
        std::ranges::for_each(v, [&](double& a) { a /= length; });
    }
    return v;
}

}  // namespace

template <QuaternionScalar S>
auto versor_norm(const CliffordElement<S>& v) -> Result<S> {
    const double size = largest(v.coefficients());
    if (!lies_on(v, size, even_grade) && !lies_on(v, size, odd_grade)) {
        return make_error<S>(MathError::domain_error);
    }
    const auto number_only = [](std::size_t k) { return k == 0; };
    const auto vector_only = [](std::size_t k) { return k == 1; };
    return v.reverse().and_then([&](const CliffordElement<S>& back) {
        return v.multiply(back).and_then([&](const CliffordElement<S>& p) -> Result<S> {
            const S norm = p.coefficients().front();
            if (negligible(norm, size * size) || !lies_on(p, size * size, number_only)) {
                return make_error<S>(MathError::domain_error);
            }
            const auto generators = std::views::iota(std::size_t{1}, v.algebra().generators() + 1);
            return try_fold(generators, norm, [&](const S& n, std::size_t k) {
                return CliffordElement<S>::generator(v.algebra(), k)
                    .and_then([&](const CliffordElement<S>& e) { return v.multiply(e); })
                    .and_then([&](const CliffordElement<S>& ve) { return ve.multiply(back); })
                    .and_then([&](const CliffordElement<S>& image) { return lies_on(image, size * size, vector_only) ? Result<S>{n} : make_error<S>(MathError::domain_error); });
            });
        });
    });
}
template auto versor_norm<double>(const CliffordElement<double>&) -> Result<double>;
template auto versor_norm<BigRational>(const CliffordElement<BigRational>&) -> Result<BigRational>;

auto is_versor(const CliffordElement<BigRational>& v) -> bool { return versor_norm(v).has_value(); }

auto is_in_pin(const CliffordElement<BigRational>& v) -> bool {
    const auto norm = versor_norm(v);
    return norm == BigRational::from_int(1) || norm == BigRational::from_int(-1);
}

auto is_in_spin(const CliffordElement<BigRational>& v) -> bool { return is_in_pin(v) && std::ranges::all_of(v.grades(), even_grade); }

template <QuaternionScalar S>
auto apply_versor(const CliffordElement<S>& v, const CliffordElement<S>& a) -> Result<CliffordElement<S>> {
    const auto grades = v.grades();
    const bool even = std::ranges::all_of(grades, even_grade);
    if (v.algebra() != a.algebra() || (!even && !std::ranges::all_of(grades, odd_grade))) {
        return make_error<CliffordElement<S>>(MathError::domain_error);
    }
    return zip_results(v.inverse(), even ? Result<CliffordElement<S>>{a} : a.grade_involution()).and_then([&](const auto& p) {
        const auto& [inverse, turned] = p;
        return v.multiply(turned).and_then([&](const CliffordElement<S>& w) { return w.multiply(inverse); });
    }).and_then([&](CliffordElement<S> image) -> Result<CliffordElement<S>> {
        if constexpr (std::same_as<S, double>) {
            const auto kept = a.grades();
            std::vector<double> c = image.coefficients();
            const double limit = 1e-12 * largest(c);
            for (std::size_t m = 0; m < c.size(); ++m) {
                const bool rounding = std::abs(c[m]) <= limit && !std::ranges::contains(kept, static_cast<std::size_t>(std::popcount(m)));
                c[m] = rounding ? 0.0 : c[m];
            }
            return CliffordElement<S>::make(image.algebra(), std::move(c));
        } else {
            return image;
        }
    });
}
template auto apply_versor<double>(const CliffordElement<double>&, const CliffordElement<double>&) -> Result<CliffordElement<double>>;
template auto apply_versor<BigRational>(const CliffordElement<BigRational>&, const CliffordElement<BigRational>&) -> Result<CliffordElement<BigRational>>;

template <QuaternionScalar S>
auto versor_matrix(const CliffordElement<S>& v) -> Result<Rows<S>> {
    const std::size_t n = v.algebra().generators();
    const auto generators = std::views::iota(std::size_t{1}, n + 1);
    return versor_norm(v)
        .and_then([&](const S&) {
            return try_transform(generators, [&](std::size_t k) {
                return CliffordElement<S>::generator(v.algebra(), k).and_then([&](const CliffordElement<S>& e) { return apply_versor(v, e); }).transform(components<S>);
            });
        })
        .transform([&](const Rows<S>& columns) {
            Rows<S> rows;
            for (std::size_t i = 0; i < n; ++i) {
                rows.push_back(column_of(columns, i));
            }
            return rows;
        });
}
template auto versor_matrix<double>(const CliffordElement<double>&) -> Result<Rows<double>>;
template auto versor_matrix<BigRational>(const CliffordElement<BigRational>&) -> Result<Rows<BigRational>>;

template <QuaternionScalar S>
auto versor_of_matrix(const CliffordAlgebra& algebra, const Rows<S>& matrix) -> Result<ReflectionFactors<S>> {
    using Out = ReflectionFactors<S>;
    const std::size_t n = algebra.generators();
    if (matrix.size() != n || std::ranges::any_of(matrix, [&](const auto& row) { return row.size() != n; })) {
        return make_error<Out>(MathError::domain_error);
    }
    Rows<S> g;
    for (const auto& row : algebra.form()) {
        g.emplace_back();
        std::ranges::transform(row, std::back_inserter(g.back()), number<S>);
    }
    const double size = std::max(1.0, std::ranges::fold_left(matrix, 0.0, [](double m, const auto& row) { return std::max(m, largest(row)); }));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            // Also false for a NaN.
            if (!negligible(difference_of(form_of(g, column_of(matrix, i), column_of(matrix, j)), g[i][j]), size * size)) {
                return make_error<Out>(MathError::domain_error);
            }
        }
    }
    return orthogonal_vectors(algebra).and_then([&](const Rows<BigRational>& basis) {
        Rows<S> fixed;
        for (const auto& v : basis) {
            fixed.emplace_back();
            std::ranges::transform(v, std::back_inserter(fixed.back()), number<S>);
        }
        return try_fold(fixed, Factoring<S>{matrix, {}}, [&](Factoring<S> f, const std::vector<S>& v) { return with_fixed(g, std::move(f), v); });
    }).and_then([&](const Factoring<S>& f) -> Result<Out> {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                if (!negligible(difference_of(f.rest[i][j], number<S>(BigRational::from_int(i == j ? 1 : 0))), size * size)) {
                    return make_error<Out>(MathError::domain_error);
                }
            }
        }
        return zip_results(try_transform(f.vectors, [&](const std::vector<S>& v) { return CliffordElement<S>::vector(algebra, unit_length(g, v)); }),
                           CliffordElement<S>::scalar(algebra, number<S>(BigRational::from_int(1))))
            .and_then([](const auto& p) {
                const auto& [vectors, one] = p;
                return try_fold(vectors, one, [](const CliffordElement<S>& product, const CliffordElement<S>& v) { return product.multiply(v); }).transform([&](CliffordElement<S> versor) {
                    return Out{vectors, std::move(versor)};
                });
            });
    });
}
template auto versor_of_matrix<double>(const CliffordAlgebra&, const Rows<double>&) -> Result<ReflectionFactors<double>>;
template auto versor_of_matrix<BigRational>(const CliffordAlgebra&, const Rows<BigRational>&) -> Result<ReflectionFactors<BigRational>>;

template <QuaternionScalar S>
auto rotor_of_quaternion(const Quaternion<S>& q) -> Result<CliffordElement<S>> {
    const auto minus = [](const S& a) { return difference_of(S{}, a); };
    return CliffordAlgebra::make({3, 0, 0}).and_then([&](CliffordAlgebra a) {
        return CliffordElement<S>::from_terms(std::move(a), {{0U, q.w()}, {6U, minus(q.x())}, {5U, q.y()}, {3U, minus(q.z())}});
    });
}
template auto rotor_of_quaternion<double>(const Quaternion<double>&) -> Result<CliffordElement<double>>;
template auto rotor_of_quaternion<BigRational>(const Quaternion<BigRational>&) -> Result<CliffordElement<BigRational>>;

template <QuaternionScalar S>
auto quaternion_of_rotor(const CliffordElement<S>& r) -> Result<Quaternion<S>> {
    if (CliffordAlgebra::make({3, 0, 0}) != r.algebra() || !std::ranges::all_of(r.grades(), even_grade)) {
        return make_error<Quaternion<S>>(MathError::domain_error);
    }
    const auto& c = r.coefficients();
    return Quaternion<S>::make(c[0], difference_of(S{}, c[6]), c[5], difference_of(S{}, c[3]));
}
template auto quaternion_of_rotor<double>(const CliffordElement<double>&) -> Result<Quaternion<double>>;
template auto quaternion_of_rotor<BigRational>(const CliffordElement<BigRational>&) -> Result<Quaternion<BigRational>>;

}  // namespace nimblecas
