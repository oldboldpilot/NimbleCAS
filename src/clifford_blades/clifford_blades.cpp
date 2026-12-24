// Blades as subspaces: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.clifford_blades;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.normal_forms;
import nimblecas.rational_null_space;

namespace nimblecas {
namespace {

using Element = CliffordElement<BigRational>;
using Vectors = std::vector<std::vector<BigRational>>;

// The equations of v ^ a = 0 for the components of v, one for each blade.
auto annihilating_rows(const Element& a) -> Result<std::vector<SparseRow>> {
    std::vector<SparseRow> rows(a.algebra().dimension());
    return try_fold(std::views::iota(std::size_t{0}, a.algebra().generators()), std::move(rows), [&](std::vector<SparseRow> all, std::size_t k) {
        return Element::generator(a.algebra(), k + 1).and_then([&](const Element& e) { return e.outer(a); }).transform([&](const Element& w) {
            for (std::size_t m = 0; m < all.size(); ++m) {
                if (!w.coefficients()[m].is_zero()) {
                    all[m].emplace(k, w.coefficients()[m]);
                }
            }
            return std::move(all);
        });
    });
}

auto rows_of(const Vectors& vectors) -> std::vector<SparseRow> {
    std::vector<SparseRow> rows;
    for (const auto& v : vectors) {
        rows.emplace_back();
        for (std::size_t k = 0; k < v.size(); ++k) {
            rows.back().emplace(k, v[k]);
        }
    }
    return rows;
}

// Independent vectors with the same span: those orthogonal, component by component, to all that are orthogonal to the given ones.
auto independent(const Vectors& vectors, std::size_t n) -> Result<Vectors> {
    return rational_null_space(rows_of(vectors), n).and_then([&](const Vectors& equations) { return rational_null_space(rows_of(equations), n); });
}

auto outer_product(const CliffordAlgebra& algebra, const Vectors& vectors) -> Result<Element> {
    return Element::scalar(algebra, BigRational::from_int(1)).and_then([&](Element one) {
        return try_fold(vectors, std::move(one), [&](const Element& p, const std::vector<BigRational>& v) {
            return Element::vector(algebra, v).and_then([&](const Element& e) { return p.outer(e); });
        });
    });
}

auto first_coefficient(const Element& a) -> BigRational {
    const auto found = std::ranges::find_if(a.coefficients(), [](const BigRational& v) { return !v.is_zero(); });
    return found == a.coefficients().end() ? BigRational{} : *found;
}
auto normalized(const Element& a) -> Result<Element> {
    return first_coefficient(a).reciprocal().and_then([&](const BigRational& f) { return a.scale(f); });
}

// The vectors as elements, the first one times the number that makes their outer product the blade.
auto fitted(const Element& blade, Vectors vectors) -> Result<std::vector<Element>> {
    if (vectors.empty()) {
        return make_error<std::vector<Element>>(MathError::domain_error);
    }
    return outer_product(blade.algebra(), vectors)
        .and_then([&](const Element& p) { return first_coefficient(blade).divide(first_coefficient(p)); })
        .and_then([&](const BigRational& f) {
            std::ranges::for_each(vectors.front(), [&](BigRational& v) { v = v.multiply(f); });
            return try_transform(vectors, [&](const std::vector<BigRational>& v) { return Element::vector(blade.algebra(), v); });
        });
}

// A basis of the space of v in which the form is diagonal: T' G T for the products G of the vectors.
auto diagonalized(const CliffordAlgebra& algebra, const Vectors& v) -> Result<Vectors> {
    if (v.empty()) {
        return v;
    }
    const auto& g = algebra.form();
    const auto product = [&](const std::vector<BigRational>& a, const std::vector<BigRational>& b) {
        BigRational sum;
        for (std::size_t i = 0; i < a.size(); ++i) {
            for (std::size_t j = 0; j < b.size(); ++j) {
                sum = sum.add(a[i].multiply(g[i][j]).multiply(b[j]));
            }
        }
        return sum;
    };
    Vectors products;
    for (const auto& a : v) {
        products.emplace_back();
        std::ranges::transform(v, std::back_inserter(products.back()), [&](const auto& b) { return product(a, b); });
    }
    return BigMatrix::from_rows(std::move(products)).and_then(congruence_diagonalization).transform([&](const CongruenceDiagonal& d) {
        Vectors out(v.size(), std::vector<BigRational>(g.size()));
        for (std::size_t j = 0; j < v.size(); ++j) {
            for (std::size_t i = 0; i < v.size(); ++i) {
                for (std::size_t c = 0; c < g.size(); ++c) {
                    out[j][c] = out[j][c].add(d.transform.at(i, j).multiply(v[i][c]));
                }
            }
        }
        return out;
    });
}

}  // namespace

auto blade_space(const Element& blade) -> Result<Vectors> {
    const auto grades = blade.grades();
    if (grades.size() != 1) {
        return make_error<Vectors>(MathError::domain_error);
    }
    return annihilating_rows(blade)
        .and_then([&](std::vector<SparseRow> rows) { return rational_null_space(std::move(rows), blade.algebra().generators()); })
        .and_then([&](Vectors v) {
            // At most k independent vectors divide an element of grade k, and k of them only a blade.
            return v.size() == grades.front() ? Result<Vectors>{std::move(v)} : make_error<Vectors>(MathError::domain_error);
        });
}

auto is_blade(const Element& a) -> bool { return blade_space(a).has_value(); }

auto blade_of_space(const CliffordAlgebra& algebra, const Vectors& vectors) -> Result<Element> {
    if (std::ranges::any_of(vectors, [&](const auto& v) { return v.size() != algebra.generators(); })) {
        return make_error<Element>(MathError::domain_error);
    }
    return independent(vectors, algebra.generators()).and_then([&](const Vectors& v) { return outer_product(algebra, v); });
}

auto blade_factors(const Element& blade) -> Result<std::vector<Element>> {
    return blade_space(blade).and_then([&](Vectors v) { return fitted(blade, std::move(v)); });
}

auto orthogonal_blade_factors(const Element& blade) -> Result<std::vector<Element>> {
    return blade_space(blade).and_then([&](const Vectors& v) { return diagonalized(blade.algebra(), v); }).and_then([&](Vectors v) { return fitted(blade, std::move(v)); });
}

auto blade_join(const Element& a, const Element& b) -> Result<Element> {
    if (a.algebra() != b.algebra()) {
        return make_error<Element>(MathError::domain_error);
    }
    return zip_results(blade_space(a), blade_space(b))
        .and_then([&](auto spaces) {
            auto& [v, w] = spaces;
            v.insert(v.end(), w.begin(), w.end());
            return blade_of_space(a.algebra(), v);
        })
        .and_then(normalized);
}

auto blade_meet(const Element& a, const Element& b) -> Result<Element> {
    if (a.algebra() != b.algebra() || !is_blade(a) || !is_blade(b)) {
        return make_error<Element>(MathError::domain_error);
    }
    return zip_results(annihilating_rows(a), annihilating_rows(b))
        .and_then([&](auto rows) {
            auto& [r, s] = rows;
            r.insert(r.end(), s.begin(), s.end());
            return rational_null_space(std::move(r), a.algebra().generators());
        })
        .and_then([&](const Vectors& v) { return outer_product(a.algebra(), v); })
        .and_then(normalized);
}

auto project_onto_blade(const Element& a, const Element& blade) -> Result<Element> {
    if (a.algebra() != blade.algebra() || !is_blade(blade)) {
        return make_error<Element>(MathError::domain_error);
    }
    return blade.inverse().and_then([&](const Element& i) { return a.left_contraction(i); }).and_then([&](const Element& c) { return c.left_contraction(blade); });
}

auto reject_from_blade(const Element& a, const Element& blade) -> Result<Element> {
    return project_onto_blade(a, blade).and_then([&](const Element& p) { return a.subtract(p); });
}

auto reflect_in_blade(const Element& a, const Element& blade) -> Result<Element> {
    if (a.algebra() != blade.algebra()) {
        return make_error<Element>(MathError::domain_error);
    }
    // v -> 2 P v - v.
    const auto generators = std::views::iota(std::size_t{1}, a.algebra().generators() + 1);
    return try_transform(generators, [&](std::size_t k) {
        return Element::generator(a.algebra(), k).and_then([&](const Element& e) {
            return project_onto_blade(e, blade).and_then([&](const Element& p) { return p.add(p); }).and_then([&](const Element& twice) { return twice.subtract(e); });
        });
    }).and_then([&](const std::vector<Element>& images) { return a.outermorphism(images); });
}

}  // namespace nimblecas
