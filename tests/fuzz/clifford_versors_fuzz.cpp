// Fuzz tests for nimblecas.clifford_versors (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Versors are drawn as products of vectors: their matrices keep the form and multiply as they do, and the way back from the
// matrix gives a versor with that matrix. Rotors are drawn as products of exponentials of blades; logarithms
// and decompositions are checked by what defines them.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_versors;
import nimblecas.fuzz;
import nimblecas.quaternion;

using namespace nimblecas;

namespace {

using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;
using Matrix = std::vector<std::vector<BigRational>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// --- Exact ------------------------------------------------------------------------------------------

struct Case {
    std::vector<E> vectors;  // with squares other than 0
    E v;                     // their product
    E w;                     // another versor
    E a;                     // any element
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("[form {}: {} | {} | {}]", fuzz::show(v.algebra().form()), v.to_string(), w.to_string(), a.to_string());
    }
};
auto cases(std::size_t most) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t n = s.below(most) + 1;
        const std::uint64_t kind = s.below(3);
        std::vector<std::vector<BigRational>> g(n, std::vector<BigRational>(n));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                const auto v = static_cast<std::int64_t>(s.below(5)) - 2;
                g[i][j] = g[j][i] = whole(i == j ? (kind == 0 ? 1 : v) : (kind == 2 ? v : 0));
            }
        }
        const CliffordAlgebra algebra = CliffordAlgebra::from_form(std::move(g)).value_or(CliffordAlgebra{});
        const auto versor = [&](std::vector<E>& vectors) {
            Result<E> out = E::scalar(algebra, whole(1));
            const std::uint64_t count = s.below(4);
            for (std::uint64_t k = 0; k < count; ++k) {
                std::vector<BigRational> c(n);
                std::ranges::generate(c, [&] { return whole(static_cast<std::int64_t>(s.below(5)) - 2); });
                const E v = E::vector(algebra, c).value_or(E{});
                if (v.scalar_product(v).transform(&BigRational::is_zero) == false) {
                    vectors.push_back(v);
                    out = out.and_then([&](const E& e) { return e.multiply(v); });
                }
            }
            return out.value_or(E{});
        };
        Case c;
        c.v = versor(c.vectors);
        std::vector<E> ignored;
        c.w = versor(ignored);
        std::vector<BigRational> x(algebra.dimension());
        std::ranges::generate(x, [&] { return whole(static_cast<std::int64_t>(s.below(5)) - 2); });
        c.a = E::make(algebra, std::move(x)).value_or(E{});
        return c;
    }};
}

auto times(const Matrix& a, const Matrix& b) -> Matrix {
    Matrix out(a.size(), std::vector<BigRational>(a.size()));
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < a.size(); ++j) {
            for (std::size_t k = 0; k < a.size(); ++k) {
                out[i][j] = out[i][j].add(a[i][k].multiply(b[k][j]));
            }
        }
    }
    return out;
}

auto groups(const Case& c) -> fuzz::Verdict {
    // The norm is the product of the squares.
    BigRational squares = whole(1);
    for (const E& v : c.vectors) {
        squares = squares.multiply(v.scalar_product(v).value_or(BigRational{}));
    }
    if (versor_norm(c.v) != squares || !is_versor(c.v)) {
        return "the norm of a product of vectors";
    }
    const bool unit = squares == whole(1) || squares == whole(-1);
    if (is_in_pin(c.v) != unit || is_in_spin(c.v) != (unit && c.vectors.size() % 2 == 0)) {
        return "Pin or Spin";
    }
    const auto m = versor_matrix(c.v);
    const auto product = c.v.multiply(c.w);
    if (product.and_then(versor_matrix<BigRational>) != zip_results(m, versor_matrix(c.w)).transform([](const auto& p) { return times(std::get<0>(p), std::get<1>(p)); })) {
        return "the matrix of a product";
    }
    const auto acted = [&](const Result<E>& x) { return x.and_then([&](const E& e) { return apply_versor(c.v, e); }); };
    if (acted(c.a.multiply(c.w)) != zip_results(acted(c.a), acted(c.w)).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); })) {
        return "the action is no automorphism";
    }
    // On a vector v itself.
    return holds(std::ranges::all_of(c.vectors, [](const E& v) { return apply_versor(v, v) == v.negate(); }), "v does not turn itself round");
}

auto factoring(const Case& c) -> fuzz::Verdict {
    const auto m = versor_matrix(c.v);
    const auto f = m.and_then([&](const Matrix& x) { return versor_of_matrix(c.v.algebra(), x); });
    if (!f) {
        return "the matrix of a versor is refused";
    }
    return f.transform([&](const ReflectionFactors<BigRational>& x) -> fuzz::Verdict {
        if (versor_matrix(x.versor) != m || x.vectors.size() > 2 * c.v.algebra().generators()) {
            return "a versor with another matrix";
        }
        const auto product = try_fold(x.vectors, E::scalar(c.v.algebra(), whole(1)).value_or(E{}), [](const E& p, const E& v) { return p.multiply(v); });
        if (product != x.versor) {
            return "the product of the vectors";
        }
        // A stretched matrix is refused, but for a form that is 0 on the first vector.
        const bool stretched = m.transform([&](Matrix y) {
            for (auto& row : y) {
                row.front() = row.front().multiply(whole(2));
            }
            return versor_of_matrix(c.v.algebra(), y).has_value();
        }).value_or(true);
        return holds(!stretched, "a stretch");
    }).value_or("no factors");
}

auto quaternions(const std::vector<std::int64_t>& v, double angle) -> fuzz::Verdict {
    using Q = Quaternion<BigRational>;
    const auto at = [&](std::size_t k) { return whole(v[k]); };
    const auto q = Q::make(at(0), at(1), at(2), at(3));
    const auto p = Q::make(at(4), at(5), at(6), at(7));
    const auto rotor = [](const Result<Q>& x) { return x.and_then([](const Q& e) { return rotor_of_quaternion(e); }); };
    const auto product = zip_results(q, p).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); });
    if (rotor(product) != zip_results(rotor(q), rotor(p)).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); }) || rotor(q).and_then([](const E& e) { return quaternion_of_rotor(e); }) != q) {
        return "products of quaternions";
    }
    // The rotation about an axis of nimblecas.quaternion.
    const auto turned = Quaternion<double>::from_axis_angle({static_cast<double>(v[1]) + 0.5, static_cast<double>(v[2]), static_cast<double>(v[3])}, angle);
    const auto m = turned.and_then(rotor_of_quaternion<double>).and_then(versor_matrix<double>);
    return holds(zip_results(m, turned.and_then([](const auto& x) { return x.to_rotation_matrix(); })).transform([](const auto& both) {
        const auto& [a, b] = both;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                if (std::abs(a[i][j] - b[i][j]) > 1e-13) {
                    return false;
                }
            }
        }
        return true;
    }) == true, "the rotation matrix");
}

// --- Doubles ----------------------------------------------------------------------------------------

struct Motion {
    D b;  // a bivector
    D r;  // a rotor: a product of exponentials
    D q;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("[form {}: {} | {} | {}]", fuzz::show(b.algebra().form()), b.to_string(), r.to_string(), q.to_string()); }
};
auto size_of(const D& a) -> double { return std::ranges::fold_left(a.coefficients(), 0.0, [](double m, double v) { return std::max(m, std::abs(v)); }); }
auto gap(const Result<D>& a, const Result<D>& b) -> double {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p)); }).transform(size_of).value_or(std::numeric_limits<double>::infinity());
}
auto motions(double size) -> fuzz::Domain<Motion> {
    return {.draw = [=](fuzz::Source& s) {
        // Euclidean, projective, space-time and conformal algebras.
        const std::array<std::array<std::size_t, 3>, 11> kinds{{{2, 0, 0}, {3, 0, 0}, {4, 0, 0}, {0, 5, 0}, {6, 0, 0}, {2, 0, 1}, {3, 0, 1}, {1, 3, 0}, {3, 1, 0}, {4, 1, 0}, {1, 1, 0}}};
        const std::size_t which = s.below(kinds.size());
        const auto [p, q, z] = kinds[which];
        const CliffordAlgebra algebra = CliffordAlgebra::make({p, q, z}).value_or(CliffordAlgebra{});
        const auto draw = [&](bool whole_numbers) {
            std::vector<double> c(algebra.dimension());
            for (std::uint32_t m = 0; m < c.size(); ++m) {
                const double v = (2.0 * s.unit() - 1.0) * size;
                const bool keep = s.chance(0.7);
                c[m] = std::popcount(m) == 2 && keep ? (whole_numbers ? std::round(v) : v) : 0.0;
            }
            return D::make(algebra, std::move(c)).value_or(D{});
        };
        const bool simple = s.chance(0.3);
        const auto rotor = [&] {
            const D x = draw(simple);
            const D y = draw(simple);
            const bool turned = s.chance(0.2);
            // A half turn now and then.
            const auto first = turned ? D::from_terms(algebra, {{3U, 1.0}}) : x.exp();
            const auto product = zip_results(first, y.exp()).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); });
            return product.value_or(D{});
        };
        D b = draw(simple);
        D r = rotor();
        D t = rotor();
        return Motion{std::move(b), std::move(r), std::move(t)};
    }};
}
auto is_definite(const CliffordAlgebra& a) -> bool { return a.signature().p == 0 || a.signature().q == 0; }

auto blades(const Motion& m) -> fuzz::Verdict {
    const auto all = commuting_blades(m.b);
    if (!all) {
        // Always possible in these algebras.
        return "no decomposition";
    }
    const double size = size_of(m.b);
    return all.transform([&](const std::vector<D>& v) -> fuzz::Verdict {
        Result<D> sum = D::scalar(m.b.algebra(), 0.0);
        Result<D> product = D::scalar(m.b.algebra(), 1.0);
        for (const D& b : v) {
            sum = sum.and_then([&](const D& x) { return x.add(b); });
            product = zip_results(product, b.exp()).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
            if (gap(b.outer(b), D::scalar(b.algebra(), 0.0)) > 1.01e-7 * size * size) {
                return "a part is no blade";
            }
        }
        if (gap(sum, m.b) > 1e-10 * size) {
            return "the sum of the blades";
        }
        const auto whole_exp = m.b.exp();
        return holds(gap(product, whole_exp) <= 1e-6 * whole_exp.transform(size_of).value_or(0.0), "the product of the exponentials");
    }).value_or("no answer");
}

// Whether a rotor of ordinary size has to have a logarithm. Exceptions: products with a half turn in a plane of time and space, which are no
// rotors, and minus a boost or minus the exponential of a null bivector where no rotation commutes with it.
auto has_log(const D& r) -> bool {
    const bool rotor = std::abs(versor_norm(r).value_or(0.0) - 1.0) < 1e-6;
    return rotor && size_of(r) < 50.0 && (is_definite(r.algebra()) || r.coefficients().front() > -1.0 + 1e-9);
}
auto logarithms(const Motion& m) -> fuzz::Verdict {
    const auto log = rotor_log(m.r);
    if (!log) {
        return has_log(m.r) ? fuzz::Verdict{"no logarithm"} : fuzz::skip();
    }
    if (log.transform([](const D& l) { return std::ranges::all_of(l.grades(), [](std::size_t k) { return k == 2; }); }) != true) {
        return "the logarithm is no bivector";
    }
    return holds(gap(log.and_then([](const D& l) { return l.exp(); }), m.r) <= 1e-9 * std::max(1.0, size_of(m.r)), "exp(log R) != R");
}

auto interpolation(const Motion& m, double t) -> fuzz::Verdict {
    const auto at = [&](double x) { return interpolate_rotors(m.r, m.q, x); };
    const auto middle = at(t);
    if (!middle) {
        const auto step = m.r.reverse().and_then([&](const D& x) { return m.q.multiply(x); });
        const bool expected = step.transform([](const D& x) { return has_log(x) && size_of(x) < 20.0; }).value_or(false) && has_log(m.r) && has_log(m.q);
        return expected ? fuzz::Verdict{"no interpolation"} : fuzz::skip();
    }
    const double size = std::max({1.0, size_of(m.r), size_of(m.q), middle.transform(size_of).value_or(0.0)});
    if (size > 1e3) {
        return fuzz::skip();
    }
    if (gap(at(0.0), m.r) > 1e-9 * size * size || std::min(gap(at(1.0), m.q), gap(at(1.0), m.q.negate())) > 1e-7 * size * size) {
        return "the ends";
    }
    // Constant speed: the step from t to 2 t is that from 0 to t.
    const auto step = [&](const Result<D>& from, const Result<D>& to) {
        return zip_results(to, from.and_then([](const D& x) { return x.reverse(); })).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
    };
    return holds(gap(step(at(0.0), middle), step(middle, at(2.0 * t))) <= 1e-7 * size * size * size, "the speed");
}

auto between(const Motion& m) -> fuzz::Verdict {
    const std::size_t n = m.r.algebra().generators();
    const auto vector = [&](const D& source, std::size_t shift) {
        std::vector<double> c;
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t place = (3 * k + shift) % source.coefficients().size();
            c.push_back(source.coefficients()[place]);
        }
        return D::vector(source.algebra(), c).value_or(D{});
    };
    const D u = vector(m.r, 0);
    const D v = vector(m.q, 0);
    const auto uu = u.scalar_product(u).value_or(0.0);
    const auto vv = v.scalar_product(v).value_or(0.0);
    const auto r = rotor_between(u, v);
    if (!r) {
        const double cosine = u.scalar_product(v).value_or(0.0) / std::sqrt(std::abs(uu * vv));
        return holds(!(uu * vv > 0.0) || cosine * (uu > 0.0 ? 1.0 : -1.0) < -0.9999 || !is_definite(u.algebra()), "refused");
    }
    if (std::abs(uu) < 1e-3 || std::abs(vv) < 1e-3 || r.transform(size_of).value_or(0.0) > 1e3) {
        return fuzz::skip();
    }
    const auto image = r.and_then([&](const D& x) { return apply_versor(x, u); });
    const auto expected = v.scale(std::sqrt(uu / vv));
    return holds(gap(image, expected) <= 1e-7 * (1.0 + size_of(u) + expected.transform(size_of).value_or(0.0)) && std::abs(r.and_then(versor_norm<double>).value_or(0.0) - 1.0) < 1e-6, "not the direction of v");
}

auto matrices_in_double(const Motion& m) -> fuzz::Verdict {
    const auto matrix = versor_matrix(m.r);
    if (size_of(m.r) > 30.0) {
        return fuzz::skip();
    }
    const auto f = matrix.and_then([&](const auto& x) { return versor_of_matrix(m.r.algebra(), x); });
    if (!f) {
        return "no factors in double";
    }
    // The same rotor up to its sign.
    const double size = std::max(1.0, size_of(m.r));
    return holds(f.transform([&](const ReflectionFactors<double>& x) { return std::min(gap(x.versor, m.r), gap(x.versor, m.r.negate())); }).value_or(1.0) <= 1e-6 * size * size * size, "another rotor");
}

}  // namespace

auto main() -> int {
    const auto eight = fuzz::vectors_of(fuzz::integers(-5, 5), 8, 8);
    return fuzz::Suite("nimblecas.clifford_versors", 150)
        .law("versor_norm", groups, cases(4))
        .law("is_versor", groups, cases(4))
        .law("is_in_pin", groups, cases(3))
        .law("is_in_spin", groups, cases(3))
        .law("apply_versor", groups, cases(4))
        .law("versor_matrix", groups, cases(4))
        .law("versor_of_matrix", factoring, cases(5))
        .law("versor_of_matrix_double", matrices_in_double, motions(1.5))
        .law("rotor_of_quaternion", quaternions, eight, fuzz::reals(-3.0, 3.0))
        .law("quaternion_of_rotor", quaternions, eight, fuzz::reals(-3.0, 3.0))
        .law("commuting_blades", blades, motions(3.0))
        .law("rotor_log", logarithms, motions(2.0))
        .law("interpolate_rotors", interpolation, motions(1.5), fuzz::reals(0.0, 0.5))
        .law("rotor_between", between, motions(1.5))
        .run();
}
