// Commuting blades of bivectors, logarithms and interpolation of rotors: implementation.
// @author Olumuyiwa Oluwasanmi
//
// A bivector B is known by the map M: x -> (B x - x B) / 2 of vectors, on which each of its commuting blades b with b^2 = s acts in a
// plane of its own with M^2 = s, and a rotor exp(B) by x -> R x R^-1 = exp(2 M), on which it acts with the hyperbolic or
// circular cosine of twice its length. So the planes are the eigenspaces of M^2, and of C = (exp(2 M) + exp(-2 M)) / 2.

module nimblecas.clifford_versors;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.numeigen;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Element = CliffordElement<double>;
using Mat = RealMatrix;
constexpr double kPi = std::numbers::pi;

auto size_of(const Element& a) -> double {
    return std::ranges::fold_left(a.coefficients(), 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
}
auto gap(const Element& a, const Element& b) -> double {
    return a.subtract(b).transform(size_of).value_or(std::numeric_limits<double>::infinity());
}

// --- Matrices ---------------------------------------------------------------------------------------

auto filled(std::size_t n, const auto& entry) -> Mat {
    Mat m(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            m.set(i, j, entry(i, j));
        }
    }
    return m;
}
auto unit(std::size_t n) -> Mat {
    return filled(n, [](std::size_t i, std::size_t j) { return i == j ? 1.0 : 0.0; });
}
auto combined(double p, const Mat& a, double q, const Mat& b) -> Mat {
    return filled(a.rows(), [&](std::size_t i, std::size_t j) { return p * a.at(i, j) + q * b.at(i, j); });
}
auto times(const Mat& a, const Mat& b) -> Mat {
    return filled(a.rows(), [&](std::size_t i, std::size_t j) {
        double sum = 0.0;
        for (std::size_t k = 0; k < a.cols(); ++k) {
            sum += a.at(i, k) * b.at(k, j);
        }
        return sum;
    });
}
auto image(const Mat& a, const std::vector<double>& v) -> std::vector<double> {
    std::vector<double> out;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        out.push_back(std::ranges::fold_left(std::views::zip_transform(std::multiplies{}, a.row(i), v), 0.0, std::plus{}));
    }
    return out;
}

// --- The algebra ------------------------------------------------------------------------------------

struct Space {
    CliffordAlgebra algebra;
    std::vector<double> squares;  // of the generators: 1, -1 or 0
    bool definite = true;         // but for the 0

    [[nodiscard]] auto n() const -> std::size_t { return squares.size(); }
    [[nodiscard]] auto dot(const std::vector<double>& a, const std::vector<double>& b) const -> double {
        double sum = 0.0;
        for (std::size_t k = 0; k < n(); ++k) {
            sum += squares[k] * a[k] * b[k];
        }
        return sum;
    }
};
auto space_of(const CliffordAlgebra& algebra) -> Result<Space> {
    Space s{algebra, {}, true};
    std::size_t null = 0;
    for (std::size_t k = 0; k < algebra.generators(); ++k) {
        const double v = algebra.form()[k][k].to_double();
        if (v != 1.0 && v != -1.0 && v != 0.0) {
            return make_error<Space>(MathError::domain_error);
        }
        null += v == 0.0 ? 1 : 0;
        s.squares.push_back(v);
    }
    s.definite = !(std::ranges::contains(s.squares, 1.0) && std::ranges::contains(s.squares, -1.0));
    return algebra.is_diagonal() && null <= 1 ? Result<Space>{std::move(s)} : make_error<Space>(MathError::domain_error);
}

// The map x -> (B x - x B) / 2: its entry (i, k) is B_ik g_k, with B_ik the coefficient of e_i e_k.
auto map_of(const Space& s, const Element& b) -> Mat {
    return filled(s.n(), [&](std::size_t i, std::size_t k) {
        const std::size_t mask = (std::size_t{1} << i) ^ (std::size_t{1} << k);
        return i == k ? 0.0 : (i < k ? 1.0 : -1.0) * b.coefficients()[mask] * s.squares[k];
    });
}
auto bivector_of(const Space& s, const Mat& m) -> Result<Element> {
    std::vector<double> c(s.algebra.dimension());
    for (std::size_t k = 0; k < s.n(); ++k) {
        for (std::size_t i = 0; i < k; ++i) {
            const double weight = std::abs(s.squares[i]) + std::abs(s.squares[k]);
            c[(std::size_t{1} << i) | (std::size_t{1} << k)] = (m.at(i, k) * s.squares[k] - m.at(k, i) * s.squares[i]) / weight;
        }
    }
    return Element::make(s.algebra, std::move(c));
}
// w ^ v times a number.
auto plane_of(const Space& s, const std::vector<double>& w, const std::vector<double>& v, double factor) -> Result<Element> {
    return zip_results(Element::vector(s.algebra, w), Element::vector(s.algebra, v)).and_then([&](const auto& p) {
        return std::get<0>(p).outer(std::get<1>(p));
    }).and_then([&](const Element& b) { return b.scale(factor); });
}
auto square_of(const Element& b) -> double {
    return b.scalar_product(b).value_or(0.0);
}
auto is_simple(const Element& b, double tolerance) -> bool {
    return b.outer(b).transform([&](const Element& w) { return size_of(w) <= tolerance; }).value_or(false);
}

// --- Eigenspaces ------------------------------------------------------------------------------------

// The different eigenvalues of a map that is selfadjoint for the form, in increasing order; those within the tolerance are one.
auto eigenvalues_of(const Space& s, const Mat& a, double tolerance) -> Result<std::vector<double>> {
    std::vector<std::size_t> kept;
    std::ranges::copy_if(std::views::iota(std::size_t{0}, s.n()), std::back_inserter(kept), [&](std::size_t k) { return s.squares[k] != 0.0; });
    Mat block(kept.size(), kept.size());
    std::vector<double> flat;
    double size = 0.0;
    for (std::size_t i = 0; i < kept.size(); ++i) {
        for (std::size_t j = 0; j < kept.size(); ++j) {
            const double v = s.definite ? 0.5 * (a.at(kept[i], kept[j]) + a.at(kept[j], kept[i])) : a.at(kept[i], kept[j]);
            block.set(i, j, v);
            flat.push_back(v);
            size = std::max(size, std::abs(v));
        }
    }
    const auto values = kept.empty() ? Result<std::vector<double>>{}
                        : s.definite ? symmetric_eigen(block).transform([](SymmetricEigen e) { return std::move(e.values); })
                                     : eigenvalues_qr(flat, kept.size()).and_then([&](const std::vector<std::complex<double>>& z) -> Result<std::vector<double>> {
                                           // Pairs of complex numbers belong to no real blades.
                                           if (std::ranges::any_of(z, [&](const std::complex<double>& v) { return std::abs(v.imag()) > 1e-6 * size; })) {
                                               return make_error<std::vector<double>>(MathError::not_implemented);
                                           }
                                           return std::vector<double>(std::from_range, z | std::views::transform([](const std::complex<double>& v) { return v.real(); }));
                                       });
    return values.transform([&](std::vector<double> v) {
        std::ranges::sort(v);
        std::vector<double> out;
        std::size_t count = 0;
        double last = 0.0;
        for (const double x : v) {
            if (!out.empty() && x - last <= tolerance) {
                out.back() += (x - out.back()) / static_cast<double>(++count);
            } else {
                out.push_back(x);
                count = 1;
            }
            last = x;
        }
        return out;
    });
}
// The projection on the eigenspace of `value` along those of the others.
auto projection(const Mat& a, double value, const std::vector<double>& others) -> Mat {
    return std::ranges::fold_left(others, unit(a.rows()), [&](const Mat& p, double other) {
        return times(p, combined(1.0 / (value - other), a, -other / (value - other), unit(a.rows())));
    });
}

// The column of p with the largest square of either sign.
auto best_column(const Space& s, const Mat& p) -> std::vector<double> {
    const auto columns = std::views::iota(std::size_t{0}, p.cols());
    const auto best = std::ranges::max_element(columns, {}, [&](std::size_t j) { return std::abs(s.dot(p.column(j), p.column(j))); });
    return best == columns.end() ? std::vector<double>{} : p.column(*best);
}

// The blades of a bivector with the map m = m p, all of whose blades have squares within rounding of each other: for v in the space of p
// one of them is (m v) ^ v / v^2.
auto split_blades(const Space& s, Mat m, Mat p, double tolerance) -> Result<std::vector<Element>> {
    std::vector<Element> out;
    for (std::size_t round = 0; round <= s.n() / 2; ++round) {
        const auto rest = bivector_of(s, m);
        const auto simple = rest.transform([&](const Element& b) { return is_simple(b, tolerance); });
        if (simple != false) {
            return rest.transform([&](const Element& b) {
                out.push_back(b);
                return out;
            });
        }
        const std::vector<double> v = best_column(s, p);
        const std::vector<double> w = image(m, v);
        const double vv = s.dot(v, v);
        const double ww = s.dot(w, w);
        if (vv == 0.0 || ww == 0.0) {
            break;
        }
        const auto blade = plane_of(s, w, v, 1.0 / vv);
        const bool added = blade.transform([&](const Element& b) {
            out.push_back(b);
            m = combined(1.0, m, -1.0, map_of(s, b));
            return true;
        }).value_or(false);
        if (!added) {
            break;
        }
        p = filled(s.n(), [&](std::size_t i, std::size_t j) { return p.at(i, j) - s.squares[j] * (v[i] * v[j] / vv + w[i] * w[j] / ww); });
    }
    return make_error<std::vector<Element>>(MathError::not_implemented);
}

auto joined(std::vector<Element> a, const std::vector<Element>& b) -> std::vector<Element> {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

auto decomposed(const Space& s, const Element& b, int rounds) -> Result<std::vector<Element>> {
    const double size = size_of(b);
    if (size == 0.0) {
        return std::vector<Element>{};
    }
    if (is_simple(b, 1e-12 * size * size)) {
        return std::vector{b};
    }
    const Mat m = map_of(s, b);
    const Mat square = times(m, m);
    double scale = 0.0;
    for (std::size_t i = 0; i < s.n(); ++i) {
        for (std::size_t j = 0; j < s.n(); ++j) {
            scale = std::max(scale, s.squares[i] * s.squares[j] == 0.0 ? 0.0 : std::abs(square.at(i, j)));
        }
    }
    const double tolerance = (s.definite ? 1e-12 : 1e-8) * scale;
    return eigenvalues_of(s, square, tolerance).and_then([&](std::vector<double> values) -> Result<std::vector<Element>> {
        std::erase_if(values, [&](double v) { return std::abs(v) <= tolerance; });
        if (values.empty() || rounds == 0) {
            return make_error<std::vector<Element>>(MathError::not_implemented);
        }
        return try_fold(values, std::vector<Element>{}, [&](std::vector<Element> all, double value) {
            std::vector<double> others{0.0};
            std::ranges::copy_if(values, std::back_inserter(others), [&](double v) { return v != value; });
            const Mat p = projection(square, value, others);
            return split_blades(s, times(m, p), p, 1e-9 * size * size).transform([&](const std::vector<Element>& part) { return joined(std::move(all), part); });
        }).and_then([&](const std::vector<Element>& all) {
            // What is left has small squares against the others, or the square 0.
            return try_fold(all, b, [](const Element& rest, const Element& part) { return rest.subtract(part); }).and_then([&](const Element& rest) -> Result<std::vector<Element>> {
                if (size_of(rest) <= 1e-11 * size) {
                    return all;
                }
                return is_simple(rest, 1e-9 * size * size) ? Result<std::vector<Element>>{joined(all, {rest})}
                                                           : decomposed(s, rest, rounds - 1).transform([&](const std::vector<Element>& part) { return joined(all, part); });
            });
        });
    });
}

auto commuting(const std::vector<Element>& blades, double tolerance) -> bool {
    return std::ranges::all_of(blades, [&](const Element& a) {
        return is_simple(a, tolerance) && std::ranges::all_of(blades, [&](const Element& b) {
            return a.commutator_product(b).transform([&](const Element& c) { return size_of(c) <= tolerance; }).value_or(false);
        });
    });
}

// --- Logarithms -------------------------------------------------------------------------------------

auto map_of_rotor(const Space& s, const Element& left, const Element& right) -> Result<Mat> {
    Mat m(s.n(), s.n());
    return try_fold(std::views::iota(std::size_t{0}, s.n()), std::move(m), [&](Mat out, std::size_t k) {
        return Element::generator(s.algebra, k + 1).and_then([&](const Element& e) { return left.multiply(e); }).and_then([&](const Element& x) { return x.multiply(right); }).transform([&](const Element& x) {
            for (std::size_t i = 0; i < s.n(); ++i) {
                out.set(i, k, x.coefficients()[std::size_t{1} << i]);
            }
            return std::move(out);
        });
    });
}

// The length of the blade over that of the bivector of (exp(2 M) - exp(-2 M)) / 2, whose square is q: arsinh(r) / (2 r) for r^2 = q; with
// `beyond` for rotations by more than a quarter turn, whose sine is that of a smaller angle.
auto shortening(double q, bool beyond) -> double {
    const double r = std::sqrt(std::abs(q));
    if (q > 0.0) {
        return r < 1e-4 ? 0.5 - q / 12.0 : std::asinh(r) / (2.0 * r);
    }
    const double angle = std::asin(std::min(r, 1.0));
    return beyond ? (kPi - angle) / (2.0 * r) : (r < 1e-4 ? 0.5 - q / 12.0 : angle / (2.0 * r));
}

// Two orthogonal vectors in the space of the columns of p that span a blade with a negative square, as the unit blade.
auto rotation_plane(const Space& s, Mat p) -> Result<Element> {
    std::vector<std::vector<double>> found;
    for (std::size_t round = 0; round < s.n(); ++round) {
        std::vector<double> v = best_column(s, p);
        const double vv = v.empty() ? 0.0 : s.dot(v, v);
        if (std::abs(vv) < 1e-12) {
            break;
        }
        // The part of the space orthogonal to v.
        p = times(filled(s.n(), [&](std::size_t i, std::size_t j) { return (i == j ? 1.0 : 0.0) - s.squares[j] * v[i] * v[j] / vv; }), p);
        std::ranges::for_each(v, [&](double& x) { x /= std::sqrt(std::abs(vv)); });
        const auto partner = std::ranges::find_if(found, [&](const auto& w) { return s.dot(w, w) * vv > 0.0; });
        if (partner != found.end()) {
            return plane_of(s, *partner, v, 1.0);
        }
        found.push_back(std::move(v));
    }
    return make_error<Element>(MathError::domain_error);
}

// The blades of the logarithm for one eigenvalue of c, with the projection p on its space.
auto angles_in(const Space& s, const Mat& k, const Mat& p, double value, double scale) -> Result<std::vector<Element>> {
    double trace = 0.0;
    for (std::size_t i = 0; i < s.n(); ++i) {
        trace += p.at(i, i);
    }
    const auto planes = std::lround(trace) / 2;
    const Mat part = times(k, p);
    if (value > -0.9 || (planes > 1 && value > -1.0 + 1e-12)) {
        return split_blades(s, part, p, 1e-9 * scale * scale).and_then([&](const std::vector<Element>& blades) {
            return try_transform(blades, [&](const Element& b) { return b.scale(shortening(square_of(b), value < 0.0)); });
        });
    }
    // Near a half turn the bivector of k is small, and the plane is known better from p. For half turns any planes of the space will do.
    Mat left = p;
    return try_fold(std::views::iota(0L, planes), std::vector<Element>{}, [&](std::vector<Element> done, long) {
        return zip_results(rotation_plane(s, left), bivector_of(s, part)).and_then([&](const auto& both) {
            const auto& [b, sine] = both;
            const Mat m = map_of(s, b);
            left = combined(1.0, left, 1.0, times(m, m));  // the square is -1 on the plane
            return b.scale(0.5 * std::atan2(-b.scalar_product(sine).value_or(0.0), value));
        }).transform([&](Element b) {
            done.push_back(std::move(b));
            return std::move(done);
        });
    });
}
// All of them, but for the sign of the rotor.
auto angles_of(const Space& s, const Mat& c, const Mat& k) -> Result<std::vector<Element>> {
    double scale = 1.0;
    for (std::size_t i = 0; i < s.n(); ++i) {
        for (std::size_t j = 0; j < s.n(); ++j) {
            scale = std::max(scale, s.squares[i] * s.squares[j] == 0.0 ? 0.0 : std::abs(c.at(i, j)));
        }
    }
    const double tolerance = (s.definite ? 1e-12 : 1e-8) * scale;
    return eigenvalues_of(s, c, tolerance).and_then([&](std::vector<double> values) {
        const std::vector<double> every = values;
        // What is near the identity is known best as what the others leave of k.
        std::erase_if(values, [&](double v) { return std::abs(v - 1.0) <= std::max(0.1, tolerance); });
        std::vector<Element> all;
        Mat rest = k;
        return try_fold(values, std::move(all), [&](std::vector<Element> done, double value) {
            std::vector<double> others{1.0};
            std::ranges::copy_if(every, std::back_inserter(others), [&](double v) { return v != value; });
            const Mat p = projection(c, value, others);
            rest = combined(1.0, rest, -1.0, times(k, p));
            return angles_in(s, k, p, value, scale).transform([&](const std::vector<Element>& part) { return joined(std::move(done), part); });
        }).and_then([&](const std::vector<Element>& done) {
            return bivector_of(s, rest).and_then([&](const Element& b) { return decomposed(s, b, 4); }).and_then([&](const std::vector<Element>& blades) {
                return try_transform(blades, [&](const Element& b) { return b.scale(shortening(square_of(b), false)); });
            }).transform([&](const std::vector<Element>& part) { return joined(done, part); });
        });
    });
}

auto sum_of_blades(const Space& s, const std::vector<Element>& blades) -> Result<Element> {
    return Element::scalar(s.algebra, 0.0).and_then([&](Element zero) { return try_fold(blades, std::move(zero), [](const Element& a, const Element& b) { return a.add(b); }); });
}

// Another logarithm, with half a turn more, of minus the rotor.
auto with_half_turn(const Space& s, const std::vector<Element>& blades, const Mat& c, const Mat& k) -> Result<Element> {
    const auto longest = std::ranges::min_element(blades, {}, square_of);
    if (longest != blades.end() && square_of(*longest) < -1e-12) {
        const double angle = std::sqrt(-square_of(*longest));
        return zip_results(sum_of_blades(s, blades), longest->scale(-kPi / angle)).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
    }
    // A plane of vectors that the rotor keeps: the eigenvectors with the eigenvalue 0 of (c - 1)' (c - 1) + k' k.
    const Mat d = combined(1.0, c, -1.0, unit(s.n()));
    const auto gram = [&](const Mat& a) {
        return filled(s.n(), [&](std::size_t i, std::size_t j) { return std::ranges::fold_left(std::views::zip_transform(std::multiplies{}, a.column(i), a.column(j)), 0.0, std::plus{}); });
    };
    return symmetric_eigen(combined(1.0, gram(d), 1.0, gram(k))).and_then([&](const SymmetricEigen& e) {
        const double limit = 1e-14 * std::max(1.0, e.values.empty() ? 0.0 : e.values.front());
        return rotation_plane(s, filled(s.n(), [&](std::size_t i, std::size_t j) {
            double sum = 0.0;
            for (std::size_t l = 0; l < s.n(); ++l) {
                sum += e.values[l] <= limit ? e.vectors.at(i, l) * e.vectors.at(j, l) : 0.0;
            }
            return sum;
        }));
    }).and_then([&](const Element& b) { return b.scale(kPi); }).and_then([&](const Element& b) {
        return sum_of_blades(s, blades).and_then([&](const Element& a) { return a.add(b); });
    });
}

// The blades of the logarithm of R = (c + s)(d + t), s and t commuting blades with c^2 - s^2 = d^2 - t^2 = 1, from its parts c d, A = d s + c t and
// Q = s t: c^2 + d^2 = 2 (c d)^2 - A^2, and s and t solve d s + c t = A and (t^2 c) s + (s^2 d) t = the bivector part of Q A, with the
// determinant c^2 - d^2. Every rotor with at most 5 generators is such a product. Nothing where c^2 and d^2 are too near.
struct TwoBlades {
    std::vector<Element> blades;
    bool turned = false;  // the blades are those of -R
};
auto two_blade_log(const Element& r) -> std::optional<TwoBlades> {
    const double cd = r.coefficients().front();
    const auto parts = zip_results(r.grade(2), r.grade(4));
    const auto mixed = parts.and_then([](const auto& p) { return std::get<1>(p).multiply(std::get<0>(p)); }).and_then([](const Element& x) { return x.grade(2); });
    const auto solved = zip_results(parts, mixed).and_then([&](const auto& both) -> Result<TwoBlades> {
        const Element& a = std::get<0>(std::get<0>(both));
        const Element& qa = std::get<1>(both);
        const double sum = 2.0 * cd * cd - square_of(a);
        const double root = std::sqrt(std::max(0.0, (sum - 2.0 * cd) * (sum + 2.0 * cd)));
        const double cc = 0.5 * (sum + root);
        if (!(root > 1e-6 * cc)) {
            return make_error<TwoBlades>(MathError::not_implemented);
        }
        const double c = std::sqrt(cc);
        const double d = cd / c;
        const double ss = (c - 1.0) * (c + 1.0);
        const double tt = (d - 1.0) * (d + 1.0);
        const auto combination = [&](double u, double v) {
            return zip_results(a.scale(u / root), qa.scale(v / root)).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
        };
        // The length over the sine, for a cosine and the square of the sine.
        const auto ratio = [](double cosine, double square) {
            const double sine = std::sqrt(std::abs(square));
            return sine < 1e-6 ? 1.0 : (square > 0.0 ? std::asinh(sine) : std::atan2(sine, cosine)) / sine;
        };
        const auto first = combination(ss * d, -c).and_then([&](const Element& s) { return s.scale(ratio(c, ss)); });
        // d near -1: the second factor is a full turn, which says nothing of its plane.
        const bool turned = d < 0.0 && std::abs(tt) < 1e-12;
        const auto second = turned ? combination(0.0, 0.0) : combination(-tt * c, d).and_then([&](const Element& t) { return t.scale(ratio(d, tt)); });
        return zip_results(first, second).transform([&](const auto& p) { return TwoBlades{{std::get<0>(p), std::get<1>(p)}, turned}; });
    });
    return solved ? std::optional{solved.value_or(TwoBlades{})} : std::nullopt;
}

// exp(-L) R is near 1, and its bivector part is what is missing in L where it commutes with L, as the errors of the lengths do. The rest
// is only rounding, which another step would enlarge: so steps are taken as long as they help.
auto improved(Element log, const Element& r) -> Result<Element> {
    const auto off = [&](const Element& l) { return l.exp().transform([&](const Element& e) { return gap(e, r); }).value_or(std::numeric_limits<double>::infinity()); };
    double error = off(log);
    for (int step = 0; step < 6; ++step) {
        const auto next = log.negate().and_then([](const Element& m) { return m.exp(); }).and_then([&](const Element& e) { return e.multiply(r); }).and_then([](const Element& near) {
            return near.grade(2);
        }).and_then([&](const Element& missing) { return log.add(missing); });
        const double now = next.transform(off).value_or(std::numeric_limits<double>::infinity());
        if (!(now < 0.5 * error)) {
            break;
        }
        log = next.value_or(log);
        error = now;
    }
    return log;
}

auto checked_log(const Element& log, const Element& r) -> Result<Element> {
    return improved(log, r).and_then([&](const Element& l) {
        return l.exp().and_then([&](const Element& e) { return gap(e, r) <= 1e-9 * std::max(1.0, size_of(r)) ? Result<Element>{l} : make_error<Element>(MathError::not_converged); });
    });
}

}  // namespace

auto rotor_between(const Element& u, const Element& v) -> Result<Element> {
    const auto vector_only = [](const Element& a) { return a.grades() == std::vector<std::size_t>{1}; };
    if (u.algebra() != v.algebra() || !vector_only(u) || !vector_only(v)) {
        return make_error<Element>(MathError::domain_error);
    }
    return zip_results(u.scalar_product(u), v.scalar_product(v)).and_then([&](const auto& squares) -> Result<Element> {
        const auto& [uu, vv] = squares;
        if (!(uu * vv > 0.0)) {
            return make_error<Element>(MathError::domain_error);
        }
        // 1 + v u / u^2 for vectors of the same length, divided by its own length.
        return zip_results(v.scale(std::sqrt(uu / vv) / uu).and_then([&](const Element& w) { return w.multiply(u); }), Element::scalar(u.algebra(), 1.0)).and_then([](const auto& p) {
            return std::get<0>(p).add(std::get<1>(p));
        }).and_then([](const Element& r) -> Result<Element> {
            const double norm = 2.0 * r.coefficients().front();
            return norm > 1e-12 ? r.scale(1.0 / std::sqrt(norm)) : make_error<Element>(MathError::domain_error);
        });
    });
}

auto commuting_blades(const Element& bivector) -> Result<std::vector<Element>> {
    if (std::ranges::any_of(bivector.grades(), [](std::size_t k) { return k != 2; })) {
        return make_error<std::vector<Element>>(MathError::domain_error);
    }
    const double size = size_of(bivector);
    if (size == 0.0) {
        return std::vector<Element>{};
    }
    // At a size of 1, so that no square leaves the range.
    return space_of(bivector.algebra()).and_then([&](const Space& s) {
        return bivector.scale(1.0 / size).and_then([&](const Element& b) { return decomposed(s, b, 4); });
    }).and_then([&](std::vector<Element> blades) -> Result<std::vector<Element>> {
        if (!commuting(blades, 1e-7)) {
            return make_error<std::vector<Element>>(MathError::not_implemented);
        }
        std::ranges::stable_sort(blades, std::greater{}, size_of);
        return try_transform(blades, [&](const Element& b) { return b.scale(size); });
    });
}

auto rotor_log(const Element& rotor) -> Result<Element> {
    if (std::ranges::any_of(rotor.grades(), [](std::size_t k) { return k % 2 == 1; })) {
        return make_error<Element>(MathError::domain_error);
    }
    return zip_results(space_of(rotor.algebra()), versor_norm(rotor)).and_then([&](const auto& parts) -> Result<Element> {
        const auto& [s, norm] = parts;
        if (std::abs(norm - 1.0) > 1e-6) {
            return make_error<Element>(MathError::domain_error);
        }
        return rotor.scale(1.0 / std::sqrt(norm)).and_then([&](const Element& r) {
            return r.reverse().and_then([&](const Element& back) { return zip_results(map_of_rotor(s, r, back), map_of_rotor(s, back, r)); }).and_then([&](const auto& maps) {
                const auto& [forward, backward] = maps;
                const Mat c = combined(0.5, forward, 0.5, backward);
                const Mat k = combined(0.5, forward, -0.5, backward);
                const bool euclidean = s.definite && !std::ranges::contains(s.squares, 0.0);
                if (const auto two = euclidean || s.n() > 5 ? std::nullopt : two_blade_log(r)) {
                    const auto log = two->turned ? with_half_turn(s, two->blades, c, k) : sum_of_blades(s, two->blades);
                    return log.and_then([&](const Element& l) { return checked_log(l, r); });
                }
                return angles_of(s, c, k).and_then([&](const std::vector<Element>& blades) {
                    return zip_results(sum_of_blades(s, blades), r.negate()).and_then([&](const auto& p) {
                        const auto& [sum, minus] = p;
                        return sum.exp().and_then([&](const Element& e) { return gap(e, minus) < gap(e, r) ? with_half_turn(s, blades, c, k) : Result<Element>{sum}; });
                    });
                }).and_then([&](const Element& l) { return checked_log(l, r); });
            });
        });
    });
}

auto interpolate_rotors(const Element& a, const Element& b, double t) -> Result<Element> {
    if (a.algebra() != b.algebra() || !std::isfinite(t)) {
        return make_error<Element>(MathError::domain_error);
    }
    const bool even = std::ranges::all_of(a.grades(), [](std::size_t k) { return k % 2 == 0; });
    return zip_results(versor_norm(a), a.reverse())
        .and_then([&](const auto& p) {
            const bool rotor = even && std::abs(std::get<0>(p) - 1.0) <= 1e-6;
            return rotor ? b.multiply(std::get<1>(p)) : make_error<Element>(MathError::domain_error);
        })
        .and_then([](const Element& step) { return step.coefficients().front() < 0.0 ? step.negate() : Result<Element>{step}; })
        .and_then(rotor_log)
        .and_then([&](const Element& l) { return l.scale(t); })
        .and_then([](const Element& l) { return l.exp(); })
        .and_then([&](const Element& e) { return e.multiply(a); });
}

}  // namespace nimblecas
