// Clifford algebras as matrix algebras: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.clifford_structure;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.hypercomplex_products;
import nimblecas.quaternion;

namespace nimblecas {
namespace {

using Element = CliffordElement<BigRational>;
using Mask = std::uint32_t;

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto sign_number(bool negative) -> BigRational { return whole(negative ? -1 : 1); }

// p + q + r where that is at most `most`.
auto generators_of(Signature s, std::size_t most) -> Result<std::size_t> {
    const bool fits = s.p <= most && s.q <= most && s.r <= most && s.p + s.q + s.r <= most;
    return fits ? Result<std::size_t>{s.p + s.q + s.r} : make_error<std::size_t>(MathError::domain_error);
}

// --- Blades of Cl(p, q) ---------------------------------------------------------------------------

// Whether e_a e_b is minus e_(a xor b).
auto negative_product(Signature s, Mask a, Mask b) -> bool {
    // The generators in both with the square -1 are above the first p.
    return odd_blade_order(a, b) != (std::popcount((a & b) >> s.p) % 2 == 1);
}
auto commute(Mask a, Mask b) -> bool { return (std::popcount(a) * std::popcount(b) - std::popcount(a & b)) % 2 == 0; }

// The largest groups of blades up to sign that commute and have the square 1: a maximal one is as large as any other (Witt).
struct Stabilizer {
    std::vector<Mask> generators;
    std::map<Mask, bool> elements;  // for each blade e_m of the group whether its element is -e_m
};
auto stabilizer(Signature s, std::size_t n) -> Stabilizer {
    Stabilizer out{{}, {{0, false}}};
    for (Mask m = 1; m < Mask{1} << n; ++m) {
        if (negative_product(s, m, m) || out.elements.contains(m) || !std::ranges::all_of(out.generators, [&](Mask t) { return commute(t, m); })) {
            continue;
        }
        const std::map<Mask, bool> old = out.elements;
        for (const auto& [e, negative] : old) {
            out.elements.emplace(e ^ m, negative != negative_product(s, e, m));
        }
        out.generators.push_back(m);
    }
    return out;
}

// The blades by cosets of the group: e_m f = +- e_r f with the least r of the coset.
struct Coset {
    Mask least = 0;
    bool negative = false;
};
auto coset_of(Signature s, const Stabilizer& group, Mask m) -> Coset {
    // e_m = +- e_(m xor g) e_g, and e_g f = +- f.
    const auto nearest = std::ranges::min_element(group.elements, {}, [&](const auto& e) { return m ^ e.first; });  // 1 is in the group
    const auto& [g, negative] = *nearest;
    return {m ^ g, negative != negative_product(s, m ^ g, g)};
}

struct Ideal {
    Stabilizer group;
    std::vector<Mask> ring_units;  // 1, i, j, k as blades; the last one is i j up to sign
    std::vector<Mask> basis;
};
auto ideal_of(Signature s, std::size_t n) -> Ideal {
    Ideal out{stabilizer(s, n), {}, {}};
    std::set<Mask> centralizer;  // the least blades of the cosets in it
    for (Mask m = 0; m < Mask{1} << n; ++m) {
        if (coset_of(s, out.group, m).least == m && std::ranges::all_of(out.group.generators, [&](Mask t) { return commute(t, m); })) {
            centralizer.insert(m);
        }
    }
    out.ring_units = {centralizer.begin(), centralizer.end()};
    for (Mask m = 0; m < Mask{1} << n; ++m) {
        // The least blade of the coset of the larger group.
        const bool least = std::ranges::all_of(centralizer, [&](Mask c) { return coset_of(s, out.group, m ^ c).least >= m; });
        if (least) {
            out.basis.push_back(m);
        }
    }
    return out;
}

auto blade(const CliffordAlgebra& algebra, Mask m, bool negative = false) -> Result<Element> {
    return Element::from_terms(algebra, {{m, sign_number(negative)}});
}

// (1 +- T_1)/2 ... (1 +- T_k)/2, with the sign - for the bits of `minus`.
auto idempotent_of(const CliffordAlgebra& algebra, const Stabilizer& group, std::size_t minus) -> Result<Element> {
    // The product is the sum over the group, divided by its order; an element takes the signs of its generators.
    return whole(static_cast<std::int64_t>(group.elements.size())).reciprocal().and_then([&](const BigRational& weight) {
        std::map<Mask, bool> turns{{0, false}};  // whether an odd number of generators with the sign - make the blade
        for (const auto& [k, t] : group.generators | std::views::enumerate) {
            const bool turned = (minus >> static_cast<std::size_t>(k) & 1U) != 0;
            const std::map<Mask, bool> old = turns;
            for (const auto& [m, odd] : old) {
                turns.emplace(m ^ t, odd != turned);
            }
        }
        std::map<Mask, BigRational> terms;
        for (const auto& [m, negative] : group.elements) {
            terms.emplace(m, turns[m] != negative ? weight.negate() : weight);
        }
        return Element::from_terms(algebra, terms);
    });
}

// --- Quaternions over double and the rationals ------------------------------------------------------

template <class S>
auto unit_quaternion(std::uint8_t unit, const S& value) -> Result<Quaternion<S>> {
    const auto part = [&](std::uint8_t k) { return k == unit ? value : S{}; };
    return Quaternion<S>::make(part(0), part(1), part(2), part(3));
}
template <class S>
auto signed_value(const S& value, bool negative) -> S {
    if constexpr (std::same_as<S, double>) {
        return negative ? -value : value;
    } else {
        return negative ? value.negate() : value;
    }
}
template <class S>
auto is_nothing(const S& value) -> bool {
    if constexpr (std::same_as<S, double>) {
        return value == 0.0;
    } else {
        return value.is_zero();
    }
}
auto ring_dimension(DivisionRing ring) -> std::size_t {
    return ring == DivisionRing::real ? 1 : (ring == DivisionRing::complex ? 2 : 4);
}

}  // namespace

// --- Classification ----------------------------------------------------------------------------------

auto MatrixAlgebraType::dimension() const -> std::size_t { return ring_dimension(ring) * size * size * copies; }

auto MatrixAlgebraType::to_string() const -> std::string {
    const std::string one = std::format("M({}, {})", size, ring == DivisionRing::real ? "R" : (ring == DivisionRing::complex ? "C" : "H"));
    return copies == 2 ? one + " + " + one : one;
}

auto clifford_type(Signature signature) -> Result<MatrixAlgebraType> {
    return generators_of(signature, 60).transform([&](std::size_t) {
        const std::size_t n = signature.p + signature.q;
        const auto order = [&](std::size_t less) { return std::size_t{1} << ((n - less) / 2); };
        switch ((signature.p + 8 - signature.q % 8) % 8) {
            case 1: return MatrixAlgebraType{DivisionRing::real, order(1), 2};
            case 3:
            case 7: return MatrixAlgebraType{DivisionRing::complex, order(1), 1};
            case 4:
            case 6: return MatrixAlgebraType{DivisionRing::quaternion, order(2), 1};
            case 5: return MatrixAlgebraType{DivisionRing::quaternion, order(3), 2};
            default: return MatrixAlgebraType{DivisionRing::real, order(0), 1};
        }
    });
}

auto complex_clifford_type(std::size_t generators) -> Result<MatrixAlgebraType> {
    return generators > 60 ? make_error<MatrixAlgebraType>(MathError::domain_error)
                           : MatrixAlgebraType{DivisionRing::complex, std::size_t{1} << (generators / 2), 1 + generators % 2};
}

auto even_clifford_type(Signature signature) -> Result<MatrixAlgebraType> {
    if (signature.q > 0) {
        return clifford_type({signature.p, signature.q - 1, signature.r});
    }
    return signature.p > 0 ? clifford_type({0, signature.p - 1, signature.r}) : make_error<MatrixAlgebraType>(MathError::domain_error);
}

// --- QuaternionMatrix ----------------------------------------------------------------------------------

template <QuaternionScalar S>
auto QuaternionMatrix<S>::from_rows(std::vector<std::vector<Quaternion<S>>> rows) -> Result<QuaternionMatrix> {
    if (std::ranges::any_of(rows, [&](const auto& row) { return row.size() != rows.front().size(); })) {
        return make_error<QuaternionMatrix>(MathError::domain_error);
    }
    QuaternionMatrix out;
    out.rows_ = std::move(rows);
    return out;
}

template <QuaternionScalar S>
auto QuaternionMatrix<S>::entry(std::size_t i, std::size_t j) const -> Result<Quaternion<S>> {
    return i < rows() && j < cols() ? Result<Quaternion<S>>{rows_[i][j]} : make_error<Quaternion<S>>(MathError::domain_error);
}

template <QuaternionScalar S>
auto QuaternionMatrix<S>::add(const QuaternionMatrix& o) const -> Result<QuaternionMatrix> {
    if (rows() != o.rows() || cols() != o.cols()) {
        return make_error<QuaternionMatrix>(MathError::domain_error);
    }
    return try_transform(std::views::iota(std::size_t{0}, rows()), [&](std::size_t i) {
        return try_transform(std::views::iota(std::size_t{0}, cols()), [&](std::size_t j) { return rows_[i][j].add(o.rows_[i][j]); });
    }).and_then(from_rows);
}

template <QuaternionScalar S>
auto QuaternionMatrix<S>::multiply(const QuaternionMatrix& o) const -> Result<QuaternionMatrix> {
    if (cols() != o.rows()) {
        return make_error<QuaternionMatrix>(MathError::domain_error);
    }
    return try_transform(std::views::iota(std::size_t{0}, rows()), [&](std::size_t i) {
        return try_transform(std::views::iota(std::size_t{0}, o.cols()), [&](std::size_t j) {
            return try_fold(std::views::iota(std::size_t{0}, cols()), Quaternion<S>{}, [&](const Quaternion<S>& sum, std::size_t k) {
                const Quaternion<S>& a = rows_[i][k];
                const Quaternion<S>& b = o.rows_[k][j];
                return a.is_zero() || b.is_zero() ? Result<Quaternion<S>>{sum} : a.multiply(b).and_then([&](const Quaternion<S>& p) { return sum.add(p); });
            });
        });
    }).and_then(from_rows);
}

template <QuaternionScalar S>
auto QuaternionMatrix<S>::conjugate_transpose() const -> QuaternionMatrix {
    QuaternionMatrix out;
    out.rows_.resize(cols());
    for (const auto& row : rows_) {
        for (std::size_t j = 0; j < row.size(); ++j) {
            out.rows_[j].push_back(row[j].conjugate());
        }
    }
    return out;
}

template <QuaternionScalar S>
auto QuaternionMatrix<S>::is_over(DivisionRing ring) const -> bool {
    return std::ranges::all_of(rows_, [&](const auto& row) {
        return std::ranges::all_of(row, [&](const Quaternion<S>& q) {
            return std::ranges::all_of(q.components() | std::views::drop(ring_dimension(ring)), [](const S& v) { return is_nothing(v); });
        });
    });
}

template class QuaternionMatrix<double>;
template class QuaternionMatrix<BigRational>;

// --- Spinor modules ----------------------------------------------------------------------------------

auto spinor_module(Signature signature) -> Result<SpinorModule> {
    if (signature.r > 0) {
        return make_error<SpinorModule>(MathError::domain_error);
    }
    return CliffordAlgebra::make(signature).and_then([&](const CliffordAlgebra& algebra) {
        const Ideal ideal = ideal_of(signature, algebra.generators());
        const auto blades = [&](const std::vector<Mask>& masks) { return try_transform(masks, [&](Mask m) { return blade(algebra, m); }); };
        const auto units = [&]() -> Result<std::vector<Element>> {
            // The third unit is the product of the first two, with its sign.
            return blades(ideal.ring_units).and_then([](std::vector<Element> u) -> Result<std::vector<Element>> {
                if (u.size() < 4) {
                    return u;
                }
                return u[1].multiply(u[2]).transform([&](const Element& k) {
                    u[3] = k;
                    return u;
                });
            });
        };
        return zip_results(idempotent_of(algebra, ideal.group, 0), blades(ideal.group.generators), units(), blades(ideal.basis)).transform([](auto parts) {
            auto& [idempotent, commuting, ring_units, basis] = parts;
            const DivisionRing ring = ring_units.size() == 1 ? DivisionRing::real : (ring_units.size() == 2 ? DivisionRing::complex : DivisionRing::quaternion);
            return SpinorModule{std::move(idempotent), std::move(commuting), ring, std::move(ring_units), std::move(basis)};
        });
    });
}

auto primitive_idempotents(Signature signature) -> Result<std::vector<Element>> {
    if (signature.r > 0) {
        return make_error<std::vector<Element>>(MathError::domain_error);
    }
    return CliffordAlgebra::make(signature).and_then([&](const CliffordAlgebra& algebra) {
        const Stabilizer group = stabilizer(signature, algebra.generators());
        return try_transform(std::views::iota(std::size_t{0}, group.elements.size()), [&](std::size_t minus) { return idempotent_of(algebra, group, minus); });
    });
}

// --- CliffordRepresentation ------------------------------------------------------------------------------

auto CliffordRepresentation::make(Signature signature) -> Result<CliffordRepresentation> {
    if (signature.r > 0) {
        return make_error<CliffordRepresentation>(MathError::domain_error);
    }
    return zip_results(CliffordAlgebra::make(signature), clifford_type(signature)).transform([&](const auto& parts) {
        const auto& [algebra, type] = parts;
        const std::size_t n = algebra.generators();
        const Ideal ideal = ideal_of(signature, n);
        CliffordRepresentation out;
        out.signature_ = signature;
        out.type_ = type;
        out.basis_ = ideal.basis;
        for (Mask m = 0; m < Mask{1} << n; ++m) {
            // m = b xor c with b in the basis and c in the group that commutes with the T_i: e_m f = +- e_b (e_c f).
            for (const auto& [row, b] : ideal.basis | std::views::enumerate) {
                const Mask c = m ^ b;
                const Coset place = coset_of(signature, ideal.group, c);
                const auto unit = std::ranges::find(ideal.ring_units, place.least);
                if (unit == ideal.ring_units.end()) {
                    continue;
                }
                const auto index = static_cast<std::uint8_t>(std::ranges::distance(ideal.ring_units.begin(), unit));
                bool negative = place.negative != negative_product(signature, b, c);
                if (index == 3) {
                    // k stands for i j = +- the third blade, up to the group.
                    const Mask i = ideal.ring_units[1];
                    const Mask j = ideal.ring_units[2];
                    negative ^= negative_product(signature, i, j) != coset_of(signature, ideal.group, i ^ j).negative;
                }
                out.ideal_.push_back({static_cast<std::uint32_t>(row), index, negative});
                break;
            }
        }
        return out;
    });
}

auto CliffordRepresentation::image_of(std::uint32_t mask, std::size_t column) const -> Place {
    const std::uint32_t b = basis_[column];
    Place place = ideal_[mask ^ b];
    place.negative = place.negative != negative_product(signature_, mask, b);
    return place;
}

template <QuaternionScalar S>
auto CliffordRepresentation::to_matrices(const CliffordElement<S>& a) const -> Result<std::vector<QuaternionMatrix<S>>> {
    if (CliffordAlgebra::make(signature_) != a.algebra()) {
        return make_error<std::vector<QuaternionMatrix<S>>>(MathError::domain_error);
    }
    const std::size_t m = basis_.size();
    return try_transform(std::views::iota(std::size_t{0}, type_.copies), [&](std::size_t copy) {
        std::vector<std::vector<Quaternion<S>>> rows(m, std::vector<Quaternion<S>>(m));
        return try_fold(std::views::iota(std::uint32_t{0}, static_cast<std::uint32_t>(a.coefficients().size())), true, [&](bool, std::uint32_t mask) -> Result<bool> {
            const S& value = a.coefficients()[mask];
            if (is_nothing(value)) {
                return true;
            }
            const bool turned = copy == 1 && std::popcount(mask) % 2 == 1;
            return try_fold(std::views::iota(std::size_t{0}, m), true, [&](bool, std::size_t column) {
                const Place place = image_of(mask, column);
                Quaternion<S>& to = rows[place.row][column];
                return unit_quaternion<S>(place.unit, signed_value(value, place.negative != turned)).and_then([&](const Quaternion<S>& q) { return to.add(q); }).transform([&](const Quaternion<S>& sum) {
                    to = sum;
                    return true;
                });
            });
        }).and_then([&](bool) { return QuaternionMatrix<S>::from_rows(std::move(rows)); });
    });
}

template <QuaternionScalar S>
auto CliffordRepresentation::from_matrices(const std::vector<QuaternionMatrix<S>>& matrices) const -> Result<CliffordElement<S>> {
    const std::size_t m = basis_.size();
    const bool matching = matrices.size() == type_.copies && std::ranges::all_of(matrices, [&](const QuaternionMatrix<S>& a) {
        return a.rows() == m && a.cols() == m && a.is_over(type_.ring);
    });
    if (!matching) {
        return make_error<CliffordElement<S>>(MathError::domain_error);
    }
    // The real part of the trace of the image of a blade is 0 but for the blade 1 (over both copies), so the coefficient of e_m is
    // that of the trace of A e_m^-1, divided by the trace of 1.
    return CliffordAlgebra::make(signature_).and_then([&](const CliffordAlgebra& algebra) {
        std::vector<S> c;
        for (std::uint32_t mask = 0; mask < algebra.dimension(); ++mask) {
            const bool square = negative_product(signature_, mask, mask);
            S sum{};
            for (std::size_t copy = 0; copy < type_.copies; ++copy) {
                const bool turned = copy == 1 && std::popcount(mask) % 2 == 1;
                for (std::size_t column = 0; column < m; ++column) {
                    // The real part of q u for a unit u is the part of q along conj(u).
                    const Place place = image_of(mask, column);
                    const S& part = matrices[copy].row_list()[column][place.row].components()[place.unit];
                    const S term = signed_value(part, (place.negative != turned) != (square != (place.unit != 0)));
                    if constexpr (std::same_as<S, double>) {
                        sum += term;
                    } else {
                        sum = sum.add(term);
                    }
                }
            }
            c.push_back(std::move(sum));
        }
        const auto weight = static_cast<std::int64_t>(m * type_.copies);
        if constexpr (std::same_as<S, double>) {
            return CliffordElement<S>::make(algebra, std::move(c)).and_then([&](const CliffordElement<S>& e) { return e.scale(1.0 / static_cast<double>(weight)); });
        } else {
            return zip_results(CliffordElement<S>::make(algebra, std::move(c)), whole(weight).reciprocal()).and_then([](const auto& p) {
                return std::get<0>(p).scale(std::get<1>(p));
            });
        }
    });
}

template <QuaternionScalar S>
auto CliffordRepresentation::to_real_matrices(const CliffordElement<S>& a) const -> Result<std::vector<std::vector<std::vector<S>>>> {
    const std::size_t d = ring_dimension(type_.ring);
    return to_matrices(a).and_then([&](const std::vector<QuaternionMatrix<S>>& matrices) {
        return try_transform(matrices, [&](const QuaternionMatrix<S>& matrix) {
            const std::size_t m = matrix.rows();
            std::vector<std::vector<S>> out(m * d, std::vector<S>(m * d));
            // Block (i, j) is the left product with the entry q on 1, i, j, k.
            return try_fold(std::views::iota(std::size_t{0}, m * m), true, [&](bool, std::size_t place) {
                const std::size_t i = place / m;
                const std::size_t j = place % m;
                return try_fold(std::views::iota(std::size_t{0}, d), true, [&](bool, std::size_t k) {
                    return unit_quaternion<S>(static_cast<std::uint8_t>(k), [] {
                        if constexpr (std::same_as<S, double>) {
                            return 1.0;
                        } else {
                            return whole(1);
                        }
                    }()).and_then([&](const Quaternion<S>& u) { return matrix.row_list()[i][j].multiply(u); }).transform([&](const Quaternion<S>& column) {
                        for (std::size_t l = 0; l < d; ++l) {
                            const std::size_t row = i * d + l;
                            const std::size_t place_in_row = j * d + k;
                            out[row][place_in_row] = column.components()[l];
                        }
                        return true;
                    });
                });
            }).transform([&](bool) { return out; });
        });
    });
}

template auto CliffordRepresentation::to_matrices<double>(const CliffordElement<double>&) const -> Result<std::vector<QuaternionMatrix<double>>>;
template auto CliffordRepresentation::to_matrices<BigRational>(const CliffordElement<BigRational>&) const -> Result<std::vector<QuaternionMatrix<BigRational>>>;
template auto CliffordRepresentation::from_matrices<double>(const std::vector<QuaternionMatrix<double>>&) const -> Result<CliffordElement<double>>;
template auto CliffordRepresentation::from_matrices<BigRational>(const std::vector<QuaternionMatrix<BigRational>>&) const -> Result<CliffordElement<BigRational>>;
template auto CliffordRepresentation::to_real_matrices<double>(const CliffordElement<double>&) const -> Result<std::vector<std::vector<std::vector<double>>>>;
template auto CliffordRepresentation::to_real_matrices<BigRational>(const CliffordElement<BigRational>&) const -> Result<std::vector<std::vector<std::vector<BigRational>>>>;

// --- Isomorphisms between Clifford algebras ----------------------------------------------------------------

namespace {

auto embedding(Signature source, Signature target, const std::function<Result<Element>(const CliffordAlgebra&, std::size_t)>& image) -> Result<CliffordEmbedding> {
    return zip_results(CliffordAlgebra::make(source), CliffordAlgebra::make(target)).and_then([&](const auto& algebras) {
        const auto& [from, to] = algebras;
        return try_transform(std::views::iota(std::size_t{1}, from.generators() + 1), [&](std::size_t k) { return image(to, k); }).transform([&](std::vector<Element> images) {
            return CliffordEmbedding{source, target, std::move(images)};
        });
    });
}
auto generator_mask(std::size_t k) -> Mask { return Mask{1} << (k - 1); }

}  // namespace

auto even_subalgebra(Signature s) -> Result<CliffordEmbedding> {
    if (s.p == 0 && s.q == 0) {
        return make_error<CliffordEmbedding>(MathError::domain_error);
    }
    // (e_i e_m)^2 = -e_i^2 e_m^2, and (e_i e_m)(e_j e_m) = -(e_j e_m)(e_i e_m).
    const std::size_t m = s.q > 0 ? s.p + s.q : s.p;
    const Signature source = s.q > 0 ? Signature{s.p, s.q - 1, s.r} : Signature{0, s.p - 1, s.r};
    return embedding(source, s, [&](const CliffordAlgebra& to, std::size_t k) {
        const std::size_t i = k < m ? k : k + 1;
        return zip_results(Element::generator(to, i), Element::generator(to, m)).and_then([](const auto& e) { return std::get<0>(e).multiply(std::get<1>(e)); });
    });
}

auto nondegenerate_extension(Signature s) -> Result<CliffordEmbedding> {
    return generators_of(s, CliffordAlgebra::kMaxGenerators).and_then([&](std::size_t) {
        return embedding(s, {s.p + s.r, s.q + s.r, 0}, [&](const CliffordAlgebra& to, std::size_t k) -> Result<Element> {
            if (k <= s.p + s.q) {
                return Element::generator(to, k <= s.p ? k : k + s.r);
            }
            const std::size_t j = k - s.p - s.q;
            return whole(2).reciprocal().and_then([&](const BigRational& half) {
                return Element::from_terms(to, {{generator_mask(s.p + j), half}, {generator_mask(s.p + s.r + s.q + j), half}});
            });
        });
    });
}

auto bott_factors(Signature s) -> Result<std::pair<CliffordEmbedding, CliffordEmbedding>> {
    if (s.r > 0 || !generators_of(s, 4)) {
        return make_error<std::pair<CliffordEmbedding, CliffordEmbedding>>(MathError::domain_error);
    }
    const Signature target{s.p + 8, s.q, 0};
    // The product w of the eight new generators has the square 1, commutes with the others and anticommutes with the eight.
    const Mask w = Mask{0xFF} << s.p;
    return zip_results(embedding(s, target,
                                 [&](const CliffordAlgebra& to, std::size_t k) {
                                     return zip_results(Element::generator(to, k <= s.p ? k : k + 8), blade(to, w)).and_then([](const auto& e) {
                                         return std::get<0>(e).multiply(std::get<1>(e));
                                     });
                                 }),
                       embedding({8, 0, 0}, target, [&](const CliffordAlgebra& to, std::size_t k) { return Element::generator(to, s.p + k); }))
        .transform([](auto parts) { return std::pair{std::get<0>(std::move(parts)), std::get<1>(std::move(parts))}; });
}

auto embed_element(const CliffordEmbedding& e, const Element& a) -> Result<Element> {
    return CliffordAlgebra::make(e.target).and_then([&](const CliffordAlgebra& to) -> Result<Element> {
        const bool matching = CliffordAlgebra::make(e.source) == a.algebra() && e.images.size() == a.algebra().generators() &&
                              std::ranges::all_of(e.images, [&](const Element& v) { return v.algebra() == to; });
        if (!matching) {
            return make_error<Element>(MathError::domain_error);
        }
        // The blades are products of generators, as the form is diagonal.
        return zip_results(Element::scalar(to, whole(1)), Element::scalar(to, {})).and_then([&](const auto& start) {
            std::vector<Element> blades{std::get<0>(start)};
            return try_fold(std::views::iota(std::size_t{0}, a.coefficients().size()), std::get<1>(start), [&](const Element& sum, std::size_t m) {
                // The blade without its last generator, times that.
                const auto last = m == 0 ? 0 : static_cast<std::size_t>(std::bit_width(m)) - 1;
                const auto image = m == 0 ? Result<Element>{blades.front()} : blades[m ^ (std::size_t{1} << last)].multiply(e.images[last]);
                return image.and_then([&](const Element& b) {
                    if (m != 0) {
                        blades.push_back(b);
                    }
                    return b.scale(a.coefficients()[m]).and_then([&](const Element& t) { return sum.add(t); });
                });
            });
        });
    });
}

}  // namespace nimblecas
