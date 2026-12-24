// Laws and structure of Cayley-Dickson algebras: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.cayley_dickson_laws;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.integers;
import nimblecas.padic;
import nimblecas.rational_null_space;

namespace nimblecas {
namespace {

using Algebra = CayleyDicksonAlgebra;
using Element = CayleyDickson<BigRational>;
using Indices = std::vector<std::size_t>;

constexpr std::size_t kCheckedDimension = 64;   // laws of three elements are checked on the basis up to here
constexpr std::size_t kMaxZeroProducts = 32;    // dimension: 5040 pairs for 32
constexpr std::size_t kSedenions = 16;          // the first 16 units span the double of the octonions in every larger algebra

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto below(std::size_t n) { return std::views::iota(std::size_t{0}, n); }

// --- Signs of the table ----------------------------------------------------------------------

// In a product of units with any brackets, a gamma appears once for each pair of factors that contain its
// unit, so two ways to set the brackets, or two orders, differ by a sign only. The signs do not depend
// on the gammas, and so neither do the laws that are checked on them.
class Signs {
public:
    explicit Signs(std::size_t n) {
        const auto steps = static_cast<std::size_t>(std::countr_zero(n));
        rows_ = Algebra::make(std::vector<BigRational>(steps, whole(1)))
                    .and_then([](const Algebra& a) { return a.multiplication_table(); })
                    .transform([](const auto& table) {
                        std::vector<std::vector<int>> rows;
                        for (const auto& row : table) {
                            rows.emplace_back();
                            std::ranges::transform(row, std::back_inserter(rows.back()), [](const BasisProduct& p) { return p.factor.sign(); });
                        }
                        return rows;
                    })
                    .value_or(std::vector<std::vector<int>>{});
    }
    [[nodiscard]] auto size() const -> std::size_t { return rows_.size(); }
    [[nodiscard]] auto of(std::size_t i, std::size_t j) const -> int { return rows_[i][j]; }
    // (e_i e_j) e_k - e_i (e_j e_k), as -2, 0 or 2.
    [[nodiscard]] auto associator(std::size_t i, std::size_t j, std::size_t k) const -> int {
        return of(i, j) * of(i ^ j, k) - of(j, k) * of(i, j ^ k);
    }
    // The part of z (x (z y)) - ((z x) z) y that holds e_i and e_j once each for z = e_i + e_j.
    [[nodiscard]] auto moufang(std::size_t i, std::size_t j, std::size_t x, std::size_t y) const -> int {
        const auto one = [&](std::size_t p, std::size_t q) {
            return of(q, y) * of(x, q ^ y) * of(p, x ^ q ^ y) - of(p, x) * of(p ^ x, q) * of(p ^ x ^ q, y);
        };
        return i == j ? one(i, i) : one(i, j) + one(j, i);
    }
    // Half of the part of N(x y) - N(x) N(y) that holds each unit once, for x = e_i + e_j and y = e_k + e_l,
    // l = i xor j xor k. The norm of a unit has the sign (-1)^(number of its bits) for gammas +1.
    [[nodiscard]] auto composition(std::size_t i, std::size_t j, std::size_t k) const -> int {
        const std::size_t l = i ^ j ^ k;
        const auto norm = [](std::size_t m) { return std::popcount(m) % 2 == 0 ? 1 : -1; };
        return i == j ? 0 : of(i, k) * of(j, l) * norm(i ^ k) + of(i, l) * of(j, k) * norm(i ^ l);
    }

private:
    std::vector<std::vector<int>> rows_;
};

// The first tuple of indices below n, `Count` of them, that satisfies `test`.
template <std::size_t Count>
auto first_tuple(std::size_t n, const auto& test) -> std::optional<Indices> {
    std::array<std::size_t, Count> at{};
    while (true) {
        if (std::apply(test, at)) {
            return Indices(at.begin(), at.end());
        }
        const auto digit = std::ranges::find_if(at | std::views::reverse, [&](std::size_t v) { return v + 1 < n; });
        const auto place = Count - 1 - static_cast<std::size_t>(std::ranges::distance((at | std::views::reverse).begin(), digit));
        if (place >= Count) {
            return std::nullopt;
        }
        ++at[place];
        std::ranges::fill(at | std::views::drop(place + 1), 0);
    }
}

// --- Elements --------------------------------------------------------------------------------

using Combination = std::vector<std::pair<std::size_t, BigRational>>;
auto element(const Algebra& a, const Combination& terms) -> Result<Element> {
    std::vector<BigRational> c(a.dimension());
    for (const auto& [i, v] : terms) {
        c[i] = c[i].add(v);
    }
    return Element::make(a, std::move(c));
}
auto units(const Algebra& a, const std::vector<Indices>& sums) -> Result<std::vector<Element>> {
    return try_transform(sums, [&](const Indices& sum) {
        Combination terms;
        std::ranges::transform(sum, std::back_inserter(terms), [](std::size_t i) { return std::pair{i, whole(1)}; });
        return element(a, terms);
    });
}

auto rational_root(const BigRational& square) -> Result<std::optional<BigRational>> {
    if (square.sign() < 0) {
        return std::nullopt;
    }
    return zip_results(integers::integer_root(square.numerator(), 2), integers::integer_root(square.denominator(), 2))
        .and_then([&](const auto& roots) -> Result<std::optional<BigRational>> {
            const auto& [p, q] = roots;
            return BigRational::make(p.root, q.root).transform([&](const BigRational& root) {
                return root.multiply(root) == square ? std::optional{root} : std::nullopt;
            });
        });
}

// x = e_a + r e_b and y = e_c + s e_d with x y = 0. The four products lie on two units, since d = a xor b xor c:
//   c(a, c) + r s c(b, d) = 0,   r c(b, c) + s c(a, d) = 0,
// so r^2 = c(a, c) c(a, d) / (c(b, c) c(b, d)).
auto zero_products_of(const Algebra& algebra, std::size_t limit, std::size_t most) -> Result<std::vector<ZeroProduct>> {
    return algebra.multiplication_table().and_then([&](const std::vector<std::vector<BasisProduct>>& table) -> Result<std::vector<ZeroProduct>> {
        std::vector<ZeroProduct> out;
        std::map<BigRational, std::optional<BigRational>> roots;
        for (const std::size_t a : below(limit)) {
            for (const std::size_t b : below(limit) | std::views::drop(a + 1)) {
                for (const std::size_t c : below(limit)) {
                    const std::size_t d = a ^ b ^ c;
                    if (d < c) {
                        continue;
                    }
                    const BigRational& ac = table[a][c].factor;
                    const BigRational& ad = table[a][d].factor;
                    const BigRational& bc = table[b][c].factor;
                    const BigRational& bd = table[b][d].factor;
                    const auto found = ac.multiply(ad).divide(bc.multiply(bd)).and_then([&](const BigRational& square) {
                        if (const auto known = roots.find(square); known != roots.end()) {
                            return Result<std::optional<BigRational>>{known->second};
                        }
                        return rational_root(square).transform([&](std::optional<BigRational> r) { return roots.emplace(square, std::move(r)).first->second; });
                    });
                    const auto pairs = found.and_then([&](const std::optional<BigRational>& root) -> Result<std::vector<ZeroProduct>> {
                        const auto signs = root ? std::vector{*root, root->negate()} : std::vector<BigRational>{};
                        std::vector<ZeroProduct> products;
                        for (const BigRational& r : signs) {
                            const auto s = r.multiply(bc).divide(ad).transform([](const BigRational& q) { return q.negate(); });
                            if (s.transform([&](const BigRational& v) { return ac.add(r.multiply(v).multiply(bd)).is_zero(); }) != true) {
                                continue;
                            }
                            const auto pair = s.and_then([&](const BigRational& v) {
                                return zip_results(element(algebra, {{a, whole(1)}, {b, r}}), element(algebra, {{c, whole(1)}, {d, v}}));
                            });
                            std::ignore = pair.transform([&](const auto& p) {
                                products.push_back({std::get<0>(p), std::get<1>(p)});
                                return true;
                            });
                        }
                        return products;
                    });
                    const auto collected = pairs.transform([&](const std::vector<ZeroProduct>& p) {
                        std::ranges::copy(p, std::back_inserter(out));
                        return out.size();
                    });
                    if (!collected) {
                        return pairs;
                    }
                    if (out.size() >= most) {
                        return out;
                    }
                }
            }
        }
        return out;
    });
}

// A small x with norm_squared 0, for at most 8 dimensions: up to four units with coefficients 1 to 4. The norm is
// a sum of squares with factors, so signs do not matter.
auto small_null_element(const Algebra& a) -> Result<std::optional<Element>> {
    constexpr std::size_t kDigits = 5;
    return try_transform(below(a.dimension()), [&](std::size_t i) { return a.basis_norm(i); })
        .and_then([&](const std::vector<BigRational>& norms) -> Result<std::optional<Element>> {
            const auto count = static_cast<std::size_t>(std::pow(static_cast<double>(kDigits), static_cast<double>(norms.size())));
            for (std::size_t code = 1; code < count; ++code) {
                Combination terms;
                BigRational sum;
                std::size_t rest = code;
                for (std::size_t i = 0; rest != 0 && terms.size() < 5; ++i, rest /= kDigits) {
                    if (const auto digit = static_cast<std::int64_t>(rest % kDigits); digit != 0) {
                        terms.emplace_back(i, whole(digit));
                    }
                }
                if (terms.size() > 4) {
                    continue;
                }
                for (const auto& [i, v] : terms) {
                    sum = sum.add(norms[i].multiply(v).multiply(v));
                }
                if (sum.is_zero()) {
                    return element(a, terms).transform([](Element x) { return std::optional{std::move(x)}; });
                }
            }
            return std::nullopt;
        });
}

// Two elements other than 0 with product 0, if a simple search finds them.
auto some_zero_divisors(const Algebra& a) -> Result<std::vector<Element>> {
    // Larger algebras contain the one of the first four gammas.
    const std::vector<BigRational> first(a.gammas().begin(), a.gammas().begin() + std::min<std::ptrdiff_t>(4, std::ssize(a.gammas())));
    const auto lifted = [&](const Element& x) {
        std::vector<BigRational> c = x.coefficients();
        c.resize(a.dimension());
        return Element::make(a, std::move(c));
    };
    return Algebra::make(first).and_then([&](const Algebra& low) {
        return zero_products_of(low, low.dimension(), 1)
            .and_then([&](const std::vector<ZeroProduct>& found) -> Result<std::vector<Element>> {
                if (!found.empty()) {
                    return std::vector{found.front().x, found.front().y};
                }
                if (low.dimension() > 8) {
                    return std::vector<Element>{};
                }
                return small_null_element(low).and_then([](const std::optional<Element>& x) -> Result<std::vector<Element>> {
                    return x ? x->conjugate().transform([&](const Element& bar) { return std::vector{*x, bar}; }) : Result<std::vector<Element>>{};
                });
            })
            .and_then([&](const std::vector<Element>& pair) { return try_transform(pair, lifted); });
    });
}

// Whether norm_squared has a zero other than x = 0.
auto isotropic(const Algebra& a, CoefficientField field) -> Result<bool> {
    if (!a.is_definite() && (field == CoefficientField::real || a.dimension() > 8)) {
        return true;  // over Q a form of five or more variables has one if it is indefinite
    }
    if (a.is_definite()) {
        return false;
    }
    return try_transform(below(a.dimension()), [&](std::size_t i) { return a.basis_norm(i); })
        .and_then([](const std::vector<BigRational>& form) { return padic::isotropic_over_q(form); });
}

auto report(AlgebraLaw law, std::string reason) -> LawReport { return {law, true, {}, std::move(reason)}; }
auto failure(AlgebraLaw law, const Result<std::vector<Element>>& elements, std::string reason) -> Result<LawReport> {
    return elements.transform([&](const std::vector<Element>& e) { return LawReport{law, false, e, reason}; });
}

// A law that depends on the dimension only: checked on the basis, by the first tuple of units that breaks it.
auto by_basis(const Algebra& a, AlgebraLaw law, const std::optional<Indices>& broken, bool checked, std::string_view theorem,
              const std::function<std::vector<Indices>(const Indices&)>& elements) -> Result<LawReport> {
    if (broken) {
        return failure(law, units(a, elements(*broken)), "the elements given break it");
    }
    return report(law, checked ? "checked on all products of basis elements" : std::string{theorem});
}

auto division_law(const Algebra& a, CoefficientField field) -> Result<LawReport> {
    constexpr auto kLaw = AlgebraLaw::division;
    if (a.steps() > 3) {
        // Up to the octonions N(x) = 0 gives x conj(x) = 0. If N has no such zero there, take u, v in the octonion part,
        // orthogonal, without e_0 and with N(u) = -gamma_4 N(v): they exist also over Q, because N(u) has 6
        // variables. For w orthogonal to 1, u, v and u v, (u w) v = -u (w v), and that makes (u, v) a zero divisor.
        return some_zero_divisors(a).and_then([](const std::vector<Element>& pair) {
            return failure(kLaw, pair, "every algebra of dimension 16 or more has zero divisors");
        });
    }
    return isotropic(a, field).and_then([&](bool null) -> Result<LawReport> {
        if (!null) {
            return report(kLaw, "N(x y) = N(x) N(y), and N(x) = 0 only for x = 0");
        }
        return some_zero_divisors(a).and_then([](const std::vector<Element>& pair) {
            return failure(kLaw, pair, "N(x) = x conj(x) is 0 for some x other than 0");
        });
    });
}

auto order_law(const Algebra& a, CoefficientField field) -> Result<LawReport> {
    constexpr auto kLaw = AlgebraLaw::ordered;
    if (a.steps() == 0) {
        return report(kLaw, "the numbers are ordered");
    }
    for (const std::size_t i : below(a.dimension()) | std::views::drop(1) | std::views::take(3)) {
        if (a.basis_norm(i).transform([](const BigRational& n) { return n.sign() > 0; }) == true) {
            return failure(kLaw, units(a, {{i}}), "the square of the element is below 0, and squares are not below 0 in an order");
        }
    }
    // One gamma, above 0: the field Q(sqrt(gamma)), or a product of two copies of the numbers.
    return isotropic(a, field).and_then([&](bool null) -> Result<LawReport> {
        if (!null) {
            return report(kLaw, "gamma is above 0 and no square, so this is a field inside the real numbers");
        }
        return some_zero_divisors(a).and_then([](const std::vector<Element>& pair) {
            return failure(kLaw, pair, "there are zero divisors, and an order has none");
        });
    });
}

auto columns(const Algebra& a, const BigMatrix& map) -> Result<std::vector<Element>> {
    if (a.dimension() > kMaxLawDimension) {
        return make_error<std::vector<Element>>(MathError::not_implemented);
    }
    if (map.rows() != a.dimension() || map.cols() != a.dimension()) {
        return make_error<std::vector<Element>>(MathError::domain_error);
    }
    return try_transform(below(a.dimension()), [&](std::size_t j) {
        std::vector<BigRational> c;
        std::ranges::transform(below(a.dimension()), std::back_inserter(c), [&](std::size_t i) { return map.at(i, j); });
        return Element::make(a, std::move(c));
    });
}

auto annihilator(const Result<std::vector<std::vector<BigRational>>>& matrix, const Algebra& a) -> Result<std::vector<Element>> {
    if (a.dimension() > kMaxLawDimension) {
        return make_error<std::vector<Element>>(MathError::not_implemented);
    }
    return matrix
        .and_then([&](const std::vector<std::vector<BigRational>>& m) {
            std::vector<SparseRow> rows;
            for (const auto& row : m) {
                SparseRow sparse;
                for (std::size_t j = 0; j < row.size(); ++j) {
                    if (!row[j].is_zero()) {
                        sparse.emplace(j, row[j]);
                    }
                }
                rows.push_back(std::move(sparse));
            }
            return rational_null_space(std::move(rows), a.dimension());
        })
        .and_then([&](std::vector<std::vector<BigRational>> basis) {
            return try_transform(std::move(basis), [&](const std::vector<BigRational>& v) { return Element::make(a, v); });
        });
}

}  // namespace

auto algebra_law(const Algebra& algebra, AlgebraLaw law, CoefficientField field) -> Result<LawReport> {
    // A law that fails does so in the first 16 units; one that holds in every dimension is a theorem beyond the check.
    const std::size_t n = std::min(algebra.dimension(), kSedenions);
    switch (law) {
        case AlgebraLaw::ordered: return order_law(algebra, field);
        case AlgebraLaw::division: return division_law(algebra, field);
        case AlgebraLaw::commutative: {
            const Signs s(n);
            return by_basis(algebra, law, first_tuple<2>(n, [&](std::size_t i, std::size_t j) { return s.of(i, j) != s.of(j, i); }), true, "",
                            [](const Indices& t) { return std::vector<Indices>{{t[0]}, {t[1]}}; });
        }
        case AlgebraLaw::associative: {
            const Signs s(n);
            return by_basis(algebra, law, first_tuple<3>(n, [&](std::size_t i, std::size_t j, std::size_t k) { return s.associator(i, j, k) != 0; }),
                            true, "", [](const Indices& t) { return std::vector<Indices>{{t[0]}, {t[1]}, {t[2]}}; });
        }
        case AlgebraLaw::alternative: {
            const Signs s(n);
            return by_basis(algebra, law, first_tuple<3>(n, [&](std::size_t i, std::size_t j, std::size_t k) {
                                return i != j && (s.associator(i, j, k) + s.associator(j, i, k) != 0 || s.associator(k, i, j) + s.associator(k, j, i) != 0);
                            }),
                            true, "", [](const Indices& t) { return std::vector<Indices>{{t[0], t[1]}, {t[2]}}; });
        }
        case AlgebraLaw::moufang: {
            const Signs s(n);
            return by_basis(algebra, law, first_tuple<4>(n, [&](std::size_t i, std::size_t j, std::size_t x, std::size_t y) {
                                return s.moufang(i, j, x, y) != 0;
                            }),
                            true, "", [](const Indices& t) {
                                return std::vector<Indices>{{t[2]}, {t[3]}, t[0] == t[1] ? Indices{t[0]} : Indices{t[0], t[1]}};
                            });
        }
        case AlgebraLaw::composition: {
            const Signs s(n);
            return by_basis(algebra, law, first_tuple<3>(n, [&](std::size_t i, std::size_t j, std::size_t k) { return s.composition(i, j, k) != 0; }),
                            true, "", [](const Indices& t) {
                                return std::vector<Indices>{{t[0], t[1]}, {t[2], t[0] ^ t[1] ^ t[2]}};
                            });
        }
        case AlgebraLaw::flexible: {
            const bool checked = algebra.dimension() <= kCheckedDimension;
            const Signs s(checked ? algebra.dimension() : n);
            return by_basis(algebra, law, first_tuple<3>(s.size(), [&](std::size_t i, std::size_t j, std::size_t k) {
                                return i <= k && s.associator(i, j, k) + s.associator(k, j, i) != 0;
                            }),
                            checked, "Schafer 1954: every algebra of the Cayley-Dickson process is flexible",
                            [](const Indices& t) { return std::vector<Indices>{{t[0], t[2]}, {t[1]}}; });
        }
        case AlgebraLaw::power_associative: {
            return report(law, "x^2 = trace(x) x - norm_squared(x), so 1 and x span an associative algebra that holds all powers of x");
        }
    }
    return make_error<LawReport>(MathError::domain_error);
}

auto algebra_laws(const Algebra& algebra, CoefficientField field) -> Result<std::vector<LawReport>> {
    using enum AlgebraLaw;
    return try_transform(std::array{ordered, commutative, associative, alternative, flexible, moufang, power_associative, composition, division},
                         [&](AlgebraLaw law) { return algebra_law(algebra, law, field); });
}

auto basis_zero_products(const Algebra& algebra) -> Result<std::vector<ZeroProduct>> {
    return algebra.dimension() > kMaxZeroProducts
               ? make_error<std::vector<ZeroProduct>>(MathError::not_implemented)
               : zero_products_of(algebra, algebra.dimension(), std::numeric_limits<std::size_t>::max());
}

auto left_annihilator(const Element& x) -> Result<std::vector<Element>> { return annihilator(x.left_matrix(), x.algebra()); }
auto right_annihilator(const Element& x) -> Result<std::vector<Element>> { return annihilator(x.right_matrix(), x.algebra()); }

auto nucleus_units(const Algebra& algebra) -> Result<Indices> {
    if (algebra.dimension() > kMaxLawDimension) {
        return make_error<Indices>(MathError::not_implemented);
    }
    // The table is graded by the index, so the nucleus holds the parts e_i of its elements.
    const Signs s(algebra.dimension());
    Indices out;
    std::ranges::copy_if(below(s.size()), std::back_inserter(out), [&](std::size_t i) {
        return !first_tuple<2>(s.size(), [&](std::size_t j, std::size_t k) {
                    return s.associator(i, j, k) != 0 || s.associator(j, i, k) != 0 || s.associator(j, k, i) != 0;
                }).has_value();
    });
    return out;
}

auto centre_units(const Algebra& algebra) -> Result<Indices> {
    return nucleus_units(algebra).transform([&](const Indices& nucleus) {
        const Signs s(algebra.dimension());
        Indices out;
        std::ranges::copy_if(nucleus, std::back_inserter(out),
                             [&](std::size_t i) { return std::ranges::all_of(below(s.size()), [&](std::size_t j) { return s.of(i, j) == s.of(j, i); }); });
        return out;
    });
}

auto derivations(const Algebra& algebra) -> Result<std::vector<BigMatrix>> {
    if (algebra.dimension() > kMaxLawDimension) {
        return make_error<std::vector<BigMatrix>>(MathError::not_implemented);
    }
    const std::size_t n = algebra.dimension();
    return algebra.multiplication_table().and_then([&](const std::vector<std::vector<BasisProduct>>& table) {
        // The table is graded by the index: a derivation is a sum of ones that take e_i to d_i e_(i xor m), and
        // each m has its own equations c(i, j) d_(i xor j) = d_i c(i xor m, j) + d_j c(i, j xor m).
        const auto of_shift = [&](std::size_t m) {
            std::set<SparseRow> rows;
            for (const std::size_t i : below(n)) {
                for (const std::size_t j : below(n)) {
                    SparseRow row;
                    const auto add = [&](std::size_t k, const BigRational& v) {
                        BigRational& at = row[k];
                        at = at.add(v);
                    };
                    add(i ^ j, table[i][j].factor);
                    add(i, table[i ^ m][j].factor.negate());
                    add(j, table[i][j ^ m].factor.negate());
                    std::erase_if(row, [](const auto& entry) { return entry.second.is_zero(); });
                    if (!row.empty()) {
                        rows.insert(std::move(row));
                    }
                }
            }
            return rational_null_space({rows.begin(), rows.end()}, n).and_then([&](const std::vector<std::vector<BigRational>>& basis) {
                return try_transform(basis, [&](const std::vector<BigRational>& d) {
                    std::vector<std::vector<BigRational>> matrix(n, std::vector<BigRational>(n));
                    for (const std::size_t i : below(n)) {
                        matrix[i ^ m][i] = d[i];
                    }
                    return BigMatrix::from_rows(std::move(matrix));
                });
            });
        };
        return try_transform(below(n), of_shift).transform([](std::vector<std::vector<BigMatrix>> parts) {
            std::vector<BigMatrix> out;
            for (std::vector<BigMatrix>& part : parts) {
                std::ranges::move(part, std::back_inserter(out));
            }
            return out;
        });
    });
}

auto is_derivation(const Algebra& algebra, const BigMatrix& map) -> Result<bool> {
    return zip_results(columns(algebra, map), algebra.multiplication_table()).transform([&](const auto& parts) {
        const auto& [images, table] = parts;
        const std::size_t n = algebra.dimension();
        return std::ranges::all_of(below(n), [&](std::size_t i) {
            return std::ranges::all_of(below(n), [&](std::size_t j) {
                // The coefficient of e_k on both sides.
                return std::ranges::all_of(below(n), [&](std::size_t k) {
                    const BigRational left = table[i][j].factor.multiply(images[i ^ j].coefficients()[k]);
                    const BigRational right = images[i].coefficients()[k ^ j].multiply(table[k ^ j][j].factor)
                                                  .add(images[j].coefficients()[k ^ i].multiply(table[i][k ^ i].factor));
                    return left == right;
                });
            });
        });
    });
}

auto is_automorphism(const Algebra& algebra, const BigMatrix& map) -> Result<bool> {
    return zip_results(columns(algebra, map), algebra.multiplication_table()).and_then([&](const auto& parts) -> Result<bool> {
        const auto& [images, table] = parts;
        const std::size_t n = algebra.dimension();
        if (map.rank() != static_cast<std::int64_t>(n)) {
            return false;
        }
        for (const std::size_t i : below(n)) {
            for (const std::size_t j : below(n)) {
                if (images[i].multiply(images[j]) != images[i ^ j].scale(table[i][j].factor)) {
                    return false;
                }
            }
        }
        return true;
    });
}

}  // namespace nimblecas
