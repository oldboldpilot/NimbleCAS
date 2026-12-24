// The implementation of nimblecas.jordan.
// @author Olumuyiwa Oluwasanmi

module nimblecas.jordan;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.roots;
import nimblecas.eigen;
import nimblecas.factor;
import nimblecas.algnum;
import nimblecas.splitfield;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigalgnum;
import nimblecas.bigsplitfield;
import nimblecas.bigmatrix;
import nimblecas.bigeigen;
import nimblecas.bigfactor;

namespace nimblecas {
namespace {

// Vectors and matrices, row by row, over the field S: Rational, AlgebraicNumber or BigAlgebraicNumber. All of
// them have add, subtract, multiply, divide and negate, which return a result, and is_zero.
template <typename S>
using Vec = std::vector<S>;
template <typename S>
using Mat = std::vector<Vec<S>>;
template <typename S>
using Basis = std::vector<Vec<S>>;

// The constants of the field.
template <typename S>
struct Units {
    S zero;
    S one;
};

template <typename S>
[[nodiscard]] auto mat_vec(const Mat<S>& m, const Vec<S>& v, const S& zero) -> Result<Vec<S>> {
    return try_transform(m, [&](const Vec<S>& row) {
        return try_fold(std::views::zip(row, v), zero, [](const S& sum, const auto& terms) { return sum + std::get<0>(terms).multiply(std::get<1>(terms)); });
    });
}

template <typename S>
[[nodiscard]] auto column(const Mat<S>& m, std::size_t j) -> Vec<S> {
    return m | std::views::transform([j](const Vec<S>& row) { return row[j]; }) | std::ranges::to<Vec<S>>();
}

// a * b, both n x n.
template <typename S>
[[nodiscard]] auto mat_mul(const Mat<S>& a, const Mat<S>& b, const S& zero) -> Result<Mat<S>> {
    return try_transform(a, [&](const Vec<S>& left) {
        return try_transform(std::views::iota(0UZ, b.size()), [&](std::size_t j) {
            return try_fold(std::views::zip(left, b), zero, [j](const S& sum, const auto& terms) { return sum + std::get<0>(terms).multiply(std::get<1>(terms)[j]); });
        });
    });
}

// row / pivot; pivot is not an entry of the row.
template <typename S>
[[nodiscard]] auto divide_row(Vec<S>& row, const S& pivot) -> Result<void> {
    return try_for_each(row, [&](S& x) { return x.divide(pivot).transform(assign_to(x)); });
}
// row - factor * other; factor is not an entry of the row.
template <typename S>
[[nodiscard]] auto subtract_multiple(Vec<S>& row, const S& factor, const Vec<S>& other) -> Result<void> {
    return try_for_each(std::views::zip(row, other), [&](const auto& entries) {
        auto& [x, y] = entries;
        return (x - factor.multiply(y)).transform(assign_to(x));
    });
}

// Brings m into reduced row echelon form: the columns of the pivots, one for each row that is not zero.
template <typename S>
[[nodiscard]] auto reduce(Mat<S>& m) -> Result<std::vector<std::size_t>> {
    const std::size_t n = m.size();
    std::vector<std::size_t> pivots;
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t col) -> Result<void> {
        const std::size_t row = pivots.size();
        const auto below = m | std::views::drop(row);
        const auto found = std::ranges::find_if(below, [col](const Vec<S>& r) { return !r[col].is_zero(); });
        if (found == below.end()) {
            return {};  // a free column
        }
        std::ranges::iter_swap(found, below.begin());
        pivots.push_back(col);
        const S pivot = m[row][col];
        return divide_row(m[row], pivot).and_then([&] {
            return try_for_each(std::views::iota(0UZ, n), [&](std::size_t r) -> Result<void> {
                if (r == row || m[r][col].is_zero()) {
                    return {};
                }
                const S factor = m[r][col];
                return subtract_multiple(m[r], factor, m[row]);
            });
        });
    }).transform([&] { return std::move(pivots); });
}

// A basis of the kernel of the n x n matrix m, one vector for each free column of its echelon form. Empty when
// m is invertible.
template <typename S>
[[nodiscard]] auto null_space(Mat<S> m, const Units<S>& field) -> Result<Basis<S>> {
    const std::size_t n = m.size();
    return reduce(m).and_then([&](const std::vector<std::size_t>& pivots) {
        const auto is_free = [&](std::size_t f) { return !std::ranges::binary_search(pivots, f); };
        return try_transform(std::views::iota(0UZ, n) | std::views::filter(is_free) | std::ranges::to<std::vector>(), [&](std::size_t f) {
            Vec<S> v(n, field.zero);
            v[f] = field.one;
            return try_for_each(std::views::zip(m, pivots), [&](const auto& entry) {
                const auto& [row, pivot] = entry;
                return row[f].negate().transform(assign_to(v[pivot]));
            }).transform([&] { return std::move(v); });
        });
    });
}

// A set of independent vectors in reduced echelon form: each has 1 at its pivot, where the others have 0. This
// drives the construction of the chains: smaller subspaces are added first, then a larger one, and what is
// independent of all before is a generator of a new chain.
template <typename S>
class RowSieve {
public:
    // What is left of v after its reduction by the set, scaled to 1 at its pivot and added to the set; empty when v
    // depends on the set.
    [[nodiscard]] auto add(Vec<S> v) -> Result<std::optional<Vec<S>>> {
        using Left = std::optional<Vec<S>>;
        return try_for_each(std::views::zip(rows_, pivots_), [&](const auto& entry) {
            const auto& [row, pivot] = entry;
            return clear(v, pivot, row);
        }).and_then([&]() -> Result<Left> {
            const auto leading = std::ranges::find_if(v, [](const S& x) { return !x.is_zero(); });
            if (leading == v.end()) {
                return Left{};
            }
            const auto pivot = static_cast<std::size_t>(std::distance(v.begin(), leading));
            const S scale = v[pivot];
            return divide_row(v, scale)
                .and_then([&] { return try_for_each(rows_, [&](Vec<S>& row) { return clear(row, pivot, v); }); })
                .transform([&] {
                    rows_.push_back(v);
                    pivots_.push_back(pivot);
                    return Left{std::move(v)};
                });
        });
    }

    // Adds the vectors in turn: what was left of those that are independent of all before.
    [[nodiscard]] auto add_all(const Basis<S>& vectors) -> Result<Basis<S>> {
        Basis<S> out;
        return try_for_each(vectors, [&](const Vec<S>& v) {
            return add(v).transform([&](std::optional<Vec<S>> left) {
                if (left) {
                    out.push_back(*std::move(left));
                }
            });
        }).transform([&] { return std::move(out); });
    }

private:
    // Makes entry `at` of v zero with the vector `with`, which has 1 there.
    [[nodiscard]] static auto clear(Vec<S>& v, std::size_t at, const Vec<S>& with) -> Result<void> {
        const S factor = v[at];
        return factor.is_zero() ? Result<void>{} : subtract_multiple(v, factor, with);
    }

    Basis<S> rows_;
    std::vector<std::size_t> pivots_;
};

// Bases of the kernels of m, m^2, ... until the dimension no longer grows or is `most`.
template <typename S>
[[nodiscard]] auto kernels_of_powers(const Mat<S>& m, const Units<S>& field, std::size_t most) -> Result<std::vector<Basis<S>>> {
    struct State {
        Mat<S> power;
        std::vector<Basis<S>> kernels;
        bool grows = true;
    };
    const auto again = [&](const State& s) { return s.grows && s.kernels.size() < m.size() && s.kernels.back().size() < most; };
    const auto next = [&](State s) {
        return mat_mul(s.power, m, field.zero)
            .transform(assign_to(s.power))
            .and_then([&] { return null_space(s.power, field); })
            .transform([&](Basis<S> kernel) {
                s.grows = kernel.size() != s.kernels.back().size();
                if (s.grows) {
                    s.kernels.push_back(std::move(kernel));
                }
                return std::move(s);
            });
    };
    return null_space(m, field)
        .and_then([&](Basis<S> kernel) {
            State first{.power = m, .kernels = {}};
            first.kernels.push_back(std::move(kernel));
            return try_while(std::move(first), again, next);
        })
        .transform([](State s) { return std::move(s.kernels); });
}

// Chains of vectors, each [m^(len-1) g, ..., m g, g] for a generator g: the eigenvector comes first. As columns,
// in this order, a chain gives a Jordan block with 1 above the diagonal.
template <typename S>
using Chain = std::vector<Vec<S>>;

template <typename S>
[[nodiscard]] auto chain_of(const Mat<S>& m, const Vec<S>& generator, std::size_t length, const S& zero) -> Result<Chain<S>> {
    Chain<S> chain{generator};
    return try_for_each(std::views::iota(1UZ, length), [&](std::size_t) {
        return mat_vec(m, chain.back(), zero).transform([&](Vec<S> v) { chain.push_back(std::move(v)); });
    }).transform([&] {
        std::ranges::reverse(chain);
        return std::move(chain);
    });
}

// The chains of the eigenvalue l of A for m = A - l I, whose generalized eigenspace has at most the dimension
// `most`. For k from the length of the longest chain down to 1, the vectors of ker m^k that are independent of
// ker m^(k-1) and of the images of the longer chains are the generators of the chains of length k.
template <typename S>
[[nodiscard]] auto jordan_chains(const Mat<S>& m, const Units<S>& field, std::size_t most) -> Result<std::vector<Chain<S>>> {
    return kernels_of_powers(m, field, most).and_then([&](const std::vector<Basis<S>>& kernels) {
        std::vector<Chain<S>> chains;
        Basis<S> carried;  // the vectors of the longer chains that lie in ker m^k
        const auto level = [&](std::size_t k) {
            RowSieve<S> sieve;
            const std::size_t smaller = k - 1;
            return (smaller > 0 ? sieve.add_all(kernels[smaller - 1]) : Result<Basis<S>>{Basis<S>{}})
                .and_then([&](const Basis<S>&) { return sieve.add_all(carried); })
                .and_then([&](const Basis<S>&) { return sieve.add_all(kernels[smaller]); })
                .and_then([&](const Basis<S>& generators) {
                    return try_transform(carried, [&](const Vec<S>& v) { return mat_vec(m, v, field.zero); })
                        .transform(assign_to(carried))
                        .and_then([&] { return try_transform(generators, [&](const Vec<S>& g) { return chain_of(m, g, k, field.zero); }); });
                })
                .transform([&](std::vector<Chain<S>> found) {
                    for (Chain<S>& chain : found) {
                        if (k >= 2) {
                            carried.push_back(*std::next(chain.rbegin()));
                        }
                        chains.push_back(std::move(chain));
                    }
                });
        };
        return try_for_each(std::views::iota(1UZ, kernels.size() + 1) | std::views::reverse, level).transform([&] { return std::move(chains); });
    });
}

template <typename S>
struct EigenGroup {
    S eigenvalue;
    std::vector<Chain<S>> chains;
};

// The Jordan matrix J and P, whose columns are the vectors of the chains.
template <typename S>
struct JordanPair {
    Mat<S> j;
    Mat<S> p;
};

template <typename S>
[[nodiscard]] auto assemble(const std::vector<EigenGroup<S>>& groups, std::size_t n, const Units<S>& field) -> Result<JordanPair<S>> {
    // The chains have to give exactly n columns. A list of eigenvalues with one twice, or without one, is refused
    // here, before anything is written.
    std::size_t total = 0;
    for (const EigenGroup<S>& g : groups) {
        for (const Chain<S>& chain : g.chains) {
            total += chain.size();
        }
    }
    if (total != n) {
        return make_error<JordanPair<S>>(MathError::domain_error);
    }
    JordanPair<S> out{.j = Mat<S>(n, Vec<S>(n, field.zero)), .p = Mat<S>(n, Vec<S>(n, field.zero))};
    std::size_t at = 0;
    for (const EigenGroup<S>& g : groups) {
        for (const Chain<S>& chain : g.chains) {
            for (std::size_t in_block = 0; const Vec<S>& v : chain) {
                for (const auto& [row, x] : std::views::zip(out.p, v)) {
                    row[at] = x;
                }
                out.j[at][at] = g.eigenvalue;
                if (in_block > 0) {
                    const std::size_t above = at - 1;
                    out.j[above][at] = field.one;
                }
                ++in_block;
                ++at;
            }
        }
    }
    return out;
}

template <typename S>
[[nodiscard]] auto equal(const S& a, const S& b) -> Result<bool> {
    return a.subtract(b).transform([](const S& d) { return d.is_zero(); });
}
template <typename S>
[[nodiscard]] auto equal(const Mat<S>& a, const Mat<S>& b) -> Result<bool> {
    return try_find_first(std::views::zip(a | std::views::join, b | std::views::join), [](const auto& entries) {
        return equal(std::get<0>(entries), std::get<1>(entries)).transform([](bool same) { return same ? std::nullopt : std::optional{false}; });
    }).transform([](const std::optional<bool>& different) { return !different; });
}

// Whether P is invertible, for A P = P J with J in Jordan form: exactly when for each eigenvalue the first
// columns of its blocks, which are its eigenvectors, are independent. That is far less work than eliminating
// all of P, and a simple eigenvalue needs no division at all beyond the one that normalises its vector.
template <typename S>
[[nodiscard]] auto has_independent_eigenvectors(const JordanPair<S>& jp) -> Result<bool> {
    const std::size_t n = jp.j.size();
    struct Eigenspace {
        S eigenvalue;
        RowSieve<S> vectors;
    };
    std::vector<Eigenspace> spaces;
    const auto begins_block = [&](std::size_t c) { return c == 0 || jp.j[c - 1][c].is_zero(); };
    const auto space_of = [&](const S& eigenvalue) {
        return try_find_first(std::views::iota(0UZ, spaces.size()), [&](std::size_t i) {
            return equal(spaces[i].eigenvalue, eigenvalue).transform([i](bool same) { return same ? std::optional{i} : std::nullopt; });
        }).transform([&](const std::optional<std::size_t>& known) {
            if (!known) {
                spaces.push_back({eigenvalue, {}});
            }
            return known.value_or(spaces.size() - 1);
        });
    };
    return try_find_first(std::views::iota(0UZ, n) | std::views::filter(begins_block), [&](std::size_t c) {
        return space_of(jp.j[c][c]).and_then([&](std::size_t i) { return spaces[i].vectors.add(column(jp.p, c)); }).transform([](const auto& left) {
            return left ? std::nullopt : std::optional{false};
        });
    }).transform([](const std::optional<bool>& dependent) { return !dependent; });
}

// J and P for the n x n matrix a, given all its eigenvalues, each once. The chains recover the whole generalized
// eigenspace of an eigenvalue, so listing it twice would count its blocks twice. A P = P J and that P is
// invertible are verified; what fails this, which exact arithmetic cannot give, is a domain_error.
template <typename S>
[[nodiscard]] auto jordan_over(const Mat<S>& a, const std::vector<S>& eigenvalues, const Units<S>& field) -> Result<JordanPair<S>> {
    const std::size_t n = a.size();
    const auto group_of = [&](const S& l) {
        Mat<S> shifted = a;
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) { return shifted[i][i].subtract(l).transform(assign_to(shifted[i][i])); })
            // The other eigenvalues take at least one dimension each.
            .and_then([&] { return jordan_chains(shifted, field, n + 1 - eigenvalues.size()); })
            .transform([&](std::vector<Chain<S>> chains) { return EigenGroup<S>{l, std::move(chains)}; });
    };
    const auto verified = [&](JordanPair<S> jp) {
        return mat_mul(a, jp.p, field.zero)
            .and_then([&](const Mat<S>& ap) { return mat_mul(jp.p, jp.j, field.zero).and_then([&](const Mat<S>& pj) { return equal(ap, pj); }); })
            .and_then([&](bool same) { return same ? has_independent_eigenvectors(jp) : Result<bool>{false}; })
            .and_then([&](bool good) { return good ? Result<JordanPair<S>>{std::move(jp)} : make_error<JordanPair<S>>(MathError::domain_error); });
    };
    return try_transform(eigenvalues, group_of).and_then([&](const auto& groups) { return assemble(groups, n, field); }).and_then(verified);
}

// The entries of a, each through f.
template <typename F>
[[nodiscard]] auto grid_of(const Matrix& a, const F& f) -> Mat<std::remove_cvref_t<std::invoke_result_t<const F&, const Rational&>>> {
    using Row = Vec<std::remove_cvref_t<std::invoke_result_t<const F&, const Rational&>>>;
    const auto indices = std::views::iota(0UZ, a.rows());
    return indices | std::views::transform([&](std::size_t i) {
               return indices | std::views::transform([&, i](std::size_t j) { return f(a.at(i, j)); }) | std::ranges::to<Row>();
           }) |
           std::ranges::to<std::vector>();
}

using RationalRoots = std::vector<std::pair<Rational, std::int64_t>>;
using Factors = std::vector<std::pair<RationalPoly, std::int64_t>>;

[[nodiscard]] auto algebraic_form(const Matrix& a, const NumberField& field, const std::vector<AlgebraicNumber>& eigenvalues) -> Result<AlgebraicJordan> {
    const auto embed = [&](const Rational& r) { return field.from_rational(r); };
    return jordan_over(grid_of(a, embed), eigenvalues, {.zero = field.zero(), .one = field.one()}).transform([&](JordanPair<AlgebraicNumber> jp) {
        return AlgebraicJordan{field, std::move(jp.j), std::move(jp.p)};
    });
}
// The rational eigenvalues, as elements of the field.
[[nodiscard]] auto embedded_roots(const RationalPoly& charpoly, const NumberField& field) -> Result<std::vector<AlgebraicNumber>> {
    return rational_roots(charpoly).transform([&](const RationalRoots& roots) {
        return roots | std::views::keys | std::views::transform([&](const Rational& r) { return field.from_rational(r); }) | std::ranges::to<std::vector>();
    });
}
// The factors of degree 2 and more, monic and in their order.
template <typename List>
[[nodiscard]] auto nonlinear_factors(const List& factors) {
    return try_transform(factors | std::views::keys | std::views::filter([](const auto& f) { return f.degree() >= 2; }), [](const auto& f) { return f.monic(); });
}

// The general case: the splitting field of all factors that are not linear, at most of the given degree. Its
// errors are handed on: jordan_structure gives the blocks alone, without the field.
[[nodiscard]] auto splitting_field_form(const Matrix& a, const RationalPoly& charpoly, const std::vector<RationalPoly>& nonlinear, std::int64_t max_field_degree)
    -> Result<AlgebraicJordan> {
    return splitting_field_int64(nonlinear, max_field_degree).and_then([&](const auto& split) {
        return embedded_roots(charpoly, split.field).and_then([&](std::vector<AlgebraicNumber> eigenvalues) {
            for (const std::vector<AlgebraicNumber>& roots : split.roots | std::views::values) {
                eigenvalues.append_range(roots);
            }
            return algebraic_form(a, split.field, eigenvalues);
        });
    });
}

// One factor that is not linear, q = x^2 + b x + c: the field is Q(alpha) with q(alpha) = 0, and the other root is
// -b - alpha.
[[nodiscard]] auto quadratic_form(const Matrix& a, const RationalPoly& charpoly, const RationalPoly& q) -> Result<AlgebraicJordan> {
    return NumberField::create(q).and_then([&](const NumberField& field) {
        return field.generator().and_then([&](const AlgebraicNumber& alpha) {
            return q.coefficient(1).negate().and_then([&](const Rational& sum) { return field.from_rational(sum).subtract(alpha); }).and_then([&](const AlgebraicNumber& other) {
                return embedded_roots(charpoly, field).and_then([&](std::vector<AlgebraicNumber> eigenvalues) {
                    eigenvalues.push_back(alpha);
                    eigenvalues.push_back(other);
                    return algebraic_form(a, field, eigenvalues);
                });
            });
        });
    });
}

}  // namespace

// --- Over Q ----------------------------------------------------------------

auto rational_jordan_form(const Matrix& a) -> Result<RationalJordan> {
    if (!a.is_square()) {
        return make_error<RationalJordan>(MathError::domain_error);
    }
    if (a.rows() == 0) {
        return RationalJordan{Matrix{}, Matrix{}};
    }
    if (a.rows() > kMaxJordanSize) {
        return make_error<RationalJordan>(MathError::not_implemented);
    }
    return characteristic_polynomial_int64(a)
        .and_then([](const RationalPoly& charpoly) { return rational_roots(charpoly); })
        .and_then([&](const RationalRoots& roots) {
            const auto count = std::ranges::fold_left(roots | std::views::values, std::int64_t{0}, std::plus{});
            if (std::cmp_not_equal(count, a.rows())) {
                return make_error<JordanPair<Rational>>(MathError::domain_error);  // does not split over Q
            }
            return jordan_over(grid_of(a, std::identity{}), roots | std::views::keys | std::ranges::to<std::vector>(),
                               {.zero = Rational::from_int(0), .one = Rational::from_int(1)});
        })
        .and_then([](JordanPair<Rational> jp) {
            return zip_results(Matrix::from_rows(std::move(jp.j)), Matrix::from_rows(std::move(jp.p)));
        })
        .transform(unpacked([](Matrix j, Matrix p) { return RationalJordan{std::move(j), std::move(p)}; }));
}

// --- Over an extension of Q --------------------------------------------------

auto jordan_form(const Matrix& a) -> Result<AlgebraicJordan> {
    return jordan_form(a, kDefaultMaxSplittingFieldDegree);
}

auto jordan_form(const Matrix& a, std::int64_t max_field_degree) -> Result<AlgebraicJordan> {
    if (!a.is_square() || a.rows() == 0) {  // an empty matrix has no eigenvalue, hence no field
        return make_error<AlgebraicJordan>(MathError::domain_error);
    }
    if (a.rows() > kMaxJordanSize) {
        return make_error<AlgebraicJordan>(MathError::not_implemented);
    }
    return characteristic_polynomial_int64(a).and_then([&](const RationalPoly& charpoly) {
        return factor_over_Q_int64(charpoly).and_then([](const Factors& factors) { return nonlinear_factors(factors); }).and_then([&](const std::vector<RationalPoly>& nonlinear) {
            if (nonlinear.empty()) {
                return make_error<AlgebraicJordan>(MathError::domain_error);  // splits over Q
            }
            const RationalPoly& first = nonlinear.front();
            const bool single = first.degree() == 2 && std::ranges::all_of(nonlinear, [&](const RationalPoly& f) { return f.is_equal(first); });
            return single ? quadratic_form(a, charpoly, first) : splitting_field_form(a, charpoly, nonlinear, max_field_degree);
        });
    });
}

// --- Over the splitting field with numbers of any size ----------------------------

auto jordan_form_bignum(const Matrix& a) -> Result<BigAlgebraicJordan> {
    return jordan_form_bignum(a, kDefaultMaxSplittingFieldDegree);
}

namespace {

using BigFactors = std::vector<std::pair<BigRationalPoly, std::int64_t>>;

// The rational eigenvalues in ascending order, from the linear factors.
[[nodiscard]] auto linear_roots(const BigFactors& factors) -> std::vector<BigRational> {
    std::vector<BigRational> out;
    for (const BigRationalPoly& f : factors | std::views::keys) {
        if (f.degree() == 1) {
            out.push_back(f.coefficient(0).negate().divide(f.coefficient(1)).value_or(BigRational{}));  // not by zero
        }
    }
    std::ranges::sort(out);
    return out;
}

[[nodiscard]] auto big_splitting_field_form(const Matrix& a, const BigFactors& factors, const std::vector<BigRationalPoly>& nonlinear, std::int64_t max_field_degree)
    -> Result<BigAlgebraicJordan> {
    return splitting_field(std::span<const BigRationalPoly>(nonlinear), max_field_degree).and_then([&](const auto& split) {
        const BigNumberField& field = split.field;
        if (field.degree() > kMaxFieldDimension / static_cast<std::int64_t>(a.rows())) {
            return make_error<BigAlgebraicJordan>(MathError::not_implemented);
        }
        const auto embed = [&](const Rational& r) {
            return field.from_bigrational(BigRational::from_int(r.numerator()).divide(BigRational::from_int(r.denominator())).value_or(BigRational{}));  // not by zero
        };
        std::vector<BigAlgebraicNumber> eigenvalues;
        for (const BigRational& r : linear_roots(factors)) {
            eigenvalues.push_back(field.from_bigrational(r));
        }
        for (const std::vector<BigAlgebraicNumber>& roots : split.roots | std::views::values) {
            eigenvalues.append_range(roots);
        }
        return jordan_over(grid_of(a, embed), eigenvalues, {.zero = field.zero(), .one = field.one()}).transform([&](JordanPair<BigAlgebraicNumber> jp) {
            return BigAlgebraicJordan{field, std::move(jp.j), std::move(jp.p)};
        });
    });
}

}  // namespace

auto jordan_form_bignum(const Matrix& a, std::int64_t max_field_degree)
    -> Result<BigAlgebraicJordan> {
    if (!a.is_square() || a.rows() == 0) {
        return make_error<BigAlgebraicJordan>(MathError::domain_error);
    }
    if (a.rows() > kMaxJordanSize) {
        return make_error<BigAlgebraicJordan>(MathError::not_implemented);
    }
    return BigMatrix::from_matrix(a)
        .and_then([](const BigMatrix& big) { return characteristic_polynomial(big); })
        .and_then([](std::vector<BigRational> c) { return factor_over_Q(BigRationalPoly::from_coeffs(std::move(c))); })
        .and_then([&](const BigFactors& factors) {
            return nonlinear_factors(factors).and_then([&](const std::vector<BigRationalPoly>& nonlinear) {
                return nonlinear.empty() ? make_error<BigAlgebraicJordan>(MathError::domain_error)  // splits over Q
                                         : big_splitting_field_form(a, factors, nonlinear, max_field_degree);
            });
        });
}

// --- The blocks alone, over Q --------------------------------------------------

namespace {

// a < b, by cross multiplication in 128 bits, which cannot overflow. Only for the order of the output.
[[nodiscard]] auto rational_less(const Rational& a, const Rational& b) -> bool {
    const __int128 lhs = static_cast<__int128>(a.numerator()) * static_cast<__int128>(b.denominator());
    const __int128 rhs = static_cast<__int128>(b.numerator()) * static_cast<__int128>(a.denominator());
    return lhs < rhs;
}

// The order of the factors: by degree, then by the coefficients from the highest down.
[[nodiscard]] auto factor_less(const RationalPoly& x, const RationalPoly& y) -> bool {
    if (x.degree() != y.degree()) {
        return x.degree() < y.degree();
    }
    return std::ranges::lexicographical_compare(x.coefficients() | std::views::reverse, y.coefficients() | std::views::reverse, rational_less);
}

// p(a) by Horner's rule, for p not zero.
[[nodiscard]] auto matrix_poly_eval(const RationalPoly& p, const Matrix& a) -> Result<Matrix> {
    const Matrix id = Matrix::identity(a.rows());
    const auto from_top = p.coefficients() | std::views::reverse;
    return id.scale(from_top.front()).and_then([&](Matrix lead) {
        return try_fold(from_top | std::views::drop(1), std::move(lead), [&](const Matrix& sum, const Rational& c) { return sum.multiply(a) + id.scale(c); });
    });
}

// (n - rank m^k) / d for k = 0, 1, ... until it no longer grows; the last two are equal. A quotient that is not a
// whole number, which cannot be for a factor of degree d, is a domain_error and not rounded.
[[nodiscard]] auto nullities(const Matrix& m, std::int64_t d) -> Result<std::vector<std::int64_t>> {
    struct State {
        Matrix power;
        std::vector<std::int64_t> nu{0};
        bool grows = true;
    };
    const auto n = static_cast<std::int64_t>(m.rows());
    const auto next = [&](State s) -> Result<State> {
        const std::int64_t nullity = n - s.power.rank();
        if (nullity % d != 0) {
            return make_error<State>(MathError::domain_error);
        }
        s.grows = nullity / d != s.nu.back();
        s.nu.push_back(nullity / d);
        if (!s.grows) {
            return s;
        }
        return s.power.multiply(m).transform(assign_to(s.power)).transform([&] { return std::move(s); });
    };
    // It grows by 1 at least each time, up to n / d.
    return try_while(State{.power = m}, [n](const State& s) { return s.grows && std::ssize(s.nu) <= n + 1; }, next).and_then([](State s) {
        return s.grows ? make_error<std::vector<std::int64_t>>(MathError::domain_error) : Result<std::vector<std::int64_t>>{std::move(s.nu)};
    });
}

// The sizes of the blocks, in descending order, from the nullities: 2 nu_k - nu_(k-1) - nu_(k+1) blocks have the size
// k. They have to sum to the multiplicity of the factor.
[[nodiscard]] auto block_sizes(const std::vector<std::int64_t>& nu, std::int64_t multiplicity) -> Result<std::vector<std::int64_t>> {
    std::vector<std::int64_t> sizes;
    for (std::int64_t k = 1; const auto& [before, here, after] : nu | std::views::adjacent<3>) {
        const std::int64_t count = 2 * here - before - after;
        if (count < 0) {
            return make_error<std::vector<std::int64_t>>(MathError::domain_error);
        }
        sizes.insert(sizes.begin(), static_cast<std::size_t>(count), k++);
    }
    return std::ranges::fold_left(sizes, std::int64_t{0}, std::plus{}) == multiplicity ? Result<std::vector<std::int64_t>>{std::move(sizes)}
                                                                                       : make_error<std::vector<std::int64_t>>(MathError::domain_error);
}

}  // namespace

auto jordan_structure(const Matrix& a) -> Result<JordanStructure> {
    if (!a.is_square()) {
        return make_error<JordanStructure>(MathError::domain_error);
    }
    if (a.rows() == 0) {
        return JordanStructure{};  // no eigenvalues
    }
    if (a.rows() > kMaxJordanSize) {
        return make_error<JordanStructure>(MathError::not_implemented);
    }
    const auto structure_of = [&](const std::pair<RationalPoly, std::int64_t>& factor) {
        const auto& [f, multiplicity] = factor;
        const std::int64_t d = f.degree();
        return (d > 0 ? matrix_poly_eval(f, a) : make_error<Matrix>(MathError::domain_error))
            .and_then([&](const Matrix& m) { return nullities(m, d); })
            .and_then([&](const std::vector<std::int64_t>& nu) { return block_sizes(nu, multiplicity); })
            .transform([&](std::vector<std::int64_t> sizes) { return JordanFactorStructure{f, d, multiplicity, std::move(sizes)}; });
    };
    return characteristic_polynomial_int64(a)
        .and_then([](const RationalPoly& charpoly) { return factor_over_Q_int64(charpoly); })
        .and_then([&](Factors factors) {
            std::ranges::sort(factors, factor_less, &Factors::value_type::first);
            return try_transform(factors, structure_of);
        })
        .transform([](std::vector<JordanFactorStructure> parts) { return JordanStructure{.factors = std::move(parts)}; });
}

}  // namespace nimblecas
