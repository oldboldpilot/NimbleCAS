// Fuzz tests for nimblecas.jordan (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the defining equation A P = P J with P of full rank and J a Jordan
// matrix, checked over BigRational or the returned field, and construction: Jordan blocks
// chosen here, hidden by a change of basis, must come back.

import std;
import nimblecas.core;
import nimblecas.bigalgnum;
import nimblecas.bigrational;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.jordan;
import nimblecas.matrix;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

template <typename S>
using Grid = std::vector<std::vector<S>>;

auto wide(const Rational& r) -> BigRational {
    return to_bigratpoly(RationalPoly::constant(r)).coefficient(0);
}

// The operations of a field the check needs.
struct Rationals {
    using S = BigRational;
    S zero{};
    S one = BigRational::from_int(1);
    static auto add(const S& a, const S& b) -> S { return a.add(b); }
    static auto sub(const S& a, const S& b) -> S { return a.subtract(b); }
    static auto mul(const S& a, const S& b) -> S { return a.multiply(b); }
    static auto inverse(const S& a) -> S { return *a.reciprocal(); }
    static auto same(const S& a, const S& b) -> bool { return a == b; }
    auto lift(const Rational& r) const -> S { return wide(r); }
};

struct BigField {
    using S = BigAlgebraicNumber;
    BigNumberField field;
    S zero = field.zero();
    S one = field.one();
    static auto add(const S& a, const S& b) -> S { return *a.add(b); }
    static auto sub(const S& a, const S& b) -> S { return *a.subtract(b); }
    static auto mul(const S& a, const S& b) -> S { return *a.multiply(b); }
    static auto inverse(const S& a) -> S { return *a.inverse(); }
    static auto same(const S& a, const S& b) -> bool { return a.is_equal(b); }
    auto lift(const Rational& r) const -> S { return field.from_bigrational(wide(r)); }
};

auto entries(const Matrix& m) -> Grid<Rational> {
    Grid<Rational> out(m.rows(), std::vector<Rational>(m.cols()));
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            out.at(i).at(j) = m.at(i, j);
        }
    }
    return out;
}

template <typename F>
auto lifted(const F& f, const Grid<Rational>& a) -> Grid<typename F::S> {
    Grid<typename F::S> out;
    for (const auto& row : a) {
        out.emplace_back(std::from_range,
                         row | std::views::transform([&](const Rational& r) { return f.lift(r); }));
    }
    return out;
}

template <typename F>
auto product(const F& f, const Grid<typename F::S>& a, const Grid<typename F::S>& b)
    -> Grid<typename F::S> {
    Grid<typename F::S> out;
    for (const auto& row : a) {
        std::vector<typename F::S> next(b.size(), f.zero);
        auto other = b.begin();
        for (const auto& x : row) {
            for (auto&& [sum, y] : std::views::zip(next, *other++)) {
                sum = F::add(sum, F::mul(x, y));
            }
        }
        out.push_back(std::move(next));
    }
    return out;
}

template <typename F>
auto full_rank(const F& f, Grid<typename F::S> m) -> bool {
    for (std::size_t c = 0; c < m.size(); ++c) {
        const auto pivot = std::ranges::find_if(m | std::views::drop(c), [&](const auto& row) {
            return !F::same(row.at(c), f.zero);
        });
        if (pivot == m.end()) {
            return false;
        }
        std::swap(m.at(c), *pivot);
        const auto inverse = F::inverse(m.at(c).at(c));
        for (std::size_t r = c + 1; r < m.size(); ++r) {
            const auto factor = F::mul(m.at(r).at(c), inverse);
            for (auto&& [to, from] : std::views::zip(m.at(r), m.at(c))) {
                to = F::sub(to, F::mul(factor, from));
            }
        }
    }
    return true;
}

// Blocks of J as (eigenvalue position on the diagonal, size); nothing if J is not Jordan.
template <typename F>
auto block_sizes(const F& f, const Grid<typename F::S>& j)
    -> std::optional<std::vector<std::int64_t>> {
    std::vector<std::int64_t> sizes;
    for (std::size_t r = 0; r < j.size(); ++r) {
        for (std::size_t c = 0; c < j.size(); ++c) {
            if (c != r && c != r + 1 && !F::same(j.at(r).at(c), f.zero)) {
                return std::nullopt;
            }
        }
        const bool joined = r > 0 && F::same(j.at(r - 1).at(r), f.one);
        if (r > 0 && !joined && !F::same(j.at(r - 1).at(r), f.zero)) {
            return std::nullopt;
        }
        if (joined && !F::same(j.at(r - 1).at(r - 1), j.at(r).at(r))) {
            return std::nullopt;
        }
        if (joined) {
            ++sizes.back();
        } else {
            sizes.push_back(1);
        }
    }
    std::ranges::sort(sizes);
    return sizes;
}

template <typename F>
auto similar(const F& f, const Matrix& a, const Grid<typename F::S>& j,
             const Grid<typename F::S>& p) -> fuzz::Verdict {
    const std::size_t n = a.rows();
    if (j.size() != n || p.size() != n || !block_sizes(f, j)) {
        return "J is not a Jordan matrix of the right order";
    }
    const auto left = product(f, lifted(f, entries(a)), p);
    const auto right = product(f, p, j);
    for (const auto& [x, y] : std::views::zip(left, right)) {
        if (!std::ranges::equal(x, y, [](const auto& u, const auto& v) { return F::same(u, v); })) {
            return "A P differs from P J";
        }
    }
    return holds(full_rank(f, p), "P is singular");
}

auto allowed(MathError e) -> bool {
    return e == MathError::overflow || e == MathError::not_implemented ||
           e == MathError::domain_error;
}

// Every transforming matrix returned for A satisfies the defining equation.
auto transforms(const Matrix& a) -> fuzz::Verdict {
    const auto rational = rational_jordan_form(a);
    const auto big = jordan_form_bignum(a);
    const auto small = jordan_form(a);
    const auto structure = jordan_structure(a);
    if (!a.is_square()) {
        return holds(!rational && !big && !small && !structure, "accepted a non-square matrix");
    }
    if (rational) {
        const Rationals q;
        const auto verdict = similar(q, a, lifted(q, entries(rational->jordan)),
                                     lifted(q, entries(rational->transform)));
        if (!verdict || big || small) {
            return verdict ? fuzz::Verdict{"split over Q and yet an extension"} : verdict;
        }
    } else if (!allowed(rational.error())) {
        return "unexpected error";
    }
    if (big) {
        const BigField k{big->field};
        const auto verdict = similar(k, a, big->jordan, big->transform);
        if (!verdict) {
            return verdict;
        }
    } else if (!allowed(big.error())) {
        return "unexpected error";
    }
    if (!small) {
        return holds(allowed(small.error()), "unexpected error");
    }
    // The int64 tier: the block sizes must be those of the structure.
    if (structure) {
        std::size_t blocks = 0;
        for (const auto& factor : structure->factors) {
            blocks += static_cast<std::size_t>(factor.degree) * factor.block_sizes.size();
        }
        std::size_t joined = 0;
        for (std::size_t r = 1; r < small->jordan.size(); ++r) {
            joined += small->jordan.at(r - 1).at(r).is_zero() ? 0U : 1U;
        }
        return holds(a.rows() - joined == blocks, "block count differs from the structure");
    }
    return fuzz::pass();
}

// Elementary changes of basis: row t += row s, column s -= column t.
auto hide(Grid<std::int64_t> a, const std::vector<std::int64_t>& moves) -> Matrix {
    const auto n = static_cast<std::int64_t>(a.size());
    for (const std::int64_t move : moves) {
        const auto s = static_cast<std::size_t>(move % n);
        const auto t = static_cast<std::size_t>((move / n) % n);
        if (s == t) {
            continue;
        }
        for (auto&& [to, from] : std::views::zip(a.at(t), a.at(s))) {
            to += from;
        }
        for (auto& row : a) {
            row.at(s) -= row.at(t);
        }
    }
    Grid<Rational> out;
    for (const auto& row : a) {
        out.emplace_back(std::from_range, row | std::views::transform(&Rational::from_int));
    }
    return *Matrix::from_rows(std::move(out));
}

auto planted(const std::vector<std::pair<std::int64_t, std::int64_t>>& blocks,
             const std::vector<std::int64_t>& moves) -> fuzz::Verdict {
    std::size_t n = 0;
    std::vector<std::int64_t> want;
    std::map<std::int64_t, std::vector<std::int64_t>> per_value;
    for (const auto& [value, size] : blocks) {
        n += static_cast<std::size_t>(size);
        want.push_back(size);
        per_value[value].push_back(size);
    }
    if (n > 6) {
        return fuzz::skip();
    }
    std::ranges::sort(want);
    Grid<std::int64_t> j(n, std::vector<std::int64_t>(n));
    std::size_t at = 0;
    for (const auto& [value, size] : blocks) {
        for (std::int64_t k = 0; k < size; ++k, ++at) {
            j.at(at).at(at) = value;
            if (k > 0) {
                j.at(at - 1).at(at) = 1;
            }
        }
    }
    const Matrix a = hide(std::move(j), moves);
    const auto got = rational_jordan_form(a);
    const auto structure = jordan_structure(a);
    if (!got || !structure) {
        return std::format("refused {}", a.to_string());
    }
    const Rationals q;
    const auto jordan = lifted(q, entries(got->jordan));
    const auto verdict = similar(q, a, jordan, lifted(q, entries(got->transform)));
    if (!verdict) {
        return verdict;
    }
    if (*block_sizes(q, jordan) != want || structure->factors.size() != per_value.size()) {
        return std::format("wrong blocks for {}", a.to_string());
    }
    std::vector<std::int64_t> listed;
    for (const auto& factor : structure->factors) {
        listed.insert(listed.end(), factor.block_sizes.begin(), factor.block_sizes.end());
    }
    std::ranges::sort(listed);
    return holds(listed == want, "wrong structure");
}

// The companion matrix of (x^2 - d)^k for a non-square d: one block of size k per root.
auto quadratic(std::int64_t d, std::int64_t k, const std::vector<std::int64_t>& moves)
    -> fuzz::Verdict {
    std::vector<std::int64_t> p{1};  // (x^2 - d)^k, constant term first
    for (std::int64_t i = 0; i < k; ++i) {
        std::vector<std::int64_t> next(p.size() + 2);
        for (std::size_t t = 0; t < p.size(); ++t) {
            next.at(t) -= d * p.at(t);
            next.at(t + 2) += p.at(t);
        }
        p = std::move(next);
    }
    const auto n = static_cast<std::size_t>(2 * k);
    Grid<std::int64_t> c(n, std::vector<std::int64_t>(n));
    for (std::size_t i = 0; i < n; ++i) {
        if (i > 0) {
            c.at(i).at(i - 1) = 1;
        }
        c.at(i).at(n - 1) = -p.at(i);
    }
    const Matrix a = hide(std::move(c), moves);
    const auto big = jordan_form_bignum(a);
    const auto structure = jordan_structure(a);
    if (!big || !structure) {
        return std::format("refused {}", a.to_string());
    }
    if (structure->factors.size() != 1 ||
        structure->factors.front().block_sizes != std::vector<std::int64_t>{k}) {
        return "wrong structure";
    }
    const BigField field{big->field};
    const auto sizes = block_sizes(field, big->jordan);
    if (!sizes || *sizes != std::vector<std::int64_t>{k, k}) {
        return "wrong blocks";
    }
    return similar(field, a, big->jordan, big->transform);
}

auto rows_text(const auto& rows) -> std::string {
    std::string out;
    for (const auto& row : rows) {
        for (const auto& x : row) {
            out += x.to_string() + ",";
        }
        out += ";";
    }
    return out;
}

}  // namespace

auto main() -> int {
    // Small integer entries: the unoptimised build takes seconds on a degree-6 field.
    const auto matrices = fuzz::mixed(
        fuzz::square_matrices(3, fuzz::mapped(fuzz::integers(-3, 3), &Rational::from_int)),
        fuzz::matrices(1, 3, 1, 3, fuzz::small_rationals(3)), 0.1);
    const auto cap = fuzz::mixed(
        fuzz::integers(-1, 30),
        fuzz::one_of(std::vector<std::int64_t>{std::numeric_limits<std::int64_t>::min(),
                                               std::numeric_limits<std::int64_t>::max()}),
        0.05);
    const auto moves = fuzz::vectors_of(fuzz::integers(0, 97), 0, 5);
    const auto text = [](const auto& r) {
        return r.transform(
            [](const auto& f) { return rows_text(f.jordan) + rows_text(f.transform); });
    };
    return fuzz::Suite("fuzz: nimblecas.jordan", 50)
        .function("rational_jordan_form",
                  [](const Matrix& a) {
                      return rational_jordan_form(a).transform([](const RationalJordan& f) {
                          return f.jordan.to_string() + f.transform.to_string();
                      });
                  },
                  matrices)
        .function("jordan_form", [&](const Matrix& a) { return text(jordan_form(a)); }, matrices)
        .function("jordan_form",
                  [&](const Matrix& a, std::int64_t c) { return text(jordan_form(a, c)); },
                  matrices, cap)
        .function("jordan_form_bignum",
                  [&](const Matrix& a) { return text(jordan_form_bignum(a)); }, matrices)
        .function("jordan_form_bignum",
                  [&](const Matrix& a, std::int64_t c) { return text(jordan_form_bignum(a, c)); },
                  matrices, cap)
        .function("jordan_structure",
                  [](const Matrix& a) {
                      return jordan_structure(a).transform([](const JordanStructure& s) {
                          std::string out;
                          for (const auto& f : s.factors) {
                              out += f.factor.to_string() + std::format("{}", f.block_sizes);
                          }
                          return out;
                      });
                  },
                  matrices)
        .law("transforms", transforms, matrices)
        .law("planted", planted,
             fuzz::vectors_of(fuzz::mapped(fuzz::integers(0, 8),
                                           [](std::int64_t c) {
                                               return std::pair{c / 3 - 1, c % 3 + 1};
                                           }),
                              1, 4),
             moves)
        .law("quadratic", quadratic, fuzz::one_of(std::vector<std::int64_t>{-3, -1, 2, 5}),
             fuzz::integers(1, 2), moves)
        .run();
}
