// Integers of the complex numbers, quaternions and octonions, and products of sums of squares: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hypercomplex_integers;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.diophantine;
import nimblecas.integers;

namespace nimblecas {
namespace {

using Element = CayleyDickson<BigRational>;
using Coefficients = std::vector<BigRational>;
using Places = std::uint8_t;  // a set of places, bit i for e_i

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto half() -> BigRational { return BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(BigRational{}); }

// The sets of places at which the coefficients of an integer are halves of odd numbers.
struct Lattice {
    std::size_t steps = 0;
    std::vector<Places> halves;
};
auto lattice(IntegerRing ring) -> Result<Lattice> {
    constexpr auto places = [](std::initializer_list<int> list) {
        unsigned set = 0;
        for (const int i : list) {
            set |= 1U << i;
        }
        return static_cast<Places>(set);
    };
    switch (ring) {
        case IntegerRing::gaussian: return Lattice{1, {0}};
        case IntegerRing::lipschitz: return Lattice{2, {0}};
        case IntegerRing::hurwitz: return Lattice{2, {0, places({0, 1, 2, 3})}};
        case IntegerRing::gravesian: return Lattice{3, {0}};
        case IntegerRing::octavian: {
            Lattice out{3, {0, 0xFF}};
            for (const Places set : {places({0, 1, 2, 3}), places({0, 1, 4, 5}), places({0, 1, 6, 7}), places({0, 2, 4, 7}), places({0, 2, 5, 6}),
                                     places({0, 3, 4, 6}), places({0, 3, 5, 7})}) {
                out.halves.push_back(set);
                out.halves.push_back(static_cast<Places>(~set));
            }
            return out;
        }
    }
    return make_error<Lattice>(MathError::domain_error);
}
auto has_place(Places set, std::size_t i) -> bool { return (set >> i & 1U) != 0; }

// The lattice of the ring, for elements of its algebra only.
auto lattice_for(IntegerRing ring, std::initializer_list<std::reference_wrapper<const Element>> elements) -> Result<Lattice> {
    return lattice(ring).and_then([&](Lattice l) {
        const bool matching = std::ranges::all_of(elements, [&](const Element& x) { return x.algebra().steps() == l.steps && x.algebra().is_standard(); });
        return matching ? Result<Lattice>{std::move(l)} : make_error<Lattice>(MathError::domain_error);
    });
}

auto in_lattice(const Lattice& l, const Element& x) -> bool {
    unsigned odd = 0;
    for (const auto& [i, c] : x.coefficients() | std::views::enumerate) {
        const BigRational twice = c.add(c);
        if (!twice.is_integer()) {
            return false;
        }
        odd |= c.is_integer() ? 0U : 1U << static_cast<unsigned>(i);
    }
    return std::ranges::contains(l.halves, static_cast<Places>(odd));
}

auto element(std::size_t steps, Coefficients c) -> Result<Element> {
    return CayleyDicksonAlgebra::standard(steps).and_then([&](const CayleyDicksonAlgebra& a) { return Element::make(a, std::move(c)); });
}

// The whole number nearest to a, the larger one of two.
auto rounded(const BigRational& a) -> BigRational {
    const BigRational moved = a.add(half());
    return moved.numerator().divmod(moved.denominator()).transform([](const auto& parts) {
        const auto& [quotient, remainder] = parts;
        return BigRational::from_bigint(remainder.is_negative() ? quotient.subtract(BigInt::from_i64(1)) : quotient);
    }).value_or(BigRational{});  // the denominator is above 0
}

auto nearest(const Lattice& l, const Element& x) -> Result<Element> {
    std::optional<BigRational> least;
    Coefficients best;
    for (const Places set : l.halves) {
        Coefficients c;
        BigRational square;
        for (const auto& [i, v] : x.coefficients() | std::views::enumerate) {
            const BigRational offset = has_place(set, static_cast<std::size_t>(i)) ? half() : BigRational{};
            c.push_back(rounded(v.subtract(offset)).add(offset));
            const BigRational gap = v.subtract(c.back());
            square = square.add(gap.multiply(gap));
        }
        if (!least || square < *least) {
            least = square;
            best = std::move(c);
        }
    }
    return element(l.steps, std::move(best));
}

auto product(const Element& a, const Element& b, DivisorSide side) -> Result<Element> {  // of a quotient a and a divisor b
    return side == DivisorSide::right ? a.multiply(b) : b.multiply(a);
}

// q b with q nearest to the exact quotient: N(a - q b) = N(a b^-1 - q) N(b), as the algebras are alternative.
auto divided(const Lattice& l, const Element& a, const Element& b, DivisorSide side) -> Result<IntegerDivision> {
    return (side == DivisorSide::right ? a.divide_right(b) : a.divide_left(b))
        .and_then([&](const Element& exact) { return nearest(l, exact); })
        .and_then([&](const Element& q) {
            return product(q, b, side).and_then([&](const Element& qb) { return a.subtract(qb); }).transform([&](const Element& r) {
                return IntegerDivision{q, r};
            });
        });
}

// Euclid, for rings where the norm of a remainder is at most half of that of the divisor.
auto common_divisor(const Lattice& l, const Element& a, const Element& b, DivisorSide side) -> Result<Element> {
    return b.is_zero() ? Result<Element>{a}
                       : divided(l, a, b, side).and_then([&](const IntegerDivision& d) { return common_divisor(l, b, d.remainder, side); });
}

}  // namespace

auto is_integral(IntegerRing ring, const Element& x) -> Result<bool> {
    return lattice_for(ring, {x}).transform([&](const Lattice& l) { return in_lattice(l, x); });
}

auto integral_basis(IntegerRing ring) -> Result<std::vector<Element>> {
    return lattice(ring).and_then([](const Lattice& l) {
        // Triangular: the last place of a vector is one that no later vector has. A set of halves whose highest
        // place is free gives the vector of its halves, and a free place without one gives e_i.
        const std::size_t n = std::size_t{1} << l.steps;
        std::vector<Coefficients> rows;
        for (std::size_t place = n; place-- > 0;) {
            const auto leading = [&](Places set) { return static_cast<std::size_t>(std::bit_width(set)) == place + 1; };
            const auto found = std::ranges::find_if(l.halves, leading);
            Coefficients c(n);
            if (found == l.halves.end()) {
                c[place] = whole(1);
            } else {
                for (std::size_t i = 0; i < n; ++i) {
                    c[i] = has_place(*found, i) ? half() : BigRational{};
                }
            }
            rows.push_back(std::move(c));
        }
        return try_transform(rows | std::views::reverse, [&](const Coefficients& c) { return element(l.steps, c); });
    });
}

auto integers_of_norm(IntegerRing ring, std::int64_t n) -> Result<std::vector<Element>> {
    return lattice(ring).and_then([&](const Lattice& l) -> Result<std::vector<Element>> {
        constexpr std::array<std::int64_t, 4> kLimits{0, 10000, 200, 5};
        if (n < 0) {
            return std::vector<Element>{};
        }
        if (n > kLimits[l.steps]) {
            return make_error<std::vector<Element>>(MathError::not_implemented);
        }
        // Twice the coefficients: whole numbers with squares that add up to 4 n, odd at the places of a set.
        std::vector<std::vector<std::int64_t>> found;
        std::vector<std::int64_t> part;
        const std::size_t size = std::size_t{1} << l.steps;
        const std::function<void(Places, std::int64_t)> extend = [&](Places set, std::int64_t rest) {
            if (part.size() == size) {
                if (rest == 0) {
                    found.push_back(part);
                }
                return;
            }
            const std::int64_t odd = has_place(set, part.size()) ? 1 : 0;
            for (std::int64_t v = odd; v * v <= rest; v += 2) {
                for (const std::int64_t signed_value : v == 0 ? std::vector<std::int64_t>{0} : std::vector<std::int64_t>{-v, v}) {
                    part.push_back(signed_value);
                    extend(set, rest - v * v);
                    part.pop_back();
                }
            }
        };
        std::ranges::for_each(l.halves, [&](Places set) { extend(set, 4 * n); });
        std::ranges::sort(found);
        return try_transform(found, [&](const std::vector<std::int64_t>& twice) {
            Coefficients c;
            std::ranges::transform(twice, std::back_inserter(c), [](std::int64_t v) { return whole(v).multiply(half()); });
            return element(l.steps, std::move(c));
        });
    });
}

auto nearest_integer(IntegerRing ring, const Element& x) -> Result<Element> {
    return lattice_for(ring, {x}).and_then([&](const Lattice& l) { return nearest(l, x); });
}

auto divide_integers(IntegerRing ring, const Element& a, const Element& b, DivisorSide side) -> Result<IntegerDivision> {
    return lattice_for(ring, {a, b}).and_then([&](const Lattice& l) -> Result<IntegerDivision> {
        if (!in_lattice(l, a) || !in_lattice(l, b)) {
            return make_error<IntegerDivision>(MathError::domain_error);
        }
        return divided(l, a, b, side).and_then([&](const IntegerDivision& d) {
            return zip_results(d.remainder.norm_squared(), b.norm_squared()).and_then([&](const auto& norms) {
                return std::get<0>(norms) < std::get<1>(norms) ? Result<IntegerDivision>{d} : make_error<IntegerDivision>(MathError::domain_error);
            });
        });
    });
}

auto greatest_common_divisor(IntegerRing ring, const Element& a, const Element& b, DivisorSide side) -> Result<Element> {
    return lattice_for(ring, {a, b}).and_then([&](const Lattice& l) -> Result<Element> {
        if (!in_lattice(l, a) || !in_lattice(l, b)) {
            return make_error<Element>(MathError::domain_error);
        }
        if (ring != IntegerRing::gaussian && ring != IntegerRing::hurwitz) {
            return make_error<Element>(MathError::not_implemented);
        }
        return common_divisor(l, a, b, side);
    });
}

auto factor_hurwitz(const Element& x) -> Result<HurwitzFactors> {
    return zip_results(lattice_for(IntegerRing::hurwitz, {x}), x.norm_squared()).and_then([&](const auto& parts) -> Result<HurwitzFactors> {
        const auto& [l, norm] = parts;
        if (x.is_zero() || !in_lattice(l, x)) {
            return make_error<HurwitzFactors>(MathError::domain_error);
        }
        return integers::factor(norm.numerator()).and_then([&](const integers::Factorization& f) -> Result<HurwitzFactors> {
            if (!f.complete()) {
                return make_error<HurwitzFactors>(MathError::not_converged);
            }
            std::vector<BigInt> primes;
            for (const integers::PrimePower& p : f.primes) {
                primes.insert(primes.end(), p.exponent, p.prime);
            }
            // Take off a left factor of norm p. An x that p divides has every element of norm p as a left factor, as
            // p = f conj(f); for another x the ideals of x and p have the common left divisor f of norm p.
            return try_fold(primes, HurwitzFactors{{}, x}, [&](HurwitzFactors done, const BigInt& p) {
                const Element& rest = done.unit;
                const auto prime = Element::scalar(x.algebra(), BigRational::from_bigint(p));
                const auto quotient = prime.and_then([&](const Element& e) { return rest.divide_left(e); });
                const bool divides = quotient.transform([&](const Element& q) { return in_lattice(l, q); }).value_or(false);
                const auto factor = !divides ? prime.and_then([&](const Element& e) { return common_divisor(l, rest, e, DivisorSide::left); })
                                             : diophantine::sum_of_four_squares(p).and_then([&](const std::array<BigInt, 4>& s) {
                                                   Coefficients c;
                                                   std::ranges::transform(s, std::back_inserter(c), BigRational::from_bigint);
                                                   return element(l.steps, std::move(c));
                                               });
                return factor.and_then([&](const Element& e) {
                    return rest.divide_left(e).transform([&](const Element& next) {
                        done.primes.push_back(e);
                        return HurwitzFactors{std::move(done.primes), next};
                    });
                });
            });
        });
    });
}

// --- Products of sums of squares -----------------------------------------------------------------

auto is_square_formula(const std::vector<BigMatrix>& matrices) -> bool {
    if (matrices.empty() || matrices.front().rows() == 0) {
        return false;
    }
    const std::size_t n = matrices.front().rows();
    if (!std::ranges::all_of(matrices, [&](const BigMatrix& m) { return m.rows() == n && m.cols() == n; })) {
        return false;
    }
    // Entry (i, j) of A' B + B' A.
    const auto entry = [&](const BigMatrix& a, const BigMatrix& b, std::size_t i, std::size_t j) {
        BigRational sum;
        for (std::size_t k = 0; k < n; ++k) {
            sum = sum.add(a.at(k, i).multiply(b.at(k, j))).add(b.at(k, i).multiply(a.at(k, j)));
        }
        return sum;
    };
    for (std::size_t p = 0; p < matrices.size(); ++p) {
        for (std::size_t q = 0; q <= p; ++q) {
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j <= i; ++j) {
                    if (entry(matrices[p], matrices[q], i, j) != whole(p == q && i == j ? 2 : 0)) {
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

auto hurwitz_radon_number(std::int64_t n) -> Result<std::int64_t> {
    if (n < 1) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    const auto twos = std::int64_t{std::countr_zero(static_cast<std::uint64_t>(n))};
    return 8 * (twos / 4) + (std::int64_t{1} << (twos % 4));
}

auto has_square_identity(std::int64_t n) -> Result<bool> {
    return hurwitz_radon_number(n).transform([&](std::int64_t r) { return r == n; });
}

namespace {

// Small whole matrices by rows.
class SignMatrix {
public:
    SignMatrix(std::size_t rows, std::size_t cols) : cols_(cols), entries_(rows * cols) {}
    [[nodiscard]] auto rows() const -> std::size_t { return entries_.size() / cols_; }
    [[nodiscard]] auto cols() const -> std::size_t { return cols_; }
    [[nodiscard]] auto row(std::size_t i) const -> std::span<const int> { return std::span{entries_}.subspan(i * cols_, cols_); }
    [[nodiscard]] auto at(std::size_t i, std::size_t j) const -> int { return row(i)[j]; }
    auto set(std::size_t i, std::size_t j, int value) -> void { std::span{entries_}.subspan(i * cols_, cols_)[j] = value; }

private:
    std::size_t cols_;
    std::vector<int> entries_;
};

auto identity(std::size_t n) -> SignMatrix {
    SignMatrix m(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        m.set(i, i, 1);
    }
    return m;
}
auto times(const SignMatrix& a, const SignMatrix& b) -> SignMatrix {
    SignMatrix out(a.rows(), b.cols());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < b.cols(); ++j) {
            int sum = 0;
            for (std::size_t k = 0; k < a.cols(); ++k) {
                sum += a.at(i, k) * b.at(k, j);
            }
            out.set(i, j, sum);
        }
    }
    return out;
}
auto kronecker(const SignMatrix& a, const SignMatrix& b) -> SignMatrix {
    SignMatrix out(a.rows() * b.rows(), a.cols() * b.cols());
    for (std::size_t i = 0; i < out.rows(); ++i) {
        for (std::size_t j = 0; j < out.cols(); ++j) {
            out.set(i, j, a.at(i / b.rows(), j / b.cols()) * b.at(i % b.rows(), j % b.cols()));
        }
    }
    return out;
}

// The matrices of y -> e_i y for i = 0 .. 2^steps - 1.
auto left_multiplications(std::size_t steps) -> Result<std::vector<SignMatrix>> {
    return CayleyDicksonAlgebra::standard(steps).and_then([](const CayleyDicksonAlgebra& a) { return a.multiplication_table(); }).transform([](const auto& table) {
        std::vector<SignMatrix> out;
        for (const auto& row : table) {
            SignMatrix m(row.size(), row.size());
            for (const auto& [j, p] : row | std::views::enumerate) {
                m.set(p.index, static_cast<std::size_t>(j), p.factor.sign());
            }
            out.push_back(std::move(m));
        }
        return out;
    });
}

// rho(n) - 1 skew matrices of order n with entries 0, 1, -1 that anticommute and have the square -1. For n = 16 m: the 8
// matrices E = (0, -L'; L, 0) of order 16 for L = the products by the units of the octonions, and W = their product, for which
// W^2 = 1 and W E = -E W; then E x 1 and W x (a family of order m).
auto skew_family(std::size_t n) -> Result<std::vector<SignMatrix>> {
    if (n % 16 != 0) {
        const auto twos = static_cast<std::size_t>(std::countr_zero(n));
        return left_multiplications(twos).transform([&](const std::vector<SignMatrix>& units) {
            std::vector<SignMatrix> out;
            for (const SignMatrix& u : units | std::views::drop(1)) {
                out.push_back(kronecker(identity(n >> twos), u));
            }
            return out;
        });
    }
    const std::size_t m = n / 16;
    return zip_results(left_multiplications(3), skew_family(m)).transform([&](const auto& parts) {
        const auto& [units, small] = parts;
        std::vector<SignMatrix> out;
        SignMatrix all = identity(16);
        for (const SignMatrix& u : units) {
            SignMatrix e(16, 16);
            for (std::size_t i = 0; i < 8; ++i) {
                for (std::size_t j = 0; j < 8; ++j) {
                    e.set(8 + i, j, u.at(i, j));
                    e.set(j, 8 + i, -u.at(i, j));
                }
            }
            all = times(all, e);
            out.push_back(kronecker(e, identity(m)));
        }
        for (const SignMatrix& s : small) {
            out.push_back(kronecker(all, s));
        }
        return out;
    });
}

}  // namespace

auto square_formula(std::int64_t n) -> Result<std::vector<BigMatrix>> {
    if (n < 1) {
        return make_error<std::vector<BigMatrix>>(MathError::domain_error);
    }
    if (n > 128) {
        return make_error<std::vector<BigMatrix>>(MathError::not_implemented);
    }
    const auto size = static_cast<std::size_t>(n);
    return skew_family(size).and_then([&](std::vector<SignMatrix> family) {
        family.insert(family.begin(), identity(size));
        return try_transform(family, [&](const SignMatrix& m) {
            std::vector<Coefficients> rows(size);
            for (std::size_t i = 0; i < size; ++i) {
                std::ranges::transform(m.row(i), std::back_inserter(rows[i]), [](int v) { return whole(v); });
            }
            return BigMatrix::from_rows(std::move(rows));
        });
    });
}

auto apply_square_formula(const std::vector<BigMatrix>& matrices, const Coefficients& x, const Coefficients& y) -> Result<Coefficients> {
    const std::size_t n = y.size();
    if (matrices.empty() || matrices.size() != x.size() || !std::ranges::all_of(matrices, [&](const BigMatrix& m) { return m.rows() == n && m.cols() == n; })) {
        return make_error<Coefficients>(MathError::domain_error);
    }
    Coefficients z(n);
    for (std::size_t k = 0; k < x.size(); ++k) {
        for (std::size_t i = 0; i < n; ++i) {
            BigRational sum;
            for (std::size_t j = 0; j < n; ++j) {
                sum = sum.add(matrices[k].at(i, j).multiply(y[j]));
            }
            z[i] = z[i].add(x[k].multiply(sum));
        }
    }
    return z;
}

}  // namespace nimblecas
