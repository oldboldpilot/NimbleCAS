// NimbleCAS finitely generated abelian groups and finitely generated Q[x]-modules.
// @author Olumuyiwa Oluwasanmi

module nimblecas.abelian_group;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.bigfactor;
import nimblecas.homology;
import nimblecas.integers;

namespace nimblecas::abelian {
namespace {

auto one() -> BigInt { return BigInt::from_u64(1); }

// x m for a row vector x and a matrix given by its rows.
auto row_times(const Vector& x, const std::vector<Vector>& m, std::size_t cols) -> Vector {
    Vector r(cols);
    for (auto&& [c, row] : std::views::zip(x, m)) {
        if (c.is_zero()) {
            continue;
        }
        for (auto&& [out, entry] : std::views::zip(r, row)) {
            out = out.add(c.multiply(entry));
        }
    }
    return r;
}

// Every divisor in this file is an invariant factor, a gcd with one, or a monic or nonzero pivot,
// so the value() of those divisions always holds.

auto smith(const std::vector<Vector>& rows, std::size_t cols) -> Result<topology::SmithForm> {
    return topology::smith_normal_form(
        topology::IntMatrix{.rows = rows.size(), .cols = cols, .data = rows});
}

// A basis of { z : z m = 0 }: the rows of u beyond the rank.
auto left_kernel(const std::vector<Vector>& m, std::size_t cols) -> Result<std::vector<Vector>> {
    return smith(m, cols).transform([](const topology::SmithForm& form) {
        return std::vector<Vector>(form.u.data.begin() + static_cast<std::ptrdiff_t>(form.rank),
                                   form.u.data.end());
    });
}

auto lengths_are(const std::vector<Vector>& rows, std::size_t n) -> bool {
    return std::ranges::all_of(rows, [n](const Vector& r) { return r.size() == n; });
}

// The first `count` entries of each vector.
auto heads(const std::vector<Vector>& rows, std::size_t count) -> std::vector<Vector> {
    std::vector<Vector> out;
    for (const Vector& r : rows) {
        out.emplace_back(r.begin(), r.begin() + static_cast<std::ptrdiff_t>(count));
    }
    return out;
}

auto stacked(std::vector<Vector> a, const std::vector<Vector>& b) -> std::vector<Vector> {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

}  // namespace

// ---- AbelianGroup -----------------------------------------------------------------------------

auto AbelianGroup::from_relations(std::size_t generators, std::vector<Vector> relations)
    -> Result<AbelianGroup> {
    if (generators > kMaxGenerators || relations.size() > kMaxRelations) {
        return make_error<AbelianGroup>(MathError::not_implemented);
    }
    if (!lengths_are(relations, generators)) {
        return make_error<AbelianGroup>(MathError::domain_error);
    }
    return smith(relations, generators).transform([&](const topology::SmithForm& form) {
        AbelianGroup g;
        g.generators_ = generators;
        g.relations_ = std::move(relations);
        for (const BigInt& d : form.invariant_factors) {
            if (d == one()) {
                ++g.units_;
            } else {
                g.torsion_.push_back(d);
            }
        }
        g.rank_ = generators - form.rank;
        g.v_ = form.v.data;
        g.v_inverse_ = form.v_inverse.data;
        return g;
    });
}

auto AbelianGroup::from_orders(const std::vector<BigInt>& orders, std::size_t rank)
    -> Result<AbelianGroup> {
    if (orders.size() > kMaxGenerators || rank > kMaxGenerators - orders.size()) {
        return make_error<AbelianGroup>(MathError::not_implemented);
    }
    const std::size_t n = orders.size() + rank;
    std::vector<Vector> relations;
    std::size_t i = 0;
    for (const BigInt& d : orders) {
        if (d < one()) {
            return make_error<AbelianGroup>(MathError::domain_error);
        }
        Vector row(n);
        row[i++] = d;
        relations.push_back(std::move(row));
    }
    return from_relations(n, std::move(relations));
}

auto AbelianGroup::order() const -> Result<BigInt> {
    if (rank_ != 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    BigInt r = one();
    for (const BigInt& d : torsion_) {
        r = r.multiply(d);
    }
    return r;
}

auto AbelianGroup::exponent() const -> Result<BigInt> {
    if (rank_ != 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return torsion_.empty() ? one() : torsion_.back();
}

namespace {

// The prime powers of d >= 2.
auto prime_powers(const BigInt& d) -> Result<std::vector<BigInt>> {
    return integers::factor(d).and_then(
        [](const integers::Factorization& f) -> Result<std::vector<BigInt>> {
            if (!f.complete() ||
                !std::ranges::all_of(f.primes, &integers::PrimePower::proved)) {
                return make_error<std::vector<BigInt>>(MathError::not_converged);
            }
            return std::ranges::to<std::vector<BigInt>>(
                f.primes | std::views::transform([](const integers::PrimePower& power) {
                    return power.prime.pow(power.exponent);
                }));
        });
}

}  // namespace

auto AbelianGroup::elementary_divisors() const -> Result<std::vector<BigInt>> {
    Result<std::vector<BigInt>> out{std::vector<BigInt>{}};
    for (const BigInt& d : torsion_) {
        out = std::move(out).and_then([&](std::vector<BigInt> all) {
            return prime_powers(d).transform([&](const std::vector<BigInt>& more) {
                all.insert(all.end(), more.begin(), more.end());
                return std::move(all);
            });
        });
    }
    return out.transform([](std::vector<BigInt> all) {
        std::ranges::sort(all);
        return all;
    });
}

auto AbelianGroup::is_isomorphic_to(const AbelianGroup& other) const -> bool {
    return rank_ == other.rank_ && torsion_ == other.torsion_;
}

auto AbelianGroup::to_string() const -> std::string {
    std::string out;
    const auto append = [&](const std::string& term) {
        out += out.empty() ? term : " + " + term;
    };
    for (const BigInt& d : torsion_) {
        append("Z/" + d.to_string());
    }
    if (rank_ == 1) {
        append("Z");
    } else if (rank_ > 1) {
        append(std::format("Z^{}", rank_));
    }
    return out.empty() ? "0" : out;
}

auto AbelianGroup::coordinates(const Vector& x) const -> Result<Vector> {
    if (x.size() != generators_) {
        return make_error<Vector>(MathError::domain_error);
    }
    const Vector y = row_times(x, v_, generators_);
    Vector out(y.begin() + static_cast<std::ptrdiff_t>(units_), y.end());
    for (auto&& [c, d] : std::views::zip(out, torsion_)) {
        c = c.mod(d).value();
        if (c.is_negative()) {
            c = c.add(d);
        }
    }
    return out;
}

auto AbelianGroup::element(const Vector& coordinates) const -> Result<Vector> {
    if (coordinates.size() != torsion_.size() + rank_) {
        return make_error<Vector>(MathError::domain_error);
    }
    Vector y(units_);
    y.insert(y.end(), coordinates.begin(), coordinates.end());
    return row_times(y, v_inverse_, generators_);
}

auto AbelianGroup::is_zero(const Vector& x) const -> Result<bool> {
    return coordinates(x).transform([](const Vector& y) {
        return std::ranges::all_of(y, [](const BigInt& c) { return c.is_zero(); });
    });
}

auto AbelianGroup::equal(const Vector& x, const Vector& y) const -> Result<bool> {
    return coordinates(x).and_then([&](const Vector& a) {
        return coordinates(y).transform([&](const Vector& b) { return a == b; });
    });
}

auto AbelianGroup::element_order(const Vector& x) const -> Result<std::optional<BigInt>> {
    return coordinates(x).transform([this](const Vector& y) -> std::optional<BigInt> {
        if (std::ranges::any_of(y | std::views::drop(torsion_.size()),
                                [](const BigInt& c) { return !c.is_zero(); })) {
            return std::nullopt;
        }
        BigInt order = one();
        for (auto&& [c, d] : std::views::zip(y, torsion_)) {
            const BigInt part = d.divide(BigInt::gcd(c, d)).value();
            order = order.multiply(part).divide(BigInt::gcd(order, part)).value();
        }
        return order;
    });
}

auto AbelianGroup::quotient(const std::vector<Vector>& elements) const -> Result<AbelianGroup> {
    if (!lengths_are(elements, generators_)) {
        return make_error<AbelianGroup>(MathError::domain_error);
    }
    return from_relations(generators_, stacked(relations_, elements));
}

auto AbelianGroup::subgroup(const std::vector<Vector>& elements) const -> Result<AbelianGroup> {
    if (!lengths_are(elements, generators_)) {
        return make_error<AbelianGroup>(MathError::domain_error);
    }
    if (elements.size() > kMaxGenerators) {
        return make_error<AbelianGroup>(MathError::not_implemented);
    }
    // c combines the elements to 0 in the group when c S + e R = 0 for some e.
    return left_kernel(stacked(elements, relations_), generators_)
        .and_then([&](const std::vector<Vector>& kernel) {
            return from_relations(elements.size(), heads(kernel, elements.size()));
        });
}

auto direct_sum(const AbelianGroup& g, const AbelianGroup& h) -> Result<AbelianGroup> {
    const std::size_t n = g.generators() + h.generators();
    if (n > kMaxGenerators) {
        return make_error<AbelianGroup>(MathError::not_implemented);
    }
    std::vector<Vector> relations;
    for (Vector row : g.relations()) {
        row.resize(n);
        relations.push_back(std::move(row));
    }
    for (const Vector& theirs : h.relations()) {
        Vector row(g.generators());
        row.insert(row.end(), theirs.begin(), theirs.end());
        relations.push_back(std::move(row));
    }
    return AbelianGroup::from_relations(n, std::move(relations));
}

// ---- Homomorphism -----------------------------------------------------------------------------

auto Homomorphism::make(AbelianGroup source, AbelianGroup target, std::vector<Vector> images)
    -> Result<Homomorphism> {
    if (images.size() != source.generators() || !lengths_are(images, target.generators())) {
        return make_error<Homomorphism>(MathError::domain_error);
    }
    Result<void> respected{};
    for (const Vector& relation : source.relations()) {
        respected = std::move(respected).and_then([&] {
            return target.is_zero(row_times(relation, images, target.generators()))
                .and_then([](bool zero) -> Result<void> {
                    if (!zero) {
                        return std::unexpected(MathError::domain_error);
                    }
                    return {};
                });
        });
    }
    return respected.transform([&] {
        return Homomorphism{std::move(source), std::move(target), std::move(images)};
    });
}

auto Homomorphism::apply(const Vector& x) const -> Result<Vector> {
    if (x.size() != source_.generators()) {
        return make_error<Vector>(MathError::domain_error);
    }
    return row_times(x, images_, target_.generators());
}

auto Homomorphism::preimage(const Vector& y) const -> Result<std::optional<Vector>> {
    if (y.size() != target_.generators()) {
        return make_error<std::optional<Vector>>(MathError::domain_error);
    }
    // Solve c m = y for m the images over the relations of the target: with u m v = d, this is
    // z d = y v and c = z u.
    const auto m = stacked(images_, target_.relations());
    return smith(m, target_.generators())
        .transform([&](const topology::SmithForm& form) -> std::optional<Vector> {
            const Vector right = row_times(y, form.v.data, target_.generators());
            Vector z(m.size());
            auto value = right.begin();
            auto solution = z.begin();
            for (const BigInt& d : form.invariant_factors) {
                const auto [q, r] = value->divmod(d).value();
                if (!r.is_zero()) {
                    return std::nullopt;
                }
                *solution = q;
                ++value;
                ++solution;
            }
            if (std::ranges::any_of(value, right.end(),
                                    [](const BigInt& c) { return !c.is_zero(); })) {
                return std::nullopt;
            }
            Vector c = row_times(z, form.u.data, m.size());
            c.resize(source_.generators());
            return c;
        });
}

auto Homomorphism::kernel_generators() const -> Result<std::vector<Vector>> {
    return left_kernel(stacked(images_, target_.relations()), target_.generators())
        .transform([this](const std::vector<Vector>& kernel) {
            return heads(kernel, source_.generators());
        });
}

auto Homomorphism::kernel() const -> Result<AbelianGroup> {
    return kernel_generators().and_then(
        [this](const std::vector<Vector>& g) { return source_.subgroup(g); });
}
auto Homomorphism::image() const -> Result<AbelianGroup> { return target_.subgroup(images_); }
auto Homomorphism::cokernel() const -> Result<AbelianGroup> { return target_.quotient(images_); }

auto Homomorphism::is_injective() const -> Result<bool> {
    return kernel().transform([](const AbelianGroup& g) { return g.is_trivial(); });
}
auto Homomorphism::is_surjective() const -> Result<bool> {
    return cokernel().transform([](const AbelianGroup& g) { return g.is_trivial(); });
}
auto Homomorphism::is_isomorphism() const -> Result<bool> {
    return is_injective().and_then([this](bool injective) {
        return is_surjective().transform(
            [injective](bool surjective) { return injective && surjective; });
    });
}

// ---- Modules over Q[x] ------------------------------------------------------------------------

namespace {

using PolyRows = std::vector<std::vector<BigRationalPoly>>;

// row(target) -= factor * row(source)
auto subtract_row(PolyRows& m, std::size_t target, std::size_t source,
                  const BigRationalPoly& factor) -> void {
    for (auto&& [a, b] : std::views::zip(m[target], m[source])) {
        a = a.subtract(factor.multiply(b));
    }
}
auto subtract_column(PolyRows& m, std::size_t target, std::size_t source,
                     const BigRationalPoly& factor) -> void {
    for (auto& row : m) {
        row[target] = row[target].subtract(factor.multiply(row[source]));
    }
}

// Moves the nonzero entry of least degree of the block from (t, t) to (t, t); false when the block
// is zero.
auto bring_pivot(PolyRows& m, std::size_t t) -> bool {
    std::optional<std::pair<std::size_t, std::size_t>> best;
    for (std::size_t i = t; i < m.size(); ++i) {
        for (std::size_t j = t; j < m[i].size(); ++j) {
            if (!m[i][j].is_zero() &&
                (!best || m[i][j].degree() < m[best->first][best->second].degree())) {
                best = {i, j};
            }
        }
    }
    if (!best) {
        return false;
    }
    std::swap(m[t], m[best->first]);
    for (auto& row : m) {
        std::swap(row[t], row[best->second]);
    }
    return true;
}

// The nonzero diagonal of the Smith form over Q[x], monic.
auto smith_diagonal(PolyRows m, std::size_t columns) -> std::vector<BigRationalPoly> {
    std::vector<BigRationalPoly> diagonal;
    for (std::size_t t = 0; t < std::min(m.size(), columns); ++t) {
        while (true) {
            if (!bring_pivot(m, t)) {
                return diagonal;
            }
            // A monic pivot keeps the coefficients from growing.
            const BigRational scale = m[t][t].leading_coefficient().reciprocal().value();
            for (auto& entry : m[t]) {
                entry = entry.scale(scale);
            }
            bool clean = true;
            for (std::size_t i = t + 1; i < m.size(); ++i) {
                subtract_row(m, i, t, m[i][t].divide(m[t][t]).value().quotient);
                clean = clean && m[i][t].is_zero();
            }
            for (std::size_t j = t + 1; j < columns; ++j) {
                subtract_column(m, j, t, m[t][j].divide(m[t][t]).value().quotient);
                clean = clean && m[t][j].is_zero();
            }
            if (!clean) {
                continue;  // a remainder of smaller degree is the next pivot
            }
            // The pivot must divide the rest; if not, bring an offender into its row.
            std::optional<std::size_t> offender;
            for (std::size_t i = t + 1; i < m.size() && !offender; ++i) {
                if (std::ranges::any_of(m[i] | std::views::drop(t + 1), [&](const auto& entry) {
                        return !entry.divide(m[t][t]).value().remainder.is_zero();
                    })) {
                    offender = i;
                }
            }
            if (!offender) {
                break;
            }
            subtract_row(m, t, *offender, BigRationalPoly::constant(BigRational::from_int(-1)));
        }
        diagonal.push_back(m[t][t]);
    }
    return diagonal;
}

}  // namespace

auto PolynomialModule::from_relations(std::size_t generators,
                                      const std::vector<std::vector<BigRationalPoly>>& relations)
    -> Result<PolynomialModule> {
    if (generators > kMaxModuleSize || relations.size() > kMaxModuleSize) {
        return make_error<PolynomialModule>(MathError::not_implemented);
    }
    for (const auto& row : relations) {
        if (row.size() != generators) {
            return make_error<PolynomialModule>(MathError::domain_error);
        }
        if (std::ranges::any_of(row, [](const BigRationalPoly& p) {
                return p.degree() > static_cast<std::int64_t>(kMaxModuleDegree);
            })) {
            return make_error<PolynomialModule>(MathError::not_implemented);
        }
    }
    const auto diagonal = smith_diagonal(relations, generators);
    PolynomialModule module;
    module.rank_ = generators - diagonal.size();
    for (const auto& d : diagonal) {
        if (d.degree() > 0) {
            module.factors_.push_back(d);
        }
    }
    return module;
}

auto PolynomialModule::from_matrix(const BigMatrix& a) -> Result<PolynomialModule> {
    if (!a.is_square()) {
        return make_error<PolynomialModule>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    if (n > kMaxModuleSize) {
        return make_error<PolynomialModule>(MathError::not_implemented);
    }
    PolyRows rows;
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<BigRationalPoly> row;
        for (std::size_t j = 0; j < n; ++j) {
            std::vector<BigRational> c{a.at(i, j).negate()};
            if (i == j) {
                c.push_back(BigRational::from_int(1));
            }
            row.push_back(BigRationalPoly::from_coeffs(std::move(c)));
        }
        rows.push_back(std::move(row));
    }
    return from_relations(n, rows);
}

auto PolynomialModule::dimension() const -> Result<std::size_t> {
    if (rank_ != 0) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    std::size_t total = 0;
    for (const auto& f : factors_) {
        total += static_cast<std::size_t>(f.degree());
    }
    return total;
}

auto PolynomialModule::annihilator() const -> BigRationalPoly {
    if (rank_ != 0) {
        return BigRationalPoly::zero();
    }
    return factors_.empty() ? BigRationalPoly::constant(BigRational::from_int(1))
                            : factors_.back();
}

namespace {

auto divisors_of(const BigRationalPoly& f) -> Result<std::vector<ElementaryDivisor>> {
    return factor_over_Q(f).transform([](const auto& parts) {
        std::vector<ElementaryDivisor> out;
        for (const auto& [prime, multiplicity] : parts) {
            // An irreducible factor is not 0, so it has a monic form.
            out.push_back({prime.monic().value(), static_cast<std::size_t>(multiplicity)});
        }
        return out;
    });
}

// By degree, then by the coefficients from the top, then by exponent.
auto divisor_less(const ElementaryDivisor& a, const ElementaryDivisor& b) -> bool {
    if (a.prime.degree() != b.prime.degree()) {
        return a.prime.degree() < b.prime.degree();
    }
    const auto x = a.prime.coefficients();
    const auto y = b.prime.coefficients();
    for (auto&& [u, v] : std::views::zip(x | std::views::reverse, y | std::views::reverse)) {
        if (u != v) {
            return u < v;
        }
    }
    return a.exponent < b.exponent;
}

}  // namespace

auto PolynomialModule::elementary_divisors() const -> Result<std::vector<ElementaryDivisor>> {
    Result<std::vector<ElementaryDivisor>> out{std::vector<ElementaryDivisor>{}};
    for (const auto& f : factors_) {
        out = std::move(out).and_then([&](std::vector<ElementaryDivisor> all) {
            return divisors_of(f).transform([&](const std::vector<ElementaryDivisor>& more) {
                all.insert(all.end(), more.begin(), more.end());
                return std::move(all);
            });
        });
    }
    return out.transform([](std::vector<ElementaryDivisor> all) {
        std::ranges::sort(all, divisor_less);
        return all;
    });
}

auto PolynomialModule::is_isomorphic_to(const PolynomialModule& other) const -> bool {
    return rank_ == other.rank_ &&
           std::ranges::equal(factors_, other.factors_,
                              [](const auto& a, const auto& b) { return a.is_equal(b); });
}

auto rational_canonical(const BigMatrix& a) -> Result<BigMatrix> {
    return PolynomialModule::from_matrix(a).and_then(
        [&a](const PolynomialModule& module) -> Result<BigMatrix> {
            const std::size_t n = a.rows();
            if (n == 0) {
                return a;
            }
            std::vector<std::vector<BigRational>> rows(n, std::vector<BigRational>(n));
            std::size_t start = 0;
            for (const auto& f : module.invariant_factors()) {
                const auto d = static_cast<std::size_t>(f.degree());
                const std::size_t last = start + d - 1;
                for (std::size_t k = 0; k < d; ++k) {
                    const std::size_t row = start + k;
                    if (k > 0) {
                        const std::size_t before = row - 1;
                        rows[row][before] = BigRational::from_int(1);
                    }
                    rows[row][last] = f.coefficient(k).negate();
                }
                start += d;
            }
            return BigMatrix::from_rows(std::move(rows));
        });
}

auto are_similar(const BigMatrix& a, const BigMatrix& b) -> Result<bool> {
    return PolynomialModule::from_matrix(a).and_then([&](const PolynomialModule& x) {
        return PolynomialModule::from_matrix(b).transform([&](const PolynomialModule& y) {
            return a.rows() == b.rows() && x.is_isomorphic_to(y);
        });
    });
}

}  // namespace nimblecas::abelian
