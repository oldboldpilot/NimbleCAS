// Gamma matrices, spinors, traces and Fierz identities: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.gamma_matrices;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_algebra.symbolic;
import nimblecas.cmatrix;
import nimblecas.complex;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.hypercomplex_products;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;

namespace nimblecas {
namespace {

using Element = CliffordElement<BigRational>;

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// i^power.
auto phase_number(int power) -> Complex {
    const auto unit = [](std::int64_t re, std::int64_t im) { return Complex::make(Rational::from_int(re), Rational::from_int(im)); };
    switch (power & 3) {
        case 0: return unit(1, 0);
        case 1: return unit(0, 1);
        case 2: return unit(-1, 0);
        default: return unit(0, -1);
    }
}

// A matrix with one entry, a power of i, in each row and column: in column j the entry i^phase[j] in the row row[j].
struct PhaseMatrix {
    std::vector<std::uint32_t> row;
    std::vector<int> phase;

    [[nodiscard]] auto order() const -> std::size_t { return row.size(); }
    [[nodiscard]] auto operator==(const PhaseMatrix&) const -> bool = default;
};
auto identity(std::size_t n) -> PhaseMatrix {
    PhaseMatrix m{std::vector<std::uint32_t>(n), std::vector<int>(n)};
    std::ranges::iota(m.row, 0U);
    return m;
}
auto pauli(int k) -> PhaseMatrix {
    switch (k) {
        case 1: return {{1, 0}, {0, 0}};
        case 2: return {{1, 0}, {1, 3}};  // ((0, -i), (i, 0))
        case 3: return {{0, 1}, {0, 2}};
        default: return identity(2);
    }
}
auto times(const PhaseMatrix& a, const PhaseMatrix& b) -> PhaseMatrix {
    PhaseMatrix out;
    for (std::size_t j = 0; j < b.order(); ++j) {
        out.row.push_back(a.row[b.row[j]]);
        out.phase.push_back((a.phase[b.row[j]] + b.phase[j]) & 3);
    }
    return out;
}
auto kronecker(const PhaseMatrix& a, const PhaseMatrix& b) -> PhaseMatrix {
    PhaseMatrix out;
    for (std::size_t i = 0; i < a.order(); ++i) {
        for (std::size_t j = 0; j < b.order(); ++j) {
            out.row.push_back(a.row[i] * static_cast<std::uint32_t>(b.order()) + b.row[j]);
            out.phase.push_back((a.phase[i] + b.phase[j]) & 3);
        }
    }
    return out;
}
auto turned(PhaseMatrix m, int power) -> PhaseMatrix {
    std::ranges::for_each(m.phase, [&](int& p) { p = (p + power) & 3; });
    return m;
}
auto conjugate(PhaseMatrix m) -> PhaseMatrix {
    std::ranges::for_each(m.phase, [](int& p) { p = -p & 3; });
    return m;
}
auto transpose(const PhaseMatrix& m) -> PhaseMatrix {
    PhaseMatrix out = identity(m.order());
    for (std::size_t j = 0; j < m.order(); ++j) {
        out.row[m.row[j]] = static_cast<std::uint32_t>(j);
        out.phase[m.row[j]] = m.phase[j];
    }
    return out;
}
auto inverse(const PhaseMatrix& m) -> PhaseMatrix { return conjugate(transpose(m)); }

auto dense(const PhaseMatrix& m) -> Result<ComplexMatrix> {
    std::vector<std::vector<Complex>> rows(m.order(), std::vector<Complex>(m.order()));
    for (std::size_t j = 0; j < m.order(); ++j) {
        rows[m.row[j]][j] = phase_number(m.phase[j]);
    }
    return ComplexMatrix::from_rows(std::move(rows));
}

auto valid(Signature s) -> bool {
    return s.r == 0 && s.p <= kMaxGammaDimension && s.q <= kMaxGammaDimension && s.p + s.q >= 1 && s.p + s.q <= kMaxGammaDimension;
}

// gamma_a, a = 1 .. n.
auto gamma_of(Signature s, std::size_t a) -> PhaseMatrix {
    const std::size_t factors = (s.p + s.q) / 2;
    PhaseMatrix out = identity(1);
    // The last matrix of an odd dimension is s3 x s3 x .. without another factor.
    for (std::size_t k = 0; k < factors; ++k) {
        const std::size_t place = (a - 1) / 2;
        out = kronecker(out, pauli(k < place ? 3 : (k > place ? 0 : (a % 2 == 1 ? 1 : 2))));
    }
    return a > s.p ? turned(std::move(out), 1) : out;
}
// The product of the gamma_a for the bits a - 1 of the mask, in increasing order.
auto blade_of(Signature s, std::size_t mask) -> PhaseMatrix {
    PhaseMatrix out = identity(std::size_t{1} << (s.p + s.q) / 2);
    for (std::size_t a = 1; a <= s.p + s.q; ++a) {
        if ((mask >> (a - 1) & 1) != 0) {
            out = times(out, gamma_of(s, a));
        }
    }
    return out;
}

auto chirality_of(Signature s) -> PhaseMatrix {
    const std::size_t n = s.p + s.q;
    return turned(blade_of(s, (std::size_t{1} << n) - 1), 3 * static_cast<int>(n / 2 + s.q));
}
auto adjoint_of(Signature s) -> PhaseMatrix { return blade_of(s, ((std::size_t{1} << s.q) - 1) << s.p); }

struct Conjugation {
    PhaseMatrix matrix;
    int epsilon = 0;
};
// C = s2 x s1 x s2 .. for eta = 1 and s1 x s2 x s1 .. for eta = -1, where it does what it should.
auto charge_conjugation_of(Signature s, int eta) -> std::optional<Conjugation> {
    if (eta != 1 && eta != -1) {
        return std::nullopt;
    }
    const std::size_t n = s.p + s.q;
    PhaseMatrix c = identity(1);
    for (std::size_t k = 0; k < n / 2; ++k) {
        c = kronecker(c, pauli((k % 2 == 0) == (eta == 1) ? 2 : 1));
    }
    for (std::size_t a = 1; a <= n; ++a) {
        const PhaseMatrix g = gamma_of(s, a);
        if (transpose(g) != turned(times(times(c, g), inverse(c)), eta == 1 ? 2 : 0)) {
            return std::nullopt;
        }
    }
    return Conjugation{c, transpose(c) == c ? -1 : 1};
}
// B' = C A^-1.
auto conjugation_of(Signature s, int eta) -> std::optional<PhaseMatrix> {
    return charge_conjugation_of(s, eta).transform([&](const Conjugation& c) { return transpose(times(c.matrix, inverse(adjoint_of(s)))); });
}

auto to_int64(const BigRational& a) -> Result<Rational> {
    const auto n = a.numerator().to_i64();
    const auto d = a.denominator().to_i64();
    return n && d ? Rational::make(*n, *d) : make_error<Rational>(MathError::overflow);
}
auto to_big(const Rational& a) -> Result<BigRational> { return BigRational::make(BigInt::from_i64(a.numerator()), BigInt::from_i64(a.denominator())); }

// The product of the gammas with these indices, as a power of i times the blade of a mask.
struct Reduced {
    std::size_t mask = 0;
    bool negative = false;
};
auto reduced(Signature s, std::span<const std::size_t> indices) -> Result<Reduced> {
    if (!valid(s)) {
        return make_error<Reduced>(MathError::domain_error);
    }
    return try_fold(indices, Reduced{}, [&](Reduced r, std::size_t a) -> Result<Reduced> {
        if (a < 1 || a > s.p + s.q) {
            return make_error<Reduced>(MathError::domain_error);
        }
        const std::size_t bit = std::size_t{1} << (a - 1);
        // gamma_a passes the ones above it, and meets itself with its square.
        r.negative ^= odd_blade_order(static_cast<std::uint32_t>(r.mask), static_cast<std::uint32_t>(bit));
        r.negative ^= (r.mask & bit) != 0 && a > s.p;
        r.mask ^= bit;
        return r;
    });
}
auto trace_of(const PhaseMatrix& m) -> Result<Complex> {
    return try_fold(std::views::iota(std::size_t{0}, m.order()), Complex{}, [&](const Complex& sum, std::size_t j) {
        return m.row[j] == j ? sum.add(phase_number(m.phase[j])) : Result<Complex>{sum};
    });
}

}  // namespace

// --- GammaMatrices ---------------------------------------------------------------------------------------

auto GammaMatrices::make(Signature signature) -> Result<GammaMatrices> {
    return valid(signature) ? Result<GammaMatrices>{GammaMatrices{signature}} : make_error<GammaMatrices>(MathError::domain_error);
}

auto GammaMatrices::gamma(std::size_t a) const -> Result<ComplexMatrix> {
    return a >= 1 && a <= dimension() ? dense(gamma_of(signature_, a)) : make_error<ComplexMatrix>(MathError::domain_error);
}

auto GammaMatrices::product(std::span<const std::size_t> indices) const -> Result<ComplexMatrix> {
    return reduced(signature_, indices).and_then([&](const Reduced& r) { return dense(turned(blade_of(signature_, r.mask), r.negative ? 2 : 0)); });
}

auto GammaMatrices::chirality() const -> Result<ComplexMatrix> {
    return dimension() % 2 == 0 ? dense(chirality_of(signature_)) : make_error<ComplexMatrix>(MathError::domain_error);
}

auto GammaMatrices::adjoint_matrix() const -> Result<ComplexMatrix> { return dense(adjoint_of(signature_)); }

auto GammaMatrices::charge_conjugation(int eta) const -> Result<ChargeConjugation> {
    const auto c = charge_conjugation_of(signature_, eta);
    return !c ? make_error<ChargeConjugation>(MathError::domain_error)
              : dense(c->matrix).transform([&](ComplexMatrix m) { return ChargeConjugation{std::move(m), c->epsilon, eta}; });
}

auto GammaMatrices::conjugation_matrix(int eta) const -> Result<ComplexMatrix> {
    const auto b = conjugation_of(signature_, eta);
    return b ? dense(*b) : make_error<ComplexMatrix>(MathError::domain_error);
}

auto GammaMatrices::to_matrix(const Element& a) const -> Result<ComplexMatrix> {
    if (CliffordAlgebra::make(signature_) != a.algebra()) {
        return make_error<ComplexMatrix>(MathError::domain_error);
    }
    std::vector<std::vector<Complex>> rows(order(), std::vector<Complex>(order()));
    return try_fold(std::views::iota(std::size_t{0}, a.coefficients().size()), true, [&](bool, std::size_t mask) -> Result<bool> {
        if (a.coefficients()[mask].is_zero()) {
            return true;
        }
        const PhaseMatrix blade = blade_of(signature_, mask);
        return to_int64(a.coefficients()[mask]).and_then([&](const Rational& value) {
            return try_fold(std::views::iota(std::size_t{0}, order()), true, [&](bool, std::size_t j) {
                Complex& to = rows[blade.row[j]][j];
                return Complex::from_real(value).multiply(phase_number(blade.phase[j])).and_then([&](const Complex& term) { return to.add(term); }).transform([&](const Complex& sum) {
                    to = sum;
                    return true;
                });
            });
        });
    }).and_then([&](bool) { return ComplexMatrix::from_rows(std::move(rows)); });
}

auto GammaMatrices::from_matrix(const ComplexMatrix& m) const -> Result<std::pair<Element, Element>> {
    if (dimension() % 2 == 1 || m.rows() != order() || m.cols() != order()) {
        return make_error<std::pair<Element, Element>>(MathError::domain_error);
    }
    // The coefficient of a blade E is tr(E^-1 M) / N, as the blades are orthogonal under the trace.
    const auto coefficients = try_transform(std::views::iota(std::size_t{0}, std::size_t{1} << dimension()), [&](std::size_t mask) {
        const PhaseMatrix back = inverse(blade_of(signature_, mask));
        return try_fold(std::views::iota(std::size_t{0}, order()), Complex{}, [&](const Complex& sum, std::size_t j) {
            // E^-1 M has the entry back(j, k) M(k, j) on its diagonal, back(j, k) in the column k with row j.
            return m.at(j, back.row[j]).multiply(phase_number(back.phase[j])).and_then([&](const Complex& term) { return sum.add(term); });
        });
    });
    const auto part = [&](const auto& of) {
        return coefficients.and_then([&](const std::vector<Complex>& c) {
            return try_transform(c, [&](const Complex& z) {
                return to_big(of(z)).and_then([&](const BigRational& v) { return v.divide(whole(static_cast<std::int64_t>(order()))); });
            });
        }).and_then([&](std::vector<BigRational> values) {
            return CliffordAlgebra::make(signature_).and_then([&](const CliffordAlgebra& algebra) { return Element::make(algebra, std::move(values)); });
        });
    };
    return zip_results(part([](const Complex& z) { return z.real(); }), part([](const Complex& z) { return z.imag(); })).transform([](auto parts) {
        return std::pair{std::get<0>(std::move(parts)), std::get<1>(std::move(parts))};
    });
}

// --- The four matrices of space-time -----------------------------------------------------------------------

auto space_time_gammas(SpinorBasis basis) -> Result<std::array<ComplexMatrix, 5>> {
    // i^power times s_a x s_b, with s_0 = 1.
    const auto block = [](int power, int a, int b) { return turned(kronecker(pauli(a), pauli(b)), power); };
    std::vector<PhaseMatrix> g;
    switch (basis) {
        case SpinorBasis::dirac: g = {block(0, 3, 0), block(1, 2, 1), block(1, 2, 2), block(1, 2, 3)}; break;
        case SpinorBasis::weyl: g = {block(0, 1, 0), block(1, 2, 1), block(1, 2, 2), block(1, 2, 3)}; break;
        case SpinorBasis::majorana: g = {block(0, 1, 2), block(1, 0, 3), block(3, 2, 2), block(3, 0, 1)}; break;
        default: return make_error<std::array<ComplexMatrix, 5>>(MathError::domain_error);
    }
    g.push_back(turned(std::ranges::fold_left(g, identity(4), times), 1));
    return try_transform(g, dense).transform([](std::vector<ComplexMatrix> m) {
        std::array<ComplexMatrix, 5> out;
        std::ranges::move(m, out.begin());
        return out;
    });
}

// --- Spinors ---------------------------------------------------------------------------------------------

auto spinor_kinds(Signature signature) -> Result<SpinorKinds> {
    if (!valid(signature)) {
        return make_error<SpinorKinds>(MathError::domain_error);
    }
    const std::size_t n = signature.p + signature.q;
    SpinorKinds out;
    out.weyl = n % 2 == 0;
    // The condition keeps the chirality where B chirality B^-1 is the complex conjugate of the chirality.
    bool keeps_chirality = false;
    for (const int eta : {1, -1}) {
        const auto b = conjugation_of(signature, eta);
        if (!b) {
            continue;
        }
        if (times(conjugate(*b), *b) == identity(b->order())) {
            out.majorana.push_back(eta);
        }
        const PhaseMatrix chirality = out.weyl ? chirality_of(signature) : identity(b->order());
        keeps_chirality = out.weyl && conjugate(chirality) == times(times(*b, chirality), inverse(*b));
    }
    out.majorana_weyl = !out.majorana.empty() && keeps_chirality;
    out.symplectic_majorana = out.majorana.empty();
    out.symplectic_majorana_weyl = out.symplectic_majorana && keeps_chirality;
    const std::size_t halves = out.majorana_weyl ? 4 : (out.weyl || !out.majorana.empty() ? 2 : 1);
    out.real_dimension = (std::size_t{2} << n / 2) / halves;
    return out;
}

// --- Traces ----------------------------------------------------------------------------------------------

auto gamma_trace(Signature signature, std::span<const std::size_t> indices) -> Result<Complex> {
    return reduced(signature, indices).and_then([&](const Reduced& r) { return trace_of(turned(blade_of(signature, r.mask), r.negative ? 2 : 0)); });
}

auto chiral_gamma_trace(Signature signature, std::span<const std::size_t> indices) -> Result<Complex> {
    return reduced(signature, indices).and_then([&](const Reduced& r) {
        return (signature.p + signature.q) % 2 == 1
                   ? make_error<Complex>(MathError::domain_error)
                   : trace_of(times(chirality_of(signature), turned(blade_of(signature, r.mask), r.negative ? 2 : 0)));
    });
}

template <CliffordScalar S>
auto slashed_trace(const std::vector<CliffordElement<S>>& factors) -> Result<S> {
    if (factors.empty() || factors.front().algebra().generators() % 2 == 1) {
        return make_error<S>(MathError::domain_error);
    }
    const auto order = std::int64_t{1} << factors.front().algebra().generators() / 2;
    return try_fold(factors | std::views::drop(1), factors.front(), [](const CliffordElement<S>& p, const CliffordElement<S>& v) { return p.multiply(v); })
        .and_then([&](const CliffordElement<S>& p) {
            if constexpr (std::same_as<S, double>) {
                return p.scale(static_cast<double>(order));
            } else if constexpr (std::same_as<S, BigRational>) {
                return p.scale(whole(order));
            } else {
                return p.scale(Expr::integer(order));
            }
        })
        .and_then([](const CliffordElement<S>& p) { return p.coefficient(0); });
}
template auto slashed_trace<double>(const std::vector<CliffordElement<double>>&) -> Result<double>;
template auto slashed_trace<BigRational>(const std::vector<CliffordElement<BigRational>>&) -> Result<BigRational>;
template auto slashed_trace<Expr>(const std::vector<CliffordElement<Expr>>&) -> Result<Expr>;

namespace {

// Pairs the first of the places with each other one, with the sign of the exchanges that bring it next to it.
auto collect_pairings(std::vector<std::size_t> places, SignedPairing done, std::vector<SignedPairing>& out) -> void {
    if (places.empty()) {
        out.push_back(std::move(done));
        return;
    }
    for (std::size_t j = 1; j < places.size(); ++j) {
        std::vector<std::size_t> rest(places.begin() + 1, places.end());
        rest.erase(rest.begin() + static_cast<std::ptrdiff_t>(j - 1));
        SignedPairing next = done;
        next.pairs.emplace_back(places.front(), places[j]);
        next.sign = j % 2 == 1 ? next.sign : -next.sign;
        collect_pairings(std::move(rest), std::move(next), out);
    }
}

}  // namespace

auto signed_pairings(std::size_t k) -> Result<std::vector<SignedPairing>> {
    if (k > 6) {
        return make_error<std::vector<SignedPairing>>(MathError::not_implemented);
    }
    std::vector<std::size_t> places(2 * k);
    std::ranges::iota(places, std::size_t{0});
    std::vector<SignedPairing> out;
    collect_pairings(std::move(places), {}, out);
    return out;
}

// --- Fierz -----------------------------------------------------------------------------------------------

auto contraction_number(std::size_t n, std::size_t r, std::size_t s) -> Result<std::int64_t> {
    if (n > 60 || r > n || s > n) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    const auto binomial = [](std::size_t a, std::size_t b) {
        std::int64_t value = b > a ? 0 : 1;
        for (std::size_t i = 1; i <= b && b <= a; ++i) {
            // The product of i numbers in a row is divisible by i; the gcd first keeps it below 2^63.
            const auto top = static_cast<std::int64_t>(a - b + i);
            const auto bottom = static_cast<std::int64_t>(i);
            const std::int64_t common = std::gcd(value, bottom);
            value = value / common * (top / (bottom / common));
        }
        return value;
    };
    // Gamma_A Gamma_B = (-1)^(r s - i) Gamma_B Gamma_A for sets with i common elements.
    std::int64_t sum = 0;
    for (std::size_t i = 0; i <= std::min(r, s); ++i) {
        const std::int64_t count = binomial(s, i) * binomial(n - s, r - i);
        sum += (r * s - i) % 2 == 0 ? count : -count;
    }
    return sum;
}

auto fierz_matrix(std::size_t n) -> Result<std::vector<std::vector<BigRational>>> {
    if (n < 1 || n > kMaxGammaDimension) {
        return make_error<std::vector<std::vector<BigRational>>>(MathError::domain_error);
    }
    const auto classes = std::views::iota(std::size_t{0}, n % 2 == 0 ? n + 1 : (n + 1) / 2);
    const BigRational order = whole(std::int64_t{1} << n / 2);
    return try_transform(classes, [&](std::size_t r) {
        return try_transform(classes, [&](std::size_t s) { return contraction_number(n, r, s).and_then([&](std::int64_t c) { return whole(c).divide(order); }); });
    });
}

}  // namespace nimblecas
