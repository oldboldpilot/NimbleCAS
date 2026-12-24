// The implementation of nimblecas.control.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert macro (unavailable via `import std`); active when !NDEBUG

module nimblecas.control;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.dynamics;
import nimblecas.roots;
import nimblecas.complex;
import nimblecas.parallel;
import nimblecas.analysis;

namespace nimblecas {
namespace {

// A monic linear form's coefficient helpers reused below.
[[nodiscard]] auto one_rat() -> Rational { return Rational::from_int(1); }

// Homogenised Möbius substitution: given P(x) of degree d <= dmax and the map
// x = (a·w + b)/(g·w + d), return the exact polynomial
//     Q(w) = (g·w + d)^dmax · P(x) = Σ_i p_i · (a·w + b)^i · (g·w + d)^{dmax - i}.
// All terms have total degree dmax, so Q is an ordinary polynomial. When the SAME dmax is
// used for a numerator and a denominator, the common (g·w + d)^dmax factor cancels in the
// ratio, giving the exact transformed transfer function. Requires dmax >= deg(P).
[[nodiscard]] auto mobius_homogenize(const RationalPoly& p, std::size_t dmax, const Rational& a,
                                     const Rational& b, const Rational& g, const Rational& d)
    -> Result<RationalPoly> {
    const RationalPoly num_lin = RationalPoly::from_coeffs({b, a});  // a·w + b
    const RationalPoly den_lin = RationalPoly::from_coeffs({d, g});  // g·w + d
    // The powers 0 .. dmax of a linear form.
    const auto powers = [dmax](const RationalPoly& linear) {
        std::vector<RationalPoly> out(dmax + 1, RationalPoly::constant(one_rat()));
        return try_for_each(std::views::iota(1UZ, dmax + 1), [&](std::size_t i) { return out[i - 1].multiply(linear).transform(assign_to(out[i])); })
            .transform([&] { return std::move(out); });
    };
    const std::span<const Rational> coeffs = p.coefficients();
    return zip_results(powers(num_lin), powers(den_lin))
        .and_then(unpacked([&](const std::vector<RationalPoly>& num_pows, const std::vector<RationalPoly>& den_pows) {
            return try_fold(std::views::iota(0UZ, coeffs.size()), RationalPoly{}, [&](RationalPoly sum, std::size_t i) -> Result<RationalPoly> {
                if (coeffs[i].is_zero()) {
                    return sum;
                }
                assert(i <= dmax && "mobius_homogenize: dmax must be at least deg(P)");
                return sum + num_pows[i].multiply(den_pows[dmax - i]).and_then([&](const RationalPoly& product) { return product.scale(coeffs[i]); });
            });
        }));
}

// Controllable-canonical-form (CCF) companion matrix of a MONIC polynomial
// s^n + a_{n-1} s^{n-1} + ... + a_0: super-diagonal ones and a bottom row of negated
// coefficients. Its characteristic polynomial is exactly that monic polynomial. n >= 1.
[[nodiscard]] auto companion_ccf(const RationalPoly& monic_den) -> Result<Matrix> {
    const std::int64_t deg = monic_den.degree();
    assert(deg >= 1 && "companion_ccf requires degree >= 1");
    const std::size_t n = static_cast<std::size_t>(deg);

    std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(n, Rational::from_int(0)));
    for (std::size_t i = 0; i + 1 < n; ++i) {
        rows[i][i + 1] = Rational::from_int(1);  // super-diagonal
    }
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) {
        return monic_den.coefficient(j).negate().transform(assign_to(rows.back()[j]));  // -a_j on the bottom row
    }).and_then([&] { return Matrix::from_rows(std::move(rows)); });
}

// Hurwitz test on a (possibly non-monic) denominator polynomial: build the companion
// matrix of its monic form and defer to the exact Routh-Hurwitz criterion in
// nimblecas.dynamics. A constant (degree 0) denominator has no roots and is stable.
[[nodiscard]] auto denominator_is_hurwitz(const RationalPoly& den) -> Result<bool> {
    if (den.is_zero()) {
        return make_error<bool>(MathError::domain_error);
    }
    if (den.degree() == 0) {
        return true;  // no poles at all
    }
    return den.monic().and_then(companion_ccf).and_then([](const Matrix& companion) {
        return is_asymptotically_stable(companion);  // exact Routh-Hurwitz (nimblecas.dynamics)
    });
}

// Horizontally concatenate same-height blocks: [M0 | M1 | ... ].
[[nodiscard]] auto hstack(std::span<const Matrix> blocks) -> Result<Matrix> {
    if (blocks.empty()) {
        return Matrix::zero(0, 0);
    }
    const std::size_t rows = blocks.front().rows();
    std::size_t total_cols = 0;
    for (const Matrix& m : blocks) {
        if (m.rows() != rows) {
            return make_error<Matrix>(MathError::domain_error);
        }
        total_cols += m.cols();
    }
    if (rows == 0) {
        return Matrix::zero(0, total_cols);
    }
    std::vector<std::vector<Rational>> out(rows, std::vector<Rational>(total_cols));
    for (std::size_t i = 0; i < rows; ++i) {
        std::size_t off = 0;
        for (const Matrix& m : blocks) {
            for (std::size_t j = 0; j < m.cols(); ++j) {
                out[i][off + j] = m.at(i, j);
            }
            off += m.cols();
        }
    }
    return Matrix::from_rows(std::move(out));
}

// Vertically stack same-width blocks: [M0; M1; ...].
[[nodiscard]] auto vstack(std::span<const Matrix> blocks) -> Result<Matrix> {
    if (blocks.empty()) {
        return Matrix::zero(0, 0);
    }
    const std::size_t cols = blocks.front().cols();
    std::size_t total_rows = 0;
    for (const Matrix& m : blocks) {
        if (m.cols() != cols) {
            return make_error<Matrix>(MathError::domain_error);
        }
        total_rows += m.rows();
    }
    std::vector<std::vector<Rational>> out;
    out.reserve(total_rows);
    for (const Matrix& m : blocks) {
        for (std::size_t i = 0; i < m.rows(); ++i) {
            std::vector<Rational> row(cols);
            for (std::size_t j = 0; j < cols; ++j) {
                row[j] = m.at(i, j);
            }
            out.push_back(std::move(row));
        }
    }
    return Matrix::from_rows(std::move(out));
}

// Extract the exact rational roots of p and count the remainder as not-fully-extracted.
[[nodiscard]] auto extract_roots(const RationalPoly& p) -> Result<RootReport> {
    if (p.is_zero()) {
        return make_error<RootReport>(MathError::domain_error);  // every value is a root
    }
    if (p.degree() == 0) {
        return RootReport{};  // nonzero constant: no roots, nothing unextracted
    }
    return rational_roots(p).transform([&](auto roots) {
        std::int64_t accounted = 0;
        for (const auto& [value, mult] : roots) {
            accounted += mult;
        }
        RootReport rep;
        rep.rational = std::move(roots);
        rep.unextracted = p.degree() - accounted;
        return rep;
    });
}

// Evaluate a RationalPoly at an exact Gaussian-rational point by Horner's method.
[[nodiscard]] auto eval_poly_exact(const RationalPoly& p, const Complex& s) -> Result<Complex> {
    return try_fold(p.coefficients() | std::views::reverse, Complex{},
                    [&](const Complex& acc, const Rational& c) { return acc.multiply(s) + Complex::from_real(c); });
}

// Evaluate a RationalPoly at a double-precision complex point by Horner's method
// (the numerical frequency-response path).
[[nodiscard]] auto eval_poly_cd(const RationalPoly& p, std::complex<double> s)
    -> std::complex<double> {
    std::complex<double> acc{0.0, 0.0};
    const std::span<const Rational> coeffs = p.coefficients();
    for (std::size_t i = coeffs.size(); i-- > 0;) {
        const double v = static_cast<double>(coeffs[i].numerator()) /
                         static_cast<double>(coeffs[i].denominator());
        acc = acc * s + std::complex<double>(v, 0.0);
    }
    return acc;
}

// The single numerical Bode sample H(iω) for one angular frequency ω. Shared by the serial
// bode(), the parallel_bode() map and the distributed bode_shard() so all three paths are, by
// construction, the SAME computation (guaranteeing bit-identical results). Pure: it only reads
// the immutable transfer function, so it is safe to invoke concurrently for distinct ω.
[[nodiscard]] auto bode_point_at(const TransferFunction& tf, double w) -> BodePoint {
    constexpr double rad_to_deg = 180.0 / std::numbers::pi;
    const std::complex<double> s{0.0, w};
    const std::complex<double> num = eval_poly_cd(tf.numerator(), s);
    const std::complex<double> den = eval_poly_cd(tf.denominator(), s);
    const std::complex<double> h = num / den;  // may be inf/nan at an imaginary-axis pole
    const double mag = std::abs(h);
    return BodePoint{.omega = w,
                     .magnitude_db = 20.0 * std::log10(mag),
                     .phase_deg = std::arg(h) * rad_to_deg};
}

// The single numerical Nyquist sample H(iω) for one ω. Shared by nyquist() and
// parallel_nyquist(); pure and concurrency-safe for distinct ω (see bode_point_at).
[[nodiscard]] auto nyquist_point_at(const TransferFunction& tf, double w) -> NyquistPoint {
    const std::complex<double> s{0.0, w};
    const std::complex<double> num = eval_poly_cd(tf.numerator(), s);
    const std::complex<double> den = eval_poly_cd(tf.denominator(), s);
    const std::complex<double> h = num / den;
    return NyquistPoint{.omega = w, .re = h.real(), .im = h.imag()};
}

// The exact determinant of the top-left k x k block of a dense Rational matrix given as
// rows. Reuses Matrix's exact rational determinant.
[[nodiscard]] auto leading_minor(const std::vector<std::vector<Rational>>& m, std::size_t k)
    -> Result<Rational> {
    std::vector<std::vector<Rational>> block(k, std::vector<Rational>(k));
    for (std::size_t i = 0; i < k; ++i) {
        for (std::size_t j = 0; j < k; ++j) {
            block[i][j] = m[i][j];
        }
    }
    return Matrix::from_rows(std::move(block)).and_then([](const Matrix& minor) { return minor.determinant(); });
}

// Build the Hurwitz matrix rows of a MONIC polynomial of degree n >= 1 (a_0 = 1). With
// a_k = coefficient of s^{n-k}, entry (i, j) = a_{2j - i + 1}, zero outside 0..n.
[[nodiscard]] auto hurwitz_rows(const RationalPoly& monic, std::size_t n)
    -> std::vector<std::vector<Rational>> {
    std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(n, Rational::from_int(0)));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const std::int64_t idx =
                2 * static_cast<std::int64_t>(j) - static_cast<std::int64_t>(i) + 1;
            if (idx < 0 || idx > static_cast<std::int64_t>(n)) {
                continue;  // a_k = 0 outside 0..n
            }
            // a_k = coefficient of s^{n-k}.
            rows[i][j] = monic.coefficient(n - static_cast<std::size_t>(idx));
        }
    }
    return rows;
}

// Count the sign of a Rational (denominator is kept positive, so the numerator's sign is
// the value's sign): -1, 0, +1.
[[nodiscard]] auto rsign_of(const Rational& r) -> int {
    if (r.numerator() > 0) {
        return 1;
    }
    if (r.numerator() < 0) {
        return -1;
    }
    return 0;
}

// One Kharitonov sign pattern: for polynomial index i, choose the lower (-) or upper (+)
// endpoint. `pattern` gives the four i-mod-4 choices as booleans (true => upper bound).
[[nodiscard]] auto kharitonov_one(std::span<const Rational> lower, std::span<const Rational> upper,
                                  const std::array<bool, 4>& pattern) -> RationalPoly {
    std::vector<Rational> c(lower.size());
    for (std::size_t i = 0; i < lower.size(); ++i) {
        c[i] = pattern[i % 4] ? upper[i] : lower[i];
    }
    return RationalPoly::from_coeffs(std::move(c));
}

}  // namespace

// --- TransferFunction --------------------------------------------------------

auto TransferFunction::make(RationalPoly num, RationalPoly den) -> Result<TransferFunction> {
    if (den.is_zero()) {
        return make_error<TransferFunction>(MathError::domain_error);
    }
    return TransferFunction{std::move(num), std::move(den)};
}

auto TransferFunction::series(const TransferFunction& o) const -> Result<TransferFunction> {
    return zip_results(num_.multiply(o.num_), den_.multiply(o.den_)).and_then(unpacked(make));
}

auto TransferFunction::parallel(const TransferFunction& o) const -> Result<TransferFunction> {
    return zip_results(num_.multiply(o.den_) + o.num_.multiply(den_), den_.multiply(o.den_)).and_then(unpacked(make));
}

auto TransferFunction::feedback(const TransferFunction& h, bool negative_feedback) const
    -> Result<TransferFunction> {
    // Closed loop G/(1 ± G H) = (n1 d2) / (d1 d2 ± n1 n2).
    const auto d1d2 = den_.multiply(h.den_);
    const auto n1n2 = num_.multiply(h.num_);
    return zip_results(num_.multiply(h.den_), negative_feedback ? d1d2 + n1n2 : d1d2 - n1n2).and_then(unpacked(make));
}

auto TransferFunction::unity_feedback(bool negative_feedback) const -> Result<TransferFunction> {
    return make(RationalPoly::constant(one_rat()), RationalPoly::constant(one_rat())).and_then([&](const TransferFunction& unity) {
        return feedback(unity, negative_feedback);
    });
}

auto TransferFunction::poles() const -> Result<RootReport> {
    return extract_roots(den_);
}

auto TransferFunction::zeros() const -> Result<RootReport> {
    return extract_roots(num_);
}

auto TransferFunction::dc_gain() const -> Result<Rational> {
    return num_.coefficient(0).divide(den_.coefficient(0));  // division_by_zero if pole at 0
}

auto TransferFunction::equivalent(const TransferFunction& o) const -> Result<bool> {
    return zip_results(num_.multiply(o.den_), o.num_.multiply(den_)).transform(unpacked([](const RationalPoly& lhs, const RationalPoly& rhs) {
        return lhs.is_equal(rhs);
    }));
}

auto TransferFunction::to_string(std::string_view var) const -> std::string {
    return std::format("({}) / ({})", num_.to_string(var), den_.to_string(var));
}

// --- StateSpace --------------------------------------------------------------

auto StateSpace::make(Matrix a, Matrix b, Matrix c, Matrix d) -> Result<StateSpace> {
    if (!a.is_square()) {
        return make_error<StateSpace>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    if (b.rows() != n || c.cols() != n) {
        return make_error<StateSpace>(MathError::domain_error);
    }
    if (d.rows() != c.rows() || d.cols() != b.cols()) {
        return make_error<StateSpace>(MathError::domain_error);
    }
    return StateSpace{std::move(a), std::move(b), std::move(c), std::move(d)};
}

namespace {

// first, step(first), step(step(first)), ...: n >= 1 matrices.
template <typename Step>
[[nodiscard]] auto iterates(const Matrix& first, std::size_t n, const Step& step) -> Result<std::vector<Matrix>> {
    std::vector<Matrix> out;
    out.reserve(n);
    out.push_back(first);
    return try_for_each(std::views::iota(1UZ, n), [&](std::size_t) {
        return step(out.back()).transform([&](Matrix next) { out.push_back(std::move(next)); });
    }).transform([&] { return std::move(out); });
}

}  // namespace

auto StateSpace::controllability_matrix() const -> Result<Matrix> {
    if (a_.rows() == 0) {
        return Matrix::zero(0, 0);
    }
    return iterates(b_, a_.rows(), [&](const Matrix& m) { return a_.multiply(m); }).and_then([](const std::vector<Matrix>& blocks) {
        return hstack(blocks);  // A^k B
    });
}

auto StateSpace::observability_matrix() const -> Result<Matrix> {
    if (a_.rows() == 0) {
        return Matrix::zero(0, 0);
    }
    return iterates(c_, a_.rows(), [&](const Matrix& m) { return m.multiply(a_); }).and_then([](const std::vector<Matrix>& blocks) {
        return vstack(blocks);  // C A^k
    });
}

auto StateSpace::is_controllable() const -> Result<bool> {
    return controllability_matrix().transform([&](const Matrix& mc) { return mc.rank() == static_cast<std::int64_t>(a_.rows()); });
}

auto StateSpace::is_observable() const -> Result<bool> {
    return observability_matrix().transform([&](const Matrix& mo) { return mo.rank() == static_cast<std::int64_t>(a_.rows()); });
}

auto StateSpace::is_asymptotically_stable() const -> Result<bool> {
    if (a_.rows() == 0) {
        return true;  // no dynamics: vacuously stable
    }
    return nimblecas::is_asymptotically_stable(a_);  // exact Routh-Hurwitz
}

auto StateSpace::to_transfer_function() const -> Result<TransferFunction> {
    return ss_to_tf(*this);
}

// --- TF -> SS (controllable canonical form) ---------------------------------

namespace {

// The controllable canonical form of quotient + remainder / monic_den, deg remainder < deg monic_den.
[[nodiscard]] auto canonical_form(const RationalPoly& monic_den, const RationalDivMod& split) -> Result<StateSpace> {
    const std::size_t n = static_cast<std::size_t>(monic_den.degree());
    // B = [0, ..., 0, 1]^T.
    std::vector<std::vector<Rational>> brows(n, std::vector<Rational>(1, Rational::from_int(0)));
    brows.back().front() = Rational::from_int(1);
    // C = [r_0, r_1, ..., r_{n-1}] from the (strictly proper) remainder.
    std::vector<Rational> crow(n, Rational::from_int(0));
    for (std::size_t j = 0; j < n; ++j) {
        crow[j] = split.remainder.coefficient(j);
    }
    // D = [feedthrough], 0 when strictly proper.
    return zip_results(companion_ccf(monic_den), Matrix::from_rows(std::move(brows)), Matrix::from_rows({std::move(crow)}),
                       Matrix::from_rows({{split.quotient.coefficient(0)}}))
        .and_then(unpacked(StateSpace::make));
}

}  // namespace

auto tf_to_ss(const TransferFunction& tf) -> Result<StateSpace> {
    if (!tf.is_proper()) {
        return make_error<StateSpace>(MathError::domain_error);  // improper: needs differentiators
    }
    const RationalPoly& den = tf.denominator();
    const RationalPoly& num = tf.numerator();
    if (den.is_zero()) {
        return make_error<StateSpace>(MathError::domain_error);
    }

    // Degree-0 denominator: a pure static gain H = num0/den0. Model it with zero states
    // and a single feedthrough entry.
    if (den.degree() == 0) {
        return num.coefficient(0)
            .divide(den.coefficient(0))
            .and_then([](const Rational& gain) { return Matrix::from_rows({{gain}}); })
            .and_then([](Matrix d) { return StateSpace::make(Matrix::zero(0, 0), Matrix::zero(0, 1), Matrix::zero(1, 0), std::move(d)); });
    }

    // Make the denominator monic and scale the numerator by the same factor so the ratio
    // is unchanged: work with  num_scaled / monic_den. Then split off the direct feedthrough:
    // num_scaled = quotient·monic_den + remainder, with quotient a constant (properness).
    return den.monic().and_then([&](const RationalPoly& monic_den) {
        return one_rat()
            .divide(den.leading_coefficient())  // 1/lc(den), lc != 0
            .and_then([&](const Rational& inv_lc) { return num.scale(inv_lc); })
            .and_then([&](const RationalPoly& num_scaled) { return num_scaled.divide(monic_den); })
            .and_then([&](const RationalDivMod& split) { return canonical_form(monic_den, split); });
    });
}

namespace {

// Faddeev-LeVerrier: M_1 = I; c_k = tr(A M_k)/k; M_{k+1} = A M_k - c_k I. The resolvent
// is (sI - A)^{-1} = (1/p(s)) Σ_{k=1}^n M_k s^{n-k}, and the monic characteristic
// polynomial is p(λ) = λ^n - Σ_{k=1}^n c_k λ^{n-k}.
struct Resolvent {
    std::vector<Matrix> m;    // M_1 .. M_n
    std::vector<Rational> c;  // c_1 .. c_n
};

[[nodiscard]] auto resolvent_of(const Matrix& a) -> Result<Resolvent> {
    const std::size_t n = a.rows();
    const Matrix identity = Matrix::identity(n);
    Resolvent out{.m = {identity}, .c = {}};
    out.m.reserve(n);
    return try_for_each(std::views::iota(1UZ, n + 1), [&](std::size_t k) {
        return a.multiply(out.m.back()).and_then([&](const Matrix& am) {
            return (am.trace() / Rational::from_int(static_cast<std::int64_t>(k))).and_then([&](const Rational& ck) {
                out.c.push_back(ck);
                return k == n ? Result<void>{} : (am - identity.scale(ck)).transform([&](Matrix next) { out.m.push_back(std::move(next)); });
            });
        });
    }).transform([&] { return std::move(out); });
}

}  // namespace

// --- SS -> TF (Faddeev-LeVerrier resolvent) ---------------------------------

auto ss_to_tf(const StateSpace& ss) -> Result<TransferFunction> {
    if (ss.n_inputs() != 1 || ss.n_outputs() != 1) {
        return make_error<TransferFunction>(MathError::domain_error);  // SISO only
    }
    const Rational d = ss.d().at(0, 0);
    const std::size_t n = ss.a().rows();

    // Zero states: H(s) = D (a constant).
    if (n == 0) {
        return TransferFunction::make(RationalPoly::constant(d), RationalPoly::constant(one_rat()));
    }

    // p[n] = 1, p[n-k] = -c_k.
    const auto denominator = [&](const std::vector<Rational>& c) {
        return try_transform(c | std::views::reverse, [](const Rational& ck) { return ck.negate(); }).transform([](std::vector<Rational> pc) {
            pc.push_back(one_rat());
            return RationalPoly::from_coeffs(std::move(pc));
        });
    };
    // N(s) = Σ_{k=1}^n (C M_k B) s^{n-k} + D·p(s), each C M_k B a scalar.
    const auto numerator = [&](const std::vector<Matrix>& m, const RationalPoly& denom) {
        return try_fold(std::views::iota(1UZ, n + 1), RationalPoly{}, [&](const RationalPoly& sum, std::size_t k) {
            return (ss.c().multiply(m[k - 1]) * ss.b()).and_then([&](const Matrix& cmb) { return sum.add(RationalPoly::monomial(cmb.at(0, 0), n - k)); });
        }) + denom.scale(d);
    };
    return resolvent_of(ss.a()).and_then([&](const Resolvent& r) {
        return denominator(r.c).and_then([&](const RationalPoly& denom) {
            return numerator(r.m, denom).and_then([&](RationalPoly num) { return TransferFunction::make(std::move(num), denom); });
        });
    });
}

// --- stability ---------------------------------------------------------------

auto is_stable_continuous(const TransferFunction& tf) -> Result<bool> {
    return denominator_is_hurwitz(tf.denominator());
}

auto is_stable_discrete(const TransferFunction& tf) -> Result<bool> {
    const RationalPoly& den = tf.denominator();
    if (den.is_zero()) {
        return make_error<bool>(MathError::domain_error);
    }
    const std::int64_t deg = den.degree();
    if (deg == 0) {
        return true;  // no poles
    }

    // Map the open unit disc |z| < 1 onto the open left half-plane Re(w) < 0 via
    // z = (1 + w)/(1 - w); the transformed denominator is Schur-stable iff Hurwitz.
    const Rational one = one_rat();
    return mobius_homogenize(den, static_cast<std::size_t>(deg), one, one, Rational::from_int(-1), one)
        .and_then([deg](const RationalPoly& d_hat) {
            // A degree drop signals a boundary pole at z = -1 (mapped to infinity): not strictly
            // inside the unit circle.
            return d_hat.degree() < deg ? Result<bool>{false} : denominator_is_hurwitz(d_hat);
        });
}

namespace {

// The transfer function in w after s = (a·w + b)/(g·w + d).
[[nodiscard]] auto substituted(const TransferFunction& tf, const Rational& a, const Rational& b, const Rational& g, const Rational& d)
    -> Result<TransferFunction> {
    const RationalPoly& num = tf.numerator();
    const RationalPoly& den = tf.denominator();
    const std::size_t dmax =
        static_cast<std::size_t>(std::max<std::int64_t>({num.degree(), den.degree(), 0}));
    return zip_results(mobius_homogenize(num, dmax, a, b, g, d), mobius_homogenize(den, dmax, a, b, g, d))
        .and_then(unpacked(TransferFunction::make));
}

}  // namespace

// --- discrete transforms -----------------------------------------------------

auto bilinear_c2d(const TransferFunction& tf, const Rational& sample_time)
    -> Result<TransferFunction> {
    // s = (2/T)·(z - 1)/(z + 1):  a = 2/T, b = -2/T, g = 1, d = 1.
    const auto k = Rational::from_int(2).divide(sample_time);  // division_by_zero when T == 0
    return zip_results(k, -k).and_then(unpacked([&](const Rational& a, const Rational& b) { return substituted(tf, a, b, one_rat(), one_rat()); }));
}

auto bilinear_d2c(const TransferFunction& tf, const Rational& sample_time)
    -> Result<TransferFunction> {
    // Inverse Tustin z = (1 + (T/2) s)/(1 - (T/2) s):  a = T/2, b = 1, g = -T/2, d = 1.
    const auto half_t = sample_time.divide(Rational::from_int(2));
    return zip_results(half_t, -half_t).and_then(unpacked([&](const Rational& a, const Rational& g) { return substituted(tf, a, one_rat(), g, one_rat()); }));
}

// --- frequency response ------------------------------------------------------

auto evaluate_exact(const TransferFunction& tf, const Complex& s) -> Result<Complex> {
    return eval_poly_exact(tf.numerator(), s) / eval_poly_exact(tf.denominator(), s);  // division_by_zero when den(s) == 0
}

auto bode(const TransferFunction& tf, std::span<const double> omegas) -> std::vector<BodePoint> {
    std::vector<BodePoint> out;
    out.reserve(omegas.size());
    for (const double w : omegas) {
        out.push_back(bode_point_at(tf, w));
    }
    return out;
}

auto nyquist(const TransferFunction& tf, std::span<const double> omegas)
    -> std::vector<NyquistPoint> {
    std::vector<NyquistPoint> out;
    out.reserve(omegas.size());
    for (const double w : omegas) {
        out.push_back(nyquist_point_at(tf, w));
    }
    return out;
}

auto logspace(double w_start, double w_end, std::size_t count) -> std::vector<double> {
    std::vector<double> out;
    if (count == 0) {
        return out;
    }
    out.reserve(count);
    if (count == 1) {
        out.push_back(w_start);
        return out;
    }
    const double log_lo = std::log10(w_start);
    const double log_hi = std::log10(w_end);
    const double step = (log_hi - log_lo) / static_cast<double>(count - 1);
    for (std::size_t i = 0; i < count; ++i) {
        out.push_back(std::pow(10.0, log_lo + step * static_cast<double>(i)));
    }
    return out;
}

// --- PARALLEL & DISTRIBUTED frequency-response sweeps ------------------------

auto parallel_bode(const TransferFunction& tf, std::span<const double> omegas)
    -> std::vector<BodePoint> {
    // Order-preserving parallel map: result[i] = bode_point_at(tf, omegas[i]). transform_index
    // fills each index's own disjoint slot and returns them in index order, so the output is
    // element-for-element equal to serial bode() and independent of thread count / backend.
    return parallel::transform_index(
        omegas.size(), [&](std::size_t i) -> BodePoint { return bode_point_at(tf, omegas[i]); });
}

auto parallel_nyquist(const TransferFunction& tf, std::span<const double> omegas)
    -> std::vector<NyquistPoint> {
    return parallel::transform_index(
        omegas.size(),
        [&](std::size_t i) -> NyquistPoint { return nyquist_point_at(tf, omegas[i]); });
}

auto bode_shard(const TransferFunction& tf, std::span<const double> omegas,
                std::size_t shard_index, std::size_t num_shards) -> std::vector<BodePoint> {
    if (num_shards == 0 || shard_index >= num_shards) {
        return {};  // this shard has no assigned work
    }
    const std::size_t n = omegas.size();
    // Balanced contiguous block [begin, end) for this shard. The blocks tile [0, n) exactly and
    // in shard order, so concatenating shards 0..num_shards-1 rebuilds the full ordered sweep.
    const std::size_t begin = (shard_index * n) / num_shards;
    const std::size_t end = ((shard_index + 1) * n) / num_shards;
    std::vector<BodePoint> out;
    out.reserve(end - begin);
    for (std::size_t i = begin; i < end; ++i) {
        out.push_back(bode_point_at(tf, omegas[i]));  // same numerical evaluation as bode()
    }
    return out;
}

// --- Hurwitz determinant test ------------------------------------------------

auto hurwitz_matrix(const RationalPoly& char_poly) -> Result<Matrix> {
    if (char_poly.is_zero()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    if (char_poly.degree() == 0) {
        return Matrix::zero(0, 0);  // no roots, empty Hurwitz matrix
    }
    // Normalise a_0 = 1 > 0 (roots unchanged).
    return char_poly.monic().and_then([](const RationalPoly& monic) {
        return Matrix::from_rows(hurwitz_rows(monic, static_cast<std::size_t>(monic.degree())));
    });
}

auto hurwitz_minors(const RationalPoly& char_poly) -> Result<std::vector<Rational>> {
    if (char_poly.is_zero()) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    if (char_poly.degree() == 0) {
        return std::vector<Rational>{};  // no roots, no minors
    }
    return char_poly.monic().and_then([](const RationalPoly& monic) {
        const std::size_t n = static_cast<std::size_t>(monic.degree());
        const std::vector<std::vector<Rational>> rows = hurwitz_rows(monic, n);
        return try_transform(std::views::iota(1UZ, n + 1), [&](std::size_t k) { return leading_minor(rows, k); });
    });
}

auto is_hurwitz_stable(const RationalPoly& char_poly) -> Result<bool> {
    // A non-positive leading minor breaks Hurwitz positivity; no minors (degree 0) is stable.
    return hurwitz_minors(char_poly).transform([](const std::vector<Rational>& minors) {
        return std::ranges::all_of(minors, [](const Rational& delta) { return rsign_of(delta) > 0; });
    });
}

// --- Kharitonov robust stability --------------------------------------------

auto kharitonov_polynomials(std::span<const Rational> lower, std::span<const Rational> upper)
    -> Result<std::array<RationalPoly, 4>> {
    if (lower.empty() || lower.size() != upper.size()) {
        return make_error<std::array<RationalPoly, 4>>(MathError::domain_error);
    }
    const auto ordered = [](const auto& bounds) {
        const auto& [lo, hi] = bounds;
        return hi.subtract(lo).and_then([](const Rational& diff) {  // surface overflow, not lo>hi
            return rsign_of(diff) < 0 ? make_error<void>(MathError::domain_error) : Result<void>{};
        });
    };
    return try_for_each(std::views::zip(lower, upper), ordered).transform([&] {
        // Sign patterns per i mod 4 (true = upper bound):
        //   K1 (-,-,+,+)  K2 (+,+,-,-)  K3 (+,-,-,+)  K4 (-,+,+,-)
        constexpr std::array<bool, 4> k1{false, false, true, true};
        constexpr std::array<bool, 4> k2{true, true, false, false};
        constexpr std::array<bool, 4> k3{true, false, false, true};
        constexpr std::array<bool, 4> k4{false, true, true, false};
        return std::array<RationalPoly, 4>{kharitonov_one(lower, upper, k1),
                                           kharitonov_one(lower, upper, k2),
                                           kharitonov_one(lower, upper, k3),
                                           kharitonov_one(lower, upper, k4)};
    });
}

auto is_robustly_stable(std::span<const Rational> lower, std::span<const Rational> upper)
    -> Result<bool> {
    return kharitonov_polynomials(lower, upper)
        .and_then([](const std::array<RationalPoly, 4>& polys) {
            // One unstable vertex => the family is not robustly stable.
            return try_find_first(polys, [](const RationalPoly& k) {
                return is_hurwitz_stable(k).transform([](bool stable) { return stable ? std::nullopt : std::optional{false}; });
            });
        })
        .transform([](const std::optional<bool>& unstable) { return !unstable; });
}

// --- Lyapunov stability ------------------------------------------------------

// --- Nyquist stability criterion --------------------------------------------

namespace {

// Encirclements of -1 by the numerical Nyquist trace L(iω) over a grid of positive ω. The full
// mirror-completed contour ω : -∞ → +∞ is the conjugates in reverse followed by the positive-ω
// points; the signed angle swept about the -1 point is accumulated along it. The
// counter-clockwise winding number is (total angle)/2π; Nyquist counts CLOCKWISE encirclements,
// so N = -winding_ccw. It is undefined where the trace passes through -1 (a closed-loop pole on the axis) or is
// not finite (an open-loop pole on the axis).
[[nodiscard]] auto clockwise_encirclements(const std::vector<NyquistPoint>& trace) -> Result<std::int64_t> {
    std::vector<std::complex<double>> from_center;  // the contour as seen from -1
    from_center.reserve(2 * trace.size());
    for (const NyquistPoint& pt : trace | std::views::reverse) {
        from_center.emplace_back(pt.re + 1.0, -pt.im);  // ω < 0: conjugate
    }
    for (const NyquistPoint& pt : trace) {
        from_center.emplace_back(pt.re + 1.0, pt.im);  // ω > 0
    }
    const auto has_angle = [](const std::complex<double>& v) { return std::isfinite(v.real()) && std::isfinite(v.imag()) && v != 0.0; };
    if (!std::ranges::all_of(from_center, has_angle)) {
        return make_error<std::int64_t>(MathError::undefined_value);
    }

    double swept = 0.0;
    for (const auto& [v0, v1] : from_center | std::views::adjacent<2>) {
        swept += std::arg(v1 / v0);  // signed angle increment in (-π, π]
    }
    const double winding_ccw = swept / (2.0 * std::numbers::pi);
    return -static_cast<std::int64_t>(std::llround(winding_ccw));
}

}  // namespace

auto nyquist_criterion(const TransferFunction& open_loop, std::span<const double> omegas)
    -> Result<NyquistResult> {
    if (omegas.empty()) {
        return make_error<NyquistResult>(MathError::domain_error);
    }
    return zip_results(open_loop.poles(), clockwise_encirclements(nyquist(open_loop, omegas))).transform(unpacked([](const RootReport& pls, std::int64_t n_clockwise) {
        // P: open-loop RHP poles, counted from the rational poles (exact when fully extracted).
        std::int64_t p_count = 0;
        for (const auto& [value, mult] : pls.rational) {
            if (rsign_of(value) > 0) {  // real rational pole with Re > 0
                p_count += mult;
            }
        }
        NyquistResult result;
        result.encirclements = n_clockwise;
        result.open_loop_rhp_poles = p_count;
        result.closed_loop_rhp_poles = n_clockwise + p_count;
        result.closed_loop_stable = (result.closed_loop_rhp_poles == 0);
        result.p_exact = pls.fully_extracted();
        return result;
    }));
}

// --- gain & phase margins ----------------------------------------------------

auto stability_margins(const TransferFunction& open_loop, std::span<const double> omegas)
    -> StabilityMargins {
    StabilityMargins margins;
    const auto data = bode(open_loop, omegas);
    if (data.size() < 2) {
        return margins;
    }

    // Unwrap the phase so the -180° crossing is detectable across the atan2 branch cut.
    std::vector<double> phase(data.size());
    phase[0] = data[0].phase_deg;
    for (std::size_t i = 1; i < data.size(); ++i) {
        double delta = data[i].phase_deg - data[i - 1].phase_deg;
        while (delta > 180.0) {
            delta -= 360.0;
        }
        while (delta < -180.0) {
            delta += 360.0;
        }
        phase[i] = phase[i - 1] + delta;
    }

    // Gain crossover: first segment where the magnitude (dB) crosses zero. Linearly
    // interpolate ω_gc and the phase there; phase margin = 180° + phase.
    for (std::size_t i = 0; i + 1 < data.size(); ++i) {
        const double m0 = data[i].magnitude_db;
        const double m1 = data[i + 1].magnitude_db;
        if ((m0 >= 0.0 && m1 < 0.0) || (m0 <= 0.0 && m1 > 0.0)) {
            const double t = m0 / (m0 - m1);  // fraction to the zero crossing
            margins.gain_crossover =
                data[i].omega + t * (data[i + 1].omega - data[i].omega);
            const double ph = phase[i] + t * (phase[i + 1] - phase[i]);
            margins.phase_margin = 180.0 + ph;
            margins.has_phase_margin = true;
            break;
        }
    }

    // Phase crossover: first segment where the unwrapped phase crosses -180°. Interpolate
    // ω_pc and the magnitude there; gain margin (dB) = -magnitude_db, linear = 1/|L|.
    for (std::size_t i = 0; i + 1 < data.size(); ++i) {
        const double p0 = phase[i];
        const double p1 = phase[i + 1];
        if ((p0 >= -180.0 && p1 < -180.0) || (p0 <= -180.0 && p1 > -180.0)) {
            const double t = (p0 - (-180.0)) / (p0 - p1);
            margins.phase_crossover =
                data[i].omega + t * (data[i + 1].omega - data[i].omega);
            const double mag_db = data[i].magnitude_db +
                                  t * (data[i + 1].magnitude_db - data[i].magnitude_db);
            margins.gain_margin_db = -mag_db;
            margins.gain_margin = std::pow(10.0, margins.gain_margin_db / 20.0);
            margins.has_gain_margin = true;
            break;
        }
    }

    return margins;
}

// What nimblecas.analysis computes.
auto is_spd(const Matrix& p) -> Result<bool> { return is_positive_definite(p); }
auto lyapunov_solve(const Matrix& a) -> Result<Matrix> {
    return a.rows() == 0 && a.is_square() ? Result<Matrix>{a} : lyapunov_solve(a, Matrix::identity(a.rows()));
}
auto is_lyapunov_stable(const Matrix& a) -> Result<bool> {
    return a.rows() == 0 && a.is_square() ? Result<bool>{true} : is_stable_lyapunov(a);
}

}  // namespace nimblecas
