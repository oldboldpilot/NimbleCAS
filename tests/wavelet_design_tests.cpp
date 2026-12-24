// Tests for nimblecas.wavelet_design. Published values: the CDF 9/7 taps and the Sobolev
// exponents of Cohen, Daubechies and Feauveau (Daubechies, Ten Lectures, ch. 8); B-spline values
// and moments by integration by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.wavelets;
import nimblecas.wavelet_design;
import nimblecas.testing;

using namespace nimblecas::wavelet_design;
using nimblecas::BigInt;
using nimblecas::BigRational;
using nimblecas::MathError;
using nimblecas::Result;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;
namespace wavelets = nimblecas::wavelets;

namespace {

using RV = std::vector<double>;
using QV = std::vector<BigRational>;

[[nodiscard]] auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321));
}
[[nodiscard]] auto close(const RV& got, const RV& want, double tolerance = 1e-10) -> bool {
    return std::ranges::equal(got, want, [tolerance](double a, double b) {
        return std::abs(a - b) <= tolerance;
    });
}
template <class T>
[[nodiscard]] auto fails(const Result<T>& x, MathError e) -> bool {
    return !x && x.error() == e;
}

auto construction(TestContext& t) -> void {
    const auto p = biorthogonal_spline(2, 2);
    t.expect(p && p->primal == Filter{{r(1, 4), r(1, 2), r(1, 4)}, -1} &&
                 p->dual == Filter{{r(-1, 8), r(1, 4), r(3, 4), r(1, 4), r(-1, 8)}, -2},
             "the 5/3 pair");
    for (auto [n, m] : {std::pair{1, 1}, {1, 3}, {2, 2}, {3, 1}, {2, 4}, {4, 4}, {5, 5}}) {
        const auto q = biorthogonal_spline(n, m);
        const auto ok = q ? is_perfect_reconstruction(q->primal, q->dual) : Result<bool>{false};
        t.expect(ok && *ok, std::format("reconstruction {} {}", n, m));
        t.expect(q && vanishing_moments(q->primal) == std::size_t(n) &&
                     vanishing_moments(q->dual) == std::size_t(m),
                 std::format("vanishing moments {} {}", n, m));
    }
    t.with(cdf97(), "9 taps", [&](const auto& c) {
        t.expect(close(c.dual.taps,
                        RV{0.026748757411, -0.016864118443, -0.078223266529, 0.266864118443,
                           0.602949018236, 0.266864118443, -0.078223266529, -0.016864118443,
                           0.026748757411},
                        2e-12), "9 taps");
        t.expect(close(c.primal.taps,
                            RV{-0.0456358815571, -0.0287717631143, 0.2956358815571, 0.5575435262285,
                               0.2956358815571, -0.0287717631143, -0.0456358815571},
                            2e-12),
                 "7 taps");
        const auto defect = reconstruction_defect(c.primal, c.dual);
        t.expect(defect && *defect < 1e-14, "9/7 reconstructs");
    });
}

auto derivation(TestContext& t) -> void {
    t.with(zip_results(spline_filter(2), spline_filter(4)), "splines", [&](const auto& made) {
        const auto& [hat, cubic] = made;
        t.expect(scaling_moments(hat, 5) == Result<QV>{QV{r(1), r(0), r(1, 6), r(0), r(1, 15)}},
                 "hat moments");
        const auto p = biorthogonal_spline(2, 2);
        const auto g = high_pass(p->dual);
        const auto m = wavelet_moments(p->primal, *g, 3);
        t.expect(m && (*m)[0] == r(0) && (*m)[1] == r(0) && (*m)[2] != r(0), "two vanishing moments");

        const auto v = dyadic_values(hat, 1);
        t.expect(v && v->first == -2 && v->values == QV{r(0), r(1, 2), r(1), r(1, 2), r(0)},
                 "hat values");
        const auto w = dyadic_values(cubic, 0);
        t.expect(w && w->values == QV{r(0), r(1, 6), r(2, 3), r(1, 6), r(0)}, "cubic B-spline");
        t.expect_that(spline_filter(1), [&](const auto& value) { return fails(dyadic_values(value, 2), MathError::undefined_value); }, "Haar jumps");

        // A spline of order N has exponent N - 1/2.
        for (std::size_t n = 1; n <= 6; ++n) {
            t.with(spline_filter(n), "spline_filter gives a value", [&](const auto& value) {
                const auto s = sobolev_exponent(value);
                t.expect(s && std::abs(*s - (static_cast<double>(n) - 0.5)) < 1e-12, "spline exponent");
            });
        }
        const auto dual = sobolev_exponent(p->dual);
        t.expect(dual && std::abs(*dual - 0.4408) < 5e-4, "5/3 dual exponent");
    });
    const auto c = cdf97();
    const auto a = sobolev_exponent_numeric(c->dual, 4);
    const auto b = sobolev_exponent_numeric(c->primal, 4);
    t.expect(a && std::abs(*a - 1.41) < 5e-3 && b && std::abs(*b - 2.12) < 5e-3, "9/7 exponents");
    t.expect(fails(sobolev_exponent_numeric(c->dual, 5), MathError::domain_error), "only 4 zeros");
}

auto lifting(TestContext& t) -> void {
    const auto p = biorthogonal_spline(2, 2);
    const auto h = p->dual;
    const auto g = high_pass(p->primal);
    t.with(lifting_factorization(h, *g), "5/3 factors", [&](const auto& scheme) {
        const RV x{1, 4, 2, 8, 5, 7, 1, 3};
        const auto b = lifting_analysis(scheme, x);
        bool same = b.has_value();
        for (int n = 0; same && n < 4; ++n) {
            double a = 0.0;
            double d = 0.0;
            for (std::size_t i = 0; i < h.taps.size(); ++i) {
                a += h.taps[i].to_double() * x.at(std::size_t((2 * n + h.start + int(i) + 16) % 8));
            }
            for (std::size_t i = 0; i < g->taps.size(); ++i) {
                d += g->taps[i].to_double() * x.at(std::size_t((2 * n + g->start + int(i) + 16) % 8));
            }
            same = std::abs(b->approx[std::size_t(n)] - a) < 1e-12 &&
                   std::abs(b->detail[std::size_t(n)] - d) < 1e-12;
        }
        t.expect(same, "lifting equals filtering");
        const auto back = lifting_synthesis(scheme, *b);
        t.expect(back && close(*back, x), "lifting inverts");
        t.expect(fails(lifting_factorization(h, h), MathError::domain_error), "not a pair");
        // Found by fuzzing: the 7/7 factorization once returned 2.084 for 2.1.
        const auto seven = biorthogonal_spline(7, 7);
        t.with(high_pass(seven->primal), "high_pass gives a value", [&](const auto& value) {
            const auto lossy = lifting_factorization(seven->dual, value);
            const auto got = lossy ? lifting_analysis(*lossy, RV{3.0, -2.1835022640422332})
                                   : Result<Bands>{};
            t.expect(lossy && fails(got, MathError::inexact), "7/7 refused");
        });
        const auto big = biorthogonal_spline(23, 23);
        t.with(high_pass(big->primal), "high_pass gives a value", [&](const auto& value) {
            const auto bad = lifting_factorization(big->dual, value);
            t.expect(bad && fails(lifting_analysis(*bad, x), MathError::inexact), "ill conditioned");
        });
    });
}

auto processing(TestContext& t) -> void {
    t.with(zip_results(wavelets::daubechies(1), wavelets::daubechies(2)), "daubechies gives a value", [&](const auto& made) {
        const auto& [haar, d4] = made;
        const double s = std::sqrt(0.5);
        const auto p = decompose(RV{3, 1, 5}, haar, 1, Extension::symmetric);
        t.expect(p && close(p->approx, {4 * s, 10 * s}) && close(p->details[0], {2 * s, 0.0}),
                 "Haar of an odd length");
        for (auto mode : {Extension::zero, Extension::symmetric, Extension::periodic,
                          Extension::constant}) {
            for (const RV& x : {RV{2.5}, RV{1, 4, 2, 8, 5, 7, 1}}) {
                const auto q = decompose(x, d4, 3, mode);
                const auto y = q ? reconstruct(*q, d4) : Result<RV>{};
                t.expect(y && close(*y, x, 1e-9), "perfect reconstruction");
            }
        }
        const auto st = stationary_decompose(RV{1, 4, 2, 8, 5}, d4, 3);
        const auto sy = st ? stationary_reconstruct(*st, d4) : Result<RV>{};
        t.expect(sy && close(*sy, {1, 4, 2, 8, 5}, 1e-9), "stationary inverse");

        const RV v{3, -1, 0.5, -4};
        t.expect(apply_threshold(v, 1.0, Shrink::hard) == Result<RV>{RV{3, 0, 0, -4}}, "hard");
        t.expect(apply_threshold(v, 1.0, Shrink::soft) == Result<RV>{RV{2, 0, 0, -3}}, "soft");
        const auto sigma = noise_deviation(RV{1, -2, 3});
        t.expect(sigma && std::abs(*sigma - 2.0 / 0.6744897501960817) < 1e-12, "median deviation");
        const auto u = threshold_value(RV(8, 1.0), 2.0, Rule::universal);
        t.expect(u && std::abs(*u - 2.0 * std::sqrt(2.0 * std::log(8.0))) < 1e-12, "universal");
        // Risks: 4 at 0; at 0.1: 4 - 6 + 3 * 0.01 + 0.01 = -1.96.
        const auto sure = threshold_value(RV{0.1, -0.1, 0.1, 5.0}, 1.0, Rule::sure);
        t.expect(sure && std::abs(*sure - 0.1) < 1e-12, "SURE");
        // Mean square 5: signal deviation 2.
        const auto bayes = threshold_value(RV{1, 3}, 1.0, Rule::bayes);
        t.expect(bayes && std::abs(*bayes - 0.5) < 1e-12, "BayesShrink");

        RV noisy;
        RV clean;
        std::mt19937 engine(3);
        std::normal_distribution<double> gauss(0.0, 0.3);
        for (std::size_t n = 0; n < 512; ++n) {
            clean.push_back(n < 256 ? 1.0 : -1.0);
            noisy.push_back(clean.back() + gauss(engine));
        }
        const auto out = denoise(noisy, haar, 5, Rule::universal, Shrink::hard);
        double before = 0.0;
        double after = 0.0;
        for (std::size_t n = 0; out && n < 512; ++n) {
            before += std::pow(noisy[n] - clean[n], 2);
            after += std::pow((*out)[n] - clean[n], 2);
        }
        t.expect(out && after < 0.1 * before, "denoising a step");

        // A constant is cheapest fully decomposed; a single spike is cheapest left alone.
        const auto flat = best_basis(RV(8, 1.0), haar, 3);
        // Rounding residues of 1e-16 may split the silent bands further, at no cost.
        t.expect(flat && flat->nodes.front().level == 3 &&
                     std::abs(flat->cost + 8.0 * std::log(8.0)) < 1e-9,
                 "constant");
        const auto spike = best_basis(RV{0, 0, 1, 0, 0, 0, 0, 0}, haar, 3);
        t.expect(spike && spike->nodes.size() == 1 && spike->nodes[0].level == 0, "spike");
        const auto rebuilt = flat ? from_basis(*flat, haar) : Result<RV>{};
        t.expect(rebuilt && close(*rebuilt, RV(8, 1.0)), "basis inverts");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.wavelet_design")
        .test("construction", construction)
        .test("derivation", derivation)
        .test("lifting", lifting)
        .test("processing", processing)
        .run();
}
