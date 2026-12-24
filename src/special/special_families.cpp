// NimbleCAS special functions -- implementation unit for backlog BL-002b.
// @author Olumuyiwa Oluwasanmi
//
// Coulomb wave functions (DLMF 33), Weierstrass elliptic functions (DLMF 23), Mathieu
// functions (DLMF 28) and spheroidal wave functions (DLMF 30, Flammer normalization).
//
// Bodies of functions declared in special.cppm (the primary interface). Kept out of the
// interface so a change here recompiles one object (Code Policy Rule 72).
//
// HONESTY BOUNDARY: each family documents the parameter box in which its accuracy was
// measured; outside it, or where a run-time cancellation estimate shows that digits were
// lost, the function returns MathError::not_implemented instead of a value.

module nimblecas.special;

import std;
import nimblecas.core;
import nimblecas.spheroidal_functions;

namespace nimblecas {
namespace {

constexpr double kPiF = std::numbers::pi;
constexpr double kEps = std::numeric_limits<double>::epsilon();
// Largest accepted ratio (sum of |terms|) / |sum|: beyond it more than about three digits
// were cancelled, and a relative accuracy of 1e-12 can no longer be promised.
constexpr double kMaxCancel = 1e3;

[[nodiscard]] auto fail(MathError e) -> Result<double> { return make_error<double>(e); }

// A computed value: NaN and infinity never leave, and neither does a subnormal (which has
// lost relative precision).
[[nodiscard]] auto finish(double v) -> Result<double> {
    if (std::isnan(v)) {
        return fail(MathError::not_implemented);
    }
    if (std::isinf(v)) {
        return fail(MathError::overflow);
    }
    if (v != 0.0 && std::abs(v) < std::numeric_limits<double>::min()) {
        return fail(MathError::not_implemented);
    }
    return v;
}

// Running sum that remembers the size of its terms, for the cancellation estimate.
struct Sum {
    double value = 0.0;
    double magnitude = 0.0;

    auto add(double term) -> void {
        value += term;
        magnitude += std::abs(term);
    }
    // True when the sum is trustworthy relative to max(|value|, scale).
    [[nodiscard]] auto well_conditioned(double scale = 0.0) const -> bool {
        return magnitude <= kMaxCancel * std::max(std::abs(value), scale);
    }
};

// ---------------------------------------------------------------------------
// Taylor-series continuation of a2(x) w'' + a1(x) w' + a0(x) w = 0 with polynomial
// coefficients of degree <= 4, expanded about the current point.
// ---------------------------------------------------------------------------

using Poly = std::array<double, 5>;

struct LinearOde {
    Poly a2;
    Poly a1;
    Poly a0;
};

struct State {
    double w;
    double dw;
};

[[nodiscard]] auto taylor_step(const LinearOde& ode, State at, double h) -> Result<State> {
    // history holds c_{k} h^{k} for k = n+1, n, ..., n-4 (newest first).
    std::array<double, 6> history{at.dw * h, at.w, 0.0, 0.0, 0.0, 0.0};
    double value = at.w + at.dw * h;
    double slope = at.dw * h;
    int quiet = 0;
    for (int n = 0; n < 400; ++n) {
        double acc = 0.0;
        double hp = h;
        int k = 1;
        for (const auto& [a, d] : std::views::zip(ode.a2 | std::views::drop(1), history)) {
            acc += a * hp * static_cast<double>(n - k + 2) * static_cast<double>(n - k + 1) * d;
            hp *= h;
            ++k;
        }
        hp = h;
        k = 0;
        for (const auto& [a, d] : std::views::zip(ode.a1, history)) {
            acc += a * hp * static_cast<double>(n - k + 1) * d;
            hp *= h;
            ++k;
        }
        hp = h * h;
        for (const auto& [a, d] : std::views::zip(ode.a0, history | std::views::drop(1))) {
            acc += a * hp * d;
            hp *= h;
        }
        const double next =
            -acc / (ode.a2.front() * static_cast<double>(n + 2) * static_cast<double>(n + 1));
        std::shift_right(history.begin(), history.end(), 1);
        history.front() = next;
        value += next;
        slope += static_cast<double>(n + 2) * next;
        const bool small = std::abs(next) * static_cast<double>(n + 2) <=
                           0.25 * kEps * (std::abs(value) + std::abs(slope));
        quiet = small ? quiet + 1 : 0;
        if (quiet >= 6) {
            return State{value, slope / h};
        }
    }
    return make_error<State>(MathError::not_converged);
}

// Integrate from x0 down/up to x1. `local` gives the ODE about a point and the largest
// admissible step there.
template <class Local>
[[nodiscard]] auto integrate(const Local& local, State at, double x0, double x1) -> Result<State> {
    double x = x0;
    for (int iter = 0; iter < 20000; ++iter) {
        if (x == x1) {
            return at;
        }
        const auto [ode, max_step] = local(x);
        const bool last = std::abs(x1 - x) <= max_step;
        const double next = last ? x1 : x + std::copysign(max_step, x1 - x);
        const auto stepped = taylor_step(ode, at, next - x);
        if (!stepped) {
            return stepped;
        }
        at = *stepped;
        if (!std::isfinite(at.w) || !std::isfinite(at.dw)) {
            return make_error<State>(MathError::overflow);
        }
        x = next;
    }
    return make_error<State>(MathError::not_converged);
}

// ---------------------------------------------------------------------------
// DLMF 33: Coulomb wave functions (Steed / Barnett, with inward Taylor continuation)
// ---------------------------------------------------------------------------

constexpr int kCoulombMaxL = 50;
constexpr double kCoulombMaxEta = 50.0;
constexpr double kCoulombMinRho = 1e-6;
constexpr double kCoulombMaxRho = 500.0;

struct Cf1 {
    double f;     // F'/F
    double sign;  // sign of F
};

[[nodiscard]] auto coulomb_cf1(int ell, double eta, double rho) -> Result<Cf1> {
    constexpr double kTiny = 1e-290;
    double k = static_cast<double>(ell) + 1.0;
    double f = k / rho + eta / k;
    if (f == 0.0) {
        f = kTiny;
    }
    double c = f;
    double d = 0.0;
    double sign = 1.0;
    for (int iter = 0; iter < 200000; ++iter) {
        const double a = -(1.0 + (eta / k) * (eta / k));
        const double b = (2.0 * k + 1.0) * (1.0 / rho + eta / (k * (k + 1.0)));
        d = b + a * d;
        d = d == 0.0 ? kTiny : d;
        c = b + a / c;
        c = c == 0.0 ? kTiny : c;
        d = 1.0 / d;
        const double delta = c * d;
        f *= delta;
        if (d < 0.0) {
            sign = -sign;
        }
        if (std::abs(delta - 1.0) <= 2.0 * kEps && k > rho) {
            return Cf1{f, sign};
        }
        k += 1.0;
    }
    return make_error<Cf1>(MathError::not_converged);
}

// p + i q = H+'/H+.
[[nodiscard]] auto coulomb_cf2(int ell, double eta, double rho) -> Result<std::complex<double>> {
    using C = std::complex<double>;
    constexpr double kTiny = 1e-290;
    const double l = static_cast<double>(ell);
    C a{-l, eta};
    C b{l + 1.0, eta};
    C den{2.0 * (rho - eta), 2.0};
    C d = 1.0 / den;
    C frac = a * b * d;
    // Modified Lentz on ab / (b0 + (a+1)(b+1) / (b1 + ...)).
    C c{1.0 / kTiny, 0.0};
    for (int iter = 0; iter < 100000; ++iter) {
        a += 1.0;
        b += 1.0;
        den += C{0.0, 2.0};
        const C num = a * b;
        C dd = den + num * d;
        dd = std::abs(dd) < kTiny ? C{kTiny, 0.0} : dd;
        d = 1.0 / dd;
        c = den + num / c;
        c = std::abs(c) < kTiny ? C{kTiny, 0.0} : c;
        const C ratio = c * d;
        frac *= ratio;
        if (std::abs(ratio - 1.0) <= 2.0 * kEps) {
            return C{0.0, 1.0 - eta / rho} + C{0.0, 1.0 / rho} * frac;
        }
    }
    return make_error<C>(MathError::not_converged);
}

[[nodiscard]] auto coulomb_steed(int ell, double eta, double rho) -> Result<CoulombWave> {
    const auto cf1 = coulomb_cf1(ell, eta, rho);
    if (!cf1) {
        return make_error<CoulombWave>(cf1.error());
    }
    const auto cf2 = coulomb_cf2(ell, eta, rho);
    if (!cf2) {
        return make_error<CoulombWave>(cf2.error());
    }
    const double p = cf2->real();
    const double q = cf2->imag();
    if (!(q > 0.0)) {
        return make_error<CoulombWave>(MathError::not_implemented);
    }
    const double gamma = (cf1->f - p) / q;
    const double fv = cf1->sign / (std::sqrt(q) * std::hypot(1.0, gamma));
    return CoulombWave{fv, cf1->f * fv, gamma * fv, (p * gamma - q) * fv};
}

// ---------------------------------------------------------------------------
// DLMF 23: Weierstrass functions
// ---------------------------------------------------------------------------

struct Lattice {
    bool three_roots;  // discriminant > 0
    double e_shift;    // e3 (three roots) or e2 (one real root)
    double scale;      // e1 - e3, or H
    double m;          // Jacobi parameter
    double m1;         // 1 - m, computed without cancellation
    double omega;      // real half period
};

struct Jacobi {
    double sn;
    double cn;
    double dn;
};

// Bulirsch's descending Landen scheme, driven by the complementary parameter m1 = 1 - m.
[[nodiscard]] auto sncndn(double u, double m1) -> Jacobi {
    // The leading terms of DLMF 22.10.4-22.10.6 are exact to rounding here, and cot(u) below
    // would overflow for the smallest u.
    if (u * u * std::max(1.0, std::abs(m1)) < 1e-18) {
        return Jacobi{u, 1.0, 1.0};
    }
    double a = 1.0;
    double emc = m1;
    double c = 1.0;
    std::vector<std::pair<double, double>> chain;
    for (int i = 0; i < 24; ++i) {
        const double root = std::sqrt(emc);
        chain.emplace_back(a, root);
        c = 0.5 * (a + root);
        if (std::abs(a - root) <= 1e-8 * a) {
            break;
        }
        emc = root * a;
        a = c;
    }
    const double phase = c * u;
    double sn = std::sin(phase);
    double cn = std::cos(phase);
    double dn = 1.0;
    if (sn != 0.0) {
        double aa = cn / sn;
        double cc = c * aa;
        for (const auto& [am, root] : chain | std::views::reverse) {
            aa *= cc;
            cc *= dn;
            dn = (root + aa) / (am + aa);
            aa = cc / am;
        }
        const double norm = 1.0 / std::hypot(cc, 1.0);
        sn = std::signbit(sn) ? -norm : norm;
        cn = cc * sn;
    }
    return Jacobi{sn, cn, dn};
}

// Jacobi epsilon E(am(u), m) for |u| <= 2K, from the Jacobi values at u. Every term of the
// DLMF 19.25.10 form is non-negative.
[[nodiscard]] auto epsilon_of(const Jacobi& j, double m, double m1) -> Result<double> {
    const double s = std::abs(j.sn);
    const double c2 = j.cn * j.cn;
    const double y = c2 + m1 * s * s;
    const auto rf = carlson_rf(c2, y, 1.0);
    if (!rf) {
        return rf;
    }
    const auto rd = carlson_rd(c2, 1.0, y);
    if (!rd) {
        return rd;
    }
    double e = m1 * s * *rf + m * m1 / 3.0 * s * s * s * *rd + m * s * std::abs(j.cn) / std::sqrt(y);
    if (j.cn < 0.0) {
        const auto zero_rd = carlson_rd(0.0, 1.0, m1);
        const auto zero_rf = carlson_rf(0.0, m1, 1.0);
        if (!zero_rd || !zero_rf) {
            return fail(MathError::not_converged);
        }
        const double complete = m1 * *zero_rf + m * m1 / 3.0 * *zero_rd;
        e = 2.0 * complete - e;
    }
    return std::signbit(j.sn) ? -e : e;
}

[[nodiscard]] auto make_lattice(WeierstrassInvariants inv) -> Result<Lattice> {
    const double g2 = inv.g2;
    const double g3 = inv.g3;
    if (!std::isfinite(g2) || !std::isfinite(g3)) {
        return make_error<Lattice>(MathError::domain_error);
    }
    if (std::abs(g2) > 1e40 || std::abs(g3) > 1e60 ||
        (std::abs(g2) < 1e-40 && std::abs(g3) < 1e-60 && (g2 != 0.0 || g3 != 0.0))) {
        return make_error<Lattice>(MathError::not_implemented);
    }
    // Discriminant g2^3 - 27 g3^2 with the rounding errors of the products recovered.
    const double s2 = g2 * g2;
    const double s2e = std::fma(g2, g2, -s2);
    const double cube = s2 * g2;
    const double cube_e = std::fma(s2, g2, -cube) + s2e * g2;
    const double t = g3 * g3;
    const double te = std::fma(g3, g3, -t);
    const double tt = 27.0 * t;
    const double tt_e = std::fma(27.0, t, -tt) + 27.0 * te;
    const double disc = (cube - tt) + (cube_e - tt_e);
    const double size = std::abs(cube) + std::abs(tt);
    if (disc == 0.0) {
        return make_error<Lattice>(MathError::domain_error);
    }
    if (std::abs(disc) < 1e-6 * size) {
        return make_error<Lattice>(MathError::not_implemented);  // nearly degenerate lattice
    }
    Lattice lat{};
    lat.three_roots = disc > 0.0;
    if (lat.three_roots) {
        // Trigonometric roots; all three differences are positive sines (no cancellation).
        const double r = std::sqrt(g2 / 3.0);
        const double theta = std::atan2(std::sqrt(disc), std::sqrt(27.0) * g3) / 3.0;
        const double co_theta = std::atan2(std::sqrt(disc), -std::sqrt(27.0) * g3) / 3.0;
        const double big = std::sin(theta + kPiF / 3.0);
        lat.scale = std::sqrt(3.0) * r * big;
        lat.m = std::sin(theta) / big;
        lat.m1 = std::sin(co_theta) / big;
        // e3 = -(e1 - e3 + e2 - e3) / 3
        lat.e_shift = -lat.scale * (1.0 + lat.m) / 3.0;
    } else {
        const double root = std::sqrt(-disc / 1728.0);
        const double a = std::cbrt(g3 / 8.0 + std::copysign(root, g3));
        const double b = g2 / (12.0 * a);
        const double e2 = g2 >= 0.0 ? a + b : (g3 / 4.0) / (a * a - a * b + b * b);
        const double h = std::sqrt(3.0 * (a * a + a * b + b * b));
        const double larger = 0.5 + 0.75 * std::abs(e2) / h;
        const double product = 3.0 * (a - b) * (a - b) / (16.0 * h * h);
        const double smaller = product / larger;
        lat.e_shift = e2;
        lat.scale = h;
        lat.m = e2 > 0.0 ? smaller : larger;
        lat.m1 = e2 > 0.0 ? larger : smaller;
    }
    const auto agm_value = agm(1.0, std::sqrt(lat.m1));
    if (!agm_value) {
        return make_error<Lattice>(agm_value.error());
    }
    lat.omega = kPiF / (2.0 * *agm_value) / std::sqrt(lat.scale);
    return lat;
}

struct Reduced {
    Lattice lat;
    double z;       // z - 2 n omega, in [-omega, omega]
    double n;       // number of real periods removed
    Jacobi jac;     // Jacobi values at the reduced argument
};

// Reduction modulo the real period and the lattice-point / precision checks.
[[nodiscard]] auto reduce(double z, WeierstrassInvariants inv) -> Result<Reduced> {
    if (!std::isfinite(z)) {
        return make_error<Reduced>(MathError::domain_error);
    }
    const auto lat = make_lattice(inv);
    if (!lat) {
        return make_error<Reduced>(lat.error());
    }
    const double period = 2.0 * lat->omega;
    const double n = std::nearbyint(z / period);
    if (std::abs(n) > 100.0) {
        return make_error<Reduced>(MathError::not_implemented);  // phase precision
    }
    const double zr = std::fma(-n, period, z);
    if (z == 0.0 || std::abs(zr) <= 1e-12 * std::abs(z)) {
        return make_error<Reduced>(MathError::domain_error);  // lattice point
    }
    if (n != 0.0 && std::abs(zr) < 2e-3 * std::abs(z)) {
        return make_error<Reduced>(MathError::not_implemented);  // too near a remote pole
    }
    const double u = lat->three_roots ? std::sqrt(lat->scale) * zr
                                      : 2.0 * std::sqrt(lat->scale) * zr;
    return Reduced{*lat, zr, n, sncndn(u, lat->m1)};
}

// 1 - cn(u) without cancellation.
[[nodiscard]] auto one_minus_cn(const Jacobi& j) -> double {
    return j.cn > 0.0 ? j.sn * j.sn / (1.0 + j.cn) : 1.0 - j.cn;
}

// zeta at a point whose Jacobi values are j (DLMF 23.6 / A&S 18.9 in Jacobi form).
[[nodiscard]] auto zeta_core(const Lattice& lat, double z, const Jacobi& j) -> Result<double> {
    const auto eps = epsilon_of(j, lat.m, lat.m1);
    if (!eps) {
        return eps;
    }
    const double root = std::sqrt(lat.scale);
    if (lat.three_roots) {
        const double e1 = lat.e_shift + lat.scale;
        return -e1 * z + root * (*eps + j.cn * j.dn / j.sn);
    }
    return -(lat.e_shift + lat.scale) * z + root * (*eps + j.sn * j.dn / one_minus_cn(j));
}

// eta = zeta(omega).
[[nodiscard]] auto zeta_half_period(const Lattice& lat) -> Result<double> {
    const Jacobi at = lat.three_roots ? Jacobi{1.0, 0.0, std::sqrt(lat.m1)}
                                      : Jacobi{0.0, -1.0, 1.0};
    if (lat.three_roots) {
        return zeta_core(lat, lat.omega, at);
    }
    // u = 2K: E(am u) = 2 E(m) and the sn term vanishes.
    const auto rf = carlson_rf(0.0, lat.m1, 1.0);
    const auto rd = carlson_rd(0.0, 1.0, lat.m1);
    if (!rf || !rd) {
        return fail(MathError::not_converged);
    }
    const double complete = lat.m1 * *rf + lat.m * lat.m1 / 3.0 * *rd;
    return -(lat.e_shift + lat.scale) * lat.omega + std::sqrt(lat.scale) * 2.0 * complete;
}

// ---------------------------------------------------------------------------
// Symmetric tridiagonal eigenproblem: Sturm bisection + twisted factorization
// ---------------------------------------------------------------------------

struct Tridiagonal {
    std::vector<double> diag;
    std::vector<double> off;  // one shorter than diag
};

[[nodiscard]] auto nonzero(double x) -> double { return x == 0.0 ? 1e-290 : x; }

// Forward (L D L^T) pivots of T - x I.
[[nodiscard]] auto pivots(std::span<const double> diag, std::span<const double> off, double x)
    -> std::vector<double> {
    std::vector<double> out;
    out.reserve(diag.size());
    double q = nonzero(diag.front() - x);
    out.push_back(q);
    for (const auto& [d, e] : std::views::zip(diag.subspan(1), off)) {
        q = nonzero(d - x - e * (e / q));
        out.push_back(q);
    }
    return out;
}

// The k-th smallest eigenvalue (k = 0, 1, ...).
[[nodiscard]] auto eigenvalue(const Tridiagonal& t, std::size_t k) -> double {
    const auto [lo_it, hi_it] = std::ranges::minmax_element(t.diag);
    double radius = 0.0;
    for (const double e : t.off) {
        radius = std::max(radius, 2.0 * std::abs(e));
    }
    double lo = *lo_it - radius - 1.0;
    double hi = *hi_it + radius + 1.0;
    for (int iter = 0; iter < 2200; ++iter) {
        const double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) {
            break;
        }
        const auto p = pivots(t.diag, t.off, mid);
        const auto below = std::ranges::count_if(p, [](double v) { return v < 0.0; });
        if (static_cast<std::size_t>(below) > k) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return 0.5 * (lo + hi);
}

// Eigenvector as neighbour ratios around the twist index, each with high relative
// accuracy: down = v[i] / v[i+1] for i < twist (nearest the twist last), up = v[i+1] / v[i]
// for i >= twist (nearest the twist first).
struct Twisted {
    std::vector<double> down;
    std::vector<double> up;
};

[[nodiscard]] auto twisted(const Tridiagonal& t, double lambda) -> Twisted {
    const auto forward = pivots(t.diag, t.off, lambda);
    std::vector<double> rdiag(t.diag.rbegin(), t.diag.rend());
    std::vector<double> roff(t.off.rbegin(), t.off.rend());
    auto backward = pivots(rdiag, roff, lambda);
    std::ranges::reverse(backward);
    std::size_t twist = 0;
    double best = std::numeric_limits<double>::infinity();
    std::size_t i = 0;
    for (const auto& [f, b, d] : std::views::zip(forward, backward, t.diag)) {
        const double gamma = std::abs(f + b - (d - lambda));
        if (gamma < best) {
            best = gamma;
            twist = i;
        }
        ++i;
    }
    Twisted out;
    for (const auto& [e, f] : std::views::zip(t.off, forward) | std::views::take(twist)) {
        out.down.push_back(-e / f);
    }
    for (const auto& [e, b] :
         std::views::zip(t.off, backward | std::views::drop(1)) | std::views::drop(twist)) {
        out.up.push_back(-e / b);
    }
    return out;
}

// ---------------------------------------------------------------------------
// DLMF 28: Mathieu functions
// ---------------------------------------------------------------------------

constexpr int kMathieuMaxN = 60;
constexpr double kMathieuMaxQ = 400.0;

struct MathieuClass {
    bool cosine;
    int first;  // lowest harmonic: 0, 1 (cos) or 1, 2 (sin)
    std::size_t k;  // eigenvalue index within the class
};

[[nodiscard]] auto mathieu_class(bool cosine, int n) -> MathieuClass {
    const bool odd = n % 2 != 0;
    const int first = odd ? 1 : (cosine ? 0 : 2);
    return MathieuClass{cosine, first, static_cast<std::size_t>((n - first) / 2)};
}

[[nodiscard]] auto mathieu_matrix(const MathieuClass& cls, double q) -> Tridiagonal {
    const auto size = cls.k + 40 + static_cast<std::size_t>(2.0 * std::sqrt(std::abs(q)));
    Tridiagonal t;
    for (std::size_t j = 0; j < size; ++j) {
        const double h = static_cast<double>(cls.first) + 2.0 * static_cast<double>(j);
        t.diag.push_back(h * h);
    }
    t.off.assign(size - 1, q);
    if (cls.first == 0) {
        t.off.front() = std::numbers::sqrt2 * q;
    }
    if (cls.first == 1) {
        t.diag.front() += cls.cosine ? q : -q;
    }
    return t;
}

[[nodiscard]] auto mathieu_check(int n, double q, int min_n) -> std::optional<MathError> {
    if (n < min_n || !std::isfinite(q)) {
        return MathError::domain_error;
    }
    if (n > kMathieuMaxN || std::abs(q) > kMathieuMaxQ) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

struct MathieuSolution {
    double a;
    std::vector<double> coeff;  // A_h or B_h for h = first, first + 2, ...
};

[[nodiscard]] auto mathieu_solve(const MathieuClass& cls, double q) -> MathieuSolution {
    const auto t = mathieu_matrix(cls, q);
    const double a = eigenvalue(t, cls.k);
    const auto ratios = twisted(t, a);
    std::vector<double> v;
    double x = 1.0;
    for (const double r : ratios.down | std::views::reverse) {
        x *= r;
        v.push_back(x);
    }
    std::ranges::reverse(v);
    v.push_back(1.0);
    x = 1.0;
    for (const double r : ratios.up) {
        x *= r;
        v.push_back(x);
    }
    double norm = 0.0;
    for (const double value : v) {
        norm = std::hypot(norm, value);
    }
    for (double& value : v) {
        value /= norm;
    }
    if (cls.first == 0) {
        v.front() /= std::numbers::sqrt2;  // the matrix works with sqrt(2) A_0
    }
    // Sign (DLMF 28.2): ce(0) > 0, se'(0) > 0. For q > 0 the value at x = 0 may be
    // exponentially small, so it is fixed at x = pi/2, where the sign is (-1)^k.
    double probe = 0.0;
    double alternate = 1.0;
    double h = static_cast<double>(cls.first);
    for (const double value : v) {
        // Derivative-type probes (ce odd, se even, and se at x = 0) carry the harmonic.
        const bool harmonic = q > 0.0 ? cls.cosine == (cls.first == 1) : !cls.cosine;
        const double weight = harmonic ? h : 1.0;
        probe += (q > 0.0 ? alternate : 1.0) * weight * value;
        alternate = -alternate;
        h += 2.0;
    }
    const bool want_negative = q > 0.0 && cls.k % 2 != 0;
    if ((probe < 0.0) != want_negative) {
        for (double& value : v) {
            value = -value;
        }
    }
    return MathieuSolution{a, std::move(v)};
}

[[nodiscard]] auto mathieu_value(bool cosine, int n, double q, double x) -> Result<double> {
    if (const auto e = mathieu_check(n, q, cosine ? 0 : 1)) {
        return fail(*e);
    }
    if (!std::isfinite(x)) {
        return fail(MathError::domain_error);
    }
    if (std::abs(x) > 1e3) {
        return fail(MathError::not_implemented);  // phase precision
    }
    const auto cls = mathieu_class(cosine, n);
    const auto sol = mathieu_solve(cls, q);
    const double xr = std::remainder(x, 2.0 * kPiF);
    Sum sum;
    double h = static_cast<double>(cls.first);
    for (const double c : sol.coeff) {
        sum.add(c * (cosine ? std::cos(h * xr) : std::sin(h * xr)));
        h += 2.0;
    }
    // Where the solution is evanescent it is small and must be resolved relatively.
    const bool evanescent = sol.a - 2.0 * q * std::cos(2.0 * xr) < 0.0;
    if (evanescent && !sum.well_conditioned()) {
        return fail(MathError::not_implemented);
    }
    return finish(sum.value);
}

// J_0(x) ... J_nmax(x) by Miller's backward recurrence, x > 0.
[[nodiscard]] auto bessel_orders(double x, std::size_t nmax) -> std::vector<double> {
    const double top = std::max(static_cast<double>(nmax), x);
    const auto start = static_cast<std::size_t>(top + 30.0 + 8.0 * std::sqrt(top));
    std::vector<double> down;  // J_start, J_start-1, ..., J_0
    down.reserve(start + 1);
    double above = 0.0;
    double here = 1e-200;
    down.push_back(here);
    double norm = start % 2 == 0 ? 2.0 * here : 0.0;
    for (std::size_t n = start; n > 0; --n) {
        double below = 2.0 * static_cast<double>(n) / x * here - above;
        above = here;
        here = below;
        down.push_back(here);
        if ((n - 1) % 2 == 0) {
            norm += (n == 1 ? 1.0 : 2.0) * here;
        }
        if (std::abs(here) > 1e200) {
            constexpr double kShrink = 1e-200;
            here *= kShrink;
            above *= kShrink;
            norm *= kShrink;
            for (double& v : down) {
                v *= kShrink;
            }
        }
    }
    std::ranges::reverse(down);
    down.resize(nmax + 1);
    for (double& v : down) {
        v /= norm;
    }
    return down;
}

// Mc^(1) / Ms^(1) by the Bessel-product series (DLMF 28.24).
[[nodiscard]] auto mathieu_radial(bool cosine, int n, double q, double x) -> Result<double> {
    if (const auto e = mathieu_check(n, q, cosine ? 0 : 1)) {
        return fail(*e);
    }
    if (!(q > 0.0) || !std::isfinite(x)) {
        return fail(MathError::domain_error);
    }
    const double h = std::sqrt(q);
    const double ax = std::abs(x);
    if (q < 1e-8 || ax > 30.0 || h * std::exp(ax) > 1000.0) {
        return fail(MathError::not_implemented);
    }
    if (!cosine && x == 0.0) {
        return 0.0;  // Ms is odd
    }
    const double u1 = h * std::exp(-ax);
    const double u2 = h * std::exp(ax);
    const auto cls = mathieu_class(cosine, n);
    const auto sol = mathieu_solve(cls, q);
    const auto largest = std::ranges::max_element(
        sol.coeff, {}, [](double v) { return std::abs(v); });
    const auto s = static_cast<std::size_t>(largest - sol.coeff.begin());
    const std::size_t shift = static_cast<std::size_t>(cls.first);
    const std::size_t nmax = sol.coeff.size() + s + shift;
    const auto j1 = bessel_orders(u1, nmax);
    const auto j2 = bessel_orders(u2, nmax);
    const auto signed_order = [](std::span<const double> j, std::size_t l,
                                 std::size_t s_index) -> double {
        const std::size_t order = l >= s_index ? l - s_index : s_index - l;
        const double v = j.subspan(order).front();
        return (l < s_index && order % 2 != 0) ? -v : v;
    };
    Sum sum;
    std::size_t l = 0;
    for (const double c : sol.coeff) {
        const std::size_t high = l + s + shift;
        const double hi1 = std::span{j1}.subspan(high).front();
        const double hi2 = std::span{j2}.subspan(high).front();
        const double first = signed_order(j1, l, s) * hi2;
        const double second = hi1 * signed_order(j2, l, s);
        const double sign = l % 2 == 0 ? 1.0 : -1.0;
        const double ratio = sign * c / *largest;
        sum.add(ratio * first);
        sum.add((cosine ? ratio : -ratio) * second);
        ++l;
    }
    const double epsilon = (cls.first == 0 && s == 0) ? 2.0 : 1.0;
    // In the oscillatory region the natural amplitude is sqrt(2 / (pi u2)).
    const bool oscillatory = sol.a < 2.0 * q * std::cosh(2.0 * ax);
    const double amplitude = oscillatory ? std::sqrt(2.0 / (kPiF * u2)) : 0.0;
    if (!sum.well_conditioned(amplitude * epsilon) ||
        std::abs(sum.magnitude) < 1e-280) {
        return fail(MathError::not_implemented);
    }
    double value = sum.value / epsilon;
    if (cls.k % 2 != 0) {
        value = -value;
    }
    if (!cosine && x < 0.0) {
        value = -value;  // Ms is odd, Mc even
    }
    return finish(value);
}

// ---------------------------------------------------------------------------
// DLMF 30: spheroidal wave functions
// ---------------------------------------------------------------------------

constexpr int kSpheroidalMaxM = 10;
constexpr int kSpheroidalMaxDegree = 20;  // n - m
constexpr double kSpheroidalMaxC = 20.0;

// A double with a separate binary exponent, for products that would over/underflow.
struct Scaled {
    double mant = 0.0;
    int exp = 0;
};

[[nodiscard]] auto scaled(double v, int exp = 0) -> Scaled {
    int e = 0;
    const double m = std::frexp(v, &e);
    return Scaled{m, m == 0.0 ? 0 : e + exp};
}

[[nodiscard]] auto operator*(Scaled a, Scaled b) -> Scaled {
    return scaled(a.mant * b.mant, a.exp + b.exp);
}

struct ScaledSum {
    Sum sum;
    int exp = std::numeric_limits<int>::min();

    auto add(Scaled t) -> void {
        if (t.mant == 0.0) {
            return;
        }
        if (t.exp > exp) {
            if (exp != std::numeric_limits<int>::min()) {
                sum.value = std::ldexp(sum.value, exp - t.exp);
                sum.magnitude = std::ldexp(sum.magnitude, exp - t.exp);
            }
            exp = t.exp;
        }
        sum.add(std::ldexp(t.mant, t.exp - exp));
    }
    [[nodiscard]] auto total() const -> Scaled {
        return sum.magnitude == 0.0 ? Scaled{} : scaled(sum.value, exp);
    }
};

struct Spheroidal {
    int m;
    int n;
    double c;
    double sigma;  // +1 oblate, -1 prolate
    double lambda;
    std::vector<Scaled> d;  // d_r for r = parity, parity + 2, ... (arbitrary common factor)
};

[[nodiscard]] auto spheroidal_check(SpheroidalIndex idx, double c) -> std::optional<MathError> {
    if (idx.m < 0 || idx.n < idx.m || !std::isfinite(c) || c < 0.0) {
        return MathError::domain_error;
    }
    if (idx.m > kSpheroidalMaxM || idx.n - idx.m > kSpheroidalMaxDegree || c > kSpheroidalMaxC) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

[[nodiscard]] auto spheroidal_solve(SpheroidalIndex idx, double c, double sigma) -> Spheroidal {
    const double c2 = -sigma * c * c;  // prolate +c^2, oblate -c^2
    const int parity = (idx.n - idx.m) % 2;
    const auto k = static_cast<std::size_t>((idx.n - idx.m) / 2);
    const auto size = k + 40 + static_cast<std::size_t>(c);
    const double m = idx.m;
    Tridiagonal t;
    std::vector<double> back;  // d_{r+2}/d_r = (v_{i+1}/v_i) * back_i
    for (std::size_t i = 0; i < size; ++i) {
        const double r = parity + 2.0 * static_cast<double>(i);
        const double l = m + r;
        t.diag.push_back(l * (l + 1.0) + c2 * (2.0 * l * (l + 1.0) - 2.0 * m * m - 1.0) /
                                              ((2.0 * l - 1.0) * (2.0 * l + 3.0)));
        const double a = (2.0 * m + r + 2.0) * (2.0 * m + r + 1.0) /
                         ((2.0 * l + 3.0) * (2.0 * l + 5.0));
        const double g = (r + 2.0) * (r + 1.0) / ((2.0 * l + 1.0) * (2.0 * l + 3.0));
        t.off.push_back(c2 * std::sqrt(a * g));
        back.push_back(std::sqrt(g / a));
    }
    t.off.pop_back();
    back.pop_back();
    const double lambda = eigenvalue(t, k);
    const auto ratios = twisted(t, lambda);
    std::vector<Scaled> d;
    d.reserve(size);
    Scaled x = scaled(1.0);
    const auto split = back.begin() + static_cast<std::ptrdiff_t>(ratios.down.size());
    for (const auto& [r, w] : std::views::zip(ratios.down | std::views::reverse,
                                              std::ranges::subrange(back.begin(), split) |
                                                  std::views::reverse)) {
        x = x * scaled(r / w);
        d.push_back(x);
    }
    std::ranges::reverse(d);
    d.push_back(scaled(1.0));
    x = scaled(1.0);
    for (const auto& [r, w] :
         std::views::zip(ratios.up, std::ranges::subrange(split, back.end()))) {
        x = x * scaled(r * w);
        d.push_back(x);
    }
    return Spheroidal{idx.m, idx.n, c, sigma, lambda, std::move(d)};
}

// Ferrers P_l^m(x) for l = m, m+1, ..., m+count-1 WITHOUT the Condon-Shortley phase
// (P_m^m > 0), which is the sign convention of the spheroidal angular functions in scipy.
[[nodiscard]] auto legendre_column(int m, double x, std::size_t count) -> std::vector<double> {
    double pmm = 1.0;
    const double s = std::sqrt((1.0 - x) * (1.0 + x));
    for (int i = 1; i <= m; ++i) {
        pmm *= (2.0 * i - 1.0) * s;
    }
    std::vector<double> out;
    out.reserve(count);
    double prev = 0.0;
    double here = pmm;
    for (std::size_t i = 0; i < count; ++i) {
        out.push_back(here);
        const double l = m + static_cast<double>(i);
        const double next = ((2.0 * l + 1.0) * x * here - (l + m) * prev) / (l - m + 1.0);
        prev = here;
        here = next;
    }
    return out;
}

[[nodiscard]] auto spheroidal_angular(SpheroidalIndex idx, double c, double eta, double sigma)
    -> Result<double> {
    if (const auto e = spheroidal_check(idx, c)) {
        return fail(*e);
    }
    if (!std::isfinite(eta) || !(std::abs(eta) < 1.0)) {
        return fail(MathError::domain_error);
    }
    const auto sol = spheroidal_solve(idx, c, sigma);
    const int parity = (idx.n - idx.m) % 2;
    const std::size_t count = 2 * sol.d.size() + 2;
    const auto at_eta = legendre_column(idx.m, eta, count);
    const auto at_zero = legendre_column(idx.m, 0.0, count);
    // For odd n - m the normalization is on the derivative: P_l^m'(0) = (l + m) P_{l-1}^m(0).
    std::vector<double> reference;
    if (parity == 0) {
        reference = at_zero;
    } else {
        reference.push_back(0.0);
        double l = idx.m + 1.0;
        for (const double p : at_zero | std::views::take(count - 1)) {
            reference.push_back((l + idx.m) * p);
            l += 1.0;
        }
    }
    ScaledSum value;
    ScaledSum norm;
    std::size_t r = static_cast<std::size_t>(parity);
    for (const Scaled& d : sol.d) {
        value.add(d * scaled(std::span{at_eta}.subspan(r).front()));
        norm.add(d * scaled(std::span{reference}.subspan(r).front()));
        r += 2;
    }
    const double target =
        std::span{reference}.subspan(static_cast<std::size_t>(idx.n - idx.m)).front();
    if (!norm.sum.well_conditioned() || norm.sum.value == 0.0) {
        return fail(MathError::not_implemented);
    }
    const Scaled total = value.total();
    const Scaled den = norm.total();
    const double result = std::ldexp(total.mant / den.mant * target, total.exp - den.exp);
    // Oscillatory region: accuracy relative to the normalization at the origin.
    const bool evanescent =
        sol.lambda + sigma * c * c * eta * eta - idx.m * idx.m / ((1.0 - eta) * (1.0 + eta)) < 0.0;
    // An exact zero has no exponent to scale by, and nothing to verify.
    const double scale = evanescent || value.sum.magnitude == 0.0
                             ? 0.0
                             : std::abs(std::ldexp(den.mant, den.exp - value.exp)) *
                                          (parity == 0 ? 1.0 : 1.0 / (idx.n + 1.0));
    if (value.sum.magnitude != 0.0 && !value.sum.well_conditioned(scale)) {
        return fail(MathError::not_implemented);
    }
    return finish(result);
}

// Spherical Bessel j_l(x), l = 0..lmax, by Miller's recurrence (x > 0).
[[nodiscard]] auto spherical_j_orders(double x, std::size_t lmax) -> std::vector<Scaled> {
    const double top = std::max(static_cast<double>(lmax), x);
    const auto start = static_cast<std::size_t>(top + 30.0 + 8.0 * std::sqrt(top));
    std::vector<Scaled> down;
    down.reserve(start + 1);
    double above = 0.0;
    double here = 1.0;
    int exp = 0;
    down.push_back(scaled(here));
    for (std::size_t l = start; l > 0; --l) {
        const double below = (2.0 * static_cast<double>(l) + 1.0) / x * here - above;
        above = here;
        here = below;
        down.push_back(scaled(here, exp));
        if (std::abs(here) > 0x1p400) {
            here *= 0x1p-400;
            above *= 0x1p-400;
            exp += 400;
        }
    }
    std::ranges::reverse(down);
    const double j0 = std::sin(x) / x;
    const double j1 = (j0 - std::cos(x)) / x;
    const bool use_j0 = std::abs(j0) >= std::abs(j1) || x < 1.0;
    const Scaled pivot = use_j0 ? down.front() : *std::next(down.begin());
    const Scaled truth = scaled(use_j0 ? j0 : j1);
    down.resize(lmax + 1);
    for (Scaled& v : down) {
        v = scaled(v.mant / pivot.mant * truth.mant, v.exp - pivot.exp + truth.exp);
    }
    return down;
}

// Spherical Bessel y_l(x), l = 0..lmax, by upward recurrence (stable).
[[nodiscard]] auto spherical_y_orders(double x, std::size_t lmax) -> std::vector<Scaled> {
    std::vector<Scaled> out;
    out.reserve(lmax + 1);
    double prev = -std::cos(x) / x;
    double here = (prev - std::sin(x)) / x;
    int exp = 0;
    out.push_back(scaled(prev));
    for (std::size_t l = 1; l <= lmax; ++l) {
        out.push_back(scaled(here, exp));
        const double next = (2.0 * static_cast<double>(l) + 1.0) / x * here - prev;
        prev = here;
        here = next;
        if (std::abs(here) > 0x1p400) {
            here *= 0x1p-400;
            prev *= 0x1p-400;
            exp += 400;
        }
    }
    return out;
}

// xi^2 + sigma, factored for the prolate case so that it keeps full precision as xi -> 1.
[[nodiscard]] auto radial_p(double sigma, double xi) -> double {
    return sigma < 0.0 ? (xi - 1.0) * (xi + 1.0) : xi * xi + 1.0;
}

// R^(kind) and its xi-derivative from the spherical Bessel expansion (xi > 0; kind 2
// converges only for xi > 1).
[[nodiscard]] auto radial_series(const Spheroidal& sol, double xi, int kind) -> Result<State> {
    const int parity = (sol.n - sol.m) % 2;
    const double x = sol.c * xi;
    const std::size_t lmax = static_cast<std::size_t>(sol.m) + 2 * sol.d.size() + 2;
    const auto z = kind == 1 ? spherical_j_orders(x, lmax) : spherical_y_orders(x, lmax);
    ScaledSum value;
    ScaledSum slope;
    ScaledSum norm;
    // weight_r = (2m+r)!/r!
    Scaled weight = scaled(1.0);
    for (int i = 1; i <= 2 * sol.m + parity; ++i) {
        weight = weight * scaled(static_cast<double>(i));
    }
    double r = parity;
    double sign = ((parity - (sol.n - sol.m)) / 2) % 2 == 0 ? 1.0 : -1.0;
    auto order = static_cast<std::size_t>(sol.m + parity);
    double last = 0.0;
    int last_exp = 0;
    for (const Scaled& d : sol.d) {
        const Scaled dw = d * weight;
        const auto pair = std::span{z}.subspan(order, 2);
        const Scaled here = pair.front();
        const Scaled up = pair.back();
        const Scaled term = dw * here * scaled(sign);
        value.add(term);
        slope.add(term * scaled(static_cast<double>(order) / x));
        slope.add(dw * up * scaled(-sign));
        norm.add(dw);
        last = term.mant;
        last_exp = term.exp;
        const double m2 = 2.0 * sol.m;
        weight = weight * scaled((m2 + r + 2.0) * (m2 + r + 1.0) / ((r + 2.0) * (r + 1.0)));
        r += 2.0;
        sign = -sign;
        order += 2;
    }
    const Scaled total = value.total();
    const Scaled dtotal = slope.total();
    const Scaled den = norm.total();
    if (den.mant == 0.0 || !norm.sum.well_conditioned()) {
        return make_error<State>(MathError::not_implemented);
    }
    // Truncation: the last retained term must be negligible.
    if (total.mant != 0.0 &&
        std::abs(std::ldexp(last, last_exp - value.exp)) > 1e-16 * value.sum.magnitude) {
        return make_error<State>(MathError::not_implemented);
    }
    // Cancellation: in the oscillatory region accuracy is relative to the amplitude 1/x.
    const double q = sol.lambda - sol.c * sol.c * xi * xi -
                     sol.sigma * sol.m * sol.m / radial_p(sol.sigma, xi);
    const double amplitude =
        q < 0.0 ? std::abs(std::ldexp(den.mant, den.exp - value.exp)) / x : 0.0;
    if (!value.sum.well_conditioned(amplitude)) {
        return make_error<State>(MathError::not_implemented);
    }
    const double base = radial_p(sol.sigma, xi) / (xi * xi);
    const double prefactor = std::pow(base, 0.5 * sol.m);
    const double log_slope = -sol.sigma * sol.m / (xi * radial_p(sol.sigma, xi));
    const double w = std::ldexp(total.mant / den.mant, total.exp - den.exp) * prefactor;
    const double dw =
        std::ldexp(dtotal.mant / den.mant, dtotal.exp - den.exp) * prefactor * sol.c +
        log_slope * w;
    return State{w, dw};
}

// The radial ODE (P^2 R'' + 2 xi P R' - ((lambda - c^2 xi^2) P - sigma m^2) R = 0,
// P = xi^2 + sigma) expanded about x0, and the admissible step there.
[[nodiscard]] auto radial_ode(const Spheroidal& sol, double x0) -> std::pair<LinearOde, double> {
    const double s = sol.sigma;
    const double c2 = sol.c * sol.c;
    const double p0 = radial_p(s, x0);
    const double p1 = 2.0 * x0;
    const Poly a2{p0 * p0, 2.0 * p0 * p1, p1 * p1 + 2.0 * p0, 2.0 * p1, 1.0};
    const Poly a1{2.0 * x0 * p0, 2.0 * (p0 + x0 * p1), 2.0 * (p1 + x0), 2.0, 0.0};
    const double f0 = sol.lambda - c2 * x0 * x0;
    const double f1 = -2.0 * c2 * x0;
    const double f2 = -c2;
    const Poly a0{-(f0 * p0 - s * sol.m * sol.m), -(f0 * p1 + f1 * p0),
                  -(f0 + f1 * p1 + f2 * p0), -(f1 + f2 * p1), -f2};
    const double radius = s < 0.0 ? std::abs(x0 - 1.0) : std::hypot(x0, 1.0);
    const double wavenumber = std::sqrt(std::abs(f0 / p0));
    return {LinearOde{a2, a1, a0}, std::min(0.4 * radius, 1.5 / (1.0 + wavenumber))};
}

constexpr double kRadialMatch = 2.0;

// (1 + sigma/xi^2)^{m/2} sum at xi = 0 (oblate R^(1) limit).
[[nodiscard]] auto oblate_radial1_origin(const Spheroidal& sol) -> Result<double> {
    const int parity = (sol.n - sol.m) % 2;
    if (parity != 0) {
        return 0.0;
    }
    Scaled weight = scaled(1.0);
    for (int i = 1; i <= 2 * sol.m; ++i) {
        weight = weight * scaled(static_cast<double>(i));
    }
    ScaledSum norm;
    double r = 0.0;
    Scaled first{};
    for (const Scaled& d : sol.d) {
        const Scaled dw = d * weight;
        if (r == 0.0) {
            first = dw;
        }
        norm.add(dw);
        const double m2 = 2.0 * sol.m;
        weight = weight * scaled((m2 + r + 2.0) * (m2 + r + 1.0) / ((r + 2.0) * (r + 1.0)));
        r += 2.0;
    }
    if (!norm.sum.well_conditioned() || norm.sum.value == 0.0) {
        return fail(MathError::not_implemented);
    }
    // j_l(x)/x^m -> 1/(2m+1)!! for l = m, 0 otherwise.
    double lead = 1.0;
    for (int i = 1; i <= sol.m; ++i) {
        lead *= sol.c / (2.0 * i + 1.0);
    }
    const Scaled den = norm.total();
    const double sign = ((sol.n - sol.m) / 2) % 2 == 0 ? 1.0 : -1.0;
    return finish(sign * std::ldexp(first.mant / den.mant, first.exp - den.exp) * lead);
}

[[nodiscard]] auto spheroidal_radial(SpheroidalIndex idx, double c, double xi, double sigma,
                                     int kind) -> Result<double> {
    if (const auto e = spheroidal_check(idx, c)) {
        return fail(*e);
    }
    const bool in_domain = sigma < 0.0 ? xi > 1.0 : xi >= 0.0;
    if (!std::isfinite(xi) || !in_domain || c == 0.0) {
        return fail(MathError::domain_error);
    }
    if (c < 1e-3 || c * xi > 500.0 || (sigma < 0.0 && xi - 1.0 < 1e-8)) {
        return fail(MathError::not_implemented);
    }
    const auto sol = spheroidal_solve(idx, c, sigma);
    if (kind == 1) {
        if (xi == 0.0) {
            return oblate_radial1_origin(sol);
        }
        if (xi < 1e-6) {
            return fail(MathError::not_implemented);
        }
        const auto r = radial_series(sol, xi, 1);
        if (!r) {
            return fail(r.error());
        }
        return finish(r->w);
    }
    const auto start = radial_series(sol, std::max(xi, kRadialMatch), 2);
    if (!start) {
        return fail(start.error());
    }
    if (xi >= kRadialMatch) {
        return finish(start->w);
    }
    const auto local = [&sol](double at) { return radial_ode(sol, at); };
    const auto end = integrate(local, *start, kRadialMatch, xi);
    if (!end) {
        return fail(end.error());
    }
    return finish(end->w);
}

[[nodiscard]] auto spheroidal_cv(SpheroidalIndex idx, double c, double sigma) -> Result<double> {
    if (const auto e = spheroidal_check(idx, c)) {
        return fail(*e);
    }
    return finish(spheroidal_solve(idx, c, sigma).lambda);
}

[[nodiscard]] auto shape(double sigma) -> Spheroid { return sigma < 0.0 ? Spheroid::prolate : Spheroid::oblate; }

// Where doubles do not reach, 512 bits.
template <class Slow>
[[nodiscard]] auto with_more_bits(Result<double> quick, Slow slow) -> Result<double> {
    return std::move(quick).or_else([&](MathError e) { return e == MathError::not_implemented ? slow() : fail(e); });
}
[[nodiscard]] auto any_cv(SpheroidalIndex idx, double c, double sigma) -> Result<double> {
    return with_more_bits(spheroidal_cv(idx, c, sigma), [&] { return flammer_lambda(shape(sigma), idx.n, idx.m, c); });
}
[[nodiscard]] auto any_angular(SpheroidalIndex idx, double c, double eta, double sigma) -> Result<double> {
    return with_more_bits(spheroidal_angular(idx, c, eta, sigma), [&] { return flammer_angular(shape(sigma), idx.n, idx.m, c, eta); });
}
[[nodiscard]] auto any_radial(SpheroidalIndex idx, double c, double xi, double sigma, int kind) -> Result<double> {
    return with_more_bits(spheroidal_radial(idx, c, xi, sigma, kind), [&] { return flammer_radial(shape(sigma), kind, idx.n, idx.m, c, xi); });
}

}  // namespace

auto coulomb_wave(int ell, double eta, double rho) -> Result<CoulombWave> {
    const auto bad = [](MathError e) { return make_error<CoulombWave>(e); };
    if (ell < 0 || !std::isfinite(eta) || !std::isfinite(rho) || !(rho > 0.0)) {
        return bad(MathError::domain_error);
    }
    if (ell > kCoulombMaxL || std::abs(eta) > kCoulombMaxEta || rho < kCoulombMinRho ||
        rho > kCoulombMaxRho) {
        return bad(MathError::not_implemented);
    }
    const double l2 = static_cast<double>(ell) * (ell + 1.0);
    const double turning = eta + std::sqrt(eta * eta + l2);
    const double match = std::max({rho, turning, 2.0});
    auto at_match = coulomb_steed(ell, eta, match);
    if (!at_match) {
        return at_match;
    }
    CoulombWave w = *at_match;
    if (rho < match) {
        // G is the dominant solution when integrating towards the origin; F then follows
        // from F'/F (CF1) and the Wronskian F' G - F G' = 1.
        const auto local = [&](double x) {
            const LinearOde ode{{x * x, 2.0 * x, 1.0, 0.0, 0.0},
                                {},
                                {x * x - 2.0 * eta * x - l2, 2.0 * x - 2.0 * eta, 1.0, 0.0, 0.0}};
            const double wavenumber = std::sqrt(std::abs(1.0 - 2.0 * eta / x - l2 / (x * x)));
            return std::pair{ode, std::min(0.4 * x, 1.5 / (1.0 + wavenumber))};
        };
        const auto g = integrate(local, State{w.g, w.gp}, match, rho);
        if (!g) {
            return bad(g.error());
        }
        const auto cf1 = coulomb_cf1(ell, eta, rho);
        if (!cf1) {
            return bad(cf1.error());
        }
        const double f = 1.0 / (cf1->f * g->w - g->dw);
        w = CoulombWave{f, cf1->f * f, g->w, g->dw};
    }
    for (const double v : {w.f, w.fp, w.g, w.gp}) {
        if (const auto checked = finish(v); !checked) {
            return bad(checked.error());
        }
    }
    return w;
}

auto weierstrass_p(double z, WeierstrassInvariants inv) -> Result<double> {
    const auto red = reduce(z, inv);
    if (!red) {
        return fail(red.error());
    }
    const auto& [lat, zr, n, j] = *red;
    if (lat.three_roots) {
        return finish(lat.e_shift + lat.scale / (j.sn * j.sn));
    }
    const double om = one_minus_cn(j);
    const double one_plus = j.cn > 0.0 ? 1.0 + j.cn : j.sn * j.sn / om;
    return finish(lat.e_shift + lat.scale * one_plus / om);
}

auto weierstrass_p_prime(double z, WeierstrassInvariants inv) -> Result<double> {
    const auto red = reduce(z, inv);
    if (!red) {
        return fail(red.error());
    }
    const auto& [lat, zr, n, j] = *red;
    const double cube = lat.scale * std::sqrt(lat.scale);
    if (lat.three_roots) {
        return finish(-2.0 * cube * j.cn * j.dn / (j.sn * j.sn * j.sn));
    }
    const double om = one_minus_cn(j);
    return finish(-4.0 * cube * j.sn * j.dn / (om * om));
}

auto weierstrass_zeta(double z, WeierstrassInvariants inv) -> Result<double> {
    const auto red = reduce(z, inv);
    if (!red) {
        return fail(red.error());
    }
    const auto& [lat, zr, n, j] = *red;
    const auto base = zeta_core(lat, zr, j);
    if (!base) {
        return base;
    }
    if (n == 0.0) {
        return finish(*base);
    }
    const auto eta = zeta_half_period(lat);
    if (!eta) {
        return eta;
    }
    return finish(*base + 2.0 * n * *eta);
}

auto weierstrass_sigma(double z, WeierstrassInvariants inv) -> Result<double> {
    if (!std::isfinite(z)) {
        return fail(MathError::domain_error);
    }
    if (z == 0.0) {
        const auto lat = make_lattice(inv);
        return lat ? Result<double>{0.0} : fail(lat.error());
    }
    const auto red = reduce(z, inv);
    if (!red) {
        // A lattice point other than 0 is a simple zero of sigma; its neighbourhood in
        // floating point has no correct digits.
        return fail(red.error() == MathError::domain_error && make_lattice(inv)
                        ? MathError::not_implemented
                        : red.error());
    }
    const auto& [lat, zr, n, j] = *red;
    const auto eta = zeta_half_period(lat);
    if (!eta) {
        return eta;
    }
    // theta_1 with nome q = r (three roots) or q = i r (one real root).
    const auto big_k = agm(1.0, std::sqrt(lat.m1));
    const auto big_kc = agm(1.0, std::sqrt(lat.m));
    if (!big_k || !big_kc) {
        return fail(MathError::not_converged);
    }
    const double tau = *big_k / *big_kc;  // K'/K
    const double r = std::exp(-kPiF * tau * (lat.three_roots ? 1.0 : 0.5));
    const double v = kPiF * zr / (2.0 * lat.omega);
    Sum numerator;
    Sum slope;
    for (int k = 0; k < 400; ++k) {
        const double weight = std::pow(r, static_cast<double>(k) * (k + 1));
        if (weight * (2 * k + 1) < 1e-20) {
            break;
        }
        const int flips = lat.three_roots ? k : k + k * (k + 1) / 2;
        const double sign = flips % 2 == 0 ? 1.0 : -1.0;
        numerator.add(sign * weight * std::sin((2 * k + 1) * v));
        slope.add(sign * weight * (2 * k + 1));
    }
    if (!numerator.well_conditioned() || !slope.well_conditioned()) {
        return fail(MathError::not_implemented);  // nome too close to 1
    }
    const double exponent = *eta * zr * zr / (2.0 * lat.omega) +
                            2.0 * n * *eta * (zr + n * lat.omega);
    if (std::abs(exponent) > 600.0) {
        return fail(exponent > 0.0 ? MathError::overflow : MathError::not_implemented);
    }
    const double parity = std::fmod(std::abs(n), 2.0) == 0.0 ? 1.0 : -1.0;
    return finish(parity * (2.0 * lat.omega / kPiF) * std::exp(exponent) * numerator.value /
                  slope.value);
}

auto mathieu_a(int n, double q) -> Result<double> {
    if (const auto e = mathieu_check(n, q, 0)) {
        return fail(*e);
    }
    const auto cls = mathieu_class(true, n);
    return finish(eigenvalue(mathieu_matrix(cls, q), cls.k));
}

auto mathieu_b(int n, double q) -> Result<double> {
    if (const auto e = mathieu_check(n, q, 1)) {
        return fail(*e);
    }
    const auto cls = mathieu_class(false, n);
    return finish(eigenvalue(mathieu_matrix(cls, q), cls.k));
}

auto mathieu_ce(int n, double q, double x) -> Result<double> {
    return mathieu_value(true, n, q, x);
}

auto mathieu_se(int n, double q, double x) -> Result<double> {
    return mathieu_value(false, n, q, x);
}

auto mathieu_mc1(int n, double q, double x) -> Result<double> {
    return mathieu_radial(true, n, q, x);
}

auto mathieu_ms1(int n, double q, double x) -> Result<double> {
    return mathieu_radial(false, n, q, x);
}

auto prolate_cv(SpheroidalIndex idx, double c) -> Result<double> {
    return any_cv(idx, c, -1.0);
}

auto oblate_cv(SpheroidalIndex idx, double c) -> Result<double> {
    return any_cv(idx, c, 1.0);
}

auto prolate_angular(SpheroidalIndex idx, double c, double eta) -> Result<double> {
    return any_angular(idx, c, eta, -1.0);
}

auto oblate_angular(SpheroidalIndex idx, double c, double eta) -> Result<double> {
    return any_angular(idx, c, eta, 1.0);
}

auto prolate_radial1(SpheroidalIndex idx, double c, double xi) -> Result<double> {
    return any_radial(idx, c, xi, -1.0, 1);
}

auto prolate_radial2(SpheroidalIndex idx, double c, double xi) -> Result<double> {
    return any_radial(idx, c, xi, -1.0, 2);
}

auto oblate_radial1(SpheroidalIndex idx, double c, double xi) -> Result<double> {
    return any_radial(idx, c, xi, 1.0, 1);
}

auto oblate_radial2(SpheroidalIndex idx, double c, double xi) -> Result<double> {
    return any_radial(idx, c, xi, 1.0, 2);
}

// ---------------------------------------------------------------------------
// Jacobian elliptic functions (DLMF 22)
// ---------------------------------------------------------------------------
auto jacobi_elliptic(double u, double m) -> Result<JacobiElliptic> {
    if (!std::isfinite(u) || !std::isfinite(m) || m < 0.0 || m > 1.0) {
        return make_error<JacobiElliptic>(MathError::domain_error);
    }
    if (m == 0.0) {
        return JacobiElliptic{std::sin(u), std::cos(u), 1.0};
    }
    if (m == 1.0) {
        const double sech = 1.0 / std::cosh(u);
        return JacobiElliptic{std::tanh(u), sech, sech};
    }
    const Jacobi j = sncndn(u, 1.0 - m);
    return JacobiElliptic{j.sn, j.cn, j.dn};
}

}  // namespace nimblecas
