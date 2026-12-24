// Fuzz tests for nimblecas.control_design (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed. The problem is built from it, so that a failure is reproduced by its call.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.linear_systems;
import nimblecas.control_design;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::design;
using fuzz::Verdict;
using std::numbers::pi;

namespace {

auto holds(bool condition, std::string_view what) -> Verdict {
    return condition ? fuzz::pass() : Verdict{std::string{what}};
}

struct Random {
    explicit Random(std::int64_t seed)
        : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto integer(std::int64_t lo, std::int64_t hi) -> std::int64_t {
        return lo + static_cast<std::int64_t>(below(static_cast<std::uint64_t>(hi - lo + 1)));
    }
    auto size(std::int64_t lo, std::int64_t hi) -> std::size_t {
        return static_cast<std::size_t>(integer(lo, hi));
    }
    auto quarters() -> double { return static_cast<double>(integer(-8, 8)) / 4.0; }
    auto unit() -> double { return static_cast<double>(below(1000001)) / 1000000.0; }
    auto between(double lo, double hi) -> double { return lo + (hi - lo) * unit(); }
    std::mt19937_64 engine;
};

auto random_matrix(Random& r, std::size_t rows, std::size_t cols) -> RealMatrix {
    auto m = lti::zeros(rows, cols);
    for (double& v : m.entries()) {
        v = r.quarters();
    }
    return m;
}

auto mul(const RealMatrix& a, const RealMatrix& b) -> RealMatrix {
    return lti::multiply(a, b).value_or(RealMatrix{});
}

auto plus(const RealMatrix& a, const RealMatrix& b, double f = 1.0) -> RealMatrix {
    auto out = a;
    std::ranges::transform(a.entries(), b.entries(), out.entries().begin(),
                           [f](double x, double y) { return x + f * y; });
    return out;
}

auto tr(const RealMatrix& a) -> RealMatrix { return lti::transpose(a).value_or(RealMatrix{}); }

auto size_of(const RealMatrix& a) -> double {
    double sum = 0.0;
    for (const double v : a.entries()) {
        sum = std::hypot(sum, v);
    }
    return sum;
}

// b b' + shift I
auto positive_matrix(Random& r, std::size_t n, double shift) -> RealMatrix {
    const auto b = random_matrix(r, n, n);
    auto out = mul(b, tr(b));
    for (std::size_t i = 0; i < n; ++i) {
        out(i, i) += shift;
    }
    return out;
}

auto top_real(const RealMatrix& a) -> double {
    double top = -1e300;
    for (const Complex& z : lti::eigenvalues(a).value_or(std::vector<Complex>{std::numeric_limits<double>::infinity()})) {
        top = std::max(top, z.real());
    }
    return top;
}

auto radius(const RealMatrix& a) -> double {
    double top = 0.0;
    for (const Complex& z : lti::eigenvalues(a).value_or(std::vector<Complex>{std::numeric_limits<double>::infinity()})) {
        top = std::max(top, std::abs(z));
    }
    return top;
}

struct Lq {
    RealMatrix a, b, q, r, s;
    StateSpace system;
    bool controllable = false;
};

auto lq(Random& r, double dt = 0.0) -> Lq {
    const std::size_t n = r.size(1, 4);
    const std::size_t m = r.size(1, 2);
    Lq out{.a = random_matrix(r, n, n),
           .b = random_matrix(r, n, m),
           .q = positive_matrix(r, n, 0.25),
           .r = positive_matrix(r, m, 0.5),
           .s = lti::zeros(n, m),
           .system = {}};
    if (r.below(2) == 0) {
        // s = c' d with q = c' c + ..., which keeps q - s r^-1 s' positive.
        for (double& v : out.s.entries()) {
            v = 0.05 * r.quarters();
        }
    }
    out.system = StateSpace{.a = out.a, .b = out.b, .c = lti::identity(n), .d = lti::zeros(n, m),
                            .dt = dt};
    const auto c = lti::controllability(out.system);
    out.controllable = c && c->rank == n;
    return out;
}

// The closed loop is stable and the equation is satisfied.
auto care_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto p = lq(r);
    if (!p.controllable) {
        return fuzz::skip();
    }
    const auto s = care(p.a, p.b, p.q, p.r, p.s);
    if (!s) {
        return std::format("refused: {}", to_string_view(s.error()));
    }
    const auto xbs = plus(mul(s->x, p.b), p.s);
    const auto residual =
        plus(plus(plus(mul(tr(p.a), s->x), mul(s->x, p.a)), mul(xbs, s->gain), -1.0), p.q);
    const double size = 2 * size_of(p.a) * size_of(s->x) + size_of(xbs) * size_of(s->gain) +
                        size_of(p.q);
    if (size_of(residual) > 1e-7 * size) {
        return "residual";
    }
    if (!(top_real(plus(p.a, mul(p.b, s->gain), -1.0)) < 0.0)) {
        return "not stabilizing";
    }
    return holds(size_of(plus(mul(p.r, s->gain), tr(xbs), -1.0)) <= 1e-8 * (1.0 + size_of(xbs)),
                 "gain");
}

auto dare_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto p = lq(r, 1.0);
    if (!p.controllable) {
        return fuzz::skip();
    }
    const auto s = dare(p.a, p.b, p.q, p.r, p.s);
    if (!s) {
        return std::format("refused: {}", to_string_view(s.error()));
    }
    const auto cross = plus(mul(tr(p.b), mul(s->x, p.a)), tr(p.s));
    const auto axa = mul(tr(p.a), mul(s->x, p.a));
    const auto residual = plus(plus(plus(axa, s->x, -1.0), mul(tr(cross), s->gain), -1.0), p.q);
    const double size = size_of(axa) + size_of(s->x) + size_of(mul(tr(cross), s->gain)) +
                        size_of(p.q);
    if (size_of(residual) > 1e-7 * size) {
        return "residual";
    }
    return holds(radius(plus(p.a, mul(p.b, s->gain), -1.0)) < 1.0, "not stabilizing");
}

auto riccati_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 3);
    const auto a = random_matrix(r, n, n);
    // g of either sign
    auto g = positive_matrix(r, n, 0.5);
    if (r.below(2) == 0) {
        g = plus(g, positive_matrix(r, n, 0.0), -0.02);
    }
    const auto q = positive_matrix(r, n, 0.1);
    const auto x = riccati(a, g, q);
    if (!x) {
        return fuzz::skip();
    }
    const auto residual =
        plus(plus(plus(mul(tr(a), *x), mul(*x, a)), mul(*x, mul(g, *x)), -1.0), q);
    const double size = 2 * size_of(a) * size_of(*x) + size_of(*x) * size_of(*x) * size_of(g) +
                        size_of(q);
    return holds(size_of(residual) <= 1e-7 * size && top_real(plus(a, mul(g, *x), -1.0)) < 0.0,
                 "not the stabilizing solution");
}

auto random_poles(Random& r, std::size_t n) -> std::vector<Complex> {
    std::vector<Complex> out;
    while (out.size() < n) {
        const double re = -0.5 * static_cast<double>(r.integer(1, 6));
        if (out.size() + 1 < n && r.below(3) == 0) {
            const double im = 0.5 * static_cast<double>(r.integer(1, 4));
            out.emplace_back(re, im);
            out.emplace_back(re, -im);
        } else {
            out.emplace_back(re, 0.0);
        }
    }
    return out;
}

// The characteristic polynomial of m is that of the poles, compared at points off the spectrum.
auto has_poles(const RealMatrix& m, const std::vector<Complex>& poles, double tolerance) -> bool {
    const auto got = lti::eigenvalues(m);
    if (!got || got->size() != poles.size()) {
        return false;
    }
    return std::ranges::all_of(
        std::array<Complex, 3>{Complex{1, 0}, Complex{0, 2}, Complex{2.5, 1}}, [&](Complex s) {
            Complex one = 1.0;
            Complex two = 1.0;
            for (const Complex& z : *got) {
                one *= s - z;
            }
            for (const Complex& z : poles) {
                two *= s - z;
            }
            return std::abs(one - two) <= tolerance * std::abs(two);
        });
}

auto ackermann_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 4);
    const auto a = random_matrix(r, n, n);
    const auto b = random_matrix(r, n, 1);
    const auto poles = random_poles(r, n);
    const auto k = ackermann(a, b, poles);
    const auto c = lti::controllability(
        StateSpace{.a = a, .b = b, .c = lti::identity(n), .d = lti::zeros(n, 1)});
    if (!c || c->rank != n || !k || size_of(*k) > 1e4) {
        return fuzz::skip();
    }
    return holds(has_poles(plus(a, mul(b, *k), -1.0), poles, 1e-5), "poles not placed");
}

auto place_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 5);
    const std::size_t m = r.size(1, 3);
    const auto a = random_matrix(r, n, n);
    const auto b = random_matrix(r, n, m);
    const auto poles = random_poles(r, n);
    const auto placed = place(a, b, poles);
    if (!placed || size_of(placed->gain) > 1e4) {
        return fuzz::skip();
    }
    return holds(has_poles(plus(a, mul(b, placed->gain), -1.0), poles, 1e-5), "poles not placed");
}

auto observer_gain_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 4);
    const auto a = random_matrix(r, n, n);
    const auto c = random_matrix(r, r.size(1, 2), n);
    const auto poles = random_poles(r, n);
    const auto l = observer_gain(a, c, poles);
    if (!l || size_of(*l) > 1e4) {
        return fuzz::skip();
    }
    return holds(has_poles(plus(a, mul(*l, c), -1.0), poles, 1e-5), "poles not placed");
}

// The loop of plant and observer controller has the poles of a - b k and of a - l c.
auto observer_controller_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 3);
    auto p = StateSpace{.a = random_matrix(r, n, n),
                        .b = random_matrix(r, n, 1),
                        .c = random_matrix(r, 1, n),
                        .d = random_matrix(r, 1, 1)};
    const auto first = random_poles(r, n);
    const auto second = random_poles(r, n);
    const auto k = place(p.a, p.b, first);
    const auto l = observer_gain(p.a, p.c, second);
    if (!k || !l || size_of(k->gain) > 1e3 || size_of(*l) > 1e3) {
        return fuzz::skip();
    }
    const auto c = observer_controller(p, k->gain, *l);
    if (!c) {
        return "no controller";
    }
    const auto loop = lti::feedback(p, *c, 1);
    if (!loop) {
        return fuzz::skip();
    }
    auto poles = first;
    poles.append_range(second);
    return holds(has_poles(loop->a, poles, 1e-4), "separation");
}

auto lqr_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double dt = r.below(2) == 0 ? 0.0 : 0.5;
    const auto p = lq(r, dt);
    if (!p.controllable) {
        return fuzz::skip();
    }
    const auto best = lqr(p.system, p.q, p.r);
    if (!best) {
        return "refused";
    }
    // The cost of any other stabilizing gain is not smaller: x(0)' s x(0) with s from Lyapunov.
    auto other = best->gain;
    for (double& v : other.entries()) {
        v += 0.01 * r.quarters();
    }
    const auto closed = plus(p.a, mul(p.b, other), -1.0);
    const auto weight = plus(p.q, mul(tr(other), mul(p.r, other)));
    const auto s = dt > 0.0 ? lti::discrete_lyapunov(tr(closed), weight)
                            : lti::lyapunov(tr(closed), weight);
    if (!s || (dt > 0.0 ? radius(closed) >= 0.999 : top_real(closed) >= -1e-3)) {
        return fuzz::skip();
    }
    const auto x = random_matrix(r, p.a.rows(), 1);
    const double mine = mul(tr(x), mul(best->x, x)).entries().front();
    const double theirs = mul(tr(x), mul(*s, x)).entries().front();
    return holds(mine <= theirs * (1.0 + 1e-7) + 1e-9, "a cheaper gain");
}

auto kalman_gain_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const bool discrete = r.below(2) == 0;
    const std::size_t n = r.size(1, 3);
    const auto a = random_matrix(r, n, n);
    const auto c = random_matrix(r, 1, n);
    const auto g = lti::identity(n);
    const auto w = positive_matrix(r, n, 0.25);
    const auto v = positive_matrix(r, 1, 0.5);
    const auto o = lti::observability(
        StateSpace{.a = a, .b = lti::zeros(n, 1), .c = c, .d = lti::zeros(1, 1)});
    if (!o || o->rank != n) {
        return fuzz::skip();
    }
    const auto f = kalman_gain(a, c, g, w, v, discrete);
    if (!f) {
        return "refused";
    }
    // The equations of the gain and of the covariance, each against the size of its terms.
    const auto& s = f->covariance;
    const auto sc = mul(s, tr(c));
    const auto innovation = discrete ? plus(mul(c, sc), v) : v;
    const auto wanted = discrete ? mul(a, sc) : sc;
    if (size_of(plus(mul(f->gain, innovation), wanted, -1.0)) > 1e-9 * (size_of(f->gain) * size_of(innovation) + size_of(wanted))) {
        return "gain";
    }
    const auto as = mul(a, s);
    const auto grown = discrete ? plus(mul(as, tr(a)), s, -1.0) : plus(as, tr(as));
    const auto known = mul(f->gain, tr(wanted));
    if (size_of(plus(plus(grown, known, -1.0), w)) > 1e-8 * (size_of(a) * size_of(s) * (discrete ? size_of(a) : 1.0) + size_of(s) + size_of(known))) {
        return "Riccati equation";
    }
    if (size_of(s) > 1e5) {
        return fuzz::pass();  // almost unobservable: the equation below loses too many digits
    }
    const auto closed = plus(a, mul(f->gain, c), -1.0);
    // The covariance of the error of this filter: (a - l c) p (.)' + w + l v l'.
    const auto noise = plus(w, mul(f->gain, mul(v, tr(f->gain))));
    const auto p = discrete ? lti::discrete_lyapunov(closed, noise) : lti::lyapunov(closed, noise);
    if (!p) {
        return "unstable filter";
    }
    return holds(size_of(plus(*p, f->covariance, -1.0)) <= 1e-6 * (1.0 + size_of(*p)),
                 "covariance");
}

auto lqi_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 3);
    const double dt = r.below(2) == 0 ? 0.0 : 0.25;
    const auto p = StateSpace{.a = random_matrix(r, n, n),
                              .b = random_matrix(r, n, 1),
                              .c = random_matrix(r, 1, n),
                              .d = lti::zeros(1, 1),
                              .dt = dt};
    const auto g = lqi(p, lti::identity(n + 1), lti::identity(1));
    if (!g) {
        return fuzz::skip();
    }
    // u = -k x - ki z, z the integral of r - y: at rest y equals r.
    auto a = lti::zeros(n + 1, n + 1);
    for (std::size_t i = 0; i <= n; ++i) {
        for (std::size_t j = 0; j <= n; ++j) {
            double v = 0.0;
            if (i < n) {
                v = (j < n ? p.a.at(i, j) : 0.0) - p.b.at(i, 0) * g->gain.at(0, j);
            } else if (j < n) {
                v = -(dt > 0.0 ? dt : 1.0) * p.c.at(0, j);
            } else {
                v = dt > 0.0 ? 1.0 : 0.0;
            }
            a(i, j) = v;
        }
    }
    auto b = lti::zeros(n + 1, 1);
    b(n, 0) = dt > 0.0 ? dt : 1.0;
    auto c = lti::zeros(1, n + 1);
    for (std::size_t j = 0; j < n; ++j) {
        c(0, j) = p.c.at(0, j);
    }
    const auto loop = lti::make_state_space(a, b, c, lti::zeros(1, 1), dt);
    if (!loop) { return "make_state_space gives an error"; }
    const auto gain = lti::dc_gain(*loop);
    if (!gain) {
        return "the loop is not stable";
    }
    return holds(std::abs(gain->entries().front() - 1.0) <= 1e-6, "no integral action");
}

auto lqg_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 3);
    const auto p = StateSpace{.a = random_matrix(r, n, n),
                              .b = random_matrix(r, n, 1),
                              .c = random_matrix(r, 1, n),
                              .d = lti::zeros(1, 1),
                              .dt = r.below(2) == 0 ? 0.0 : 0.5};
    const auto c = lqg(p, lti::identity(n), lti::identity(1), lti::identity(n), lti::identity(1));
    if (!c) {
        return fuzz::skip();
    }
    const auto loop = lti::feedback(p, *c, 1);
    if (!loop) {
        return "no loop";
    }
    return holds(p.dt > 0.0 ? radius(loop->a) < 1.0 : top_real(loop->a) < 0.0, "unstable loop");
}

auto generalized(Random& r) -> GeneralizedPlant {
    const std::size_t n = r.size(1, 3);
    GeneralizedPlant p{.a = random_matrix(r, n, n),
                       .b1 = lti::zeros(n, n + 1),
                       .b2 = random_matrix(r, n, 1),
                       .c1 = lti::zeros(n + 1, n),
                       .c2 = random_matrix(r, 1, n),
                       .d12 = lti::zeros(n + 1, 1),
                       .d21 = lti::zeros(1, n + 1)};
    for (std::size_t i = 0; i < n; ++i) {
        p.b1(i, i) = 1.0;
        p.c1(i, i) = 1.0;
    }
    p.d12(n, 0) = 1.0;
    p.d21(0, n) = 1.0;
    if (r.below(2) == 0) {  // cross terms
        p.d12(0, 0) = 0.5;
        p.d21(0, 0) = 0.5;
    }
    return p;
}

// H-infinity of the closed loop against samples of its frequency response.
auto sampled_peak(const StateSpace& s) -> double {
    double peak = 0.0;
    for (int k = -40; k <= 40; ++k) {
        const double w = k == -40 ? 0.0 : std::pow(10.0, k / 10.0);
        const auto g = lti::frequency_response(s, w);
        if (g) {
            RealMatrix real = lti::zeros(2 * s.c.rows(), 2 * s.b.cols());
            for (std::size_t i = 0; i < s.c.rows(); ++i) {
                for (std::size_t j = 0; j < s.b.cols(); ++j) {
                    const Complex z = g->at(i * s.b.cols() + j);
                    real(i, j) = z.real();
                    real(i + s.c.rows(), j + s.b.cols()) = z.real();
                    real(i + s.c.rows(), j) = z.imag();
                    real(i, j + s.b.cols()) = -z.imag();
                }
            }
            peak = std::max(peak, lti::thin_svd(real).transform([](const auto& parts) { return parts.s.front(); }).value_or(std::numeric_limits<double>::infinity()));
        }
    }
    return peak;
}

auto h2_synthesis_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto p = generalized(r);
    const auto s = h2_synthesis(p);
    if (!s) {
        return fuzz::skip();
    }
    if (!(top_real(s->closed_loop.a) < 0.0)) {
        return "unstable loop";
    }
    const auto norm = lti::h2_norm(s->closed_loop);
    if (!norm || std::abs(*norm - s->norm) > 1e-7 * (1.0 + s->norm)) {
        return "norm";
    }
    // Another controller does not do better: scale the gain of this one.
    auto other = s->closed_loop;
    const std::size_t n = p.a.rows();
    const double f = 1.0 + 0.01 * (r.below(2) == 0 ? 1.0 : -1.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < s->controller.c.cols(); ++j) {
            other.a(i, n + j) *= f;
        }
    }
    for (std::size_t i = 0; i < other.c.rows(); ++i) {
        for (std::size_t j = 0; j < s->controller.c.cols(); ++j) {
            other.c(i, n + j) *= f;
        }
    }
    const auto worse = lti::h2_norm(other);
    return holds(!worse || *worse >= s->norm * (1.0 - 1e-7), "a smaller H2 norm");
}

auto hinf_central_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto p = generalized(r);
    const double gamma = std::pow(10.0, r.between(-0.5, 2.5));
    const auto s = hinf_central(p, gamma);
    if (!s) {
        return fuzz::skip();
    }
    return holds(top_real(s->closed_loop.a) < 0.0 &&
                     sampled_peak(s->closed_loop) <= gamma * (1.0 + 1e-6),
                 "the level is not kept");
}

auto hinf_synthesis_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto p = generalized(r);
    const auto best = hinf_synthesis(p, 1e-3);
    if (!best) {
        return fuzz::skip();
    }
    const auto two = h2_synthesis(p);
    if (!two) {
        return fuzz::skip();
    }
    // No level clearly below the one found is achievable, and H2 is no better in this norm.
    if (hinf_central(p, best->gamma * 0.99)) {
        return "a lower level exists";
    }
    const auto other = lti::hinf_norm(two->closed_loop);
    if (!other) {
        return fuzz::skip();
    }
    return holds(best->norm <= best->gamma * (1.0 + 1e-6) &&
                     other->norm >= best->gamma * (1.0 - 3e-3),
                 std::format("not optimal: level {} norm {} h2 {}", best->gamma, best->norm,
                             other->norm));
}

auto pid_transfer_law(double kp, double ki, double kd, double w) -> Verdict {
    const Pid pid{.kp = kp, .ki = ki, .kd = kd, .tf = 0.125};
    const auto g = pid_transfer(pid);
    if (!g) {
        return "refused";
    }
    const Complex s{0.0, w};
    const auto v = lti::evaluate(*g, s);
    if (!v) {
        return fuzz::skip();
    }
    const Complex want = kp + ki / s + kd * s / (1.0 + 0.125 * s);
    return holds(std::abs(*v - want) <= 1e-9 * (1.0 + std::abs(want)), "transfer");
}

auto fit_fopdt_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double size = r.between(0.5, 4.0);
    const double gain = r.below(2) == 0 ? size : -size;
    const double time = r.between(0.5, 5.0);
    const double delay = r.between(0.0, 3.0);
    const double step = r.between(0.5, 2.0);
    const double start = r.between(-3.0, 3.0);
    std::vector<double> t;
    std::vector<double> y;
    for (int k = 0; k <= 4000; ++k) {
        const double s = (delay + 12.0 * time) * k / 4000.0;
        t.push_back(s);
        y.push_back(start + (s < delay ? 0.0 : gain * step * (1.0 - std::exp(-(s - delay) / time))));
    }
    const auto m = fit_fopdt(t, y, step);
    if (!m) {
        return "refused";
    }
    return holds(std::abs(m->gain - gain) <= 1e-3 * std::abs(gain) &&
                     std::abs(m->time - time) <= 0.02 * time &&
                     std::abs(m->delay - delay) <= 0.02 * time + 0.01 * delay,
                 std::format("fit {} {} {} of {} {} {}", m->gain, m->time, m->delay, gain, time,
                             delay));
}

// The loop of the rule's controller and the model, delay by Pade, is stable.
auto stable_loop(const Fopdt& m, const Pid& pid) -> bool {
    auto c = pid;
    const auto k = pid_transfer(c);
    auto g = lti::make_transfer({m.gain}, {1.0, m.time}, 0.0, m.delay);
    if (!k || !g) {
        return false;
    }
    auto loop = lti::series(*k, *g);
    if (!loop) {
        return false;
    }
    const auto n = lti::nyquist(*loop);
    return !n || n->closed_loop_unstable == 0;
}

auto tune_step_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Fopdt m{.gain = r.between(0.2, 5.0), .time = r.between(0.5, 5.0), .delay = 0.0};
    Fopdt model = m;
    model.delay = m.time * r.between(0.15, 0.8);
    const auto rule = static_cast<TuningRule>(r.below(4));
    const auto kind = static_cast<PidKind>(r.below(3));
    const auto pid = tune_step(model, rule, kind);
    const bool missing = (rule == TuningRule::amigo && kind == PidKind::p) ||
                         (rule == TuningRule::simc && kind != PidKind::pi);
    if (missing || !pid) {
        return holds(missing && !pid, "which rules exist");
    }
    // Scaling the time of the model scales the times of the controller, not its gain.
    Fopdt slow = model;
    slow.time *= 3;
    slow.delay *= 3;
    const auto other = tune_step(slow, rule, kind);
    if (!other) { return "tune_step gives an error"; }
    const auto close = [](double a, double b) { return std::abs(a - b) <= 1e-9 * (1 + std::abs(a)); };
    if (!close(other->kp, pid->kp) || !close(other->ki, pid->ki / 3) || !close(other->kd, pid->kd * 3)) {
        return "time scaling";
    }
    return holds(stable_loop(model, *pid), "the tuned loop is unstable");
}

auto tune_ultimate_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    // The ultimate point of 1 / (s (s+1)(s+a)) is k = a (a + 1), w = sqrt a.
    const double a = r.between(0.5, 5.0);
    const double ku = a * (a + 1.0);
    const double tu = 2 * pi / std::sqrt(a);
    const auto rule = static_cast<UltimateRule>(r.below(2));
    const auto kind = static_cast<PidKind>(r.below(3));
    const auto pid = tune_ultimate(ku, tu, rule, kind);
    if (!pid) {
        return holds(rule == UltimateRule::tyreus_luyben && kind == PidKind::p, "refused");
    }
    return holds(pid->kp > 0 && pid->kp < 0.61 * ku && pid->ki >= 0 && pid->kd >= 0, "gains");
}

auto design_pid_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double top = r.between(0.2, 5);
    const double lead = r.between(0.2, 2);
    const auto g = lti::make_transfer({top}, {lead, 2.0, 1.0});
    if (!g) { return "make_transfer gives an error"; }
    const double w = r.between(0.2, 5);
    const double margin = r.between(20, 80);
    const auto kind = static_cast<PidKind>(1 + r.below(2));
    const auto c = design_pid(*g, w, margin, kind);
    if (!c) {
        return fuzz::skip();
    }
    const Complex s{0, w};
    const auto evaluate_result = lti::evaluate(*g, s);
    if (!evaluate_result) { return "evaluate gives an error"; }
    const Complex loop = (c->kp + c->ki / s + c->kd * s) * *evaluate_result;
    return holds(std::abs(loop + std::polar(1.0, margin * pi / 180)) <= 1e-9, "margin");
}

auto lead_lag_law(double phase, double frequency, double magnitude) -> Verdict {
    const auto c = lead_lag(phase, frequency, magnitude);
    if (!c) {
        return "refused";
    }
    const auto v = lti::evaluate(*c, {0, frequency});
    if (!v) {
        return fuzz::skip();
    }
    return holds(std::abs(*v - std::polar(magnitude, phase * pi / 180)) <= 1e-9 * magnitude,
                 "phase and magnitude");
}

auto smith_predictor_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double top = r.between(0.5, 3);
    const double lead = r.between(0.5, 3);
    auto g = lti::make_transfer({top}, {lead, 1.0});
    if (!g) { return "make_transfer gives an error"; }
    g->delay = r.between(0.0, 0.5);
    const auto c = pid_transfer({.kp = r.between(0.2, 3), .ki = r.between(0.0, 2)});
    if (!c) { return "pid_transfer gives an error"; }
    const auto s = smith_predictor(*g, *c, 6);
    if (!s) {
        return "refused";
    }
    // With the delay of the plant replaced by the same Pade model, r to y is the nominal one.
    const double w = r.between(0.05, 3);
    const auto k = lti::frequency_response(s->controller, w);
    const auto plant = lti::evaluate(*g, {0, w});
    const auto want = lti::evaluate(s->nominal, {0, w});
    if (!k || !plant || !want) {
        return fuzz::skip();
    }
    const Complex loop = k->front() * *plant;
    return holds(std::abs(loop / (1.0 + loop) - *want) <= 1e-6, "nominal response");
}

// The same program with its variables and constraints in other units has the same minimum.
auto scaled_qp_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 4);
    QuadraticProgram p{.h = positive_matrix(r, n, 0.25), .f = random_matrix(r, n, 1).column(0),
                       .g = {}, .bound = {}, .e = {}, .value = {}};
    const auto inside = random_matrix(r, n, 1);
    const std::size_t mi = r.size(1, 6);
    p.g = random_matrix(r, mi, n);
    p.bound = mul(p.g, inside).column(0);
    for (double& v : p.bound) {
        v += static_cast<double>(r.integer(0, 3)) / 2.0 + 0.01;
    }
    if (r.below(3) == 0) {
        // The same limit a second time, in other units.
        const auto one = p.g;
        p.g = RealMatrix(mi + 1, n);
        std::ranges::copy(one.entries(), p.g.entries().begin());
        std::ranges::copy(one.scaled(3.0).row(0), p.g.row(mi).begin());
        p.bound.push_back(3.0 * p.bound.front());
    }
    const auto unit = [&r] {
        return std::pow(10.0, static_cast<double>(r.integer(-4, 4)));
    };
    std::vector<double> d;
    for (std::size_t i = 0; i < n; ++i) {
        d.push_back(unit());
    }
    auto q = p;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            q.h(i, j) *= d.at(i) * d.at(j);
        }
        q.f.at(i) *= d.at(i);
    }
    for (std::size_t i = 0; i < q.g.rows(); ++i) {
        const double row = unit();
        for (std::size_t j = 0; j < n; ++j) {
            q.g(i, j) *= row * d.at(j);
        }
        q.bound.at(i) *= row;
    }
    const auto plain = solve_qp(p);
    const auto other = solve_qp(q);
    if (!plain || !other) {
        return std::format("refused the {}", plain ? "scaled program" : "program");
    }
    for (std::size_t i = 0; i < n; ++i) {
        const double back = other->x.at(i) * d.at(i);
        if (!(std::abs(back - plain->x.at(i)) <= 1e-5 * (1.0 + std::abs(plain->x.at(i))))) {
            return std::format("x{} {} not {} (unit {})", i, back, plain->x.at(i), d.at(i));
        }
    }
    return fuzz::pass();
}

auto solve_qp_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 4);
    QuadraticProgram p{.h = positive_matrix(r, n, 0.25), .f = random_matrix(r, n, 1).column(0),
                       .g = {}, .bound = {}, .e = {}, .value = {}};
    // A point that is feasible by construction.
    const auto inside = random_matrix(r, n, 1);
    const std::size_t mi = r.size(0, 6);
    if (mi > 0) {
        p.g = random_matrix(r, mi, n);
        p.bound = mul(p.g, inside).column(0);
        for (double& v : p.bound) {
            v += static_cast<double>(r.integer(0, 3)) / 2.0 + 0.01;
        }
    }
    if (n > 1 && r.below(3) == 0) {
        p.e = random_matrix(r, 1, n);
        p.value = mul(p.e, inside).column(0);
    }
    const auto s = solve_qp(p);
    if (!s) {
        return std::format("refused: {}", to_string_view(s.error()));
    }
    const auto x = RealMatrix(n, 1, s->x);
    const auto cost = [&](const RealMatrix& v) {
        return 0.5 * mul(tr(v), mul(p.h, v)).entries().front() +
               mul(tr(RealMatrix(n, 1, p.f)), v).entries().front();
    };
    if (std::ranges::any_of(s->inequality_multipliers, [](double v) { return v < -1e-9; })) {
        return "negative multiplier";
    }
    // Feasible, and no feasible point between it and the known one is cheaper.
    for (const double t : {0.0, 0.001, 0.1, 1.0}) {
        const auto v = plus(x, plus(inside, x, -1.0), t);
        if (t == 0.0 && mi > 0) {
            const auto gv = mul(p.g, v);
            if (!std::ranges::equal(gv.entries(), p.bound,
                                    [](double a, double b) { return a <= b + 1e-6; })) {
                return "infeasible";
            }
        }
        if (cost(v) < cost(x) - 1e-6 * (1.0 + std::abs(cost(x)))) {
            return "a cheaper feasible point";
        }
    }
    return fuzz::pass();
}

auto mpc_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 2);
    const auto model = StateSpace{.a = random_matrix(r, n, n), .b = random_matrix(r, n, 1),
                                  .c = lti::identity(n), .d = lti::zeros(n, 1), .dt = 0.5};
    MpcProblem p{.model = model, .q = lti::identity(n), .r = lti::identity(1), .terminal = {},
                 .horizon = r.size(1, 6), .input = {}, .state = {}};
    const auto x = random_matrix(r, n, 1);
    const auto best = lqr(model, p.q, p.r);
    const auto c = lti::controllability(model);
    if (!best || !c || c->rank != n || size_of(best->x) > 1e4) {
        return fuzz::skip();
    }
    const auto free = mpc(p, x.entries());
    if (!free) {
        return "refused";
    }
    const double u = -mul(best->gain, x).entries().front();
    if (std::abs(free->input.front() - u) > 1e-5 * (1.0 + std::abs(u))) {
        return "without limits it is not the Riccati feedback";
    }
    const double limit = std::abs(u) * 0.5 + 0.1;
    p.input = {.lower = {-limit}, .upper = {limit}};
    const auto held = mpc(p, x.entries());
    if (!held) {
        return std::format("refused with limits: {} n {} h {} limit {} x {} {} a {}", to_string_view(held.error()), n, p.horizon, limit, x.entries().front(), x.entries().back(), size_of(model.a));
    }
    for (const double v : held->inputs.entries()) {
        if (std::abs(v) > limit + 1e-6) {
            return "a limit is broken";
        }
    }
    return holds(held->cost >= free->cost * (1.0 - 1e-7), "limits made it cheaper");
}

// x' = y + a x^2, y' = b x y + (1 + x^2) u
auto random_affine(Random& r) -> AffineSystem {
    const auto x = Expr::symbol("x");
    const auto y = Expr::symbol("y");
    const auto n = [&] { return Expr::integer(r.integer(-3, 3)); };
    return {.states = {"x", "y"},
            .f = {y.add(n().mul(x.pow(Expr::integer(2)))),
                  n().mul(x).mul(y).add(n().mul(Expr::apply("sin", {x})))},
            .g = {Expr::integer(0), Expr::integer(1).add(x.pow(Expr::integer(2)))},
            .h = x.add(n().mul(x.pow(Expr::integer(3))))};
}

auto point(Random& r) -> std::unordered_map<std::string, double> {
    return {{"x", r.between(-0.2, 0.2)}, {"y", r.between(-1, 1)}};
}

auto value(const Expr& e, const std::unordered_map<std::string, double>& at) -> double {
    return eval_double(e, at).value_or(std::numeric_limits<double>::quiet_NaN());
}

// The derivative along the flow, by differences of the value along it.
auto rate(const Expr& e, const AffineSystem& s, const Expr& u,
          const std::unordered_map<std::string, double>& at) -> double {
    const double h = 1e-6;
    auto ahead = at;
    auto behind = at;
    std::size_t i = 0;
    for (const auto& name : s.states) {
        const double v = value(s.f.at(i), at) + value(s.g.at(i), at) * value(u, at);
        ahead[name] += h * v;
        behind[name] -= h * v;
        ++i;
    }
    return (value(e, ahead) - value(e, behind)) / (2 * h);
}

auto close_to(double a, double b) -> bool { return std::abs(a - b) <= 1e-4 * (1 + std::abs(b)); }

auto lie_derivative_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = random_affine(r);
    const auto d = lie_derivative(s.h, s.f, s.states);
    if (!d) {
        return "refused";
    }
    const auto at = point(r);
    return holds(close_to(rate(s.h, s, Expr::integer(0), at), value(*d, at)), "derivative");
}

auto relative_degree_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = random_affine(r);
    const auto d = relative_degree(s);
    if (!d) {
        return "refused";
    }
    return holds(d->degree == 2 && d->lie.size() == 3, "degree of a second order chain");
}

// The second derivative of the output is v.
auto feedback_linearization_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = random_affine(r);
    const double v = r.quarters();
    const auto u = feedback_linearization(s, Expr::real(v));
    const auto first = lie_derivative(s.h, s.f, s.states);
    if (!u || !first) {
        return "refused";
    }
    const auto at = point(r);
    return holds(close_to(rate(*first, s, *u, at), v), "not linearized");
}

auto sliding_mode_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = random_affine(r);
    const std::vector<double> c{r.between(0.2, 3)};
    const double gain = r.between(0.2, 3);
    const auto m = sliding_mode(s, c, gain, 0.5);
    if (!m) {
        return "refused";
    }
    const auto at = point(r);
    const double sv = value(m->surface, at);
    return holds(close_to(rate(m->surface, s, m->input, at), -gain * std::tanh(sv / 0.5)),
                 "surface dynamics");
}

// V' = -sum k z^2 along the closed loop.
auto backstepping_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 3);
    const std::vector<std::string> names{"a", "b", "c"};
    StrictFeedback s;
    std::vector<double> gains;
    for (std::size_t i = 0; i < n; ++i) {
        s.states.push_back(names.at(i));
        auto f = Expr::integer(0);
        auto g = Expr::integer(r.below(2) == 0 ? 1 : -2);
        for (std::size_t j = 0; j <= i; ++j) {
            const auto x = Expr::symbol(names.at(j));
            const auto coefficient = Expr::integer(r.integer(-2, 2));
            const auto power = Expr::integer(r.integer(1, 2));
            f = f.add(coefficient.mul(x.pow(power)));
        }
        s.f.push_back(f);
        s.g.push_back(g);
        gains.push_back(r.between(0.5, 3));
    }
    const auto b = backstepping(s, gains);
    if (!b) {
        return "refused";
    }
    std::unordered_map<std::string, double> at;
    for (std::size_t i = 0; i < n; ++i) {
        at[names.at(i)] = r.between(-0.5, 0.5);
    }
    AffineSystem whole{.states = s.states, .f = {}, .g = {}, .h = Expr::integer(0)};
    for (std::size_t i = 0; i < n; ++i) {
        const bool last = i + 1 == n;
        whole.f.push_back(last ? s.f.at(i)
                               : s.f.at(i).add(s.g.at(i).mul(Expr::symbol(names.at(i + 1)))));
        whole.g.push_back(last ? s.g.at(i) : Expr::integer(0));
    }
    double want = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double z = value(b->z.at(i), at);
        want -= gains.at(i) * z * z;
    }
    const double got = rate(b->lyapunov, whole, b->input, at);
    return holds(std::abs(got - want) <= 1e-3 * (1 + std::abs(want)),
                 std::format("V' {} instead of {}", got, want));
}

auto simulate_mrac_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double a = r.between(-1, 2);
    const double b = r.between(0.5, 3);
    const double am = -r.between(1, 4);
    const Mrac m{.a = {1, 1, {a}}, .b = {1, 1, {b}}, .am = {1, 1, {am}}, .bm = {1, 1, {-am}},
                 .q = {1, 1, {1.0}}};
    const auto out = simulate_mrac(m, [](double t) { return std::sin(t) + 1.0; }, 8.0, 41);
    if (!out) {
        return "refused";
    }
    // e^2 p / 2 + (kx error)^2 / (2 rate) + (kr error)^2 / (2 rate) does not increase.
    const double p = -1.0 / (2 * am);
    double before = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < out->times.size(); ++k) {
        const double e = out->states.at(k, 0) - out->model_states.at(k, 0);
        const double kx = out->gains.at(k, 0) - (am - a) / b;
        const double kr = out->gains.at(k, 1) - (-am) / b;
        const double v = p * e * e / 2 + kx * kx / (2 * m.state_rate) +
                         kr * kr / (2 * m.reference_rate);
        if (v > before * (1 + 1e-5) + 1e-9) {
            return "the Lyapunov function increases";
        }
        before = v;
    }
    return fuzz::pass();
}

// Odd polynomials: n(a) = c1 + 3 c3 a^2 / 4 + 5 c5 a^4 / 8.
auto describing_function_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double c1 = r.quarters();
    const double c3 = r.quarters();
    const double c5 = r.quarters();
    const double a = r.between(0.1, 3);
    const auto n = describing_function(
        [=](double v) { return c1 * v + c3 * v * v * v + c5 * v * v * v * v * v; }, a);
    if (!n) {
        return "refused";
    }
    const double want = c1 + 0.75 * c3 * a * a + 0.625 * c5 * a * a * a * a;
    return holds(std::abs(*n - want) <= 1e-7 * (1 + std::abs(want)), "first harmonic");
}

auto df_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double slope = r.between(-3, 3);
    const double width = r.between(0.1, 2);
    const double a = r.between(0.1, 4);
    const auto sat = [=](double v) { return slope * std::clamp(v, -width, width); };
    const auto dead = [=](double v) { return slope * (v - std::clamp(v, -width, width)); };
    const auto sign = [=](double v) { return v > 0 ? slope : v < 0 ? -slope : 0.0; };
    const auto close = [](Complex x, double y) { return std::abs(x - y) <= 1e-6 * (1 + std::abs(y)); };
    const auto one = describing_function(sat, a);
    const auto two = describing_function(dead, a);
    const auto three = describing_function(sign, a);
    if (!one || !two || !three) {
        return "refused";
    }
    const auto df_saturation_result = df_saturation(slope, width, a);
    if (!df_saturation_result) { return "df_saturation gives an error"; }
    if (!close(*one, *df_saturation_result)) {
        return "saturation";
    }
    const auto df_dead_zone_result = df_dead_zone(slope, width, a);
    if (!df_dead_zone_result) { return "df_dead_zone gives an error"; }
    if (!close(*two, *df_dead_zone_result)) {
        return "dead zone";
    }
    return df_relay(slope, a).transform([&](const auto& value) -> fuzz::Verdict { return holds(close(*three, value), "relay"); }).value_or(fuzz::Verdict{"df_relay gives an error"});
}

auto df_hysteresis_relay_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double m = r.between(0.1, 3);
    const double h = r.between(0.0, 1);
    const double a = h + r.between(0.05, 2);
    // Over one period of a sin t the relay switches up at asin(h / a) and down half a period later.
    const double up = std::asin(h / a);
    Complex sum{};
    const int steps = 20000;
    for (int k = 0; k < steps; ++k) {
        const double t = up + 2 * pi * (k + 0.5) / steps;
        const double out = k < steps / 2 ? m : -m;
        sum += Complex{out * std::sin(t), out * std::cos(t)};
    }
    const Complex want = sum * (2 * pi / steps) / (pi * a);
    const auto got = df_hysteresis_relay(m, h, a);
    return holds(got && std::abs(*got - want) <= 1e-6 * (1 + std::abs(want)), "hysteresis");
}

auto limit_cycles_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    // 1 / (s (s+1) (s+c)) crosses at w = sqrt c with gain c (c+1); relay: a = 4 m / (pi c (c+1)).
    const double c = r.between(0.3, 4);
    const double m = r.between(0.2, 3);
    const auto g = lti::make_transfer({1}, {0, c, 1 + c, 1});
    if (!g) { return "make_transfer gives an error"; }
    const auto out = limit_cycles(*g, [m](double a) { return df_relay(m, a); }, 1e-4, 1e3);
    if (!out || out->size() != 1) {
        return "one cycle expected";
    }
    const double a = 4 * m / (pi * c * (c + 1));
    return holds(std::abs(out->front().amplitude - a) <= 1e-6 * a &&
                     std::abs(out->front().frequency - std::sqrt(c)) <= 1e-6,
                 "amplitude and frequency");
}

auto random_stable_transfer(Random& r) -> Result<TransferFunction> {
    const double a = static_cast<double>(r.integer(1, 8)) / 4;
    const double b = static_cast<double>(r.integer(1, 8)) / 4;
    const double k = static_cast<double>(r.integer(-4, 8)) / 2;
    return lti::make_transfer({k == 0 ? 1.0 : k, r.below(2) == 0 ? 0.0 : 0.5}, {b, a, 1.0});
}

// Proven stable for the sector means stable for every constant gain in it.
auto circle_criterion_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = random_stable_transfer(r);
    if (!g) { return "random_stable_transfer gives an error"; }
    const double low = static_cast<double>(r.integer(0, 4)) / 4;
    const double high = low + static_cast<double>(r.integer(1, 20)) / 4;
    const auto ok = circle_criterion(*g, low, high);
    if (!ok) {
        return "refused";
    }
    if (!*ok) {
        return fuzz::skip();
    }
    for (int i = 0; i <= 8; ++i) {
        const double k = low + (high - low) * i / 8;
        // s^2 + (a + k n1) s + b + k n0
        const double n1 = g->num.size() > 1 ? g->num.at(1) : 0.0;
        if (!(g->den.at(1) + k * n1 > 0) || !(g->den.at(0) + k * g->num.at(0) > 0)) {
            return std::format("gain {} in the sector is unstable", k);
        }
    }
    return fuzz::pass();
}

auto popov_criterion_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = random_stable_transfer(r);
    if (!g) { return "random_stable_transfer gives an error"; }
    const double high = static_cast<double>(r.integer(1, 40)) / 4;
    const auto out = popov_criterion(*g, high);
    const auto circle = circle_criterion(*g, 0, high);
    if (!out || !circle) {
        return "refused";
    }
    if (*circle && !out->satisfied) {
        return "the circle criterion holds and Popov does not";
    }
    if (!out->satisfied) {
        return fuzz::skip();
    }
    const double n1 = g->num.size() > 1 ? g->num.at(1) : 0.0;
    for (int i = 0; i <= 8; ++i) {
        const double k = high * i / 8;
        if (!(g->den.at(1) + k * n1 > 0) || !(g->den.at(0) + k * g->num.at(0) > 0)) {
            return std::format("gain {} in the sector is unstable", k);
        }
    }
    // The inequality itself at sampled frequencies.
    for (int k = -20; k <= 20; ++k) {
        const double w = std::pow(10.0, k / 8.0);
        const auto v = lti::evaluate(*g, {0, w});
        if (v && !(((1.0 + Complex(0, w * out->multiplier)) * *v).real() + 1 / high > -1e-9)) {
            return "the multiplier does not satisfy the inequality";
        }
    }
    return fuzz::pass();
}

auto mu_bounds_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 4);
    std::vector<std::vector<Complex>> m(n, std::vector<Complex>(n));
    for (auto& row : m) {
        for (auto& z : row) {
            z = {r.quarters(), r.quarters()};
        }
    }
    std::vector<std::size_t> blocks;
    for (std::size_t left = n; left > 0;) {
        const std::size_t k = r.size(1, static_cast<std::int64_t>(left));
        blocks.push_back(k);
        left -= k;
    }
    const auto b = mu_bounds(m, blocks);
    if (!b) {
        return "refused";
    }
    if (!(b->lower <= b->upper)) {
        return "crossed bounds";
    }
    // Scaling the matrix scales both bounds.
    auto twice = m;
    for (auto& row : twice) {
        for (auto& z : row) {
            z *= 2.0;
        }
    }
    const auto c = mu_bounds(twice, blocks);
    if (!c || std::abs(c->upper - 2 * b->upper) > 1e-5 * (1 + b->upper)) {
        return "scaling";
    }
    // For up to three full blocks mu equals the scaled norm, so the lower bound should be near.
    return holds(blocks.size() > 1 || b->lower >= b->upper * (1 - 1e-5),
                 std::format("one full block: {} below the norm {}", b->lower, b->upper));
}

auto scalar_plant(double p) -> Result<StateSpace> {
    return lti::make_state_space({1, 1, {p}}, {1, 1, {1.0}}, {1, 1, {1.0}}, {1, 1, {0.0}});
}

auto schedule_lqr_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    std::vector<double> points{r.quarters()};
    for (std::size_t k = r.size(0, 3); k > 0; --k) {
        points.push_back(points.back() + 0.25 * static_cast<double>(r.integer(1, 8)));
    }
    const auto s = schedule_lqr(scalar_plant, points, lti::identity(1), lti::identity(1));
    if (!s || s->gains.size() != points.size()) {
        return "refused";
    }
    for (std::size_t i = 0; i < points.size(); ++i) {
        const double p = points.at(i);
        const double want = p + std::sqrt(p * p + 1);
        if (std::abs(s->gains.at(i).entries().front() - want) > 1e-8 * (1 + std::abs(want))) {
            return "gain";
        }
    }
    return fuzz::pass();
}

auto scheduled_gain_law(double at) -> Verdict {
    const GainSchedule s{.points = {-1, 0, 2},
                         .gains = {{1, 1, {3.0}}, {1, 1, {5.0}}, {1, 1, {1.0}}}};
    const auto g = scheduled_gain(s, at);
    if (!g) {
        return holds(!std::isfinite(at), "refused");
    }
    const double want = at <= -1 ? 3.0 : at <= 0 ? 5.0 + 2.0 * at : at <= 2 ? 5.0 - 2.0 * at : 1.0;
    return holds(std::abs(g->entries().front() - want) <= 1e-12 * 8, "interpolation");
}

struct Data {
    std::vector<double> u, y, a, b;
};

auto data(Random& r) -> Data {
    Data d;
    // A stable second order model from its poles.
    const double p = static_cast<double>(r.integer(-3, 3)) / 4;
    const double q = static_cast<double>(r.integer(-3, 3)) / 4;
    d.a = {-(p + q), p * q};
    d.b = {static_cast<double>(r.integer(1, 8)) / 4, static_cast<double>(r.integer(-8, 8)) / 4};
    for (std::size_t k = 0; k < 120; ++k) {
        d.u.push_back(r.quarters());
        const auto lag = [k](const std::vector<double>& v, std::size_t i) {
            return k >= i ? v.at(k - i) : 0.0;
        };
        d.y.push_back(-d.a[0] * lag(d.y, 1) - d.a[1] * lag(d.y, 2) + d.b[0] * lag(d.u, 1) +
                      d.b[1] * lag(d.u, 2));
    }
    return d;
}

auto same(const std::vector<double>& a, const std::vector<double>& b, double tolerance) -> bool {
    return std::ranges::equal(a, b,
                              [=](double x, double y) { return std::abs(x - y) <= tolerance; });
}

// Noise-free data give the model back.
auto arx_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto d = data(r);
    const auto m = arx(d.u, d.y, 2, 2);
    if (!m) {
        return fuzz::skip();  // a common factor leaves the orders undetermined
    }
    return holds(same(m->a, d.a, 1e-5) && same(m->b, d.b, 1e-5), "arx");
}

auto armax_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    auto d = data(r);
    std::vector<double> noise;
    const double c = static_cast<double>(r.integer(-2, 2)) / 4;
    std::vector<double> y;
    for (std::size_t k = 0; k < d.u.size(); ++k) {
        noise.push_back(0.01 * r.between(-1, 1));
        const auto lag = [k](const std::vector<double>& v, std::size_t i) {
            return k >= i ? v.at(k - i) : 0.0;
        };
        y.push_back(-d.a[0] * lag(y, 1) - d.a[1] * lag(y, 2) + d.b[0] * lag(d.u, 1) +
                    d.b[1] * lag(d.u, 2) + noise.back() + c * lag(noise, 1));
    }
    const auto m = armax(d.u, y, 2, 2, 1);
    const auto plain = arx(d.u, y, 2, 2);
    if (!m || !plain) {
        return fuzz::skip();
    }
    // The extra coefficient never makes the prediction worse, and b1 is near.
    return holds(m->residual_variance <= plain->residual_variance * (1 + 1e-9) &&
                     std::abs(m->b.at(0) - d.b[0]) <= 0.05,
                 "armax");
}

auto subspace_identify_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto d = data(r);
    const auto column = [](const std::vector<double>& v) {
        return RealMatrix(v.size(), 1, v);
    };
    const auto s = subspace_identify(column(d.u), column(d.y), 2, 5);
    const auto exact = arx(d.u, d.y, 2, 2);
    if (!s || !exact) {
        return fuzz::skip();
    }
    // The same transfer function at points off the circle.
    const Complex z{0.3, 1.4};
    const auto got = lti::to_transfer(s->system);
    if (!got) {
        return "no transfer";
    }
    const auto v = lti::evaluate(got->entries.front(), z);
    const Complex want = (d.b[0] * z + d.b[1]) / (z * z + d.a[0] * z + d.a[1]);
    return holds(v && std::abs(*v - want) <= 1e-5 * (1 + std::abs(want)), "subspace");
}

auto fit_frequency_response_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::vector<double> den{r.between(0.5, 5), r.between(0.5, 4)};
    const std::vector<double> num{r.quarters(), r.quarters()};
    std::vector<double> w;
    std::vector<Complex> h;
    for (int k = -6; k <= 6; ++k) {
        w.push_back(std::pow(10.0, k / 5.0));
        const Complex s{0, w.back()};
        h.push_back((num[0] + num[1] * s) / (den[0] + den[1] * s + s * s));
    }
    const auto f = fit_frequency_response(w, h, 1, 2);
    if (!f) {
        return holds(num[0] == 0 && num[1] == 0, "refused");
    }
    for (const double v : {0.05, 0.7, 3.0, 30.0}) {
        const Complex s{0, v};
        const Complex want = (num[0] + num[1] * s) / (den[0] + den[1] * s + s * s);
        const auto got = lti::evaluate(*f, s);
        if (!got || std::abs(*got - want) > 1e-7 * (1 + std::abs(want))) {
            return "response";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("fuzz: nimblecas.control_design", 100)
        .function("care", care_law, seed)
        .function("dare", dare_law, seed)
        .function("riccati", riccati_law, seed)
        .function("ackermann", ackermann_law, seed)
        .function("place", place_law, seed)
        .function("observer_gain", observer_gain_law, seed)
        .function("observer_controller", observer_controller_law, seed)
        .function("lqr", lqr_law, seed)
        .function("kalman_gain", kalman_gain_law, seed)
        .function("lqi", lqi_law, seed)
        .function("lqg", lqg_law, seed)
        .function("h2_synthesis", h2_synthesis_law, seed)
        .function("hinf_central", hinf_central_law, seed)
        .function("hinf_synthesis", hinf_synthesis_law, seed)
        .function("pid_transfer", pid_transfer_law, fuzz::reals(-9.0, 9.0), fuzz::reals(-9.0, 9.0),
                  fuzz::reals(-9.0, 9.0), fuzz::reals(0.01, 100.0))
        .function("fit_fopdt", fit_fopdt_law, seed)
        .function("tune_step", tune_step_law, seed)
        .function("tune_ultimate", tune_ultimate_law, seed)
        .function("design_pid", design_pid_law, seed)
        .function("lead_lag", lead_lag_law, fuzz::reals(-85.0, 85.0), fuzz::reals(0.01, 100.0),
                  fuzz::reals(0.01, 100.0))
        .function("smith_predictor", smith_predictor_law, seed)
        .function("solve_qp", solve_qp_law, seed)
        .function("solve_qp", scaled_qp_law, seed)
        .function("mpc", mpc_law, seed)
        .function("lie_derivative", lie_derivative_law, seed)
        .function("relative_degree", relative_degree_law, seed)
        .function("feedback_linearization", feedback_linearization_law, seed)
        .function("sliding_mode", sliding_mode_law, seed)
        .function("backstepping", backstepping_law, seed)
        .function("simulate_mrac", simulate_mrac_law, seed)
        .function("describing_function", describing_function_law, seed)
        .function("df_saturation", df_law, seed)
        .function("df_dead_zone", df_law, seed)
        .function("df_relay", df_law, seed)
        .function("df_hysteresis_relay", df_hysteresis_relay_law, seed)
        .function("limit_cycles", limit_cycles_law, seed)
        .function("circle_criterion", circle_criterion_law, seed)
        .function("popov_criterion", popov_criterion_law, seed)
        .function("mu_bounds", mu_bounds_law, seed)
        .function("schedule_lqr", schedule_lqr_law, seed)
        .function("scheduled_gain", scheduled_gain_law, fuzz::reals(-5.0, 5.0))
        .function("arx", arx_law, seed)
        .function("armax", armax_law, seed)
        .function("subspace_identify", subspace_identify_law, seed)
        .function("fit_frequency_response", fit_frequency_response_law, seed)
        .run();
}
