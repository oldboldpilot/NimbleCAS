// The device functions behind nimblecas.special and nimblecas.sde, for CUDA and for HIP.
// @author Olumuyiwa Oluwasanmi
//
// `status` is the code of gpu_bridge.h: 0, 1 outside the domain, 2 on overflow.
#ifndef NIMBLECAS_GPU_SPECIAL_SDE_DEVICE_CUH
#define NIMBLECAS_GPU_SPECIAL_SDE_DEVICE_CUH

#include "gpu_bridge.h"
#include "gpu_random.cuh"

namespace nimblecas::gpu_dev {

__device__ inline auto standard_normal(std::uint64_t key, std::uint64_t step) -> double {
    constexpr double kTwoPi = 6.28318530717958647692;
    const double u1 = fmax(uniform_unit(counter_u64(key, 2ULL * step)), 1e-300);
    const double u2 = uniform_unit(counter_u64(key, 2ULL * step + 1ULL));
    return sqrt(-2.0 * log(u1)) * cos(kTwoPi * u2);
}

__device__ inline auto lambert_w0(double x, int& status) -> double {
    constexpr double kInvE = 0.36787944117144232160;
    constexpr double kE = 2.71828182845904523536;
    if (!isfinite(x) || x < -kInvE) {
        status = 1;
        return 0.0;
    }
    if (x == 0.0) { status = 0; return 0.0; }
    if (x == -kInvE) { status = 0; return -1.0; }
    double w = 0.0;
    if (x < -0.15) {
        const double p = sqrt(fmax(0.0, 2.0 * (kE * x + 1.0)));
        w = -1.0 + p - (1.0 / 3.0) * p * p + (11.0 / 72.0) * p * p * p;
    } else if (x < 1.5) {
        w = x / (1.0 + x);
    } else {
        const double l1 = log(x);
        const double l2 = log(l1);
        w = l1 - l2 + l2 / l1;
    }
    for (int iter = 0; iter < 64; ++iter) {
        const double ew = exp(w);
        const double f = w * ew - x;
        const double wp1 = w + 1.0;
        const double denom = ew * wp1 - ((w + 2.0) * f) / (2.0 * wp1);
        const double dw = f / denom;
        w -= dw;
        if (fabs(dw) <= 1e-15 * fmax(1.0, fabs(w))) {
            status = isfinite(w) ? 0 : 2;
            return w;
        }
    }
    status = 2;
    return w;
}

__device__ inline auto dawson(double x, int& status) -> double {
    constexpr double kInvSqrtPi = 0.56418958354775628695;
    if (!isfinite(x)) { status = 1; return 0.0; }
    const double ax = fabs(x);
    if (ax <= 0.2) {
        const double x2 = x * x;
        double sum = 1.0, term = 1.0;
        for (int k = 1; k <= 20; ++k) {
            term *= -2.0 * x2 / static_cast<double>(2 * k + 1);
            sum += term;
            if (fabs(term) <= 1e-16) break;
        }
        status = 0;
        return x * sum;
    }
    if (ax > 50.0) {
        // The asymptotic series, DLMF 7.12.1, as in nimblecas::dawson. The sampling formula below
        // counts its steps in an int, which a large x exceeds.
        const double y = 0.5 / (ax * ax);
        status = 0;
        return 0.5 / x * (1.0 + y * (1.0 + 3.0 * y * (1.0 + 5.0 * y * (1.0 + 7.0 * y))));
    }
    constexpr double h = 0.2;
    const double sign = x < 0.0 ? -1.0 : 1.0;
    const int n0 = 2 * static_cast<int>(llround(0.5 * ax / h));
    const double xp = ax - static_cast<double>(n0) * h;
    double e1v = exp(2.0 * xp * h);
    const double e2 = e1v * e1v;
    double d1 = static_cast<double>(n0 + 1);
    double d2 = d1 - 2.0;
    double sum = 0.0;
    for (int i = 0; i < 18; ++i) {
        const double t = static_cast<double>(2 * i + 1) * h;
        const double c = exp(-(t * t));
        sum += c * (e1v / d1 + 1.0 / (d2 * e1v));
        d1 += 2.0;
        d2 -= 2.0;
        e1v *= e2;
    }
    status = 0;
    return sign * kInvSqrtPi * exp(-xp * xp) * sum;
}

__device__ inline auto erfi(double x, int& status) -> double {
    constexpr double kInvSqrtPi = 0.56418958354775628695;
    if (!isfinite(x)) { status = 1; return 0.0; }
    if (fabs(x) <= 1.0) {
        const double x2 = x * x;
        double sum = x, term = x;
        for (int k = 1; k <= 40; ++k) {
            term *= x2 / static_cast<double>(k);
            const double add = term / static_cast<double>(2 * k + 1);
            sum += add;
            if (fabs(add) <= 1e-16 * fmax(1.0, fabs(sum))) break;
        }
        status = 0;
        return (2.0 * kInvSqrtPi) * sum;
    }
    int d_st = 0;
    const double d = dawson(x, d_st);
    const double ex2 = exp(x * x);
    if (!isfinite(ex2)) { status = 2; return 0.0; }
    status = d_st;
    return (2.0 * kInvSqrtPi) * ex2 * d;
}

__device__ inline auto dilog_series(double t) -> double {
    double sum = 0.0, tk = t;
    for (int k = 1; k <= 80; ++k) {
        const double add = tk / (static_cast<double>(k) * static_cast<double>(k));
        sum += add;
        if (fabs(add) <= 1e-16 * fmax(1.0, fabs(sum))) break;
        tk *= t;
    }
    return sum;
}

__device__ inline auto dilog(double x, int& status) -> double {
    constexpr double kPi2 = 9.86960440108935861883;
    if (!isfinite(x) || x > 1.0) { status = 1; return 0.0; }
    status = 0;
    if (x == 0.0) return 0.0;
    if (x == 1.0) return kPi2 / 6.0;
    if (x == -1.0) return -kPi2 / 12.0;
    if (x > 0.5) return kPi2 / 6.0 - log(x) * log(1.0 - x) - dilog_series(1.0 - x);
    if (x < -1.0) {
        const double inv_x = 1.0 / x;
        const double lnx = log(-x);
        double li_inv = 0.0;
        if (inv_x >= -0.5) {
            li_inv = dilog_series(inv_x);
        } else {
            const double u = inv_x / (inv_x - 1.0);
            const double ln1my = log(1.0 - inv_x);
            li_inv = -dilog_series(u) - 0.5 * ln1my * ln1my;
        }
        return -kPi2 / 6.0 - 0.5 * lnx * lnx - li_inv;
    }
    if (x < -0.5) {
        const double u = x / (x - 1.0);
        const double ln1mx = log(1.0 - x);
        return -dilog_series(u) - 0.5 * ln1mx * ln1mx;
    }
    return dilog_series(x);
}

struct LambertW0 {
    __device__ auto operator()(double x, int& status) const -> double {
        return lambert_w0(x, status);
    }
};
struct Dawson {
    __device__ auto operator()(double x, int& status) const -> double { return dawson(x, status); }
};
struct Erfi {
    __device__ auto operator()(double x, int& status) const -> double { return erfi(x, status); }
};
struct Dilog {
    __device__ auto operator()(double x, int& status) const -> double { return dilog(x, status); }
};

__device__ inline auto sde_terminal(const gpu_bridge::SdeProblem& problem, std::uint64_t path_idx)
    -> double {
    const auto [model, scheme, x0, p1, p2, p3, T, steps, seed] = problem;
    const std::uint64_t path_seed = (scheme == 2) ? (seed ^ path_idx) : splitmix64(seed ^ path_idx);
    const std::uint64_t key = splitmix64(path_seed);
    const double dt = T / static_cast<double>(steps);
    const double sqrt_dt = sqrt(dt);
    double x = x0;
    for (std::uint64_t n = 0; n < steps; ++n) {
        const double z = standard_normal(key, n);
        const double dw = sqrt_dt * z;
        const double ax = (model == 0) ? (p1 * x) : (p1 * (p2 - x));
        const double bx = (model == 0) ? (p2 * x) : p3;
        const double bpx = (model == 0) ? p2 : 0.0;
        if (scheme == 0) {
            x = x + ax * dt + bx * dw;
        } else if (scheme == 1) {
            x = x + ax * dt + bx * dw + 0.5 * bx * bpx * (dw * dw - dt);
        } else {
            const double ups = x + ax * dt + bx * dw;
            const double a_ups = (model == 0) ? (p1 * ups) : (p1 * (p2 - ups));
            const double u_plus = x + ax * dt + bx * sqrt_dt;
            const double u_minus = x + ax * dt - bx * sqrt_dt;
            const double b_plus = (model == 0) ? (p2 * u_plus) : p3;
            const double b_minus = (model == 0) ? (p2 * u_minus) : p3;
            x = x + 0.5 * (a_ups + ax) * dt + 0.25 * (b_plus + b_minus + 2.0 * bx) * dw +
                0.25 * (b_plus - b_minus) * (dw * dw - dt) / sqrt_dt;
        }
    }
    return x;
}

}  // namespace nimblecas::gpu_dev

#endif  // NIMBLECAS_GPU_SPECIAL_SDE_DEVICE_CUH
