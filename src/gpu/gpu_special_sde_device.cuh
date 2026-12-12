// Shared device kernels for nimblecas.special and nimblecas.sde (CUDA & ROCm/HIP).
// @author Olumuyiwa Oluwasanmi
#ifndef NIMBLECAS_GPU_SPECIAL_SDE_DEVICE_CUH
#define NIMBLECAS_GPU_SPECIAL_SDE_DEVICE_CUH

#include <math.h>
#include <stdint.h>

namespace nimblecas::gpu_dev {

__device__ inline uint64_t splitmix64_dev(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    uint64_t z = x;
    z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31U);
}

__device__ inline uint64_t rotl64_dev(uint64_t x, unsigned r) {
    return (x << r) | (x >> (64U - r));
}

__device__ inline uint64_t counter_u64_dev(uint64_t key, uint64_t counter) {
    constexpr uint64_t parity = 0x1BD11BDAA9FC1A22ULL;
    const uint64_t k0 = key;
    const uint64_t k1 = splitmix64_dev(key);
    const uint64_t ks[3] = {k0, k1, parity ^ k0 ^ k1};
    uint64_t x0 = counter + k0;
    uint64_t x1 = k1;
    const unsigned rot[8] = {16U, 42U, 12U, 31U, 16U, 32U, 24U, 21U};
    for (unsigned r = 0; r < 20U; ++r) {
        x0 += x1;
        x1 = rotl64_dev(x1, rot[r % 8U]);
        x1 ^= x0;
        if ((r + 1U) % 4U == 0U) {
            const unsigned s = (r + 1U) / 4U;
            x0 += ks[s % 3U];
            x1 += ks[(s + 1U) % 3U] + s;
        }
    }
    return x0 ^ x1;
}

__device__ inline double uniform_unit_dev(uint64_t bits) {
    return static_cast<double>(bits >> 11U) * (1.0 / 9007199254740992.0);
}

__device__ inline double standard_normal_dev(uint64_t key, uint64_t step) {
    constexpr double kTwoPi = 6.28318530717958647692;
    const double u1 = fmax(uniform_unit_dev(counter_u64_dev(key, 2ULL * step)), 1e-300);
    const double u2 = uniform_unit_dev(counter_u64_dev(key, 2ULL * step + 1ULL));
    return sqrt(-2.0 * log(u1)) * cos(kTwoPi * u2);
}

__device__ inline double lambert_w0_dev(double x, int* status) {
    constexpr double kInvE = 0.36787944117144232160;
    constexpr double kE = 2.71828182845904523536;
    if (!isfinite(x) || x < -kInvE) {
        *status = 1;
        return 0.0;
    }
    if (x == 0.0) { *status = 0; return 0.0; }
    if (x == -kInvE) { *status = 0; return -1.0; }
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
            *status = isfinite(w) ? 0 : 2;
            return w;
        }
    }
    *status = 2;
    return w;
}

__device__ inline double dawson_dev(double x, int* status) {
    constexpr double kInvSqrtPi = 0.56418958354775628695;
    if (!isfinite(x)) { *status = 1; return 0.0; }
    const double ax = fabs(x);
    if (ax <= 0.2) {
        const double x2 = x * x;
        double sum = 1.0, term = 1.0;
        for (int k = 1; k <= 20; ++k) {
            term *= -2.0 * x2 / static_cast<double>(2 * k + 1);
            sum += term;
            if (fabs(term) <= 1e-16) break;
        }
        *status = 0;
        return x * sum;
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
    *status = 0;
    return sign * kInvSqrtPi * exp(-xp * xp) * sum;
}

__device__ inline double erfi_dev(double x, int* status) {
    constexpr double kInvSqrtPi = 0.56418958354775628695;
    if (!isfinite(x)) { *status = 1; return 0.0; }
    if (fabs(x) <= 1.0) {
        const double x2 = x * x;
        double sum = x, term = x;
        for (int k = 1; k <= 40; ++k) {
            term *= x2 / static_cast<double>(k);
            const double add = term / static_cast<double>(2 * k + 1);
            sum += add;
            if (fabs(add) <= 1e-16 * fmax(1.0, fabs(sum))) break;
        }
        *status = 0;
        return (2.0 * kInvSqrtPi) * sum;
    }
    int d_st = 0;
    const double d = dawson_dev(x, &d_st);
    const double ex2 = exp(x * x);
    if (!isfinite(ex2)) { *status = 2; return 0.0; }
    *status = d_st;
    return (2.0 * kInvSqrtPi) * ex2 * d;
}

__device__ inline double dilog_series_dev(double t) {
    double sum = 0.0, tk = t;
    for (int k = 1; k <= 80; ++k) {
        const double add = tk / (static_cast<double>(k) * static_cast<double>(k));
        sum += add;
        if (fabs(add) <= 1e-16 * fmax(1.0, fabs(sum))) break;
        tk *= t;
    }
    return sum;
}

__device__ inline double dilog_dev(double x, int* status) {
    constexpr double kPi2 = 9.86960440108935861883;
    if (!isfinite(x) || x > 1.0) { *status = 1; return 0.0; }
    *status = 0;
    if (x == 0.0) return 0.0;
    if (x == 1.0) return kPi2 / 6.0;
    if (x == -1.0) return -kPi2 / 12.0;
    if (x > 0.5) return kPi2 / 6.0 - log(x) * log(1.0 - x) - dilog_series_dev(1.0 - x);
    if (x < -1.0) {
        const double inv_x = 1.0 / x;
        const double lnx = log(-x);
        double li_inv = 0.0;
        if (inv_x >= -0.5) {
            li_inv = dilog_series_dev(inv_x);
        } else {
            const double u = inv_x / (inv_x - 1.0);
            const double ln1my = log(1.0 - inv_x);
            li_inv = -dilog_series_dev(u) - 0.5 * ln1my * ln1my;
        }
        return -kPi2 / 6.0 - 0.5 * lnx * lnx - li_inv;
    }
    if (x < -0.5) {
        const double u = x / (x - 1.0);
        const double ln1mx = log(1.0 - x);
        return -dilog_series_dev(u) - 0.5 * ln1mx * ln1mx;
    }
    return dilog_series_dev(x);
}

__device__ inline double sde_terminal_dev(int model, int scheme, double x0, double p1, double p2,
                                            double p3, double T, uint64_t steps, uint64_t seed,
                                            uint64_t path_idx) {
    const uint64_t path_seed = (scheme == 2) ? (seed ^ path_idx) : splitmix64_dev(seed ^ path_idx);
    const uint64_t key = splitmix64_dev(path_seed);
    const double dt = T / static_cast<double>(steps);
    const double sqrt_dt = sqrt(dt);
    double x = x0;
    for (uint64_t n = 0; n < steps; ++n) {
        const double z = standard_normal_dev(key, n);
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
