// Apple Metal compute kernels for nimblecas.special and nimblecas.sde.
// @author Olumuyiwa Oluwasanmi
//
// Arrays are buffer textures, which know their length: a write past the end is dropped.
#include <metal_stdlib>
using namespace metal;

inline auto splitmix64_mtl(uint64_t x) -> uint64_t {
    x += 0x9E3779B97F4A7C15UL;
    uint64_t z = x;
    z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9UL;
    z = (z ^ (z >> 27U)) * 0x94D049BB133111EBUL;
    return z ^ (z >> 31U);
}

inline auto rotl64_mtl(uint64_t x, uint r) -> uint64_t {
    return (x << r) | (x >> (64U - r));
}

inline auto counter_u64_mtl(uint64_t key, uint64_t counter) -> uint64_t {
    const uint64_t parity = 0x1BD11BDAA9FC1A22UL;
    uint64_t k0 = key;
    uint64_t k1 = splitmix64_mtl(key);
    uint64_t ks[3] = {k0, k1, parity ^ k0 ^ k1};
    uint64_t x0 = counter + k0;
    uint64_t x1 = k1;
    const uint rot[8] = {16U, 42U, 12U, 31U, 16U, 32U, 24U, 21U};
    for (uint r = 0; r < 20U; ++r) {
        x0 += x1;
        x1 = rotl64_mtl(x1, rot[r % 8U]);
        x1 ^= x0;
        if ((r + 1U) % 4U == 0U) {
            uint s = (r + 1U) / 4U;
            x0 += ks[s % 3U];
            x1 += ks[(s + 1U) % 3U] + s;
        }
    }
    return x0 ^ x1;
}

inline auto uniform_unit_mtl(uint64_t bits) -> float {
    return float(bits >> 40U) * (1.0f / 16777216.0f);
}

inline auto standard_normal_mtl(uint64_t key, uint64_t step) -> float {
    float u1 = max(uniform_unit_mtl(counter_u64_mtl(key, 2UL * step)), 1e-30f);
    float u2 = uniform_unit_mtl(counter_u64_mtl(key, 2UL * step + 1UL));
    return sqrt(-2.0f * log(u1)) * cos(6.2831853071795864f * u2);
}

// What a function gives for one argument. status: 0, 1 outside the domain, 2 without a finite value.
struct Answer {
    float value;
    int status;
};

using Input = texture_buffer<float, access::read>;
using Values = texture_buffer<float, access::write>;
using Statuses = texture_buffer<int, access::write>;

inline auto give(Answer a, Values out, Statuses status, uint gid) -> void {
    out.write(float4(a.value), gid);
    status.write(int4(a.status), gid);
}

inline auto lambert_w0_mtl(float x) -> Answer {
    const float inv_e = 0.36787944117f;
    if (!isfinite(x) || x < -inv_e) {
        return {0.0f, 1};
    }
    if (x == 0.0f) return {0.0f, 0};
    float w = (x < 1.5f) ? (x / (1.0f + x)) : (log(x) - log(log(x)));
    for (int iter = 0; iter < 32; ++iter) {
        float ew = exp(w);
        float f = w * ew - x;
        float wp1 = w + 1.0f;
        float dw = f / (ew * wp1 - ((w + 2.0f) * f) / (2.0f * wp1));
        w -= dw;
        if (abs(dw) <= 1e-6f * max(1.0f, abs(w))) break;
    }
    return {w, isfinite(w) ? 0 : 2};
}

kernel void lambert_w0_kernel(Input x [[texture(0)]], Values out [[texture(1)]], Statuses status [[texture(2)]],
                       uint gid [[thread_position_in_grid]]) {
    give(lambert_w0_mtl(x.read(gid).x), out, status, gid);
}

// Dawson's integral of a finite x.
inline auto dawson_mtl(float x) -> float {
    const float ax = abs(x);
    if (ax <= 0.2f) {
        const float x2 = x * x;
        float sum = 1.0f, term = 1.0f;
        for (int k = 1; k <= 12; ++k) {
            term *= -2.0f * x2 / float(2 * k + 1);
            sum += term;
        }
        return x * sum;
    }
    if (ax > 10.0f) {
        // The asymptotic series, DLMF 7.12.1, as in nimblecas::dawson; its error here is below the
        // rounding of a float. The sampling formula below counts its steps in an int, which a
        // large x exceeds.
        const float y = 0.5f / (ax * ax);
        return 0.5f / x * (1.0f + y * (1.0f + 3.0f * y * (1.0f + 5.0f * y * (1.0f + 7.0f * y))));
    }
    const float h = 0.2f;
    const float sign = (x < 0.0f) ? -1.0f : 1.0f;
    const int n0 = 2 * int(round(0.5f * ax / h));
    const float xp = ax - float(n0) * h;
    float e1v = exp(2.0f * xp * h);
    const float e2 = e1v * e1v;
    float d1 = float(n0 + 1), d2 = d1 - 2.0f, sum = 0.0f;
    for (int i = 0; i < 14; ++i) {
        const float t = float(2 * i + 1) * h;
        sum += exp(-(t * t)) * (e1v / d1 + 1.0f / (d2 * e1v));
        d1 += 2.0f; d2 -= 2.0f; e1v *= e2;
    }
    return sign * 0.5641895835f * exp(-xp * xp) * sum;
}

kernel void dawson_kernel(Input x [[texture(0)]], Values out [[texture(1)]], Statuses status [[texture(2)]],
                          uint gid [[thread_position_in_grid]]) {
    const float v = x.read(gid).x;
    give(isfinite(v) ? Answer{dawson_mtl(v), 0} : Answer{0.0f, 1}, out, status, gid);
}

inline auto erfi_mtl(float x) -> Answer {
    if (!isfinite(x)) return {0.0f, 1};
    float res;
    if (abs(x) <= 1.0f) {
        float x2 = x * x, sum = x, term = x;
        for (int k = 1; k <= 12; ++k) {
            term *= x2 / float(k);
            sum += term / float(2 * k + 1);
        }
        res = 1.1283791671f * sum;
    } else {
        // exp(x^2) without the rounding of x^2: the square of a multiple of 1/16 is exact.
        const float near = round(x * 16.0f) / 16.0f;
        res = 1.1283791671f * exp(near * near) * exp((x - near) * (x + near)) * dawson_mtl(x);
    }
    return {res, isfinite(res) ? 0 : 2};
}

kernel void erfi_kernel(Input x [[texture(0)]], Values out [[texture(1)]], Statuses status [[texture(2)]],
                       uint gid [[thread_position_in_grid]]) {
    give(erfi_mtl(x.read(gid).x), out, status, gid);
}

inline auto dilog_series_mtl(float t) -> float {
    float sum = 0.0f, tk = t;
    for (int k = 1; k <= 40; ++k) {
        sum += tk / float(k * k);
        tk *= t;
    }
    return sum;
}

inline auto dilog_mtl(float x) -> Answer {
    const float pi2 = 9.8696044011f;
    if (!isfinite(x) || x > 1.0f) return {0.0f, 1};
    if (x == 0.0f) return {0.0f, 0};
    if (x == 1.0f) return {pi2 / 6.0f, 0};
    if (x > 0.5f) return {pi2 / 6.0f - log(x) * log(1.0f - x) - dilog_series_mtl(1.0f - x), 0};
    if (x < -0.5f) {
        float u = x / (x - 1.0f);
        float ln1mx = log(1.0f - x);
        return {-dilog_series_mtl(u) - 0.5f * ln1mx * ln1mx, 0};
    }
    return {dilog_series_mtl(x), 0};
}

kernel void dilog_kernel(Input x [[texture(0)]], Values out [[texture(1)]], Statuses status [[texture(2)]],
                       uint gid [[thread_position_in_grid]]) {
    give(dilog_mtl(x.read(gid).x), out, status, gid);
}

struct SdeParams {
    int model;
    int scheme;
    float x0;
    float p1;
    float p2;
    float p3;
    float T;
    uint64_t steps;
    uint64_t seed;
    uint64_t first;  // the number of the first path
};

kernel void sde_terminal_kernel(constant SdeParams& params [[buffer(0)]],
                                Values out_terminals [[texture(0)]],
                                uint gid [[thread_position_in_grid]]) {
    const uint64_t path = params.first + gid;
    uint64_t path_seed = (params.scheme == 2) ? (params.seed ^ path) : splitmix64_mtl(params.seed ^ path);
    uint64_t key = splitmix64_mtl(path_seed);
    float dt = params.T / float(params.steps);
    float sqrt_dt = sqrt(dt);
    float x = params.x0;
    for (uint64_t n = 0; n < params.steps; ++n) {
        float z = standard_normal_mtl(key, n);
        float dw = sqrt_dt * z;
        float ax = (params.model == 0) ? (params.p1 * x) : (params.p1 * (params.p2 - x));
        float bx = (params.model == 0) ? (params.p2 * x) : params.p3;
        float bpx = (params.model == 0) ? params.p2 : 0.0f;
        if (params.scheme == 0) {
            x = x + ax * dt + bx * dw;
        } else if (params.scheme == 1) {
            x = x + ax * dt + bx * dw + 0.5f * bx * bpx * (dw * dw - dt);
        } else {
            float ups = x + ax * dt + bx * dw;
            float a_ups = (params.model == 0) ? (params.p1 * ups) : (params.p1 * (params.p2 - ups));
            float u_plus = x + ax * dt + bx * sqrt_dt;
            float u_minus = x + ax * dt - bx * sqrt_dt;
            float b_plus = (params.model == 0) ? (params.p2 * u_plus) : params.p3;
            float b_minus = (params.model == 0) ? (params.p2 * u_minus) : params.p3;
            x = x + 0.5f * (a_ups + ax) * dt + 0.25f * (b_plus + b_minus + 2.0f * bx) * dw +
                0.25f * (b_plus - b_minus) * (dw * dw - dt) / sqrt_dt;
        }
    }
    out_terminals.write(float4(x), gid);
}
