// CUDA pricing of European options: Monte Carlo, and the closed-form Greeks.
// @author Olumuyiwa Oluwasanmi

#include "gpu_monte_carlo.cuh"

namespace {

using namespace nimblecas::gpu_dev;
using nimblecas::gpu_bridge::BsExtGreeks;
using nimblecas::gpu_bridge::BsGreeks;

// The mean of the two payoffs of an antithetic pair.
struct EuropeanPath {
    __device__ auto operator()(const PathOption& o, std::uint64_t key, std::uint64_t p) const
        -> double {
        const double z = normal_draw(key, p);
        const double up = o.spot * exp(o.drift + o.vol_sqrt_dt * z);
        const double down = o.spot * exp(o.drift - o.vol_sqrt_dt * z);
        return 0.5 *
               (exercise_value(o.is_call, o.strike, up) +
                exercise_value(o.is_call, o.strike, down)) *
               o.discount;
    }
};

// Fills g rather than returning it: the compiler then contracts the finite differences of the
// extended Greeks in the order that the published results have.
__device__ auto bs_greeks(double S, double K, double r, double q, double v, double T, bool call,
                          BsGreeks& g) -> void {
    g = {};

    if (T == 0.0 || v == 0.0) {
        const double fwd = S * exp((r - q) * T);
        if (call ? fwd > K : fwd < K) {
            const double asset = S * exp(-q * T);
            const double cash = K * exp(-r * T);
            const double sign = call ? 1.0 : -1.0;
            g.price = sign * (asset - cash);
            g.delta = sign * exp(-q * T);
            g.rho = sign * T * cash;
            g.theta = sign * (q * asset - r * cash);
        }
        return;
    }

    const double sqrtT = sqrt(T);
    const double d1 = (log(S / K) + (r - q + 0.5 * v * v) * T) / (v * sqrtT);
    const double d2 = d1 - v * sqrtT;
    const double disc_r = exp(-r * T);
    const double disc_q = exp(-q * T);
    const double norm_cdf_d1 = 0.5 * erfc(-d1 * 0.7071067811865475244);
    const double norm_cdf_neg_d1 = 0.5 * erfc(d1 * 0.7071067811865475244);
    const double norm_cdf_d2 = 0.5 * erfc(-d2 * 0.7071067811865475244);
    const double norm_cdf_neg_d2 = 0.5 * erfc(d2 * 0.7071067811865475244);
    const double pdf_d1 = 0.3989422804014327 * exp(-0.5 * d1 * d1);

    if (call) {
        g.price = S * disc_q * norm_cdf_d1 - K * disc_r * norm_cdf_d2;
        g.delta = disc_q * norm_cdf_d1;
        g.rho = K * T * disc_r * norm_cdf_d2;
        g.theta = -S * disc_q * pdf_d1 * v / (2.0 * sqrtT)
                  - r * K * disc_r * norm_cdf_d2 + q * S * disc_q * norm_cdf_d1;
    } else {
        g.price = K * disc_r * norm_cdf_neg_d2 - S * disc_q * norm_cdf_neg_d1;
        g.delta = -disc_q * norm_cdf_neg_d1;
        g.rho = -K * T * disc_r * norm_cdf_neg_d2;
        g.theta = -S * disc_q * pdf_d1 * v / (2.0 * sqrtT)
                  + r * K * disc_r * norm_cdf_neg_d2 - q * S * disc_q * norm_cdf_neg_d1;
    }
    g.gamma = disc_q * pdf_d1 / (S * v * sqrtT);
    g.vega = S * disc_q * pdf_d1 * sqrtT;
}

__global__ void bs_greeks_kernel(DeviceView<const BsOption> options, DeviceView<BsGreeks> out) {
    const auto count = static_cast<long long>(options.size());
    for (long long i = first_item(); i < count; i += item_stride()) {
        const BsOption o = options[i];
        bs_greeks(o.spot, o.strike, o.rate, o.dividend, o.volatility, o.time, o.is_call != 0,
                  out[i]);
    }
}

__global__ void bs_extended_greeks_kernel(DeviceView<const BsOption> options,
                                          DeviceView<BsExtGreeks> out) {
    const auto count = static_cast<long long>(options.size());
    for (long long i = first_item(); i < count; i += item_stride()) {
        const BsOption o = options[i];
        const double S = o.spot;
        const double K = o.strike;
        const double r = o.rate;
        const double q = o.dividend;
        const double sig = o.volatility;
        const double T = o.time;
        const bool call = (o.is_call != 0);

        const double sqrtT = sqrt(T);
        const double d1 = (log(S / K) + (r - q + 0.5 * sig * sig) * T) / (sig * sqrtT);
        const double d2 = d1 - sig * sqrtT;
        const double phi = 0.3989422804014327 * exp(-0.5 * d1 * d1);
        const double disc_q = exp(-q * T);
        const double disc_r = exp(-r * T);
        const double gamma = disc_q * phi / (S * sig * sqrtT);
        const double vega = S * disc_q * phi * sqrtT;

        BsGreeks base{};
        bs_greeks(S, K, r, q, sig, T, call, base);

        BsExtGreeks g{};
        g.vanna = -disc_q * phi * d2 / sig;
        g.vomma = vega * d1 * d2 / sig;
        g.speed = -gamma / S * (d1 / (sig * sqrtT) + 1.0);
        g.zomma = gamma * (d1 * d2 - 1.0) / sig;
        g.lambda = base.price != 0.0 ? base.delta * S / base.price : 0.0;
        const double norm_cdf_d2 = 0.5 * erfc(-d2 * 0.7071067811865475244);
        const double norm_cdf_neg_d2 = 0.5 * erfc(d2 * 0.7071067811865475244);
        g.dual_delta = call ? -disc_r * norm_cdf_d2 : disc_r * norm_cdf_neg_d2;
        g.dual_gamma = disc_r * (0.3989422804014327 * exp(-0.5 * d2 * d2)) / (K * sig * sqrtT);
        const double norm_cdf_d1 = 0.5 * erfc(-d1 * 0.7071067811865475244);
        const double norm_cdf_neg_d1 = 0.5 * erfc(d1 * 0.7071067811865475244);
        g.epsilon = call ? -S * T * disc_q * norm_cdf_d1 : S * T * disc_q * norm_cdf_neg_d1;
        g.ultima = -vega / (sig * sig) * (d1 * d2 * (1.0 - d1 * d2) + d1 * d1 + d2 * d2);

        const double h = 1e-4 * T;
        BsGreeks up{};
        BsGreeks dn{};
        bs_greeks(S, K, r, q, sig, T + h, call, up);
        bs_greeks(S, K, r, q, sig, T - h, call, dn);
        g.charm = (up.delta - dn.delta) / (2.0 * h);
        g.color = -(up.gamma - dn.gamma) / (2.0 * h);
        g.veta = -(up.vega - dn.vega) / (2.0 * h);

        const double hv = 1e-4 * sig;
        BsGreeks upv{};
        BsGreeks dnv{};
        bs_greeks(S, K, r, q, sig + hv, T, call, upv);
        bs_greeks(S, K, r, q, sig - hv, T, call, dnv);
        g.vera = (upv.rho - dnv.rho) / (2.0 * hv);

        out[i] = g;
    }
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto mc_european_batch(HostView<const BsOption> options, std::uint64_t paths, std::uint64_t seed,
                       HostView<McEstimate> estimates) -> int {
    return price_by_paths(EuropeanPath{}, options, 1, paths, seed, estimates);
}

auto bs_greeks_batch(HostView<const BsOption> options, HostView<BsGreeks> greeks) -> int {
    if (options.empty()) {
        return 0;
    }
    DeviceRun run;
    const auto dev_options = run.upload(options);
    const auto dev_greeks = run.allocate<BsGreeks>(options.size());
    run.launch([&] {
        bs_greeks_kernel<<<choose_blocks(options.size()), kThreads>>>(dev_options.view(),
                                                                      dev_greeks.view());
    });
    run.synchronize();
    run.download(dev_greeks, greeks);
    return run.status();
}

auto bs_extended_greeks_batch(HostView<const BsOption> options, HostView<BsExtGreeks> greeks)
    -> int {
    if (options.empty()) {
        return 0;
    }
    DeviceRun run;
    const auto dev_options = run.upload(options);
    const auto dev_greeks = run.allocate<BsExtGreeks>(options.size());
    run.launch([&] {
        bs_extended_greeks_kernel<<<choose_blocks(options.size()), kThreads>>>(
            dev_options.view(), dev_greeks.view());
    });
    run.synchronize();
    run.download(dev_greeks, greeks);
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
