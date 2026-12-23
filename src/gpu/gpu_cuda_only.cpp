// The functions of the bridge whose kernels exist for CUDA only, for a ROCm or Metal build.
// @author Olumuyiwa Oluwasanmi
//
// nimblecas.gpu does not call these when kHasEveryKernel is false (see cuda_available). They
// complete the interface: a library that lacks them does not link.

#include "gpu_bridge.h"

namespace nimblecas::gpu_bridge {

namespace {
constexpr int kNoKernel = -1;
}  // namespace

auto index_probe_batch(HostView<const std::uint64_t>, HostView<const std::uint64_t>,
                       HostView<std::uint64_t>) -> int {
    return kNoKernel;
}
auto edit_distance_batch(HostView<const int>, HostView<const int>, HostView<const int>,
                         HostView<const int>, HostView<int>) -> int {
    return kNoKernel;
}
auto bfs(HostView<const int>, HostView<const int>, int, HostView<int>) -> int {
    return kNoKernel;
}
auto nqueens_count(int, std::uint64_t&) -> int {
    return kNoKernel;
}
auto poly_eval(HostView<const double>, HostView<const double>, HostView<double>) -> int {
    return kNoKernel;
}
auto qmc_poly_integrate(HostView<const double>, HostView<const double>, double&) -> int {
    return kNoKernel;
}
auto haar_dwt_batch(HostView<const double>, int, HostView<double>) -> int {
    return kNoKernel;
}
auto batched_matmul(HostView<const double>, HostView<const double>, HostView<double>, int, int,
                    int, int) -> int {
    return kNoKernel;
}
auto fft_batch(HostView<const double>, HostView<double>, int, int) -> int {
    return kNoKernel;
}
auto dwt_batch(HostView<const double>, int, HostView<const double>, HostView<const double>,
               HostView<double>) -> int {
    return kNoKernel;
}
auto swt_batch(HostView<const double>, int, HostView<const double>, HostView<const double>,
               HostView<double>) -> int {
    return kNoKernel;
}
auto cg_csr(const CsrView&, HostView<const double>, HostView<double>, int, double,
            SolveOutcome&) -> int {
    return kNoKernel;
}
auto bicgstab_csr(const CsrView&, HostView<const double>, HostView<double>, int, double,
                  SolveOutcome&) -> int {
    return kNoKernel;
}
auto gmres_csr(const CsrView&, HostView<const double>, HostView<double>, int, double, int,
               SolveOutcome&) -> int {
    return kNoKernel;
}
auto batched_cg_csr(const CsrView&, HostView<const int>, HostView<const int>,
                    HostView<const double>, HostView<double>, int, double,
                    HostView<SolveOutcome>) -> int {
    return kNoKernel;
}
auto black_scholes_batch(HostView<const BsOption>, HostView<double>) -> int {
    return kNoKernel;
}
auto black_scholes_batch_graphed(HostView<const BsOption>, HostView<double>, int) -> int {
    return kNoKernel;
}
auto bs_greeks_batch(HostView<const BsOption>, HostView<BsGreeks>) -> int {
    return kNoKernel;
}
auto bs_extended_greeks_batch(HostView<const BsOption>, HostView<BsExtGreeks>) -> int {
    return kNoKernel;
}
auto mc_european_batch(HostView<const BsOption>, std::uint64_t, std::uint64_t,
                       HostView<McEstimate>) -> int {
    return kNoKernel;
}
auto mc_asian_batch(HostView<const BsOption>, int, std::uint64_t, std::uint64_t,
                    HostView<McEstimate>) -> int {
    return kNoKernel;
}
auto mc_barrier_batch(HostView<const BsOption>, double, bool, int, std::uint64_t, std::uint64_t,
                      HostView<McEstimate>) -> int {
    return kNoKernel;
}
auto lsm_american_batch(HostView<const BsOption>, int, std::uint64_t, std::uint64_t,
                        HostView<McEstimate>) -> int {
    return kNoKernel;
}
auto strategy_grid(HostView<const SweepLeg>, HostView<const double>, bool,
                   HostView<double>) -> int {
    return kNoKernel;
}
auto futures_grid(HostView<const FuturesSweepLeg>, HostView<const double>,
                  HostView<double>) -> int {
    return kNoKernel;
}
auto bode_sweep(HostView<const double>, HostView<const double>, HostView<const double>,
                HostView<double>, HostView<double>) -> int {
    return kNoKernel;
}
auto nyquist_sweep(HostView<const double>, HostView<const double>, HostView<const double>,
                   HostView<double>, HostView<double>) -> int {
    return kNoKernel;
}
auto l2_star_discrepancy(HostView<const double>, int, double&) -> int {
    return kNoKernel;
}
auto sobol_batch(HostView<const std::uint32_t>, std::uint64_t, int, HostView<double>) -> int {
    return kNoKernel;
}
auto halton_batch(HostView<const int>, std::uint64_t, HostView<double>) -> int {
    return kNoKernel;
}
auto batched_lm_curvefit(const LmProblems&, const LmControl&, HostView<double>,
                         HostView<SolveOutcome>) -> int {
    return kNoKernel;
}

}  // namespace nimblecas::gpu_bridge
