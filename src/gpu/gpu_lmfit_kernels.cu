// CUDA kernel for batched Levenberg-Marquardt curve fits.
// @author Olumuyiwa Oluwasanmi
//
// Each block fits one problem at a time and runs the whole iteration in the kernel. A decision is
// a function of shared values, so every thread of a block takes the same branch and reaches the
// same barriers.

#include "gpu_device_buffer.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

constexpr int kMaxParams = 8;
constexpr int kMaxDampingTries = 40;
constexpr double kMaxLambda = 1e18;

using Params = cuda::std::array<double, kMaxParams>;

struct SmallMatrix {
    Params rows[kMaxParams];
    __device__ auto operator()(int row, int col) -> double& { return rows[row][col]; }
};

// The shared memory of one block. Unless stated otherwise only thread 0 writes, and a barrier
// separates every write from the reads before and after it.
struct Workspace {
    double cells[kThreads];
    SmallMatrix normal;  // J^T J
    SmallMatrix factor;
    Params gradient;
    Params delta;
    Params theta;
    Params trial;
    double lambda;
    double residual2;  // the squared 2-norm of the residuals at theta
    bool flag;
};

struct Fit {
    DeviceView<const double> t;
    DeviceView<const double> y;
    DeviceView<double> residuals;
    DeviceView<double> trial_residuals;
    DeviceView<double> jacobian;  // one column of t.size() rows for each parameter
    int model;
    int params;
    __device__ auto column(int j) const -> DeviceView<double> {
        return jacobian.subspan(j * t.size(), t.size());
    }
};

__device__ inline auto model_value(int model, double t, const Params& theta, int m) -> double {
    switch (model) {
        case 0: {  // sum of theta_j t^j
            double f = 0.0;
            double p = 1.0;
            for (int j = 0; j < m; ++j) {
                f += theta[j] * p;
                p *= t;
            }
            return f;
        }
        case 1:
            return theta[0] * exp(theta[1] * t) + theta[2];
        case 2: {
            const double u = (t - theta[1]) / theta[2];
            return theta[0] * exp(-0.5 * u * u);
        }
        case 3:
            return theta[0] * (1.0 / (1.0 + exp(-theta[1] * (t - theta[2]))));
        case 4:
            return theta[0] * sin(theta[1] * t + theta[2]) + theta[3];
        case 5:
            return theta[0] * pow(t, theta[1]);
        default:
            return 0.0;
    }
}

// The derivatives of model_value with respect to the parameters.
__device__ inline auto model_gradient(int model, double t, const Params& theta, int m) -> Params {
    Params row{};
    switch (model) {
        case 0: {
            double p = 1.0;
            for (int j = 0; j < m; ++j) {
                row[j] = p;
                p *= t;
            }
            break;
        }
        case 1: {
            const double e = exp(theta[1] * t);
            row[0] = e;
            row[1] = theta[0] * t * e;
            row[2] = 1.0;
            break;
        }
        case 2: {
            const double u = (t - theta[1]) / theta[2];
            const double e = exp(-0.5 * u * u);
            row[0] = e;
            row[1] = theta[0] * e * u / theta[2];
            row[2] = theta[0] * e * u * u / theta[2];
            break;
        }
        case 3: {
            const double s = 1.0 / (1.0 + exp(-theta[1] * (t - theta[2])));
            row[0] = s;
            row[1] = theta[0] * s * (1.0 - s) * (t - theta[2]);
            row[2] = -theta[0] * s * (1.0 - s) * theta[1];
            break;
        }
        case 4: {
            const double arg = theta[1] * t + theta[2];
            const double c = cos(arg);
            row[0] = sin(arg);
            row[1] = theta[0] * t * c;
            row[2] = theta[0] * c;
            row[3] = 1.0;
            break;
        }
        case 5: {
            const double p = pow(t, theta[1]);
            row[0] = p;
            row[1] = theta[0] * p * log(t);
            break;
        }
        default:
            break;
    }
    return row;
}

// The functions below are called by every thread of the block.

__device__ inline auto evaluate_residuals(const Fit& fit, const Params& theta,
                                          DeviceView<double> out) -> void {
    const int n = static_cast<int>(fit.t.size());
    for (int i = static_cast<int>(threadIdx.x); i < n; i += kThreads) {
        out[i] = model_value(fit.model, fit.t[i], theta, fit.params) - fit.y[i];
    }
    __syncthreads();
}

__device__ inline auto evaluate_jacobian(const Fit& fit, const Params& theta,
                                         bool forward_differences, double fd_step) -> void {
    const int tid = static_cast<int>(threadIdx.x);
    const int n = static_cast<int>(fit.t.size());
    if (forward_differences) {
        for (int j = 0; j < fit.params; ++j) {
            const double h = fd_step * (1.0 + fabs(theta[j]));
            Params moved = theta;
            moved[j] += h;
            const auto column = fit.column(j);
            for (int i = tid; i < n; i += kThreads) {
                const double f = model_value(fit.model, fit.t[i], moved, fit.params);
                const double base = fit.residuals[i] + fit.y[i];
                column[i] = (f - base) / h;
            }
        }
    } else {
        for (int i = tid; i < n; i += kThreads) {
            const Params row = model_gradient(fit.model, fit.t[i], theta, fit.params);
            for (int j = 0; j < fit.params; ++j) {
                fit.column(j)[i] = row[j];
            }
        }
    }
    __syncthreads();
}

// Sets normal = J^T J and gradient = J^T r.
__device__ inline auto form_normal_equations(const Fit& fit, Workspace& ws) -> void {
    const bool leader = threadIdx.x == 0;
    for (int j = 0; j < fit.params; ++j) {
        const double g = block_dot(fit.column(j), fit.residuals, ws.cells);
        if (leader) {
            ws.gradient[j] = g;
        }
        for (int l = j; l < fit.params; ++l) {
            const double a = block_dot(fit.column(j), fit.column(l), ws.cells);
            if (leader) {
                ws.normal(j, l) = a;
                ws.normal(l, j) = a;
            }
        }
    }
    __syncthreads();
}

// A decision of thread 0 that all threads take. The second barrier retires the reads before the
// flag is used again.
template <typename Decide>
__device__ inline auto agree(Workspace& ws, Decide decide) -> bool {
    if (threadIdx.x == 0) {
        ws.flag = decide();
    }
    __syncthreads();
    const bool decision = ws.flag;
    __syncthreads();
    return decision;
}

// Solves (A + lambda diag(A)) delta = -g by Cholesky factorization. Thread 0 only.
__device__ inline auto solve_damped(Workspace& ws, int m) -> bool {
    SmallMatrix& l = ws.factor;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) {
            l(i, j) = ws.normal(i, j);
        }
        const double d = ws.normal(i, i);
        l(i, i) += ws.lambda * (d > 0.0 ? d : 1.0);
    }
    for (int j = 0; j < m; ++j) {
        for (int k = 0; k <= j; ++k) {
            double sum = l(j, k);
            for (int p = 0; p < k; ++p) {
                sum -= l(j, p) * l(k, p);
            }
            if (j != k) {
                l(j, k) = sum / l(k, k);
            } else if (sum <= 0.0 || !isfinite(sum)) {
                return false;
            } else {
                l(j, j) = sqrt(sum);
            }
        }
    }
    for (int i = 0; i < m; ++i) {
        double sum = -ws.gradient[i];
        for (int k = 0; k < i; ++k) {
            sum -= l(i, k) * ws.delta[k];
        }
        ws.delta[i] = sum / l(i, i);
    }
    for (int i = m - 1; i >= 0; --i) {
        double sum = ws.delta[i];
        for (int k = i + 1; k < m; ++k) {
            sum -= l(k, i) * ws.delta[k];
        }
        ws.delta[i] = sum / l(i, i);
    }
    for (int i = 0; i < m; ++i) {
        if (!isfinite(ws.delta[i])) {
            return false;
        }
    }
    return true;
}

__device__ inline auto increase_damping(Workspace& ws) -> void {
    if (threadIdx.x == 0) {
        ws.lambda *= 4.0;
    }
    __syncthreads();
}

// The last two end the fit once the damping has reached its limit: without a finite step or
// residual, or with a step that does not improve the fit.
enum class Step { accepted, rejected, not_finite, no_progress };

// One trial step from theta.
__device__ inline auto try_step(const Fit& fit, Workspace& ws) -> Step {
    const int tid = static_cast<int>(threadIdx.x);
    const int m = fit.params;
    if (!agree(ws, [&] { return solve_damped(ws, m); })) {
        increase_damping(ws);
        return ws.lambda > kMaxLambda ? Step::not_finite : Step::rejected;
    }
    if (tid < m) {
        ws.trial[tid] = ws.theta[tid] + ws.delta[tid];
    }
    __syncthreads();
    if (!agree(ws, [&] {
            bool finite = true;
            for (int j = 0; j < m; ++j) {
                finite = finite && isfinite(ws.trial[j]);
            }
            return finite;
        })) {
        increase_damping(ws);
        return Step::rejected;
    }
    evaluate_residuals(fit, ws.trial, fit.trial_residuals);
    const double trial2 = block_dot(fit.trial_residuals, fit.trial_residuals, ws.cells);
    const bool better = isfinite(trial2) && sqrt(trial2) < sqrt(ws.residual2);
    __syncthreads();  // every thread has read residual2
    if (!better) {
        increase_damping(ws);
        if (ws.lambda > kMaxLambda) {
            return isfinite(trial2) ? Step::no_progress : Step::not_finite;
        }
        return Step::rejected;
    }
    const int n = static_cast<int>(fit.t.size());
    for (int i = tid; i < n; i += kThreads) {
        fit.residuals[i] = fit.trial_residuals[i];
    }
    if (tid < m) {
        ws.theta[tid] = ws.trial[tid];
    }
    if (tid == 0) {
        ws.residual2 = trial2;
        ws.lambda = fmax(ws.lambda / 3.0, 1e-12);
    }
    __syncthreads();
    return Step::accepted;
}

// Runs the iterations from ws.theta. The residual of the outcome is not set.
__device__ inline auto iterate(const Fit& fit, const LmControl& control, Workspace& ws)
    -> SolveOutcome {
    const int m = fit.params;
    evaluate_residuals(fit, ws.theta, fit.residuals);
    const double initial = block_dot(fit.residuals, fit.residuals, ws.cells);
    if (threadIdx.x == 0) {
        ws.residual2 = initial;
        ws.lambda = control.lambda0 > 0.0 ? control.lambda0 : 1e-3;
    }
    __syncthreads();

    for (int it = 0; it < control.max_iter; ++it) {
        evaluate_jacobian(fit, ws.theta, control.forward_differences, control.fd_step);
        form_normal_equations(fit, ws);
        if (!agree(ws, [&] {
                bool finite = true;
                for (int j = 0; j < m; ++j) {
                    finite = finite && isfinite(ws.gradient[j]);
                    for (int l = 0; l < m; ++l) {
                        finite = finite && isfinite(ws.normal(j, l));
                    }
                }
                return finite;
            })) {
            return {it, 0, 0.0};
        }
        if (agree(ws, [&] {
                double steepest = 0.0;
                for (int j = 0; j < m; ++j) {
                    steepest = fmax(steepest, fabs(ws.gradient[j]));
                }
                return sqrt(ws.residual2) <= control.tol || steepest <= control.tol;
            })) {
            return {it, 1, 0.0};
        }
        Step step = Step::rejected;
        for (int attempt = 0; attempt < kMaxDampingTries && step == Step::rejected; ++attempt) {
            step = try_step(fit, ws);
        }
        if (step != Step::accepted) {
            return {step == Step::not_finite ? it : it + 1, 0, 0.0};
        }
    }
    return {control.max_iter, sqrt(ws.residual2) <= control.tol ? 1 : 0, 0.0};
}

__global__ void batched_lm_kernel(DeviceView<const int> models, DeviceView<const double> t,
                                  DeviceView<const double> y, DeviceView<const int> pt_offsets,
                                  DeviceView<const int> th_offsets,
                                  DeviceView<const int> jac_offsets, LmControl control,
                                  DeviceView<double> residuals,
                                  DeviceView<double> trial_residuals, DeviceView<double> jacobian,
                                  DeviceView<double> theta, DeviceView<SolveOutcome> outcomes) {
    __shared__ Workspace ws;
    const int tid = static_cast<int>(threadIdx.x);
    const int problems = static_cast<int>(models.size());
    for (int k = static_cast<int>(blockIdx.x); k < problems; k += static_cast<int>(gridDim.x)) {
        const int next = k + 1;
        const int first = pt_offsets[k];
        const int n = pt_offsets[next] - first;
        const int m = th_offsets[next] - th_offsets[k];
        const auto solution = theta.subspan(th_offsets[k], m);
        const Fit fit{t.subspan(first, n),
                      y.subspan(first, n),
                      residuals.subspan(first, n),
                      trial_residuals.subspan(first, n),
                      jacobian.subspan(jac_offsets[k], static_cast<std::size_t>(n) * m),
                      models[k],
                      m};
        if (tid < m) {
            ws.theta[tid] = solution[tid];
        }
        __syncthreads();

        SolveOutcome outcome = iterate(fit, control, ws);

        evaluate_residuals(fit, ws.theta, fit.residuals);
        outcome.residual = sqrt(block_dot(fit.residuals, fit.residuals, ws.cells));
        if (tid < m) {
            solution[tid] = ws.theta[tid];
        }
        if (tid == 0) {
            outcomes[k] = outcome;
        }
        __syncthreads();
    }
}

// A wrong offset would let the kernel write outside its buffers, so the driver checks them all.
auto is_consistent(const LmProblems& p, HostView<const double> theta) -> bool {
    const std::size_t count = p.models.size();
    if (p.pt_offsets.size() != count + 1 || p.th_offsets.size() != count + 1 ||
        p.jac_offsets.size() != count + 1 || p.pt_offsets.front() != 0 ||
        p.th_offsets.front() != 0 || p.jac_offsets.front() != 0) {
        return false;
    }
    for (std::size_t k = 0; k < count; ++k) {
        const std::size_t next = k + 1;
        const long long n = static_cast<long long>(p.pt_offsets[next]) - p.pt_offsets[k];
        const long long m = static_cast<long long>(p.th_offsets[next]) - p.th_offsets[k];
        const long long cells = static_cast<long long>(p.jac_offsets[next]) - p.jac_offsets[k];
        if (n <= 0 || m <= 0 || m > kMaxParams || n < m || n * m != cells) {
            return false;
        }
    }
    const auto observations = static_cast<std::size_t>(p.pt_offsets.back());
    return p.t.size() == observations && p.y.size() == observations &&
           theta.size() == static_cast<std::size_t>(p.th_offsets.back());
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto batched_lm_curvefit(const LmProblems& problems, const LmControl& control,
                         HostView<double> theta, HostView<SolveOutcome> outcomes) -> int {
    if (problems.models.empty()) {
        return 0;
    }
    if (!is_consistent(problems, theta) || outcomes.size() != problems.models.size()) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    const int count = static_cast<int>(problems.models.size());
    const int limit = block_limit();
    const int blocks = limit > 0 ? cuda::std::min(count, limit) : count;
    DeviceRun run;
    const auto dev_models = run.upload(problems.models);
    const auto dev_t = run.upload(problems.t);
    const auto dev_y = run.upload(problems.y);
    const auto dev_pt = run.upload(problems.pt_offsets);
    const auto dev_th = run.upload(problems.th_offsets);
    const auto dev_jac = run.upload(problems.jac_offsets);
    const auto dev_theta = run.upload(theta);
    const auto residuals = run.allocate<double>(problems.t.size());
    const auto trial_residuals = run.allocate<double>(problems.t.size());
    const auto jacobian =
        run.allocate<double>(static_cast<std::size_t>(problems.jac_offsets.back()));
    const auto dev_outcomes = run.allocate<SolveOutcome>(outcomes.size());
    run.launch([&] {
        batched_lm_kernel<<<blocks, kThreads>>>(
            dev_models.view(), dev_t.view(), dev_y.view(), dev_pt.view(), dev_th.view(),
            dev_jac.view(), control, residuals.view(), trial_residuals.view(), jacobian.view(),
            dev_theta.view(), dev_outcomes.view());
    });
    run.synchronize();
    run.download(dev_theta, theta);
    run.download(dev_outcomes, outcomes);
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
