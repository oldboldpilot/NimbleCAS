// CUDA conjugate gradients, BiCGStab and GMRES for sparse linear systems.
// @author Olumuyiwa Oluwasanmi

#include "gpu_device_buffer.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

// Smaller divisors count as a breakdown, as in the CPU solvers: dividing by them gives an
// infinite step, and the remaining iterations would work on NaN.
constexpr double kTiny = 1e-300;

struct DeviceCsr {
    DeviceView<const int> row_offsets;
    DeviceView<const int> col_indices;
    DeviceView<const double> values;
    __device__ auto row_times(long long row, DeviceView<const double> x) const -> double {
        const long long next = row + 1;
        const int end = row_offsets[next];
        double acc = 0.0;
        for (int e = row_offsets[row]; e < end; ++e) {
            acc += values[e] * x[col_indices[e]];
        }
        return acc;
    }
};

// y = A x
__global__ void csr_multiply_kernel(DeviceCsr a, DeviceView<const double> x,
                                    DeviceView<double> y) {
    const auto rows = static_cast<long long>(y.size());
    for (long long i = first_item(); i < rows; i += item_stride()) {
        y[i] = a.row_times(i, x);
    }
}

// Each block writes its part of a . b; sum_kernel adds the blocks.
__global__ void dot_kernel(DeviceView<const double> a, DeviceView<const double> b,
                           DeviceView<double> partials) {
    __shared__ double cells[kThreads];
    const auto n = static_cast<long long>(a.size());
    double mine = 0.0;
    for (long long i = first_item(); i < n; i += item_stride()) {
        mine += a[i] * b[i];
    }
    const double total = tree_sum(cells, mine);
    if (threadIdx.x == 0) {
        partials[blockIdx.x] = total;
    }
}

// y += alpha x
__global__ void axpy_kernel(double alpha, DeviceView<const double> x, DeviceView<double> y) {
    const auto n = static_cast<long long>(y.size());
    for (long long i = first_item(); i < n; i += item_stride()) {
        y[i] += alpha * x[i];
    }
}

// p = r + beta p
__global__ void cg_direction_kernel(DeviceView<const double> r, double beta,
                                    DeviceView<double> p) {
    const auto n = static_cast<long long>(p.size());
    for (long long i = first_item(); i < n; i += item_stride()) {
        p[i] = r[i] + beta * p[i];
    }
}

// p = r + beta (p - omega v)
__global__ void bicgstab_direction_kernel(DeviceView<const double> r, double beta, double omega,
                                          DeviceView<const double> v, DeviceView<double> p) {
    const auto n = static_cast<long long>(p.size());
    for (long long i = first_item(); i < n; i += item_stride()) {
        p[i] = r[i] + beta * (p[i] - omega * v[i]);
    }
}

// v /= s
__global__ void divide_kernel(double s, DeviceView<double> v) {
    const auto n = static_cast<long long>(v.size());
    for (long long i = first_item(); i < n; i += item_stride()) {
        v[i] /= s;
    }
}

// The matrix on the device and the vector operations of the solvers. After a failed step they do
// nothing and dot() returns 0, which every solver treats as a breakdown, so its loop ends.
class Solver {
public:
    using Vector = Buffer<double>;

    Solver(const CsrView& a, std::size_t n)
        : n_{n},
          blocks_{choose_blocks(static_cast<long long>(n))},
          row_offsets_{run.upload(a.row_offsets)},
          col_indices_{run.upload(a.col_indices)},
          values_{run.upload(a.values)},
          partials_{run.allocate<double>(blocks_)},
          sum_{run.allocate<double>(1)} {}

    [[nodiscard]] auto vector() -> Vector { return run.allocate<double>(n_); }

    auto multiply(DeviceView<const double> x, DeviceView<double> y) -> void {
        run.launch([&] {
            csr_multiply_kernel<<<blocks_, kThreads>>>(
                DeviceCsr{row_offsets_.view(), col_indices_.view(), values_.view()}, x, y);
        });
    }
    auto add_scaled(double alpha, DeviceView<const double> x, DeviceView<double> y) -> void {
        run.launch([&] { axpy_kernel<<<blocks_, kThreads>>>(alpha, x, y); });
    }
    auto divide(DeviceView<double> v, double s) -> void {
        run.launch([&] { divide_kernel<<<blocks_, kThreads>>>(s, v); });
    }
    // r = b - A x, with `product` as work space
    auto residual(DeviceView<const double> b, DeviceView<const double> x,
                  DeviceView<double> product, DeviceView<double> r) -> void {
        multiply(x, product);
        run.copy(b, r);
        add_scaled(-1.0, product, r);
    }
    [[nodiscard]] auto dot(DeviceView<const double> a, DeviceView<const double> b) -> double {
        run.launch([&] { dot_kernel<<<blocks_, kThreads>>>(a, b, partials_.view()); });
        run.launch([&] {
            sum_kernel<<<1, kThreads>>>(DeviceView<const double>{partials_.view()}, sum_.view());
        });
        run.synchronize();
        return run.read(sum_);
    }
    [[nodiscard]] auto blocks() const -> int { return blocks_; }

    DeviceRun run;  // declared before the buffers, which it creates

private:
    std::size_t n_;
    int blocks_;
    Buffer<int> row_offsets_;
    Buffer<int> col_indices_;
    Vector values_;
    Vector partials_;
    Vector sum_;
};

// Stops a solver whose outcome is judged by the residual of the final x.
auto finish(Solver& solver, DeviceView<const double> b, const Solver::Vector& x,
            DeviceView<double> product, DeviceView<double> r, double stop, int iterations,
            HostView<double> host_x, SolveOutcome& outcome) -> int {
    solver.residual(b, x.view(), product, r);
    const double residual = sqrt(solver.dot(r, r));
    solver.run.download(x, host_x);
    if (solver.run.ok()) {
        outcome = {iterations, residual <= stop ? 1 : 0, residual};
    }
    return solver.run.status();
}

// Sets out = A x on the threads of one block. Every thread must call it.
__device__ inline auto block_multiply(const DeviceCsr& a, DeviceView<const double> x,
                                      DeviceView<double> out) -> void {
    const int n = static_cast<int>(out.size());
    for (int i = static_cast<int>(threadIdx.x); i < n; i += kThreads) {
        out[i] = a.row_times(i, x);
    }
    __syncthreads();
}

struct BatchOffsets {
    DeviceView<const int> x;
    DeviceView<const int> nz;
};

__global__ void batched_cg_kernel(DeviceCsr systems, BatchOffsets offsets,
                                  DeviceView<const double> all_b, DeviceView<double> all_x,
                                  DeviceView<double> all_r, DeviceView<double> all_p,
                                  DeviceView<double> all_ap, int max_iters, double tol,
                                  DeviceView<SolveOutcome> outcomes) {
    __shared__ double cells[kThreads];
    const int tid = static_cast<int>(threadIdx.x);
    const int count = static_cast<int>(outcomes.size());
    for (int k = static_cast<int>(blockIdx.x); k < count; k += static_cast<int>(gridDim.x)) {
        const int next = k + 1;
        const int first = offsets.x[k];
        const int n = offsets.x[next] - first;
        const int first_entry = offsets.nz[k];
        const int entries = offsets.nz[next] - first_entry;
        const DeviceCsr a{systems.row_offsets.subspan(first + k, n + 1),
                          systems.col_indices.subspan(first_entry, entries),
                          systems.values.subspan(first_entry, entries)};
        const auto b = all_b.subspan(first, n);
        const auto x = all_x.subspan(first, n);
        const auto r = all_r.subspan(first, n);
        const auto p = all_p.subspan(first, n);
        const auto ap = all_ap.subspan(first, n);

        for (int i = tid; i < n; i += kThreads) {
            x[i] = 0.0;
            r[i] = b[i];
            p[i] = b[i];
        }
        __syncthreads();
        const double threshold = tol * sqrt(block_dot(b, b, cells));
        double rsold = block_dot(r, r, cells);
        int iterations = 0;
        bool converged = sqrt(rsold) <= threshold;

        // Every thread computes the same scalars, so all take the same branches.
        while (iterations < max_iters && !converged) {
            ++iterations;  // the CPU solver counts an iteration that breaks down
            block_multiply(a, p, ap);
            const double pap = block_dot(p, ap, cells);
            if (!(pap > kTiny)) {
                break;
            }
            const double alpha = rsold / pap;
            for (int i = tid; i < n; i += kThreads) {
                x[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            __syncthreads();
            const double rsnew = block_dot(r, r, cells);
            if (sqrt(rsnew) <= threshold) {
                converged = true;
                break;
            }
            const double beta = rsnew / rsold;
            for (int i = tid; i < n; i += kThreads) {
                p[i] = r[i] + beta * p[i];
            }
            __syncthreads();
            rsold = rsnew;
        }

        block_multiply(a, x, ap);
        for (int i = tid; i < n; i += kThreads) {
            ap[i] = b[i] - ap[i];
        }
        __syncthreads();
        const double residual = sqrt(block_dot(ap, ap, cells));
        if (tid == 0) {
            outcomes[k] = {iterations, residual <= threshold ? 1 : 0, residual};
        }
        __syncthreads();
    }
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto cg_csr(const CsrView& a, HostView<const double> b, HostView<double> x, int max_iters,
            double tol, SolveOutcome& outcome) -> int {
    outcome = {};
    if (b.empty()) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    Solver solver{a, b.size()};
    DeviceRun& run = solver.run;
    const auto dev_b = run.upload(b);
    const auto dev_x = run.upload(x);
    const auto r = solver.vector();
    const auto p = solver.vector();
    const auto ap = solver.vector();
    solver.residual(dev_b.view(), dev_x.view(), ap.view(), r.view());
    run.copy(r.view(), p.view());
    const double threshold = tol * sqrt(solver.dot(dev_b.view(), dev_b.view()));
    double rsold = solver.dot(r.view(), r.view());
    double residual = sqrt(rsold);
    int iterations = 0;
    bool converged = residual <= threshold;
    for (int it = 0; it < max_iters && !converged; ++it) {
        solver.multiply(p.view(), ap.view());
        const double pap = solver.dot(p.view(), ap.view());
        if (!(pap > kTiny)) {
            break;
        }
        const double alpha = rsold / pap;
        solver.add_scaled(alpha, p.view(), dev_x.view());
        solver.add_scaled(-alpha, ap.view(), r.view());
        const double rsnew = solver.dot(r.view(), r.view());
        residual = sqrt(rsnew);
        iterations = it + 1;
        converged = residual <= threshold;
        if (!converged) {
            run.launch([&] {
                cg_direction_kernel<<<solver.blocks(), kThreads>>>(r.view(), rsnew / rsold,
                                                                   p.view());
            });
            rsold = rsnew;
        }
    }
    run.download(dev_x, x);
    if (run.ok()) {
        outcome = {iterations, converged ? 1 : 0, residual};
    }
    return run.status();
}

auto bicgstab_csr(const CsrView& a, HostView<const double> b, HostView<double> x, int max_iters,
                  double tol, SolveOutcome& outcome) -> int {
    outcome = {};
    if (b.empty()) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    Solver solver{a, b.size()};
    DeviceRun& run = solver.run;
    const auto dev_b = run.upload(b);
    const auto dev_x = run.upload(x);
    const auto r = solver.vector();
    const auto r0 = solver.vector();
    const auto p = solver.vector();
    const auto v = solver.vector();
    const auto s = solver.vector();
    const auto t = solver.vector();
    run.fill_bytes(p, 0);
    run.fill_bytes(v, 0);
    solver.residual(dev_b.view(), dev_x.view(), t.view(), r.view());
    run.copy(r.view(), r0.view());
    const double bnorm = sqrt(solver.dot(dev_b.view(), dev_b.view()));
    const double stop = tol * (bnorm > 0.0 ? bnorm : 1.0);
    bool done = !(sqrt(solver.dot(r.view(), r.view())) > stop);

    double rho_old = 1.0;
    double alpha = 1.0;
    double omega = 1.0;
    int iterations = 0;
    while (iterations < max_iters && !done) {
        ++iterations;  // the CPU solver counts an iteration that breaks down
        const double rho = solver.dot(r0.view(), r.view());
        if (fabs(rho) <= kTiny) {
            break;
        }
        const double beta = (rho / rho_old) * (alpha / omega);
        run.launch([&] {
            bicgstab_direction_kernel<<<solver.blocks(), kThreads>>>(r.view(), beta, omega,
                                                                     v.view(), p.view());
        });
        solver.multiply(p.view(), v.view());
        const double r0v = solver.dot(r0.view(), v.view());
        if (fabs(r0v) <= kTiny) {
            break;
        }
        alpha = rho / r0v;
        run.copy(r.view(), s.view());
        solver.add_scaled(-alpha, v.view(), s.view());
        if (sqrt(solver.dot(s.view(), s.view())) <= stop) {
            solver.add_scaled(alpha, p.view(), dev_x.view());  // half a step is enough
            break;
        }
        solver.multiply(s.view(), t.view());
        const double tt = solver.dot(t.view(), t.view());
        if (tt <= kTiny) {
            break;
        }
        omega = solver.dot(t.view(), s.view()) / tt;
        solver.add_scaled(alpha, p.view(), dev_x.view());
        solver.add_scaled(omega, s.view(), dev_x.view());
        run.copy(s.view(), r.view());
        solver.add_scaled(-omega, t.view(), r.view());
        rho_old = rho;
        done = sqrt(solver.dot(r.view(), r.view())) <= stop || fabs(omega) <= kTiny;
    }
    return finish(solver, dev_b.view(), dev_x, t.view(), s.view(), stop, iterations, x, outcome);
}

auto gmres_csr(const CsrView& a, HostView<const double> b, HostView<double> x, int max_iters,
               double tol, int restart, SolveOutcome& outcome) -> int {
    outcome = {};
    const std::size_t n = b.size();
    if (n == 0 || restart < 1) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    const auto m = cuda::std::min<std::size_t>(restart, n);
    // A product that wraps around would allocate a small basis and write past its end.
    if (m + 1 > cuda::std::numeric_limits<std::size_t>::max() / sizeof(double) / n) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    Solver solver{a, n};
    DeviceRun& run = solver.run;
    const auto dev_b = run.upload(b);
    const auto dev_x = run.upload(x);
    const auto r = solver.vector();
    const auto basis = run.allocate<double>((m + 1) * n);
    const auto basis_vector = [&](std::size_t j) { return basis.view().subspan(j * n, n); };
    const double bnorm = sqrt(solver.dot(dev_b.view(), dev_b.view()));
    const double stop = tol * (bnorm > 0.0 ? bnorm : 1.0);

    // The triangular factor by columns, the rotations and two vectors, in one piece. The usual
    // restart lengths fit on the stack; page-locked memory costs more than a small solve.
    const std::size_t column_size = m + 1;
    const std::size_t scratch_size = m * column_size + 3 * m + column_size;
    cuda::std::array<double, 4096> small;
    Buffer<double, Memory::host> large;
    if (run.ok() && scratch_size > small.size()) {
        run.check(large.allocate(scratch_size));
    }
    if (!run.ok()) {
        return run.status();
    }
    const auto scratch = scratch_size > small.size() ? large.view() : HostView<double>{small};
    const auto column = [&](std::size_t j) {
        return scratch.subspan(j * column_size, column_size);
    };
    const auto vectors = scratch.subspan(m * column_size);
    const auto cosines = vectors.first(m);
    const auto sines = vectors.subspan(m, m);
    const auto y = vectors.subspan(2 * m, m);
    const auto g = vectors.last(column_size);

    int iterations = 0;
    bool converged = false;
    while (iterations < max_iters && !converged) {
        const auto v0 = basis_vector(0);
        solver.residual(dev_b.view(), dev_x.view(), v0, r.view());
        const double beta = sqrt(solver.dot(r.view(), r.view()));
        if (beta <= stop) {
            break;
        }
        run.copy(r.view(), v0);
        solver.divide(v0, beta);
        g.front() = beta;

        std::size_t columns = 0;
        while (columns < m && iterations < max_iters && !converged) {
            const std::size_t j = columns;
            const std::size_t next = j + 1;
            const auto h = column(j);
            const auto w = basis_vector(next);
            solver.multiply(basis_vector(j), w);
            for (std::size_t i = 0; i <= j; ++i) {
                h[i] = solver.dot(w, basis_vector(i));
                solver.add_scaled(-h[i], basis_vector(i), w);
            }
            const double norm = sqrt(solver.dot(w, w));
            if (!run.ok()) {
                return run.status();
            }
            if (norm > 0.0) {
                solver.divide(w, norm);
            }
            // Apply the earlier rotations to the new column, then one that clears `norm`.
            for (std::size_t i = 0; i < j; ++i) {
                const std::size_t below = i + 1;
                const double upper = cosines[i] * h[i] + sines[i] * h[below];
                h[below] = -sines[i] * h[i] + cosines[i] * h[below];
                h[i] = upper;
            }
            const double length = hypot(h[j], norm);
            cosines[j] = length == 0.0 ? 1.0 : h[j] / length;
            sines[j] = length == 0.0 ? 0.0 : norm / length;
            h[j] = cosines[j] * h[j] + sines[j] * norm;
            g[next] = -sines[j] * g[j];
            g[j] = cosines[j] * g[j];
            ++columns;
            ++iterations;
            converged = fabs(g[next]) <= stop;
        }

        for (std::size_t i = columns; i-- > 0;) {
            double sum = g[i];
            for (std::size_t c = i + 1; c < columns; ++c) {
                sum -= column(c)[i] * y[c];
            }
            const double diagonal = column(i)[i];
            y[i] = diagonal != 0.0 ? sum / diagonal : 0.0;
        }
        for (std::size_t c = 0; c < columns; ++c) {
            solver.add_scaled(y[c], basis_vector(c), dev_x.view());
        }
        if (!run.ok()) {
            break;
        }
    }
    return finish(solver, dev_b.view(), dev_x, basis_vector(0), r.view(), stop, iterations, x,
                  outcome);
}

auto batched_cg_csr(const CsrView& systems, HostView<const int> x_offsets,
                    HostView<const int> nz_offsets, HostView<const double> b, HostView<double> x,
                    int max_iters, double tol, HostView<SolveOutcome> outcomes) -> int {
    if (outcomes.empty()) {
        return 0;
    }
    // One block for each system, however few there are: choose_blocks would put 256 on one.
    const int count = static_cast<int>(outcomes.size());
    const int limit = block_limit();
    const int blocks = limit > 0 ? cuda::std::min(count, limit) : count;
    DeviceRun run;
    const auto row_offsets = run.upload(systems.row_offsets);
    const auto col_indices = run.upload(systems.col_indices);
    const auto values = run.upload(systems.values);
    const auto dev_x_offsets = run.upload(x_offsets);
    const auto dev_nz_offsets = run.upload(nz_offsets);
    const auto dev_b = run.upload(b);
    const auto dev_x = run.allocate<double>(x.size());
    const auto r = run.allocate<double>(x.size());
    const auto p = run.allocate<double>(x.size());
    const auto ap = run.allocate<double>(x.size());
    const auto dev_outcomes = run.allocate<SolveOutcome>(outcomes.size());
    run.launch([&] {
        batched_cg_kernel<<<blocks, kThreads>>>(
            DeviceCsr{row_offsets.view(), col_indices.view(), values.view()},
            BatchOffsets{dev_x_offsets.view(), dev_nz_offsets.view()}, dev_b.view(), dev_x.view(),
            r.view(), p.view(), ap.view(), max_iters, tol, dev_outcomes.view());
    });
    run.synchronize();
    run.download(dev_x, x);
    run.download(dev_outcomes, outcomes);
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
