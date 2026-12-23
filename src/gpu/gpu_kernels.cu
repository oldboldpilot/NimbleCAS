// CUDA kernels for polynomials, sequences, graphs, transforms, matrices and Black-Scholes prices.
// @author Olumuyiwa Oluwasanmi

#include "gpu_device_buffer.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

__device__ inline auto horner(DeviceView<const double> coeffs, double x) -> double {
    double acc = 0.0;
    for (int k = static_cast<int>(coeffs.size()) - 1; k >= 0; --k) {
        acc = acc * x + coeffs[k];
    }
    return acc;
}

__global__ void poly_eval_kernel(DeviceView<const double> coeffs, DeviceView<const double> x,
                                 DeviceView<double> values) {
    const auto count = static_cast<long long>(x.size());
    for (long long i = first_item(); i < count; i += item_stride()) {
        values[i] = horner(coeffs, x[i]);
    }
}

// Each block writes the sum over its points; sum_kernel adds the blocks.
__global__ void qmc_poly_integrate_kernel(DeviceView<const double> coeffs,
                                          DeviceView<const double> x,
                                          DeviceView<double> partials) {
    __shared__ double cells[kThreads];
    const auto count = static_cast<long long>(x.size());
    double mine = 0.0;
    for (long long i = first_item(); i < count; i += item_stride()) {
        mine += horner(coeffs, x[i]);
    }
    const double total = tree_sum(cells, mine);
    if (threadIdx.x == 0) {
        partials[blockIdx.x] = total;
    }
}

// The wrapper limits the shorter sequence of a pair to this length, so that one row of the table
// of partial distances fits the local memory of a thread.
constexpr int kMaxEditLen = 256;

// One thread fills the table of one pair row by row, keeping two rows. The distance is
// symmetric, so the shorter sequence spans the columns.
__global__ void edit_distance_batch_kernel(DeviceView<const int> a_flat,
                                           DeviceView<const int> a_offsets,
                                           DeviceView<const int> b_flat,
                                           DeviceView<const int> b_offsets,
                                           DeviceView<int> distances) {
    cuda::std::array<int, kMaxEditLen + 1> rows[2];
    const auto pairs = static_cast<long long>(distances.size());
    for (long long p = first_item(); p < pairs; p += item_stride()) {
        const long long next = p + 1;
        const auto a = a_flat.subspan(a_offsets[p], a_offsets[next] - a_offsets[p]);
        const auto b = b_flat.subspan(b_offsets[p], b_offsets[next] - b_offsets[p]);
        const auto longer = a.size() >= b.size() ? a : b;
        const auto shorter = a.size() >= b.size() ? b : a;
        const int row_count = static_cast<int>(longer.size());
        const int columns = static_cast<int>(shorter.size());
        for (int j = 0; j <= columns; ++j) {
            rows[0][j] = j;
        }
        int current = 0;
        for (int i = 0; i < row_count; ++i) {
            const auto& above = rows[current];
            current ^= 1;
            auto& row = rows[current];
            const int symbol = longer[i];
            int diagonal = above[0];
            int left = i + 1;
            row[0] = left;
            for (int j = 0; j < columns; ++j) {
                const int column = j + 1;
                const int up = above[column];
                const int substituted = diagonal + (symbol != shorter[j] ? 1 : 0);
                left = min(min(up, left) + 1, substituted);
                row[column] = left;
                diagonal = up;
            }
        }
        distances[p] = rows[current][columns];
    }
}

// Every vertex at distance `level` claims its unvisited neighbours.
__global__ void bfs_kernel(DeviceView<const int> row_offsets, DeviceView<const int> col_indices,
                           int level, DeviceView<int> distances, DeviceView<int> changed) {
    const auto vertices = static_cast<long long>(distances.size());
    for (long long v = first_item(); v < vertices; v += item_stride()) {
        if (distances[v] != level) {
            continue;
        }
        const long long next = v + 1;
        const int end = row_offsets[next];
        for (int e = row_offsets[v]; e < end; ++e) {
            if (atomicCAS(&distances[col_indices[e]], -1, level + 1) == -1) {
                changed.front() = 1;  // every writer stores the same value
            }
        }
    }
}

// Queens on the first rows: the occupied columns, and the two diagonals shifted to the next row.
struct Placement {
    unsigned int columns;
    unsigned int left;
    unsigned int right;
    __host__ __device__ auto blocked() const -> unsigned int { return columns | left | right; }
    __host__ __device__ auto with(unsigned int queen) const -> Placement {
        return {columns | queen, (left | queen) << 1, (right | queen) >> 1};
    }
};
constexpr int kMaxBoard = 31;  // the masks have 32 bits

// Counts the completions of a placement by backtracking, with the explicit stack `placed`/`open`.
__device__ inline auto count_completions(unsigned int full, Placement start) -> std::uint64_t {
    Placement placed[kMaxBoard + 1];
    unsigned int open[kMaxBoard + 1];
    int depth = 0;
    placed[0] = start;
    open[0] = ~start.blocked() & full;
    std::uint64_t solutions = 0;
    while (depth >= 0) {
        if (placed[depth].columns == full) {
            ++solutions;
            --depth;
            continue;
        }
        const unsigned int candidates = open[depth];
        if (candidates == 0) {
            --depth;
            continue;
        }
        const unsigned int queen = candidates & (0U - candidates);
        open[depth] = candidates ^ queen;
        const Placement next = placed[depth].with(queen);
        ++depth;
        placed[depth] = next;
        open[depth] = ~next.blocked() & full;
    }
    return solutions;
}

__global__ void nqueens_kernel(DeviceView<const Placement> starts, unsigned int full,
                               DeviceView<unsigned long long> total) {
    const auto count = static_cast<long long>(starts.size());
    for (long long i = first_item(); i < count; i += item_stride()) {
        atomicAdd(&total.front(),
                  static_cast<unsigned long long>(count_completions(full, starts[i])));
    }
}

__global__ void haar_dwt_batch_kernel(DeviceView<const double> in, int len,
                                      DeviceView<double> out) {
    constexpr double inv_sqrt2 = 0.70710678118654752440;
    const int half = len / 2;
    const auto total = static_cast<long long>(in.size() / 2);
    for (long long item = first_item(); item < total; item += item_stride()) {
        const long long signal = item / half;
        const long long k = item - signal * half;
        const auto pair = in.subspan(2 * item, 2);
        const double e = pair[0];
        const double o = pair[1];
        const auto block = out.subspan(signal * len, len);
        block[k] = (e + o) * inv_sqrt2;
        block.subspan(half)[k] = (e - o) * inv_sqrt2;
    }
}

// One thread for each element of the products.
__global__ void batched_matmul_kernel(DeviceView<const double> a, DeviceView<const double> b,
                                      DeviceView<double> c, int m, int k, int n) {
    const auto total = static_cast<long long>(c.size());
    const long long product_size = static_cast<long long>(m) * n;
    const long long b_size = static_cast<long long>(k) * n;
    for (long long item = first_item(); item < total; item += item_stride()) {
        const long long problem = item / product_size;
        const long long row = item / n;  // counted over all problems
        const long long column = item - row * n;
        const auto a_row = a.subspan(row * k, k);
        const auto b_problem = b.subspan(problem * b_size, b_size);
        double acc = 0.0;
        long long cell = column;
        for (int l = 0; l < k; ++l) {
            acc += a_row[l] * b_problem[cell];
            cell += n;
        }
        c[item] = acc;
    }
}

// One signal must fit the shared memory of a block: 16 bytes for each sample.
constexpr int kMaxFftLen = 2048;

struct Sample {
    double re;
    double im;
};

__device__ inline auto reverse_bits(unsigned int x, int bits) -> unsigned int {
    return bits == 0 ? 0U : __brev(x) >> (32 - bits);
}

// Radix-2 decimation in time, one block for each signal: the samples go to shared memory in
// bit-reversed order, and log2(n) stages of n/2 butterflies follow.
__global__ void fft_batch_kernel(DeviceView<const double> in, DeviceView<double> out, int n) {
    extern __shared__ Sample samples[];
    const int tid = static_cast<int>(threadIdx.x);
    const auto source = in.subspan(blockIdx.x * (2ULL * n), 2ULL * n);
    const auto target = out.subspan(blockIdx.x * (2ULL * n), 2ULL * n);
    const int log_n = 31 - __clz(n);
    for (int k = tid; k < n; k += kThreads) {
        const auto sample = source.subspan(2 * k, 2);
        const unsigned int slot = reverse_bits(static_cast<unsigned int>(k), log_n);
        samples[slot] = {sample[0], sample[1]};
    }
    __syncthreads();
    constexpr double two_pi = 6.28318530717958647692;
    for (int len = 2; len <= n; len *= 2) {
        const int half = len / 2;
        for (int b = tid; b < n / 2; b += kThreads) {
            const int group = b / half;
            const int k = b - group * half;
            const int top = group * len + k;
            const int bottom = top + half;
            const double angle = -two_pi * static_cast<double>(k) / static_cast<double>(len);
            const double wr = cos(angle);
            const double wi = sin(angle);
            const Sample u = samples[top];
            const Sample v = samples[bottom];
            const double tr = wr * v.re - wi * v.im;
            const double ti = wr * v.im + wi * v.re;
            samples[top] = {u.re + tr, u.im + ti};
            samples[bottom] = {u.re - tr, u.im - ti};
        }
        __syncthreads();
    }
    for (int k = tid; k < n; k += kThreads) {
        const auto sample = target.subspan(2 * k, 2);
        sample[0] = samples[k].re;
        sample[1] = samples[k].im;
    }
}

__device__ inline auto normal_cdf(double x) -> double {
    return 0.5 * erfc(-x * 0.7071067811865475244);
}

__global__ void black_scholes_kernel(DeviceView<const BsOption> options,
                                     DeviceView<double> prices) {
    const auto count = static_cast<long long>(options.size());
    for (long long i = first_item(); i < count; i += item_stride()) {
        const auto [S, K, r, q, v, T, is_call] = options[i];
        const bool call = is_call != 0;
        double price = 0.0;
        if (T == 0.0 || v == 0.0) {
            const double fwd = S * exp((r - q) * T);
            if (call ? fwd > K : fwd < K) {
                price = (call ? 1.0 : -1.0) * (S * exp(-q * T) - K * exp(-r * T));
            }
        } else {
            const double sq = sqrt(T);
            const double d1 = (log(S / K) + (r - q + 0.5 * v * v) * T) / (v * sq);
            const double d2 = d1 - v * sq;
            const double dr = exp(-r * T);
            const double dq = exp(-q * T);
            price = call ? (S * dq * normal_cdf(d1) - K * dr * normal_cdf(d2))
                         : (K * dr * normal_cdf(-d2) - S * dq * normal_cdf(-d1));
        }
        prices[i] = price;
    }
}

struct DestroyStream {
    auto operator()(auto handle) const -> void { cudaStreamDestroy(handle); }
};
struct DestroyGraph {
    auto operator()(auto handle) const -> void { cudaGraphDestroy(handle); }
};
struct DestroyGraphExec {
    auto operator()(auto handle) const -> void { cudaGraphExecDestroy(handle); }
};
// Owns a handle that a runtime call has created.
template <typename Handle, typename Destroy>
using Owned = std::unique_ptr<cuda::std::remove_pointer_t<Handle>, Destroy>;

}  // namespace

namespace nimblecas::gpu_bridge {

auto device_count() -> int {
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess ? count : 0;
}

auto poly_eval(HostView<const double> coeffs, HostView<const double> x, HostView<double> values)
    -> int {
    if (coeffs.empty()) {
        cuda::std::fill(values.begin(), values.end(), 0.0);
        return 0;
    }
    if (x.empty()) {
        return 0;
    }
    DeviceRun run;
    const PinnedView pin_x{x};
    const PinnedView pin_values{values};
    const auto dev_coeffs = run.upload(coeffs);
    const auto dev_x = run.upload(x);
    const auto dev_values = run.allocate<double>(x.size());
    run.launch([&] {
        poly_eval_kernel<<<choose_blocks(x.size()), kThreads>>>(dev_coeffs.view(), dev_x.view(),
                                                                dev_values.view());
    });
    run.synchronize();
    run.download(dev_values, values);
    return run.status();
}

auto qmc_poly_integrate(HostView<const double> coeffs, HostView<const double> x, double& mean)
    -> int {
    mean = 0.0;
    if (x.empty() || coeffs.empty()) {
        return 0;
    }
    const int blocks = choose_blocks(x.size());
    DeviceRun run;
    const PinnedView pin_x{x};
    const auto dev_coeffs = run.upload(coeffs);
    const auto dev_x = run.upload(x);
    const auto partials = run.allocate<double>(blocks);
    const auto sum = run.allocate<double>(1);
    run.launch([&] {
        qmc_poly_integrate_kernel<<<blocks, kThreads>>>(dev_coeffs.view(), dev_x.view(),
                                                        partials.view());
    });
    run.launch([&] {
        sum_kernel<<<1, kThreads>>>(DeviceView<const double>{partials.view()}, sum.view());
    });
    run.synchronize();
    mean = run.read(sum) / static_cast<double>(x.size());
    return run.status();
}

auto edit_distance_batch(HostView<const int> a_flat, HostView<const int> a_offsets,
                         HostView<const int> b_flat, HostView<const int> b_offsets,
                         HostView<int> distances) -> int {
    if (distances.empty()) {
        return 0;
    }
    DeviceRun run;
    const PinnedView pin_a{a_flat};
    const PinnedView pin_b{b_flat};
    const PinnedView pin_distances{distances};
    const auto dev_a = run.upload(a_flat);
    const auto dev_a_offsets = run.upload(a_offsets);
    const auto dev_b = run.upload(b_flat);
    const auto dev_b_offsets = run.upload(b_offsets);
    const auto dev_distances = run.allocate<int>(distances.size());
    run.launch([&] {
        edit_distance_batch_kernel<<<choose_blocks(distances.size()), kThreads>>>(
            dev_a.view(), dev_a_offsets.view(), dev_b.view(), dev_b_offsets.view(),
            dev_distances.view());
    });
    run.synchronize();
    run.download(dev_distances, distances);
    return run.status();
}

auto bfs(HostView<const int> row_offsets, HostView<const int> col_indices, int source,
         HostView<int> distances) -> int {
    if (distances.empty()) {
        return 0;
    }
    const int vertices = static_cast<int>(distances.size());
    const int blocks = choose_blocks(vertices);
    DeviceRun run;
    const PinnedView pin_rows{row_offsets};
    const PinnedView pin_cols{col_indices};
    const PinnedView pin_distances{distances};
    const auto dev_rows = run.upload(row_offsets);
    const auto dev_cols = run.upload(col_indices);
    const auto dev_distances = run.allocate<int>(distances.size());
    const auto changed = run.allocate<int>(1);
    run.fill_bytes(dev_distances, 0xFF);  // -1 everywhere
    if (source >= 0 && source < vertices) {
        run.write(dev_distances.view().subspan(source, 1), 0);
    }
    // A shortest path visits each vertex at most once, which bounds the levels.
    for (int level = 0; run.ok() && level < vertices; ++level) {
        run.write(changed.view(), 0);
        run.launch([&] {
            bfs_kernel<<<blocks, kThreads>>>(dev_rows.view(), dev_cols.view(), level,
                                             dev_distances.view(), changed.view());
        });
        run.synchronize();
        if (run.read(changed) == 0) {
            break;
        }
    }
    run.download(dev_distances, distances);
    return run.status();
}

auto nqueens_count(int n, std::uint64_t& count) -> int {
    count = 0;
    if (n <= 0) {
        return 0;
    }
    if (n == 1) {
        count = 1;
        return 0;
    }
    if (n > kMaxBoard) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    const unsigned int full = (1U << n) - 1U;
    cuda::std::array<Placement, kMaxBoard * kMaxBoard> starts;
    std::size_t used = 0;
    for (int column = 0; column < n; ++column) {
        const Placement first = Placement{}.with(1U << column);
        unsigned int candidates = ~first.blocked() & full;
        while (candidates != 0) {
            const unsigned int queen = candidates & (0U - candidates);
            candidates ^= queen;
            starts[used] = first.with(queen);
            ++used;
        }
    }
    if (used == 0) {
        return 0;
    }
    DeviceRun run;
    const auto dev_starts = run.upload(HostView<const Placement>{starts}.first(used));
    const auto total = run.allocate<unsigned long long>(1);
    run.fill_bytes(total, 0);
    run.launch([&] {
        nqueens_kernel<<<choose_blocks(used), kThreads>>>(dev_starts.view(), full, total.view());
    });
    run.synchronize();
    count = run.read(total);
    return run.status();
}

auto haar_dwt_batch(HostView<const double> data, int batch, HostView<double> out) -> int {
    if (batch <= 0 || data.empty()) {
        return 0;
    }
    const int len = static_cast<int>(data.size() / batch);
    if (len % 2 != 0) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    DeviceRun run;
    const PinnedView pin_data{data};
    const PinnedView pin_out{out};
    const auto dev_in = run.upload(data);
    const auto dev_out = run.allocate<double>(out.size());
    run.launch([&] {
        haar_dwt_batch_kernel<<<choose_blocks(data.size() / 2), kThreads>>>(dev_in.view(), len,
                                                                            dev_out.view());
    });
    run.synchronize();
    run.download(dev_out, out);
    return run.status();
}

auto batched_matmul(HostView<const double> a, HostView<const double> b, HostView<double> c,
                    int batch, int m, int k, int n) -> int {
    if (batch <= 0 || m <= 0 || k <= 0 || n <= 0) {
        return 0;
    }
    DeviceRun run;
    const PinnedView pin_a{a};
    const PinnedView pin_b{b};
    const PinnedView pin_c{c};
    const auto dev_a = run.upload(a);
    const auto dev_b = run.upload(b);
    const auto dev_c = run.allocate<double>(c.size());
    run.launch([&] {
        batched_matmul_kernel<<<choose_blocks(c.size()), kThreads>>>(dev_a.view(), dev_b.view(),
                                                                     dev_c.view(), m, k, n);
    });
    run.synchronize();
    run.download(dev_c, c);
    return run.status();
}

auto fft_batch(HostView<const double> in, HostView<double> out, int batch, int n) -> int {
    if (batch <= 0 || n <= 0) {
        return 0;
    }
    if ((n & (n - 1)) != 0 || n > kMaxFftLen) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    DeviceRun run;
    const PinnedView pin_in{in};
    const PinnedView pin_out{out};
    const auto dev_in = run.upload(in);
    const auto dev_out = run.allocate<double>(out.size());
    run.launch([&] {
        fft_batch_kernel<<<batch, kThreads, n * sizeof(Sample)>>>(dev_in.view(), dev_out.view(),
                                                                  n);
    });
    run.synchronize();
    run.download(dev_out, out);
    return run.status();
}

auto black_scholes_batch(HostView<const BsOption> options, HostView<double> prices) -> int {
    if (options.empty()) {
        return 0;
    }
    DeviceRun run;
    const auto dev_options = run.upload(options);
    const auto dev_prices = run.allocate<double>(options.size());
    run.launch([&] {
        black_scholes_kernel<<<choose_blocks(options.size()), kThreads>>>(dev_options.view(),
                                                                          dev_prices.view());
    });
    run.synchronize();
    run.download(dev_prices, prices);
    return run.status();
}

auto black_scholes_batch_graphed(HostView<const BsOption> options, HostView<double> prices,
                                 int iterations) -> int {
    if (options.empty()) {
        return 0;
    }
    const int blocks = choose_blocks(options.size());
    DeviceRun run;
    const auto dev_options = run.upload(options);
    const auto dev_prices = run.allocate<double>(options.size());

    cudaStream_t stream{};
    cudaGraph_t graph{};
    cudaGraphExec_t exec{};
    if (run.ok()) {
        run.check(cudaStreamCreate(&stream));
    }
    const Owned<cudaStream_t, DestroyStream> owned_stream{stream};
    if (run.ok()) {
        run.check(cudaStreamBeginCapture(stream, cudaStreamCaptureModeGlobal));
    }
    if (run.ok()) {
        // A capture that has begun must also end, whatever the launch returned.
        black_scholes_kernel<<<blocks, kThreads, 0, stream>>>(dev_options.view(),
                                                              dev_prices.view());
        run.check(cudaStreamEndCapture(stream, &graph));
    }
    const Owned<cudaGraph_t, DestroyGraph> owned_graph{graph};
    if (run.ok()) {
        run.check(cudaGraphInstantiate(&exec, graph, 0));
    }
    const Owned<cudaGraphExec_t, DestroyGraphExec> owned_exec{exec};
    for (int i = 0; run.ok() && i < cuda::std::max(iterations, 1); ++i) {
        run.check(cudaGraphLaunch(exec, stream));
    }
    if (run.ok()) {
        run.check(cudaStreamSynchronize(stream));
    }
    run.download(dev_prices, prices);
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
