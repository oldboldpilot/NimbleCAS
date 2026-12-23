// CUDA kernel for the batched first-argument clause probe.
// @author Olumuyiwa Oluwasanmi
//
// WHY THIS KERNEL AND NOT "PROLOG ON THE GPU".
//
// SLD resolution is a data-dependent backtracking walk: every goal takes a different path,
// which is the worst case for SIMT. Putting the search itself on a GPU would be slower than
// the CPU and far harder to trust, so this module does not pretend to.
//
// What IS regular is deciding WHICH CLAUSES a goal could match. That is one integer compared
// against a contiguous array of them, branch-free and data-independent — and a speculative or
// distributed engine probes many goals at once, so the batch is naturally wide. One block per
// goal, threads striding the clause table, `__ballot_sync` folding 32 lanes into a bitmask
// word: the shape the hardware is built for.
//
// THE CPU IS AUTHORITATIVE. `nimblecas.logic_index` defines the answer; this kernel must
// produce the SAME BITS. It is a performance mirror, not a second opinion, and the tests
// compare it against the CPU result rather than against its own expectations.
//
// KEY SEMANTICS, identical to the CPU path: key 0 means UNKNOWN and matches everything; two
// non-zero keys are candidates only when equal. The filter may only rule out a clause it can
// PROVE cannot match — a false negative silently loses an answer, while a false positive costs
// one failed unification.

#include "gpu_device_buffer.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

constexpr int kLanes = 32;

// One block of one warp per goal. __ballot_sync folds the 32 lanes into half a word, so one word
// takes two ballots, and lane 0 writes it: no atomics and no contention.
__global__ void index_probe_kernel(DeviceView<const std::uint64_t> clause_keys,
                                   DeviceView<const std::uint64_t> goal_keys, int row_words,
                                   DeviceView<std::uint64_t> rows) {
    const int goal = static_cast<int>(blockIdx.x);
    const int lane = static_cast<int>(threadIdx.x);
    const std::uint64_t goal_key = goal_keys[goal];
    const auto row = rows.subspan(static_cast<std::size_t>(goal) * row_words, row_words);
    const auto clause_count = static_cast<long long>(clause_keys.size());

    for (int word = 0; word < row_words; ++word) {
        std::uint64_t bits = 0;
        for (int half = 0; half < 2; ++half) {
            const long long clause = word * 64LL + half * kLanes + lane;
            bool candidate = false;
            if (clause < clause_count) {
                const std::uint64_t clause_key = clause_keys[clause];
                candidate = goal_key == 0 || clause_key == 0 || clause_key == goal_key;
            }
            const unsigned int mask = __ballot_sync(0xFFFFFFFFU, candidate);
            bits |= static_cast<std::uint64_t>(mask) << (half * kLanes);
        }
        if (lane == 0) {
            row[word] = bits;
        }
    }
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto index_probe_batch(HostView<const std::uint64_t> clause_keys,
                       HostView<const std::uint64_t> goal_keys, HostView<std::uint64_t> rows)
    -> int {
    if (rows.empty()) {
        return 0;  // nothing to do is not a failure
    }
    DeviceRun run;
    const auto dev_clauses = run.upload(clause_keys);
    const auto dev_goals = run.upload(goal_keys);
    const auto dev_rows = run.allocate<std::uint64_t>(rows.size());
    run.launch([&] {
        index_probe_kernel<<<static_cast<int>(goal_keys.size()), kLanes>>>(
            dev_clauses.view(), dev_goals.view(), static_cast<int>(rows.size() / goal_keys.size()),
            dev_rows.view());
    });
    run.synchronize();
    run.download(dev_rows, rows);
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
