// NimbleCAS parallel runtime & tree combinators (ROADMAP 3; see
// docs/architecture/parallel-tree-computation.md).
// @author Olumuyiwa Oluwasanmi
//
// A thin, deterministic fork-join layer over Intel oneTBB (Linux/macOS) and the
// parallel algorithms of the standard library (Windows), with a serial fallback below a grain-size cutoff. Because NimbleCAS
// expressions are immutable (CowPtr), independent subtrees can be transformed
// concurrently with no locking; these combinators express that safely.
//
// Module note: the TBB headers live in the global module fragment and are NOT
// visible to importers, so all runtime calls are confined to the concrete, non-template
// functions (for_ranges / invoke2). The exported generic combinators are thin templates
// that call those — they reference only `std` and the concrete functions, both visible
// across the module boundary.

module;
#include <cassert>  // assert (unavailable via `import std`)
// Backend selection:
//   Windows      -> std::for_each with std::execution::par, which runs on the system's thread pool
//   Linux/macOS  -> Intel oneTBB   (when its headers are available)
//   otherwise    -> serial fallback (identical results, no parallelism)
#if defined(_WIN32)
#  define NIMBLECAS_PARALLEL_BACKEND_STD 1
#elif __has_include(<tbb/parallel_for.h>)
#  include <tbb/blocked_range.h>
#  include <tbb/parallel_for.h>
#  include <tbb/parallel_invoke.h>
#  define NIMBLECAS_PARALLEL_BACKEND_TBB 1
#else
#  define NIMBLECAS_PARALLEL_BACKEND_SERIAL 1
#endif

export module nimblecas.parallel;

import std;

export namespace nimblecas::parallel {

// Work below this many items is done serially (forking would cost more than it saves).
// Tunable; to be profiled with perf on representative large expressions (Rule 43/58).
inline constexpr std::size_t default_grain = 256;

// Runs `body` over a partition of disjoint sub-ranges [begin, end) covering [0, n),
// in parallel (work-stealing) when n >= grain, else serially. Per-index work must be
// independent; the union of the ranges is exactly [0, n). A task must not throw: where the
// backend is built with another C++ runtime an exception that leaves a task ends the program.
auto for_ranges(std::size_t n, std::size_t grain,
                const std::function<void(std::size_t, std::size_t)>& body) -> void;

// Runs two independent tasks, possibly concurrently (fork-join).
auto invoke2(const std::function<void()>& f, const std::function<void()>& g) -> void;

// True on a thread that is running a task of for_ranges, of transform_index or of the maps built
// on them.
[[nodiscard]] auto inside_task() noexcept -> bool;

// Worker threads available to the runtime (informational; >= 1).
[[nodiscard]] auto max_concurrency() noexcept -> unsigned;

// Name of the active backend: "std" (Windows), "tbb" (Linux/macOS), or "serial".
[[nodiscard]] auto backend() noexcept -> std::string_view;

// Order-preserving parallel map by index: result[i] = fn(i) for i in [0, n).
// Deterministic (result depends only on fn, not on scheduling). Serial below grain.
// PRECONDITION: fn must be safe to invoke concurrently for distinct indices — i.e.
// stateless or synchronising internally. In NimbleCAS this holds because the tree is
// immutable (CowPtr), so fn only reads shared subexpressions and produces new ones. fn must not
// throw, as said at for_ranges.
template <typename Fn>
[[nodiscard]] auto transform_index(std::size_t n, Fn fn, std::size_t grain = default_grain)
    -> std::vector<std::invoke_result_t<Fn&, std::size_t>> {
    using R = std::invoke_result_t<Fn&, std::size_t>;
    // optional slots so R need not be default-constructible (Expr is not); each index
    // writes its own disjoint slot, so concurrent fills never race.
    std::vector<std::optional<R>> slots(n);
    // for_ranges is BLOCKING and its ranges cover exactly [0, n): once it returns every slot is
    // filled.
    for_ranges(n, grain, [&](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) {
            slots[i].emplace(fn(i));
        }
    });
    std::vector<R> out;
    out.reserve(n);
    for (auto& slot : slots) {
        assert(slot.has_value() && "transform_index: slot left unfilled by for_ranges");
        out.push_back(std::move(*slot));
    }
    return out;
}

// Order-preserving parallel map over a range: result[i] = fn(in[i]).
template <typename T, typename Fn>
[[nodiscard]] auto transform(std::span<const T> in, Fn fn, std::size_t grain = default_grain)
    -> std::vector<std::invoke_result_t<Fn&, const T&>> {
    return transform_index(
        in.size(), [&](std::size_t i) { return fn(in[i]); }, grain);
}

// Subtree cost (node count) at/above which recursing into a node's children in
// parallel is worthwhile. Below it, the serial path is faster. Tunable via perf.
inline constexpr std::size_t parallel_cost_threshold = 512;

// Whether a recursion should fork the children of a subtree of this many nodes: it is large
// enough, and no loop above has forked yet. Loops that nest at every level of a tree are never
// faster than the outermost one alone, and on deep trees many times slower than the serial walk.
// False in builds with the MSVC debug heap, which serves one thread at a time: there a forked
// walk, which allocates in every step, takes about five times as long as a serial one.
[[nodiscard]] auto forks_subtree(std::size_t node_count) noexcept -> bool;

// Cost-gated order-preserving map: when `parallel` is true, each index becomes an
// independent task (grain 1; the backend auto-chunks); when false, it runs serially.
// Deterministic either way.
template <typename Fn>
[[nodiscard]] auto transform_index_if(bool parallel, std::size_t n, Fn fn)
    -> std::vector<std::invoke_result_t<Fn&, std::size_t>> {
    return transform_index(n, std::move(fn),
                           parallel ? std::size_t{1}
                                    : std::numeric_limits<std::size_t>::max());
}

}  // namespace nimblecas::parallel

// ===========================================================================
// Implementation (TBB confined here, where the global-fragment headers are visible).
// ===========================================================================
namespace nimblecas::parallel {
namespace {

thread_local bool task_running = false;

// Marks the thread for the time of one task; a task may run inside another.
class TaskScope {
public:
    TaskScope() : outer_(std::exchange(task_running, true)) {}
    ~TaskScope() { task_running = outer_; }
    TaskScope(const TaskScope&) = delete;
    auto operator=(const TaskScope&) -> TaskScope& = delete;

private:
    bool outer_;
};

}  // namespace

auto inside_task() noexcept -> bool { return task_running; }

auto forks_subtree(std::size_t node_count) noexcept -> bool {
#if defined(_WIN32) && defined(_DEBUG)
    constexpr bool heap_is_concurrent = false;
#else
    constexpr bool heap_is_concurrent = true;
#endif
    return heap_is_concurrent && node_count >= parallel_cost_threshold && !task_running;
}

auto for_ranges(std::size_t n, std::size_t grain,
                const std::function<void(std::size_t, std::size_t)>& body) -> void {
    if (n == 0) {
        return;
    }
    if (n < grain) {
        body(0, n);
        return;
    }
#if defined(NIMBLECAS_PARALLEL_BACKEND_STD)
    // The algorithm wants iterators that can be copied and read again, which those of iota are not
    // by the older of the two definitions. More blocks than this would only cost memory.
    constexpr std::size_t kMostBlocks = 65'536;
    const std::size_t length = std::max({grain, std::size_t{1}, (n - 1) / kMostBlocks + 1});
    std::vector<std::size_t> starts((n - 1) / length + 1);
    std::ranges::generate(starts, [next = std::size_t{0}, length]() mutable {
        return std::exchange(next, next + length);
    });
    std::for_each(std::execution::par, starts.begin(), starts.end(), [&](std::size_t begin) {
        const TaskScope scope;
        body(begin, std::min(n, begin + length));
    });
#elif defined(NIMBLECAS_PARALLEL_BACKEND_TBB)
    tbb::parallel_for(tbb::blocked_range<std::size_t>(0, n, grain),
                      [&](const tbb::blocked_range<std::size_t>& r) {
                          const TaskScope scope;
                          body(r.begin(), r.end());
                      });
#else
    body(0, n);  // serial fallback
#endif
}

auto invoke2(const std::function<void()>& f, const std::function<void()>& g) -> void {
#if defined(NIMBLECAS_PARALLEL_BACKEND_STD)
    const std::array tasks{std::cref(f), std::cref(g)};
    std::for_each(std::execution::par, tasks.begin(), tasks.end(), [](const auto& task) { task(); });
#elif defined(NIMBLECAS_PARALLEL_BACKEND_TBB)
    tbb::parallel_invoke(f, g);
#else
    f();
    g();
#endif
}

auto backend() noexcept -> std::string_view {
#if defined(NIMBLECAS_PARALLEL_BACKEND_STD)
    return "std";
#elif defined(NIMBLECAS_PARALLEL_BACKEND_TBB)
    return "tbb";
#else
    return "serial";
#endif
}

auto max_concurrency() noexcept -> unsigned {
    const unsigned hw = std::thread::hardware_concurrency();
    return hw == 0 ? 1U : hw;
}

}  // namespace nimblecas::parallel
