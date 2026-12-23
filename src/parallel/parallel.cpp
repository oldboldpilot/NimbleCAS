// Implementation of nimblecas.parallel.
// @author Olumuyiwa Oluwasanmi

module;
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

module nimblecas.parallel;

import std;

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
