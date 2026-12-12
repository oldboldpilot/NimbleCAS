// SGEE distributed taskdag backend implementation via SGEE's C++23 module ABI
// (NIMBLECAS_SGEE=ON). Zero C ABI / zero extern "C" / zero raw owning pointers.
// @author Olumuyiwa Oluwasanmi

module nimblecas.taskdag_sgee;

import std;
import nimblecas.core;
import nimblecas.taskdag;
import sgee.runtime.task_queue.types;
import sgee.runtime.task_queue.broker;

namespace nimblecas {
namespace {

[[nodiscard]] auto to_sgee_placement(SgeePlacement p) noexcept -> sgee::task_queue::PlacementTarget {
    using PT = sgee::task_queue::PlacementTarget;
    switch (p) {
        case SgeePlacement::direct: return PT::Direct;
        case SgeePlacement::cpu: return PT::Cpu;
        case SgeePlacement::gpu: return PT::Gpu;
        case SgeePlacement::docker: return PT::Docker;
        case SgeePlacement::distributed: return PT::Distributed;
        case SgeePlacement::cloud: return PT::Cloud;
    }
    return PT::Cpu;
}

[[nodiscard]] auto system_now_ms() -> std::uint64_t {
    const auto now = std::chrono::system_clock::now().time_since_epoch();
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(now).count());
}

}  // namespace

auto SgeeBrokerPort::create(const std::filesystem::path& wal_path,
                            std::uint64_t vis_timeout_ms,
                            std::uint32_t max_attempts)
    -> Result<std::unique_ptr<SgeeBrokerPort>> {
    auto opened = sgee::task_queue::TaskBroker::open(sgee::task_queue::TaskBroker::Config{
        .wal_path = wal_path,
        .clock_ms = &system_now_ms,
        .default_visibility_timeout_ms = vis_timeout_ms,
        .default_max_attempts = max_attempts,
    });
    if (!opened) {
        return make_error<std::unique_ptr<SgeeBrokerPort>>(MathError::distributed_error);
    }
    return std::make_unique<SgeeBrokerPort>(
        std::make_unique<sgee::task_queue::TaskBroker>(std::move(*opened)));
}

SgeeBrokerPort::SgeeBrokerPort(std::unique_ptr<sgee::task_queue::TaskBroker> broker)
    : broker_(std::move(broker)) {}

SgeeBrokerPort::SgeeBrokerPort(const std::filesystem::path& wal_path,
                               std::uint64_t vis_timeout_ms,
                               std::uint32_t max_attempts) {
    auto opened = sgee::task_queue::TaskBroker::open(sgee::task_queue::TaskBroker::Config{
        .wal_path = wal_path,
        .clock_ms = &system_now_ms,
        .default_visibility_timeout_ms = vis_timeout_ms,
        .default_max_attempts = max_attempts,
    });
    if (opened) {
        broker_ = std::make_unique<sgee::task_queue::TaskBroker>(std::move(*opened));
    }
}

auto SgeeBrokerPort::is_open() const noexcept -> bool {
    const std::lock_guard lock(mutex_);
    return broker_ != nullptr;
}

auto SgeeBrokerPort::enqueue(std::span<const std::byte> payload,
                             SgeePlacement placement, std::uint32_t max_attempts)
    -> Result<std::uint64_t> {
    const std::lock_guard lock(mutex_);
    if (!broker_) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    auto res = broker_->enqueue(payload, to_sgee_placement(placement), max_attempts);
    if (!res) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    return static_cast<std::uint64_t>(*res);
}

auto SgeeBrokerPort::lease_filtered(std::uint64_t worker_id, std::uint64_t timeout_ms,
                                    std::span<const std::byte> payload_filter)
    -> Result<std::optional<Lease>> {
    const std::lock_guard lock(mutex_);
    if (!broker_) {
        return make_error<std::optional<Lease>>(MathError::distributed_error);
    }
    auto res = broker_->lease(static_cast<sgee::task_queue::WorkerId>(worker_id),
                              timeout_ms, payload_filter);
    if (!res) {
        if (res.error() == sgee::task_queue::QueueError::QueueEmpty) {
            return std::optional<Lease>{std::nullopt};
        }
        return make_error<std::optional<Lease>>(MathError::distributed_error);
    }
    return std::optional<Lease>{Lease{
        .qid = static_cast<std::uint64_t>(res->task.id),
        .token = static_cast<std::uint64_t>(res->fencing_token),
        .attempt = res->task.attempt,
        .payload = std::move(res->task.payload),
    }};
}

auto SgeeBrokerPort::complete(std::uint64_t qid, std::uint64_t token)
    -> Result<void> {
    const std::lock_guard lock(mutex_);
    if (!broker_) {
        return make_error<void>(MathError::distributed_error);
    }
    auto res = broker_->complete(static_cast<sgee::task_queue::TaskId>(qid),
                                 static_cast<sgee::task_queue::FencingToken>(token));
    if (!res) {
        return make_error<void>(MathError::distributed_error);
    }
    return {};
}

auto SgeeBrokerPort::fail(std::uint64_t qid, std::uint64_t token)
    -> Result<void> {
    const std::lock_guard lock(mutex_);
    if (!broker_) {
        return make_error<void>(MathError::distributed_error);
    }
    auto res = broker_->fail(static_cast<sgee::task_queue::TaskId>(qid),
                             static_cast<sgee::task_queue::FencingToken>(token));
    if (!res) {
        return make_error<void>(MathError::distributed_error);
    }
    return {};
}

auto SgeeBrokerPort::heartbeat(std::uint64_t qid, std::uint64_t token,
                               std::uint64_t extend_by_ms) -> Result<void> {
    const std::lock_guard lock(mutex_);
    if (!broker_) {
        return make_error<void>(MathError::distributed_error);
    }
    auto res = broker_->heartbeat(static_cast<sgee::task_queue::TaskId>(qid),
                                  static_cast<sgee::task_queue::FencingToken>(token),
                                  extend_by_ms);
    if (!res) {
        return make_error<void>(MathError::distributed_error);
    }
    return {};
}

auto SgeeBrokerPort::sweep_expired(std::uint64_t now_ms)
    -> Result<std::size_t> {
    const std::lock_guard lock(mutex_);
    if (!broker_) {
        return make_error<std::size_t>(MathError::distributed_error);
    }
    auto res = broker_->sweep_expired(now_ms);
    if (!res) {
        return make_error<std::size_t>(MathError::distributed_error);
    }
    return *res;
}

auto SgeeBrokerPort::state(std::uint64_t qid) -> Result<QState> {
    const std::lock_guard lock(mutex_);
    if (!broker_) {
        return make_error<QState>(MathError::distributed_error);
    }
    auto task = broker_->task_state(static_cast<sgee::task_queue::TaskId>(qid));
    if (!task) {
        return make_error<QState>(MathError::distributed_error);
    }
    using TS = sgee::task_queue::TaskState;
    switch (task->state) {
        case TS::Pending: return QState::pending;
        case TS::Leased: return QState::leased;
        case TS::Completed: return QState::completed;
        case TS::Dead: return QState::dead;
    }
    return make_error<QState>(MathError::distributed_error);
}

auto SgeeBrokerPort::completed_by(std::uint64_t qid) -> Result<std::uint64_t> {
    const std::lock_guard lock(mutex_);
    if (!broker_) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    auto task = broker_->task_state(static_cast<sgee::task_queue::TaskId>(qid));
    if (!task) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    return task->completed_by;
}

auto SgeeBrokerPort::now_ms() const -> std::uint64_t {
    return system_now_ms();
}

namespace {

[[nodiscard]] auto make_unique_wal_path(const std::filesystem::path& wal_dir)
    -> std::filesystem::path {
    static std::atomic<std::uint64_t> seq{0};
    static const std::uint64_t proc_nonce = [] {
        std::random_device rd;
        return (static_cast<std::uint64_t>(rd()) << 32U) ^ static_cast<std::uint64_t>(rd());
    }();
    return wal_dir / ("ncsgee-" + std::to_string(system_now_ms()) + "-" +
                      std::to_string(proc_nonce) + "-" +
                      std::to_string(seq.fetch_add(1)) + ".wal");
}

}  // namespace

auto sgee_distributed_executor(SgeeExecutorConfig cfg) -> Result<std::unique_ptr<Executor>> {
    if (cfg.registry == nullptr || cfg.wal_dir.empty() || cfg.num_workers == 0 ||
        cfg.max_attempts == 0 || cfg.visibility_timeout_ms == 0) {
        return make_error<std::unique_ptr<Executor>>(MathError::domain_error);
    }

    RunTransportFactory make_transport =
        [wal_dir = cfg.wal_dir, vis = cfg.visibility_timeout_ms,
         attempts = cfg.max_attempts] -> Result<RunTransport> {
            std::error_code ec;
            std::filesystem::create_directories(wal_dir, ec);
            if (ec) {
                return make_error<RunTransport>(MathError::distributed_error);
            }
            const std::filesystem::path wal_path = make_unique_wal_path(wal_dir);
            auto port = std::make_unique<SgeeBrokerPort>(wal_path, vis, attempts);
            if (!port->is_open()) {
                return make_error<RunTransport>(MathError::distributed_error);
            }
            RunTransport tr;
            tr.owned_port = std::move(port);
            tr.port = tr.owned_port.get();
            tr.owned_channel = std::make_unique<InMemoryResultChannel>();
            tr.channel = tr.owned_channel.get();
            tr.wal_path = wal_path;
            return tr;
        };
    return std::make_unique<SgeeDistributedExecutor>(std::move(cfg), std::move(make_transport));
}

}  // namespace nimblecas
