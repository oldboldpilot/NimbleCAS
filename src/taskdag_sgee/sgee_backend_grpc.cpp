// SGEE cross-process gRPC distributed taskdag backend via SGEE's C++23 module ABI
// (NIMBLECAS_SGEE_GRPC=ON). Zero C ABI / zero extern "C" / zero raw owning pointers.
// @author Olumuyiwa Oluwasanmi

module;
#include <grpcpp/grpcpp.h>

module nimblecas.taskdag_sgee;

import std;
import nimblecas.core;
import nimblecas.taskdag;
import sgee.runtime.task_queue.types;
import sgee.runtime.task_queue.grpc_client;

namespace {

using sgee::task_queue::grpc_client::ClientFencingToken;
using sgee::task_queue::grpc_client::ClientOutcome;
using sgee::task_queue::grpc_client::ClientStatus;
using sgee::task_queue::grpc_client::TaskQueueClient;

[[nodiscard]] auto read_pem_file(const std::string& path) -> nimblecas::Result<std::string> {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) {
        return nimblecas::make_error<std::string>(nimblecas::MathError::distributed_error);
    }
    std::ostringstream ss;
    ss << ifs.rdbuf();
    return ss.str();
}

[[nodiscard]] auto to_sgee_placement(nimblecas::SgeePlacement p) noexcept
    -> sgee::task_queue::PlacementTarget {
    using PT = sgee::task_queue::PlacementTarget;
    switch (p) {
        case nimblecas::SgeePlacement::direct: return PT::Direct;
        case nimblecas::SgeePlacement::cpu: return PT::Cpu;
        case nimblecas::SgeePlacement::gpu: return PT::Gpu;
        case nimblecas::SgeePlacement::docker: return PT::Docker;
        case nimblecas::SgeePlacement::distributed: return PT::Distributed;
        case nimblecas::SgeePlacement::cloud: return PT::Cloud;
    }
    return PT::Cpu;
}

[[nodiscard]] auto open_endpoint_ring(const std::vector<std::string>& endpoints,
                                      const std::string& auth_token,
                                      std::uint64_t rpc_deadline_ms,
                                      const nimblecas::SgeeGrpcTlsOptions& tls)
    -> nimblecas::Result<std::shared_ptr<nimblecas::GrpcEndpointRing>> {
    if (endpoints.empty()) {
        return nimblecas::make_error<std::shared_ptr<nimblecas::GrpcEndpointRing>>(
            nimblecas::MathError::domain_error);
    }
    const bool use_tls = !tls.ca_cert_path.empty();
    std::shared_ptr<grpc::ChannelCredentials> creds = grpc::InsecureChannelCredentials();
    grpc::ChannelArguments args;
    if (use_tls) {
        auto ca = read_pem_file(tls.ca_cert_path);
        auto cert = read_pem_file(tls.cert_path);
        auto key = read_pem_file(tls.key_path);
        if (!ca || !cert || !key) {
            return nimblecas::make_error<std::shared_ptr<nimblecas::GrpcEndpointRing>>(
                nimblecas::MathError::distributed_error);
        }
        grpc::SslCredentialsOptions ssl_opts;
        ssl_opts.pem_root_certs = std::move(*ca);
        ssl_opts.pem_cert_chain = std::move(*cert);
        ssl_opts.pem_private_key = std::move(*key);
        creds = grpc::SslCredentials(ssl_opts);
        if (!tls.target_name_override.empty()) {
            args.SetSslTargetNameOverride(tls.target_name_override);
        }
    }

    const auto deadline = rpc_deadline_ms == 0
                              ? TaskQueueClient::kDefaultRpcDeadline
                              : std::chrono::milliseconds{rpc_deadline_ms};
    auto ring = std::make_shared<nimblecas::GrpcEndpointRing>();
    ring->nodes.reserve(endpoints.size());
    for (const auto& ep : endpoints) {
        if (ep.empty()) {
            return nimblecas::make_error<std::shared_ptr<nimblecas::GrpcEndpointRing>>(
                nimblecas::MathError::domain_error);
        }
        auto channel = grpc::CreateCustomChannel(ep, creds, args);
        if (!channel) {
            return nimblecas::make_error<std::shared_ptr<nimblecas::GrpcEndpointRing>>(
                nimblecas::MathError::distributed_error);
        }
        auto client = std::make_shared<TaskQueueClient>(std::move(channel), auth_token, deadline);
        ring->nodes.push_back({.endpoint = ep, .client = std::move(client)});
    }
    return ring;
}

[[nodiscard]] auto should_failover(ClientOutcome outcome) noexcept -> bool {
    return outcome == ClientOutcome::NotLeader || outcome == ClientOutcome::TransportError;
}

template <typename CallFn>
auto run_with_failover(nimblecas::GrpcEndpointRing& ring, CallFn&& call) -> ClientStatus {
    const std::size_t n = ring.nodes.size();
    if (n == 0) {
        return ClientStatus{.outcome = ClientOutcome::InvalidArgument, .detail = "empty ring"};
    }
    if (n == 1) {
        return call(*ring.nodes[0].client);
    }

    constexpr auto kElectionSpanBudget = std::chrono::milliseconds{3000};
    const auto budget_deadline = std::chrono::steady_clock::now() + kElectionSpanBudget;

    std::size_t idx = ring.active_index.load(std::memory_order_acquire) % n;
    ClientStatus last_status{};

    for (;;) {
        for (std::size_t attempt = 0; attempt < n; ++attempt) {
            const std::size_t cur = (idx + attempt) % n;
            auto& client = *ring.nodes[cur].client;
            const ClientStatus st = call(client);
            if (!should_failover(st.outcome)) {
                if (cur != idx) {
                    ring.active_index.store(cur, std::memory_order_release);
                    ring.failover_rotations.fetch_add(1, std::memory_order_relaxed);
                }
                return st;
            }
            last_status = st;
        }
        if (std::chrono::steady_clock::now() >= budget_deadline) {
            return last_status;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds{50});
        idx = ring.active_index.load(std::memory_order_acquire) % n;
    }
}

[[nodiscard]] auto validate_grpc_executor_options(
    const nimblecas::SgeeExecutorConfig& cfg,
    const nimblecas::SgeeGrpcExecutorOptions& opts) -> nimblecas::Result<std::vector<std::string>> {
    if (!cfg.registry || cfg.max_attempts == 0 || cfg.visibility_timeout_ms == 0) {
        return nimblecas::make_error<std::vector<std::string>>(nimblecas::MathError::domain_error);
    }
    const bool has_ca = !opts.tls.ca_cert_path.empty();
    const bool has_cert = !opts.tls.cert_path.empty();
    const bool has_key = !opts.tls.key_path.empty();
    const bool has_override = !opts.tls.target_name_override.empty();
    const bool any_tls = has_ca || has_cert || has_key || has_override;
    const bool all_tls = has_ca && has_cert && has_key;
    if (any_tls && !all_tls) {
        return nimblecas::make_error<std::vector<std::string>>(nimblecas::MathError::domain_error);
    }
    std::vector<std::string> effective_endpoints;
    if (!opts.endpoints.empty()) {
        for (const auto& ep : opts.endpoints) {
            if (ep.empty()) {
                return nimblecas::make_error<std::vector<std::string>>(
                    nimblecas::MathError::domain_error);
            }
            effective_endpoints.push_back(ep);
        }
    } else if (!opts.endpoint.empty()) {
        effective_endpoints.push_back(opts.endpoint);
    } else {
        return nimblecas::make_error<std::vector<std::string>>(nimblecas::MathError::domain_error);
    }
    return effective_endpoints;
}

}  // namespace

namespace nimblecas {

// ---------------------------------------------------------------------------
// GrpcBrokerPort
// ---------------------------------------------------------------------------

auto GrpcBrokerPort::connect(std::string endpoint, std::string auth_token,
                             std::uint64_t rpc_deadline_ms)
    -> Result<std::unique_ptr<GrpcBrokerPort>> {
    return connect(std::vector<std::string>{std::move(endpoint)}, std::move(auth_token),
                   rpc_deadline_ms, SgeeGrpcTlsOptions{});
}

auto GrpcBrokerPort::connect(std::vector<std::string> endpoints,
                             std::string auth_token,
                             std::uint64_t rpc_deadline_ms,
                             const SgeeGrpcTlsOptions& tls)
    -> Result<std::unique_ptr<GrpcBrokerPort>> {
    auto ring_res = open_endpoint_ring(endpoints, auth_token, rpc_deadline_ms, tls);
    if (!ring_res) {
        return make_error<std::unique_ptr<GrpcBrokerPort>>(ring_res.error());
    }
    return std::make_unique<GrpcBrokerPort>(std::move(*ring_res));
}

GrpcBrokerPort::GrpcBrokerPort(std::shared_ptr<TaskQueueClient> client) {
    if (client) {
        ring_ = std::make_shared<GrpcEndpointRing>();
        ring_->nodes.push_back({.endpoint = "", .client = std::move(client)});
    }
}

GrpcBrokerPort::GrpcBrokerPort(std::shared_ptr<GrpcEndpointRing> ring)
    : ring_(std::move(ring)) {}

auto GrpcBrokerPort::is_open() const noexcept -> bool {
    const std::lock_guard lock(mutex_);
    return ring_ && !ring_->nodes.empty();
}

auto GrpcBrokerPort::failover_rotations() const noexcept -> std::uint64_t {
    const std::lock_guard lock(mutex_);
    return ring_ ? ring_->failover_rotations.load(std::memory_order_relaxed) : 0;
}

auto GrpcBrokerPort::enqueue(std::span<const std::byte> payload,
                             SgeePlacement placement, std::uint32_t max_attempts)
    -> Result<std::uint64_t> {
    const std::lock_guard lock(mutex_);
    if (!ring_ || ring_->nodes.empty()) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    std::uint64_t out_id = 0;
    const ClientStatus st = run_with_failover(*ring_, [&](TaskQueueClient& client) -> ClientStatus {
        auto res = client.enqueue(payload, to_sgee_placement(placement), max_attempts);
        if (!res) {
            return res.error();
        }
        out_id = static_cast<std::uint64_t>(*res);
        return ClientStatus{.outcome = ClientOutcome::Ok};
    });
    if (!st.ok()) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    return out_id;
}

auto GrpcBrokerPort::lease_filtered(std::uint64_t worker_id, std::uint64_t timeout_ms,
                                    std::span<const std::byte> payload_filter)
    -> Result<std::optional<Lease>> {
    const std::lock_guard lock(mutex_);
    if (!ring_ || ring_->nodes.empty()) {
        return make_error<std::optional<Lease>>(MathError::distributed_error);
    }
    std::optional<Lease> leased_out;
    TokenTriple triple{};
    bool available = false;
    const ClientStatus st = run_with_failover(*ring_, [&](TaskQueueClient& client) -> ClientStatus {
        auto res = client.lease(static_cast<sgee::task_queue::WorkerId>(worker_id), timeout_ms,
                                payload_filter);
        if (!res) {
            return res.error();
        }
        available = res->available;
        if (available) {
            triple = TokenTriple{
                .local = res->token.local_token,
                .term = res->token.raft_term,
                .index = res->token.raft_index,
            };
            leased_out = Lease{
                .qid = static_cast<std::uint64_t>(res->task.id),
                .token = res->token.local_token,
                .attempt = res->task.attempt,
                .payload = std::move(res->task.payload),
            };
        }
        return ClientStatus{.outcome = ClientOutcome::Ok};
    });
    if (!st.ok()) {
        return make_error<std::optional<Lease>>(MathError::distributed_error);
    }
    if (!available || !leased_out) {
        return std::optional<Lease>{std::nullopt};
    }
    leases_[leased_out->qid] = triple;
    return leased_out;
}

auto GrpcBrokerPort::complete(std::uint64_t qid, std::uint64_t token) -> Result<void> {
    const std::lock_guard lock(mutex_);
    if (!ring_ || ring_->nodes.empty()) {
        return make_error<void>(MathError::distributed_error);
    }
    ClientFencingToken ft{.local_token = token};
    if (const auto it = leases_.find(qid); it != leases_.end()) {
        ft.local_token = it->second.local;
        ft.raft_term = it->second.term;
        ft.raft_index = it->second.index;
    }
    const ClientStatus st = run_with_failover(*ring_, [&](TaskQueueClient& client) -> ClientStatus {
        auto res = client.complete(static_cast<sgee::task_queue::TaskId>(qid), ft);
        return res ? ClientStatus{.outcome = ClientOutcome::Ok} : res.error();
    });
    if (!st.ok()) {
        return make_error<void>(MathError::distributed_error);
    }
    leases_.erase(qid);
    return {};
}

auto GrpcBrokerPort::fail(std::uint64_t qid, std::uint64_t token) -> Result<void> {
    const std::lock_guard lock(mutex_);
    if (!ring_ || ring_->nodes.empty()) {
        return make_error<void>(MathError::distributed_error);
    }
    ClientFencingToken ft{.local_token = token};
    if (const auto it = leases_.find(qid); it != leases_.end()) {
        ft.local_token = it->second.local;
        ft.raft_term = it->second.term;
        ft.raft_index = it->second.index;
    }
    const ClientStatus st = run_with_failover(*ring_, [&](TaskQueueClient& client) -> ClientStatus {
        auto res = client.fail(static_cast<sgee::task_queue::TaskId>(qid), ft);
        return res ? ClientStatus{.outcome = ClientOutcome::Ok} : res.error();
    });
    if (!st.ok()) {
        return make_error<void>(MathError::distributed_error);
    }
    leases_.erase(qid);
    return {};
}

auto GrpcBrokerPort::heartbeat(std::uint64_t qid, std::uint64_t token,
                               std::uint64_t extend_by_ms) -> Result<void> {
    const std::lock_guard lock(mutex_);
    if (!ring_ || ring_->nodes.empty()) {
        return make_error<void>(MathError::distributed_error);
    }
    ClientFencingToken ft{.local_token = token};
    if (const auto it = leases_.find(qid); it != leases_.end()) {
        ft.local_token = it->second.local;
        ft.raft_term = it->second.term;
        ft.raft_index = it->second.index;
    }
    const ClientStatus st = run_with_failover(*ring_, [&](TaskQueueClient& client) -> ClientStatus {
        auto res = client.heartbeat(static_cast<sgee::task_queue::TaskId>(qid), ft, extend_by_ms);
        return res ? ClientStatus{.outcome = ClientOutcome::Ok} : res.error();
    });
    if (!st.ok()) {
        return make_error<void>(MathError::distributed_error);
    }
    return {};
}

auto GrpcBrokerPort::sweep_expired(std::uint64_t /*now_ms*/) -> Result<std::size_t> {
    return std::size_t{0};
}

auto GrpcBrokerPort::state(std::uint64_t qid) -> Result<QState> {
    const std::lock_guard lock(mutex_);
    if (!ring_ || ring_->nodes.empty()) {
        return make_error<QState>(MathError::distributed_error);
    }
    sgee::task_queue::TaskState st_val{};
    const ClientStatus st = run_with_failover(*ring_, [&](TaskQueueClient& client) -> ClientStatus {
        auto res = client.state(static_cast<sgee::task_queue::TaskId>(qid));
        if (!res) {
            return res.error();
        }
        st_val = res->state;
        return ClientStatus{.outcome = ClientOutcome::Ok};
    });
    if (!st.ok()) {
        return make_error<QState>(MathError::distributed_error);
    }
    using TS = sgee::task_queue::TaskState;
    switch (st_val) {
        case TS::Pending: return QState::pending;
        case TS::Leased: return QState::leased;
        case TS::Completed: return QState::completed;
        case TS::Dead: return QState::dead;
    }
    return make_error<QState>(MathError::distributed_error);
}

auto GrpcBrokerPort::completed_by(std::uint64_t qid) -> Result<std::uint64_t> {
    const std::lock_guard lock(mutex_);
    if (!ring_ || ring_->nodes.empty()) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    std::uint64_t worker = 0;
    const ClientStatus st = run_with_failover(*ring_, [&](TaskQueueClient& client) -> ClientStatus {
        const auto res = client.get_task(static_cast<sgee::task_queue::TaskId>(qid));
        if (!res) {
            return res.error();
        }
        // No such task on this node: nobody is known to have completed it.
        worker = *res ? static_cast<std::uint64_t>((*res)->completed_by) : 0;
        return ClientStatus{.outcome = ClientOutcome::Ok};
    });
    if (!st.ok()) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    return worker;
}

auto GrpcBrokerPort::now_ms() const -> std::uint64_t {
    const auto now = std::chrono::system_clock::now().time_since_epoch();
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(now).count());
}

// ---------------------------------------------------------------------------
// GrpcResultChannel
// ---------------------------------------------------------------------------

auto GrpcResultChannel::connect(std::string endpoint, bool consume_on_get,
                                std::string auth_token, std::uint64_t rpc_deadline_ms)
    -> Result<std::unique_ptr<GrpcResultChannel>> {
    return connect(std::vector<std::string>{std::move(endpoint)}, consume_on_get,
                   std::move(auth_token), rpc_deadline_ms, SgeeGrpcTlsOptions{});
}

auto GrpcResultChannel::connect(std::vector<std::string> endpoints, bool consume_on_get,
                                std::string auth_token, std::uint64_t rpc_deadline_ms,
                                const SgeeGrpcTlsOptions& tls)
    -> Result<std::unique_ptr<GrpcResultChannel>> {
    auto ring_res = open_endpoint_ring(endpoints, auth_token, rpc_deadline_ms, tls);
    if (!ring_res) {
        return make_error<std::unique_ptr<GrpcResultChannel>>(ring_res.error());
    }
    return std::make_unique<GrpcResultChannel>(std::move(*ring_res), consume_on_get);
}

GrpcResultChannel::GrpcResultChannel(std::shared_ptr<TaskQueueClient> client, bool consume_on_get)
    : consume_on_get_(consume_on_get) {
    if (client) {
        ring_ = std::make_shared<GrpcEndpointRing>();
        ring_->nodes.push_back({.endpoint = "", .client = std::move(client)});
    }
}

GrpcResultChannel::GrpcResultChannel(std::shared_ptr<GrpcEndpointRing> ring, bool consume_on_get)
    : ring_(std::move(ring)), consume_on_get_(consume_on_get) {}

auto GrpcResultChannel::is_open() const noexcept -> bool {
    const std::lock_guard lock(mutex_);
    return ring_ && !ring_->nodes.empty();
}

auto GrpcResultChannel::put(std::uint64_t qid, Payload result_envelope) -> Result<void> {
    const std::lock_guard lock(mutex_);
    if (!ring_ || ring_->nodes.empty()) {
        return make_error<void>(MathError::distributed_error);
    }
    const ClientStatus st = run_with_failover(*ring_, [&](TaskQueueClient& client) -> ClientStatus {
        auto res = client.put_result(static_cast<sgee::task_queue::TaskId>(qid),
                                     ClientFencingToken{}, result_envelope);
        return res ? ClientStatus{.outcome = ClientOutcome::Ok} : res.error();
    });
    if (!st.ok()) {
        return make_error<void>(MathError::distributed_error);
    }
    return {};
}

auto GrpcResultChannel::get(std::uint64_t qid) const -> Result<Payload> {
    auto r = try_get(qid);
    if (!r) return make_error<Payload>(r.error());
    if (!*r) return make_error<Payload>(MathError::distributed_error);
    return std::move(**r);
}

auto GrpcResultChannel::try_get(std::uint64_t qid) const -> Result<std::optional<Payload>> {
    const std::lock_guard lock(mutex_);
    if (!ring_ || ring_->nodes.empty()) {
        return make_error<std::optional<Payload>>(MathError::distributed_error);
    }
    std::optional<Payload> out;
    const ClientStatus st = run_with_failover(*ring_, [&](TaskQueueClient& client) -> ClientStatus {
        auto res = client.get_result(static_cast<sgee::task_queue::TaskId>(qid), consume_on_get_);
        if (!res) {
            return res.error();
        }
        if (res->found) {
            out = std::move(res->bytes);
        }
        return ClientStatus{.outcome = ClientOutcome::Ok};
    });
    if (!st.ok()) {
        return make_error<std::optional<Payload>>(MathError::distributed_error);
    }
    return out;
}

auto sgee_grpc_distributed_executor(SgeeExecutorConfig cfg, SgeeGrpcExecutorOptions opts)
    -> Result<std::unique_ptr<Executor>> {
    auto endpoints_res = validate_grpc_executor_options(cfg, opts);
    if (!endpoints_res) {
        return make_error<std::unique_ptr<Executor>>(endpoints_res.error());
    }
    auto endpoints = std::move(*endpoints_res);
    const bool single_endpoint = (endpoints.size() == 1);
    const bool consume = single_endpoint;

    RunTransportFactory make_transport =
        [endpoints = std::move(endpoints), auth = opts.auth_token,
         deadline = opts.rpc_deadline_ms, tls = opts.tls, consume] -> Result<RunTransport> {
            auto ring_res = open_endpoint_ring(endpoints, auth, deadline, tls);
            if (!ring_res) {
                return make_error<RunTransport>(ring_res.error());
            }
            auto ring = std::move(*ring_res);
            auto port = std::make_unique<GrpcBrokerPort>(ring);
            auto chan = std::make_unique<GrpcResultChannel>(ring, consume);
            RunTransport tr;
            tr.owned_port = std::move(port);
            tr.port = *tr.owned_port;
            tr.owned_channel = std::move(chan);
            tr.channel = *tr.owned_channel;
            return tr;
        };
    return std::make_unique<SgeeDistributedExecutor>(std::move(cfg), std::move(make_transport));
}

}  // namespace nimblecas
