// 3-node SGEE Raft cluster cross-process integration test with mTLS and leader failover.
// @author Olumuyiwa Oluwasanmi
//
// End-to-end proof of M4 cluster capabilities:
// (a) Quorum forms: 3 sgee_queue_node processes form a Raft cluster and elect a stable leader over mTLS.
// (b) Diamond DAG across 3 nodes over mTLS produces bit-identical outputs to serial_executor.
// (c) Leader failover mid-run: deterministic constructed mid-run via a GATE op, leader is SIGKILL'd,
//     survivor node takes leadership with higher term, and the DAG completes bit-identically to serial_executor
//     with failover rotations verified.
// (d) mTLS negative leg: client presenting no certificate is rejected at transport level (distributed_error).

#include <arpa/inet.h>
#include <fcntl.h>
#include <netinet/in.h>
#include <signal.h>
#include <spawn.h>
#include <sys/socket.h>
#include <sys/wait.h>
#include <unistd.h>

#include <csignal>
#include <cstdlib>
#include <cstring>

import std;
import nimblecas.core;
import nimblecas.taskdag;
import nimblecas.taskdag_sgee;
import nimblecas.testing;

#include "taskdag_sgee_diamond_ops.h"

using nimblecas::BrokerPort;
using nimblecas::GrpcBrokerPort;
using nimblecas::GrpcResultChannel;
using nimblecas::MathError;
using nimblecas::Payload;
using nimblecas::Result;
using nimblecas::SgeeDistributedExecutor;
using nimblecas::SgeeExecutorConfig;
using nimblecas::SgeeGrpcExecutorOptions;
using nimblecas::SgeeGrpcTlsOptions;
using nimblecas::TaskGraph;
using nimblecas::TaskId;
using nimblecas::TaskRegistry;
using nimblecas::TaskRunResult;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
namespace ops = nimblecas::diamond_ops;

namespace {

[[nodiscard]] auto results_equal(const Result<Payload>& a, const Result<Payload>& b) -> bool {
    if (a.has_value() != b.has_value()) {
        return false;
    }
    return a.has_value() ? (*a == *b) : (a.error() == b.error());
}

// The socket calls take the generic address type; this is the one place it is produced.
[[nodiscard]] auto generic_address(sockaddr_in6& addr) -> sockaddr& {
    return reinterpret_cast<sockaddr&>(addr);
}

[[nodiscard]] auto pick_free_ports(std::size_t n) -> std::vector<int> {
    std::vector<int> fds;
    std::vector<int> ports;
    for (std::size_t i = 0; i < n; ++i) {
        const int fd = ::socket(AF_INET6, SOCK_STREAM, 0);
        if (fd < 0) {
            break;
        }
        int on = 1;
        ::setsockopt(fd, SOL_SOCKET, SO_REUSEADDR, &on, sizeof(on));
        sockaddr_in6 addr{};
        addr.sin6_family = AF_INET6;
        addr.sin6_addr = in6addr_loopback;
        addr.sin6_port = 0;
        if (::bind(fd, &generic_address(addr), sizeof(addr)) != 0) {
            ::close(fd);
            break;
        }
        socklen_t len = sizeof(addr);
        if (::getsockname(fd, &generic_address(addr), &len) != 0) {
            ::close(fd);
            break;
        }
        ports.push_back(ntohs(addr.sin6_port));
        fds.push_back(fd);
    }
    for (const int fd : fds) {
        ::close(fd);
    }
    return ports;
}

[[nodiscard]] auto http_get(int port, std::string_view path) -> std::string {
    const int fd = ::socket(AF_INET6, SOCK_STREAM, 0);
    if (fd < 0) {
        return {};
    }
    sockaddr_in6 addr{};
    addr.sin6_family = AF_INET6;
    addr.sin6_addr = in6addr_loopback;
    addr.sin6_port = htons(static_cast<std::uint16_t>(port));
    if (::connect(fd, &generic_address(addr), sizeof(addr)) != 0) {
        ::close(fd);
        return {};
    }
    const std::string req =
        std::format("GET {} HTTP/1.0\r\nHost: localhost\r\nConnection: close\r\n\r\n", path);
    if (::write(fd, req.data(), req.size()) < 0) {
        ::close(fd);
        return {};
    }
    std::string resp;
    std::array<char, 4096> buf{};
    for (;;) {
        const auto got = ::read(fd, buf.data(), buf.size());
        if (got <= 0) {
            break;
        }
        resp.append(buf.data(), static_cast<std::size_t>(got));
    }
    ::close(fd);
    return resp;
}

struct NodeStatus {
    bool ok{false};
    bool is_leader{false};
    std::uint64_t current_term{0};
};

[[nodiscard]] auto get_node_status(int health_port) -> NodeStatus {
    const auto body = http_get(health_port, "/statusz");
    if (body.empty()) {
        return NodeStatus{.ok = false};
    }
    NodeStatus st{.ok = true};
    st.is_leader = (body.find("\"is_leader\": true") != std::string::npos);
    const auto term_pos = body.find("\"current_term\":");
    if (term_pos != std::string::npos) {
        const auto val_start = body.find_first_of("0123456789", term_pos + 15);
        if (val_start != std::string::npos) {
            const auto val_end = body.find_first_not_of("0123456789", val_start);
            const auto term_str = body.substr(
                val_start, val_end == std::string::npos ? std::string::npos : val_end - val_start);
            (void)nimblecas::parse_number(term_str, st.current_term, 10);
        }
    }
    return st;
}

struct LeaderInfo {
    int node_index{-1};
    std::uint64_t term{0};
    int health_port{0};
};

[[nodiscard]] auto poll_leader(const std::vector<int>& health_ports,
                               const std::vector<pid_t>& pids) -> std::pair<int, LeaderInfo> {
    int count = 0;
    LeaderInfo info;
    for (std::size_t i = 0; i < health_ports.size(); ++i) {
        if (pids[i] <= 0) {
            continue;
        }
        auto st = get_node_status(health_ports[i]);
        if (st.ok && st.is_leader) {
            count++;
            info.node_index = static_cast<int>(i);
            info.term = st.current_term;
            info.health_port = health_ports[i];
        }
    }
    return {count, info};
}

[[nodiscard]] auto await_stable_leader(const std::vector<int>& health_ports,
                                       const std::vector<pid_t>& pids,
                                       std::chrono::milliseconds budget) -> std::optional<LeaderInfo> {
    const auto deadline = std::chrono::steady_clock::now() + budget;
    while (std::chrono::steady_clock::now() < deadline) {
        auto [count, info] = poll_leader(health_ports, pids);
        if (count == 1) {
            return info;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
    }
    return std::nullopt;
}

struct SpawnEnv {
    std::vector<std::string> storage;
    std::vector<char*> ptrs;
};

[[nodiscard]] auto make_env(const std::vector<std::string>& overrides) -> SpawnEnv {
    SpawnEnv env;
    // Linux only: the file holds the environment this process started with, NUL-separated.
    std::ifstream current("/proc/self/environ", std::ios::binary);
    for (std::string entry; std::getline(current, entry, '\0');) {
        if (entry.starts_with("SGEE_") || entry.starts_with("PORT=")) {
            continue;
        }
        env.storage.push_back(entry);
    }
    for (const auto& o : overrides) {
        env.storage.push_back(o);
    }
    env.ptrs.resize(env.storage.size() + 1);  // the last entry stays null
    std::ranges::transform(env.storage, env.ptrs.begin(), [](std::string& s) { return s.data(); });
    return env;
}

[[nodiscard]] auto spawn_logged(const std::string& path, const std::vector<std::string>& argv,
                                SpawnEnv& env, const std::string& log_path) -> pid_t {
    std::vector<std::string> args_storage{path};
    args_storage.insert(args_storage.end(), argv.begin(), argv.end());
    std::vector<char*> args(args_storage.size() + 1);  // the last entry stays null
    std::ranges::transform(args_storage, args.begin(), [](std::string& s) { return s.data(); });

    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    posix_spawn_file_actions_addopen(&fa, 1, log_path.c_str(),
                                     O_WRONLY | O_CREAT | O_TRUNC, 0644);
    posix_spawn_file_actions_adddup2(&fa, 1, 2);

    pid_t pid = -1;
    const int rc = ::posix_spawn(&pid, path.c_str(), &fa, nullptr, args.data(), env.ptrs.data());
    posix_spawn_file_actions_destroy(&fa);
    return (rc == 0) ? pid : -1;
}

auto stop_process(pid_t pid, std::chrono::milliseconds grace = std::chrono::seconds(10)) -> int {
    if (pid <= 0) {
        return -1;
    }
    ::kill(pid, SIGTERM);
    const auto deadline = std::chrono::steady_clock::now() + grace;
    int status = 0;
    for (;;) {
        const pid_t r = ::waitpid(pid, &status, WNOHANG);
        if (r == pid) {
            return status;
        }
        if (std::chrono::steady_clock::now() >= deadline) {
            ::kill(pid, SIGKILL);
            ::waitpid(pid, &status, 0);
            return status;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }
}

[[nodiscard]] auto read_file(const std::string& path) -> std::string {
    std::ifstream f(path, std::ios::binary);
    if (!f) {
        return {};
    }
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

struct Certs {
    std::filesystem::path dir;
    std::string ca_crt;
    std::string ca_key;
    std::string node_crt;
    std::string node_key;
    std::string client_crt;
    std::string client_key;
};

[[nodiscard]] auto generate_test_certs(const std::filesystem::path& dir,
                                       const std::string& script_path) -> std::optional<Certs> {
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);

    std::string cmd = std::format("bash \"{}\" \"{}\"", script_path, dir.string());
    const int rc = std::system(cmd.c_str());
    if (rc != 0) {
        return std::nullopt;
    }

    Certs certs;
    certs.dir = dir;
    certs.ca_crt = (dir / "ca.crt").string();
    certs.ca_key = (dir / "ca.key").string();
    certs.node_crt = (dir / "node.crt").string();
    certs.node_key = (dir / "node.key").string();
    certs.client_crt = (dir / "client.crt").string();
    certs.client_key = (dir / "client.key").string();

    if (!std::filesystem::exists(certs.ca_crt) ||
        !std::filesystem::exists(certs.node_crt) ||
        !std::filesystem::exists(certs.node_key) ||
        !std::filesystem::exists(certs.client_crt) ||
        !std::filesystem::exists(certs.client_key)) {
        return std::nullopt;
    }
    return certs;
}

struct ClusterNode {
    pid_t pid{-1};
    int cport{0};
    int qport{0};
    int hport{0};
    std::filesystem::path data_dir;
};

struct Cluster3Node {
    std::string node_path;
    std::string worker_path;
    std::filesystem::path base_dir;
    std::vector<ClusterNode> nodes;
    std::vector<pid_t> workers;

    ~Cluster3Node() {
        for (auto it = workers.rbegin(); it != workers.rend(); ++it) {
            stop_process(*it);
        }
        for (auto& n : nodes) {
            stop_process(n.pid);
        }
        std::error_code ec;
        std::filesystem::remove_all(base_dir, ec);
    }

    [[nodiscard]] auto endpoint(std::size_t i) const -> std::string {
        return std::format("[::1]:{}", nodes[i].qport);
    }

    [[nodiscard]] auto endpoints() const -> std::vector<std::string> {
        std::vector<std::string> eps;
        for (const auto& n : nodes) {
            eps.push_back(std::format("[::1]:{}", n.qport));
        }
        return eps;
    }

    [[nodiscard]] auto hports() const -> std::vector<int> {
        std::vector<int> hp;
        for (const auto& n : nodes) {
            hp.push_back(n.hport);
        }
        return hp;
    }

    [[nodiscard]] auto pids() const -> std::vector<pid_t> {
        std::vector<pid_t> p;
        for (const auto& n : nodes) {
            p.push_back(n.pid);
        }
        return p;
    }

    [[nodiscard]] auto node_log(std::size_t i) const -> std::string {
        return (nodes[i].data_dir / "node.log").string();
    }

    [[nodiscard]] auto worker_log(std::size_t i) const -> std::string {
        return (base_dir / std::format("worker{}.log", i + 1)).string();
    }
};

// Gated diamond DAG for deterministic mid-run leader failover testing.
struct GatedDiamondIds {
    TaskId a{}, gate{}, b{}, c{}, d{}, probe{};
};

inline auto register_gated_diamond_ops(TaskRegistry& reg, const std::filesystem::path& gate_file) -> void {
    ops::register_diamond_ops(reg);
    (void)reg.register_op("test.gate/v1", [gate_file](std::span<const Payload> ps) -> Result<Payload> {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
        while (!std::filesystem::exists(gate_file)) {
            if (std::chrono::steady_clock::now() >= deadline) {
                return nimblecas::make_error<Payload>(MathError::distributed_error);
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
        return ps.empty() ? ops::encode_i64(7) : Payload(ps[0]);
    });
}

[[nodiscard]] inline auto build_gated_diamond(TaskRegistry& reg, TaskGraph& g,
                                              const std::filesystem::path& gate_file) -> GatedDiamondIds {
    register_gated_diamond_ops(reg, gate_file);
    GatedDiamondIds ids;
    ids.a = g.add_named_task(reg, "test.const7/v1").value();
    ids.gate = g.add_named_task(reg, "test.gate/v1", std::vector<TaskId>{ids.a}).value();
    ids.b = g.add_named_task(reg, "test.mul2/v1", std::vector<TaskId>{ids.gate}).value();
    ids.c = g.add_named_task(reg, "test.add3/v1", std::vector<TaskId>{ids.gate}).value();
    ids.d = g.add_named_task(reg, "test.add/v1", std::vector<TaskId>{ids.b, ids.c}).value();
    ids.probe = g.add_named_task(reg, "test.probe/v1", std::vector<TaskId>{ids.b, ids.c}).value();
    return ids;
}

}  // namespace


inline auto dump_wal_file(const std::filesystem::path& path) -> void {
    std::ifstream f(path, std::ios::binary);
    if (!f) {
        std::println("  WAL {} NOT FOUND", path.string());
        return;
    }
    std::vector<std::uint8_t> data((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    std::println("  WAL {} ({} bytes):", path.string(), data.size());
    if (data.size() < 48) return;
    std::size_t off = 48;
    int idx = 1;
    while (off + 29 <= data.size()) {
        std::uint64_t lsn = 0, eid = 0, ts = 0;
        std::uint32_t plen = 0;
        std::uint8_t ptype = 0;
        std::memcpy(&lsn, &data[off], 8);
        std::memcpy(&eid, &data[off+8], 8);
        std::memcpy(&ts, &data[off+16], 8);
        std::memcpy(&plen, &data[off+24], 4);
        std::memcpy(&ptype, &data[off+28], 1);
        if (off + 29 + plen + 4 > data.size()) break;
        const std::size_t p_off = off + 29;
        if (ptype == 2 && plen >= 21) {
            std::uint64_t r_idx = 0, r_term = 0;
            std::uint8_t r_type = 0;
            std::uint32_t r_cmd_len = 0;
            std::memcpy(&r_idx, &data[p_off], 8);
            std::memcpy(&r_term, &data[p_off+8], 8);
            std::memcpy(&r_type, &data[p_off+16], 1);
            std::memcpy(&r_cmd_len, &data[p_off+17], 4);
            int tag = (plen >= 22) ? static_cast<int>(data[p_off+21]) : -1;
            const std::string_view tag_name = (tag == 1) ? "Enqueue" : (tag == 2) ? "Lease" : (tag == 3) ? "Complete" : (tag == 4) ? "Fail" : (tag == 5) ? "Heartbeat" : (tag == 6) ? "Sweep" : "Unknown";
            std::println("    [Entry {}] LSN={} Raft(idx={}, term={}, tag={}({}), cmd_len={})", idx, lsn, r_idx, r_term, tag_name, tag, r_cmd_len);
        } else {
            std::println("    [Entry {}] LSN={} eid={} type={} plen={}", idx, lsn, eid, ptype, plen);
        }
        off += 29 + plen + 4;
        idx++;
    }
}

auto main() -> int {
    const auto node_env = nimblecas::environment_variable("NIMBLECAS_SGEE_QUEUE_NODE");
    if (!node_env || node_env->empty()) {
        std::println("SKIP: set NIMBLECAS_SGEE_QUEUE_NODE to a built sgee_queue_node to run this test");
        return 77;
    }
    const std::string node_path = *node_env;
    const auto worker_env = nimblecas::environment_variable("NIMBLECAS_SGEE_GRPC_WORKER");
    if (!worker_env || worker_env->empty()) {
        std::println("SKIP: set NIMBLECAS_SGEE_GRPC_WORKER to the built worker binary");
        return 77;
    }
    const std::string worker_path = *worker_env;
    if (!std::filesystem::exists(node_path) || !std::filesystem::exists(worker_path)) {
        std::println("SKIP: node ({}) or worker ({}) binary does not exist", node_path, worker_path);
        return 77;
    }

    const auto cert_script_env = nimblecas::environment_variable("NIMBLECAS_GEN_TEST_CERTS_SH");
    std::string cert_script_path = (cert_script_env && !cert_script_env->empty())
                                       ? std::string(*cert_script_env)
                                       : "tests/gen_test_certs.sh";
    if (!std::filesystem::exists(cert_script_path)) {
        if (std::filesystem::exists("../tests/gen_test_certs.sh")) {
            cert_script_path = "../tests/gen_test_certs.sh";
        } else {
            std::println("SKIP: gen_test_certs.sh script not found at {}", cert_script_path);
            return 77;
        }
    }

    // Verify openssl availability by generating throwaway test certs
    const auto probe_dir = std::filesystem::temp_directory_path() /
                           std::format("nc-cluster-probe-{}", static_cast<long>(::getpid()));
    const auto probe_certs = generate_test_certs(probe_dir, cert_script_path);
    std::error_code ec;
    std::filesystem::remove_all(probe_dir, ec);
    if (!probe_certs) {
        std::println("SKIP: openssl not available or certificate generation failed");
        return 77;
    }

    return TestSuite("taskdag_sgee_grpc_cluster")
        .test("3_node_quorum_forms_elects_stable_leader_and_term_over_mtls",
              [&](TestContext& t) {
                  // --- (a) QUORUM FORMS --------------------------------------------------------
                  const auto ports = pick_free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  Cluster3Node cluster;
                  cluster.node_path = node_path;
                  cluster.worker_path = worker_path;
                  cluster.base_dir =
                      std::filesystem::temp_directory_path() /
                      std::format("nc-cluster-quorum-{}", static_cast<long>(::getpid()));
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const auto certs_opt = generate_test_certs(cluster.base_dir / "certs", cert_script_path);
                  t.expect(certs_opt.has_value(), "test certificates generated");
                  if (!certs_opt) {
                      return;
                  }
                  const auto& certs = *certs_opt;

                  for (std::size_t i = 0; i < 3; ++i) {
                      ClusterNode n;
                      n.cport = ports[i * 3 + 0];
                      n.qport = ports[i * 3 + 1];
                      n.hport = ports[i * 3 + 2];
                      n.data_dir = cluster.base_dir / std::format("node{}", i);
                      std::filesystem::create_directories(n.data_dir, ec);
                      cluster.nodes.push_back(std::move(n));
                  }

                  const std::string peers = std::format(
                      "1=[::1]:{},2=[::1]:{},3=[::1]:{}",
                      cluster.nodes[0].cport, cluster.nodes[1].cport, cluster.nodes[2].cport);

                  for (std::size_t i = 0; i < 3; ++i) {
                      auto env_vars = make_env({
                          std::format("SGEE_NODE_ID={}", i + 1),
                          std::format("SGEE_PEERS={}", peers),
                          std::format("SGEE_CONSENSUS_PORT={}", cluster.nodes[i].cport),
                          std::format("SGEE_QUEUE_PORT={}", cluster.nodes[i].qport),
                          std::format("SGEE_DATA_DIR={}", cluster.nodes[i].data_dir.string()),
                          "SGEE_SNAPSHOT_RETENTION_MS=3600000",
                          "SGEE_ELECTION_TIMEOUT_MS=500",
                          "SGEE_HEARTBEAT_MS=150",
                          "SGEE_FORCE_BLOCKING_IO=1",
                          std::format("PORT={}", cluster.nodes[i].hport),
                          std::format("SGEE_TLS_CA_CERT={}", certs.ca_crt),
                          std::format("SGEE_TLS_CERT={}", certs.node_crt),
                          std::format("SGEE_TLS_KEY={}", certs.node_key),
                      });
                      cluster.nodes[i].pid =
                          spawn_logged(node_path, {}, env_vars, cluster.node_log(i));
                      t.expect(cluster.nodes[i].pid > 0, std::format("node {} spawned", i + 1));
                      if (cluster.nodes[i].pid <= 0) {
                          return;
                      }
                  }

                  // Poll all 3 /statusz until exactly one reports is_leader
                  const auto leader1_opt =
                      await_stable_leader(cluster.hports(), cluster.pids(), std::chrono::seconds(20));
                  t.expect(leader1_opt.has_value(), "cluster elected a leader within 20s");
                  if (!leader1_opt) {
                      for (std::size_t i = 0; i < 3; ++i) {
                          std::println("--- node{} log ---\n{}", i, read_file(cluster.node_log(i)));
                      }
                      return;
                  }
                  const auto leader1 = *leader1_opt;
                  t.expect(leader1.term > 0, "initial leader term > 0");

                  // Anti-vacuous requirement: take TWO readings ~500ms apart and require SAME leader AND SAME term
                  std::this_thread::sleep_for(std::chrono::milliseconds(500));

                  const auto [count2, leader2] = poll_leader(cluster.hports(), cluster.pids());
                  t.expect(count2 == 1, "exactly one leader on second reading (count == 1)");
                  t.expect(leader2.node_index == leader1.node_index, "same leader retained after 500ms");
                  t.expect(leader2.term == leader1.term, "same term retained after 500ms (stable cluster)");

                  // Clean-teardown
                  for (std::size_t i = 0; i < cluster.nodes.size(); ++i) {
                      const int st = stop_process(cluster.nodes[i].pid);
                      cluster.nodes[i].pid = -1;
                      t.expect(st >= 0 && WIFEXITED(st) && WEXITSTATUS(st) == 0,
                               std::format("node {} exited cleanly (status 0)", i + 1));
                  }
              })
        .test("diamond_dag_across_3_nodes_over_mtls_bit_identical_to_serial",
              [&](TestContext& t) {
                  // --- (b) DIAMOND ACROSS 3 NODES OVER mTLS ------------------------------------
                  // Reference serial_executor run over the diamond
                  TaskRegistry ref_reg;
                  TaskGraph ref_g;
                  const auto ids = ops::build_diamond(ref_reg, ref_g);
                  const auto ser = nimblecas::serial_executor();
                  const auto ser_res = ser->run(ref_g).value();

                  const auto ports = pick_free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  Cluster3Node cluster;
                  cluster.node_path = node_path;
                  cluster.worker_path = worker_path;
                  cluster.base_dir =
                      std::filesystem::temp_directory_path() /
                      std::format("nc-cluster-diamond-{}", static_cast<long>(::getpid()));
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const auto certs_opt = generate_test_certs(cluster.base_dir / "certs", cert_script_path);
                  t.expect(certs_opt.has_value(), "test certificates generated");
                  if (!certs_opt) {
                      return;
                  }
                  const auto& certs = *certs_opt;

                  for (std::size_t i = 0; i < 3; ++i) {
                      ClusterNode n;
                      n.cport = ports[i * 3 + 0];
                      n.qport = ports[i * 3 + 1];
                      n.hport = ports[i * 3 + 2];
                      n.data_dir = cluster.base_dir / std::format("node{}", i);
                      std::filesystem::create_directories(n.data_dir, ec);
                      cluster.nodes.push_back(std::move(n));
                  }

                  const std::string peers = std::format(
                      "1=[::1]:{},2=[::1]:{},3=[::1]:{}",
                      cluster.nodes[0].cport, cluster.nodes[1].cport, cluster.nodes[2].cport);

                  for (std::size_t i = 0; i < 3; ++i) {
                      auto env_vars = make_env({
                          std::format("SGEE_NODE_ID={}", i + 1),
                          std::format("SGEE_PEERS={}", peers),
                          std::format("SGEE_CONSENSUS_PORT={}", cluster.nodes[i].cport),
                          std::format("SGEE_QUEUE_PORT={}", cluster.nodes[i].qport),
                          std::format("SGEE_DATA_DIR={}", cluster.nodes[i].data_dir.string()),
                          "SGEE_SNAPSHOT_RETENTION_MS=3600000",
                          "SGEE_ELECTION_TIMEOUT_MS=500",
                          "SGEE_HEARTBEAT_MS=150",
                          "SGEE_FORCE_BLOCKING_IO=1",
                          std::format("PORT={}", cluster.nodes[i].hport),
                          std::format("SGEE_TLS_CA_CERT={}", certs.ca_crt),
                          std::format("SGEE_TLS_CERT={}", certs.node_crt),
                          std::format("SGEE_TLS_KEY={}", certs.node_key),
                      });
                      cluster.nodes[i].pid =
                          spawn_logged(node_path, {}, env_vars, cluster.node_log(i));
                      t.expect(cluster.nodes[i].pid > 0, std::format("node {} spawned", i + 1));
                      if (cluster.nodes[i].pid <= 0) {
                          return;
                      }
                  }

                  const auto leader_opt =
                      await_stable_leader(cluster.hports(), cluster.pids(), std::chrono::seconds(20));
                  t.expect(leader_opt.has_value(), "cluster elected leader within 20s");
                  if (!leader_opt) {
                      return;
                  }

                  // Spawn 2 external worker processes with all 3 endpoints + mTLS
                  const auto eps = cluster.endpoints();
                  std::vector<std::string> worker1_args = {
                      "--endpoint", eps[0], "--endpoint", eps[1], "--endpoint", eps[2],
                      "--worker-id", "1",
                      "--ca-cert", certs.ca_crt,
                      "--cert", certs.client_crt,
                      "--key", certs.client_key,
                  };
                  std::vector<std::string> worker2_args = {
                      "--endpoint", eps[0], "--endpoint", eps[1], "--endpoint", eps[2],
                      "--worker-id", "2",
                      "--ca-cert", certs.ca_crt,
                      "--cert", certs.client_crt,
                      "--key", certs.client_key,
                  };
                  auto w_env1 = make_env({});
                  auto w_env2 = make_env({});
                  cluster.workers.push_back(
                      spawn_logged(worker_path, worker1_args, w_env1, cluster.worker_log(0)));
                  cluster.workers.push_back(
                      spawn_logged(worker_path, worker2_args, w_env2, cluster.worker_log(1)));
                  t.expect(cluster.workers[0] > 0 && cluster.workers[1] > 0, "two workers spawned");

                  // Coordinator configuration with mTLS and 3 endpoints
                  TaskRegistry reg;
                  TaskGraph g;
                  const auto gids = ops::build_diamond(reg, g);
                  SgeeExecutorConfig cfg;
                  cfg.with_registry(reg)
                      .with_num_workers(0)
                      .with_poll_interval_ms(3)
                      .with_max_attempts(3)
                      .with_visibility_timeout_ms(30'000)
                      .with_run_deadline_ms(30'000);

                  SgeeGrpcTlsOptions tls{
                      .ca_cert_path = certs.ca_crt,
                      .cert_path = certs.client_crt,
                      .key_path = certs.client_key,
                  };
                  SgeeGrpcExecutorOptions opts{
                      .endpoints = eps,
                      .tls = tls,
                  };

                  auto exec_res = nimblecas::sgee_grpc_distributed_executor(cfg, opts);
                  t.expect(exec_res.has_value(), "gRPC distributed executor factory succeeds");
                  if (!exec_res.has_value()) {
                      return;
                  }

                  const auto dist = (*exec_res)->run(g);
                  t.expect(dist.has_value(), "distributed run completes without transport abort");
                  if (!dist.has_value()) {
                      for (std::size_t i = 0; i < 3; ++i) {
                          std::println("--- node{} log ---\n{}", i, read_file(cluster.node_log(i)));
                      }
                      std::println("--- worker1 log ---\n{}", read_file(cluster.worker_log(0)));
                      std::println("--- worker2 log ---\n{}", read_file(cluster.worker_log(1)));
                      return;
                  }
                  const auto& dist_res = *dist;

                  // Bit-identical assertion
                  t.expect(dist_res.outputs.size() == ser_res.outputs.size(), "outputs size match");
                  bool bit_identical = (dist_res.outputs.size() == ser_res.outputs.size());
                  for (std::size_t i = 0; bit_identical && i < dist_res.outputs.size(); ++i) {
                      bit_identical = results_equal(dist_res.outputs[i], ser_res.outputs[i]);
                  }
                  t.expect(bit_identical,
                           "THE ACCEPTANCE TEST: 3-node mTLS outputs are BIT-IDENTICAL to serial");

                  t.expect(dist_res.outputs[gids.a.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[gids.a.value].value()) == 7,
                           "A == 7");
                  t.expect(dist_res.outputs[gids.b.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[gids.b.value].value()) == 14,
                           "B == 14");
                  t.expect(dist_res.outputs[gids.c.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[gids.c.value].value()) == 10,
                           "C == 10");
                  t.expect(dist_res.outputs[gids.d.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[gids.d.value].value()) == 24,
                           "D == 24");
                  t.expect(dist_res.outputs[gids.probe.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[gids.probe.value].value()) == 14010,
                           "probe == 14010");
                  t.expect(dist_res.executed == 5, "all five diamond tasks were executed");

                  // Clean teardown
                  for (auto& w : cluster.workers) {
                      const int st = stop_process(w);
                      w = -1;
                      t.expect(st >= 0 && WIFEXITED(st) && WEXITSTATUS(st) == 0,
                               "worker exited cleanly (status 0)");
                  }
                  for (std::size_t i = 0; i < cluster.nodes.size(); ++i) {
                      const int st = stop_process(cluster.nodes[i].pid);
                      cluster.nodes[i].pid = -1;
                      t.expect(st >= 0 && WIFEXITED(st) && WEXITSTATUS(st) == 0,
                               std::format("node {} exited cleanly (status 0)", i + 1));
                  }
                  (void)ids;
              })
        .test("leader_failover_mid_run_retains_bit_identity_and_recovers_across_nodes",
              [&](TestContext& t) {
                  // --- (c) LEADER FAILOVER MID-RUN ---------------------------------------------
                  const auto ports = pick_free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  Cluster3Node cluster;
                  cluster.node_path = node_path;
                  cluster.worker_path = worker_path;
                  cluster.base_dir =
                      std::filesystem::temp_directory_path() /
                      std::format("nc-cluster-failover-{}", static_cast<long>(::getpid()));
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const auto gate_path = cluster.base_dir / "gate.lock";
                  const auto ref_gate_path = cluster.base_dir / "ref_gate.lock";

                  // Reference run with gate file open
                  {
                      std::ofstream f(ref_gate_path);
                      f << "open\n";
                  }
                  TaskRegistry ref_reg;
                  TaskGraph ref_g;
                  const auto ref_ids = build_gated_diamond(ref_reg, ref_g, ref_gate_path);
                  const auto ser = nimblecas::serial_executor();
                  const auto ser_res = ser->run(ref_g).value();
                  t.expect(ser_res.executed == 6, "serial reference executed 6 tasks");

                  // Ensure run gate is locked
                  std::filesystem::remove(gate_path, ec);

                  const auto certs_opt = generate_test_certs(cluster.base_dir / "certs", cert_script_path);
                  t.expect(certs_opt.has_value(), "test certificates generated");
                  if (!certs_opt) {
                      return;
                  }
                  const auto& certs = *certs_opt;

                  for (std::size_t i = 0; i < 3; ++i) {
                      ClusterNode n;
                      n.cport = ports[i * 3 + 0];
                      n.qport = ports[i * 3 + 1];
                      n.hport = ports[i * 3 + 2];
                      n.data_dir = cluster.base_dir / std::format("node{}", i);
                      std::filesystem::create_directories(n.data_dir, ec);
                      cluster.nodes.push_back(std::move(n));
                  }

                  const std::string peers = std::format(
                      "1=[::1]:{},2=[::1]:{},3=[::1]:{}",
                      cluster.nodes[0].cport, cluster.nodes[1].cport, cluster.nodes[2].cport);

                  for (std::size_t i = 0; i < 3; ++i) {
                      auto env_vars = make_env({
                          std::format("SGEE_NODE_ID={}", i + 1),
                          std::format("SGEE_PEERS={}", peers),
                          std::format("SGEE_CONSENSUS_PORT={}", cluster.nodes[i].cport),
                          std::format("SGEE_QUEUE_PORT={}", cluster.nodes[i].qport),
                          std::format("SGEE_DATA_DIR={}", cluster.nodes[i].data_dir.string()),
                          "SGEE_SNAPSHOT_RETENTION_MS=3600000",
                          "SGEE_ELECTION_TIMEOUT_MS=80",
                          "SGEE_HEARTBEAT_MS=25",
                          "SGEE_FORCE_BLOCKING_IO=1",
                          std::format("PORT={}", cluster.nodes[i].hport),
                          std::format("SGEE_TLS_CA_CERT={}", certs.ca_crt),
                          std::format("SGEE_TLS_CERT={}", certs.node_crt),
                          std::format("SGEE_TLS_KEY={}", certs.node_key),
                      });
                      cluster.nodes[i].pid =
                          spawn_logged(node_path, {}, env_vars, cluster.node_log(i));
                      t.expect(cluster.nodes[i].pid > 0, std::format("node {} spawned", i + 1));
                      if (cluster.nodes[i].pid <= 0) {
                          return;
                      }
                  }

                  const auto initial_leader_opt =
                      await_stable_leader(cluster.hports(), cluster.pids(), std::chrono::seconds(20));
                  t.expect(initial_leader_opt.has_value(), "cluster formed and elected initial leader");
                  if (!initial_leader_opt) {
                      return;
                  }

                  const auto eps = cluster.endpoints();
                  std::filesystem::path gate_entered_path = cluster.base_dir / "gate_entered.lock";
                  // Spawn 2 workers with short lease timeout (3000ms) and gate file registration
                  std::vector<std::string> worker1_args = {
                      "--endpoint", eps[0], "--endpoint", eps[1], "--endpoint", eps[2],
                      "--worker-id", "1",
                      "--lease-timeout-ms", "1000",
                      "--ca-cert", certs.ca_crt,
                      "--cert", certs.client_crt,
                      "--key", certs.client_key,
                      "--gate-file", gate_path.string(),
                      "--gate-entered-file", gate_entered_path.string(),
                  };
                  auto w_env1 = make_env({});
                  cluster.workers.push_back(
                       spawn_logged(worker_path, worker1_args, w_env1, cluster.worker_log(0)));
                  t.expect(cluster.workers[0] > 0, "worker spawned");

                  TaskRegistry reg;
                  TaskGraph g;
                  const auto ids = build_gated_diamond(reg, g, gate_path);

                  SgeeExecutorConfig cfg;
                  cfg.with_registry(reg)
                      .with_num_workers(0)
                      .with_poll_interval_ms(10)
                      .with_max_attempts(5)
                      .with_visibility_timeout_ms(1'000)
                      .with_run_deadline_ms(120'000)
                      .with_max_result_recoveries(5);

                  SgeeGrpcTlsOptions tls{
                      .ca_cert_path = certs.ca_crt,
                      .cert_path = certs.client_crt,
                      .key_path = certs.client_key,
                  };

                  auto port_res = GrpcBrokerPort::connect(eps, /*auth_token=*/"", /*rpc_deadline_ms=*/0, tls);
                  t.expect(port_res.has_value(), "connected GrpcBrokerPort with Raft ring");
                  if (!port_res.has_value()) {
                      return;
                  }
                  auto port = std::move(*port_res);
                  auto channel = std::make_unique<GrpcResultChannel>(port->ring(), /*consume_on_get=*/false);

                  SgeeDistributedExecutor exec(cfg, *port, *channel);

                  // Sequence: start run() on a thread -> wait until worker enters gate op ->
                  // snapshot client rotations -> identify leader via /statusz -> SIGKILL it ->
                  // wait for survivor to report is_leader with HIGHER term -> create gate file -> join ->
                  // assert client failover rotations strictly increased.
                  Result<TaskRunResult> dist_result;
                  std::thread runner([&]() {
                      dist_result = exec.run(g);
                  });

                  // Wait until worker is actively executing the gate task
                  bool gate_leased = false;
                  const auto lease_deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
                  while (std::chrono::steady_clock::now() < lease_deadline) {
                      if (std::filesystem::exists(gate_entered_path)) {
                          gate_leased = true;
                          break;
                      }
                      std::this_thread::sleep_for(std::chrono::milliseconds(10));
                  }
                  t.expect(gate_leased, "gate task was leased by a worker mid-run");
                  if (!gate_leased) {
                      std::ofstream f(gate_path);
                      f << "release\n";
                      runner.join();
                      return;
                  }

                  // Identify the leader
                  auto [curr_count, curr_leader] = poll_leader(cluster.hports(), cluster.pids());
                  t.expect(curr_count == 1, "exactly one leader identified before kill");
                  const int victim_idx = curr_leader.node_index;
                  const std::uint64_t victim_term = curr_leader.term;
                  t.expect(victim_idx >= 0 && victim_idx < 3, "victim index is valid");
                  if (curr_count != 1 || victim_idx < 0 || victim_idx >= 3) {
                      std::ofstream f(gate_path);
                      f << "release\n";
                      runner.join();
                      return;
                  }

                  // Snapshot client failover rotations immediately before killing the leader
                  const auto rotations_before = port->failover_rotations();

                  // SIGKILL the leader
                  const pid_t victim_pid = cluster.nodes[victim_idx].pid;
                  t.expect(victim_pid > 0, "victim node pid is valid");
                  if (victim_pid <= 0) {
                      std::ofstream f(gate_path);
                      f << "release\n";
                      runner.join();
                      return;
                  }
                  ::kill(victim_pid, SIGKILL);
                  int kill_st = 0;
                  ::waitpid(victim_pid, &kill_st, 0);
                  cluster.nodes[victim_idx].pid = -1;

                  // Wait for a survivor to report is_leader with a HIGHER term
                  bool new_leader_elected = false;
                  LeaderInfo new_leader{};
                  const auto election_deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
                  while (std::chrono::steady_clock::now() < election_deadline) {
                      auto [count, info] = poll_leader(cluster.hports(), cluster.pids());
                      if (count == 1 && info.node_index != victim_idx && info.term > victim_term) {
                          new_leader_elected = true;
                          new_leader = info;
                          break;
                      }
                      std::this_thread::sleep_for(std::chrono::milliseconds(50));
                  }
                  t.expect(new_leader_elected, "survivor elected leader with higher term after kill");
                  t.expect(new_leader.node_index != victim_idx, "new leader is a survivor (id != killed)");
                  t.expect(new_leader.term > victim_term, "new leader term > killed leader term");
                  if (!new_leader_elected) {
                      std::ofstream f(gate_path);
                      f << "release\n";
                      runner.join();
                      return;
                  }

                  // Release the gate
                  {
                      std::ofstream f(gate_path);
                      f << "release\n";
                  }

                  runner.join();
                  const auto& dist = dist_result;
                  t.expect(dist.has_value(), "distributed run completed successfully after failover");
                  if (!dist.has_value()) {
                      std::println("FAILOVER DIST ERROR: {}", static_cast<int>(dist.error()));
                      for (std::size_t i = 0; i < 3; ++i) {
                          std::println("--- node{} log ---\n{}", i, read_file(cluster.node_log(i)));
                          dump_wal_file(cluster.nodes[i].data_dir / "raft.wal");
                          dump_wal_file(cluster.nodes[i].data_dir / "broker.wal");
                      }
                      std::println("--- worker1 log ---\n{}", read_file(cluster.worker_log(0)));
                      std::println("--- worker2 log ---\n{}", read_file(cluster.worker_log(1)));
                      return;
                  }
                  const auto& dist_res = *dist;

                  // Assertions
                  t.expect(dist_res.outputs.size() == ser_res.outputs.size(), "outputs size match");
                  bool bit_identical = (dist_res.outputs.size() == ser_res.outputs.size());
                  for (std::size_t i = 0; bit_identical && i < dist_res.outputs.size(); ++i) {
                      bit_identical = results_equal(dist_res.outputs[i], ser_res.outputs[i]);
                  }
                  t.expect(bit_identical,
                           "THE ACCEPTANCE TEST: failover outputs are BIT-IDENTICAL to serial");

                  t.expect(dist_res.outputs[ids.a.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[ids.a.value].value()) == 7,
                           "A == 7");
                  t.expect(dist_res.outputs[ids.gate.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[ids.gate.value].value()) == 7,
                           "gate == 7");
                  t.expect(dist_res.outputs[ids.b.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[ids.b.value].value()) == 14,
                           "B == 14");
                  t.expect(dist_res.outputs[ids.c.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[ids.c.value].value()) == 10,
                           "C == 10");
                  t.expect(dist_res.outputs[ids.d.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[ids.d.value].value()) == 24,
                           "D == 24");
                  t.expect(dist_res.outputs[ids.probe.value].has_value() &&
                               ops::decode_i64(dist_res.outputs[ids.probe.value].value()) == 14010,
                           "probe == 14010");
                  t.expect(dist_res.executed == 6, "all six tasks executed");

                  // Client failover assertion: the client must have rotated to follow the new leader
                  const auto rotations_after = port->failover_rotations();
                  t.expect(rotations_after > rotations_before,
                           "client rotated active node to follow leader failover (rotations_after > rotations_before)");

                  // Clean teardown of survivor nodes and workers
                  for (auto& w : cluster.workers) {
                      const int st = stop_process(w);
                      w = -1;
                      t.expect(st >= 0 && WIFEXITED(st) && WEXITSTATUS(st) == 0,
                               "worker exited cleanly (status 0)");
                  }
                  for (std::size_t i = 0; i < cluster.nodes.size(); ++i) {
                      if (cluster.nodes[i].pid > 0) {
                          const int st = stop_process(cluster.nodes[i].pid);
                          cluster.nodes[i].pid = -1;
                          t.expect(st >= 0 && WIFEXITED(st) && WEXITSTATUS(st) == 0,
                                   std::format("survivor node {} exited cleanly (status 0)", i + 1));
                      }
                  }
                  (void)ref_ids;
              })
        .test("mtls_cluster_rejects_client_presenting_no_certificate",
              [&](TestContext& t) {
                  // --- (d) mTLS NEGATIVE LEG: REJECTION OF UNVERIFIED CLIENT -----------------
                  // Against a node with mTLS active, a client presenting no client certificate
                  // must fail to perform RPCs.
                  // Under TLS 1.3, rejection surfaces as a connection teardown (post-handshake),
                  // and opening a gRPC channel connects lazily (never contacts the server immediately).
                  // A successful connect() proves nothing -- a real RPC must fail with transport-class
                  // MathError::distributed_error.
                  const auto ports = pick_free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  Cluster3Node cluster;
                  cluster.node_path = node_path;
                  cluster.worker_path = worker_path;
                  cluster.base_dir =
                      std::filesystem::temp_directory_path() /
                      std::format("nc-cluster-mtls-reject-{}", static_cast<long>(::getpid()));
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const auto certs_opt = generate_test_certs(cluster.base_dir / "certs", cert_script_path);
                  t.expect(certs_opt.has_value(), "test certificates generated");
                  if (!certs_opt) {
                      return;
                  }
                  const auto& certs = *certs_opt;

                  for (std::size_t i = 0; i < 3; ++i) {
                      ClusterNode n;
                      n.cport = ports[i * 3 + 0];
                      n.qport = ports[i * 3 + 1];
                      n.hport = ports[i * 3 + 2];
                      n.data_dir = cluster.base_dir / std::format("node{}", i);
                      std::filesystem::create_directories(n.data_dir, ec);
                      cluster.nodes.push_back(std::move(n));
                  }

                  const std::string peers = std::format(
                      "1=[::1]:{},2=[::1]:{},3=[::1]:{}",
                      cluster.nodes[0].cport, cluster.nodes[1].cport, cluster.nodes[2].cport);

                  for (std::size_t i = 0; i < 3; ++i) {
                      auto env_vars = make_env({
                          std::format("SGEE_NODE_ID={}", i + 1),
                          std::format("SGEE_PEERS={}", peers),
                          std::format("SGEE_CONSENSUS_PORT={}", cluster.nodes[i].cport),
                          std::format("SGEE_QUEUE_PORT={}", cluster.nodes[i].qport),
                          std::format("SGEE_DATA_DIR={}", cluster.nodes[i].data_dir.string()),
                          "SGEE_SNAPSHOT_RETENTION_MS=3600000",
                          "SGEE_ELECTION_TIMEOUT_MS=500",
                          "SGEE_HEARTBEAT_MS=150",
                          "SGEE_FORCE_BLOCKING_IO=1",
                          std::format("PORT={}", cluster.nodes[i].hport),
                          std::format("SGEE_TLS_CA_CERT={}", certs.ca_crt),
                          std::format("SGEE_TLS_CERT={}", certs.node_crt),
                          std::format("SGEE_TLS_KEY={}", certs.node_key),
                      });
                      cluster.nodes[i].pid =
                          spawn_logged(node_path, {}, env_vars, cluster.node_log(i));
                      t.expect(cluster.nodes[i].pid > 0, std::format("node {} spawned", i + 1));
                      if (cluster.nodes[i].pid <= 0) {
                          return;
                      }
                  }

                  const auto leader_opt =
                      await_stable_leader(cluster.hports(), cluster.pids(), std::chrono::seconds(20));
                  t.expect(leader_opt.has_value(), "cluster elected leader within 20s");
                  if (!leader_opt) {
                      return;
                  }

                  const auto eps = cluster.endpoints();

                  // 1. Connect GrpcBrokerPort without TLS credentials (no client certificate)
                  auto port_res = GrpcBrokerPort::connect(eps, /*auth_token=*/"", /*rpc_deadline_ms=*/1000);
                  t.expect(port_res.has_value(), "lazy gRPC channel open succeeds without immediate handshake");
                  if (!port_res.has_value()) {
                      return;
                  }
                  auto port = std::move(*port_res);

                  // 2. Perform a real RPC (enqueue) -- must fail with MathError::distributed_error due to transport teardown
                  const std::vector<std::byte> dummy_payload = {
                      std::byte{0xDE}, std::byte{0xAD}, std::byte{0xBE}, std::byte{0xEF}
                  };
                  auto enqueue_res = port->enqueue(dummy_payload, nimblecas::SgeePlacement::direct, 3);
                  t.expect(!enqueue_res.has_value(),
                           "RPC without client certificate is rejected by mTLS cluster");
                  if (!enqueue_res.has_value()) {
                      t.expect(enqueue_res == std::unexpected(MathError::distributed_error),
                               "rejection surfaces as transport failure (MathError::distributed_error)");
                  }

                  // 3. Coordinator run without TLS credentials -- must fail whole-run with distributed_error
                  TaskRegistry reg;
                  TaskGraph g;
                  ops::build_diamond(reg, g);
                  SgeeExecutorConfig cfg;
                  cfg.with_registry(reg)
                      .with_num_workers(0)
                      .with_poll_interval_ms(5)
                      .with_max_attempts(1)
                      .with_visibility_timeout_ms(1'000)
                      .with_run_deadline_ms(5'000);

                  SgeeGrpcExecutorOptions opts{
                      .endpoints = eps,
                      .tls = SgeeGrpcTlsOptions{},
                  };

                  auto exec_res = nimblecas::sgee_grpc_distributed_executor(cfg, opts);
                  t.expect(exec_res.has_value(), "gRPC distributed executor factory succeeds with plaintext options");
                  if (exec_res.has_value()) {
                      const auto dist = (*exec_res)->run(g);
                      t.expect(!dist.has_value(),
                               "distributed run without client certificate fails against mTLS cluster");
                      if (!dist.has_value()) {
                          t.expect(dist == std::unexpected(MathError::distributed_error),
                                   "unauthenticated distributed run aborts with MathError::distributed_error");
                      }
                  }

                  // Clean teardown
                  for (std::size_t i = 0; i < cluster.nodes.size(); ++i) {
                      const int st = stop_process(cluster.nodes[i].pid);
                      cluster.nodes[i].pid = -1;
                      t.expect(st >= 0 && WIFEXITED(st) && WEXITSTATUS(st) == 0,
                               std::format("node {} exited cleanly (status 0)", i + 1));
                  }
              })
        .run();
}
