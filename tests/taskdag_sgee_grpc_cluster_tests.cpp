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

import std;
import nimblecas.core;
import nimblecas.taskdag;
import nimblecas.taskdag_sgee;
import nimblecas.testing;
import nimblecas.process_checks;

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

namespace checks = nimblecas::checks;

namespace {

[[nodiscard]] auto results_equal(const Result<Payload>& a, const Result<Payload>& b) -> bool {
    if (a.has_value() != b.has_value()) {
        return false;
    }
    return a.has_value() ? (*a == *b) : (a.error() == b.error());
}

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

// The value stored at `offset`, in the byte order of this machine.
template <typename T>
[[nodiscard]] auto field(std::span<const std::uint8_t> bytes, std::size_t offset) -> T {
    std::array<std::uint8_t, sizeof(T)> stored{};
    std::ranges::copy(bytes.subspan(offset, sizeof(T)), stored.begin());
    return std::bit_cast<T>(stored);
}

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
        const auto lsn = field<std::uint64_t>(data, off);
        const auto eid = field<std::uint64_t>(data, off + 8);
        const auto plen = field<std::uint32_t>(data, off + 24);
        const auto ptype = field<std::uint8_t>(data, off + 28);
        if (off + 29 + plen + 4 > data.size()) break;
        const std::size_t p_off = off + 29;
        if (ptype == 2 && plen >= 21) {
            const auto r_idx = field<std::uint64_t>(data, p_off);
            const auto r_term = field<std::uint64_t>(data, p_off + 8);
            const auto r_cmd_len = field<std::uint32_t>(data, p_off + 17);
            int tag = (plen >= 22) ? static_cast<int>(field<std::uint8_t>(data, p_off + 21)) : -1;
            const std::string_view tag_name = (tag == 1) ? "Enqueue" : (tag == 2) ? "Lease" : (tag == 3) ? "Complete" : (tag == 4) ? "Fail" : (tag == 5) ? "Heartbeat" : (tag == 6) ? "Sweep" : "Unknown";
            std::println("    [Entry {}] LSN={} Raft(idx={}, term={}, tag={}({}), cmd_len={})", idx, lsn, r_idx, r_term, tag_name, tag, r_cmd_len);
        } else {
            std::println("    [Entry {}] LSN={} eid={} type={} plen={}", idx, lsn, eid, ptype, plen);
        }
        off += 29 + plen + 4;
        idx++;
    }
}

}  // namespace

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
    const auto probe_dir = checks::unique_directory("nc-cluster-probe");
    const auto probe_certs = checks::generate_test_certs(probe_dir, cert_script_path);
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
                  const auto ports = checks::free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  checks::Cluster cluster;
                  cluster.base_dir = checks::unique_directory("nc-cluster-quorum");
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const auto certs_opt = checks::generate_test_certs(cluster.base_dir / "certs", cert_script_path);
                  t.expect(certs_opt.has_value(), "test certificates generated");
                  if (!certs_opt) {
                      return;
                  }
                  const auto& certs = *certs_opt;

                  for (std::size_t i = 0; i < 3; ++i) {
                      checks::ClusterNode n;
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
                      const std::vector<std::string> env_vars{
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
                      };
                      cluster.nodes[i].process =
                          checks::Process::start(node_path, {}, env_vars, cluster.node_log(i))
                              .value_or(checks::Process{});
                      t.expect(cluster.nodes[i].process.started(), std::format("node {} spawned", i + 1));
                      if (!cluster.nodes[i].process.started()) {
                          return;
                      }
                  }

                  // Poll all 3 /statusz until exactly one reports is_leader
                  const auto leader1_opt =
                      cluster.await_leader(std::chrono::seconds(20));
                  t.expect(leader1_opt.has_value(), "cluster elected a leader within 20s");
                  if (!leader1_opt) {
                      for (std::size_t i = 0; i < 3; ++i) {
                          std::println("--- node{} log ---\n{}", i, checks::read_file(cluster.node_log(i)));
                      }
                      return;
                  }
                  const auto leader1 = *leader1_opt;
                  t.expect(leader1.term > 0, "initial leader term > 0");

                  // Anti-vacuous requirement: take TWO readings ~500ms apart and require SAME leader AND SAME term
                  std::this_thread::sleep_for(std::chrono::milliseconds(500));

                  const auto [count2, leader2] = cluster.poll_leader();
                  t.expect(count2 == 1, "exactly one leader on second reading (count == 1)");
                  t.expect(leader2.node_index == leader1.node_index, "same leader retained after 500ms");
                  t.expect(leader2.term == leader1.term, "same term retained after 500ms (stable cluster)");

                  // Clean-teardown
                  for (std::size_t i = 0; i < cluster.nodes.size(); ++i) {
                      t.expect(cluster.nodes[i].process.stop() == 0,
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

                  const auto ports = checks::free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  checks::Cluster cluster;
                  cluster.base_dir = checks::unique_directory("nc-cluster-diamond");
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const auto certs_opt = checks::generate_test_certs(cluster.base_dir / "certs", cert_script_path);
                  t.expect(certs_opt.has_value(), "test certificates generated");
                  if (!certs_opt) {
                      return;
                  }
                  const auto& certs = *certs_opt;

                  for (std::size_t i = 0; i < 3; ++i) {
                      checks::ClusterNode n;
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
                      const std::vector<std::string> env_vars{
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
                      };
                      cluster.nodes[i].process =
                          checks::Process::start(node_path, {}, env_vars, cluster.node_log(i))
                              .value_or(checks::Process{});
                      t.expect(cluster.nodes[i].process.started(), std::format("node {} spawned", i + 1));
                      if (!cluster.nodes[i].process.started()) {
                          return;
                      }
                  }

                  const auto leader_opt =
                      cluster.await_leader(std::chrono::seconds(20));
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
                  cluster.workers.push_back(
                      checks::Process::start(worker_path, worker1_args, {}, cluster.worker_log(0))
                          .value_or(checks::Process{}));
                  cluster.workers.push_back(
                      checks::Process::start(worker_path, worker2_args, {}, cluster.worker_log(1))
                          .value_or(checks::Process{}));
                  t.expect(cluster.workers[0].started() && cluster.workers[1].started(), "two workers spawned");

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
                          std::println("--- node{} log ---\n{}", i, checks::read_file(cluster.node_log(i)));
                      }
                      std::println("--- worker1 log ---\n{}", checks::read_file(cluster.worker_log(0)));
                      std::println("--- worker2 log ---\n{}", checks::read_file(cluster.worker_log(1)));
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
                      t.expect(w.stop() == 0,
                               "worker exited cleanly (status 0)");
                  }
                  for (std::size_t i = 0; i < cluster.nodes.size(); ++i) {
                      t.expect(cluster.nodes[i].process.stop() == 0,
                               std::format("node {} exited cleanly (status 0)", i + 1));
                  }
                  (void)ids;
              })
        .test("leader_failover_mid_run_retains_bit_identity_and_recovers_across_nodes",
              [&](TestContext& t) {
                  // --- (c) LEADER FAILOVER MID-RUN ---------------------------------------------
                  const auto ports = checks::free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  checks::Cluster cluster;
                  cluster.base_dir = checks::unique_directory("nc-cluster-failover");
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

                  const auto certs_opt = checks::generate_test_certs(cluster.base_dir / "certs", cert_script_path);
                  t.expect(certs_opt.has_value(), "test certificates generated");
                  if (!certs_opt) {
                      return;
                  }
                  const auto& certs = *certs_opt;

                  for (std::size_t i = 0; i < 3; ++i) {
                      checks::ClusterNode n;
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
                      const std::vector<std::string> env_vars{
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
                      };
                      cluster.nodes[i].process =
                          checks::Process::start(node_path, {}, env_vars, cluster.node_log(i))
                              .value_or(checks::Process{});
                      t.expect(cluster.nodes[i].process.started(), std::format("node {} spawned", i + 1));
                      if (!cluster.nodes[i].process.started()) {
                          return;
                      }
                  }

                  const auto initial_leader_opt =
                      cluster.await_leader(std::chrono::seconds(20));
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
                  cluster.workers.push_back(
                      checks::Process::start(worker_path, worker1_args, {}, cluster.worker_log(0))
                          .value_or(checks::Process{}));
                  t.expect(cluster.workers[0].started(), "worker spawned");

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
                  auto [curr_count, curr_leader] = cluster.poll_leader();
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
                  auto& victim = cluster.nodes[victim_idx].process;
                  t.expect(victim.started(), "the victim node runs");
                  if (!victim.started()) {
                      std::ofstream f(gate_path);
                      f << "release\n";
                      runner.join();
                      return;
                  }
                  victim.kill();

                  // Wait for a survivor to report is_leader with a HIGHER term
                  bool new_leader_elected = false;
                  checks::LeaderInfo new_leader{};
                  const auto election_deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
                  while (std::chrono::steady_clock::now() < election_deadline) {
                      auto [count, info] = cluster.poll_leader();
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
                          std::println("--- node{} log ---\n{}", i, checks::read_file(cluster.node_log(i)));
                          dump_wal_file(cluster.nodes[i].data_dir / "raft.wal");
                          dump_wal_file(cluster.nodes[i].data_dir / "broker.wal");
                      }
                      std::println("--- worker1 log ---\n{}", checks::read_file(cluster.worker_log(0)));
                      std::println("--- worker2 log ---\n{}", checks::read_file(cluster.worker_log(1)));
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
                      t.expect(w.stop() == 0,
                               "worker exited cleanly (status 0)");
                  }
                  for (std::size_t i = 0; i < cluster.nodes.size(); ++i) {
                      if (cluster.nodes[i].process.started()) {
                          t.expect(cluster.nodes[i].process.stop() == 0,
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
                  const auto ports = checks::free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  checks::Cluster cluster;
                  cluster.base_dir = checks::unique_directory("nc-cluster-mtls-reject");
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const auto certs_opt = checks::generate_test_certs(cluster.base_dir / "certs", cert_script_path);
                  t.expect(certs_opt.has_value(), "test certificates generated");
                  if (!certs_opt) {
                      return;
                  }
                  const auto& certs = *certs_opt;

                  for (std::size_t i = 0; i < 3; ++i) {
                      checks::ClusterNode n;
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
                      const std::vector<std::string> env_vars{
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
                      };
                      cluster.nodes[i].process =
                          checks::Process::start(node_path, {}, env_vars, cluster.node_log(i))
                              .value_or(checks::Process{});
                      t.expect(cluster.nodes[i].process.started(), std::format("node {} spawned", i + 1));
                      if (!cluster.nodes[i].process.started()) {
                          return;
                      }
                  }

                  const auto leader_opt =
                      cluster.await_leader(std::chrono::seconds(20));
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
                      t.expect(cluster.nodes[i].process.stop() == 0,
                               std::format("node {} exited cleanly (status 0)", i + 1));
                  }
              })
        .run();
}
