// 3-node SGEE Raft cluster cross-process integration test for distributed modular polynomial GCD.
// @author Olumuyiwa Oluwasanmi
//
// End-to-end proof of M5 distributed modular polynomial GCD cluster capabilities:
// (a) Q1: Modular GCD computed across 3-node Raft quorum with mTLS and 2 external workers,
//     asserted BIT-IDENTICAL to in-process modular_gcd and Polynomial::gcd.
// (b) Q2: Leader failover mid-round during image computation: leader is SIGKILL'd mid-run,
//     survivor node takes leadership with higher term, and modular_gcd_with completes bit-identically
//     with failover rotations verified.
// (c) Q3: mTLS negative security leg: client presenting no client certificate is rejected at the transport
//     layer with MathError::distributed_error upon attempting RPCs.

import std;
import nimblecas.core;
import nimblecas.polynomial;
import nimblecas.modgcd;
import nimblecas.modgcd_dist;
import nimblecas.taskdag;
import nimblecas.taskdag_sgee;
import nimblecas.testing;
import nimblecas.process_checks;

#include "modgcd_sgee_ops.h"

using nimblecas::BrokerPort;
using nimblecas::GrpcBrokerPort;
using nimblecas::GrpcResultChannel;
using nimblecas::MathError;
using nimblecas::Payload;
using nimblecas::Polynomial;
using nimblecas::Result;
using nimblecas::SgeeDistributedExecutor;
using nimblecas::SgeeExecutorConfig;
using nimblecas::SgeeGrpcExecutorOptions;
using nimblecas::SgeeGrpcTlsOptions;
using nimblecas::sgee_grpc_distributed_executor;
using nimblecas::TaskGraph;
using nimblecas::TaskId;
using nimblecas::TaskRegistry;
using nimblecas::TaskRunResult;
using nimblecas::modular_gcd;
using nimblecas::modular_gcd_with;
using nimblecas::register_modgcd_ops;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace checks = nimblecas::checks;

namespace {

}  // namespace

auto main() -> int {
    const auto node_env = nimblecas::environment_variable("NIMBLECAS_SGEE_QUEUE_NODE");
    if (!node_env || node_env->empty()) {
        std::println("SKIP: set NIMBLECAS_SGEE_QUEUE_NODE to a built sgee_queue_node to run this test");
        return 77;
    }
    const std::string node_path = *node_env;
    const auto worker_env = nimblecas::environment_variable("NIMBLECAS_MODGCD_GRPC_WORKER");
    if (!worker_env || worker_env->empty()) {
        std::println("SKIP: set NIMBLECAS_MODGCD_GRPC_WORKER to the built worker binary");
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
    const auto probe_dir = checks::unique_directory("nc-modgcd-cluster-probe");
    const auto probe_certs = checks::generate_test_certs(probe_dir, cert_script_path);
    std::error_code ec;
    std::filesystem::remove_all(probe_dir, ec);
    if (!probe_certs) {
        std::println("SKIP: openssl not available or certificate generation failed");
        return 77;
    }

    return TestSuite("modgcd_sgee_grpc_cluster")
        .test("q1_modular_gcd_across_3_node_mtls_quorum_bit_identical_to_inproc",
              [&](TestContext& t) {
                  // --- (Q1) HEADLINE: 3-NODE QUORUM MODULAR GCD OVER mTLS -----------------------
                  const auto ports = checks::free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  checks::Cluster cluster;
                  cluster.base_dir = checks::unique_directory("nc-modgcd-cluster-q1");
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
                      for (std::size_t i = 0; i < 3; ++i) {
                          std::println("--- node{} log ---\n{}", i, checks::read_file(cluster.node_log(i)));
                      }
                      return;
                  }

                  // Quorum agreement verification: all 3 nodes report ok and match term
                  std::size_t q1_leaders = 0;
                  std::size_t q1_followers = 0;
                  for (std::size_t i = 0; i < 3; ++i) {
                      const auto st = checks::node_status(cluster.nodes[i].hport);
                      t.expect(st.ok, std::format("node {} is healthy", i + 1));
                      if (st.ok) {
                          t.expect(st.current_term == leader_opt->term,
                                   std::format("node {} matches quorum term {}", i + 1, leader_opt->term));
                          if (st.is_leader) {
                              ++q1_leaders;
                          } else {
                              ++q1_followers;
                          }
                      }
                  }
                  t.expect(q1_leaders == 1 && q1_followers == 2,
                           "Raft quorum verified: exactly 1 leader and 2 followers across 3 nodes");

                  // Spawn 2 external modgcd_sgee_worker processes with all 3 endpoints + mTLS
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
                  t.expect(cluster.workers[0].started() && cluster.workers[1].started(), "two modgcd workers spawned");
                  if (!cluster.workers[0].started() || !cluster.workers[1].started()) {
                      return;
                  }

                  // T4 inputs:
                  // a = 3x⁵+2x⁴+22x³+19x²+7x+35 [35, 7, 19, 22, 2, 3]
                  // b = 3x⁵-x⁴+32x³+26x²+6x+55  [55, 6, 26, 32, -1, 3]
                  // expected gcd = 3x³+2x²+x+5  [5, 1, 2, 3]
                  const Polynomial a({35, 7, 19, 22, 2, 3});
                  const Polynomial b({55, 6, 26, 32, -1, 3});

                  TaskRegistry reg;
                  auto reg_res = nimblecas::register_modgcd_ops(reg);
                  t.expect(reg_res.has_value(), "register_modgcd_ops succeeds on coordinator");
                  if (!reg_res.has_value()) {
                      return;
                  }

                  SgeeExecutorConfig cfg;
                  cfg.with_registry(reg)
                      .with_num_workers(0)
                      .with_poll_interval_ms(3)
                      .with_max_attempts(3)
                      .with_visibility_timeout_ms(30'000)
                      .with_run_deadline_ms(30'000)
                      .with_max_result_recoveries(3);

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

                  // Distributed execution across the 3-node quorum
                  const auto dist_gcd = nimblecas::modular_gcd_with(a, b, **exec_res, reg);
                  t.expect(dist_gcd.has_value(), "distributed modular_gcd_with completes without transport abort");
                  if (!dist_gcd.has_value()) {
                      for (std::size_t i = 0; i < 3; ++i) {
                          std::println("--- node{} log ---\n{}", i, checks::read_file(cluster.node_log(i)));
                      }
                      std::println("--- worker1 log ---\n{}", checks::read_file(cluster.worker_log(0)));
                      std::println("--- worker2 log ---\n{}", checks::read_file(cluster.worker_log(1)));
                      return;
                  }

                  // In-process references
                  const auto inproc_gcd = nimblecas::modular_gcd(a, b);
                  t.expect(inproc_gcd.has_value(), "in-process modular_gcd succeeds");
                  if (!inproc_gcd.has_value()) {
                      return;
                  }

                  const auto poly_gcd = a.gcd(b);
                  t.expect(poly_gcd.has_value(), "Polynomial::gcd succeeds");
                  if (!poly_gcd.has_value()) {
                      return;
                  }

                  // THE HEADLINE ACCEPTANCE CLAIM: BIT-IDENTITY
                  t.expect(dist_gcd->is_equal(*inproc_gcd),
                           "THE ACCEPTANCE TEST (Q1): distributed modular GCD is BIT-IDENTICAL to in-process modular_gcd");
                  t.expect(dist_gcd->is_equal(*poly_gcd),
                           "THE ACCEPTANCE TEST (Q1): distributed modular GCD is BIT-IDENTICAL to Polynomial::gcd");

                  // Exact coefficient validation: [5, 1, 2, 3]
                  t.expect(dist_gcd->degree() == 3, "GCD degree is 3");
                  t.expect(dist_gcd->coefficient(0) == 5, "c0 == 5");
                  t.expect(dist_gcd->coefficient(1) == 1, "c1 == 1");
                  t.expect(dist_gcd->coefficient(2) == 2, "c2 == 2");
                  t.expect(dist_gcd->coefficient(3) == 3, "c3 == 3");

                  // Clean teardown and worker log checks
                  for (std::size_t i = 0; i < cluster.workers.size(); ++i) {
                      t.expect(cluster.workers[i].stop() == 0,
                               std::format("worker {} exited cleanly (status 0)", i + 1));
                      const auto w_log = checks::read_file(cluster.worker_log(i));
                      t.expect(w_log.find(std::format("worker {}: clean stop", i + 1)) != std::string::npos,
                               std::format("worker {} completed pump and logged clean stop", i + 1));
                  }
                  for (std::size_t i = 0; i < cluster.nodes.size(); ++i) {
                      t.expect(cluster.nodes[i].process.stop() == 0,
                               std::format("node {} exited cleanly (status 0)", i + 1));
                  }
              })
        .test("q2_leader_failover_during_images_retains_bit_identity_with_failover_rotations",
              [&](TestContext& t) {
                  // --- (Q2) LEADER FAILOVER MID-ROUND DURING IMAGE COMPUTATION -------------------
                  const auto ports = checks::free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  checks::Cluster cluster;
                  cluster.base_dir = checks::unique_directory("nc-modgcd-cluster-q2");
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const auto gate_path = cluster.base_dir / "gate.lock";
                  const auto gate_entered_path = cluster.base_dir / "gate_entered.lock";

                  // Ensure gate files are clean
                  std::filesystem::remove(gate_path, ec);
                  std::filesystem::remove(gate_entered_path, ec);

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
                  // Spawn worker 1 with gate file and short lease timeout (1000ms)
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
                  // Spawn worker 2 as regular worker
                  std::vector<std::string> worker2_args = {
                      "--endpoint", eps[0], "--endpoint", eps[1], "--endpoint", eps[2],
                      "--worker-id", "2",
                      "--lease-timeout-ms", "1000",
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
                  t.expect(cluster.workers[0].started() && cluster.workers[1].started(), "two modgcd workers spawned");
                  if (!cluster.workers[0].started() || !cluster.workers[1].started()) {
                      return;
                  }

                  // Inputs T4
                  const Polynomial a({35, 7, 19, 22, 2, 3});
                  const Polynomial b({55, 6, 26, 32, -1, 3});

                  TaskRegistry reg;
                  auto reg_res = nimblecas::register_modgcd_ops(reg);
                  t.expect(reg_res.has_value(), "register_modgcd_ops succeeds");
                  if (!reg_res.has_value()) {
                      return;
                  }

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
                  auto channel = std::make_unique<GrpcResultChannel>((*port_res)->ring(), /*consume_on_get=*/false);

                  SgeeExecutorConfig cfg;
                  cfg.with_registry(reg)
                      .with_num_workers(0)
                      .with_poll_interval_ms(10)
                      .with_max_attempts(5)
                      .with_visibility_timeout_ms(1'000)
                      .with_run_deadline_ms(120'000)
                      .with_max_result_recoveries(5);

                  SgeeDistributedExecutor exec(cfg, **port_res, *channel);

                  // Run modular_gcd_with on runner thread
                  Result<Polynomial> dist_gcd;
                  std::thread runner([&]() {
                      dist_gcd = nimblecas::modular_gcd_with(a, b, exec, reg);
                  });

                  // Wait until a worker is actively executing an image task mid-round
                  bool task_leased = false;
                  const auto lease_deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
                  while (std::chrono::steady_clock::now() < lease_deadline) {
                      if (std::filesystem::exists(gate_entered_path)) {
                          task_leased = true;
                          break;
                      }
                      std::this_thread::sleep_for(std::chrono::milliseconds(10));
                  }
                  t.expect(task_leased, "image task was leased by worker mid-round");
                  if (!task_leased) {
                      {
                          std::ofstream f(gate_path);
                          f << "release\n";
                      }
                      runner.join();
                      return;
                  }

                  // Identify current leader
                  auto [curr_count, curr_leader] = cluster.poll_leader();
                  t.expect(curr_count == 1, "exactly one leader identified before kill");
                  if (curr_count != 1) {
                      {
                          std::ofstream f(gate_path);
                          f << "release\n";
                      }
                      runner.join();
                      return;
                  }
                  const int victim_idx = curr_leader.node_index;
                  const std::uint64_t victim_term = curr_leader.term;
                  t.expect(victim_idx >= 0 && victim_idx < 3, "victim index is valid");
                  if (victim_idx < 0 || victim_idx >= 3) {
                      {
                          std::ofstream f(gate_path);
                          f << "release\n";
                      }
                      runner.join();
                      return;
                  }

                  // Snapshot failover rotations immediately before kill to prove strict increase
                  const auto rotations_before = (*port_res)->failover_rotations();

                  // SIGKILL the leader
                  auto& victim = cluster.nodes[victim_idx].process;
                  t.expect(victim.started(), "the victim node runs");
                  if (!victim.started()) {
                      {
                          std::ofstream f(gate_path);
                          f << "release\n";
                      }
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

                  // Release the gate
                  {
                      std::ofstream f(gate_path);
                      f << "release\n";
                  }

                  runner.join();

                  t.expect(dist_gcd.has_value(), "modular_gcd_with completed successfully after failover");
                  if (!dist_gcd.has_value()) {
                      std::println("FAILOVER MODGCD ERROR: {}", static_cast<int>(dist_gcd.error()));
                      for (std::size_t i = 0; i < 3; ++i) {
                          std::println("--- node{} log ---\n{}", i, checks::read_file(cluster.node_log(i)));
                      }
                      std::println("--- worker1 log ---\n{}", checks::read_file(cluster.worker_log(0)));
                      std::println("--- worker2 log ---\n{}", checks::read_file(cluster.worker_log(1)));
                      return;
                  }

                  const auto poly_gcd = a.gcd(b);
                  t.expect(poly_gcd.has_value(), "Polynomial::gcd succeeds");
                  if (!poly_gcd.has_value()) {
                      return;
                  }

                  // THE ACCEPTANCE CLAIMS FOR Q2
                  t.expect(dist_gcd->is_equal(*poly_gcd),
                           "THE ACCEPTANCE TEST (Q2): failover modular GCD is BIT-IDENTICAL to Polynomial::gcd");
                  t.expect(dist_gcd->degree() == 3, "GCD degree is 3");
                  t.expect(dist_gcd->coefficient(0) == 5, "c0 == 5");
                  t.expect(dist_gcd->coefficient(1) == 1, "c1 == 1");
                  t.expect(dist_gcd->coefficient(2) == 2, "c2 == 2");
                  t.expect(dist_gcd->coefficient(3) == 3, "c3 == 3");

                  // Anti-vacuous proof of failover: strict increase in rotations in response to SIGKILL
                  const auto rotations_after = (*port_res)->failover_rotations();
                  t.expect(rotations_after > rotations_before,
                           std::format("failover caused client ring rotation in response to leader kill (rotations after [{}] > before [{}])",
                                       rotations_after, rotations_before));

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
              })
        .test("q3_mtls_rejection_unauthenticated_client_fails_with_distributed_error",
              [&](TestContext& t) {
                  // --- (Q3) mTLS NEGATIVE REJECTION LEG ------------------------------------------
                  const auto ports = checks::free_ports(9);
                  t.expect(ports.size() == 9, "picked 9 free loopback ports");
                  if (ports.size() != 9) {
                      return;
                  }

                  checks::Cluster cluster;
                  cluster.base_dir = checks::unique_directory("nc-modgcd-cluster-q3");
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
                  TaskRegistry reg;
                  auto reg_res = nimblecas::register_modgcd_ops(reg);
                  t.expect(reg_res.has_value(), "register_modgcd_ops succeeds");
                  if (!reg_res.has_value()) {
                      return;
                  }

                  // 1. Direct BrokerPort RPC test: lazy connect succeeds, but RPC (enqueue) fails with distributed_error
                  auto unauth_port = GrpcBrokerPort::connect(eps, /*auth_token=*/"", /*rpc_deadline_ms=*/1000, SgeeGrpcTlsOptions{});
                  t.expect(unauth_port.has_value(), "lazy GrpcBrokerPort::connect succeeds without TLS credentials");
                  if (unauth_port.has_value()) {
                      // The payload content is irrelevant: the point is to force a REAL RPC,
                      // since connect() alone never touches the network.
                      const std::array<std::byte, 3> probe{std::byte{1}, std::byte{2}, std::byte{3}};
                      auto enqueue_res =
                          (*unauth_port)->enqueue(probe, nimblecas::SgeePlacement::cpu, 1);
                      t.expect(!enqueue_res.has_value(),
                               "RPC (enqueue) rejected by mTLS server when client presents no credentials");
                      if (!enqueue_res.has_value()) {
                          t.expect(enqueue_res == std::unexpected(MathError::distributed_error),
                                   "rejection is transport-class MathError::distributed_error");
                      }
                  }

                  // 2. Distributed modular_gcd_with executor test: run fails with distributed_error
                  SgeeExecutorConfig cfg;
                  cfg.with_registry(reg)
                      .with_num_workers(0)
                      .with_poll_interval_ms(5)
                      .with_max_attempts(2)
                      .with_visibility_timeout_ms(1'000)
                      .with_run_deadline_ms(2'000)
                      .with_max_result_recoveries(0);

                  SgeeGrpcExecutorOptions unauth_opts{
                      .endpoints = eps,
                      .tls = SgeeGrpcTlsOptions{},  // Plaintext / no client certificate
                  };

                  auto unauth_exec = nimblecas::sgee_grpc_distributed_executor(cfg, unauth_opts);
                  t.expect(unauth_exec.has_value(), "unauthenticated executor constructed (lazy connect)");
                  if (unauth_exec.has_value()) {
                      const Polynomial a({35, 7, 19, 22, 2, 3});
                      const Polynomial b({55, 6, 26, 32, -1, 3});
                      const auto bad_dist_gcd = nimblecas::modular_gcd_with(a, b, **unauth_exec, reg);
                      t.expect(!bad_dist_gcd.has_value(),
                               "modular_gcd_with rejected when client presents no certificate");
                      if (!bad_dist_gcd.has_value()) {
                          t.expect(bad_dist_gcd == std::unexpected(MathError::distributed_error),
                                   "modular_gcd_with error is transport-class MathError::distributed_error");
                      }
                  }

                  // Clean teardown
                  for (std::size_t i = 0; i < cluster.nodes.size(); ++i) {
                      if (cluster.nodes[i].process.started()) {
                          t.expect(cluster.nodes[i].process.stop() == 0,
                                   std::format("node {} exited cleanly (status 0)", i + 1));
                      }
                  }
              })
        .run();
}
