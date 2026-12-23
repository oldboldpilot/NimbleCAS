// Cross-process integration test: NimbleCAS coordinator + sgee_queue_node + gRPC workers.
// @author Olumuyiwa Oluwasanmi
//
// The end-to-end proof of the M3b gRPC backend: a real sgee_queue_node process, two separate
// worker PROCESSES leasing over gRPC, and a NimbleCAS coordinator whose diamond-DAG outputs must
// be BIT-IDENTICAL to serial_executor. Linux-only (posix_spawn + sockets; the queue node is
// Linux-only regardless). An honest CTest skip (return 77) when NIMBLECAS_SGEE_QUEUE_NODE is unset.
//
// Env contract (from SGEE's own queue_node integration tests): a single node with
// SGEE_PEERS="1=[::1]:<cport>" self-elects (quorum == 1); leadership shows as `"is_leader": true`
// on GET http://[::1]:<hport>/statusz; the queue endpoint is [::1]:<qport>.

import std;
import nimblecas.core;
import nimblecas.taskdag;
import nimblecas.taskdag_sgee;
import nimblecas.testing;
import nimblecas.process_checks;

#include "taskdag_sgee_diamond_ops.h"

using nimblecas::GrpcBrokerPort;
using nimblecas::MathError;
using nimblecas::Payload;
using nimblecas::Result;
using nimblecas::SgeeExecutorConfig;
using nimblecas::SgeeGrpcExecutorOptions;
using nimblecas::SgeePlacement;
using nimblecas::TaskGraph;
using nimblecas::TaskId;
using nimblecas::TaskRegistry;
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

}  // namespace

auto main() -> int {
    const auto node_env = nimblecas::environment_variable("NIMBLECAS_SGEE_QUEUE_NODE");
    if (!node_env || node_env->empty()) {
        std::println("SKIP: set NIMBLECAS_SGEE_QUEUE_NODE to a built sgee_queue_node to run this test");
        return 77;  // CTest SKIP_RETURN_CODE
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

    return TestSuite("taskdag_sgee_grpc")
        .test("cross_process_diamond_dag_bit_identical_to_serial",
              [&](TestContext& t) {
                  // --- reference: serial_executor over the same diamond -----------------------
                  TaskRegistry ref_reg;
                  TaskGraph ref_g;
                  const auto ids = ops::build_diamond(ref_reg, ref_g);
                  const auto ser = nimblecas::serial_executor();
                  const auto ser_res = ser->run(ref_g).value();

                  // --- bring up node + two workers --------------------------------------------
                  const auto ports = checks::free_ports(3);
                  t.expect(ports.size() == 3, "picked three free loopback ports");
                  if (ports.size() != 3) {
                      return;
                  }

                  checks::Cluster cluster;
                  cluster.base_dir = checks::unique_directory("nc-grpc-it");
                  auto& node = cluster.nodes.emplace_back();
                  node.cport = ports[0];
                  node.qport = ports[1];
                  node.hport = ports[2];
                  node.data_dir = cluster.base_dir;
                  std::error_code ec;
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const std::vector<std::string> node_env_vars{
                      "SGEE_NODE_ID=1",
                      std::format("SGEE_PEERS=1=[::1]:{}", node.cport),
                      std::format("SGEE_CONSENSUS_PORT={}", node.cport),
                      std::format("SGEE_QUEUE_PORT={}", node.qport),
                      std::format("SGEE_DATA_DIR={}", node.data_dir.string()),
                      "SGEE_SNAPSHOT_RETENTION_MS=3600000",
                      std::format("PORT={}", node.hport),
                  };
                  node.process = checks::Process::start(node_path, {}, node_env_vars, cluster.node_log(0))
                                     .value_or(checks::Process{});
                  t.expect(node.process.started(), "sgee_queue_node spawned");
                  if (!node.process.started()) {
                      return;
                  }

                  const bool led = cluster.await_leader(std::chrono::seconds(20)).has_value();
                  t.expect(led, "node self-elected leader within 20s");
                  if (!led) {
                      std::println("--- node.log ---\n{}", checks::read_file(cluster.node_log(0)));
                      return;
                  }

                  cluster.workers.push_back(
                      checks::Process::start(worker_path, {"--endpoint", cluster.endpoint(0), "--worker-id", "1"}, {}, cluster.worker_log(0))
                          .value_or(checks::Process{}));
                  cluster.workers.push_back(
                      checks::Process::start(worker_path, {"--endpoint", cluster.endpoint(0), "--worker-id", "2"}, {}, cluster.worker_log(1))
                          .value_or(checks::Process{}));
                  t.expect(cluster.workers[0].started() && cluster.workers[1].started(), "two workers spawned");

                  // --- coordinator: gRPC distributed run, num_workers=0 (remote workers only) --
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

                  auto exec_res = nimblecas::sgee_grpc_distributed_executor(
                      cfg, SgeeGrpcExecutorOptions{.endpoint = cluster.endpoint(0)});
                  t.expect(exec_res.has_value(), "gRPC distributed executor factory succeeds");
                  if (!exec_res.has_value()) {
                      return;
                  }
                  const auto dist = (*exec_res)->run(g);
                  t.expect(dist.has_value(), "distributed run completes without a transport abort");
                  if (!dist.has_value()) {
                      std::println("--- node.log ---\n{}", checks::read_file(cluster.node_log(0)));
                      std::println("--- worker1.log ---\n{}",
                                   checks::read_file(cluster.worker_log(0)));
                      return;
                  }
                  const auto& dist_res = *dist;

                  // --- THE ACCEPTANCE ASSERTION: bit-identical to serial -----------------------
                  t.expect(dist_res.outputs.size() == ser_res.outputs.size(), "outputs size match");
                  bool bit_identical = (dist_res.outputs.size() == ser_res.outputs.size());
                  for (std::size_t i = 0; bit_identical && i < dist_res.outputs.size(); ++i) {
                      bit_identical = results_equal(dist_res.outputs[i], ser_res.outputs[i]);
                  }
                  t.expect(bit_identical,
                           "THE ACCEPTANCE TEST: cross-process gRPC outputs are BIT-IDENTICAL to serial");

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

                  // Clean-teardown assertions (spec §5.1 step 9): stop the workers and node HERE and
                  // check that each exited with 0.
                  for (auto& w : cluster.workers) {
                      t.expect(w.stop() == 0,
                               "worker exited cleanly (status 0)");
                  }

                  // With the workers gone, this process does the work: the node names it.
                  auto port = GrpcBrokerPort::connect(cluster.endpoint(0), "", 5'000);
                  t.expect(port.has_value(), "a port of our own connects");
                  if (port.has_value()) {
                      const auto qid = (*port)->enqueue(ops::encode_i64(5), SgeePlacement::cpu, 3);
                      const auto lease = (*port)->lease(777, 10'000);
                      t.expect(qid.has_value() && lease.has_value() && lease->has_value() &&
                                   (*lease)->qid == *qid,
                               "worker 777 leases the task that was enqueued");
                      if (qid.has_value() && lease.has_value() && lease->has_value()) {
                          t.expect((*port)->completed_by(*qid) == 0U, "nobody has completed it yet");
                          t.expect((*port)->complete(*qid, (*lease)->token).has_value(), "complete");
                          t.expect((*port)->completed_by(*qid) == 777U, "completed_by names worker 777");
                          t.expect((*port)->completed_by(*qid + 1'000) == 0U, "no such task, no worker");
                      }
                  }
                  t.expect(node.process.stop() == 0,
                           "sgee_queue_node exited cleanly (status 0)");
                  (void)ids;
              })
        .test("run_completes_bit_identical_with_one_worker_killed_from_the_pool",
              [&](TestContext& t) {
                  // Resilience leg: spawn two workers, SIGKILL one, then run the diamond. The
                  // surviving worker completes every task and the outputs stay bit-identical,
                  // proving the coordinator tolerates a worker vanishing from the pool.
                  //
                  // HONESTY NOTE: the victim is killed BEFORE any task is enqueued, so it never
                  // holds a lease — this leg does NOT exercise the node's lease-expiry sweep. That
                  // path (a worker dying WITH a lease, the lease expiring, another worker picking it
                  // up) is covered deterministically in-process by the FakeBrokerPort
                  // organic-lease-expiry-retry test, and is SGEE's own autonomous behavior. Making
                  // it a real cross-process sweep test would require racing the kill against an
                  // in-flight lease; titling this leg as a sweep proof would be a false claim.
                  TaskRegistry ref_reg;
                  TaskGraph ref_g;
                  (void)ops::build_diamond(ref_reg, ref_g);
                  const auto ser = nimblecas::serial_executor();
                  const auto ser_res = ser->run(ref_g).value();

                  const auto ports = checks::free_ports(3);
                  if (ports.size() != 3) {
                      t.expect(false, "picked three free loopback ports");
                      return;
                  }
                  checks::Cluster cluster;
                  cluster.base_dir = checks::unique_directory("nc-grpc-it-fault");
                  auto& node = cluster.nodes.emplace_back();
                  node.cport = ports[0];
                  node.qport = ports[1];
                  node.hport = ports[2];
                  node.data_dir = cluster.base_dir;
                  std::error_code ec;
                  std::filesystem::create_directories(cluster.base_dir, ec);

                  const std::vector<std::string> node_env_vars{
                      "SGEE_NODE_ID=1",
                      std::format("SGEE_PEERS=1=[::1]:{}", node.cport),
                      std::format("SGEE_CONSENSUS_PORT={}", node.cport),
                      std::format("SGEE_QUEUE_PORT={}", node.qport),
                      std::format("SGEE_DATA_DIR={}", node.data_dir.string()),
                      "SGEE_SNAPSHOT_RETENTION_MS=3600000",
                      std::format("PORT={}", node.hport),
                  };
                  node.process = checks::Process::start(node_path, {}, node_env_vars, cluster.node_log(0))
                                     .value_or(checks::Process{});
                  if (!node.process.started() ||
                      !cluster.await_leader(std::chrono::seconds(20))) {
                      t.expect(false, "node came up and self-elected");
                      std::println("--- node.log ---\n{}", checks::read_file(cluster.node_log(0)));
                      return;
                  }

                  cluster.workers.push_back(
                      checks::Process::start(worker_path, {"--endpoint", cluster.endpoint(0), "--worker-id", "1"}, {}, cluster.worker_log(0))
                          .value_or(checks::Process{}));
                  cluster.workers.push_back(
                      checks::Process::start(worker_path, {"--endpoint", cluster.endpoint(0), "--worker-id", "2"}, {}, cluster.worker_log(1))
                          .value_or(checks::Process{}));

                  // SIGKILL worker 2 before enqueuing any work (a crashed worker in the pool).
                  if (cluster.workers.size() == 2 && cluster.workers[1].started()) {
                      cluster.workers[1].kill();
                  }

                  TaskRegistry reg;
                  TaskGraph g;
                  (void)ops::build_diamond(reg, g);
                  SgeeExecutorConfig cfg;
                  cfg.with_registry(reg)
                      .with_num_workers(0)
                      .with_poll_interval_ms(3)
                      .with_max_attempts(3)
                      .with_visibility_timeout_ms(30'000)
                      .with_run_deadline_ms(30'000);
                  auto exec_res = nimblecas::sgee_grpc_distributed_executor(
                      cfg, SgeeGrpcExecutorOptions{.endpoint = cluster.endpoint(0)});
                  if (!exec_res.has_value()) {
                      t.expect(false, "factory succeeds");
                      return;
                  }
                  const auto dist = (*exec_res)->run(g);
                  t.expect(dist.has_value(), "run completes with one worker down");
                  if (!dist.has_value()) {
                      return;
                  }
                  bool bit_identical = (dist->outputs.size() == ser_res.outputs.size());
                  for (std::size_t i = 0; bit_identical && i < dist->outputs.size(); ++i) {
                      bit_identical = results_equal(dist->outputs[i], ser_res.outputs[i]);
                  }
                  t.expect(bit_identical, "outputs bit-identical to serial with one worker killed");
              })
        .run();
}
