# `nimblecas.taskdag_sgee` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/taskdag_sgee/taskdag_sgee.cppm`

An SGEE-backed distributed `Executor` backend for [`nimblecas.taskdag`](taskdag.md),
implementing coordinator-side level scheduling over SGEE's task broker queue and an
out-of-band result channel.

```cpp
import nimblecas.taskdag_sgee;
```

Depends on [`core`](core.md) (`Result` / `MathError::distributed_error`) and
[`taskdag`](taskdag.md) (`TaskGraph`, `TaskRegistry`, `Executor`).

## Honesty boundary — transport vs math errors (Rule 32)

- **Math errors are data:** If a task's own `TaskFn` returns a `MathError` (e.g. `domain_error`),
  that error is captured as data in the `ResultEnvelope`, transmitted back to the coordinator,
  stored in `TaskRunResult::outputs`, and poisons downstream tasks with identical lowest-index
  origin rules and executed counts as `serial_executor()`.
- **Transport failures abort the whole run:** Any transport-class failure (missing result,
  DLQ/Dead state, payload exceeding the 64 MiB wire cap, envelope decode failure, registry
  fingerprint mismatch, or whole-run liveness deadline) aborts the entire `run()` with
  `MathError::distributed_error`. The executor **never** fabricates, patches, or partially
  returns outputs.
- **Determinism contract:** When `run()` succeeds, `TaskRunResult::outputs` is **bit-identical**
  to `serial_executor()->run(g)` on the same graph with the same registry. The distributed
  executor is a transport, not a recomputation.
- **Envelope argument semantics:** `TaskEnvelope::args` carries **bound literals
  first, followed by parent outputs in declared dependency order**. The worker pump
  passes `env.args` verbatim to the registered `TaskFn`, matching local execution bit-for-bit.

## Scope note (Part 1 vs Part 2)

- **Part 1 (SGEE-free Scaffolding):** The complete distributed executor seam (`SgeeDistributedExecutor`),
  envelope codec, worker pump (`run_worker_pump`), out-of-band result channel (`InMemoryResultChannel`),
  and deterministic in-memory `FakeBrokerPort` (with injectable hand clock for tests).
  Builds and tests with zero SGEE dependency.
- **Part 2 (SGEE in-process backend):** `CapiBrokerPort` wrapping SGEE's task broker behind `-DNIMBLECAS_SGEE=ON`.
  When enabled via `-DNIMBLECAS_SGEE=ON -DNIMBLECAS_SGEE_ROOT=/path/to/SGEE`, `sgee_distributed_executor`
  constructs a live `CapiBrokerPort` backed by a real SGEE durable WAL task broker.
  **WAL lifecycle (per-run brokers):** every `run()` on the returned executor opens a **fresh**
  `CapiBrokerPort` on a process-unique WAL file (`ncsgee-<epoch_ms>-<process_nonce>-<seq>.wal`
  under `wal_dir`). On a **successful** run the WAL is deleted; on a **failed** run it is retained
  for post-mortem inspection. Consecutive runs never share a queue, so an executor is **safe to
  reuse after a `run()` has failed** — the next run starts on a clean broker with no stale tasks.
  Broker-open failure surfaces at `run()` time as `MathError::distributed_error`; the factory
  validates configuration only (invalid config → `domain_error`) and does not itself open a broker.
- **Part 3 (Cross-process gRPC — `-DNIMBLECAS_SGEE_GRPC=ON`):** `GrpcBrokerPort` /
  `GrpcResultChannel` drive a **remote** `sgee_queue_node` over gRPC, so a coordinator process and
  its worker **processes** need not share a machine. This option is **independent** of
  `NIMBLECAS_SGEE` (enable either, both, or neither; the default build links honest stubs for both).
  It links **`SGEE::sgee`**, the same installed SGEE package that Part 2 uses.
  `sgee_grpc_distributed_executor(cfg, {endpoint})` opens a fresh `GrpcBrokerPort` + `GrpcResultChannel`
  pair per `run()` to `endpoint` (`"host:port"` of the node's queue port); `cfg.wal_dir` is **ignored**
  (the queue lives in the node's `SGEE_DATA_DIR`) and `num_workers == 0` is **valid** — it means "no
  in-process pumps; work is done by separate worker processes attached to the same endpoint".
  - **`sweep_expired` is a no-op** (returns 0): the queue node's driver sweeps expired leases
    autonomously, so the coordinator's per-tick sweep call is a free success and `now_ms` is inert.
  - **Result transport is the node's out-of-band, in-memory store** (never the broker WAL). It is
    **not durable**: a queue-node restart mid-run loses stored results, which the coordinator observes
    as `Completed`-but-absent and — per the honesty boundary below — turns into an honest whole-run
    `distributed_error` abort, never a fabricated value.
  - **Fencing tokens** cross the wire as the full `(local, term, index)` triple; the single-`u64`
    `BrokerPort` token is the `local` half, with `(term, index)` stashed per-qid and re-attached on
    `complete`/`fail`/`heartbeat` (only ever called by the process that leased).
  - **Serialization:** `GrpcBrokerPort`'s mutex is held across each RPC. The intended topology (one
    coordinator thread; each worker a separate process with its own port) never contends. The
    in-process-pump config (`num_workers > 0`) fully serializes its transport on that mutex and is a
    convenience, not a throughput path — use separate worker processes for parallelism.
- **Part 4 (Raft quorum + mTLS — same `-DNIMBLECAS_SGEE_GRPC=ON`):** the same two classes now
  address a **cluster** of `sgee_queue_node`s instead of a single node, so killing the leader no
  longer kills the run. Part 3's single-endpoint API is unchanged and still works verbatim — the
  ring below simply collapses to one node.
  - **Endpoint ring.** `GrpcBrokerPort::connect(vector<string> endpoints, ...)` opens **one client
    per endpoint up front** and shares them through a `GrpcEndpointRing` (the `GrpcResultChannel`
    for the same run shares the *same* ring, so both follow one another's failovers). An atomic
    `active_index` names the node currently believed to be leader.
  - **Following leadership.** A non-leader answers a write with a `StaleToken` rejection and names
    the leader it knows; the port reads that hint and
    rotates `active_index` to it. A hint outside the ring, or a plain transport failure, falls back
    to trying the next endpoint in order. `failover_rotations()` counts rotations, so a test can
    assert a failover **actually happened** rather than assuming one did.
  - **mTLS is opt-in and all-or-nothing.** `SgeeGrpcTlsOptions` carries `(ca_cert_path, cert_path,
    key_path)` plus an optional `target_name_override` for a certificate issued to a name the caller
    cannot resolve. An **empty** struct means plaintext; a **partially** filled one is refused, never
    silently downgraded. The node enforces the client side too — with
    `GRPC_SSL_REQUEST_AND_REQUIRE_CLIENT_CERTIFICATE_AND_VERIFY`, a client presenting no certificate
    is dropped at the transport (under TLS 1.3 this surfaces as a **connection teardown**, not a TLS
    alert, since the rejection is post-handshake).
  - **Bounded result recovery.** A result stored on a node that then lost leadership can be absent
    from the node now serving reads. `cfg.with_max_result_recoveries(n)` (**default 0 — off**) lets
    the coordinator re-enqueue such a task at most `n` times. The bound is the point: a genuinely
    lost result must end the run with `distributed_error`, not spin. `ResultChannel::try_get`
    exists so "not there" can be asked without being an error.
  - **What is still not durable:** the result store remains in-memory and per-node (Part 3). Raft
    replicates the *queue*, not the result store; recovery above is a best-effort re-execution of a
    task, which is safe precisely because execution is deterministic.

## Build recipe

Default build (OFF, SGEE-free scaffolding stub):
```bash
cmake -B build -GNinja
cmake --build build
```

### Installing SGEE for NimbleCAS

NimbleCAS imports SGEE's C++23 modules. It finds them through the package that `cmake --install` of SGEE writes; an SGEE build tree has no such package. NimbleCAS looks for it in the cache variable `NIMBLECAS_SGEE_PREFIX`, which defaults to `${NIMBLECAS_SGEE_ROOT}/install`. Configure SGEE with `-DCMAKE_INSTALL_PREFIX` set to the install directory, then run `cmake --build` and `cmake --install` on its build tree. The in-process backend without gRPC installs to `install-off` (see [Building SGEE without gRPC](#building-sgee-without-grpc-in-process-backend)). The gRPC build installs to `install` (see [Building SGEE with gRPC](#building-sgee-with-grpc)). Set `NIMBLECAS_SGEE_PREFIX` to the directory that was used.

A matching SGEE checkout needs:

- commit `46460dd6` or later, which added the install and export of the package;
- commit `4617a14cc` (2026-12-12) or later, which added `Task::completed_by`; both backends read it;
- `LeaseOutcome::token` in `sgee.runtime.task_queue.grpc_client`;
- gRPC code generated from the checkout's own `proto/task_queue.proto`. A build tree made before the last change to that file must be rebuilt.

On 2026-12-23, a fresh clone at `4617a14cc` failed at configure: its pinned commit `3a4294a0c99eb26630c26d4682b412c37ab92078` of cpp23-logger could not be checked out from the remote repository. To use a local copy of cpp23-logger, add `-DFETCHCONTENT_SOURCE_DIR_CPP23_LOGGER=/path/to/cpp23-logger` to the SGEE configure command.

NimbleCAS compiles SGEE's module interfaces again with its own `std` module and with `-fexperimental-library`; its `CMakeLists.txt` sets that on the imported target. The SGEE module interfaces read headers from the SGEE source tree and its build tree, so keep the checkout and its build tree (`build-off` or `build-grpc`) after the install.

The gRPC commands below use `P` for the gRPC install directory described in [Building SGEE with gRPC](#building-sgee-with-grpc). Pass `-DCMAKE_PREFIX_PATH="$P"` to NimbleCAS only when the SGEE in use was built with gRPC, because SGEE's package looks for gRPC and protobuf. Do not pass `-DCMAKE_DISABLE_FIND_PACKAGE_gRPC=ON` to NimbleCAS.

### Building SGEE without gRPC (in-process backend)

The in-process backend alone (`-DNIMBLECAS_SGEE=ON`) does not need gRPC. Build SGEE without it. Skip `scripts/build_deps_libcxx.sh` and `$P`. In the SGEE checkout:

```bash
cmake -B build-off -GNinja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER=clang++-23 -DCMAKE_C_COMPILER=clang-23 \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
  -DSGEE_USE_GRPC=OFF \
  -DLIBCXX_MODULES_PATH=/usr/lib/llvm-23/share/libc++/v1 \
  -DSGEE_BUILD_TESTS=OFF -DSGEE_BUILD_EXAMPLES=OFF -DSGEE_BUILD_BENCHMARKS=OFF \
  -DCMAKE_INSTALL_PREFIX="$PWD/install-off"
cmake --build build-off
cmake --install build-off
```

### In-process backend (`-DNIMBLECAS_SGEE=ON`)

```bash
cmake -B build -GNinja -DNIMBLECAS_SGEE=ON -DNIMBLECAS_SGEE_ROOT=/path/to/StochasticGraphExecutionEngine -DNIMBLECAS_SGEE_PREFIX=/path/to/StochasticGraphExecutionEngine/install-off
cmake --build build
```
This finds the installed SGEE package through `NIMBLECAS_SGEE_PREFIX` and links `SGEE::sgee`. The command above is for an SGEE built without gRPC. Add `-DCMAKE_PREFIX_PATH="$P"` only when the SGEE in use was built with gRPC, because its package then looks for gRPC and protobuf.

### gRPC backend (`-DNIMBLECAS_SGEE_GRPC=ON`)

This option is independent of `NIMBLECAS_SGEE`:

```bash
cmake -B build -GNinja -DNIMBLECAS_SGEE_GRPC=ON -DNIMBLECAS_SGEE_ROOT=/path/to/StochasticGraphExecutionEngine -DCMAKE_PREFIX_PATH="$P"
cmake --build build
```
Requires the SGEE package installed from a gRPC build, as described in [Building SGEE with gRPC](#building-sgee-with-grpc). Configuring NimbleCAS with this option against an SGEE built without gRPC is refused with `NIMBLECAS_SGEE_GRPC needs an SGEE that was built with gRPC`. `NIMBLECAS_SGEE_ROOT` is still needed: the gRPC tests start `${NIMBLECAS_SGEE_ROOT}/build-grpc/sgee_queue_node`. The cross-process integration test `taskdag_sgee_grpc_tests` runs only when `NIMBLECAS_SGEE_QUEUE_NODE` points at a built `sgee_queue_node` (else it CTest-skips, exit 77); CMake sets that variable from `NIMBLECAS_SGEE_ROOT`. It spawns the node + two worker processes and asserts bit-identity to `serial_executor`.

### Verified combinations

On 2026-12-23, with SGEE commit `4617a14cc`, clang 23 and libc++ under WSL, these builds configured and their tests passed:

- `-DNIMBLECAS_SGEE=ON` alone, against an SGEE built without gRPC.
- `-DNIMBLECAS_SGEE=ON` alone, `-DNIMBLECAS_SGEE_GRPC=ON` alone, and both together, against an SGEE built with gRPC.

`-DNIMBLECAS_SGEE_GRPC=ON` with an SGEE built without gRPC is refused when NimbleCAS is configured, with the message "NIMBLECAS_SGEE_GRPC needs an SGEE that was built with gRPC".

### Building SGEE with gRPC

SGEE needs gRPC v1.85.2 or later, built with libc++. An installed gRPC older than that, such as Ubuntu's 1.51.1, is ignored with a warning, and it is built against libstdc++ in any case. SGEE's script builds gRPC with libc++ and installs it to a prefix. Run it in the SGEE checkout:

```bash
DEPS_ROOT=/path/to/deps JOBS=6 scripts/build_deps_libcxx.sh grpc
```

The script installs to `$DEPS_ROOT/v1.85.2-absl20260817.0-pb36.2-v0.22.0`. The default `DEPS_ROOT` is `~/opt/sgee-deps`. The build took 32 minutes with 6 jobs.

Then, in the SGEE checkout, with `P` set to that install directory:

```bash
P=/path/to/deps/v1.85.2-absl20260817.0-pb36.2-v0.22.0
cmake -B build-grpc -GNinja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER=clang++-23 -DCMAKE_C_COMPILER=clang-23 \
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
  -DSGEE_USE_GRPC=ON \
  -DCMAKE_PREFIX_PATH="$P" -DgRPC_DIR="$P/lib/cmake/grpc" \
  -DCMAKE_CXX_FLAGS="-Wno-error=missing-template-arg-list-after-template-kw" \
  -DLIBCXX_MODULES_PATH=/usr/lib/llvm-23/share/libc++/v1 \
  -DSGEE_BUILD_TESTS=OFF -DSGEE_BUILD_EXAMPLES=OFF -DSGEE_BUILD_BENCHMARKS=OFF \
  -DCMAKE_RUNTIME_OUTPUT_DIRECTORY="$PWD/build-grpc" \
  -DCMAKE_INSTALL_PREFIX="$PWD/install"
cmake --build build-grpc
cmake --install build-grpc
```

The configure log of a usable tree contains these three lines:

```
-- SGEE: gRPC transport enabled (consensus + node-execution service)
-- SGEE: task-queue gRPC service enabled (proto/task_queue.proto)
-- SGEE: install/export enabled -- prefix <prefix>, package config in lib/cmake/SGEE
```

Each non-obvious flag earns its place:

- **`CMAKE_POLICY_VERSION_MINIMUM=3.5`** — vendored c-ares still calls
  `CMAKE_MINIMUM_REQUIRED(VERSION 3.1.0)`, which current CMake rejects outright.
- **`CMAKE_CXX_FLAGS=-Wno-error=missing-template-arg-list-after-template-kw`** — clang 23 reports a `template` keyword without an argument list as an error by default. The flag keeps it a warning.
- **`LIBCXX_MODULES_PATH`** — SGEE defaults to a clang-22 path; point it at the installed
  toolchain's `std.cppm` (`find /usr -name std.cppm`).
- **`CMAKE_RUNTIME_OUTPUT_DIRECTORY`** — the test `ENVIRONMENT` strings in `CMakeLists.txt`
  hardcode `${NIMBLECAS_SGEE_ROOT}/build-grpc/sgee_queue_node`, so the binary must land at the build
  root, not in a subdirectory.

The **cluster** test `taskdag_sgee_grpc_cluster_tests` (three legs: plaintext quorum, mTLS quorum,
leader-failover) additionally needs `NIMBLECAS_GEN_TEST_CERTS_SH` pointing at
`tests/gen_test_certs.sh`, which mints a throwaway CA plus server/client certificates **at run
time** — no certificate or key is ever committed (`*.pem`/`*.key`/`*.crt`/`*.csr`/`*.srl` are
gitignored). CTest wires all three variables automatically; running the binary by hand without them
skips (exit 77) or fails on the mTLS leg. It is marked `RUN_SERIAL` because it binds fixed ports and
counts node processes.

Each node in the quorum needs its own `SGEE_DATA_DIR` and the shared peer list, e.g.
`SGEE_NODE_ID=1`, `SGEE_PEERS=1=[::1]:7001,2=[::1]:7002,3=[::1]:7003`, `SGEE_CONSENSUS_PORT`,
`SGEE_QUEUE_PORT`, and — for TLS — the all-or-nothing triple `SGEE_TLS_CA_CERT` / `SGEE_TLS_CERT` /
`SGEE_TLS_KEY` (a partial triple is rejected by the node with `ConfigError::PartialTls`).

## API

All entry points live in namespace `nimblecas` and `nimblecas::sgee_bridge`, `[[nodiscard]]`.

| Type / Function | Signature / Description |
| :--- | :--- |
| `SgeePlacement` | `enum class { direct=0, cpu=1, gpu=2, docker=3, distributed=4, cloud=5 }` |
| `TaskEnvelope` | `struct { u64 registry_fp; string op_id; vector<Payload> args; }` — `args` carries bound literals prepended before parent outputs in declared dependency order. |
| `ResultEnvelope` | `struct { Status status; MathError math_err; double seconds; Payload bytes; }` |
| `encode_task` / `decode_task` | Binary codec framing `"NCDT"` (version 1 LE), capped at 64 MiB. |
| `encode_result` / `decode_result` | Binary codec framing `"NCRT"` (version 1 LE). |
| `ResultChannel` | Abstract out-of-band result store interface (`put`/`get` keyed by qid), plus `try_get` → `Result<optional<Payload>>` where **absence is not an error**. |
| `InMemoryResultChannel` | Mutex + hash map implementation of `ResultChannel`. |
| `BrokerPort` | Abstract queue interface (`enqueue`, `lease_filtered`, `lease`, `complete`, `fail`, `heartbeat`, `sweep_expired`, `state`). `lease_filtered` is the pure virtual; `lease` is a **non-virtual** forward with an empty filter, so an override cannot make the two disagree. |
| `FakeBrokerPort` | Deterministic in-memory `BrokerPort` with injectable hand clock. |
| `SgeeBrokerPort` | `class SgeeBrokerPort : public BrokerPort` — durable broker over SGEE's task queue with a WAL file (`NIMBLECAS_SGEE` only). `create(wal_path, vis_timeout_ms = 30000, max_attempts = 3)` returns `Result<unique_ptr<SgeeBrokerPort>>`; a failed open is `distributed_error`. `is_open()` is true while the port holds an open broker. |
| `RunTransport` | `struct { port, channel, owned_port, owned_channel, wal_path }` — the broker and result channel for one `run()`. The `owned_*` members keep per-run instances alive; `wal_path` empty means nothing on disk to reap. |
| `RunTransportFactory` | `function<Result<RunTransport>()>` — called once per run. It must return a fresh instance each time: reusing a WAL would replay an earlier run's tasks. An error aborts the run before any task is enqueued. |
| `CapiBrokerPort` | `class CapiBrokerPort : public BrokerPort` — wrapper over SGEE's task broker (`NIMBLECAS_SGEE` only). |
| `GrpcBrokerPort` | `class GrpcBrokerPort : public BrokerPort` — remote `sgee_queue_node` over gRPC (`NIMBLECAS_SGEE_GRPC` only). Two `connect` factories: `connect(endpoint, auth, deadline_ms)` (single node) and `connect(vector<endpoints>, auth, deadline_ms, tls)` (Raft ring). `failover_rotations()` reports how many times it followed leadership. |
| `GrpcResultChannel` | `class GrpcResultChannel : public ResultChannel` — the node's out-of-band result store over gRPC (`NIMBLECAS_SGEE_GRPC` only). Same two `connect` shapes; shares the port's `GrpcEndpointRing`. |
| `GrpcEndpointRing` | One open client per endpoint + atomic active index + rotation counter; shared (`shared_ptr`) by the port and channel of a run so both follow the same leader. |
| `SgeeGrpcTlsOptions` | `struct { string ca_cert_path, cert_path, key_path, target_name_override; }` — **all-or-nothing**: empty ⇒ plaintext, partial ⇒ rejected. |
| `SgeeGrpcExecutorOptions` | `struct { string endpoint; string auth_token; u64 rpc_deadline_ms; vector<string> endpoints; SgeeGrpcTlsOptions tls; }` — a non-empty `endpoints` supersedes `endpoint`. |
| `sgee_grpc_distributed_executor` | `auto sgee_grpc_distributed_executor(SgeeExecutorConfig, SgeeGrpcExecutorOptions) -> Result<unique_ptr<Executor>>` factory (cross-process; `wal_dir` ignored, `num_workers==0` valid). |
| `WorkerPumpConfig` | `struct { u64 worker_id; u64 lease_timeout_ms; u64 idle_backoff_ms; u64 heartbeat_every_ms; Payload payload_filter; }` — `payload_filter` empty (default) means "anything". Set it from `routing_filter(placement_tag(...))`, never by hand. |
| `routing_filter` | `(tag) -> Result<Payload>` — the exact trailer bytes `magic \|\| tag \|\| len`. Both the dispatcher and the pump go through it, so needle and haystack cannot drift. Empty tag ⇒ empty filter. |
| `with_routing_tag` | `(task_bytes, tag, max_bytes) -> Result<Payload>` — fluent; appends a routing trailer and stamps version 2. An **empty** tag returns the input byte-for-byte. **Replaces** an existing tag rather than stacking. |
| `routing_tag_of` | `(task_bytes) -> Result<Payload>` — the tag carried, empty if none, `syntax_error` if malformed. |
| `without_routing_tag` | `(task_bytes) -> Result<Payload>` — the inverse: the v1 bytes that are the **memo key**. |
| `placement_tag` | `(SgeePlacement) -> Payload` — the frozen ASCII wire name (`"cpu"`, `"gpu"`, …). Part of the dispatcher/pump contract; do not change one. |
| `affinity_routing_tag` | `(AffinityTable, fallback) -> function<Payload(const TaskGraph&, TaskId)>` — `affinity_placement`'s counterpart, built on top of it so the label and the tag agree by construction. |
| `payload_matches_filter` | `(payload, filter) -> bool` — raw **unanchored byte** substring test; an empty filter matches everything. Must agree with SGEE's `InMemoryIndex::earliest_pending_matching`; a `strstr`-shaped version would truncate binary envelopes at the first NUL. |
| `run_worker_pump` | Worker execution loop: lease → decode → registry lookup → invoke → put result → complete. |
| `SgeeExecutorConfig` | Config struct with fluent setters (`with_registry`, `with_num_workers`, `with_poll_interval_ms`, `with_max_result_recoveries`, etc.). |
| `SgeeDistributedExecutor` | `class SgeeDistributedExecutor : public Executor` — level-synchronous wavefront coordinator. |
| `sgee_distributed_executor` | `auto sgee_distributed_executor(SgeeExecutorConfig) -> Result<unique_ptr<Executor>>` factory. |

## Executor options and test hooks

### `SgeeExecutorConfig` options

Each option is set by a fluent `with_*` method on `SgeeExecutorConfig`. The default is the field's value before any setter is called.

| Setter | Default | Meaning |
| :--- | :--- | :--- |
| `with_wal_dir(path)` | empty | Directory for the per-run WAL files. It must not be empty for the SGEE factory. |
| `with_registry(r)` | none | The `TaskRegistry` the run looks up op IDs in. It is borrowed and must outlive the executor. |
| `with_visibility_timeout_ms(ms)` | 30000 | How long a leased task stays invisible before it can be leased again. |
| `with_max_attempts(a)` | 3 | Attempts allowed per task on the broker. |
| `with_run_deadline_ms(ms)` | 0 | Deadline for the whole run, in ms. 0 derives it from the graph's cost hints: 10 times the summed mean cost, at least 60 s and at most 30 days. |
| `with_routing_tag(f)` | none | Tag written into each dispatched task so that a pump's lease filter can find it. See the routing section below. |
| `with_placement(f)` | none | Placement label for each task. |
| `with_cost_ordering(bool)` | false | Turns on cost-based ordering of ready tasks. |
| `with_schedule_params(p)` | `ScheduleParams{}` | Parameters for the scheduler. Its `risk_lambda` defaults to 0.0 (pure LPT). |
| `with_cost_table(t)` | none | The `CostTable` the scheduler reads. It is borrowed. |

The memo and dedup options (`with_memo`, `with_dedup_identical_tasks`) are described in the memoization section above. `with_num_workers`, `with_poll_interval_ms` and `with_max_result_recoveries` are described in the API table.

### Test hooks on `FakeBrokerPort`

These members exist for tests. Production code should not call them.

| Hook | Purpose |
| :--- | :--- |
| `set_time_ms(now)`, `advance_time_ms(delta)` | Set or move the port's clock. |
| `inject_fault(op, count)` | Make the next `count` calls of `op` fail with `distributed_error`, without changing queue state. |
| `enqueue_count()` | Total number of tasks enqueued on this port. |
| `enqueued_payloads()` | Every enqueued payload, in order. |
| `heartbeat_count(qid)` | Number of successful heartbeats for a task. |
| `visibility_deadline_ms(qid)` | The current visibility deadline of a task. |
| `force_state(qid, state)` | Set a task's state directly. |

## Error model

| Condition | Error |
| :--- | :--- |
| Factory called when `NIMBLECAS_SGEE=OFF` | `MathError::not_implemented` |
| `sgee_grpc_distributed_executor` called when `NIMBLECAS_SGEE_GRPC=OFF` | `MathError::not_implemented` (valid config) / `domain_error` (invalid) |
| gRPC: `GetResult` returns `found=false` after `state()==completed` (node lost its store) | `MathError::distributed_error` (honest whole-run abort, never a fabricated value) |
| Cluster: result missing after a leadership change, `max_result_recoveries` exhausted | `MathError::distributed_error` (the bound exists so a lost result terminates rather than spins) |
| TLS requested but `SgeeGrpcTlsOptions` only partially filled | `MathError::domain_error` — never a silent downgrade to plaintext |
| Factory config invalid (null registry / empty `wal_dir` / zero workers / zero attempts / zero visibility timeout) | `MathError::domain_error` |
| Graph contains an unnamed closure task | `MathError::not_implemented` (before enqueue) |
| Graph names an OpId absent from the registry | `MathError::domain_error` (before enqueue) |
| Transport / WAL error, lost result, dead state, decode failure, fp mismatch | `MathError::distributed_error` (aborts whole run) |
| Task's own `TaskFn` returns `MathError E` | `outputs[id] = unexpected(E)` (bit-identical to serial) |

## Worked example — diamond DAG over `FakeBrokerPort`

```cpp
import std;
import nimblecas.core;
import nimblecas.taskdag;
import nimblecas.taskdag_sgee;

[[nodiscard]] auto encode_i64(std::int64_t v) -> Payload {
    const auto bytes = std::bit_cast<std::array<std::byte, sizeof(std::int64_t)>>(v);
    return Payload(bytes.begin(), bytes.end());
}
[[nodiscard]] auto decode_i64(std::span<const std::byte> p) -> std::int64_t {
    std::array<std::byte, sizeof(std::int64_t)> bytes{};
    std::ranges::copy(p, bytes.begin());
    return std::bit_cast<std::int64_t>(bytes);
}

using namespace nimblecas;

// 1. Populate TaskRegistry
TaskRegistry reg;
reg.register_op("test.const7/v1", [](auto) -> Result<Payload> { return encode_i64(7); });
reg.register_op("test.mul2/v1", [](auto ps) -> Result<Payload> { return encode_i64(decode_i64(ps[0]) * 2); });
reg.register_op("test.add3/v1", [](auto ps) -> Result<Payload> { return encode_i64(decode_i64(ps[0]) + 3); });
reg.register_op("test.add/v1", [](auto ps) -> Result<Payload> { return encode_i64(decode_i64(ps[0]) + decode_i64(ps[1])); });

// 2. Build named diamond DAG: A=7, B=14, C=10, D=24
TaskGraph g;
const auto a = g.add_named_task(reg, "test.const7/v1").value();
const auto b = g.add_named_task(reg, "test.mul2/v1", std::vector<TaskId>{a}).value();
const auto c = g.add_named_task(reg, "test.add3/v1", std::vector<TaskId>{a}).value();
const auto d = g.add_named_task(reg, "test.add/v1", std::vector<TaskId>{b, c}).value();

// 3. Wire FakeBrokerPort + InMemoryResultChannel + SgeeDistributedExecutor
FakeBrokerPort port;
InMemoryResultChannel results;
SgeeExecutorConfig cfg;
cfg.with_registry(reg).with_num_workers(2).with_poll_interval_ms(1);

SgeeDistributedExecutor dist_exec(cfg, port, results);
const auto res = dist_exec.run(g).value();

decode_i64(res.outputs[d.value].value()); // 24 — BIT-IDENTICAL to serial_executor()
```

## Content-addressed memoization (ROADMAP §6.2 item 2)

Two `SgeeExecutorConfig` switches, **both default off**, so an executor configured as before
behaves exactly as before:

| Setting | Effect |
| :--- | :--- |
| `.with_dedup_identical_tasks(bool)` | Collapses tasks byte-identical to one already dispatched **in this run**. Needs no table. |
| `.with_memo(DistributedMemo&)` | Consulted before every dispatch, published to after every collected result, so it memoizes **across runs**. Caller owns it; it must outlive the executor. |

They are tried in cost order — a map lookup, then a possible network round trip, then the whole
cluster — and the key is the canonical encoded `TaskEnvelope`, whose registry fingerprint retires
every entry automatically when the registry changes. See [`memo_dist`](memo_dist.md).

**What is preserved and what is not.** `TaskRunResult::outputs` stays **bit-for-bit identical**,
failed tasks included: a skipped task is a pure function of bytes that were computed anyway.
`executed` is **not** preserved and must not be — it counts tasks actually dispatched, which is
precisely the quantity these options reduce. Nothing else changes, including poisoning: an alias
or memo hit that carries a `MathError` records itself as its own failure origin, exactly as a
single-node executor would for the same computation.

**Only deterministic results are published.** `is_memoizable_status` admits `ok` and
`math_error`; `bridge_error` is refused, because it reports the state of the cluster at one
moment rather than a property of the input, and caching it would make one transient fault
permanent for every later lookup of those bytes.

Two implementation notes worth carrying forward, both recorded because getting them wrong is
silent. The run index maps a `ContentKey` to a **vector** of candidates matched on full bytes,
since two different tasks may share a fingerprint and collapsing them would return one task's
answer for another. And in-flight tasks are tracked in an explicit set rather than inferred from
`outputs`: `Result<Payload>` default-constructs to a **valid empty payload**, so an untouched
slot is indistinguishable there from a task that legitimately returned no bytes.

## Affinity → placement (ROADMAP §6.1 / §6.2 item 3)

```cpp declaration
auto affinity_placement(const AffinityTable& table,
                        SgeePlacement fallback = SgeePlacement::cpu)
    -> std::function<SgeePlacement(const TaskGraph&, TaskId)>;
```

Builds the `SgeeExecutorConfig::placement` function from a frozen per-op
[`AffinityTable`](taskdag_sched.md): `cpu_only` → `cpu`, `gpu_only` → `gpu`, `hybrid` → `cpu`.
An op absent from the table, and any **unnamed** closure task (which has no op id to look up),
take `fallback`.

**Precondition:** every `TaskId` passed to the returned function must have been issued by the
`TaskGraph` passed with it. The function forwards to `TaskGraph::op_id`, which is `assert`-guarded
only, and the canonical flags define `NDEBUG` — so in a shipping build an out-of-range id, or one
from a different graph, is an out-of-bounds read producing a `string_view` over garbage and a
silently wrong label.

The table is **copied** into the returned closure, not referenced. A placement function commonly
outlives the expression that built it, and a dangling `AffinityTable` would be silent wrong
routing rather than a crash.

> **⚠ `affinity_placement` on its own still changes nothing.** The label it produces rides
> `SgeePlacement`'s own `int` parameter from enqueue to lease — a channel the substring filter
> cannot see, and one that `CapiBrokerPort` and `GrpcBrokerPort` still **discard** on the way back
> (`BrokerPort::Lease` has no field to hold it). Set only `placement` and a GPU-only task is still
> leased by whichever worker asks first.
>
> **What enforces the label** is the pair below — `affinity_routing_tag` on the dispatcher and
> `routing_filter` on the pump — which put the same category into the payload *bytes*, where the
> leader acts on it before it chooses:
>
> ```cpp
> cfg.with_placement(affinity_placement(table))          // the label
>    .with_routing_tag(affinity_routing_tag(table));     // what actually routes
> // and on a GPU pump:
> pump.payload_filter = *routing_filter(placement_tag(SgeePlacement::gpu));
> ```
>
> Both halves are built from one `AffinityTable`, so they cannot disagree. Even together they buy
> *affinity* routing, not *data* locality. `BrokerPort::completed_by(qid)` returns the worker that
> completed a task (`0` if not yet completed or unavailable). `node_locality_tag(worker_id)` and
> `node_locality_filter(worker_id)` build a `"node:<worker_id>"` tag and its routing filter from a
> worker id, so a caller can pin a child to the worker that completed its parent. No coordinator code
> uses them yet; the only references are in the tests. See
> [sgee-locality-abi.md](../technical/sgee-locality-abi.md), blocker 2.

## Filtered lease (ROADMAP §6.2 item 3, blocker 1)

```cpp
// BrokerPort — lease_filtered is the pure virtual; lease is a NON-VIRTUAL forward.
virtual auto lease_filtered(std::uint64_t worker_id, std::uint64_t timeout_ms,
                            std::span<const std::byte> payload_filter)
    -> Result<std::optional<Lease>> = 0;

auto lease(std::uint64_t worker_id, std::uint64_t timeout_ms)   // == lease_filtered(.., {})
    -> Result<std::optional<Lease>>;
```

Leases the earliest pending task whose payload **contains** `payload_filter` as a raw, unanchored
byte substring. An **empty** filter short-circuits to the unfiltered head-of-line choice,
bit-identical to the behaviour that predates the parameter — which is what every current caller
sends. `WorkerPumpConfig::payload_filter` supplies a pump's own tag.

**The filter is applied at the choice, on the leader.** Lease-then-hand-back is not an equivalent
implementation: `mark_requeued` restores a task's *original* enqueue time, so a released task
returns to the head and the worker meets it again next poll; and `lease` is the only place
`attempt` is incremented, so every hand-back spends one of the task's lives having executed
nothing, dead-lettering good work within seconds.

**No match is not an error.** It returns `nullopt` — indistinguishable from an empty queue. A
worker cannot tell "nothing for me" from "nothing at all" and must treat neither as a reason to
stop polling. The corollary is a liveness hazard worth stating plainly: a pool of filtered pumps
must **collectively** cover every tag the graph can produce, or the run stalls until its deadline
rather than mis-routing.

**Version requirement.** The filtered lease needs an SGEE that includes the filtered-lease change
(SGEE `main` @ `6ec13bfc`). NimbleCAS compiles against the SGEE C++ modules, so an older SGEE does
not compile with NimbleCAS at all.

> **One degradation this cannot catch.** A *current* client against an *old gRPC server*:
> proto3 makes `payload_filter` a field an old node simply ignores, so the request succeeds and
> returns an **unfiltered** task. There is no version handshake. A mixed-version cluster is the
> one configuration where a filtered lease can still hand back work the filter excluded.

`FakeBrokerPort` implements the same predicate via the exported `payload_matches_filter`, so the
test double and the real broker cannot drift. The 7 tests covering this are mutation-checked:
ignoring the filter kills 6 of them, and re-implementing the skip as lease-then-hand-back kills 5,
including the end-to-end pump test.

Placement never affects results: `TaskRunResult::outputs` and `executed` are identical with and
without it, which is asserted directly in `tests/taskdag_sgee_tests.cpp`.

## Routing trailer (ROADMAP §6.2 item 3, step 2)

The filter searches payload **bytes**, so a routing tag has to be *in* the payload. It rides in a
trailer appended to the encoded task:

```
... v1 task bytes ... || k_routing_magic (u32 LE) || tag bytes || tag_len (u32 LE)
```

with the version at offset 4 stamped `2`. The length is written **last** so the trailer can be
located from the end of the payload in constant time; that is what lets a reader strip routing
without parsing the body, and why `decode_task` handles v2 by removing a suffix and then running
the v1 parser completely unchanged. No v1 offset moves and no v1 parsing rule is relaxed.

**The tag is not part of `TaskEnvelope`, deliberately.** `TaskEnvelope` is a task's *identity* —
registry fingerprint, op id, argument bytes — and where a computation runs is not part of what it
computes. Keeping the tag out of the struct is what makes the following true:

| Property | Why it holds |
| :--- | :--- |
| **No cache entry is retired.** | `encode_task` is untouched by routing; an untagged task encodes byte-for-byte as it did before the feature existed. A pinned, hand-derived 39-byte vector in the test suite fails if that ever stops being true. |
| **Routing does not partition the cache.** | The executor keys the memo and the dedup index on the **untagged** bytes and dispatches the **tagged** bytes. The same computation routed to `"cpu"` and to `"gpu"` is one memo entry. |
| **A worker sees the same task either way.** | `decode_task` of a tagged payload yields the identical `TaskEnvelope` the untagged payload does. |

`with_routing_tag` **replaces** an existing tag rather than stacking one — two trailers would make
a payload match two disjoint pools' filters, which is the mis-routing the field exists to prevent.

> **⚠ An accidental match is improbable, not impossible.** The filter runs on the leader over raw
> bytes and knows nothing of framing, so an **argument** whose bytes happen to contain the trailer
> sequence matches a filter looking for it. This is a mis-**routing** risk only: the worker decodes
> the envelope and executes what it actually says, so the answer is never wrong, only computed in
> the wrong place. `tests/taskdag_sgee_tests.cpp` asserts this behaviour directly rather than
> leaving it as a caveat — see `an_argument_that_mimics_a_routing_trailer_false_matches`.

The 11 tests covering this are mutation-checked. Dropping the tag in `with_routing_tag` kills 6;
keying the memo on the dispatched bytes kills exactly 1 (`a_memo_entry_survives_being_routed_somewhere_else`, which exists *because* that mutant survived everything else); stacking trailers
instead of replacing kills 1; collapsing `placement_tag` kills 2; making the trailer invisible to
readers kills 5. Changing `k_routing_magic` — an internally consistent, silent wire-contract break
— kills exactly 1, the hand-pinned needle vector, which is the only assertion in the suite not
derived from the implementation.

## See also

- [`nimblecas.taskdag`](taskdag.md) — local task-DAG scheduler.
- [`nimblecas.core`](core.md) — error handling model.
- [Documentation hub](../Index.md)
