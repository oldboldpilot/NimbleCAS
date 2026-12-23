# Data-locality scheduling: what it needs from the SGEE C ABI

**Author:** Olumuyiwa Oluwasanmi

ROADMAP §6.2 item 3 asks that "tasks are scheduled on nodes that already hold parent datasets
(e.g. a downstream matrix calculation is scheduled on the specific GPU holding the parent
matrix) to minimize inter-node TCP/IP or PCIe transfers."

**Half of it could not be built inside NimbleCAS**, and that half — a lease that filters on the
leader — landed in SGEE's C ABI at `6ec13bfc`. NimbleCAS now consumes it and routes by affinity
category end to end. Both blockers are now cleared (SGEE `4617a14cc` added the worker id that
completed a task). *Data* locality is still NOT done: what remains is step 3 inside the executor,
and step 4, the measurement.

This page records why data locality needed the `StochasticGraphExecutionEngine` C ABI, what that
ABI added, what NimbleCAS does with it, and what remains — so the rest can be picked up without
re-deriving any of it.

**Note on the C ABI.** NimbleCAS no longer uses SGEE's C ABI. It imports SGEE's C++23 modules
through the installed CMake package (see `../reference/taskdag_sgee.md`). The descriptions of the
C ABI under blocker 1 are history and are kept as written.

## The half that exists

The coordinator side is already in place and needs nothing new:

| Piece | Where | State |
| :--- | :--- | :--- |
| Per-task placement hook | `SgeeExecutorConfig::placement` | Consulted at **both** enqueue sites (initial dispatch and result-recovery re-enqueue) |
| Affinity categories | `taskdag_sched::Affinity`, `AffinityTable` | Present |
| Affinity → placement code | `taskdag_sched::to_placement` | Present |
| The connector | `taskdag_sgee::affinity_placement` | **Added in M8** — builds the placement function from an `AffinityTable` |
| ABI transport for the label | `sgee_broker_enqueue(..., int placement, ...)` → `sgee_broker_lease(..., int* out_placement, ...)` | Carries one placement value per task, end to end |

So a task can be labelled, and the label reaches the worker. What it cannot do is *change who
gets the task*.

## Blocker 1 — lease has no filter, so a worker cannot ask for its own work

`sgee_broker_lease` returns the **earliest pending task, unconditionally**:

```c
sgee_error_t sgee_broker_lease(sgee_task_broker_t* broker,
                               uint64_t worker_id, uint64_t timeout_ms,
                               uint64_t* out_task_id, uint64_t* out_token,
                               int* out_placement, uint32_t* out_attempt,
                               void** out_payload, size_t* out_payload_len);
```

There is no filter parameter. `out_placement` is *reported* after the choice is made, never used
to make it — and NimbleCAS's `CapiBrokerPort::lease` discards it entirely. A GPU-only task is
therefore leased by whichever worker asks first.

**Lease-then-hand-back is not a workaround**, for two structural reasons in the queue itself:

1. `lease()` has no skip, and `mark_requeued` re-inserts a task with its **original**
   `enqueue_time_ms` while the pending set orders by `(enqueue_time_ms, id)`. A released task
   goes straight back to the head, so the worker that cannot run it meets it again next poll
   and never reaches its own work.
2. `lease` is the **only** place `attempt` is incremented. Each hand-back spends one of the
   task's lives having executed nothing, so an idle worker polling a queue whose head belongs
   to a busy peer will dead-letter a perfectly good task within seconds.

Filtering has to happen **at the choice**, on the leader, before the task is picked.

### The good news: the core already does this

SGEE commit `28537cc5` ("Partition the lease by a payload filter, chosen on the leader") added
it everywhere **except** the C ABI:

| Layer | Status |
| :--- | :--- |
| `proto/task_queue.proto` — `bytes payload_filter = 3` in `LeaseRequest` | **done** |
| `TaskBroker::lease` / `InMemoryIndex::earliest_pending_matching` | **done** |
| `ReplicatedTaskBroker::lease` / `earliest_leasable_excluding` | **done** |
| `ReplicatedQueueRuntime` + driver | **done** |
| gRPC client `TaskQueueClient::lease` | **done** |
| gRPC server `TaskQueueService::Lease` (both branches) | **done** |
| Raft-replicated command shape | **unchanged, deliberately** — the proposal still names one task id, so an old node simply ignores the new proto field |
| **C ABI** | **done** — SGEE `main` @ `6ec13bfc` |

Semantics, confirmed in the code rather than the commit message: the filter selects the
earliest pending task whose payload **contains** those bytes — a raw unanchored byte-substring
search over the whole payload — applied on the leader before the choice. An **empty** filter
short-circuits to the existing head-of-line behaviour, bit-identical, which is what every
current caller sends. No match returns `QueueEmpty`.

### The change — **landed** (SGEE `main` @ `6ec13bfc`)

Additive only. Three new entry points beside the existing ones — never extra parameters on the
current symbols, which the Python `ctypes` layer and the nanobind bindings both call:

```c
sgee_error_t sgee_broker_lease_filtered(
    /* ...identical to sgee_broker_lease... */,
    const void* payload_filter, size_t payload_filter_len);   /* NULL iff len == 0 */

sgee_error_t sgee_replicated_broker_lease_filtered(/* ...same pattern... */);
sgee_error_t sgee_grpc_lease_filtered(/* ...same pattern... */);
```

Each shim already calls a function that accepts the filter as a defaulted parameter
(`TaskBroker::lease`, `ReplicatedTaskBroker::lease`, `TaskQueueClient::lease`), so the
substantive delta per entry point is **one argument on one call**. Factor each existing lease
body into a static helper taking a span; the old symbol passes `{}`.

Estimated surface: **~130–160 lines across 4 files**, all additive. **Actual: +250/−29 across
those 4 files plus `tests/CMakeLists.txt`**, and the three existing symbols are byte-for-byte
unchanged in behaviour — each now forwards to the shared helper with an empty span.

The caveat above was written down in the headers at the same time: a filtered lease returns
`SGEE_ERR_QUEUE_EMPTY` to mean *"nothing for you"*, not *"the queue is empty"*. Writing it up
also turned up a header claim that did not match the code — `sgee_replicated_broker_lease` was
documented as returning `SGEE_ERR_NOT_LEASED` when nothing is pending, but it maps `NotLeased →
SGEE_ERR_QUEUE_EMPTY`. Corrected in the same commit.

**How it is verified.** `tests/task_queue/capi_lease_filter_test.cpp` drives the new entry point
through the pure C surface only — it includes `sgee_capi.h`, imports no module, and compiles
with no module flags at all, which is the shim's actual contract. Mutating
`sgee_broker_lease_filtered` to ignore its filter — the shape lease-then-hand-back degenerates
to — fails 7 of its 25 checks, two of them the structural ones this page argues from: the
unmatched lease left the head `LEASED` rather than `PENDING`, and spent one of its attempts
having executed nothing. SGEE's suite is 78/78 with the test included.

## Blocker 2 — nothing reported which worker produced a result (CLEARED)

Before SGEE commit `4617a14cc` (2026-12-12), `worker_id` appeared in the C ABI **only as an input
to lease**, and no function returned it. The coordinator could not tell which node held a
parent's data, so a filtered lease alone did not give **data** locality. The earlier plan was an
out-parameter on the C ABI. That was not needed, because NimbleCAS no longer uses the C ABI.

**Cleared.** `4617a14cc` added `Task::completed_by`: the id of the worker that completed the task,
kept after completion. `BrokerPort::completed_by(qid)` returns that worker id, or 0 when no worker
is known to have completed the task (not completed, or no such task). It exists in the in-memory
`FakeBrokerPort`, in the in-process SGEE port (`src/taskdag_sgee/sgee_backend_broker.cpp`) and in
`GrpcBrokerPort` (`src/taskdag_sgee/sgee_backend_grpc.cpp`), which asks the node with `get_task`.

- `node_locality_tag(worker_id)` builds the routing tag for one worker.
- `node_locality_filter(worker_id)` builds the matching filter for the same worker.
- Test `node_level_data_locality_completed_by_and_filter` in `tests/taskdag_sgee_tests.cpp` uses
  `FakeBrokerPort`: worker 777 completes a parent, a child tagged for 777 is not leased by 888 and
  is leased by 777.
- `tests/taskdag_sgee_grpc_tests.cpp` checks `completed_by` over gRPC against a real single
  `sgee_queue_node`: 0 before completion, 777 after, 0 for an unknown id.

**Data locality is still not done.** The executor does not use any of this yet (see step 3 below).

Until the executor uses the producer, "data locality" in this codebase still means affinity
labelling. That distinction is why `affinity_placement` carries an explicit honesty note saying
that turning it on changes nothing today.

## The steps, and where each stands

1. ~~Extend `CapiBrokerPort` / `GrpcBrokerPort` to call the `_filtered` lease, with each worker
   passing a routing tag it is willing to serve.~~ **DONE.** `BrokerPort::lease_filtered` is the
   pure virtual; `lease` is now a non-virtual convenience that forwards with an empty span, so
   every existing caller is unchanged by construction. `CapiBrokerPort` and `GrpcBrokerPort`
   route an empty filter to the original symbol and a non-empty one to
   `sgee_broker_lease_filtered` / `sgee_grpc_lease_filtered`, both declared **weak**: linked
   against an older `.so` a filtered lease returns `not_implemented` rather than silently
   degrading to an unfiltered one — the fallback that would hand back exactly the wrong task.
   `FakeBrokerPort` implements the same predicate (`payload_matches_filter`) so the double and
   the real broker cannot drift, and `WorkerPumpConfig::payload_filter` carries a pump's tag.

   One degradation this canNOT catch, recorded because it is invisible: a *current* client shim
   against an *old gRPC server*. proto3 makes `payload_filter` a field an old node simply
   ignores, so the request succeeds and returns an unfiltered task. There is no version
   handshake. A mixed-version cluster is the one configuration where a filtered lease can still
   hand back work the filter excluded.
2. ~~Put that tag in the task payload where a substring match can find it.~~ **DONE.** The
   routing field is a **trailer**, not the reserved `u16` at offset 6 — two bytes are too few and
   too collidable for a substring search over arbitrary argument bytes:

   ```
   ... v1 task bytes ... || k_routing_magic (u32 LE) || tag bytes || tag_len (u32 LE)
   ```

   with the version stamped 2. The length goes **last** so the trailer is locatable from the end
   in constant time, which is what lets `decode_task` strip a suffix and then run the v1 parser
   completely unchanged.

   The memo-key question posed here was answered by keeping the routing field **out** of the key,
   and the cost of doing so turned out to be zero rather than a retired cache: the tag is not a
   member of `TaskEnvelope` at all, so `encode_task` is untouched and an untagged task still
   encodes byte-for-byte as it always did. The executor keys the memo and the dedup index on the
   **untagged** bytes and dispatches the **tagged** ones, so the same computation routed two ways
   is one cache entry. A pinned, hand-derived 39-byte vector in the test suite fails if the
   untagged encoding ever moves.

   `SgeeExecutorConfig::routing_tag` supplies the tag (consulted at **both** enqueue sites, like
   `placement`), `affinity_routing_tag` builds it from the same `AffinityTable` that
   `affinity_placement` uses, and a pump serves a category with
   `routing_filter(placement_tag(...))` — one function producing both the bytes written and the
   bytes searched for, so they cannot drift.
3. ~~Record the producing worker per completed task.~~ **DONE** on all three ports
   (`completed_by`, blocker 2 above). **Still open:** derive each child's tag from the producer of
   its heaviest parent. The executor does not call `completed_by`, and `SgeeExecutorConfig::routing_tag`
   receives the graph and the task id only, not the producers. A tag for a worker that has gone
   would leave the child waiting, since only that worker's filter matches, so a fallback has to be
   designed.
4. **Not done.** Measure it the way M6 and M7 were measured, with a pre-registered rule and a
   negative control — locality wins are highly sensitive to payload size and network cost, and it
   is entirely possible the answer is NEGATIVE on a single machine.

## Status

- **Blocker 1**: **CLEARED.** The filter reached SGEE's core in `28537cc5` and its C ABI in
  `6ec13bfc`; `sgee_broker_lease_filtered`, `sgee_replicated_broker_lease_filtered` and
  `sgee_grpc_lease_filtered` all export unmangled from the built shims.
- **Blocker 2**: **CLEARED.** SGEE `4617a14cc` added `Task::completed_by`, exposed as
  `BrokerPort::completed_by` on all three ports. The producer of a completed task is now
  reported. The executor does not use it yet.
- **NimbleCAS**: **consumes the filtered lease as of this commit** — step 1 above is done, with
  `payload_matches_filter`, `BrokerPort::lease_filtered`, both real ports, `FakeBrokerPort`, and
  `WorkerPumpConfig::payload_filter`. Verified by 7 tests (48 checks) in
  `tests/taskdag_sgee_tests.cpp`, which run in the DEFAULT build because they drive
  `FakeBrokerPort`; the SGEE=ON configuration passes 37/37 against the real `CapiBrokerPort`
  linked to SGEE `6ec13bfc`, and the full suite is 176/176.

  Those tests were mutation-checked rather than trusted. Making the predicate ignore its filter
  kills 6 of the 7; re-implementing the skip as **lease-then-hand-back** — spend an attempt, mark
  it leased — kills 5, including the end-to-end pump test. The one survivor of the first mutant
  is the empty-filter equivalence test, which is correct: "always match" *is* the right answer
  for an empty filter.

- **Affinity routing now works end to end.** Steps 1 and 2 are both done, so the chain
  *affinity table → routing tag → payload trailer → leader-side filter → pump* is closed. A GPU-only
  task waits for a GPU worker instead of being leased by whoever polls first. Configured with:

  ```cpp
  cfg.with_placement(affinity_placement(table))
     .with_routing_tag(affinity_routing_tag(table));
  pump.payload_filter = *routing_filter(placement_tag(SgeePlacement::gpu));
  ```

  Verified by 11 tests across `tests/taskdag_sgee_tests.cpp` and `tests/taskdag_sgee_memo_tests.cpp`,
  mutation-checked with six mutants — all killed. Two are worth recording because they are the ones
  that nearly escaped: keying the memo on the **dispatched** bytes (which silently gives every
  routing category its own private cache) is caught by exactly one test, written only after that
  mutant survived everything else; and changing `k_routing_magic` — an internally consistent,
  invisible wire-contract break — is caught only by the hand-pinned needle vector, the single
  assertion in the suite not derived from the implementation. An adversarial review found both the
  self-referential test and a comment that still described the pre-rewrite field order.

- **Still NOT data locality.** Routing is by *category* (`"cpu"`, `"gpu"`, …), not by *node*.
  What remains is step 3 inside the executor: deriving a child's tag from the node that produced
  its heaviest parent. The producer is now reported (blocker 2 is cleared), but the executor does
  not call `completed_by`. Step 4, the measurement, also remains.

- **Not yet measured.** Step 4 stands: no locality win is claimed anywhere, because none has been
  measured. Locality results are highly sensitive to payload size and network cost, and a NEGATIVE
  result on a single machine remains entirely plausible.

**What this does and does not buy.** *Affinity* routing: a worker can refuse work it cannot serve.
Not *data* locality — that still needs step 3 inside the executor, which the executor does not do
yet. `affinity_placement`'s honesty note has been narrowed rather than removed: **that function alone** still changes nothing, because the label still rides a
channel the filter cannot see and both real ports still discard `out_placement`. What changed is
that there is now a second half (`affinity_routing_tag`) that does enforce it.
