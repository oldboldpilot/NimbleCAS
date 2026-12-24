// NimbleCAS distributed modular polynomial GCD driver (Brown's modular GCD for Z[x]).
// @author Olumuyiwa Oluwasanmi
//
// Distributed driver and operation registration for Brown's modular GCD algorithm over
// univariate polynomials in Z[x]. Decomposes per-round GCD image evaluations into
// literal-bearing wavefront tasks scheduled across an abstract Executor seam (e.g.
// serial, local parallel, or SGEE distributed), collecting and merging the resulting
// modular images coordinator-locally via symmetric CRT and trial division verification.
//
// HONESTY BOUNDARY:
// - Exact and complete: returns the exact polynomial GCD or an honest MathError.
// - Bit-identical to the in-process modular_gcd and Polynomial::gcd references.
// - Returns MathError::not_converged if the prime budget is exhausted without
//   producing a trial-division-verified candidate.
// - Returns MathError::overflow if reconstructed coefficients or content scaling
//   exceed the int64 range.
// - Transport failures from the executor are propagated directly as
//   MathError::distributed_error without remapping into math errors.
// - NEVER returns an unverified or approximate candidate.

export module nimblecas.modgcd_dist;

import std;
import nimblecas.core;
import nimblecas.polynomial;
import nimblecas.bigint;
import nimblecas.numbertheory;
import nimblecas.taskdag;
import nimblecas.modgcd;

export namespace nimblecas {

// Registers the modgcd image task op ("nimblecas.modgcd.image/v1") into reg.
[[nodiscard]] auto register_modgcd_ops(TaskRegistry& reg) -> Result<void>;

// Distributed driver for Brown's modular GCD over Z[x], executed over an abstract Executor.
[[nodiscard]] auto modular_gcd_with(const Polynomial& a, const Polynomial& b,
                                    Executor& exec, const TaskRegistry& reg,
                                    std::size_t max_primes = k_default_prime_budget)
    -> Result<Polynomial>;

}  // namespace nimblecas
