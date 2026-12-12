"""Triton GPU kernels for nimblecas.sde (Euler-Maruyama, Milstein, Weak Platen RK2).

@author Olumuyiwa Oluwasanmi
"""

from __future__ import annotations

import torch
import triton
import triton.language as tl


@triton.jit
def _splitmix64_tl(x):
    x = x + 0x9E3779B97F4A7C15
    z = x
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ^ (z >> 27)) * 0x94D049BB133111EB
    return z ^ (z >> 31)


@triton.jit
def _sde_terminal_kernel(
    out_ptr,
    model: tl.constexpr,
    scheme: tl.constexpr,
    x0: float,
    p1: float,
    p2: float,
    p3: float,
    T: float,
    steps: int,
    paths: int,
    seed: int,
    BLOCK_SIZE: tl.constexpr,
):
    pid = tl.program_id(0)
    offs = pid * BLOCK_SIZE + tl.arange(0, BLOCK_SIZE)
    mask = offs < paths

    # Deterministic per-path Philox normal stream
    dt = T / float(steps)
    sqrt_dt = tl.sqrt(dt)
    x = tl.full([BLOCK_SIZE], x0, dtype=tl.float64)

    for step in range(steps):
        u1 = tl.rand(seed, offs * 2 + step * 2 * paths).to(tl.float64)
        u2 = tl.rand(seed, offs * 2 + step * 2 * paths + 1).to(tl.float64)
        u1 = tl.maximum(u1, 1e-300)
        z = tl.sqrt(-2.0 * tl.log(u1)) * tl.cos(6.283185307179586 * u2)
        dw = sqrt_dt * z

        if model == 0:  # GBM: a = mu*x, b = sigma*x, b' = sigma
            ax = p1 * x
            bx = p2 * x
            bpx = p2
        else:  # OU: a = kappa*(theta - x), b = sigma, b' = 0
            ax = p1 * (p2 - x)
            bx = p3
            bpx = 0.0

        if scheme == 0:
            x = x + ax * dt + bx * dw
        elif scheme == 1:
            x = x + ax * dt + bx * dw + 0.5 * bx * bpx * (dw * dw - dt)
        else:
            ups = x + ax * dt + bx * dw
            a_ups = (p1 * ups) if model == 0 else (p1 * (p2 - ups))
            u_plus = x + ax * dt + bx * sqrt_dt
            u_minus = x + ax * dt - bx * sqrt_dt
            b_plus = (p2 * u_plus) if model == 0 else p3
            b_minus = (p2 * u_minus) if model == 0 else p3
            x = (
                x
                + 0.5 * (a_ups + ax) * dt
                + 0.25 * (b_plus + b_minus + 2.0 * bx) * dw
                + 0.25 * (b_plus - b_minus) * (dw * dw - dt) / sqrt_dt
            )

    tl.store(out_ptr + offs, x, mask=mask)


def sde_gbm_terminal(
    x0: float,
    mu: float,
    sigma: float,
    T: float,
    steps: int,
    paths: int,
    seed: int = 1,
    scheme: int = 0,
    device: str = "cuda",
) -> torch.Tensor:
    """Simulate `paths` GBM terminal values on GPU via Triton (scheme: 0=EM, 1=Milstein, 2=RK2)."""
    out = torch.empty((paths,), dtype=torch.float64, device=device)
    if paths > 0:
        grid = (triton.cdiv(paths, 256),)
        _sde_terminal_kernel[grid](
            out, model=0, scheme=scheme, x0=x0, p1=mu, p2=sigma, p3=0.0,
            T=T, steps=steps, paths=paths, seed=seed, BLOCK_SIZE=256,
        )
    return out
