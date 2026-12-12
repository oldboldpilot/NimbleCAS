"""Triton GPU kernels for nimblecas.special (DLMF special functions).

@author Olumuyiwa Oluwasanmi
"""

from __future__ import annotations

import torch
import triton
import triton.language as tl


@triton.jit
def _lambert_w0_kernel(
    x_ptr,
    out_ptr,
    status_ptr,
    n_elements,
    BLOCK_SIZE: tl.constexpr,
):
    pid = tl.program_id(0)
    offs = pid * BLOCK_SIZE + tl.arange(0, BLOCK_SIZE)
    mask = offs < n_elements
    x = tl.load(x_ptr + offs, mask=mask, other=0.0).to(tl.float64)

    inv_e = 0.36787944117144233
    e_val = 2.718281828459045
    valid = (x >= -inv_e) & (x == x)

    # Initial guess
    p = tl.sqrt(tl.maximum(0.0, 2.0 * (e_val * x + 1.0)))
    w_bp = -1.0 + p - (1.0 / 3.0) * p * p + (11.0 / 72.0) * p * p * p
    w_small = x / (1.0 + x)
    l1 = tl.log(tl.maximum(x, 1e-300))
    l2 = tl.log(tl.maximum(l1, 1e-300))
    w_large = l1 - l2 + l2 / tl.maximum(l1, 1e-300)

    w = tl.where(x < -0.15, w_bp, tl.where(x < 1.5, w_small, w_large))
    w = tl.where(x == 0.0, 0.0, tl.where(x == -inv_e, -1.0, w))

    for _ in range(16):
        ew = tl.exp(w)
        f = w * ew - x
        wp1 = w + 1.0
        denom = ew * wp1 - ((w + 2.0) * f) / (2.0 * wp1)
        w = tl.where(valid & (x != 0.0) & (x != -inv_e), w - f / denom, w)

    tl.store(out_ptr + offs, tl.where(valid, w, 0.0), mask=mask)
    tl.store(status_ptr + offs, tl.where(valid, 0, 1), mask=mask)


@triton.jit
def _erfi_series_kernel(
    x_ptr,
    out_ptr,
    n_elements,
    BLOCK_SIZE: tl.constexpr,
):
    pid = tl.program_id(0)
    offs = pid * BLOCK_SIZE + tl.arange(0, BLOCK_SIZE)
    mask = offs < n_elements
    x = tl.load(x_ptr + offs, mask=mask, other=0.0).to(tl.float64)

    x2 = x * x
    total = x
    term = x
    for k in range(1, 36):
        term = term * x2 / float(k)
        total = total + term / float(2 * k + 1)

    res = 1.1283791670955126 * total
    tl.store(out_ptr + offs, res, mask=mask)


@triton.jit
def _dawson_kernel(
    x_ptr,
    out_ptr,
    n_elements,
    BLOCK_SIZE: tl.constexpr,
):
    pid = tl.program_id(0)
    offs = pid * BLOCK_SIZE + tl.arange(0, BLOCK_SIZE)
    mask = offs < n_elements
    x = tl.load(x_ptr + offs, mask=mask, other=0.0).to(tl.float64)

    ax = tl.abs(x)
    sgn = tl.where(x < 0.0, -1.0, 1.0)
    # Rybicki sampling (h = 0.2, N = 18)
    h = 0.2
    n0 = 2.0 * tl.floor(0.5 * ax / h + 0.5)
    xp = ax - n0 * h
    e1v = tl.exp(2.0 * xp * h)
    e2 = e1v * e1v
    d1 = n0 + 1.0
    d2 = d1 - 2.0
    acc = tl.zeros_like(x)
    for i in range(18):
        t = float(2 * i + 1) * h
        c = tl.exp(-(t * t))
        acc = acc + c * (e1v / d1 + 1.0 / (d2 * e1v))
        d1 = d1 + 2.0
        d2 = d2 - 2.0
        e1v = e1v * e2

    rybicki = sgn * 0.5641895835477563 * tl.exp(-(xp * xp)) * acc

    # Small-|x| Maclaurin series
    x2 = x * x
    s_acc = tl.ones_like(x)
    s_term = tl.ones_like(x)
    for k in range(1, 14):
        s_term = s_term * (-2.0 * x2) / float(2 * k + 1)
        s_acc = s_acc + s_term
    mac = x * s_acc

    tl.store(out_ptr + offs, tl.where(ax <= 0.2, mac, rybicki), mask=mask)


def lambert_w0(x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    """Evaluate W_0(x) on CUDA/ROCm via Triton."""
    out = torch.empty_like(x, dtype=torch.float64)
    status = torch.empty(x.shape, dtype=torch.int32, device=x.device)
    n = x.numel()
    if n > 0:
        grid = (triton.cdiv(n, 256),)
        _lambert_w0_kernel[grid](x.contiguous(), out, status, n, BLOCK_SIZE=256)
    return out, status


def dawson(x: torch.Tensor) -> torch.Tensor:
    """Evaluate Dawson's integral D(x) via Triton."""
    out = torch.empty_like(x, dtype=torch.float64)
    n = x.numel()
    if n > 0:
        grid = (triton.cdiv(n, 256),)
        _dawson_kernel[grid](x.contiguous(), out, n, BLOCK_SIZE=256)
    return out


def erfi(x: torch.Tensor) -> torch.Tensor:
    """Evaluate erfi(x) via Triton."""
    out = torch.empty_like(x, dtype=torch.float64)
    n = x.numel()
    if n > 0:
        grid = (triton.cdiv(n, 256),)
        _erfi_series_kernel[grid](x.contiguous(), out, n, BLOCK_SIZE=256)
    return out
