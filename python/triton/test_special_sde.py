"""Verification script for Triton nimblecas.special and nimblecas.sde kernels.

@author Olumuyiwa Oluwasanmi
"""

from __future__ import annotations

import math
import torch

from special_eval import dawson, erfi, lambert_w0
from sde_step import sde_gbm_terminal


def main() -> None:
    if not torch.cuda.is_available():
        print("CUDA/ROCm device unavailable; skipping Triton runtime check.")
        return

    xs = torch.tensor([0.0, math.e, -1.0 / math.e], dtype=torch.float64, device="cuda")
    w, status = lambert_w0(xs)
    assert torch.all(status == 0)
    assert torch.allclose(w, torch.tensor([0.0, 1.0, -1.0], dtype=torch.float64, device="cuda"), atol=1e-12)

    d = dawson(torch.tensor([1.0], dtype=torch.float64, device="cuda"))
    assert abs(d.item() - 0.5380795069127684) < 1e-12

    e = erfi(torch.tensor([1.0], dtype=torch.float64, device="cuda"))
    assert abs(e.item() - 1.6504257587975429) < 1e-11

    terms = sde_gbm_terminal(1.0, 0.05, 0.2, 1.0, 100, 16384, seed=42, scheme=2)
    assert abs(terms.mean().item() - math.exp(0.05)) < 0.02
    print("Triton special + SDE checks passed.")


if __name__ == "__main__":
    main()
