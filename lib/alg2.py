"""Thuật toán 2: Frank–Wolfe tăng cường hướng (VD 4.3–4.5)."""
import numpy as np

from .sets import Box, Simplex  # noqa: F401


def step(u, G, U, L, *, state=None,
         gamma=1.0, K=5, tau=0.9, delta=1e-3):
    """Thực hiện một vòng lặp.

    u      điểm lặp hiện tại u_k (ndarray)
    G      toán tử G(u)
    U      Box hoặc Simplex
    L      hằng số Lipschitz
    state  trạng thái giữa các vòng lặp (chỉ cần cho Yan)

    Trả về (u_moi, info). info chứa: z, p, gap, theta, v, delta, rho, m;
    info["stop"] nếu dừng sớm; info["state"] nếu thuật toán dùng state.
    """
    raise NotImplementedError
