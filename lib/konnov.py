"""Konnov (2001) (VD 4.2, 4.3). Không dùng L."""
import numpy as np

from .sets import Box, Simplex  # noqa: F401


def step(u, G, U, L=None, *, state=None,
         alpha=0.5, beta=0.5, theta0=1.0, gamma=1.0, max_backtrack=60):
    """Thực hiện một vòng lặp.

    u      điểm lặp hiện tại u_k (ndarray)
    G      toán tử G(u)
    U      Box hoặc Simplex
    L      hằng số Lipschitz
    state  trạng thái giữa các vòng lặp (chỉ cần cho Yan)

    Trả về (u_moi, info). info chứa: z, p, gap, theta, v, trials;
    info["stop"] nếu dừng sớm; info["state"] nếu thuật toán dùng state.
    """
    raise NotImplementedError
