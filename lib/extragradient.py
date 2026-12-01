"""Extragradient (VD 4.2). Không dùng L."""
import numpy as np

from .sets import Box, Simplex  # noqa: F401


def step(u, G, U, L=None, *, state=None,
         alpha=0.18):
    """Thực hiện một vòng lặp.

    u      điểm lặp hiện tại u_k (ndarray)
    G      toán tử G(u)
    U      Box hoặc Simplex
    L      hằng số Lipschitz
    state  trạng thái giữa các vòng lặp (chỉ cần cho Yan)

    Trả về (u_moi, info). info chứa: y;
    info["stop"] nếu dừng sớm; info["state"] nếu thuật toán dùng state.
    """
    raise NotImplementedError
