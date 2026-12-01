"""Yan Thuật toán 3.1: Inertial Subgradient EG (VD 4.4, 4.5).
Ý nghĩa tham số cần đối chiếu tài liệu [18] trong bài báo."""
import numpy as np

from .sets import Box, Simplex  # noqa: F401


def step(u, G, U, L, *, state=None,
         theta0=0.1, tau=0.2, l=0.7, mu=0.91, gamma_F=1.7, theta_bar=0.6,
         rho=lambda k: 1 / (20 * k + 5)):
    """Thực hiện một vòng lặp.

    u      điểm lặp hiện tại u_k (ndarray)
    G      toán tử G(u)
    U      Box hoặc Simplex
    L      hằng số Lipschitz
    state  trạng thái giữa các vòng lặp (chỉ cần cho Yan)

    Trả về (u_moi, info). info chứa: state (u_truoc, k, ...);
    info["stop"] nếu dừng sớm; info["state"] nếu thuật toán dùng state.
    """
    raise NotImplementedError
