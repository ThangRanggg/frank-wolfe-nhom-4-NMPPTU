"""Konnov với T_k = 0, tìm bước lùi và hiệu chỉnh chiếu Euclid.

Chuyển nguyên quy tắc từ notebook VD 4.2. Đây là bản minh họa của nhóm;
số vòng chưa khớp Bảng 1, không phải bản cài đặt đã xác nhận của tác giả.
"""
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
    if not 0 < alpha < 1 or not 0 < beta < 1 or not 0 < gamma < 2:
        raise ValueError("Cần 0 < alpha, beta < 1 và 0 < gamma < 2.")
    if not np.isfinite(theta0) or theta0 <= 0:
        raise ValueError("theta0 phải là số hữu hạn dương.")
    if not isinstance(max_backtrack, (int, np.integer)) or max_backtrack < 1:
        raise ValueError("max_backtrack phải là số nguyên dương.")
    u = np.asarray(u, dtype=float)
    field = G(u)
    z = U.lmo(field)
    p = z - u
    gap = float(field @ (-p))
    if gap <= 0:
        return u.copy(), {"gap": gap, "stop": "gap = 0"}

    theta = min(theta0, U.max_step(u, p))
    trials = []
    for _ in range(max_backtrack):
        v = u + theta * p
        if np.array_equal(v, u):
            break
        g = G(v)
        retained = float(g @ (-p)) / gap
        accepted = retained >= alpha
        trials.append((theta, retained, accepted))
        if accepted:
            delta = float(g @ (u - v)) / float(g @ g)
            u_new = U.project(u - gamma * delta * g)
            return u_new, dict(z=z, p=p, gap=gap, theta=theta, v=v,
                               delta=delta, trials=trials)
        theta *= beta
    raise RuntimeError("Tìm bước lùi không thu được điểm thăm dò có thể chấp nhận.")
