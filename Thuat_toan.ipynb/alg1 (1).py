"""
Thuật toán 1: Frank-Wolfe một hướng (chiếu hiệu chỉnh).
Mục 3.1, T.N. Hai và cộng sự (2026), CNSNS 163, 110854.

Chỉ import numpy; tập U là Box hoặc Simplex từ lib.sets (không cần import ở đây).
"""
import numpy as np


def step(u, G, U, L=None, *, state=None, gamma=1.0):
    """
    Một vòng lặp của Thuật toán 1. Trả về (u_new, info).

    Tham số riêng: gamma thuộc (0, 2) (tham số nới lỏng gamma_k, giữ hằng).
    `state` không dùng. L bắt buộc.

    info: z, p, gap, theta, v, delta
      - z    : nghiệm LMO, argmin <G(u), z>
      - p    : hướng Frank-Wolfe z - u
      - gap  : FW gap d = <G(u), u - z>
      - theta: cỡ bước có bảo vệ min(theta_bar, theta*)
      - v    : điểm thăm dò u + theta p
      - delta: tham số hiệu chỉnh <g, u - v> / ||g||^2, với g = G(v)
    Nếu dừng sớm, info có khóa "stop".
    """
    if L is None:
        raise ValueError("Thuật toán 1 cần hằng số Lipschitz L.")
    if not (0.0 < gamma < 2.0):
        raise ValueError(f"gamma phải thuộc (0, 2), nhận được {gamma}.")

    # Bước 1: tìm hướng Frank-Wolfe
    field = G(u)
    z = U.lmo(field)
    p = z - u
    gap = field @ (-p)
    if gap <= 0.0:                             # u là nghiệm của VI(G, U)
        return u.copy(), {"gap": gap, "stop": "gap = 0"}

    # Bước 2: cỡ bước có bảo vệ và thăm dò
    theta = min(U.max_step(u, p), gap / (2 * L * (p @ p)))
    v = u + theta * p
    g = G(v)
    if np.all(g == 0):                         # v là nghiệm của VI(G, U)
        return v, {"gap": gap, "v": v, "stop": "G(v) = 0"}

    # Bước 3: hiệu chỉnh và chiếu
    delta = (g @ (u - v)) / (g @ g)
    u_new = U.project(u - gamma * delta * g)
    return u_new, dict(z=z, p=p, gap=gap, theta=theta, v=v, delta=delta)
