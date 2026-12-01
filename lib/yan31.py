"""Yan Thuật toán 3.1: Inertial Subgradient EG (VD 4.4, 4.5).
Ý nghĩa tham số cần đối chiếu tài liệu [18] trong bài báo."""
import numpy as np

from .sets import Box, Simplex  # noqa: F401

def step(u, G, U, L=None, *, state=None,
         theta0=0.1, tau=0.2, l=0.7, mu=0.91, gamma_F=1.7, theta_bar=0.6,
         rho=lambda k: 1 / (20 * k + 5),
         t=None, f=None, F=None, tol=1e-14):
    """Thực hiện một vòng lặp.

    u      điểm lặp hiện tại u_k (ndarray)
    G      toán tử G(u)
    U      Box hoặc Simplex
    L      hằng số Lipschitz (không dùng)
    state  None ở vòng đầu (khi đó u_0 = u_1 = u), sau đó là info["state"].
           Muốn chọn u_0 khác u_1: truyền state={"u_truoc": u_0}.
    rho    hàm k -> rho_k
    t      hàm k -> t_k; None: t_k = min(theta_bar, 1/((k+1)^2 ||u_k - u_{k-1}||))
    f, F   ánh xạ trong Step 3; None: f(x) = 0, F(x) = x
    tol    ngưỡng kiểm tra y_k = w_k

    Trả về (u_moi, info). info gồm w, y, z, theta, theta_next, m, state, stop.
    """
    u = np.asarray(u, dtype=float)
    state = state or {}
    u_prev = np.asarray(state.get("u_truoc", u), dtype=float)
    k = state.get("k", 1)
    theta = state.get("theta", theta0)

    # Step 1: quán tính và phép chiếu lên U
    diff = u - u_prev
    if t is not None:
        t_k = t(k)
    else:
        norm = np.linalg.norm(diff)
        t_k = min(theta_bar, 1 / ((k + 1) ** 2 * norm)) if norm > 0 else theta_bar
    w = u + t_k * diff
    Gw = np.asarray(G(w), dtype=float)
    y = U.project(w - theta * Gw)

    if np.linalg.norm(y - w) <= tol:  # y là nghiệm
        info = {"w": w, "y": y, "z": y.copy(), "theta": theta,
                "theta_next": theta, "m": 0, "stop": True,
                "state": {"u_truoc": u.copy(), "k": k + 1, "theta": theta}}
        return y.copy(), info

    # Step 2: chiếu lên nửa không gian T_k = {x : <d, x - y> <= 0}
    Gy = np.asarray(G(y), dtype=float)
    d = w - theta * Gw - y
    v = w - theta * Gy
    excess = np.dot(d, v - y)
    z = v - (excess / np.dot(d, d)) * d if excess > 0 and np.dot(d, d) > 0 else v

    # Step 3
    f_u = np.zeros_like(u) if f is None else np.asarray(f(u), dtype=float)
    F_z = z if F is None else np.asarray(F(z), dtype=float)
    rho_k = rho(k)
    u_new = rho_k * f_u + z - rho_k * gamma_F * F_z

    # Cập nhật theta theo (3) và (4)
    inner = np.dot(Gw - Gy, z - y)
    total = np.dot(w - y, w - y) + np.dot(z - y, z - y)
    theta1 = min(mu * total / (2 * inner), theta) if inner > 0 else theta
    m = 0
    while 2 * tau * l ** m * inner > mu * total:
        m += 1
    theta2 = min(tau * l ** m, theta)
    theta_next = float(min(theta1, theta2))

    info = {"w": w, "y": y, "z": z, "theta": theta,
            "theta_next": theta_next, "m": m, "stop": False,
            "state": {"u_truoc": u.copy(), "k": k + 1, "theta": theta_next}}
    return u_new, info
