import numpy as np
from numpy.linalg import norm

# ---------------- Thuật toán 2: thêm Truy đuổi hướng ----------------
def max_step(u, p, lo, hi):
    """theta_bar = sup{theta >= 0 : u + theta p thuộc hộp [lo, hi]}."""
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(p > 0, (hi - u) / p,
                     np.where(p < 0, (lo - u) / p, np.inf))
    return max(t.min(), 0.0)

def direction_pursuit(u, field, z, lo, hi, K, delta):
    """Vòng lặp trong: tổng hợp Delta xấp xỉ -G(u) từ các đỉnh của hộp."""
    target = -field
    align = lambda D: (target @ D) / (norm(field) * norm(D))
    Delta = np.zeros_like(u)
    r = target.copy()                      # phần dư r_m = -G(u) - Delta_m
    m = 0
    while m < K:
        v = z if m == 0 else np.where(r > 0, hi, lo)    # argmax <r_m, v>
        if m == 0:
            c = v - u
        else:                                           # c_m trong C_m
            c1, c2 = v - u, -Delta / norm(Delta)
            c = c1 if r @ c1 >= r @ c2 else c2
        cc, rc = c @ c, r @ c
        if cc < 1e-30 or rc <= 1e-15:
            break
        new = Delta + (rc / cc) * c                     # Delta_{m+1}
        if m >= 1 and align(new) - align(Delta) < delta:
            break
        Delta, r, m = new, target - new, m + 1
    return Delta, m

def boost_step(u, G, lo, hi, L, gamma=1.0, K=5, tau=0.9, delta=1e-3):
    field = G(u)
    z = np.where(field >= 0, lo, hi)
    p = z - u
    gap = field @ (-p)
    if gap == 0:
        return u.copy(), {"gap": gap, "stop": "gap = 0"}
    rho = gap / (norm(field) * norm(p))       # chỉ số thẳng hàng
    m = 0
    if rho < tau:                             # zíc-zắc -> truy đuổi hướng
        Delta, m = direction_pursuit(u, field, z, lo, hi, K, delta)
        if norm(Delta) > 0 and field @ (-Delta) > 0:
            p = Delta
            gap = field @ (-p)
    theta = min(max_step(u, p, lo, hi), gap / (2 * L * (p @ p)))
    v = u + theta * p
    g = G(v)
    if np.all(g == 0):
        return v, {"gap": gap, "v": v, "stop": "G(v) = 0"}
    delta_k = (g @ (u - v)) / (g @ g)
    u_next = np.clip(u - gamma * delta_k * g, lo, hi)
    return u_next, dict(z=z, p=p, gap=gap, theta=theta, v=v,
                        delta=delta_k, rho=rho, m=m)

def run(step, start, solution, tol, max_steps):
    path = [start.copy()]
    for _ in range(max_steps):
        if norm(path[-1] - solution) <= tol:
            break
        nxt, info = step(path[-1])
        path.append(nxt)
        if "stop" in info:
            break
    path = np.array(path)
    return path, norm(path - solution, axis=1)
