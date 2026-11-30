import numpy as np
from numpy.linalg import norm

def fw_step(u, G, lo, hi, L, gamma=1.0):
    field = G(u)
    z = np.where(field >= 0, lo, hi)
    p = z - u
    gap = field @ (-p)
    if gap == 0:
        return u.copy(), {"gap": gap, "stop": "gap = 0"}
    # z là một đỉnh hộp. Trên tia đi qua z, bước khả thi lớn nhất bằng 1.
    theta = min(1.0, gap / (2 * L * (p @ p)))
    v = u + theta * p
    g = G(v)
    if np.all(g == 0):
        return v, {"gap": gap, "v": v, "stop": "G(v) = 0"}
    delta = (g @ (u - v)) / (g @ g)
    u_next = np.clip(u - gamma * delta * g, lo, hi)
    return u_next, dict(z=z, p=p, gap=gap, theta=theta, v=v, delta=delta)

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
