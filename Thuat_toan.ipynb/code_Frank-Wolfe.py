import numpy as np
from numpy.linalg import norm

# ---------------- FRANK-WOLFE TỔNG QUÁT ----------------

def fw_step_generic(u, G, L, lmo, proj, gamma=1.0):
    """
    1 bước lặp Frank-Wolfe tổng quát trên tập lồi C bất kỳ.
    - lmo(g): Hàm Linear Minimization Oracle, trả về argmin_{z in C} <g, z>
    - proj(x): Phép chiếu điểm x lên tập C
    """
    field = G(u)
    
    # 1. Giải bài toán con tuyến tính trên tập lồi C (LMO)
    z = lmo(field)
    p = z - u
    
    # 2. Tính khoảng bù Frank-Wolfe (Gap)
    gap = field @ (-p)
    if gap <= 0:
        return u.copy(), {"gap": gap, "stop": "gap <= 0"}
    
    # 3. Tính độ dài bước di chuyển theta
    theta = min(1.0, gap / (2 * L * (p @ p)))
    v = u + theta * p
    
    # 4. Kiểm tra điều kiện dừng tại v
    g = G(v)
    if np.all(g == 0):
        return v, {"gap": gap, "v": v, "stop": "G(v) = 0"}
    
    # 5. Cập nhật bước nghiêng (gradient step) và chiếu về tập C
    delta = (g @ (u - v)) / (g @ g)
    u_next = proj(u - gamma * delta * g)
    
    return u_next, dict(z=z, p=p, gap=gap, theta=theta, v=v, delta=delta)


def run(step, start, solution, tol, max_steps):
    """Vòng lặp thực thi thuật toán."""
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
