import numpy as np
from numpy.linalg import norm

# ----------- FRANK-WOLFE TĂNG CƯỜNG -----------

def direction_pursuit_generic(u, field, z_init, lmo, K, delta):
    """
    Vòng lặp trong: Truy đuổi hướng tổng quát sử dụng LMO của tập C.
    """
    target = -field
    align = lambda D: (target @ D) / (norm(field) * norm(D))
    
    Delta = np.zeros_like(u)
    r = target.copy()
    m = 0
    
    while m < K:
        # Chọn hướng nguyên tử c_m thông qua LMO với trường phần dư -r
        v = z_init if m == 0 else lmo(-r)
        
        if m == 0:
            c = v - u
        else:
            c1 = v - u
            c2 = -Delta / norm(Delta) if norm(Delta) > 0 else c1
            c = c1 if r @ c1 >= r @ c2 else c2
            
        cc, rc = c @ c, r @ c
        if cc < 1e-30 or rc <= 1e-15:
            break
            
        new = Delta + (rc / cc) * c
        if m >= 1 and align(new) - align(Delta) < delta:
            break
            
        Delta, r, m = new, target - new, m + 1
        
    return Delta, m


def boost_step_generic(u, G, L, lmo, proj, gamma=1.0, K=5, tau=0.9, delta=1e-3):
    """
    1 bước lặp Boosted (Direction Pursuit) tổng quát trên tập C bất kỳ.
    """
    field = G(u)
    
    # 1. Tìm điểm cực biên cơ bản thông qua LMO
    z = lmo(field)
    p = z - u
    
    gap = field @ (-p)
    if gap <= 0:
        return u.copy(), {"gap": gap, "stop": "gap <= 0"}
    
    # 2. Kiểm tra chỉ số thẳng hàng rho để kích hoạt Direction Pursuit
    rho = gap / (norm(field) * norm(p))
    m = 0
    
    if rho < tau:
        Delta, m = direction_pursuit_generic(u, field, z, lmo, K, delta)
        if norm(Delta) > 0 and field @ (-Delta) > 0:
            p = Delta
            gap = field @ (-p)
            
    # 3. Tính theta (độ dài bước di chuyển hướng p)
    theta = min(1.0, gap / (2 * L * (p @ p)))
    v = u + theta * p
    
    g = G(v)
    if np.all(g == 0):
        return v, {"gap": gap, "v": v, "stop": "G(v) = 0"}
    
    # 4. Cập nhật u_next và chiếu về tập C bằng toán tử Proj
    delta_k = (g @ (u - v)) / (g @ g)
    u_next = proj(u - gamma * delta_k * g)
    
    return u_next, dict(z=z, p=p, gap=gap, theta=theta, v=v, delta=delta_k, rho=rho, m=m)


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
