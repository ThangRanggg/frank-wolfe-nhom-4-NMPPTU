import numpy as np
from numpy.linalg import norm

# ---------------- Thuật toán 2: Thêm Truy đuổi hướng ----------------
def max_step(u, p, lo, hi):
    """
    Tính bước nhảy tối đa theta_bar sao cho u + theta * p vẫn thuộc hình hộp [lo, hi].
    theta_bar = sup{theta >= 0 : u + theta * p thuộc [lo, hi]}
    """
    # Tránh cảnh báo chia cho 0 hoặc vô cùng khi p = 0
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(p > 0, (hi - u) / p,
                     np.where(p < 0, (lo - u) / p, np.inf))
    return max(t.min(), 0.0)

def direction_pursuit(u, field, z, lo, hi, K, delta):
    """
    Vòng lặp trong (Inner loop): Tổng hợp Delta xấp xỉ hướng -G(u) 
    bằng tổ hợp các đỉnh của hình hộp để khắc phục hiện tượng zíc-zắc.
    """
    target = -field                        # Mục tiêu là hướng ngược lại của trường vector -G(u)
    align = lambda D: (target @ D) / (norm(field) * norm(D)) # Hàm đo chỉ số thẳng hàng (góc cosin)
    
    Delta = np.zeros_like(u)               # Hướng cải tiến được tổng hợp
    r = target.copy()                      # Phần dư r_m = -G(u) - Delta_m
    m = 0                                  # Đếm số bước lặp vòng trong
    
    while m < K:
        # Bước m = 0: chọn đỉnh z ban đầu; m > 0: chọn đỉnh v tối ưu theo phần dư r
        v = z if m == 0 else np.where(r > 0, hi, lo)
        
        if m == 0:
            c = v - u
        else:
            # Chọn hướng c1 hoặc c2 tùy theo hướng nào thẳng hàng hơn với r
            c1, c2 = v - u, -Delta / norm(Delta)
            c = c1 if r @ c1 >= r @ c2 else c2
            
        cc, rc = c @ c, r @ c
        # Dừng vòng lặp nếu hướng c quá nhỏ hoặc r vuông góc với c
        if cc < 1e-30 or rc <= 1e-15:
            break
            
        # Cập nhật Delta_{m+1} bằng phép chiếu vuông góc
        new = Delta + (rc / cc) * c
        
        # Dừng sớm nếu chỉ số thẳng hàng cải thiện không đáng kể (nhỏ hơn delta)
        if m >= 1 and align(new) - align(Delta) < delta:
            break
            
        Delta, r, m = new, target - new, m + 1
        
    return Delta, m

def boost_step(u, G, lo, hi, L, gamma=1.0, K=5, tau=0.9, delta=1e-3):
    """
    Thực hiện 1 bước lặp cải tiến (Boost step) có tích hợp Truy đuổi hướng.
    """
    # 1. Tính giá trị trường vectơ tại u
    field = G(u)
    
    # 2. Tìm đỉnh z cơ bản của Frank-Wolfe
    z = np.where(field >= 0, lo, hi)
    p = z - u
    
    # 3. Tính khoảng bù Frank-Wolfe gap
    gap = field @ (-p)
    if gap == 0:
        return u.copy(), {"gap": gap, "stop": "gap = 0"}
    
    # 4. Tính chỉ số thẳng hàng rho
    rho = gap / (norm(field) * norm(p))
    m = 0
    
    # 5. Nếu rho < tau (xảy ra hiện tượng zíc-zắc), kích hoạt thuật toán Truy đuổi hướng
    if rho < tau:
        Delta, m = direction_pursuit(u, field, z, lo, hi, K, delta)
        # Nếu tổng hợp được hướng Delta tốt, cập nhật lại p và gap
        if norm(Delta) > 0 and field @ (-Delta) > 0:
            p = Delta
            gap = field @ (-p)
            
    # 6. Tính bước nhảy theta tối đa khả thi trong hình hộp
    theta = min(max_step(u, p, lo, hi), gap / (2 * L * (p @ p)))
    
    # 7. Tính điểm v = u + theta * p
    v = u + theta * p
    g = G(v)
    
    if np.all(g == 0):
        return v, {"gap": gap, "v": v, "stop": "G(v) = 0"}
    
    # 8. Tính kích thước bước di chuyển delta_k
    delta_k = (g @ (u - v)) / (g @ g)
    
    # 9. Cập nhật u_next và chiếu về hình hộp [lo, hi]
    u_next = np.clip(u - gamma * delta_k * g, lo, hi)
    
    return u_next, dict(z=z, p=p, gap=gap, theta=theta, v=v,
                        delta=delta_k, rho=rho, m=m)

def run(step, start, solution, tol, max_steps):
    """
    Hàm thực thi vòng lặp tương tự như Thuật toán 1.
    """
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
