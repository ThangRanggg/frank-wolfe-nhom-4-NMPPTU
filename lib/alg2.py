"""
Thuật toán 2: Frank-Wolfe tăng cường hướng (Truy đuổi hướng).

Khác Thuật toán 1 (alg1): khi hướng Frank-Wolfe thẳng hàng kém với -G(u)
(rho < tau), chạy tối đa K vòng lặp trong để tổng hợp hướng tốt hơn.
"""
import numpy as np


def _direction_pursuit(u, field, z, U, K, delta):
    """
    Vòng lặp trong "Truy đuổi hướng": dựng Delta_m xấp xỉ dần -G(u).

        r_0 = -G(u), Delta_0 = 0
        c_m  thuộc argmax <r_m, c> trên C_m = {v_m - u, -Delta_m/||Delta_m||}
        lambda_m = <r_m, c_m> / ||c_m||^2
        Delta_{m+1} = Delta_m + lambda_m c_m,  r_{m+1} = -G(u) - Delta_{m+1}

    Dừng khi độ thẳng hàng h(Delta) cải thiện ít hơn `delta` hoặc đủ K vòng.
    Trả về (Delta, m); Delta = 0 nếu không sinh được hướng.
    """
    target = -field
    norm_field = np.linalg.norm(field)

    def align(p):                      # h(p) = <-G(u), p> / (||G(u)|| ||p||)
        return (target @ p) / (norm_field * np.linalg.norm(p))

    Delta = np.zeros_like(u)
    r = target.copy()
    m = 0
    while m < K:
        # m = 0 dùng lại z từ Bước 1; m >= 1: argmax <r, v> = argmin <-r, v>
        v = z if m == 0 else U.lmo(-r)
        if m == 0:
            c = v - u
        else:
            c_toward = v - u
            c_away = -Delta / np.linalg.norm(Delta)
            c = c_toward if r @ c_toward >= r @ c_away else c_away
        cc, rc = c @ c, r @ c
        if cc <= 1e-30 or rc <= 1e-15:        # không còn hướng cải thiện
            break
        new = Delta + (rc / cc) * c
        if m >= 1 and align(new) - align(Delta) < delta:
            break                              # giữ Delta_m
        Delta, r, m = new, target - new, m + 1
    return Delta, m

def direction_pursuit_scaled(u, G_u, z, U, K=5, delta=0.01, T=None):
    """
    Truy đuổi hướng với hệ số đã căn chỉnh:
        lambda_m = <r_m, c_m> / (T ||c_m||),   T = 2 M_U,  M_U = sup_{x in U} ||x||.
    - Bước tiến (c = v_m - u):  ||c_m|| <= 2 M_U = T  =>  ||r_m|| giảm ngặt.
    - Bước co   (c = -Delta/||Delta||): lambda = min{<r,c>/T, <r,c>, ||Delta||}
      để ||r_m|| vẫn giảm và các hệ số của (v_i - u) không âm.
    - Lambda = tổng hệ số của các (v_i - u):  u + Delta/Lambda thuộc U
      => theta_bar(Delta) >= 1/Lambda >= T/(K ||G(u)||).
    Trả về (Delta, m, Lambda).
    """
    if T is None:
        T = 2.0 * float(U.M_U)
    norm_Gu = float(np.linalg.norm(G_u))
    r = -G_u.copy()
    c0 = z - u
    n0, rc0 = float(np.linalg.norm(c0)), float(np.dot(r, c0))
    if n0 <= 1e-15 or rc0 <= 1e-15:
        return np.zeros_like(u), 0, 0.0
    lam0 = rc0 / (T * n0)
    Delta, Lam = lam0 * c0, lam0
    r = -G_u - Delta

    m = 1
    while m < K:
        v_m = U.lmo(-r)
        c_forward = v_m - u
        nD = float(np.linalg.norm(Delta))
        c_shrink = -Delta / nD
        shrink = float(np.dot(r, c_shrink)) > float(np.dot(r, c_forward))
        c = c_shrink if shrink else c_forward
        nc, rc = float(np.linalg.norm(c)), float(np.dot(r, c))
        if nc <= 1e-15 or rc <= 1e-15:
            break
        if shrink:
            lam = min(rc / T, rc, nD)
            Lam_next = Lam * (1.0 - lam / nD)
        else:
            lam = rc / (T * nc)
            Lam_next = Lam + lam
        Delta_next = Delta + lam * c
        norm_D = float(np.linalg.norm(Delta_next))
        if norm_D <= 1e-30:
            break
        hn = float(np.dot(-G_u, Delta_next)) / (norm_Gu * norm_D)
        ho = float(np.dot(-G_u, Delta)) / (norm_Gu * nD)
        if hn - ho < delta:
            break
        Delta, Lam = Delta_next, Lam_next
        r = -G_u - Delta
        m += 1
    return Delta, m, Lam

def step(u, G, U, L=None, *, state=None, gamma=1.0, K=5, tau=0.9, delta=1e-3):
    """
    Một vòng lặp của Thuật toán 2. Trả về (u_new, info).

    Tham số riêng: gamma (nới lỏng), K (số vòng lặp trong tối đa),
    tau (ngưỡng kích hoạt), delta (ngưỡng cải thiện độ thẳng hàng).
    `state` không dùng. L bắt buộc.

    info: z, p, gap, theta, v, delta, rho, m
      - gap  : FW gap <G(u), u - z> (cùng nghĩa với alg1)
      - p    : hướng thực sự dùng (p_FW nếu m = 0, Delta nếu m >= 1)
      - delta: tham số hiệu chỉnh delta_k ở bước chiếu (như alg1);
               khác với tham số đầu vào `delta` (ngưỡng truy đuổi hướng)
      - rho  : chỉ số thẳng hàng của hướng FW;  m : số vòng lặp trong (0 = không boost)
    Nếu dừng sớm, info có khóa "stop".
    """
    if L is None:
        raise ValueError("Thuật toán 2 cần hằng số Lipschitz L.")

    # Bước 1: LMO và chỉ số thẳng hàng
    field = G(u)
    z = U.lmo(field)
    p = z - u
    gap = field @ (-p)
    if gap <= 0.0:
        return u.copy(), {"gap": gap, "stop": "gap = 0"}
    rho = gap / (np.linalg.norm(field) * np.linalg.norm(p))

    # Bước 2-3: chọn hướng
    d, m = gap, 0
    if rho < tau:                              # zíc-zắc -> truy đuổi hướng
        Delta, m = _direction_pursuit(u, field, z, U, K, delta)
        d_boost = field @ (-Delta)
        if np.linalg.norm(Delta) > 0 and d_boost > 0:
            p, d = Delta, d_boost
        else:
            m = 0                              # dự phòng: giữ hướng FW

    # Bước 4: cỡ bước và thăm dò (theta_bar có thể khác 1 với hướng Delta)
    theta = min(U.max_step(u, p), d / (2 * L * (p @ p)))
    v = u + theta * p
    g = G(v)
    if np.all(g == 0):
        return v, {"gap": gap, "v": v, "rho": rho, "m": m, "stop": "G(v) = 0"}

    # Bước 5: hiệu chỉnh và chiếu
    delta_k = (g @ (u - v)) / (g @ g)
    u_new = U.project(u - gamma * delta_k * g)
    return u_new, dict(z=z, p=p, gap=gap, theta=theta, v=v,
                       delta=delta_k, rho=rho, m=m)
