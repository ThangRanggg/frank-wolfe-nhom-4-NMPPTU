"""
Thuật toán 2 cải tiến: Frank-Wolfe tăng cường hướng, chọn lọc theo B_k(p).

Khác Thuật toán 2 (alg2): alg2 luôn dùng hướng tăng cường (Truy đuổi hướng) khi
rho < tau, kể cả khi hướng đó bị cản biên ngay (theta_bar nhỏ) và làm iterate
kẹt ở biên. Bản cải tiến so sánh "lượng giảm kỳ vọng"

    B_k(p) = (1/2) * theta_hat(p) * d(p),   d(p) = <-G(u), p>,
    theta_hat(p) = min(theta_bar(p), d(p) / (2 L ||p||^2)),

giữa hướng tăng cường và hướng Frank-Wolfe, rồi chọn hướng có B_k lớn hơn:

    theta_bar(p_boost) >= theta*(p_boost)  -> không bị cản biên: dùng p_boost, theta = theta*
    ngược lại, B_k(p_boost) >= B_k(p_FW)   -> dùng p_boost, theta = theta_bar
    ngược lại                              -> quay về p_FW (thoát kẹt biên)

Khi không bị cản biên, thuật toán trùng alg2 từng bước.
"""
import numpy as np

try:                                            # dùng như package: from .alg2 ...
    from .alg2 import _direction_pursuit,direction_pursuit_scaled
except ImportError:                             # dùng như module rời: from alg2 ...
    from alg2 import _direction_pursuit,direction_pursuit_scaled

def step(u, G, U, L=1.0, *, state=None, gamma=1.0, K=5, tau=0.5, delta=0.01):
    """
    Một vòng lặp của Thuật toán 2 cải tiến. Trả về (u_new, info).

    Tham số giống alg2: gamma (nới lỏng), K (số vòng lặp trong tối đa),
    tau (ngưỡng kích hoạt), delta (ngưỡng cải thiện độ thẳng hàng).
    `state` không dùng. L bắt buộc.

    info: z, p, gap, theta, v, delta, rho, m, chosen
      - p     : hướng thực sự dùng (p_boost hoặc p_FW)
      - delta : tham số hiệu chỉnh delta_k ở bước chiếu (như alg1/alg2)
      - m     : số vòng lặp trong của truy đuổi hướng (0 = không boost)
      - chosen: "boost" (không bị cản biên), "boost_boundary" (bị cản biên,
                B_k(boost) >= B_k(FW)) hoặc "fw_fallback" (quay về hướng FW)
    Nếu dừng sớm, info có khóa "stop".
    """
    if L is None:
        raise ValueError("Thuật toán 2 cải tiến cần hằng số Lipschitz L.")

    # Bước 1: LMO và chỉ số thẳng hàng
    field = G(u)
    z = U.lmo(field)
    p_fw = z - u
    d_fw = field @ (-p_fw)
    if d_fw <= 0.0:
        return u.copy(), {"gap": d_fw, "stop": "gap = 0"}
    rho = d_fw / (np.linalg.norm(field) * np.linalg.norm(p_fw))

    # Bước 2-3: hướng tăng cường ứng viên
    p_boost, d_boost, m = p_fw, d_fw, 0
    if rho < tau:                              # zíc-zắc -> truy đuổi hướng
        Delta, m = _direction_pursuit(u, field, z, U, K, delta)
        d_try = field @ (-Delta)
        if np.linalg.norm(Delta) > 0 and d_try > 0:
            p_boost, d_boost = Delta, d_try
        else:
            m = 0                              # dự phòng: giữ hướng FW

    # Bước 4: cỡ bước và chọn lọc theo B_k(p)
    tb_boost = U.max_step(u, p_boost)
    ts_boost = d_boost / (2 * L * (p_boost @ p_boost))
    if tb_boost >= ts_boost:                   # không bị cản biên
        p, theta, chosen = p_boost, ts_boost, "boost"
    else:                                      # bị cản biên: so B_k
        B_boost = 0.5 * tb_boost * d_boost
        ts_fw = d_fw / (2 * L * (p_fw @ p_fw))
        theta_fw = min(U.max_step(u, p_fw), ts_fw)
        B_fw = 0.5 * theta_fw * d_fw
        if B_boost >= B_fw:
            p, theta, chosen = p_boost, tb_boost, "boost_boundary"
        else:
            p, theta, chosen, m = p_fw, theta_fw, "fw_fallback", 0

    v = u + theta * p
    g = G(v)
    if np.all(g == 0):                         # v là nghiệm của VI(G, U)
        return v, {"gap": d_fw, "v": v, "rho": rho, "m": m, "chosen": chosen,
                   "stop": "G(v) = 0"}

    # Bước 5: hiệu chỉnh và chiếu
    delta_k = (g @ (u - v)) / (g @ g)
    u_new = U.project(u - gamma * delta_k * g)
    return u_new, dict(z=z, p=p, gap=d_fw, theta=theta, v=v,
                       delta=delta_k, rho=rho, m=m, chosen=chosen)

def scaled_step(u, G, U, L=1.0, gamma=1.0, K=5, tau=0.5, delta=0.01, T=None, **kwargs):
    field = G(u)
    z = U.lmo(field)
    p_fw = z - u
    d_fw = float(np.dot(-field, p_fw))
    if d_fw <= 1e-15:
        return u.copy(), {"stop": True, "gap": d_fw}
    rho = d_fw / (float(np.linalg.norm(field)) * float(np.linalg.norm(p_fw)))
    p_b, d_b, m, Lam, boosted = p_fw, d_fw, 0, None, False
    if rho < tau:
        Delta, m, Lam_try = direction_pursuit_scaled(u, field, z, U, K=K, delta=delta, T=T)
        d_try = float(np.dot(-field, Delta))
        if np.linalg.norm(Delta) > 1e-15 and d_try > 0:
            p_b, d_b, Lam, boosted = Delta, d_try, Lam_try, True

    # Cận trên bước: theta_bar >= 1/Lambda (vì u + Delta/Lambda thuộc U)
    tb = U.max_step(u, p_b)
    if boosted and Lam > 0:
        tb = max(tb, 1.0 / Lam)
    ts = d_b / (2.0 * L * float(np.dot(p_b, p_b)))
    th = min(tb, ts)
    v = u + th * p_b
    g = G(v)
    omega = float(np.dot(g, u - v))
    delta_c = omega / float(np.dot(g, g))
    u_next = U.project(u - gamma * delta_c * g)
    return u_next, {"p": p_b, "gap": d_fw, "v": v, "theta": th, "tb": tb, "omega": omega, "rho": rho,
                    "m": m, "Lambda": Lam, "boosted": boosted, "stop": False}
