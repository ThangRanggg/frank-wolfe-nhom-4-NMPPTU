import numpy as np
from numpy.linalg import norm

def fw_step(u, G, lo, hi, L, gamma=1.0):
    """
    Thực hiện 1 bước lặp của Thuật toán Frank-Wolfe cơ bản.
    
    Tham số:
    - u: Điểm hiện tại
    - G: Hàm trường vectơ G(u)
    - lo, hi: Cận dưới và cận trên của hình hộp [lo, hi]
    - L: Hằng số Lipschitz của G
    - gamma: Hệ số bước nhảy (mặc định 1.0)
    """
    # 1. Tính giá trị trường vectơ tại u
    field = G(u)
    
    # 2. Tìm đỉnh hộp z sao cho tích trong <G(u), z> là nhỏ nhất (tương đương chọn lo khi field >= 0)
    z = np.where(field >= 0, lo, hi)
    
    # 3. Tính hướng tìm kiếm p = z - u (hướng đi về đỉnh z)
    p = z - u
    
    # 4. Tính khoảng bù Frank-Wolfe (Frank-Wolfe gap)
    gap = field @ (-p)
    
    # Kiểm tra điều kiện dừng sớm nếu gap bằng 0
    if gap == 0:
        return u.copy(), {"gap": gap, "stop": "gap = 0"}
    
    # 5. Tính độ dài bước nhảy theta trên đoạn nối u và z
    # z là đỉnh hộp, trên tia đi qua z, bước khả thi lớn nhất bằng 1
    theta = min(1.0, gap / (2 * L * (p @ p)))
    
    # 6. Tính điểm phụ v = u + theta * p
    v = u + theta * p
    
    # 7. Tính giá trị trường vectơ tại v
    g = G(v)
    
    # Kiểm tra điều kiện dừng nếu G(v) = 0
    if np.all(g == 0):
        return v, {"gap": gap, "v": v, "stop": "G(v) = 0"}
    
    # 8. Tính kích thước bước di chuyển delta
    delta = (g @ (u - v)) / (g @ g)
    
    # 9. Cập nhật điểm u_next và chiếu về lại không gian hình hộp [lo, hi]
    u_next = np.clip(u - gamma * delta * g, lo, hi)
    
    return u_next, dict(z=z, p=p, gap=gap, theta=theta, v=v, delta=delta)

def run(step, start, solution, tol, max_steps):
    """
    Hàm thực thi vòng lặp chạy thuật toán tối ưu.
    
    Tham số:
    - step: Hàm thực hiện 1 bước lặp (fw_step hoặc boost_step)
    - start: Điểm bắt đầu u0
    - solution: Nghiệm tối ưu u*
    - tol: Độ chính xác dừng (tolerance)
    - max_steps: Số bước lặp tối đa
    """
    path = [start.copy()] # Lưu lại toàn bộ đường đi (quỹ đạo)
    
    for _ in range(max_steps):
        # Kiểm tra nếu khoảng cách đến nghiệm đã nhỏ hơn tol thì dừng
        if norm(path[-1] - solution) <= tol:
            break
        
        # Thực hiện bước tiếp theo
        nxt, info = step(path[-1])
        path.append(nxt)
        
        # Dừng nếu nhận thông báo dừng từ hàm step
        if "stop" in info:
            break
            
    path = np.array(path)
    return path, norm(path - solution, axis=1) # Trả về đường đi và mảng sai số qua từng bước
