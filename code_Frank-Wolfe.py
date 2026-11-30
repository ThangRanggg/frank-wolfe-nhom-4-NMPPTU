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






"""Comment lại như thế này này """





import numpy as np
from typing import Callable, Optional, Union, List, Tuple


class SingleDirectionFrankWolfeVI:
    """
    Lớp cài đặt Thuật toán 1: Thuật toán chiếu Frank-Wolfe một hướng
    (Single-direction Frank-Wolfe projection algorithm) để giải bài toán
    bất đẳng thức biến phân giả đơn điệu VI(G, U):
        Tìm u* thuộc U sao cho <G(u*), u - u*> >= 0 với mọi u thuộc U.

    Tham khảo: Mục 3.1, T.N. Hai và cộng sự (2026).
    """

    def __init__(
        self,
        G: Callable[[np.ndarray], np.ndarray],
        lmo: Callable[[np.ndarray], np.ndarray],
        proj_U: Callable[[np.ndarray], np.ndarray],
        max_step_fn: Callable[[np.ndarray, np.ndarray], float],
        L: float,
        gamma: Union[float, Callable[[int], float]] = 1.0,
        tol: float = 1e-6,
        max_iter: int = 10000,
    ):
        """
        Khởi tạo các thành phần của bài toán và siêu tham số của thuật toán.

        Parameters
        ----------
        G : Callable[[np.ndarray], np.ndarray]
            Toán tử ánh xạ G: U -> R^n (giả đơn điệu và liên tục L-Lipschitz).
        lmo : Callable[[np.ndarray], np.ndarray]
            Bộ tiên tri cực tiểu tuyến tính (Linear Minimization Oracle):
            Trả về z_k thuộc argmin_{z thuộc U} <g, z> với đầu vào g = G(u_k).
        proj_U : Callable[[np.ndarray], np.ndarray]
            Toán tử phép chiếu Euclid P_U(x) lên tập lồi compact U.
        max_step_fn : Callable[[np.ndarray, np.ndarray], float]
            Hàm tính cỡ bước biên lớn nhất:
            theta_bar = sup { theta >= 0 | u + theta * p thuộc U }.
        L : float
            Hằng số Lipschitz của toán tử G (L > 0).
        gamma : float hoặc Callable[[int], float], mặc định = 1.0
            Tham số nới lỏng gamma_k thuộc (0, 2) thỏa mãn tổng gamma_k*(2 - gamma_k) = vô cùng.
            Có thể truyền vào một hằng số hoặc một hàm theo chỉ số bước lặp k.
        tol : float, mặc định = 1e-6
            Ngưỡng sai số dừng thuật toán.
        max_iter : int, mặc định = 10000
            Số vòng lặp tối đa cho phép.
        """
        if L <= 0:
            raise ValueError("Hằng số Lipschitz L phải lớn hơn 0.")

        self.G = G
        self.lmo = lmo
        self.proj_U = proj_U
        self.max_step_fn = max_step_fn
        self.L = L
        self.gamma = gamma
        self.tol = tol
        self.max_iter = max_iter

        # Các thuộc tính lưu trữ kết quả và lịch sử sau khi chạy
        self.history_u: List[np.ndarray] = []
        self.history_gap: List[float] = []
        self.n_iter: int = 0
        self.status: str = "Not started"

    def _get_gamma(self, k: int) -> float:
        """Lấy giá trị gamma_k tại bước lặp k và kiểm tra điều kiện thuộc khoảng (0, 2)."""
        gk = self.gamma(k) if callable(self.gamma) else float(self.gamma)
        if not (0.0 < gk < 2.0):
            raise ValueError(f"Tham số gamma_k tại k={k} phải nằm trong khoảng (0, 2), nhận được {gk}.")
        return gk

    def solve(
        self,
        u0: np.ndarray,
        u_exact: Optional[np.ndarray] = None,
        store_trajectory: bool = False,
    ) -> Tuple[np.ndarray, dict]:
        """
        Thực thi Thuật toán 1 bắt đầu từ điểm khởi tạo u0.

        Parameters
        ----------
        u0 : np.ndarray
            Điểm khởi tạo ban đầu (phải thuộc tập chấp nhận được U).
        u_exact : Optional[np.ndarray], mặc định = None
            Nghiệm chính xác (nếu biết trước trong bài toán thử nghiệm) để tính sai số ||u_k - u*||.
        store_trajectory : bool, mặc định = False
            Nếu True, lưu lại toàn bộ quỹ đạo các điểm lặp u_k.

        Returns
        -------
        u_sol : np.ndarray
            Nghiệm xấp xỉ tìm được.
        info : dict
            Từ điển chứa thông tin hội tụ (số bước lặp, trạng thái dừng, lịch sử sai số/gap).
        """
        # Khởi tạo điểm lặp u_0 và các biến lưu trữ
        u_k = np.array(u0, dtype=float).copy()
        self.history_u = [u_k.copy()] if store_trajectory else []
        self.history_gap = []
        errors = []

        for k in range(self.max_iter):
            self.n_iter = k

            # Kiểm tra tiêu chuẩn dừng theo nghiệm chính xác (nếu có cung cấp)
            if u_exact is not None:
                err = float(np.linalg.norm(u_k - u_exact))
                errors.append(err)
                if err <= self.tol:
                    self.status = "Converged (reached target error tolerance)"
                    break

            # =========================================================================
            # BƯỚC 1: TÌM HƯỚNG FRANK-WOLFE
            # =========================================================================
            G_uk = self.G(u_k)

            # Gọi LMO: Tìm z_k thuộc argmin_{z thuộc U} <G(u_k), z>
            z_k = self.lmo(G_uk)

            # Tính hướng tìm kiếm p_k và hàm khoảng cách đối ngẫu d_k (FW gap)
            p_k = z_k - u_k
            d_k = float(np.dot(G_uk, u_k - z_k))
            self.history_gap.append(d_k)

            # Điều kiện dừng ở Bước 1: Nếu d_k == 0 (hoặc <= tol), u_k là nghiệm của VI(G, U)
            if d_k <= 1e-15 or (u_exact is None and d_k <= self.tol):
                self.status = "Converged at Step 1 (d_k approx 0)"
                break

            # =========================================================================
            # BƯỚC 2: TÌM CỠ BƯỚC VÀ THĂM DÒ
            # =========================================================================
            norm_pk_sq = float(np.dot(p_k, p_k))
            if norm_pk_sq <= 1e-30:
                self.status = "Converged at Step 2 (p_k = 0)"
                break

            # Cỡ bước biên lớn nhất: theta_bar_k = sup {theta >= 0 | u_k + theta * p_k thuộc U}
            theta_bar = self.max_step_fn(u_k, p_k)

            # Cỡ bước tối ưu không ràng buộc: theta*_k = d_k / (2 * L * ||p_k||^2)
            theta_star = d_k / (2.0 * self.L * norm_pk_sq)

            # Cỡ bước có bảo vệ: theta_hat_k = min(theta_bar_k, theta*_k)
            theta_hat = min(theta_bar, theta_star)

            # Tính điểm thăm dò v_k thuộc U
            v_k = u_k + theta_hat * p_k
            g_k = self.G(v_k)
            norm_gk_sq = float(np.dot(g_k, g_k))

            # Điều kiện dừng ở Bước 2: Nếu G(v_k) == 0 thì v_k là nghiệm của VI(G, U)
            if np.sqrt(norm_gk_sq) <= 1e-15:
                u_k = v_k
                if store_trajectory:
                    self.history_u.append(u_k.copy())
                self.status = "Converged at Step 2 (G(v_k) = 0)"
                break

            # =========================================================================
            # BƯỚC 3: PHÉP CHIẾU HIỆU CHỈNH
            # =========================================================================
            gamma_k = self._get_gamma(k)

            # Tính tham số hiệu chỉnh delta_k = <g_k, u_k - v_k> / ||g_k||^2
            delta_k = float(np.dot(g_k, u_k - v_k)) / norm_gk_sq

            # Cập nhật điểm lặp tiếp theo thông qua phép chiếu Euclid lên tập U
            u_next = self.proj_U(u_k - gamma_k * delta_k * g_k)

            # Cập nhật trạng thái cho vòng lặp tiếp theo
            u_k = u_next
            if store_trajectory:
                self.history_u.append(u_k.copy())
        else:
            self.n_iter = self.max_iter
            self.status = "Reached maximum iterations"

        info = {
            "iterations": self.n_iter,
            "status": self.status,
            "fw_gaps": self.history_gap,
            "errors": errors if u_exact is not None else None,
            "trajectory": np.array(self.history_u) if store_trajectory else None,
        }
        return u_k, info
