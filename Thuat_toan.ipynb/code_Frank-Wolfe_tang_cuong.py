import numpy as np
from typing import Callable, Optional, Union, List, Tuple


class BoostedFrankWolfeVI:
    """
    Lớp cài đặt Thuật toán 2: Thuật toán chiếu Frank-Wolfe tăng cường hướng
    (Direction-boosted Frank-Wolfe projection algorithm) để giải bài toán
    bất đẳng thức biến phân giả đơn điệu VI(G, U):
        Tìm u* thuộc U sao cho <G(u*), u - u*> >= 0 với mọi u thuộc U.

    Khác với Thuật toán 1 ở chỗ: khi hướng Frank-Wolfe thẳng hàng kém với -G(u_k)
    (chỉ số thẳng hàng rho_k < tau), thuật toán kích hoạt thủ tục "Truy đuổi hướng"
    (Direction Pursuit) gồm tối đa K vòng lặp trong để tổng hợp một hướng tốt hơn.

    """

    def __init__(
        self,
        G: Callable[[np.ndarray], np.ndarray],
        lmo: Callable[[np.ndarray], np.ndarray],
        proj_U: Callable[[np.ndarray], np.ndarray],
        max_step_fn: Callable[[np.ndarray, np.ndarray], float],
        L: float,
        gamma: Union[float, Callable[[int], float]] = 1.0,
        K: int = 5,
        tau: float = 0.9,
        delta: float = 1e-3,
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
            Trả về z thuộc argmin_{z thuộc U} <g, z> với đầu vào g.
            (Trong vòng lặp trong, argmax_{v thuộc U} <r, v> được tính bằng lmo(-r).)
        proj_U : Callable[[np.ndarray], np.ndarray]
            Toán tử phép chiếu Euclid P_U(x) lên tập lồi compact U.
        max_step_fn : Callable[[np.ndarray, np.ndarray], float]
            Hàm tính cỡ bước biên lớn nhất:
            theta_bar = sup { theta >= 0 | u + theta * p thuộc U }.
        L : float
            Hằng số Lipschitz của toán tử G (L > 0).
        gamma : float hoặc Callable[[int], float], mặc định = 1.0
            Tham số nới lỏng gamma_k thuộc (0, 2) thỏa mãn tổng gamma_k*(2 - gamma_k) = vô cùng.
        K : int, mặc định = 5
            Số vòng lặp trong tối đa của thủ tục Truy đuổi hướng.
        tau : float, mặc định = 0.9
            Ngưỡng kích hoạt thuộc (0, 1): chỉ tăng cường hướng khi rho_k < tau.
        delta : float, mặc định = 1e-3
            Ngưỡng cải thiện độ thẳng hàng tối thiểu để vòng lặp trong tiếp tục.
        tol : float, mặc định = 1e-6
            Ngưỡng sai số dừng thuật toán.
        max_iter : int, mặc định = 10000
            Số vòng lặp tối đa cho phép.
        """
        if L <= 0:
            raise ValueError("Hằng số Lipschitz L phải lớn hơn 0.")
        if K < 1:
            raise ValueError("Số vòng lặp trong K phải >= 1.")
        if not (0.0 < tau < 1.0):
            raise ValueError("Ngưỡng tau phải nằm trong khoảng (0, 1).")
        if delta <= 0:
            raise ValueError("Ngưỡng delta phải lớn hơn 0.")

        self.G = G
        self.lmo = lmo
        self.proj_U = proj_U
        self.max_step_fn = max_step_fn
        self.L = L
        self.gamma = gamma
        self.K = K
        self.tau = tau
        self.delta = delta
        self.tol = tol
        self.max_iter = max_iter

        # Các thuộc tính lưu trữ kết quả và lịch sử sau khi chạy
        self.history_u: List[np.ndarray] = []
        self.history_gap: List[float] = []
        self.history_rho: List[float] = []   # chỉ số thẳng hàng rho_k của hướng FW
        self.history_m: List[int] = []       # số vòng lặp trong m*_k (0 = không tăng cường)
        self.n_iter: int = 0
        self.status: str = "Not started"

    def _get_gamma(self, k: int) -> float:
        """Lấy giá trị gamma_k tại bước lặp k và kiểm tra điều kiện thuộc khoảng (0, 2)."""
        gk = self.gamma(k) if callable(self.gamma) else float(self.gamma)
        if not (0.0 < gk < 2.0):
            raise ValueError(f"Tham số gamma_k tại k={k} phải nằm trong khoảng (0, 2), nhận được {gk}.")
        return gk

    def _direction_pursuit(
        self, u_k: np.ndarray, G_uk: np.ndarray, z_k: np.ndarray
    ) -> Tuple[np.ndarray, int]:
        """
        Thủ tục con "Truy đuổi hướng" (Direction Pursuit), tối đa K vòng lặp trong.

        Xây dựng hướng tổng hợp Delta_m sao cho Delta_m xấp xỉ dần -G(u_k):
            r_0 = -G(u_k), Delta_0 = 0,
            c_m thuộc argmax <r_m, c> trên C_m = { v_m - u_k, -Delta_m / ||Delta_m|| },
            lambda_m = <r_m, c_m> / ||c_m||^2,
            Delta_{m+1} = Delta_m + lambda_m * c_m,   r_{m+1} = -G(u_k) - Delta_{m+1}.
        Dừng khi độ thẳng hàng h_k(Delta) cải thiện ít hơn delta.

        Returns
        -------
        Delta : np.ndarray
            Hướng tăng cường p^Boost_k (bằng 0 nếu vòng lặp trong không sinh được hướng).
        m : int
            Chỉ số kết thúc m*_k của vòng lặp trong.
        """
        neg_G = -G_uk                         # mục tiêu -G(u_k)
        norm_G = float(np.linalg.norm(G_uk))

        # Hàm thẳng hàng h_k(p) = <-G(u_k), p> / (||G(u_k)|| ||p||)
        def alignment(p: np.ndarray) -> float:
            return float(np.dot(neg_G, p)) / (norm_G * float(np.linalg.norm(p)))

        Delta = np.zeros_like(u_k)            # Delta_0 = 0
        r = neg_G.copy()                      # phần dư r_0 = -G(u_k)
        m = 0

        while m < self.K:
            # Nguyên tử v_m: m = 0 kế thừa z_k từ Bước 1 (không tốn thêm LMO),
            # m >= 1 gọi LMO: v_m thuộc argmax_{v thuộc U} <r_m, v> = argmin <-r_m, v>
            v_m = z_k if m == 0 else self.lmo(-r)

            # Chọn hướng truy đuổi c_m trong C_m
            if m == 0:
                c_m = v_m - u_k               # Delta_0 = 0 nên chỉ có một ứng viên
            else:
                c_toward = v_m - u_k          # hướng tiến về nguyên tử mới
                c_away = -Delta / float(np.linalg.norm(Delta))   # hướng thu nhỏ Delta
                c_m = c_toward if np.dot(r, c_toward) >= np.dot(r, c_away) else c_away

            cc = float(np.dot(c_m, c_m))
            rc = float(np.dot(r, c_m))
            if cc <= 1e-30 or rc <= 1e-15:    # không còn hướng cải thiện
                break

            # Cỡ bước trong lambda_m và cập nhật Delta_{m+1}
            lam = rc / cc
            Delta_next = Delta + lam * c_m

            # Kiểm tra thoát: độ thẳng hàng cải thiện < delta thì dừng, giữ Delta_m
            if m >= 1 and alignment(Delta_next) - alignment(Delta) < self.delta:
                break

            Delta = Delta_next
            r = neg_G - Delta                 # phần dư r_{m+1}
            m += 1

        return Delta, m

    def solve(
        self,
        u0: np.ndarray,
        u_exact: Optional[np.ndarray] = None,
        store_trajectory: bool = False,
    ) -> Tuple[np.ndarray, dict]:
        """
        Thực thi Thuật toán 2 bắt đầu từ điểm khởi tạo u0.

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
            Từ điển chứa thông tin hội tụ (số bước lặp, trạng thái dừng, lịch sử sai số/gap,
            chỉ số thẳng hàng rho_k và số vòng lặp trong m*_k).
        """
        # Khởi tạo điểm lặp u_0 và các biến lưu trữ
        u_k = np.array(u0, dtype=float).copy()
        self.history_u = [u_k.copy()] if store_trajectory else []
        self.history_gap = []
        self.history_rho = []
        self.history_m = []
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
            # BƯỚC 1: THĂM DÒ LMO VÀ KIỂM TRA KÍCH HOẠT
            # =========================================================================
            G_uk = self.G(u_k)

            # Gọi LMO: Tìm z_k thuộc argmin_{z thuộc U} <G(u_k), z>
            z_k = self.lmo(G_uk)

            # Tính hướng Frank-Wolfe p^FW_k và FW gap d^FW_k
            p_fw = z_k - u_k
            d_fw = float(np.dot(G_uk, u_k - z_k))
            self.history_gap.append(d_fw)

            # Điều kiện dừng ở Bước 1: Nếu d^FW_k == 0 (hoặc <= tol), u_k là nghiệm của VI(G, U)
            if d_fw <= 1e-15 or (u_exact is None and d_fw <= self.tol):
                self.status = "Converged at Step 1 (d_k approx 0)"
                break

            norm_pfw = float(np.linalg.norm(p_fw))
            if norm_pfw <= 1e-15:
                self.status = "Converged at Step 2 (p_k = 0)"
                break

            # Chỉ số thẳng hàng rho_k = d^FW_k / (||G(u_k)|| ||p^FW_k||)
            rho_k = d_fw / (float(np.linalg.norm(G_uk)) * norm_pfw)
            self.history_rho.append(rho_k)

            # =========================================================================
            # BƯỚC 2-3: CHỌN HƯỚNG (CHẾ ĐỘ KHÔNG TĂNG CƯỜNG / TĂNG CƯỜNG)
            # =========================================================================
            p_k, d_k, m_star = p_fw, d_fw, 0          # mặc định: dùng hướng FW

            if rho_k < self.tau:
                # Chế độ tăng cường: hướng FW thẳng hàng kém -> Truy đuổi hướng
                Delta, m_star = self._direction_pursuit(u_k, G_uk, z_k)
                d_boost = float(np.dot(-G_uk, Delta))
                if np.linalg.norm(Delta) > 0 and d_boost > 0:
                    p_k, d_k = Delta, d_boost         # p^Boost_k = Delta_{m*}
                else:
                    m_star = 0                        # dự phòng: quay về hướng FW
            self.history_m.append(m_star)

            # =========================================================================
            # BƯỚC 4: TÌM CỠ BƯỚC VÀ THĂM DÒ
            # =========================================================================
            norm_pk_sq = float(np.dot(p_k, p_k))

            # Cỡ bước biên lớn nhất: theta_bar_k = sup {theta >= 0 | u_k + theta * p_k thuộc U}
            # (hướng tăng cường là tổ hợp nhiều đỉnh nên theta_bar có thể khác 1)
            theta_bar = self.max_step_fn(u_k, p_k)

            # Cỡ bước tối ưu không ràng buộc: theta*_k = d_k / (2 * L * ||p_k||^2)
            theta_star = d_k / (2.0 * self.L * norm_pk_sq)

            # Cỡ bước có bảo vệ: theta_hat_k = min(theta_bar_k, theta*_k)
            theta_hat = min(theta_bar, theta_star)

            # Tính điểm thăm dò v_k thuộc U
            v_k = u_k + theta_hat * p_k
            g_k = self.G(v_k)
            norm_gk_sq = float(np.dot(g_k, g_k))

            # Điều kiện dừng: Nếu G(v_k) == 0 thì v_k là nghiệm của VI(G, U)
            if np.sqrt(norm_gk_sq) <= 1e-15:
                u_k = v_k
                if store_trajectory:
                    self.history_u.append(u_k.copy())
                self.status = "Converged at Step 4 (G(v_k) = 0)"
                break

            # =========================================================================
            # BƯỚC 5: PHÉP CHIẾU HIỆU CHỈNH
            # =========================================================================
            gamma_k = self._get_gamma(k)

            # Tính tham số hiệu chỉnh delta^B_k = <g_k, u_k - v_k> / ||g_k||^2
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
            "rho": self.history_rho,
            "inner_iters": self.history_m,
            "n_boost": int(np.sum(np.array(self.history_m) > 0)),
            "errors": errors if u_exact is not None else None,
            "trajectory": np.array(self.history_u) if store_trajectory else None,
        }
        return u_k, info
