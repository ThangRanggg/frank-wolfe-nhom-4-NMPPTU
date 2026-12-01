"""Vòng chạy thực nghiệm khi biết nghiệm tham chiếu, dùng chung cho VD 4.1/4.2."""
from dataclasses import dataclass
from time import perf_counter

import numpy as np


@dataclass
class RunResult:
    path: np.ndarray
    errors: np.ndarray
    times: np.ndarray
    infos: list
    status: str

    @property
    def iterations(self):
        return len(self.path) - 1

    @property
    def converged(self):
        return self.status == "converged"


def run(step, start, solution, tolerance=1e-6, max_iterations=10_000):
    """step(u) trả (u_new, info), theo giao diện của lib.

    Đếm số cập nhật, lưu cả u_0 và điểm cuối. Chỉ gắn nhãn converged khi
    sai số tới nghiệm tham chiếu đạt tolerance; bước dịch chuyển nhỏ hoặc
    info['stop'] riêng lẻ không thay thế chứng nhận này. Thời gian gồm
    vòng giải và ghi lịch sử, không gồm dựng bài toán hay vẽ hình.
    """
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance phải hữu hạn dương.")
    if not isinstance(max_iterations, (int, np.integer)) or max_iterations < 0:
        raise ValueError("max_iterations phải là số nguyên không âm.")
    u = np.array(start, dtype=float, copy=True)
    solution = np.asarray(solution, dtype=float)
    if u.ndim != 1 or u.shape != solution.shape:
        raise ValueError("Điểm đầu và nghiệm phải là vectơ cùng kích thước.")
    if not np.all(np.isfinite(u)) or not np.all(np.isfinite(solution)):
        raise ValueError("Điểm đầu và nghiệm phải hữu hạn.")
    path, errors, times, infos = [u.copy()], [float(np.linalg.norm(u - solution))], [0.0], []
    started = perf_counter()
    status = "max_iterations"
    for _ in range(max_iterations):
        if errors[-1] <= tolerance:
            break
        u_new, info = step(u)
        u_new = np.array(u_new, dtype=float, copy=True)
        if u_new.shape != u.shape or not np.all(np.isfinite(u_new)):
            raise FloatingPointError("Thuật toán trả điểm không hữu hạn hoặc sai kích thước.")
        unchanged = np.array_equal(u_new, u)
        u = u_new
        path.append(u.copy())
        errors.append(float(np.linalg.norm(u - solution)))
        infos.append(info)
        times.append(perf_counter() - started)
        if "stop" in info or unchanged:
            status = "algorithm_stop" if "stop" in info else "stagnated"
            break
    if errors[-1] <= tolerance:
        status = "converged"
    return RunResult(np.array(path), np.array(errors), np.array(times), infos, status)
