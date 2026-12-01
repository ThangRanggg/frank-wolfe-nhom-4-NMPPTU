"""Tập ràng buộc U. File dùng chung: muốn sửa phải mở PR có người duyệt.

Mỗi tập có ba phương thức:
    lmo(g)          argmin <g, z> với z thuộc U
    project(x)      phép chiếu Euclid P_U(x)
    max_step(u, p)  theta_bar = sup{theta >= 0 : u + theta * p thuộc U}
"""
import numpy as np


class Box:
    """Hình hộp lo <= u <= hi. lo, hi là số thực hoặc ndarray (n,)."""

    def __init__(self, lo, hi):
        lo, hi = np.broadcast_arrays(np.asarray(lo, dtype=float),
                                     np.asarray(hi, dtype=float))
        if lo.ndim > 1 or not np.all(np.isfinite(lo)) or not np.all(np.isfinite(hi)):
            raise ValueError("Cận của Box phải là số hữu hạn hoặc vectơ một chiều.")
        if np.any(lo > hi):
            raise ValueError("Cận dưới phải không lớn hơn cận trên.")
        self.lo, self.hi = lo.copy(), hi.copy()

    def _bounds(self, x):
        x = np.asarray(x, dtype=float)
        if x.ndim != 1 or not np.all(np.isfinite(x)):
            raise ValueError("Điểm/hướng phải là vectơ hữu hạn một chiều.")
        return x, np.broadcast_to(self.lo, x.shape), np.broadcast_to(self.hi, x.shape)

    def lmo(self, g):
        g, lo, hi = self._bounds(g)
        # Hệ số bằng 0: chọn cận dưới, thống nhất với các notebook cũ.
        return np.where(g >= 0, lo, hi)

    def project(self, x):
        x, lo, hi = self._bounds(x)
        return np.clip(x, lo, hi)

    def max_step(self, u, p):
        u, lo, hi = self._bounds(u)
        p = np.asarray(p, dtype=float)
        if p.shape != u.shape or not np.all(np.isfinite(p)):
            raise ValueError("Hướng phải hữu hạn và cùng kích thước với u.")
        tol = 32 * np.finfo(float).eps * np.maximum(1, np.maximum(abs(lo), abs(hi)))
        if np.any(u < lo - tol) or np.any(u > hi + tol):
            raise ValueError("Điểm u phải thuộc Box.")
        # Không mặc định theta_bar = 1: hướng tăng cường có độ dài tùy ý.
        bounds = np.full_like(u, np.inf)
        positive, negative = p > 0, p < 0
        bounds[positive] = (hi[positive] - u[positive]) / p[positive]
        bounds[negative] = (lo[negative] - u[negative]) / p[negative]
        return max(0.0, float(np.min(bounds, initial=np.inf)))


class Simplex:
    """Đơn hình co giãn {u >= 0, sum(u) <= r}."""

    def __init__(self, r):
        raise NotImplementedError

    def lmo(self, g):
        raise NotImplementedError

    def project(self, x):
        raise NotImplementedError

    def max_step(self, u, p):
        raise NotImplementedError
