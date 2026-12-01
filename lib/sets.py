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
        r = np.asarray(r, dtype=float)
        if r.ndim != 0 or not np.isfinite(r) or r < 0:
            raise ValueError("r phải là số thực hữu hạn, không âm.")
        self.r = float(r)

    def _vector(self, x):
        x = np.asarray(x, dtype=float)
        if x.ndim != 1 or x.size == 0 or not np.all(np.isfinite(x)):
            raise ValueError("Điểm/hướng phải là vectơ hữu hạn một chiều, khác rỗng.")
        return x

    def lmo(self, g):
        g = self._vector(g)
        z = np.zeros_like(g)
        # Đỉnh của U: 0 và r * e_i. min(g) >= 0 thì chọn 0.
        i = int(np.argmin(g))
        if g[i] < 0:
            z[i] = self.r
        return z

    def project(self, x):
        x = self._vector(x)
        y = np.maximum(x, 0.0)
        if y.sum() <= self.r:
            return y
        # Ràng buộc tổng hoạt động: chiếu lên {u >= 0, sum(u) = r}.
        s = np.sort(x)[::-1]
        excess = np.cumsum(s) - self.r
        j = np.arange(1, x.size + 1)
        active = np.nonzero(s * j >= excess)[0]
        k = active[-1]
        return np.maximum(x - excess[k] / (k + 1), 0.0)

    def max_step(self, u, p):
        u = self._vector(u)
        p = np.asarray(p, dtype=float)
        if p.shape != u.shape or not np.all(np.isfinite(p)):
            raise ValueError("Hướng phải hữu hạn và cùng kích thước với u.")
        tol = 32 * np.finfo(float).eps * max(1.0, self.r)
        if np.any(u < -tol) or u.sum() > self.r + tol * u.size:
            raise ValueError("Điểm u phải thuộc Simplex.")
        theta = np.inf
        negative = p < 0
        if np.any(negative):  # ràng buộc u_i >= 0
            theta = np.min(u[negative] / -p[negative])
        total = p.sum()
        if total > 0:         # ràng buộc sum(u) <= r
            theta = min(theta, (self.r - u.sum()) / total)
        return max(0.0, float(theta))
