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
        raise NotImplementedError

    def lmo(self, g):
        raise NotImplementedError

    def project(self, x):
        raise NotImplementedError

    def max_step(self, u, p):
        raise NotImplementedError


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
