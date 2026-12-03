"""Thư viện thuật toán cho bất đẳng thức biến phân VI(G, U).

Cách dùng trong notebook:
    import sys
    sys.path.insert(0, "..")
    from lib import alg1, Box
"""
from . import alg1, alg2, alg2_improved, konnov, extragradient, yan31, yan32
from .sets import Box, Simplex

__all__ = ["alg1", "alg2", "alg2_improved", "konnov", "extragradient", "yan31", "yan32", "Box", "Simplex"]
