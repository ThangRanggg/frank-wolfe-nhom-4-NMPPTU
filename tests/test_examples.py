"""Kiểm tra hình học, điều kiện dừng và kết quả tham chiếu của VD 4.1/4.2.

Chạy từ gốc repo: python -m unittest discover -s tests -v
"""
import unittest

import numpy as np

from lib import Box, alg1, alg2, extragradient, konnov
from lib.runner import run


class GeometryTests(unittest.TestCase):
    def test_box_lmo_and_projection_on_asymmetric_bounds(self):
        box = Box([-2, 1, 4], [3, 5, 4])
        g = np.array([2, -3, 0])
        np.testing.assert_array_equal(box.lmo(g), [-2, 5, 4])
        np.testing.assert_array_equal(box.project([-9, 6, 7]), [-2, 5, 4])

    def test_step_handles_scaled_directions_and_active_boundary(self):
        box = Box(-1, 1)
        u = np.zeros(2)
        self.assertEqual(box.max_step(u, [0.25, 0]), 4)
        self.assertEqual(box.max_step(u, [4, 0]), 0.25)
        self.assertEqual(box.max_step([1, 0], [1e-20, 0]), 0)
        self.assertEqual(box.max_step(u, [0, 0]), np.inf)
        with self.assertRaises(ValueError):
            box.max_step([2, 0], [-1, 0])
        with self.assertRaises(ValueError):
            Box([2, 0], [1, 3])


class AlgorithmTests(unittest.TestCase):
    def test_example41_reference_trajectories(self):
        matrix = np.array([[0.001, -40], [40, 0.001]])
        field = lambda u: matrix @ u
        box, start = Box(-1, 1), np.array([0.95, 0.8])
        for method, count in [(alg1, 256), (alg2, 198)]:
            with self.subTest(method=method.__name__):
                result = run(lambda u: method.step(u, field, box, np.linalg.norm(matrix, 2)),
                             start, np.zeros(2), tolerance=1e-9, max_iterations=400)
                self.assertTrue(result.converged)
                self.assertEqual(result.iterations, count)
                self.assertTrue(np.all(abs(result.path) <= 1))
                self.assertTrue(np.all(np.diff(result.errors) <= 1e-13))
        np.testing.assert_array_equal(start, [0.95, 0.8])

    def test_zero_field_and_invalid_lipschitz_bound(self):
        box = Box(-1, 1)
        u = np.array([0.3, 0.7])
        for method in (alg1, alg2, konnov):
            point, info = method.step(u, lambda x: np.zeros_like(x), box, 1)
            self.assertIn('stop', info)
            np.testing.assert_array_equal(point, u)
        for bound in [None, 0, -1, np.inf, np.nan]:
            with self.assertRaises(ValueError):
                alg1.step(u, lambda x: x, box, bound)

    def test_konnov_trials_and_extragradient_probe(self):
        upper = np.array([0.18, 0.26])
        u, solution = 0.85*upper, 0.35*upper
        Q = np.array([[4, 0.18], [0.18, 4.5]])
        G = lambda x: Q @ (x - solution)
        _, info = konnov.step(u, G, Box(0, upper))
        np.testing.assert_allclose([t[0] for t in info['trials']], [1, 0.5, 0.25])
        np.testing.assert_allclose([t[1] for t in info['trials']], [-0.7, 0.15, 0.575])
        self.assertEqual([t[2] for t in info['trials']], [False, False, True])
        _, info = extragradient.step(u, G, Box(0, upper))
        np.testing.assert_allclose(info['y'], [0.083988, 0.112784])
        with self.assertRaises(RuntimeError):
            konnov.step(u, G, Box(0, upper), max_backtrack=1)

    def test_example42_table1_counts(self):
        # Konnov giữ kết quả bản minh họa cũ, không gắn nhãn khớp Bảng 1.
        expected = {100: (22, 33, 108), 200: (22, 32, 112),
                    500: (23, 36, 116), 1000: (24, 36, 119)}
        for n, counts in expected.items():
            t = np.linspace(0, 1, n)
            upper, diagonal = 0.18 + 0.08*t, 4 + 0.5*t
            Q = np.diag(diagonal) + np.diag(np.full(n-1, 0.18), 1) + np.diag(np.full(n-1, 0.18), -1)
            L = np.linalg.eigvalsh(Q)[-1]
            solution, start, box = 0.35*upper, 0.85*upper, Box(0, upper)

            def G(u):
                h = u - solution
                value = diagonal*h
                value[:-1] += 0.18*h[1:]
                value[1:] += 0.18*h[:-1]
                return value

            for method, count in zip((alg1, konnov, extragradient), counts):
                with self.subTest(n=n, method=method.__name__):
                    result = run(lambda u: method.step(u, G, box, L), start, solution)
                    self.assertTrue(result.converged)
                    self.assertEqual(result.iterations, count)
                    self.assertTrue(np.all(result.path >= 0))
                    self.assertTrue(np.all(result.path <= upper))


class RunnerTests(unittest.TestCase):
    def test_keeps_final_update_at_iteration_limit(self):
        result = run(lambda u: (u/2, {}), [1.0], [0.0], max_iterations=1)
        self.assertEqual(result.iterations, 1)
        np.testing.assert_array_equal(result.path[:, 0], [1, 0.5])
        self.assertEqual(result.status, 'max_iterations')

    def test_stop_and_stagnation_are_not_solution_certificates(self):
        for info, status in [({}, 'stagnated'), ({'stop': 'gap = 0'}, 'algorithm_stop')]:
            result = run(lambda u: (u, info), [1.0], [0.0])
            self.assertFalse(result.converged)
            self.assertEqual(result.status, status)
        result = run(lambda u: (u, {}), [0.0], [0.0])
        self.assertTrue(result.converged)
        self.assertEqual(result.iterations, 0)


if __name__ == '__main__':
    unittest.main()
