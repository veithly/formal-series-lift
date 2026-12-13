from math import gcd
from random import Random
import unittest

from formal_series_lift import lift_factors, multiply, solve_shifted_quadratic


def reference_product(a, b, n):
    out = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < n:
                out[i + j] += x * y
    return tuple(out)


class SeriesTests(unittest.TestCase):
    def test_known_linear_factor_seed(self):
        g, h = lift_factors([6, 1, 0, 0], 2, 3)
        self.assertEqual((g[0], h[0]), (2, 3))
        self.assertEqual(reference_product(g, h, 4), (6, 1, 0, 0))

    def test_coprime_lift_differential(self):
        rng = Random(2497)
        checked = 0
        for a0 in range(-12, 13):
            for b0 in range(-12, 13):
                if gcd(a0, b0) != 1:
                    continue
                target = (a0 * b0,) + tuple(rng.randrange(-20, 21) for _ in range(18))
                a, b = lift_factors(target, a0, b0)
                self.assertEqual((a[0], b[0]), (a0, b0))
                self.assertEqual(reference_product(a, b, len(target)), target)
                checked += 1
        self.assertEqual(checked, 368)

    def test_quadratic_by_roundtrip(self):
        rng = Random(98634)
        for c in range(-8, 9):
            for precision in range(21):
                x = tuple(rng.randrange(-40, 41) for _ in range(precision))
                conv = reference_product(x, x, max(0, precision - 1))
                expected = tuple(v + (c * conv[i - 1] if i else 0)
                                 for i, v in enumerate(x))
                self.assertEqual(solve_shifted_quadratic(expected, c), x)

    def test_zero_valuation(self):
        self.assertEqual(solve_shifted_quadratic([0, 0, 4, 0, 0, 0], 2), (0, 0, 4, 0, 0, -32))
        a, b = lift_factors([0, 1, -1], 0, -1)
        self.assertEqual(reference_product(a, b, 3), (0, 1, -1))

    def test_invalid(self):
        for t, a, b in [([], 1, 1), ([5], 2, 3), ([4], 2, 2)]:
            with self.assertRaises(ValueError):
                lift_factors(t, a, b)
        with self.assertRaises(TypeError):
            solve_shifted_quadratic([1.0], 2)
        with self.assertRaises(ValueError):
            multiply((1,), (1,), -1)

    def test_multiplication(self):
        self.assertEqual(multiply([1, 2, 3], [1, -1], 5), (1, 1, 1, -3, 0))
        self.assertEqual(multiply([], [1], 4), (0, 0, 0, 0))


if __name__ == "__main__":
    unittest.main()
