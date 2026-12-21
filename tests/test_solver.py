import subprocess
import sys
import unittest

import sympy as sp

from ode_solver import solve_ode
from ode_solver.classifier import classify_first_order, normalize_first_order
from ode_solver.parser import dydx, parse_ode, x, y


class SolverTests(unittest.TestCase):
    def test_input_notation(self):
        equation = parse_ode("dy/dx + 2y = (x+y)/(x-y)")
        self.assertEqual(equation.lhs, dydx + 2*y(x))
        self.assertEqual(equation.rhs, (x + y(x)) / (x - y(x)))

    def test_derivative_coefficient(self):
        self.assertEqual(normalize_first_order(parse_ode("xy' = y")), y(x)/x)

    def test_exponential_notation(self):
        with self.assertRaises(ValueError):
            parse_ode("y' = 1e-3*y")
        self.assertEqual(parse_ode("y' = 0.001*y").rhs, y(x)/1000)
        self.assertEqual(parse_ode("y' = 2e^x").rhs, 2*sp.exp(x))

    def test_undefined_values(self):
        for equation in ["y' = log(0)", "y' = 0^(-1)"]:
            with self.assertRaises(ValueError):
                solve_ode(equation)

    def test_method_selection(self):
        examples = [
            ("y' + 2y = e^x", "linear"),
            ("y' = x(1+y^2)", "separable"),
            ("y' = (x+y)/(x-y)", "homogeneous"),
            ("y' = x+y^2", "numerical"),
        ]
        for equation, expected in examples:
            with self.subTest(equation=equation):
                rhs = normalize_first_order(parse_ode(equation))
                self.assertEqual(classify_first_order(rhs).method, expected)

    def test_original_examples(self):
        # Pair each input with the expected right-hand side of y' = f(x,y).
        examples = [
            ("y' + 2*y = e^x", sp.exp(x) - 2*y(x)),
            ("y' - 3*y = 0", 3*y(x)),
            ("y' + y = x**2", x**2 - y(x)),
            ("y' = x**2", x**2),
            ("y' = y**2", y(x)**2),
            ("y' = x*y", x*y(x)),
            ("y' = e^x/y", sp.exp(x) / y(x)),
            ("y' = x*y**2 + x", x*y(x)**2 + x),
        ]
        for equation, rhs in examples:
            with self.subTest(equation=equation):
                solution, steps = solve_ode(equation)
                self.assertTrue(steps)
                # Linear answers are equations. Separable answers can have several branches.
                answers = [solution.rhs] if isinstance(solution, sp.Equality) else solution
                self.assertTrue(answers)
                for answer in answers:
                    derivative = sp.diff(answer, x)
                    expected = rhs.subs(y(x), answer)
                    self.assertEqual(sp.simplify(derivative - expected), 0)

    def test_implicit_homogeneous_solution(self):
        solution, _ = solve_ode("y' = (x+y)/(x-y)")
        # If both sides are equal, the derivative of their difference is zero.
        derivative = sp.diff(solution.lhs - solution.rhs, x)
        rhs = (x + y(x)) / (x - y(x))
        self.assertEqual(sp.simplify(derivative.subs(dydx, rhs)), 0)

    def test_euler_fallback(self):
        points, _ = solve_ode("y' = x+y^2", initial=(0, 1), end=0.25, step=0.1)
        self.assertEqual(len(points), 4)
        self.assertEqual(points[0], (0, 1))
        self.assertAlmostEqual(points[1][1], 1.1)
        self.assertAlmostEqual(points[2][1], 1.231)
        # Only 0.05 remains after the first two steps.
        self.assertEqual(points[-1][0], 0.25)
        self.assertAlmostEqual(points[-1][1], 1.31676805)

    def test_missing_initial_values(self):
        result, _ = solve_ode("y' = x+y^2")
        self.assertIsNone(result)

    def test_invalid_equations(self):
        for equation in ["y' = (x+", "y' = 1/0", "y' = x = 2", "y = x"]:
            with self.subTest(equation=equation):
                with self.assertRaises(ValueError):
                    solve_ode(equation)

    def test_invalid_step_size(self):
        for step in [0, -0.1]:
            with self.assertRaises(ValueError):
                solve_ode("y' = x+y^2", initial=(0, 1), end=1, step=step)

    def test_cli_recovers_after_bad_input(self):
        # Enter a broken equation, then a valid one, then a blank line to quit.
        result = subprocess.run(
            [sys.executable, "main.py"],
            input="y' = (x+\ny' = x\n\n",
            text=True, capture_output=True, check=True, timeout=10,
        )
        self.assertIn("Could not solve", result.stdout)
        self.assertIn("Integrating factor", result.stdout)
