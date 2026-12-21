from dataclasses import dataclass
import sympy as sp
from .parser import x, y, dydx


@dataclass
class Classification:
    order: int
    method: str
    data: dict


def classify_first_order(rhs):
    # Try the simplest method first. An equation may match more than one.
    methods = [
        ("linear", is_linear),
        ("separable", is_separable),
        ("homogeneous", is_homogeneous),
    ]
    for method, check in methods:
        matches, data = check(rhs)
        if matches:
            return Classification(order=1, method=method, data=data)

    return Classification(order=1, method="numerical", data={})


def normalize_first_order(eq):
    solved = sp.solve(eq, dydx)
    if len(solved) == 0:
        raise ValueError("Could not isolate dy/dx")
    if len(solved) > 1:
        raise ValueError("Equation is nonlinear in dy/dx - not solvable by these methods")
    return solved[0]


def is_linear(rhs):
    try:
        poly = sp.Poly(rhs, y(x))
    except sp.PolynomialError:
        return False, None

    if poly.degree() > 1:
        return False, None

    # y' = a(x)*y + b(x) becomes y' + P(x)*y = Q(x).
    # Missing terms have coefficient zero.
    P = -poly.coeff_monomial(y(x))
    Q = poly.coeff_monomial(1)
    return True, {"P": P, "Q": Q}


def is_separable(rhs):
    # Treat y as a separate variable so y(x) doesn't count as containing x.
    Y = sp.Symbol("Y")
    expression = rhs.subs(y(x), Y)
    factors = sp.factor(sp.together(expression)).as_ordered_factors()

    f_x = sp.Integer(1)
    g_y = sp.Integer(1)
    for factor in factors:
        if not factor.has(Y):
            f_x *= factor
        elif not factor.has(x):
            g_y *= factor
        else:
            return False, None

    g_y = g_y.subs(Y, y(x))
    return True, {"f(x)": f_x, "g(y)": g_y}


def is_homogeneous(rhs):
    z = sp.Symbol('z')
    substituted = rhs.subs(y(x), z*x)
    simplified = sp.simplify(substituted)

    if simplified.has(x):
        return False, None

    return True, {"G_z": simplified}
