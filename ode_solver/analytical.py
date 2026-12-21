import sympy as sp
from .parser import x, y, dydx

C = sp.Symbol("C")


def integrating_factor(data):
    P, Q = data["P"], data["Q"]
    factor = sp.exp(sp.integrate(P, x))
    product = factor * y(x)
    integral = sp.integrate(factor * Q, x)

    # Divide both sides by the integrating factor to isolate y.
    solution = sp.Eq(y(x), sp.simplify((integral + C) / factor))
    steps = [
        ("Standard form", sp.Eq(dydx + P*y(x), Q)),
        ("Coefficients", f"P(x) = {P}, Q(x) = {Q}"),
        ("Integrating factor", factor),
        ("Multiply through", f"d/dx({product}) = {factor * Q}"),
        ("Integrate both sides", sp.Eq(product, integral + C)),
        ("Divide by the integrating factor", solution),
    ]
    return solution, steps


def solve_for_y(equation, steps):
    # Keep the implicit equation if SymPy cannot isolate y.
    try:
        solutions = sp.solve(equation, y(x))
    except NotImplementedError:
        solutions = []

    if solutions:
        steps.append(("Solved for y", solutions))
        return solutions, steps
    return equation, steps


def separable(data):
    f_x, g_y = data["f(x)"], data["g(y)"]

    # Use Y as the integration variable, then put y(x) back.
    Y = sp.Symbol("Y")
    left = sp.integrate(1 / g_y.subs(y(x), Y), Y)
    right = sp.integrate(f_x, x)
    equation = sp.Eq(left.subs(Y, y(x)), right + C)

    steps = [
        ("Factorise", f"dy/dx = ({f_x})({g_y})"),
        ("Check for constant solutions before dividing", f"{g_y} = 0"),
        ("Separate variables", f"dy/({g_y}) = ({f_x}) dx"),
        ("Integrate both sides", equation),
    ]
    return solve_for_y(equation, steps)


def homogeneous(data):
    z = sp.Symbol("z")
    g_z = data["G_z"]
    difference = sp.simplify(g_z - z)
    steps = [
        ("Substitution", "Let z = y/x, so y = zx"),
        ("Differentiate", "dy/dx = z + x dz/dx"),
        ("Substitute", f"x dz/dx = {difference}"),
    ]

    if difference == 0:
        steps.append(("Constant ratio", "dz/dx = 0, so z = C"))
        return sp.Eq(y(x), C*x), steps

    steps.append(("Check for constant ratios before dividing", f"{difference} = 0"))
    steps.append(("Separate variables", f"dz/({difference}) = dx/x"))
    left = sp.integrate(1 / difference, z)
    equation = sp.Eq(left, sp.log(x) + C)
    steps.append(("Integrate both sides", equation))

    equation = equation.subs(z, y(x)/x)
    steps.append(("Substitute back z = y/x", equation))
    return solve_for_y(equation, steps)
