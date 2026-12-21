import sympy as sp
from . import parser, classifier, analytical, numerical


def solve_ode(ode_string, *, initial=None, end=None, step=0.1, force_euler=False):
    """Try an analytical solution first, unless force_euler is set."""
    equation = parser.parse_ode(ode_string)
    rhs = classifier.normalize_first_order(equation)

    if not force_euler:
        classification = classifier.classify_first_order(rhs)
        data = classification.data
        solution = None
        try:
            if classification.method == "linear":
                solution, steps = analytical.integrating_factor(data)
            elif classification.method == "separable":
                solution, steps = analytical.separable(data)
            elif classification.method == "homogeneous":
                solution, steps = analytical.homogeneous(data)
        except NotImplementedError:
            # SymPy could not finish the integration. Try Euler below.
            pass

        if solution is not None:
            # Some equations have several solutions. Check each for unfinished integrals.
            answers = solution if isinstance(solution, list) else [solution]
            if not any(answer.has(sp.Integral) for answer in answers):
                return solution, steps

    if initial is None or end is None:
        return None, [("Euler required", "Supply initial=(x0, y0) and end.")]

    x0, y0 = initial
    points = numerical.euler(rhs, x0, y0, end, step)
    return points, [("Method", "Euler approximation"), ("Slope", rhs)]
