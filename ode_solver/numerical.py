import math
import sympy as sp
from .parser import x, y


def euler(rhs, x0, y0, end, step):
    """Approximate y' = f(x, y) and return the points starting at (x0, y0)."""
    if not all(math.isfinite(v) for v in (x0, y0, end, step)) or step <= 0:
        raise ValueError("Use finite values and a positive step size.")

    distance = abs(end - x0)
    if distance / step > 10000:
        raise ValueError("Choose a larger step size (maximum 10,000 steps).")

    # Turn the symbolic right-hand side into a function of two numbers.
    Y = sp.Symbol("Y")
    slope = sp.lambdify((x, Y), rhs.subs(y(x), Y), "math")

    points = [(x0, y0)]
    direction = 1 if end >= x0 else -1
    steps = math.ceil(distance / step)

    for i in range(1, steps + 1):
        current_x, current_y = points[-1]
        # Shorten the last step to finish exactly at the requested endpoint.
        next_x = x0 + direction * i * step
        if i == steps or direction * (next_x - end) >= 0:
            next_x = end
        h = next_x - current_x
        if h == 0:
            raise ValueError("Step size is too small to change x.")

        try:
            next_y = float(current_y + h * slope(current_x, current_y))
        except (ArithmeticError, ValueError, TypeError) as error:
            raise ValueError(f"Cannot evaluate the slope at x={current_x}.") from error
        if not math.isfinite(next_y):
            raise ValueError(f"Euler approximation overflowed at x={next_x}.")

        points.append((next_x, next_y))
        if next_x == end:
            break

    return points
