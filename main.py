import sympy as sp
from ode_solver import solve_ode


def format_step(value):
    """Display SymPy equations and multiple solutions in familiar notation."""
    if isinstance(value, sp.Equality):
        text = f"{value.lhs} = {value.rhs}"
    elif isinstance(value, list):
        text = " or ".join(f"y = {answer}" for answer in value)
    else:
        text = str(value)
    return text.replace("Derivative(y(x), x)", "y'").replace("y(x)", "y").replace("**", "^")


def run_euler(equation):
    print("No analytical solution found. Using Euler's method.")
    x0 = float(input("Starting x: "))
    y0 = float(input("Starting y: "))
    end = float(input("Final x: "))
    step = float(input("Step size (positive): "))

    points, steps = solve_ode(equation, initial=(x0, y0), end=end,
                              step=step, force_euler=True)
    for label, value in steps:
        print(f"{label}: {format_step(value)}")
    print("Next y = current y + change in x * slope")
    print(f"{'x':>14} {'Approximate y':>18}")
    for x, y in points:
        print(f"{x:14.9g} {y:18.10g}")


def main():
    print("First-order ODE solver")
    print("Example: y' + 2y = e^x")
    print("Press Enter on a blank line to quit.")

    while True:
        equation = input("\nEnter an ODE: ").strip()
        if not equation:
            break

        try:
            solution, steps = solve_ode(equation)
            if solution is None:
                run_euler(equation)
                continue

            for label, value in steps:
                print(f"{label}: {format_step(value)}")
            # Some methods already include the final answer in the last step.
            if not steps or steps[-1][1] != solution:
                print(f"Solution: {format_step(solution)}")
        except (ValueError, ArithmeticError, TypeError, NotImplementedError) as error:
            print(f"Could not solve: {error}")


if __name__ == "__main__":
    try:
        main()
    except (EOFError, KeyboardInterrupt):
        print()
