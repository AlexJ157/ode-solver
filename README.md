# ODE Solver

A Python command-line tool that solves first-order ordinary differential equations
and shows the working. It uses SymPy for symbolic maths and falls back to Euler’s
method when it cannot find a supported analytical solution.

## Getting started

With Python installed, open PowerShell in the project folder. The solver was tested
with Python 3.12 and SymPy 1.14.0.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python main.py
```

Enter one equation at a time. Press Enter on a blank line to quit.
Use `y'` or `dy/dx` for the derivative and `^` or `**` for powers.
The parser accepts shorthand such as `2y` and `3(x+1)`. Use `*` for clarity.
Write small numbers as decimals (e.g. `0.001` instead of `1e-3`) and use
`e` for Euler’s number, as in `2*e^x`.

## Choosing a method

The solver rearranges the equation to isolate the derivative, then tries
the following methods in order. If more than one applies, the first match wins.

| Method | Example input | How it works |
| --- | --- | --- |
| Integrating factor | `y' + 2y = e^x` | Multiply by a factor that turns the left side into a product derivative. |
| Separation of variables | `y' = x(1+y^2)` | Group the terms in y and x on opposite sides and integrate. |
| Homogeneous substitution | `y' = (x+y)/(x-y)` | Substitute y = zx to obtain a separable equation in z and x. |

## Examples

### Analytical solution

For `y' + 2y = e^x`, the solver shows each step. The final two lines are

```text
Integrate both sides: y*exp(2*x) = C + exp(3*x)/3
Divide by the integrating factor: y = C*exp(-2*x) + exp(x)/3
```

Here, `C` is an arbitrary constant and `exp(x)` means e raised to the power x.

### Euler approximation

Enter `y' = x + y^2`. When prompted, use starting x = 0, starting y = 1,
final x = 0.25 and step size = 0.1. Each step adds the current slope
multiplied by the change in x to the previous y value.

| x | Approximate y |
| ---: | ---: |
| 0 | 1 |
| 0.1 | 1.1 |
| 0.2 | 1.231 |
| 0.25 | 1.31676805 |

The final step is shortened to 0.05 to reach the endpoint exactly.

## Tests

Run the test suite from the project folder with the virtual environment active.

```powershell
python -m unittest discover -s tests -v
```

The tests cover parsing, method selection, analytical solutions, Euler steps
and invalid input. They check analytical answers by differentiating them
and substituting them back into the original equation.

## Limitations

- The solver handles one first-order equation at a time. Some solutions remain
  implicit. Check domains and any solutions lost when dividing by a variable expression.
- Initial conditions apply only to Euler’s method. Use a positive step size in
  either direction, with at most 10,000 steps. Try a smaller step to check how
  sensitive the approximation is to step size.
