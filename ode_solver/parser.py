import ast
import re
import sympy as sp

x = sp.Symbol("x")
y = sp.Function("y")
dydx = y(x).diff(x)
names = {"x": x, "y": y(x), "D": dydx, "e": sp.E, "pi": sp.pi}
functions = {"sin": sp.sin, "cos": sp.cos, "tan": sp.tan, "exp": sp.exp,
             "log": sp.log, "ln": sp.log, "sqrt": sp.sqrt}


def parse_ode(equation):
    if equation.count("=") != 1 or len(equation) > 250:
        raise ValueError("Enter one short equation, e.g. y' + 2y = x")
    if not re.fullmatch(r"[a-z0-9.+*/^()= '\-]+", equation):
        raise ValueError("Unsupported characters")
    # A number followed by e and a signed exponent can be mistaken for multiplication.
    if re.search(r"[0-9.]e[+-]?[0-9]", equation):
        raise ValueError("Use decimals like 0.001 for 1e-3, or *e for Euler's number.")
    text = equation.replace("dy/dx", "D").replace("y'", "D")
    left, right = text.split("=")
    return sp.Eq(parse_expression(left), parse_expression(right), evaluate=False)


def parse_expression(text):
    text = text.strip().replace("^", "**")
    # Insert missing multiplication signs in 2y, 3(x+1) and xy.
    text = re.sub(r"(?<=[0-9)])\s*(?=[a-zA-Z(])", "*", text)
    text = re.sub(r"(?<=[xy])(?=[xyD(])", "*", text)
    try:
        tree = ast.parse(text, mode="eval")
        expression = convert(tree.body)
    except SyntaxError as exc:
        raise ValueError("Check brackets, operators and derivative notation.") from exc
    if expression.has(sp.zoo, sp.oo, -sp.oo, sp.nan):
        raise ValueError("The expression contains an undefined or infinite value.")
    return expression


def convert(node):
    # Build SymPy expressions only from the supported maths syntax.
    if isinstance(node, ast.Name) and node.id in names:
        return names[node.id]
    if isinstance(node, ast.Constant) and type(node.value) in (float, int):
        return sp.Rational(str(node.value))
    if isinstance(node, ast.UnaryOp):
        if isinstance(node.op, ast.USub):
            return -convert(node.operand)
        if isinstance(node.op, ast.UAdd):
            return convert(node.operand)
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
        if node.func.id in functions and len(node.args) == 1 and not node.keywords:
            function = functions[node.func.id]
            argument = convert(node.args[0])
            return function(argument)
    if isinstance(node, ast.BinOp):
        # Work out both sides before applying their operator.
        a = convert(node.left)
        b = convert(node.right)
        if isinstance(node.op, ast.Add):
            return a + b
        if isinstance(node.op, ast.Sub):
            return a - b
        if isinstance(node.op, ast.Mult):
            return a * b
        if isinstance(node.op, ast.Div):
            if b == 0:
                raise ValueError("Division by zero")
            return a / b
        if isinstance(node.op, ast.Pow):
            if b.is_number and abs(b) > 1000:
                raise ValueError("Exponent too large")
            return a ** b
    raise ValueError("Use x, y, y', numbers and supported maths functions.")
