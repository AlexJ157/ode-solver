from . import parser, classifier, analytical


def solve_ode(ode_string):
    equation = parser.parse_ode(ode_string)
    rhs = classifier.normalize_first_order(equation)
    classification = classifier.classify_first_order(rhs)
    data = classification.data

    if classification.method == "linear":
        return analytical.integrating_factor(data)
    if classification.method == "separable":
        return analytical.separable(data)
    if classification.method == "homogeneous":
        return analytical.homogeneous(data)

    print("No analytical method found — numerical methods not yet implemented")
    return None, []
