"""Check the finite arithmetic in the proofs of the bounds on pi."""

from fractions import Fraction
from math import comb, prod

TARGET = Fraction(61, 20)
UPPER_TARGET = Fraction(16, 5)


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def pythagorean_bounds():
    radius_squared = 625
    points = ((25, 0), (24, 7), (20, 15), (15, 20), (7, 24), (0, 25))
    require(
        all(x * x + y * y == radius_squared for x, y in points),
        "A vertex is off the circle",
    )
    inner_area = Fraction(0)
    outer_area = Fraction(0)
    for (x, y), (next_x, next_y) in zip(points, points[1:]):
        determinant = x * next_y - y * next_x
        dot_product = x * next_x + y * next_y
        require(determinant > 0, "The circle vertices must be in counterclockwise order")
        inner_area += Fraction(determinant, 2)
        outer_area += Fraction(radius_squared * determinant, radius_squared + dot_product)

    require(inner_area == Fraction(965, 2), "Inner area")
    require(outer_area == Fraction(38125, 77), "Outer area")
    lower = 4 * inner_area / radius_squared
    upper = 4 * outer_area / radius_squared
    require(TARGET < lower < upper < UPPER_TARGET, "The polygon bounds must pass both targets")
    require((lower + upper) / 2 == Fraction(30111, 9625), "Midpoint")
    require((upper - lower) / 2 == Fraction(389, 9625), "Midpoint error bound")
    return lower, upper


def gregory(terms):
    return 4 * sum(Fraction((-1) ** k, 2 * k + 1) for k in range(terms))


def basel(terms):
    return 6 * sum(Fraction(1, n * n) for n in range(1, terms + 1))


def wallis(factors):
    return 2 * prod(Fraction(4 * k * k, 4 * k * k - 1) for k in range(1, factors + 1))


def main():
    sqrt2_upper = Fraction(17, 12)
    sqrt3_upper = Fraction(26, 15)
    require(sqrt2_upper**2 > 2, "Upper bound on sqrt(2)")
    require(sqrt3_upper**2 > 3, "Upper bound on sqrt(3)")
    octagon_squared = 32 - 16 * sqrt2_upper
    dodecagon_squared = 72 - 36 * sqrt3_upper
    tangent_target = Fraction(1, 5)
    require(12 * (2 - sqrt3_upper) == UPPER_TARGET, "Outer dodecagon threshold")
    require(
        sqrt2_upper - 1 == 2 * tangent_target / (1 - tangent_target**2)
        and 16 * tangent_target == UPPER_TARGET,
        "Outer hexadecagon threshold",
    )

    lower, upper = pythagorean_bounds()
    machin = 16 * (Fraction(1, 5) - Fraction(1, 375)) - Fraction(4, 239)
    riemann = 48 * sum(Fraction(1, 144 + k * k) for k in range(1, 13))
    integral_cap = sum(Fraction((-1) ** k * comb(4, k), k + 5) for k in range(5))
    require(integral_cap == Fraction(1, 630), "Integral of x^4(1-x)^4")
    require(gregory(10) < TARGET, "Gregory with ten terms")
    require(basel(10) < TARGET**2, "Basel with ten terms")
    require(wallis(7) < TARGET, "Wallis with seven factors")

    # Each row contains a lower bound on pi raised to the indicated power.
    bounds = [
        ("Inscribed octagon", octagon_squared, 2),
        ("Inscribed dodecagon", dodecagon_squared, 2),
        ("Area of the inscribed hexadecagon", octagon_squared, 2),
        ("Pythagorean points", lower, 1),
        ("Arcsine", Fraction(25, 8), 1),
        ("Arctangent at 1/sqrt(3)", Fraction(256, 27), 2),
        ("Arctangent addition", Fraction(505, 162), 1),
        ("Machin", machin, 1),
        ("Gregory-Leibniz", gregory(12), 1),
        ("Nilakantha", 3 + Fraction(1, 6) - Fraction(1, 30), 1),
        ("BBP", 4 - Fraction(2, 4) - Fraction(1, 5) - Fraction(1, 6), 1),
        ("Polynomial integral bound", Fraction(46, 15), 1),
        ("Cauchy-Schwarz", 4 * (Fraction(6, 13) + Fraction(6, 19)), 1),
        ("Right Riemann sum", riemann, 1),
        ("Integral for 22/7 - pi", Fraction(22, 7) - integral_cap, 1),
        ("Basel", basel(11), 2),
        ("Zeta at 4", Fraction(90), 4),
        ("Zeta at 6", Fraction(945), 6),
        ("Wallis", wallis(8), 1),
        ("Viete", octagon_squared, 2),
        ("Fixed-end string", Fraction(48, 5), 2),
    ]
    for method, bound, exponent in bounds:
        require(bound > TARGET**exponent, method)
    print(f"Verified {len(bounds)} lower-bound comparisons with exact arithmetic.")
    print(f"Pythagorean points: {lower} < pi < {upper}")


if __name__ == "__main__":
    main()
