"""Theorem 1 for finite rational pairs. Usage: python membership.py 5 10"""
import argparse
from fractions import Fraction as Q


def classify(a, b):
    if isinstance(a, float) or isinstance(b, float):
        raise TypeError("Pass exact fraction strings or integers")
    a, b = Q(a), Q(b)
    if a < Q(3, 2) or b < a:
        return False, "outside the ordered cone"
    g = b / a
    d = 1 + g * g - a
    if d < 0 or a > max(g * g + g / (g + 1), 1 - g + 3 * g * g / 2):
        return False, "global bound"
    if Q(163, 100) <= g <= Q(178, 100) and a >= 3:
        s = d * (a * (g * g - 1) + 2 * g) - g * g
        l = (2 * g + 2 - 2 * a / g) * (2 * g / (2 - g) - a) / (a - 1) - (
            2 * a + 1 - 2 * a / g
        )
        return s >= 0 or l >= 0, "first gap"
    if Q(1849, 1000) <= g <= Q(1878, 1000) and a >= Q(41, 10):
        X = g / (g - d)
        V = g * X
        Z = (a - g) * X
        Y = (a - 1) * V + 1 - Z
        M = (a * g * V - 1 - Z) / (a - 1)
        s = d * (a * g * M - Y) - g * g
        D = (2 * g / (2 - g) - a) / (a - 1)
        I = (D + g / (2 - g) - a) / (a - 1)
        l = D + I - a - (a - 1) * (a - g) / (g * g + g - a)
        return s >= 0 or l >= 0, "second gap"
    return True, "global bounds suffice"


def top(g, steps=80):
    """Enclose H(g) by rational bisection. Returns a lower and upper bound."""
    g = Q(g)
    if g < 1:
        raise ValueError("g must be at least one")
    lo = g * g + g / (1 + g)
    hi = min(1 + g * g, max(lo, 1 - g + 3 * g * g / 2))
    assert classify(lo, g * lo)[0]
    if classify(hi, g * hi)[0]:
        return hi, hi
    for _ in range(steps):
        mid = (lo + hi) / 2
        if classify(mid, g * mid)[0]:
            lo = mid
        else:
            hi = mid
    return lo, hi


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("a", type=Q)
    parser.add_argument("b", type=Q)
    args = parser.parse_args()
    yes, rule = classify(args.a, args.b)
    print("IN" if yes else "OUT", rule, sep=" | ")
