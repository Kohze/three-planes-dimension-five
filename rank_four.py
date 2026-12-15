"""Bounds at the first crossover for the four-form corollary."""
from check_second import Q, I


def short(g, a):
    return (1 + g * g - a) * (a * (g * g - 1) + 2 * g) - g * g


g = I(Q(174903, 100000), Q(174904, 100000))
a = I(Q(37883, 10000), Q(37885, 10000))
assert short(g.l, a.l) > 0 and short(g.h, a.h) < 0
Z = 2 * a / g - 2
Y = 2 * a - 1 - Z
q = 2 * g - Z
L = q * g / (2 - g)
bounds = [
    u / (m + x + 2 * u)
    for m, x, u in [(2 / g, I(1), Z), (I(2), Z, Y), (2 * g, Y, L), (q + Y, L, L)]
]
X = g / (g - 1 - g * g + a)
e = g * X - 1
f = (a - g) * X
l = 1 / (X - 1)
lower = l / (1 + e + f + l + e * l)
assert max(v.h for v in bounds) < Q(343, 1000) < Q(345, 1000) < lower.l
print("Rank four strict separation passed.")
