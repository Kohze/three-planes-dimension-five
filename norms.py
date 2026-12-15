"""Additional norm calculations only. Requires SymPy."""
from sympy import (
    symbols,
    degree,
    Poly,
    LC,
    gcd,
    cancel,
    fraction,
    resultant,
    subresultants,
    Rational,
)

g, a = symbols("g a")
d = 1 + g * g - a
S1 = d * (a * (g * g - 1) + 2 * g) - g * g
L1 = (2 * g + 2 - 2 * a / g) * (2 * g / (2 - g) - a) / (a - 1) - (2 * a + 1 - 2 * a / g)
X = g / (g - d)
V = g * X
Z = (a - g) * X
Y = (a - 1) * V + 1 - Z
M = (a * g * V - 1 - Z) / (a - 1)
S2 = d * (a * g * M - Y) - g * g
D = (2 * g / (2 - g) - a) / (a - 1)
I = (D + g / (2 - g) - a) / (a - 1)
L2 = D + I - a - (a - 1) * (a - g) / (g * g + g - a)
for index, (s, l, remove, prime, deg, expected) in enumerate(
    [
        (S1, L1, g * (g - 1), 11, 11, (-Rational(725, 32), Rational(184, 9))),
        (S2, L2, -((g - 1) ** 3), 73, 24, (Rational(969, 2), -Rational(65536, 1127))),
    ],
    1,
):
    s, l = [fraction(cancel(t))[0] for t in (s, l)]
    chain = subresultants(s, l, a)
    assert degree(chain[-2], a) == 1
    r = resultant(s, l, a)
    assert r == chain[-1] or r == -chain[-1]
    p = cancel(r / remove)
    assert degree(p, g) == deg and Poly(p, g).domain.is_ZZ
    assert LC(p, g) % prime and Poly(p, g, modulus=prime).is_irreducible
    b = -chain[-2].coeff(a, 0) / chain[-2].coeff(a, 1)
    assert degree(gcd(p, chain[-2].coeff(a, 1)), g) == 0
    norms = []
    for term in [(g - d) / d, (2 * g + 2 - 2 * a / g) * g / (2 - g)]:
        u, v = fraction(cancel(term.subs(a, b)))
        norm = (
            LC(p, g) ** (degree(v, g) - degree(u, g))
            * resultant(p, u, g)
            / resultant(p, v, g)
        )
        norms.append(norm)
    assert tuple(norms) == expected
    print("Crossing", index, "degree", deg, "irreducible modulo", prime, "norms", norms)
