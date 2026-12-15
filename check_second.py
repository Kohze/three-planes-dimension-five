"""Rational interval certificates. Run with normal Python assertions."""
if not __debug__:
    raise RuntimeError("Run without -O")
from fractions import Fraction as Q


class I:
    def __init__(self, l, h=None):
        self.l = Q(l)
        self.h = Q(h) if h is not None else self.l
        assert self.l <= self.h

    def __add__(x, y):
        y = iv(y)
        return I(x.l + y.l, x.h + y.h)

    __radd__ = __add__

    def __neg__(x):
        return I(-x.h, -x.l)

    def __sub__(x, y):
        return x + -y

    def __rsub__(x, y):
        return -x + y

    def __mul__(x, y):
        y = iv(y)
        b = [p * q for p in (x.l, x.h) for q in (y.l, y.h)]
        return I(min(b), max(b))

    __rmul__ = __mul__

    def inv(x):
        assert x.l * x.h > 0
        return I(1 / x.h, 1 / x.l)

    def __truediv__(x, y):
        return x * iv(y).inv()

    def __rtruediv__(x, y):
        return -(-iv(y)) * x.inv()

    def __repr__(x):
        return "[%f,%f]" % (x.l, x.h)


def iv(v):
    return v if isinstance(v, I) else I(v)


def C(g):
    return 1 - g + 3 * g * g / 2


def conditions(g, u, p, v, mid):
    a = C(g)
    L = g / (2 - g) * p
    h = (2 / (g * (2 - g)) - 1) * p
    D = [u, u, *mid, h, L]
    N = len(D) - 1
    M = [2 * u] + [p + x for x in D[2:N]]
    E = [D[i + 1] if i != N - 2 else v for i in range(1, N)]
    Z = [a * M[i - 1] - D[i] - E[i - 1] for i in range(1, N - 1)]
    # second and third at J equal L, which follows from C formula
    vals = [p - u, D[2] - p, D[2] - (2 * a / g - 2) * u, h - v, g * (p + v) - p - h]
    for i in range(1, N - 1):
        vals.extend(
            [
                E[i - 1] - D[i],
                Z[i - 1] - E[i - 1],
                E[i] - Z[i - 1],
                a * g * M[i - 1] - E[i - 1] - (a * M[i] - D[i + 1]),
            ]
        )
    return vals + [L - h]


class Dual:
    def __init__(s, x, d=0):
        s.x = iv(x)
        s.d = iv(d)

    def __add__(s, t):
        t = dual(t)
        return Dual(s.x + t.x, s.d + t.d)

    __radd__ = __add__

    def __neg__(s):
        return Dual(-s.x, -s.d)

    def __sub__(s, t):
        return s + -t

    def __rsub__(s, t):
        return -s + t

    def __mul__(s, t):
        t = dual(t)
        return Dual(s.x * t.x, s.x * t.d + s.d * t.x)

    __rmul__ = __mul__

    def inv(s):
        return Dual(1 / s.x, -s.d / s.x / s.x)

    def __truediv__(s, t):
        return s * dual(t).inv()

    def __rtruediv__(s, t):
        return s.inv() * t


def dual(t):
    return t if isinstance(t, Dual) else Dual(t)


def S(g, a):
    d = 1 + g * g - a
    X = g / (g - d)
    V = g * X
    Z = (a - g) * X
    Y = (a - 1) * V + 1 - Z
    M = (a * g * V - 1 - Z) / (a - 1)
    return d * (a * g * M - Y) - g * g


def Lg(g, a):
    R = g / (2 - g)
    D = (2 * R - a) / (a - 1)
    I0 = (D + R - a) / (a - 1)
    return D + I0 - a - (a - 1) * (a - g) / (g * g + g - a)


def check(g, **vals):
    for k, v in vals.items():
        if iv(v).l <= 0:
            raise ValueError(k, g, v)


def root(f, g):
    l = Q(41, 10)
    h = Q(45, 10)
    assert f(g, l) > 0 and f(g, h) < 0, (g, l, h)
    for i in range(24):
        m = (l + h) / 2
        if f(g, m) > 0:
            l = m
        else:
            h = m
    return I(l, h)


def bounds(f, g):
    return I(root(f, g.l).l, root(f, g.h).h)


def deriv(f, g, a):
    dg = f(Dual(g, 1), Dual(a)).d
    da = f(Dual(g), Dual(a, 1)).d
    check(g, dg=dg, da=-da)
    return -dg / da


def short(g, a):
    d = 1 + g * g - a
    X = g / (g - d)
    V = g * X
    Z = (a - g) * X
    Y = (a - 1) * V + 1 - Z
    M = (a * g * V - 1 - Z) / (a - 1)
    H = a * M - (M - 1) - Y
    h = 1 / d - 1
    L = (g - d) / d
    check(
        g,
        Z=Z - V + 1,
        ym=Y - M + 1,
        HY=H - Y,
        LH=L - H,
        hy=h - Y,
        lh=L - h,
        dm=M - 1 - Z,
        gh=g * (1 + Y) - 1 - h,
        gm=g * (1 + Z) - M,
    )


def long(g, a):
    R = g / (2 - g)
    Z = 2 * a / g - 2
    q = 2 * g - Z
    Y = 2 * a - 1 - Z
    D = q * (2 * R - a) / (a - 1)
    H = q * R
    J = a * q + (a - 1) * Z - D
    F = a * q + (a - 1) * J - D
    check(
        g,
        q=q - 1,
        z=Z - q,
        y=Y - Z,
        j=J - Y,
        d=D - J,
        f=F - D,
        h=H - D,
        peak3=g * (q + J) - q - D,
        peak2=2 * g * g - q - J,
    )


def upper(g, a):
    d = 1 + g * g - a
    Xh = g / (g - d)
    X = I((2 / g).l, Xh.h)
    uf = a * g * ((g - 1) * X + 1) / (a - 1) - g * X
    V = I(2, (g * Xh).h)
    Zmin = (a - g) * X
    Ymin = (a - g - 1) * V + 2
    Hmax = (a * g - a + 1) * V - 1
    t = a * g / (a - 1)
    B = a * g * t - (a - 1)
    check(
        g,
        ag=a - g * g - g / (g + 1),
        trough=a-1-a*g*g*(Xh-1),
        full=2 * a - 1 - 2 * uf,
        bfull=a + (a - 1) * Zmin - 2 * (a * (g - 1) * X + 1),
        cfull=a + (a - 1) * Ymin - 2 * Hmax,
        small=g * g / d - a * g * V,
        slope=B * g + (1 - t) * (a - g) - (t * t - t) / Xh,
        denom=g * g + g - a,
        ratio=g * (a - 1) - (a - g),
        AH=a - g - 1,
    )


def run(g):
    c = I(C(g.l), C(g.h))
    if g.l < Q(1849, 1000):
        check(g, S=S(g, c))
        short(g, c)
        return
    if g.l >= Q(1878, 1000):
        check(g, L=Lg(g, c))
        long(g, c)
        return
    for f in (S, Lg):
        for j in range(41, 45):
            deriv(f, g, I(Q(j, 10), Q(j + 1, 10)))
    s = bounds(S, g)
    l = bounds(Lg, g)
    ds = deriv(S, g, s)
    dl = deriv(Lg, g, l)
    check(g, cs=3 * g - 1 - ds, lc=dl - 3 * g + 1)
    if s.l <= c.h:
        upper(g, I(s.l, c.h))
    if g.l < Q(1874, 1000):
        short(g, I(min(c.l, s.l), min(c.h, s.h)))
    if g.l >= Q(1873, 1000):
        long(g, I(min(c.l, l.l), min(c.h, l.h)))


def subdiv(g, depth=0):
    try:
        run(g)
    except ValueError:
        if depth > 10:
            raise
        m = (g.l + g.h) / 2
        subdiv(I(g.l, m), depth + 1)
        subdiv(I(m, g.h), depth + 1)


def phases():
    for j in range(1810, 1880):
        subdiv(I(Q(j, 1000), Q(j + 1, 1000)))
    for f, j in [
        (lambda g: iv(S(g, C(g))), 18490578),
        (lambda g: root(S, g) - root(Lg, g), 18731592),
        (lambda g: iv(-Lg(g, C(g))), 18770116),
    ]:
        g = Q(j, 10**7)
        h = Q(j + 1, 10**7)
        assert f(g).l > 0 and f(h).h < 0, (g, f(g), f(h))
        print("crossing", float(g), float(h))


if __name__ == "__main__":
    phases()
