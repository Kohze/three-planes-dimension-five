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
        return x.inv() * y

    def __repr__(x):
        return "[%f,%f]" % (x.l, x.h)


def iv(v):
    return v if isinstance(v, I) else I(v)


def C(g):
    return 1 - g + 3 * g * g / 2


def S(g, a):
    return (1 + g * g - a) * (a * (g * g - 1) + 2 * g) - g * g


def Lg(g, a):
    return (2 * g + 2 - 2 * a / g) * (g / (1 - g / 2) - a) / (a - 1) - (
        2 * a + 1 - 2 * a / g
    )


# monotonicity via interval derivatives for S,Lg
def root(f, g):
    l = Q(3)
    h = Q(43, 10)
    assert f(g, l) > 0 and f(g, h) < 0, (g, f(g, l), f(g, h))
    for i in range(24):
        m = (l + h) / 2
        if f(g, m) > 0:
            l = m
        else:
            h = m
    return I(l, h)


def bounds(f, g):
    return I(root(f, g.l).l, root(f, g.h).h)


def c(g):
    return I(C(g.l), C(g.h))


def minb(x, y):
    return I(min(x.l, y.l), min(x.h, y.h))


def check(g, **vals):
    for k, v in vals.items():
        if v.l <= 0:
            raise ValueError(k, g, v)


def upper(g, a):
    d = 1 + g * g - a
    hi = g / (g - d)
    lo = 2 / g
    X = I(lo.l, hi.h)
    uf = a * g * ((g - 1) * X + 1) / (a - 1) - g * X
    V = (a * g * X - 2) / (a - 1)
    b = a - g - 1
    N = b * V + 1
    T = g * V - (a - g) * X
    deriv = (
        g / (a - 1) / (X - 1) / (X - 1)
        - ((g * a * g / (a - 1) - (a - g)) * N - b * a * g / (a - 1) * T) / T / T
    )
    check(
        g,
        above=a - g * g - g / (g + 1),
        trough=a-1-a*g*g*(hi-1),
        full=a * 2 - 1 - 2 * uf,
        nextfull=a + (a - 1) * (a - g) * X - 2 * (a * (g - 1) * X + 1),
        neq=g * g / d - a * g * X + 1,
        slope=a * g * (g - 1 / (hi * (a - 1))) - (a - g),
        b=b,
        T=T,
        deriv=deriv,
    )


def short(g, a):
    d = 1 + g * g - a
    z = d / (g - d)
    e = g * (1 + z) - 1
    f = (a - g) * (1 + z)
    L = 1 / z
    h = 1 / d - 1
    Y = a * (1 + e) - e - f
    check(g, fe=f - e, Yf=Y - f, LY=L - Y, hf=h - f, Lh=L - h, gh=g * (1 + f) - (1 + h))


def long(g, a):
    f = 2 * a / g - 2
    q = 2 * g - f
    Y = 2 * a - 1 - f
    L = q * g / (2 - g)
    D = (2 * L - a * q) / (a - 1)
    H = 2 * a * (g - 1) + 1
    check(
        g,
        q=q - 1,
        fq=f - q,
        Yf=Y - f,
        HY=H - Y,
        LH=L - H,
        LD=L - D,
        peak=2 * g * g - q - D,
    )


def deriv_s(g, a):
    d = 1 + g * g - a
    pos = 2 * g * (a * (g * g - 1) + 2 * g - 1) + d * (2 * a * g + 2)
    neg = (a - d) * (g * g - 1) + 2 * g
    check(g, Sg=pos, Sa=neg)
    return pos / neg


def deriv_l(g, a):
    q = 2 * g + 2 - 2 * a / g
    H = (g / (1 - g / 2) - a) / (a - 1)
    pos = (
        (2 + 2 * a / g / g) * H
        + q / (1 - g / 2) / (1 - g / 2) / (a - 1)
        - 2 * a / g / g
    )
    neg = (2 / g) * H + q * (g / (1 - g / 2) - 1) / (a - 1) / (a - 1) + 2 - 2 / g
    check(g, Lg=pos, La=neg)
    return pos / neg


def run(g):
    deriv_s(g, I(3, Q(43, 10)))
    s = bounds(S, g)
    ds = deriv_s(g, s)
    check(g, SG=s - g * g - g / (g + 1), CS=3 * g - 1 - ds)
    deriv_l(g, I(3, Q(43, 10)))
    bounds(Lg, g)
    if g.l >= Q(163, 100) and g.l < Q(174, 100):
        check(g, noL=-Lg(g, s))
    if g.l >= Q(174, 100):
        l = bounds(Lg, g)
        dl = deriv_l(g, l)
        check(g, LC=dl - (3 * g - 1), LS=dl - ds)
    if g.l <= Q(178, 100):
        short(g, minb(c(g), s))
    if g.l >= Q(174, 100):
        long(g, minb(c(g), bounds(Lg, g)))
    if g.l >= Q(178, 100):
        check(g, continuation=Lg(g, c(g)))
    if g.l >= Q(163, 100) and g.l < Q(178, 100) and s.l <= c(g).h:
        upper(g, I(s.l, c(g).h))


def subdiv(g, depth=0):
    try:
        run(g)
    except ValueError:
        if depth > 9:
            raise
        m = (g.l + g.h) / 2
        subdiv(I(g.l, m), depth + 1)
        subdiv(I(m, g.h), depth + 1)


for j in range(1618, 1810):
    g = I(Q(j, 1000), Q(j + 1, 1000))
    subdiv(g)
print("scalar inequalities ok")


def bracket(f, lo, hi):
    g = Q(lo, 100000)
    h = Q(hi, 100000)
    v = f(g)
    w = f(h)
    print("bracket", float(g), float(h), v, w)
    assert (v.l > 0 and w.h < 0) or (v.h < 0 and w.l > 0)


for f, lo, hi in [
    (lambda g: iv(S(g, C(g))), 163000, 163500),
    (lambda g: Lg(g, root(S, g)), 174500, 175000),
    (lambda g: iv(Lg(g, C(g))), 177800, 178000),
]:
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if (f(Q(lo, 100000)).l > 0) == (f(Q(mid, 100000)).l > 0):
            lo = mid
        else:
            hi = mid
    bracket(f, lo, hi)
