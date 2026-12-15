"""Four rational families on [1.880,1.992]. No floating point."""
from fractions import Fraction as Q
from math import comb
from check_second import conditions

TABLE = [
    (
        1880,
        1934,
        [10375665, 9792574, 3266855, 6953850],
        [10004234, 5956486, 1892541, 4276815],
    ),
    (
        1934,
        1969,
        [10014693, 9694516, 1891703, 3622292, 6735739],
        [10030725, 5314342, 909631, 2074329, 4385471],
    ),
    (
        1969,
        1985,
        [10009206, 6839207, 910436, 2004179, 3001824, 6211199],
        [10018871, 4935291, 445159, 1010386, 2153587, 4422841],
    ),
    (
        1985,
        1992,
        [10007534, 6370961, 445364, 882350, 1605324, 2597668, 4565234],
        [10014077, 4967280, 238585, 494348, 1064191, 2199318, 4460490],
    ),
]


def samples(left, right, beg, end):
    assert len(beg) == len(end)
    for k in range(7):
        t = Q(k, 6)
        g = ((1 - t) * left + t * right) / 1000
        p, v, *ds = [((1 - t) * a + t * b) / 10**7 for a, b in zip(beg, end)]
        yield [
            g * (2 - g) * z
            for z in conditions(g, Q(1), p, v / (2 - g), [x / (2 - g) for x in ds])
        ]


def bernstein(values):
    # Lagrange interpolation in the power basis, then change to degree-six Bernstein.
    poly = [Q(0)] * 7
    for i, value in enumerate(values):
        part = [value]
        for j in range(7):
            if j == i:
                continue
            # multiply by (6t-j)/(i-j)
            part = [
                (6 * x - j * y) / (i - j) for x, y in zip([Q(0)] + part, part + [Q(0)])
            ]
        poly = [x + y for x, y in zip(poly, part)]
    result = [
        sum(poly[k] * comb(i, k) / comb(6, k) for k in range(i + 1)) for i in range(7)
    ]
    for i, y in enumerate(values):
        t = Q(i, 6)
        assert (
            sum(
                z * comb(6, k) * t**k * (1 - t) ** (6 - k)
                for k, z in enumerate(result)
            )
            == y
        )
    return result


def verify():
    cur = 1880
    for left, right, beg, end in TABLE:
        assert left == cur < right
        coeffs = [x for c in zip(*samples(left, right, beg, end)) for x in bernstein(c)]
        assert min(coeffs) > 0
        print(left, right, len(coeffs), "positive coefficients, minimum", min(coeffs))
        cur = right
    assert cur == 1992
    g = Q(1992, 1000)
    assert g**7 * (2 - g) < 1 and g**5 > Q(177, 100) ** 6
    assert 1 + g + g * Q(177, 100) - 5 > Q(3, 2)
    assert (1 + Q(177, 100) + Q(177, 100) ** 2 - 5) * 2 * g > 3


if __name__ == "__main__":
    verify()
