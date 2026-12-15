"""Cross-check Theorem 1 and replay complete five-coordinate paths with fractions."""
from fractions import Fraction as Q
from membership import classify, top
from cover import TABLE
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Run without -O")


def compare_table():
    text = next(Path(__file__).parent.glob("*.tex")).read_text(encoding="utf-8")
    rows = [
        (int(l), list(map(int, line.split(", "))))
        for l, line in re.findall(r"(?m)^(\d{4}) & ([\d, ]+)", text)
    ]
    assert rows == [(k, row) for l, r, x, y in TABLE for k, row in ((l, x), (r, y))]


def replay(g, p, v, mid):
    a = 1 - g + 3 * g * g / 2
    R = g / (2 - g)
    L = p * R
    h = p * (2 / (g * (2 - g)) - 1)
    start = (1 / R, Q(1), Q(1), Q(1), 2 * a / g - 2)
    rows = [start]
    for j, (d, e) in enumerate(zip([Q(1), *mid], [*mid, v])):
        u = p if j else Q(1)
        rows.append((u, d, d, e, a * (d + u) - d - e))
    rows.extend([(p, v, v, L, L), (p, h, h, L, L), tuple(L * x for x in start)])
    state = list(start)
    last = None
    first = None
    vals = []

    def step(i, target):
        nonlocal last, first
        if state[i] == target:
            return
        assert state[i] < target
        if last is not None and last < i:
            assert state[last] == state[i]
        if first is None:
            first = i
        state[i] = target
        assert sorted(state) == state and state[0] > 0
        vals.append(sum(state[2:]) / sum(state[:2]))
        last = i

    for j, (pre, post) in enumerate(zip(rows, rows[1:])):
        if j == len(rows) - 3:
            step(2, post[2])
        else:
            step(2, pre[3])
            step(3, pre[4])
            step(4, post[4])
            step(3, post[3])
            step(2, post[2])
        if post[0] > pre[0]:
            step(1, post[0])
            step(0, post[0])
        step(1, post[1])
        assert tuple(state) == post
    assert last >= first or state[last] == state[first]
    assert min(vals) == a and max(vals) == g * a
    return len(vals)


def tests():
    compare_table()
    moves = 0
    for l, r, x, y in TABLE:
        for i in range(41):
            t = Q(i, 40)
            g = ((1 - t) * l + t * r) / 1000
            p, v, *ds = [((1 - t) * u + t * w) / 10**7 for u, w in zip(x, y)]
            moves += replay(g, p, v / (2 - g), [d / (2 - g) for d in ds])
    print("164 rational periods passed with", moves, "individual moves")
    assert classify(5, 10)[0] and not classify(5, Q(999, 100))[0]
    assert not classify(1, 4)[0]
    for k in range(1000, 2201):
        g = Q(k, 1000)
        a = g * g + g / (g + 1)
        assert classify(a, a * g)[0]
        c = 1 - g + 3 * g * g / 2
        if 1415 <= k <= 2000:
            assert classify(c, c * g)[0] == (
                not (1631 <= k <= 1778 or 1850 <= k <= 1877)
            )
        if k >= 2000:
            assert classify(1 + g * g, g * (1 + g * g))[0]
        if 1798 <= k <= 1839:
            assert classify(c, g * c)[0]
        if k in [1650, 1710, 1760, 1860, 1875]:
            low, high = top(g, 64)
            assert (
                a < low < high < c
                and classify(low, low * g)[0]
                and not classify(high, high * g)[0]
            )
            print("Boundary enclosure at", g, low, high)
    print("1201 quotient tests passed, including the published central interval")


if __name__ == "__main__":
    tests()
