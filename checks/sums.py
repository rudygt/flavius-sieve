"""Sizes behind Lemma 8(3), Lemma 10 and Proposition A.1. Pure Python. No project imports.

The phase is T G(n/J) = -C B(n) with C = 4 T sqrt(J/pi) and B(n) = 1/P_{n-1}.
Phases are reduced modulo 1 in 50-digit decimals before any float is formed.
Bounded ratios are evidence for the implied constants. They prove no exponent.
"""
from decimal import Decimal, getcontext
from math import cos, exp, hypot, lgamma, log, pi, sin, sqrt

getcontext().prec = 50


def polygamma(order, x):
    """psi, psi' or psi'' by recurrence to x >= 20 and the asymptotic series."""
    shift = 0.0
    while x < 20:
        shift += (-1 / x, 1 / x ** 2, -2 / x ** 3)[order]
        x += 1
    y = 1 / (x * x)
    if order == 0:
        tail = log(x) - 1 / (2 * x) - y * (1 / 12 - y * (1 / 120 - y * (1 / 252 - y / 240)))
    elif order == 1:
        tail = 1 / x + y / 2 + y / x * (1 / 6 - y * (1 / 30 - y * (1 / 42 - y / 30)))
    else:
        tail = -y - y / x - y * y * (1 / 2 - y * (1 / 6 - y * (1 / 6 - y * 3 / 10)))
    return shift + tail


def derivatives(low, u):
    """G', G'', G''' at u for block scale low, from B(v) = sqrt(pi) Gamma(v) / (2 Gamma(v + 1/2))."""
    v = low * u
    b = sqrt(pi) / 2 * exp(lgamma(v) - lgamma(v + 0.5))
    d0, d1, d2 = (polygamma(order, v) - polygamma(order, v + 0.5) for order in (0, 1, 2))
    scale = -4 * sqrt(low / pi)
    return (scale * low * b * d0,
            scale * low ** 2 * b * (d0 * d0 + d1),
            scale * low ** 3 * b * (d0 ** 3 + 3 * d0 * d1 + d2))


def table(low):
    """B(n) for n = low, ..., 2 low as decimals."""
    b = Decimal(1)
    out = []
    for n in range(1, 2 * low + 1):
        if n >= low:
            out.append(b)
        b = b * (2 * n) / (2 * n + 1)
    return out


def distance(p, q):
    return hypot(p[0] - q[0], p[1] - q[1])


def turn(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def widest(values, low, t):
    """Largest |sum of e(T G(n/J))| over intervals of the given consecutive n."""
    c = Decimal(4 * t * sqrt(low / pi))
    x = y = 0.0
    path = [(x, y)]
    for b in values:
        angle = 2 * pi * float(c * b % 1)
        x, y = x + cos(angle), y + sin(angle)
        path.append((x, y))
    path.sort()
    hull = []
    for points in (path, path[::-1]):
        side = []
        for q in points:
            while len(side) > 1 and turn(side[-2], side[-1], q) <= 0:
                side.pop()
            side.append(q)
        hull += side[:-1]
    size = len(hull)
    if size < 3:
        return distance(hull[0], hull[-1])
    best = 0.0
    far = 1
    for i in range(size):
        a, b = hull[i], hull[(i + 1) % size]
        while turn(a, b, hull[(far + 1) % size]) > turn(a, b, hull[far]):
            far = (far + 1) % size
        best = max(best, distance(a, hull[far]), distance(b, hull[far]))
    return best


if __name__ == "__main__":
    print("J, largest J|G'-u^-3/2|, J|G''+(3/2)u^-5/2|, J|G'''-(15/4)u^-7/2|, ranges of G', -G'', G'''")
    for low in (8, 64, 512, 4096, 32768):
        rows = []
        for step in range(201):
            u = 1 + step / 200
            g1, g2, g3 = derivatives(low, u)
            assert 1 / 4 <= g1 <= 3 / 2 and 1 / 4 <= -g2 <= 2 and g3 > 0
            rows.append((low * abs(g1 - u ** -1.5), low * abs(g2 + 1.5 * u ** -2.5),
                         low * abs(g3 - 3.75 * u ** -3.5), g1, -g2, g3))
        cols = list(zip(*rows))
        print(low, "%.3f %.3f %.3f" % tuple(max(c) for c in cols[:3]),
              " ".join("%.3f..%.3f" % (min(c), max(c)) for c in cols[3:]))

    print("J, largest |sum|/(sqrt(J)+J/T) for T < J, largest |sum|/(sqrt(J) T^(1/6)) for J <= T <= J^3")
    for low in (32, 128, 512, 2048):
        values = table(low)
        small = large = 0.0
        for jitter in (1.0, 1.37):
            for power in [-1.0, -0.5] + [step / 40 for step in range(1, 41)]:
                t = low ** power * jitter
                if t < low:
                    small = max(small, widest(values[:-1], low, t) / (sqrt(low) + low / t))
            for power in [1 + step / 20 for step in range(41)]:
                t = low ** power * jitter
                if t <= low ** 3:
                    large = max(large, widest(values, low, t) / (sqrt(low) * t ** (1 / 6)))
        print(low, "%.3f %.3f" % (small, large))
