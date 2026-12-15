"""Lemmas 5, 6 and 7 at larger scale. Pure Python. No project imports.

Written from the statements in paper.md, so it shares no code with flavius.py.
Integer identities are exact. Sizes and discrepancies use floats with slack EPS.
"""
from bisect import insort
from math import floor, fsum, isqrt, pi, sqrt
from random import Random

EPS = 1e-9
LIMIT = 5000
OEIS = [1, 3, 7, 13, 19, 27, 39, 49, 63, 79, 91, 109, 133, 147, 181, 207, 223,
        253, 289, 307, 349, 387, 399, 459, 481]


def literal(limit):
    """Permanent survivors up to limit, by deleting list entries."""
    left = list(range(1, limit + 1))
    k = 1
    while k < len(left):
        del left[k::k + 1]
        k += 1
    return left


def rounded(n):
    """The n-th survivor by the OEIS rule: from n*n step down to multiples of n-1, ..., 1."""
    value = n * n
    for d in range(n - 1, 0, -1):
        value = (value - 1) // d * d
    return value


def crossings(n):
    """Check Lemma 5 and (6) for this n. Return the counts X and the pairs (v_j, 2 j theta_j)."""
    x = [n]
    while x[-1] // (len(x) + 1):
        x.append(x[-1] - x[-1] // (len(x) + 1))
    last = len(x) - 1
    for m in range(last + 1):
        assert n <= (m + 1) * x[m] <= n + m * (m + 1) // 2
    for k in range(1, last):
        assert x[k - 1] // (k + 1) >= x[k] // (k + 2)
    pairs = [None]
    v = last
    for j in range(1, isqrt(n) + 1):
        while v and x[v - 1] < j * (v + 1):
            v -= 1
        assert x[v] < j * (v + 2)
        r = x[v] - j * v
        assert 0 <= r < 2 * j
        if j > 1:
            u = pairs[-1][0]
            assert (j - 1) * u + x[u] == x[v] + (j - 1) * v
        pairs.append((v, r))
    assert pairs[1][0] == last and pairs[1][1] in (0, 1)
    return x, pairs


def sizes(n, pairs):
    """Float view of Lemma 6: endpoint error, spread of W_b, dyadic sums of the centered terms."""
    top = len(pairs) - 1
    root = sqrt(n)
    main = 2 * root / sqrt(pi)
    p = 1.0
    terms = []
    spread = 0.0
    for j in range(1, top + 1):
        v, r = pairs[j]
        if j > 1:
            terms.append(p / (2 * j - 2) * (r / (2 * j) - 0.5))
            p *= 1 + 1 / (2 * j - 2)
        w = p * (v + r / (2 * j) + 0.5)
        spread = max(spread, abs(w - main))
        if j == 1:
            first = w
    assert abs(first - w - fsum(terms)) <= EPS * w
    assert root / sqrt(top) - 2 - EPS <= pairs[top][0] <= root / sqrt(top - 0.5) + EPS
    dyadic = 0.0
    low = 2
    while low <= top:
        dyadic = max(dyadic, abs(fsum(terms[low - 2:2 * low - 2])))
        low *= 2
    return abs(w - main), spread / n ** 0.25, dyadic


def discrepancy(points):
    """Largest count error over contiguous sublists and circular arcs."""
    best = 0.0
    for start in range(len(points)):
        seen = []
        for size, point in enumerate(points[start:], 1):
            insort(seen, point)
            errors = [k - size * y for k, y in enumerate(seen)]
            best = max(best, 1 + max(errors) - min(errors))
    return best


def transfer(pairs, low, first):
    """Lemma 7 on the block of low/2 indices starting at first, inside [low, 2 low)."""
    block = range(first, first + low // 2)
    last = block[-1]
    v, r = pairs[last]
    frozen = v + r / (2 * last) + 0.5
    ratio = 1.0
    smooth = {}
    for i in reversed(block):
        if i < last:
            ratio *= 1 + 1 / (2 * i)
        smooth[i] = ratio * frozen - 0.5
    actual = discrepancy([pairs[i][1] / (2 * i) for i in block])
    model = discrepancy([smooth[i] - floor(smooth[i]) for i in block])
    gap = max(2 * i * abs(pairs[i][0] - floor(smooth[i]) + (pairs[i][1] / (2 * i) - (smooth[i] - floor(smooth[i]))))
              for i in block)
    assert gap <= actual + EPS
    assert (low - len(block)) * actual <= low * model + EPS
    assert actual <= 2 * model + EPS
    return actual / model, gap / actual


if __name__ == "__main__":
    rng = Random(194)
    cases = [10 ** k for k in range(3, 13)]
    cases += [k * k + d for k in (37, 1009, 99991) for d in (-1, 0, 1)]
    cases += [rng.randrange(10 ** 9, 10 ** 11) for _ in range(3)]
    kept = {}
    thresholds = empty = integer = 0
    endpoint = spread = dyadic = 0.0
    print("N F(N)")
    for index, n in enumerate(cases):
        x, pairs = crossings(n)
        if index < 10:
            print(n, x[-1])
        if n in (10 ** 6, 10 ** 8, 10 ** 10, 10 ** 12):
            kept[n] = pairs
        thresholds += len(pairs) - 1
        empty += sum(pairs[j][0] == pairs[j - 1][0] for j in range(2, len(pairs)))
        integer += sum(r == 0 for v, r in pairs[1:])
        e, s, d = sizes(n, pairs)
        endpoint, spread, dyadic = max(endpoint, e), max(spread, s), max(dyadic, d)
    print("cases, thresholds, empty runs, integer crossings")
    print(len(cases), thresholds, empty, integer)
    print("largest |W_M - main|, |W_b - main| / N^(1/4), dyadic |sum|")
    print("%.3f %.3f %.3f" % (endpoint, spread, dyadic))

    survivors = literal(LIMIT)
    assert survivors[:len(OEIS)] == OEIS
    assert survivors == [rounded(k) for k in range(1, len(survivors) + 1)]
    marks = set(survivors)
    count = thresholds = 0
    for n in range(1, LIMIT + 1):
        count += n in marks
        x, pairs = crossings(n)
        assert x[-1] == count
        thresholds += len(pairs) - 1
    print("every N to %d against the literal sieve: survivors, thresholds" % LIMIT)
    print(len(survivors), thresholds)

    blocks = 0
    worst = bound = 0.0
    for n, pairs in kept.items():
        for low in (16, 32, 64, 128, 256):
            for first in (low, low + low // 2):
                w, g = transfer(pairs, low, first)
                worst, bound, blocks = max(worst, w), max(bound, g), blocks + 1
    print("transfer blocks, largest D(w)/D(f), largest 2i|w_i-f(i)|/D(w)")
    print(blocks, "%.3f %.3f" % (worst, bound))
