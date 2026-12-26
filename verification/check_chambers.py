"""Exact chamber checks on signed moment-curve configurations. Run without -O.

The normals v(t)=(1,t,...,t**(j-1)) at distinct integer nodes are in
general position by Vandermonde. A strict sign string is feasible exactly
when it changes sign at most j-1 times. Necessity follows by root counting,
and sufficiency by placing a simple root in each sign-changing gap.
"""
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod


def strict_strings(nodes, j):
    return [s for s in product((-1, 1), repeat=len(nodes))
            if sum(a != b for a, b in zip(s, s[1:])) < j]


def check_pair(nodes, j, strings, x, y):
    # Project away x,y to count distinct choices of the m random signs.
    # Unconstrained nodes can always avoid zero by a small perturbation.
    free = [t for t in nodes if t != x and t != y]
    m = len(free)
    projected = [(s[:x] + s[x+1:y] + s[y+1:], s[x], s[y]) for s in strings]
    a = len({u for u, _, _ in projected})
    b = len({u for u, sx, _ in projected if sx == 1})
    assert a == 2 * sum(comb(m-1, i) for i in range(j))
    assert b == sum(comb(m, i) for i in range(j))

    # The normal line for T is spanned by the coefficient vector of
    # P(t)=prod(t-r for r in T). Evaluate P(x)*P(y) exactly.
    products = [prod((x-r)*(y-r) for r in subset)
                for subset in combinations(free, j-1)]
    lower = sum(comb(m, i) for i in range(j-1))
    for sign in (-1, 1):  # Fixed normals v(x), sign*v(y).
        assert len({u for u, _, sy in projected if sy == sign}) == b
        c = sum(sx == 1 and sy == sign for _, sx, sy in projected)
        top = sum(sign * value > 0 for value in products)
        assert c == lower + top
        mixed = Fraction(c - 2*b + a, 2**m)
        if products:
            h = Fraction(top, len(products))
            assert mixed == Fraction(comb(m, j-1), 2**m) * (h - Fraction(j-1, m))
        else:
            assert mixed == 0
        yield (mixed > 0) - (mixed < 0)


def main():
    counts = {-1: 0, 0: 0, 1: 0}
    for j in range(1, 8):
        for m in range(1, 11):
            nodes = range(m+2)
            strings = strict_strings(nodes, j)
            for x, y in combinations(nodes, 2):
                for sign in check_pair(nodes, j, strings, x, y):
                    counts[sign] += 1
    assert all(counts.values())
    print(f"Passed {sum(counts.values())} chamber checks for j=1..7, m=1..10")
    print(f"C-2B+A negative {counts[-1]}, zero {counts[0]}, positive {counts[1]}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the assertions execute.")
    main()
