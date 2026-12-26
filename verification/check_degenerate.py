"""Exact test of the deletion/restriction count on sign-vector arrangements.

We enumerate feasible strict sign patterns on all projective normals in
dimensions 2 and 3 via integer witnesses. The central chamber upper bound
verifies completeness. Project these patterns to lists with repeated normals
and compare with recursive counts. No general position is assumed for lists.
"""
from functools import lru_cache
from itertools import product
from math import comb


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


@lru_cache(None)
def orthogonal_part(x, basis):
    # The basis is orthogonal. Use positive rescalings to stay integral.
    for u in basis:
        scale, coeff = dot(u, u), dot(x, u)
        x = tuple(scale*a - coeff*b for a, b in zip(x, u))
    return x


@lru_cache(None)
def count(rows, basis, x, y):
    if rows:
        new = orthogonal_part(rows[0], basis)
        if not any(new):
            return 0
        return (count(rows[1:], basis, x, y)
                + count(rows[1:], basis + (new,), x, y))
    # Two strict inequalities on the complement are feasible precisely
    # when neither projection vanishes and they are not antiparallel.
    u, v = orthogonal_part(x, basis), orthogonal_part(y, basis)
    return int(any(u) and any(v) and
               (dot(u, v) >= 0 or dot(u, v)**2 < dot(u, u)*dot(v, v)))


def patterns(normals, j):
    found = set()
    for w in product(range(-4, 5), repeat=j):
        values = tuple(dot(v, w) for v in normals)
        if 0 not in values:
            found.add(tuple(1 if a > 0 else -1 for a in values))
    # Upper bound for central arrangements in dimension j.
    assert len(found) == 2*sum(comb(len(normals)-1, i) for i in range(j))
    return found


def test_dimension(j):
    normals = tuple((1,) + a for a in product((-1, 1), repeat=j-1))
    directions = patterns(normals, j)
    oriented = [(i, s, tuple(s*r for r in v))
                for i, v in enumerate(normals) for s in (-1, 1)]
    total = 0
    for i, a, x in oriented:
        for k, b, y in oriented:
            # Equal distinguished points test the single-inequality case.
            feasible = [z for z in directions if z[i] == a and z[k] == b]
            for length in range(6):
                for positions in product(range(len(normals)), repeat=length):
                    rows = tuple(normals[q] for q in positions)
                    # Reorienting a list vector just permutes sign strings.
                    # Strict intersections are open, so unused hyperplanes
                    # can always be avoided by an arbitrarily small change.
                    actual = {tuple(z[q] for q in positions) for z in feasible}
                    assert count(rows, (), x, y) == len(actual), (rows, x, y)
                    total += 1
            count.cache_clear()
    print(f"Dimension {j}: {total:,} degenerate and regular cases passed")
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions execute.")
    print(f"Total: {sum(test_dimension(j) for j in (2, 3)):,}")
