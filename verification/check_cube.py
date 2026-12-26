"""Exhaustive four-cube check of (2), (3) and the coefficient bounds.

Run with python3 -I -B verification/check_cube.py from the repository root.
All membership and polynomial tests use integers. The dimension is fixed
and these tests make no inference about high-probability limits.
"""

from itertools import combinations, product
from math import comb, gcd


N = 4
VERTICES = tuple(product(range(2), repeat=N))
DILATIONS = range(1, N + 2)
EULERIAN = (1, 11, 11, 1, 0)


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum(
        (-1)**i * value * determinant([r[:i] + r[i+1:] for r in rows[1:]])
        for i, value in enumerate(rows[0]) if value
    )


def signed_forms():
    # The signed maximal minors give a normal to the four homogeneous
    # rows (vertex, 1). A zero normal means affine dependence. Keep both
    # orientations of each primitive affine form a.x + b.
    forms = set()
    for rows in combinations([v + (1,) for v in VERTICES], N):
        normal = [
            (-1)**i * determinant([r[:i] + r[i+1:] for r in rows])
            for i in range(N + 1)
        ]
        divisor = gcd(*normal)
        if divisor:
            for sign in (-1, 1):
                forms.add(tuple(sign * a // divisor for a in normal))
    return sorted(forms)


def mask(indices):
    return sum(1 << i for i in indices)


def halfspaces(grids):
    # Bit i represents grid point i, in lexicographic order. Evaluate
    # m(a.(x/m) + b) to avoid rounding on the boundary. Grid 1 indexes
    # the cube vertices in the same order as the sample bit mask.
    for form in signed_forms():
        negative, nonpositive = {}, {}
        for m, grid in grids.items():
            values = [sum(a*t for a, t in zip(form, x)) + m*form[-1] for x in grid]
            negative[m] = mask(i for i, v in enumerate(values) if v < 0)
            nonpositive[m] = mask(i for i, v in enumerate(values) if v <= 0)
        yield negative[1], nonpositive[1] ^ negative[1], negative, nonpositive


def grid_counts(sample, spaces, cubes):
    # Each facet of a full-dimensional hull contains four affinely
    # independent selected vertices. The intersection below includes
    # every facet inequality. Any extra inequalities hold on the hull
    # and are strict throughout its interior.
    closed, interior = cubes.copy(), cubes.copy()
    for excluded, _, negative, nonpositive in spaces:
        if sample & excluded:
            continue
        for m in DILATIONS:
            closed[m] &= ~negative[m]
            interior[m] &= ~nonpositive[m]
    return closed, interior


def check_coefficients(sample, closed, interior):
    lattice = [1] + [closed[m].bit_count() for m in DILATIONS]
    h = tuple(
        sum((-1)**i * comb(N+1, i) * lattice[j-i] for i in range(j+1))
        for j in range(N + 1)
    )
    assert h[0] == 1 and h[1] == sample.bit_count() - N - 1
    assert h[N-1:] == (1, 0)
    assert all(0 <= a <= b for a, b in zip(h, EULERIAN))
    for m in range(N):
        reverse = sum(h[N-1-i] * comb(N+m-i, N) for i in range(m+1))
        assert lattice[m] <= interior[m+2].bit_count() == reverse
    return h[:-1]


def discriminant(h):
    # h(t) = 1 + a*t + b*t^2 + t^3. Positive discriminant gives three
    # simple real roots, all negative by nonnegativity of the coefficients.
    _, a, b, _ = h
    return a*a*b*b - 4*a**3 - 4*b**3 + 18*a*b - 27


def main():
    grids = {m: tuple(product(range(m+1), repeat=N)) for m in DILATIONS}
    cubes = {m: (1 << len(grid)) - 1 for m, grid in grids.items()}
    spaces = list(halfspaces(grids))
    assert len(spaces) == 280
    # A ternary point with k middle coordinates is exactly a k-face center.
    centers = [
        mask(i for i, x in enumerate(grids[2]) if x.count(1) == k)
        for k in range(N)
    ]
    core = [
        {m: mask(i for i, x in enumerate(grid)
                 if 2*sum(min(t, m-t) for t in x) >= m*k)
         for m, grid in grids.items()}
        for k in range(N)
    ]
    full = 0
    covered = [0] * N
    numerators = {}
    total = 1 << len(VERTICES)
    for sample in range(total):
        # Any lower-dimensional affine basis extends to four affinely
        # independent cube vertices, so the resulting hyperplane appears
        # in spaces. Conversely a full-dimensional sample lies in none.
        if sample.bit_count() <= N or any(
            sample & plane == sample for _, plane, _, _ in spaces
        ):
            continue
        full += 1
        closed, interior = grid_counts(sample, spaces, cubes)
        assert closed[1] == sample and not interior[1]
        assert interior[2].bit_count() <= 1
        for k in range(N):
            if centers[k] & ~closed[2]:
                continue
            covered[k] += 1
            assert all((core[k][m] & ~closed[m]) == 0 for m in DILATIONS)
            assert interior[2]
            if 3*k < 2*N:
                assert interior[3].bit_count() == 2**N
        if interior[2]:
            numerators[sample] = check_coefficients(sample, closed, interior)

    assert (full, len(numerators)) == (60879, 27031)
    assert covered == [1, 1, 743, 15255]
    print(f"{total} subsets, {full} full-dimensional, {len(numerators)} with interior center")
    print(f"Grid containment at m=1,...,5 passed for {covered} hulls at k=0,...,3")
    print("Coefficient bounds and reverse series at m=0,...,3 passed for all interior-center hulls")

    # Adding one vertex can destroy real-rootedness. With our lexicographic
    # ordering, the binary digits of a vertex give its bit index.
    vertices = "0001 0010 0011 0100 0101 0111 1001 1010 1100"
    sample = mask(int(v, 2) for v in vertices.split())
    h = numerators[sample]
    larger_h = numerators[sample | (1 << int("1111", 2))]
    assert h == (1, 4, 4, 1) and discriminant(h) == 5
    assert larger_h == (1, 5, 7, 1) and discriminant(larger_h) == -44
    print(f"Adding 1111 to {vertices} changes h* from {h} to {larger_h}")
    print("Cubic discriminant changes from 5 to -44")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the assertions execute.")
    main()
