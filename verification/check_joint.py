"""Independent exact checks of the fixed-size supplement, Python 3.10+.

No simulation. The small cube tests exercise identities and conditioning.
They cannot certify a limiting theorem. Run with assertions enabled.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def sphere(j, r, d):
    # Hypergeometric multiplier for a monomial with support size r.
    return sum((-1)**i * comb(r, i) * comb(j-r, d-i)
               for i in range(min(r, d)+1))


def walsh(values):
    # Unnormalized Fourier transform on signs (one bit flip negates a sign).
    a = values.copy()
    n = len(a)
    step = 1
    while step < n:
        for start in range(0, n, step*2):
            for i in range(start, start+step):
                a[i], a[i+step] = a[i]+a[i+step], a[i]-a[i+step]
        step *= 2
    return a


def fixed_distance():
    functions = counts = ties = 0
    for j in range(2, 9):
        n = 2**j
        vectors = [[1]*j, [1, 1] + [0]*(j-2), [1]+[0]*(j-1),
                   [(-1)**i*(i+1) for i in range(j)],
                   [(-1)**i*(1 << i) for i in range(j)],
                   [((i*i+7*j) % 5)-2 for i in range(j)]]
        for v in vectors:
            values = [sum(w*(-1 if x >> i & 1 else 1) for i, w in enumerate(v))
                      for x in range(n)]
            if 0 in values:
                ties += 1
            f = [1 if z >= 0 else -1 for z in values]
            coefficients = walsh(f)
            weights = [0]*(j+1)
            for r, a in enumerate(coefficients):
                weights[r.bit_count()] += a*a
            assert sum(weights) == n*n
            transitions = sum(f[x] != f[x ^ (1 << i)] for x in range(n)
                              for i in range(j))
            assert transitions*n == sum(i*w for i, w in enumerate(weights))
            assert transitions == sum(abs(coefficients[1 << i]) for i in range(j))
            assert transitions**2 <= j*n*n
            # Independent direct enumeration of the distance-conditioned pairs.
            actual = [0]*(j+1)
            for x, fx in enumerate(f):
                for y, fy in enumerate(f):
                    actual[(x ^ y).bit_count()] += fx*fy
            for d in range(j+1):
                assert n*actual[d] == sum(w*sphere(j, r, d)
                                          for r, w in enumerate(weights))
                counts += 1
            for eta in (F(1, 7), F(1, 4), F(2, 5)):
                direct = sum(c*eta**d*(1-eta)**(j-d) for d, c in enumerate(actual))/n
                spectral = sum(w*(1-2*eta)**i for i, w in enumerate(weights))/n**2
                assert direct == spectral
                assert spectral >= (1-2*eta)/3
            functions += 1
    # Negative control. A parity character keeps full mass at the top level.
    assert sphere(8, 8, 2) == comb(8, 2)
    assert (1-2*F(2, 8))**8 == F(1, 256)
    print(f"Sphere multipliers: {counts} checks, {functions} halfspaces, {ties} with ties")
    print("Parity control: fixed distance 1 vs independent flips 1/256")


def matching_pairs():
    # For each layer, the exact central quotient, optimized tilt and
    # normalization are separate issues. Test the algebra for rational t.
    tests = 0
    for n in range(4, 26):
        for j in range(1, n):
            t = F(2, 11)
            a, b = t/(1+t), t*t/(1+t*t)
            size = F(comb(n, j)**2)*(1+t)**(2*j)/(1+t*t)**n
            lhs = rhs = overlap = row_product = 0
            for d in range(1, j+1):
                v = comb(n-d, j-d)
                weight = comb(n, d)
                assert weight*v == comb(n, j)*comb(j, d)
                p = comb(j, d)*a**d*(1-a)**(j-d)
                q = weight*b**d*(1-b)**(n-d)
                lhs += weight*v*v
                rhs += p*p/q
                overlap += weight*v*t**d
                assert comb(n-d, j+1-d)*(j+1-d) == v*(n-j)
                row_product += weight*v*comb(n-d, j+1-d)
            assert lhs == size*rhs
            assert overlap == comb(n, j)*((1+t)**j-1)
            assert lhs*(1+t*t)**n >= overlap**2
            # Counting pairs of free coordinate sets by intersection.
            direct = comb(n, j)*sum(comb(j, k)*comb(n-j, j+1-k)*(2**k-1)
                                    for k in range(j+1))
            assert row_product == direct
            tests += 1
    print(f"Incidence rows: {tests} norms, tilts and cross-layer products")


def three_cube():
    # Work with the unnormalized missing-centre count on the entire 3-cube.
    # A square contains its centre iff it contains an antipodal pair.
    # In dimension 3 add the two parity tetrahedra. The four projective
    # directions have exactly one circuit; its positive orientations give
    # those two tetrahedra. This tests the identities, not the asymptotic k.
    vertices = range(8)
    faces = []
    for pattern in product((0, 1, 2), repeat=3):
        free = sum(1 << i for i, c in enumerate(pattern) if c == 2)
        inside = [v for v in vertices if all(c == 2 or c == v >> i & 1
                                              for i, c in enumerate(pattern))]
        witnesses = {(1 << v) | (1 << (v ^ free)) for v in inside}
        if free == 7:
            for parity in (0, 1):
                witnesses.add(sum(1 << v for v in inside if v.bit_count() % 2 == parity))
        faces.append(witnesses)
    values = [sum(not any(x & w == w for w in face) for face in faces)
              for x in range(256)]
    assert (values[0], values[-1]) == (27, 0)
    return values


def differences(v):
    masks = range(256)
    pairs = list(combinations(range(8), 2))
    g = [F(sum(v[x] for x in masks if x.bit_count() == j), comb(8, j))
         for j in range(9)]
    increments = [z-y for y, z in zip(g, g[1:])]
    for r in range(7):
        # Average mixed second difference after r uniform entries.
        values = [v[x | i | j]-v[x | i]-v[x | j]+v[x]
                  for x in masks if x.bit_count() == r
                  for a, b in pairs for i, j in [(1 << a, 1 << b)]
                  if not x & (i | j)]
        assert F(sum(values), len(values)) == increments[r+1]-increments[r]
    for p in (F(1, 8), F(1, 4), F(1, 2), F(3, 4)):
        prob = [p**x.bit_count()*(1-p)**(8-x.bit_count()) for x in masks]
        # Product-space coefficient for each centred, non-standardized monomial
        # via interpolation in the two values of each vertex indicator.
        a = list(map(F, v))
        for i in (1 << k for k in range(8)):
            for x in masks:
                if x & i:
                    continue
                low, high = a[x], a[x | i]
                a[x], a[x | i] = (1-p)*low+p*high, high-low
        beta = sum(comb(7, i)*p**i*(1-p)**(7-i)*z for i, z in enumerate(increments))
        assert all(a[1 << i] == beta for i in range(8))
        assert sum((v[x]-a[0])**2 * prob[x] for x in masks) == sum(
            a[x]**2*(p*(1-p))**x.bit_count() for x in range(1, 256))
        row = [sum(a[(1 << i) | (1 << j)]**2 for j in range(8) if j != i)
               for i in range(8)]
        assert len(set(row)) == 1 and row[0] > 0
        # Exact unnormalized quadratic projection as a function of each subset.
        yield p, {(i,j): a[(1 << i) | (1 << j)] for i,j in pairs}


def covariance():
    v = three_cube()
    terms = list(differences(v))
    for (p, a), (q, b) in combinations(terms, 2):
        assert p < q
        def quadratic(kernel, z):
            return [sum(c*((x >> i & 1)-z)*((x >> j & 1)-z)
                        for (i, j), c in kernel.items()) for x in range(256)]
        left, right = quadratic(a, p), quadratic(b, q)
        early, late, cross, vl, vr, total = [F(0)]*6
        for state in product(range(3), repeat=8):
            # 0 missed, 1 early, 2 late only. These time indicators are nested.
            x = sum(1 << i for i, r in enumerate(state) if r == 1)
            y = sum(1 << i for i, r in enumerate(state) if r != 0)
            prob = (1-q)**state.count(0)*p**state.count(1)*(q-p)**state.count(2)
            total += prob
            early += prob*left[x]
            late += prob*right[y]
            cross += prob*left[x]*right[y]
            vl += prob*left[x]**2
            vr += prob*right[y]**2
        assert total == 1 and early == late == 0
        assert cross == (p*(1-q))**2 * sum(a[e]*b[e] for e in a)
        assert vl == (p*(1-p))**2 * sum(c*c for c in a.values())
        assert vr == (q*(1-q))**2 * sum(c*c for c in b.values())
    print("Cube transfer: 7 drift identities, 4 product laws, all 256 subsets")
    print("Joint covariance: 6 nested density pairs x 6,561 label configurations")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run without -O.")
    fixed_distance()
    matching_pairs()
    covariance()
    print("All independent finite checks passed.")
