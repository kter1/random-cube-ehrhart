"""Checks of the tilt in Part A and both sampled margins in Part C.

The cotangent nodes are rounded first. Signs at the resulting rationals and
all comparisons after rounding use integer or rational arithmetic.
"""
from fractions import Fraction
from math import comb, exp, factorial, pi, tan


def eulerian(n):
    # Inclusion-exclusion, independent of the descent recurrence.
    return [sum((-1)**j * comb(n+1, j) * (i+1-j)**n for j in range(i+1))
            for i in range(n)]


def modes():
    cases = 0
    for n in range(3, 101):
        e = eulerian(n)
        assert sum(e) == factorial(n) and e == e[::-1]
        d = n - 1
        for k in range(1, d//2+1):
            # At z = a/b, compare adjacent terms e_i*z^i exactly.
            a, b = e[k-1], e[k]
            assert 0 < a <= b
            assert all(e[i]*a >= e[i-1]*b for i in range(1, k+1)), (n, k)
            assert all(e[i]*a <= e[i-1]*b for i in range(k+1, n)), (n, k)
            assert e[k-1]*e[k+1]*(d+2)**2 <= d*d*e[k]**2
            cases += 1
    assert cases == 2450
    print(f"Eulerian tilts and Newton comparisons {cases}")


def homogeneous_value(coeffs, a, b):
    """Return b^degree times the value at a/b."""
    value = coeffs[-1]
    power = 1
    for c in reversed(coeffs[:-1]):
        power *= b
        value = value*a + c*power
    return value


def sign_tests():
    cases = outer = 0
    for n in [*range(3, 65), 80, 81, 99, 100, 127, 128, 144, 180, 200]:
        e = eulerian(n)
        last = 0
        for j in range(1, n+1):
            # These rational sample points approximate, but do not certify,
            # the exact transcendental grid in the analytic lemma.
            x = 0 if 2*j == n+1 else pi/tan(pi*j/(n+1))
            z = Fraction.from_float(exp(-x))
            assert z > last
            last = z
            a, b = z.as_integer_ratio()
            value = (-1)**(j-1)*homogeneous_value(e, -a, b)
            baseline = homogeneous_value(e, a, b)
            # A slightly stronger rational margin, using pi > 3.14159.
            assert 4*value*314159**(n+1) > 200000**(n+1)*baseline, (n, j)
            if x:
                # For (C.2) use log(1+y) <= y and 3.14159 < pi.
                # The stronger sampled bound is 1/(4*(1+y)^(n+1)),
                # where y = 3.14159^2/(2*x^2), with x also rounded.
                p, q = x.as_integer_ratio()
                t = 2*(100000*p)**2
                assert 4*value*(t+(314159*q)**2)**(n+1) > t**(n+1)*baseline, (n, j)
                outer += 1
            cases += 1
    assert (cases, outer) == (3216, 3182)
    print(f"Signs and (C.1) at {cases} rational nodes")
    print(f"Second margin (C.2) at {outer} noncentral rational nodes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the assertions execute.")
    modes()
    sign_tests()
