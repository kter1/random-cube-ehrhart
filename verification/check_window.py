"""Adversarial checks for the estimates in the two-transition draft.

All inequalities are integer or rational, with floats used only for reporting.
These checks do not simulate random hulls or prove a central limit theorem.
"""
from fractions import Fraction as F
from math import comb


def log_bounds(x):
    """Enclose ln(x) via the atanh series with a geometric tail."""
    assert x > 0
    t = (x - 1) / (x + 1)
    s = 2*sum(t**j / j for j in range(1, 82, 2))
    tail = 2*abs(t)**83 / (83*(1-t*t))
    # Round out to avoid large denominators in subsequent interval operations.
    scale = 10**20
    return F((s-tail)*scale // 1, scale), F(-(-(s+tail)*scale // 1), scale)


def between(name, low, high, lower, upper):
    assert F(lower) < low <= high < F(upper), (name, low, high)
    print(f"{name:24s} {float(low):.10f}  (rounded for display)")


def rates():
    a, A = log_bounds(F(2))
    b, B = log_bounds(F(3))
    r, R = 1-B/(2*a), 1-b/(2*A)
    between("rho", r, R, ".20751874", ".20751876")
    # I(x) decreases on (0, 1/3).
    def rate(x, end):
        return x*log_bounds(3*x)[end] + (1-x)*log_bounds(3*(1-x)/2)[end]
    il, ih = rate(R, 0), rate(r, 1)
    between("I", il, ih, ".03865555", ".03865556")
    xl = log_bounds((1-R)/(2*R))[0]/A-F(1, 2)
    xh = log_bounds((1-r)/(2*r))[1]/a-F(1, 2)
    between("xi", xl, xh, ".4331351", ".4331352")

    s = F(11, 50)
    hl = -sum(t*log_bounds(t)[1] for t in [s, 1-s])
    hh = -sum(t*log_bounds(t)[0] for t in [s, 1-s])
    between("entropy(.22)", hl, hh, ".5269079", ".5269080")
    between("influence decay rate", b/2-hh, B/2-hl, ".0223981", ".0223982")
    # Part B uses the nominal parameter and allows the floor of the size.
    # For n>=10 we have S>=243. Check the two means with that lower bound.
    assert 512*(F(1, 2)-F(1, 243)) > 250
    assert F(3, 2**10) < F(4, 1000)
    assert 125 - 100*A > 32
    assert 32-B > ih and 100*a-(B+2*log_bounds(F(10))[1]+1) > ih
    assert R < s < F(1, 3) and hh < b/2
    assert b-A > F(1, 3)  # ln(3/2) > 1/3
    assert il > 0 and ih < F(1, 10) < b/4

    # Write each scale as exp(-rate*n).
    sl, sh = b/4, B/4
    tl, th = 3*b/2-2*A, 3*B/2-2*a
    between("sigma rate", sl, sh, ".2746530", ".2746531")
    between("tau rate", tl, th, ".2616240", ".2616241")
    assert th < sl < sh < 2*tl                  # tau >> sigma >> tau^2
    assert sh < tl+il       # tau*w_n = o(sigma)
    assert tl + 2*(F(1, 2) - 3*s/2)**2 > sh   # actual m=3 error
    assert 2*b-log_bounds(F(5))[1] > sh         # degrees >= 4
    assert 2*(F(1, 3)-s)**2 > sh-tl
    assert A-b/2 < sl                          # collision shift >> sigma
    assert a-B/2 > ih                          # collision shift << w_n
    # Dropping the cubic is outside the sampling window even asymptotically.
    assert 4**4 > 3**5 and 4**8 < 3**11
    # The chosen cutoff matters for the proof: at 1/4 the crude influence
    # comparison to sqrt(3)^n no longer vanishes.
    assert -sum(t*log_bounds(t)[1] for t in [F(1, 4), F(3, 4)]) > B/2


def finite_tail():
    n = 100_000
    # Ratio of consecutive upper bounds on a term or its first two derivatives.
    # Maximum at i=3: 3*(4/3)^2*(25/48)^(n/2). Require < 1/2.
    assert 32*25**(n//2) < 3*48**(n//2)
    assert 486*16**(n//2)*2**10000 < 27**(n//2)
    # Explicitly check u=1 is inside z_3*S by (n+1)/3 < n*ln(3)/2.
    assert 2*(n+1) < 3*n*log_bounds(F(3))[0]
    print("Strengthened tail bound and grid ordering passed")


def critical_algebra():
    # Exact tests on the comparison polynomials before the small remainders.
    count = 0
    for j in range(61, 65):
        root = F(j, 64)
        B = root**2
        u = 1/root
        for m in (8, 16, 32, 64):
            tau, sigma = F(1, 2**m), F(1, 2**(m+m//2))
            for T in map(F, (-3, -1, 0, 1, 3)):
                v = root + sigma*T
                assert (v*v-B)/sigma == (v+root)*T
                v = 2*root-tau/B+sigma*T
                g = 1-v*u+B*u*u-tau*u**3
                gp = -v+2*B*u-3*tau*u*u
                gpp = 2*B-6*tau*u
                assert g == -sigma*u*T and gp == -2*tau/B-sigma*T
                assert gp**2-g*gpp == (4*tau**2/B**2
                    + (2*root-2*tau/B)*sigma*T + (sigma*T)**2)
                count += 1
    print(f"{count} rational tuples passed both critical comparisons")


def discrete_geometry():
    for m in range(2, 1001):
        y = sum(2*min(j, m-j) for j in range(m+1))
        a = m//2
        assert F(y, m*(m+1)) == F(a, 2*a+1) >= F(1, 3)
    # Verify the number of j-centers and the maximum count incident to
    # one vertex by two independent enumerations of the ternary grid.
    from itertools import product
    for n in range(1, 11):
        totals, incident = [0]*(n+1), [0]*(n+1)
        for face in product(range(3), repeat=n):
            j = face.count(1)
            totals[j] += 1
            if 2 not in face:
                incident[j] += 1
        assert totals == [comb(n,j)*2**(n-j) for j in range(n+1)]
        assert incident == [comb(n,j) for j in range(n+1)]
    print("999 grid means, 65 ternary layers and their single-vertex incidences passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    rates()
    critical_algebra()
    finite_tail()
    discrete_geometry()
