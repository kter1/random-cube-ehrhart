"""Rational enclosures for the fixed-size window's exponential rates.

Floats are used only for display. These checks concern numerical inequalities,
not the probability estimates or the central limit theorem.
"""
from fractions import Fraction as F


def log_bounds(x):
    """Enclose ln(x) by the atanh series, rounding both ends outward."""
    x = F(x)
    assert x > 0
    u = (x - 1) / (x + 1)
    partial = 2 * sum(u**j / j for j in range(1, 102, 2))
    tail = 2 * abs(u)**103 / (103 * (1 - u*u))
    scale = 10**20
    return (F((partial - tail) * scale // 1, scale),
            F(-(-(partial + tail) * scale // 1), scale))


def entropy(x, end):
    return -sum(y * log_bounds(y)[1-end] for y in (x, 1-x))


def deviation(z, end):
    return z - 1 - log_bounds(z)[1-end]


def check(name, low, high, lower, upper, digits=9):
    assert F(lower) < low <= high < F(upper), (name, low, high)
    print(f"{name:32s} {float(low):.{digits}f}  (rounded for display)")


def rates():
    a, A = log_bounds(2)
    b, B = log_bounds(3)
    r, R = 1 - B/(2*a), 1 - b/(2*A)
    check("rho", r, R, ".20751874", ".20751876")
    # The polynomial increases in t and decreases in rho for t > 0.
    t, T = F(".181432149206"), F(".181432149207")
    assert (1-r)*t*t + t - r < 0 < (1-R)*T*T + T - R
    e, E = t/(1+t), T/(1+T)
    check("eta", e, E, ".15356967", ".15356968")
    check("noise lower bound", F(1, 2)+(1-2*E)/6, F(1, 2)+(1-2*e)/6,
          ".615", ".616")
    assert 1/F("1.65") < F(".607")

    # D decreases below 1 and increases above it. D(2 ln 2) = D(ln 2).
    assert F(".65") < a < A < 1 < 2*a < 2*A < F("1.5")
    d, D = deviation(A, 0), deviation(a, 1)
    check("D(ln 2)", d, D, ".05966010", ".05966011")
    for z in (F(".65"), F("1.5")):
        check(f"D({z})", deviation(z, 0), deviation(z, 1), ".079", ".095")

    # H is increasing on (0, 1/2). The tilted sums use t, not the noise rate.
    s = F(".19")
    assert 0 < s < r < R < F(1, 2)
    h, H = entropy(r, 0), entropy(R, 1)
    l, L = log_bounds(1+t)[0], log_bounds(1+T)[1]
    v, V = log_bounds(1+t*t)[0]/2, log_bounds(1+T*T)[1]/2
    w, W = h + r*l, H + R*L
    check("dominant layer pre-normalization", w-R*D, W-r*d, ".53286905", ".53286906")

    # Section 5b. Subtract half log(1+t^2) to get the row-norm exponent.
    G_lo, G_hi = w-V, W-v
    worst_lo, worst_hi = G_lo-R*D, G_hi-r*d
    check("normalized worst row rate g_*", worst_lo, worst_hi,
          ".51667533765", ".51667533775", digits=10)

    # Subtract each error rate from g_*, reversing the interval endpoints.
    def gap(name, low, high, lower, upper):
        check(name + " gap", worst_lo-high, worst_hi-low, lower, upper)

    gap("low layers", G_lo+entropy(s, 0)-H, G_hi+entropy(s, 1)-h,
        ".0120470355", ".0120470365")
    gap("exterior Poisson", G_lo-F(".079")*s, G_hi-F(".079")*s,
        ".0026294095", ".0026294105")
    gap("list approximation", G_lo-R*A, G_hi-r*a, ".1314604465", ".1314604475")
    gap("singularity", h, H, ".0060247475", ".0060247485")

    assert w-R*D > entropy(s, 1) + s*L                 # low dimensions
    assert entropy(F(".22"), 1) < b/2 and F(".78")*A < b/2
    assert entropy(F(".33"), 1) + F(".33")*A < b       # one-vertex cubic change
    assert F(5, 9)**2 < F(1, 3)
    assert l > F(".16")                                 # -ln(1-eta)
    assert a - B/2 > F(".079")*s                        # Poisson approximation

    g, G = (a+b)/2 - G_hi, (A+B)/2 - G_lo
    check("gamma_0", g, G, ".36682380", ".36682381")
    check("gamma_max", g+r*d, G+R*D, ".37920439", ".37920440")
    check("lower rank exponent", b/2-G-R*D, B/2-g-r*d, ".17010174", ".17010176")
    check("upper rank exponent", b/2-G, B/2-g, ".18248233", ".18248235")

    # Rates below are positive decay exponents. Polynomial factors are omitted.
    def faster(name, low, high):
        check(name, low, high, ".38", "1")

    x = F(".18")
    y, Y = log_bounds(1 + 2*x + 4*x*x)
    u, U = log_bounds(x)
    faster("third-order SD", a+b/4 - Y/2 + R*u, A+B/4 - y/2 + r*U)
    assert entropy(F(1, 3), 0)/4 > A - b/2             # dilation three
    q, Q = 3*b/2 - 2*A, 3*B/2 - 2*a
    faster("cubic deficit", q + F(1, 8), Q + F(1, 8))
    faster("tau squared", 2*q, 2*Q)
    faster("quartic tail", 2*b - log_bounds(5)[1], 2*B - log_bounds(5)[0])
    faster("martingale SD", 7*b/8 - H, 7*B/8 - h)
    faster("drift", b/2 - H + (1-R)*a, B/2 - h + (1-r)*A)
    print("All rate comparisons passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    rates()
