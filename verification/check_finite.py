"""Integer and rational bounds for the finite example in Part D, without simulation."""
from fractions import Fraction as F
from math import comb, factorial


def main():
    n = 100_000
    N, k, l = n+1, 22_000, 20_000
    S = 3**(n//2)
    # Power-series bound on e. The remaining successive ratios are <= 1/9.
    assert F(8, 3) < sum(F(1, factorial(i)) for i in range(8))
    assert sum(F(1, factorial(i)) for i in range(8)) + F(9, 8*factorial(8)) < F(68, 25)
    # Union bound on missed face centers. The log base 2 of the prefactor
    # is at most 2n + 1 + (k+1)^2. Using exp(-a) <= 2^(-a) suffices.
    least, largest = 3*S//4, 3*S
    assert least * 2**(k-1) >= (2*n + 1 + (k+1)**2 + 1000)*2**n
    print("Center condition failure bound < 2^-1000 for each tested sample size")

    # Degree >=2 and reversed deficits, with x split at 32.
    assert 2*n*(F(1, 3)-F(k, n))**2 > 2500
    assert 8**2500 > 3**2500 * 2**3001
    assert n*(n+1) < 2**3001
    assert F(68, 25)*(F(k, n)+F(2, 500)) < F(61, 100)
    J = n//32
    assert 500*1500**n*2**n < (J+1)**n
    assert 61**n + 50**n < 62**n
    assert 4*62**n*11**N < 100**n*7**N
    # For x >= 32 the lemma gives a margin > 1/(4*3^500).
    assert 10*N < 500*2*32**2
    assert F(68, 25)**N < F(7, 5)**(3*n)
    e2 = 3**n - N*2**n + comb(N, 2)
    assert 3*7**n < 5**n*S  # S*z_3 > 3 from exp((n+1)/3) < (7/5)^n
    assert 14**n*2**3000 < 5**n*e2
    assert 4*3**500 * 2 < 2**3000
    print("Both grid margins and all Newton comparisons from index 2 passed")

    # q has a lower bound from empty l-faces. The deficit in b also
    # includes (NV - binom(N,2))/S^2, which is positive here.
    assert largest*2 < 2**(n-l)
    assert comb(n, l)*2**(n-l-1)*2**7000 > 3**n
    assert least*N > comb(N, 2)
    assert (N+1)*2**10000 < S
    assert (1+N*2**n)*2**3001 < 3**n
    # Scaled terms and first two derivatives for |u|<=3 are bounded by
    # i^2 * 3^i * ((i+1)/3^(i/2))^n. After i=3 the ratio is <= 1/2.
    assert 32*25**(n//2) < 3*48**(n//2)
    assert 486*16**(n//2)*2**10000 < 27**(n//2)
    print("Empty-face lower bound, rounding and cubic error bounds passed")

    eps = F(1, 2**10000)
    lo, hi = 1-F(1, 2**3000), 1-F(1, 2**7000)
    # Decide from sufficient inequalities. An inconclusive interval must fail.
    def classify(lam):
        V = int(lam*S)
        assert least <= V <= largest
        a = F(V-N, S)
        assert 0 < lam-a < eps
        strict = a*a > hi
        assert strict or a*a < lo
        if 1-a+hi+eps < 0:
            return strict, 0
        assert 0 < a/(2*lo) < 3
        lower_F = 1-a*a/(4*lo)-eps
        assert lower_F > 0 and eps**2 < lower_F*(2*lo-eps)
        return strict, 2

    for lam in [F(3, 4), F(1), F(3, 2), F(2), F(3)]:
        strict, count = classify(lam)
        assert (strict, count) == (lam >= 1, 2 if lam < 2 else 0)
        print(f"lambda={lam}  strict LC={strict}  nonreal roots={count}")

    # Stress tests on the same side of each leading constant.
    for L in (1, 2):
        for power in (2000, 8000):
            strict, count = classify(L - F(1, 2**power))
            assert strict == (L == 2 or power == 8000)
            assert count == (0 if L == 2 and power == 8000 else 2)
            print(f"lambda={L}-2^-{power}  strict LC={strict}  nonreal roots={count}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the assertions execute.")
    main()
