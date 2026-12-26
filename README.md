# Ehrhart numerators of random 0/1 polytopes

**kter1 · v0.2.0 · 26 December 2026 · Two AI-assisted preprints for independent review**

How many vertices of an $n$-dimensional cube must we sample before the Ehrhart numerator of their convex hull typically has only real zeros? The proposed answer is twice the leading sample size for strict log-concavity. Between these two transitions, exactly one conjugate pair remains nonreal.

| Manuscript | PDF | LaTeX |
|---|---|---|
| Main paper | [Two transitions for Ehrhart numerators of random 0/1 polytopes](paper/random-cube-ehrhart.pdf) | [Source](paper/random-cube-ehrhart.tex) |
| Supplement | [Gaussian windows at fixed size and the growth of random cube hulls](paper/fixed-size.pdf) | [Source](paper/fixed-size.tex) |

[Review questions](REVIEW.md) · [Verification driver](verify.py) · [Citation](CITATION.cff)

## The two transitions

Let $S=3^{n/2}$ and fix $\lambda>0$. Take a uniform subset of $\lfloor\lambda S\rfloor$ cube vertices, or include each vertex independently with probability $\lambda S/2^n$. When their convex hull $P$ has dimension $n$, its Ehrhart numerator $H$ records the lattice-point counts of integer dilations through

$$
H(t)=(1-t)^{n+1}\sum_{m\ge 0}\lvert mP\cap\mathbb Z^n\rvert t^m.
$$

Theorem A of the main paper asserts that with probability tending to one as $n$ grows, $P$ has dimension $n$, $H$ has degree $n-1$ with positive coefficients, and the following table holds.

| Fixed parameter | Coefficients | Zeros |
|---|---|---|
| $0<\lambda<1$ | Fail log-concavity at index one | One nonreal pair and $n-3$ simple negative zeros |
| $1\le\lambda<2$ | Strictly log-concave | One nonreal pair and $n-3$ simple negative zeros |
| $\lambda\ge2$ | Strictly log-concave | All $n-1$ simple and negative |

The endpoint claims use the stated sampling laws. Convergence of the sample size divided by $S$ to 1 or 2 alone does not decide the outcome.

**Why two different constants?** Near the origin, $H(-u/S)$ approaches $1-\lambda u+u^2$. The first log-concavity comparison tests $\lambda^2$ against 1. The discriminant tests it against 4. The proof must also control the other $n-3$ zeros, the higher coefficients and the sign of the correction at equality.

Theorem C in Part C of the main paper studies how large relative perturbations of the Eulerian coefficients must be to destroy simple negative zeros. This result is separate from the probability theorems.

## What changes when the sample size is fixed?

Write $L=1$ for strict log-concavity and $L=2$ for simple negative zeros. Both papers use the implicit centers $c_{L,n}$ defined by (9) in Part B of the main paper. Replacing them by 1 and 2 changes the limits. Let $\Phi$ be the standard normal distribution function and fix $x\in\mathbb R$.

**Independent inclusion.** At $\lambda=c_{L,n}+x/\sqrt S$, Theorem B gives limiting probability $\Phi(x/\sqrt L)$ for the corresponding event. The number of sampled vertices fluctuates on the scale $\sqrt S$.

**Fixed size.** For a uniform sample of $m=\lfloor Sc_{L,n}+x a_{L,n}\rfloor$ vertices, Theorem 2 of the supplement gives limiting probability $\Phi(x)$. The width $a_{L,n}=(L/2)S\omega_n(c_{L,n})$ comes from interactions between pairs of vertices. Section 1 defines $\omega_n^2$ as the variance of the quadratic term in a truncated count of missing face centers, normalized by $3^n$, under independent sampling.

The rank width grows exponentially and is exponentially smaller than $\sqrt S$. Even its growth rate varies with dimension. The proposed lower and upper limits of $n^{-1}\log a_{L,n}$ are about $0.170102$ and $0.182482$. The Gaussian normalization uses the exact width.

## Adding vertices one at a time

Reveal the vertices in a uniform random order. Put $k_0=\lfloor 0.22n\rfloor$ and $m_0=\lceil n^3 2^{n-k_0}\rceil$. Theorem 1 of the supplement proposes that with probability tending to one there are ranks $m_0<K_1<K_2\le 2^n$ such that, for every $m\ge m_0$ through the full cube, property $L$ holds exactly when $m\ge K_L$. At $K_2$ the nonreal pair becomes two simple negative zeros in one step. Earlier prefixes are outside the claim. In general, adding one vertex can destroy real-rootedness.

The joint Gaussian limit for the two normalized ranks $(K_L-Sc_{L,n})/a_{L,n}$ has correlation $1/2$. If each vertex arrives at an independent uniform time in $[0,1]$, the joint Gaussian limit for the normalized crossing times has correlation $1/\sqrt 2$. The claims concern only the limiting laws.

## Review the arguments

Please try to refute an individual claim, isolate the earliest unsupported step or identify an earlier result that supplies it. The [review guide](REVIEW.md) maps the dependencies and supplies concrete tests. A partial report on a single estimate is useful. The [issue template](.github/ISSUE_TEMPLATE/review.md) lists the details that make a report reproducible.

## Reproduce the finite checks

From the repository root, use Python 3.10 or later with its standard library. The checks run offline.

~~~sh
python3 -I -B verify.py
~~~

The [driver](verify.py) checks [SHA256SUMS](SHA256SUMS), runs eight programs in fresh interpreters and compares their output with the [reference transcripts](verification/expected). A failed assertion, a missing file or a transcript difference gives a nonzero exit status. Use `python3 -I -B verify.py --integrity-only` for a file check alone. The manifest detects changes relative to this copy. It cannot authenticate a publisher.

| Program | What it checks |
|---|---|
| [Finite bounds](verification/check_finite.py) | Five rows and four near-boundary comparisons at $n=100{,}000$ using sufficient inequalities, without constructing a random hull |
| [Eulerian estimates](verification/check_eulerian.py) | 2,450 tilted modes and Newton comparisons, 3,216 first-margin checks and 3,182 second-margin checks at rounded nodes |
| [Window estimates](verification/check_window.py) | Rational bounds on rates, 80 algebra tests, 999 grid means and 65 layer and incidence counts |
| [Four-cube enumeration](verification/check_cube.py) | All 65,536 subsets, including 27,031 hulls with interior center, and an exact counterexample to monotonicity |
| [Fixed-size rates](verification/check_rates.py) | Rational enclosures for the exponential rates of the rank width and the error terms |
| [Generic chambers](verification/check_chambers.py) | 3,990 sign counts on moment curves compared with the mixed-difference formula |
| [Degenerate chambers](verification/check_degenerate.py) | 88,368 comparisons of direct sign counts with deletion and restriction, including repeated and opposite vectors |
| [Joint law identities](verification/check_joint.py) | 252 fixed-distance cases, 297 incidence calculations, all 256 three-cube subsets and six pairs of nested sampling densities |

The Eulerian program uses floating point to select sample nodes and exact arithmetic thereafter. The programs test finite consequences and constants. The mathematical arguments for the exact grid and the asymptotic probability limits require separate review. The example at $n=100{,}000$ in the main paper gives no dimension cutoff for the supplement. If you change a program, run it directly with `python3 -I -B verification/check_eulerian.py` or the corresponding filename to test your edit independently of the release manifest.

## Build the PDFs

The commands below use Tectonic 0.17.0. Typesetting may fetch TeX resources on the first run. Build into a separate directory to preserve the checked copies.

~~~sh
mkdir -p build
tectonic --untrusted --outdir build paper/random-cube-ehrhart.tex
tectonic --untrusted --outdir build paper/fixed-size.tex
~~~

## Status and attribution

Neither manuscript has undergone human peer review. No claim of priority is made. The main paper discusses earlier work on cube-center containment and Eulerian perturbations. Section 11 of the supplement discusses related work on chamber counts, Gaussian approximation, noise on the cube and random graph processes.

ChatGPT and Codex assisted with the mathematics, implementation, literature search, testing and writing. An AI-generated report from Muse informed revisions. The verification programs share this development history.

Please cite the main paper and, for the fixed-size extension, the supplement. Include the version or commit when citing the work or reporting a problem.
