# Two transitions for Ehrhart numerators of random 0/1 polytopes

**kter1 · v0.1.0 · 26 December 2026 · Preprint for independent review**

[Read the paper](paper/random-cube-ehrhart.pdf) · [LaTeX source](paper/random-cube-ehrhart.tex) · [Review questions](REVIEW.md) · [Citation](CITATION.cff)

How many vertices of an $n$-dimensional cube must we sample before the Ehrhart numerator of their convex hull typically has only real zeros? The proposed answer is twice the leading sample size for strict log-concavity. Between these two transitions, exactly one conjugate pair remains nonreal.

## What the paper claims

Let $S=3^{n/2}$ and fix $\lambda>0$. Take a uniform subset of $\lfloor\lambda S\rfloor$ cube vertices, or include each vertex independently with probability $\lambda S/2^n$. For their convex hull $P$, the Ehrhart numerator $H$ records the lattice-point counts of integer dilations through

$$
H(t)=(1-t)^{n+1}\sum_{m\ge 0}\lvert mP\cap\mathbb Z^n\rvert t^m.
$$

Theorem A asserts that with probability tending to one as $n$ grows, $P$ has dimension $n$, $H$ has degree $n-1$ with positive coefficients, and the following table holds.

| Fixed parameter | Coefficients | Zeros |
|---|---|---|
| $0<\lambda<1$ | Fail log-concavity at index one | One nonreal pair and $n-3$ simple negative zeros |
| $1\le\lambda<2$ | Strictly log-concave | One nonreal pair and $n-3$ simple negative zeros |
| $\lambda\ge2$ | Strictly log-concave | All $n-1$ simple and negative |

The endpoint claims use the stated sampling laws. Convergence of the sample size divided by $S$ to 1 or 2 alone does not decide the outcome. Adding one vertex can destroy real-rootedness.

**Why two different constants?** Near the origin, $H(-u/S)$ approaches $1-\lambda u+u^2$. The first log-concavity comparison tests $\lambda^2$ against 1. The discriminant tests it against 4. The proof must also control the other $n-3$ zeros, the higher coefficients and the sign of the correction at equality.

**The Gaussian refinement.** For independent inclusion, let $L=1$ denote strict log-concavity and $L=2$ denote simple negative zeros. At $\lambda=c_{L,n}+x\,3^{-n/4}$ with fixed $x$, Theorem B gives limiting probability $\Phi(x/\sqrt L)$ for the corresponding event. The centers are defined implicitly by (9) on page 8. Replacing them by 1 and 2 changes the limit. No fixed-size Gaussian law is claimed.

The [manuscript](paper/random-cube-ehrhart.pdf) also studies the size of relative coefficient perturbations that can destroy simple negative zeros of the Eulerian polynomial. Theorem C on page 12 is separate from the two probability theorems.

## Review the arguments

Please try to refute an individual claim, isolate the earliest unsupported step or identify an earlier result that supplies it. The [review guide](REVIEW.md) maps the dependencies and supplies concrete tests. A partial report on a single estimate is useful. The [issue template](.github/ISSUE_TEMPLATE/review.md) lists the details that make a report reproducible.

## Reproduce the finite checks

From the repository root, use Python 3.10 or later with its standard library. The checks run offline.

~~~sh
python3 -I -B verify.py
~~~

The [driver](verify.py) checks [SHA256SUMS](SHA256SUMS), runs the four programs in fresh interpreters and compares their output with the [reference transcripts](verification/expected). A failed assertion, a missing file or a transcript difference gives a nonzero exit status. Use `python3 -I -B verify.py --integrity-only` for a file check alone. The manifest detects changes relative to this copy. It cannot authenticate a publisher.

| Program | What it checks |
|---|---|
| [Finite bounds](verification/check_finite.py) | Five rows and four near-boundary comparisons at $n=100{,}000$ using sufficient inequalities, without constructing a random hull |
| [Eulerian estimates](verification/check_eulerian.py) | 2,450 tilted modes and Newton comparisons, 3,216 first-margin checks and 3,182 second-margin checks at rounded nodes |
| [Window estimates](verification/check_window.py) | Rational bounds on rates, 80 algebra tests, 999 grid means and 65 layer and incidence counts |
| [Four-cube enumeration](verification/check_cube.py) | All 65,536 subsets, including 27,031 hulls with interior center, and an exact counterexample to monotonicity |

The Eulerian program uses floating point to select sample nodes and exact arithmetic thereafter. The programs test finite consequences and constants. The mathematical arguments for the exact grid and the asymptotic probability limits require separate review. If you change a program, run it directly with `python3 -I -B verification/check_eulerian.py` or the corresponding filename to test your edit independently of the release manifest.

## Build the PDF

The supplied PDF was typeset with Tectonic 0.17.0. Optional typesetting may fetch TeX resources on the first run. Build into a separate directory to preserve the checked copy.

~~~sh
mkdir -p build
tectonic --untrusted --outdir build paper/random-cube-ehrhart.tex
~~~

## Status and attribution

This manuscript has not undergone human peer review. Priority is unverified. The paper credits earlier work on cube-center containment and Eulerian perturbations where it is used. Page 14 collects the references.

ChatGPT and Codex assisted with the mathematics, implementation, literature search, testing and writing. An AI-generated report from Muse informed revisions. The verification programs share this development history. Please include the version or commit when citing the work or reporting a problem.
