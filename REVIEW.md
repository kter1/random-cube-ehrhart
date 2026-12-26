# Request for adversarial review

**kter1 · v0.2.0 · 26 December 2026 · Independent review requested**

Pick one claim in the [main paper](paper/random-cube-ehrhart.pdf) or the [fixed-size supplement](paper/fixed-size.pdf). Try to disprove it, derive the key estimate independently, or show that an earlier result already implies it. Record your assessment before consulting the computed examples. State which parts you checked and which you took as hypotheses.

## Main paper

| Claim | Pages | Depends on |
|---|---|---|
| Theorem A, fixed parameters, both laws | 1–6 | Geometry, coefficient bounds, the sign lemma on pp. 10–11 and the ternary deficit |
| Lemma A.1, uniform structural estimates | 5 | The estimates on pp. 2–4 and the sign lemma |
| Theorem B, centered Bernoulli probabilities | 7–9 | Lemma A.1, truncated coverage, concentration and a cubic correction |
| Sign lemma, both margins | 10–11 | Eulerian series, pole representation, reflection and tail bounds |
| Theorem C, coefficient perturbation radius | 12 | The sharper estimates in the sign argument |
| Finite example and stress tests | 13 | Deterministic inequalities in Parts A and C and the indicated finite bounds |

Theorems A and B do not use Theorem C or a computation at a particular dimension. A defect in the radius estimate may leave both probability theorems intact.

### Questions to try first

1. **Geometry and sampling, p. 2.** Can the random choice of the nearest point invalidate the union bound? Check that each candidate determines its excluded vertex set before sampling. Recompute the probability of missing that set without replacement. Does the argument include an empty face and a projection onto a lower-dimensional span?
2. **Lattice points, p. 3.** Derive the reversed series (3) directly by reciprocity in the ambient lattice. Test the first two reversed losses and the shift by two dilations. Check both the coincidence of the maximal terms at the Eulerian tilt and the strict Newton margin, including the reversed index one.
3. **Counting real zeros, pp. 4–5 and 10–11.** Check the normalized margins separately at the center, near the regime change $9j^2=n$, at $j=3$, and on the reflected grid. Can the lost linear coefficient invalidate any of the $n-3$ intervals? Check that the two near-origin tests count additional roots with the required multiplicities.
4. **Boundary cases, pp. 5–8.** For $L=1,2$, compare $\lambda_n=L-e^{-0.02n}$ and $\lambda_n=L-e^{-0.04n}$. Determine the sign of the relevant comparison in both sampling laws. Which error term limits the argument? What happens if the exponent is $I$?
5. **Concentration, pp. 7–9.** Test whether the cut at $0.22n$ controls the influence of a single vertex. Check whether the bound on the conditional variance keeps the Bernoulli factor $p(1-p)$. Does the proof ever assume independence between the vertex count and the covered fraction, or between different faces?
6. **Gaussian centers, pp. 8–9.** Recompute the critical equation through degree three. Compare the effect of omitting the cubic with the width of the Gaussian window. Check the derivative, the error after dividing by $\sigma$, and the use of Lemma A.1 for moving parameters. Identify which fluctuation disappears at a prescribed sample size.
7. **Perturbation radius, p. 12.** Try to improve the leading constant or find a cheaper perturbation. Inspect the off-grid remainder when the nearest pair of poles cancels and the stationary-ratio argument for a multiple root.
8. **Prior work, pp. 1, 6, 11–12 and 14.** Look for a result that implies a particular claim. Please give the theorem number, sampling convention, normalization and the deduction. Distinguish the lattice-counting polynomial from its generating-function numerator, and normality of a coefficient-index distribution from a limit for a random event.

## Fixed-size supplement

The supplement uses the deterministic estimates in Part A and the coverage estimates and centers in Part B. Section numbers and equations in this section refer to the supplement.

| Claim | Sections | Depends on |
|---|---|---|
| Theorem 1, one crossing of each property from $m_0$ onward | §§2–2b | Coverage at $m_0$, uniform one-vertex bounds and exclusion of a double root |
| Size of the quadratic term and variation in its exponential rate | §§1, 3–5b | Signed effects of two vertices on a common face, control of degeneracies and a lower bound after summing over distances |
| Theorem 2, fixed-size event probabilities and marginal rank limits | §§6–8 | The quadratic variance estimate, transfer to a prescribed rank and the cubic correction. The rank limits also use Theorem 1. |
| Joint Gaussian limit for arrival times, (7) | §8 | Rank errors of order $o_{\mathbb P}(\sqrt S)$ and the joint limit for the counts of arrivals |
| Joint Gaussian limit for crossing ranks, (8) | §§8–10 | The marginal estimates, alignment of two arrays of pair coefficients and a joint Gaussian approximation |

Theorem 1 is independent of the variance calculation. A failure of the argument in §9 could leave both marginal limits and (7) intact. The correlations $1/2$ in (8) and $1/\sqrt 2$ in (7) refer to the Gaussian limits. Weak convergence alone leaves moment convergence open.

### Questions to try first

1. **Persistence, §§2–2b.** Can the deterministic estimates hold for every set covering the centers of all $k_0$-faces, through rank $2^n$? Check for any hidden upper bound on the sample size. Derive the change in $h_3$ from the changes at all three dilations. If the minimum of $H(-u/S)$ is zero, why must the double root give a rational root of the original monic polynomial?
2. **Two prescribed vertices, §§3–4.** Work through deletion and restriction with repeated or opposite rows and with an empty list. Check when the prescribed pair is independent of the random rows. Starting from [Füredi’s sign count](https://www.renyi.hu/~furedi/PUBS3/furedi_054_random_in_d_cube.pdf#page=3) and [Tikhomirov’s singularity bound](https://doi.org/10.4007/annals.2020.191.2.6), recover the factor $1/\binom jd$ in the error of (4) at distance $d$.
3. **Cancellation, §§5–5b.** The mixed differences can have either sign. Test the lower bound against $t^d$ when two neighboring layers compete. Sum the singularity errors with the distance multiplicities and compare all four exponents to the weakest lower bound. Does the argument attain both extremes of $n^{-1}\log a_{L,n}$?
4. **Transfer to a fixed rank, §§6–6b.** Check the bound on the variance from terms of degree at least three. Couple the independent sample to a random prefix of a separate permutation. After subtracting the linear term, can the mean drift or the fluctuation along the intervening segment be as large as $\omega$? Recompute the denominators $M-1$ and $M-r$.
5. **Center accuracy, §§7–8.** In the cyclic-shift calculation, test a vector with a short period. Does the simultaneous bound at dilation three give an error smaller than $\omega$? Minimize the expression in $U_2$ independently and recover the factor $L/2$ in the rank width.
6. **Joint limits, §§8–10.** Compare the fixed-distance argument with [Yu, Theorem 8(3)](https://arxiv.org/pdf/2002.03296#page=19). How are ties handled when the normal varies? Check the sign and alignment of the two arrays. Compare the joint replacement of the two indicators at each vertex with [Mossel, O’Donnell and Oleszkiewicz, Theorem 3.18](https://arxiv.org/pdf/math/0503503#page=15). Where does the square of the within-vertex correlation enter?
7. **Related work, §11.** Compare [Janson, Remark 3.4 and Theorem 3.5](https://arxiv.org/pdf/2312.13823#page=6) on graph revelation with the two Gaussian limits. What extra control would be needed at shrinking sampling probabilities and with density-dependent signed weights?

## Independent computational challenges

- Reproduce the bounds at $n=100{,}000$ using your own inequalities. Check the four cases $\lambda=L-2^{-r}$ for $L\in\{1,2\}$ and $r\in\{2000,8000\}$. Treat any inconclusive interval as a failure to certify.
- For the four-cube, take the vertices `0001 0010 0011 0100 0101 0111 1001 1010 1100`. Recompute the Ehrhart numerator before and after adjoining `1111`, preferably without using the halfspace code in this repository. Do the cubic discriminants have opposite signs? This tests the temptation to infer monotonicity.
- Check an Eulerian node using interval arithmetic for the actual cotangent and exponential. The included rational samples do not certify the transcendental evaluation.
- For the three-cube, enumerate subsets and count missing face centers directly. Compute the quadratic terms at two nested inclusion probabilities. Compare the covariance obtained by enumerating arrival labels with the inner product over unordered pairs in §10.
- Test the fixed-distance argument on the parity of eight signs. Compare flipping exactly two coordinates with independent flips of probability $1/4$. Which step for halfspaces rules out this behavior?

A single finite counterexample can refute a deterministic lemma with matching hypotheses. To refute a high-probability claim, explain how the obstruction persists with probability bounded away from zero along an admissible sequence, or identify a gap in the proof of the limit.

## Reporting a finding

Use the [review template](.github/ISSUE_TEMPLATE/review.md) for one issue per independent finding. Give the manuscript, commit or version, exact statement, location, evidence and affected conclusions. For code include the command, Python version and output. For a possible proof gap identify the first implication you cannot justify. An explicit repair is welcome. For a prior result give a stable reference and the parameter translation.
