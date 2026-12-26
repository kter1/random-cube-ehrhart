# Request for adversarial review

Please read the [paper](paper/random-cube-ehrhart.pdf) and record your own assessment before consulting the computed examples. Pick any claim below. Try to disprove it, derive the key estimate independently, or show that an earlier result already implies it. State which parts you checked and which you took as hypotheses.

## Claim dependencies

| Claim | Pages | Depends on |
|---|---|---|
| Theorem A, fixed parameters, both laws | 1–6 | Geometry, coefficient bounds, the sign lemma on pp. 10–11 and the ternary deficit |
| Lemma A.1, uniform structural estimates | 5 | The estimates on pp. 2–4 and the sign lemma |
| Theorem B, centered Bernoulli probabilities | 7–9 | Lemma A.1, truncated coverage, concentration and a cubic correction |
| Sign lemma, both margins | 10–11 | Eulerian series, pole representation, reflection and tail bounds |
| Theorem C, coefficient perturbation radius | 12 | The sharper estimates in the sign argument |
| Finite example and stress tests | 13 | Deterministic inequalities in Parts A and C and the indicated finite bounds |

Theorems A and B do not use Theorem C or a computation at a particular dimension. A defect in the radius estimate may leave both probability theorems intact.

## Questions to try first

1. **Geometry and sampling, p. 2.** Can the random choice of the nearest point invalidate the union bound? Check that each candidate determines its excluded vertex set before sampling. Recompute the probability of missing that set without replacement. Does the argument include an empty face and a projection onto a lower-dimensional span?
2. **Lattice points, p. 3.** Derive the reversed series (3) directly by reciprocity in the ambient lattice. Test the first two reversed losses and the shift by two dilations. Check both the coincidence of the maximal terms at the Eulerian tilt and the strict Newton margin, including the reversed index one.
3. **Counting real zeros, pp. 4–5 and 10–11.** Check the normalized margins separately at the center, near the regime change $9j^2=n$, at $j=3$, and on the reflected grid. Can the lost linear coefficient invalidate any of the $n-3$ intervals? Check that the two near-origin tests count additional roots with the required multiplicities.
4. **Boundary cases, pp. 5–8.** For $L=1,2$, compare $\lambda_n=L-e^{-0.02n}$ and $\lambda_n=L-e^{-0.04n}$. Determine the sign of the relevant comparison in both sampling laws. Which error term limits the argument? What happens if the exponent is $I$?
5. **Concentration, pp. 7–9.** Test whether the cut at $0.22n$ controls the influence of a single vertex. Check whether the bound on the conditional variance keeps the Bernoulli factor $p(1-p)$. Does the proof ever assume independence between the vertex count and the covered fraction, or between different faces?
6. **Gaussian centers, pp. 8–9.** Recompute the critical equation through degree three. Compare the effect of omitting the cubic with the width of the Gaussian window. Check the derivative, the error after dividing by $\sigma$, and the use of Lemma A.1 for moving parameters. Identify what breaks when the sample size is fixed.
7. **Perturbation radius, p. 12.** Try to improve the leading constant or find a cheaper perturbation. Inspect the off-grid remainder when the nearest pair of poles cancels and the stationary-ratio argument for a multiple root.
8. **Prior work, pp. 1, 6, 11–12 and 14.** Look for a result that implies a particular claim. Please give the theorem number, sampling convention, normalization and the deduction. Distinguish the lattice-counting polynomial from its generating-function numerator, and normality of a coefficient-index distribution from a limit for a random event.

## Independent computational challenges

- Reproduce the bounds at $n=100{,}000$ using your own inequalities. Check the four cases $\lambda=L-2^{-r}$ for $L\in\{1,2\}$ and $r\in\{2000,8000\}$. Treat any inconclusive interval as a failure to certify.
- For the four-cube, take the vertices `0001 0010 0011 0100 0101 0111 1001 1010 1100`. Recompute the Ehrhart numerator before and after adjoining `1111`, preferably without using the halfspace code in this repository. Do the cubic discriminants have opposite signs? This tests the temptation to infer monotonicity.
- Check an Eulerian node using interval arithmetic for the actual cotangent and exponential. The included rational samples do not certify the transcendental evaluation.

A single finite counterexample can refute a deterministic lemma with matching hypotheses. To refute a high-probability claim, explain how the obstruction persists with probability bounded away from zero along an admissible sequence, or identify a gap in the proof of the limit.

## Reporting a finding

Use one issue per independent finding. Give the commit or version, exact statement, location, evidence and affected conclusions. For code include the command, Python version and output. For a possible proof gap identify the first implication you cannot justify. An explicit repair is welcome. For a prior result give a stable reference and the parameter translation.
