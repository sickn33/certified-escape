# How to check the main claims

The [preprint](../paper.pdf) asks how much any admissible steering law could gain over the constructed flight in Case 319. Sections 2–4 and 9 address the precision of the upper proof. Sections 5–8 construct the barrier and the flight. Section numbers below refer to the current preprint.

## What the obstruction excludes

Equation (2) takes a maximum at the exit sphere over **all** outward direction cosines from 0 to 1 at dry mass. The trace can include states that no flight reaches. A lower bound on that trace therefore limits the precision of this proof technique. It gives no feasible velocity.

Theorem 2 requires coverage, regularity and a powered inequality on each incident formula at positive contact speed, including the specified one-sided mass limits. Its [secant argument](../reproduction/CertifiedEscape/evidence/hinge/THEOREM.md) gives at least 1731.007322 m/s, including the case of one affine layer and a constant tail. Theorem 5 uses several energies on one spatial path. For consecutive intervals affine in **physical mass**, with arbitrary fixed breakpoints followed by a constant tail, the resulting floors hold for arbitrary spatial coefficients under the theorem's hypotheses.

| Powered test for the excluded family | [Two intervals](../reproduction/CertifiedEscape/evidence/layers/THEOREM.md) | [Three intervals](../reproduction/CertifiedEscape/evidence/cascade/THEOREM.md) | Hybrid ceiling | Difference from printed three-interval floor |
|---|---:|---:|---:|---:|
| r₁ ≤ −0.001 | > 1730.217597 | > 1730.122527 | 1730.109 (C22) | 0.013527 |
| r₁ ≤ 0 | > 1729.972568 | > 1729.888986 | 1729.860 (C22++) | 0.028986 |

All entries are in m/s except the test column. The differences use the displayed endpoints. The strict lower inequalities make the separation larger than each displayed difference. See the [two-layer log](../reproduction/CertifiedEscape/evidence/layers/results/pair.log) and [two](../reproduction/CertifiedEscape/evidence/cascade/results/flow.log) [evaluations](../reproduction/CertifiedEscape/evidence/cascade/results/other-flow.log) of the three-layer test. Moving breakpoints, additional intervals and other terminal arguments remain open.

## What the construction establishes

1. **Fixed margin.** The [C22 archive](../reproduction/CertifiedEscape/evidence/strict/clearance-c22.zip) combines the fixed grid, a neural correction in compactified mass and analytic bounds on inward motion. Both contact rates pass the margin test. The first comparison uses the uncorrected graph.
2. **Sign.** The [mass translation](../reproduction/CertifiedEscape/evidence/masslift/THEOREM.md) by 249 ppm and a local angular correction have their own strict-sign proof. The final row meets the weaker sign requirement in the comparison. The original margin does not transfer. The [checkpoint data](../reproduction/CertifiedEscape/results/curve.csv) count 8,180,524 primary, 183,758 transport and 1,072 angular nodes, or 8,365,354 differential nodes including internal nodes. Initial, terminal and shape tests are separate.
3. **Flight.** The [constructive proof](../reproduction/CertifiedEscape/evidence/witness/README.md) checks the path inequalities with exact polynomial arithmetic. The [flight record](../reproduction/CertifiedEscape/results/flight.json) gives a lower endpoint of 1,729,775,385,283 nm/s. The [C22 exit record](../reproduction/CertifiedEscape/results/offset.json) gives an upper endpoint of 1,729,859,989,341 nm/s. Their difference is 0.084604058 m/s. Rounding the two endpoints outwards as in Theorem 4 gives **1729.775385 < S ≤ 1729.860 m/s**, of width **0.084615 m/s**. This encloses a supremum in the planar two-body model. It does not identify an exact optimizer.

## Which clock is constrained?

| Quantity | Certified statement | Archived evidence |
|---|---|---|
| Entire mission, deadline D ≥ 300 days | Width below 0.372 m/s | [C22 band](../reproduction/CertifiedEscape/results/bands.json), [projection](../reproduction/CertifiedEscape/evidence/mission/PROJECTION.md) |
| Infimum time to reach 1729.775385 m/s | [302.229663, 302.273596] days, approximately 63.3 minutes wide | [C22 target and time endpoints](../reproduction/CertifiedEscape/results/offset.json) |
| Last strictly outward leg, nondimensional duration limit T from 0.05 to 0.12 | Width at most 0.410 m/s | [Uniform proof](../reproduction/CertifiedEscape/evidence/window/THEOREM.md) |
| Last leg at T = 0.05, 0.08, 0.10, 0.12 | Respective widths of 0.018413, 0.029479, 0.026940 and 0.056452 m/s | [Table 2 data](../results/timerows.tex), [clock records](../reproduction/CertifiedEscape/results/timed.csv), [proofs](../reproduction/CertifiedEscape/evidence/four/README.md) |

## Scope of verification and editorial changes

The primary C++17 calculations use directed MPFR operations with 53-bit significands. The [second implementation](../reproduction/CertifiedEscape/evidence/alternate/README.md) uses outward binary64 bounds with rational enclosures for the activation function. It repeats selected differential tests and shares contact formulas, differentiation and subdivision rules. Separate rational calculations check polynomial inequalities and integer arithmetic encloses terminal maxima. The argument still depends on the physical assumptions, mathematical reductions, implementations and libraries. It has no end-to-end proof-assistant verification. The [proof guide](../reproduction/CertifiedEscape/notes/Proof-guide.md) identifies the individual checks and [reruns](../reproduction/CertifiedEscape/results/reruns.csv).

This edition puts the physical question and the two comparisons on page 1. [Figure 1](../figures/separation.pdf) replaces the checkpoint plot and reads the saved results through [its source](../tools/make_figure.py). Figure 2 uses the archived drawing with vector outlines. Section 8 and the [research record](Research-record.md) separate authorship testimony, search and verification. The earlier results, coefficients, proof programs, mathematical statements, proofs, numerical tables and bibliography are preserved. Editorial checks covered source fidelity, figures, page rendering, cross-references, arithmetic consistency and file hashes. This edition uses the archived numerical runs.
