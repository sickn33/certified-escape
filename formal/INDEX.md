# Proof statements and dependencies

These are exact copies of selected source files for reading on GitHub. Build from the [complete Lean supplement](https://doi.org/10.5281/zenodo.25301474) using the [instructions](README.md). The proofs import other modules from that distribution. The full archived project is required for compilation.

The [dependency report](axioms.json) records the source digest and the axioms reported by Lean for each declaration. An implication still has finite checks as hypotheses, even if its own axiom list is standard. A dash indicates no compiled calculation or outstanding numerical check in that declaration. Ordinary mathematical hypotheses remain in force.

| Paper | Lean declaration | Numerical hypotheses | Native evaluations |
| --- | --- | --- | --- |
| 2 | [`Certificates.theorem2`](statements/Certificates/Theorem2.lean#L11) | — | — |
| 2 | [`Certificates.theorem2_affine`](statements/Certificates/Theorem2.lean#L20) | — | — |
| 4, lower bound | [`Certificates.prescribed_time`](statements/Certificates/CompleteSpeed.lean#L15) | — | — |
| 4, implication | [`Certificates.theorem4`](statements/Certificates/Theorem4.lean#L33) | Free | — |
| 4, enclosure | [`Compiled.speed_bound`](statements/Compiled/Full.lean#L24) | — | Free |
| 5 | [`Certificates.theorem5_two`](statements/Certificates/Theorem5.lean#L21) | — | — |
| 5 | [`Certificates.theorem5_three`](statements/Certificates/Theorem5.lean#L31) | — | — |
| 5 | [`Certificates.force_tests`](statements/Certificates/Theorem5.lean#L14) | — | — |
| 6, all bands | [`Certificates.Horizon.full_traces`](statements/Certificates/Horizon.lean#L40) | — | — |
| 6, implication | [`Certificates.Horizon.window`](statements/Certificates/Horizon.lean#L77) | Free, Main | — |
| 6, enclosure | [`Compiled.by_tracks`](statements/Compiled/Reduced.lean#L24) | — | Free, Main |
| 7, slope | [`Apophis.Atlas.has_right_derivative`](statements/Apophis/MassDerivative.lean#L63) | — | — |
| 7, floors | [`Certificates.two_samples`](statements/Certificates/SampledBounds.lean#L14) | — | — |
| 7, floors | [`Certificates.three_samples`](statements/Certificates/SampledBounds.lean#L20) | — | — |
| 15, example | [`Certificates.beyond_chords`](statements/Certificates/SampledExample.lean#L11) | — | — |
| 15, deficits | [`Certificates.needed_two_deficit`](statements/Certificates/SampledBounds.lean#L28) | — | — |
| 15, deficits | [`Certificates.needed_three_deficit`](statements/Certificates/SampledBounds.lean#L47) | — | — |
| 15, slope | [`Certificates.derivative_changes`](statements/Certificates/RightChange.lean#L13) | — | — |
| 15, slope | [`Certificates.competitive_rise`](statements/Certificates/RightChange.lean#L24) | — | — |
| 15, curvature | [`Certificates.paper_deficit`](statements/Certificates/Tradeoff.lean#L25) | — | — |
| 15, curvature | [`Certificates.competitive_deficit`](statements/Certificates/Tradeoff.lean#L43) | — | — |
| 16, implication | [`Certificates.article_of_four`](statements/Certificates/Synthesis.lean#L11) | Free, Overlay, Main, Extra | — |
| 16, deadlines | [`Compiled.deadline_bound`](statements/Compiled/Full.lean#L30) | — | Free, Overlay |
| 16, joint result | [`Compiled.all_claims_reduced`](statements/Compiled/Reduced.lean#L27) | — | Free, Overlay, Main, Extra |

Free checks the C22 rate bounds, Overlay checks the deadline conditions, Main checks the principal fixed-time models, and Extra checks the secondary models. [Full](reports/JoinFull.log) contains the free-time and deadline results. [Reduced](reports/JoinReduced.log) uses the kernel proof of all interpolation bands. Section 14 and Section 15 have their own proof roots.

The [core report](reports/summary.json) retains the identifiers of the original numerical replay. Run `python3 tools/check_formal.py --archives /path/to/downloads` from the repository root to verify the two ZIP digests and compare every excerpt with its archived original. The check does not invoke Lean.
