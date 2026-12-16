# CertifiedEscape in Lean 4

**Niccolò Lucioli · 16 December 2026 · Software supplement 1.1.0**

[Supplement DOI](https://doi.org/10.5281/zenodo.25301474) · [Preprint v1.1.0 and sources](https://github.com/sickn33/certified-escape/releases/tag/v1.1.0) · [Preprint version history](https://doi.org/10.5281/zenodo.25190585)

This software accompanies *AI-Assisted Discovery of a Mass-Interpolation Limit for Certified Low-Thrust Escape*. Theorem 7 extends the trace bounds of Theorem 5 to short right secants. An explicit smooth example shows why the new assumptions allow more profiles. These limits concern a class of upper certificates in the planar two-body problem. They do not measure an improvement in the speed of a particular flight.

## Open the results

Download both ZIP files and their matching `.zip.sha256` files from this release. The main ZIP contains the project, proof sources, interval certificates and reports. The small companion ZIP holds separate proofs using compiled evaluation. Extract them side by side. Open `CertifiedEscape-Lean/Reports/Esito.html` for the 83 numerical cases and `Reports/Secanti.html` for the secant illustration. Both work offline. The project guides and notebooks are in Italian. The English instructions below apply to these exact archives.

## Check the records without compiling

Run from the download directory with Python 3.11 or later and Poppler's `pdftotext` in PATH. Use a fresh directory. On Linux, `sha256sum -c` can replace `shasum -a 256 -c`.

```sh
shasum -a 256 -c CertifiedEscape-Lean.zip.sha256
shasum -a 256 -c CertifiedEscape-Lean-Compilatore.zip.sha256
python3 -m zipfile -e CertifiedEscape-Lean.zip .
python3 -m zipfile -e CertifiedEscape-Lean-Compilatore.zip .
cd CertifiedEscape-Lean
python3 -B scripts/verify_bundle.py
python3 -B scripts/audit_all.py
python3 -B ../CertifiedEscape-Lean-Compilatore/verify_compiled.py --project . --recorded
```

Look for `BUNDLE_INTEGRITY_PASS`, `AUDIT_PASS` and `RECORDED_PASS`. These operations check files, reports, dependencies and the recorded calculations. They perform no new kernel build. The audit intentionally reads the embedded [scientific version 1.0.0](https://doi.org/10.5281/zenodo.25190586), the fixed numerical baseline. It verifies those original tables and inputs. Sections 14–16 and the new Theorem 7 belong to the revised manuscript. The matching Lean declarations are included here.

## Trace each claim

| Paper | Source inside CertifiedEscape-Lean | Main declaration or object |
| --- | --- | --- |
| Graph and dynamics | `Apophis/Charts.lean`, `Apophis/Flight.lean`, `Apophis/LocalTests.lean` | `Atlas`, `Covers`, `Atlas.LocalPower` |
| Theorem 2 | `Certificates/Theorem2.lean` | `theorem2` |
| Theorem 4 | `Certificates/Theorem4.lean`, `Certificates/CompleteSpeed.lean` | `theorem4`, `prescribed_time`, `free_time` |
| Theorem 5 | `Certificates/Theorem5.lean` | `theorem5_two`, `theorem5_three`, `force_tests` |
| Theorem 6 | `Certificates/Theorem6.lean`, `Certificates/Horizon.lean` | `ClockBounds.PaperWindow`, `Horizon.full_traces`, `Horizon.window` |
| Theorem 7 | `Apophis/RightSamples.lean`, `Apophis/SampledLayers.lean`, `Certificates/SampledBounds.lean` | `two_samples`, `three_samples` |
| Section 15 | `Certificates/SampledExample.lean`, `Certificates/SampledBounds.lean` | `beyond_chords`, `needed_two_deficit`, `needed_three_deficit` |
| Slope and curvature | `Certificates/RightChange.lean`, `Certificates/Tradeoff.lean` | `derivative_changes`, `competitive_rise`, `paper_deficit`, `competitive_deficit` |
| Section 16 | `Certificates/Synthesis.lean`, `Certificates/TrackReduction.lean` | `article_of_four`, `FourChecks` |

The core proofs of Theorems 2, 5 and 7, the 526,144 finite test rows and the lower flight bound use only Lean's standard axioms. The graph assumptions remain explicit. The compiler-dependent results are isolated in the other archive. In `Compiled/Full.lean`, `speed_bound` needs Free (C22). In `Compiled/Reduced.lean`, `by_tracks` needs Free and Main. The joint result `all_claims_reduced` also needs Overlay and Extra. The older five-check route is retained for comparison. The reduced proof uses the kernel verification of the 28 duration bands. The extension, example and shape results are separate declarations from this joint result.

## Build from source

Use the pinned Lean and Mathlib 4.36.0. Start in `CertifiedEscape-Lean`. A sufficiently large Linux machine is recommended. The first inventory command below does not invoke Lean. The final command runs the build and can require substantial CPU time, memory and disk space. The regular Lake target alone does not build every generated proof.

```sh
python3 -B scripts/rebuild.py --target Certificates.SampledBounds --target Certificates.SampledExample
lake exe cache get
lake build
lake env python3 -B scripts/rebuild.py --compile --jobs 2 \
  --target Certificates.Theorem2 --target Certificates.Theorem5 \
  --target Certificates.SampledBounds --target Certificates.SampledExample \
  --target Certificates.Tradeoff --target Certificates.RightChange \
  --target Certificates.Synthesis
```

Require `REBUILD_PASS`. For compiled decisions, set BASE to the absolute directory reported as `NEW_BUILD` above, then run the following command from the same directory. The reduced route requires trust in the Lean compiler and runtime. It can take many hours.

```sh
lake env python3 -B ../CertifiedEscape-Lean-Compilatore/verify_compiled.py \
  --project . --only all --reduced --core-build "$BASE" --work ../compiled-replay
```

For Colab, use either provided notebook. Upload the matching archives and checksum files under their original names. The default cells examine the records. The optional calculations are separate. Consult the project README for restarting partial runs. The numerical replay of the original C++, MPFR and Arb calculations is a separate workflow described in the scientific release.

## Provenance and rights

The public archives omit two workstation-specific launchers. Portable setup instructions, license notices, archive checksums and the corresponding notebook and manifest references have been updated. The mathematical sources, generated proof data, compiler evaluation records and 38 original reports are unchanged. The project was developed with AI assistance under the author's direction. Technical evidence supports the mathematical and computational claims, independently of research attribution.

Copyright © 2026 Niccolò Lucioli. Original code is provided under MIT, text and data under CC BY 4.0. The embedded scientific archive retains its original notices, including SIL OFL 1.1 for the Barlow fonts. See LICENSE and LICENSES.md inside the archives.
