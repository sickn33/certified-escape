# AI-Assisted Discovery of a Mass-Interpolation Limit for Certified Low-Thrust Escape

**Niccolò Lucioli** · [ORCID](https://orcid.org/0009-0002-6012-442X) · Preprint and reproduction materials · v1.1.0 · 16 December 2026

[Read the paper](paper.pdf) · [Lean sources and dependencies](formal/INDEX.md) · [Download the Lean supplement](https://doi.org/10.5281/zenodo.25301474) · [Check claims against the evidence](notes/Evidence.md) · [Research process and attribution](notes/Research-record.md) · [Checkpoint data](reproduction/CertifiedEscape/results/curve.csv)

How much faster could a low-thrust spacecraft escape if it used a different steering law? In the planar two-body benchmark Case 319, the feasible flight and the upper certificate leave at most **0.084615 m/s** of possible improvement. The supremum of hyperbolic excess speed satisfies **1729.775385 < S ≤ 1729.860 m/s**.

Theorem 5 limits how tightly a family of certificates can bound that speed. It allows arbitrary spatial resolution but fixes three affine intervals in physical mass followed by a constant tail. Under the theorem's coverage, regularity and contact conditions, the full dry exit trace has the following lower bounds.

| Comparison | Lower bound on the certificate trace | Certified hybrid ceiling |
|---|---:|---:|
| Powered residual at most −0.001 | > 1730.122527 m/s | 1730.109 m/s before corrections |
| Nonpositive powered residual | > 1729.888986 m/s | 1729.860 m/s with a separate strict-sign proof |

The trace maximizes over exit directions that can include unreachable states. Only the flight gives a constructive lower bound on physical performance. The hybrid combines a fixed grid, a neural correction and analytic restrictions on inward motion. A mass translation and an angular correction give the second ceiling. [Figure 1](figures/separation.pdf) shows the two comparisons separately from the physical interval.

## What changed in version 1.1.0

**Theorem 7 extends Theorem 5.** The same floors apply when a mass profile passes one-sided secant tests on the active intervals. It may be curved, fall below an endpoint chord and decrease just beyond the last interface. Section 14 gives the precise quantifiers and stopping rule. Section 15 constructs a smooth example and gives a necessary local slope deficit for any profile that attains or improves on the corresponding floor under the remaining assumptions. The comparison still uses fixed breakpoints. The physical speed interval and the three original numerical tables are unchanged.

**Section 16 reports verification in Lean 4.** Theorems 2, 5 and 7, all 526,144 finite test rows and the lower flight bound use only standard Lean axioms. The upper speed enclosure uses one compiled decision. Theorem 6 uses two in total, including the same one. All 28 interpolation bands have kernel proofs. The joint numerical result uses four distinct compiled decisions. [Read the exact statements and axiom lists](formal/INDEX.md) or [reproduce the checks](formal/README.md).

The [version history](https://doi.org/10.5281/zenodo.25190585) preserves the [original preprint](https://doi.org/10.5281/zenodo.25190586). The Lean supplement contains the full build inputs, including the original scientific archive used for the numerical audit. In this repository, `formal/statements/` is a selection of unmodified files for reading. For a build use the two ZIP files from the supplement. [Main notebook](formal/Verifica-Colab.ipynb) · [Compiler notebook](formal/Verifica-Compilatore-Colab.ipynb).

## Attribution

Lucioli attributes the original mathematical and software development to Astra 6.3 (OpenAI) under his direction. OpenAI Codex assisted with the subsequent formalization, mathematical extension and manuscript revision. The [research record](notes/Research-record.md) explains what the archived calculations can establish about this account. The separate 217-parameter network supplies part of the mathematical certificate. Section 13 discusses prior work, arithmetic assumptions and limitations.

## Check the release

From the extracted repository root, use Python 3.10 or later with the standard library.

```sh
python3 -B tools/check_release.py
```

Require `FORMAL_RECORDS_PASS` and `RELEASE_CHECK_PASS`. The first checks the statement map and archived dependencies. For comparison with the complete Lean packages, download both ZIP files and run `python3 -B tools/check_formal.py --archives /path/to/downloads`. Neither command compiles Lean. The release checker reads the [manifest](MANIFEST.json), checks listed file hashes against [SHA256SUMS.txt](SHA256SUMS.txt) and compares the reported bounds and clock data with the archived records. To check hashes alone, run `shasum -a 256 -c SHA256SUMS.txt`. A digest identifies file contents. Authenticating a release requires a trusted copy of its digest.

## Rebuild the current preprint

[paper.tex](paper.tex) includes the [sections](source/), [constants](values.tex) and [tables](results/). Both figures are bundled. This edition uses the OmniPDF scientific preprint template ([MIT license](tools/OmniPDF-LICENSE.txt)) and Tectonic 0.17.0. It keeps Latin Modern in one A4 column and uses 10.95 pt type for the technical sections. Sections 14–16 and the revised abstract document the extension and the formal checks. The portable rebuild uses Tectonic directly in a fresh directory, with UTC and `SOURCE_DATE_EPOCH=1797379200`.

```sh
python3 tools/rebuild.py --output ../rebuilt.pdf
python3 tools/rebuild.py --offline --identical
```

The first command requires an unused destination. Tectonic may download its TeX bundle on the first run. Byte identity requires the same engine, fonts and bundle. If installed, Poppler and qpdf add page, text and structural checks.

To regenerate figures in a **working copy**, run `python3 tools/make_figure.py` for the first plot with Matplotlib 3.11.2 and the bundled Barlow fonts. Run `python3 tools/outline_mass.py` for the second using Poppler's `pdftocairo` and librsvg's `rsvg-convert` with PDF 1.5 support. The [original plot source](reproduction/CertifiedEscape/charts.py) remains in the research snapshot. Replacing figure files may change their byte hashes.

## Inspect or reproduce the research

The root [paper.pdf](paper.pdf) is the publication version. [reproduction/CertifiedEscape](reproduction/CertifiedEscape/) preserves the historical research package byte for byte, including its earlier anonymous manuscript and figure files. Its own manifest, scripts and PDF checks refer to that snapshot. The [recorded verification](reproduction/record/CertifiedEscape-check.txt) and [environment](reproduction/record/environment.json) also refer to the historical package. The [manifest](MANIFEST.json) compares publication sources with the snapshot.

- Read the [proof guide](reproduction/CertifiedEscape/notes/Proof-guide.md) for proof dependencies and negative controls. The [discovery notes](reproduction/CertifiedEscape/notes/Discovery.md) describe GPU training separately. Verification uses saved coefficients and needs no GPU.
- For a new CPU replay, use a separate working copy of [the snapshot](reproduction/CertifiedEscape/README.md). Follow its build instructions from inside `reproduction/CertifiedEscape`. The recorded environment uses Linux x86-64, Python 3.13, C++17, GMP and MPFR with [pinned Python dependencies](reproduction/CertifiedEscape/requirements.txt). The full differential checks can take many hours. The [second arithmetic implementation](reproduction/CertifiedEscape/evidence/alternate/README.md) shares some mathematical and program logic with the primary implementation.
- The [portable historical checker](reproduction/record/CertifiedEscape-check.zip) expects the original archive. To use it, run the commands below from the repository root. Reconstruction was checked with CPython 3.12.13 and zlib 1.2.12. Other versions may produce different compressed bytes. The extracted snapshot supports direct replay without this reconstruction.

```sh
python3 tools/restore_snapshot.py ../CertifiedEscape.zip
python3 -B -S reproduction/record/CertifiedEscape-check.zip ../CertifiedEscape.zip
```

Require the historical SHA-256 match before using the checker and `RECORD_PASS` at completion. This record check includes selected numerical checks. It does not repeat the large differential sweeps. The preprint and accompanying analytic arguments remain part of the proof.

## Citation and licenses

Niccolò Lucioli (2026). *AI-Assisted Discovery of a Mass-Interpolation Limit for Certified Low-Thrust Escape*. Preprint, [version 1.1.0](https://github.com/sickn33/certified-escape/releases/tag/v1.1.0). Cite the [software supplement](https://doi.org/10.5281/zenodo.25301474) as well when using the formalization. See [CITATION.cff](CITATION.cff) and [Zenodo metadata](.zenodo.json). The [earlier benchmark](https://doi.org/10.5281/zenodo.24650146) has its own citation.

The manuscript, data, figures and certificates use [CC BY 4.0](LICENSE-CONTENT.md). The code uses the [MIT License](LICENSE). The Barlow fonts retain the [SIL Open Font License 1.1](tools/fonts/Barlow.txt).
