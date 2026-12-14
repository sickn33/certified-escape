# A verified neural barrier beyond a mass-interpolation limit for low-thrust escape

This is a research manuscript and its numerical evidence for Case 319. Read **[paper.pdf](paper.pdf)** first. All speeds reported as bounds are one-sided. The lower speed comes from a constructive flight. A higher number in a table of *trace floors* instead measures a limitation of a particular type of proof. The model fixes the dynamics, the comparator and the exit rule. The results are conditional on that model.

## Main results

For the autonomous benchmark the certificate C22, together with the mass shift and angular correction in Section 7, establishes

\[
 1729.775385 < S \le 1729.860\quad\mathrm{m/s}.
\]

The outward-rounded width is 0.084615 m/s. The fixed-grid ceiling is 1735.461 m/s. The residual margin of at least 0.001 applies to the unshifted C22 graph with ceiling 1730.109 m/s. The translated graph has its own strict-sign proof. The unguarded B08 network added to the grid gives 1733.796 m/s on the original terminal section. The sharp result uses the neural correction, analytic restrictions on incoming motion and certified postprocessing together.

| Contact tests for C22 | Nodes |
|---|---:|
| Unshifted graph | 8,180,524 |
| Increased mass argument, 249 ppm | 183,758 |
| Local angular correction at the increased mass | 1,072 |
| Combined | 8,365,354 |

Initial, terminal and analytic checks are separate. At the same sign requirement, any qualifying graph affine on three mass intervals with fixed breakpoints and a constant tail has a full dry trace above 1729.888986 m/s, regardless of spatial resolution. At the 0.001 margin the corresponding floor exceeds 1730.122527 m/s. The statement concerns the specified class of graphs and reporting rule.

For each deadline of at least 300 days the total-flight bounds have width at most 0.371340 m/s. For a clock limited to the last outward leg the uniform width is 0.410 m/s on the full nondimensional interval from 0.05 to 0.12. At the four individual clock horizons the largest width is 0.056452 m/s.

## Start here

| Question | File |
|---|---|
| Which HJB sweeps were computed a second time? | [results/reruns.csv](results/reruns.csv) |
| Which checkpoints passed, failed or reused weights? | [results/curve.csv](results/curve.csv) |
| Can I cross-check the main HJB tests with different arithmetic? | [Second interval implementation](evidence/alternate/README.md) |
| What did the four independent clocks prove? | [results/timed.csv](results/timed.csv) and [evidence/four/README.md](evidence/four/README.md) |
| What is the limit over whole-mission deadlines? | [results/bands.json](results/bands.json) and [evidence/frontier/THEOREM.md](evidence/frontier/THEOREM.md) |
| What did the mass translation cost? | [results/offset.json](results/offset.json) and [evidence/masslift/THEOREM.md](evidence/masslift/THEOREM.md) |
| What changes if the mass breakpoint moves? | [results/hinges.csv](results/hinges.csv) and [evidence/hinge/THEOREM.md](evidence/hinge/THEOREM.md) |
| What if two mass intervals are allowed? | [Two-layer theorem](evidence/layers/THEOREM.md) and [exact calculation](evidence/layers/results/pair.log) |
| What if three mass intervals are allowed? | [Three-layer theorem](evidence/cascade/THEOREM.md), [first proof](evidence/cascade/results/flow.log) and [second proof](evidence/cascade/results/other-flow.log) |
| What holds between the four clock horizons? | [Clock continuation](evidence/window/THEOREM.md) and [28 intervals](results/continuum.csv) |
| Can mass be reduced with prescribed endpoint velocities? | [Fixed-time construction](evidence/mission/PROJECTION.md) |
| Which files support each argument? | [Proof guide](notes/Proof-guide.md) |
| How can I repeat a search? | [Discovery notes](notes/Discovery.md) |
| Where did the benchmark come from? | [Attribution](notes/Attribution.md) |

## Reproduce the proofs

Check the archive against the adjacent SHA-256 file, extract it, and change into the extracted `CertifiedEscape` directory. Keep a clean copy. Use a standard Linux x86-64 environment, Python 3.12 or 3.13, a C++17 compiler reachable as `c++`, MPFR and GMP development headers, a POSIX shell and a writable temporary directory. The nested replays use `shasum` for their own manifests. On Debian or Ubuntu the development packages are `g++ libmpfr-dev libgmp-dev libdigest-sha-perl`. On macOS the build scripts also recognize Homebrew under `/opt/homebrew`. Use an ordinary Python interpreter with assertions enabled. Both a temporary environment and all working storage can live on an external volume.

```sh
sha256sum -c SHA256SUMS
python3 -m venv ../escape-venv
. ../escape-venv/bin/activate
python -m pip install -r requirements.txt
python verify.py --check-files
python verify.py --level ledger --jobs 8
python verify.py --level final --jobs 8
```

On macOS the checksum command is `shasum -a 256 -c SHA256SUMS`. Choose the number of workers to suit available CPU cores. Default parallelism is one. Verification uses isolated temporary directories and needs neither network access nor a GPU once dependencies are installed. Set `TMPDIR` to a writable directory on a volume which permits program execution. Do not mix outputs from different extracts.

| Command | Scope |
|---|---|
| `python verify.py --check-files` | Checks file hashes, links to network and grid coefficients, numerical table regeneration and the recorded repetitions. No new HJB proof. |
| `python reruns.py` | Reconciles the saved second executions with the source, coefficient and count records. |
| `python audit_pdf.py` | Uses Poppler's `pdftotext -layout` to check the printed intervals, all three numerical tables and 12 deliberate changes to reported values. |
| `python verify.py --level ledger` | Also checks recorded runs, analytic reductions, terminal arithmetic, exact polynomial work, velocity-coordinate spot checks and negative controls. Reuses stored differential counts for the large sweeps. |
| `python parallel_ledger.py --jobs 8` | Same ledger checks with concurrency between stages. Each worker uses a temporary directory. |
| `python verify.py --level final --jobs 8` | Recomputes the main constructive, obstruction and HJB results from coefficients, including the zero readout, the principal comparisons and the best cases by clock. |
| `python verify.py --level all --jobs 8` | Additionally recomputes the remaining accepted differential sweeps, including the alternate restricted graph and auxiliary clocks. |

For a supplementary replay of the most important differential tests, use `python evidence/alternate/baselines.py --jobs 8`, `python evidence/alternate/alternate.py --jobs 8` and `python evidence/alternate/clocks.py --jobs 8`. These use separate elementary operations, integer bounds on a table of activations, and the same contact formulas. The file-check and ledger commands reconcile the three saved transcripts with their actual inputs. The separate commands above perform a new sweep. See [the numerical assumptions and scope](evidence/alternate/README.md).

Some trees are much larger than their neighbors. With a thread-safe MPFR build, `python evidence/replay/parallel_trees.py evidence/strict/clearance-c21.zip 7` is an alternative full replay of one composite graph using seven CPU threads. It compares all 1,440 root counts and exclusion counts with the archived proof. The standard dispatcher keeps the serial C++ traversal per row. See `notes/Proof-guide.md` for the scope of each check.

The full sweep is a many-hour CPU job. The supplied record of second executions combines runs performed in separate directories. To repeat the arithmetic from scratch use the final or all level. For a smaller check, run e.g. `python verify.py --level all --only strict --tags c22 --jobs 8` for the unshifted C22 proof, or `python verify.py --level all --only masslift frontier --jobs 8` for the deductions given the primary evidence. `python verify.py --help` lists all stages. Subset commands alone do not re-establish omissions. Require exit status zero and the corresponding completion marker. Stop on a compiler error, assertion, timeout, unresolved box or incomplete root list. An error in a replay is never a certificate.

The principal outcomes are regenerated by `tables.py` and `curve.py`. In a separate working copy, `python charts.py` regenerates the graphics with Matplotlib. Run `python rebuild_paper.py --offline --identical` with Tectonic 0.17.0 and the same cached TeX resources to check byte identity in a fresh directory. On an empty cache omit `--offline` to allow Tectonic to acquire resources. The build fixes UTC and uses SOURCE_DATE_EPOCH=1797120000. Engine, font and bundle versions can affect byte identity. Available Poppler and qpdf tools additionally check the page count, extracted text and PDF structure. Verification compares scientific quantities separately.

## Interpreting the evidence

Read the label of each upper bound. The original grid has strict sign. Accepted unshifted learned certificates use a normalized residual margin of at least \(10^{-3}\). Displacing the surface or translating mass uses some of that margin. Those derived bounds require a new strict-sign argument. Counts for disjoint alternative deductions are kept separate. The 4D runs use a clock on the **last outward leg**. Only the flight family and the exit mass argument address total mission deadlines.

The search software is supplied to explain discovery. The proof consumes the resulting coefficients, exact model input and independent checks. No correctness property of a trained optimizer, a shooting search or a GPU kernel is needed. The numerical checker, its arithmetic libraries, the stated equations and the analytical arguments remain part of the trust base. This is a computer-assisted mathematical proof, without a proof-assistant kernel or a flight validation claim.
