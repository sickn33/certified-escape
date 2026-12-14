# Proof guide for a skeptical reader

All file paths in this guide are relative to the extracted package. The recommended entry point is `verify.py`. It checks hashes and the links between reported numbers and their actual inputs before calling a stage. Replay commands use the archived **coefficients**. Provenance of a coefficient is immaterial to whether a differential inequality holds.

## Scope of the comparisons

* The value of the control problem is the supremum of nonnegative two-body excess speeds at an outward crossing. The initial mass for the lower flight is 3,228 kg. The upper calculation allows a larger family of initial masses to justify a fixed exit section. See Section 2 and `evidence/mission/PROJECTION.md`.
* A reported trace maximizes over an entire terminal section of a graph. That maximum can occur at points that no flight reaches. Trace obstructions constrain this reporting rule. No artificial curve in a trace obstruction supplies a physical lower bound.
* The published benchmark, the supplied grid and the initial strict network are distinct references. The grid alone has a sign proof, while a point fails the desired margin. Training first recovers the margin, at a cost in speed. The unguarded comparison uses the full set of possible graph contacts. The C series additionally proves a necessary inequality for inward motion. Comparison on the reduced set, a distinct terminal section and postprocessing all matter.
* For the original grid and the raw network stages, consult the full-section ceilings in `results/case319-curve.csv`. The strict C comparison uses the dry section with a narrow radial shell, then a certified deduction at the exact exit. For each accepted network the hash is the identity of the parsed weight file, including its serialization. Never transfer an earlier verification to different weights.
* A proof at margin 0.001 implies a strict-sign proof. The converse fails even at the zero readout. In particular the best translated ceiling is not the output of a new 0.001-margin test. Add the primary differential count only to the correction tests actually used for that deduction.

## Reading the numbers

The paper uses metres per second. Integers marked `mm_s`, `um_s` or `nm_s` are in millimetres, micrometres or nanometres per second. A differential count includes both internal and leaf nodes. A root is the original closed box. Two shared faces may both be visited. The complementary tests for initial data, shape, algebraic signs and terminal maxima have their own counts. They are never counted as differential boxes. Duplicated neural coefficients in the round curve represent the same proof. A failed trial has no new certified value. The running best survives rejection.

The physical lower log in `results/flight.json` reports a floor in nanometres per second. The paper subtracts the more conservative 1,729,775,385 micrometres per second from an upward rounded upper endpoint. The width is an outer bound on the loss from the best verified flight. It need not be the actual loss of that flight. Do not compare a dry normalized bound on a graph with a different graph's maximum over all masses and infer a gain in representation.

## Dependency map

| Obligation | Evidence or script | Independent check |
|---|---|---|
| Physical lower, free time | `evidence/witness/verify.py` | Inverse dynamics, exact Hermite coefficients, altered knots and terminal data. The C archives contain a second lower implementation. |
| Full-power realization and time lower | `evidence/mission/THEOREM.md` and `PROJECTION.md` | `full_power.py`, `mass_window.py`, `integer_mass.py` and altered samples. The scalar existence argument still requires reading the proof. |
| Fixed and arbitrary mass breakpoint | `evidence/masswall/MASS.md` and `evidence/hinge/THEOREM.md` | Two rational curve calculations and a cover of the breakpoint parameter. `robust.py` checks the stability constants. |
| Two arbitrary mass interfaces | `evidence/layers/THEOREM.md` | Tensor Bernstein and power-basis proofs for 17 initial families, two force representations and a complete vertex calculation. Both zero and positive margins. |
| Three arbitrary mass interfaces | `evidence/cascade/THEOREM.md` | 42 initial families, 80 rows per piece, 202,880 propagated force tests per margin, two arithmetic routes and 55 mutations. |
| Corrections with limited curvature | `evidence/secant/THEOREM.md` | Substitution and the independent cell calculation, then two forms of the acceleration test. `amplitude.py` checks the stated budget on neural examples. |
| Necessity of restricting incoming contacts | `evidence/entry/THEOREM.md` | Distinct start states and two implementations. The states are deliberately artificial. |
| Cost of a uniform margin | `evidence/ratecost/TRACE.md` | Exact positivity using a reciprocal-speed minorant and a separate cleared-radical calculation. |
| Grid, 8 by 8 and 12 by 12 without inward restriction | `evidence/plain8` and `evidence/plain12` | Row-wise MPFR and terminal checks. Rejected proposals are retained with their controls. |
| B10 and rejected guarded runs | `evidence/rawtrial` and `evidence/rejected` | MPFR replay of the unguarded graph and reproduction of active point counterexamples to the strict margin. |
| C certificates | `evidence/strict/clearance-cNN.zip` | Outer manifest, nested `premise.zip`, fresh compilation, guard comparisons, MPFR checks and terminal arithmetic. |
| Constant-tail control | `evidence/plateau/README.md` | Both mass faces at the breakpoint, including the face after freezing the neural input. |
| Affine comparison | `evidence/affine/PROOF.md` | Explicit point inequalities with two independent arithmetic paths. |
| Alternative local correction | `evidence/localgain/THEOREM.md` | Incident angular faces at fixed mass sections and independent fixed-point terminal replay. |
| Mass translation | `evidence/masslift/THEOREM.md` | Sufficiency of the stored margin or a box-wise payment for the increased force. The face correction is retested with the physical denominator. |
| Whole-flight deadlines | `evidence/frontier/THEOREM.md` | One continuous range of masses. Bernstein and ordinary-power constructions certify the interpolated lower trajectories. The trace uses a separate correction from the single-mass proof. |
| Four-dimensional clocks | `evidence/four/README.md` | Four families, separate lower witnesses, exact inlet and domain bounds, MPFR HJB sweeps, independent terminal calculations and auxiliary trace floors. |
| Continuation in the clock limit | `evidence/window/THEOREM.md` | MPFR difference tests, an Arb squared inequality, 28 closed intervals and 29 mutations. |

## Positivity of the speed at a neural contact

For every accepted C network, `evidence/secant/positive.py` checks the grid before any restriction to incoming contacts. It writes \(2+x(W_{\mathrm{grid}}-3/40)\) in the Bernstein basis of degrees 3 and 2 at both mass endpoints. All 720 rectangles pass in rational arithmetic. The intervening mass layer is affine, the tail constant. The same lower bound applies at translated masses. Two deliberate endpoint corruptions fail. The separate Arb calculation in `amplitude.py` proves \(\Delta>-0.0691\) and a diameter below \(2/15\) on the compact cube. The symmetric interval \([-1/15,1/15]\) works for C09 and fails at a recorded point of C18. Even charging the full angular loss of 0.0045 everywhere leaves \(W+2/x>7/5000\) on the neural branch. This covers boxes eliminated from the neural derivative test by an incoming bound. It imposes no such speed floor on physical flights.

## Anatomy of an inward comparison

Open one outer C archive, then its premise, in an isolated directory. The supplied copy of `best.json` is fixed. The C++ layer verifies the minimum of the neural graph and the permitted incoming bounds. On a box where the incoming inequality strictly excludes contact with the raw graph, testing the raw drift is unnecessary. Otherwise the proof may use the implication on that box. The multiplier is fixed during enclosure. Boxes with corners outside the analytic domain cannot borrow an implication valid only inside.

The continuous incoming shape and its partials, the high-mass cap and the second polynomial surface have their own checks. Later archives use nested variations. Read the notes shipped with that specific premise. At a cutoff, the allowed energy changes in the favorable direction along inward motion. At zero speed the energy lies strictly below the bound. At each mass breakpoint the incident derivatives must be covered independently. The limiting mass face is part of the proof even though the spacecraft has finite initial mass.

The verifier uses the directed MPFR implementation in `mp.h`. The approximate screens and training activations have no proof role. The integer terminal check does not evaluate the whole HJB inequality a second way. Checking two executions of the same C++ code tests reproducibility but cannot rule out a common implementation error. The named independent implementations cover particular reductions only. The analytic first-contact, scaling, switching and nonattainment arguments must be checked as mathematics.

## Shared traversal of a large C tree

The optional driver `evidence/replay/parallel_trees.py` rewrites only the traversal envelope of `dual.cpp`. It retains the same interval evaluations, active-set tests, split coordinates, depth, derivatives, rejection conditions and outward arithmetic. A fresh copy of the archived program is still compiled for the point checks. The usual `verify.py` path uses the original row traversal. The additional regression test uses the first row of C21, checks the original program against three chunk sizes and rejects six changes to coverage, counts and inputs.

Each task starts with a single box and its original depth. The last-in, first-out stack is executed for up to 2,048 node visits. At that boundary **every** unvisited box becomes a new task with the same cell and mode. The code checks that the visited plus pending count equals one plus twice the number of splits. This identity is enforced within each task and cumulatively at each root. Workers write only to their own result slots, sharing the initial coefficients and the immutable neural weights. MPFR scratch space and the exclusion counter are thread-local. A failed test, budget overflow, missing result or non-thread-safe MPFR build terminates this mode.

At completion each of the 1,440 trees must have an empty frontier and match the original number of nodes and excluded boxes. A second check groups the trees by spatial cell and matches all 360 counts. The postprocessing script checks the hashes of the scheduler and generated source in a fresh directory, the wave totals, the root aggregates, every row count and the original cell counts. These are re-executions of the same differential tests with a different traversal. They do not constitute a second mathematical derivation of the HJB formula.

## Independent velocity-coordinate checks

The optional source-level diagnostic `evidence/replay/point_check.py` is run by the `strict` stage at every level. For each accepted C graph it takes one exact input per cell and mode, as well as an extra incoming state saved with that network. These are point tests. The full enclosure proof still uses MPFR on both children of every unresolved box.

Write \(p,w\) for the radial and nonnegative transverse components, \(v=\sqrt{p^2+w^2}\), \(z=p/v\). Set
\[
  G=p^2+w^2-2/x-W_R(x,p/v,n).
\]
The cross-check evaluates \(W_R\) directly in the tensor Lagrange basis. It computes first derivatives by arithmetic on Arb power series of order one with a 168-bit working precision, evaluating \(\tanh q=1-2/(1+\exp(2q))\). Both incident mass derivatives at the join and the compact endpoint at infinite mass are represented. For the latter, use \(\rho=1/n,\ \rho_n=-\rho^2\) and \(s=(1-\rho)/(1-19\rho/20)\). In velocity coordinates one obtains
\[
  G_p=2p-W_{R,z}w^2/v^3,\quad G_w=2w+W_{R,z}pw/v^3,\quad G_x=2/x^2-W_{R,x}.
\]
The independently evaluated coast rate is
\[
  [pG_x+(w^2/x-1/x^2)G_p-pwG_w/x]/v .
\]
For full thrust add \(b[\rho\sqrt{G_p^2+G_w^2}+W_{R,n}/c]/v\). The entire Arb ball must lie in the C++ interval emitted at the same input. A shifted interval in each of the four modes must fail. This comparison checks the *unrestricted* rate even at points eliminated by the incoming bound. A positive raw rate at an eliminated point can therefore pass this arithmetic comparison.

## Reading the repetition log

Each entry in `results/reruns.csv` is a second computation of a differential sweep. The count includes internal nodes and terminal leaves, excluding separate algebraic tests. Restricting the mass tail in the plateau experiment changes the mathematical test, so its counts appear under a separate group. Identical readouts and point rejections have no new sweep. No total of work across models is a box count for the winning bound.

Run `python reruns.py` in the package root to reconcile the records. The command reconstructs the expected 18 radial sums from all 360 archived counts for each C graph and requires one new completed observation per row, together with the original coefficient and source hashes. A full numerical run with `verify.py --level all` repeats the checks instead of relying on the saved arithmetic. Multiple executions of the same interval kernel test reproducibility. Only the separately specified calculations use different formulas or number representations.


## Separate elementary arithmetic

The `evidence/alternate` directory contains three optional cross-checks of the main differential and trace calculations. The baseline check covers R0, A30 and B08 with unrestricted contacts. The autonomous check covers the C22 base graph, translation, angular correction and two terminal masses. The clock check covers the four P graphs, their inlet tests, terminal sections and shifts. All three use a second interval implementation with an integer-generated dyadic table of tanh bounds. The underlying contact formulas, the model and several analytical premises are shared. The corresponding records are not additional rows in `results/reruns.csv`. That file tracks the original MPFR sweeps only.

## Executing a sweep before the first run finishes

For costly cases the second CPU can start from the original coefficients while the first CPU still works. In these cases `evidence/strict/results/capture-*.json` contains all 1,440 counts and exclusions from the second calculation. The tag is the final component of the filename. The first command below reads the inputs and computes the differential sweep without consulting any reference counts. The second step requires a complete primary archive. It validates every input hash, regenerates the C++ driver, compares the full vector of counts, groups them by cell and row, then runs the point, trace, guard and mutation checks. The `CHECK_STORED_TRAVERSAL` line identifies this two-step method in the repeat log. A stored result alone cannot certify new coefficients.

For example, to run both steps for C22 on a machine with seven workers, set the shell variable `ROOT` to the absolute path of the extracted package. Work from an empty directory on a volume with execution permission.

```sh
unzip -q "$ROOT/evidence/strict/clearance-c22.zip"
unzip -q clearance-c22/premise.zip
cd case319-c22
python "$ROOT/evidence/replay/capture.py" produce c22 7 ../new-c22.json
cd ..
python "$ROOT/evidence/replay/capture.py" compare "$ROOT/evidence/strict/clearance-c22.zip" new-c22.json
```

Wall-clock times, thread counts and compiler descriptions in new JSON files can differ. The newly computed graph inputs, root keys, node counts and exclusion counts are compared with the archived values. The one-step `parallel_trees.py` command in the README performs both phases in one temporary directory. The regular `verify.py` path recomputes with the serial C++ traversal on each row.

For a direct run `evidence/replay/strict.py` requires all 360 cell counts to agree as well as the total. A different count ends the replay even when every box closes. There are five controls per C graph. One transfers two nodes between cells, preserving both the total and the parity of every cell. The others remove a cell, reverse the order, mark a failed box or change the required total. The ledger runs the controls against the saved records. Only the direct mode revisits the differential boxes.


## Additional strip in C17

Only C17 extends the second incoming comparison below \(9L/25\). Its cutoff is \(111L/400\). The extra strip \(4/5\le\sqrt{1-x/L}\le17/20\) uses a second Bernstein table of degree \((4,3,3)\), with a shared boundary and both one-sided derivative tests. The C17 premise contains the conversion, positivity tests and the exact table in EXTENSION.md, deepcompile.py, deepineq.py and adjusted-800000.json. This branch is separate from the comparison with fixed affine corrections and from the best certificate.
