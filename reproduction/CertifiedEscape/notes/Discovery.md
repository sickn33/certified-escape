# Repeating discovery separately from certification

Run the following examples only in disposable working copies. The archived proofs refer to the specific byte strings in the evidence directory. Reusing an identifier for fresh output does not transfer a bound to a new network. The original search ran on Colab with a Tesla T4. The Python, compiler and core package records are under `evidence/replay/results/`. In addition to the CPU requirements, GPU discovery used CUDA PyTorch, CuPy for the trajectory kernels and Clarabel 0.11.1 for the later quadratic subproblems. Numeric optimizer and GPU versions can change the active constraints, path, stopping time and coefficients. There is no bitwise retraining claim.

## From the grid to the raw networks

1. In a working copy of `evidence/plain8` use `python retrain.py` to inspect or rerun the order of the width-eight branches. It creates a new directory and uses the grid and the local seed specified there. R0 has a zero readout, including the bias. Feasibility at a positive margin is a distinct step. Parentage can skip an earlier proposal if that proposal failed.
2. Extract `evidence/plain12/width12.zip` and read its README. The larger model embeds the smaller one with four inactive features. Discovery may initialize hidden directions without changing the function. The exposed descent scripts distinguish the child experiments. Dense scans and the counterexample files guide subsequent updates. The file `certified.csv` names the approved raw graphs from this sequence.
3. For each raw network, the maximum over thrust direction is analytic and throttle is tested at both endpoints. A sampled negative training maximum does not certify the graph. Every accepted certificate uses a separate interval test. Strict-sign feasibility of the initial grid does not certify the stronger margin.

## One composite run, from its recorded parent

Each outer certificate contains the exact premise used by the deduction, together with a nested hash. The parent network, counterexample inputs and search code needed for the designated child are in the premise's discovery archive. For example, from the extracted package root, choose a fresh external working directory and execute

```sh
mkdir ../discovery-c18
unzip -q evidence/strict/clearance-c18.zip -d ../discovery-c18
cd ../discovery-c18/clearance-c18
unzip -q premise.zip
find . -name discovery.py -print
```

Change into the directory that contains both `discovery.py` and `discovery.zip`. Copy those two files into another empty directory, extract `discovery.zip` there and run `python discovery.py` there. For C18 the script selects the verified C15 parent and runs `descent.py c15 c18 .0010` with the branch-specific source, then `dense.py c18`. The parameter is a requested change in the energy epigraph. It is not a promised speed gain. Inspect `down.log` and the new network. Use the same procedure with the matching discovery script for a later candidate. Training logs, parent choices, shape tables and MPFR input weights serve different purposes.

The search uses moving contact maxima and constraints at the six physical or compactified faces. It also exposes low-altitude and low-excess-mass regions. It may add a nonnegative implication multiplier and extra safety allowances to keep discovery inside the verified comparison. The proof uses the actual analytic guard, including the domain on which it is valid. In each relevant premise the mathematical derivations and coefficient verification are in the accompanying Markdown files. The secondary inward functions are fixed analytic restrictions, separate from the learned two-hidden-layer correction.

The C17 trial uses a larger fixed pool for the extended inlet. It reserves 39,936 face positions from a draw of 159,744 and another 3,072 from the regular draw. The total is 7,168 positions on each of the six faces. Its runtime check allows 384 additional positions beyond the assembled batch. The archive checker pins the sampler, trainer and size check for this branch.

For example, the C18 linearization uses 3,072 face samples in the call with 12,288 rows and all 30,720 leading face samples of a second draw of 122,880 rows. Exactly 5,632 fresh points per face are thus reserved. The code checks that four times this combined reservation covers the assembled training set, including the fixed and mined data and a safety allowance. The draw with 12,288 rows also reserves 3,072 positions for the low-mass region, half of them in the designated perigee cell. This describes the training set before selection of active inequalities for the local subproblem. Auxiliary optimizer cuts need not follow this distribution. Feasible-first applies at the checkpoint boundary. Internal trial weights can violate the inequalities and do not enter the certified curve.

For a new candidate repeat all sign, initial, terminal, linkage and coverage checks on the actual new coefficients. The packaged audit scripts deliberately compare against old hashes and counts. They should reject a substituted candidate even if its numerical forecast is better.

## Interpreting raw and guarded runs

For B10 the two discovery files reside in `evidence/rawtrial`. The dry section improves on B08, while the maximum over all masses increases. Both evaluations are retained in `results/curve.csv`. For C18 the final dense scan includes positive values of the unconstrained residual at incoming states. Such a value is a reason to run the implication check. The proof must exclude contact there by an analytic restriction, or certify the differential inequality directly. A positive unguarded value alone cannot decide the guarded test.

Two rejected searches illustrate the distinction. C19 and C20 each give a point where the analytic restrictions leave the raw formula active and the interval lower endpoint of the residual is greater than −0.001. See `evidence/rejected` and the unrounded interval reports in each results directory. A loss of the specified margin does not imply a positive residual.

C23 included both C19 and C20 points in the replay buffer on the T4. Its readout returned the C18 coefficients, byte for byte. `evidence/duplicates/c23` has the search inputs and the returned files. The package checks that the two cuts match the archived counterexamples and the returned network matches the verified parent. No new bound or tree count is assigned to this row. The original C18 proof is the applicable certificate.

## Lower paths and deadlines

* In a working copy of `evidence/witness` the optional T4 exploration `python shoot.py ../plain8/a30` reads a saved active scan. The selected values are recorded in `shoot_seed.txt` and the run log. From this seed `python flight.py` solves the shooting equations and writes a new 4,096-piece knot table. `python verify.py` in that folder is the local lower-path checker. The package-level witness stage performs additional consistency tests.
* For terminal-mass families, `python paths.py` in `evidence/frontier` generates three knot tables with `shoot.py`. `family.py` and `power.py` establish continuous coverage between the selected masses. The linear program in `patch.py` only proposes an angular correction. The proof reevaluates that numerical choice over all arguments. See the accompanying theorem for the roles of the parameters.
* In the Linux working copy of `evidence/four/path`, build `c++ -std=c++17 -O3 -fPIC -shared fly.cpp -o fly.so`. The exploratory run `python discover.py` writes trial data. Save it as `results/trials.jsonl` for `python refine.py 5 8 10 12`. For a shorter reconstruction use the archived trial data directly. The resulting knots require a new rational proof. Last digits in shooting can differ while the same speed floor survives.
* In `evidence/four` use `python retrain.py` to inspect lineage and `python retrain.py --help` to list the GPU stages. Select a single stage with `--gpu` and a fresh destination with `--out`. Each rerun starts from the archived parent. The inlet constants, affine exclusion, shift and four clock-specific proofs are described in that folder's README.

The final position and velocity in the launch construction follow from a scalar switching argument in `evidence/mission/PROJECTION.md`. The knot tables prove strict inverse-thrust slack on the reference paths. They are not sampled unit-throttle steering histories. The analytic switch construction replaces the reference steering while preserving the required boundary values. A finite slew or dwell-time constraint would change that argument.

## Additional continuous comparisons

* In `evidence/cascade`, the discovery inputs include a common reference path. Run `python launch.py 7` for the initial curves and `python carry.py` for the staged comparison energies. The first command generates `openings.json.gz`. The second generates both weak and strict tables. The verification stage `cascade` uses independently supplied coefficients, checks seven breakpoint ranges and exercises 55 altered data sets.
* In `evidence/window`, `THEOREM.md` describes the clock-specific search. The hyperparameter scan and the selected correction polynomials are separate from the MPFR and Arb tests. Reproducing discovery can yield different coefficients on a different linear solver.

## Checking the recorded parent of a GPU run

The package check walks each discovery archive in the C series. It compares the bytes of its unique input network with the digest of an earlier certified parent, checks the grid and the stored counterexample inputs, parses the launch arguments and matches them with the child tag. It also checks the common batch sampler, the reserved face draws and a T4 entry in the training transcript. These are provenance checks on the supplied data. They cannot authenticate the original machine or guarantee that another optimizer execution returns the same readout. The proof uses the output coefficients directly.


## How C22 was selected

C22 starts from the exact C18 network and carries the B04, B06 and C19 point files. The T4 log records seed 31922. The search used 540 outer iterations of a local quadratic program with moving maximizers, with at most seven linearizations per iteration. Its epigraph samples the dry shell and a second slice at excess mass 0.000249. The named step argument is `.00145`. The input file `c22.py` and log `results/c22.train` are in the C22 premise, with the former inside `discovery.zip`. Use the same extraction procedure as for C18 and substitute `c22` for `c18` in the directory and archive names. The launcher retains the parent tag `c18`.

The raw graph at the incoming probe has a positive powered residual above 0.66. The analytic restriction is essential there. The high-precision interval estimate for the correction at \((x,z,s)=(1,8/25,13/40)\) falls below −0.0681. The entry argument needs this lower bound only at its specified starts. Both corresponding slabs are checked separately in `amplitude.py`. The global range used for C22 is \((-0.0691,0.05)\).
