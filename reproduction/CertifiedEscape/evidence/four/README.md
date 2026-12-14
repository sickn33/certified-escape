# Four states with a clock for the last outward leg

This directory contains separate networks for dimensionless durations 0.05, 0.08, 0.10 and 0.12. The duration is measured from the last zero of radial velocity. Earlier flight time is unrestricted. Longer flights before that zero, including further revolutions or earlier dives, are included by the entry bounds. The autonomous result is needed only for a coarse energy estimate, and for this step the sign-only grid R0 suffices.

## Reading the evidence

1. NORMALIZATION.md derives the exact mass rescaling. SUPPORT.md gives the initial angular momentum estimate. HISTORY.md sharpens it. The bounds rely on the two-body vehicle and admissibility assumptions in the manuscript.
2. CONE.md derives radial confinement, the coordinate box and the powered and coasting tests. The last clock coordinate runs to one at exit. The state transformation in the proof is distinct from the subdivision map used by the verifier.
3. AFFINE.md derives a lower bound for the whole affine comparison class using only necessary conditions at two corners. The result is a statement about reporting a ceiling with these inlet tests. It cannot certify attainable velocities. The four lower trajectory proofs are in path/.
4. The rigorous tests use C++17 with MPFR, rational polynomial signs in Python and an additional interval terminal test with Arb. The complex-step comparison in audit4.py is a diagnostic of derivatives, separate from the proof. Negative tests include changed data and deliberate exhaustion of the subdivision budget.
5. The families in families.json run from a zero readout through one affine control to the neural candidates. Each row of results/cases.csv links to exact coefficients by SHA-256. The text files with suffix .roots record all 64 starting boxes, the inputs and the program hashes. The .json files give the aggregate results. A recorded pass never authorizes skipping a live box in a direct replay.

## Replay

From a clean copy of this directory run

    python retrain.py
    python cases.py --level all --jobs 8 --csv new.csv
    cmp new.csv results/cases.csv

Use one worker if necessary. The default horizon list follows families.json. The option --horizons 12 selects just the longest duration. Level ledger validates the records, lower flights, inlet and terminal tests, affine exclusion, derivatives and negative controls. It relies on archived results for HJB subdivision. Level final also recomputes the last listed network of each family. Level all recomputes every network. The script creates and removes an isolated directory for each horizon and writes its exact value there. The copy of horizon in this directory is the default for individual low-level experiments only.

## Discovery

The exact weights are the input to verification. For discovery, retrain.py checks the lineage across the initial random features with zero output, constrained optimization, rescaled readouts and horizon transfers. Its default mode does not require PyTorch. The files in origin/ contain earlier discovery inputs, including the intermediates preceding the timed families. The .train files capture the compute device, seed and input identity. The learning paths in learn.py and correct.py use PyTorch and SciPy linear programming. Run an individual discovery step, for example

    python retrain.py --gpu f124 --out new-f124

This requires a CUDA device, an empty destination and the archived parent. The command creates a proposed network only. No claim of identical solver pivots, identical GPU reductions or a proof for newly trained weights is made. The proof of the archived result uses none of the optimizer code.


## Successive inlet estimates

An upper bound on the state at radial rest is part of the proof. Tightening it can substantially reduce the reported ceiling at fixed network size. The original cases use the 256 planes of sections.py. The added families have their own input manifests and use exactly the same four-dimensional contact verifier. The G and R runs add 44 or 168 analytic rows according to improved/INLET.md. The P runs add a direction-dependent estimate in localized/DESIGN.md. The independent program check_local.py tests every polynomial row in two bases. Both adjacent tests cover each slab junction. At the endpoint of the final slab the data used to exclude the affine family never change.

The graphs preserve a strict margin before the clock shift. For rows with additional columns, CLEARANCE.md proves the smaller ceiling after this shift. The initial-value problem for the comparison curves in improved/limit/LIMIT.md is separate from the feasible flight. Those curves bound the best *reported ceiling* for the particular input data. They are regenerated for the smaller P inlet. The two sets of trace ceilings and the corresponding input data must stay paired.

## Discovery of the inlet and probe data

Run untrusted numerical work in fresh copies. From a copy of the four/ directory, use the four files path/results/arcNN.json as initial guesses. The program localized/reference_gpu.py uses CuPy on a CUDA device. To regenerate its proposals, put localized/ and improved/ on the Python module search path in that order. Run localized/select.py on the resulting proposed.json. The 96 rows per duration in acceptedNN.json are then checked with the physical constants and rational sign tests. Independent of these steps, the supplied tables can be verified without a GPU.

For timed probes, run either improved/limit/prepare.py or localized/limit/prepare.py from a fresh four/ copy. Run the corresponding explore.py in a new directory with seeds.txt and a CUDA device, followed by design.py in the same directory. The two 96-piece paths for each duration have distinct rate allowances. In a verification run, cases.py selects the associated inlet, copies the shared trace.py and alternate.py, and checks all joins, signs, domain constraints and mutations. To reproduce a neural proposal on the tighter data, run retrain.py with --gpu p12 --out new-p12 or change the identifier to the desired stage. Only a fresh proof can validate any modified input.
