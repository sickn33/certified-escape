# An additional comparison on the same inward region

The incoming contact set uses the comparison of GUARD.md and **two** independent instances of COMPACT.md. Both instances use exactly the same domain, clipping rule, powers and slope margin. Their coefficient tables are k3.json and sharper.json. Each table specifies a separate upper bound for the squared radial speed. There is no assumption of uniform pointwise dominance between them. The admissible side must satisfy every bound.

## How to verify

1. Run guardproof.py after building shape. This checks both centered coefficient conversions and calls the rational polynomial checker for each original table. For the second table the powered test closes in 4,029 nodes, the high-mass test in 49. The transcript is results/h1.proof. The 112 integers stored for a table represent tensor Bernstein ordinates divided by \(10^{12}\).
2. On boxes wholly inside the incoming region, dual.cpp may use either inequality to exclude a contact or to certify an implication via a nonnegative multiplier. It evaluates the two functions separately. The centered expression in the second test has denominator \(4096\cdot10^{12}\). The integer numerators are represented exactly and the division is enclosed. On a box straddling a radial cutoff or the turn, omit this use of the two inequalities. Inward crossing of the inner cutoff drops both constraints in the direction where the allowed energy increases. The contact argument is the one in COMPACT.md for each incident formula.
3. For the change in nominal mass, both instances have their own factor \(S_2\) in the powered margin. Apply the mass translation proof pointwise to each. Neither the price for a single contact nor the certified gain is multiplied by the number of comparisons.

## Discovery

The exploratory search used the same parent network and neural objective as the single-table control. The added restriction comes from a polynomial optimization, independently of training. The command for the preliminary table was

    python opt2.py 6 3 3 55 0.000011 G1.json

Rounding the last proposal at the above scale gave results/g/G1.json.last.exact. The exact test left a box open at depth 45. An open box does not establish a counterexample. That proposal is excluded from all proofs. A separate local search over active faces and linearized cuts produced the candidate sharper.json with

    python close.py results/g/G1.json.last.exact candidate.json 0.000008 18
    python guardineq.py candidate.json

Only the table recovered independently from the compiled formula and proved with guardineq.py is used. Numerical optimizers need not return identical integers across environments. The paired searches identify the effect of this intervention for the recorded runs. They do not measure an average over seeds.
