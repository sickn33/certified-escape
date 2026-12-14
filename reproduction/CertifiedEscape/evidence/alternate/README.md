# Differential tests with a second implementation of interval arithmetic

The primary result in the article uses C++17 and MPFR. This optional calculation tests how much the result depends on the interval primitives in `mp.h`. It uses the same archived coefficients, graph formulas, differentiation code, comparison argument and subdivision rules. It implements elementary arithmetic, square root and the activation bounds separately. The executable for the sweep links neither MPFR nor a neural inference library. The separate regression suite uses Arb. Common errors in the mathematical model or the contact formulas could survive both runs.

Run from the root of a clean extracted package after `python verify.py --check-files`. The only Python dependency outside the standard library for this test is python-flint. Use a compiler with strict IEEE 754 binary64 evaluation. The program checks for round to nearest, gradual underflow and binary64 evaluation at its points of use. Keep the supplied build flags.

```sh
python evidence/alternate/alternate.py --smoke
python evidence/alternate/alternate.py --jobs 8
```

The first command ends with `SMOKE_ONLY` after the first 80 root boxes. The second requires `ALTERNATE_PASS c22 1440` followed by the differential counts and an exit cap in mm/s. Each execution builds its programs in a temporary directory, reconstructs the archived traversal by hash and then substitutes the second arithmetic. A mismatch, incomplete frontier, failed inequality or nonzero program exit stops the check. The original C22 proof supplies the analytic guard, geometry, launch and shape arguments. Consult `../masslift/THEOREM.md` for the postprocessing and `../../notes/Proof-guide.md` for the rest of the proof.

## Elementary intervals

The program encloses each rounded finite scalar result by taking a step to the neighboring representable value on the required side. A correctly rounded result at round to nearest lies within one such step of the real result. For products and quotients the four endpoints are combined by minimum and maximum. The denominator must be strictly positive. A point zero times any finite interval gives point zero. A square spanning zero has lower endpoint zero. The exceptional paths reject nonfinite endpoints. This arithmetic can produce wider intervals than directed rounding. A division uses the four endpoint quotients directly and can also give a narrower result than multiplication by a reciprocal interval.

For a positive square-root input write it exactly as `m` times an even power of two with \(1/2\le m<2\). The platform square root only seeds the search. The lower candidate must have an outward upper square at most \(m\), and the upper candidate must have an outward lower square at least \(m\). Otherwise the search steps outwards or fails. Multiplication by the final power of two is exact because a square root of a positive finite binary64 input is in the normal exponent range. Zero maps to zero.

## Enclosing tanh by rational inequalities

For \(j=0,\ldots,10240\), `anchors.py` encloses \(\tanh(j/512)\) between two binary64 numbers. Put \(v=j/256\le40\), \(N=160\), \(D=256^N N!\) and
\[
 U=D\sum_{k=0}^N \frac{v^k}{k!}.
\]
Integer Horner evaluation gives exactly \(U\). The first omitted term and the ratio bound \(40/(N+2)\) imply
\[
 U\le D e^v\le U+\frac{j^{N+1}(N+2)}{256(N+1)(N+2-40)} .
\]
Apply the increasing map \(u\mapsto(u-D)/(u+D)\) to the last two bounds. Integer cross-products with the exact rational values of both floating endpoints certify the enclosure. The C++ header uses hexadecimal floating literals. It is generated afresh.

For \(0\le x<20\) choose \(j=\lfloor512x\rfloor\) and \(r=x-j/512\). The reduction is exact. For \(j>0\) the two arguments of the subtraction differ by at most a factor of two. For \(j=0\) the subtrahend vanishes. For \(0\le r\le1/512\),
\[
 r-r^3/3\le\tanh r\le r-r^3/3+2r^5/15.
\]
Indeed \(0\le\tanh t\le t\). Integrate \(1-\tanh^2 t\) using this bound for the lower estimate. Then use \(\tanh^2 t\ge(t-t^3/3)^2\ge t^2-2t^4/3\) for the upper estimate. The addition formula \((a+b)/(1+ab)\) is increasing in each argument on the unit square. Both inputs to the last operation are nonnegative and at most one. For \(x\ge20\) monotonicity and the last anchor suffice. Odd symmetry handles negative arguments.

## What is compared

The worker count and compiler may change between runs. The checker uses exact rational arithmetic to test 4,049 pairs of input intervals, including sign changes, and 4,100 square-root inputs. A 200-bit Arb comparison exercises 46,968 activation inputs, including knot neighbors. Four deliberately invalid inputs cover negative square roots, division across zero, overflow and the wrong rounding mode. These controls check implementation behavior. The enclosure argument above applies between samples.

Each differential root must finish with an empty frontier and a full binary tree. The program reports the number of roots with a different visit count or a different number of exclusions in the fourth field after `ALTERNATE_DIFFERENTIAL`. A difference in partition size is possible with a different interval extension. The ordinary MPFR repeat separately requires exact count equality. The independent entry to this calculation is the coefficient file. No saved visit count is used to accept a leaf. The two corrected terminal sections must overlap the original enclosures and give the same one-sided ceilings in mm/s. The computed width is conditional on the flight and analytic premises of the paper.

## Exact check at the first mass breakpoint

The source for the angular test checks that one eighth of the encoded mass span covers \(1/80\). An early run of this optional variant completed all 1,440 primary trees but stopped at this input check. Padding the quotient \(1/80\) on both sides overestimates its upper endpoint by one floating step. The ordinary MPFR run rounds the quotient upwards directly.

Here the program checks the decoded grid span and its eighth against the exact binary64 bit patterns, then uses the identities
\[
 h=\frac{3602879701896397}{36028797018963968}>\frac1{10},
 \qquad h/8=\frac{3602879701896397}{288230376151711744}>\frac1{80}.
\]
Integer cross-products check both comparisons in Python before compilation. The generated C++ checker requires the two hexadecimal values to match at runtime. The same 360 angular roots and the same five face tests are required.

## Reference grid and unrestricted neural graphs

```sh
python evidence/alternate/baselines.py --jobs 8
```

This command rechecks the R0, A30 and B08 comparisons without the restriction on inward motion. R0 uses a zero readout with strict sign. A30 and B08 use the original contact set with a margin of 0.001. The checker verifies a single spatial cell per process. All 360 indices must occur exactly once for each case. Each one uses three roots for R0, whose coast tail duplicates the breakpoint, and four for each nonzero network. A separate terminal calculation bounds the two-dimensional section with 16,640 visits per graph and checks the initial margin. Its enclosure must overlap the MPFR interval and reproduce the printed ceiling. The completion line is `ALTERNATE_RAW_PASS 3 1080 3960`.

## Four last-leg clocks

```sh
python evidence/alternate/clocks.py --jobs 8
```

This separate command uses the same arithmetic and the original timed contact formulas. For each of P05, P08, P10 and P12 it regenerates the clock constants and all 256 inlet planes. It checks every inlet plane and repeats all 64 differential roots. The upper rate must be strictly below \(-0.001\). Positivity, clock monotonicity and the terminal section are required. The shift proof uses the newly enclosed rates and lower bounds. Both the strict and shifted ceilings must agree with the archived values to the reported millimetre per second. The program also repeats the Arb terminal tests and the three invalid shift tests per horizon. The two flight constructions and the history bounds on entry are premises checked by the main verification suite.

Run `python evidence/alternate/record.py` to check the saved logs, the precise source list for each calculation, the generated anchor table fingerprint and twenty-three deliberate log alterations. Run the three commands above without `--smoke` for fresh differential sweeps. The logs include the hashes of the transport archives sent to the CPU workers. The three accompanying `.sha256` files give the per-file hashes of the inputs in this distribution. Source lists use paths from the package root. The rigorous benchmark counts in the paper refer to the original MPFR run.

## Archived results

For R0, A30 and B08 the sweep visited 609,244, 3,966,940 and 10,170,332 nodes respectively. Each total and both endpoints of each terminal bracket match the MPFR run. For C22 the comparison recovered all 1,440 individual pairs of visit and exclusion counts. The new arithmetic gave 8,180,524 visits before translation and 183,758 for the translated mass. The angular check used 1,128 visits, 56 more than MPFR. The two terminal sections agreed at both endpoints to the nanometre per second. The four clock tests matched the individual HJB, inlet and terminal counts. Their upper rate enclosures differ slightly from the MPFR values. Each satisfied the same strict inequality.

The record checker tests these observed equalities only after the run. The sweep itself accepts each subdomain by interval inequalities and may make a different number of subdivisions on another platform. A second implementation of arithmetic provides partial redundancy. It cannot detect a mistake shared by the graph formulas or dynamical reduction.
