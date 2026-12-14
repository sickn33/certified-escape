# A local correction at moderate exit angles

The network and the comparisons on incoming motion remain fixed. Let \(W\)
be the graph already verified at strict margin \(10^{-3}\) and \(W_\kappa\)
its outward shift from the paper. Define
\[
  Q=\left[\min\{0.07(x-0.85),\ 0.038(z-0.25),\
   0.22(0.71-z),\ 1.0125-n,\ 0.0045\}\right]_+ .
\]
This choice comes from the separation of two maxima on the outward trace.
All five affine expressions and all tests below are independent of any
training-point density. The lower bound on mass is still 1.

## Comparison

The new graph \(W-Q\) agrees with \(W\) off the support of \(Q\).
In particular its initial data and its entire incoming part are unchanged.
The support of the correction lies in the angular half where \(W\) is the
sum of the original grid and the network. The grid parameter is
\(d=(n-1)/h_g\), where \(h_g\) is the exact binary64 value parsed from
0.1. On the support \(0\le d\le1/8\), strictly below the mass hinge.
The contact proof checks \(Y>0\) and both rates strictly below \(-0.001\)
for **each** potentially active affine expression in this range. On a
boundary where the unmodified graph is also active, its tests are already
known. The same first-contact lemma applies. Hence \(e\le W-Q\), with
the specified rate margin, and independently \(e\le W_\kappa\) with
strict sign. There is no need to prove a rate inequality for a sum of the
two corrections. We may take the smaller ceiling pointwise.

## Verification method

The program tent.cpp starts one tree per grid cell on the stated mass
range. It discards a box only if one face is strictly negative everywhere.
It omits face \(i\) only if its upper bound is negative or its lower bound
is strictly above an upper bound of a different face. This retains ties.
For each remaining face it evaluates the two rates of the corrected
member, with the three constant partial derivatives of the face subtracted
from those of \(W\). The natural interval enclosure and the centered
first-order enclosure are independently valid. Each use of a centered
enclosure recomputes the midpoint and bounds the three derivatives over
the entire box, using second derivatives of the network. Binary splits
cover the parent. Depth or node exhaustion means failure. The reported
node count includes boxes outside the support. Values use directed MPFR
rounding as in the main graph proof.

## Terminal tests

At \(x=1\) and \(0\le n-1\le0.005\) the correction is exactly \(0.0045\)
from knot 13 to the midpoint of knots 15 and 16 of the angular grid
(zero-based). The tests bound the terminal value by \(W-0.0045\) there
and by the original, or shifted, graph elsewhere. Each endpoint can be
covered from either side. At this artificial split the upper envelopes
can jump, so the two formulas are optimized on their respective closed
pieces, without differentiating across the split.

The C++ queue starts on 16 closed subintervals of each of the ten angular
cells. The midpoint cutoff aligns exactly with a subdivision edge. For
each of two angular linear forms, a mean-value test uses the sign of the
derivative or a centered value. Every queued item retains a valid upper
bound. The separate integer proof starts with four subintervals and uses
108 fractional bits, with a bound on the exponential series for tanh.
These terminal tests use exactly \(x=1\). This differs from the wider
terminal shell reported for the original strict and shifted graphs. When
quoting a performance difference we therefore distinguish the shell
computation and this additional result.

The resulting fixed wet section is used exactly as in mission/THEOREM.md.
The output stores the dry ceiling at each of the two margins, the wet
bracket in nanometres per second, the necessary time and the width of
the time interval. The test for one fewer mass part per million concerns
this particular upper estimator. It does not show existence of a flight
at that mass. Twelve negative tests include a changed force surface, an
inadmissible mass, insufficient residual propellant and malformed inputs.
