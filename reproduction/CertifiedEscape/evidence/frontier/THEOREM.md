# A uniform guarantee as a function of the launch deadline

This is a consequence of a strict autonomous graph and its verified mass transport. It uses no assumption that the last outward leg is prescribed. Time here is measured from the initial circular orbit. The four clock experiments elsewhere in the package constrain only the last outward leg.

## Statement

Let \(S_D\) be the supremum of the unrounded speed in m/s over admissible flights lasting at most \(D\) days. Write
\[
 m(D)=\max\!\left(0,\frac{1200-0.001888\,(86400 D)/41.0898635}{2028}\right),\qquad m_*=4451/10^6 .
\]
For \(D\ge300\) we have \(0\le m(D)<m_*\). Each row in the parent directory's results/bands.json specifies \(A=\mathrm{intercept\_mm\_s}/1000\) and \(K=\mathrm{loss\_m\_s}\). With \(m=m(D)\),
\[
  1729.774-991m+650m^2 < S_D \le A-Km.
\]
At and beyond full burn the sharper single witness in the manuscript also applies. The thickness \(A-1729.774+(991-K)m-650m^2\) is increasing on the closed interval, as checked in bounds.py. The last entry in each record rounds its maximum up to a nanometre per second. This compares a lower *value* with an upper *value*. No slope in this formula is claimed to be the derivative of the unknown value function.

The same statement holds if the only new requirement is \(n_f\ge1+m\) instead of a time constraint. Indeed, the time bound implies the mass bound by the maximum burn rate. The upper proof uses only the mass bound. For every \(m\in[0,m_*]\) the lower proof uses \(n_f=1+m\) at full power for the exact duration
\[
 B(m)=\frac{(1200-2028m)41.0898635}{0.001888\,86400}
\]
in days. This is feasible at the deadline because \(B(m(D))\le D\).

## The upper inequality

Take the archived primary neural comparison indicated by the tag. Its translated mass is \(\nu=n+\epsilon\), with \(\epsilon=\mathrm{transport\_ppm}/10^6\) for the corresponding transport proof in masslift/. For \(n_f\ge1+m\), multiply the physical mass and throttle on the entire flight by \((1+m)/n_f\). This preserves the acceleration and exit time and keeps the mass at least \(1+m\). Use the normalized initial test, which covers all such initial masses. We need the trace at \(x=1,\ \nu=1+m+\epsilon\).

In this application replace the small clipped correction of masslift/ by a separate local correction. Neither correction is added to the other. The uncorrected translated graph already obeys the sign test. The additional function, subtracted from the energy, is
\[
 Q(x,z,\nu)=q(x,z)f(d),\qquad
 d=(\nu-1)/h_g,\qquad
 f(d)=
 \begin{cases}
 1+8d & 0\le d\le 3/50,\\
 (37/11)(1/2-d)& 3/50\le d\le1/2,\\
 0&d\ge1/2.
 \end{cases}
\]
Here \(h_g\) is the binary64 grid span. The tabulated integers in the file ending in .patch, divided by \(10^6\), are nodal data on grid rows 12 through 18 and columns 11 through 18 inclusive, with zero-based indices. Use bilinear interpolation and zero extension within the state domain. The first row and both side columns vanish. The last row is the outer grid edge. Thus \(Q\) is continuous and vanishes on all interior support boundaries. The support is strictly outward, separated from the incoming surfaces and the initial state. At the mass seam the two values are both \(37/25\).

The MPFR program contact.cpp checks both one-sided formulas over 42 cells and two mass intervals for the complete corrected graph. The powered denominator is replaced by \(\nu-250/10^6\), which majorizes the thrust contribution for each allowed \(\epsilon\). This argument concerns the positive steering norm only. The mass rate and the mass derivative are retained exactly. The program tests positivity of squared speed and strict negativity of both rates. Outside this support and on its zero side the original mass transport suffices. The shape and incoming contact checks are unchanged.

The section always has \(d<3/50\). The ten outward angular cells and \(m\in[0,m_*]\) are checked as continuous closed rectangles in envelope.cpp. It tests strict negativity of
\[
 (W_R-Q)(1,z,1+m+\epsilon)-
   \frac{R}{10^6\mu}(A-Km)^2 .
\]
The right speed stays positive. Interval partial derivatives and a mean-value bound, with sign-monotone dimensions evaluated at the maximizing endpoint, give the subdivision test. The independent boxes.py code reconstructs the quadratic grid using Lagrange values at the exact exit, differentiates the network and works with integer intervals at 108 fractional bits. Both programs must cover the entire rectangle. The sample-based linear programs in patch.py play no role in acceptance. They can be rerun with the tag and arguments 0.046 0.002 in a directory with a writable tmp subdirectory. The method is a classical local estimate applied to the neural graph.

## A continuum of feasible motions

Set \(\lambda=m/m_*\) in this paragraph only. Use three seed tables from family.json, corresponding to \(\lambda=0,1/2,1\). These data specify a polynomial family. They are never used as evidence for values between the three seeds. In each table construct the 2,048 quintic radius and cubic transverse-speed Hermite polynomials as in the main flight proof, with its own dimensionless duration \(T_j\) and step \(T_j/2048\). On the unit time of each piece interpolate the **functions** \(x,w\) and the duration \(T\) quadratically in \(\lambda\) through those three values. Thus \(x,w\) and the first normalized radial derivative agree exactly across all time seams. Actual radial speed follows by dividing the normalized derivative by the common parameter-dependent step \(h=T/2048\).

On piece \(i\) with local time \(v\in[0,1]\), use primes for derivatives in \(v\). Put
\[
 M=1.0000001+m+b(2048-i-v)h/62.58262,\quad
 G=x^2x''-(xw^2-1)h^2,\quad J=h\,x(xw)'.
\]
The true mass at full throttle is bounded above by \(M\). Strict feasibility of the inverse thrust on each piece follows from
\[
  b^2 x^4 h^4-M^2(G^2+J^2)>0.
\]
This polynomial has bidegree at most \((28,24)\). The tensor Bernstein proof checks all \(2048\cdot29\cdot25=1,484,800\) ordinates directly. Positive lower radial clearance and positive transverse speed are checked on every piece. Except on the last piece, the radius is strictly below one. On the final piece a positive derivative and the exact endpoint give strict pre-exit clearance. The exit inequality follows by squaring the positive lower polynomial and clearing \(h^2\). The parameter-dependent launch speed at \(x_a=0.99999999\) lies in \((0.53,0.54)\). All durations lie in \((1,1.17)\).

The circular wait, half-cosine spiral, speed ramp and exact switch-time argument in mission/THEOREM.md apply for each parameter. In its waiting-time test replace \(n_i-1\) by \(n_i-1-m_*\) and the final duration by \(1.17\). In the ramp use the mass cap \(1+m_*+2.67b/62.58262\). The initial mass and spiral bound are unchanged. Strict inequalities on each smooth piece therefore give an exact finite-switch flight for every parameter, with the same radius and seam velocities. No continuous dependence of the switch schedule on the deadline is required.

The two polynomial checkers construct the proof differently. family.py uses integer-weighted tensor Bernstein coefficients, with time stride 32 and explicit degree checks at each operation. power.py constructs Hermite coefficients from Taylor data, checks every endpoint condition, clears the step rather than the whole duration and uses stride 37 in a rational power basis. It applies the Bernstein transformation by two integer matrices. Both use FLINT multiplication. The shared input and common arithmetic dependency are disclosed so the checks should not be read as two independent implementations of big-integer arithmetic. Run paths.py only to regenerate a numerical proposal. The proof consumes the saved decimal strings as exact rationals. The negative tests perturb masses, endpoints, accelerations, interpolation tables and terminal thresholds.
