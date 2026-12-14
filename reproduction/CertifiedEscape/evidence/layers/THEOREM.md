# Two arbitrary mass interfaces

This calculation strengthens the mass-interpolation obstruction. It uses no neural weights, spatial discretization of the competing graph or terminal optimality assumption. Only the test functions used in the proof have a finite parameter mesh. The two breakpoints in the graph being tested can be arbitrary real numbers.

## Result

Use the constants and planar exit rule of Section 2. At positive speed let \(F(x,z,n)\) be a continuous graph, piecewise smooth with extensions on a finite closed cover. The one-sided inward releases allowed in Section 2 are also permitted. Require coverage from the launch state, including all reachable positive-speed states. At positive \(Y=F+2/x\) require powered residual \(r_1\le-\sigma\) for every incident contact formula, including limits on the higher-mass side of each interface and of dry mass. The two tests below use respectively \(\sigma=0\) and \(\sigma=10^{-3}\).

Let \(0<a<d\) be arbitrary fixed excess masses. At the outgoing states assume

\[
 F_n(1+)\ \ge\ \frac{F(1+h)-F(1)}h,\qquad h=\min(a,0.10).
\]

When \(a<0.10\), also assume

\[
 F_n((1+a)+)\ \ge\ \frac{F(1+k)-F(1+a)}{k-a},\qquad k=\min(d,0.23).
\]

If \(a<0.10\) and \(d<0.23\), require \(F_n((1+d)+)\ge0\) at all directions. As in the single-interface result the derivatives apply to the incident formulas chosen from the designated mass side. Equivalently, one can take the directional derivative of the restricted graph and its upper-side mass derivative on the common refinement. Suppressed arguments are the same \(x,z\). In particular all these hypotheses hold for a graph affine on each mass interval \([1,1+a]\) and \([1+a,1+d]\) followed by a constant tail. Spatial coefficients are unrestricted. Mass concavity on the indicated outgoing layers suffices as well.

The full outward dry trace \(1000\sqrt{(\mu/R)\max_{0\le z\le1} F(1,z,1)}\) then satisfies

| Powered margin | Proven lower bound on the reported trace (m/s) |
|---|---:|
| 0 | greater than 1729.972568 |
| 0.001 | greater than 1730.217597 |

The values are not exit speeds of physical spacecraft. The property is specific to the stated reporting rule. A different inference at the terminal set might elude it. The analytic comparisons in a competing method are allowed so long as the resulting graph still has the stated derivative properties. In particular a minimum with another mass-dependent function need not preserve them.

## 1. Common geometric comparison

Along the outgoing segment of `improved.json` from knot 2842 through 4096 write \(p=\dot x>0\), \(w>0\), \(V=p^2+w^2\), \(z=p/\sqrt V\), and \(d\ell=\sqrt V\,dt\). All tests use the same path in \(x,z\). For any positive scale \(r\) on this path the auxiliary polar velocities are \(\sqrt r(p,w)\). The corresponding energy is \(E=rV-2/x\) and the physical time element along that scaled path would be \(dt/\sqrt r\). Resolve the acceleration into components along \((p,w)/\sqrt V\) and \((w,-p)/\sqrt V\). The parallel and perpendicular components needed for this energy and geometry are \(A/(x^2\sqrt V),B/(x^2\sqrt V)\), with

\[
 \begin{split}
 A&=x^2\left(\tfrac12\dot r V+r(p\dot p+w\dot w)\right)+p,\\
 B&=r[x^2(w\dot p-p\dot w)-xwV]+w .
 \end{split}
\]

At a fixed mass \(n\), suppose at equality \(F=E\) the upper-side derivative is at least \(q\le0\). Choose \(0\le\eta\le\sigma\). If

\[
 \left(\frac{A}{x^2\sqrt V}-\frac{bq}{2c\sqrt{rV}}-\frac\eta2\right)^2+
 \frac{B^2}{x^4V}<\frac{b^2}{n^2},                                      \tag{1}
\]
then \(dF/d\ell>dE/d\ell\) at equality. To see it, project the powered inequality on the strictly interior acceleration appearing in (1). Its perpendicular component gives the required direction equation. The support function strictly exceeds the projection since its parallel coefficient is 2. The remaining terms are \(b(F_n-q)/(c\sqrt{rV})+\sigma-\eta\ge0\). This is the comparison in Section 3 with a uniform rate allowance. Initial ordering is preserved. At a seam use a subsequence on one of the finitely many eligible incident formulas and its one-sided first-order expansion. During an inward release of an initial auxiliary arc the permitted energy increases.

There is also a variable-mass version. In arclength choose \(n'=-b/(c\sqrt{rV})\). The mass derivative then cancels. Equation (1) with \(q=0\) suffices. The acceleration may be strictly interior while the mass decreases at the full rate. This device tests a powered inequality. It does not assert that a physical control uses that combination.

## 2. Which comparisons are needed?

In each of the five consecutive stages with endpoints 2842, 2950, 3120, 3380, 3700 and 4096, use the following functions of reference time. Arguments denoting masses below are **excesses** above one.

* \(D\) is the dry test. \(M(u)\) is a family for the intermediate mass \(0\le u\le0.10\). They continue between stages.
* \(H(v)\) is a comparison at a possible beginning of the constant tail, \(0\le v\le0.23\). It may restart in each stage. The powered disk test uses \(q=0\), justified only at an actual tail with nonnegative higher-side mass derivative.
* \(C_{10},C_{23}\) give lower tests for the two fixed caps. They may also restart. At any prefix endpoint of the stage, prescribe terminal mass respectively 1.10 or 1.23 and run the variable-mass test backwards for its mass schedule only. The entire stage has \(\sqrt r>0.85\). The file supplies a rational upper mass \(m_*\) above the cap by at least \(b\,\Delta t/(0.85\,c_l)\), where \(c_l=62.58262<c\). Verify (1) with \(n=m_*,q=0,\eta=0\). Thus each prefix is valid regardless of any mass derivative sign at the cap.

The comparisons use a scalar \(q_0\le0\) for the dry arc and one \(q_i\le0\) on each intermediate parameter interval. On a given time piece the numbers are constant. The following inequalities are checked including endpoints:

\[
 \begin{array}{ll}
 M(u)\ge D+q_0 u,\qquad C_{10}\ge D+0.10 q_0,\\
 H(v)\ge M(u)+q_i(v-u)\qquad (v\ge u),\\
 C_{23}\ge M(u)+q_i(0.23-u).
 \end{array}                                                           \tag{2}
\]

First establish the cap comparisons and, where needed, the tail comparison at \(v=d\). At intermediate equality for \(u=a<0.10\), (2) and the second derivative hypothesis give \(F_n\ge q_i\). Equation (1) propagates the intermediate bound. Finally the first line of (2) gives \(F_n(1+)\ge q_0\) at dry equality, using \(C_{10}\) when \(a\ge0.10\). Propagate the dry bound to \(x=1\). There is no division by a vanishing interval width in the checker.

## 3. Covering the continuous interface positions

On each of the 1,254 time pieces \(r\) is cubic Hermite in reference time. At each time, \(r\) is affine between its tabulated nodes for \(M\) (step \(1/200\)) and \(H\) (step \(1/100\)). There are 48 functions per piece, comprising one dry row, 21 intermediate nodes, 24 tail nodes and two caps. This choice also makes the auxiliary energies affine in the parameter on each strip.

For (2) all mass inequalities reduce to vertices of rectangles cut by \(v\ge u\), including the diagonal intersections. The two meshes are aligned and every tail knot up to \(0.10\) is also an intermediate knot. Test both neighboring charges at an intermediate vertex. For (1), fix a strip of width \(\delta\) and one time. The perpendicular component is affine. The parallel component is positive and convex since \(-q_i/\sqrt r\) is convex and the remaining terms are affine. The norm is thus bounded by the interpolation of the endpoint norms. At endpoints enforce the stronger radius \((1-\delta^2/4)b/n_j\). With \(n=(1-s)n_0+sn_1\),

\[
 n\big[(1-s)/n_0+s/n_1\big]=1+\frac{s(1-s)\delta^2}{n_0n_1}\le1+\delta^2/4 .
\]

This proves (1) throughout the strip. At shared endpoints the more negative incident charge makes the parallel component larger, sufficient for both sides. Positivity follows by \(A>0.005x^2\) and \(V<16\). The exact verifiers use rational lower bounds for \(\sqrt r,\sqrt V\) in the upper parallel force. The weak calculation uses \(\eta=0\). For the strict calculation the tested allowances are strictly below 0.001. The cap tests always use zero.

## 4. Initial curves and two independent calculations

The circular launch lemma of `hinge/THEOREM.md` reaches \(x_a=0.99999999\), zero radial speed, any transverse speed between 0.502 and 0.6 and any normalized mass in \([1,1.28]\). The checker bounds the constants in that construction. Every incoming comparison starts there. The weak and strict intermediate families each have five samples in mass, the five tail families each have seven, and the ten fixed-cap starts each have one. Interpolation is at equally spaced parameter nodes including endpoints. Every curve has 768 time intervals. In normalized time \(\tau\in[0,1]\), interpolate duration \(T\), radius \(X\) with its first two normalized derivatives, and \(U=T w\) with its first normalized derivative. Use quintic and cubic Hermite interpolation in time. The initial radius and radial speed and the final radius are prescribed exactly. Final scaled velocities are defined by the exact target \(p,w\) times the interpolant \(K\) of the sample products \(T_j\rho_j\). Thus the direction is the required one throughout the mass interval. At every join verify \(K^2\ge r T^2\) after restriction to each strip.

For each family write \(P=X'\), \(L=X^2T^2\), \(D_r=X^2X''-XU^2+T^2\), \(D_t=X(XU)'\), using normalized time. The acceleration is \((D_r,D_t)/L\). The tail uses a fixed mass \(m=1+v\). The other initializations use the variable-mass comparison with upper envelope \(m+bT(1-\tau)/c_l\), where \(m=1+u\) or the fixed cap's \(m_*\). For the strict intermediate initialization only, subtract a parallel vector of length below \(0.001/2\) before checking the physical disk. The first implementation proves an upper speed bound and the sign of \(D_rP+D_tU\). The other uses \(1/z\ge2z_0/(z_0^2+z^2)\) for \(z=\sqrt{P^2+U^2}>0\) with a positive rational \(z_0\). Every command, radius, sign and domain check is a polynomial sign test over a closed square. The starting masses are below 1.28. For each fixed cap, any smaller launch mass needed for a prefix only enlarges the available disk.

`joins.py` and `layers.py` use weighted Bernstein products. `other.py` reconstructs the paths from their endpoint conditions in a power basis, checks polynomial signs after a rational change of basis and tests the outgoing force in radial and transverse coordinates. Both use integer or rational FLINT arithmetic. On the common path there are 60,192 differential node tests for each margin. The initial tensor check covers 13,056 time pieces across 17 families. The 7,005,696 positive command coefficients in the first implementation include both margins and the shared initializations once. Counts in the second representation need not match. Both return the same lower integer in nanometres per second for each margin.

## Replay

Run the following from the extracted evidence directory for this result, with assertions enabled.

    python joins.py all 4
    python layers.py all
    python other.py init 4
    python other.py all
    python negative.py

The initial arcs and auxiliary rows are inputs, not an instruction to solve a new shooting problem. `setup_design.py` and `design.py` record how these inputs were proposed, including the safety factors used for inverse trajectories. In an isolated copy run them in that order. The exploratory grid is used only to propose the curves. The finite sign and vertex checks explicitly cover the continuum.
