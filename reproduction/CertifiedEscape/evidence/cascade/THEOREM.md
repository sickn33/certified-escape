# Three affine mass intervals with arbitrary endpoints

## Statement

Let \(F\) have the coverage and contact properties of Section 3 of the article. Set the required powered margin to \(\sigma\in\{0,10^{-3}\}\), so every eligible incident formula satisfies \(r_1\le-\sigma\) at positive contact speed. Allow the inward releases of Section 2. Let \(0<a<d<e\) be three **fixed** but otherwise arbitrary real numbers. At every spatial point, suppose the graph is affine in excess mass on \([0,a],[a,d],[d,e]\), with a constant continuation. The spatial dependence is unrestricted within the stated piecewise regularity. Define the full outward dry trace by (in m/s)
\[
 \operatorname{Tr}(F)=1000\sqrt{(\mu/R)\max_{0\le z\le1} F(1,z,1)} .
\]

| Required margin | Proven lower bound on this trace |
|---|---:|
| \(0\) | \(>1729.888986\) |
| \(10^{-3}\) | \(>1730.122527\) |

No claim about the value of the physical supremum follows from a lower bound on this trace. The tests below can exploit a powered inequality at dry mass and a fictitious internal mass evolution. The floors apply to the stated reporting rule. Analytic comparisons that change the mass dependence of the final graph must be assessed after composition. Neither spatially moving breakpoints nor alternative terminal inferences are ruled out.

## Sufficient hypotheses

For fixed \(x,z\), write \(f(u)=F(x,z,1+u)\). Only these four derivative conditions are used, for all directions on the tested paths.

1. For \(h=\min(a,0.06)\), require \(f'(0+)\ge[f(h)-f(0)]/h\).
2. If \(a<0.06\), set \(k=\min(d,0.10)\) and require \(f'(a+)\ge[f(k)-f(a)]/(k-a)\).
3. If also \(d<0.10\), set \(l=\min(e,0.23)\) and require \(f'(d+)\ge[f(l)-f(d)]/(l-d)\).
4. If all three breakpoints precede their caps, require \(f'(e+)\ge0\).

These conditions allow concavity on the indicated intervals. They apply on the higher-mass side of each trace. In particular, for fixed affine layers, restrict each smooth spatial piece by interpolating its endpoint functions in mass. The upper-side derivative at a breakpoint equals the prescribed secant. If a direction is shared by several pieces, take an incident one along the relevant trace by a limiting sequence. At a cutoff use the smaller incoming graph on the entering side. In contrast with the two-interval result, the comparisons for the dry and interior rows here begin on the inward part of the path.

## Common path and force tests

Use reference knots \(1560,2040,2520,2842,3120,3380,3700,4096\) in `improved.json` as stage boundaries. The reference path is the same quintic radius and cubic transverse velocity interpolant as in `../layers/THEOREM.md`. On this path the radial velocity \(p\) can be negative, the transverse velocity \(w\) is strictly positive and \(1<V=p^2+w^2<16\). The identity \(z=p/\sqrt V\) still gives \(dx/d\ell=z\) for arclength \(\ell\). Every propagated row \(r>0\) denotes the comparison energy \(rV-2/x\). For clarity, write
\[
 A=x^2\left(\tfrac12\dot r V+r(p\dot p+w\dot w)\right)+p,\qquad
 B=r[x^2(w\dot p-p\dot w)-xwV]+w .
\]
The complete test for a row of fixed mass \(n\), with a derivative lower bound \(q\le0\) at contact, is
\[
 \left(\frac{A}{x^2\sqrt V}-\frac{bq}{2c\sqrt{rV}}-\frac{\eta}{2}\right)^2+
 \frac{B^2}{x^4V}<\frac{b^2}{n^2},\qquad 0\le\eta\le\sigma.                 \tag{1}
\]
As proved in the two-interval note, projection of the strict interior acceleration onto the powered support inequality gives \(F'> (rV-2/x)'\) at equality. Primes here are arclength derivatives. This uses the positive parallel coefficient 2 in the support function. A comparison can start at equality. For any proposed first interval of violation the left endpoint would have a strictly positive right increment of the difference by a one-sided expansion on an incident formula. An inward cutoff can only increase the allowed energy. At a fixed cap use the variable-mass version with \(q=0\) and full consumption, which cancels the mass derivative exactly. The mass schedule can be set backwards for **each** prefix to finish at the cap. The multiplier \(\sqrt r>0.85\) keeps the entire schedule below the stored upper mass, checked with \(c_l=62.58262<c\).

## Triangular family of comparisons

Every reference-time piece carries 80 cubic Hermite rows. All node values and derivatives are integers divided by \(10^{15}\). Charges are integers divided by \(10^9\).

| Indices counting from zero | Use | Parameter domain | Step |
|---|---|---|---|
| 0 through 5 | dry tests \(D_j\) selected by the first breakpoint | \(400a\) between successive entries of \(0,4,6,7,9,12,24\) | — |
| 6 | dry test \(D_6\) for \(a\ge0.06\) | — | — |
| 7 through 31 | first interface \(M(u)\) | \([0,0.06]\) | \(1/400\) |
| 32 through 52 | second interface \(N(v)\) | \([0,0.10]\) | \(1/200\) |
| 53 through 76 | tail \(H(w')\) | \([0,0.23]\) | \(1/100\) |
| 77 through 79 | variable-mass prefix tests \(C_{06},C_{10},C_{23}\) | caps | — |

The same letters stand for the corresponding energies in the next inequalities. There are 51 charges. Seven are for dry tests, 24 for the strips of \(M\), and 20 for the strips of \(N\). At each time verify
\[
\begin{aligned}
 M(u)&\ge D_j+q^D_j u && (400u\text{ in block }j),\\
 C_{06}&\ge D_6+0.06 q^D_6,\\
 N(v)&\ge M(u)+q^M_i(v-u),&
 C_{10}&\ge M(u)+q^M_i(0.10-u),\\
 H(w')&\ge N(v)+q^N_i(w'-v),&
 C_{23}&\ge N(v)+q^N_i(0.23-v).
\end{aligned}
\]
The last two lines use \(v\ge u\) or \(w'\ge v\) respectively and the strip of the left breakpoint. Interpolate \(r\) linearly between its tabulated mass nodes. The energy inequalities are affine on the resulting clipped rectangles, so checking every vertex, including diagonal intersections, suffices. Shared endpoints must satisfy both adjacent charges. In (1) the smaller charge gives the larger positive parallel acceleration. This component is convex in the mass parameter, while the perpendicular component is affine. Reduce the thrust radius by the factor \(1-\Delta^2/4\) at the endpoints of every strip of width \(\Delta\). The relative excess of the linear interpolant of \(1/n\) is at most \(\Delta^2/4\). The entire strip therefore passes (1).

Propagate the independent cap tests and, when needed, the tail test at \(w'=e\). At equality for \(N(d)\), condition 3 and the last line yield the required lower bound \(q^N_i\) for the upper-side derivative. Use the same argument for \(M(a)\), then select the dry test for the fixed value of \(a\). If a breakpoint lies at or above its cap, the corresponding cap replaces that test and the more distant tests are unnecessary. This induction does not require the approximation to a mass parameter by the nearest tabulated point. The separate dry tests are important. A single time-dependent worst-case choice would allow the first breakpoint to move during the comparison.

## Joining and restarting

The launch lemma in `../hinge/THEOREM.md` gives reachable starts at \(x_a=0.99999999\), \(p=0\), \(0.502<w<0.6\), for all required starting masses. The constructor uses six curve families per stage. Two cover the first two interface positions and dry mass, respectively for weak and strict tests. One covers the fixed tail position. Three cover the caps. The variable-mass curves use the real maximum consumption rate with a duration-dependent initial mass chosen for the target. For a cap consult the stored rational upper mass. A prefix needing less launch mass uses the same curve with a correspondingly smaller starting mass, increasing the available thrust. All masses stay between 1 and 1.28. For the tail use fixed mass and the nonnegative derivative at the actual tail.

The construction interpolates \(T,X,U=Tw\) in normalized time and mass using the conventions of the two-interval note. The radius endpoint and velocity direction are exact. Interpolate \(K=T\rho\) where \(\rho\) is the launch-arc terminal velocity multiplier relative to the reference. On every strip marked for restart verify \(K^2>rT^2\) by polynomial positivity after restricting to the strip. A strip marked for continuation must begin no higher than its former value at **both** endpoints. A dry row can use either proof at each stage. The first stage must use launches on all strips. The tail and caps always restart. Inside a stage all 80 rows are checked for exact continuity.

## Replay and two arithmetic routes

Use Python with assertions and python-flint. From this directory run

```sh
python joins.py all 8
python verify_arc.py all
python other.py init 8
python other.py all
python negative.py
```

The first pair uses scaled Bernstein coefficients. The second constructs power polynomials from the endpoint conditions, independently computes a tensor change of basis and tests radial and transverse forces directly. The first uses \(\eta=0.0009998\) in the strict calculations and the second \(0.0009999\). The strict join tests bound inverse speed with different rational inequalities. The derivative signs at the common mass endpoints and the force tests are checked separately. Neither route trusts the solver or its stopping criterion.

To regenerate trial data with SciPy, run `python launch.py 7` and `python carry.py` on a private copy. The trial optimizer supplies approximate trajectories only. The tables as distributed define the exact rational witnesses and are the inputs for the two proofs.

