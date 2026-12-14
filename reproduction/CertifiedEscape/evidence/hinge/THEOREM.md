# A uniform obstruction for mass interpolation

## Object of the lower bound

Let $x$ be radius in units of $R$, $p$ radial speed, $w$ signed transverse speed, $v^2=p^2+w^2$, $z=p/v$ at positive speed and $e=v^2-2/x$. Use the vehicle, circular initial state and free flight time of the autonomous benchmark in the accompanying paper. Write $F$ for a continuous graph, piecewise smooth on a finite closed cover admitting smooth extensions to incident faces. It must cover every reachable positive-speed state including outward exits. In the region $Y=F+2/x>0$ assume that every incident formula satisfies the powered contact inequality
\[
 -zF_x-(1-z^2)F_z\left(1/x-1/(x^2Y)\right)
 +\frac b n\sqrt{4+(1-z^2)(F_z/Y)^2}+\frac{b F_n}{c\sqrt Y}\le0 .
\]
Limits from above at dry mass and at the upper end of a layer are included. A thrust command at dry mass is never required in the physical construction.

**Theorem.** Suppose some $h>0$ exists and put $a=\min(h,0.23)$. Require
\[
 (F_n)_{1+}\ge [F(x,z,1+a)-F(x,z,1)]/a \quad (z\ge0).
\]
For $h<0.23$ also require $(F_n)_{(1+h)+}\ge 0$ at every direction. Then
\[
 1000\sqrt{(\mu/R)\max_{0\le z\le1} F(1,z,1)}>1731.007322\ {\rm m/s}.
\]
All derivative hypotheses apply to the incident formulas chosen from the designated mass side. Equivalently one can work with directional derivatives of the traces and corresponding one-sided mass derivatives on the common refinement. A sufficient case is a graph concave in physical mass on the outgoing half from dry mass to the hinge and constant above the hinge everywhere. An affine first layer is a special case. For $h\ge0.23$ the sole shape requirement is the displayed secant test at 0.23. The spatial basis, resolution and incoming mass dependence strictly below the hinge are unrestricted.

This is a lower bound on the number obtained by taking the full dry outward trace of a certificate. It gives no feasible exit at that speed. Refining spatial grids alone, relocating the single hinge or improving the incoming comparison under the hypotheses cannot make that trace agree to within one metre per second with the supplied feasible speed. Other terminal inferences, additional mass layers and graph classes violating the hypotheses remain possible. No necessity of neural training follows.

## Comparison on a common geometric curve

Parameterize an auxiliary path by arclength $\ell$ and take $w>0$. For speed squared $Y_E=E+2/x$, resolve an auxiliary vector into components along $(z,\sqrt{1-z^2})$ and $(\sqrt{1-z^2},-z)$ in the polar frame. Geometry gives
\[
 x'=z,\qquad z'=(1-z^2)(1/x-1/(x^2Y_E))
               +\sqrt{1-z^2}\,a_\perp/Y_E.
\]
Here a prime denotes an arclength derivative. At $E=F_i$ with $F_i$ the restriction of $F$ to a constant mass $n_i$, evaluate the powered inequality on any acceleration vector strictly inside the disk of radius $b/n_i$. The coefficient of the parallel component is 2. Thus the linear functional of acceleration is strictly below its support. Rearrangement gives
\[
 F_i'>2a_\parallel+\frac{b(F_n)_i}{c\sqrt{Y_E}} .
\]
The derivative on the left follows the geometric curve at fixed mass. The full mass term on the right follows from testing unit throttle. The auxiliary vector need not be the acceleration of a feasible powered trajectory.

Set $F_0=F(x,z,1)$, $F_1=F(x,z,1+a)$. When $h<0.23$, the upper graph dominates a test curve initialized below it, with $E_1'=2a_{\parallel,1}$ and $\|a_1\|<b/(1+h)$. This uses the right mass derivative hypothesis, including on incoming parts of the initialization. For larger $h$ use physically reachable prefixes for this layer as described below. Once $E_1\le F_1$ is established, compare along the same geometry using
\[
 E_0'=2a_{\parallel,0}+\frac{b(E_1-E_0)}{ca\sqrt{Y_0}},\qquad
  Y_i=E_i+2/x,\qquad\|a_0\|<b .
\]
At contact from below, $(F_n)_{1+}\ge(F_1-F_0)/a\ge(E_1-E_0)/a$, so $F_0'>E_0'$. On each smooth time piece every eligible incident graph has this strict derivative separation at contact. By continuity and finiteness the restrictions on a short interval to the right of contact have positive increment relative to the test. This rules out a left endpoint of an interval on which the test exceeds the graph, including an initial equality. Equivalently, for a sequence approaching such an endpoint from the right one may take a subsequence on a single closed incident piece and apply its smooth first-order expansion. Each new high initialization may independently reset $E_1$ at the same $x,z$. Only $E_0$ must be continuous between stages.

## Connection to the circular orbit

Take $x_a=0.99999999$, $p=0$, $0.502<w<0.6$. The launch point is reachable with every mass from 1 through 1.28. At the circular start $x_i$, reduce transverse speed $q_i=x_i^{-1/2}$ by $10^{-4}$ with slope $-1/2$, hold at constant speed and restore the circular speed by the opposite ramp. The radial acceleration is at most $2q_i10^{-4}/x_i$. The two ramps cost less than $4\cdot10^{-4}$ in integrated acceleration, below $c\log((3228/2028)/1.585)$. The hold has constant positive cost rate and can set mass to 1.585 after both ramps.

With $q_a=x_a^{-1/2}$, $D=q_i-q_a$, $k=1/5$, set $q=(q_i+q_a+D\cos(2kt/D))/2$ for the half cosine, $x=q^{-2}$ and $w=q$. This gives accelerations $\ddot x$ and $-\dot q$. The first is bounded in absolute value by $6k^2+4k^2/D<0.4$, the second by $k$. Radial speed rises then falls once since its phase derivative has the sign of $3B+A\cos\theta-2B\cos^2\theta$ for $A=(q_i+q_a)/2$, $B=D/2$, $\theta=2kt/D$. The concave quadratic is negative at $-1$ and positive at 1. Since $0\le p\le2k$, the spiral costs at most $D+4k$. Brake at fixed $x_a$ to the prescribed speed with slope $-1/2$. This takes less than one time unit with acceleration norm below 1.12. The combined cost is below 13.02. Moreover $1.28\exp(13.02/62)<1.585$. The final constant-speed hold uses positive radial acceleration and realizes the chosen mass. The checks in verify_launch bound the exponential by $1+u+u^2/[2(1-u/3)]$ and use $\log y\ge1-1/y$ for $y\ge1$.

For a real initialization ending at mass $N$ and lasting $T$, use $M(t)=N+b(T-t)/c_l$ with $c_l=62.58262<c$. A strict inequality $M\|a\|<b$ implies $\|a\|/c\le-\dot M/M$. Backward integration from $n(T)=N$ yields $n\le M$ and admissible thrust. Every dry initialization is real with $N=1$. At its endpoint both velocity components are scaled by a common factor at least as large as the initial dry test factor. Thus $E_0\le F_0$ at the join.

## The three regimes

All finite endpoints in plan.csv are integers in millionths. The last upper endpoint is encoded by $-1$. Contiguity, endpoint order and completeness are checked before any polynomial work.

* For $0<h\le0.01$ use identical scales for both tests with the high acceleration limit $b/1.01$. The secant contribution at contact has a nonnegative lower bound because $E_0=E_1$. No interval division by zero occurs.
* For every closed slab $[h_l,h_u]\subseteq[0.01,0.23]$, the upper layer uses the more restrictive bound $b/(1+h_u)$ and the dry correction uses both extrema of $b/(2ch)$. Seven high initializations give independently valid lower bounds on successive sections. At exactly 0.23 one uses the final regime below if no upper derivative sign is available.
* For the half-line $h\ge0.23$ fix $a=0.23$ and obtain $E_1\le F_1$ by reachability alone. For every prefix of a high stage, choose its terminal mass equal to 1.23. Physical time is $d\tau=dt/\rho_1(t)$ for the velocity scaling below. Since $\rho_1>0.85$, stage duration in physical time is at most $\Delta t/0.85$. The mass at the beginning of any such prefix is bounded by $1.23+\delta$, where $\delta=b\Delta t/(0.85 c_l)$. The stage acceleration norm is strictly below $b/(1.23+\delta)$. The preceding high initialization of duration $T$ uses $M=1.23+\delta+b(T-\tau)/c_l\le1.28$. Combining these bounds by backward integration proves feasibility to each prefix endpoint, adjusting the initial hold separately for each. The join matches exactly. No single trajectory must realize the entire high curve at one mass.

## Polynomial proof

On each common outward piece take the reference $x(t),w(t)$ in improved.json, with $p=\dot x>0$, $f=\dot p$, $g=\dot w$, $V=p^2+w^2$ and $d\ell/dt=\sqrt V$. Set $Y_i=\rho_i^2 V$ for positive cubic scalings $\rho_i$. Then $z=p/\sqrt V$ is common to both curves. Radius and transverse speed are Hermite polynomials of degrees five and three. Physical time of each rescaled velocity pair $(\rho_i p,\rho_i w)$ has derivative $1/\rho_i$ with respect to the reference time.

Write $C=pf+wg$, $D=x^2(wf-pg)-xwV$, $A_i=x^2(\rho_i\dot\rho_i V+\rho_i^2 C)+p$ and $N_i=D\rho_i^2+w$. The perpendicular force is $N_i/(x^2\sqrt V)$. The high parallel force is $A_1/(x^2\sqrt V)$, and the dry test uses
\[
 \frac{\rho_0 A_0+\gamma x^2 V(\rho_0^2-\rho_1^2)}{\rho_0x^2\sqrt V},
 \qquad \gamma=\frac b{2ca}.
\]
These identities imply the arclength equations above. Multiply squared force inequalities through by the positive denominators. Convexity in $\gamma$ reduces the entire mass slab to its two endpoints with the outward rounding $62.58262<c<62.582621$. No interpolation of the computed speed floors between slabs is used. At $x=1$ the final dry energy is $\rho_0^2V-2$.

## Replay

Run python check_all.py --jobs 1 and python negative.py here with Python assertions enabled and python-flint installed. The first implementation multiplies polynomials in a weighted Bernstein basis. The second uses power coefficients, direct radial and transverse projections and a separate conversion to Bernstein signs. Both use exact rational data and integer operations. The two programs share FLINT and the inputs. The first also proves the launch bounds, radial range and positivity checks; their common conclusions about speed and segment counts must agree. The solver is absent from both proof paths. The optional generator writes only absent segments and should be run in a fresh directory. A specific tighter floor at $h\in[0.1,0.100001]$ is supplied with the separate fixed-hinge verification.

## Quantitative necessity of mass dependence

The following stability result uses **the same curve and the same 83 sets of scales**. Write $F_i=F(x,z,1+ia)$ and let $0\le\epsilon\le1/2$. Suppose on the common outgoing arc only that all incident dry derivatives satisfy
\[
 (F_n)_{1+}\ \ge\ (F_1-F_0)/a-\epsilon .
\]
Keep the high-side condition if $h<0.23$. In metres per second the trace strictly exceeds
\[
 1731.007322-1.423\epsilon.
\]
At $a=0.23$ no upper derivative sign, mass breakpoint or other mass shape is needed. The improved right side is then $1731.092100-1.423\epsilon$. The hypotheses of coverage and the powered contact test at the indicated masses are still required. If the trace is at most 1730.775385, the secant minus some dry derivative on the common arc must exceed 0.2225. For a graph twice continuously differentiable in mass, Taylor's theorem on $[1,1.23]$ then requires $F_{nn}>1.9347$ at some point. No twice differentiability is inferred for a piecewise smooth graph.

### Perturbation argument

The high trace tests are unchanged. Impose
\[
 E_0'=2a_{\parallel 0}+\frac b{c\sqrt{Y_0}}\left(\frac{E_1-E_0}{a}-\epsilon\right),
\]
where the prime is the arclength derivative. At contact the target lower bound on $F_0'$ remains strict. In the first slab keep the common velocity scaling and add $b\epsilon/(2c\sqrt{Y_0})$ to the parallel component. Since $\sqrt{Y_0}>1$ and $1/1.01+1/(4c)<1$, the strict dry disk inclusion persists.

Elsewhere set $r=\rho_0$, $u=\rho_1$, $\eta=0.016$. Use elapsed reference time $\tau$ from the beginning of the common arc, never resetting it at high restarts. Replace $r$ by $s_*=r-\eta\epsilon\tau/V$ in $Y_0=s_*^2V$. This preserves the initial energy, continuity at restarts and the common path. Using $\dot V=2C$, the required parallel component times $\sqrt V$ becomes
\[
 B=r\dot r V+r^2 C+p/x^2-\eta\epsilon(r+\tau\dot r)
 +\eta^2\epsilon^2(\tau/V)(1-\tau C/V)
 +\frac b{2cs_*}\left[(s_*^2-u^2)V/a+\epsilon\right].
\]
The perpendicular component times $x^2\sqrt V$ becomes $D s_*^2+w$. The zero-deficit expressions are exactly the disk tests in the base proof. The following rational bounds, checked by robust.py, hold on all the relevant segments, including both sides at a restart.
\[
 \begin{gathered}
 8<V<12,\qquad |C|<11,\qquad C+p/x^2>5,\qquad
 w>0,\quad D(1.0001)^2+w<0,\\
 0\le\tau<0.357,\qquad 1.0005<r<1.003,\quad |\dot r|<0.02,\qquad 0<u<1.001 .
 \end{gathered}
\]
The upper bound on $u$ is only needed outside the first slab. These follow from positivity of Bernstein coefficients, with a second calculation in powers for the common geometry. Thus $s_*>1.0001$, $D<0$, and the absolute value of the perpendicular force can only decrease. For the parallel force, $B>4$ follows by bounding the change of $r^2 C$ from $C$ by $11(1.003^2-1)$, using $a\ge0.01$ and $1-\tau C/V>0$. Differentiation gives
\[
 \partial_\epsilon B=-\eta(r+\tau\dot r)
 +2\eta^2\epsilon\tau(1-\tau C/V)/V
 +\frac b{2c}\left[\frac r{s_*^2}-\frac{\eta\tau}{a}\left(1+\frac{u^2}{s_*^2}\right)\right].
\]
This is at most
\[
 r\left(-\eta+\frac b{2c_l}\right)
 +\tau\left(0.02\eta+\eta^2(1+0.357\cdot11/8)/8-\frac{b\eta}{2c_h\cdot0.23}\right)<0.
\]
Both bracketed constants are negative, with $c_l=62.58262$ and $c_h=62.582621$. The dry force stays strictly inside its disk. The comparison proof therefore holds for the whole interval of deficits.

### Endpoint and replay

At the last point $\sqrt{s_*^2V-2}$ is concave in $\epsilon$, since $\sqrt{Vy^2-2}$ has second derivative $-2V/(Vy^2-2)^{3/2}$ at positive admissible $y$. Its chord over $[0,1/2]$ gives a lower bound. On the first slab the final value is constant. Exact downward-rounded floors in nanometres per second at zero and one half are respectively 1731007322785 and 1730296261737 over all slabs, and 1731092100694 and 1730381047431 on the real-prefix slab. They strictly exceed the two claimed affine bounds at both endpoints. Finally $1731.092100-1.423(0.2225)>1730.775385$ and $2(0.2225)/0.23>1.9347$.

Run python robust.py after the two zero-deficit checks. When given a file name it checks the hashes and floor entries of that CSV against the exact pieces used. Its six mutation tests must reject. The zero-deficit disk checks and initialization inequalities remain essential premises. These are all run together by the full replay driver.

