# Can a change of mass variable alone explain the improvement?

Fix the supplied grid, its exact binary64 hinge distance $h$ and the padded contact domain. Let $D=(H_g-U)/h$ be its slope on the first mass layer. Use the same comparison hypotheses as in the main mass theorem, including coverage of the launch and the full outward dry section. The following class of corrections allows arbitrary spatial fields. There is no prescribed number of spatial degrees of freedom.

## Statement

Let $F_i=F(x,z,1+ih)$ for $i=0,1$. Assume the powered test with weak sign, and the two one-sided bounds
\[
  (F_n)_{(1+h)+}\ge-1/3,\qquad
  (F_n)_{1+}\ge\frac{F_1-F_0}{h}
      +\frac{F_1-F_0-hD}{\beta},\qquad \beta\ge1/20 .
\]
The first bound is needed only on the synthetic high paths. The second is needed only on the common outward arc. The value of $\beta$ may vary with position and direction. The trace of every such graph exceeds **1730.851169 m/s**. As in the main theorem, the bound is on the full dry trace. It would be invalid to use the auxiliary paths as attainable flights.

In particular, take $F$ equal on the outward side to the supplied grid plus
\[
 \Delta(x,z,s_\beta)=a(x,z)+v(x,z)s_\beta,\qquad
 s_\beta=(n-1)/(n-1+\beta).
\]
Assume at each fixed $(x,z)$ that the range of $\Delta$ over $0\le s\le1$ has diameter at most $2/15$. In particular, a symmetric bound $|\Delta|\le 1/15$ suffices. For an affine function, that diameter is precisely $|v|$. The continuum of spatial coefficient values is arbitrary subject to the regularity needed for comparison. Differentiating gives equality in the second hypothesis. At the upper hinge, $|v|\le2/15$ and
\[
 0\le \frac{\beta}{(\beta+h)^2}\le\frac{1}{4h}<\frac52.
\]
Thus the first bound holds on a raw member of the same form on the incoming side. It also holds on each incoming comparison that is constant in mass on the upper side. Taking the minimum of these members is allowed. At fixed $x,z$ concavity of the first-layer correction in $s_\beta$ also suffices for the dry inequality, provided the wet derivative condition is checked separately. A plateau after the hinge meets the wet derivative condition at any amplitude.

The diameter and derivative tests are separate from the HJB check. For C09 the symmetric interval is verified. For C18 it is false. At $(x,z,s)=(1,8/25,13/40)$ the correction is in $(-0.068086,-0.068085)$, below $-1/15$. The Arb verification with the option `--range` proves instead that $-681/10000<\Delta<1/20$ throughout the cube. Its diameter is therefore less than $1181/10000<2/15$. The right derivative bound at the hinge is checked separately for both networks. Thus the same diameter applies in the comparison. The nonlinear models need not obey the dry secant inequality required of an affine model. No claim is made about arbitrary nonlinear parametrizations.

## All accepted incoming networks

The dispatcher also checks the following uniform bounds for **each** C network with an accepted HJB ledger. These are bounds on the raw correction before taking the minimum with the physical restrictions. They cover the entire compact cube.

* For C09 the absolute value is strictly less than \(1/15\). For C18 the sharper lower endpoint is \(-0.0681\), as above.
* For every remaining run the option `--extended` proves \(-0.0691<\Delta<0.05\), a diameter below \(2/15\). It also checks the wet derivative. The code records the failure of the stronger symmetric test at the indicated rational point whenever that point suffices to refute it.
* At both artificial starts of the comparison in `entry/THEOREM.md` each of these networks has \(\Delta>-0.0681\). For C09 and C18 this follows from the uniform bounds. For the other networks the code encloses two rectangles on the face \(x=0.99999999\). The entry calculation checks \(1<T<1.14\) and \(0.54<w<0.55\). With \(n=1+bT/c\) these give \(0.03<n-1<0.04\) and \(3/8<s<4/9\). The angular ranges are \([-0.28,-0.26]\) and \([-0.18,-0.16]\), respectively, by squaring the normalized radial speed. Subdivision proves the same correction bound on both complete rectangles.

The entry comparison therefore applies to the reported neural proposals if the incoming restrictions are removed and the unrestricted powered inequality is imposed. The raw proposals are not asserted to pass that inequality. A point test of C18 after removing the restrictions gives a residual larger than 0.69.

## Comparison

Parameterize the common arc by normalized reference time $\tau=(k-2842+t)/1254$, where the polynomial local parameter is $0\le t\le1$ and $2842\le k<4096$. Write $C=3.45+3.1\tau$. On all 1,254 pieces the checks give
\[
 D\le-C,\qquad E_1-E_0+hC<0.
\]
Here $E_i=\rho_i^2 V-2/x$, $V=p^2+w^2$, and the positive $\rho_i$ are the interpolated scale factors in compact.json. At a dry equality $F_0=E_0$ with $F_1\ge E_1$, the coefficient of $F_1$ in the second hypothesis is positive. Consequently
\[
 (F_n)_{1+}\ge (E_1-E_0)/h+(E_1-E_0+hC)/\beta
 \ge (20+1/h)(E_1-E_0)+20hC=:\Xi_0 .
\]
Use $\Xi_1=-1/3$ throughout every high stage. Each path is compared at fixed mass. For a path velocity $\mathbf v_i$ and squared speed $Y_i$, let $\mathbf a_i^{\rm path}$ be the acceleration required by the specified kinematics after subtracting gravity. The required thrust test is
\[
 \left\|\mathbf a_i^{\rm path}-\frac{b\Xi_i}{2cY_i}\mathbf v_i\right\| < b/(1+ih).
\]
The adjustment is parallel to velocity, so it leaves the derivative of direction at that point unchanged. In the energy rate per unit arclength the adjustment subtracts $b\Xi_i/(c\sqrt{Y_i})$. The powered contact inequality supplies at least this term back, with strictness from the interior of the thrust disk. Thus at equality the graph derivative is strictly above the test derivative. The high test is propagated first, then the dry test. The dry path is continuous at the seven high resets.

The high restarts begin at radius $0.99999999$, radial speed zero, transverse speed strictly between $0.53$ and $0.60$, and mass $1+h$. The initial construction in masswall/MASS.md applies. The dry test starts at a state reached by a genuine variable-mass approach. All restart endpoints satisfy the identities for both velocity components at the required reference direction. Across a discontinuous drop of an incoming restriction the graph only jumps up in forward time. The comparison can be continued after that jump.

## Independent implementations

The program orthogonal.py constructs exact Bernstein polynomials directly. Its two acceleration components are the projection along velocity and the projection on the perpendicular. The program radial.py constructs independent power polynomials with the radial and transverse components. Both clear positive factors and check the two endpoints of a rational interval containing $1/c$ by convexity of the squared norm. They check 14,336 approach pieces, 1,254 paired pieces and the sign needed for all $\beta\ge1/20$. Their common rounded floor is 1,730,851,169,312 nm/s.

The grid slope uses two other checks. In ordinate.py the signs of $p,w,w\dot p-p\dot w$ establish monotonicity of both radius and direction. Endpoint enclosures give a rectangle on each time piece. Restriction of the tensor biquadratic on every incident grid cell gives all nine control ordinates. Each upper bound is below the minimum of $-C$ on that piece. In substitute.py the velocity is substituted directly into the polynomial. After multiplying by $V>0$ the constraint takes the form $A>B\sqrt V$. Explicit sign checks precede any squaring. A cell can be dismissed only by proving the whole piece lies outside. Both methods check 1,275 cell and time pairs.

The program amplitude.py treats the exported weight values as exact dyadic numbers and uses Arb at 128 bits. The entire input cube is covered by dyadic subdivision, including both mass endpoints. A second cover checks the right derivative at the hinge. Exhausting either resource limit fails. The range calculation concerns the correction alone. Whenever a direct box in the range test is inconclusive, reverse differentiation bounds the gradient over the entire box. For its center $m$ and any $v$ in that box, the enclosure $\Delta(m)+[\nabla\Delta](v-m)$ follows from the mean value theorem. Direct and centered enclosures each suffice. A failed box is subdivided unless it already rules out the proposed range. Both tests include $s=1$ by continuity. The bound $-0.0681$ also suffices at the far artificial inlet in the unrestricted contact test, whose independently checked initial slack is greater than 0.068143272. The extra comparison, which depends on radial velocity, is separate.

Run the four checks on the archived JSON files, then negative.py and amplitude.py on the named network files. The top-level dispatcher makes the links to those weights. Optional discovery runs design.py in this directory with the sibling masswall/synthetic.json available. As elsewhere the floating-point proposals do not establish the theorem.

## Beyond affine corrections

The second certificate in curved.json allows **arbitrary spatial dependence
and nonlinear correction in the compact mass**. On the full cube require
\(\sup g-\inf g\le 2/15\) over \(s\in[0,1]\) and concavity of \(g(s)-s^2/200\) for each fixed
\((x,z)\), where the notation suppresses these spatial arguments and
\(s=(n-1)/(n-1+\beta(x,z))\), with finite \(\beta\ge1/20\).
The graph on the outgoing half is \(W_g+g\). Incoming restrictions may be
imposed as in the paper. Their high-mass derivative must be at least
\(-9/10\) at the test contacts, as it is for restrictions that are
constant on the mass tail. The powered test, regularity and coverage
assumptions of the first comparison still apply. The conclusion is
\[
  \mathcal T(F)>1730.313305\ {\rm m/s}.
\]
Thus a sharper member of this family must violate the stated
semiconcavity. If \(g\) is twice continuously differentiable in \(s\)
at every spatial point, its second derivative must exceed \(1/100\)
somewhere. The result is a statement about functions of compact mass.
It is separate from the statement about physical mass on a longer secant.

### Slope inequalities

Set \(a=h/(\beta+h)\), \(K=1/100\), \(A=1/15\). The amplitude assumption enters only as \(g(1)-g(a)\ge-2A\). Applying secant
inequalities to \(g(s)-Ks^2/2\) on \([0,a]\) and \([a,1]\) gives
\[
 g'_+(0)\ge (g(a)-g(0))/a-Ka/2,\qquad
 g'_+(a)\ge -2A/(1-a)-K(1-a)/2 .
\]
These hold also at a downward jump in derivative. Multiplying the first
by \(1/\beta\) and adding the grid derivative gives the previous lower
bound at a dry equality, with an additional loss at most
\(Kh/(2\beta(\beta+h))<0.067\). Multiplying the second by the physical
derivative of \(s\) at \(1+h\) gives
\[
 F_{n,(1+h)+}\ge-\frac{2A}{\beta+h}
          -\frac{K\beta^2}{2(\beta+h)^3}>-0.9 .
\]
The last step uses \(\beta^2/(\beta+h)^3\le4/(27h)\), obtained from
\(4(t+1)^3-27t^2=(t-2)^2(4t+1)\) with \(t=\beta/h\).
The upper grid layer makes no contribution on this side. The two
rational checks use the exact binary64 \(h\) and the inequalities
\(0.1<h<0.100001\).

### New test paths

Use the same path for the dry initialization, new high restarts, and a
new pair of cubic scales on the common path. In the previous argument
replace \(\Xi_0\) by \(\Xi_0-0.067\) and \(\Xi_1\) by \(-0.9\).
The two independent commands
`python orthogonal.py curved` and `python radial.py curved`
must both report 1730313305687 nm/s. They test 14,336 initialization
pieces and 1,254 common pieces, including the sign of the compact
secant and both possible endpoints of the exhaust-speed enclosure. The
15 negative tests in `negative.py` apply to each certificate separately.
The optional numerical generator is curved_design.py. All exact
comparisons use the archived strings.
