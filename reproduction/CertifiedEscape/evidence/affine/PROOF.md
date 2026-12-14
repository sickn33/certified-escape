# Can an affine correction in compactified mass explain the improvement?

## Statement

Let $U,H$ denote the two tensor interpolants of the fixed binary64 input, and let $W_g$ be their affine interpolation in physical mass up to $1+h_g$ followed by $H$. Use
\[
 V=W_g+u+a(x-1)+d(z-z_r)+g s(n),\qquad z_r=0.9374205,\qquad
 s=(n-1)/(n-1+0.05).
\]
The four coefficients are arbitrary reals. In particular $g s(n)$ already has physical mass curvature. We consider the same feasibility tests as in the submitted benchmark. They include positive raw squared speed $Y=V+2/x$ on the tested mass range $1\le n<\infty$, coverage of the normalized reference flight, and the weak powered inequality at raw contacts, including one-sided limits. The normalized flight is obtained by dividing the mass and throttle by the exact final mass of the supplied witness. The terminal inference uses the maximum over the entire dry outgoing section.

The trace cannot be at or below 1735.400 m/s when all contacts use the raw graph. With the incoming comparison of the paper, the trace cannot be at or below 1732.350 m/s. Only two incoming test locations occur in the exclusion. At both it suffices to have $H_{\rm in}>\min\{2,3.6(1-x)\}$. This follows for the angular comparison from $A_c>1.8$, $U_c\ge0$ and $L>1$. For the additional compact-domain comparison, both scripts also check $H>2$ directly at those radii and masses, uniformly in angular momentum. The integer array k3.json is the input. The angular derivative of the shape has fixed sign because $y+u A_q$ has positive Bernstein coefficients there. It suffices to evaluate the clipped endpoint. The rational check bounds each radial basis polynomial. The ball check instead uses a de Casteljau recurrence. Thus the same exclusion holds for the intersection of these comparisons, and for either of them alone where the corresponding weaker bound holds. No bound on a different choice of grid entries, basis functions or terminal inference follows.

## A bounded coefficient domain

For a target speed $v_0$ let $E_0=(v_0/(1000\mathcal V))^2$. The following eliminations use only inequalities at named points. The tests in the function named start in separate.py check all numbers using rational endpoints.

1. The trace at $z_r$ gives $u\le E_0-U(1,z_r)<0$. Positivity at $(1,-1,1)$ forces $d<0.053$.
2. The normalized exit point has $z_r\le z\le z_r+10^{-7}$. Coverage of its energy gives $u>-0.046$. The trace at $z=0.532$ then gives $d>-0.123$.
3. At $x=1,z=-1$ take the limit $s\to1$ using the constant mass tail of the grid. A slope $g\le-0.4$ would give strictly negative raw squared speed for sufficiently large finite mass, so $g>-0.4$.
4. Suppose $a\le-0.018$. At the outgoing pole of cell $(11,19)$ at the upper side of the mass hinge, $Y>7$ and the powered rate is positive even with $g$ replaced by its lower bound. This forces $a>-0.018$. Cell indices start at zero.
5. The dry powered rate at the left endpoint of cell $(5,10)$ with $z=0$ excludes $g\ge1$. At this point the angular derivative is positive. Its negative drift contribution is bounded below using the upper bounds on $Y$ and the angular derivative, with the factor $1/x-1/(x^2Y)$ increasing in $Y$. The mass term for $g\ge1$ is positive.
6. Coverage of the normalized flight at knot 1703 of the final witness excludes $a\ge2$ by the enclosure below. This step uses the unconditional implication $e\le V$ from coverage by the minimum.

Each coefficient endpoint is rounded out. No arbitrary weight box is introduced.

## The interior point

Write $N_f=1.0000001$ and let $\tau$ be the time remaining at knot 1703. Reverse integration of the mass equation on the prescribed acceleration history gives
\[
 \log(n/N_f)=\int\|\mathbf a\|\,dt/c.
\]
Use the envelope $M=N_f+b(t_f-t)/c_l$ with $c_l=62.58262<c<c_h=62.582621$. The witness test gives $M\|\mathbf a\|<b$ and hence $n\le M$. A second strict polynomial check on the remaining pieces gives $M\|\mathbf a\|>0.99999 b$. Thus for $t=b\tau/(c_lN_f)$ and $v=0.99999(c_l/c_h)(t-t^2/2)$,
\[
 v+v^2/2\le n/N_f-1\le t .
\]
This follows from the lower bound on $\log(1+t)$ and the lower quadratic bound on $\exp(v)$. The direction is obtained from the two exact velocity components. A rational square-root bracket encloses it within one grid cell. At this knot the upper bound on grid energy minus flight energy is 0.04160224027164. Interpolation in $z$ is enclosed by the three quadratic Bernstein controls on that small bracket. The mass endpoints suffice since the grid is affine there. Conversion to $s$ uses monotonicity.

## Necessary cuts and elimination

For a coefficient box with lower corner $\theta_l$, use displacements $h=\theta-\theta_l\ge0$. At each test point a lower bound $r$ on the powered rate at the corner and componentwise lower bounds $G$ on its gradient throughout the box give the necessary cut $r+G^\top h\le0$. The mean-value formula justifies this implication even for a nonconvex rate function. At a grid seam only the designated incident cell formula is used. At the hinge the upper-side derivative is a limit. The functions cell and line specify the points and compute the bounds. For negative $z$ with the incoming comparison, the strict bound $Yz^2<3.6(1-x)$ ensures that each selected contact is on the raw graph for the entire box. The remaining cut for this version uses flight coverage, outward rounding and explicit error bounds on the two uncertain coordinates.

The code first intersects each coordinate range with the projections of the necessary halfspaces using the most favorable choices of the other variables. It then seeks a nonnegative rational combination with sum of slopes $(-1,0,0,0)$. Adding the upper bound on the displacement of $u$ gives a contradiction when the combined lower constant exceeds the width of that coordinate. If necessary a full interval is split into two closed halves. Both halves must pass. Termination by an unresolved depth or node budget is an error.

Run python separate.py for the integer and rational calculation and python audit.py for the 168-bit Arb calculation with independent differentiated interpolants. The first uses 17 contraction passes on one coefficient box with the comparison and 37 on three boxes without it. The second agrees on both exclusions. Neither proof depends on the trained network or on a numerical optimizer.

