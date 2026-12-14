# Exact mass replacement at fixed time, with position and velocity pins

Take the equations in Section 2, put \(a=b/c\), \(T_B=(n_i-1)/a\) and use dimensionless times. The flight is planar. Direction is any measurable unit vector. There is no slew, total variation, minimum dwell-time or attitude constraint. The mass and radial constraints are as in the paper. No assumption of initial circular motion is needed for the fixed-time assertion. Padding a flight to a deadline uses the circular initial orbit and the freedom in terminal longitude.

## Theorem

Fix any admissible flight on a finite interval \([0,T]\) with terminal mass \(N\). Set
\[
 N_{\min}(T)=\max\{1,n_i-aT\}.
\]
For every \(\widehat N\in[N_{\min}(T),N]\), there is a flight on the **same time interval** with the following properties.

* It starts at the same state and exits with mass \(\widehat N\). It preserves the entire radius and radial speed histories.
* It preserves the inertial position and velocity at the terminal time and at any prescribed finite set of intermediate times. Even the unwrapped longitude can be matched at these times.
* The new throttle is \(\lambda_\rho=\lambda+\rho(1-\lambda)\) for one constant \(\rho\in[0,1]\). The transverse speed and unwrapped longitude histories can be kept uniformly as close to the given ones as desired.

In particular, at every fixed \(T\le T_B\) the set of attainable kinematic endpoints with unit throttle equals the set with arbitrary throttle. For \(T\ge T_B\) the set of kinematic endpoints attainable dry equals the full set. These are exact set equalities, including the endpoint if the flight is on the radial boundary. No assertion about an attained maximum mass is needed.

## Choice of throttle

The result is immediate for \(\widehat N=N\). Otherwise \(N-n_i+aT>0\). Set
\[
 \rho=\frac{N-\widehat N}{N-n_i+aT},\qquad
 n_\rho(t)=n(t)-\rho a\int_0^t(1-\lambda(s))\,ds.
\]
Then \(0<\rho\le1\), \(\dot n_\rho=-a\lambda_\rho\) and \(n_\rho(t)\ge n_\rho(T)=\widehat N\ge1\). The difference \(n-n_\rho\) is nonnegative, nondecreasing and positive at \(T\). Let \(t_0\) be its last zero. Retain the original flight up to \(t_0\). On that interval the throttle laws coincide almost everywhere.

On every closed interval \([r,s]\subset(t_0,T]\) the new acceleration modulus \(B=b\lambda_\rho/n_\rho\) exceeds the original one by a uniform positive amount, since
\[
 B-\frac{b\lambda}{n}
 \ge b\left[\frac{\rho(1-\lambda)}{n_i}
        +\frac{\lambda(n(r)-n_\rho(r))}{n_i^2}\right]
 \ge b\min\left(\frac{\rho}{n_i},\frac{n(r)-n_\rho(r)}{n_i^2}\right)>0.
\]

## Reduction to one scalar state

Denote radius by \(x\), radial speed by \(p=\dot x\) and signed transverse speed by \(w_*\). Since \(x\ge R_E/R>0\), accelerations are bounded and \(p,w_*\) are Lipschitz on the finite interval. Work almost everywhere with the bounded measurable second derivative \(\ddot x\). With the given mass \(n\), the inverse accelerations satisfy
\[
 A(t,w_*)^2+\big(\dot w_*+p w_*/x\big)^2=(b\lambda/n)^2,
 \qquad A(t,w)=\ddot x-w^2/x+1/x^2.
\]
For the replacement flight keep \(x\) fixed. The two possible transverse derivatives are
\[
 g_\pm(t,w)=-p w/x\pm\sqrt{B^2-A(t,w)^2}.
\]
On each closed interval as above the gap in acceleration modulus implies a positive uniform lower bound on the radicand along \(w_*\). At that curve the two fields strictly bracket \(\dot w_*\) with uniform gaps, since the difference of the squares of the two force bounds is uniformly positive and \(B\le b\). Boundedness of \(p,w_*,1/x,\ddot x\) gives a tube of positive radius \(\eta\) where the fields are uniformly Lipschitz in \(w\) and the radicand remains positive. Shrink the tube until \(g_-<\dot w_*<g_+\) holds throughout it. Fields are measurable in time. Null sets do not affect solutions.

Subdivide the interval into finitely many intervals of length below \(\eta/(1+\operatorname{ess\,sup}|g_\pm-\dot w_*|)\). Include the prescribed pin times. Every trajectory from the reference left value using either sign remains in the tube on such a short interval. For example, extend both fields by projecting their transverse argument onto the tube, apply existence for bounded, measurable, uniformly Lipschitz fields, and use the length bound to exclude escape. The tube can be chosen arbitrarily thin.

## Matching both the terminal speed and the angle on a short interval

Let \([l,r]\) be one such interval. A minus branch strictly decreases \(w-w_*\) and a plus branch strictly increases it. Both endpoints of the reference will be matched. The remaining constraint is
\[
 \int_l^r (w(t)-w_*(t))\,\frac{dt}{x(t)}=0 .
\]

First use a plus branch up to \(\alpha\), then a minus branch up to \(r\). The final transverse value is continuous and strictly increasing in \(\alpha\), from strictly below to strictly above the target. Continuity follows from the estimate \(2M |h|\exp(K(r-l))\) for moving one switch by \(h\) if the fields have bound \(M\) and Lipschitz constant \(K\). For strict order, the two runs coincide until the earlier switch. During their different branches the plus run increases relative to the reference and the minus run decreases. Thereafter the common field preserves strict order by uniqueness, also backwards. Let \(\alpha_*\) denote the unique matching switch.

Now for \(\alpha\in[l,\alpha_*]\) use successively plus, minus and plus with switches at \(\alpha,\beta\), allowing zero-length branches. At \(\beta=\alpha\) the endpoint exceeds the target. At \(\beta=r\) it is at or below it. The same order argument makes the endpoint strictly decreasing in \(\beta\). Thus there is one matching \(\beta(\alpha)\), continuous by joint continuity, compactness of the parameter triangle and uniqueness. For \(\alpha=l\) this gives a minus-then-plus solution lying strictly below the reference in the open interval. For \(\alpha=\alpha_*\) the plus-then-minus solution lies strictly above. As \(1/x>0\), the two integrals have opposite signs. The integral is continuous in \(\alpha\), so an intermediate pair matches both the angle increment and the transverse speed exactly.

## Joining and reconstructing the flight

Use the construction on closed intervals with consecutive endpoints \(t_0+(T-t_0)2^{-k}\), \(k=0,1,\ldots\). They accumulate only at \(t_0\). Choose tube radii at most one. Every constructed derivative has a common bound
\[
  \|p/x\|_\infty(\|w_*\|_\infty+1)+b.
\]
All pieces match the reference at every dyadic seam. The concatenation extends continuously and Lipschitzly to \(t_0\), even though Lipschitz constants of the fields need not remain bounded as \(r\downarrow t_0\). Integrate \(\dot\theta=w/x\) with the specified initial angle. The matched integrals sum absolutely, so longitude agrees at each seam and pin. The angular discrepancy is bounded by \(T\sup|w-w_*|/\min x\), arbitrarily small. The two polar acceleration components are measurable with squared sum \(B^2\) almost everywhere. Dividing by \(B\) and rotating by the new angle gives a unit thrust direction wherever thrust is positive. Where it vanishes use any measurable direction. The inertial endpoint position and velocity now agree. Earlier boundary contacts are unchanged.

For arbitrary measurable references the proof allows countably many changes of transverse branch. In the five individual witness paths and the continuum in frontier/, a strict clearance on finitely many smooth pieces is certified directly. There only finitely many branch changes are needed for each parameter. Neither argument places a bound on steering rate.

## Deadline corollary

For an exit at \(T'<T\), prepend a coast on the circular initial orbit of duration \(T-T'\). Rotate the original flight and its controls to the new starting longitude. This coast leaves mass unchanged and occurs entirely inside the permitted region. Apply the theorem with \(\widehat N=N_{\min}(T)\). The duration between the last radial rest and exit is unchanged. Reverse inclusion is immediate. Thus at any positive deadline, the set of exit pairs \((p_f,w_f)\) obtainable by that time coincides with the set obtainable exactly then at the smallest possible mass. The same is true with a constraint on time since the last radial rest. For \(T\le T_B\), the replacement uses unit throttle. For \(T\ge T_B\), it arrives dry. The rotation in this padding step is why the deadline corollary, unlike the fixed-time theorem, does not prescribe final longitude.

Finally, for unrestricted time any achievable exit can be realized dry at time \(\max(T,T_B)\) with the same exit pair. In particular the mass normalization used for the upper proof loses no exit speeds at free time.
