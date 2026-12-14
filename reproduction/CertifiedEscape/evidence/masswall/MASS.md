# A lower bound on what the certificate can report

## Claim

Use the planar free-time benchmark, with $p=\dot x$, signed transverse velocity $w$, $v^2=p^2+w^2$, $z=p/v$ and $e=v^2-2/x$. An energy graph $F(x,z,n)$ covers the reachable states if $e\le F$ at every such state of positive speed. Include the outward terminal state. Assume a continuous graph, piecewise smooth on a finite closed cover with locally smooth extensions to each incident face. At contacts of positive speed impose the powered inequality
\[
 -zF_x-(1-z^2)F_z\left(1/x-1/(x^2Y)\right)
 +\frac b n\sqrt{4+(1-z^2)(F_z/Y)^2}+\frac{b F_n}{c\sqrt Y}\le0,\qquad
 Y=F+2/x.
\]
Test all incident formulas, including the limits from above at dry mass and on the upper side of a mass hinge. This is a sufficient certificate architecture. Physical thrust at exactly dry mass is unnecessary.

Suppose $h\in[0.1,0.100001]$, $F$ is constant in mass on $n\ge1+h$ everywhere, and $F$ is affine in $n$ on $[1,1+h]$ **only on the outward half** $z\ge0$. The mass dependence on incoming arcs below the hinge is unrestricted. Write $F_0=F(x,z,1)$ and $F_1=F(x,z,1+h)$. There is no spatial mesh or polynomial degree assumption. The dry outward trace obeys
\[
 1000\sqrt{\mu/R}\sqrt{\max_{0\le z\le 1} F(1,z,1)}
     >1731.086650\ {\rm m/s}.
\]
This is a property of the trace of the graph. The construction provides no feasible exit at that speed. In particular it cannot serve as a lower witness for the spacecraft. The conclusion applies to reporting via the full dry outward trace. It says nothing about a method that further restricts the exit set, introduces another mass layer, changes the terminal inference, or drops a hypothesis above.

## Why comparing two nonphysical test curves is valid

Parameterize the common geometric curve by arclength $\ell$ and restrict it to $w>0$. At an energy $E$ on the curve, write $Y_E=E+2/x$. If the projections of a candidate acceleration are $a_\parallel,a_\perp$ on the directions $(z,\sqrt{1-z^2})$ and $(\sqrt{1-z^2},-z)$ in the polar frame, then
\[
 x'=z,\qquad z'=(1-z^2)\left(1/x-1/(x^2Y_E)\right)
                    +\sqrt{1-z^2}\,a_\perp/Y_E ,
\]
where primes refer to $\ell$. At a point with $E=F_i$, evaluating the power inequality against any such vector strictly inside the disk of radius $b/n_i$ gives
\[
 F_i'>2a_\parallel+\frac{b(F_n)_i}{c\sqrt{Y_E}}.
\]
Indeed the linear functional of the acceleration has first coefficient 2. Its value inside the disk is strictly smaller than its support on the boundary. The derivative on the left follows the geometric curve at fixed mass. The full mass term on the right comes from the test at unit throttle, regardless of the norm of the auxiliary vector. No acceleration or mass command is implemented.

First propagate any test curve at the high layer using $E_1'=2a_{\parallel,1}$ and $\|a_1\|<b/(1+h)$. At a first contact $F_1'>E_1'$ since the right mass derivative vanishes. Next let $E_0$ follow the same geometry, with
\[
 E_0'=2a_{\parallel,0}+\frac{b(E_1-E_0)}{ch\sqrt{Y_0}},\qquad
  Y_i=E_i+2/x,\qquad \|a_0\|<b.
\]
At contact from below, $(F_n)_0=(F_1-F_0)/h\ge(E_1-E_0)/h$, so $F_0'>E_0'$. Both statements hold for every incident formula. Strictness excludes a crossing at seams by continuity of the finitely many one-sided extensions. More explicitly, on the right of any proposed left endpoint of an interval with $E_i>F_i$, all possible adjacent formulas have $F_i-E_i$ increasing. The argument also covers an initial equality. On each new piece the high test value can be replaced by any other independently proved lower value at the same $(x,z)$. The dry test stays continuous.

## Initialization at the outer orbit

The benchmark starts from a circular state of mass $3228/2028$. At $x_a=0.99999999$, $p=0$, a transverse speed $0.6$ can be attained with **any** terminal mass between 1 and $1.100001$. Use the construction in the lower-witness proof with the post-loiter mass changed to 1.39. Two fixed-radius ramps of slope magnitude $1/2$ and speed decrement $10^{-4}$ surround a constant-speed hold at the starting orbit. The integrated acceleration on the ramps is below $4\cdot10^{-4}<c\log((3228/2028)/1.39)$. Adjusting the hold reaches 1.39. Along the circular-speed spiral set $q_i=x_i^{-1/2}$, $q_a=x_a^{-1/2}$, $D=q_i-q_a$, $k=1/5$, $q=(q_i+q_a+D\cos(2kt/D))/2$, $x=q^{-2}$ and $w=q$, over one half cosine. The spiral cost is at most $D+4k$. Brake at fixed $x_a$ to 0.6 with slope $-1/2$. The total cost after the first hold and ramps is below 13.02, excluding a final adjustable hold. The remaining mass exceeds $1.100001$ since $1.100001\exp(13.02/62)<1.39$. The final hold consumes positive radial acceleration and realizes the chosen mass. The inequalities for both holds, the ramps, spiral and braking are checked by verify_launch in barrier_floor.py.

Consequently $F(x_a,0,n)\ge0.6^2-2/x_a$ in that mass interval. Each auxiliary trajectory starts at the same position and direction with lower energy. Each of seven high-layer trajectories satisfies $\|a\|<b/1.100001$ at every point. It gives a lower value of $F_1$ at the desired section by the fixed high-layer comparison, including incoming arcs. Use the right-hand derivative on the plateau also when evaluating $h=0.1$.

The dry initialization uses one different trajectory with a genuine variable mass. For its duration $T$ use $M=1+b(T-t)/62.58262$. The strict bound $M\|a\|<b$ implies that the mass integrated backwards from $n(T)=1$ satisfies $n(t)\le M(t)<1.1$. Its starting transverse speed is below 0.6. Reach that smaller speed by extending the braking ramp and adjusting the hold. The launch speed is above 0.53 and the duration of braking stays below one. This is a realizable path to the dry join. The continuation of $E_0$ after this join is a comparison calculation.

## Polynomial identities

On 1,254 outward pieces take the reference $x(t),w(t)$ from improved.json, starting at knot 2842. Set $p=\dot x$, $f=\dot p$, $g=\dot w$, $V=p^2+w^2$, $d\ell/dt=\sqrt V$. On each piece use two positive cubic functions $\rho_i$ with $Y_i=\rho_i^2 V$. The initial point of each high piece has velocities exactly $(\rho_1p,\rho_1w)$ from its auxiliary launch, with the analogous condition for the first dry piece. Between high launches the dry factor is continuous, with its one-sided derivatives used separately. The lower curves have the same $x,z$ because both velocity components scale equally.

Let $C=pf+wg$, $D=x^2(wf-pg)-xwV$, $A_i=x^2(\rho_i\dot\rho_i V+\rho_i^2 C)+p$, $N_i=D\rho_i^2+w$. The perpendicular force is $N_i/(x^2\sqrt V)$. The high parallel force is $A_1/(x^2\sqrt V)$ and the dry parallel force is
\[
 \frac{\rho_0 A_0+\gamma x^2 V(\rho_0^2-\rho_1^2)}{\rho_0x^2\sqrt V},
 \qquad \gamma=\frac b{2ch}.
\]
These formulas give the two energy equations above. Multiply the squared force tests through by their positive denominators. Convexity of the squared norm in $\gamma$ makes it enough to use $b/(2\cdot62.582621\cdot0.100001)$ and $b/(2\cdot62.58262\cdot0.1)$. The accelerated high layer uses the more restrictive radius $b/1.100001$. The dry terminal value is $\rho_0^2 V-2$ at $x=1$.

## How to reproduce

Run python barrier_floor.py and python power_check.py with assertions enabled and python-flint installed. The first implementation multiplies polynomials in a weighted Bernstein basis. The second uses power coefficients, separate radial and transverse forces in the rescaled time, and an integer convolution to check Bernstein signs. Both check every one of the 14,336 initialization pieces and 1,254 outward pieces and every join, returning the same terminal speed floor in nanometres per second. The launch inequalities for the connection from the circular orbit are checked separately in the first program. No optimiser is on the proof path. The files numeric.py, high.py, segment.py and build_witness.py show how the auxiliary data were obtained.
