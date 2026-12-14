# Independent lower certificate for Case 319

Run python3 verify.py and python3 negative.py from this directory. Python 3.11 or newer suffices. Keep assertions enabled. Inputs are decimal strings, so no binary approximation to a knot enters the proof. The older Bernstein product method in the checkpoint archives uses a different representation and the FLINT library. Here the polynomial calculations use integer power coefficients over a common denominator. All values and the specified derivatives at both ends of all pieces are checked by exact equality. Each final inequality is converted to Bernstein form only once. The lower bound reported for the polynomial is the smallest control ordinate rounded down on a scale of $10^{-24}$.

In units of $R$, $\sqrt{\mu/R}$, $R/\sqrt{\mu/R}$ and $2028$ kg, the thrust bound is $b/n$ and the exhaust speed is $c$. If $x$ is radius and $w$ transverse velocity, the required radial and transverse accelerations are
\[
 a_r=\ddot x-w^2/x+1/x^2,\qquad
 a_t=\dot w+w\dot x/x.
\]
Set $u=n\sqrt{a_r^2+a_t^2}/b$ and choose the direction of this acceleration when it is nonzero. The mass satisfies $\dot n/n=-\|\mathbf a\|/c$. The longitude can be obtained by integrating $w/x$. Its value is free at exit.

## Connection from the circular orbit

Write $x_i=6578.137/R$, $q_i=x_i^{-1/2}$, $n_i=3228/2028$ and $x_a=0.99999999$. At $x_i$, reduce transverse speed from $q_i$ by $10^{-4}$ with slope $-1/2$, hold at that reduced speed and ramp symmetrically back to $q_i$. The radial component is at most $2q_i10^{-4}/x_i$. The vector norm remains below $1<b/n_i$. The two ramps together cost less than $4\cdot10^{-4}<c\log(n_i/1.29)$ in integrated acceleration, using $\log y\ge1-1/y$ for $y\ge1$. The intermediate hold consumes acceleration at a constant positive rate. Its duration can therefore be set to leave mass $1.29$ exactly.

Set $q_a=x_a^{-1/2}$, $D=q_i-q_a$, $k=1/5$, $\theta=2kt/D$ and $q=(q_i+q_a+D\cos\theta)/2$ for $0\le\theta\le\pi$. Take $x=q^{-2}$ and $w=q$. Then $a_r=\ddot x$ and $a_t=-\dot q$. The bounds $|\dot q|\le k$ and $|\ddot x|\le6k^2+4k^2/D$ imply the thrust constraint. The derivative of $\dot x$ has the sign of $3B+A\cos\theta-2B\cos^2\theta$, where $A=(q_i+q_a)/2$ and $B=D/2$. This concave quadratic is negative at $-1$ and positive at $1$, so $\dot x$ has just one maximum. It vanishes at both ends and is at most $2k$. Hence $\int|\ddot x|dt\le4k$. The spiral cost is at most $D+4k$ by the triangle inequality.

At fixed $x_a$, brake from $q_a$ to the first transverse speed in improved.json with slope $-1/2$. The duration is less than one time unit and the acceleration norm is less than $1.12$. The combined cost of spiral and braking is below $13.02$. The mass left after braking exceeds $1.04$ since $1.04\exp(13.02/62)<1.29$. The script proves this with the Taylor bound $\exp(v)\le1+v+v^2/[2(1-v/3)]$ for $0\le v<3$. A constant positive radial acceleration at the join can now consume the excess down to the required mass. All changes of acceleration at joins are permitted under measurable controls.

## Terminal maneuver

Let $T$ be the supplied duration and $M=1.0000001+b(T-t)/62.58262$. The script tests
\[
 b^2x^4-M^2[(x^2a_r)^2+(x^2a_t)^2]>0
\]
on all 4,096 pieces. As $62.58262<c$, we have $\|\mathbf a\|/c\le-\dot M/M$. Integrating backward with $n(T)=M(T)$ gives $1<n(t)\le M(t)$, hence the join mass is below $1.04$ and $u\le1$. The inner and outer radius inequalities hold strictly before exit. On the final piece $\dot x>0$ and $x(T)=1$ replace the strict outer inequality. Squaring the exit speed against the requested rational target proves a speed above 1729.775385 m/s. The reported endpoint floor is in nanometres per second. It is not a claim about the maximizer or the achievable speed after imposing a deadline.
