# A witness under an outward-leg time constraint

Run `python3 rational.py results/arc10.json` for the main four-dimensional comparison. The integer 10 is the horizon in hundredths of one time unit. The other arc files are independent witnesses at their indicated horizons. The search and ODE integration only suggested knots. The proof uses the decimal strings in the arc files.

Let $x$ be radius, $p=\dot x$, $w$ transverse velocity, $n$ mass in dry masses, $b$ dry thrust acceleration, $c$ exhaust speed. The angle follows from $\dot\theta=w/x$. The accelerations and throttle are
\[
 a_r=\ddot x-w^2/x+1/x^2,\quad a_t=\dot w+pw/x,\qquad
 \lambda=n\|\mathbf a\|/b,\quad \dot n/n=-\|\mathbf a\|/c .
\]
Use any direction at zero acceleration.

## Connecting the initial orbit

Let $x_i=6578.137/R$, $n_i=3228/2028$, $q_i=x_i^{-1/2}$, $x_a=0.99999999$, $q_a=x_a^{-1/2}$. The start of the two polynomial arcs has radius $x_a$, zero radial speed and $1.001<w_0<1.6965$. First reconstruct their entry mass by integrating backward. The inequality below bounds this mass by 1.04.

Start the transfer spiral with $x=q^{-2}$, $w=q$, $q=(q_i+q_a+D\cos\theta)/2$, $D=q_i-q_a$, $\theta=2kt/D$, $k=1/5$, $0\le\theta\le\pi$. This $\theta$ parameter is independent of the actual longitude. The spiral has $a_r=\ddot x$, $a_t=-\dot q$, $|\dot q|\le k$ and $|\ddot x|\le6k^2+4k^2/D$. To bound integrated cost, set $A=(q_i+q_a)/2$, $B=D/2$. The sign of $\ddot x$ is that of $3B+A\cos\theta-2B\cos^2\theta$, a concave quadratic with opposite endpoint signs. Thus $p$ starts and ends at zero with one maximum of at most $2k$. It follows that $\int\|\mathbf a\|dt\le D+4k$.

Hold $x=x_a$ while increasing $w$ from $q_a$ to $w_0$ at slope $1/4$. The program verifies on 128 slabs $[\ell,u]$ covering $[1,1.6965]$ that
\[
 (x_a^{-2}-w^2/x_a)^2+1/16 < 1.90^2,\qquad
 \|\mathbf a\|\,1.04\exp(1.90\cdot4(1.6965-\ell)/62.58)<b.
\]
It uses the maximum absolute radial acceleration at the two endpoints, and $\exp v\le1+v+v^2/[2(1-v/3)]$ for $0\le v<3$. The second test covers the exact reconstructed mass throughout the speed ramp. Since $q_i<11.86$, the aggregate cost is at most $11.86-1+4k+1.90\cdot4(1.6965-1)$. The exact mass required at the start of the spiral is less than 1.4.

To match that mass, at the launch radius ramp transverse speed down by $10^{-4}$ with slope $-1/2$, hold, then ramp symmetrically back before beginning the spiral. The acceleration magnitude is below $1<b/n_i$. The two ramps together cost less than $4\cdot10^{-4}<c\log(n_i/1.4)$. During the hold the required acceleration is constant and positive, so some finite hold gives the desired mass. This construction is permissible because only the final outward leg has a deadline.

## Two polynomial arcs

The knot fields are $x,p,\dot p,w,\dot w$. There are 384 Hermite pieces on each side of a radial rest, with quintic radius and cubic transverse speed. The checker verifies every interpolation condition and continuity of $x,p,w$ across the split. Acceleration can jump there. The second duration is exactly the required horizon. A later zero of $p$ can only shorten the final leg.

Let $\tau$ be elapsed time on the two arcs and $D_f$ their combined duration. With
$M=1.0000001+b(D_f-\tau)/62.58262$, each piece satisfies the strict polynomial inequality
\[
 b^2 x^4-M^2[(x^2a_r)^2+(x^2a_t)^2]>0.
\]
Since $62.58262<c$, we have $\|\mathbf a\|/c\le-\dot M/M$. Integrating backward from $n(D_f)=M(D_f)$ yields $1<n(\tau)\le M(\tau)$ and $\lambda\le1$. Integer polynomial arithmetic followed by an exact Bernstein conversion also gives $x>R_E/R$, $w>0$ and $x<1$ before the last piece. On that piece $p>0$ and $x(D_f)=1$. The exit speed follows by a rational square and integer square root. For $T=1/10$ the floor is 966197060574 nm/s.
