# Reusing a shorter history to improve the radial-rest bound

## Scope and input files

The four clock domains, the 256 radial slabs and the dynamics are unchanged. The tables first.json and second.json propose additional rational support rows. The first collection has 44 rows, the second has these 44 plus 124 more. Within $1/2\le r\le7/8$ a new affine majorant is allowed only if its value is no larger than that of the original plane at all four corners of the entire $(r,u)$ rectangle. The original and proposed affine functions then have this ordering on the whole rectangle. The final slab at $r=1$ is unchanged. The two-corner exclusion in AFFINE.md remains valid. The original certified affine examples remain feasible with the smaller inlet planes.

Use the definitions and proof of HISTORY.md. For a row with declared minimum radius $a$, length $h$ and cutoff $j_0$, the case $J\le j_0$ is included by the same maximum as in that proof. Suppose $J>j_0$. The old proof already gives $a\le x_*\le x(t_*-s)\le1$ for $0\le s\le h$. The additional bound is a lower estimate on the whole preceding radius as a function of $s$. We do not restrict how many earlier excursions are possible.

## A pointwise estimate for every prefix

Use a positive rational $k_0$ and let
\[
  g=(1+a+a^2)k_0^2-(1+a)/a^2,\quad
  \phi(v)=v-gv^3/6+g^2v^5/120,\quad I(v)=\int_0^v\phi .
\]
The checks give $0<gh^2<2$, so $\phi'(v)>0$, $\phi(0)=0$, $\phi'(0)=1$ and $\phi''+g\phi=g^3v^5/120\ge0$. At an arbitrary $0\le s\le h$, multiply the radial inequality with the constant $k_0$ by $\phi(s-v)$ and integrate over $0\le v\le s$ in reverse time. Write $X(v)=x(t_*-v)$, with $X'(0)=0$. Integration by parts gives
\[
 \int_0^s\phi(s-v) X''(v)\,dv
 =-(1-X(s))+\phi'(s)(1-x_*)-
 \int_0^s\phi''(s-v)(1-X(v))\,dv .
\]
For the angular term substitute $j(t_*-v)=J-\int_0^v X(l)a_t(t_*-l)\,dl$ and exchange integrals. The two acceleration components have coefficients $\phi(s-v)$ and $-2k_0I(s-v)X(v)$. Omitting the nonpositive term involving $\phi''+g\phi$ in the upper bound on $1-X(s)$ and using the upper bound $b$ on acceleration gives
\[
 X(s)\ge 1-(1-a)\phi'(s)+(2k_0j_0-k_0^2-1)I(s)
   -b\int_0^s\sqrt{\phi(v)^2+4k_0^2 I(v)^2}\,dv.
\]
Write $z=v^2$, $\phi(v)=v H(z)$ and $I(v)=v^2J_\phi(z)/2$. The square root is at most $v[1+H(z)^2+k_0^2z J_\phi(z)^2]/2$ by the arithmetic-geometric mean inequality. The right side minus $a$ is therefore bounded below by the polynomial $s^2 P(s^2)$ returned by advantage in lift.py.

Set $w=1-s/h$ and $Z=w^2$. The extra row stores a rational polynomial $f$ in the variable $1-Z$. We check by Bernstein signs
\[
 h^2P(h^2(1-w)^2)\ge(1+w)^2 f(1-w^2),\qquad f\ge0 .
\]
These are polynomial tests on the entire interval, including both endpoints. Multiplication by $(1-w)^2$ gives the new bound
\[
 X\ge a+\delta(Z),\qquad \delta(Z)=(1-Z)^2 f(1-Z).
\]

## Insertion in the longer history

The main support calculation permits the variable $k=k(Z)$. For fixed $k$ the coefficient of $1-X$ in the radial comparison is at least $(1+X+X^2)k^2-(1+X)/X^2$. Its derivative in $X$ is at least $(1+2a)k^2+3$ on $[a,1]$. Thus the following increased coefficient can be used in the test on the weight $\Phi$,
\[
 g_{\rm new}=(1+a+a^2)k^2-(1+a)/a^2+\delta(Z)[(1+2a)k^2+3].
\]
The assertions in augmented in lift.py test the full polynomial inequalities with this coefficient. Both the smaller and the larger history lengths are retained in the argument. There is no assumption that the spacecraft crosses the outer sphere at the initial endpoint of either window.

Finally $T\le0.12$ implies $0\le n_*-1\le0.032 T\le0.004$ after normalization. In the previous lever-arm test one can replace 1.008 by 1.004. With $\xi=bs/62.583$ the reciprocal is bounded above by
\[
 \frac1{n_*+bs/c}\le
 1-\xi+\xi^2-\xi^3+\xi^4
 -(n_*-1)(1-0.004-0.064s).
\]
Indeed subtract the reciprocal with the larger denominator from that at $n_*=1$. The product of the two reciprocal factors is at least $1-0.004-0.064s$ since $bs/c\le0.032s$ and $1/(1+v)\ge1-v$ for $v\ge0$. This gives the improved rational mass slope. The slab conversion to affine energy, incidence tests and verification procedure now follow HISTORY.md unchanged.

The code that selects a proposal is outside the proof. Only the exact row inequalities and subsequent graph checks authorize a numerical result.

