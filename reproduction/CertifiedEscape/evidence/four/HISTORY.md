# Weighted inequalities at radial rest

These are necessary conditions for reaching a state. They use no assumption on the elapsed time since launch, the number of turns, or optimality of the preceding flight. Use the same nondimensional units as CONE.md. All tests below are rational arithmetic in history.py. A polynomial claimed nonnegative is checked by its Bernstein coefficients on the entire unit interval. The files design.py and generate.py only propose data.

Write $x_*=x(t)$, $p(t)=0$, $J=|j(t)|$ and $n_*=n(t)$. A row of past.json specifies $a,h,j_0,k,F,U$. Its estimate applies when $x_*\ge a$. We may take $J>j_0$ since the final estimate takes a maximum with $j_0$. The checks
\[
 j_0-2h>\sqrt{2/3}>|j(0)|,\qquad
 \left[1+\tfrac34 (j_0h)^2(j_0^2-1)\right]^2\ge(1+(j_0h)^2)^3
\]
with positive bracket imply that the preceding window exists, the signed momentum can be oriented positive there, and $x(t-s)\ge x_*$ for $0\le s\le h$. To see the last statement, apply the derivation of SUPPORT.md with the threshold $\sqrt{2/3}$ in place of $5/6$, $k=j_0$, and duration $s$. It gives
\[
 x(t-s)-x_*\ \ge\ \frac{s^2}{2}\left[j_0^2-1-
 \frac{4[(1+j_0^2 s^2)^{3/2}-1]}{3j_0^2 s^2}\right].
\]
The ratio is increasing by convexity. The checked inequality gives the desired sign at $h$.

## Dual weights

Let $w=1-s/h$, $z=w^2$, $\Phi(w)=w F(z)$,
$G(w)=2\int_0^w\Phi(v)k(v^2)\,dv=w^2\bar G(z)$ and $A=G(1)>0$.
Here $w,z$ are auxiliary variables. Put $g=(1+a+a^2)k^2-(1+a)/a^2$. The scalar inequality
\[
 \frac{j^2}{x^3}-\frac1{x^2}
 \ge 2kj-k^2x^3-\frac1{x^2}
 \ge 2kj-k^2-1+g(1-x)
\]
is completion of a square followed by $a\le x\le1$. The tests prove $F,k,U,g>0$, $F(0)=1$, $\Phi'=F+2zF'>0$ and the strengthened differential test below. Define $\phi(s)=h\Phi(1-s/h)$. At this stage no nonnegativity of $\phi''+g\phi$ is needed.

Integrate the radial equation against $\phi$. Integrating twice by parts and using $p(t)=0$ yields
\[
 \int_0^h\phi(s)\ddot x(t-s)\,ds
 =-(1-x(t-h))+\Phi'(1)(1-x_*)-
 \int_0^h\phi''(s)(1-x(t-s))\,ds.
\]
Substitute $j(t-s)=J-\int_0^s x(t-v)a_t(t-v)\,dv$. Changing the order of integration gives the acceleration coefficients $h\Phi(w)$ and $-h^2G(w)x(t-s)$ in the integral in $s$. The discarded boundary term is nonpositive. Write $X(w)=x(t-h(1-w))$, $R(w,X)=\sqrt{\Phi^2+h^2G^2X^2}$ and $D_\Phi=\Phi''+h^2 g\Phi$. Thus the joint acceleration ball gives
\[
 AJ\le\frac{\Phi'(1)}{h^2}(1-x_*)+
 \int_0^1\Phi(w)(k(w^2)^2+1)\,dw+
 \int_0^1\left[R(w,X)\frac{b\lambda}{n}(t-h(1-w))
 -\frac{D_\Phi(w)}{h^2}(1-X)\right]dw .
\]

## Keeping the transverse lever arm

Each row now has $a\ge0.945$. The weaker estimate of SUPPORT.md at $a$ certifies $J\le2$. Thus $\dot p\le M=(2+2h)^2/a^3+1$ and $p(t-s)\ge-Ms$. Since $X'=hp(t-s)$, the product $GX$ has derivative at least $w[2akF-h^2 M\bar G/4]$ by $w(1-w)\le1/4$. The last bracket is tested as a nonnegative polynomial. Both components of the norm $R(w,X(w))$ are now nonnegative and nondecreasing. This step permits the use of the actual lever arm even though the hull of the preceding path is unknown.

For every reverse-time prefix,
\[
 \int_0^s \frac{b\lambda}{n}(t-v)\,dv
 =c\log\frac{n(t-s)}{n_*}
 \le c\log\left(1+\frac{bs}{cn_*}\right).
\]
Integration by parts with this decreasing weight in $s$ bounds the weighted integral from above by replacing $b\lambda/n$ with $b/(n_*+bs/c)$. Normalization implies $1\le n_*\le1.008$ for $T\le1/4$, so the replacement is at least $b_{\rm lo}=b/(1.008+.032h)$. Rationalizing the norm and using $a\le X\le1$ gives
\[
 R(w,1)-R(w,X)\ \ge\ (1-X)\frac{(1+a)h^2G^2}{2wU}.
\]
The right side at $w=0$ is its continuous extension. We used $R(w,1)\le wU$. The proof checks the polynomial inequality
\[
 2U(6F'+4zF''+h^2gF)+h^4(1+a)z\bar G^2 b_{\rm lo}\ge0 .
\]
Equivalently $D_\Phi/h^2+(1+a)b_{\rm lo}h^2G^2/(2wU)\ge0$. This is precisely what permits dropping the remaining terms proportional to $1-X$.

## Exact integration

The polynomial check $U^2-F^2-h^2 z\bar G^2\ge0$ then permits the upper weight $wU(z)$. For $1\le n_*\le1.008$, $b<2$, $62.5<c<62.583$ and $\xi=bs/62.583$,
\[
 \frac{1}{n_*+bs/c}\le
 1-\xi+\xi^2-\xi^3+\xi^4
 -\frac{n_*-1}{[1+0.032(h+1/4)]^2}.
\]
This follows by subtracting the reciprocal at $n_*=1$ and bounding the two denominator factors from above. The even geometric partial sum majorizes $1/(1+\xi)$. All remaining integrals are of polynomials with rational coefficients.

Take the maximum with $j_0$ for each row and then the minimum over eligible rows. Each result bounds $J$ from above, decreases weakly with $x_*$ and with $n_*$, and exceeds $3/2$ on the tested sections. Further rows becoming eligible can only reduce the minimum. Thus $J^2/x_*^2-2/x_*$ is bounded using the momentum ceiling and the left endpoint of the physical radius interval. Only normalized flights whose last leg has length at most one quarter are used here. The scalar radial confinement proof discards the negative mass correction at the inlet while retaining the necessary ceiling $n_*\le1.008$. This condition on $n_*$ is essential in the lever-arm argument.

## Affine inlet majorants

There are 38 rational support rows. The minimum over applicable rows gives an energy bound for each inlet at radial rest. For the HJB check we need only one majorant per closed slab $r\in[\ell,h_r]$, $0\le u\le1$. In this paragraph set $x=\sqrt{1-2Lr}$ and $s=Su$. Write $A_0+D_0(1-x)-C_0(n-1)$ for a row's momentum bound before taking the maximum with $j_0$. The secant $t_0+t_1 r$ of $1/x$ has upward rational endpoints, and $\bar x$ is a rational upper bound on $x$ on the slab. The tangent at $u=1$ gives $n-1\ge S(u-S)/[20(1-S)^2]$. It follows that
\[
 J/x\le\max\{j_0(t_0+t_1 r),\, (A_0+D_0)(t_0+t_1 r)-D_0-C_0 S(u-S)/[20\bar x(1-S)^2]\}.
\]
When the tangent is negative, the subtracted lower bound on $(n-1)/x$ follows from nonnegativity. The code raises the intercept of the second plane as much as needed to cover the first at $u=1$ and both radial endpoints. This covers the slab by affinity and the sign of the mass slope. Call the resulting affine function $v$ and its endpoint extrema $v_-,v_+$. In particular $0<v_-\le v\le v_+$.

The expression
\[
 (v_-+v_+)v-v_-v_+-3f+f^3(1-2Lr)
\]
bounds $J^2/x^2-2/x$ from above. It uses a secant of $v^2$ and $2/x\ge3f-f^3x^2$ for every $f>0$. The latter follows from $(fx-1)^2(fx+2)\ge0$. The selector can use a floating score to choose any of the valid planes or the earlier constant slab bound. All three coefficients are rounded up independently since $r,u\ge0$. The interval checker subtracts the plane and encloses the difference with its derivatives in both coordinates. Verification covers the whole slab whichever plane is selected.
