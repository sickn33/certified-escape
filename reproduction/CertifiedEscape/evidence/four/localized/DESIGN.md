# Localizing histories by their deficit in the acceleration support

This estimate is used only in the 96 closed slabs indexed 128 through 223 of the localized inlet, one set per horizon. The time before radial rest remains free. See HISTORY.md for the preceding window test and CLEARANCE.md for the separate rate argument. The variable $w$ in this note is a rescaled time. Let $X(w)=x(t_*-h(1-w))$, $\ell(w)$ be signed angular momentum oriented so $\ell(1)=J>0$, $m=n_*$, $0\le w\le1$. Then
\[
 X''=h^2(\ell^2/X^3-1/X^2+a_r),\qquad \ell'=h X a_t,\quad X'(1)=0.
\]
Use one closed inlet slab with $a\le X(1)\le d$, $m\in[1,1+\mu]$. The earlier necessary history proves $J\le J_+$ at radius $a$ and mass 1. We can assume $J>J_-$ by taking a maximum with $J_-$ at the end. The previous window test on $(J_-,h)$ guarantees existence of this history and $a\le X(w)\le 1$. Use $k(w)>0$, $\Phi(w)=w F(w)$, $G(w)=2\int_0^w\Phi k=w^2\bar G(w)$, $\Phi'(0)=1$, $\Phi'>0$, $A=G(1)$.

## Support deficit

Set $\mathbf v=(-\Phi,hG X)$, $R=|\mathbf v|$, $\mathbf d_X=\mathbf v/R$, $T=b/(m+\beta(1-w))$, $\beta=bh/c$, and
\[
 L=\int_0^1(TR-\mathbf v\cdot\mathbf a)\,dw .
\]
The following bound quantifies near saturation of the acceleration disk. The weight $R$ increases since $X'\ge-h^2(1-w)M$ with $M=(J_++2h)^2/a^3+1$ and the checks give $2a k F-h^2 M\bar G/4\ge0$. For throttle $\lambda$ put $B_\lambda=b/(m+\beta\int_w^1\lambda)$, $\mathbf a=B_\lambda\lambda\mathbf d$. One has $0\le B_\lambda-T\le b\beta\int_w^1(1-\lambda)$. Consequently
\[
 L\ge [b/(1+\mu+\beta)-b\beta]\int R(1-\lambda)
       +\tfrac12\int R B_\lambda\lambda|\mathbf d-\mathbf d_X|^2 .
\]
This follows from changing the order of integration and $\int_0^v R(w)\,dw\le R(v)$. The exact identity
$|\mathbf a-T\mathbf d_X|^2=(B_\lambda\lambda-T)^2+T B_\lambda\lambda |\mathbf d-\mathbf d_X|^2$
and the difference of the two nonnegative terms $B_\lambda-T$ and $B_\lambda(1-\lambda)$ bound the integral of the first square against $R$ by $b^2(1+\beta^2)\int R(1-\lambda)$. With the constants of this problem it follows that $\int R|\mathbf a-T\mathbf d_X|^2\le4L$. Use $\|f\|^2=\int_0^1 w |f(w)|^2\,dw$ below and write $e=\mathbf a-T\mathbf d_X$. Thus $\|e\|\le 2\sqrt{L/\min F}$.

## Control of the distance from a polynomial reference

Choose polynomial functions $X_0,\ell_0$ with $a_0\le X_0\le1$, $a_0\le a$, $X_0'(1)=0$, and $j_{\min}\le\ell,\ell_0\le j_{\max}$. The check encloses
\[
 |X_0''/h^2-\ell_0^2/X_0^3+1/X_0^2-T d_{X_0,r}|\le D_r,\qquad
 |\ell_0'/h-T X_0 d_{X_0,t}|\le D_t
\]
for all $w,m$. For fixed positive angular momentum $j$ in this interval the derivative of $j^2/X^3-1/X^2$ in $X$ is nonpositive, with magnitude bounded by $3 j_{\max}^2/a_0^4$. Its momentum derivative is bounded by $C=2j_{\max}/a_0^3$. The normalized direction has derivative in $X$ of magnitude at most $1/(2a_0)$. Thus $T d_{X,r},T X d_{X,t}$ have Lipschitz constants $K_r=1/a_0$, $K_t=2+1/a_0$.

For $E=X-X_0$, the equation for $E''+Q(w)E$ has $0\le Q\le3h^2 j_{\max}^2/a_0^4<6$. Hence its backward Green function satisfies $0\le H(w,v)\le v-w$ for $w\le v$. Indeed a first zero is excluded by comparison with the constant coefficient 6 (or the Dirichlet integral inequality), then concavity gives the linear bound. The homogeneous solution starting with value 1 and derivative zero at $1$ is $1-\int_w^1 H(w,v)Q(v)\,dv$, of absolute value at most 2. Integrate the momentum deviation backwards and exchange the order in the forced equation. With $d_x\ge|X(1)-X_0(1)|$, $d_J\ge|J-\ell_0(1)|$, and $K_i f=\int_w^1(v-w)^i f(v)\,dv/i!$, this gives
\[
 |E|\le 2d_x+h^2 C d_J(1-w)^2/2
 +h^2 K_1(|e_r|+D_r+K_r |E|)
 +h^3 C K_2(|e_t|+D_t+K_t |E|).
\]
In the weighted norm the Hilbert--Schmidt bounds are $\|K_1\|\le1/\sqrt{48}$ and $\|K_2\|\le1/\sqrt{720}$, by integrating $w(v-w)^{2i}/(v(i!)^2)$ on the triangle. Thus
\[
 \|E\|\le d_0+d_1\sqrt L .
\]
To obtain $d_0$ add $\sqrt 2d_x+h^2 C d_J/(2\sqrt{30})+h^2D_r/\sqrt{96}+h^3 C D_t/\sqrt{1440}$ and divide by $1-h^2(K_r/\sqrt{48}+h C K_t/\sqrt{720})$. To obtain $d_1$ divide $2h^2\sqrt{(1/48+(hC)^2/720)/\min F}$ by the same positive denominator.

## A sharper upper bound

Complete the square $j^2/X^3\ge 2kj-k^2 X^3$. The integrated radial and angular equations give
\[
 A J\le \Phi'(1)(1-X(1))/h^2+\int_0^1 \mathcal B(w,X,m)\,dw-L,
\]
where $\mathcal B=\Phi(k^2 X^3+1/X^2)+\Phi''(X-1)/h^2+T R(w,X)$. The boundary term $-(1-X(0))/h^2$ was discarded. At the reference radius bound $|\partial_X\mathcal B(w,X_0,m)|\le \epsilon w$, and everywhere use
\[
 \tfrac12\partial_X^2\mathcal B\le 3(k^2+1/a_0^4)\Phi+ b h^2 G^2/(2\Phi)\le C_2 w.
\]
The resulting excess over $\int_0^1\mathcal B(w,X_0,m)\,dw$ including $-L$ is at most
\[
 \epsilon d_0+C_2 d_0^2+\frac{d_1^2(\epsilon+2C_2d_0)^2}{4(1-C_2 d_1^2)}.
\]
This uses Cauchy--Schwarz and maximization of the quadratic in $\sqrt L$. Only a positive denominator permits the bound.

A polynomial upper bound on $R(w,X_0)$ and on $1/X_0^2$ and the secant of $T$ in $m$ allow exact integration, giving a mass-affine estimate on the whole inlet slab. The new plane is used only when the old plane dominates it at all four corners.

## Proposal ODE

For efficient discovery integrate $X_0,\ell_0$ with $k=\ell_0/X_0^3$ and acceleration $T\mathbf d_{X_0}$, imposing $\Phi''+h^2\Phi(3k^2 X_0^2-2/X_0^3)+Th^4G^2 X_0/R_0=0$ and $G'=2\Phi k$. At $w=0$ use $(X_0,X_0',\Phi,\Phi',G)=(1,0,0,1,0)$. Solve for $h,\ell_0(0)$ to make $X_0(1)$ the midpoint of the desired slab and $X_0'(1)=0$. Approximate with rational polynomials $X_0=1+w^2 X_s$, $\Phi=w+w^3 F_s$. The proposal never needs to be a solution of these equations.


## Certificate details

The rows in accepted05.json through accepted12.json give a horizon, slab index, $10^{12}h$, then integer power coefficients for $X_0,\ell_0,k,F,U$ with common denominator $10^{14}$. Both endpoints are included. Put $L_t=(1-a_T^2)/2$ for the final radius $a_T$ of the scalar iteration. On slab $j$, the left and right physical bounds $a,d$ are obtained by rounding $\sqrt{1-2 L_t (j+1)/256}$ down and $\sqrt{1-2 L_t j/256}$ up with denominator $10^{13}$. These symbols are local to this note. The extra planes are used only for $0\le m-1\le\mu=0.004$, which follows from the mass coordinate. In the previous support table, each valid line decreases with $X(1)$ and $m$ or is restricted by a constant cutoff. Its value at $a,1$ bounds $J$ throughout this slab. Take the minimum of these values for $J_+$. Use $J_-=\ell_0(1)-0.0018$, $a_0=a-0.0001$, $j_{\min}=J_--2h$ and $j_{\max}=J_++2h$. The window test in HISTORY.md is applied afresh at $J_-$.

For $w>0$ the polynomials bound $R(w,X_0)/w$ between $V=U-10^{-7}>0$ and $U$, by squaring. At $w=0$ use the continuous extension. Let $c_-=62.58262<c<62.582621=c_+$. The proof brackets $b/T$ by $1+bh(1-w)/c_+$ and $1+\mu+bh(1-w)/c_-$. Thus every term involving $T/(R/w)$ has explicit positive denominators. With $W$ equal to $w$-dependent $R(w,X_0)/w$ the three expressions to bound in absolute value are
\[
\begin{aligned}
 & X_0''/h^2-\ell_0^2/X_0^3+1/X_0^2+T F/W,\\
 & \ell'_0/h-T h w\bar G X_0^2/W,\\
 & F(3k^2 X_0^2-2/X_0^3)+\Phi''/(wh^2)+T h^2w^2\bar G^2 X_0/W.
\end{aligned}
\]
The bounds are $D_r=D_t=0.0042$ and $\epsilon=0.004$. The last expression is $\partial_X\mathcal B(w,X_0,m)/w$. The coefficient of degree zero of $\Phi''$ must vanish. The proof checks $F>3/4$, $C_2=17$ and both positive contraction denominators. The coefficients in the norm estimates do not require solving an ODE. To see the monotonicity of $R$ used earlier, differentiate $R^2$. The terms with $G$ have the sign of $2\Phi k X+G X'$, bounded below by $w[2Fka-h^2M\bar G/4]$ since $w(1-w)\le1/4$. The remaining term $2\Phi\Phi'$ is positive off zero.

For $m=1,1+\mu$, write $z=bh(1-w)/(c_+ m)$. Use
\[
 TR(w,X_0)\le (b/m)\,w U\sum_{i=0}^8(-z)^i .
\]
Indeed multiplication of the sum by $1+z$ gives $1+z^9$. Interpolate the two integral upper bounds, using convexity in $m$ of the exact integral of $TR$. The polynomial approximation to $1/X_0^2$ is accepted only after multiplying it by $X_0^2$ and checking the sign of the difference from 1. This gives
\[
 J\le\max\{J_-,J_b+J_x(1-X(1))-J_m(m-1)\}.
\]
Round $J_-,J_b,J_x$ up and $J_m$ down with denominator $10^{15}$. The angular-momentum to energy conversion and the all-corner test follow the previous inlet construction. The plane chosen on each closed slab is common to all controls.

The primary implementation deficit.py clears the denominators and uses the transformation $w=z/(1+z)$ for nonnegative $z$, with exact subdivision if needed. The independent implementation alternate_proof.py redoes the bounds in Bernstein form. In check_local.py the two implementations must agree on every returned coefficient. Both must reject changes to the radius, momentum, tangent, test slope and norm envelope. An independent comparison requires the selected plane to improve or equal the previous plane at each corner and leaves the end slab unchanged. The CUDA discovery log and the fitted ODE are not part of any sign decision.
