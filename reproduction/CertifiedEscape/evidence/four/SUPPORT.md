# A past-time inequality on the radial-rest inlet

Use the planar signed angular momentum $j$, the radial velocity $p$, $x\le1$ and the acceleration components $a_r,a_t$. Then
\[
 \dot j=xa_t,\quad \dot p=j^2/x^3-1/x^2+a_r,\qquad \|(a_r,a_t)\|\le b/n<2.
\]
The only extra information used below is that $|j(0)|=\sqrt{x_i}<5/6$. The inequality applies to *any* instant $t$ with $p(t)=0$, without regard to the number or shape of earlier passages.

Fix positive $h,k$. Put $J=|j(t)|$. If $J>5/6+2h$, then $t>h$ and the angular momentum has constant sign and magnitude above $5/6$ in the preceding window of length $h$. Reverse the orientation of the transverse component if necessary. The derivative in radius of $j^2/x^3-1/x^2$ is $(2x-3j^2)/x^4<0$ there. At every instant $t-u$ in this window
\[
 \dot p(t-u)\ge 2k j(t-u)-k^2-1+a_r(t-u),
 \qquad j(t-u)=J-\int_0^u x(t-v)a_t(t-v)\,dv .
\]
Since $p(t)=0$, integrating the first relation with weight $h-u$ gives
\[
\begin{aligned}
 1-x(t)&\ge x(t-h)-x(t)\\
 &\ge (2kJ-k^2-1)h^2/2+
  \int_0^h (h-u)[a_r-k(h-u)x a_t](t-u)\,du\\
 &\ge (2kJ-k^2-1)h^2/2-
       2\frac{(1+k^2h^2)^{3/2}-1}{3k^2}.
\end{aligned}
\]
The middle line follows by changing the order of integration. The last line uses the joint acceleration ball. Thus $J$ is at most the larger of $5/6+2h$ and
\[
 A_{h,k}(x)=\frac{k^2+1+2(1-x)/h^2+
                4\big[(1+k^2h^2)^{3/2}-1\big]/(3k^2h^2)}{2k}.
\]
Each such maximum is an upper bound. Their finite minimum is also an upper bound. The implementation uses $h=(10+3i)/100$ for $0\le i\le20$, and $k\in\{1.73,1.79,1.85,1.91\}$. Square roots are rounded up using integer operations. Each bound decreases with $x$. If $x\ge x_l$ on a segment and the bound there is $D>3/2$, the function $D^2/x^2-2/x$ decreases on the physical segment. Hence the code evaluates this expression at $x_l$ for a uniform bound on the segment. Only the physical part of the last segment, ending at one, is needed. The derivative check of the four-dimensional graph extends beyond it.

The four final domains all start above 0.945 in radius. This bound is used in the early iterations of radial confinement. The final radial-rest inlet uses the additional weighted history bounds in HISTORY.md. There is no separate radial entrance surface in these four tests. The same inlet is used for the matched affine control and for the universal affine exclusion in AFFINE.md.
