# A quantitative consequence of the timed graph inequality

The strict checker establishes the inequalities of the manuscript for the original graph $B$. Here is a separate bound that uses its rate margin $\eta=10^{-3}$. It gives a lower ceiling for the same optimal-control problem. The original weights and the incoming planes do not change. There is no claim of preserving a $10^{-3}$ margin for the displaced graph.

## Clock shift

Take the upper rate on either control endpoint, multiplied by $T\sqrt{Y}$, where $Y=B+2/x$. Write $d_B=T B_y/M-T^2(1-q)B_r/L_t$. For $\widehat B=B-\delta(q)$ the expression $d_B$ is unchanged. The coast numerator increases by precisely $\delta'+d_B\delta$. The powered numerator increases by at most this amount because the squared norm inside it decreases by $4T^2\delta$, and the mass term is unchanged. The proof checks a positive lower bound on $Y-\delta-P_r^2/x^2$ even away from a contact. Consequently both new numerators are negative if
\[
  \delta'+D\delta\le\eta T\sqrt{Y},\qquad \delta\ge0,\quad D\ge\max(0,d_B).
\]

For each of the 64 roots, the strict replay supplies lower bounds for $B$ and $B_q$. Let $B_*$ and $J$ be the respective global minima of those bounds. For $i=r,y$ bound $B_i$ by adding to its affine coefficient the sum over all eight products of the input, middle and readout weights times a number in $[0,1]$. This follows from the chain rule and the two tanh slopes. Use exact binary64 weights as dyadic rationals and denote the resulting limits by $l_i,h_i$. Take
\[
 D=\max\{0,T h_y/M+(T^2/L_t)\max(0,-l_r)\},\qquad
 g=J+\min(0,l_y).
\]
The segment from $(r,0,u,0)$ to $(r,y,u,q)$ is admissible. Indeed $y\le q$ and each of the upper factors for $r,u$ decreases with the clock. Integrating along the segment gives $B\ge B_*+gq$. Thus $Y\ge2+B_*+gq$.

Set $\delta(q)=\eta T(aq+dq^2)$ with $a>0$, $d\ge0$. Check at both 0 and 1 that
\[
 [a+2dq+D(aq+dq^2)]^2<2+B_*+gq .
\]
This covers all $q$ by convexity of the left side. Check also $J>\eta T(a+2d)$ and $B_*>\delta(1)$. Now the shifted graph agrees with the inlet at clock zero and increases strictly with the clock on the face $y=0$. The graph argument applies unchanged, with the original cutoff and the new terminal energy $\max_y B(0,y,0,1)-\delta(1)$.

## Verification

The function prove in clear.py chooses rational $a,d$ with denominator $10^6$ using integer square roots. The acceptance tests themselves use only exact comparisons. It takes the larger of the unchanged cutoff and the outward-rounded MPFR terminal energy bound less the exact allowance. It rounds upward to a millimetre per second. A separate Arb calculation in audit4.py rechecks the entire terminal line after subtracting the shift. Three deliberately invalid choices of $a,d$ per run have to be rejected. Use the rows with both allowance coefficients in results/cases.csv. The columns linear_1e6 and quadratic_1e6 encode $10^6 a$ and $10^6 d$. The unshifted ceiling pairs with floor1_nm_s and the shifted ceiling pairs with floor0_nm_s. Each floor concerns the indicated family of graph tests with the same inlet as the corresponding row.
