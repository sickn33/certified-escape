# Freeze only the high-mass part

This test disentangles a change of the upper mass layer from a change of the first layer. Use exactly the stored grid, the C09 weights and its incoming comparison. Evaluate the neural correction at $s(\min(n,1+h_g))$. The grid and the incoming comparison already stay constant for $n\ge1+h_g$. On the upper side of the breakpoint the partial derivative of the entire graph with respect to mass is zero. At fixed $(x,z)$ only the nonnegative powered increment varies with $n$, as a multiple of $1/n$. Consequently at the right face the powered test suffices for both throttle endpoints all the way to infinite mass. The lower-side mass derivative remains in the first-layer tests.

The source transformer in freeze.py isolates this right-hand test and sets the primal and differentiated neural mass derivatives to zero. The full.py transformer includes both first-layer modes as well. Each textual change requires precisely one match. The unmodified verifier sources and weights are compared bytewise with the strict composite archive by the main integrity checker. In a clean copy run

    python full.py c09 8
    python slope.py c09
    python slope23.py c09

The last argument of full.py is the number of row workers. It compiles the separate analytic, terminal and differential checks and performs the complete restricted proof. The main dispatcher also runs the right face separately. The complete proof has 2,996,666 differential nodes. Of those, 49,708 belong to the right face. The strict result is 1730.705 m/s.

The circular initial test already encloses every compactified mass, so it includes the frozen value. At exit the compactified coordinate is zero and the trace itself is unchanged. For the displaced trace the pointwise proof in QUANTITATIVE.md also carries over. At each point of the plateau take the bounds from a box containing the hinge with the same spatial point. The values and angular partials agree there. The wedge test uses $n\ge1$ throughout its lower bound for the angular factor, and an upper bound on the positive part of the mass slope which includes zero. Thus both estimates still apply. The verified displaced ceiling is 1730.588 m/s.

The script slope.py uses the actual binary64 breakpoint distance. The grid cancels from the difference between the mass secant and the dry derivative. In slope23.py the longer secant ends at $n=1.23$, so the grid contributes $(H_g-U)(1/0.23-1/h_g)$. This script evaluates both the original and the frozen network. Arb balls enclose positions and directions on each of the 1,254 outgoing pieces. A piece meeting multiple grid cells uses the hull over every meeting cell. The printed integer endpoints are in units of $10^{-8}$ of the nondimensional mass slope. Neither test divides an energy difference by the change in mass along the physical flight.

