# Vector Calculus · MATLAB

[[MATLAB-Guide|All subjects]] · [[Vector Calculus - Math 3 - Formula Sheet|Formulas]]

**Ctrl+click** [Math3.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/Math3.m) → **Run** → **Vector Calculus**.

## VC1 · Fields and derivatives

| Topic → task | Enter | Result and limit |
|---|---|---|
| Fields and derivatives → **Field and point** | Scalar or vector, optional point $P$ | Field type, value and vector length where applicable. Use real Cartesian coordinates. |
| Fields and derivatives → **Contours and level sets** | Scalar and optional level $c$ | Equation, with geometry when recognised. Blank $c$ gives the family. A plot shows only the chosen range or slice. |
| Fields and derivatives → **Partial derivatives** | Scalar or vector, order, optional $P$ | First and pure second partials together, or a selected derivative. `x,y` means $x$ first, then $y$. |
| Fields and derivatives → **Gradient and direction** | Scalar, optional $P$ and direction $\mathbf u$ | Gradient, length and steepest directions where defined. A nonzero $\mathbf u$ gives a rate per unit length. |
| Fields and derivatives → **Potential from gradient** | Smooth vector field, optional proposed potential | Checks compatibility and tries to recover $\phi+C$. Check the domain separately, especially around holes. |

> [!tip]- Entry, checks and reusing a result
> - Run **Math3.m → Vector Calculus → Fields and derivatives** with Symbolic Math Toolbox. Use `x^2+y`, `[y,-x]` or `[x*y,y*z,z*x]`. Use the same coordinate order for $P$ and $\mathbf u$. Choose **3D** if a coordinate is implicit. Other symbols are real constants.
> - For the first four tasks use one piece per line with one common coordinate, e.g. `x+y, -2 <= x < 1`. Also accepted are `x+y, abs(x) <= 1` and `x+y | -2 | 1` (bounds on $x$). Unspecified regions have value zero. Check differentiability at joins separately.
> - **Preview** verifies the input. After your hand attempt, use **Working** for the paper steps and **Checks** for comparisons. For a single partial select the order first. For a gradient check leave $\mathbf u$ blank. With $\mathbf u$ supplied, compare the scalar rate.
> - **Copy result** can send the potential with $C=0$ to the gradient task and the gradient field to the point task. Paste it into the first box. Give parameters numerical values for graphs. **Plot +/-** sets the half-width around $P$ or the origin. 3D scalar plots show a labelled slice. Arrows use a common scale.

> [!example]- Optional presets · each selection replaces all inputs
> Edit any field after selecting a preset. The examples below show the field and the relevant choices.
>
> **Field and point**
> - **Point value - scalar** · `x^2-2*y` · P `[2,-1]`
> - **Vector and length - 2D** · `[-2*y,x]` · P `[1,2]`
> - **Vector and length - 3D** · `[y-z,z-x,x-y]` · P `[1,0,2]`
>
> **Contours and level sets**
> - **Level lines - affine** · `2*x-3*y`
> - **Level curves - shifted circles** · `(x+1)^2+(y-2)^2` · c `4`
> - **Level surfaces - spheres** · `x^2+y^2+(z-1)^2` · c `5`
>
> **Partial derivatives**
> - **Partial derivatives - vector** · `[x^2*y, y*z^2, x+z]` · order `All first and pure second`
> - **Mixed partial - scalar** · `x*exp(x*y)` · order `x,y`
> - **Second partial - at a point** · `[x*y^3,x^2-y]` · order `y,y` · P `[2,1]`
>
> **Gradient and direction**
> - **Gradient - at a point** · `x^2+3*y^2` · P `[1,-1]`
> - **Directional rate - oblique** · `sin(x)+x*y` · P `[0,2]` · u `[3,4]`
> - **Gradient - three coordinates** · `exp(x-y)*cos(z)` · P `[0,1,pi/3]`
>
> **Potential from gradient**
> - **Recover potential - 2D** · `[2*x+y,x+cos(y)]`
> - **Recover potential - 3D** · `[y+z,x+2*y,x+3*z^2]`
> - **Compatibility - test a field** · `[-2*y,x]`

> [!note]- VC1 lecture and practice pages · check after attempting
> Each pair is the same question. Cover the visible answer under Example 3.
> - [[VC1 - Fields, Partial Derivatives and Gradients.pdf#page=15|Example 3 · p. 15]] · [[VC1 - Practice.pdf#page=1|Practice p. 1]]
> - [[VC1 - Fields, Partial Derivatives and Gradients.pdf#page=33|Example 7 · p. 33]] · [[VC1 - Practice.pdf#page=2|Practice p. 2]]
> - [[VC1 - Fields, Partial Derivatives and Gradients.pdf#page=52|Example 9 · p. 52]] · [[VC1 - Practice.pdf#page=3|Practice p. 3]]
> - [[VC1 - Fields, Partial Derivatives and Gradients.pdf#page=57|Example 11 · p. 57]] · [[VC1 - Practice.pdf#page=4|Practice p. 4]]
> - [[VC1 - Fields, Partial Derivatives and Gradients.pdf#page=62|Example 13 · p. 62]] · [[VC1 - Practice.pdf#page=5|Practice p. 5]]

## VC2 · Divergence and curl

**Fields and derivatives → Divergence and curl** · Enter `[P,Q]` or `[P,Q,R]`. Both results are calculated before substituting the optional point.

| Result | Check your answer | Main limit |
|---|---|---|
| Divergence $\nabla\cdot\mathbf F$ | One scalar | Zero at one point cannot establish a solenoidal field. |
| Curl $\nabla\times\mathbf F$ | Three components. In 2D the signed $z$ component alone also works. | A magnitude loses direction. Zero at one point cannot establish an irrotational field. |

> [!tip]- Entry, checks and reusing a result
> - **Given** defaults to **Vector field F**. For **Gradient of scalar phi**, enter just $\phi$. For **Angular velocity x r**, enter a constant three-component $\boldsymbol\omega$ for $\mathbf F=\boldsymbol\omega\times\mathbf r$.
> - Use real Cartesian coordinates. Write `x*y` for a product. For pieces use one coordinate throughout, e.g. `[x*y,y], -2 <= x < 1` per line. Check joins separately.
> - **Preview** verifies component order. Enter either or both proposed results at the same point, or formulas if the point is blank. To work in stages, paste **Copy result → Gradient field** from VC1 as **Vector field F**. You can also copy the field, divergence or curl onward.

> [!example]- Optional presets · each selection replaces all inputs
> All use **Auto**, a plot half-width of `3` and blank answer checks.
> - **Divergence and curl - 3D** · Vector field F `[x*y+z, y^2-z, x*z+y]` · point `[1,-1,2]`
> - **Planar curl - signed** · Vector field F `[x^2-2*y, 3*x-y]`
> - **Gradient then divergence** · Gradient of scalar phi `x^2*y+sin(z)` · point `[2,1,pi/3]`
> - **Rotation - axis and curl** · Angular velocity x r `[1,-2,2]`

> [!note]- VC2 lecture and practice pages · check after attempting
> Each pair is the same question. Check pages refer to the lecture.
> - [[VC2 - Divergence and Curl.pdf#page=3|EM 26.3:6 · p. 3]] · [[VC2 - Practice.pdf#page=1|Practice p. 1]] · Check [[VC2 - Divergence and Curl.pdf#page=4|p. 4]], [[VC2 - Divergence and Curl.pdf#page=6|p. 6]]
> - [[VC2 - Divergence and Curl.pdf#page=17|Example 4(b) · p. 17]] · [[VC2 - Practice.pdf#page=2|Practice p. 2]] · Check [[VC2 - Divergence and Curl.pdf#page=19|p. 19]]
> - [[VC2 - Divergence and Curl.pdf#page=20|Example 5 · p. 20]] · [[VC2 - Practice.pdf#page=3|Practice p. 3]] · Check [[VC2 - Divergence and Curl.pdf#page=22|p. 22]]
> - [[VC2 - Divergence and Curl.pdf#page=33|Example 9(c) · p. 33]] · [[VC2 - Practice.pdf#page=4|Practice p. 4]] · Check [[VC2 - Divergence and Curl.pdf#page=35|p. 35]]
> - [[VC2 - Divergence and Curl.pdf#page=38|Example 11 · p. 38]] · [[VC2 - Practice.pdf#page=5|Practice p. 5]] · Check [[VC2 - Divergence and Curl.pdf#page=40|p. 40]]
> - [[VC2 - Divergence and Curl.pdf#page=43|Operator table · p. 43]] · [[VC2 - Practice.pdf#page=6|Practice p. 6]] · Check [[VC2 - Divergence and Curl.pdf#page=42|p. 42]] and [[Table of Formulas_Math3 2026.pdf#page=17|teacher’s table p. 17]]

## VC3 · Laplacian, identities and Maxwell equations

**Fields and derivatives → Laplacian and identities**

| Operation | Enter | Result and limit |
|---|---|---|
| Laplacian or div(grad phi) | Scalar field | Sum of pure second partials. Harmonic if the sum vanishes throughout the region. |
| Laplacian or Vector identity | Vector field | Componentwise Laplacian. **Vector identity** also checks both sides for a $C^2$ field. |
| curl(grad phi) | Scalar field | Curl vector, including the $z$ component in 2D. Assumes continuous second partials. |
| div(curl F) | Vector field | Scalar. A single example cannot prove the identity. |
| grad(div F) or curl(curl F) | Vector field | Vector in the original dimension. Use Cartesian coordinates. |

**Fields and derivatives → Maxwell equations**

Enter $\mathbf E$ and $\mathbf H$ as three components each in $x,y,z,t$. Use a smooth region with constant positive permittivity $\epsilon$ and permeability $\mu$.

| Result | Enter | Main limit |
|---|---|---|
| Charge $\rho$ and current $\mathbf J$ densities | Leave either source blank to find it, or enter a scalar $\rho$ and vector $\mathbf J$ to check them. | Also check magnetic Gauss and Faraday. |
| Differential law checks | Use `0` and `[0,0,0]` to test for no sources. | Tests explicit fields. Derive equations for unknown functions on paper. |

> [!tip]- Entry and checks
> - For a general 3D proof of **curl(grad phi)** or **div(curl F)**, clear the field, point and answer. For an explicit field, compare your formula or your value at the chosen point. Check piece boundaries separately.
> - To work in stages, copy **Gradient field** from **Gradient and direction** into **Divergence and curl**.
> - Blank Maxwell constants use $\epsilon_0,\mu_0$. The wave preset uses normalised units. If given $\mathbf B$, enter $\mathbf H=\mathbf B/\mu$.

> [!example]- Optional presets · each selection replaces all inputs
> **Laplacian and identities** · Auto coordinates, plot half-width `3`, no answer supplied.
> - **Scalar Laplacian** · `x^3*y-2*y^2` at `[1,2]`
> - **Harmonic test** · `exp(x)*cos(y)`
> - **Curl of a gradient** · `sin(x*y)+y*z^2`
> - **Divergence of a curl** · `[x*y^2,sin(z*x),y*z]`
> - **Vector identity** · `[x^2*y,z^2+x*y,x*z^2]`
>
> **Maxwell equations**
> - **Gauss - infer sources** · E `[x^2,y,z]`, H `[0,x,0]`, constants and sources blank
> - **Wave - check free space** · E `[cos(z-t),0,0]`, H `[0,cos(z-t),0]`, $\epsilon=\mu=1$, $\rho=0$, J `[0,0,0]`
> - **Faraday - changing flux** · E `[y,-x,0]`, H `[0,0,t]`, $\epsilon=3$, $\mu=2$, sources blank

> [!note]- VC3 lecture and practice pages · check after attempting
> Each pair is the same question. Practice p. 1 has two completed rows. Cover the answers at the bottom right of Practice p. 2.
> - [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=6|Operator table · p. 6]] · [[VC3 - Practice.pdf#page=1|Practice p. 1]] · Check [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=7|p. 7]]
> - [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=8|Combinations · p. 8]] · [[VC3 - Practice.pdf#page=2|Practice p. 2]]
> - [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=20|Example 2 · p. 20]] · [[VC3 - Practice.pdf#page=3|Practice p. 3]] · Check [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=22|p. 22]]
> - [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=27|Divergence of a curl · p. 27]] · [[VC3 - Practice.pdf#page=4|Practice p. 4]]
> - [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=29|Curl of a gradient · p. 29]] · [[VC3 - Practice.pdf#page=5|Practice p. 5]]
> - [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=30|Maxwell table · p. 30]] · [[VC3 - Practice.pdf#page=6|Practice p. 6]] · Check [[Table of Formulas_Math3 2026.pdf#page=20|teacher’s table p. 20]]
> - Lecture only · [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=18|Example 1 · p. 18]] · [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=31|Example 3 · p. 31]] · [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf#page=39|Optional vector identity · p. 39]]

## VC4 · Line integrals

**Fields and derivatives → Line integrals** · Enter the field and path in travel order. Choose **Differential** from the integral. The slides use $d\vec s$ for $d\mathbf r$.

| Result | Field and differential | Check or limit |
|---|---|---|
| Arc length or weighted length | `1` or a scalar field with **ds** | Reversing the path gives the same scalar. |
| Signed coordinate integral | Scalar with **dx**, **dy** or **dz** | Reversal flips the sign. Use **dz** in 3D. |
| Work or circulation | **F dot dr** with `[P,Q]` or `[P,Q,R]` | Scalar, signed. Match the path dimension. |
| Vector integral | Scalar with **f dr** or vector with **F cross dr** | Reversal negates the vector. Cross product requires 3D. |

> [!tip]- Paths, pieces and checks
> - **Graphs** · Where the scalar contribution can be sampled, teal adds, red subtracts and grey is zero. Orange arrows show travel. The integrand shading accounts for reversed limits. Overlapping legs can hide each other, so check the separate terms in **Working**.
> - **Graph** · For `y=x^2+1` use **From** and **To** for $x$. For `x=y^2` use $y$. For `[t,t^3,2*t]` use $t$. To name another parameter, write `r(u)=[u,u^2]`.
> - **Straight segments** · Enter consecutive vertices, e.g. `[2,0] -> [2,1] -> [0,1]`. Leave both limits blank. Repeat the first vertex to close a loop.
> - **Path pieces** · Leave both limits blank. Use one row per piece, e.g. `[t,t^2], 0 <= t < 1` then `[t,1], 1 <= t <= 2`. Use consecutive finite numerical intervals in $t$ with matching positions at joins.
> - **Field pieces** · Use one coordinate throughout, e.g. `x+y, -1 <= x < 2`, `x+y | -1 | 2` or `x+y, abs(x) <= 1`. Gaps are zero. For **F dot dr**, `y*dx+2*x*dy` also works as `[y,2*x]`.
> - **Check** · Verify endpoints and direction, then compare your single-variable integrand and each segment in **Working**. Enter a scalar or vector in **Your integral** to check the total. Use real, continuous, piecewise smooth Cartesian paths in 2D or 3D. Exclude singularities and improper integrals.

> [!example]- Optional presets · each selection replaces all inputs
> Each leaves **Your integral** blank.
> - **Arc length - helix** · `1` · `[2*cos(t),2*sin(t),t]` · **ds** · `0` to `pi`
> - **Scalar field - dy** · `x-y` · `y=x^3` · **dy** · `-1` to `2`
> - **Work - straight legs** · `[y,2*x]` · `[1,0] -> [2,3] -> [4,1]` · **F dot dr** · limits blank
> - **Circulation - closed curve** · `[-y,x]` · `[cos(t),sin(t)]` · **F dot dr** · `0` to `2*pi`
> - **Scalar field - ds** · `x^2+y` · `[t,2*t+1]` · **ds** · `0` to `2`

> [!note]- VC4 lecture and practice pages · check after attempting
> Each pair is the same question. Cover the answers at the bottom of Example 5 in both PDFs.
> - [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=11|Example 2 · p. 11]] · [[VC4 - Practice.pdf#page=1|Practice p. 1]] · Check [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=12|p. 12]] and [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=13|p. 13]]
> - [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=18|Example 5 (i)–(iii) · p. 18]] · [[VC4 - Practice.pdf#page=2|Practice p. 2]]
> - [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=29|Example 7 · p. 29]] · [[VC4 - Practice.pdf#page=3|Practice p. 3]] · Check [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=31|p. 31]] and [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=32|p. 32]]
> - [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=36|Example 9 · p. 36]] · [[VC4 - Practice.pdf#page=4|Practice p. 4]] · Check [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=38|p. 38]]
> - Lecture only · [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=14|Example 3 · p. 14]] (check [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=15|p. 15]]) · [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=16|Example 4 · p. 16]] (check [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=17|p. 17]]) · [[VC4 - Line Integrals in Scalar and Vector Fields.pdf#page=26|Example 6 (a, b) · p. 26]] (no printed solution)

## VC5 · Conservative fields and potentials

| Topic → task | Enter | Result and limit |
| --- | --- | --- |
| Fields and derivatives → **Work by endpoints** | Vector field, differential form or scalar potential $\phi$, then $A$ and $B$ in travel order | Checks the gradient and gives $W=\phi(B)-\phi(A)$ when one potential applies along the route. Use matching 2D or 3D points. |

> [!tip]- Choosing a method and checking the result
> - For just $\phi+C$, use **Potential from gradient**. For a required direct calculation, use **Line integrals → F dot dr** with the actual path. **Copy result → Vector field** transfers the components. Use the direct method for piecewise paths or fields after checking each piece.
> - **Automatic** recognises common smooth expressions on all real coordinate space. If prompted, check the original domain and verify a single differentiable $\phi$ with $\nabla\phi=\mathbf F$ on a region covering the entire path before choosing **Verified on path**. This option records your assumption. Matching partials alone can miss a hole.
> - **Graphs → 3** · For a smooth planar potential, the two routes lie on $z=\phi(x,y)$. Their common height change $\phi(B)-\phi(A)$ is the work. For a spatial field, compare the endpoint heights on Graph 2.
> - Set $B=A$ for a loop. Enter a scalar in **Your work** to check your sign. The graphs use numerical examples of paths between your points. Compare the change in $\phi$ on each path. Agreement on two paths alone cannot prove independence.

> [!example]- Optional presets · each selection replaces all inputs
> Each leaves **Your work** blank and uses **Automatic**.
> - **Recover phi and find work** · `[2*x+3*y,3*x+4*y]` · `[-1,1]` to `[2,3]`
> - **Given potential - 3D** · `x*z+sin(y)+z^2` · `[0,pi/2,1]` to `[2,0,-1]`
> - **Work - differential form** · `(2*x-y)*dx+(2*y-x)*dy` · `[1,-1]` to `[0,2]`
> - **Closed loop - potential** · `[exp(x)*cos(y),-exp(x)*sin(y)]` · `[0,1]` to `[0,1]`
> - **Test path independence** · `[y,-2*x]` · `[0,1]` to `[2,-1]`

> [!note]- VC5 lecture and practice pages · check after attempting
> - [[VC5 - Conservative Fields and Scalar Potentials.pdf#page=7|Example 1 (a–c) · p. 7]] · [[VC5 - Conservative Fields and Scalar Potentials.pdf#page=11|Example 2 (d–e) · p. 11]] · [[VC5 - Conservative Fields and Scalar Potentials.pdf#page=14|Example 3 (f–g) · p. 14]]
> - [[VC5 - Conservative Fields and Scalar Potentials.pdf#page=17|Second Example 3 · p. 17]] · [[VC5 - Conservative Fields and Scalar Potentials.pdf#page=20|Example 4 · p. 20]] repeats on [[VC5 - Practice.pdf#page=1|Practice p. 1]]. Practice p. 2 is assignment material.
> - [[VC5 - Conservative Fields and Scalar Potentials.pdf#page=23|Physical interpretation · p. 23]]

## VC6 · Bounds and Green’s theorem

| Topic → task | Enter | Result and limit |
| --- | --- | --- |
| Fields and derivatives → **Double integral** | $f(x,y)$, region or polygon, inner differential first | Region and 3D surface over $D$. Use 1 for area or a density for mass and centre. Changing the order re-slices a polygon. Rewrite explicit bounds yourself. |
| Fields and derivatives → **Triple integral** | $f(x,y,z)$, solid bounds, inner differential first | Solid, projection and contribution per column for numerical data. Use 1 for volume or a density for mass and centre. Cartesian coordinates only. |
| Fields and derivatives → **Green's theorem** | $[P,Q]$ or $P\,dx+Q\,dy$, region, order and direction | Circulation from $Q_x-P_y$. **Verify** also integrates along the boundary. Requires a closed, piecewise smooth boundary and continuous first partials on and throughout the region. |

> [!tip]- Entering the region and checking your work
> - **Green’s theorem → Graphs → 2** · Height is $Q_x-P_y$ over the orange base. Signed volume gives counterclockwise circulation. For clockwise travel flip the sign of the result once. **Check domain** keeps the boundary view only.
> - **Double integral → Graphs → 2** shows the height $f(x,y)$ over the shaded base. The orange slice follows the inner differential. Teal adds and red subtracts. The signed volume gives the integral.
> - **Triple integral → Graphs → 3** shows the first integration. For $dz\,dy\,dx$, the height is $H(x,y)=\int_{z_1}^{z_2}f(x,y,z)\,dz$. Use 1 for column thickness or density for mass per unit area. Integrating $H$ over the projection gives the total. Equal footprints combine and distinct ones have separate pages. A factored scale such as $k$ is labelled when plotting per unit $k$. Other unresolved parameters may leave only the geometry.
> - For **dy dx**, hold $x$ fixed and read $y$ from bottom to top. For **dx dy**, hold $y$ fixed and read $x$ from left to right. In **dz dy dx**, the $z$ limits may depend on $x,y$ and the $y$ limits on $x$. Split where an edge changes. Each row adds one region, so avoid overlapping interiors.
> - Enter bounds like `0 <= x <= 2, x <= y <= 3`. Also accepted are `abs(x) <= 1` and `x | -1 | 1`. For a simple polygon, give 3–16 numerical vertices in boundary order. The last edge closes automatically. The direction menu sets the sign for Green.
> - For a piecewise integrand, enter one piece per line, e.g. `x+y, -1 <= x < 2` or `x+y | -1 | 2`. Use numerical limits and breakpoints on the split coordinate. Gaps contribute zero. For **Mass and centre**, use a nonnegative density, check the mass in **Your result** and divide moments by nonzero mass.
> - Check the sketch and limit order yourself, especially for symbolic bounds. **Check domain** gives only the signed area integral. A singularity inside can invalidate Green. For separate steps, use **Copy result → Curl integrand** in **Double integral** and **Line integrals → F dot dr** for the actual path. Compare signs for the same direction.

> [!example]- Optional presets · each selection replaces all inputs
> **Your result** stays blank. Each row gives the field, bounds, order and method.
> - **Slice a polygon** · `x+2*y` · `[0,0] -> [3,0] -> [1,2]` · dy dx · Integral
> - **Area between curves** · `1` · `0 <= x <= 2, x^2 <= y <= 2*x` · dy dx · Integral
> - **Split the region** · `x+y` · `0 <= x <= 1, 0 <= y <= 2*x` then `1 <= x <= 3, 0 <= y <= 3-x` on a new line · dy dx · Integral
> - **Mass and centre - plate** · `1+x` · `0 <= y <= 1, 0 <= x <= 2-y` · dx dy · Mass and centre
> - **Volume below a plane** · `1` · `0 <= x <= 2, 0 <= y <= 2-x, 0 <= z <= 2-x-y` · dz dy dx · Integral
> - **Integrate a box** · `x*y+z^2` · `0 <= x <= 1, 1 <= y <= 3, -1 <= z <= 1` · dx dz dy · Integral
> - **Mass and centre - solid** · `k*(1+x)` · `0 <= x <= 2, 0 <= y <= 1, 0 <= z <= 3` · dz dy dx · Mass and centre
> - **Green and direct check** · `[y^2,3*x+y]` · `[0,0] -> [3,0] -> [2,1] -> [0,1]` · dy dx · Verify - counterclockwise
> - **Green - clockwise** · `-2*y*dx+x*dy` · `-1 <= x <= 1, 0 <= y <= 2` · dx dy · Clockwise
> - **Green - curved edges** · `[x-y,x*y]` · `0 <= x <= 1, x^2 <= y <= x` · dy dx · Counterclockwise

> [!note]- VC6 lecture and practice pages · check after attempting
> - [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf#page=8|Example 1 (b–c) · p. 8]] · [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf#page=13|Example 2 (a) · p. 13]] · [[VC6 - Practice.pdf#page=1|Practice p. 1]] repeats the double integral sheet.
> - [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf#page=18|Worked circle · p. 18]] · [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf#page=21|Example 3 · p. 21]] repeats on [[VC6 - Practice.pdf#page=2|Practice p. 2]]. Practice p. 3 is assignment material.
> - [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf#page=27|Example 4 · p. 27]] · [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf#page=30|Example 5 · p. 30]] · [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf#page=33|Example 6 · p. 33]] · [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf#page=36|Interpretation · p. 36]] · [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf#page=39|Extra · Example 7 · p. 39]]

## VC7 · Flux, Gauss and Stokes

| Topic → task | Enter | Result and limit |
| --- | --- | --- |
| Fields and derivatives → **Surface integral** | 1, scalar or [P,Q,R], surface, bounds and normal | Area, weighted area or signed flux. One regular graph or parametrized patch at a time. |
| Fields and derivatives → **Gauss' theorem** | [P,Q,R], box limits and normals | Compares face flux with integrated divergence, with the selected sign. Closed rectangular boxes only. |
| Fields and derivatives → **Stokes' theorem** | [P,Q,R], box limits, missing face and normals | Compares rim circulation with curl flux through the remaining faces. One open face of a rectangular box. |

> [!tip]- Orientation, checks and other shapes
> - For a graph solved for $x$, $y$ or $z$, **Positive** points toward increasing values of that coordinate. For a map in $u,v$, it means $\mathbf r_u\times\mathbf r_v$. Enter the outer bound first. Reordering bounds never changes the normal. A scalar uses the magnitude of the cross product.
> - For pieces of a field on a graph, use one row per formula such as `x+y, -1 <= x < 0` then `y, 0 <= x <= 2`. Also accepted are `y | 0 | 2` and `y, abs(x) <= 1`. Use numerical breakpoints and limits on the split coordinate. The theorem checks require one smooth field.
> - Blue arrows show normals. On an open box, follow the orange rim in **Graphs**. Reverse the normals and the rim reverses too. Check the original field for singularities. **Check domain** means smoothness still needs verification, even if a factor cancelled.
> - For other shapes use **Divergence and curl** then copy the divergence to **Triple integral** or the curl to **Surface integral**. Check separately with the original field on the surface patches or in **Line integrals** along the oriented rim. Sum pieces once. For Maxwell, hold time fixed during spatial integration.

> [!example]- Optional presets · each selection replaces all inputs
> - **Flux through a graph** · `[x,2*y,z]` · `z=2+x-y` · `0 <= x <= 2, 0 <= y <= x` · Positive
> - **Area of a patch** · `1` · `[u,v,u+2*v]` · `0 <= u <= 2, 0 <= v <= 3`
> - **Flux on a cylinder** · `[x,y,0]` · `[2*cos(u),2*sin(u),v]` · `0 <= u <= 2*pi, 0 <= v <= 3` · Positive
> - **Gauss - closed box** · `[x^2,y*z,z]` · `0 <= x <= 2, -1 <= y <= 2, 1 <= z <= 3` · Outward
> - **Gauss - inward flux** · `[x+y,y,z^2]` · `abs(x) <= 1, 0 <= y <= 3, 0 <= z <= 2` · Inward
> - **Stokes - open top** · `[-y,x,z*x]` · `0 <= x <= 2, -1 <= y <= 2, 1 <= z <= 3` · z max · Outward
> - **Stokes - open side** · `[z,x,y]` · `0 <= x <= 3, 0 <= y <= 2, abs(z) <= 1` · x min · Inward

> [!note]- VC7 lecture and practice pages · check after attempting
> - [[VC7 - Divergence Theorem and Stokes' Theorem.pdf#page=10|Gauss · Example 1, p. 10]] repeats on [[VC7 - Practice.pdf#page=1|Practice p. 1]].
> - [[VC7 - Divergence Theorem and Stokes' Theorem.pdf#page=15|Stokes · Example 1, p. 15]] repeats on [[VC7 - Practice.pdf#page=2|Practice p. 2]].
> - [[VC7 - Divergence Theorem and Stokes' Theorem.pdf#page=21|Maxwell, p. 21]] · [[VC7 - Divergence Theorem and Stokes' Theorem.pdf#page=22|Physical interpretation, p. 22]] · [[Table of Formulas_Math3 2026.pdf#page=19|Theorems, p. 19]] · [[Table of Formulas_Math3 2026.pdf#page=20|Maxwell, p. 20]]

> [!example]- Lecture slides · VC1–VC7
> - [[VC1 - Fields, Partial Derivatives and Gradients.pdf|VC1 · Fields, Partial Derivatives and Gradients]]
> - [[VC2 - Divergence and Curl.pdf|VC2 · Divergence and Curl]]
> - [[VC3 - Laplacian and Maxwell's Equations in Differential Form.pdf|VC3 · Laplacian and Maxwell's Equations in Differential Form]]
> - [[VC4 - Line Integrals in Scalar and Vector Fields.pdf|VC4 · Line Integrals in Scalar and Vector Fields]]
> - [[VC5 - Conservative Fields and Scalar Potentials.pdf|VC5 · Conservative Fields and Scalar Potentials]]
> - [[VC6 - Double and Triple Integrals and Green's Theorem (corrected).pdf|VC6 · Double and Triple Integrals and Green's Theorem]]
> - [[VC7 - Divergence Theorem and Stokes' Theorem.pdf|VC7 · Divergence Theorem and Stokes' Theorem]]
