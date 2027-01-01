# Math 3 · MATLAB

**Ctrl+click** [Math3.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/Math3.m) → **Run**. Choose **subject → topic → task** in the same window.

- **[[Laplace-MATLAB-Guide|Laplace Transform]]** · [[Laplace - Math 3 - Formula Sheet|Formulas]] · 26 tasks available
- **[[Fourier-MATLAB-Guide|Fourier Transform]]** · [[Fourier - Math 3 - Formula Sheet|Formulas]] · 19 tasks available · FT1–FT8
- **[[Vector Calculus-MATLAB-Guide|Vector Calculus]]** · [[Vector Calculus - Math 3 - Formula Sheet|Formulas]] · 16 tasks available · VC1–VC7
- **General → Symbolic algebra → Rewrite expression** · Enter a formula, equation, time pieces or vector. Use **Preview** to check the math. **Solve** shows the input, result and copyable MATLAB commands.
- **General → Symbolic algebra → Plot 2D function** · Enter a function, select a range and press **Solve**. **Expression** shows what MATLAB read. **Graphs** lets you zoom and compare curves.
- **General → Symbolic algebra → Plot parametric curve** · Enter `[cos(t),sin(t)]` or `[cos(t),sin(t),t]` for a 2D or 3D path. Reverse the limits to reverse travel.
- **General → Symbolic algebra → Plot 3D surface** · Enter `z=x^2-y^2` or `[cos(u),sin(u),v]`. Inner limits may depend on the first variable.
- **General → Symbolic algebra → Plot implicit 2D / 3D** · Enter `x^2+y^2=4` or `x^2+y^2+z^2=4`. Set z limits to extend a planar equation into 3D.

**FT7 · Fourier Transform → Discrete Fourier** · Choose **DFT from samples** or **Inverse DFT from spectrum**. Keep the default **Method** for written steps and an automatic numerical check, or select **FFT** or **IFFT** if requested. Enter the row and press **Solve**. **Answer** shows the result and commands. **Copy result... → MATLAB code** copies them. No Command Window needed.

**FT8 · Discrete Fourier** · Choose **Nyquist and aliasing** to check a sampling rate or **Estimate and compare F(w)** to estimate a continuous spectrum from samples, a formula or a raw DFT.

**Copy result…** · Choose the expression to put on the clipboard, then paste it into a compatible field. Carry over the support, ROC and excluded values separately. Switch back to an unchanged task to see its solution again. Editing the input clears the old result.

**Checks** · Correct means verified, Incorrect means a discrepancy was established. Numerical agreement is evidence at sample points only. Inconclusive means check the result by hand. Keep the mathematical reasoning from **Working** when writing up your solution.

> [!tip]- General · Plotting
> Write one function per line to compare curves, or give each line an interval for one piecewise function. Try `1+cos(3*t), abs(t) <= pi`, `t+2, -2 <= t < 1` or `t+2 | -2 | 1`. Gaps are zero. Use numbers or constants such as `-2*pi` and `2*pi` for the plot limits. Give extra parameters values like `a=2, T=pi`.
>
> **Auto** keeps real signs and defaults to magnitude for complex curves. **Show** also offers phase, real and imaginary parts, and dB. For **Laplace**, `s` is sampled at $s=\sigma+j\omega$ with $\sigma=0$ by default. Choose **Real s** to set $\omega=0$ instead. A plot alone cannot establish the ROC. For FT6, try the **Compare · input and output** preset.

> [!tip]- General · Curves and surfaces
> **Preview** checks formulas and limits. **Solve** samples real points. **Expression** shows the inputs. Set constants such as `a=2` in **Parameters**. For separate curve or surface pieces, leave the first pair of limits blank. Write one row per interval, e.g. `[t,t^2], -1 <= t < 0` or `[t,t] | 0 | 2`. Use the first coordinate in intervals, e.g. `x+y, abs(x) <= 1`. Gaps stay empty. The implicit plot needs a continuous equation crossing zero. Tighten the range for small features and check exclusions by hand.
> - **2D ellipse**, **3D helix**, **2D path in pieces** · Try `[2*t,sin(t),cos(t)]` from `0` to `2*pi`.
> - **Height over a region**, **Saddle**, **Parametric cylinder**, **Parametric sphere** · Try `z=x*y` with x from `0` to `1` and y from `x^2` to `x`.
> - **2D ellipse**, **3D ellipsoid**, **3D vertical plane** · Try `x^2+y^2=1` with z from `0` to `3` for the cylindrical wall.

> [!tip]- General · Forms and inputs
> Keep the input and change **Output form**. **Expand fraction** expands top and bottom separately. **Reduce fraction** cancels common factors. **Combine fractions** gives one denominator. **Partial fractions** splits a rational expression in the chosen variable. **Real + imaginary** shows the result and both coefficients.
>
> Try `G(s)=(2*s+5)/((s+1)*(s+3))`, `F(w)=1/(2+j*w)`, `(x+y)^2=(z+1)^2` or `[x*y,x*z,y*z]`. Equations are rewritten on each side. Vectors and small matrices are rewritten entry by entry. This tool does algebra only. Keep the original domain and any ROC.
>
> Leave both optional boxes blank for automatic variable selection and complex $s$ only. To change the complex names, list them, e.g. `s,z`. All remaining variables are real. Use `exp(t)` and `sinc(t)` for $e^t$ and $\sin(t)/t$. For separate time pieces, use one per line, e.g. `t+2, -2 <= t < 1`, `t+2 | -2 | 1` or `1-abs(t), abs(t) <= 1`. Each piece keeps its interval.

For the lecture calculators, replace the demo → **Solve** → check **What MATLAB read**. Switching subjects keeps your inputs and text size while the window stays open.

To commit: 
git add -- '*.m' ':!Math3-WIN-*.m'
git commit -m "Added FT4 calculator"
git push
