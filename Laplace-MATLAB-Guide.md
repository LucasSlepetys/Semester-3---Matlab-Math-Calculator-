# Laplace Transform · MATLAB

[[MATLAB-Guide|All subjects]] · [[Laplace - Math 3 - Formula Sheet|Formulas]] · [[#Lecture slides|Slides]]

**Ctrl+click** [Math3.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/Math3.m) → **Run** → **Laplace Transform**.

| I need                                              | Topic                      | Main limit                                   |
| --------------------------------------------------- | -------------------------- | -------------------------------------------- |
| A transform, inverse, $Du$ or convolution           | **Signals and transforms** | Convolution takes ordinary causal signals.   |
| $x(t)$ with given initial values                    | **Differential equations** | Linear, constant coefficients, order 1 or 2. |
| $G(s)$, stability, limits, $h(t)$ or tracking error | **System analysis**        | System models start at rest.                 |
|                                                     |                            |                                              |

Choose a task → replace the demo → **Solve**. Check **What MATLAB read**. Use `*` for products, `^` for powers and `pi` for $\pi$.

**Piecewise time inputs** · One `formula | lower | upper` per line. For example, `t+2 | 0 | 1` means `t+2, 0 <= t < 1`. Conditions like `1-abs(t), abs(t) <= 1` also work. Laplace uses $t\ge0$ only.

> [!tip]- Interval rows and earlier Laplace formats
> Give each piece its own line. Avoid overlaps. Gaps are zero. Use `Inf` for an unbounded upper limit. For a repeating input stay within one period. An isolated endpoint does not change a transform. Jumps use the left and right limits.
>
> Use intervals in **Forward Laplace**, **Periodic waveform**, **Generalized derivative**, both **Convolution** signals, the **Impulse response** input and all three differential equation tasks.
>
> Ordinary time answers also accept intervals in inverse transforms, convolution, impulse response, derivatives and differential equations. Keep `time, value` for a periodic response check. To enter impulses explicitly, use `delta(t-d)` or signed event rows where supported.
>
> Earlier `start, formula` rows still work in the tasks below. A start row continues to the next start, the period end or infinity. Include zero pieces explicitly with this format.

**LT7 · Impulse response** gives $h(t)$ with a blank input. Enter $u(t)$ for $x(t)$ at rest. For $h(t)=D\delta(t)+h_r(t)$, the result includes the instantaneous part $D u(t)$ and the convolution $h_r*u$. Already have ordinary $h(t)$ and $u(t)$? Use **Convolution**.

## Find a task

> [!example]- Signals and transforms · LT1–LT4, LT7
> | Given → find | Task | Check or limit |
> | --- | --- | --- |
> | $f(t)\to F(s)$ | **Forward Laplace** | Give intervals or a formula such as `H(t-2)` or `delta(t-2)`. Count the full impulse at zero. |
> | $F(s)\to f(t)$ with partial fractions | **Inverse + working** | Use `exp(-2*s)` for a delay. Numerator degree must be lower after removing delays. |
> | $F(s)\to f(t)$ with impulses | **Inverse + impulses** | Handles equal degrees and isolated delays. No $\delta'$ terms. |
> | Repeating signal $\to F(s)$ | **Periodic waveform** | Enter $T$ and one cycle as intervals or `start, formula` rows from 0. Compare **Integrate** and **Unit steps**. |
> | Repeating impulses $\to F(s)$ | **Impulse train** | Enter $T$ and signed impulses on $[0,T)$. Count each once. |
> | Integral with $\delta\to$ value | **Sifting integral** | Enter bounds separately. Check whether endpoints count fully, halfway or zero. |
> | Switched $u\to Du$ | **Generalized derivative** | Use smooth pieces as intervals or `start, formula` rows from 0. Check jump areas. |
> | Two time signals $\to f*g$ | **Convolution** | Give intervals or formulas such as `1` for a step or sums of delayed steps for pulses. Check overlap. No impulses. |
> | Product in $s\to$ inverse | **Inverse by convolution** | Two strictly proper rational factors without delays. Leave the second blank to try a split. |
>
> Periodic parameters are positive. Graphs may illustrate them with 1. Convolution supports numerical coefficients and up to 16 switch pairs. Compare both integrals and the transform product.

> [!example]- Differential equations · LT2–LT4, LT7
> Enter the equation with `f(t)` on the right, $x(0^-)$ and, for order two, $x'(0^-)$. Use absolute $t$ in each row. Begin `start, formula` rows at 0.
>
> | Given → find $x(t)$ | Task | Check or limit |
> | --- | --- | --- |
> | Ordinary or piecewise $f$ | **Piecewise input** | Give intervals or `start, formula`. Check intervals and initial values. Includes LT2 Examples 10–11. |
> | Impulses or periodic $f$ | **Impulses or repeats** | Use intervals for ordinary pieces or `start, formula, signed area` for events. Area 0 means no impulse. Give $T$ only for repeats. |
> | $f=pu+qDu$ | **ODE with Du** | Give $p,q$ and the original $u$ as intervals or `start, formula`. Check the impulses in $Du$ and $f$. |
>
> A blank formula in the three-column mode continues the previous piece. For repeats, enter one cycle $[0,T)$ and check `time, value` at the right limit. Otherwise compare your expression for $x(t)$.

> [!example]- System analysis · LT5 · Transfer functions and blocks
> | Given → find | Task | Check or limit |
> | --- | --- | --- |
> | Equation or cascade $\to G(s)$ | **ODE to transfer** | One equation per line in signal order. Use single letters, e.g. `y'+a*y=k*u(t)`. Order up to 6. |
> | Gains → overall transfer | **Series blocks** | One gain per line. Check order and grouping. |
> | Loop → closed-loop transfer | **Negative feedback** or **Positive feedback** | Choose the summing sign. Enter return gain separately. Use `1` for unity. |
> | Lag → delayed block | **Transport delay** | Give nonnegative seconds or distance/speed and gain. Check units and exponent. |
>
> Use scalar LTI models with constant coefficients. Check the overall ratio in **Check my T(s)**. Use `G` for an unspecified block.

> [!example]- System analysis · LT6 · Stability, limits and circuits
> | Given → find | Task | Check or limit |
> | --- | --- | --- |
> | $G(s)$ → poles, zeros and stability | **Poles and zeros** | Proper rational transfer. Check multiplicities and cancelled modes. |
> | Equations → stability | **ODE to stability** | Numerical coefficients. For symbolic gains use **ODE to transfer**. |
> | $Q(s)$ → stability by minors | **Hurwitz test** | Enter the polynomial. Include one real gain for its strict stability intervals, e.g. `s^3+3*s^2+5*s+K`. |
> | $f(t)$ → initial and final values | **Limits from f(t)** | Smooth for $t>0$. Compare direct and transform limits. |
> | $F(s)$ → initial and final values | **Limits from F(s)** | Check poles of reduced $sF(s)$. No delays or impulses. |
> | $Z(s),V(s)$ → current and limits | **Series circuit** | Total impedance in ohms. Check amperes. Zero stored energy. |
>
> **Hurwitz test** · Leave the second box blank to find the ranges or enter a value such as `K=4` to classify that case too. Use polynomial coefficients in one real gain. When positivity restricts the answer, a separate line shows the positive ranges. Exclude open endpoints and check any lower-order case separately. An inconclusive range still gives the determinant tests in **Working**.
>
> For fixed coefficients use real numbers, order up to 10. Compare `stable`, `marginal` or `unstable`. The transient plots show normalized modes. Check internal cancellations separately.
>
> Limits use strictly proper rational transforms up to order 10 and positive parameters. Inverse working through order 4. Plots need numbers. Check `initial,final`, leave a slot blank to skip it or enter `invalid`.

> [!example]- System analysis · LT7 · Steady state and impulse response
> | Given → find | Task | Check or limit |
> | --- | --- | --- |
> | $G$ and reference → gain, output and error | **Steady gain and error** | Step height or strictly proper $R(s)$. Check standalone output separately from unity negative feedback. |
> | $G$ or ODE → $h(t)$ and stability | **Impulse response** | Blank input gives $h$. For output, enter intervals or a time formula such as `1` for a step. Proper $G$, reduced order up to 4. Check the full output including any direct path. |
> | Measured $h$ and model → one parameter | **Identify from h(t)** | Give $G$, ordinary $h$ and return gain $B$. Use 1 for unity negative feedback or 0 for open loop. |
>
> Use numerical coefficients except for a symbolic step height or one real unknown. Compare `gain,error` or `,error` after checking the relevant poles. Identification supports equations up to quadratic in the unknown. Check all coefficients as several fits or none may work.

> [!warning]- Exam rules
> Use **Working** to practise the derivation. Follow the exam instructions for MATLAB use and show all required reasoning on paper. LT6 Example 5 is hand-only. LT7 p. 41 allows MATLAB for definite integrals. On p. 69 show the convolution integral and the separate ODE check.

> [!info]- Setup and original scripts
> **Symbolic Math Toolbox** is required for Laplace. Calculations run locally. Keep these files together in the MATLAB folder.
>
> - **Math3.m** opens the shared window.
> - [LaplaceTransform.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/LaplaceTransform.m) · [DifferentialEquations.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/DifferentialEquations.m) · [SystemAnalysis.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/SystemAnalysis.m) handle the three Laplace topics.
> - [LaplaceTools.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/LaplaceTools.m) lets the existing commands open the same window.
>
> **Answer checks** · A symbolic identity supports **Correct**. A counterexample establishes **Incorrect**. **Numerical agreement** reports sample checks only. **Inconclusive** means the test could not settle the question. Check domains and assumptions in both cases.
>
> For direct calls, use `help LaplaceTransform`, `help DifferentialEquations` or `help SystemAnalysis`.
>
> **Backups** · Earlier calls still work through the original files. The new tools run independently of them.
>
> LT2 · [inverseLT.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/inverseLT.m) · [lt2ode.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/lt2ode.m)
>
> LT3 · [lt3periodic.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/lt3periodic.m) · [lt3impulse.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/lt3impulse.m) · [lt3ode.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/lt3ode.m)
>
> LT4 · [lt4derivative.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/lt4derivative.m)
>
> LT5 · [lt5transfer.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/lt5transfer.m)
>
> LT6 · [lt6analysis.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/lt6analysis.m)

## Lecture slides

[[LT1 - Causal Functions and the Heaviside Step.pdf|LT1 · Causal Functions and the Heaviside Step]]

> [!example]- LT2 · Time delays and the second shift theorem
> **Inverse transforms** · [[LT2 - Time Delays and the Second Shift Theorem.pdf#page=32|Example 7 (p. 32)]] · [[LT2 - Time Delays and the Second Shift Theorem.pdf#page=36|Example 8 (p. 36)]] · [[LT2 - Time Delays and the Second Shift Theorem.pdf#page=41|Example 9 (p. 41)]]
>
> **Differential equations** · [[LT2 - Time Delays and the Second Shift Theorem.pdf#page=47|Example 10 (p. 47)]] · [[LT2 - Time Delays and the Second Shift Theorem.pdf#page=55|Example 11 (p. 55)]]

> [!example]- LT3 · Periodic functions and the unit impulse
> **Periodic waveforms** · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=7|Triangle (p. 7)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=17|Piecewise wave (p. 17)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=21|Half-wave (p. 21)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=32|Square wave (p. 32)]]
>
> **Impulses and sifting** · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=41|Sketch (p. 41)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=44|Sifting (p. 44)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=48|Impulses (p. 48)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=51|Mixed input (p. 51)]]
>
> **Inverse transforms** · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=55|Inverse (p. 55)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=58|Rational inverse (p. 58)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=60|Mixed inverse (p. 60)]]
>
> **Differential equations** · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=3|Periodic response objective (p. 3)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=63|Impulse input (p. 63)]] · [[LT3 - Periodic Functions and the Unit Impulse (corrected).pdf#page=69|Mixed forcing (p. 69)]]

> [!example]- LT4 · Generalized derivatives
> **Derivative rules** · [[LT4 - Generalized Derivatives.pdf#page=5|Step and impulse (p. 5)]] · [[LT4 - Generalized Derivatives.pdf#page=7|Jump rule (p. 7)]]
>
> **Piecewise functions** · [[LT4 - Generalized Derivatives.pdf#page=8|AMEM 5.16 (p. 8)]] · [[LT4 - Generalized Derivatives.pdf#page=11|15(a) (p. 11)]]
>
> **Differential equations** · [[LT4 - Generalized Derivatives.pdf#page=14|ODE example 1 (p. 14)]] · [[LT4 - Generalized Derivatives.pdf#page=24|ODE example 2 (p. 24)]]

> [!example]- LT5 · Transfer functions and block diagrams
> **Equations at rest** · [[LT5 - Transfer Functions and Block Diagrams.pdf#page=9|Example 1 (p. 9)]] · [[LT5 - Transfer Functions and Block Diagrams.pdf#page=12|Example 2 (p. 12)]]
>
> **Transport delay** · [[LT5 - Transfer Functions and Block Diagrams.pdf#page=16|Example 3 (p. 16)]]
>
> **Series** · [[LT5 - Transfer Functions and Block Diagrams.pdf#page=19|Series rule (p. 19)]] · [[LT5 - Transfer Functions and Block Diagrams.pdf#page=22|Example 4 (p. 22)]] · [[LT5 - Transfer Functions and Block Diagrams.pdf#page=25|Example 5 (p. 25)]]
>
> **Feedback** · [[LT5 - Transfer Functions and Block Diagrams.pdf#page=35|Example 6(b), Fig. 5.46 (p. 35)]] · [[LT5 - Transfer Functions and Block Diagrams.pdf#page=38|Example 7, derivation required (p. 38)]] · [[LT5 - Transfer Functions and Block Diagrams.pdf#page=41|Servo diagram (p. 41)]]

> [!example]- LT6 · Poles, zeros and system stability
> **Equations and maps** · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=10|Example 1 (p. 10)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=13|Example 2 (p. 13)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=18|Example 3 (p. 18)]]
>
> **Transients and stability** · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=26|Pole locations (p. 26)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=30|Example 4 (p. 30)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=33|Example 5, hand only (p. 33)]]
>
> **Initial values** · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=45|Example 6 (p. 45)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=50|Example 7 (p. 50)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=53|Example 8 (p. 53)]]
>
> **Final values** · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=61|Example 9 (p. 61)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=64|Example 10 (p. 64)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=68|Example 11 (p. 68)]]
>
> **Extra · Routh–Hurwitz** · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=74|Criterion (p. 74)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=76|Example 12 (p. 76)]] · [[LT6 - Poles, Zeros and System Stability (corrected).pdf#page=79|Example 13 (p. 79)]]

> [!example]- LT7 · Steady state, impulse response and convolution
> **Gain and error** · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=6|Gain Ex. 1 (p. 6)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=7|Scaled step Ex. 2 (p. 7)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=10|Error Ex. 3 (p. 10)]]
>
> **Impulse response** · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=14|Known response Ex. 1 (p. 14)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=18|ODE Ex. 2 (p. 18)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=21|ODE Ex. 3 (p. 21)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=26|Unknown parameter Ex. 4 (p. 26)]]
>
> **Convolution** · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=30|Overlap (p. 30)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=37|Ex. 1 (p. 37)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=41|Ex. 2 (p. 41)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=48|Ex. 3, EM 21.9:2 (p. 48)]]
>
> **Inverse by convolution** · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=53|Ex. 4a (p. 53)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=55|Ex. 4b, reversed order (p. 55)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=57|Ex. 3, EM 21.9:3 (p. 57)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=62|Ex. 5 (p. 62)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=65|Ex. 6 (p. 65)]]
>
> **Output at rest** · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=68|Arbitrary input (p. 68)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=69|Ex. 7 and ODE check (p. 69)]] · [[LT7 - Steady State, Impulse Response and Convolution (corrected).pdf#page=76|Concept questions (p. 76)]]
