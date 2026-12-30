# Fourier Transform · MATLAB

[[MATLAB-Guide|All subjects]] · [[Fourier - Math 3 - Formula Sheet|Formulas]]

**Ctrl+click** [Math3.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/Math3.m) → **Run** → **Fourier Transform**.

**Piecewise time signals** · Enter one `formula, condition` per line, e.g. `t+2, -2 <= t < 1`. Press Enter for the next piece. Unlisted times are zero.

`1-abs(t), -1 <= t < 1` and `1-abs(t) | -1 | 1` both use $[-1,1)$. The condition in `1-abs(t), abs(t) <= 1` includes both endpoints. Use `<` on one side of a shared boundary.

| FT1–FT8 · Topic → task | Enter | Result | Main limit |
| --- | --- | --- | --- |
| Continuous Fourier → Transform by intervals | One `formula, condition` per line, cutoff or `Inf`, optional F | Exact FT, signed area, symmetry, inverse integral, pulse zeros and plots | Real signals. Each term is a polynomial through degree 2 times an exponential. Tails must decay. |
| Continuous Fourier → Cartesian spectrum | F(w), plot limit, optional real and imaginary parts | Real and imaginary coefficients, symmetry and plots. **Working** shows the conjugate, products, $j^2$ and collected terms for short complex fractions. | Ordinary spectra only. Enter Im without j. |
| Continuous Fourier → Polar spectrum | F(w), plot limit, optional magnitude and phase | Exact magnitude, phase in rad, intercepts and plots | Ordinary spectra finite at zero. Phase is undefined at zeros. |
| Continuous Fourier → Linearity | Whole sum in `t`, one term per line or pieces, optional F | FT of each term, total and signed area | Up to 16 terms for sums of decaying exponentials and centred pulses. |
| Continuous Fourier → Apply properties | Box 1 takes F(w), f(t) or pieces. Box 2 takes the target expression. | Named rules, substitutions, exact spectrum and plots | Up to 12 steps and 8 expanded terms. Use duality first in each term that needs it. |
| Continuous Fourier → Inverse by shifts | G(w), leave auto or choose a rule, optional g(t) as a formula or pieces | Identifies the shifts, recovers the signal and its support | Up to 8 supported sinc or exponential terms, including after partial fractions. |
| Continuous Fourier → ODE by differentiation | Whole equation, e.g. `2y'+7y=3u`. Leave box 2 blank. Optional H | Transformed equation, frequency ratio and residual | Real constant coefficients through order 6. No initial values. |
| Continuous Fourier → Generalized transforms | Whole f(t) or pieces, plot limit, optional F(w) | FT, real and imaginary parts, impulse weights, plots | Up to 16 terms from the families below. No products of distributions. |
| Continuous Fourier → Signal classification | A formula in `t` or one `formula, condition` per line. Optional plot range in s | Signal type, parity, real and imaginary parts of F by symmetry, sine or cosine terms | Up to 16 pieces. Predicts symmetry. Use a transform task for the full formula. |
| Continuous Fourier → Energy and power | `f(t)` or pieces, optional period, E and P | Total energy, average power and class | Use a repeating formula or finite pieces for one cycle. Gaps count as zero. |
| Continuous Fourier → Parseval and energy density | `f(t)`, pieces or `F(w)`, plot limit, optional density and E | Energy spectrum, total energy and Parseval check | Finite energy only. Given spectra lack an independent time check. |
| Continuous Fourier → Convolution and product | Two signals (pieces allowed in both) or two spectra, operation, optional output FT | Output spectrum and the corresponding theorem | Time result when a supported inverse or interval overlap is available. Given spectra assumed valid. |
| Continuous Fourier → ROC and FT existence | `f(t)`, pieces or `G(s)` with support, optional interior σ | Bilateral LT, ROC plot and FT if absolutely convergent | Proper rational G(s), reduced order 0–4. Auto assumes causal G(s). |
| Continuous Fourier → FT of impulse response | Causal G(s) or ODE at rest, optional G(jw) | Poles, ROC, h(t), FT by definition and by substitution, Cartesian parts | Real numeric proper rational system, reduced order ≤4. Direct integration needs supported tails. |
| Continuous Fourier → Frequency response | Same model, optional tone, time pieces or U(w), system transformation and plot limit | Gain, phase, DC and high-frequency limits, steady output or output spectrum | Same model limit. Positive T = RC for a first-order filter alone. Up to 16 numeric tone or DC terms. |
| Discrete Fourier → DFT from samples | Real or complex row, or f(t) with T and N. Optional k and proposed X | DFT by definition or MATLAB FFT, checks and code | Starts at zero. Physical frequencies require T or fs. |
| Discrete Fourier → Inverse DFT from spectrum | Raw complex row starting at DC. Optional n, T and proposed x | IDFT by definition or MATLAB IFFT, checks and code | Requires complex coefficients including phase. Magnitude alone is insufficient. |
| Discrete Fourier → Nyquist and aliasing | Band edge, sampling rate or interval, optional tone and proposed alias | Nyquist rate and interval, sampling regime and folded cosine frequency | A single tone cannot establish the bandwidth of a whole signal. |
| Discrete Fourier → Estimate and compare F(w) | Samples, f(t) with N, or raw X[k]. Enter T or fs and optional F(w) | Continuous FT estimates, comparison table and plots | Starts at zero. A finite record alone cannot identify the original signal uniquely. |

> [!tip]- FT8 · Nyquist and aliasing
> Enter the **band edge** $f_m$ (upper frequency limit), then the **sampling rate** $f_s$ or interval $T$. Leave the edge blank if unknown or enter `Inf` for unbounded bandwidth. Leave sampling blank for the Nyquist threshold alone.
>
> The optional **tone** and **proposed cosine alias** use the same units as the edge, **Hz** or **rad/s**. Choose the sampling units separately from **Rate (Hz)**, **Interval (s)** or **Rate (rad/s)**.
>
> | Example | Band edge | Sampling | Tone |
> | --- | --- | --- | --- |
> | Demo | 18 Hz | 50 Hz | 13 Hz |
> | Aliasing - folded tone | 34 Hz | 40 Hz | 33 Hz |
> | Nyquist - boundary | `12*pi` rad/s | `1/12` s | Blank |
>
> Use the strict course condition $f_s>2f_m$ for ideal recovery. At equality the copies touch and a tone at the edge can lose phase information.
>
> [[FT8 - Sampling, Aliasing and the Nyquist-Shannon Theorem (corrected).pdf#page=6|Spectral copies p. 6]] · [[FT8 - Sampling, Aliasing and the Nyquist-Shannon Theorem (corrected).pdf#page=10|Aliasing pp. 10–11]] · [[FT8 - Sampling, Aliasing and the Nyquist-Shannon Theorem (corrected).pdf#page=12|Nyquist pp. 12–15]] · [[Table of Formulas_Math3 2026.pdf#page=13|Teacher p. 13]].

> [!tip]- FT8 · Estimate and compare F(w)
> Choose **DFT by definition + FFT check** or **FFT - MATLAB fft(x)** for samples or a formula. For a full complex DFT starting at DC, select **Use given raw DFT X[k]**. Paste the unscaled row from **DFT from samples → Copy result... → Spectrum X[k]**.
>
> Enter the data, optional zero-based `k`, then `T` in seconds or `fs=20` for 20 Hz. Leave **F(w)** blank for estimates only, or paste it from **Transform by intervals → Copy result... → F(w)**. Set **N** only for a time formula. The optional answer checks your $T X[k]$.
>
> Presets replace the inputs and keep **Method**. Select DFT or FFT for these examples.
>
> | Preset | Time formula | k | T (s) | Known F(w) | N |
> | --- | --- | --- | --- | --- | --- |
> | Sampling - damped pulse | `3*exp(-4*t), t >= 0` | `0,1` | `1/20` | `3/(4+j*w)` | 8 |
> | Sampling - finite gate | `2, 0 <= t < 1` | `0,2` | `1/4` | `2*exp(-j*w/2)*sinc(w/2)` | 8 |
>
> Sampling starts at $t=0$ with $H(0)=1$. Course `sinc(x)` means $\sin(x)/x$ with value 1 at zero. Use **Preview** to check grouping before **Solve**.
>
> **DFT matches FFT** checks the discrete calculation. For the continuous approximation, open **Working → Lecture bins**. Percentage error compares magnitudes and is undefined for a zero reference.
>
> **Graphs → Magnitude by k** uses $\omega_k=k\Delta\omega$. **Magnitude by signed frequency** uses $\omega_k=(k-N)\Delta\omega$ for $k>N/2$. With 16 samples, bin 15 sits one step left of zero. Compare the orange estimate $T\lvert X[k]\rvert$ with the teal reference $\lvert F(\omega_k)\rvert$ at that frequency.
>
> [[FT8 - Sampling, Aliasing and the Nyquist-Shannon Theorem (corrected).pdf#page=17|FT estimation pp. 17–18]] · [[Table of Formulas_Math3 2026.pdf#page=12|Teacher p. 12]] · [[Table of Formulas_Math3 2026.pdf#page=13|p. 13]]. [[FT8 - Practice.pdf#page=1|Practice p. 1]] repeats [[FT8 - Sampling, Aliasing and the Nyquist-Shannon Theorem (corrected).pdf#page=24|slide 24]]. Attempt it once. [[FT8 - Sampling, Aliasing and the Nyquist-Shannon Theorem (corrected).pdf#page=29|Slide 29]] has two short conversion questions.

**FT7 · Choose the method** · Under **Discrete Fourier**, pick the task, select **Method** above the first input, enter your data and press **Solve**. You can switch methods and press **Solve** again using the same inputs.

| Question asks for | Task | Method |
| --- | --- | --- |
| DFT by definition or exact bins | DFT from samples | **DFT by definition + FFT check** (default) |
| FFT in MATLAB | DFT from samples | **FFT - MATLAB fft(x)** |
| Inverse DFT by definition or exact samples | Inverse DFT from spectrum | **IDFT by definition + IFFT check** (default) |
| Inverse FFT in MATLAB | Inverse DFT from spectrum | **IFFT - MATLAB ifft(X)** |

**By definition** · Use **Working** for the sum and written steps. With numerical data, **Checks** automatically compares your result with MATLAB’s FFT or IFFT. **FFT / IFFT** runs the selected MATLAB function directly with numerical data, skips symbolic sums and checks that transforming back recovers the input.

**Answer** shows the result and the MATLAB commands using the actual samples or spectrum. **Copy result... → MATLAB code** copies the commands if you need to show them. The calculator runs the calculation for you. No Command Window needed.

> [!tip]- FT7 · Inputs and editable presets
> Enter a vector like `[3, 0, -2, 1]` or `[1+j, exp(j*pi/3), sqrt(2)]`. Use commas and explicit products. **T (s) or fs=Hz** accepts `1/100` or `fs=100`. To check your answer, enter the full row in natural order or just the selected entries in the order requested.
>
> **Show k** or **Show n** takes zero-based indices like `0,2` (up to 32 entries) or `all` for $N\leq32$. Leave blank for all entries through $N=8$ by definition or $N=32$ with FFT/IFFT. For longer rows, the defaults show the first two or first eight respectively. **Working** gives the full row.
>
> For **DFT from samples**, leave N blank for a row. To sample a formula enter N and T. The first point is at zero. Use `t+2, -2 <= t < 1` or `t+2 | -2 | 1`. A closed endpoint such as `abs(t) <= 1` matters at a sample time. Unlisted points are zero. Use numeric boundaries. No point samples of impulses.
>
> **Demo** and presets replace the input boxes and keep your selected **Method**. All five presets are editable and use different data from the lecture exercises.
>
> | Preset | First box | Index | Spacing and count |
> | --- | --- | --- | --- |
> | DFT - complex samples | `[1+j, 2, -j]` | `0,1` | Blank |
> | Sampling - cosine | `cos(2*pi*3*t)` | `1` | `fs=24`, N = 8 |
> | Sampling - time pieces | `t+2, -1 <= t < 1` then `3, 1 <= t < 2` on a new line | `0` | `1/2`, N = 5 |
> | Inverse DFT - exponentials | `[2, exp(j*pi/3), exp(-j*pi/3)]` | `0,2` | Blank |
> | Inverse DFT - complex output | `[0, 4*j, 0, 0]` | `1` | `1/80` |

> [!check]- FT7 · Steps, checks and slide references
> By definition, **Working** uses a negative sign forward and a positive sign plus $1/N$ for the inverse. Keep the written calculation when the question asks for explicit steps. The coefficient at index $k$ is MATLAB entry $k+1$.
>
> **Copy result... → Spectrum X[k]** copies the full raw row to paste into the inverse task. Use **Samples x[n]** for the other direction. Transfer the time spacing separately.
>
> For real time samples check conjugate symmetry. Check DC against the sum and compare energies using the factor $1/N$. **Graphs** samples the finite DTFT curve densely for display. Only the marked bins are DFT entries. Phase is omitted near numerical zero. A finite record cannot prove that the original signal was free of aliases. The signed frequency grid uses positive Nyquist for even N.
>
> **Limits** · By definition, the complete numeric-input row is exact through $N=12$ and numerical above it. Selected sums stay symbolic. Above 32 points the display gives the finite sum and rounded value. Use the definition for symbolic vectors with parameters such as `A`, `a` or `phi` (up to 32 entries). Use numbers for FFT/IFFT, numerical checks and graphs. Time formulas allow up to 4096 samples.
>
> **Offline** · Keep DiscreteFourier.m and FourierTransform.m with Math3.m. The calculator requires Symbolic Math Toolbox.
>
> [[FT7 - Discrete Fourier Transform and FFT.pdf#page=6|Signal and spectrum p. 6]] · [[FT7 - Discrete Fourier Transform and FFT.pdf#page=8|DFT p. 8]] · [[FT7 - Discrete Fourier Transform and FFT.pdf#page=19|Inverse p. 19]] · [[FT7 - Discrete Fourier Transform and FFT.pdf#page=28|Spacing pp. 28–29]] · [[FT7 - Discrete Fourier Transform and FFT.pdf#page=30|FFT p. 30]] · [[Table of Formulas_Math3 2026.pdf#page=12|Teacher p. 12]].
> [[FT7 - Practice.pdf#page=1|Practice pp. 1–3]] match lecture PDF pp. 16, 20 and 24. Page 4 contains assignment material.

> [!tip]- FT6 · Inputs and editable presets
> **FT of impulse response** · Box 1 takes the transfer or ODE. Box 2 checks your frequency transfer using `j*w`. Use **Working → Direct Fourier integral** for a definition check. Show the setup on paper whenever required. For h(t) given directly, use **Transform by intervals**. For other support use **ROC and FT existence**.
>
> **Frequency response** · Box 1 takes the system. For a finite pulse or ordinary input spectrum, compare the gain $|G(j\omega)|$ and the output amplitude $|Y(\omega)|$ in **Answer**. Leave box 2 empty for the filter alone, or enter a tone sum like `2+cos(t)+sin(3*t)`, complex phasors, a time-limited signal or a known ordinary spectrum. For tones, **Working** shows each contribution to steady state. Box 3 applies **As given** or **Replace s by 1/s** to the whole transfer. Box 4 sets the two-sided graph range in rad/s, default 10. A preset resets the whole form.
>
> | Task | Preset | Example for boxes 1 and 2 |
> | --- | --- | --- |
> | FT of impulse response | Impulse FT · ODE at rest | `y''+5*y'+9*y=2*u` · optional `2/(9-w^2+5*j*w)` |
> | | Definition · damped oscillation | `(s+4)/(s^2+6*s+25)` |
> | | ROC · axis poles | `1/(s^2+36)` |
> | | Impulse · direct path | `(s+1)/(s+6)` |
> | Frequency response | Gain and phase · filter | `1/(1+T*s)` · blank |
> | | Steady state · sinusoid | `6/(s+6)` · `2*sin(7*t+pi/4)` |
> | | Modulation · finite pulse | `4/(s+4)` · `2+cos(5*t), -1 <= t < 1` |
> | | Filtering · given spectrum | `7/(s+7)` · `U(w)=4*sinc(2*w)` |
> | | Substitution · reciprocal s | `5/(s+5)` · blank · use **Replace s by 1/s** |
>
> The FT6 tasks reuse SystemAnalysis.m and LaplaceTransform.m. Use explicit products and primes before (t). For a symbolic first-order filter use `T` or `R*C` for the positive time constant. Plots use T = 1 s. Use numeric values with an input. An impulse at time zero is shown separately. Windowed inputs use the same interval syntax as above.

> [!check]- FT6 · Checks, slides and practice
> Check that the imaginary axis lies strictly inside the ROC before using the frequency response. A direct term contributes its impulse area to the transform. For a sustained tone compare the output after transients decay. Phase is undefined at zeros. For a pulse, sum complex components before taking magnitudes. Endpoint gains alone can miss resonances.
>
> [[FT6 - Impulse Response and Frequency Response.pdf#page=7|Impulse response pp. 7–9]] · [[FT6 - Impulse Response and Frequency Response.pdf#page=24|Gain and phase pp. 24–28]] · [[FT6 - Impulse Response and Frequency Response.pdf#page=29|RC filter p. 29]] · [[FT6 - Impulse Response and Frequency Response.pdf#page=33|Spectra p. 33]] · [[FT6 - Impulse Response and Frequency Response.pdf#page=46|Physical questions p. 46]].
> [[FT6 - Practice.pdf#page=1|Practice pp. 1–3]] match lecture PDF pp. 15, 20 and 40. On p. 20 do (c) only. Check the handwritten sign on p. 19 against p. 23 after attempting it. [[Table of Formulas_Math3 2026.pdf#page=7|Teacher pp. 7–8]] · [[Table of Formulas_Math3 2026.pdf#page=10|pp. 10–11]].

> [!tip]- FT5 · Inputs and editable presets
> Type directly or load a preset **before** editing. It replaces every field and clears optional answers. Use an ordinary signal, e.g. `sgn(t)*exp(-a*abs(t))`, `piecewise(t<0,exp(2*t),2*exp(-3*t))` or one `formula, condition` per line. Unlisted times are zero. Use `j` or `i`. Impulses belong in **Generalized transforms**.
>
> | Task | Preset | Inputs in order |
> | --- | --- | --- |
> | Energy and power | Energy · piecewise signal | `t+2, -2 <= t < 1` |
> | | Power · symmetric limit | `2+3*cos(4*t)` |
> | | Periodic power · one cycle | `2*sin(3*t)+1` · `2*pi/3` s |
> | | Energy · complex signal | `j*sgn(t)*exp(-3*abs(t))` |
> | Parseval and energy density | Parseval · decaying signal | `2*exp(-3*t)*H(t)` · `12` |
> | | Parseval · complex pulse | `2+j, -2 <= t < 3` · `8` |
> | | Energy density · given F(w) | `F(w)=3/(4-j*w)` · `15` |
> | | Parseval · two tails | `exp(2*t), t < 0`<br>`2*exp(-3*t), t >= 0` · `12` |
> | Convolution and product | Convolution · two signals | `exp(-2*t)*H(t)` · `3*exp(4*t)*H(-t)` · Convolution in time |
> | | Product · time window | `2, -2 <= t < 3` · `j, 1 <= t < 4` · Product in time |
> | | Convolution · known spectra | `4/(3+j*w)` · `5/(2-j*w)` · Convolution in time · given U, V |
> | ROC and FT existence | Bilateral LT · two tails | `exp(-2*abs(t))` · From f(t) |
> | | Bilateral LT · shifted step | `exp(3*t)*H(t-2)` · From f(t) |
> | | ROC · causal system | `4/(s^2+6*s+13)` · Right-sided G(s) |
> | | ROC · left support | `(s+2)/((s-3)*(s-5))` · Left-sided G(s) |
> | | ROC · bounded strip | `1/((s+4)*(s+1)*(s-3))` · Two-sided G(s) · `0` |
>
> **Energy and power** · Leave the period blank for the symmetric limit. With a period, enter a repeating formula on the whole line or define one cycle with finite pieces. For example, `2, 1 <= t < 2` with period `3` gives average power `4/3`. Use `Inf` for an infinite E or P. If a symbolic integral or limit is undecidable, try specific parameter values.
>
> **Parseval and energy density** · Box 2 sets the graph range in rad/s. The integral covers all frequencies. Enter your squared magnitude in box 3 and total energy in box 4. **Inconclusive** can mean the frequency integral could not be verified independently.
>
> **Convolution and product** · Enter one input per box. For a product of time pieces, intersect their supports. For convolution, **Answer** can also show the time result for supported inverse products or up to eight pairs of rectangular pieces. Choose the operation in box 3 and check your output spectrum in box 4. Inside a formula `*` means multiplication. For a time product, Working sets up the frequency convolution and evaluates the equivalent time integral.
>
> **ROC and FT existence** · Leave **Support** on **Auto (causal for G(s))** for time signals or causal systems. Enter `G(s)=4` for a constant gain. To change the support choose **Left-sided G(s)** or **Two-sided G(s)**. A direct impulse contributes a constant to the transform and leaves the ROC unchanged. Enter a known interior σ only for a two-sided ROC with multiple possible strips. Without this information the strip can be ambiguous.
>
> For the transform calculations from time signals, use sums of polynomials through degree 2 times exponentials on each interval. Decaying tails are required for ordinary spectra. The ROC task also handles growing tails. Energy and Parseval also accept a scaled centred sinc on the full line, e.g. `2*j*sinc(3*t)`. Parseval uses duality for that pair. Check any generic result again when a coefficient vanishes.

> [!check]- FT5 · Checks, slides and practice
> Inspect **What MATLAB read** after each edit and Solve. For symmetry use **Signal classification**. For the combined table use **Cartesian spectrum**, **Polar spectrum** and **Parseval and energy density** with the same F(w). A proof or a requested direct integral still needs your own working.
>
> [[FT5 - Energy, Power, Parseval's Theorem and Convolution.pdf#page=5|Energy and power pp. 5–9]] · [[FT5 - Energy, Power, Parseval's Theorem and Convolution.pdf#page=20|Parseval pp. 20–22]] · [[FT5 - Energy, Power, Parseval's Theorem and Convolution.pdf#page=32|Convolution pp. 32–34]] · [[FT5 - Energy, Power, Parseval's Theorem and Convolution.pdf#page=37|LT and ROC pp. 37–42]] · [[FT5 - Energy, Power, Parseval's Theorem and Convolution.pdf#page=43|Questions p. 43]] · [[Table of Formulas_Math3 2026.pdf#page=11|Teacher p. 11]].
>
> [[FT5 - Practice.pdf#page=1|Practice pp. 1–5]] repeat lecture pp. 12, 17, 25, 29 and 30 in order. The first two titles reveal the signal class. Lecture pp. 14, 19 and 27–28 show worked answers. Practice p. 4 supplies the transforms.

> [!tip]- FT4 · Signal classification · What do I enter?
> In **Signal f(t)** type the formula, for example `(1+j*t)*exp(-t^2)`. Use `i` or `j`, `*` and `^`. **Plot to +/-** changes the graph only. Leave it empty for 6 s each way. A preset replaces both boxes.
>
> For a piecewise function enter one line per piece. Anything left out is zero.
>
> ```text
> t+3, -3 <= t < 0
> 3-t, 0 <= t <= 3
> ```
>
> You can also use `abs(t) <= T` or `|t| <= T`, a last row like `2, otherwise`, or `piecewise(t<0,exp(2*t),2*exp(-t))` with the first matching branch. Use `Inf` for infinity.
>
> **Answer** gives the symmetry relevant to the integral and flags isolated endpoint differences. **Working** compares opposite intervals and shows which Fourier terms survive. **Checks** covers absolute convergence when known. **Graphs** compares `f(t)`, `f(-t)` and `-f(t)` for the real and imaginary parts. For an exact spectrum use **Transform by intervals** or **Generalized transforms** where applicable.
>
> Use real linear arguments for `H`, `sgn` and `delta`. Put impulses with constant weights in a single formula. Use numbers if boundary order depends on parameters. Symbolic results are generic. Graphs use 1 for parameters except `w0=2`.
>
> Command window · `[a,steps,r] = FourierTransform('classification','t^3*exp(-abs(t))',8)`. Check `a.kind`, `a.parity`, `a.spectrum` and `a.integrability`. The last refers to absolute area.

> [!tip]- FT4 · Generalized transforms · Choose a preset or type directly
> Enter **Signal f(t)** in seconds. **Plot to +/-** sets the frequency range in rad/s. **Your F(w)** is optional. Loading a preset replaces all three fields, so select it before editing. The menu resets to “Load a preset...”.
>
> | Preset | Example input | Check |
> | --- | --- | --- |
> | Phasors + linearity · sin and cos | `2*cos(3*t)+sin(5*t)` | Both frequencies and complex weights |
> | 2nd shift · delayed impulse | `3*delta(t-2)-delta(t+1)` | Times, signed areas and phase signs |
> | Duality + 1st shift · DC and tone | `2+3*exp(-4*j*t)` | Zero frequency and the shifted line |
> | Signum · damping limit | `2*sgn(t)` | Both decaying tails before taking the limit |
> | Linearity · step from signum | `3*H(t-2)` | The line at zero and the principal value |
> | Duality · reciprocal | `3/(t+2)` | Sign, reflection and time shift |
> | Duality + derivative · double pole | `2/(t-3)^2` | Derivative sign and finite part |
>
> The signal box accepts sums, one term per line or ordinary pieces. Constant tails are allowed. Use real affine arguments, e.g. `delta(2*t-3)`, and `j` in complex exponentials. `dirac`, `sign` and `heaviside` also work. Give simple poles their principal value and double poles their finite part. Use **Transform by intervals** for an explicit integral of a real signal with decaying tails.
>
> In the optional answer use `delta(w-3)` for a line at 3 rad/s, `sgn(w)` for the sign and `1/(j*w)` for a principal value. **Checks** compares locations and complex weights separately from the other terms. Inconclusive means verify by hand. Graph arrows show weights. A narrow range may hide lines. With parameters, only these graphs use `w0=2` and 1 for the other symbols.
>
> Command window · `[F,steps,r] = FourierTransform('generalized','2*cos(3*t)+sin(5*t)',9)`. The rows of `r.lines` give frequency and complex weight. `r.reg` excludes impulses, and `r.re`, `r.im` include them.

> [!tip]- FT3–FT4 · Apply properties · What do I enter?
> **Use this when** you know $f(t)\leftrightarrow F(\omega)$ and want the transform of a changed signal $g(t)$. For an inverse use **Inverse by shifts**. For an equation involving input and output derivatives use **ODE by differentiation**.
>
> **Choose a preset before editing.** It fills both boxes with an example and resets the graph and answer fields. The menu returns to **Load a preset**. You can also type directly.
>
> **Example** · Given $F(\omega)=2/(3+j\omega)$, find the transform of $g(t)=f(t)\cos(6t)$.
>
> | Box | Enter | Why |
> | --- | --- | --- |
> | 1. Given F(w) or f(t) | `2/(3+j*w)` | Original spectrum before the change |
> | 2. Find the FT of g(t) | `f(t)*cos(6*t)` | The original signal multiplied by $\cos(6t)$ |
>
> Keep **Graph range +/-** as it is. It changes only the graph range. Leave **Your G(w)** blank or enter your proposed final spectrum. Press **Solve**. Check **What MATLAB read**, then **Working** for the property.
>
> **Box 1 · What information do you have?** Choose one format.
>
> | Given | Enter |
> | --- | --- |
> | A formula for $F(\omega)$ | Copy it using `w` and `j`, e.g. `2/(3+j*w)` |
> | Only the symbol $F(\omega)$ | `F` for a general result, no graph or comparison |
> | $2e^{-3t}H(t)$ | `2*exp(-3*t)*H(t)` |
> | $2e^{3t}H(-t)$ | `2*exp(3*t)*H(-t)` |
> | $2e^{-3\lvert t\rvert}$ | `2*exp(-3*abs(t))` |
> | A signum signal | `sgn(t)` or `sign(t)`, also `3*sgn(t-2)` |
> | Height 2 from $-3$ to $3$, zero elsewhere | `2, -3 <= t < 3` or `2*(H(t+3)-H(t-3))` |
>
> **Lowercase or capital?** `f(t)` means the original signal. `F(t)` means its spectrum with $\omega$ replaced by $t$. If your target has that shape, choose **Duality**. A constant factor stays outside. The first and third rows describe the same pair.
>
> **Box 2 · What changed?** Use the numbers from your question.
>
> | Asked for the FT of | Type in box 2 | Property |
> | --- | --- | --- |
> | $f'(t)$ or $f''(t)$ | `f'(t)` or `f''(t)` | Time differentiation |
> | $e^{-j4t}f(t)$ | `exp(-4*j*t)*f(t)` | First shift, rad/s |
> | $f(t-2)$ or $f(t+2)$ | `f(t-2)` or `f(t+2)` | Second shift, s |
> | $f(t)\cos(6t)$ | `f(t)*cos(6*t)` | Cosine modulation |
> | $f(t)\sin(5t)$ | `f(t)*sin(5*t)` | Sine modulation |
> | $F(t)$, the known spectrum used as a signal | `F(t)` | Duality, use a pair or `F` in box 1 |
> | A complex multiple of $F(t)$ | `F(t)*(i/3)` or `(j/3)*F(t)` | Duality + linearity |
> | $-3f(t)$ | `-3*f(t)` | Multiply amplitude |
> | $f(-3t)$ | `f(-3*t)` | Scale time |
> | $f(t-2)+f(t+2)$ | `f(t-2)+f(t+2)` | Two time shifts |
>
> For signum, choose **Duality + linearity · F(t)/C** before editing or type directly. Box 1 takes one signum term with a real linear argument. Box 2 accepts constant complex factors on either side of `f(t)` or `F(t)`. Use `i` or `j`. Shifts and time scales stay real. **Your G(w)** accepts `sgn(w)` and `sign(w)`.
>
> **Duality + linearity** applies to a scaled copy of the spectrum, e.g. `F(t)/6`. If it also has a cosine, choose **Duality + 1st shift** and use `F(t)*cos(5*t)/6`. Choose your own divisor by comparing the target to `F(t)`. The first shift moves frequency, the second shifts time. For derivatives include jumps. For a separate direct check, use **Transform by intervals**.

> [!tip]- FT1 · Transform by intervals · Editable presets
> A preset replaces the signal and cutoff and clears your optional answer. Each line in the middle column is a separate piece.
>
> | Preset | Signal | Cutoff (rad/s) |
> | --- | --- | --- |
> | Left tail | `4*exp(3*t), t < 0` | `Inf` |
> | Two different slopes | `t+2, -2 <= t < 0`<br>`2-t/2, 0 <= t < 4` | `3*pi` |
> | Displaced pulse | `A, 1 <= t < 1+2*T` | `Inf` |
> | Decaying product | `(t+2)*exp(-a*t), t >= 0` | `Inf` |
> | Triangle · absolute value | `1-abs(t), abs(t) <= 1` | `Inf` |

> [!info]- Setup and syntax
> Keep [FourierTransform.m](file:///C:/Users/lucas/OneDrive/Desktop/Obsidian%20Vault/Mathematics%203/MATLAB/FourierTransform.m) with Math3.m and the existing Laplace files. Requires MATLAB and Symbolic Math Toolbox. Runs offline.
> Replace the demo, press **Solve** and check **What MATLAB read**. Use `*`, `^`, `pi`, `exp`, `cos`, `sin`, `sinc`, `j` or `i`. Use `t` in seconds and `w` in rad/s. Where symbolic inputs are supported, `a, B, L, T, alpha, beta, tau` are positive and `A, C, D, K, b, d, phi, w0, w1, w2` are real. Use `sqrt(2)` for exact roots. An interval like `abs(t-3) <= 2` spans 1 to 5. Plots use 1 for symbols except as noted for Generalized transforms. Enter numbers for a specific plot.
> **Transform by intervals** · Give 1–16 non-overlapping pieces in time order, one per line. Semicolons also work. Use `t < 0` or `t >= 0` for tails. With pipe rows use `-Inf` and `Inf` for unbounded ends. Isolated endpoint values do not change an ordinary FT.
> A positive cutoff gives the inverse integral over both signs of frequency. `Inf` gives the full inverse. Frequency plot limits are positive and in rad/s. Time plot limits are in seconds. Keep the default unless you need a wider or narrower plot. Use Generalized transforms for impulses. For sequences and sampling switch to **Discrete Fourier**.
> **Polar spectrum** · Enter the full complex spectrum or product. **Answer** shows the magnitude and phase as functions, with any verified removable limits. For $Y=G F$, $\lvert Y\rvert=\lvert G\rvert\lvert F\rvert$. Keep sums together before taking magnitude. Use `abs`, `sqrt`, `atan`, `atan2(y,x)` and `sign` for spectral expressions. Both **Polar spectrum** and **Frequency response** show the phase function in radians. When the sign of the imaginary part is fixed on each side of zero, **Answer** gives separate arctangent formulas for positive and negative frequencies. **Working** explains the quadrant choice. At a magnitude zero the phase is undefined. Phase checks compare complex directions modulo $2\pi$ wherever magnitude is nonzero.
> **Linearity** · Type the signal, e.g. `4*exp(-5*t)*H(t) + 3*exp(2*t)*H(-t)`. Use `exp(-2*abs(t))` for a two-sided exponential and `3*(H(t+2)-H(t-2))` for a centred pulse. Overlapping terms add. The older `scale \| shape \| rate or half-width` rows still work. For rate $b>0$ in s$^{-1}$, `right` means $e^{-bt}H(t)$, `left` means $e^{bt}H(-t)$ and `both` means $e^{-b\lvert t\rvert}$. For half-width $d>0$ in seconds, `box` means 1 on $[-d,d]$ and zero elsewhere.
> Command window · `[F,steps,r] = FourierTransform('intervals','3*t+2, -2 <= t < 4','5*pi')` or `[xy,steps,r] = FourierTransform('cartesian','3/(4-j*w)',8)`. Append your proposed F or your Re and Im. Use `r.dc` at zero frequency and `xy = [r.re r.im]`.
> FT2 · `[polar,steps,r] = FourierTransform('polar','5/(2+j*w)',12)` gives [magnitude, phase]. Use `r.phase0` for the angle at zero. `[F,steps,r] = FourierTransform('linearity','5*exp(-3*t)*H(t)-2*exp(-4*t)*H(t)',12)` adds two terms. Append optional answers in the order above.

> [!example]- FT3 · Choose a property
> **Optional inputs** · For a known pair type `f(t) | F(w)`, for example `2*exp(-3*t)*H(t) | 2/(3+j*w)`. MATLAB assumes the pair is valid. Use `H(t)` or `H(w)` for a unit step.
> **Combining properties** · Write the complete expression, e.g. `f(t-2)*cos(3*t)`, `2*f(t-4)-3*f(t+1)` or `f(t)*cos(3*t)^2`. A factor `t` calls for frequency differentiation. Use `t*f(t)` or powers up to `t^6`. Earlier commands still work in order, one per line or separated by semicolons, up to 12 steps. `first -4` means `freq -4` and `second 2` means `delay 2`.
> **Inverse by shifts** · Auto identifies the nonzero shifts. Choose **first** for frequency, **second** for time, or **both** to require the corresponding match. Enter the entire spectrum, including its phase factor. The calculator can split sums and try exact partial fractions. Supported bases include scaled sinc, right-, left- and two-sided decaying exponentials and repeated linear factors. Check the support of each term.
> **ODE by differentiation** · In the first box enter `2y'(t)+7y(t)=3u(t)` or `2y'+7y=3u`. Use `y''` for the second derivative. Omit missing terms, e.g. `2y''+7y=3u`. Keep `y` on the left and `u` on the right. Leave the second box blank. Only the older coefficient lists require both boxes, highest derivative first with zeros for missing terms. The input u is arbitrary. Check the original denominator before division. This mode assumes transforms exist and does not determine stability.
> Commands · `[G,steps,r] = FourierTransform('properties','exp(-3*abs(t))','F(t)*cos(5*t)/6',12)` · `[g,steps,r] = FourierTransform('inverse','6*exp(-3*j*w)/(2+j*w)',10,'','second')` · `[H,steps,r] = FourierTransform('ode',"y''+4y'+8y=2u'+3u",12)`.

> [!check]- Checking your attempt
> FT1–FT6 use the negative exponent forward, positive inverse and inverse factor $1/(2\pi)$. The app accepts course $\mathrm{sinc}(x)=\sin(x)/x$ with value 1 at zero. Ordinary MATLAB uses `sinc(x/pi)` for that expression.
> For ordinary integrable signals check the signed area against F(0), then signs and symmetry. **Correct** means symbolic equality, **Incorrect** means an exact discrepancy. **Numerical agreement** only checks sample points. **Inconclusive** means check by hand. A shorter **Exam form**, when available, keeps the original domain and limiting values. Compare ordinary expressions by continuity at removable singularities.
> **Graphs** shows signed parts separately from magnitude. Phase is in radians and undefined at zeros. For a required proof or explicit calculation, do your own work first. Use MATLAB only as the question permits. See [[Table of Formulas_Math3 2026.pdf#page=10|teacher p. 10]] and [[Table of Formulas_Math3 2026.pdf#page=14|p. 14]].
> FT2 · **Checks** gives the zero spacing for recognised sinc and squared-sinc pulses of nonzero scale. Graphs show samples over the selected range. Narrow it for closely spaced zeros. See [[FT2 - Amplitude, Phase and Linearity.pdf#page=20|Ex. 3]], [[FT2 - Amplitude, Phase and Linearity.pdf#page=25|Ex. 4]], [[FT2 - Amplitude, Phase and Linearity.pdf#page=32|linearity]], [[FT2 - Practice.pdf|practice pp. 1–3]]. On slide 26 the two middle transforms appear in reversed order.
> FT3 · [[FT3 - Differentiation, Shifts and Duality (corrected).pdf#page=4|Time differentiation]], [[FT3 - Differentiation, Shifts and Duality (corrected).pdf#page=12|first shift]], [[FT3 - Differentiation, Shifts and Duality (corrected).pdf#page=22|second shift]], [[FT3 - Differentiation, Shifts and Duality (corrected).pdf#page=35|duality]]. See [[Table of Formulas_Math3 2026.pdf#page=11|teacher p. 11]] and [[FT3 - Practice.pdf#page=3|practice p. 3]]. Practice pp. 1–6 repeat lecture pp. 6, 7, 10, 21, 29 and 32. The last two pages are assignment questions.

> [!example]- FT4 · Lecture and practice
> [[FT4 - Dirichlet Conditions, Delta and Signum Functions.pdf#page=4|Dirichlet pp. 4–7]] · [[FT4 - Dirichlet Conditions, Delta and Signum Functions.pdf#page=10|Impulses pp. 10–12]] · [[FT4 - Dirichlet Conditions, Delta and Signum Functions.pdf#page=16|Phasors pp. 16–19]] · [[FT4 - Dirichlet Conditions, Delta and Signum Functions.pdf#page=22|Sign and step pp. 22–27]] · [[FT4 - Dirichlet Conditions, Delta and Signum Functions.pdf#page=28|Example 1 (a), (c)]] · [[FT4 - Dirichlet Conditions, Delta and Signum Functions.pdf#page=32|Tables and questions pp. 32–34]].
> [[FT4 - Practice.pdf#page=1|Practice pp. 1–7]] repeat slide PDF pp. 16, 18, 22, 23, 24, 32 and 33. Several show results. On Practice p. 6 fill the two classification columns. On p. 7 fill the three spectrum columns. [[Table of Formulas_Math3 2026.pdf#page=15|Teacher p. 15]] prints “sng” for “sgn”.

> [!example]- Lecture slides · FT1–FT8
> - [[FT1 - Fourier Transforms and Complex Spectra.pdf|FT1 · Fourier Transforms and Complex Spectra]]
> - [[FT2 - Amplitude, Phase and Linearity.pdf|FT2 · Amplitude, Phase and Linearity]]
> - [[FT3 - Differentiation, Shifts and Duality (corrected).pdf|FT3 · Differentiation, Shifts and Duality]]
> - [[FT4 - Dirichlet Conditions, Delta and Signum Functions.pdf|FT4 · Dirichlet Conditions, Delta and Signum Functions]]
> - [[FT5 - Energy, Power, Parseval's Theorem and Convolution.pdf|FT5 · Energy, Power, Parseval's Theorem and Convolution]]
> - [[FT6 - Impulse Response and Frequency Response.pdf|FT6 · Impulse Response and Frequency Response]]
> - [[FT7 - Discrete Fourier Transform and FFT.pdf|FT7 · Discrete Fourier Transform and FFT]]
> - [[FT8 - Sampling, Aliasing and the Nyquist-Shannon Theorem (corrected).pdf|FT8 · Sampling, Aliasing and the Nyquist-Shannon Theorem]]
