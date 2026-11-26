# One-Dimensional Brownian Escape Under Single-Site Poissonian Resetting With Refractory Waiting

Reproducible verification code, exact rational certificates, $10^{-42}$ outward-rounded integer interval arithmetic proofs, high-precision scaling checks, discrete-space lattice validations, and vector figure generators accompanying the manuscript:

> **Xiaoyu He** and **Chencheng Bai**, *Global phase boundaries, cube-root criticality, and switching between two positive optimal resetting rates in one-dimensional Brownian escape* (2026).

---

## Model & Main Certified Results

Consider drift-free one-dimensional Brownian motion on an absorbing interval $(0, L)$ with diffusivity $D > 0$, starting position $x \in (0, L)$, active-time Poissonian resetting at rate $r \ge 0$ to a single fixed interior site $x_R \in (0, L)$, and an independent post-reset refractory waiting period of finite mean $\tau \ge 0$. In dimensionless variables

$$d = \left|\frac{2x}{L} - 1\right| \in [0, 1), \quad b = \left|\frac{2x_R}{L} - 1\right| \in [0, 1), \quad s = \frac{r L^2}{4D} \ge 0, \quad a = \frac{4 D \tau}{L^2} \ge 0,$$

the ratio of the mean exit time to the free-diffusion mean $T_0(x) = x(L-x)/(2D)$ is

$$R(d, b, s, a) = (1 + a s)\,\frac{F_d(\sqrt{s})}{B_b(\sqrt{s})}, \qquad F_d(z) = \frac{\cosh z - \cosh(dz)}{\frac{1}{2}(1-d^2)z^2}, \qquad B_b(z) = \cosh(bz).$$

Using an exact hyperbolic-cosine mixture representation and the eighth-order operator $\mathcal{L} = (\partial_z^2 - d^2)^2(\partial_z^2 - b^2)^2$ (the Eight-Zero Lemma), the paper establishes:

1. **Zero-wait global baseline ($a = 0$)**: strict monotonicity for $6b^2 \le 1 + d^2$ and strict unimodality with a unique non-degenerate positive optimal rate $s_*(d,b) > 0$ for $6b^2 > 1 + d^2$.
2. **Four-regime global cessation boundary $Q_c(d^2)$ across $d \in [0, 1)$**:
   - $0 \le d < d_t \approx 0.32522515$: exact square-root tricriticality along $Q_c(d^2) = Q_+(d^2)$;
   - $d = d_t$: higher-order critical point ($b_t \approx 0.98632442$, $a_t \approx 0.39427031$, $D_4 \approx 0.0108598989$) with cube-root vanishing law $s_{\mathrm{opt}} \sim (10080\,\delta / D_4)^{1/3}$;
   - $d_t < d < 1/\sqrt{5}$: off-origin finite-contact boundary $Q_c < \min(1, Q_+)$ where the local Landau condition $D_2 > 0$ fails (witnessed by an exact rational certificate at $(d, b, a) = (2/5, 999/1000, 81/200)$);
   - $1/\sqrt{5} \le d < 1$: purely continuous cessation ($Q_c = 1$).
3. **Coincident-site global uniqueness ($d = b$)**: for every $a \ge 0$, $R(d, d, s, a)$ has a unique global minimizer, proving that decoupling $x \neq x_R$ is strictly necessary for discontinuous transitions in drift-free 1D diffusion.
4. **Positive-to-positive rate switching with a single fixed reset site**: for every $d \ge 1/\sqrt{5}$ and $b \uparrow 1$, increasing $a$ drives a transverse first-order jump between two strictly positive optimal rates before continuous cessation, with exact near-wall scaling $s_{\mathrm{fast}} \sim (2 / (a_\infty \epsilon))^{2/3}$ ($\epsilon = 1 - b$). At $(d, b) = (0.6, 0.9999)$, outward-rounded $10^{-42}$ integer interval arithmetic certifies:
   - $a_\times \in (0.237406567249,\; 0.237406567252)$,
   - $s_{\mathrm{slow}} \in (15.70107779,\; 15.70107784)$,
   - $s_{\mathrm{fast}} \in (1918.7931880,\; 1918.7931887)$ ($122.21\times$ ratio, both achieving $R \approx 0.7467882115$, a $25.321\%$ reduction in mean exit time).

---

## Repository Structure

```text
.
├── verify_all.py             # Unified Python 3.9+ stdlib verifier (incl. 10^-42 BigInt interval certificate)
├── verify.py                 # Midpoint (d = 0) rational witness, lattice convergence, and Abundo Table 8 check
├── verify_general.py         # General (d, b, a) checks, 65-digit cube-root law, and N = 20000/40000 lattice walk
├── brownian-general.js       # Independent Node.js BigInt 10^-42 outward-rounded interval certificate
├── make_figure.py            # Vector figure generator for phase-diagram.pdf (requires reportlab)
├── make_general_figures.py   # Vector figure generator for global-boundary.pdf and rate-switch.pdf (requires reportlab)
├── phase-diagram.pdf         # Midpoint phase diagram and rational witness curve
├── global-boundary.pdf       # Global cessation phase boundary in (d, q)
├── rate-switch.pdf           # Certified positive-to-positive switching benchmark at (d, b) = (0.6, 0.9999)
├── results.json              # Recorded output of verify.py
├── results-general.json      # Recorded output of brownian-general.js
└── crosscheck-general.json   # Recorded output of verify_general.py
```

---

## Reproducing All Results

All verification scripts require only the **Python 3.9+ standard library** (no third-party packages). Figure regeneration optionally uses `reportlab`, and the independent JavaScript certificate optionally uses Node.js.

### 1. Run the unified verification suite (recommended)
```sh
python3 verify_all.py
```
This runs in a few seconds and independently reproduces:
- exact rational Taylor enclosures for the midpoint witness $(0, 99/100, 5/12)$ and the off-origin Landau-breakdown witness $(2/5, 999/1000, 81/200)$;
- 65-digit Decimal verification of the cube-root vanishing law at $(d_t, b_t)$;
- exact finite-contact boundary points and tangential lower-end asymptotics across $(d_t, 1/\sqrt{5})$;
- near-wall positive-rate switching scaling at $d = 0.6$ for $\epsilon = 10^{-4}, 10^{-6}, 10^{-8}$;
- the complete $10^{-42}$ outward-rounded integer interval-arithmetic certificate at $(d, b) = (0.6, 0.9999)$ (including all 134 excluded exterior subintervals);
- independent discrete-space lattice tridiagonal solvers for $N \in \{400, 800, 1600, 20000, 40000\}$.

### 2. Run the individual standalone checks
```sh
python3 verify.py
python3 verify_general.py
node brownian-general.js   # Optional independent BigInt cross-check (Node.js)
```

### 3. Regenerate the vector PDF figures (optional, requires `reportlab`)
```sh
python3 make_figure.py
python3 make_general_figures.py
```

---

## License

Code is released under the [MIT License](LICENSE).
