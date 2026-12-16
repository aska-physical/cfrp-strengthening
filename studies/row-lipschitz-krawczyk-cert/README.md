# Exact Rational Row-Lipschitz Krawczyk Certification for CFRP-Strengthened Concrete Flexure

Floating-point root finders usually land near the right neutral-axis depth for a carbon-fibre-reinforced polymer (CFRP) strengthened concrete beam, then stop without proving that a root exists nearby, that the root is unique, or that the solver did not land on the wrong side of a piecewise material boundary. Those boundaries matter in ACI 440.2R-17 Chapter 10 flexure: concrete crushing against FRP debonding, tension steel yielding, compression steel yielding, and the ductility transition at tensile steel strain $\varepsilon_s = 0.005$ where the strength reduction factor $\phi$ shifts below $0.90$.

This study lifts ACI 440.2R-17 rectangular section equilibrium (singly and doubly reinforced, with arbitrary compression steel $A'_s$ at depth $d'$) into a four-variable dimensionless system whose governing equations are exact quadratics on every smooth material regime. Because every equation is at most quadratic, its Hessian is constant across the whole regime. That lets us transfer the exact rational row-Lipschitz Krawczyk contraction test from `Foundation-0/rigid-realizations` directly onto concrete flexure, using zero floating-point arithmetic in both a Python certifier (`krawczyk_cert.py`) and an independent ISO C11 oracle (`certify.c`).

## Mathematical Formulation (VERIFIED for the ACI 440.2R-17 Chapter 10 model)

Let $c$ be the neutral-axis depth, $d_f$ the FRP depth, $\varepsilon_{cu} = 0.003$ the ultimate concrete compression strain, $\varepsilon'_c = 1.7 f'_c / E_c$ the parabolic stress-block reference strain, $P_0 = \varepsilon'_c / \varepsilon_{cu}$, and $F_{\mathrm{ref}} = b f'_c d_f$. Introducing the four dimensionless state variables

$$u_0 = \frac{c}{d_f}, \qquad u_1 = \frac{\kappa d_f}{\varepsilon_{cu}}, \qquad u_2 = \frac{\varepsilon_c}{\varepsilon_{cu}}, \qquad u_3 = \alpha_1 \beta_1$$

converts every smooth constitutive branch (concrete crushing or FRP debonding/rupture cap; tension steel elastic or yielded; compression steel absent, elastic, or yielded) into four exact polynomial equations of degree at most two:

1. **Governing strain limit (linear, $w_0 = 0, q_0 = 0$):**
   - Concrete crushing: $F_0(u) = u_2 - 1 = 0$.
   - FRP debonding or rupture cap: $F_0(u) = u_1 - u_2 - L_0 = 0$, where $L_0 = (\varepsilon_{fd,\lim} + \varepsilon_{bi}) / \varepsilon_{cu}$.
2. **Strain compatibility (quadratic, $w_1 = 2, q_1 = 1$):**
   $F_1(u) = u_0 u_1 - u_2 = 0$.
3. **Parabolic concrete stress-block integral (quadratic, $w_2 = 2/(3 P_0^2), q_2 = 1/(3 P_0^2)$):**
   $F_2(u) = u_3 - \frac{u_2}{P_0} + \frac{u_2^2}{3 P_0^2} = 0$.
4. **Normalised axial force balance (quadratic, $w_3 = 2, q_3 = 1$):**
   $F_3(u) = u_0 u_3 + \frac{C_s(u_1, u_2) - T_s(u_1, u_2) - T_f(u_1, u_2)}{F_{\mathrm{ref}}} = 0$, where $C_s$, $T_s$, and $T_f$ are affine in $(u_1, u_2)$ inside each fixed constitutive regime.

### Exact Row-Lipschitz Krawczyk Operator

When the ACI 440.2R-17 debonding strain $\varepsilon_{fd} = 0.083\sqrt{f'_c / (n E_f t_f)}$ is irrational, we bracket the square root using exact integer square roots at dyadic scale $2^{-64}$ and carry the resulting interval half-width $\Delta_L$ as an exact additive residual bound $\eta = (\Delta_L, 0, 0, k_{tf} \Delta_L)$ on debonding branches (and $\eta = 0$ on crushing or rupture-cap branches). Given a dyadic centre $u_0$, box radius $r > 0$, exact Jacobian $J_0 = DF(u_0)$, and dyadic preconditioner $Y \approx J_0^{-1}$, define for each row $i \in \{0, 1, 2, 3\}$:

$$\alpha_i = \sum_{j=0}^{3} \left|\delta_{ij} - (Y J_0)_{ij}\right|, \qquad \kappa_i = \alpha_i + r \sum_{k=0}^{3} |Y_{ik}| w_k,$$

$$\rho_i = |(Y F_0)_i| + \sum_{k=0}^{3} |Y_{ik}| \eta_k + \alpha_i r + r^2 \sum_{k=0}^{3} |Y_{ik}| q_k.$$

If every linear regime inequality holds strictly across the entire box $B_\infty(u_0, r)$, and if $\max_i \kappa_i < 1$ and $\max_i \rho_i < r$, then the Krawczyk map is a strict contraction mapping $B_\infty(u_0, r)$ into itself for every parameter value inside the exact square-root bracket. By the Banach fixed-point theorem, every smooth interior certificate proves:

- a solution $u^*$ exists in $B_\infty(u_0, r)$,
- $u^*$ is unique in $B_\infty(u_0, r)$,
- the Jacobian $DF(u)$ is nonsingular throughout $B_\infty(u_0, r)$,
- each coordinate satisfies $u^*_i \in [u_{0,i} - \rho_i, u_{0,i} + \rho_i]$, which propagates through exact rational interval arithmetic to sound enclosures for $c$, $\varepsilon_s$, $\phi$, $M_n$, and $\phi M_n$.

### Piecewise Regime Kinks

When the equilibrium root sits on a constitutive switching hyperplane (simultaneous concrete crushing and FRP debonding, tension steel right at $\varepsilon_y$, or compression steel right at $\varepsilon_y$), the Jacobian jumps across the root and no smooth box around the root can stay inside one branch. In that situation, the certifier refuses to issue `CERTIFIED_SMOOTH` and switches to `KINK_STRADDLING`:

1. It computes the exact one-sided 1D equilibrium derivatives $g'_-(c)$ and $g'_+(c)$ and verifies both are strictly positive.
2. It evaluates the Clarke-hull Jacobian mismatch $\max(\|I - Y_L J_R\|_\infty, \|I - Y_R J_L\|_\infty)$, showing explicitly why a single smooth preconditioner fails to contract across the kink ($q_{\mathrm{Clarke}} > 1$ on all three kink benchmarks).
3. It certifies both smooth one-sided branch extensions separately with exact Krawczyk contraction $\kappa < 1$.
4. It verifies exact rational equilibrium bracketing ($g(c) = [0, 0]$ with verified strict sign changes at $c \pm 2^{-20}$ when the kink depth is exact, or strict opposite-sign interval endpoints otherwise) alongside global concrete-compression monotonicity.

## Verified Results (`certificate.txt`)

All 12 structural benchmarks (9 smooth interior certifications and 3 kink-straddling certificates) and all 65 matched 4D quadratic null systems (50 certified positive, 15 rejected negative controls) are recorded in `certificate.txt` (`SHA-256 = 54ba660e2cc9b2a44f0739c1299d599ed120f22598f61f147d2022d59017c695`).

| Section | Regime / Steel | Status | Certified $c$ (in) | $\kappa_{\max}$ or $q_{\mathrm{Clarke}}$ | Ductility / $\phi$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `01_track1_standard` | debonding, $T_s$ yield | `CERTIFIED_SMOOTH` | $[7.492687122886, 7.492687122887]$ | $\kappa \le 1.15 \times 10^{-13}$ | tension ($0.90$) |
| `02_track1_heavy_steel_crushing` | crushing, $T_s$ yield | `CERTIFIED_SMOOTH` | $[12.227466583367, 12.227466583368]$ | $\kappa \le 1.04 \times 10^{-13}$ | transition ($0.71989$) |
| `03_track1_rupture_cap` | rupture cap, $T_s$ yield | `CERTIFIED_SMOOTH` | $[5.994926152547, 5.994926152548]$ | $\kappa \le 1.26 \times 10^{-13}$ | tension ($0.90$) |
| `04_doubly_reinf_comp_yield` | debonding, $C_s$ yield | `CERTIFIED_SMOOTH` | $[8.771688745161, 8.771688745162]$ | $\kappa \le 1.20 \times 10^{-13}$ | tension ($0.90$) |
| `05_doubly_reinf_comp_elastic` | debonding, $C_s$ elastic | `CERTIFIED_SMOOTH` | $[6.063154359306, 6.063154359307]$ | $\kappa \le 1.24 \times 10^{-13}$ | tension ($0.90$) |
| `06_over_reinf_tension_elastic` | crushing, $T_s$ elastic, $C_s$ yield | `CERTIFIED_SMOOTH` | $[15.512427378980, 15.512427378981]$ | $\kappa \le 8.30 \times 10^{-14}$ | compression ($0.65$) |
| `07_near_debond_crush_debond_side` | debonding ($10^{-4}$ in left of kink) | `CERTIFIED_SMOOTH` | $[7.999989065109, 7.999989065110]$ | $\kappa \le 9.70 \times 10^{-14}$ | tension ($0.90$) |
| `08_near_debond_crush_crush_side` | crushing ($10^{-4}$ in right of kink) | `CERTIFIED_SMOOTH` | $[8.000008564369, 8.000008564370]$ | $\kappa \le 4.60 \times 10^{-14}$ | tension ($0.90$) |
| `09_exact_kink_debond_crush` | debond / crush kink | `KINK_STRADDLING` | $[8, 8]$ exact ($g' = 63 \to 80.44$) | $q_{\mathrm{Clarke}} \approx 8.15 > 1$ | tension ($0.90$) |
| `10_exact_kink_tension_yield` | $T_s$ yield kink | `KINK_STRADDLING` | $[15, 15]$ exact ($g' = 87 \to 219.5$) | $q_{\mathrm{Clarke}} \approx 3.35 > 1$ | compression ($0.65$) |
| `11_exact_kink_comp_steel_yield` | $C_s$ yield kink | `KINK_STRADDLING` | $[9, 9]$ exact ($g' = 81.52 \to 71.52$) | $q_{\mathrm{Clarke}} \approx 1.40 > 1$ | tension ($0.90$) |
| `12_near_phi_transition_precision` | rupture cap, $\varepsilon_s < 0.005$ cliff | `CERTIFIED_SMOOTH` | $[8.000000000000, 8.000000000001]$ | $\kappa \le 2.01 \times 10^{-13}$ | transition ($< 0.90$) |

### Empirical Comparison Against Floating-Point Solvers (`compare_float64.py`, VERIFIED)

Running naive binary64 Newton-Raphson (forward difference $h = 10^{-7}$, tolerance $10^{-13}$), naive binary64 Secant, and the locked binary64 bisection checker (`src/flexure440.py` on singly-reinforced beams) against the 12 sections gives a balanced picture:

- **Smooth interior beams (`01` through `05`, `07`, `08`):** Binary64 solvers work cleanly and agree with the exact rational neutral-axis midpoint to within $1.8 \times 10^{-15}$ in (and within $10^{-11}$ against `src/flexure440.py`), though they provide no existence, uniqueness, or regime-interior proof.
- **Over-reinforced section `06`:** Binary64 Newton reaches the correct root to machine precision ($15.512427378980677$ in), yet stalls for all 80 iterations because the binary64 residual floor ($2.45 \times 10^{-13}$ kips) sits above the $10^{-13}$ stopping tolerance.
- **Simultaneous debonding/crushing kink `09`:** Two Newton runs from ordinary starting guesses ($0.25 d = 6.0$ in versus $c - 0.15 = 7.85$ in) both terminate with zero floating-point residual yet report opposite governing failure modes (`debonding` at $c = 7.999999999999998$ in versus `crushing` at $c = 8.0$ in). Secant flips branches three times. Neither solver warns that the section sits on a $q_{\mathrm{Clarke}} \approx 8.15$ regime kink.
- **Tension-steel yield kink `10`:** Across the $2.52\times$ slope jump ($87$ to $219.5$ kip/in, $q_{\mathrm{Clarke}} \approx 3.35$), Newton slows from 3-6 iterations to 31-37 iterations, and Secant flips branches three times.
- **Ductility precision cliff `12`:** Here $\varepsilon_{bi} = 0.0014375 - 3 \times 10^{-20}$, which is indistinguishable from $0.0014375$ in IEEE 754 binary64. Every binary64 solver (Newton, Secant, and locked `src/flexure440.py`) classifies the beam as tension-controlled with $\phi = 0.90$. Exact rational Krawczyk certification proves $\varepsilon_s \in [0.0049999999999999999740, 0.0049999999999999999741] < 0.005$ and $\phi < 0.90$ (`transition`).

### Matched 4D Quadratic Null Suite (VERIFIED)

To test the row-Lipschitz Krawczyk operator itself outside concrete flexure, both Python and C11 run 65 deterministic 4D quadratic systems generated from a shared 64-bit integer LCG:

- **50 well-conditioned positive systems:** all 50 certify with $\kappa_{\max} < 1$, $\rho_{\max} < r$, and exact ground-truth root containment $x^* \in [x_0 - \rho, x_0 + \rho]$.
- **15 matched negative controls (all 15 rejected):** 5 with inflated radius ($\kappa_{\max} \ge 1$), 5 near-singular / ill-conditioned ($\kappa_{\max} \ge 1$), and 5 with displaced centres ($\kappa_{\max} < 1$ yet $\rho_{\max} \ge r$).

## Independent Verification & Five-Way Exact Parity

Running `./check.sh` (and `make verify` via `tests/test_row_lipschitz_krawczyk.py`) checks:

1. **Five-way byte-identical SHA-256 parity (`0 B` stderr):** `krawczyk_cert.py` under `-I -B`, `-I -O -B`, and `-I -B -W error`, plus `certify.c` compiled under ISO C11 `-O3 -Wall -Wextra -Werror -pedantic` and under `-O1 -g -fsanitize=address,undefined` all emit the exact same 27,059-byte `certificate.txt` and identical `--verify` digests.
2. **Zero-float and zero-assert static audits:** AST inspection confirms zero `assert` statements and zero floating-point literals or calls in `krawczyk_cert.py`; source scanning confirms zero `float`, `double`, `<math.h>`, or heap allocation in `certify.c` (stack-allocated 5120-bit exact rational arithmetic with fail-closed overflow checks and built-in FIPS 180-4 SHA-256).
3. **27 non-tautological semantic mutations (27/27 killed under `-I -O -B`):** 12 API-level mathematical invariant tests (including boundary $\kappa = 1$, $\rho = r$, MVT violation $2 q_k < w_k$, singular Jacobian, hyperplane crossing, wrong branch label, non-exact tokens) plus 15 certificate tampering tests (including CRLF line-ending rejection) verified to fail in both Python `--verify` and C11 `--verify`.
4. **Locked-checker isolation:** No files in `src/`, `tracks/track-1/`, `results/`, `certificates/`, or `commitment/` are modified.

## Reproducing Locally

```bash
cd studies/row-lipschitz-krawczyk-cert
./check.sh
python3 -I -B compare_float64.py
```

Or from the repository root:

```bash
make verify
```

## Scope and Engineering Limits

A green check proves that the Python and ISO C11 implementations agree byte for byte on the exact rational solutions and Krawczyk contraction bounds of the ACI 440.2R-17 Chapter 10 rectangular-section equations for these 12 sections and 65 quadratic null systems. The heading above says VERIFIED rather than PROVEN: the operator and its constants are derived here, but the per-regime branch validity and the `w_k`/`q_k` bounds are not discharged in a separate proof. The locked `src/flexure440.py` cross-check covers singly-reinforced tension-steel Track 1 data only, so sections 04-06 (compression-steel regimes), 11 and 12 have no independent reference; their results rest on this study's exact Python certifier and the C11 oracle. It does not validate the ACI 440.2R-17 empirical debonding formula against physical beam tests, cover T-beams or shear/anchorage failure modes, or certify any constructed member for field service.
