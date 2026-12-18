# PC-170 (PC-000170): Certified Enclosure of the First Downward Zero of the One-Loop Landau-Gauge Higgs Effective Quartic

## Summary

We compute and certify a 1-ULP locally tight enclosure accepted by the registered V3 verifier (`check.py`, 15-decimal-place JSON grammar, `iv.dps = 35`, `MAX_STEP = 1/8`) for the first positive-to-negative zero of the real one-loop large-field Higgs effective quartic with two-loop $\overline{\mathrm{MS}}$ running in Landau gauge ($\xi_W = \xi_B = 0$), uniformly over the five-dimensional last-place rounding box of the Di Luzio–Mihaila inputs at $M_t = 173.35\ \mathrm{GeV}$. Global optimality over the verifier's discretized and directed-rounding search space is **not proved**; the four one-coordinate 1-ULP tightenings are verified locally as infeasible.

| Quantity | Value |
|---|---|
| **Certified field bracket** $[s_{\text{low}}, s_{\text{high}}]$ in $\log_{10}(h/\mathrm{GeV})$ | `[10.771163744774821, 10.792436988565184]` |
| **Certified RG-time proof hints** $[t_{\text{low}}, t_{\text{high}}]$ | `[19.584577288281466, 19.633495028677093]` |
| **Certified width** $s_{\text{high}} - s_{\text{low}}$ | **`0.021273243790363` dex** (best found, locally 1-ULP tight; global verifier optimality unproved) |
| **Published benchmark width** (Di Luzio & Mihaila Fig. 4 tick width) | `0.5` dex |
| **Improvement factor** | **23.5037×** (95.75% width reduction) |
| **Mathematical box range** $[s_{\min}^*, s_{\max}^*]$ (outward 15-place enclosure of 50-digit corner values; Taylor-8 certified interval in §2 is wider) | `[10.773071198769197, 10.790517177363703]` |
| **Mathematical box width** $s_{\max}^* - s_{\min}^*$ | `0.017445978594505` dex (rounded; outward 15-place upper bound `0.017445978594506` dex) |
| **Verifier single-box wrapping overhead** | `+0.003827265195858` dex (+21.94% over rounded mathematical box width) |
| **Official checker verdict** | `valid=true`, `level="A"`, `milestone="L3"`, `improves_record=true` |

Exact verbatim checker output (saved in `check_output.txt`):
```json
{"valid": true, "level": "A", "milestone": "L3", "score": 0.021273243790363, "objective": 0.021273243790363, "improves_record": true, "message": "Certified first downward zero for every point of the fixed input box."}
```

---

## 1. Fixed Prescription and First-Principles Verification

At the top-quark pole reference scale $M_t = 173.35\ \mathrm{GeV}$, the Di Luzio–Mihaila input box $B = \prod_{i=1}^5 [p_i^{(0)} - \delta_i, p_i^{(0)} + \delta_i]$ extends each published coupling in Eqs. (80)–(84) of arXiv:1404.7450v2 by half a unit in its last printed decimal place:

- $g'(M_t) \in [0.35865, 0.35875]$,
- $g(M_t) \in [0.64825, 0.64835]$,
- $g_3(M_t) \in [1.16655, 1.16665]$,
- $y_t(M_t) \in [0.936965, 0.936975]$,
- $\lambda(M_t) \in [0.127095, 0.127105]$.

Using $t = \ln(\mu/M_t)$, $K = 16\pi^2$, and normalized state variables $(a, b, c, y, \ell) = (\frac{5}{3}g'^2, g^2, g_3^2, y_t^2, \lambda)/K$ with field-renormalization integral $\Gamma(0) = 0$, the six-dimensional autonomous two-loop $\overline{\mathrm{MS}}$ RG system in Landau gauge matches Appendix A Eqs. (93)–(97) and (100) of Di Luzio & Mihaila (arXiv:1404.7450v2) after rescaling $\alpha_i/\pi = 4 x_i$ and $\mu^2 d/d\mu^2 = \frac{1}{2} d/dt$. Direct inspection of the LaTeX source of arXiv:1404.7450v2 (`SMEP.tex`) confirms two typographical omissions of a $\pi$ exponent in Eq. (97) ($\frac{27}{8}\frac{\alpha_2}{\pi}\frac{\alpha_\lambda^2}{\pi}$ and $-\frac{3}{32}\frac{\alpha_t^2}{\pi}\frac{\alpha_\lambda}{\pi}$), and direct comparison against Appendix B.2 Eq. (99) of Buttazzo et al. (arXiv:1307.3536, `artv2.tex`) confirms the exact homogeneous two-loop coefficients $+108 b \ell^2$ and $-3 y^2 \ell$ used in the fixed prescription.

In Landau gauge ($\xi_W = \xi_B = 0$), the Fermi-gauge Table 1 of arXiv:1404.7450v2 reduces to five field-dependent species $p \in \{t, W, Z, H, G\}$ with $(k_p, n_p, C_p) = (y/2, -12, \tfrac{3}{2})$, $(b/4, 6, \tfrac{5}{6})$, $((b + \tfrac{3}{5}a)/4, 3, \tfrac{5}{6})$, $(3\ell, 1, \tfrac{3}{2})$, and $(\ell, 3, \tfrac{3}{2})$. The real-part effective quartic sign function (footnote 8 of arXiv:1404.7450v2) and log-field coordinate are:
$$F(t) = \ell(t) + \sum_p n_p k_p(t)^2\big(\ln(K|k_p(t)|) - C_p\big), \qquad s(t) = \log_{10}(h(t)/\mathrm{GeV}) = \frac{\ln(173.35) + t - \Gamma(t)}{\ln 10}.$$

---

## 2. Central Crossing, Corner Analysis, and Rigorous Box Monotonicity

Using a 50-digit `mpmath` Taylor-14 ODE integrator with Newton root-finding (verified to $< 10^{-20}$ against a step-halved Taylor-16 reference in `solve_and_certify.py`):

- **Central crossing**:
  - $t_0^* = 19.6089872994242304073186381981975\ldots$
  - $s_0^* = \log_{10}(h_0^*/\mathrm{GeV}) = 10.7817791508233797419502187917193\ldots$
  - $h_0^* = 6.05033122633976691 \times 10^{10}\ \mathrm{GeV}$
  - At $t_0^*$: $\lambda(t_0^*) = -0.00320360564274154 < 0$ (confirming why the real-part $|k_p|$ prescription for $H, G$ is active at crossing) and $\Gamma(t_0^*) = -0.0616639770846519$.

### Parameter Sensitivities and Rigorous Global Gradient Bounds

To prove that no interior extremum exists anywhere in the five-dimensional continuum $B$, `solve_and_certify.py` integrates the $6 \times 5$ variational ODE $V' = DF(x(t)) V$ in interval arithmetic using a Lohner parallelepiped factorization $\Phi = B_k W_k$ with componentwise Picard tubes, then applies the Implicit Function Theorem to $F(x(t^*(p))) = 0$ over $[t_{\text{low}}, t_{\text{high}}]$. In the table below, the "Central sym. FD slope" column reports symmetric finite differences $(s^*(p_0+\delta_i e_i) - s^*(p_0-\delta_i e_i))/(2\delta_i)$ (not exact derivatives), and "Share of linear sum" is the fraction $2|\text{half-box}_i| / (2\sum_j |\text{half-box}_j|)$ of the sum of separate one-coordinate changes (not a variance fraction):

| Parameter $p_i$ | Half-box $\delta_i$ | Central sym. FD slope | Certified box-wide $\partial s^*/\partial p_i$ | Half-box shift (dex) | Share of linear sum | Quadratic term (dex) |
|---|---:|---:|---:|---:|---:|---:|
| $g'$ | $5 \times 10^{-5}$ | $+13.7753197$ | $[+13.2866, +14.1564] > 0$ | $+0.00068877$ | 7.90% | $+4.36 \times 10^{-7}$ |
| $g$ | $5 \times 10^{-5}$ | $+32.1836869$ | $[+31.1446, +32.9965] > 0$ | $+0.00160918$ | 18.45% | $+1.49 \times 10^{-6}$ |
| $g_3$ | $5 \times 10^{-5}$ | $+71.6385809$ | $[+69.2763, +73.5605] > 0$ | $+0.00358193$ | **41.06%** | $+5.01 \times 10^{-6}$ |
| $y_t$ | $5 \times 10^{-6}$ | $-221.6265110$ | $[-226.3979, -215.6267] < 0$ | $-0.00110813$ | 12.70% | $+4.06 \times 10^{-7}$ |
| $\lambda$ | $5 \times 10^{-6}$ | $+346.9893769$ | $[+338.7773, +353.5930] > 0$ | $+0.00173495$ | 19.89% | $+8.35 \times 10^{-7}$ |

Because every partial derivative has a **strictly nonzero, constant sign throughout the entire 5D box $B$**, $s^*(p)$ is strictly coordinatewise monotone on $B$. Consequently, the exact global extrema over all of $B$ are attained uniquely at the two opposite corners (also verified exhaustively across all $2^5 = 32$ corners):

- **Global minimum corner** $(-,-,-,+,-)$: $(0.35865, 0.64825, 1.16655, 0.936975, 0.127095)$
  - 50-digit value: $t_{\min}^* = 19.58890001770948440902899$, $s_{\min}^* = 10.77307119876919765326929$ (outward 15-place lower bound `10.773071198769197`)
  - Centered Taylor-8 interval certificate (from `solve_and_certify.py`): $s_{\min}^* \in [10.7730711987257684, 10.7730711988126271]$
- **Global maximum corner** $(+,+,+,-,+)$: $(0.35875, 0.64835, 1.16665, 0.936965, 0.127105)$
  - 50-digit value: $t_{\max}^* = 19.62914397123180363453076$, $s_{\max}^* = 10.79051717736370263761645$ (outward 15-place upper bound `10.790517177363703`)
  - Centered Taylor-8 interval certificate (from `solve_and_certify.py`): $s_{\max}^* \in [10.7905171773202739, 10.7905171774071315]$
- **Certified Taylor-8 mathematical box width**: $\Delta s^{\text{true}} \in [0.0174459785076468, 0.0174459786813632]$ dex (rounded 50-digit width `0.017445978594505` dex; community review #2694 independently certified $s_{\min}^* \in [10.773071198769197653, 10.773071198769197654]$ and $s_{\max}^* \in [10.790517177363702637, 10.790517177363702638]$ via 192-bit Arb).

Notably, even though $\lambda$ and $y_t$ have larger raw derivatives, $g_3$ is printed to one fewer decimal place ($\delta_{g_3} = 5 \times 10^{-5}$ vs $5 \times 10^{-6}$), making $g_3$ the single largest single-coordinate contributor (41.06% of the linear sum) to the box width.

---

## 3. Verifier Optimization, Step-Count Reduction, and 1-ULP Local Tightness (Global Optimality Unproved)

In `check.py`, `RunningCouplings.certify` propagates the single unsubdivided 6D interval box from $t = 0$ to $t_{\text{low}}$ in $N_L = \lceil 8 t_{\text{low}} \rceil$ uniform steps (`MAX_STEP = 1/8`), and then from $t_{\text{low}}$ to $t_{\text{high}}$ in $N_R = \lceil 8(t_{\text{high}} - t_{\text{low}}) \rceil$ uniform steps at `iv.dps = 35`.

1. **Coarse step-count branch reduction**:
   - Any valid enclosure must contain the true box $[s_{\min}^*, s_{\max}^*]$. For $t_{\text{low}} \le 19.5$ ($N_L \le 156$), `s(19.5).a = 10.73443664`, forcing width $\ge 0.056\ \text{dex} \gg 0.02127\ \text{dex}$. Moreover, $t_{\min}^* < 19.589 < 19.625$, so $N_L = 157$ is the only competitive left step-count branch; on $[19.55, 19.68]$ we have $ds/dt > 0.43$, so any competitive bracket has duration $t_{\text{high}} - t_{\text{low}} < 0.05 < 0.125$, leaving $N_R = 1$.
2. **Search within $(N_L = 157, N_R = 1)$ (heuristic, not a global optimality proof)**:
   - `optimize_verifier_floor` bisects $t_{\text{low}}$ to `19.584577288281466` (`effective(left).a = +3.515e-21`) and then bisects $t_{\text{high}}$ at that fixed $t_{\text{low}}$ to `19.633495028677093` (`F(t_high).b = -1.217e-20`), yielding:
     - `field_log(t_low).a  = 10.7711637447748215303...` $\implies s_{\text{low}} = 10.771163744774821$,
     - `field_log(t_high).b = 10.7924369885651833562...` $\implies s_{\text{high}} = 10.792436988565184$.
   - Approximate local slopes suggest $d(\text{width})/dt_{\text{low}} \approx -0.434 < 0$, **but** as noted in community review #2694 (Xinglang Zhang & Zhiqing Cui), fixing $(N_L, N_R)$ does not prove smooth monotonicity of the verifier's interval endpoints across directed rounding, interval products, and Picard tube choices; hence **global optimality of the verifier score `0.021273243790363` is unproved**, and this bracket is reported as the best found score satisfying all four local 1-ULP tightness checks.
3. **Empirical 1-ULP local tightness verification on official `check.py`**:
   Every single one-coordinate 1-ULP ($10^{-15}$) tightening is rejected by the official checker:
   - `s_low + 1e-15` $\to$ `valid=false` (`"earlier field lies below the proposed enclosure"`)
   - `s_high - 1e-15` $\to$ `valid=false` (`"later field lies above the proposed enclosure"`)
   - `t_low + 1e-15` $\to$ `valid=false` (`"could not certify positivity before the lower bound"`)
   - `t_high - 1e-15` $\to$ `valid=false` (`"effective quartic is not certified negative at the later time"`)

---

## 4. Literature Verification and Novelty vs. Di Luzio & Mihaila Fig. 4

All cited references were directly opened and verified from arXiv:
- **Di Luzio & Mihaila (2014)**, *On the gauge dependence of the Standard Model vacuum instability scale*, JHEP 06 (2014) 079 — abstract <https://arxiv.org/abs/1404.7450v2>, e-print LaTeX source <https://arxiv.org/e-print/1404.7450v2> (`SMEP.tex`, `Instxi_improved_Fermi4.eps`). Verified Eqs. (80)–(84) (input values at $M_t = 173.35\ \mathrm{GeV}$), Eqs. (85)–(89) and footnote 8 (real-part prescription), Table 1 (Fermi gauge parameters), App. A Eqs. (93)–(97) and (100) (two-loop RGEs and anomalous dimension), and Sec. 4 Fig. 4. **Novelty check:** Di Luzio & Mihaila plot only a central-input curve in Fig. 4 whose $\xi = 0$ intercept falls between the labeled ticks $10.5$ and $11.0$ (width $0.5$ dex); they report neither a numerical Landau-gauge instability scale in the text nor any certified enclosure over the input rounding box. Our certified bracket (`0.021273243790363` dex) improves on the Fig. 4 tick benchmark by **23.5037×** and satisfies all four local 1-ULP ($10^{-15}$) tightness checks (global verifier optimality unproved).
- **Buttazzo et al. (2013)**, *Investigating the near-criticality of the Higgs boson*, JHEP 12 (2013) 089 — abstract <https://arxiv.org/abs/1307.3536>, e-print LaTeX source <https://arxiv.org/e-print/1307.3536> (`artv2.tex`). Verified App. B.2 Eq. (99) confirming the exact homogeneous two-loop $\beta_\lambda$ coefficients ($+108 b\ell^2$ and $-3 y^2\ell$ in $d\ell/dt$).
- **Degrassi et al. (2012)**, *Higgs mass and vacuum stability in the Standard Model at NNLO*, JHEP 08 (2012) 098 — abstract <https://arxiv.org/abs/1205.6497>. Context for the parent physical vacuum-stability problem.
- **Narain et al. (2022)**, *The Future of US Particle Physics -- The Snowmass 2021 Energy Frontier Report* — abstract <https://arxiv.org/abs/2211.11084>. Energy Frontier survey context.

---

## 5. Reproduction

Run the self-contained first-principles solver and certifier (requires Python 3 and `mpmath`):

```bash
python3 solve_and_certify.py
```

Verify the generated `submission/bracket.json` with an isolated copy of the official checker:

```bash
python3 -I check.py path/to/submission
```
