# Chronological Work Log — PC-170 (PC-000170)

1. **Problem & verifier inspection**
   - Read the problem specification, metadata (`problem.yaml`, `records.json`), and official V3 interval-arithmetic checker (`check.py`).
   - Identified exact constraints: `bracket.json` must contain `log10_field` and `rg_time` pairs with at most 15 decimal places each, certified uniformly over the 5D Di Luzio–Mihaila last-place rounding box at $M_t = 173.35\ \mathrm{GeV}$ using single-box centered-Euler + Taylor-4 interval propagation (`iv.dps = 35`, `MAX_STEP = 1/8`).

2. **Primary literature verification**
   - Opened and verified all four cited arXiv records via `curl`:
     - `https://arxiv.org/abs/1404.7450v2` and e-print source `https://arxiv.org/e-print/1404.7450v2` (Di Luzio & Mihaila 2014): verified Eqs. (80)–(84), (85)–(89), footnote 8, Table 1, App. A Eqs. (93)–(97) and (100), and confirmed Fig. 4 plots central inputs only with no numerical $\xi=0$ value or rounding-box enclosure in the text.
     - `https://arxiv.org/abs/1307.3536` and e-print source `https://arxiv.org/e-print/1307.3536` (Buttazzo et al. 2013): verified App. B.2 Eq. (99), confirming the two $\pi$-exponent typos in `SMEP.tex` and exact homogeneous two-loop coefficients ($+108 b\ell^2$, $-3 y^2\ell$).
     - `https://arxiv.org/abs/1205.6497` (Degrassi et al. 2012) and `https://arxiv.org/abs/2211.11084` (Snowmass 2021 Energy Frontier Report).

3. **First-principles high-precision ODE & sensitivity analysis**
   - Built a 50-digit `mpmath` Taylor-14 ODE integrator with Newton root-finding (`solve_and_certify.py`), verified to $< 10^{-20}$ against a step-halved Taylor-16 reference.
   - Found central crossing $t_0^* = 19.6089872994242304\ldots$, $s_0^* = 10.7817791508233797\ldots$ ($h_0^* \approx 6.05033 \times 10^{10}\ \mathrm{GeV}$), with $\lambda(t_0^*) = -0.0032036 < 0$ and $\Gamma(t_0^*) = -0.0616640$.
   - Evaluated all $2^5 = 32$ box corners and symmetric finite-difference sensitivities at the central point, finding $g_3$ accounts for 41.06% of the linear sum of separate one-coordinate shifts and the outward 15-place mathematical corner enclosure is `[10.773071198769197, 10.790517177363703]` (rounded width `0.017445978594505` dex; outward 15-place width bound `<= 0.017445978594506` dex; nonlinearity `6.10e-8` dex).

4. **Rigorous box-wide monotonicity & true-width proof**
   - Implemented a Lohner parallelepiped ($6\times 6$ midpoint basis $B_k$ + interval remainder $W_k$) variational ODE integrator with componentwise Picard tubes and Implicit Function Theorem bounds over $[t_{\text{low}}, t_{\text{high}}]$.
   - Proved strict coordinatewise monotonicity of $s^*(p)$ everywhere on the 5D continuum $B$: $\partial s^*/\partial(g', g, g_3, y_t, \lambda)$ strictly has signs $(+,+,+,-,+)$ throughout $B$.
   - Certified the exact extremal corners $(-,-,-,+,-)$ and $(+,+,+,-,+)$ to 10 decimal places via centered Taylor-8 interval ODE integration, rigorously enclosing the true box width in $[0.0174459785076468, 0.0174459786813632]$ dex.

5. **1-ULP ($10^{-15}$) verifier search & local tightness checks**
   - Optimized $(t_{\text{low}}, t_{\text{high}}, s_{\text{low}}, s_{\text{high}})$ on the $10^{-15}$ grid using secant warm-start and integer bisection within the $(N_L = 157, N_R = 1)$ branch:
     - `rg_time`: `[19.584577288281466, 19.633495028677093]`
     - `log10_field`: `[10.771163744774821, 10.792436988565184]`
     - Exact width: `0.021273243790363` dex (23.5037× improvement over `0.5` dex; +21.94% wrapping overhead over the rounded mathematical box width).
   - Verified locally that all four one-coordinate 1-ULP tightenings fail. Global optimality over the verifier's discretized/directed-rounding search space is not proved.

6. **Isolated official verification & hygiene checks**
   - Executed `solve_and_certify.py` end-to-end to emit `submission/bracket.json` (111 bytes).
   - Verified `submission/bracket.json` on a fresh isolated copy of `check.py` with `python3 -I`, capturing verbatim stdout to `check_output.txt`: `valid=true`, `level="A"`, `milestone="L3"`, `score=0.021273243790363`, `improves_record=true`.
   - Verified directly on the official `check.py` that all four 1-ULP perturbations (`s_low + 1e-15`, `s_high - 1e-15`, `t_low + 1e-15`, `t_high - 1e-15`) are rejected.
   - Cleaned `__pycache__` and audited all deliverable files for zero leaked identifiers, paths, or canary strings.

7. **Post-review revision (addressing community review #2694)**
   - Corrected the 15-place mathematical corner interval in `README.md` and `log.md` to round outward (`10.773071198769197` rather than `10.773071198769198`), distinguished it from the wider Taylor-8 certificate, and clarified symmetric finite-difference slopes and linear-sum shares.
   - Retracted the unproved global verifier-optimality claim in `README.md`, `log.md`, and `solve_and_certify.py` labels, stating the result as the best found score with verified 1-ULP local tightness; kept `submission/bracket.json` byte-for-byte unchanged.
