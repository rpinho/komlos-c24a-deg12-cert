# Certified Degree-12 (Dodecic) Upper Bound for the Komlos Discrepancy Constant $C_{24a}$

This repository provides a dual-verified rational certificate establishing an unconditional upper bound on the Komlos discrepancy constant $C_{24a}$ (for every dimension $d \ge 1$, every $n \ge 1$, and every $v_1, \dots, v_n \in \mathbb{R}^d$ with $\|v_j\|_2 \le 1$, there exist signs $\varepsilon_j \in \{-1, +1\}$ satisfying $\|\sum_j \varepsilon_j v_j\|_\infty \le C_{\mathrm{ub}}$):

$$
C_{24a} \le C_{\mathrm{ub}} = \frac{683832318514839444340893749}{100000000000000000000000000} = 6.83832318514839444340893749.
$$

## Improvements Over Prior Records

- Strictly improves the prior octic (degree-8) record `[Tir2026-24a-v2]` ($6.838323185148394444^*$) by $-5.91062510 \times 10^{-19}$ (+8 fractional digits).
- Strictly improves the Lean-verified quadratic record `[Du2026-24a]` ($6.8386$) by $-0.00027681485160555659106251$.
- Strictly beats the prior `[Tir2026-24a-v2]` octic witness and a high-precision degree-10 reference witness (both certified to fail at $C_{\mathrm{ub}}$ in negative controls NC02 and NC03). Numerical variational estimates place the degree-8 optimum near $6.83832318514839444340924$, the degree-10 optimum near $6.838323185148394443408937503$, and the all-log-concave fiber limit near $6.8383231851483944434089374894915$ (these variational thresholds are numerical estimates rather than globally proven lower bounds).

## Certificate and Dual Orthogonal Verifiers

The witness is an even strictly convex degree-12 (dodecic) polynomial potential $V(s) = \sum_{k=1}^{6} c_k s^{2k}$ stored as exact rational integer pairs in `cert_c24a_deg12.json` (zero floating-point literals).

Two independent verifiers with distinct numerical backends and orthogonal integration methods (sharing the analytic reduction, external JSON schema, and negative-control test plan) certify all six Zero-Defect All-Dimension Weighted Cosine-Gaussian Dominance gates (Gates 0 through 5, building on the analytic reduction of `[Eri24a2026]` / `[Du2026-24a]` and the $S_3(v)$-normalized zero-defect comparison of `[TirC24a2026]` / `[TirC24a2026-v2]`) and the strict Gaussian overlap inequality $h^*_{\mathrm{Gauss}}(w_V; C_{\mathrm{ub}}) > 2$, and reject 18/18 planted-error negative controls:

1. **Verifier 1 (`verify_c24a_arb.py`)**: Uses `python-flint` (`arb`/`acb`) ball arithmetic with FLINT's native complex-analytic 2D Petras/Johansson integrator `acb.integral` directly on the exact entire 2D integrand (no Taylor-in-$\delta$ expansion).
2. **Verifier 2 (`verify_c24a_intiv.py`)**: Clean-room zero-dependency pure-Python 3 standard-library verifier (imports only `sys`; runs under `python3 -B -O -I -S`; `ast.Assert == 0`; zero floats, zero `/` divisions; built-in strict recursive-descent JSON parser with strict `\uXXXX` hex and UTF-16 surrogate validation). Uses fixed-point outward-rounded integer intervals at scale $S = 10^{55}$, an orthogonal Order-10 Taylor-in-$\delta$ analytical Gaussian moment reduction (with Fundamental Theorem of Calculus + backward recurrence to eliminate factorial blowup), and high-order Taylor-corrected midpoint jets.

## Reproduction

```bash
# Verifier 1 (python-flint Arb/Acb)
python3 -B -O verify_c24a_arb.py

# Verifier 2 (clean-room zero-dep pure-Python stdlib)
python3 -B -O -I -S verify_c24a_intiv.py
```

## AI Disclosure

Mathematical exploration, certificate generation, dual verifier implementation, and blind referee auditing were prepared with AI assistance under the direction, review, and verification of Ricardo Pinho.

## License

Creative Commons Attribution 4.0 International (CC-BY-4.0). See [LICENSE](LICENSE).
