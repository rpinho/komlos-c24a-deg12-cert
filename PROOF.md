# Proof Architecture for $C_{24a} \le 6.83832318514839444340893749$

## 1. Analytic Reduction (Weighted $z$-Shifted Steiner-Epigraph Lift and Zero-Defect Dominance)

The weighted $z$-shifted Steiner-epigraph lift and Mellin-Fourier overlap representation are established in `[Eri24a2026]` (building on `[GFL2026a]` and `[AS2026]`, with the quadratic-fiber specialization formalized in Lean 4.36.0 in `[Du2026-24a]`). The dimension-uniform zero-defect elimination ($E = 0$) via per-coordinate decoupling with the common cubic factor $2 \delta_j^3 / r^2$ (summing to $2 r S_3(v)$ where $S_3(v) = \sum_{j=1}^{d} |v_j|^3$) is established in `[TirC24a2026]` and generalized to even strictly convex polynomial potentials in `[TirC24a2026-v2]`. We give the complete derivation of the zero-defect Fourier comparison below.

Let $V: [-3, 3] \to \mathbb{R}$ be an even smooth strictly convex potential with $V(0) = 0$ and fiber density $w_V(s) = Z_V^{-1} e^{-V(s)}$ on $(-3, 3)$, where $Z_V = \int_{-3}^{3} e^{-V(s)}\,ds$. By orthogonal padding (lifting any $v_1, \dots, v_n \in \mathbb{R}^d$ with $\|v_j\|_2 \le 1$ to unit vectors $\tilde{v}_j = (v_j, \sqrt{1 - \|v_j\|_2^2}\,e_j) \in \mathbb{R}^{d+n}$), it suffices to consider unit vectors $\|v\|_2 = 1$.

For any $s_1, s_2 \in (-3, 3)$, set $t = |s_1 - s_2| \in [0, 6)$, $r = \frac{\pi t}{2C} \in [0, 3\pi/C)$, $\delta_j = r |v_j|$ (so $\sum_{j=1}^d \delta_j^2 = r^2$), $\kappa = V(s_1) - V(s_2)$, and for $r > 0$, $\gamma = |\kappa|/r$. By the Mellin-Fourier identity for weighted $L^1$-overlap (`[Eri24a2026]`, `[TirC24a2026]`), the difference between the $d$-dimensional product cosine-squared overlap and its Gaussian benchmark has the exact representation
$$
\frac{\sqrt{w_V(s_1) w_V(s_2)}}{\pi} \int_{0}^{\infty} \frac{\cos(\xi |\kappa|)}{\xi^2 + 1/4} \left( \prod_{j=1}^{d} A_{\delta_j}(\xi) - L(r, \xi) \right) d\xi,
$$
where $L(r, \xi) = e^{-\frac{1}{2}(1 + 4\xi^2) r^2}$ and, with $b = 2\xi$ and $z = b r = 2 r \xi$, each one-coordinate cosine transform satisfies
$$
-\frac{d}{du} \log A_u(\xi) = \frac{1 + b^2}{\cot u + b \coth(b(\pi - u))},
\qquad
R_\delta(\xi) := \frac{1}{2}(1 + b^2)\delta^2 + \log A_\delta(\xi) = (1 + b^2) \int_{0}^{\delta} \left(u - \frac{1}{\cot u + b \coth(b(\pi - u))}\right) du \ge 0.
$$
Setting $S(\xi) = \sum_{j=1}^{d} R_{\delta_j}(\xi) \ge 0$, we have $\prod_{j=1}^{d} A_{\delta_j}(\xi) - L(r, \xi) = L(r, \xi)(e^{S(\xi)} - 1) \ge 0$.
- **Case $\gamma = 0$ ($\kappa = 0$):** $\cos(\xi |\kappa|) \equiv 1$, so the integrand is pointwise nonnegative and the integral is $\ge 0$ trivially.
- **Case $\gamma > 0$:** Let $\xi_0 = \frac{\pi}{2|\kappa|}$ and $I_- = \{\xi \ge 0 : \cos(\xi |\kappa|) < 0\} = \bigcup_{m=0}^{\infty} ((4m+1)\xi_0, (4m+3)\xi_0)$. Dropping the nonnegative integral over $I_+ \setminus [0, \xi_0]$, applying $e^S - 1 \ge S$ on $[0, \xi_0]$, and applying $e^S - 1 \le S e^S$ on $I_-$ decouples the integral into a sum over coordinates $j = 1, \dots, d$:
  $$
  \int_{0}^{\infty} \frac{\cos(\xi |\kappa|)}{\xi^2 + 1/4}\bigl(\prod_{j=1}^d A_{\delta_j}(\xi) - L(r,\xi)\bigr)\,d\xi
  \ge \sum_{j=1}^{d} \left[
    \int_{0}^{\xi_0} \cos(\xi |\kappa|)\, L(r, \xi)\, \frac{R_{\delta_j}(\xi)}{\xi^2 + 1/4}\,d\xi
    - \int_{I_-} |\cos(\xi |\kappa|)| \left(\prod_{i=1}^{d} A_{\delta_i}(\xi)\right) \frac{R_{\delta_j}(\xi)}{\xi^2 + 1/4}\,d\xi
  \right].
  $$

### Per-Coordinate Positive and Negative Envelopes (Gates 0 through 5)

Assume Gate 0 ($\coth(\pi) < \lambda = 251/250$), Gate 1 ($C > 6$), Gate 2 ($V''(s) > 0$ on $[-3, 3]$), Gate 3 ($V(3) \le \pi/2$), and Gate 4 ($r_{\max} = 3\pi/C < \pi/2$ and $\beta_V(0) = \frac{2C}{\pi} V'(3) < \pi/3$). By strict convexity and evenness of $V$, $|\kappa| \le V(3) \le \pi/2$, and for $|s_1 - s_2| = t = \frac{2C}{\pi} r > 0$,
$$
\gamma = \frac{|\kappa|}{r} \le \beta_V(r) := \frac{2C}{\pi} \frac{V(3) - V(3 - t)}{t},
$$
which is strictly decreasing in $r$ with $z_0 := \pi/\beta_V(r) > 3$.

1. **Positive-lobe lower bound:** Using $\xi^2 + 1/4 = (1 + b^2)/4$, $\cot u \ge \frac{1}{u} - \frac{4}{\pi^2} u$ on $(0, \pi/2]$, and $b \coth(b(\pi - u)) \ge b$, for $b \ge \frac{4}{\pi^2} r$ (i.e. $z \ge z_{\min}(r) := \frac{4 r^2}{\pi^2}$) and $u \in (0, \delta_j]$:
   $$
   u - \frac{1}{\cot u + b \coth(b(\pi - u))} \ge \frac{(b - \frac{4}{\pi^2} r) u^2}{1 + b u}.
   $$
   Substituting $u = \delta_j s$ ($s \in [0, 1]$) and applying Jensen's inequality to the convex function $s \mapsto (1 + b \delta_j s)^{-1}$ under the probability measure $d\nu(s) = 3 s^2\,ds$ (mean $\mathbb{E}_\nu[s] = 3/4$), together with $\delta_j \le r$, gives
   $$
   \frac{R_{\delta_j}(\xi)}{\xi^2 + 1/4} \ge 4 \delta_j^3 \frac{b - \frac{4}{\pi^2} r}{3 + \frac{9}{4} b r}.
   $$
   Changing variables to $z = b r$ ($d\xi = \frac{dz}{2r}$, $\xi |\kappa| = \frac{\gamma z}{2}$, $L(r, \xi) = e^{-(r^2+z^2)/2}$) and using monotonicity in $(r, \gamma)$ yields
   $$
   \int_{0}^{\xi_0} \cos(\xi |\kappa|)\, L(r, \xi)\, \frac{R_{\delta_j}(\xi)}{\xi^2 + 1/4}\,d\xi
   \ge \frac{2 \delta_j^3}{r^2} \int_{z_{\min}(r)}^{\pi/\beta} \cos\!\left(\frac{\beta z}{2}\right) e^{-(r^2 + z^2)/2} \frac{z - z_{\min}(r)}{3 + \frac{9}{4} z}\,dz
   =: \frac{2 \delta_j^3}{r^2}\,\mathrm{POS}(r, \beta).
   $$

2. **Negative-lobe and tail upper bound:** For every $\xi \in I_-$, we have $\xi > \xi_0 = \frac{\pi}{2|\kappa|} \ge 1$ (since $|\kappa| \le \pi/2$), so $b = 2\xi > 2$ and $b(\pi - u) > 2(\pi/2) = \pi$ for all $u \in (0, \pi/2]$. Hence $\coth(b(\pi - u)) < \coth(\pi) < \lambda$ (Gate 0). Combined with $\cot u < 1/u$, this yields $\cot u + b\coth(b(\pi - u)) < \frac{1 + \lambda b u}{u}$, whence:
   - $\frac{R_{\delta_j}(\xi)}{\xi^2 + 1/4} < 4 \int_{0}^{\delta_j} \frac{\lambda b u^2}{1 + \lambda b u}\,du \le \frac{4\lambda}{3} b \delta_j^3$.
   - $-\log A_{\delta_i}(\xi) > b^2 \int_{0}^{\delta_i} \frac{u}{1 + \lambda b u}\,du = \frac{g(\lambda b \delta_i)}{\lambda^2}$, where $g(t) := t - \log(1 + t)$. Since $x \mapsto g(\sqrt{x})$ is strictly concave on $[0, \infty)$ with $g(0) = 0$ and $\sum_{i=1}^{d} (\lambda b \delta_i)^2 = (\lambda z)^2$, subadditivity gives $\sum_{i=1}^{d} g(\lambda b \delta_i) \ge g(\lambda z)$, so $\prod_{i=1}^{d} A_{\delta_i}(\xi) \le e^{-g(\lambda z)/\lambda^2}$.

   Changing variables to $z = b r$ ($d\xi = \frac{dz}{2r}$, $\frac{4\lambda}{3} b \delta_j^3 \frac{dz}{2r} = \frac{2 \delta_j^3}{r^2} \frac{\lambda z}{3}\,dz$) produces the exact same per-coordinate factor $\frac{2 \delta_j^3}{r^2}$:
   $$
   \int_{I_-} |\cos(\xi |\kappa|)| \left(\prod_{i=1}^{d} A_{\delta_i}(\xi)\right) \frac{R_{\delta_j}(\xi)}{\xi^2 + 1/4}\,d\xi
   \le \frac{2 \delta_j^3}{r^2} \int_{z_0(\gamma)}^{\infty} \mathbf{1}_{\cos(\gamma z/2) < 0}\, |\cos(\gamma z / 2)|\, \frac{\lambda z}{3} e^{-g(\lambda z)/\lambda^2}\,dz.
   $$
   Substituting $z = z_0(\gamma) y$ shows that the integral is increasing in $\gamma$ whenever $\frac{d}{dz}[\log(z^2 e^{-g(\lambda z)/\lambda^2})] = \frac{2}{z} - \frac{z}{1 + \lambda z} < 0$, which holds for all $z \ge 3$ at $\lambda = 251/250$. Hence replacing $\gamma$ by $\beta = \beta_V(r_L)$ is conservative. Keeping the first negative lobe $[z_0, 3z_0]$ directly, dropping the nonnegative lobe $[3z_0, 5z_0]$, and bounding the tail $[5z_0, \infty)$ via convexity of $g$ ($g(\lambda z) \ge g(\lambda z_5) + \lambda^2 \alpha (z - z_5)$ with $z_5 = 5 z_0$, $t_5 = \lambda z_5$, and $\alpha = \frac{t_5}{\lambda(1 + t_5)}$) yields
   $$
   \mathrm{NEG}(\beta) := \int_{z_0}^{3z_0} \left|\cos\!\left(\frac{\beta z}{2}\right)\right| \frac{\lambda z}{3} e^{-g(\lambda z)/\lambda^2}\,dz
   + \frac{\lambda}{3} e^{-g(\lambda z_5)/\lambda^2}\left(\frac{z_5}{\alpha} + \frac{1}{\alpha^2}\right).
   $$

Cancelling the common nonnegative factor $\sum_{j=1}^{d} \frac{2\delta_j^3}{r^2} = 2 r S_3(v)$ across all coordinates, certifying $\mathrm{POS}_{\mathrm{LB}} > \mathrm{NEG}_{\mathrm{UB}}$ on all 12 rational cells covering $[0, 3\pi/C]$ (Gate 5) establishes $E = 0$ uniformly in all dimensions $d \ge 1$. Together with the Gaussian overlap inequality
$$
h^*_{\mathrm{Gauss}}(w_V; C) = \frac{1}{Z_V} \int_{-3}^{3} e^{-V(s_1)} \left[ \int_{-3}^{3} \Phi\!\left( -\frac{\pi}{2C}|s_1 - s_2| + \frac{C}{\pi}\frac{V(s_1) - V(s_2)}{|s_1 - s_2|} \right) ds_2 \right] ds_1 > 2,
$$
this certifies $C_{24a} \le C$ unconditionally.

## 2. Degree-12 (Dodecic) Witness

We set $C_{\mathrm{ub}} = 683832318514839444340893749 / 100000000000000000000000000 = 6.83832318514839444340893749$ and take the even degree-12 potential $V(s) = \sum_{k=1}^{6} c_k s^{2k}$ with exact rational coefficients stored in `cert_c24a_deg12.json`. Both verifiers independently certify Gates 0 through 5 ($V''_{\min} \ge 0.061416581711 > 0$, $V(3) \approx 0.277087494763 \le \pi/2$, $\beta_V(0) \approx 0.805858477360 < \pi/3$, and all 12 active cells satisfy $\mathrm{POS}_{\mathrm{LB}}/\mathrm{NEG}_{\mathrm{UB}} > 1.35$).

## 3. Orthogonal Dual Certification of $h^*_{\mathrm{Gauss}}(w_V; C_{\mathrm{ub}}) > 2$

### Route 1: Direct 2D Complex-Analytic Integration (`verify_c24a_arb.py`)

Splitting $s_2 \in [-3, s_1]$ and $[s_1, 3]$ via affine substitutions $t \in [0, 1]$ yields an entire integrand in $(s_1, t) \in \mathbb{C}^2$. `verify_c24a_arb.py` evaluates $Z_V$ and $I_V$ directly via FLINT's native Petras/Johansson integrator `acb.integral` in 50-digit ball arithmetic, certifying $h^*_{\mathrm{Gauss}} - 2 = 6.1554921 \times 10^{-29} \pm 2.47 \times 10^{-37} > 0$.

### Route 2: Order-10 Taylor-in-$\delta$ Gaussian Moment Expansion (`verify_c24a_intiv.py`)

Write $V(s) = c_1 s^2 + \Delta(s)$ with $\Delta(s) = \sum_{k=2}^{6} c_k s^{2k}$, so $u(s_1, s_2) = u_0(s_1, s_2) + \delta(s_1, s_2)$ where $u_0$ is affine in $(s_1, s_2)$ and $|\delta(s_1, s_2)| \le \delta_{\max} = \frac{C}{\pi} M_{\Delta'}$, with $M_{\Delta'} \le \sum_{k=2}^{6} (2k) 3^{2k-1} |c_k|$. Expanding $\Phi(u_0 + \delta)$ to order $K = 10$ around $u_0$ yields analytic inner Gaussian moments $I_m(a, b) = \int_a^b u^m \phi(u)\,du$. Scalar moments $I_m[0]$ are computed by the contraction backward recurrence $I_{m-2} = (I_m + b^{m-1}\phi(b) - a^{m-1}\phi(a))/(m - 1)$ seeded from $M_{\mathrm{top}} = M + 80$, while derivative entries $I_m[d]$ ($d \ge 1$) are computed directly by the Fundamental Theorem of Calculus:
$$
\frac{d}{ds} I_m(a(s), b(s)) = b'(s)\, b(s)^m \phi(b(s)) - a'(s)\, a(s)^m \phi(a(s)).
$$

**Elementary Order-10 Remainder Proof:** Since $\Phi^{(11)}(u) = \phi^{(10)}(u) = H_{10}(u)\phi(u)$ with $H_{10}(u) = u^{10} - 45u^8 + 630u^6 - 3150u^4 + 4725u^2 - 945$, setting $t = u^2 \ge 0$ and comparing term-by-term against $30240\, e^{t/2} \ge 30240 \sum_{m=0}^{5} \frac{t^m}{2^m m!}$ (ratios $945, 9450, 25200, 30240, 17280, 3840 \le 30240$) gives $|H_{10}(u)| \le 30240\,e^{u^2/2}$ for all $u \in \mathbb{R}$. Together with $\sqrt{2\pi} > 12/5$, this yields $|\Phi^{(11)}(u)| \le 12600$. Integrating over $[-3, 3]$ (length $6$) with normalized outer density $w_V$ gives
$$
|h^*_{\mathrm{Gauss}} - h^*_{\mathrm{Taylor10}}| \le 6 \cdot \frac{12600}{11!} \delta_{\max}^{11} = \frac{1}{528} \delta_{\max}^{11} < 9.54 \times 10^{-34},
$$
which is more than $64{,}000\times$ smaller than the Arb-certified margin ($6.15 \times 10^{-29}$) and more than $50{,}000\times$ smaller than the integer-interval certified lower margin ($4.83 \times 10^{-29}$).
