# Global Topology of Comoving Space: Exact Flat-Manifold Bounds, Harmonic Selection Rules, and Audit of Synthetic $T^3$ Matched-Circle Simulations

## 1. Scope and Honest Status

`PC-000126` asks whether comoving spatial hypersurfaces of our Universe are simply connected or multiply connected—and, if multiply connected, to determine the global three-manifold topology and shortest noncontractible loop length $L_{\min}$ using matched circles on the CMB last-scattering surface (LSS) and off-diagonal anisotropic correlations in CMB temperature, CMB polarization, and 3D large-scale structure (LSS/matter density).

This contribution is a **partial result**. It does **not** settle `PC-000126`, and it does **not** execute the scoped Planck 2015 SMICA/UT78 matched-circle checker milestone (no Planck FITS sky map, real UT78 mask, or real half-ring noise realization is included or analyzed here). Instead, it delivers:

1. **Three self-contained, problem-directed theorems** (Theorems 1–3) proved analytically and verified with `sympy`, `numpy`/`scipy`, and 80-digit outward-rounded `python-flint` `arb` intervals (strictly enclosing `lo <= x <= hi`).
2. **A lossless archive and complete audit of all 8 bundled `solve.cpp` simulation shards** (`data/results_0.json.gz`–`data/results_7.json.gz`, `49,730` B raw / `24,150` B deterministic `gzip -9 -n`, `1,024` null + `1,024` cubic-$T^3$ realizations, `64,520,192` orientation evaluations), documenting **six concrete discrepancies/limitations** rather than misrepresenting a synthetic surrogate as solving `PC-000126`.
3. **A verified literature benchmark comparison** linking all published angular bounds and loop-length limits directly to the parameter sweep in `solve.cpp`.

All results are reproduced deterministically by `PYTHONDONTWRITEBYTECODE=1 sh verify.sh` (runtime ~`4 s`, `13/13` non-tautological fail-closed tamper tests).

---

## 2. Theorem 1 — Matched-Circle Geometry, Observer-Position Blind Spots in $E_1$–$E_6$, and Cubic $T^3$ Shell Multiplicity

Let $M = \mathbb{R}^3 / \Gamma$ be a compact orientable Euclidean 3-manifold (one of the six Hantzsche–Wendt / Fedorov–Bieberbach classes $E_1$–$E_6$), where the discrete torsion-free subgroup $\Gamma \subset \mathrm{Isom}^+(\mathbb{R}^3)$ acts freely and properly discontinuously. Fix an observer at $x_0 \in \mathbb{R}^3$ and comoving last-scattering radius $R_* > 0$, with diameter $D_{\mathrm{LSS}} = 2 R_*$. Define the global shortest noncontractible loop length and observer-local clone distance by

$$L_{\min}(\Gamma) = \inf_{x \in \mathbb{R}^3} \min_{g \in \Gamma \setminus \{e\}} \|g(x) - x\|, \qquad L_{\mathrm{obs}}(x_0; \Gamma) = \min_{g \in \Gamma \setminus \{e\}} \|g(x_0) - x_0\|.$$

### Theorem 1A (Exact Screw-Motion Distance and Matched-Circle Criterion)

Every nontrivial $g \in \Gamma \setminus \{e\}$ is either a pure translation $g(x) = x + t_g$ ($t_g \neq 0$) or a screw motion

$$g(x) = R(\hat{a}, \theta_g)(x - p_g) + p_g + L_g \hat{a}$$

about an invariant axis $A_g = p_g + \mathbb{R}\hat{a}$ ($\|\hat{a}\| = 1$) with rotation angle $\theta_g \in (0, 2\pi)$ and axial shift $L_g \neq 0$. Writing $\rho_\perp(x_0, A_g) = \|(I - \hat{a}\hat{a}^\top)(x_0 - p_g)\|$ for the perpendicular distance from $x_0$ to $A_g$, the clone distance satisfies

$$d_g(x_0)^2 := \|g(x_0) - x_0\|^2 = L_g^2 + 4\sin^2\!\left(\frac{\theta_g}{2}\right)\rho_\perp(x_0, A_g)^2.$$

Moreover, the last-scattering spheres $S(x_0, R_*)$ and $S(g(x_0), R_*)$ intersect in a nondegenerate circle **if and only if** $0 < d_g(x_0) < 2 R_*$, producing a matched-circle pair of opening radius

$$\alpha_g(x_0) = \arccos\!\left(\frac{d_g(x_0)}{2 R_*}\right) \in \left(0, \frac{\pi}{2}\right), \qquad r_g = R_* \sin\alpha_g(x_0),$$

identifying unit sky direction $\hat{n}_1 \in S^2$ on the circle centered at $\hat{u}_g = (g(x_0) - x_0)/d_g(x_0)$ with

$$\hat{n}_2 = R_g^{-1}\hat{n}_1 + \frac{g^{-1}(x_0) - x_0}{R_*} \in S^2$$

on the circle centered at $\hat{v}_g = (g^{-1}(x_0) - x_0)/d_g(x_0)$. For pure translations ($R_g = I$), $d_g(x_0) = \|t_g\|$ is independent of $x_0$, $\hat{v}_g = -\hat{u}_g$, and the pair is exactly back-to-back and untwisted (zero relative phase). For screw motions with $|L_g| < 2 R_*$, $g$ produces **no** matched circle through $x_0$ if and only if

$$\rho_\perp(x_0, A_g) \ge \rho_{\mathrm{crit}}(g) := \frac{\sqrt{4 R_*^2 - L_g^2}}{2 |\sin(\theta_g/2)|}.$$

**Proof.** Decompose $w = x_0 - p_g = w_\parallel \hat{a} + w_\perp$ with $w_\perp \perp \hat{a}$. Then $g(x_0) - x_0 = (R(\hat{a},\theta_g) - I)w_\perp + L_g\hat{a}$. Because $(R(\hat{a},\theta_g) - I)w_\perp \perp \hat{a}$, the Pythagorean theorem gives $\|g(x_0) - x_0\|^2 = L_g^2 + \|R(\hat{a},\theta_g)w_\perp\|^2 + \|w_\perp\|^2 - 2 w_\perp^\top R(\hat{a},\theta_g)w_\perp = L_g^2 + 2(1 - \cos\theta_g)\|w_\perp\|^2 = L_g^2 + 4\sin^2(\theta_g/2)\rho_\perp^2$. (Verified symbolically with `sympy` in `verify.py`.)

Two spheres of equal radius $R_*$ separated by $d = d_g(x_0)$ intersect in a circle of positive radius iff $0 < d < 2 R_*$. By symmetry, the radical plane sits at distance $d/2$ along $\hat{u}_g$, so $\cos\alpha_g = d/(2 R_*)$ and $r_g = R_*\sin\alpha_g$. A point $y = x_0 + R_*\hat{n}_1$ lies on $S(x_0, R_*) \cap S(g(x_0), R_*)$ iff $\|y - x_0\| = \|y - g(x_0)\| = R_*$. Applying the isometry $g^{-1}$ maps $y$ to $y' = g^{-1}(y) = x_0 + R_*\hat{n}_2$, where $\hat{n}_2 = (g^{-1}(x_0 + R_*\hat{n}_1) - x_0)/R_* = R_g^{-1}\hat{n}_1 + (g^{-1}(x_0) - x_0)/R_*$ satisfies $\|\hat{n}_2\| = 1$ and $\hat{n}_2 \cdot \hat{v}_g = +\cos\alpha_g$ (equivalently, since $\hat{v}_g = (g^{-1}(x_0) - x_0)/d_g(x_0) = -\hat{z}$ when $\hat{u}_g = +\hat{z}$ and $R_g$ preserves $\hat{z}$, this reads $n_{2,z} = -\cos\alpha_g$, i.e. $\hat{n}_2 \cdot (-\hat{z}) = +\cos\alpha_g$; checked symbolically in `sympy`). Setting $d_g(x_0) \ge 2 R_*$ immediately yields $\rho_\perp(x_0, A_g) \ge \rho_{\mathrm{crit}}(g)$. $\square$

### Theorem 1B (Sharp Hidden-Loop Blind Spots for $E_1$–$E_6$)

Consider the canonical orthogonal/hexagonal realizations of the six compact orientable Euclidean 3-manifolds with base lattice scale $L_\perp$ and screw-axis period $L_z$:

| Manifold | Generators ($\mathbf{e}_1 = (L_\perp, 0, 0)$) | Sharp $\inf (L_{\min}/D_{\mathrm{LSS}})$ given $L_{\mathrm{obs}}(x_0) \ge D_{\mathrm{LSS}}$ | Minimal-height threshold $L_\perp / R_*$ (at $L_z = 2 R_*$) | Optimal blind-spot observer $x_0$ |
| --- | --- | --- | --- | --- |
| $E_1$ (3-torus) | $t_1, t_2, t_3$ | $1$ | $2$ (no blind spot) | any $x_0$ (homogeneous) |
| $E_2$ (half-turn) | $t_1, t_2$ ($\perp$), $s = R(\pi)\!+\!\tfrac{L_z}{2}\hat{z}$ | $1/2$ | $\sqrt{6} \in [2.44948974, 2.44948975]$ | $(L_\perp/4, L_\perp/4, z)$ |
| $E_3$ (quarter-turn) | $t_1, t_2$ ($\perp$), $s = R(\tfrac{\pi}{2})\!+\!\tfrac{L_z}{4}\hat{z}$ | $1/4$ | $\tfrac{3\sqrt{6}}{2} \in [3.67423461, 3.67423462]$ | $(L_\perp/3, L_\perp/6, z)$ |
| $E_4$ (third-turn) | hex. $t_1, t_2$, $s = R(\tfrac{2\pi}{3})\!+\!\tfrac{L_z}{3}\hat{z}$ | $1/3$ | $\sqrt{32/3} \in [3.26598632, 3.26598633]$ | $(L_\perp/3, 0, z)$ |
| $E_5$ (sixth-turn) | hex. $t_1, t_2$, $s = R(\tfrac{\pi}{3})\!+\!\tfrac{L_z}{6}\hat{z}$ | $1/6$ | $\tfrac{\sqrt{137 + 24\sqrt{15}}}{3} \in [5.05471837, 5.05471838]$ | $(x^* L_\perp, y^* L_\perp, z)$ |
| $E_6$ (Hantzsche–Wendt) | $g_1, g_2, g_3$ (half-lengths $a, b, c$) | $1/2$ | witness $a = b = \sqrt{6} R_*$, $c = R_*$ | $(a/4, b/4, c/2)$ |

Here $u^* = (685 - 120\sqrt{15})/1447 \in [0.1522059422, 0.1522059423]$, $x^* = (113 u^* + 35)/140 \in [0.3728519391, 0.3728519392]$, and $y^* = \sqrt{3}(35 - 47 u^*)/420 \in [0.1148362911, 0.1148362912]$.

**Proof.**

- **Universal lower bounds:** In $E_1$, all nontrivial elements are pure translations, so $L_{\mathrm{obs}}(x_0) \equiv L_{\min} \ge D_{\mathrm{LSS}}$. In $E_2, E_3, E_4, E_5$, the $q$-th power of the generating screw ($q = 2, 4, 3, 6$ respectively) is the pure vertical translation $(0, 0, L_z)$. Avoiding matched circles from that translation forces $L_z \ge 2 R_* = D_{\mathrm{LSS}}$, while the screw itself has minimum displacement $L_z/q$, so $L_{\min} \le L_z/q$ and necessarily $L_{\min}/D_{\mathrm{LSS}} \ge 1/q$ for fixed-base orthogonal/hexagonal families (note: general sheared/tilted lattices in $E_2$–$E_5$ can only change the horizontal thresholds, whereas $s^q$ remains a pure translation of length $L_z$ along $\hat{z}$). In $E_6$, with generators $g_1(x,y,z) = (x+a, -y+b, -z)$, $g_2(x,y,z) = (-x, y+b, -z+c)$, $g_3(x,y,z) = (-x+a, -y, z+c)$, we have $g_1^2 = t_{2a}$, $g_2^2 = t_{2b}$, $g_3^2 = t_{2c}$, and $g_1 g_2 = t_{2c}^{-1} g_3$ (verified symbolically). Avoiding pure-translation circles forces $2a, 2b, 2c \ge 2 R_*$, hence $L_{\min} = \min(a, b, c) \ge R_* = D_{\mathrm{LSS}}/2$.

- **Exact horizontal thresholds and global optimality via radical-axis sub-triangle disk covers (at $R_* = 1$, $L_z = 2$):**
  1. **$E_2$:** Half-turn screw axes form the lattice $\frac{L_\perp}{2}\mathbb{Z}^2$ with $L_1 = 1$, $4\sin^2(\pi/2) = 4$. The maximum distance from $\mathbb{R}^2$ to $\frac{L_\perp}{2}\mathbb{Z}^2$ is $\rho_{\perp,\max} = L_\perp/(2\sqrt{2})$ at $(L_\perp/4, L_\perp/4)$. Thus $d_g^2 \ge 1 + 4(L_\perp^2/8) = 1 + L_\perp^2/2 \ge 4 \iff L_\perp \ge \sqrt{6}$. Moreover, for $L_\perp \ge 2\sqrt{3}\,R_*$ the excluded open disks of radius $\rho_{\mathrm{crit}} = \frac{\sqrt{3}}{2} R_*$ around $\frac{L_\perp}{2}\mathbb{Z}^2$ are pairwise disjoint, giving the **exact blind-spot volume fraction**
     $$f_{\mathrm{blind}}^{(E_2)}(L_\perp) = 1 - \frac{4\pi (\tfrac{3}{4} R_*^2)}{L_\perp^2} = 1 - \frac{3\pi R_*^2}{L_\perp^2},$$
     equal to $1 - \pi/4 \in [0.21460183, 0.21460184]$ at $L_\perp = 2\sqrt{3}\,R_* \in [3.46410161, 3.46410162]\,R_*$.
  2. **$E_3$:** Cosets $k \equiv 1, 3 \pmod 4$ ($\theta = \pm\pi/2$, $4\sin^2 = 2$, $L = 1/2$) have screw axes at $\mathbb{Z}^2 + \{(0,0), (\tfrac{1}{2},\tfrac{1}{2})\}$ (scaled by $L_\perp$). Coset $k \equiv 2 \pmod 4$ ($\theta = \pi$, $4\sin^2 = 4$, $L = 1$) has screw axes at $\frac{1}{2}\mathbb{Z}^2$. Avoiding all circles requires $L_\perp^2 \ge \max\!\left(\frac{15}{8 d_1^2}, \frac{3}{4 d_2^2}\right)$, where $d_1, d_2$ are unit-scaled distances to those two axis sets. By $p4m$ reflection symmetry (which preserves both axis lattices), $\inf_{\mathbb{R}^2}$ is attained inside the right triangle $T_3 = \operatorname{conv}\{v_1=(0,0),\, v_2=(\tfrac{1}{2},0),\, v_3=(\tfrac{1}{2},\tfrac{1}{2})\}$. Equating $d_1((x,y),v_1)^2 = d_1((x,y),v_3)^2$ and $2 d_1^2 = 5 d_2((x,y),v_2)^2$ yields the interior point $p = (\tfrac{1}{3}, \tfrac{1}{6})$ with $r_1^2 = r_3^2 = \tfrac{5}{36}$, $r_2^2 = \tfrac{1}{18}$, and $L_\perp^2 = \tfrac{27}{2}$. The three pairwise radical axes pass through $p$ orthogonally to the three edges of $T_3$ and meet the open edges at $e_{12} = (\tfrac{1}{3}, 0)$, $e_{23} = (\tfrac{1}{2}, \tfrac{1}{6})$, and $e_{31} = (\tfrac{1}{4}, \tfrac{1}{4})$. Connecting $p$ to $\{v_1, e_{12}, v_2, e_{23}, v_3, e_{31}\}$ partitions $T_3$ into six closed right sub-triangles (areas `1/36, 1/72, 1/72, 1/36, 1/48, 1/48`, summing to `1/8 = Area(T_3)`). On each sub-triangle $\operatorname{conv}(p, v_i, e_{ij})$, we have $\|p - v_i\|^2 = r_i^2$, $\|v_i - v_i\|^2 = 0 < r_i^2$, and $\|e_{ij} - v_i\|^2 = r_i^2 - \|p - e_{ij}\|^2 < r_i^2$ (`d^2 - r^2` equals `-1/36` for $e_{12}, e_{23}$ and `-1/72` for $e_{31}$). By strict convexity of $q \mapsto \|q - v_i\|^2$, every point $q \in \operatorname{conv}(p, v_i, e_{ij}) \setminus \{p\}$ satisfies $\|q - v_i\| < r_i$ strictly. Hence every $q \in T_3 \setminus \{p\}$ falls strictly inside at least one open disk $D(v_i, r_i)$ (making $L_\perp^2$ strictly larger than $27/2$), proving that $p = (\tfrac{1}{3}, \tfrac{1}{6})$ and $L_\perp^* = 3\sqrt{6}/2$ are uniquely globally optimal in $T_3$ (and over $\mathbb{R}^2$ up to $p4m$ symmetry; verified symbolically in `verify.py`).
  3. **$E_4$:** Cosets $k \equiv 1, 2 \pmod 3$ ($\theta = \pm 2\pi/3$, $4\sin^2 = 3$, $L = 2/3$) have screw axes at $(I - R(2\pi/3))^{-1}\Lambda_\perp = \Lambda_\perp + \{0, \tfrac{1}{3}(\mathbf{e}_1+\mathbf{e}_2), \tfrac{2}{3}(\mathbf{e}_1+\mathbf{e}_2)\}$, a triangular lattice of nearest-neighbor spacing $L_\perp/\sqrt{3}$. Its circumradius is $L_\perp/3$ (attained at $(L_\perp/3, 0)$), so $d_g^2 \ge 4/9 + 3(L_\perp^2/9) = 4/9 + L_\perp^2/3 \ge 4 \iff L_\perp \ge \sqrt{32/3}$.
  4. **$E_5$:** Cosets $k = 1, 5$ ($\theta = \pm\pi/3$, $4\sin^2 = 1$, $L = 1/3$) have axes at $\Lambda_\perp$ ($\det(I-R)=1$); $k = 2, 4$ ($\theta = \pm 2\pi/3$, $4\sin^2 = 3$, $L = 2/3$) have axes at the $E_4$ triangular lattice; $k = 3$ ($\theta = \pi$, $4\sin^2 = 4$, $L = 1$) has axes at $\frac{1}{2}\Lambda_\perp$. Avoiding all circles requires $L_\perp^2 \ge \max\!\left(\frac{35}{9 d_6^2}, \frac{32}{27 d_3^2}, \frac{3}{4 d_2^2}\right)$. By $p6mm$ reflection symmetry (preserving all three axis lattices), $\inf_{\mathbb{R}^2}$ is attained in the $30^\circ\text{--}60^\circ\text{--}90^\circ$ fundamental triangle $T_5 = \operatorname{conv}\{v_6=(0,0),\, v_2=(\tfrac{1}{2},0),\, v_3=(\tfrac{1}{2},\tfrac{1}{2\sqrt{3}})\}$. Equating all three ratios yields $27 d_6^2 = 140 d_2^2$ and $32 d_6^2 = 105 d_3^2$; setting $u = d_6^2$, linear elimination gives $x(u) = (113 u + 35)/140$, $y(u) = \sqrt{3}(35 - 47 u)/420$, and $1447 u^2 - 1370 u + 175 = 0$. The interior root $u^* = (685 - 120\sqrt{15})/1447$ yields $p = (x^*, y^*) \in \operatorname{int}(T_5)$, radii $r_6^2 = u^*$, $r_2^2 = \tfrac{27}{140} u^*$, $r_3^2 = \tfrac{32}{105} u^*$, and $(L_\perp^*)^2 = \frac{35}{9 u^*} = \frac{137 + 24\sqrt{15}}{9}$. Again, the three pairwise radical axes pass through $p$ orthogonally to the edges of $T_5$ and intersect the open edges at $e_{62} = (x^*, 0)$, $e_{23} = (\tfrac{1}{2}, y^*)$, and $e_{36} = (\tfrac{3}{4}(x^* + y^*/\sqrt{3}),\, \tfrac{\sqrt{3}}{4}(x^* + y^*/\sqrt{3}))$, partitioning $T_5$ into six closed right sub-triangles whose areas sum exactly to $\frac{1}{8\sqrt{3}} = \operatorname{Area}(T_5)$. On each sub-triangle $\operatorname{conv}(p, v_i, e_{ij})$, orthogonality gives $\|e_{ij} - v_i\|^2 = r_i^2 - \|p - e_{ij}\|^2 < r_i^2$ strictly while $\|p - v_i\|^2 = r_i^2$ and $\|v_i - v_i\|^2 = 0 < r_i^2$. By strict convexity of $q \mapsto \|q - v_i\|^2$, every point $q \in T_5 \setminus \{p\}$ lies strictly inside at least one open disk $D(v_i, r_i)$, establishing unique global optimality of $p$ and $L_\perp^* = \sqrt{137 + 24\sqrt{15}}/3$ in $T_5$ (and over $\mathbb{R}^2$ up to $p6mm$ symmetry; all orthogonalities, open-edge bounds, strict inequalities, and exact area sum verified in `verify.py`).
  5. **$E_6$:** At $a = b = \sqrt{6} R_*$, $c = R_*$, and $x_0 = (a/4, b/4, c/2)$, every $g_3$-coset screw has $d_{g_3}^2 \ge c^2 + 4(a^2/16 + b^2/16) = 4 R_*^2$, every $g_1$-coset screw has $d_{g_1}^2 \ge a^2 + 4(b^2/16 + c^2/4) = 8.5 R_*^2$, every $g_2$-coset screw has $d_{g_2}^2 \ge b^2 + 4(a^2/16) = 7.5 R_*^2$, and all pure translations have length $\ge 2 c = 2 R_*$.

All six witnesses are independently confirmed by brute-force enumeration of all nearby coset elements in `verify.py` (each attaining exact minimum $d_g(x_0) = 2.000000\,R_*$, while tamper tests `T5`–`T7` confirm that reducing $L_\perp$ slightly below the threshold immediately exposes a matched circle with $d_g < 2 R_*$). $\square$

*Remark:* Theorem 1B reproduces and sharpens analytically the observation of Petersen et al. (`arXiv:2211.02603`, COMPACT Part I) that in all orientable Euclidean topologies except $E_1$, the shortest noncontractible loop can evade an observer and fall below $D_{\mathrm{LSS}}$ by a factor ranging from $2$ to at least $6$.

### Theorem 1C (Cubic $T^3$ Lattice-Shell Circle Multiplicity and Disjoint-Cap Threshold)

For a cubic 3-torus $E_1 = \mathbb{R}^3/(L\mathbb{Z}^3)$ with $L = 2 R_* \cos\alpha$ ($\alpha \in (0, \pi/2)$), distinct matched-circle pairs correspond to antipodal pairs $\{\pm \mathbf{n}\} \subset \mathbb{Z}^3 \setminus \{0\}$ with $\|\mathbf{n}\|_2 < 1/\cos\alpha$:

- $0 < \alpha \le 45^\circ = \arccos(1/\sqrt{2})$: **3** pairs ($\|\mathbf{n}\|^2 = 1$; exact tangency at $45^\circ$, pairwise strictly disjoint caps for $\alpha < 45^\circ$);
- $45^\circ < \alpha \le \arccos(1/\sqrt{3}) \in [54.7356103172^\circ, 54.7356103173^\circ]$: **9** pairs ($3 + 6$ face diagonals, $\|\mathbf{n}\|^2 \le 2$);
- $\arccos(1/\sqrt{3}) < \alpha \le 60^\circ = \arccos(1/2)$: **13** pairs ($3 + 6 + 4$ space diagonals, $\|\mathbf{n}\|^2 \le 3$).

All four opening angles swept by `solve.cpp` ($\alpha \in \{25^\circ, 30^\circ, 35^\circ, 40^\circ\}$) lie strictly inside the 3-pair disjoint-cap regime, with 80-dps `arb` ratios $L/D_{\mathrm{LSS}} = \cos\alpha$:

| $\alpha$ | $L/D_{\mathrm{LSS}} = \cos\alpha$ | $k_{\min} R_* = \pi/\cos\alpha$ | Pairs |
| --- | --- | --- | --- |
| $25^\circ$ | `[0.9063077870, 0.9063077871]` | `[3.46636396, 3.46636397]` | `3` |
| $30^\circ$ | `[0.8660254037, 0.8660254038]` | `[3.62759872, 3.62759873]` | `3` |
| $35^\circ$ | `[0.8191520442, 0.8191520443]` | `[3.83517647, 3.83517648]` | `3` |
| $40^\circ$ | `[0.7660444431, 0.7660444432]` | `[4.10105795, 4.10105796]` | `3` |

---

## 3. Theorem 2 — Exact Cubic $T^3$ Harmonic Covariance, $O_h$ Selection Rules, and Spectral Audit

Let $\Delta T(\hat{n}) = \sum_{\mathbf{k} \in \Lambda^* \setminus \{0\}} \Phi_{\mathbf{k}} W(k) e^{i \mathbf{k}\cdot(R_*\hat{n})}$ be a real scalar field on cubic $T^3$ ($\Lambda^* = \frac{2\pi}{L}\mathbb{Z}^3$) with independent zero-mean modes satisfying $\mathbb{E}[\Phi_{\mathbf{k}}\Phi_{\mathbf{k}'}^*] = P_\Phi(k)\delta_{\mathbf{k},\mathbf{k}'}$ (and $\Phi_{-\mathbf{k}} = \Phi_{\mathbf{k}}^*$).

### Theorem 2A (Covariance Matrix, $O_h$ Selection Rules, and Quadrupole Splitting)

The spherical-harmonic covariance matrix is exactly

$$\langle a_{\ell m} a_{\ell' m'}^* \rangle_{T^3} = (4\pi)^2 i^{\ell - \ell'} \sum_{\mathbf{k} \in \Lambda^* \setminus \{0\}} P_\Phi(k) W(k)^2 j_\ell(k R_*) j_{\ell'}(k R_*) Y_{\ell m}^*(\hat{k}) Y_{\ell' m'}(\hat{k}),$$

which holds for **every** side length $L$—including $L > D_{\mathrm{LSS}}$, where zero matched circles exist. Consequently:

1. **Parity and reality:** $\langle a_{\ell m} a_{\ell' m'}^* \rangle = 0$ whenever $\ell + \ell'$ is odd, and every covariance entry is purely real (since $i^{\ell-\ell'} \in \{\pm 1\}$ for even $\ell+\ell'$, and pairing $\mathbf{k}, -\mathbf{k}$ combines with $Y_{\ell,-m}$ symmetry under $O_h$).
2. **Azimuthal $C_4$ rule:** $\langle a_{\ell m} a_{\ell' m'}^* \rangle = 0$ whenever $m \not\equiv m' \pmod 4$.
3. **Exact Schur-lemma quadrupole splitting ($V_2 = E_g \oplus T_{2g}$):** For the first two cubic wavevector shells $S_1 = \{\|\mathbf{n}\|^2 = 1\}$ (6 unit vectors) and $S_2 = \{\|\mathbf{n}\|^2 = 2\}$ (12 unit vectors), the shell sums $M_{\ell m, \ell' m'}^{(S)} := \sum_{\hat{k} \in S} Y_{\ell m}^*(\hat{k}) Y_{\ell' m'}(\hat{k})$ evaluate exactly to:

| Shell | $M_{20,20}$ | $M_{21,21}$ | $M_{22,22}$ | $M_{22,2,-2}$ | $E_g = M_{22,22}+M_{22,2,-2}$ | $T_{2g} = M_{22,22}-M_{22,2,-2}$ | Off-diagonal $M_{20,40}$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $S_1$ ($6$ modes) | $\frac{15}{4\pi}$ | $0$ | $\frac{15}{8\pi}$ | $\frac{15}{8\pi}$ | $\frac{15}{4\pi} = M_{20,20}$ | $0 = M_{21,21}$ | $\frac{15\sqrt{5}}{16\pi}$ |
| $S_2$ ($12$ modes) | $\frac{15}{8\pi}$ | $\frac{15}{4\pi}$ | $\frac{45}{16\pi}$ | $-\frac{15}{16\pi}$ | $\frac{15}{8\pi} = M_{20,20}$ | $\frac{15}{4\pi} = M_{21,21}$ | $-\frac{75\sqrt{5}}{64\pi}$ |

Thus even a perfectly symmetric cubic torus generates an **anisotropic** quadrupole covariance whenever $S_1$ and $S_2$ carry unequal radial weights $P_\Phi(k) W(k)^2 j_2(k R_*)^2$, and generates nonzero off-diagonal coupling $\langle a_{2,0} a_{4,0}^* \rangle \neq 0$ (numerically $-0.032910$ on the `n_kmax=4`, `dk=3.5` test lattice in `verify.py`).

**Proof.** Substitute Rayleigh's plane-wave expansion $e^{i\mathbf{k}\cdot R_*\hat{n}} = 4\pi \sum_{\ell,m} i^\ell j_\ell(k R_*) Y_{\ell m}^*(\hat{k}) Y_{\ell m}(\hat{n})$ into $a_{\ell m} = \int_{S^2} \Delta T(\hat{n}) Y_{\ell m}^*(\hat{n})\,d\Omega$, use orthonormality, and take the expectation with $\mathbb{E}[\Phi_{\mathbf{k}}\Phi_{\mathbf{k}'}^*] = P_\Phi(k)\delta_{\mathbf{k},\mathbf{k}'}$. Because $\Lambda^*$ is invariant under inversion $\mathbf{k} \mapsto -\mathbf{k}$, each term is paired with $(-1)^{\ell+\ell'}$, cancelling all odd $\ell + \ell'$. Invariance under $z$-axis rotation $\phi \mapsto \phi + \pi/2$ multiplies $Y_{\ell m}^* Y_{\ell' m'}$ by $e^{i(m'-m)\pi/2}$, forcing $m \equiv m' \pmod 4$. Reality follows from invariance under the reflection $(x, y, z) \mapsto (x, -y, z)$, which conjugates $Y_{\ell m}^* Y_{\ell' m'}$ while leaving $\Lambda^*$ and $k$ unchanged, combined with $i^{\ell-\ell'} \in \mathbb{R}$ for even $\ell+\ell'$. The $S_1$ and $S_2$ rational entries and $E_g/T_{2g}$ degeneracies are verified identically in `sympy`. $\square$

### Theorem 2B (Poisson Spherical-Bessel Barrier and Exact Spectral Mismatch in `solve.cpp`)

For every integer $\ell \ge 0$ and real $x \ge 0$,

$$|j_\ell(x)| \le \frac{x^\ell}{(2\ell + 1)!!}.$$

**Proof.** From Poisson's integral representation $j_\ell(x) = \frac{x^\ell}{2^{\ell+1}\ell!} \int_{-1}^{1} (1 - t^2)^\ell \cos(xt)\,dt$, bound $|\cos(xt)| \le 1$ and evaluate $\int_{-1}^{1}(1-t^2)^\ell\,dt = \frac{2^{2\ell+1}(\ell!)^2}{(2\ell+1)!}$ (checked via `sympy` for $\ell=0\dots 6$ and numerically for $\ell=0\dots 12$, $x \in [0.1, 20]$). Cancelling factors gives $\frac{2^\ell \ell!}{(2\ell+1)!} = \frac{1}{(2\ell+1)!!}$. $\square$

**Consequence for `solve.cpp`:** In `synthesize_torus_sky`, modes are truncated to $1 \le \|\mathbf{n}\|^2 \le n_{\max}^2$ with $n_{\max} = 12$ (`3,576` half-space modes across `121` shells) and damped by $\sigma(n) = k^{-3/2} \exp\!\bigl(-\frac{1}{2}(\|\mathbf{n}\|/(0.65 n_{\max}))^2\bigr)$ with `2*(amp_re*cos - amp_im*sin)`, giving mode variance $w_n = 4\sigma(n)^2$. By the spherical-harmonic addition theorem, its exact orientation-averaged angular power spectrum is

$$C_\ell^{(T^3)} = 4\pi \sum_{\text{half-space }\mathbf{n}} 4\sigma(n)^2\, j_\ell(k_n R_*)^2,$$

which satisfies Parseval's identity $\sum_{\ell=0}^\infty \frac{2\ell+1}{4\pi} C_\ell^{(T^3)} = \sum_{\text{half-space}} 4\sigma(n)^2$ (verified to `max_rel_err = 2.96e-16` in `verify.py`). Comparing directly against `cmb_cl` (`lmax = 128`) reveals a severe spectral mismatch:

| Sky component | $k_{\max} R_*$ | $\ell_{\mathrm{rms}}$ | Var. fraction $\ell > 30$ | Var. fraction $\ell \ge 45$ | Var. fraction $\ell \ge 60$ |
| --- | --- | --- | --- | --- | --- |
| `cmb_cl` ($H_0$ & `bg_map`, $\ell \le 128$) | — | `49.679` | — | `0.2892` | `0.2226` |
| `T^3` synthesis ($\alpha = 25^\circ$) | `41.596` | `10.365` | `0.01070` | `4.29e-06` | — |
| `T^3` synthesis ($\alpha = 30^\circ$) | `43.531` | `10.848` | `0.01412` | `2.96e-05` | — |
| `T^3` synthesis ($\alpha = 35^\circ$) | `46.022` | `11.469` | `0.01904` | `2.16e-04` | — |
| `T^3` synthesis ($\alpha = 40^\circ$) | `49.213` | `12.266` | `0.02611` | `1.23e-03` | — |

The pure-Sachs–Wolfe $T^3$ component is **more than 4× smoother** than the `H0` null and `bg_map` background ($\ell_{\mathrm{rms}} \approx 10.4\text{--}12.3$ vs. $49.7$), with $< 0.13\%$ of its variance at $\ell \ge 45$ compared to $28.92\%$ in `cmb_cl`.

---

## 4. Theorem 3 — CSS Statistic Identities, $SO(3)/O$ Triple-Covering, Galactic-Cut Eligibility, and Order-Statistic Uncertainty

### Theorem 3A (CSS Bounds, Attenuation, Decomposition, and Angular-Offset Sensitivity)

For paired unmasked circle vectors $x, y \in \mathbb{R}^M$ ($(x, y) \neq (0, 0)$), define $S_{\mathrm{pair}}(x, y) = \frac{2 x^\top y}{\|x\|_2^2 + \|y\|_2^2}$. Then:

1. **Range:** $|S_{\mathrm{pair}}(x, y)| \le 1$, with equality $+1 \iff x = y$ and $-1 \iff x = -y$ (since $\|x \mp y\|_2^2 = \|x\|_2^2 + \|y\|_2^2 \mp 2 x^\top y \ge 0$).
2. **Exact attenuation ratio:** Under `solve.cpp`'s mixing model $x = \sqrt{1-f}\,s + \sqrt{f}\,u + \eta_1$, $y = \sqrt{1-f}\,s + \sqrt{f}\,v + \eta_2$ with zero-mean mutually uncorrelated unit-variance $s, u, v$ and noise variance $\sigma_n^2$,
   $$\frac{\mathbb{E}[2 x^\top y]}{\mathbb{E}[\|x\|_2^2 + \|y\|_2^2]} = \frac{1 - f}{1 + \sigma_n^2}.$$
   For Regime A ($f = 0.25, \sigma_n = 0.15$), this equals $300/409 \in [0.7334963325, 0.7334963326]$; for Regime B ($f = 0.50, \sigma_n = 0.30$), it equals $50/109 \in [0.4587155963, 0.4587155964]$. (Actual finite-grid `H1 Smax` means are lower due to discrete orientation spacing, unweighted normalization, circle masking, and finite variance; see §5.)
3. **Uncentered mean-offset decomposition:** Writing $\bar{x} = M^{-1}\sum_j x_j$, $\tilde{x} = x - \bar{x}\mathbf{1}$, and similarly for $y$,
   $$S_{\mathrm{pair}}(x, y) = \frac{2 M \bar{x}\bar{y} + 2 \tilde{x}^\top\tilde{y}}{M(\bar{x}^2 + \bar{y}^2) + \|\tilde{x}\|_2^2 + \|\tilde{y}\|_2^2}.$$
   Because `solve.cpp` neither subtracts circle means nor high-pass filters, low-$\ell$ modes induce nonzero circle means $\bar{x}, \bar{y}$ that inflate $H_0$ false peaks relative to filtered searches.
4. **Angular-offset lower bound:** For any isotropic field with angular power spectrum $C_\ell \ge 0$ and finite $\ell_{\mathrm{rms}}^2 = \frac{\sum_\ell (2\ell+1)\ell(\ell+1)C_\ell}{\sum_\ell (2\ell+1)C_\ell}$, shifting directions by angle $\delta \in [0, \pi]$ satisfies
   $$\frac{C(\delta)}{C(0)} \ge 1 - \frac{\ell_{\mathrm{rms}}^2}{4}\delta^2.$$

**Proof.** Items 1–3 are direct algebraic identities (checked numerically in `verify.py`, decomposition residual `2.22e-16`). For item 4, Bernstein's inequality for Legendre polynomials gives $|P_\ell'(t)| \le P_\ell'(1) = \frac{\ell(\ell+1)}{2}$ for all $t \in [-1, 1]$; integrating over $[\cos\delta, 1]$ yields $1 - P_\ell(\cos\delta) \le \frac{\ell(\ell+1)}{2}(1 - \cos\delta) \le \frac{\ell(\ell+1)}{4}\delta^2$ (verified across $\ell = 0\dots 20$, $\delta \in [0, \pi]$). Summing against the nonnegative weights $\frac{2\ell+1}{4\pi} C_\ell / C(0)$ completes the proof. $\square$

### Theorem 3B (Exact 3-to-1 Covering of $SO(3)/O$ in `solve.cpp`)

The proper octahedral rotation group $O \subset SO(3)$ has order $|O| = 24$, so $\operatorname{Vol}_{\mathrm{Haar}}(SO(3)/O) = 8\pi^2/24 = \pi^2/3$. (Including spatial inversion $-I$, which swaps $p_1 \leftrightarrow p_2$ on each axis pair, the full symmetry group of the untwisted cubic-$T^3$ statistic $S_{\mathrm{joint}}$ is the 48-element group $O_h$.) The search domain $S^2_+ \times [0, \pi/2)$ parameterized by `(e1 in upper hemisphere, psi in [0, pi/2))` has Haar measure $2\pi \cdot (\pi/2) = \pi^2 = 3\,\operatorname{Vol}_{\mathrm{Haar}}(SO(3)/O)$ and forms an **exact 3-to-1 covering map** onto $SO(3)/O$ away from the measure-zero set where a triad axis lies on the equator $z = 0$ (each of the 3 unordered axes admits a unique representative in $S^2_+$ and a unique roll angle in $[0, \pi/2)$). Verified across `200/200` random rotations in `verify.py` (exact fiber size `3`; tamper test `T12` confirms $[0, \pi)$ gives fiber `6` and is rejected). Consequently, `n_grid_total = 98,304` searches approximately `32,768` distinct cubic orientations.

### Theorem 3C (Exact Galactic-Cut Unmasked Pair Fraction)

For a back-to-back circle pair of opening angle $\alpha \in (0, \pi/2)$ around axis $\hat{e}$ with $c = |\hat{e}_z| \in [0, 1]$, under a pure Galactic latitude cut $|z| \ge s = \sin b_{\mathrm{cut}}$, put $A = c\cos\alpha \ge 0$ and $B = \sqrt{1-c^2}\sin\alpha \ge 0$. For $B = 0$, the surviving pair fraction is $1$ if $A \ge s$ and $0$ otherwise. For $B > 0$, using symmetry in $\phi \mapsto -\phi$ and $\phi \mapsto \pi - \phi$ and writing $u = \cos\phi \in [0, 1]$, both $|A + Bu| \ge s$ and $|A - Bu| \ge s$ hold iff $u \le (A - s)/B$ or $u \ge (A + s)/B$. Setting $u_1 = \operatorname{clip}((A-s)/B, 0, 1)$ and $u_2 = \operatorname{clip}((A+s)/B, 0, 1)$ gives the exact closed-form survival fraction

$$f_{\mathrm{pair}}(\alpha, c; b_{\mathrm{cut}}) = \frac{2}{\pi}\left[\left(\frac{\pi}{2} - \arccos u_1\right) + \arccos u_2\right].$$

**Verification:** Agrees with 40,000-point quadrature to `< 1e-4` across all tested $(\alpha, c)$. Evaluated on `solve.cpp`'s `fibonacci_hemisphere(4096) x 24` grid with $b_{\mathrm{cut}} = 15^\circ$ and threshold $0.25$:

| $\alpha$ | Pure Galactic-cut eligible / `98,304` | Actual `solve.cpp` eligible / `98,304` | Hole-induced drop |
| --- | --- | --- | --- |
| $25^\circ$ | `27,577` (`28.05%`) | `21,972` (`22.35%`) | `5,605` (`-5.70%`) |
| $30^\circ$ | `35,464` (`36.08%`) | `28,693` (`29.19%`) | `6,771` (`-6.89%`) |
| $35^\circ$ | `40,868` (`41.57%`) | `34,305` (`34.90%`) | `6,563` (`-6.68%`) |
| $40^\circ$ | `50,264` (`51.13%`) | `41,046` (`41.75%`) | `9,218` (`-9.38%`) |

### Theorem 3D (Exact $N_0 = 128$ Tail-Quantile Coverage and Haar Orientation Baseline)

1. For $N_0 = 128$ i.i.d. null draws with true 99th quantile $q_{0.99}$, `solve.cpp`'s linear interpolant evaluates $0.99 \times 127 = 125.73$, i.e., $0.27 X_{(125)} + 0.73 X_{(126)}$ (0-indexed: 3rd and 2nd largest values). Exact binomial tail probabilities (80-dps `arb`) give:
   - $\Pr(X_{(127)} > q_{0.99}) = 1 - 0.99^{128} \in [0.72374833, 0.72374834]$,
   - $\Pr(X_{(126)} > q_{0.99}) \in [0.36657445, 0.36657446]$,
   - $\Pr(X_{(125)} > q_{0.99}) \in [0.13747808, 0.13747809]$.
   Thus even $X_{(126)}$ falls **below** $q_{0.99}$ more than `63.34%` of the time, while occasional extreme draws in the top 2 order statistics swing the threshold wildly.
2. For a Haar-uniform random rotation $R \in SO(3)$ reduced modulo the 24-element group $O$, the balls of geodesic radius $\theta < \pi/4$ ($45^\circ$) around $O$ are pairwise disjoint, giving the **exact** small-angle baseline
   $$\Pr\!\left(\min_{g \in O} d_{SO(3)}(R, g) < \theta\right) = \frac{24}{\pi}(\theta - \sin\theta) \qquad (0 \le \theta \le \pi/4).$$
   At $\theta = 5^\circ = \pi/36$ rad, this equals `[0.00084583, 0.00084584]` (Monte Carlo mean $\approx 40.7^\circ$, median $\approx 42.4^\circ$).

---

## 5. Complete Audit of Bundled `solve.cpp` and All 8 Simulation Shards

All 8 shards (`data/results_0.json.gz`–`data/results_7.json.gz`, `49,730` B raw / `24,150` B deterministic `gzip -9 -n`) use `n_lat=360`, `n_lon=720`, `lmax=128`, `n_kmax=12`, `n_axis=4096`, `n_roll=24`, `n_phi=256`, `n_sim_h0=128`, `n_sim_h1=128`, `gal_cut_deg=15`, `min_unmask=0.25`, `seed=1262026`, `omp_threads=128` (`64,520,192` total orientation evaluations; `17,370.81 s` cumulative wall time across the 8 independent runs). Recomputing every summary statistic from the raw sample arrays reproduces all JSON fields to **`max_stat_err = 5.00e-09`** (consistent with 10-significant-digit serialization in `solve.cpp`).

| Task | $\alpha$ | $(f_{\mathrm{non\text{-}SW}}, \sigma_n)$ | Eligible | $H_0$ mean $\pm$ sd (`p95`, `p99`, `max`) | $H_1$ mean $\pm$ sd | Power@0.05 (95% CP CI) | Power@0.01 (95% CP CI) | Med. err (deg) | Rec $<5^\circ$ (95% CP CI) | Cohen's $d$ | MW AUC |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `0` | $25^\circ$ | `(0.25, 0.15)` | `21,972` | `0.4927 ± 0.0516` (`0.5728`, `0.6419`, `0.6918`) | `0.6422 ± 0.0745` | `105/128 = 0.8203` `[0.7427, 0.8826]` | `55/128 = 0.4297` `[0.3426, 0.5201]` | `18.32` | `35/128 = 0.2734` `[0.1984, 0.3592]` | `2.333` | `0.9592` |
| `1` | $25^\circ$ | `(0.50, 0.30)` | `21,972` | `0.4723 ± 0.0466` (`0.5466`, `0.5683`, `0.5895`) | `0.5382 ± 0.0504` | `49/128 = 0.3828` `[0.2983, 0.4728]` | `33/128 = 0.2578` `[0.1846, 0.3426]` | `37.08` | `10/128 = 0.0781` `[0.0381, 0.1390]` | `1.357` | `0.8260` |
| `2` | $30^\circ$ | `(0.25, 0.15)` | `28,693` | `0.4707 ± 0.0468` (`0.5579`, `0.5966`, `0.6202`) | `0.6504 ± 0.0883` | `107/128 = 0.8359` `[0.7602, 0.8955]` | `84/128 = 0.6562` `[0.5672, 0.7379]` | `9.88` | `52/128 = 0.4062` `[0.3204, 0.4966]` | `2.543` | `0.9741` |
| `3` | $30^\circ$ | `(0.50, 0.30)` | `28,693` | `0.4519 ± 0.0409` (`0.5253`, `0.5457`, `0.5935`) | `0.5304 ± 0.0631` | `59/128 = 0.4609` `[0.3725, 0.5512]` | `52/128 = 0.4062` `[0.3204, 0.4966]` | `27.44` | `22/128 = 0.1719` `[0.1110, 0.2486]` | `1.477` | `0.8511` |
| `4` | $35^\circ$ | `(0.25, 0.15)` | `34,305` | `0.4485 ± 0.0416` (`0.5192`, `0.5681`, `0.5794`) | `0.6443 ± 0.0903` | `116/128 = 0.9062` `[0.8420, 0.9506]` | `98/128 = 0.7656` `[0.6826, 0.8359]` | `6.59` | `59/128 = 0.4609` `[0.3725, 0.5512]` | `2.785` | `0.9790` |
| `5` | $35^\circ$ | `(0.50, 0.30)` | `34,305` | `0.4296 ± 0.0409` (`0.4959`, `0.5050`, `0.5077`) | `0.5079 ± 0.0515` | `74/128 = 0.5781` `[0.4877, 0.6649]` | `64/128 = 0.5000` `[0.4104, 0.5896]` | `30.35` | `20/128 = 0.1562` `[0.0981, 0.2309]` | `1.685` | `0.8865` |
| `6` | $40^\circ$ | `(0.25, 0.15)` | `41,046` | `0.4315 ± 0.0469` (`0.5167`, `0.5561`, `0.5583`) | `0.6528 ± 0.0879` | `120/128 = 0.9375` `[0.8806, 0.9726]` | `104/128 = 0.8125` `[0.7340, 0.8760]` | `2.91` | `78/128 = 0.6094` `[0.5192, 0.6944]` | `3.143` | `0.9901` |
| `7` | $40^\circ$ | `(0.50, 0.30)` | `41,046` | `0.4262 ± 0.0435` (`0.4860`, `0.5499`, `0.5781`) | `0.5155 ± 0.0586` | `83/128 = 0.6484` `[0.5591, 0.7307]` | `29/128 = 0.2266` `[0.1573, 0.3089]` | `26.26` | `26/128 = 0.2031` `[0.1372, 0.2833]` | `1.729` | `0.9017` |

All one-sided Mann–Whitney $U$ $p$-values ($H_1 > H_0$) are $\le 9.79 \times 10^{-20}$ (`task 1` worst case; `3.78e-42` at `task 6`). Crucially, **AUC and Cohen's $d$ increase strictly monotonically with $\alpha$ in both regimes**, exposing the `task 7` anomaly: `power@0.01` drops to `29/128 = 0.2266` (below `task 1`'s `0.2578`) purely because `H0 p99` jumped to `0.5499` (vs. `0.5050` at `task 5`), exactly as predicted by Theorem 3D!

### Six Concrete Bugs, Discrepancies, and Surrogate Limitations Found

1. **Mask documentation mismatch:** `solve.cpp` line 14 states `f_sky ~ 0.78`, `solve.cpp` line 119 states `~250 small discs`, and the original README stated `f_sky ~ 0.72`; the actual code places `180` discs and yields exact `f_sky = 0.6849826168` in every shard (a hole deficit of `0.056198` below the pure Galactic cut $1 - \sin 15^\circ \in [0.7411809548, 0.7411809549]$).
2. **Severe spectral mismatch ($H_1$ torus vs. $H_0$/`bg_map`):** As quantified in Theorem 2B, `synthesize_torus_sky` (`n_kmax=12`) has $\ell_{\mathrm{rms}} \approx 10.4\text{--}12.3$ (at most `0.12%` of variance at $\ell \ge 45$), whereas `cmb_cl` (`lmax=128`) has $\ell_{\mathrm{rms}} = 49.679$ (`28.92%` of variance at $\ell \ge 45$, `22.26%` at $\ell \ge 60$).
3. **3-to-1 $SO(3)/O$ search redundancy:** Per Theorem 3B, `S^2_+ x [0, pi/2)` triple-covers $SO(3)/O$ (`98,304` grid points correspond to ~`32,768` distinct cubic orientations).
4. **Unweighted map normalization & uncentered nearest-pixel CSS statistic:** `normalize_map` (lines 352–363) averages over equirectangular pixels with uniform weight (over-weighting polar caps by $1/\sin\theta$); `eval_orientation` uses nearest-pixel lookup (`dir_to_pix`) with no circle-mean subtraction, no high-pass filtering, and no noise/beam weighting.
5. **Under-sampled `p99` tail calibration ($N_0 = 128$):** Per Theorem 3D, `p99` interpolates the 2nd and 3rd largest draws, producing wide fluctuations (`task 7`: `power@0.01 = 0.2266` vs. `task 5`: `0.5000`; `task 0`: `h0_max = 0.6918`).
6. **Synthetic surrogate, not observational data:** `solve.cpp` does not analyze Planck 2015 SMICA temperature, the real UT78 mask, or real half-ring noise power, and does not test twisted flat manifolds ($E_2$–$E_6$), non-flat geometries, polarization ($E$/$B$), or 3D density correlations.

---

## 6. Verified Literature Benchmarks

| Study | Observable / Data | Reported Bound (from opened abstract/record) | Relation to `solve.cpp` sweep |
| --- | --- | --- | --- |
| Cornish, Spergel, Starkman, Komatsu (2004), `PRL 92, 201302`, `astro-ph/0310233` | WMAP 1-yr temperature matched circles | No circles with $\alpha > 25^\circ$; scale $\ge 24\text{ Gpc}$ | `solve.cpp` starts at $\alpha = 25^\circ$ |
| Shapiro Key et al. (2007), `PRD 75, 084034`, `astro-ph/0604616` | Filtered WMAP 1-yr temperature | Reviews WMAP 1-yr $24\text{ Gpc}$ limit and extends via optimal filtering | Motivates high-pass filtering absent in `solve.cpp` |
| Bielewicz & Banday (2011), `MNRAS 412, 2104`, `1012.3549` | WMAP 7-yr W-band back-to-back circles | Rules out $\alpha_{\min} \approx 10^\circ$; flat domain $\gtrsim 27.9\text{ Gpc}$ vs. $28.3\text{ Gpc}$ diameter | $\cos 10^\circ \in [0.9848077530, 0.9848077531]$ |
| Vaudrevange et al. (2012), `PRD 86, 083526`, `1206.2939` | WMAP 7-yr general circles ($10^\circ < \alpha < 90^\circ$, $11^\circ < \theta < 180^\circ$) | Shortest closed null geodesic through us $\ge 98.5\%$ of $D_{\mathrm{LSS}}$ ($\approx 26\text{ Gpc}$) | Matches $\cos 10^\circ \approx 0.985$ |
| Planck 2013 XXVI (2014), `A&A 571, A26`, `1303.5086` | Planck 2013 temperature likelihood & circles | Cubic torus $R_i > 0.9\chi_r$ ($\Delta\ln\mathcal{L}=-5$ and 99% CL circles); chimney $>0.7\chi_r$, slab $>0.5\chi_r$ | `solve.cpp` tests $R_i/\chi_r = \cos\alpha \in [0.766, 0.906]$ |
| Planck 2015 XVIII (2016), `A&A 594, A18`, `1502.01593` | Planck 2015 $T$ + first polarization search | Cubic torus $R_i > 0.97\chi_{\mathrm{rec}}$ (likelihood and 99% CL $P$ circles); slab $>0.56\chi_{\mathrm{rec}}$ | $R_i/\chi_{\mathrm{rec}} = 0.97 \iff \alpha \in [14.0698677475^\circ, 14.0698677476^\circ]$ |
| Petersen et al. (2023), `JCAP 01 (2023) 030`, `2211.02603` | Orientable Euclidean circle limits | Loop through us $> 98.5\%$ of $D_{\mathrm{LSS}}$; global shortest loop can be $2\text{--}6\times$ shorter | Theorem 1B proves exact $1, \frac{1}{2}, \frac{1}{4}, \frac{1}{3}, \frac{1}{6}, \frac{1}{2}$ bounds |
| Eskilt et al. (2024), `JCAP 03 (2024) 036`, `2306.17112` | Eigenmodes & $a_{\ell m}$ covariance ($E_1$–$E_6, E_{11}, E_{12}, E_{16}, E_{18}$) | Nearest-clone distance $\lesssim 1.2 D_{\mathrm{LSS}}$ gives correlation signal $>$ cosmic variance | Theorem 2A illustrates exact $T^3$ off-diagonal covariance |
| Mihaylov et al. (2026), `2608.25033` | 3D density correlations ($E_1, E_3$) | 3D field reaches scales up to $25\%$ larger than 2D CMB alone | Explains why future 3D LSS is crucial beyond circles |
| Copi et al. (2026), `Nature Astronomy 10, 1437–1447`, `2606.24886` | Review of cosmic topology | Open status restated; stresses polarization and 3D surveys | Frames `PC-000126` as still open |

Note that **every** opening angle in `solve.cpp`'s parameter sweep ($\alpha \in \{25^\circ, 30^\circ, 35^\circ, 40^\circ\}$, i.e. $R_i/\chi_{\mathrm{rec}} \in [0.766, 0.906]$) lies strictly inside the parameter region already disfavored for a cubic torus by WMAP 7-year and Planck 2013/2015 ($R_i > 0.97\chi_{\mathrm{rec}}$, $\alpha < 14.07^\circ$).

---

## 7. Open Questions and What Remains

- Does real Planck 2015/2018 temperature and polarization data (with exact UT78/PR4 masks, half-ring noise, and optimal high-pass filtering) show any statistically significant matched-circle pair for $\alpha \in (0^\circ, 25^\circ]$ (including the scoped `PC-000126` $25^\circ$ single-orientation test)?
- Can off-diagonal harmonic covariance searches in CMB polarization (e.g., LiteBIRD) and 3D density/21-cm surveys exhaustively scan the high-dimensional parameter space of $E_1$–$E_6$ (especially blind-spot regions quantified in Theorem 1B), non-orientable flat manifolds, and curved (spherical/hyperbolic) 3-manifolds?
- `PC-000126` therefore remains **open**.

---

## 8. Verified References

1. N. J. Cornish, D. N. Spergel, and G. D. Starkman, *Circles in the Sky: Finding Topology with the Microwave Background Radiation*, *Class. Quantum Grav.* **15**, 2657–2670 (1998), [`doi:10.1088/0264-9381/15/9/013`](https://doi.org/10.1088/0264-9381/15/9/013), [`arXiv:astro-ph/9801212`](https://arxiv.org/abs/astro-ph/9801212).
2. C. J. Copi et al., *The topology of the Universe*, *Nature Astronomy* **10**, 1437–1447 (2026), [`doi:10.1038/s41550-026-02930-6`](https://doi.org/10.1038/s41550-026-02930-6), [`arXiv:2606.24886`](https://arxiv.org/abs/2606.24886).
3. P. Petersen et al., *Cosmic topology. Part I. Limits on orientable Euclidean manifolds from circle searches*, *JCAP* **01** (2023) 030, [`doi:10.1088/1475-7516/2023/01/030`](https://doi.org/10.1088/1475-7516/2023/01/030), [`arXiv:2211.02603`](https://arxiv.org/abs/2211.02603).
4. D. P. Mihaylov et al., *Cosmic topology. Part Va. Information content of the observable Universe*, [`arXiv:2608.25033`](https://arxiv.org/abs/2608.25033) (2026).
5. J. R. Eskilt et al., *Cosmic topology. Part IIa. Eigenmodes, correlation matrices, and detectability of orientable Euclidean manifolds*, *JCAP* **03** (2024) 036, [`doi:10.1088/1475-7516/2024/03/036`](https://doi.org/10.1088/1475-7516/2024/03/036), [`arXiv:2306.17112`](https://arxiv.org/abs/2306.17112).
6. Y. Akrami et al., *Promise of Future Searches for Cosmic Topology*, *Phys. Rev. Lett.* **132**, 171501 (2024), [`doi:10.1103/PhysRevLett.132.171501`](https://doi.org/10.1103/PhysRevLett.132.171501), [`arXiv:2210.11426`](https://arxiv.org/abs/2210.11426).
7. Planck Collaboration, *Planck 2015 results. XVIII. Background geometry & topology*, *A&A* **594**, A18 (2016), [`doi:10.1051/0004-6361/201525829`](https://doi.org/10.1051/0004-6361/201525829), [`arXiv:1502.01593`](https://arxiv.org/abs/1502.01593).
8. Planck Collaboration, *Planck 2013 results. XXVI. Background geometry and topology of the Universe*, *A&A* **571**, A26 (2014), [`doi:10.1051/0004-6361/201321546`](https://doi.org/10.1051/0004-6361/201321546), [`arXiv:1303.5086`](https://arxiv.org/abs/1303.5086).
9. P. M. Vaudrevange, G. D. Starkman, N. J. Cornish, and D. N. Spergel, *Constraints on the Topology of the Universe: Extension to General Geometries*, *Phys. Rev. D* **86**, 083526 (2012), [`doi:10.1103/PhysRevD.86.083526`](https://doi.org/10.1103/PhysRevD.86.083526), [`arXiv:1206.2939`](https://arxiv.org/abs/1206.2939).
10. P. Bielewicz and A. J. Banday, *Constraints on the topology of the Universe derived from the 7-year WMAP data*, *MNRAS* **412**, 2104 (2011), [`doi:10.1111/j.1365-2966.2010.18057.x`](https://doi.org/10.1111/j.1365-2966.2010.18057.x), [`arXiv:1012.3549`](https://arxiv.org/abs/1012.3549).
11. J. Shapiro Key, N. J. Cornish, D. N. Spergel, and G. D. Starkman, *Extending the WMAP Bound on the Size of the Universe*, *Phys. Rev. D* **75**, 084034 (2007), [`doi:10.1103/PhysRevD.75.084034`](https://doi.org/10.1103/PhysRevD.75.084034), [`arXiv:astro-ph/0604616`](https://arxiv.org/abs/astro-ph/0604616).
12. N. J. Cornish, D. N. Spergel, G. D. Starkman, and E. Komatsu, *Constraining the Topology of the Universe*, *Phys. Rev. Lett.* **92**, 201302 (2004), [`doi:10.1103/PhysRevLett.92.201302`](https://doi.org/10.1103/PhysRevLett.92.201302), [`arXiv:astro-ph/0310233`](https://arxiv.org/abs/astro-ph/0310233).
13. J. Levin, *Topology and the Cosmic Microwave Background*, *Phys. Rept.* **365**, 251–333 (2002), [`doi:10.1016/S0370-1573(02)00018-2`](https://doi.org/10.1016/S0370-1573(02)00018-2), [`arXiv:gr-qc/0108043`](https://arxiv.org/abs/gr-qc/0108043).
14. M. Lachièze-Rey and J. P. Luminet, *Cosmic Topology*, *Phys. Rept.* **254**, 135–214 (1995), [`doi:10.1016/0370-1573(94)00085-H`](https://doi.org/10.1016/0370-1573(94)00085-H), [`arXiv:gr-qc/9605010`](https://arxiv.org/abs/gr-qc/9605010).
