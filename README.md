# PC-000126: Global Topology of Comoving Space (Partial Result)

This repository is a self-contained **partial result** toward [`PC-000126`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000126) (*Global topology of comoving space*, *research_frontier*, `cosmology` / `cmb-and-large-scale-anomalies`).

`PC-000126` itself remains **open**, and this bundle does **not** run the scoped Planck 2015 SMICA/UT78 matched-circle checker milestone (no Planck FITS maps, real UT78 mask, or real half-ring noise realizations are included or claimed here).

## Contents

| File | Description |
| --- | --- |
| [`proof.md`](proof.md) | Complete proofs of Theorems 1–3, full audit of all 8 bundled `solve.cpp` shards, verified literature benchmark table, and explicit caveats/open questions. |
| [`solve.cpp`](solve.cpp) | Verbatim archived C++17/OpenMP matched-circle simulation source (`30,142` B, SHA-256 `f478c7bbfd5035be4c66a6a6571a186eccecb40def64f600503f32fb3ea028cb`). |
| [`data/results_0.json.gz`](data/results_0.json.gz)–[`data/results_7.json.gz`](data/results_7.json.gz) | Lossless deterministic `gzip -9 -n` (`mtime=0`, empty header filename) archive of all 8 simulation shards (`49,730` B raw / `24,150` B compressed; `1,024` $H_0$ + `1,024` $H_1$ realizations). |
| [`data/manifest.json`](data/manifest.json) | Byte counts and SHA-256 checksums for `solve.cpp` and every raw/compressed shard. |
| [`verify.py`](verify.py) | Standalone verifier checking bundle hashes, all 8 shards, Theorems 1–3 (`sympy`, `numpy`, `scipy`, 80-dps `python-flint` `arb`), 13 fail-closed tamper tests, and full privacy/hygiene scan. |
| [`verify.sh`](verify.sh) | Thin deterministic runner (`PYTHONDONTWRITEBYTECODE=1 python3 verify.py`). |
| [`candidate.json`](candidate.json) | Structured machine-readable summary of claims, bounds, audit findings, and open gap. |
| [`log.md`](log.md) | Concise chronological engineering and verification log. |
| [`check_output.txt`](check_output.txt) | Captured byte-identical output of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`. |

## Summary of Contributions

1. **Theorem 1 (Flat orientable 3-manifold matched-circle geometry & blind-spot bounds):** Exact screw-motion distance formula $d_g(x_0)^2 = L_g^2 + 4\sin^2(\theta_g/2)\rho_\perp(x_0, A_g)^2$, explicit globally optimal blind-spot witnesses proving that zero matched circles through an observer allow $L_{\min}/D_{\mathrm{LSS}}$ down to $1$ ($E_1$), $1/2$ ($E_2$, $E_6$), $1/4$ ($E_3$), $1/3$ ($E_4$), and $1/6$ ($E_5$), exact $E_2$ blind-spot volume fraction $1 - 3\pi R_*^2/L_\perp^2$, exact radical thresholds (including $E_5$'s $L_\perp^*/R_* = \sqrt{137 + 24\sqrt{15}}/3$), and cubic $T^3$ lattice-shell circle multiplicity (`3`, `9`, `13` pairs).
2. **Theorem 2 (Cubic $T^3$ harmonic covariance, $O_h$ selection rules & spectral audit):** Exact Rayleigh-Bessel covariance identity, parity ($\ell+\ell'$ even), $C_4$ ($m \equiv m' \pmod 4$), reality, Schur-lemma $E_g \oplus T_{2g}$ quadrupole splitting on shells $n^2=1,2$, off-diagonal $\langle a_{2,0} a_{4,0}^*\rangle$ coupling, Poisson's bound $|j_\ell(x)| \le x^\ell/(2\ell+1)!!$, and exact Parseval-verified demonstration that `solve.cpp`'s `T^3` signal (`n_kmax=12`, $\ell_{\mathrm{rms}} \approx 10.4\text{--}12.3$) is >4x smoother than its `H0`/`bg_map` field (`lmax=128`, $\ell_{\mathrm{rms}} \approx 49.7$).
3. **Theorem 3 (CSS statistic, $SO(3)/O$ triple-covering, Galactic-cut eligibility & finite-sample tail audit):** Exact CSS range and attenuation identities (`300/409`, `50/109`), Legendre angular-offset lower bound $C(\delta)/C(0) \ge 1 - \frac{1}{4}\ell_{\mathrm{rms}}^2\delta^2$, exact 3-to-1 covering theorem for $S^2_+ \times [0,\pi/2) \to SO(3)/O$, exact closed-form Galactic-cut pair survival fraction, and exact order-statistic proof explaining the `p99` volatility at $N_0 = 128$ (notably `task 7`).
4. **Transparent audit of `solve.cpp` and all 8 shards:** Every reported summary statistic reproduces to $\le 5.00\times 10^{-9}$, while six concrete bugs, discrepancies, or surrogate limitations are documented explicitly.

## Reproducing Verification

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `python-flint`:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

The verifier exits `0` in ~4 s, runs 13 fail-closed tamper tests, scans all files (including decompressed `.json.gz` payloads) for hygiene/privacy compliance, and matches [`check_output.txt`](check_output.txt) byte-for-byte.
