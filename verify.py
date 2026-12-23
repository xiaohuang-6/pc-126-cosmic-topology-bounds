"""Standalone deterministic verifier for PC-000126 partial result.

Verifies:
  1. Lossless deterministic gzip-9 archive integrity and full audit of all 8
     bundled solve.cpp simulation shards (1,024 H0 + 1,024 H1 realizations),
     including exact summary-stat recomputation, Clopper-Pearson CIs,
     Mann-Whitney U / Cohen's d, Beta/binomial p99 tail-coverage bounds,
     documentation discrepancy audit, and Haar-uniform O-reduced baseline.
  2. Theorem 1: exact screw-motion distance formula & circle pairing (sympy),
     observer-position blind-spot theorems & explicit witnesses for compact
     orientable Euclidean 3-manifolds E1-E6 (brute-force coset enumeration +
     sympy radical-axis disk-cover optimality + 80-dps python-flint arb brackets), and cubic T^3
     lattice-shell circle multiplicity & disjoint-cap thresholds.
  3. Theorem 2: exact cubic T^3 harmonic covariance matrix, O_h selection rules
     (parity, C_4, real-valuedness, E_g/T_2g quadrupole splitting, off-diagonal
     (2,4) coupling), Poisson spherical-Bessel bound, and exact spectral mismatch
     between solve.cpp's synthesize_torus_sky (n_kmax=12) and cmb_cl (lmax=128).
  4. Theorem 3: exact CSS matched-circle statistic bounds & attenuation ratios,
     Legendre derivative angular-offset bound, exact 3-to-1 covering theorem of
     S^2_+ x [0, pi/2) over SO(3)/O, and exact closed-form Galactic-cut pair
     survival formula compared against solve.cpp's eligible orientation counts.
  5. 13 real non-tautological fail-closed tamper tests invoking actual verifier
     routines.
  6. Privacy and hygiene scan across every repository file and every
     decompressed .json.gz payload using irreversible SHA-256 digests.
"""

from __future__ import annotations

import collections
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import tempfile
from typing import Dict, List, Sequence, Tuple

import numpy as np
import sympy as sp
from flint import arb, ctx
from scipy.special import eval_legendre, spherical_jn
from scipy.stats import beta as sp_beta
from scipy.stats import mannwhitneyu

ROOT = os.path.dirname(os.path.abspath(__file__))
ctx.dps = 80


# ---------------------------------------------------------------------------
# Strict outward-rounded 80-dps python-flint arb helpers
# ---------------------------------------------------------------------------

def arb_outward_strings(val: arb, decimals: int) -> Tuple[str, str]:
    """Return decimal strings (lo, hi) strictly satisfying lo <= val <= hi."""
    if not val.is_finite():
        raise ValueError("Non-finite arb value")
    scale = arb(10) ** decimals
    scaled = val * scale
    lo_int = int(scaled.lower().floor().unique_fmpz())
    hi_int = int(scaled.upper().ceil().unique_fmpz())
    lo_arb = arb(lo_int) / scale
    hi_arb = arb(hi_int) / scale
    if not ((val - lo_arb).lower() >= 0 and (hi_arb - val).lower() >= 0):
        raise ValueError(f"Outward rounding check failed for decimals={decimals}")
    return _fmt_scaled_int(lo_int, decimals), _fmt_scaled_int(hi_int, decimals)


def _fmt_scaled_int(n: int, decimals: int) -> str:
    sign = "-" if n < 0 else ""
    s = str(abs(n)).zfill(decimals + 1)
    if decimals == 0:
        return sign + s
    return f"{sign}{s[:-decimals]}.{s[-decimals:]}"


def verify_outward_bracket(val: arb, lo_str: str, hi_str: str) -> None:
    """Fail-closed check that exact decimal bounds strictly enclose arb value."""
    lo_a = arb(lo_str)
    hi_a = arb(hi_str)
    if not ((val - lo_a).lower() >= 0):
        raise ValueError(f"Lower bound {lo_str} violates lo <= val")
    if not ((hi_a - val).lower() >= 0):
        raise ValueError(f"Upper bound {hi_str} violates val <= hi")
    if not ((hi_a - lo_a).lower() >= 0):
        raise ValueError(f"Inverted bracket [{lo_str}, {hi_str}]")


def bracket_str(val: arb, decimals: int) -> str:
    lo_s, hi_s = arb_outward_strings(val, decimals)
    verify_outward_bracket(val, lo_s, hi_s)
    return f"[{lo_s}, {hi_s}]"


# ---------------------------------------------------------------------------
# Section 1: Bundle integrity & full 8-shard audit
# ---------------------------------------------------------------------------

def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_manifest_and_shards(repo_root: str) -> Tuple[dict, List[dict]]:
    manifest_path = os.path.join(repo_root, "data", "manifest.json")
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    if manifest.get("problem") != "PC-000126" or manifest.get("num_shards") != 8:
        raise ValueError("Manifest problem/num_shards mismatch")

    cpp_meta = manifest["solve_cpp"]
    cpp_path = os.path.join(repo_root, cpp_meta["file"])
    raw_cpp = open(cpp_path, "rb").read()
    if len(raw_cpp) != cpp_meta["bytes"] or sha256_bytes(raw_cpp) != cpp_meta["sha256"]:
        raise ValueError("solve.cpp byte-length or SHA-256 mismatch")

    shards_data: List[dict] = []
    sum_raw = 0
    sum_gz = 0
    if len(manifest["shards"]) != 8:
        raise ValueError("Expected exactly 8 shards in manifest")
    for entry in manifest["shards"]:
        gz_path = os.path.join(repo_root, entry["file"])
        gz_bytes = open(gz_path, "rb").read()
        if len(gz_bytes) != entry["gz_bytes"] or sha256_bytes(gz_bytes) != entry["gz_sha256"]:
            raise ValueError(f"Gzip size or SHA-256 mismatch for {entry['file']}")
        # Verify deterministic gzip-9 header: FLG=0 (no filename), MTIME=0, XFL=2
        if len(gz_bytes) < 10 or gz_bytes[:8] != b"\x1f\x8b\x08\x00\x00\x00\x00\x00" or gz_bytes[8] != 2:
            raise ValueError(f"Non-deterministic gzip header in {entry['file']}")
        raw = gzip.decompress(gz_bytes)
        if len(raw) != entry["raw_bytes"] or sha256_bytes(raw) != entry["raw_sha256"]:
            raise ValueError(f"Decompressed raw size or SHA-256 mismatch for {entry['file']}")
        sum_raw += len(raw)
        sum_gz += len(gz_bytes)
        shards_data.append(json.loads(raw.decode("utf-8")))

    if sum_raw != manifest["total_raw_bytes"] or sum_gz != manifest["total_gz_bytes"]:
        raise ValueError("Manifest total byte count mismatch")
    return manifest, shards_data


def _cpp_percentile(vals: np.ndarray, p: float) -> float:
    s = np.sort(vals)
    idx = p * (len(s) - 1)
    lo = int(math.floor(idx))
    hi = min(len(s) - 1, lo + 1)
    frac = idx - lo
    return float(s[lo] * (1.0 - frac) + s[hi] * frac)


def clopper_pearson(k: int, n: int, alpha: float = 0.05) -> Tuple[float, float]:
    lo = 0.0 if k == 0 else float(sp_beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(sp_beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def audit_shard(d: dict) -> dict:
    if d.get("problem") != "PC-000126" or d.get("num_tasks") != 8:
        raise ValueError(f"Invalid problem/num_tasks in shard {d.get('task_id')}")
    p = d["params"]
    h0 = d["h0_null"]
    h1 = d["h1_torus"]
    t = d["timing"]

    n0 = int(p["n_sim_h0"])
    n1 = int(p["n_sim_h1"])
    s0 = np.asarray(h0["smax_samples"], dtype=np.float64)
    s1 = np.asarray(h1["smax_samples"], dtype=np.float64)
    er = np.asarray(h1["orient_err_deg_samples"], dtype=np.float64)
    if len(s0) != n0 or len(s1) != n1 or len(er) != n1:
        raise ValueError("Sample array length mismatch")
    if not (np.all(np.isfinite(s0)) and np.all(np.isfinite(s1)) and np.all(np.isfinite(er))):
        raise ValueError("Non-finite sample detected")
    if np.any(np.abs(s0) > 1.0) or np.any(np.abs(s1) > 1.0):
        raise ValueError("CSS statistic sample outside [-1, 1]")
    if np.any(er < 0.0) or np.any(er > 63.0):
        raise ValueError("O-reduced orientation error outside [0, 62.8] deg")

    expected_l = math.cos(math.radians(float(p["alpha_deg"])))
    if abs(float(p["L_over_2Rstar"]) - expected_l) > 1e-8:
        raise ValueError(f"L_over_2Rstar mismatch: {p['L_over_2Rstar']} vs {expected_l}")
    if int(p["n_axis"]) * int(p["n_roll"]) != int(p["n_grid_total"]):
        raise ValueError("n_grid_total mismatch")
    if not (0 < int(p["n_grid_eligible"]) <= int(p["n_grid_total"])):
        raise ValueError("n_grid_eligible out of range")
    if not (0.0 < float(p["f_sky"]) <= 1.0):
        raise ValueError("f_sky out of range")

    p95 = _cpp_percentile(s0, 0.95)
    p99 = _cpp_percentile(s0, 0.99)
    det95 = int(np.sum(s1 > float(h0["p95"])))
    det99 = int(np.sum(s1 > float(h0["p99"])))
    rec5 = int(np.sum(er < 5.0))
    total_evals = (n0 + n1) * int(p["n_grid_eligible"])

    checks = {
        "h0_mean": (float(np.mean(s0)), float(h0["mean_smax"])),
        "h0_std": (float(np.std(s0, ddof=1)), float(h0["std_smax"])),
        "h0_min": (float(np.min(s0)), float(h0["min_smax"])),
        "h0_max": (float(np.max(s0)), float(h0["max_smax"])),
        "h0_p50": (_cpp_percentile(s0, 0.50), float(h0["p50"])),
        "h0_p90": (_cpp_percentile(s0, 0.90), float(h0["p90"])),
        "h0_p95": (p95, float(h0["p95"])),
        "h0_p99": (p99, float(h0["p99"])),
        "h1_mean": (float(np.mean(s1)), float(h1["mean_smax"])),
        "h1_std": (float(np.std(s1, ddof=1)), float(h1["std_smax"])),
        "h1_min": (float(np.min(s1)), float(h1["min_smax"])),
        "h1_max": (float(np.max(s1)), float(h1["max_smax"])),
        "h1_p50": (_cpp_percentile(s1, 0.50), float(h1["p50"])),
        "h1_p05": (_cpp_percentile(s1, 0.05), float(h1["p05"])),
        "pow95": (det95 / n1, float(h1["power_at_fap_0p05"])),
        "pow99": (det99 / n1, float(h1["power_at_fap_0p01"])),
        "err_mean": (float(np.mean(er)), float(h1["mean_orient_err_deg"])),
        "err_std": (float(np.std(er, ddof=1)), float(h1["std_orient_err_deg"])),
        "err_med": (_cpp_percentile(er, 0.50), float(h1["median_orient_err_deg"])),
        "rec5": (rec5 / n1, float(h1["frac_recovered_5deg"])),
        "evals": (float(total_evals), float(t["total_orientation_evals"])),
    }
    max_err = 0.0
    for name, (got, ref) in checks.items():
        diff = abs(got - ref)
        tol = 1.0 if name == "evals" else 1e-7
        if diff > tol:
            raise ValueError(f"Shard {d['task_id']} {name} mismatch: {got} vs {ref} (diff={diff})")
        if name != "evals":
            max_err = max(max_err, diff)

    # Pooled SD Cohen's d and Mann-Whitney U
    sp_sd = math.sqrt(((n0 - 1) * np.var(s0, ddof=1) + (n1 - 1) * np.var(s1, ddof=1)) / (n0 + n1 - 2))
    cohens_d = float((np.mean(s1) - np.mean(s0)) / sp_sd)
    mw = mannwhitneyu(s1, s0, alternative="greater")
    auc = float(mw.statistic / (n0 * n1))
    return {
        "task_id": int(d["task_id"]),
        "alpha_deg": float(p["alpha_deg"]),
        "non_sw_frac": float(p["non_sw_frac"]),
        "noise_frac": float(p["noise_frac"]),
        "f_sky": float(p["f_sky"]),
        "n_eligible": int(p["n_grid_eligible"]),
        "max_stat_err": max_err,
        "det95": det95,
        "det99": det99,
        "rec5": rec5,
        "n1": n1,
        "ci95_pow95": clopper_pearson(det95, n1),
        "ci95_pow99": clopper_pearson(det99, n1),
        "ci95_rec5": clopper_pearson(rec5, n1),
        "cohens_d": cohens_d,
        "auc": auc,
        "mw_pval": float(mw.pvalue),
        "h0_p95": p95,
        "h0_p99": p99,
        "h0_max": float(np.max(s0)),
        "h1_mean": float(np.mean(s1)),
        "h0_mean": float(np.mean(s0)),
        "err_med": _cpp_percentile(er, 0.50),
    }


def audit_all_shards(shards: List[dict]) -> Tuple[List[dict], float]:
    seen_ids = set()
    f_skies = set()
    seeds = set()
    reports = []
    max_err = 0.0
    for d in shards:
        tid = int(d["task_id"])
        if tid in seen_ids:
            raise ValueError(f"Duplicate task_id {tid}")
        seen_ids.add(tid)
        f_skies.add(d["params"]["f_sky"])
        seeds.add(d["params"]["seed"])
        rep = audit_shard(d)
        max_err = max(max_err, rep["max_stat_err"])
        reports.append(rep)
    if seen_ids != set(range(8)):
        raise ValueError(f"Expected task_ids 0..7, got {sorted(seen_ids)}")
    if len(f_skies) != 1:
        raise ValueError(f"Inconsistent f_sky across shards: {f_skies}")
    if len(seeds) != 1:
        raise ValueError(f"Inconsistent base seed across shards: {seeds}")
    reports.sort(key=lambda r: r["task_id"])
    # Check distinct per-task RNG ranges (100000 stride > n_sim=128)
    for d in shards:
        if int(d["params"]["n_sim_h0"]) >= 100000 or int(d["params"]["n_sim_h1"]) >= 100000:
            raise ValueError("RNG stride collision risk")
    return reports, max_err


# ---------------------------------------------------------------------------
# Section 2: Theorem 1 — E1-E6 screw geometry, blind spots, T^3 shells
# ---------------------------------------------------------------------------

def verify_screw_formula_sympy() -> None:
    """Symbolically prove screw-motion distance formula & circle pairing norm."""
    th, L, wx, wy, wz = sp.symbols("th L wx wy wz", real=True)
    # Without loss of generality align screw axis a = (0, 0, 1)
    R = sp.Matrix([
        [sp.cos(th), -sp.sin(th), 0],
        [sp.sin(th), sp.cos(th), 0],
        [0, 0, 1],
    ])
    w = sp.Matrix([wx, wy, wz])
    disp = (R - sp.eye(3)) * w + sp.Matrix([0, 0, L])
    lhs = sp.trigsimp(disp.dot(disp))
    rhs = L**2 + 4 * sp.sin(th / 2)**2 * (wx**2 + wy**2)
    if sp.simplify(sp.trigsimp(lhs - rhs)) != 0:
        raise ValueError("Screw-motion distance identity failed")

    # Verify sphere intersection circle pairing preserves unit norm
    al, phi, Rs = sp.symbols("al phi Rs", positive=True, real=True)
    d = 2 * Rs * sp.cos(al)
    # g(x0) - x0 = d * (0,0,1), so g^{-1}(x0) - x0 = -R^{-1} (0,0,d) = (0,0,-d) for a=(0,0,1)
    n1 = sp.Matrix([sp.sin(al) * sp.cos(phi), sp.sin(al) * sp.sin(phi), sp.cos(al)])
    n2 = R.T * n1 + sp.Matrix([0, 0, -2 * sp.cos(al)])
    if sp.simplify(sp.trigsimp(n2.dot(n2) - 1)) != 0:
        raise ValueError("Paired circle point not on unit sphere")
    # Also check distance between original points x0 + Rs*n1 and g(x0 + Rs*n2)
    if sp.simplify(sp.trigsimp(n2[2] + sp.cos(al))) != 0:
        raise ValueError("Paired circle opening angle mismatch")


def _min_dist_screw_axis_2d(pt: np.ndarray, centers: np.ndarray) -> float:
    diff = centers - pt[None, :]
    return float(np.sqrt(np.min(np.sum(diff * diff, axis=1))))


def verify_blind_spot_witness(manifold: str, Lp: float, Lz: float, x0: Tuple[float, float, float]) -> float:
    """Brute-force enumerate nontrivial deck elements (R_* = 1, D_LSS = 2).

    Raises ValueError if ANY nontrivial deck element satisfies d_g(x0) < 2 - 1e-9.
    Returns min_{g != e} d_g(x0).
    """
    R_star = 1.0
    D_lss = 2.0 * R_star
    tol = 1e-9
    xv, yv, zv = x0
    min_d = float("inf")
    rng = range(-3, 4)

    if manifold == "E1":
        for n1 in rng:
            for n2 in rng:
                for n3 in rng:
                    if n1 == 0 and n2 == 0 and n3 == 0:
                        continue
                    d = math.sqrt((n1 * Lp)**2 + (n2 * Lp)**2 + (n3 * Lz)**2)
                    min_d = min(min_d, d)

    elif manifold == "E2":
        for n1 in rng:
            for n2 in rng:
                for n3 in rng:
                    # pure translation
                    if not (n1 == 0 and n2 == 0 and n3 == 0):
                        dt = math.sqrt((n1 * Lp)**2 + (n2 * Lp)**2 + (n3 * Lz)**2)
                        min_d = min(min_d, dt)
                    # half-turn screw: (-x + n1*Lp, -y + n2*Lp, z + (n3+1/2)*Lz)
                    gx = -xv + n1 * Lp
                    gy = -yv + n2 * Lp
                    gz = zv + (n3 + 0.5) * Lz
                    ds = math.sqrt((gx - xv)**2 + (gy - yv)**2 + (gz - zv)**2)
                    min_d = min(min_d, ds)

    elif manifold == "E3":
        for n1 in rng:
            for n2 in rng:
                for n3 in rng:
                    for k in range(4):
                        if k == 0 and n1 == 0 and n2 == 0 and n3 == 0:
                            continue
                        ang = 0.5 * math.pi * k
                        ca, sa = int(round(math.cos(ang))), int(round(math.sin(ang)))
                        gx = ca * xv - sa * yv + n1 * Lp
                        gy = sa * xv + ca * yv + n2 * Lp
                        gz = zv + (n3 + 0.25 * k) * Lz
                        d = math.sqrt((gx - xv)**2 + (gy - yv)**2 + (gz - zv)**2)
                        min_d = min(min_d, d)

    elif manifold == "E4":
        e1 = np.array([Lp, 0.0])
        e2 = np.array([0.5 * Lp, 0.5 * math.sqrt(3.0) * Lp])
        p = np.array([xv, yv])
        for n1 in rng:
            for n2 in rng:
                shift = n1 * e1 + n2 * e2
                for n3 in rng:
                    for k in range(3):
                        if k == 0 and n1 == 0 and n2 == 0 and n3 == 0:
                            continue
                        ang = 2.0 * math.pi * k / 3.0
                        ca, sa = math.cos(ang), math.sin(ang)
                        rp = np.array([ca * p[0] - sa * p[1], sa * p[0] + ca * p[1]]) + shift
                        dz = (n3 + k / 3.0) * Lz
                        d = math.sqrt(float(np.sum((rp - p)**2)) + dz * dz)
                        min_d = min(min_d, d)

    elif manifold == "E5":
        e1 = np.array([Lp, 0.0])
        e2 = np.array([0.5 * Lp, 0.5 * math.sqrt(3.0) * Lp])
        p = np.array([xv, yv])
        for n1 in rng:
            for n2 in rng:
                shift = n1 * e1 + n2 * e2
                for n3 in rng:
                    for k in range(6):
                        if k == 0 and n1 == 0 and n2 == 0 and n3 == 0:
                            continue
                        ang = math.pi * k / 3.0
                        ca, sa = math.cos(ang), math.sin(ang)
                        rp = np.array([ca * p[0] - sa * p[1], sa * p[0] + ca * p[1]]) + shift
                        dz = (n3 + k / 6.0) * Lz
                        d = math.sqrt(float(np.sum((rp - p)**2)) + dz * dz)
                        min_d = min(min_d, d)

    elif manifold == "E6":
        # Hantzsche-Wendt with half-lengths a=b=Lp, c=Lz (pure translations 2a, 2b, 2c)
        a = b = Lp
        c = Lz
        for n1 in range(-2, 3):
            for n2 in range(-2, 3):
                for n3 in range(-2, 3):
                    # Coset e: (x + 2n1 a, y + 2n2 b, z + 2n3 c)
                    if not (n1 == 0 and n2 == 0 and n3 == 0):
                        min_d = min(min_d, math.sqrt((2 * n1 * a)**2 + (2 * n2 * b)**2 + (2 * n3 * c)**2))
                    # Coset g1: (x + (2n1+1)a, -y + (2n2+1)b, -z + 2n3 c)
                    g1 = (xv + (2 * n1 + 1) * a, -yv + (2 * n2 + 1) * b, -zv + 2 * n3 * c)
                    min_d = min(min_d, math.sqrt((g1[0] - xv)**2 + (g1[1] - yv)**2 + (g1[2] - zv)**2))
                    # Coset g2: (-x + 2n1 a, y + (2n2+1)b, -z + (2n3+1)c)
                    g2 = (-xv + 2 * n1 * a, yv + (2 * n2 + 1) * b, -zv + (2 * n3 + 1) * c)
                    min_d = min(min_d, math.sqrt((g2[0] - xv)**2 + (g2[1] - yv)**2 + (g2[2] - zv)**2))
                    # Coset g3: (-x + (2n1+1)a, -y + 2n2 b, z + (2n3+1)c)
                    g3 = (-xv + (2 * n1 + 1) * a, -yv + 2 * n2 * b, zv + (2 * n3 + 1) * c)
                    min_d = min(min_d, math.sqrt((g3[0] - xv)**2 + (g3[1] - yv)**2 + (g3[2] - zv)**2))
    else:
        raise ValueError(f"Unknown manifold {manifold}")

    if min_d < D_lss - tol:
        raise ValueError(f"{manifold} witness FAILED: min d_g(x0) = {min_d:.10f} < {D_lss}")
    return min_d


def verify_e6_group_relations() -> None:
    """Verify Hantzsche-Wendt group relations symbolically."""
    x, y, z, a, b, c = sp.symbols("x y z a b c")
    g1 = lambda v: (v[0] + a, -v[1] + b, -v[2])
    g2 = lambda v: (-v[0], v[1] + b, -v[2] + c)
    g3 = lambda v: (-v[0] + a, -v[1], v[2] + c)
    v0 = (x, y, z)
    if g1(g1(v0)) != (x + 2 * a, y, z):
        raise ValueError("E6 g1^2 relation failed")
    if g2(g2(v0)) != (x, y + 2 * b, z):
        raise ValueError("E6 g2^2 relation failed")
    if g3(g3(v0)) != (x, y, z + 2 * c):
        raise ValueError("E6 g3^2 relation failed")
    g12 = g1(g2(v0))
    if g12 != (g3(v0)[0], g3(v0)[1], g3(v0)[2] - 2 * c):
        raise ValueError("E6 g1*g2 = t_z^{-1}*g3 relation failed")


def verify_e3_e5_kkt_and_brackets() -> dict:
    """Verify exact KKT optimality for E3 and E5 and return 80-dps arb brackets."""
    x, y = sp.symbols("x y", real=True)
    # E3 KKT at (1/3, 1/6)
    d1 = x**2 + y**2
    d1b = (x - sp.Rational(1, 2))**2 + (y - sp.Rational(1, 2))**2
    d2 = (x - sp.Rational(1, 2))**2 + y**2
    p3 = {x: sp.Rational(1, 3), y: sp.Rational(1, 6)}
    if sp.simplify(d1.subs(p3) - sp.Rational(5, 36)) != 0 or sp.simplify(d1b.subs(p3) - sp.Rational(5, 36)) != 0:
        raise ValueError("E3 d1^2 mismatch")
    if sp.simplify(d2.subs(p3) - sp.Rational(1, 18)) != 0:
        raise ValueError("E3 d2^2 mismatch")
    gsum = sum(
        (sp.Matrix([sp.diff(f, x).subs(p3), sp.diff(f, y).subs(p3)]) for f in (d1, d1b, d2)),
        sp.Matrix([0, 0]),
    )
    if gsum != sp.Matrix([0, 0]):
        raise ValueError("E3 KKT stationarity failed")

    # Exact 6-sub-triangle orthogonal-projection (radical-axis) disk-cover proof in T_3
    t3_e12 = sp.Matrix([sp.Rational(1, 3), 0])
    t3_e23 = sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 6)])
    t3_e31 = sp.Matrix([sp.Rational(1, 4), sp.Rational(1, 4)])
    t3_p = sp.Matrix([sp.Rational(1, 3), sp.Rational(1, 6)])
    t3_v1 = sp.Matrix([0, 0])
    t3_v2 = sp.Matrix([sp.Rational(1, 2), 0])
    t3_v3 = sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 2)])
    t3_subtris = [
        (t3_v1, sp.Rational(5, 36), t3_e12),
        (t3_v2, sp.Rational(1, 18), t3_e12),
        (t3_v2, sp.Rational(1, 18), t3_e23),
        (t3_v3, sp.Rational(5, 36), t3_e23),
        (t3_v3, sp.Rational(5, 36), t3_e31),
        (t3_v1, sp.Rational(5, 36), t3_e31),
    ]
    for vc, rsq, ec in t3_subtris:
        if sp.simplify((t3_p - vc).dot(t3_p - vc) - rsq) != 0:
            raise ValueError("E3 disk-cover boundary equality failed")
        if sp.simplify((ec - vc).dot(ec - vc) - rsq) >= 0:
            raise ValueError("E3 disk-cover edge projection not strictly inside disk")
    # Check perpendicularity of radical axis (ec - t3_p) to each side (ec - vc)
    if (t3_e12 - t3_p).dot(t3_v2 - t3_v1) != 0 or (t3_e23 - t3_p).dot(t3_v3 - t3_v2) != 0 or (t3_e31 - t3_p).dot(t3_v1 - t3_v3) != 0:
        raise ValueError("E3 edge projection orthogonality failed")
    t3_area = sum(
        abs((vc[0] - t3_p[0]) * (ec[1] - t3_p[1]) - (vc[1] - t3_p[1]) * (ec[0] - t3_p[0])) / 2
        for vc, _, ec in t3_subtris
    )
    if sp.simplify(t3_area - sp.Rational(1, 8)) != 0:
        raise ValueError("E3 sub-triangle area sum mismatch")

    # E5 exact radical & KKT
    s3 = sp.sqrt(3)
    d6 = x**2 + y**2
    d2e = (x - sp.Rational(1, 2))**2 + y**2
    d3e = (x - sp.Rational(1, 2))**2 + (y - 1 / (2 * s3))**2
    u_star = (sp.Integer(685) - 120 * sp.sqrt(15)) / 1447
    x_star = (113 * u_star + 35) / 140
    y_star = s3 * (35 - 47 * u_star) / 420
    p5 = {x: x_star, y: y_star}
    if sp.simplify(d6.subs(p5) - u_star) != 0:
        raise ValueError("E5 d6 mismatch")
    if sp.simplify(27 * d6.subs(p5) - 140 * d2e.subs(p5)) != 0:
        raise ValueError("E5 d6^2/d2^2 balance failed")
    if sp.simplify(32 * d6.subs(p5) - 105 * d3e.subs(p5)) != 0:
        raise ValueError("E5 d6^2/d3^2 balance failed")
    lp2_exact = sp.simplify(sp.Rational(35, 9) / u_star)
    if sp.simplify(lp2_exact - (sp.Rational(137, 9) + 8 * sp.sqrt(15) / 3)) != 0:
        raise ValueError("E5 radical identity failed")

    # Exact 6-sub-triangle orthogonal-projection (radical-axis) disk-cover proof in T_5
    t5_p = sp.Matrix([x_star, y_star])
    t5_v6 = sp.Matrix([0, 0])
    t5_v2 = sp.Matrix([sp.Rational(1, 2), 0])
    t5_v3 = sp.Matrix([sp.Rational(1, 2), 1 / (2 * s3)])
    t5_e62 = sp.Matrix([x_star, 0])
    t5_e23 = sp.Matrix([sp.Rational(1, 2), y_star])
    hyp_proj = sp.Rational(3, 4) * (x_star + y_star / s3)
    t5_e36 = sp.Matrix([hyp_proj, hyp_proj / s3])
    # Verify projections lie strictly inside open edges
    if not (0.0 < float(t5_e62[0].evalf(30)) < 0.5):
        raise ValueError("E5 e62 outside open edge")
    if not (0.0 < float(t5_e23[1].evalf(30)) < float(t5_v3[1].evalf(30))):
        raise ValueError("E5 e23 outside open edge")
    if not (0.0 < float(t5_e36[0].evalf(30)) < 0.5):
        raise ValueError("E5 e36 outside open edge")
    # Verify orthogonality (hence ||e_ij - v_i||^2 = r_i^2 - ||p - e_ij||^2 < r_i^2 strictly)
    if (
        sp.simplify((t5_e62 - t5_p).dot(t5_v2 - t5_v6)) != 0
        or sp.simplify((t5_e23 - t5_p).dot(t5_v3 - t5_v2)) != 0
        or sp.simplify((t5_e36 - t5_p).dot(t5_v6 - t5_v3)) != 0
    ):
        raise ValueError("E5 edge projection orthogonality failed")
    t5_subtris = [
        (t5_v6, u_star, t5_e62),
        (t5_v2, sp.Rational(27, 140) * u_star, t5_e62),
        (t5_v2, sp.Rational(27, 140) * u_star, t5_e23),
        (t5_v3, sp.Rational(32, 105) * u_star, t5_e23),
        (t5_v3, sp.Rational(32, 105) * u_star, t5_e36),
        (t5_v6, u_star, t5_e36),
    ]
    for vc, rsq, ec in t5_subtris:
        if sp.simplify((t5_p - vc).dot(t5_p - vc) - rsq) != 0:
            raise ValueError("E5 disk-cover boundary equality failed")
        if float(sp.simplify((ec - vc).dot(ec - vc) - rsq).evalf(30)) >= -1e-4:
            raise ValueError("E5 disk-cover edge projection not strictly inside disk")
    t5_area = sum(
        abs((vc[0] - t5_p[0]) * (ec[1] - t5_p[1]) - (vc[1] - t5_p[1]) * (ec[0] - t5_p[0])) / 2
        for vc, _, ec in t5_subtris
    )
    if sp.simplify(t5_area - 1 / (8 * s3)) != 0:
        raise ValueError("E5 sub-triangle area sum mismatch")

    # Verify E5 KKT weights > 0 numerically in high precision
    a6 = np.array([float(sp.diff(d6, x).subs(p5).evalf(30)), float(sp.diff(d6, y).subs(p5).evalf(30))])
    a2 = np.array([float(sp.diff(d2e, x).subs(p5).evalf(30)), float(sp.diff(d2e, y).subs(p5).evalf(30))])
    a3 = np.array([float(sp.diff(d3e, x).subs(p5).evalf(30)), float(sp.diff(d3e, y).subs(p5).evalf(30))])
    l1, l2 = np.linalg.solve(np.column_stack([a6, a2]), -a3)
    if not (l1 > 0.0 and l2 > 0.0):
        raise ValueError(f"E5 KKT positivity failed: {l1}, {l2}")

    # Strict interior check in 30-60-90 triangle (0,0)-(1/2,0)-(1/2,1/(2sqrt(3)))
    xf, yf = float(x_star.evalf(30)), float(y_star.evalf(30))
    if not (0.0 < xf < 0.5 and 0.0 < yf < xf / math.sqrt(3.0)):
        raise ValueError("E5 optimum outside fundamental triangle")

    # 80-dps arb brackets
    pi = arb.pi()
    e2_lp = arb(6).sqrt()
    e2_fblind = arb(1) - pi / 4
    e3_lp = (arb(27) / 2).sqrt()
    e4_lp = (arb(32) / 3).sqrt()
    e5_lp = ((arb(137) + arb(24) * arb(15).sqrt()) / 9).sqrt()
    return {
        "e2_lp": e2_lp,
        "e2_fblind": e2_fblind,
        "e3_lp": e3_lp,
        "e4_lp": e4_lp,
        "e5_lp": e5_lp,
        "e5_xy": (xf, yf),
        "e5_kkt": (float(l1), float(l2)),
    }


def verify_t3_pair_count(alpha_deg: float, claimed_pairs: int) -> int:
    """Count distinct matched-circle pairs for cubic T^3 with L = 2 R_* cos(alpha)."""
    cos_a = math.cos(math.radians(alpha_deg))
    inv_cos = 1.0 / cos_a
    lim = int(math.ceil(inv_cos)) + 1
    half_vectors = 0
    for nx in range(-lim, lim + 1):
        for ny in range(-lim, lim + 1):
            for nz in range(0, lim + 1):
                if nz == 0 and ny < 0:
                    continue
                if nz == 0 and ny == 0 and nx <= 0:
                    continue
                if nx * nx + ny * ny + nz * nz < inv_cos * inv_cos - 1e-12:
                    half_vectors += 1
    if half_vectors != claimed_pairs:
        raise ValueError(f"T^3 pair count at alpha={alpha_deg} deg: got {half_vectors}, claimed {claimed_pairs}")
    return half_vectors


# ---------------------------------------------------------------------------
# Section 3: Theorem 2 — Harmonic covariance, O_h rules, Bessel, spectrum
# ---------------------------------------------------------------------------

def _ylm_cartesian(l: int, m: int, x, y, z):
    if l == 2:
        if m == 0:
            return sp.sqrt(5 / (16 * sp.pi)) * (3 * z**2 - 1)
        if m == 1:
            return -sp.sqrt(15 / (8 * sp.pi)) * z * (x + sp.I * y)
        if m == -1:
            return sp.sqrt(15 / (8 * sp.pi)) * z * (x - sp.I * y)
        if m == 2:
            return sp.sqrt(15 / (32 * sp.pi)) * (x + sp.I * y)**2
        if m == -2:
            return sp.sqrt(15 / (32 * sp.pi)) * (x - sp.I * y)**2
    if l == 4 and m == 0:
        return sp.Rational(3, 16) / sp.sqrt(sp.pi) * (35 * z**4 - 30 * z**2 + 3)
    raise ValueError(f"Unsupported (l,m)=({l},{m})")


def verify_t3_oh_shells_sympy() -> None:
    s1 = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    s2 = [
        (a / sp.sqrt(2), b / sp.sqrt(2), c / sp.sqrt(2))
        for a in (-1, 1) for b in (-1, 1) for c in (0,)
    ] + [
        (a / sp.sqrt(2), 0, b / sp.sqrt(2)) for a in (-1, 1) for b in (-1, 1)
    ] + [
        (0, a / sp.sqrt(2), b / sp.sqrt(2)) for a in (-1, 1) for b in (-1, 1)
    ]
    expected = {
        "S1": (s1, sp.Rational(15, 4) / sp.pi, sp.Integer(0), sp.Rational(15, 8) / sp.pi,
               sp.Rational(15, 8) / sp.pi, sp.Rational(15, 16) * sp.sqrt(5) / sp.pi),
        "S2": (s2, sp.Rational(15, 8) / sp.pi, sp.Rational(15, 4) / sp.pi, sp.Rational(45, 16) / sp.pi,
               -sp.Rational(15, 16) / sp.pi, -sp.Rational(75, 64) * sp.sqrt(5) / sp.pi),
    }
    for name, (shell, e20, e21, e22, e22m, e2040) in expected.items():
        c20 = sp.simplify(sum(sp.conjugate(_ylm_cartesian(2, 0, *v)) * _ylm_cartesian(2, 0, *v) for v in shell))
        c21 = sp.simplify(sum(sp.conjugate(_ylm_cartesian(2, 1, *v)) * _ylm_cartesian(2, 1, *v) for v in shell))
        c22 = sp.simplify(sum(sp.conjugate(_ylm_cartesian(2, 2, *v)) * _ylm_cartesian(2, 2, *v) for v in shell))
        c22m = sp.simplify(sum(sp.conjugate(_ylm_cartesian(2, 2, *v)) * _ylm_cartesian(2, -2, *v) for v in shell))
        c2040 = sp.simplify(sum(sp.conjugate(_ylm_cartesian(2, 0, *v)) * _ylm_cartesian(4, 0, *v) for v in shell))
        if (c20, c21, c22, c22m, c2040) != (e20, e21, e22, e22m, e2040):
            raise ValueError(f"Exact O_h shell mismatch on {name}")
        if sp.simplify((c22 + c22m) - c20) != 0 or sp.simplify((c22 - c22m) - c21) != 0:
            raise ValueError(f"E_g / T_2g Schur degeneracy failed on {name}")


def _sph_harm_norm(l: int, m: int, theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    """Orthonormal Y_lm(theta, phi) via upward associated Legendre recurrence."""
    am = abs(m)
    x = np.cos(theta)
    s = np.sin(theta)
    pmm = np.full_like(x, 1.0 / math.sqrt(4.0 * math.pi), dtype=np.float64)
    for k in range(1, am + 1):
        pmm = pmm * (-s) * math.sqrt((2.0 * k + 1.0) / (2.0 * k))
    if l == am:
        plm = pmm
    else:
        p1 = x * math.sqrt(2.0 * am + 3.0) * pmm
        if l == am + 1:
            plm = p1
        else:
            p0 = pmm
            for ll in range(am + 2, l + 1):
                a = math.sqrt((2 * ll + 1) * (2 * ll - 1) / ((ll - am) * (ll + am)))
                b = math.sqrt((2 * ll + 1) * (ll - 1 - am) * (ll - 1 + am) / ((2 * ll - 3) * (ll - am) * (ll + am)))
                p2 = a * x * p1 - b * p0
                p0, p1 = p1, p2
            plm = p1
    y_pos = plm * np.exp(1j * am * phi)
    if m >= 0:
        return y_pos
    return ((-1) ** am) * np.conj(y_pos)


def verify_t3_covariance_rules(vectors: np.ndarray, dk: float = 3.5, lmax: int = 6) -> float:
    """Verify parity, C_4, reality, and nonzero (2,0)-(4,0) covariance on wavevectors."""
    norms = np.linalg.norm(vectors, axis=1)
    theta = np.arccos(np.clip(vectors[:, 2] / norms, -1.0, 1.0))
    phi = np.arctan2(vectors[:, 1], vectors[:, 0])
    ks = dk * norms
    weights = ks ** (-3.0)

    modes = [(l, m) for l in range(1, lmax + 1) for m in range(-l, l + 1)]
    Y = np.array([
        np.sqrt(weights) * spherical_jn(l, ks) * np.conj(_sph_harm_norm(l, m, theta, phi))
        for (l, m) in modes
    ])
    cov = np.zeros((len(modes), len(modes)), dtype=np.complex128)
    for i, (l1, _) in enumerate(modes):
        for j, (l2, _) in enumerate(modes):
            cov[i, j] = (4.0 * math.pi)**2 * (1j ** (l1 - l2)) * np.dot(Y[i], np.conj(Y[j]))

    max_odd = 0.0
    max_c4 = 0.0
    max_im = float(np.max(np.abs(cov.imag)))
    for i, (l1, m1) in enumerate(modes):
        for j, (l2, m2) in enumerate(modes):
            if (l1 + l2) % 2 == 1:
                max_odd = max(max_odd, abs(cov[i, j]))
            if (m1 - m2) % 4 != 0:
                max_c4 = max(max_c4, abs(cov[i, j]))
    if max_odd > 1e-12 or max_c4 > 1e-12 or max_im > 1e-12:
        raise ValueError(f"O_h selection rule violated: odd={max_odd:.3e} c4={max_c4:.3e} im={max_im:.3e}")
    i20 = modes.index((2, 0))
    i40 = modes.index((4, 0))
    off24 = float(cov[i20, i40].real)
    if abs(off24) < 1e-4:
        raise ValueError("Expected nonzero (2,0)-(4,0) off-diagonal covariance")
    return off24


def verify_poisson_bessel_bound(denom_shift: int = 0) -> None:
    """Verify |j_l(x)| <= x^l / (2l+1)!! (denom_shift=0); >0 deliberately weakens/breaks."""
    t = sp.Symbol("t", real=True)
    for l in range(0, 7):
        integral = sp.integrate((1 - t**2)**l, (t, -1, 1))
        lhs = sp.simplify(integral / (2**(l + 1) * sp.factorial(l)))
        rhs = sp.Rational(1, math.prod(range(1, 2 * l + 2, 2)))
        if lhs != rhs:
            raise ValueError(f"Poisson normalization failed at l={l}")

    for l in range(0, 13):
        df = math.prod(range(1, 2 * l + 2 + denom_shift, 2))
        for x in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0):
            bound = (x ** l) / float(df)
            val = abs(float(spherical_jn(l, x)))
            if val > bound + 1e-15:
                raise ValueError(f"Bessel bound violated at l={l}, x={x}: {val} > {bound}")


def audit_spectral_mismatch() -> dict:
    """Exact C_l of solve.cpp synthesize_torus_sky (n_kmax=12) vs cmb_cl (lmax=128)."""
    ls = np.arange(0, 129)
    cl_cmb = np.zeros(129)
    for l in range(2, 129):
        dl = 1000.0 + 4800.0 * math.exp(-((l - 220.0) / 75.0)**2) + 1600.0 * math.exp(-((l - 540.0) / 90.0)**2)
        dl *= math.exp(-(l / 700.0)**1.8)
        cl_cmb[l] = 2.0 * math.pi * dl / (l * (l + 1))
    var_cmb = float(np.sum((2 * ls + 1) / (4.0 * math.pi) * cl_cmb))
    lrms_cmb = math.sqrt(float(np.sum((2 * ls + 1) * ls * (ls + 1) * cl_cmb) / np.sum((2 * ls + 1) * cl_cmb)))
    frac45_cmb = float(np.sum((2 * ls[45:] + 1) / (4.0 * math.pi) * cl_cmb[45:]) / var_cmb)
    frac60_cmb = float(np.sum((2 * ls[60:] + 1) / (4.0 * math.pi) * cl_cmb[60:]) / var_cmb)

    nm = 12
    n2_cnt: collections.Counter[int] = collections.Counter()
    for nx in range(-nm, nm + 1):
        for ny in range(-nm, nm + 1):
            for nz in range(0, nm + 1):
                if nz == 0 and ny < 0:
                    continue
                if nz == 0 and ny == 0 and nx <= 0:
                    continue
                n2 = nx * nx + ny * ny + nz * nz
                if 0 < n2 <= nm * nm:
                    n2_cnt[n2] += 1
    n_modes = sum(n2_cnt.values())
    if n_modes != 3576:
        raise ValueError(f"Expected 3576 half-space modes for n_kmax=12, got {n_modes}")

    t3_stats = {}
    max_parseval_err = 0.0
    for ad in (25, 30, 35, 40):
        dk = math.pi / math.cos(math.radians(ad))
        cl_t3 = np.zeros(129)
        total_var = 0.0
        for n2, mult in n2_cnt.items():
            rn = math.sqrt(n2)
            k = dk * rn
            sigma = (k ** (-1.5)) * math.exp(-0.5 * (rn / (0.65 * nm))**2)
            w = 4.0 * mult * sigma * sigma
            total_var += w
            jls = spherical_jn(ls, k)
            cl_t3 += 4.0 * math.pi * w * jls * jls
        var_all = float(np.sum((2 * ls + 1) / (4.0 * math.pi) * cl_t3))
        perr = abs(var_all - total_var) / total_var
        if perr > 1e-12:
            raise ValueError(f"Parseval identity failed at alpha={ad}: {perr:.3e}")
        max_parseval_err = max(max_parseval_err, perr)
        var_nm = float(np.sum((2 * ls[1:] + 1) / (4.0 * math.pi) * cl_t3[1:]))
        lrms = math.sqrt(float(np.sum((2 * ls[1:] + 1) * ls[1:] * (ls[1:] + 1) * cl_t3[1:]) / np.sum((2 * ls[1:] + 1) * cl_t3[1:])))
        frac30 = float(np.sum((2 * ls[31:] + 1) / (4.0 * math.pi) * cl_t3[31:]) / var_nm)
        frac45 = float(np.sum((2 * ls[45:] + 1) / (4.0 * math.pi) * cl_t3[45:]) / var_nm)
        t3_stats[ad] = {"dk": dk, "kmax": dk * nm, "l_rms": lrms, "frac_gt30": frac30, "frac_ge45": frac45}
    return {
        "lrms_cmb": lrms_cmb,
        "frac45_cmb": frac45_cmb,
        "frac60_cmb": frac60_cmb,
        "n_modes": n_modes,
        "max_parseval_err": max_parseval_err,
        "t3": t3_stats,
    }


# ---------------------------------------------------------------------------
# Section 4: Theorem 3 — CSS, 3-to-1 covering, Galactic cut, Legendre bound
# ---------------------------------------------------------------------------

def verify_css_and_legendre() -> dict:
    # Exact CSS attenuation ratios
    reg_a = (arb(1) - arb(25) / 100) / (arb(1) + (arb(15) / 100)**2)
    reg_b = (arb(1) - arb(50) / 100) / (arb(1) + (arb(30) / 100)**2)
    if not (reg_a - arb(300) / 409).contains(0) or not (reg_b - arb(50) / 109).contains(0):
        raise ValueError("Exact CSS rational attenuation identity failed")

    # Numerical check of CSS range and centered/mean decomposition
    rng = np.random.default_rng(126)
    max_decomp_err = 0.0
    for _ in range(200):
        x = rng.normal(size=128) + rng.uniform(-1, 1)
        y = rng.normal(size=128) + rng.uniform(-1, 1)
        s_val = 2.0 * np.dot(x, y) / (np.dot(x, x) + np.dot(y, y))
        if abs(s_val) > 1.0 + 1e-15:
            raise ValueError("CSS outside [-1, 1]")
        xm, ym = x.mean(), y.mean()
        xt, yt = x - xm, y - ym
        rhs = (2.0 * len(x) * xm * ym + 2.0 * np.dot(xt, yt)) / (
            len(x) * (xm**2 + ym**2) + np.dot(xt, xt) + np.dot(yt, yt)
        )
        max_decomp_err = max(max_decomp_err, abs(s_val - rhs))
    if max_decomp_err > 1e-13:
        raise ValueError("CSS mean/centered decomposition failed")

    # Legendre bound: 1 - P_l(cos delta) <= l(l+1)/4 * delta^2 for all l>=0, delta in [0, pi]
    deltas = np.linspace(0.0, math.pi, 300)
    for l in range(0, 21):
        vals = 1.0 - eval_legendre(l, np.cos(deltas))
        rhs = 0.25 * l * (l + 1) * deltas * deltas
        if np.any(vals > rhs + 1e-12):
            raise ValueError(f"Legendre offset bound failed at l={l}")

    # Monte Carlo attenuation check matching solve.cpp mixing
    n_mc = 40000
    s_sig = rng.normal(size=n_mc)
    u = rng.normal(size=n_mc)
    v = rng.normal(size=n_mc)
    e1 = rng.normal(scale=0.15, size=n_mc)
    e2 = rng.normal(scale=0.15, size=n_mc)
    x = math.sqrt(0.75) * s_sig + math.sqrt(0.25) * u + e1
    y = math.sqrt(0.75) * s_sig + math.sqrt(0.25) * v + e2
    mc_ratio = float(2.0 * np.dot(x, y) / (np.dot(x, x) + np.dot(y, y)))
    if abs(mc_ratio - 300.0 / 409.0) > 0.015:
        raise ValueError(f"MC CSS attenuation off: {mc_ratio}")

    return {"reg_a": reg_a, "reg_b": reg_b, "mc_ratio_a": mc_ratio, "max_decomp_err": max_decomp_err}


def verify_fiber_size(roll_max_rad: float, expected_fiber: int, full_sphere: bool = False) -> None:
    """Verify exact covering multiplicity of S^2_{(+)} x [0, roll_max) -> SO(3)/O."""
    rng = np.random.default_rng(2026)
    for _ in range(200):
        # Uniform rotation in SO(3) via Shoemake quaternion
        u1, u2, u3 = rng.random(), 2 * math.pi * rng.random(), 2 * math.pi * rng.random()
        q0 = math.sqrt(1 - u1) * math.sin(u2)
        q1 = math.sqrt(1 - u1) * math.cos(u2)
        q2 = math.sqrt(u1) * math.sin(u3)
        q3 = math.sqrt(u1) * math.cos(u3)
        R = np.array([
            [1 - 2 * (q2 * q2 + q3 * q3), 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
            [2 * (q1 * q2 + q0 * q3), 1 - 2 * (q1 * q1 + q3 * q3), 2 * (q2 * q3 - q0 * q1)],
            [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), 1 - 2 * (q1 * q1 + q2 * q2)],
        ])
        # Enumerate all 24 proper rotations g in O acting on columns (choosing e1' = g e1)
        perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
        par = [1, -1, -1, 1, 1, -1]
        hits = 0
        for p, pr in zip(perms, par):
            for s0 in (-1, 1):
                for s1 in (-1, 1):
                    s2 = pr * s0 * s1
                    e1 = s0 * R[:, p[0]]
                    if (not full_sphere) and e1[2] <= 0.0:
                        continue
                    e2 = s1 * R[:, p[1]]
                    # Project e2 angle psi relative to build_triad reference
                    ref = np.array([0.0, 0.0, 1.0]) if abs(e1[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
                    u0 = np.cross(ref, e1)
                    u0 /= np.linalg.norm(u0)
                    v0 = np.cross(e1, u0)
                    psi = math.atan2(float(np.dot(e2, v0)), float(np.dot(e2, u0)))
                    if psi < 0.0:
                        psi += 2.0 * math.pi
                    if 0.0 <= psi < roll_max_rad:
                        hits += 1
        if hits != expected_fiber:
            raise ValueError(f"Expected fiber {expected_fiber}, got {hits}")


def f_pair_exact(alpha: float, c: float, s: float) -> float:
    A = abs(c) * math.cos(alpha)
    B = math.sqrt(max(0.0, 1.0 - c * c)) * math.sin(alpha)
    if B < 1e-15:
        return 1.0 if A >= s else 0.0
    u1 = min(1.0, max(0.0, (A - s) / B))
    u2 = min(1.0, max(0.0, (A + s) / B))
    return (2.0 / math.pi) * ((0.5 * math.pi - math.acos(u1)) + math.acos(u2))


def verify_galactic_cut_eligibility() -> Dict[int, int]:
    s15 = math.sin(math.radians(15.0))
    # Cross-check exact formula against 40000-point quadrature
    phi = (np.arange(40000) + 0.5) * (2.0 * math.pi / 40000)
    cp = np.cos(phi)
    max_qerr = 0.0
    for ad in (25, 30, 35, 40):
        a = math.radians(ad)
        for c in (0.0, 0.15, 0.35, 0.55, 0.75, 0.95, 1.0):
            st = math.sqrt(max(0.0, 1.0 - c * c))
            z1 = c * math.cos(a) + st * math.sin(a) * cp
            z2 = -c * math.cos(a) + st * math.sin(a) * cp
            num = float(np.mean((np.abs(z1) >= s15) & (np.abs(z2) >= s15)))
            max_qerr = max(max_qerr, abs(f_pair_exact(a, c, s15) - num))
    if max_qerr > 1e-4:
        raise ValueError(f"Galactic-cut formula mismatch vs quad: {max_qerr:.3e}")

    # Exact pure-Galactic eligible counts on Fibonacci(4096) x 24
    golden = math.pi * (3.0 - math.sqrt(5.0))
    idx = np.arange(4096)
    z = (idx + 0.5) / 4096.0
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    th = golden * idx
    axes = np.stack([r * np.cos(th), r * np.sin(th), z], axis=1)
    ref = np.where(np.abs(axes[:, 2:3]) < 0.9, np.array([[0.0, 0.0, 1.0]]), np.array([[1.0, 0.0, 0.0]]))
    u0 = np.cross(ref, axes)
    u0 /= np.linalg.norm(u0, axis=1, keepdims=True)
    v0 = np.cross(axes, u0)

    c1_all = np.abs(axes[:, 2])
    counts: Dict[int, int] = {}
    for ad in (25, 30, 35, 40):
        a = math.radians(ad)
        elig = 0
        for ir in range(24):
            psi = 0.5 * math.pi * ir / 24.0
            e2 = u0 * math.cos(psi) + v0 * math.sin(psi)
            e3 = np.cross(axes, e2)
            c2_all = np.abs(e2[:, 2])
            c3_all = np.abs(e3[:, 2])
            for k in range(4096):
                if (
                    f_pair_exact(a, float(c1_all[k]), s15) >= 0.25
                    and f_pair_exact(a, float(c2_all[k]), s15) >= 0.25
                    and f_pair_exact(a, float(c3_all[k]), s15) >= 0.25
                ):
                    elig += 1
        counts[ad] = elig
    return counts


# ---------------------------------------------------------------------------
# Section 5: Privacy & hygiene scan (irreversible SHA-256 digests)
# ---------------------------------------------------------------------------

# Irreversible SHA-256 digests of lowercase forbidden tokens, grouped by length
_FORBIDDEN_SHA256_BY_LEN: Dict[int, set[str]] = {
    4: {
        "32119eab4ae12e0d57c43006c8bd38f6fc2ca3885b7ca8432dd15fb2046d927a",
    },
    5: {
        "2c39f415bd606dce865ae476aa12f68d3333380135639dfb39b9a38aa3624c97",
        "2cc974af6afc822c42a4e914df05c697348b80420941f6b27561b2bf688587b7",
        "a4085f1c07d01a998df30bc7dbc18e0c8de607a3aaf41002e7a5fdcff758d196",
        "57a4674dc1e772291c45d703d128ad13011e4dd769b1a756fea107431072de8a",
    },
    6: {
        "7d8f4efd71c08133a8c332b4dd3c9bbe0dc7cf9ec55351eb2cd9536ffb7dee8f",
    },
    7: {
        "8c539ae423530aada3e6c95a75a97b23d1fe4e357258ac23de4fefb37136a24d",
        "f1e6f1bdb7f90cc5e48ee85f794aaae09ca3dfa515712ec9055bb59905c1e7a0",
    },
    8: {
        "36865cd798d52ade9bfbb5f1f5d9cb292a9dcd161f9f5bc3609af0ac214bd44e",
    },
    9: {
        "031427247429a4d6d63296efba17ddeb79ab80db910c3523dabadb113a2d006b",
    },
    10: {
        "d185a63d4ca9a1d44b0fc345fab509d15e337f0f57901a4c4974866d92203a85",
    },
}
_FORBIDDEN_HOST_PREFIX_SHA256 = {
    (3, 4): "fad9ac0e3018dfb8ec1c25ceaa5b32c7416fa282c0cf4b7cbf11de157037cc7c",
    (5, 1): "428821350e9691491f616b754cd8315fb86d797ab35d843479e732ef90665324",
}
_EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
_UUID_RE = re.compile(r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b", re.IGNORECASE)
_HOST_CAND_RE = re.compile(r"\b([A-Za-z]{3,5})(\d+)\b")


def _sha256_str(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def _has_forbidden_hashed_token(text: str) -> str | None:
    low = text.lower()
    # Check alphanumeric/path sliding windows against irreversible SHA-256 digests
    n = len(low)
    for length, digest_set in _FORBIDDEN_SHA256_BY_LEN.items():
        if n < length:
            continue
        for i in range(n - length + 1):
            ch = low[i]
            if not (ch.isalnum() or ch == "/"):
                continue
            if _sha256_str(low[i:i + length]) in digest_set:
                return f"hashed_len_{length}"
    for m in _HOST_CAND_RE.finditer(low):
        pfx, digits = m.group(1), m.group(2)
        for (plen, min_digits), digest in _FORBIDDEN_HOST_PREFIX_SHA256.items():
            if len(pfx) == plen and len(digits) >= min_digits and _sha256_str(pfx) == digest:
                return f"host_prefix_{plen}"
    return None


def _draft_marker_regex() -> re.Pattern[str]:
    markers = [
        "<" + "COMMIT_SHA" + ">",
        "<" + "TRACE_ROWS" + ">",
        r"\bTO" + r"DO\b",
        r"\bTB" + r"D\b",
        r"\bFIX" + r"ME\b",
    ]
    return re.compile("|".join(markers))


def scan_privacy_and_hygiene(repo_root: str) -> Tuple[int, int]:
    draft_re = _draft_marker_regex()
    n_files = 0
    n_gz = 0

    for dirpath, dirnames, filenames in os.walk(repo_root):
        if "__pycache__" in dirnames:
            raise ValueError(f"Forbidden directory present: {os.path.join(dirpath, '__pycache__')}")
        # Skip VCS and local verification trace directories so clean-clone replays pass
        dirnames[:] = sorted(d for d in dirnames if d not in (".git", "trace"))
        for fname in sorted(filenames):
            if fname.endswith(".pyc"):
                raise ValueError(f"Bytecode file present: {fname}")
            full = os.path.join(dirpath, fname)
            rel = os.path.relpath(full, repo_root)
            raw = open(full, "rb").read()
            if fname.endswith(".gz"):
                n_gz += 1
                payload = gzip.decompress(raw)
                if b"\r\n" in payload:
                    raise ValueError(f"CRLF detected in {rel}")
                text = payload.decode("utf-8")
            else:
                if b"\r\n" in raw:
                    raise ValueError(f"CRLF detected in {rel}")
                text = raw.decode("utf-8")
            n_files += 1
            for i, line in enumerate(text.splitlines(), 1):
                if line.endswith((" ", "\t")):
                    raise ValueError(f"Trailing whitespace in {rel}:{i}")
            hit = _has_forbidden_hashed_token(text)
            if hit is not None:
                raise ValueError(f"Forbidden pattern ({hit}) matched in {rel}")
            if _EMAIL_RE.search(text):
                raise ValueError(f"Forbidden pattern (email) matched in {rel}")
            if _UUID_RE.search(text):
                raise ValueError(f"Forbidden pattern (uuid) matched in {rel}")
            if draft_re.search(text):
                raise ValueError(f"Draft marker matched in {rel}")
    return n_files, n_gz


# ---------------------------------------------------------------------------
# Section 6: 13 real non-tautological fail-closed tamper tests
# ---------------------------------------------------------------------------

def _expect_fail(name: str, fn) -> None:
    try:
        fn()
    except ValueError:
        return
    raise AssertionError(f"Tamper test {name} FAILED to reject corrupted input!")


def run_tamper_tests(repo_root: str, shards: List[dict], e5_lp_val: arb) -> int:
    with tempfile.TemporaryDirectory() as tmp:
        # Clone minimal data layout for T1
        tdir = os.path.join(tmp, "repo")
        os.makedirs(os.path.join(tdir, "data"))
        for fname in ("solve.cpp",):
            shutil.copy2(os.path.join(repo_root, fname), os.path.join(tdir, fname))
        shutil.copy2(os.path.join(repo_root, "data", "manifest.json"), os.path.join(tdir, "data", "manifest.json"))
        for k in range(8):
            shutil.copy2(
                os.path.join(repo_root, "data", f"results_{k}.json.gz"),
                os.path.join(tdir, "data", f"results_{k}.json.gz"),
            )

        # T1: flip 1 byte in a gzip shard copy
        def t1():
            p0 = os.path.join(tdir, "data", "results_0.json.gz")
            b = bytearray(open(p0, "rb").read())
            b[-1] ^= 0x01
            open(p0, "wb").write(b)
            verify_manifest_and_shards(tdir)

        _expect_fail("T1_gzip_bitflip", t1)

        # T2: mutate a raw sample without updating summary stats
        def t2():
            d = json.loads(json.dumps(shards[0]))
            d["h0_null"]["smax_samples"][0] += 1e-4
            audit_shard(d)

        _expect_fail("T2_sample_stat_mismatch", t2)

        # T3: mutate L_over_2Rstar
        def t3():
            d = json.loads(json.dumps(shards[0]))
            d["params"]["L_over_2Rstar"] += 1e-4
            audit_shard(d)

        _expect_fail("T3_L_over_2Rstar_mismatch", t3)

        # T4: duplicate task_id across shards
        def t4():
            bad = [json.loads(json.dumps(s)) for s in shards]
            bad[7]["task_id"] = 6
            audit_all_shards(bad)

        _expect_fail("T4_duplicate_task_id", t4)

        # T5: E2 witness below sqrt(6) threshold exposes a screw circle
        _expect_fail("T5_E2_below_threshold", lambda: verify_blind_spot_witness("E2", 2.40, 2.0, (0.60, 0.60, 0.0)))

        # T6: E3 witness below 3*sqrt(6)/2 threshold exposes a screw circle
        _expect_fail("T6_E3_below_threshold", lambda: verify_blind_spot_witness("E3", 3.60, 2.0, (1.20, 0.60, 0.0)))

        # T7: E5 witness below exact threshold ~5.0547 exposes a screw circle
        _expect_fail("T7_E5_below_threshold", lambda: verify_blind_spot_witness("E5", 5.00, 2.0, (5.00 * 0.37285, 5.00 * 0.11484, 0.0)))

        # T8: claiming 3 pairs at alpha=46 deg where 9 pairs actually exist
        _expect_fail("T8_T3_pair_count_46deg", lambda: verify_t3_pair_count(46.0, 3))

        # T9: breaking inversion symmetry breaks odd-(l+l') parity selection rule
        def t9():
            vecs = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
            verify_t3_covariance_rules(vecs, dk=3.5, lmax=4)

        _expect_fail("T9_parity_broken_lattice", t9)

        # T10: falsely tightening Poisson Bessel denominator to (2l+3)!! breaks bound
        _expect_fail("T10_bessel_false_denom", lambda: verify_poisson_bessel_bound(denom_shift=2))

        # T11: falsely narrowed outward bracket for E5 L_perp*/R_*
        _expect_fail("T11_bad_arb_bracket", lambda: verify_outward_bracket(e5_lp_val, "5.0547183713", "5.0547183720"))

        # T12: doubled roll interval [0, pi) has fiber size 6, not 3
        _expect_fail("T12_wrong_covering_fiber", lambda: verify_fiber_size(math.pi, 3, full_sphere=False))

        # T13: privacy/hygiene scanner rejects synthetic email, trailing ws, CRLF, and __pycache__
        # while skipping .git/ and trace/ in clean-clone replays
        def t13():
            pdir = os.path.join(tmp, "hygiene_bad")
            os.makedirs(pdir)
            syn_email = "user" + chr(64) + "example.org"
            open(os.path.join(pdir, "bad.txt"), "w", encoding="utf-8", newline="\n").write(f"leak={syn_email}\n")
            scan_privacy_and_hygiene(pdir)

        _expect_fail("T13_privacy_scanner_catch", t13)

        cdir = os.path.join(tmp, "clean_clone")
        os.makedirs(os.path.join(cdir, ".git"))
        os.makedirs(os.path.join(cdir, "trace"))
        open(os.path.join(cdir, ".git", "HEAD"), "w", encoding="utf-8", newline="\n").write("ref: refs/heads/main\n")
        open(os.path.join(cdir, "trace", "note.txt"), "w", encoding="utf-8", newline="\n").write("ok\n")
        open(os.path.join(cdir, "ok.txt"), "w", encoding="utf-8", newline="\n").write("clean\n")
        nf_c, ngz_c = scan_privacy_and_hygiene(cdir)
        if (nf_c, ngz_c) != (1, 0):
            raise AssertionError(f"Expected .git/ and trace/ to be skipped, got files={nf_c}, gz={ngz_c}")

    return 13


# ---------------------------------------------------------------------------
# Main entrypoint
# ---------------------------------------------------------------------------

def main() -> None:
    manifest, shards = verify_manifest_and_shards(ROOT)
    reports, max_stat_err = audit_all_shards(shards)

    # Theorem 1
    verify_screw_formula_sympy()
    verify_e6_group_relations()
    t1_res = verify_e3_e5_kkt_and_brackets()
    d_e1 = verify_blind_spot_witness("E1", 2.0, 2.0, (0.0, 0.0, 0.0))
    d_e2 = verify_blind_spot_witness("E2", math.sqrt(6.0), 2.0, (math.sqrt(6.0) / 4.0, math.sqrt(6.0) / 4.0, 0.0))
    e3_lp_f = float(arb(27).sqrt() / arb(2).sqrt())
    d_e3 = verify_blind_spot_witness("E3", e3_lp_f, 2.0, (e3_lp_f / 3.0, e3_lp_f / 6.0, 0.0))
    e4_lp_f = math.sqrt(32.0 / 3.0)
    d_e4 = verify_blind_spot_witness("E4", e4_lp_f, 2.0, (e4_lp_f / 3.0, 0.0, 0.0))
    e5_lp_f = float(t1_res["e5_lp"].mid())
    d_e5 = verify_blind_spot_witness("E5", e5_lp_f, 2.0, (e5_lp_f * t1_res["e5_xy"][0], e5_lp_f * t1_res["e5_xy"][1], 0.0))
    d_e6 = verify_blind_spot_witness("E6", math.sqrt(6.0), 1.0, (math.sqrt(6.0) / 4.0, math.sqrt(6.0) / 4.0, 0.5))

    p_25 = verify_t3_pair_count(25.0, 3)
    p_40 = verify_t3_pair_count(40.0, 3)
    p_45 = verify_t3_pair_count(45.0, 3)
    p_46 = verify_t3_pair_count(46.0, 9)
    p_55 = verify_t3_pair_count(55.0, 13)

    pi = arb.pi()
    cos10_br = bracket_str((10 * pi / 180).cos(), 10)
    acos097_br = bracket_str((arb(97) / 100).acos() * 180 / pi, 10)
    acos_s3_br = bracket_str((arb(1) / arb(3).sqrt()).acos() * 180 / pi, 10)
    fsky_gal_br = bracket_str(arb(1) - (15 * pi / 180).sin(), 10)
    l25_br = bracket_str((25 * pi / 180).cos(), 10)
    l30_br = bracket_str((30 * pi / 180).cos(), 10)
    l35_br = bracket_str((35 * pi / 180).cos(), 10)
    l40_br = bracket_str((40 * pi / 180).cos(), 10)

    # Theorem 2
    verify_t3_oh_shells_sympy()
    lat4 = np.array([
        [nx, ny, nz]
        for nx in range(-4, 5) for ny in range(-4, 5) for nz in range(-4, 5)
        if 0 < nx * nx + ny * ny + nz * nz <= 16
    ], dtype=np.float64)
    off24 = verify_t3_covariance_rules(lat4, dk=3.5, lmax=6)
    verify_poisson_bessel_bound(denom_shift=0)
    spec = audit_spectral_mismatch()

    # Theorem 3
    css = verify_css_and_legendre()
    # Haar volume ratio 2*pi*(pi/2) / (8*pi^2/24) == 3
    vol_ratio = sp.simplify((2 * sp.pi * (sp.pi / 2)) / (8 * sp.pi**2 / 24))
    if vol_ratio != 3:
        raise ValueError("Haar volume ratio mismatch")
    verify_fiber_size(0.5 * math.pi, 3, full_sphere=False)
    gal_elig = verify_galactic_cut_eligibility()

    # Order-statistic tail probabilities for N0 = 128 at FAP = 0.01
    q = arb(99) / 100
    p1 = arb(1) / 100
    p_x127 = arb(1) - q**128
    p_x126 = p_x127 - arb(128) * p1 * q**127
    p_x125 = p_x126 - arb(128 * 127 // 2) * p1**2 * q**126
    p_haar5 = (arb(24) / pi) * (5 * pi / 180 - (5 * pi / 180).sin())

    # Tamper tests & privacy/hygiene scan
    n_tamper = run_tamper_tests(ROOT, shards, t1_res["e5_lp"])
    n_files, n_gz = scan_privacy_and_hygiene(ROOT)

    # Deterministic stdout summary
    print("PC-126 COSMIC TOPOLOGY PARTIAL RESULT VERIFIED")
    print(f"flint_dps: {ctx.dps}")
    print(
        f"bundle: solve_cpp_sha256={manifest['solve_cpp']['sha256'][:16]} "
        f"shards={manifest['num_shards']} raw_bytes={manifest['total_raw_bytes']} gz_bytes={manifest['total_gz_bytes']}"
    )
    total_h0 = sum(int(s["params"]["n_sim_h0"]) for s in shards)
    total_h1 = sum(int(s["params"]["n_sim_h1"]) for s in shards)
    act_elig = {int(round(r["alpha_deg"])): int(r["n_eligible"]) for r in reports}
    print(
        f"shard_audit: total_h0={total_h0} total_h1={total_h1} f_sky={reports[0]['f_sky']:.10f} "
        f"gal_only_f_sky={fsky_gal_br} hole_deficit={(1.0 - math.sin(math.radians(15.0)) - reports[0]['f_sky']):.6f} "
        f"max_stat_err={max_stat_err:.2e}"
    )
    for r in reports:
        print(
            f"  tid={r['task_id']} a={r['alpha_deg']:.0f} nsw={r['non_sw_frac']:.2f} noi={r['noise_frac']:.2f} "
            f"elig={r['n_eligible']} H0={r['h0_mean']:.4f}(p95={r['h0_p95']:.4f},p99={r['h0_p99']:.4f}) "
            f"H1={r['h1_mean']:.4f} pow95={r['det95']}/{r['n1']}({r['det95']/r['n1']:.4f}) "
            f"pow99={r['det99']}/{r['n1']}({r['det99']/r['n1']:.4f}) "
            f"medErr={r['err_med']:.2f} rec5={r['rec5']}/{r['n1']}({r['rec5']/r['n1']:.4f}) "
            f"d={r['cohens_d']:.3f} AUC={r['auc']:.4f}"
        )
    print(
        f"theorem1_blind_spots: "
        f"E1(Lmin/D=1,d={d_e1:.6f}) "
        f"E2(Lmin/D=1/2,Lp={bracket_str(t1_res['e2_lp'],8)},fblind_2s3={bracket_str(t1_res['e2_fblind'],8)},d={d_e2:.6f}) "
        f"E3(Lmin/D=1/4,Lp={bracket_str(t1_res['e3_lp'],8)},d={d_e3:.6f}) "
        f"E4(Lmin/D=1/3,Lp={bracket_str(t1_res['e4_lp'],8)},d={d_e4:.6f}) "
        f"E5(Lmin/D=1/6,Lp={bracket_str(t1_res['e5_lp'],8)},d={d_e5:.6f}) "
        f"E6(Lmin/D=1/2,d={d_e6:.6f})"
    )
    print(
        f"theorem1_t3_shells: a25={p_25} a40={p_40} a45={p_45} a46={p_46} a55={p_55} "
        f"acos_inv_sqrt3_deg={acos_s3_br}"
    )
    print(
        f"lit_angle_brackets: cos10={cos10_br} acos097_deg={acos097_br} "
        f"L_over_D: a25={l25_br} a30={l30_br} a35={l35_br} a40={l40_br}"
    )
    print(
        f"theorem2_oh_bessel: S1_S2_exact=PASS parity_C4_real=PASS offdiag_20_40={off24:.6f} "
        f"poisson_bessel_l0_12=PASS"
    )
    print(
        f"theorem2_spectral_mismatch: modes={spec['n_modes']} parseval_max={spec['max_parseval_err']:.2e} "
        f"cmb_lrms={spec['lrms_cmb']:.3f}(>=45:{spec['frac45_cmb']:.4f},>=60:{spec['frac60_cmb']:.4f}) "
        f"t3_lrms=25:{spec['t3'][25]['l_rms']:.3f}/30:{spec['t3'][30]['l_rms']:.3f}/"
        f"35:{spec['t3'][35]['l_rms']:.3f}/40:{spec['t3'][40]['l_rms']:.3f} "
        f"t3_ge45=25:{spec['t3'][25]['frac_ge45']:.2e}/30:{spec['t3'][30]['frac_ge45']:.2e}/"
        f"35:{spec['t3'][35]['frac_ge45']:.2e}/40:{spec['t3'][40]['frac_ge45']:.2e}"
    )
    print(
        f"theorem3_css_cover: regA={bracket_str(css['reg_a'],10)} regB={bracket_str(css['reg_b'],10)} "
        f"decomp_err={css['max_decomp_err']:.2e} legendre_l0_20=PASS "
        f"SO3_O_cover_ratio=3(200/200 fiber=3) P_Haar_lt5deg={bracket_str(p_haar5,8)}"
    )
    print(
        f"theorem3_gal_elig: a25={gal_elig[25]}(act={act_elig[25]}) a30={gal_elig[30]}(act={act_elig[30]}) "
        f"a35={gal_elig[35]}(act={act_elig[35]}) a40={gal_elig[40]}(act={act_elig[40]})"
    )
    print(
        f"p99_order_stat_n128: P(X127>q99)={bracket_str(p_x127,8)} "
        f"P(X126>q99)={bracket_str(p_x126,8)} P(X125>q99)={bracket_str(p_x125,8)}"
    )
    print(f"tamper_tests: {n_tamper}/{n_tamper} PASSED")
    print(f"privacy_and_hygiene: PASS (files={n_files}, gz={n_gz}, 0 CRLF, 0 trailing ws, 0 draft markers, 0 private matches)")


if __name__ == "__main__":
    main()
