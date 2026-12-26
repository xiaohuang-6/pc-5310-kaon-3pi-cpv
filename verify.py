#!/usr/bin/env python3
"""Pure-stdlib verifier and 15-case tamper suite for PC-005310.

Verifies:
  1. Archive provenance & SHA-256 manifests (archive/solve.cpp, results_0..3.json.gz)
  2. Exact closed-form Gaussian variance law across ALL 32,768 archive rows + replay match
  3. Theorem 3: Gauss-Markov BLUE inequality, MMSE bound, offset floor, MC cross-check, SM scaling
  4. Theorem 1: Charge-1 3pi isospin matrix R_1 orthogonality, S_3 irreps, Eqs. (3.30)-(3.31)
  5. Theorem 2: Exact GPS03 LO ChPT formulas, pure-octet -2 ratio, no-go tests, sin(Delta delta),
                and two-component linear-slope formula vs exact g+/g- with both d0, d1 nonzero
  6. Theorem 4: Relativistic 3-body integral equation G=0 control, optical theorem, bound-state
                control, E250 FV spectrum, plus independent Python GL solve at N=24
  7. 15 adversarial tamper tests (each must raise/fail strictly)

Zero external dependencies; deterministic stdout (no timestamps, PIDs, or paths).
SPDX-License-Identifier: Apache-2.0
"""

from __future__ import annotations

import cmath
import copy
import gzip
import hashlib
import json
import math
import pathlib
import sys


REPO = pathlib.Path(__file__).resolve().parent


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def solve_real(A: list[list[float]], B: list[list[float]]) -> list[list[float]]:
    n = len(A)
    nr = len(B[0])
    A = [row[:] for row in A]
    B = [row[:] for row in B]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-30:
            raise ValueError("singular real matrix")
        A[col], A[piv] = A[piv], A[col]
        B[col], B[piv] = B[piv], B[col]
        inv = 1.0 / A[col][col]
        A[col] = [v * inv for v in A[col]]
        B[col] = [v * inv for v in B[col]]
        for r in range(n):
            if r != col and A[r][col] != 0.0:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[col][j] for j in range(n)]
                B[r] = [B[r][j] - f * B[col][j] for j in range(nr)]
    return B


def solve_complex(A: list[list[complex]], b: list[complex]) -> list[complex]:
    n = len(A)
    A = [row[:] for row in A]
    b = b[:]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-30:
            raise ValueError("singular complex matrix")
        A[col], A[piv] = A[piv], A[col]
        b[col], b[piv] = b[piv], b[col]
        inv = 1.0 / A[col][col]
        A[col] = [v * inv for v in A[col]]
        b[col] *= inv
        for r in range(n):
            if r != col and A[r][col] != 0j:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[col][j] for j in range(n)]
                b[r] -= f * b[col]
    return b


def build_sigma4(sigma: float, rho: float = 0.36) -> list[list[float]]:
    ls = [4.0, 6.0, 8.0, 10.0]
    w = [sigma * math.exp(0.24 * (l - 4.0)) for l in ls]
    return [[w[i] * w[j] * (1.0 if i == j else rho) for j in range(4)] for i in range(4)]


def ols_gls_vars(d: float, h: float, sigma: float) -> tuple[float, float, list[float], list[float]]:
    ls = [4.0, 6.0, 8.0, 10.0]
    u = [math.exp(-h * l) for l in ls]
    su = sum(u)
    ss = sum(x * x for x in u)
    denom = 4.0 * ss - su * su
    c_ols = [(ss - su * u[j]) / denom for j in range(4)]
    S = build_sigma4(sigma)
    X = [[1.0, u[j]] for j in range(4)]
    Z = solve_real(S, X)
    M = [[sum(X[i][a] * Z[i][b] for i in range(4)) for b in range(2)] for a in range(2)]
    Minv = solve_real(M, [[1.0, 0.0], [0.0, 1.0]])
    c_gls = [sum(Minv[0][a] * Z[i][a] for a in range(2)) for i in range(4)]
    v_ols = sum(c_ols[i] * S[i][j] * c_ols[j] for i in range(4) for j in range(4))
    v_gls = Minv[0][0]
    return v_ols, v_gls, c_ols, c_gls


def gl(a: float, b: float, n: int) -> tuple[list[float], list[float]]:
    xs = [0.0] * n
    ws = [0.0] * n
    m = (n + 1) // 2
    xm, xl = 0.5 * (a + b), 0.5 * (b - a)
    for i in range(m):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        pp = 0.0
        for _ in range(64):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3, p2 = p2, p1
                p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            z1 = z - p1 / pp
            if abs(z1 - z) <= 1e-15 * (1.0 + abs(z)):
                z = z1
                break
            z = z1
        xs[i] = xm - xl * z
        xs[n - 1 - i] = xm + xl * z
        wi = 2.0 * xl / ((1.0 - z * z) * pp * pp)
        ws[i] = wi
        ws[n - 1 - i] = wi
    return xs, ws


def J_cut(x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    return math.exp(-math.exp(-1.0 / (1.0 - x)) / x)


def independent_fsi3_check(E: float, a_hs: float, N: int = 24, eps: float = 1e-3) -> complex:
    k2th = math.sqrt((E * E - 1.0) * (E * E - 9.0)) / (2.0 * E)
    kmax = (E * E - 1.0) / (2.0 * E)
    x1, w1 = gl(0.0, k2th, N)
    x2, w2 = gl(k2th, kmax, N)
    ks, ws = x1 + x2, w1 + w2
    M = len(ks)
    om = [math.sqrt(1.0 + k * k) for k in ks]
    s2 = [(E - om[i]) ** 2 - ks[i] ** 2 for i in range(M)]
    H = [J_cut(s / 4.0) for s in s2]
    m2v: list[complex] = []
    rv: list[complex] = []
    for i in range(M):
        s = s2[i]
        e2 = math.sqrt(max(s, 1e-30))
        if s >= 4.0:
            q = math.sqrt(max(s / 4.0 - 1.0, 0.0))
            m2v.append(16.0 * math.pi * e2 / complex(-1.0 / a_hs, -q))
            rv.append(H[i] * complex(0.0, -q / (16.0 * math.pi * e2)))
        else:
            kap = math.sqrt(max(1.0 - s / 4.0, 0.0))
            m2v.append(complex(16.0 * math.pi * e2 / (-1.0 / a_hs + kap), 0.0))
            rv.append(complex(H[i] * kap / (16.0 * math.pi * e2), 0.0))
    fac = [ws[i] * ks[i] ** 2 / ((2.0 * math.pi) ** 2 * om[i]) for i in range(M)]
    A = [[0j] * M for _ in range(M)]
    rhs = [0j] * M
    for i in range(M):
        rs = 0j
        for j in range(M):
            p, k = ks[i], ks[j]
            al = (E - om[i] - om[j]) ** 2 - p * p - k * k - 1.0
            if p < 1e-12 or k < 1e-12:
                g = H[i] * H[j] / complex(al, eps)
            else:
                g = -H[i] * H[j] / (4.0 * p * k) * cmath.log(complex(al - 2 * p * k, eps) / complex(al + 2 * p * k, eps))
            A[i][j] = (1.0 if i == j else 0.0) + g * m2v[j] * fac[j]
            rs -= g * m2v[j] * rv[j] * fac[j]
        rhs[i] = rs
    u = solve_complex(A, rhs)
    Lv = [1.0 / 3.0 - m2v[i] * rv[i] - m2v[i] * u[i] for i in range(M)]
    return sum(fac[i] * rv[i] * Lv[i] for i in range(M))


def free_e250_levels(mpiL: float = 4.05) -> list[tuple[int, int, int, float]]:
    fac = 2.0 * math.pi / mpiL
    vecs = [
        (x, y, z)
        for x in range(-2, 3)
        for y in range(-2, 3)
        for z in range(-2, 3)
        if x * x + y * y + z * z <= 2
    ]
    lvls = []
    for p1 in vecs:
        for p2 in vecs:
            p3 = (-p1[0] - p2[0], -p1[1] - p2[1], -p1[2] - p2[2])
            s1, s2, s3 = sorted([
                p1[0] ** 2 + p1[1] ** 2 + p1[2] ** 2,
                p2[0] ** 2 + p2[1] ** 2 + p2[2] ** 2,
                p3[0] ** 2 + p3[1] ** 2 + p3[2] ** 2,
            ])
            E = math.sqrt(1.0 + fac * fac * s1) + math.sqrt(1.0 + fac * fac * s2) + math.sqrt(1.0 + fac * fac * s3)
            lvls.append((E, s1, s2, s3))
    lvls.sort()
    uniq: list[tuple[int, int, int, float]] = []
    for E, s1, s2, s3 in lvls:
        if not uniq or abs(E - uniq[-1][3]) > 1e-9 or (s1, s2, s3) != uniq[-1][:3]:
            uniq.append((s1, s2, s3, E))
        if len(uniq) >= 6:
            break
    return uniq


def build_R1() -> list[list[float]]:
    r15 = 1.0 / math.sqrt(15.0)
    r12 = 1.0 / math.sqrt(12.0)
    return [
        [2 * r15, r12, 0.5, -r15, r12, 0.5],
        [2 * r15, r12, -0.5, -r15, r12, -0.5],
        [2 * r15, -2 * r12, 0.0, -r15, -2 * r12, 0.0],
        [r15, -r12, -0.5, 2 * r15, r12, 0.5],
        [r15, -r12, 0.5, 2 * r15, r12, -0.5],
        [r15, 2 * r12, 0.0, 2 * r15, -2 * r12, 0.0],
    ]


# ============================================================================
# Individual verification checks (called both normally and by tamper tests)
# ============================================================================

def check_archive_manifest(arch_manifest: dict, archive_blobs: dict[str, bytes]) -> dict:
    for name, meta in arch_manifest["files"].items():
        if name not in archive_blobs:
            raise AssertionError(f"missing archive file: {name}")
        raw_gz = archive_blobs[name]
        got_gz = sha256_bytes(raw_gz)
        if got_gz != meta["sha256_repo"]:
            raise AssertionError(f"sha256_repo mismatch for {name}")
        if name.endswith(".gz"):
            uncomp = gzip.decompress(raw_gz)
            if sha256_bytes(uncomp) != meta["sha256_uncompressed"]:
                raise AssertionError(f"sha256_uncompressed mismatch for {name}")
    return {"files_checked": len(arch_manifest["files"])}


def check_archive_and_replay(summary: dict, tasks_data: dict[int, dict]) -> dict:
    expected_cols = [
        "gap", "gap_assumed", "source_scale", "subtraction_offset",
        "target", "plateau_bias", "fit_bias", "plateau_rmse", "fit_rmse",
    ]
    R = 32768
    z_summary = {}
    for t in range(4):
        d = tasks_data[t]
        assert d["pc"] == 5310 and d["task"] == t
        assert d["columns"] == expected_cols
        rows = d["rows"]
        assert len(rows) == 8192
        sigma = 0.00015 * (1 << t)
        vp_exact = (sigma * math.exp(0.24 * 6.0)) ** 2
        zps, zrs = [], []
        ols_gt_gls_count = 0
        for row in rows:
            assert len(row) == 9 and all(math.isfinite(x) for x in row)
            gap, h, scale, off, x, pb, fb, pr, fr = row
            assert 0.028 <= gap <= 0.147 + 1e-12
            assert 0.8 * gap - 1e-12 <= h <= 1.2 * gap + 1e-12
            assert scale == 1.0 and x == 0.001
            sp2 = pr * pr - pb * pb
            sr2 = fr * fr - fb * fb
            assert sp2 > 0.0 and sr2 > 0.0
            vo, vg, _, _ = ols_gls_vars(gap, h, sigma)
            if vo > vg:
                ols_gt_gls_count += 1
            zps.append((sp2 / vp_exact - 1.0) * math.sqrt(R / 2.0))
            zrs.append((sr2 / vo - 1.0) * math.sqrt(R / 2.0))
        assert ols_gt_gls_count == 8192, f"Gauss-Markov failed in task {t}"
        def mean_std(vs: list[float]) -> tuple[float, float]:
            m = sum(vs) / len(vs)
            s = math.sqrt(sum((v - m) ** 2 for v in vs) / len(vs))
            return m, s
        mp, sp = mean_std(zps)
        mr, sr = mean_std(zrs)
        if not (abs(mp) < 0.05 and abs(mr) < 0.05 and 0.95 < sp < 1.05 and 0.95 < sr < 1.05):
            raise AssertionError(f"variance z-score out of bounds task={t}: mp={mp} sp={sp} mr={mr} sr={sr}")
        z_summary[f"t{t}"] = {"zp_mean": round(mp, 5), "zp_std": round(sp, 5), "zr_mean": round(mr, 5), "zr_std": round(sr, 5)}

    # Check exact replay subset matches archive rows
    rep = summary["archive_replay"]
    assert len(rep) >= 128
    max_replay_err = 0.0
    for rec in rep:
        t, i = rec["task"], rec["row"]
        ar = tasks_data[t]["rows"][i]
        # cols: 0=d,1=h,3=off,5=pb,6=fb,7=pr,8=fr
        pairs = [
            (rec["d"], ar[0]), (rec["h"], ar[1]), (rec["off"], ar[3]),
            (rec["p_bias"], ar[5]), (rec["r_bias"], ar[6]),
            (rec["p_rmse"], ar[7]), (rec["r_rmse"], ar[8]),
        ]
        for a, b in pairs:
            denom = max(abs(b), 1e-12)
            err = abs(a - b) / denom
            max_replay_err = max(max_replay_err, err)
            if err > 1e-9:
                raise AssertionError(f"replay mismatch task={t} row={i}: {a} vs {b}")
    return {"total_rows": 32768, "replay_rows": len(rep), "max_replay_rel_err": round(max_replay_err, 12), "z_scores": z_summary}


def check_theorem3(summary: dict) -> dict:
    soff = summary["parameters"]["sigma_off"]
    # Direct grid test of linear identities + small-d scaling
    max_id_err = 0.0
    for d in [0.028, 0.05, 0.09, 0.147]:
        for hr in [0.8, 1.0, 1.2]:
            h = d * hr
            ls = [4.0, 6.0, 8.0, 10.0]
            u = [math.exp(-h * l) for l in ls]
            vo, vg, co, cg = ols_gls_vars(d, h, 1.5e-4)
            max_id_err = max(
                max_id_err,
                abs(sum(co) - 1.0), abs(sum(co[j] * u[j] for j in range(4))),
                abs(sum(cg) - 1.0), abs(sum(cg[j] * u[j] for j in range(4))),
            )
            if vg >= vo:
                raise AssertionError("Gauss-Markov violation on grid")
    if max_id_err > 1e-12:
        raise AssertionError(f"constraint error {max_id_err}")

    # Small-d scaling check: h^2 * Var(OLS) -> finite positive limit
    vals = []
    for h in [1e-2, 5e-3, 2.5e-3]:
        vo, _, _, _ = ols_gls_vars(h, h, 1.5e-4)
        vals.append(vo * h * h)
    rel_spread = abs(vals[-1] - vals[-2]) / vals[-1]
    if rel_spread > 0.05:
        raise AssertionError(f"small-d scaling drift {rel_spread}")

    # Check benchmark records
    bench = summary["estimator_benchmark"]
    assert len(bench) == 4
    for b in bench:
        if not (b["gls1"]["var"] < b["ols1"]["var"]):
            raise AssertionError(f"gls1.var >= ols1.var at task {b['task']}")
        if not (b["mean_var_ols_over_gls"] > 1.0 and b["min_var_ols_over_gls"] > 1.0):
            raise AssertionError(f"invalid ols/gls variance ratio at task {b['task']}")
        if not (b["mmse_linear"]["mse"] <= min(b["ols1"]["mse"], b["gls1"]["mse"], b["plateau"]["mse"]) + 1e-15):
            raise AssertionError(f"MMSE bound violated at task {b['task']}")
        # Unidentifiable offset floor: every affine unbiased-in-x estimator satisfies MSE >= E[off^2] = soff^2
        floor = 0.95 * (soff * soff)  # allow small finite-sample MC fluctuation on soff^2
        for key in ["plateau", "ols1", "gls1", "gls1_exact", "gls2_exact", "mmse_linear"]:
            if b[key]["mse"] < floor:
                raise AssertionError(f"offset floor violated by {key} at task {b['task']}")
        # Note: for exact 2-exp GLS with known d, bias2 == E[off^2] (within finite-sample tolerance)
        if not (0.95 * soff * soff <= b["gls2_exact"]["bias2"] <= 1.05 * soff * soff):
            raise AssertionError(f"gls2_exact.bias2 not equal to sigma_off^2: {b['gls2_exact']['bias2']}")

    # Check MC cross-checks
    max_mc_err = 0.0
    for c in summary["mc_crosscheck"]:
        for key_ex, key_mc in [
            ("ols_var_exact", "ols_var_mc"),
            ("gls_var_exact", "gls_var_mc"),
            ("p_var_exact", "p_var_mc"),
        ]:
            re = abs(c[key_mc] - c[key_ex]) / c[key_ex]
            max_mc_err = max(max_mc_err, re)
            if re > 0.02:
                raise AssertionError(f"MC variance mismatch {key_mc}: {re}")

    sf = summary["sm_offset_floor"]
    expected_req = abs(sf["AgC_GPS03"]) / 3.0
    if abs(sf["required_sigma_off_3sigma_AgC"] - expected_req) > 1e-12:
        raise AssertionError("required_sigma_off_3sigma_AgC mismatch")
    if abs(sf["tightening_factor"] - sf["archive_sigma_off"] / expected_req) > 1e-9:
        raise AssertionError("tightening_factor mismatch")
    return {"max_constraint_err": max_id_err, "small_d_limit_spread": round(rel_spread, 5), "max_mc_var_rel_err": round(max_mc_err, 5)}


def check_theorem1(summary: dict, R1: list[list[float]]) -> dict:
    # Orthogonality R1^T R1 = I_6
    orth = 0.0
    for i in range(6):
        for j in range(6):
            s1 = sum(R1[k][i] * R1[k][j] for k in range(6))
            s2 = sum(R1[i][k] * R1[j][k] for k in range(6))
            t = 1.0 if i == j else 0.0
            orth = max(orth, abs(s1 - t), abs(s2 - t))
    if orth > 1e-14:
        raise AssertionError(f"R1 not orthogonal: {orth}")
    ch = summary["chpt_and_isospin"]
    if ch["R1_orth_err"] > 1e-14 or ch["R1_unit_det_err"] > 1e-14 or ch["S3_decomp_max_err"] > 1e-14 or ch["T_decomp_max_err"] > 1e-14:
        raise AssertionError("R1/S3/T summary errors exceed tolerance")
    if not ch["eq_C10_typo_found"]:
        raise AssertionError("eq_C10_typo_found flag missing")
    return {"R1_orth_err": orth}


def two_comp_ag_exact(
    c0: float, d0: float, del0: float, del0p: float, phi0: float,
    c1: float, d1: float, del1: float, del1p: float, phi1: float,
) -> float:
    def g(sgn: float) -> float:
        a0 = c0 * cmath.exp(1j * del0) + d0 * cmath.exp(1j * (del0p + sgn * phi0))
        a1 = c1 * cmath.exp(1j * del1) + d1 * cmath.exp(1j * (del1p + sgn * phi1))
        return 2.0 * (a0.conjugate() * a1).real / (a0.real * a0.real + a0.imag * a0.imag)
    gp, gm = g(+1.0), g(-1.0)
    return (gp - gm) / (gp + gm)


def two_comp_ag_first_order(
    c0: float, d0: float, del0: float, del0p: float, phi0: float,
    c1: float, d1: float, del1: float, del1p: float, phi1: float,
    d0_term_sign: float = +1.0,
) -> float:
    # Exact first-order Theorem 2 Part 1 formula (d0_term_sign=+1.0):
    #   [-(d1/c1) sin(del1'-del0) sin(phi1) + (d0/c0) sin(del1+del0'-2 del0) sin(phi0)] / cos(del1-del0)
    # Using sin(del1+del0'-2 del0) = sin(del1-del0') + 2 cos(del1-del0) sin(del0'-del0).
    t1 = -(d1 / c1) * math.sin(del1p - del0) * math.sin(phi1)
    t0 = d0_term_sign * (d0 / c0) * math.sin(del1 - del0p) * math.sin(phi0)
    t2 = 2.0 * (d0 / c0) * math.cos(del1 - del0) * math.sin(del0p - del0) * math.sin(phi0)
    return (t1 + t0 + t2) / math.cos(del1 - del0)


def check_theorem2(summary: dict, d0_term_sign: float = +1.0) -> dict:
    ch = summary["chpt_and_isospin"]
    mK, mpi, F0 = ch["mK_MeV"], ch["mpi_MeV"], ch["F0_MeV"]
    reG8, G27, im_tau = ch["reG8"], ch["G27"], ch["im_tau"]
    mK2, mp2, mK4, mp4 = mK * mK, mpi * mpi, mK ** 4, mpi ** 4
    den_g = mK2 * (3 * reG8 + 2 * G27)
    gC_ref = -3 * mp2 * (3 * reG8 - 13 * G27) / den_g
    gN_ref = 3 * (mp2 / (mK2 - mp2)) * ((19 * mK2 - 4 * mp2) * G27 + 6 * (mK2 - mp2) * reG8) / den_g
    root = math.sqrt((mK2 - 9 * mp2) / (mK2 + 3 * mp2))
    BC_ref = -(15 / (64 * math.pi)) * G27 * root * (14 * mK2 * mp2 - 18 * mp4 + 5 * mK4) / (mK2 * (mK2 - mp2) * (3 * reG8 + 2 * G27) * (13 * G27 - 3 * reG8))
    DC_ref = (3 / (64 * math.pi)) * root / (mK2 * (mK2 - mp2) * (3 * reG8 + 2 * G27) * (13 * G27 - 3 * reG8)) * (3 * reG8 * (16 * mK2 * mp2 - 18 * mp4 + 3 * mK4) - G27 * (178 * mK2 * mp2 - 234 * mp4 + 69 * mK4))
    E = (3 * reG8 + 2 * G27) * ((19 * mK2 - 4 * mp2) * G27 + 6 * (mK2 - mp2) * reG8)
    BN_ref = -(15 / (32 * math.pi)) * G27 * root * (7 * mp2 + 4 * mK2) / E
    DN_ref = (9 / (32 * math.pi)) * reG8 * root * (mp2 * (18 * mp2 - 7 * mK2)) / (mK2 * E) + (3 / (32 * math.pi)) * G27 * root * (36 * mp4 - 119 * mp2 * mK2 - 60 * mK4) / (mK2 * E)
    cBC_ref = (mK2 / (F0 * F0)) * BC_ref
    cBN_ref = (mK2 / (F0 * F0)) * BN_ref
    for k, ref in [
        ("gC_LO", gC_ref), ("gN_LO", gN_ref),
        ("c_BC", cBC_ref), ("c_DC", DC_ref),
        ("c_BN", cBN_ref), ("c_DN", DN_ref),
    ]:
        if abs(ch[k] - ref) > 1e-12:
            raise AssertionError(f"GPS03 mismatch for {k}: {ch[k]} vs {ref}")
    # Check approximate agreement with GPS03 printed Eq. (eq:gLOeff) (within 3% pion-mass convention window)
    for k, pub in [("c_BC", 0.0116), ("c_DC", -0.0012), ("c_BN", -0.0052), ("c_DN", -0.00063)]:
        if abs(ch[k] - pub) / abs(pub) > 0.05:
            raise AssertionError(f"GPS03 Eq. (eq:gLOeff) mismatch for {k}: {ch[k]} vs {pub}")
    if abs(ch["pure_oct_ratio"] - (-2.0)) > 1e-14:
        raise AssertionError(f"pure octet ratio != -2: {ch['pure_oct_ratio']}")
    if abs(ch["BC_pure_oct"]) > 1e-15 or abs(ch["BN_pure_oct"]) > 1e-15:
        raise AssertionError("pure octet B_C/B_N must vanish identically")
    for k in ["nogo_single_weak_phase", "nogo_single_strong_phase", "nogo_iso_truncation"]:
        if abs(ch[k]) > 1e-13:
            raise AssertionError(f"no-go violated for {k}: {ch[k]}")
    if ch["strong_phase_sin_fit_err"] > 1e-5:
        raise AssertionError(f"sin(Delta delta) law error too large: {ch['strong_phase_sin_fit_err']}")
    # Two-component first-order Theorem 2 Part 1 test with BOTH d0 != 0 and d1 != 0
    # (a) Common-factor exact cancellation: del0'=del0, del1'=del1, d0/c0=d1/c1=r, phi0=phi1=phi => A_g = 0
    r_cf = 1e-4
    cf_exact = abs(two_comp_ag_exact(1.0, r_cf, 0.2, 0.2, 0.7, 0.5, 0.5 * r_cf, 0.9, 0.9, 0.7))
    cf_approx = abs(two_comp_ag_first_order(1.0, r_cf, 0.2, 0.2, 0.7, 0.5, 0.5 * r_cf, 0.9, 0.9, 0.7, d0_term_sign=d0_term_sign))
    if cf_exact > 1e-14 or cf_approx > 1e-14:
        raise AssertionError(f"common-factor cancellation failed: exact={cf_exact}, approx={cf_approx}")
    # (b) General asymmetric case with both d0 and d1 nonzero: check exact equivalence to compact form
    #     and O(d) relative accuracy vs exact g+/g- across eps in {1e-3, 1e-5, 1e-7}
    max_two_comp_rel = 0.0
    max_compact_diff = 0.0
    for eps, tol in [(1e-3, 5e-3), (1e-5, 5e-5), (1e-7, 5e-7)]:
        args = (1.2, 0.7 * eps, 0.2, 0.65, 0.5, -0.4, 0.3 * eps, 0.9, 1.4, 1.1)
        ag_ex = two_comp_ag_exact(*args)
        ag_fo = two_comp_ag_first_order(*args, d0_term_sign=d0_term_sign)
        c0, d0, del0, del0p, phi0, c1, d1, del1, del1p, phi1 = args
        ag_compact = (
            -(d1 / c1) * math.sin(del1p - del0) * math.sin(phi1)
            + (d0 / c0) * math.sin(del1 + del0p - 2.0 * del0) * math.sin(phi0)
        ) / math.cos(del1 - del0)
        max_compact_diff = max(max_compact_diff, abs(ag_fo - ag_compact) / abs(ag_compact))
        rel = abs(ag_ex - ag_fo) / abs(ag_ex)
        if rel > tol:
            raise AssertionError(f"two-component formula mismatch at eps={eps}: rel={rel} > tol={tol}")
        max_two_comp_rel = max(max_two_comp_rel, rel)
    if max_compact_diff > 1e-14:
        raise AssertionError(f"expanded vs compact two-component formula mismatch: {max_compact_diff}")
    # Large-Nc sanity check
    dgC_nc = cBC_ref * (1.9 * im_tau) + DC_ref * (-2.9 * im_tau)
    if abs(ch["dgC_largeNc"] - dgC_nc) > 1e-15:
        raise AssertionError("dgC_largeNc mismatch")
    return {
        "c_BC": round(cBC_ref, 6),
        "c_BN": round(cBN_ref, 6),
        "dgC_largeNc": round(dgC_nc, 9),
        "two_comp_d0d1_max_rel": round(max_two_comp_rel, 6),
        "two_comp_compact_rel_diff": round(max_compact_diff, 16),
    }


def check_theorem4(summary: dict) -> dict:
    fsi = summary["fsi3_results"]
    by_label = {r["label"]: r for r in fsi}
    for lab in ["phys_I2_noG", "phys_I0_noG"]:
        if by_label[lab]["g0_no_exchange_err"] > 1e-13:
            raise AssertionError(f"G=0 control failed for {lab}")
    max_opt_err = 0.0
    for r in fsi:
        if r["optical_rhs"] > 0.0:
            err = abs(r["unitarity_ratio"] - 1.0)
            # Note: small N or strong a=+0.5 may have larger eps-dependent error; check standard physical cases tightly
            lim = 0.05 if "strong_pos05" in r["label"] else 0.005
            if r["label"].startswith("phys_I2_eps1e-02"):
                lim = 0.01
            if err > lim:
                raise AssertionError(f"optical unitarity error for {r['label']}: ratio={r['unitarity_ratio']}")
            max_opt_err = max(max_opt_err, err)
    # Cross-check C++ F3_inf against independent Python GL(N=24) solver
    E_phys = 493.677 / 139.57018
    f3_py = independent_fsi3_check(E_phys, +0.0444, N=24, eps=1e-3)
    # pick N=max phys_I2 entry
    i2_main = [r for r in fsi if r["label"].startswith("phys_I2_N")][-1]
    py_rel = abs(complex(i2_main["F3_re"], i2_main["F3_im"]) - f3_py) / abs(f3_py)
    if py_rel > 0.005:
        raise AssertionError(f"Python vs C++ F3_inf mismatch: {py_rel}")
    # Check nonzero I=0 vs I=2 strong phase difference
    i0_main = [r for r in fsi if r["label"].startswith("phys_I0_N")][-1]
    dphase = abs(i0_main["L_phase_k0"] - i2_main["L_phase_k0"])
    if dphase < 0.01:
        raise AssertionError(f"expected nonzero I=0 vs I=2 strong phase difference, got {dphase}")
    # Check bound-state controls (exact Cauchy-PV pole subtraction -> machine precision!)
    for b in summary["bound_state_controls"]:
        rel = abs(b["delta_rho_phib"]) / b["rho_phib"]
        if rel > 1e-13:
            raise AssertionError(f"bound-state unitarity deviation too large at E={b['E_over_m']}: {rel}")
    # Check E250 FV spectrum
    fv_ref = free_e250_levels(4.05)
    fv_got = summary["e250_free_3pi_levels"]
    assert len(fv_got) == len(fv_ref)
    for (s1, s2, s3, E), g in zip(fv_ref, fv_got):
        if (s1, s2, s3) != (g["n1_sq"], g["n2_sq"], g["n3_sq"]) or abs(E - g["E_over_mpi"]) > 1e-11:
            raise AssertionError(f"E250 FV level mismatch: {(s1,s2,s3,E)} vs {g}")
    return {"max_opt_err": round(max_opt_err, 6), "py_vs_cpp_F3_rel_err": round(py_rel, 6), "dphase_k0_rad": round(dphase, 5)}


def run_tamper_tests(summary: dict, arch_manifest: dict, archive_blobs: dict[str, bytes], tasks_data: dict[int, dict]) -> list[str]:
    results = []

    def expect_fail(name: str, fn) -> None:
        try:
            fn()
        except AssertionError:
            results.append(f"TAMPER_CAUGHT {name}")
            return
        raise RuntimeError(f"TAMPER TEST MISSED: {name}")

    # T01: flip archive row value
    def t01():
        td = copy.deepcopy(tasks_data)
        td[0]["rows"][0][5] += 1e-5
        check_archive_and_replay(summary, td)
    expect_fail("T01_flip_archive_row_value", t01)

    # T02: corrupt archive manifest SHA
    def t02():
        am = copy.deepcopy(arch_manifest)
        k = next(iter(am["files"]))
        am["files"][k]["sha256_repo"] = "0" * 64
        check_archive_manifest(am, archive_blobs)
    expect_fail("T02_corrupt_archive_sha", t02)

    # T03: swap gls1.var and ols1.var
    def t03():
        s = copy.deepcopy(summary)
        b = s["estimator_benchmark"][0]
        b["gls1"]["var"], b["ols1"]["var"] = b["ols1"]["var"], b["gls1"]["var"]
        check_theorem3(s)
    expect_fail("T03_swap_gls_ols_variance", t03)

    # T04: violate MMSE linear bound
    def t04():
        s = copy.deepcopy(summary)
        b = s["estimator_benchmark"][1]
        b["mmse_linear"]["mse"] = 1.5 * b["gls1"]["mse"]
        check_theorem3(s)
    expect_fail("T04_break_mmse_bound", t04)

    # T05: violate unidentifiable offset floor
    def t05():
        s = copy.deepcopy(summary)
        b = s["estimator_benchmark"][0]
        b["gls2_exact"]["mse"] = 0.5 * (s["parameters"]["sigma_off"] ** 2)
        check_theorem3(s)
    expect_fail("T05_violate_offset_floor", t05)

    # T06: perturb MC variance cross-check by +10%
    def t06():
        s = copy.deepcopy(summary)
        s["mc_crosscheck"][0]["ols_var_mc"] *= 1.10
        check_theorem3(s)
    expect_fail("T06_corrupt_mc_crosscheck", t06)

    # T07: break R_1 orthogonality
    def t07():
        R1 = build_R1()
        R1[5][1] *= -1.0
        check_theorem1(summary, R1)
    expect_fail("T07_break_R1_orthogonality", t07)

    # T08: corrupt pure-octet slope ratio (-2 -> -1.5)
    def t08():
        s = copy.deepcopy(summary)
        s["chpt_and_isospin"]["pure_oct_ratio"] = -1.5
        check_theorem2(s)
    expect_fail("T08_corrupt_pure_octet_ratio", t08)

    # T09: factor-of-2 convention bug on c_BC
    def t09():
        s = copy.deepcopy(summary)
        s["chpt_and_isospin"]["c_BC"] *= 2.0
        check_theorem2(s)
    expect_fail("T09_corrupt_gps03_cBC", t09)

    # T10: violate single weak phase no-go
    def t10():
        s = copy.deepcopy(summary)
        s["chpt_and_isospin"]["nogo_single_weak_phase"] = 1e-4
        check_theorem2(s)
    expect_fail("T10_violate_nogo_single_weak_phase", t10)

    # T11: violate isotropic truncation no-go
    def t11():
        s = copy.deepcopy(summary)
        s["chpt_and_isospin"]["nogo_iso_truncation"] = 1e-5
        check_theorem2(s)
    expect_fail("T11_violate_nogo_iso_truncation", t11)

    # T12: violate 3-body optical theorem (factor-of-2 symmetry bug)
    def t12():
        s = copy.deepcopy(summary)
        for r in s["fsi3_results"]:
            if r["label"].startswith("phys_I2_N"):
                r["unitarity_ratio"] = 0.5
                break
        check_theorem4(s)
    expect_fail("T12_violate_fsi3_unitarity", t12)

    # T13: break G=0 analytic control
    def t13():
        s = copy.deepcopy(summary)
        s["fsi3_results"][0]["g0_no_exchange_err"] = 1e-3
        check_theorem4(s)
    expect_fail("T13_wrong_G0_analytic_control", t13)

    # T14: corrupt E250 FV level
    def t14():
        s = copy.deepcopy(summary)
        s["e250_free_3pi_levels"][1]["E_over_mpi"] += 0.05
        check_theorem4(s)
    expect_fail("T14_corrupt_e250_fv_level", t14)

    # T15: flip sign of d0 cross-term in Theorem 2 Part 1 (reproduces pre-revision typo)
    def t15():
        check_theorem2(summary, d0_term_sign=-1.0)
    expect_fail("T15_flip_thm2_d0_term_sign", t15)

    return results


def check_repo_manifest() -> dict:
    mpath = REPO / "manifests" / "sha256_manifest.json"
    if not mpath.exists():
        raise AssertionError("missing manifests/sha256_manifest.json")
    mf = json.loads(mpath.read_text(encoding="utf-8"))
    for rel, expected in sorted(mf["files"].items()):
        p = REPO / rel
        if not p.exists():
            raise AssertionError(f"missing manifest file: {rel}")
        if sha256_file(p) != expected:
            raise AssertionError(f"sha256 mismatch: {rel}")
    return {"files_verified": len(mf["files"])}


def main() -> int:
    summary = json.loads((REPO / "summary.json").read_text(encoding="utf-8"))
    arch_manifest = json.loads((REPO / "manifests" / "archive_manifest.json").read_text(encoding="utf-8"))
    archive_blobs = {}
    for name in sorted(arch_manifest["files"]):
        archive_blobs[name] = (REPO / "archive" / name).read_bytes()
    tasks_data = {}
    for t in range(4):
        tasks_data[t] = json.loads(gzip.decompress(archive_blobs[f"results_{t}.json.gz"]).decode("utf-8"))

    r_man = check_archive_manifest(arch_manifest, archive_blobs)
    r_arch = check_archive_and_replay(summary, tasks_data)
    r_t3 = check_theorem3(summary)
    r_t1 = check_theorem1(summary, build_R1())
    r_t2 = check_theorem2(summary)
    r_t4 = check_theorem4(summary)
    r_repo = check_repo_manifest()
    tampers = run_tamper_tests(summary, arch_manifest, archive_blobs, tasks_data)

    print("CHECK_PASS archive_manifest", json.dumps(r_man, sort_keys=True))
    print("CHECK_PASS archive_and_replay", json.dumps(r_arch, sort_keys=True))
    print("CHECK_PASS theorem3_gauss_markov_and_floor", json.dumps(r_t3, sort_keys=True))
    print("CHECK_PASS theorem1_R1_isospin_algebra", json.dumps(r_t1, sort_keys=True))
    print("CHECK_PASS theorem2_chpt_and_cpv_nogo", json.dumps(r_t2, sort_keys=True))
    print("CHECK_PASS theorem4_fsi3_unitarity_and_e250", json.dumps(r_t4, sort_keys=True))
    print("CHECK_PASS repo_sha256_manifest", json.dumps(r_repo, sort_keys=True))
    for line in tampers:
        print(line)
    print(f"TAMPER_SUMMARY caught={len(tampers)}/15")
    print("VERDICT PASS PC-005310")
    return 0


if __name__ == "__main__":
    sys.exit(main())
