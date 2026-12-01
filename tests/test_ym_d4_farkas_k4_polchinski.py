"""Adversarial pytest suite for `ym-d4-farkas-k4-polchinski-barriers`."""

from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.special import ive

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
VERIFIER = REPO_ROOT / "scripts" / "verify_ym_d4_farkas_k4_polchinski.py"
LEAN_FILE = REPO_ROOT / "lean" / "YmD4FarkasK4Polchinski.lean"
LEAN_BIN = pathlib.Path(r"C:\Users\Lluís\tools\lean-4.36.0\lean-4.36.0-windows\bin\lean.exe")


def rand_su(n: int, rng: np.random.Generator) -> np.ndarray:
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    a = 0.5 * (a - a.conj().T)
    a -= np.trace(a) / n * np.eye(n)
    return expm(a)


def test_exact_zero_float_master_verifier() -> None:
    proc = subprocess.run(
        [sys.executable, "-W", "error", str(VERIFIER)],
        capture_output=True,
        text=True,
        check=True,
    )
    data = json.loads(proc.stdout)
    assert data["certs"]["AST"] == {"float_literals": 0, "float_calls": 0, "ast_div": 0}
    assert data["certs"]["CERT-1"]["farkas_fund_lb"] == "1/20"
    assert data["certs"]["CERT-2"]["su4_lambda_CV"] == "3/5"
    assert data["certs"]["CERT-3"]["SU4_split"] == "225/256"
    assert data["certs"]["CERT-4"]["coercivity_LDL_diag_at_7_12"] == ["17/12", "17/12", "1/204"]
    assert data["certs"]["CERT-6"]["k4_Mroot_pi2_spectrum"] == {"41/20": 2, "43/20": 2, "5/2": 1, "101/40": 4}
    assert data["certs"]["CERT-7"]["SU2_BBD_vs_HS"] == ["8/3", "2"]


def test_lean_zero_sorry_zero_classical_choice() -> None:
    if not LEAN_BIN.exists():
        pytest.skip("Lean 4.36.0 not installed")
    proc = subprocess.run(
        [str(LEAN_BIN), "-DwarningAsError=true", str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=True,
    )
    out = proc.stdout + proc.stderr
    assert "sorryAx" not in out
    assert "Classical.choice" not in out
    assert "universal_farkas_impossibility_all_N_ge_5" in out
    assert "k4_global_coercivity_ldl_7_over_12" in out


def test_live_k4_migdal_witten_2loop_exact_su2() -> None:
    """Verify exact F_2(K_4, SU(2)) = -3/128 via Migdal-Witten Bessel sum to 8+ digits."""
    def log_z(g: float) -> float:
        beta = 4.0 / (g * g)
        n_max = int(12.0 * math.sqrt(beta)) + 200
        ns = np.arange(1, n_max, dtype=np.float64)
        cn = (2.0 / beta) * ive(ns, beta)
        return math.log(float(np.sum((ns ** 2) * (cn ** 4))))

    g1, g2, g3 = 0.04, 0.02, 0.01
    est1 = (log_z(g1) - log_z(g2) - 9.0 * math.log(2.0)) / (g1 ** 2 - g2 ** 2)
    est2 = (log_z(g2) - log_z(g3) - 9.0 * math.log(2.0)) / (g2 ** 2 - g3 ** 2)
    f2_rich = (4.0 * est2 - est1) / 3.0
    assert abs(f2_rich - (-3.0 / 128.0)) < 1e-8


def test_live_k4_global_nonlinear_coercivity_su2_su3_su4() -> None:
    """Verify exact global identity sum d_HS(U_t, I)^2 == x^T H_path x and >= (7/12) sum d_HS(U_i, I)^2."""
    rng = np.random.default_rng(2026)
    for N in (2, 3, 4):
        I = np.eye(N, dtype=np.complex128)
        for _ in range(50):
            U1, U2, U3 = rand_su(N, rng), rand_su(N, rng), rand_su(N, rng)
            # Triangles in T_path: U1, U2, U1 U3^dagger, U2 U3^dagger
            lhs = (
                np.linalg.norm(U1 - I, "fro") ** 2
                + np.linalg.norm(U2 - I, "fro") ** 2
                + np.linalg.norm(U1 @ U3.conj().T - I, "fro") ** 2
                + np.linalg.norm(U2 @ U3.conj().T - I, "fro") ** 2
            )
            x1, x2, x3 = U1 - I, U2 - I, U3 - I
            rhs = (
                2.0 * np.linalg.norm(x1, "fro") ** 2
                + 2.0 * np.linalg.norm(x2, "fro") ** 2
                + 2.0 * np.linalg.norm(x3, "fro") ** 2
                - 2.0 * float(np.real(np.trace(x1.conj().T @ x3)))
                - 2.0 * float(np.real(np.trace(x2.conj().T @ x3)))
            )
            assert abs(lhs - rhs) < 1e-12
            s_i = np.linalg.norm(x1, "fro") ** 2 + np.linalg.norm(x2, "fro") ** 2 + np.linalg.norm(x3, "fro") ** 2
            assert lhs >= (7.0 / 12.0) * s_i - 1e-12
            assert lhs >= (4.0 / 3.0) * np.linalg.norm(x1, "fro") ** 2 - 1e-12
            assert lhs >= np.linalg.norm(x3, "fro") ** 2 - 1e-12


def test_live_polchinski_bbd_su2_cut_locus_shock() -> None:
    """Verify SU(2) heat-kernel antipodal Burgers shock V_t''(pi) ~ -beta^2/3 at beta=25 via log-space Dirichlet integral."""
    beta = 25.0
    t = math.pi / (4.0 * beta)
    u = np.linspace(1e-6, math.pi - 1e-6, 4000)
    # Exact leading image of Dirichlet heat-kernel at psi = pi: weight w(u) = u * sin(u) * exp(-u^2/(4t) - beta*(1+cos u))
    log_w = np.log(u * np.sin(u)) - (u ** 2) / (4.0 * t) - beta * (1.0 + np.cos(u))
    log_w -= np.max(log_w)
    w = np.exp(log_w)
    u2_mean = float(np.trapezoid((u ** 2) * w, u) / np.trapezoid(w, u))
    v2_pi = 1.0 / (2.0 * t) - u2_mean / (12.0 * t * t)
    # C3-C exact value at beta=25 is ~ -196.72 (approaching -beta^2/3 = -208.33)
    assert -215.0 < v2_pi < -175.0
