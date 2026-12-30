#!/usr/bin/env python3
"""Theorem 1: Exact Yangian highest-weight (YHW) action of S_{-q}^+ and A_{L-1}^+,
monic-Jack norm ratio matching JLM (2026) Eq. (1), and exact polarized
emptyset -> (1) trace identity for the Haldane-Shastry chain.
"""
import json
import math
import os
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

import flint
import numpy as np
import sympy as sp

flint.ctx.dps = 100
ROOT = Path(__file__).resolve().parent.parent


def all_motifs(L):
    res = []
    def bt(pos, cur):
        res.append(tuple(cur))
        for j in range(pos, L):
            bt(j + 2, cur + [j])
    bt(1, [])
    return res


def motif_E_rel(L, mu):
    q = 2.0 * math.pi / L
    return sum((q * q / 4.0) * j * (L - j) for j in mu)


def motif_norm_jlm(L, mu):
    """Exact monic-Jack / JLM (2026) Eq. (1) squared norm <0|0>_mu."""
    res = Fraction(L ** len(mu))
    for i in range(len(mu)):
        for j in range(i + 1, len(mu)):
            # mu[i] < mu[j]: (mu[i] - mu[j] - 1)/(mu[i] - mu[j] + 1) > 1
            res *= Fraction(mu[i] - mu[j] - 1, mu[i] - mu[j] + 1)
    return res


def symbolic_jack_stability_checks():
    """SymPy proof checks for M=2 and M=3 YHW Jack polynomials and [w^1] extraction."""
    z1, z2, z3, w = sp.symbols("z1 z2 z3 w")
    checks = {}

    # M=2: monic P_{(d,0)}^{(1/2)}(z1, w) = sum_{k=0}^d ((k+1)(d-k+1)/(d+1)) z1^{d-k} w^k
    # Check [w^1] of (z1 - w)^2 * (z1 * w) * P_{(d,0)}^{(1/2)}(z1, w) == z1^{d+3}!
    m2_errs = []
    for d in range(0, 7):
        P_d = sum(sp.Rational((k + 1) * (d - k + 1), d + 1) * z1**(d - k) * w**k for k in range(d + 1))
        psi_nu = sp.expand((z1 - w)**2 * z1 * w * P_d)
        w1_coeff = sp.Poly(psi_nu, w).coeff_monomial(w)
        # Expected psi_mu(z1) = z1^{d+3} (since mu = (d+3,))
        diff = sp.simplify(w1_coeff - z1**(d + 3))
        m2_errs.append(int(diff != 0))
    checks["M2_w1_extraction_d0_to_6_zero_errors"] = sum(m2_errs) == 0

    # Check M=2 shifted-motif stability: nu=(1, m2) with m2 = d+3 => w-degree in [1, m2]
    deg_ok = True
    for d in range(0, 7):
        P_d = sum(sp.Rational((k + 1) * (d - k + 1), d + 1) * z1**(d - k) * w**k for k in range(d + 1))
        psi_nu = sp.expand((z1 - w)**2 * z1 * w * P_d)
        pw = sp.Poly(psi_nu, w)
        if min(m[0] for m in pw.monoms()) != 1 or max(m[0] for m in pw.monoms()) != d + 3:
            deg_ok = False
    checks["M2_w_degree_bounds_exact"] = deg_ok

    # Check M=3 singlet (1, 3, 5) -> (3, 5): psi_{(1,3,5)}(z1,z2,w)
    psi_135 = sp.expand((z1 - z2)**2 * (z1 - w)**2 * (z2 - w)**2 * z1 * z2 * w)
    w1_135 = sp.Poly(psi_135, w).coeff_monomial(w)
    psi_35 = sp.expand((z1 - z2)**2 * (z1 * z2)**3)
    checks["M3_135_to_35_exact"] = sp.simplify(w1_135 - psi_35) == 0

    # Check M=3 (1, 3, 6) -> (3, 6): lambda(1,3,6) = (2, 1, 1), tilde_lambda = (1, 0, 0),
    # monic P_{(1,0,0)}^{(1/2)}(z1, z2, w) = z1 + z2 + w!
    psi_136 = sp.expand((z1 - z2)**2 * (z1 - w)**2 * (z2 - w)**2 * z1 * z2 * w * (z1 + z2 + w))
    w1_136 = sp.Poly(psi_136, w).coeff_monomial(w)
    # lambda(3,6) = (4, 3) => (z1*z2)^3 * (z1 + z2)
    psi_36 = sp.expand((z1 - z2)**2 * (z1 * z2)**3 * (z1 + z2))
    checks["M3_136_to_36_exact"] = sp.simplify(w1_136 - psi_36) == 0

    # Check M=3 (1, 4, 6) -> (4, 6): lambda(1,4,6) = (2, 2, 1), tilde_lambda = (1, 1, 0),
    # monic P_{(1,1,0)}^{(1/2)}(z1, z2, w) = e_2(z1, z2, w) = z1*z2 + z1*w + z2*w!
    psi_146 = sp.expand((z1 - z2)**2 * (z1 - w)**2 * (z2 - w)**2 * z1 * z2 * w * (z1 * z2 + z1 * w + z2 * w))
    w1_146 = sp.Poly(psi_146, w).coeff_monomial(w)
    psi_46 = sp.expand((z1 - z2)**2 * (z1 * z2)**4)
    checks["M3_146_to_46_exact"] = sp.simplify(w1_146 - psi_46) == 0

    # Verify M=3 (2, 4, 6) has zero [w^1] term (nu_1 = 2 > 1)
    psi_246 = sp.expand((z1 - z2)**2 * (z1 - w)**2 * (z2 - w)**2 * (z1 * z2 * w)**2)
    w1_246 = sp.Poly(psi_246, w).coeff_monomial(w)
    checks["M3_246_annihilated_exact"] = sp.simplify(w1_246) == 0

    # Verify JLM (2026) Eq. (1) norm ratio: <0|0>_{(1) U mu} / <0|0>_mu = L * prod_{j in mu} j/(j-2)
    # Wait: L^2 * <0|0>_mu / <0|0>_{(1) U mu} = L * prod_{j in mu} (j-2)/j
    j = sp.Symbol("j", positive=True)
    ratio_sym = sp.simplify((1 - j - 1) / (1 - j + 1))
    checks["jlm_single_factor_is_j_over_j_minus_2"] = sp.simplify(ratio_sym - j / (j - 2)) == 0

    # Exact polarized empty -> (1) trace identity for L = 3..10:
    # (1/(L-1)) * sum_{m=-L/2}^{L/2} exp(2*t*m) * (L^2/4 - m^2) == (2 cosh t)^{L-2} * f_{L-3}(-1/(4 cosh^2 t))
    t = sp.Symbol("t")
    v_sub = sp.Integer(1) / (4 * sp.cosh(t)**2)
    empty_ok = True
    for L in range(3, 11):
        lhs = sp.Rational(1, L - 1) * sum(
            sp.exp(2 * t * (sp.Rational(L, 2) - k)) * (sp.Rational(L * L, 4) - (sp.Rational(L, 2) - k)**2)
            for k in range(L + 1)
        )
        # f_{L-3}(-v)
        N = L - 3
        a, b = sp.Integer(1), sp.Integer(1)
        for r in range(1, N + 1):
            a, b = b, sp.expand(b - v_sub * sp.Rational(r * (r + 3), (r + 1) * (r + 2)) * a)
        rhs = (2 * sp.cosh(t))**(L - 2) * b
        if sp.simplify(lhs.rewrite(sp.exp) - rhs.rewrite(sp.exp)) != 0:
            empty_ok = False
    checks["empty_to_1_polarized_trace_L3_to_10"] = empty_ok

    # Also verify differential operator form: (1/(L-1)) * (L^2/4 - (1/4) d^2/dt^2) [sinh((L+1)t)/sinh(t)]
    diff_ok = True
    for L in range(3, 11):
        chi = sum(sp.exp(2 * t * (sp.Rational(L, 2) - k)) for k in range(L + 1))
        lhs_d = sp.Rational(1, L - 1) * (sp.Rational(L * L, 4) * chi - sp.Rational(1, 4) * sp.diff(chi, t, 2))
        chi_c = sp.sinh((L + 1) * t) / sp.sinh(t)
        lhs_c = sp.Rational(1, L - 1) * (sp.Rational(L * L, 4) * chi_c - sp.Rational(1, 4) * sp.diff(chi_c, t, 2))
        if sp.simplify(lhs_d.rewrite(sp.exp) - lhs_c.rewrite(sp.exp)) != 0:
            diff_ok = False
    checks["empty_to_1_differential_form_L3_to_10"] = diff_ok
    return checks


def exact_ed_verify_yhw(L):
    """Exact diagonalization verification of Theorem 1 for ALL motifs nu in M_L."""
    q = 2.0 * math.pi / L
    z = np.exp(1j * q * np.arange(L))
    dim = 1 << L

    def op_site(mat, i):
        r = np.array([[1.0 + 0j]])
        I2 = np.eye(2, dtype=complex)
        for k in range(L):
            r = np.kron(r, mat if k == i else I2)
        return r

    sx = np.array([[0, 1], [1, 0]], dtype=complex) / 2.0
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex) / 2.0
    sz = np.array([[1, 0], [0, -1]], dtype=complex) / 2.0
    Sx = [op_site(sx, i) for i in range(L)]
    Sy = [op_site(sy, i) for i in range(L)]
    Sz = [op_site(sz, i) for i in range(L)]
    Sp = [Sx[i] + 1j * Sy[i] for i in range(L)]

    H = np.zeros((dim, dim), dtype=complex)
    for i in range(L):
        for j in range(i + 1, L):
            hij = (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
            H += hij * (Sx[i] @ Sx[j] + Sy[i] @ Sy[j] + Sz[i] @ Sz[j])
    E_fm = 0.25 * sum((math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
                      for i in range(L) for j in range(i + 1, L))
    H_rel = E_fm * np.eye(dim) - H

    # Shift operator T: site i -> (i+1) mod L (note np.kron puts site 0 at MSB bit L-1,
    # so shifting sites i -> i+1 shifts bits right by 1 cyclically)
    T = np.zeros((dim, dim), dtype=complex)
    for s in range(dim):
        T[(s >> 1) | ((s & 1) << (L - 1)), s] = 1.0
    Szt_d = np.diag(sum(Sz)).real
    # S_{-q}^+ = sum_x z_x^{-1} S_x^+ (check both signs explicitly!)
    S_mq_p = sum((z[i]**(-1)) * Sp[i] for i in range(L))
    S_pq_p = sum(z[i] * Sp[i] for i in range(L))

    evH, ecH = np.linalg.eigh(H_rel)
    motifs = all_motifs(L)
    yhw = {}
    for mu in motifs:
        M = len(mu)
        E_mu = motif_E_rel(L, mu)
        P_mu = sum(mu) % L
        vecs = ecH[:, np.abs(evH - E_mu) < 1e-8]
        # Restrict to H_M (S^z = L/2 - M)
        m_mask = np.abs(Szt_d - (L / 2.0 - M)) < 1e-8
        _, svals, Vt = np.linalg.svd(vecs[m_mask, :], full_matrices=False)
        keep = svals > 1e-8
        vM = vecs @ Vt[keep, :].conj().T
        s_eig, s_vec = np.linalg.eig(vM.conj().T @ T @ vM)
        # Note T |rep, k> = e^{-iq P_mu} |rep, k> for psi = prod z_a^{mu_a}
        m2 = np.abs(s_eig - np.exp(-1j * q * P_mu)) < 1e-6
        if not np.any(m2):
            m2 = np.abs(s_eig - np.exp(1j * q * P_mu)) < 1e-6
        v = vM @ s_vec[:, m2]
        assert v.shape[1] == 1, f"L={L} mu={mu}: expected unique YHW, got {v.shape[1]}"
        yhw[mu] = v[:, 0] / np.linalg.norm(v[:, 0])

    # Determine which convention (S_{-q}^+ vs S_{+q}^+) matches T |z_a> = e^{-iq} |z_a>
    # Check on nu = (1,) -> ()
    n_mq = float(np.linalg.norm(S_mq_p @ yhw[(1,)])**2)
    n_pq = float(np.linalg.norm(S_pq_p @ yhw[(1,)])**2)
    if abs(n_mq - L) < 1e-9:
        S_op = S_mq_p
        op_name = "S_{-q}^+"
        use_ann = 1
    else:
        S_op = S_pq_p
        op_name = "S_{+q}^+"
        use_ann = 1

    assert op_name == "S_{-q}^+", f"Expected S_{{-q}}^+ to remove 1 under T S_i T^-1 = S_{{i+1}}, got {op_name}"
    max_ov_err_1 = 0.0
    max_leak_1 = 0.0
    max_ann_1 = 0.0
    max_ov_err_Lm1 = 0.0
    max_leak_Lm1 = 0.0
    max_ann_Lm1 = 0.0
    n_active_1 = 0
    n_ann_1 = 0
    for nu in motifs:
        w = S_op @ yhw[nu]
        n2 = float(np.vdot(w, w).real)
        if use_ann in nu:
            mu = tuple(x for x in nu if x != 1)
            ov = float(abs(np.vdot(yhw[mu], w))**2)
            pred = float(L * math.prod((j - 2) / j for j in mu)) if mu else float(L)
            max_ov_err_1 = max(max_ov_err_1, abs(ov - pred))
            max_leak_1 = max(max_leak_1, abs(n2 - ov))
            n_active_1 += 1
        else:
            max_ann_1 = max(max_ann_1, n2)
            n_ann_1 += 1

        # Mirror partner removes L-1 using the opposite Fourier sign!
        S_opp = S_pq_p if S_op is S_mq_p else S_mq_p
        w2 = S_opp @ yhw[nu]
        n2b = float(np.vdot(w2, w2).real)
        if (L - 1) in nu:
            mu2 = tuple(x for x in nu if x != L - 1)
            ov2 = float(abs(np.vdot(yhw[mu2], w2))**2)
            pred2 = float(L * math.prod((L - j - 2) / (L - j) for j in mu2)) if mu2 else float(L)
            max_ov_err_Lm1 = max(max_ov_err_Lm1, abs(ov2 - pred2))
            max_leak_Lm1 = max(max_leak_Lm1, abs(n2b - ov2))
        else:
            max_ann_Lm1 = max(max_ann_Lm1, n2b)

    return {
        "L": L,
        "num_motifs": len(motifs),
        "op_removing_1": op_name,
        "active_1_count": n_active_1,
        "annihilated_1_count": n_ann_1,
        "max_ov_err_1": max_ov_err_1,
        "max_leak_1": max_leak_1,
        "max_ann_1": max_ann_1,
        "max_ov_err_Lm1": max_ov_err_Lm1,
        "max_leak_Lm1": max_leak_Lm1,
        "max_ann_Lm1": max_ann_Lm1,
    }


def arb_cert_empty_to_1():
    """80-dps python-flint Arb certification of the empty -> (1) trace identity."""
    max_err = 0.0
    samples = []
    for L in [4, 6, 10, 20]:
        for t_str in ["0.0", "0.3", "0.7", "1.2"]:
            t = flint.arb(t_str)
            ch = t.cosh()
            v = flint.arb(1) / (4 * ch * ch)
            # LHS: (1/(L-1)) * sum_{k=0}^L exp(2*t*(L/2-k)) * (L^2/4 - (L/2-k)^2)
            lhs = flint.arb(0)
            for k in range(L + 1):
                m = flint.arb(L) / 2 - k
                lhs += (2 * t * m).exp() * (flint.arb(L * L) / 4 - m * m)
            lhs /= flint.arb(L - 1)
            # RHS: (2 cosh t)^{L-2} * f_{L-3}(-v)
            a, b = flint.arb(1), flint.arb(1)
            for r in range(1, L - 2):
                a, b = b, b - v * flint.arb(r * (r + 3)) / flint.arb((r + 1) * (r + 2)) * a
            rhs = (2 * ch)**(L - 2) * b
            err_u = float(abs(lhs - rhs).upper())
            if err_u > max_err:
                max_err = err_u
            if t_str == "0.7":
                samples.append({"L": L, "t": t_str, "abs_err_upper": f"{err_u:.3e}"})
    return {"dps": 100, "max_abs_err_upper": f"{max_err:.3e}", "samples": samples}


def exact_ed_verify_lax_mode(L):
    """Explicitly construct Lax matrix L and verify A_{L-1}^+ |0>_nu = S_{-q}^+ |0>_nu
    and A_m^+ |0>_nu = 0 for all m < L - 1 across ALL motifs nu in M_L."""
    q = 2.0 * math.pi / L
    z = np.exp(1j * q * np.arange(L))
    km = q * ((L - 1) / 2.0 - np.arange(L))
    Vinv = np.linalg.inv(np.vander(km, N=L, increasing=True).T)
    dim = 1 << L

    def op_site(mat, i):
        r = np.array([[1.0 + 0j]])
        I2 = np.eye(2, dtype=complex)
        for k in range(L):
            r = np.kron(r, mat if k == i else I2)
        return r

    sx = np.array([[0, 1], [1, 0]], dtype=complex) / 2.0
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex) / 2.0
    sz = np.array([[1, 0], [0, -1]], dtype=complex) / 2.0
    Sx = [op_site(sx, i) for i in range(L)]
    Sy = [op_site(sy, i) for i in range(L)]
    Sz = [op_site(sz, i) for i in range(L)]
    Sp = [Sx[i] + 1j * Sy[i] for i in range(L)]
    P = {}
    H = np.zeros((dim, dim), dtype=complex)
    for i in range(L):
        for j in range(i + 1, L):
            sij = Sx[i] @ Sx[j] + Sy[i] @ Sy[j] + Sz[i] @ Sz[j]
            H += (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2) * sij
            P[(i, j)] = P[(j, i)] = 0.5 * np.eye(dim) + 2.0 * sij
    E_fm = 0.25 * sum((math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
                      for i in range(L) for j in range(i + 1, L))
    H_rel = E_fm * np.eye(dim) - H
    T = np.zeros((dim, dim), dtype=complex)
    for s in range(dim):
        T[(s >> 1) | ((s & 1) << (L - 1)), s] = 1.0
    Szt_d = np.diag(sum(Sz)).real
    S_mq_p = sum((z[i]**(-1)) * Sp[i] for i in range(L))

    Lmat = np.zeros((L * dim, L * dim), dtype=complex)
    Zinv = np.zeros((L * dim, L * dim), dtype=complex)
    Sp_blk = np.zeros((L * dim, L * dim), dtype=complex)
    u = np.kron(np.ones((L, 1)), np.eye(dim, dtype=complex))
    for i in range(L):
        Zinv[i * dim:(i + 1) * dim, i * dim:(i + 1) * dim] = (z[i]**(-1)) * np.eye(dim)
        Sp_blk[i * dim:(i + 1) * dim, i * dim:(i + 1) * dim] = Sp[i]
        for j in range(L):
            if i != j:
                Lmat[i * dim:(i + 1) * dim, j * dim:(j + 1) * dim] = q * (z[i] / (z[i] - z[j])) * P[(i, j)]
    On_p = [u.conj().T @ (Sp_blk @ Zinv @ np.linalg.matrix_power(Lmat, n)) @ u for n in range(L)]
    Ap = [sum(Vinv[m, n] * On_p[n] for n in range(L)) for m in range(L)]

    evH, ecH = np.linalg.eigh(H_rel)
    max_A_Lm1_err = 0.0
    max_A_other_err = 0.0
    for nu in all_motifs(L):
        M = len(nu)
        E_nu = motif_E_rel(L, nu)
        P_nu = sum(nu) % L
        vecs = ecH[:, np.abs(evH - E_nu) < 1e-8]
        mm = np.abs(Szt_d - (L / 2.0 - M)) < 1e-8
        _, svals, Vt = np.linalg.svd(vecs[mm, :], full_matrices=False)
        vM = vecs @ Vt[svals > 1e-8, :].conj().T
        s_eig, s_vec = np.linalg.eig(vM.conj().T @ T @ vM)
        m2 = np.abs(s_eig - np.exp(-1j * q * P_nu)) < 1e-6
        assert np.sum(m2) == 1
        yhw = (vM @ s_vec[:, m2])[:, 0]
        yhw /= np.linalg.norm(yhw)
        smq = S_mq_p @ yhw
        max_A_Lm1_err = max(max_A_Lm1_err, float(np.linalg.norm(Ap[L - 1] @ yhw - smq)))
        for m in range(L - 1):
            max_A_other_err = max(max_A_other_err, float(np.linalg.norm(Ap[m] @ yhw)))
    # Confirm energy-shift sign: A_{L-1}^+ has omega_{L-1} = -q k_{L-1}/2 = +epsilon(1) > 0
    target_idx = L - 1
    assert abs(-q * km[target_idx] / 2.0 - (q * q / 4.0) * (L - 1)) < 1e-12
    assert max_A_Lm1_err < 1e-11 and max_A_other_err < 1e-11
    return {
        "L": L,
        "lax_mode_index": target_idx,
        "max_A_Lm1_err": max_A_Lm1_err,
        "max_A_other_err": max_A_other_err,
    }


def main():
    sym_checks = symbolic_jack_stability_checks()
    assert all(sym_checks.values()), f"SymPy check failed: {sym_checks}"

    ed_results = [exact_ed_verify_yhw(L) for L in [3, 4, 5, 6, 7]]
    for row in ed_results:
        assert row["max_ov_err_1"] < 1e-11, row
        assert row["max_leak_1"] < 1e-11, row
        assert row["max_ann_1"] < 1e-11, row
        assert row["max_ov_err_Lm1"] < 1e-11, row
        assert row["max_leak_Lm1"] < 1e-11, row
        assert row["max_ann_Lm1"] < 1e-11, row

    lax_mode_checks = [exact_ed_verify_lax_mode(L) for L in [3, 4, 5]]

    arb_cert = arb_cert_empty_to_1()
    assert float(flint.arb(arb_cert["max_abs_err_upper"]).upper()) < 1e-70

    # Check exact monic-Jack norm for M=2,3 explicit examples
    jlm_norm_checks = []
    for L, mu in [(6, (1, 3)), (6, (1, 4)), (6, (1, 5)), (6, (3, 5)), (6, (1, 3, 5)), (8, (1, 3, 5, 7))]:
        q = 2.0 * math.pi / L
        z = np.exp(1j * q * np.arange(L))
        M = len(mu)
        n_jlm = motif_norm_jlm(L, mu)
        if mu == tuple(2 * a + 1 for a in range(M)):
            # pure Jastrow!
            sts = list(combinations(range(L), M))
            psi = np.array([
                np.prod([(z[a] - z[b])**2 for a, b in combinations(st, 2)]) * np.prod([z[a] for a in st])
                for st in sts
            ])
            n_num = float(np.vdot(psi, psi).real)
            err = abs(n_num - float(n_jlm)) / float(n_jlm)
            assert err < 1e-12, (L, mu, n_num, n_jlm)
            jlm_norm_checks.append({"L": L, "mu": list(mu), "exact_norm": str(n_jlm), "rel_err": err})
        elif M == 2:
            m1, m2 = mu
            d = m2 - m1 - 2
            sts = list(combinations(range(L), 2))
            psi = np.array([
                ((z[i] - z[j])**2) * ((z[i] * z[j])**m1) *
                sum(((k + 1) * (d - k + 1) / (d + 1)) * (z[i]**(d - k)) * (z[j]**k) for k in range(d + 1))
                for i, j in sts
            ])
            n_num = float(np.vdot(psi, psi).real)
            err = abs(n_num - float(n_jlm)) / float(n_jlm)
            assert err < 1e-12, (L, mu, n_num, n_jlm)
            jlm_norm_checks.append({"L": L, "mu": list(mu), "exact_norm": str(n_jlm), "rel_err": err})

    out = {
        "theorem": "T1_YHW_action_and_empty_trace",
        "symbolic_checks": sym_checks,
        "ed_yhw_checks": ed_results,
        "lax_mode_A_Lm1_checks": lax_mode_checks,
        "jlm_norm_checks": jlm_norm_checks,
        "arb_empty_to_1_cert": arb_cert,
    }
    out_path = ROOT / "data" / "results_t1.json"
    out_path.write_text(json.dumps(out, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    print(f"T1 PASS: wrote {out_path.name}; max_ov_err_1={max(r['max_ov_err_1'] for r in ed_results):.2e}, "
          f"max_A_Lm1_err={max(r['max_A_Lm1_err'] for r in lax_mode_checks):.2e}, arb={arb_cert['max_abs_err_upper']}")


if __name__ == "__main__":
    main()
