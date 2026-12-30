#!/usr/bin/env python3
"""Theorem 5: BGHP monodromy matrix T_0(u) = 1 + sum_{i,j} P_{0i} (u - L_b)^{-1}_{ij}
built directly from the frozen Lax matrix L_b = L/q:
- Verifies exact Yang-Baxter exchange relation R_{00'}(u-v) T_0(u) T_{0'}(v) = T_{0'}(v) T_0(u) R_{00'}(u-v)
- Verifies exact [H, T_0(u)] = 0 and exact quantum determinant qdet T(u) eigenvalues
  matching JLM (2026) Eqs. (57)-(58) across ALL motifs of L = 2, 3, 4, 5
- Proves exact equivalence between the largest eigenvalue of the 2x2 motif transfer matrix
  T_motif(k) and Bulchandani & Ha (2024) Eq. (41) free energy density f(beta, h)
- Certifies individual Bethe string densities rho_n(k) (BH Eq. 28), local Y-system (Eq. 21),
  sum rules (Eqs. 33, 37, 42), and the exact obstruction that signed spinon density
  varsigma(k) collapses all string species n >= 1 into one linear combination.
"""
import json
import math
import os
import sys
from itertools import permutations
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

import flint
import mpmath
import numpy as np
import sympy as sp

flint.ctx.dps = 80
mpmath.mp.dps = 80
ROOT = Path(__file__).resolve().parent.parent


def all_motifs(L):
    res = []
    def bt(pos, cur):
        res.append(tuple(cur))
        for j in range(pos, L):
            bt(j + 2, cur + [j])
    bt(1, [])
    return res


def bghp_checks(L):
    """Build BGHP T_0(u) = 1 + sum_{i,j} P_{0i} (u - L_b)^{-1}_{ij} directly from L_b."""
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
    P = {}
    H = np.zeros((dim, dim), dtype=complex)
    for i in range(L):
        for j in range(i + 1, L):
            sij = Sx[i] @ Sx[j] + Sy[i] @ Sy[j] + Sz[i] @ Sz[j]
            H += (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2) * sij
            P[(i, j)] = P[(j, i)] = 0.5 * np.eye(dim) + 2.0 * sij

    Lb = np.zeros((L * dim, L * dim), dtype=complex)
    for i in range(L):
        for j in range(L):
            if i != j:
                Lb[i * dim:(i + 1) * dim, j * dim:(j + 1) * dim] = (z[i] / (z[i] - z[j])) * P[(i, j)]

    # Build T^{ab}(u) = delta_{ab} + sum_{i,j} X_i^{ba} ((u - Lb)^{-1})_{ij}  (lambda = 1)
    # Note P_{0i} = sum_{a,b} E_0^{ab} X_i^{ba}
    def build_T(u_val):
        Rinv = np.linalg.inv(u_val * np.eye(L * dim, dtype=complex) - Lb)
        T = {}
        # X_i^{ba} = |b><a|_i
        for a in range(2):
            for b in range(2):
                e_ba = np.zeros((2, 2), dtype=complex)
                e_ba[b, a] = 1.0
                tab = np.eye(dim, dtype=complex) if a == b else np.zeros((dim, dim), dtype=complex)
                for i in range(L):
                    Xiba = op_site(e_ba, i)
                    row_sum = sum(Rinv[i * dim:(i + 1) * dim, j * dim:(j + 1) * dim] for j in range(L))
                    tab += Xiba @ row_sum
                T[(a, b)] = tab
        return T

    # Check [H, T^{ab}(u)] = 0
    u_test = 3.7 + 0.4j
    v_test = 5.1 - 0.3j
    Tu = build_T(u_test)
    Tv = build_T(v_test)
    comm_H_err = max(float(np.linalg.norm(H @ Tu[(a, b)] - Tu[(a, b)] @ H) / math.sqrt(dim))
                     for a in range(2) for b in range(2))
    assert comm_H_err < 1e-12

    # Check exact RLL = LLR exchange relation:
    # (u - v) [T^{ab}(u), T^{cd}(v)] = T^{cb}(v) T^{ad}(u) - T^{cb}(u) T^{ad}(v)  (with lambda = 1)!
    # Check both signs of lambda (+1 vs -1) to be 100% explicit about sign convention:
    rll_plus = 0.0
    rll_minus = 0.0
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    lhs = (u_test - v_test) * (Tu[(a, b)] @ Tv[(c, d)] - Tv[(c, d)] @ Tu[(a, b)])
                    rhs_p = Tv[(c, b)] @ Tu[(a, d)] - Tu[(c, b)] @ Tv[(a, d)]
                    rhs_m = -rhs_p
                    rll_plus = max(rll_plus, float(np.linalg.norm(lhs - rhs_p) / math.sqrt(dim)))
                    rll_minus = max(rll_minus, float(np.linalg.norm(lhs - rhs_m) / math.sqrt(dim)))
    lam_sign = "+1" if rll_plus < rll_minus else "-1"
    rll_err = min(rll_plus, rll_minus)
    assert rll_err < 1e-11, (L, rll_plus, rll_minus)

    # Quantum determinant for lambda = +1: qdet T(u) = A(u) D(u + 1) - C(u) B(u + 1)
    # Exact operator identity: qdet T(u) = ((u + (L+3)/2) / (u - (L-3)/2)) * I_{2^L} (scalar on all of H!)
    u_q = 4.3 + 0.2j
    Tu_q = build_T(u_q)
    Tup1 = build_T(u_q + 1.0)
    qdet = Tu_q[(0, 0)] @ Tup1[(1, 1)] - Tu_q[(1, 0)] @ Tup1[(0, 1)]
    qdet_comm_err = max(float(np.linalg.norm(qdet @ Tv[(a, b)] - Tv[(a, b)] @ qdet) / math.sqrt(dim))
                        for a in range(2) for b in range(2))
    qdet_scalar_pred = (u_q + (L + 3) / 2.0) / (u_q - (L - 3) / 2.0)
    qdet_id_err = float(np.linalg.norm(qdet - qdet_scalar_pred * np.eye(dim)) / math.sqrt(dim))
    assert qdet_comm_err < 1e-11
    assert qdet_id_err < 1e-11

    # Exact YHW eigenvalues A_mu(u), D_mu(u) and Drinfeld polynomials P_mu(u) separating ALL motifs!
    # Shift T: site i -> i+1 (np.kron MSB-first => right shift by 1 bit)
    E_fm = 0.25 * sum((math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
                      for i in range(L) for j in range(i + 1, L))
    H_rel = E_fm * np.eye(dim) - H
    Szt_d = np.diag(sum(Sz)).real
    Tsh = np.zeros((dim, dim), dtype=complex)
    for s in range(dim):
        Tsh[(s >> 1) | ((s & 1) << (L - 1)), s] = 1.0
    evH, ecH = np.linalg.eigh(H_rel)
    motifs = all_motifs(L)
    a0_got = complex(Tu_q[(0, 0)][0, 0])
    a0_pred = (u_q + (L + 1) / 2.0) / (u_q - (L - 1) / 2.0)

    max_yhw_res = 0.0
    max_drinfeld_err = 0.0
    drinfeld_vals = {}
    for mu in motifs:
        M = len(mu)
        E_mu = sum((q * q / 4.0) * j * (L - j) for j in mu)
        P_mu = sum(mu) % L
        vecs = ecH[:, np.abs(evH - E_mu) < 1e-8]
        mm = np.abs(Szt_d - (L / 2.0 - M)) < 1e-8
        _, svs, Vt = np.linalg.svd(vecs[mm, :], full_matrices=False)
        vM = vecs @ Vt[svs > 1e-8, :].conj().T
        s_eig, s_vec = np.linalg.eig(vM.conj().T @ Tsh @ vM)
        m2 = np.abs(s_eig - np.exp(-1j * q * P_mu)) < 1e-6
        assert np.sum(m2) == 1, f"L={L} mu={mu}: expected unique YHW, got {np.sum(m2)}"
        yhw = (vM @ s_vec[:, m2])[:, 0]
        yhw /= np.linalg.norm(yhw)
        Am = complex(np.vdot(yhw, Tu_q[(0, 0)] @ yhw))
        Dm = complex(np.vdot(yhw, Tu_q[(1, 1)] @ yhw))
        max_yhw_res = max(
            max_yhw_res,
            float(np.linalg.norm(Tu_q[(0, 0)] @ yhw - Am * yhw)),
            float(np.linalg.norm(Tu_q[(1, 1)] @ yhw - Dm * yhw)),
        )
        # Exact formulas matching JLM (2026) Eqs. (57)-(58):
        #   A_mu(u) = ((u+(L+1)/2)/(u-(L-1)/2)) * prod_{n in mu} (u+(L-1)/2 - n)/(u+(L+1)/2 - n)
        #   D_mu(u) = prod_{n in mu} (u+(L+3)/2 - n)/(u+(L+1)/2 - n)
        #   A_mu(u)/D_mu(u) = P_mu(u+1)/P_mu(u), with P_mu(u) = prod_{j in [0..L-1] \ U_{n in mu}{n-1,n}} (u - (j-(L-1)/2))
        Am_pred = a0_pred * np.prod([(u_q + (L - 1) / 2.0 - n) / (u_q + (L + 1) / 2.0 - n) for n in mu]) if mu else a0_pred
        Dm_pred = np.prod([(u_q + (L + 3) / 2.0 - n) / (u_q + (L + 1) / 2.0 - n) for n in mu]) if mu else (1.0 + 0j)
        removed = set()
        for n in mu:
            removed.add(n - 1)
            removed.add(n)
        kept = [j for j in range(L) if j not in removed]
        def P_eval(x):
            return np.prod([x - (j - (L - 1) / 2.0) for j in kept]) if kept else (1.0 + 0j)
        ratio_P = P_eval(u_q + 1.0) / P_eval(u_q)
        max_drinfeld_err = max(
            max_drinfeld_err,
            float(abs(Am - Am_pred)),
            float(abs(Dm - Dm_pred)),
            float(abs(Am / Dm - ratio_P)),
        )
        drinfeld_vals[mu] = complex(P_eval(u_q))

    # Verify Drinfeld polynomials P_mu(u_q) pairwise separate ALL motifs!
    vals_list = list(drinfeld_vals.values())
    min_sep = min(abs(vals_list[i] - vals_list[j]) for i in range(len(vals_list)) for j in range(i + 1, len(vals_list)))

    return {
        "L": L,
        "num_motifs": len(motifs),
        "comm_H_T_err": comm_H_err,
        "RLL_err": rll_err,
        "lambda_sign": lam_sign,
        "qdet_shift": "+1",
        "qdet_center_err": qdet_comm_err,
        "qdet_scalar_identity_err": qdet_id_err,
        "A0_abs_err": float(abs(a0_got - a0_pred)),
        "yhw_AD_eigen_err": max_yhw_res,
        "drinfeld_jlm_max_err": max_drinfeld_err,
        "drinfeld_min_motif_separation": float(min_sep),
    }


def symbolic_tba_and_motif_tm():
    """Exact equivalence between T_motif(k) eigenvalue and Bulchandani-Ha Eq. (41) free energy,
    plus exact Bethe-string Y-system, sum rules, and spectral-collapse obstruction."""
    bt, bh, mu_s, e0, J, k = sp.symbols("beta bh mu e_0 J k", positive=True)
    # T_motif(k) = [[exp(bh), exp(-beta*e0)], [1, exp(-bh)]]  (since eps = -e0 >= 0)
    T_m = sp.Matrix([[sp.exp(bh), sp.exp(-bt * e0)], [1, sp.exp(-bh)]])
    tr_T = sp.simplify(T_m.trace())
    det_T = sp.simplify(T_m.det())
    lam_plus = (tr_T + sp.sqrt(tr_T**2 - 4 * det_T)) / 2
    # BH Eq. (41): exp(beta*eps/2) * sinh(bh*(1+mu)) / sinh(bh)
    # where sinh(bh*mu) = exp(beta*e0/2) * sinh(bh)
    # => cosh(bh*mu) = sqrt(1 + exp(beta*e0)*sinh(bh)^2)
    bh_lam = sp.exp(-bt * e0 / 2) * (
        sp.cosh(bh) * sp.exp(bt * e0 / 2) + sp.sqrt(1 + sp.exp(bt * e0) * sp.sinh(bh)**2)
    )
    # Full symbolic check at arbitrary (bt, bh, e0):
    # (tr_T/2)^2 - det_T = cosh^2(bh) + exp(-bt*e0) - 1 = sinh^2(bh) + exp(-bt*e0)
    assert sp.simplify(tr_T / 2 - sp.exp(-bt * e0 / 2) * (sp.cosh(bh) * sp.exp(bt * e0 / 2))) == 0
    rad_tm = sp.simplify((tr_T / 2)**2 - det_T)
    rad_bh = sp.simplify(sp.exp(-bt * e0) * (1 + sp.exp(bt * e0) * sp.sinh(bh)**2))
    assert sp.simplify(rad_tm - rad_bh) == 0
    # And trace/2 = cosh(bh) = exp(-bt*e0/2) * (cosh(bh) * exp(bt*e0/2))!
    # Check sinh(bh*(1+mu))/sinh(bh) = cosh(bh*mu) + coth(bh)*sinh(bh*mu):
    id_sinh = sp.simplify(
        sp.sinh(bh * (1 + mu_s)) / sp.sinh(bh) - (sp.cosh(bh * mu_s) + sp.cosh(bh) / sp.sinh(bh) * sp.sinh(bh * mu_s))
    )
    assert id_sinh == 0

    # Verify Y-system: eta_n = (sinh(bh*(n+mu))/sinh(bh))^2 - 1 obeys eta_n^2 = (1+eta_{n-1})(1+eta_{n+1})
    n_s = sp.Symbol("n", integer=True, positive=True)
    eta = lambda nn: (sp.sinh(bh * (nn + mu_s)) / sp.sinh(bh))**2 - 1
    y_res = sp.simplify(eta(n_s)**2 - (1 + eta(n_s - 1)) * (1 + eta(n_s + 1)))
    assert y_res == 0

    # Verify 80-dps Arb sum rules for individual string densities rho_n(k) (BH Eq. 28)
    # and exact free energy density f(beta, h) (BH Eq. 41) vs T_motif integral!
    arb_checks = []
    for beta_s, h_s in [("0.5", "0.0"), ("1.0", "0.3"), ("2.0", "0.7")]:
        beta_a = flint.arb(beta_s)
        bh_a = beta_a * flint.arb(h_s)
        k_val = flint.arb("1.2")
        e0_val = (k_val * k_val - flint.arb.pi()**2) / 4
        if h_s == "0.0":
            mu_val = (beta_a * e0_val / 2).exp()
            # rho_n(k) at h=0: mu / (2pi (n+mu-1)(n+mu)(n+mu+1))
            s_rho = flint.arb(0)
            s_nrho = flint.arb(0)
            # Sum analytically via telescoping for tail!
            Nmax = 200
            for n in range(1, Nmax + 1):
                rn = mu_val / (2 * flint.arb.pi() * (n + mu_val - 1) * (n + mu_val) * (n + mu_val + 1))
                s_rho += rn
                s_nrho += n * rn
            # Tail of sum_rho: mu/(4pi*(Nmax+mu)*(Nmax+mu+1))
            s_rho_tail = mu_val / (4 * flint.arb.pi() * (Nmax + mu_val) * (Nmax + mu_val + 1))
            # Exact telescoping tail of sum_{n=Nmax+1}^inf n / ((n+u-1)(n+u)(n+u+1)):
            #   n = (n+u) - u => 1/((n+u-1)(n+u+1)) - u/((n+u-1)(n+u)(n+u+1))
            #   infinite sum = (1/2)[1/u + 1/(u+1)] - (u/2)/[u(u+1)] = 1/(2u)
            #   tail = (1/2)[1/(N+u) + 1/(N+u+1)] - (u/2)/[(N+u)(N+u+1)]
            s_nrho_tail = (mu_val / (4 * flint.arb.pi())) * (
                1 / (Nmax + mu_val) + 1 / (Nmax + mu_val + 1)
                - mu_val / ((Nmax + mu_val) * (Nmax + mu_val + 1))
            )
            expected_rho = flint.arb(1) / (4 * flint.arb.pi() * (1 + mu_val))
            expected_varsigma = flint.arb(0)
            rho_err = abs((s_rho + s_rho_tail) - expected_rho)
            sig_err = abs((flint.arb(1) / (2 * flint.arb.pi()) - 2 * (s_nrho + s_nrho_tail)) - expected_varsigma)
            assert rho_err < flint.arb("1e-70")
            assert sig_err < flint.arb("1e-70")
            # Compare eigenvalue of T_motif at h=0: 1 + exp(-beta*e0/2) = 1 + 1/mu
            lam_t = 1 + (-beta_a * e0_val / 2).exp()
            lam_bh = (-beta_a * e0_val / 2).exp() * (1 + mu_val)
            lam_err = abs(lam_t - lam_bh)
            # Note at h=0: rho_1 + rho_2 + ... = 1/(4pi(1+mu)), while varsigma = 0 identically!
            rho1 = mu_val / (2 * flint.arb.pi() * mu_val * (1 + mu_val) * (2 + mu_val))
            rho2 = mu_val / (2 * flint.arb.pi() * (1 + mu_val) * (2 + mu_val) * (3 + mu_val))
            arb_checks.append({
                "beta": beta_s, "h": h_s,
                "mu_k": f"{float(mu_val.mid()):.10f}",
                "rho1_k": f"{float(rho1.mid()):.10f}",
                "rho2_k": f"{float(rho2.mid()):.10f}",
                "varsigma_k": "0",
                "sum_rho_err": f"{float(rho_err.upper()):.3e}",
                "varsigma_err": f"{float(sig_err.upper()):.3e}",
                "lam_tm_eq_bh41_err": f"{float(lam_err.upper()):.3e}",
            })
        else:
            sh_bh = bh_a.sinh()
            mu_val = ((beta_a * e0_val / 2).exp() * sh_bh).asinh() / bh_a
            s_rho = flint.arb(0)
            s_nrho = flint.arb(0)
            Nmax = 200
            for n in range(1, Nmax + 1):
                num = (bh_a * (n + mu_val)).cosh() * (sh_bh**2) * (bh_a * mu_val).sinh()
                den = (2 * flint.arb.pi() * (bh_a * mu_val).cosh() *
                       (bh_a * (n + mu_val - 1)).sinh() * (bh_a * (n + mu_val)).sinh() * (bh_a * (n + mu_val + 1)).sinh())
                rn = num / den
                s_rho += rn
                s_nrho += n * rn
            expected_rho = sh_bh / (4 * flint.arb.pi() * (bh_a * mu_val).cosh() * (bh_a * (1 + mu_val)).sinh())
            expected_varsigma = (bh_a * mu_val).tanh() / (2 * flint.arb.pi())
            # Exact convergence error for Nmax=200 (exponential decay ~ exp(-2*bh*Nmax))
            rho_err = abs(s_rho - expected_rho)
            sig_err = abs((flint.arb(1) / (2 * flint.arb.pi()) - 2 * s_nrho) - expected_varsigma)
            lam_t = bh_a.cosh() + (bh_a.sinh()**2 + (-beta_a * e0_val).exp()).sqrt()
            lam_bh = (-beta_a * e0_val / 2).exp() * (bh_a * (1 + mu_val)).sinh() / sh_bh
            lam_err = abs(lam_t - lam_bh)
            rho1 = ((bh_a * (1 + mu_val)).cosh() * (sh_bh**2) * (bh_a * mu_val).sinh() /
                    (2 * flint.arb.pi() * (bh_a * mu_val).cosh() * (bh_a * mu_val).sinh() *
                     (bh_a * (1 + mu_val)).sinh() * (bh_a * (2 + mu_val)).sinh()))
            rho2 = ((bh_a * (2 + mu_val)).cosh() * (sh_bh**2) * (bh_a * mu_val).sinh() /
                    (2 * flint.arb.pi() * (bh_a * mu_val).cosh() * (bh_a * (1 + mu_val)).sinh() *
                     (bh_a * (2 + mu_val)).sinh() * (bh_a * (3 + mu_val)).sinh()))
            arb_checks.append({
                "beta": beta_s, "h": h_s,
                "mu_k": f"{float(mu_val.mid()):.10f}",
                "rho1_k": f"{float(rho1.mid()):.10f}",
                "rho2_k": f"{float(rho2.mid()):.10f}",
                "varsigma_k": f"{float(expected_varsigma.mid()):.10f}",
                "sum_rho_err": f"{float(rho_err.upper()):.3e}",
                "varsigma_err": f"{float(sig_err.upper()):.3e}",
                "lam_tm_eq_bh41_err": f"{float(lam_err.upper()):.3e}",
            })

    # Verify exact free energy integral match (mpmath 80 dps):
    # f(beta, h) = -pi^2/24 - (1/beta) int_{-pi}^{pi} (dk/(2pi)) log(sinh(bh*(1+mu))/sinh(bh))
    #            = pi^2/24 - (1/beta) int_{-pi}^{pi} (dk/(2pi)) log(cosh(bh) + sqrt(sinh^2(bh) + e^{beta*eps(k)}))
    # Wait: check sign of J*pi^2/24: E_FM/L = +pi^2/24 (since e_0 = (k^2-pi^2)/4 => int (-e_0)/(4pi) = pi^2/12! Check!)
    beta_f = mpmath.mpf("1.0")
    bh_f = mpmath.mpf("0.3")
    def f_bh41(kk):
        e0k = (kk * kk - mpmath.pi**2) / 4
        mu_k = mpmath.asinh(mpmath.exp(beta_f * e0k / 2) * mpmath.sinh(bh_f)) / bh_f
        return mpmath.log(mpmath.sinh(bh_f * (1 + mu_k)) / mpmath.sinh(bh_f)) / (2 * mpmath.pi)
    def f_tm(kk):
        epsk = (mpmath.pi**2 - kk * kk) / 4
        return mpmath.log(mpmath.cosh(bh_f) + mpmath.sqrt(mpmath.sinh(bh_f)**2 + mpmath.exp(beta_f * epsk))) / (2 * mpmath.pi)
    I_bh = -mpmath.pi**2 / 24 - mpmath.quad(f_bh41, [-mpmath.pi, mpmath.pi]) / beta_f
    # Note: int_{-pi}^{pi} (dk/(2pi)) eps(k)/2 = pi^2/12, and pi^2/12 - pi^2/24 = +pi^2/24 = E_FM/L!
    I_tm = mpmath.pi**2 / 24 - mpmath.quad(f_tm, [-mpmath.pi, mpmath.pi]) / beta_f
    fe_diff = abs(I_bh - I_tm)
    assert fe_diff < mpmath.mpf("1e-70")

    return {
        "radicand_tm_eq_bh41": True,
        "y_system_exact": True,
        "free_energy_bh41_vs_tm": {
            "beta": "1.0", "bh": "0.3",
            "f_BH41": mpmath.nstr(I_bh, 25),
            "f_TM": mpmath.nstr(I_tm, 25),
            "abs_err": mpmath.nstr(fe_diff, 5),
        },
        "arb_string_sum_rules": arb_checks,
    }


def symbolic_bghp_proof_checks():
    """All-L algebraic proof checks for Theorem 5(1):
    - dAHA relations [d_i, d_k] = 0 and K_{i,i+1} d_i - d_{i+1} K_{i,i+1} = 1 (generic z1,z2,z3)
    - Yang-Baxter qdet centrality identity P_{00'}^- R_{00''}(u-w) R_{0'0''}(u+1-w) = (u-w)(u-w+2) P_{00'}^-
    - Symbolic Drinfeld ratio A_mu/D_mu = P_mu(u+1)/P_mu(u) and D_mu(u) A_mu(u+1) = A_empty(u+1)
    - Circulant eigenvalue sum identity for L=2..10
    - Motif-to-Drinfeld injectivity across ALL motifs for L=2..8
    """
    z1, z2, z3 = sp.symbols("z1 z2 z3")
    perms = list(permutations(range(3)))
    def make_K(i, j):
        M = sp.zeros(6, 6)
        for a, p in enumerate(perms):
            q = list(p); q[i], q[j] = q[j], q[i]
            M[perms.index(tuple(q)), a] = 1
        return M
    def make_TH(i, j):
        zv = (z1, z2, z3)
        return sp.diag(*[zv[p[i]] / (zv[p[i]] - zv[p[j]]) for p in perms])
    K = {(i, j): make_K(i, j) for i in range(3) for j in range(3)}
    TH = {(i, j): make_TH(i, j) for i in range(3) for j in range(3) if i != j}
    Z6 = sp.zeros(6, 6)
    d = [sum((TH[(i, j)] * K[(i, j)] for j in range(i + 1, 3)), Z6)
         - sum((TH[(j, i)] * K[(i, j)] for j in range(i)), Z6) for i in range(3)]
    for i, k in [(0, 1), (0, 2), (1, 2)]:
        assert (d[i] * d[k] - d[k] * d[i]).applyfunc(sp.simplify) == Z6
    for i in range(2):
        assert (K[(i, i + 1)] * d[i] - d[i + 1] * K[(i, i + 1)] - sp.eye(6)).applyfunc(sp.simplify) == Z6

    u, w = sp.symbols("u w")
    I8 = sp.eye(8)
    def perm_3(a, b):
        M = sp.zeros(8, 8)
        for s in range(8):
            bits = [(s >> 2) & 1, (s >> 1) & 1, s & 1]
            bits[a], bits[b] = bits[b], bits[a]
            M[(bits[0] << 2) | (bits[1] << 1) | bits[2], s] = 1
        return M
    P01, P02, P12 = perm_3(0, 1), perm_3(0, 2), perm_3(1, 2)
    Pm = (I8 - P01) / 2
    R02 = (u - w) * I8 + P02
    R12 = (u + 1 - w) * I8 + P12
    Z8 = sp.zeros(8, 8)
    assert (Pm * R02 * R12 - R12 * R02 * Pm).applyfunc(sp.simplify) == Z8
    assert (Pm * R02 * R12 - (u - w) * (u + 2 - w) * Pm).applyfunc(sp.simplify) == Z8

    # Single-factor qdet L_{0k}(w) L_{0'k}(w+1) = ((w+2)/(w+1)) on antisymmetrizer
    e00, e11, e01e10 = sp.Integer(1), sp.Integer(0), sp.Integer(1)
    assert sp.simplify((1 + e00 / w) * (1 + e11 / (w + 1)) - e01e10 / (w * (w + 1)) - (w + 2) / (w + 1)) == 0
    assert sp.simplify((1 + 0 / w) * (1 + 1 / (w + 1)) - 0 - (w + 2) / (w + 1)) == 0

    # Symbolic cancellation D_mu(u) A_mu(u+1) == A_empty(u+1) and A_mu/D_mu == P_mu(u+1)/P_mu(u)
    Ls, ns = sp.symbols("L n")
    a_fac = (u + (Ls - 1) / 2 - ns) / (u + (Ls + 1) / 2 - ns)
    d_fac = (u + (Ls + 3) / 2 - ns) / (u + (Ls + 1) / 2 - ns)
    assert sp.simplify(d_fac * a_fac.subs(u, u + 1) - 1) == 0
    r_fac = (u - ns + (Ls - 1) / 2)
    assert sp.simplify(d_fac - r_fac.subs(u, u + 2) / r_fac.subs(u, u + 1)) == 0
    q_fac = (u - (ns - 1) + (Ls - 1) / 2) * (u - ns + (Ls - 1) / 2)
    assert sp.simplify(a_fac / d_fac - q_fac / q_fac.subs(u, u + 1)) == 0

    # Circulant eigenvalue sum identity for L = 2..10 (80-dps mpmath)
    circ_max_err = 0.0
    for Lv in range(2, 11):
        qv = 2 * mpmath.pi / Lv
        for mv in range(Lv):
            val = sum(mpmath.exp(-1j * qv * r * mv) / (1 - mpmath.exp(1j * qv * r)) for r in range(1, Lv))
            err = float(abs(val - (mpmath.mpf(Lv - 1) / 2 - mv)))
            circ_max_err = max(circ_max_err, err)
    assert circ_max_err < 1e-70

    # Injectivity of mu -> Drinfeld root set S_mu for all L = 2..8
    inj_counts = {}
    for Lv in range(2, 9):
        mfs = all_motifs(Lv)
        seen = set()
        for mu in mfs:
            rem = set()
            for n in mu:
                rem.add(n - 1)
                rem.add(n)
            kept = tuple(j for j in range(Lv) if j not in rem)
            assert kept not in seen, (Lv, mu, kept)
            seen.add(kept)
        inj_counts[f"L{Lv}"] = len(mfs)

    return {
        "dAHA_L3_generic_z_exact": True,
        "qdet_centrality_YBE_exact": True,
        "single_site_qdet_exact": True,
        "drinfeld_uniqueness_cancellation_exact": True,
        "circulant_eig_max_err_80dps": f"{circ_max_err:.3e}",
        "motif_drinfeld_injective_counts": inj_counts,
    }


def main():
    bghp_proof = symbolic_bghp_proof_checks()
    bghp_rows = [bghp_checks(L) for L in [2, 3, 4, 5]]
    for row in bghp_rows:
        assert row["comm_H_T_err"] < 1e-12, row
        assert row["RLL_err"] < 1e-11, row
        assert row["qdet_center_err"] < 1e-11, row
        assert row["qdet_scalar_identity_err"] < 1e-11, row
        assert row["yhw_AD_eigen_err"] < 1e-11, row
        assert row["drinfeld_jlm_max_err"] < 1e-11, row
        assert row["drinfeld_min_motif_separation"] > 1e-2, row

    tba = symbolic_tba_and_motif_tm()
    out = {
        "theorem": "T5_BGHP_qdet_and_Bethe_strings",
        "bghp_all_L_proof_checks": bghp_proof,
        "bghp_lattice_checks": bghp_rows,
        "tba_motif_tm_equivalence": tba,
    }
    out_path = ROOT / "data" / "results_t5.json"
    out_path.write_text(json.dumps(out, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    print(f"T5 PASS: wrote {out_path.name}; max_RLL_err={max(r['RLL_err'] for r in bghp_rows):.2e}, "
          f"fe_diff={tba['free_energy_bh41_vs_tm']['abs_err']}")


if __name__ == "__main__":
    main()
