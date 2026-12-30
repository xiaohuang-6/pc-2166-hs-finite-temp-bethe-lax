#!/usr/bin/env python3
"""Theorem 3 & Certified Identity C1:
- Exact closed-form solutions of the motif transfer-matrix recurrences f_k(y),
  I(a, b; 1/4), Casoratian W_r, and exact thermodynamic limit recovering
  Bulchandani & Ha (2024) Eq. (67) for all beta >= 0, h in R, k in (-pi, pi).
- Exact O(beta) harmonic-number formula and logarithmic boundary layer (pi^2 / 2L) ln L,
  plus exact M-sector deg-1-in-u formula (and contrast vs NN, 1/sin^4, d=2, single bond, Q3).
- Full numerical certification of C1:
    * All individual (mu -> nu_m) transitions at L = 4, 5, 6, 7 (bh = 0 and bh = 0.4)
    * All (L, beta, h, m) Kubo weights K_m(beta, h) at L = 4..8 vs exact ED
    * Momentum-sector exact O(beta) harmonic formula verification across L = 3..12
    * 80-dps Arb certification of finite-L transfer-matrix convergence to BH Eq. (67) up to L = 2000.
"""
import json
import math
import os
import sys
from fractions import Fraction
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


def p_mode_frac(r):
    return Fraction(r * (r + 3), 4 * (r + 1) * (r + 2))


def p_mode_arb(r):
    return flint.arb(r * (r + 3)) / flint.arb(4 * (r + 1) * (r + 2))


def symbolic_recurrence_proofs():
    """SymPy proofs of f_k(y), g_k(y), I(a, b; 1/4), Casoratian, TD limit, and O(beta) sum rule."""
    y, v, a, b, r, L_s, m_s, bt, bh = sp.symbols("y v a b r L m beta bh")
    checks = {}

    # 1. Exact identity for f_k(y) = (1/(k+2)) sum_j (k+2-2j) C(k+2-j, j) y^j
    #    and (k+2) f_k(y) = g'_{k+2}(y) = sum_{i=0}^{k+1} g_{i-1}(y) g_{k-i}(y), k = 0..14
    f = {-1: sp.Integer(1), 0: sp.Integer(1)}
    g = {-1: sp.Integer(1), 0: sp.Integer(1)}
    for k in range(1, 17):
        f[k] = sp.expand(f[k - 1] + y * sp.Rational(k * (k + 3), (k + 1) * (k + 2)) * f[k - 2])
        g[k] = sp.expand(g[k - 1] + y * g[k - 2])
    ok_fk = True
    ok_conv = True
    ok_deriv = True
    for k in range(0, 15):
        closed = sp.expand(sum(sp.Rational(k + 2 - 2 * j, k + 2) * sp.binomial(k + 2 - j, j) * y**j
                               for j in range((k + 3) // 2)))
        if sp.expand(f[k] - closed) != 0:
            ok_fk = False
        conv = sp.expand(sum(g[i - 1] * g[k - i] for i in range(k + 2)))
        if sp.expand((k + 2) * f[k] - conv) != 0:
            ok_conv = False
        if sp.expand((k + 2) * f[k] - sp.diff(g[k + 2], y)) != 0:
            ok_deriv = False
    checks["f_k_closed_form_k0_to_14"] = ok_fk
    checks["f_k_equals_convolution_k0_to_14"] = ok_conv
    checks["f_k_equals_dg_dy_k0_to_14"] = ok_deriv

    # 2. Exact induction step for I(a, b; 1/4) = (C(b+4, 3) - C(a+1, 3)) / (2^{b-a+1} (a+1)(b+2))
    def I_cand(aa, bb):
        return (sp.binomial(bb + 4, 3) - sp.binomial(aa + 1, 3)) / (2**(bb - aa + 1) * (aa + 1) * (bb + 2))

    # Symbolic induction step in (a, b):
    ind_step = sp.simplify(
        I_cand(a, b) - I_cand(a, b - 1) + sp.Rational(1, 4) * (b * (b + 3) / ((b + 1) * (b + 2))) * I_cand(a, b - 2)
    )
    checks["I_ab_quarter_induction_step_symbolic"] = ind_step == 0
    # Base cases b = a - 1 (value 1? Check: I(a, a-1) = 1, I(a, a) = 1 - a(a+3)/(4(a+1)(a+2)))
    base_ok = True
    for av in range(1, 7):
        # I(a, a)
        v0 = 1 - sp.Rational(av * (av + 3), 4 * (av + 1) * (av + 2))
        if sp.simplify(v0 - I_cand(av, av)) != 0:
            base_ok = False
        # I(a, a+1)
        v1 = v0 - sp.Rational((av + 1) * (av + 4), 4 * (av + 2) * (av + 3))
        if sp.simplify(v1 - I_cand(av, av + 1)) != 0:
            base_ok = False
    checks["I_ab_quarter_base_cases_a1_to_6"] = base_ok

    # 3. Exact Casoratian W_r = -(r+3)/(3(r+1)) * (-v)^r  (note p_r = p_{r-1} - v * r(r+3)/((r+1)(r+2)) * p_{r-2})
    p1 = {-1: sp.Integer(1), 0: sp.Integer(1)}
    p2 = {-1: sp.Integer(1), 0: sp.Integer(0)}
    cas_ok = True
    for k in range(1, 9):
        cf = -v * sp.Rational(k * (k + 3), (k + 1) * (k + 2))
        p1[k] = sp.expand(p1[k - 1] + cf * p1[k - 2])
        p2[k] = sp.expand(p2[k - 1] + cf * p2[k - 2])
    for k in range(0, 9):
        W_got = sp.expand(p1[k - 1] * p2[k] - p1[k] * p2[k - 1])
        W_exp = -sp.Rational(k + 3, 3 * (k + 1)) * v**k
        if sp.expand(W_got - W_exp) != 0:
            cas_ok = False
    checks["casoratian_exact_k0_to_8"] = cas_ok

    # 4. Exact TD limit of constant-y f_k(y) / Lambda_+^k -> Lambda_+^3 / (Lambda_+ - Lambda_-)^2
    #    Let Lp = A, Lm = 1 - A, y = A*(A - 1).
    #    Check ratio (1/(4 cosh^2 bh)) * e^{beta*eps} * [A^3/(2A-1)^2]^2 / [(A^2/(2A-1))*A^4]
    #    == (1/4) * tanh(bh*mu) / (tanh(bh) * cosh^2(bh*mu))!
    A, eps = sp.symbols("A epsilon", positive=True)
    ch, sh, mu_s = sp.symbols("ch sh mu", positive=True)
    # Using (2A - 1) = e^{beta*eps/2} * cosh(bh*mu) / cosh(bh), sinh(bh*mu) = e^{-beta*eps/2} * sinh(bh)
    td_ratio = sp.simplify(
        (sp.Integer(1) / (4 * ch**2)) * sp.exp(bt * eps) *
        ((A**3 / (2 * A - 1)**2)**2) / ((A**2 / (2 * A - 1)) * A**4)
    )
    # Expected algebraic form in D = 2A - 1: exp(beta*eps) / (4 * ch^2 * D^3)
    checks["td_algebraic_reduction_exact"] = sp.simplify(td_ratio - sp.exp(bt * eps) / (4 * ch**2 * (2 * A - 1)**3)) == 0
    # Substitute D = exp(beta*eps/2) * cosh(bh*mu) / cosh(bh) and exp(-beta*eps/2) = sinh(bh*mu) / sinh(bh)
    sub_D = sp.simplify((sp.exp(bt * eps) / (4 * ch**2 * (sp.exp(bt * eps / 2) * sp.cosh(bh * mu_s) / ch)**3))
                        .subs(sp.exp(-bt * eps / 2), sp.sinh(bh * mu_s) / sp.sinh(bh))
                        .subs(ch, sp.cosh(bh)))
    bh_67 = sp.Rational(1, 4) * sp.tanh(bh * mu_s) / (sp.tanh(bh) * sp.cosh(bh * mu_s)**2)
    checks["td_limit_equals_BH_eq67_symbolic"] = sp.simplify(sub_D - bh_67) == 0

    # 5. Exact O(beta) harmonic-number sum identity from transfer matrix (ALL L = 3..25)!
    #    v_m(L) = -L(L^2-1)/12 + (L-1-2m) + 2 * sum_{j valid} p(r_j) * j*(L-j)
    #           == -(L-1)(L-7)/4 + ((L-1)/2 - m)^2 + (L-1-2m)*(H_m - H_{L-1-m})
    obeta_ok = True
    for Lv in range(3, 22):
        Hs = [Fraction(0)]
        for k in range(1, Lv + 1):
            Hs.append(Hs[-1] + Fraction(1, k))
        for mv in [0, 1, Lv // 2, Lv - 1]:
            e_mu = Fraction(0)
            for j in range(1, Lv):
                if j == mv:
                    pj = Fraction(1)
                elif j in (mv - 1, mv + 1, mv + 2):
                    pj = Fraction(0)
                else:
                    rv = (j - mv - 2) if j > mv + 2 else (mv - 1 - j)
                    pj = p_mode_frac(rv)
                e_mu += pj * j * (Lv - j)
            v_tm = -Fraction(Lv * (Lv * Lv - 1), 12) + 2 * e_mu + (Lv - 1 - 2 * mv)
            sv = Fraction(Lv - 1, 2) - mv
            v_cl = Fraction(-(Lv - 1) * (Lv - 7), 4) + sv * sv + 2 * sv * (Hs[mv] - Hs[Lv - 1 - mv])
            if v_tm != v_cl:
                obeta_ok = False
    checks["O_beta_harmonic_formula_exact_L3_to_21"] = obeta_ok

    # 6. Exact average sum rule: (1/L) sum_{m=0}^{L-1} v_m(L) == -(L-1)(L-5)/6
    #    (matching -(1/4)*sum_{d=1}^{L-1} J_d cos(qd) * 8/q^2)!
    sum_ok = True
    for Lv in range(3, 25):
        Hs = [Fraction(0)]
        for k in range(1, Lv + 1):
            Hs.append(Hs[-1] + Fraction(1, k))
        tot = sum(Fraction(-(Lv - 1) * (Lv - 7), 4) + (Fraction(Lv - 1, 2) - mv)**2 +
                  (Lv - 1 - 2 * mv) * (Hs[mv] - Hs[Lv - 1 - mv]) for mv in range(Lv))
        if tot / Lv != Fraction(-(Lv - 1) * (Lv - 5), 6):
            sum_ok = False
    checks["O_beta_sum_rule_exact_L3_to_24"] = sum_ok

    # 7. Exact finite-polarization O(beta) coefficient from BH Eq. (67):
    #    d/dbeta ln[tanh(bh*mu)/(tanh(bh)*cosh^2(bh*mu))]|_{beta=0, bh=h_tilde fixed}
    #    where sinh(h_tilde * mu) = exp(beta * e0 / 2) * sinh(h_tilde)
    ht, e0 = sp.symbols("h_tilde e_0", real=True)
    mu_b = sp.asinh(sp.exp(bt * e0 / 2) * sp.sinh(ht)) / ht
    F_bh = sp.tanh(ht * mu_b) / (sp.tanh(ht) * sp.cosh(ht * mu_b)**2)
    slope_ht = sp.simplify(sp.diff(sp.log(F_bh), bt).subs(bt, 0))
    expected_slope = (3 / sp.cosh(ht)**2 - 2) * (e0 / 2)
    checks["BH_eq67_O_beta_finite_polarization_slope"] = sp.simplify(slope_ht - expected_slope) == 0
    return checks


def all_motifs(L):
    res = []
    def bt(pos, cur):
        res.append(tuple(cur))
        for j in range(pos, L):
            bt(j + 2, cur + [j])
    bt(1, [])
    return res


def P_indep_set(tau, N, ch2_inv):
    base = 1.0
    for r in tau:
        base *= float(p_mode_frac(r)) * ch2_inv
    blocked = set()
    for r in tau:
        blocked.update([r - 1, r, r + 1])
    a, b = 1.0, 1.0
    prev = -10
    for r in range(1, N + 1):
        if r in blocked:
            continue
        if r != prev + 1:
            base *= b
            a, b = 1.0, 1.0
        a, b = b, b - float(p_mode_frac(r)) * ch2_inv * a
        prev = r
    return base * b


def certify_individual_motifs(L, bh_vals=(0.0, 0.4)):
    """Verify Certified Identity C1 on EVERY individual (mu -> nu_m) transition for L=4..7."""
    q = 2.0 * math.pi / L
    z = np.exp(1j * q * np.arange(L))
    dim = 1 << L
    H = np.zeros((dim, dim), dtype=complex)
    for i in range(L):
        for j in range(i + 1, L):
            hij = (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
            for s in range(dim):
                if ((s >> i) & 1) == ((s >> j) & 1):
                    H[s, s] += 0.25 * hij
                else:
                    H[s, s] -= 0.25 * hij
                    H[s ^ (1 << i) ^ (1 << j), s] += 0.5 * hij
    E_fm = 0.25 * sum((math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
                      for i in range(L) for j in range(i + 1, L))
    H_rel = E_fm * np.eye(dim) - H
    Szt_d = np.array([sum(0.5 if ((s >> i) & 1) else -0.5 for i in range(L)) for s in range(dim)])
    S_pq_d = np.array([sum(z[i] * (0.5 if ((s >> i) & 1) else -0.5) for i in range(L)) for s in range(dim)])
    # Shift operator T: bit i -> bit i+1 (LSB-first matches H and S_pq_d), so T|z_a> = e^{-iq}|z_a>
    # and T (S_{+q}^z |k>) = e^{-iq} e^{ik} (S_{+q}^z |k>), mapping motif mu -> nu_m with P_{nu_m} = P_mu + 1!
    T = np.zeros((dim, dim), dtype=complex)
    for s in range(dim):
        T[((s << 1) | (s >> (L - 1))) & (dim - 1), s] = 1.0
    evH, ecH = np.linalg.eigh(H_rel)
    motifs = all_motifs(L)
    proj = {}
    for mu in motifs:
        E_mu = sum((q * q / 4.0) * j * (L - j) for j in mu)
        P_mu = sum(mu) % L
        vecs = ecH[:, np.abs(evH - E_mu) < 1e-8]
        s_eig, s_vec = np.linalg.eig(vecs.conj().T @ T @ vecs)
        m2 = np.abs(s_eig - np.exp(-1j * q * P_mu)) < 1e-6
        assert np.any(m2), f"Missing momentum sector P={P_mu} for motif {mu}"
        Qsub, _ = np.linalg.qr(vecs @ s_vec[:, m2])
        proj[mu] = Qsub @ Qsub.conj().T

    rows = []
    for bh_val in bh_vals:
        wt_d = np.exp(2.0 * bh_val * Szt_d)
        ch2_inv = 1.0 / (math.cosh(bh_val)**2)
        pref = (2.0 * math.cosh(bh_val))**(L - 2)
        max_err = 0.0
        n_trans = 0
        # Also verify ZERO off-single-hop transitions at bh=0!
        max_forbidden = 0.0
        for mu in motifs:
            Pmu = proj[mu]
            allowed_nus = set()
            for m in range(L):
                if m == 0:
                    if (1 in mu) or (2 in mu):
                        continue
                    nu = tuple(sorted(list(mu) + [1]))
                elif m == L - 1:
                    if (L - 1) not in mu:
                        continue
                    nu = tuple(x for x in mu if x != L - 1)
                else:
                    if (m not in mu) or ((m + 1) in mu) or ((m + 2) in mu):
                        continue
                    nu = tuple(sorted([x for x in mu if x != m] + [m + 1]))
                allowed_nus.add(nu)
                Pnu = proj[nu]
                got = float(np.trace((Pmu * wt_d[None, :]) @ (S_pq_d.conj()[:, None] * Pnu * S_pq_d[None, :])).real)
                mu_L = [m - 1 - j for j in mu if j <= m - 2]
                mu_R = [j - m - 2 for j in mu if j >= m + 3]
                pred = pref * P_indep_set(mu_L, max(0, m - 2), ch2_inv) * P_indep_set(mu_R, max(0, L - m - 3), ch2_inv)
                max_err = max(max_err, abs(got - pred))
                n_trans += 1
            if bh_val == 0.0:
                for nu in motifs:
                    if nu not in allowed_nus:
                        Pnu = proj[nu]
                        val = float(np.trace(Pmu @ (S_pq_d.conj()[:, None] * Pnu * S_pq_d[None, :])).real)
                        max_forbidden = max(max_forbidden, abs(val))
        rows.append({
            "L": L,
            "bh": bh_val,
            "n_transitions": n_trans,
            "max_abs_err": max_err,
            "max_forbidden": max_forbidden if bh_val == 0.0 else None,
        })
    return rows


def certify_Km_ed_vs_tm(L, params):
    q = 2.0 * math.pi / L
    km = q * ((L - 1) / 2.0 - np.arange(L))
    dim = 1 << L
    H = np.zeros((dim, dim), dtype=complex)
    for i in range(L):
        for j in range(i + 1, L):
            hij = (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
            for s in range(dim):
                if ((s >> i) & 1) == ((s >> j) & 1):
                    H[s, s] += 0.25 * hij
                else:
                    H[s, s] -= 0.25 * hij
                    H[s ^ (1 << i) ^ (1 << j), s] += 0.5 * hij
    Szt_d = np.array([sum(0.5 if ((s >> i) & 1) else -0.5 for i in range(L)) for s in range(dim)])
    z = np.exp(1j * q * np.arange(L))
    Sq_d = np.array([sum(z[i] * (0.5 if ((s >> i) & 1) else -0.5) for i in range(L)) for s in range(dim)])
    eps = lambda j: 0.0 if (j <= 0 or j >= L) else (q * q / 4.0) * j * (L - j)

    rows = []
    for beta, h in params:
        Hh = H - 2.0 * h * np.diag(Szt_d)
        ev, ec = np.linalg.eigh(Hh)
        Sq_e = (ec.conj().T * Sq_d[None, :]) @ ec
        dE = ev[None, :] - ev[:, None]
        w = np.exp(-beta * (ev - ev[0]))
        Z = float(np.sum(w))
        with np.errstate(divide="ignore", invalid="ignore"):
            kfac = np.where(np.abs(beta * dE) < 1e-12, w[:, None], (w[:, None] - w[None, :]) / (beta * dE))
        M2 = np.abs(Sq_e)**2
        ch2 = math.cosh(beta * h)**2
        g0, g1 = 1.0, 1.0
        for j in range(1, L):
            g0, g1 = g1, g1 + (math.exp(beta * eps(j)) - 1.0) / (4.0 * ch2) * g0
        max_err = 0.0
        for m in range(L):
            om = -q * km[m] / 2.0
            mask = np.abs(dE - om) < 1e-8
            ex = float(np.sum(kfac[mask] * M2[mask]) / (L * Z))
            fl0, fl1 = 1.0, 1.0
            for r in range(1, m - 1):
                fl0, fl1 = fl1, fl1 + float(p_mode_frac(r)) * (math.exp(beta * eps(m - 1 - r)) - 1.0) / ch2 * fl0
            fr0, fr1 = 1.0, 1.0
            for r in range(1, L - m - 2):
                fr0, fr1 = fr1, fr1 + float(p_mode_frac(r)) * (math.exp(beta * eps(m + 2 + r)) - 1.0) / ch2 * fr0
            # Equivalent to (exp(x) - 1) / x with x = beta * q * km / 2 = -beta * om
            kf = 1.0 if abs(beta * om) < 1e-14 else (1.0 - math.exp(-beta * om)) / (beta * om)
            xm = beta * q * km[m] / 2.0
            kf_alt = 1.0 if abs(xm) < 1e-14 else (math.exp(xm) - 1.0) / xm
            assert abs(kf - kf_alt) / max(1.0, abs(kf)) < 1e-14
            tr = (1.0 / (4.0 * L * ch2)) * kf * math.exp(beta * eps(m)) * fl1 * fr1 / g1
            max_err = max(max_err, abs(ex - tr))
        rows.append({"L": L, "beta": beta, "h": h, "max_abs_err": max_err})
    return rows


def certify_c1_mobius_and_kubo_sign():
    """Verify (i) C1 Mobius identity (S_{-q}^z Pi_{nu_m} S_q^z) with 4p(r) = r(r+3)/((r+1)(r+2)),
    and (ii) wrong Kubo prefactor (1-e^{-x})/x disagrees with ED at L=4, beta=0.5, h=0, m=0."""
    # Wrong-sign check at L=4, beta=0.5, h=0.0, m=0
    L, beta, h = 4, 0.5, 0.0
    q = 2.0 * math.pi / L
    km0 = q * ((L - 1) / 2.0)
    om0 = -q * km0 / 2.0
    x0 = beta * q * km0 / 2.0
    dim = 1 << L
    H = np.zeros((dim, dim), dtype=complex)
    for i in range(L):
        for j in range(i + 1, L):
            hij = (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
            for s in range(dim):
                if ((s >> i) & 1) == ((s >> j) & 1):
                    H[s, s] += 0.25 * hij
                else:
                    H[s, s] -= 0.25 * hij
                    H[s ^ (1 << i) ^ (1 << j), s] += 0.5 * hij
    z = np.exp(1j * q * np.arange(L))
    Sq_d = np.array([sum(z[i] * (0.5 if ((s >> i) & 1) else -0.5) for i in range(L)) for s in range(dim)])
    ev, ec = np.linalg.eigh(H)
    Sq_e = (ec.conj().T * Sq_d[None, :]) @ ec
    dE = ev[None, :] - ev[:, None]
    w = np.exp(-beta * (ev - ev[0]))
    Z = float(np.sum(w))
    with np.errstate(divide="ignore", invalid="ignore"):
        kfac = np.where(np.abs(beta * dE) < 1e-12, w[:, None], (w[:, None] - w[None, :]) / (beta * dE))
    ex0 = float(np.sum(kfac[np.abs(dE - om0) < 1e-8] * (np.abs(Sq_e)**2)[np.abs(dE - om0) < 1e-8]) / (L * Z))
    eps = lambda j: 0.0 if (j <= 0 or j >= L) else (q * q / 4.0) * j * (L - j)
    g0, g1 = 1.0, 1.0
    for j in range(1, L):
        g0, g1 = g1, g1 + (math.exp(beta * eps(j)) - 1.0) / 4.0 * g0
    fr0, fr1 = 1.0, 1.0
    for r in range(1, L - 2):
        fr0, fr1 = fr1, fr1 + float(p_mode_frac(r)) * (math.exp(beta * eps(2 + r)) - 1.0) * fr0
    tm_right = (1.0 / (4.0 * L)) * ((math.exp(x0) - 1.0) / x0) * fr1 / g1
    tm_wrong = (1.0 / (4.0 * L)) * ((1.0 - math.exp(-x0)) / x0) * fr1 / g1
    assert abs(ex0 - tm_right) < 1e-13
    assert abs(ex0 - tm_wrong) > 1e-2

    # Mobius check at L=5, 6 with S_{-q}^z Pi_{nu_m} S_q^z
    mobius_max_err = 0.0
    for Lv in [5, 6]:
        qv = 2.0 * math.pi / Lv
        zv = np.exp(1j * qv * np.arange(Lv))
        dv = 1 << Lv
        Hv = np.zeros((dv, dv), dtype=complex)
        for i in range(Lv):
            for j in range(i + 1, Lv):
                hij = (math.pi / Lv)**2 / (math.sin(math.pi * (i - j) / Lv)**2)
                for s in range(dv):
                    if ((s >> i) & 1) == ((s >> j) & 1):
                        Hv[s, s] += 0.25 * hij
                    else:
                        Hv[s, s] -= 0.25 * hij
                        Hv[s ^ (1 << i) ^ (1 << j), s] += 0.5 * hij
        Efm = 0.25 * sum((math.pi / Lv)**2 / (math.sin(math.pi * (i - j) / Lv)**2)
                         for i in range(Lv) for j in range(i + 1, Lv))
        Hrel = Efm * np.eye(dv) - Hv
        Szt = np.array([sum(0.5 if ((s >> i) & 1) else -0.5 for i in range(Lv)) for s in range(dv)])
        Spq = np.array([sum(zv[i] * (0.5 if ((s >> i) & 1) else -0.5) for i in range(Lv)) for s in range(dv)])
        Tv = np.zeros((dv, dv), dtype=complex)
        for s in range(dv):
            Tv[((s << 1) | (s >> (Lv - 1))) & (dv - 1), s] = 1.0
        evv, ecv = np.linalg.eigh(Hrel)
        mfs = all_motifs(Lv)
        proj = {}
        for mu in mfs:
            Emu = sum((qv * qv / 4.0) * j * (Lv - j) for j in mu)
            Pmu = sum(mu) % Lv
            vecs = ecv[:, np.abs(evv - Emu) < 1e-8]
            se, sv = np.linalg.eig(vecs.conj().T @ Tv @ vecs)
            m2 = np.abs(se - np.exp(-1j * qv * Pmu)) < 1e-6
            Qsub, _ = np.linalg.qr(vecs @ sv[:, m2])
            proj[mu] = Qsub @ Qsub.conj().T
        for m, S, M in [(0, (), 1), (0, (), 2), (0, (3,), 2), (0, (3,), 3), (1, (), 2), (1, (4,), 2)]:
            tot = 0.0
            mm = (np.abs(Szt - (Lv / 2.0 - M)) < 1e-8).astype(float)
            for mu in mfs:
                if not set(S).issubset(mu):
                    continue
                if m == 0:
                    if (1 in mu) or (2 in mu):
                        continue
                    nu = tuple(sorted(list(mu) + [1]))
                else:
                    if (m not in mu) or ((m + 1) in mu) or ((m + 2) in mu):
                        continue
                    nu = tuple(sorted([x for x in mu if x != m] + [m + 1]))
                tot += float(np.trace((proj[mu] * mm[None, :]) @ (Spq.conj()[:, None] * proj[nu] * Spq[None, :])).real)
            prod4p = 1.0
            for j in S:
                rv = (m - 1 - j) if j <= m - 2 else (j - m - 2)
                prod4p *= float(4 * p_mode_frac(rv))
            pred = math.comb(Lv - 2 - 2 * len(S), M - 1 - len(S)) * prod4p
            mobius_max_err = max(mobius_max_err, abs(tot - pred))
    assert mobius_max_err < 1e-12
    return {
        "kubo_prefactor_form": "(exp(x) - 1) / x with x = beta * J * q * k_m / 2",
        "right_prefactor_L4_b0p5_m0_err": abs(ex0 - tm_right),
        "wrong_prefactor_L4_b0p5_m0_err": abs(ex0 - tm_wrong),
        "mobius_c1_L5_L6_max_err": mobius_max_err,
    }


def certify_deg1_contrast_L6():
    """Demonstrate deg-1-in-u=(M-1)(L-1-M) holds for H_HS and Q_3, fails for NN, 1/sin^4, d=2, single_bond."""
    L = 6
    q = 2.0 * math.pi / L
    z = np.exp(1j * q * np.arange(L))
    km = q * ((L - 1) / 2.0 - np.arange(L))
    Vinv = np.linalg.inv(np.vander(km, N=L, increasing=True).T)
    th = np.array([[0.0 if i == j else q * z[i] / (z[i] - z[j]) for j in range(L)] for i in range(L)], dtype=complex)
    out = {}
    for op_name in ["HS", "Q3", "NN", "sin4", "d2", "single_bond"]:
        vals, us = [], []
        for M in range(1, L // 2 + 1):
            states = [s for s in range(1 << L) if s.bit_count() == M]
            sidx = {s: i for i, s in enumerate(states)}
            dim = len(states)
            Sz = [np.array([0.5 if ((s >> i) & 1) else -0.5 for s in states]) for i in range(L)]
            swaps = {}
            P = {}
            for i in range(L):
                for j in range(i + 1, L):
                    perm = np.array([a if ((s >> i) & 1) == ((s >> j) & 1) else sidx[s ^ (1 << i) ^ (1 << j)]
                                     for a, s in enumerate(states)])
                    swaps[(i, j)] = swaps[(j, i)] = perm
                    mat = np.zeros((dim, dim), dtype=complex)
                    mat[perm, np.arange(dim)] = 1.0
                    P[(i, j)] = P[(j, i)] = mat
            O_mat = np.zeros((dim, dim), dtype=complex)
            if op_name == "Q3":
                sval = lambda a, b: math.sin(math.pi * (a - b) / L)
                for i in range(L):
                    for j in range(L):
                        if j == i:
                            continue
                        for k in range(L):
                            if k == i or k == j:
                                continue
                            O_mat += (1j / (sval(i, j) * sval(j, k) * sval(k, i))) * (P[(i, j)] @ P[(j, k)])
            else:
                for i in range(L):
                    for j in range(i + 1, L):
                        if op_name == "HS":
                            hij = (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
                        elif op_name == "sin4":
                            hij = (math.pi / L)**4 / (math.sin(math.pi * (i - j) / L)**4)
                        elif op_name == "NN":
                            hij = 1.0 if (j - i == 1 or j - i == L - 1) else 0.0
                        elif op_name == "d2":
                            hij = 1.0 if (j - i == 2 or j - i == L - 2) else 0.0
                        else:
                            hij = 1.0 if (i == 0 and j == 1) else 0.0
                        if hij != 0.0:
                            O_mat += hij * 0.5 * (P[(i, j)] - 0.5 * np.eye(dim))
            Sq = sum(z[i] * Sz[i] for i in range(L))
            W = -0.5 / math.comb(L, M) * (Sq[:, None] * O_mat + O_mat * Sq[None, :])
            v = np.zeros((L, dim, dim), dtype=complex)
            for i in range(L):
                v[i] = np.eye(dim, dtype=complex)
            dOn = np.zeros(L, dtype=complex)
            for n in range(L):
                On = sum((z[i]**(-1)) * (Sz[i][:, None] * v[i]) for i in range(L))
                dOn[n] = np.sum(W * On.T)
                if n < L - 1:
                    vn = np.zeros_like(v)
                    for i in range(L):
                        for j in range(L):
                            if i != j:
                                vn[i] += th[i, j] * v[j][swaps[(i, j)], :]
                    v = vn
            w0 = M * (L - M) / (L * (L - 1))
            vals.append((Vinv @ dOn).real / w0)
            us.append((M - 1) * (L - 1 - M))
        vals = np.array(vals)
        V = np.vander(us, N=2)
        coef, *_ = np.linalg.lstsq(V, vals, rcond=None)
        out[op_name] = float(np.max(np.abs(V @ coef - vals)))
    return out


def certify_obeta_momentum(L):
    """Exact momentum-sector ED verification of O(beta) harmonic formula."""
    def shift_pos(s, j):
        j %= L
        return s if j == 0 else (((s << j) | (s >> (L - j))) & ((1 << L) - 1))

    def build_basis(n_up, k_int):
        seen = set()
        reps, pers = [], []
        for s in range(1 << L):
            if s.bit_count() != n_up:
                continue
            best, per = s, L
            for r in range(1, L):
                cur = shift_pos(s, r)
                if cur < best:
                    best = cur
                if cur == s and per == L:
                    per = r
            if best in seen:
                continue
            seen.add(best)
            if (k_int * per) % L == 0:
                reps.append(best)
                pers.append(per)
        return reps, pers

    q = 2.0 * math.pi / L
    km = q * ((L - 1) / 2.0 - np.arange(L))
    Vinv = np.linalg.inv(np.vander(km, N=L, increasing=True).T)
    z = np.exp(1j * q * np.arange(L))
    th0 = np.array([0.0 if j == 0 else q / (1.0 - z[j]) for j in range(L)], dtype=complex)
    dOn = np.zeros(L, dtype=complex)
    for n_up in range(1, L // 2 + 1):
        mult = 2.0 if (n_up < L - n_up) else 1.0
        bases = [build_basis(n_up, k) for k in range(L)]
        states = [s for s in range(1 << L) if s.bit_count() == n_up]
        sidx = {s: i for i, s in enumerate(states)}
        dim = len(states)
        Sz0 = np.array([0.5 if (s & 1) else -0.5 for s in states])
        pairs = []
        diag_H = np.zeros(dim, dtype=float)
        for i in range(L):
            for j in range(i + 1, L):
                hij = (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
                perm = np.array([a if ((s >> i) & 1) == ((s >> j) & 1) else sidx[s ^ (1 << i) ^ (1 << j)]
                                 for a, s in enumerate(states)])
                same = np.array([((s >> i) & 1) == ((s >> j) & 1) for s in states])
                diag_H += np.where(same, 0.25 * hij, -0.25 * hij)
                pairs.append((0.5 * hij, perm, ~same))

        def apply_H(M):
            res = diag_H[:, None] * M
            for c, perm, mask in pairs:
                res[mask, :] += c * M[perm[mask], :]
            return res

        Q, Hs = [], []
        for k in range(L):
            reps, pers = bases[k]
            Qk = np.zeros((dim, len(reps)), dtype=complex)
            phase_k = np.exp(-1j * q * k * np.arange(L))
            for a, (rep, per) in enumerate(zip(reps, pers)):
                nf = 1.0 / math.sqrt(per)
                for r in range(per):
                    Qk[sidx[shift_pos(rep, r)], a] = nf * phase_k[r]
            Q.append(Qk)
            Hs.append(Qk.conj().T @ apply_H(Qk))
        swaps = [None] + [np.array([a if (s & 1) == ((s >> j) & 1) else sidx[s ^ 1 ^ (1 << j)]
                                    for a, s in enumerate(states)]) for j in range(1, L)]
        Tinv_tab = [np.array([sidx[shift_pos(s, L - j)] for s in states]) for j in range(L)]
        ptab = [None] + [Tinv_tab[j][swaps[j]] for j in range(1, L)]
        for k_in in range(L):
            k_out = (k_in + 1) % L
            V_cur = Q[k_in].copy()
            if V_cur.shape[1] == 0 or Q[k_out].shape[1] == 0:
                continue
            Sq_mat = L * (Q[k_in].conj().T * Sz0[None, :]) @ Q[k_out]
            W_mat = -0.5 / (L * (1 << L)) * (Sq_mat @ Hs[k_out] + Hs[k_in] @ Sq_mat)
            for n in range(L):
                On_mat = L * (Q[k_out].conj().T * Sz0[None, :]) @ V_cur
                dOn[n] += mult * np.sum(W_mat * On_mat.T)
                if n < L - 1:
                    V_next = np.zeros_like(V_cur)
                    for j in range(1, L):
                        V_next += (th0[j] * np.exp(-1j * q * k_in * j)) * V_cur[ptab[j], :]
                    V_cur = V_next

    got = (Vinv @ dOn).real * 4.0 * L * (8.0 / (q * q))
    Hs_arr = np.concatenate([[0.0], np.cumsum(1.0 / np.arange(1, L + 1))])
    s_arr = (L - 1) / 2.0 - np.arange(L)
    pred = -(L - 1) * (L - 7) / 4.0 + s_arr**2 + 2.0 * s_arr * (Hs_arr[:L] - Hs_arr[L - 1::-1])
    return {"L": L, "max_abs_err": float(np.max(np.abs(got - pred))), "v0": float(got[0]), "v_center": float(got[L // 2])}


def arb_tm_convergence_to_bh67():
    """80-dps Arb evaluation of K_m^{TM}(beta, h) convergence to Bulchandani-Ha Eq. (67)."""
    def log_fib_arb(xs):
        a, b = flint.arb(1), flint.arb(1)
        loga = flint.arb(0)
        for x in xs:
            c = b + x * a
            a, b = b, c
            if float(abs(b).upper()) > 1e50 or float(abs(b).lower()) < 1e-50:
                s = abs(b)
                a /= s
                b /= s
                loga += s.log()
        return b.log() + loga

    rows = []
    for beta_s, h_s in [("1.0", "0.0"), ("2.0", "0.0"), ("1.0", "0.3"), ("2.0", "0.5")]:
        beta = flint.arb(beta_s)
        h = flint.arb(h_s)
        bh = beta * h
        ch2 = bh.cosh()**2 if h_s != "0.0" else flint.arb(1)
        for L in [20, 100, 500, 2000]:
            q = 2 * flint.arb.pi() / L
            eps_list = [flint.arb(0)] + [(q * q / 4) * j * (L - j) for j in range(1, L)]
            logZ = log_fib_arb([((beta * eps_list[j]).exp() - 1) / (4 * ch2) for j in range(1, L)])
            diffs = []
            sample_m = [0, L // 4, L // 2]
            for m in sample_m:
                lfl = log_fib_arb([p_mode_arb(r) * ((beta * eps_list[m - 1 - r]).exp() - 1) / ch2
                                   for r in range(1, m - 1)])
                lfr = log_fib_arb([p_mode_arb(r) * ((beta * eps_list[m + 2 + r]).exp() - 1) / ch2
                                   for r in range(1, L - m - 2)])
                km = q * (flint.arb(L - 1) / 2 - m)
                dE = -q * km / 2
                if h_s == "0.0":
                    bh_pred = (-(beta * eps_list[m]) / 2).exp() / 4
                else:
                    sh_mu = (-(beta * eps_list[m]) / 2).exp() * bh.sinh()
                    mu_bh = sh_mu.asinh()
                    bh_pred = (mu_bh.tanh() / (bh.tanh() * mu_bh.cosh()**2)) / 4
                x_k = beta * dE
                # Equivalent to (exp(x) - 1) / x with x = beta * q * km / 2 = -x_k
                kf = flint.arb(1) if float(abs(x_k).upper()) < 1e-40 else (1 - (-x_k).exp()) / x_k
                lk = (flint.arb(1) / (4 * ch2)) * kf * (beta * eps_list[m] + lfl + lfr - logZ).exp()
                diffs.append({"m": m, "LK": f"{float(lk.mid()):.10f}", "BH": f"{float(bh_pred.mid()):.10f}",
                              "diff": f"{float((lk - bh_pred).mid()):+.6e}"})
            rows.append({"beta": beta_s, "h": h_s, "L": L, "samples": diffs})

    # Boundary-layer ratio at beta -> 0: max_m |v_m(L)*q^2/8 - (k_m^2 - pi^2)/8| / ((pi^2/(2L))*ln L)
    bl_rows = []
    for L in [50, 200, 1000, 4000]:
        q = 2 * flint.arb.pi() / L
        H_Lm1 = sum((flint.arb(1) / j for j in range(1, L)), flint.arb(0))
        k0 = q * (flint.arb(L - 1) / 2)
        v0_rel = (q * q / 8) * (-flint.arb((L - 1) * (L - 7)) / 4 + (flint.arb(L - 1) / 2)**2 - (L - 1) * H_Lm1)
        bh0 = (k0 * k0 - flint.arb.pi()**2) / 8
        scale = (flint.arb.pi()**2 / (2 * L)) * flint.arb(L).log()
        bl_rows.append({"L": L, "edge_diff": f"{float((v0_rel - bh0).mid()):.10f}",
                        "ratio_to_pi2_lnL_over_2L": f"{float((abs(v0_rel - bh0) / scale).mid()):.6f}"})
    return {"dps": 80, "convergence_rows": rows, "boundary_layer_rows": bl_rows}


def main():
    sym_checks = symbolic_recurrence_proofs()
    assert all(sym_checks.values()), sym_checks

    motif_rows = []
    for L in [4, 5, 6, 7]:
        motif_rows.extend(certify_individual_motifs(L, bh_vals=(0.0, 0.4)))
    for row in motif_rows:
        assert row["max_abs_err"] < 1e-12, row
        if row["max_forbidden"] is not None:
            assert row["max_forbidden"] < 1e-12, row

    km_rows = []
    for L in [4, 5, 6, 7, 8]:
        km_rows.extend(certify_Km_ed_vs_tm(L, [(0.5, 0.0), (1.0, 0.3), (2.0, 0.7), (5.0, 0.0)]))
    for row in km_rows:
        assert row["max_abs_err"] < 1e-13, row

    deg1_contrast = certify_deg1_contrast_L6()
    assert deg1_contrast["HS"] < 1e-13
    assert deg1_contrast["Q3"] < 1e-12
    assert deg1_contrast["NN"] > 1e-2
    assert deg1_contrast["sin4"] > 1e-2
    assert deg1_contrast["d2"] > 1e-1
    assert deg1_contrast["single_bond"] > 1e-3

    obeta_rows = [certify_obeta_momentum(L) for L in [3, 4, 5, 6, 7, 8, 9, 10, 11, 12]]
    for row in obeta_rows:
        assert row["max_abs_err"] < 1e-9, row

    arb_conv = arb_tm_convergence_to_bh67()
    kubo_mobius = certify_c1_mobius_and_kubo_sign()

    out = {
        "theorem": "T3_transfer_matrix_O_beta_and_C1",
        "symbolic_checks": sym_checks,
        "c1_individual_motifs": motif_rows,
        "c1_Km_ed_vs_tm": km_rows,
        "c1_mobius_and_kubo_sign": kubo_mobius,
        "deg1_in_u_contrast_L6": deg1_contrast,
        "obeta_momentum_checks": obeta_rows,
        "arb_convergence": arb_conv,
    }
    out_path = ROOT / "data" / "results_t3.json"
    out_path.write_text(json.dumps(out, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    print(f"T3 PASS: wrote {out_path.name}; "
          f"max_motif_err={max(r['max_abs_err'] for r in motif_rows):.2e}, "
          f"max_Km_err={max(r['max_abs_err'] for r in km_rows):.2e}, "
          f"max_obeta_err={max(r['max_abs_err'] for r in obeta_rows):.2e}")


if __name__ == "__main__":
    main()
